#!/usr/bin/env python3
"""Exact local-stock reduction for the original friend tree at tilt z=2.

Self-contained: Python standard library only. Compare the entire signed
stock vector against original source/neighbour tree enumeration, compute
coefficients through population 60, and check the scalar resolvent identity
as a formal expansion at infinity. These calculations do not evaluate mu.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from functools import lru_cache
import json
from math import comb
from pathlib import Path


def rates(d, c):
    return Q((2*d-c)*(d+2), 2*d), Q(d-c, d)


def stock_step(vector, n):
    following = defaultdict(Q)
    for (d, c), value in vector.items():
        b, r = rates(d, c)
        following[d, c] += value*(1-(b-r)/n)
        following[d+1, c] += value*b/n
        if r:
            following[d, c+1] -= value*r/n
            following[1, 1] -= value*r/n
    return {state: value for state, value in following.items() if value}


def core_value(vector):
    return sum((value*(1+(d >= 2))
                for (d, c), value in vector.items()), Q(0))-1


@lru_cache(maxsize=None)
def canonical_tree(adjacency):
    """Unrooted code: minimum sorted rooted code over all roots."""
    def encode(vertex, parent):
        return tuple(sorted(encode(child, vertex)
                            for child in adjacency[vertex] if child != parent))
    return min(encode(root, -1) for root in range(len(adjacency)))


@lru_cache(maxsize=None)
def adjacency_from_code(code):
    rows = []
    def visit(subtree, parent):
        vertex = len(rows)
        rows.append([])
        if parent is not None:
            rows[vertex].append(parent)
            rows[parent].append(vertex)
        for child in subtree:
            visit(child, vertex)
    visit(code, None)
    return tuple(tuple(sorted(row)) for row in rows)


@lru_cache(maxsize=None)
def attach_leaf(code, target):
    rows = [list(row) for row in adjacency_from_code(code)]
    rows[target].append(len(rows))
    rows.append([target])
    return canonical_tree(tuple(tuple(row) for row in rows))


@lru_cache(maxsize=None)
def original_transitions(code):
    """Independent enumeration of the actual two-stage choices."""
    adjacency = adjacency_from_code(code)
    n = len(adjacency)
    outgoing = defaultdict(Q)
    for neighbors in adjacency:
        probability = Q(1, n*len(neighbors))
        for target in neighbors:
            outgoing[attach_leaf(code, target)] += probability
    assert sum(outgoing.values(), Q(0)) == 1
    return tuple(outgoing.items())


def colored_stock(adjacency):
    """Average P_2 times stocks over the two equally likely bipartitions."""
    degrees = tuple(map(len, adjacency))
    signs = [0]*len(adjacency)
    signs[0] = 1
    stack = [0]
    while stack:
        vertex = stack.pop()
        for neighbor in adjacency[vertex]:
            if not signs[neighbor]:
                signs[neighbor] = -signs[vertex]
                stack.append(neighbor)
    result = defaultdict(Q)
    product_average = Q(0)
    core_average = Q(0)
    cores = sum(d >= 2 for d in degrees)
    for flip in (1, -1):
        coloring = [flip*sign for sign in signs]
        if any(sign == -1 and degree >= 3
               for sign, degree in zip(coloring, degrees)):
            continue
        product = 1
        for sign, degree in zip(coloring, degrees):
            product *= (comb(degree+1, 2) if sign == 1
                        else (-1 if degree == 2 else 1))
        weighted = Q(product, 2)
        product_average += weighted
        core_average += weighted*cores
        for vertex, (sign, degree) in enumerate(zip(coloring, degrees)):
            if sign == 1:
                c = sum(degrees[neighbor] == 2
                        for neighbor in adjacency[vertex])
                result[degree, c] += weighted
    return result, product_average, core_average


def first_defect_coefficients(adjacency):
    """Compare the first derivative using full polynomials and defect factors."""
    degrees = tuple(map(len, adjacency))
    signs = [0]*len(adjacency)
    signs[0] = 1
    stack = [0]
    while stack:
        vertex = stack.pop()
        for neighbor in adjacency[vertex]:
            if not signs[neighbor]:
                signs[neighbor] = -signs[vertex]
                stack.append(neighbor)
    cores = sum(d >= 2 for d in degrees)
    answer = {"direct": Q(0), "zero": Q(0), "one": Q(0),
              "colorings": 0, "higher_defects": 0, "max_defects": 0}
    for flip in (1, -1):
        coloring = [flip*sign for sign in signs]
        defects = sum(sign == -1 and degree >= 3
                      for sign, degree in zip(coloring, degrees))
        polynomial = [Q(1)]
        q0 = Q(1)
        logarithmic_derivative = Q(0)
        for sign, degree in zip(coloring, degrees):
            for j in range(1, degree):
                following = [Q(0)]*(len(polynomial)+1)
                for k, coefficient in enumerate(polynomial):
                    following[k] += coefficient
                    following[k+1] += coefficient*Q(sign, j)
                polynomial = following
                if sign == -1 and j == 2:
                    continue
                q0 *= 1+Q(2*sign, j)
                logarithmic_derivative += Q(sign, j+2*sign)
        direct = sum((k*coefficient*2**(k-1)
                      for k, coefficient in enumerate(polynomial) if k), Q(0))
        if defects == 0:
            reduced = q0*logarithmic_derivative
            answer["zero"] += Q(cores, 2)*reduced
        elif defects == 1:
            reduced = -q0/2
            answer["one"] += Q(cores, 2)*reduced
        else:
            reduced = Q(0)
            answer["higher_defects"] += 1
        assert direct == reduced, "First derivative defect identity mismatch"
        answer["direct"] += Q(cores, 2)*direct
        answer["colorings"] += 1
        answer["max_defects"] = max(answer["max_defects"], defects)
    return answer


def series_add(a, b, size):
    return [(a[k] if k < len(a) else Q(0))
            +(b[k] if k < len(b) else Q(0)) for k in range(size)]


def series_scale(a, multiplier):
    return [multiplier*x for x in a]


def series_product(a, b, size):
    out = [Q(0)]*size
    for i, x in enumerate(a[:size]):
        for j, y in enumerate(b[:size-i]):
            out[i+j] += x*y
    return out


def series_inverse(a, size):
    if not a or not a[0]:
        raise ValueError("Nonzero constant coefficient required")
    out = [Q(1)/a[0]]+[Q(0)]*(size-1)
    for k in range(1, size):
        out[k] = -sum((a[j]*out[k-j]
                       for j in range(1, min(k, len(a)-1)+1)), Q(0))/a[0]
    return out


@lru_cache(maxsize=None)
def a_power_r(order, d, c):
    """A^order r by backward recursion."""
    if order == 0:
        return Q(d-c, d)
    b, r = rates(d, c)
    here = a_power_r(order-1, d, c)
    answer = b*(a_power_r(order-1, d+1, c)-here)
    if r:
        answer -= r*(a_power_r(order-1, d, c+1)-here)
    return answer


@lru_cache(maxsize=None)
def g_power_w(order, d, c):
    """G^order w, w(d,c)=1+1_{d>=2}."""
    if order == 0:
        return Q(1+(d >= 2))
    b, r = rates(d, c)
    here = g_power_w(order-1, d, c)
    answer = b*(g_power_w(order-1, d+1, c)-here)
    if r:
        answer -= r*(g_power_w(order-1, d, c+1)-here
                       +g_power_w(order-1, 1, 1))
    return answer


def verify_resolvent_jet(order):
    """Compare the scalar identity coefficientwise in x=1/s."""
    size = order+2
    root = [Q(0)]+[a_power_r(k, 1, 0) for k in range(order+1)]
    pending = [Q(0)]+[a_power_r(k, 1, 1) for k in range(order+1)]
    inv_a = series_inverse([Q(1), Q(3, 2)], size)
    inv_two = series_inverse([Q(1), Q(2)], size)
    first = series_product([Q(0), Q(0), Q(3), Q(3)], inv_a, size)
    first = series_product(first, inv_two, size)
    second = series_product(root, [Q(0), Q(1), Q(3)], size)
    second = series_product(second, inv_a, size)
    second = series_product(
        second, series_inverse(series_add([Q(1)], pending, size), size), size)
    rhs = series_add(first, series_scale(second, -1), size)
    lhs = [Q(0)]+[g_power_w(k, 1, 0)-(1 if k == 0 else 0)
                  for k in range(order+1)]
    assert lhs == rhs, "Scalar resolvent expansion mismatch"
    newborn = [Q(0)]+[a_power_r(k, 2, 1) for k in range(order+1)]
    pending_rhs = series_product(newborn, [Q(0), Q(3, 2)], size)
    pending_rhs = series_product(pending_rhs, inv_a, size)
    assert pending == pending_rhs, "Pending activation mismatch"
    return {"orders_checked": order,
            "scalar_laplace_coefficients": [str(x) for x in lhs[1:]]}


def decimal_display(value, precision=22):
    with localcontext() as ctx:
        ctx.prec = precision
        return str(Decimal(value.numerator)/Decimal(value.denominator))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-population", type=int, default=60)
    parser.add_argument("--tree-cutoff", type=int, default=11)
    parser.add_argument("--jet-order", type=int, default=12)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run without -O or PYTHONOPTIMIZE")
    if not 2 <= args.tree_cutoff <= args.max_population:
        parser.error("Require 2 <= tree-cutoff <= max-population")
    if args.jet_order < 1:
        parser.error("jet-order must be positive")
    edge = canonical_tree(((1,), (0,)))
    distribution = {edge: Q(1)}
    vector = {(1, 0): Q(1)}
    checks = Counter()
    tree_rows, coefficient_rows = [], []
    for n in range(2, args.max_population+1):
        norm = sum((abs(value) for value in vector.values()), Q(0))
        assert norm <= Q(n*(n+1)*(n+2), 24)
        checks["exact_stock_norm_bound"] += 1
        for d, c in vector:
            assert 1 <= d <= n-1 and 0 <= c <= d
            b, r = rates(d, c)
            assert 0 <= r <= 1 and 1-(b-r)/n >= 0
            checks["reachable_stock_row_bounds"] += 1
        value = core_value(vector)
        if n <= args.tree_cutoff:
            assert sum(distribution.values(), Q(0)) == 1
            checks["original_distribution_normalization"] += 1
            exact = defaultdict(Q)
            product_total = core_total = Q(0)
            derivative_totals = {"direct": Q(0), "zero": Q(0), "one": Q(0)}
            max_defects = 0
            for code, probability in distribution.items():
                adjacency = adjacency_from_code(code)
                stocks, product, core = colored_stock(adjacency)
                product_total += probability*product
                core_total += probability*core
                for state, weight in stocks.items():
                    exact[state] += probability*weight
                defect = first_defect_coefficients(adjacency)
                for name in derivative_totals:
                    derivative_totals[name] += probability*defect[name]
                checks["first_derivative_defect_identities"] += defect["colorings"]
                checks["higher_defect_first_derivative_vanishings"] += defect["higher_defects"]
                max_defects = max(max_defects, defect["max_defects"])
                checks["unlabelled_tree_shapes_enumerated"] += 1
            exact = {state: weight for state, weight in exact.items() if weight}
            assert exact == vector, f"Whole stock-vector mismatch at n={n}"
            assert product_total == 1
            assert core_total == value
            assert derivative_totals["direct"] == (
                derivative_totals["zero"]+derivative_totals["one"])
            checks["first_derivative_two_layer_sum"] += 1
            checks["whole_signed_stock_vector_equalities"] += 1
            checks["whole_product_normalizations"] += 1
            checks["core_projection_equalities"] += 1
            tree_rows.append({"population": n,
                              "unlabelled_trees": len(distribution),
                              "nonzero_stocks": len(vector),
                              "a_n_at_2": str(value),
                              "first_derivative_at_2": str(derivative_totals["direct"]),
                              "zero_defect_derivative_contribution": str(derivative_totals["zero"]),
                              "one_defect_derivative_contribution": str(derivative_totals["one"]),
                              "max_negative_high_degree_vertices": max_defects})
            if n < args.tree_cutoff:
                following = defaultdict(Q)
                for code, probability in distribution.items():
                    for child, conditional in original_transitions(code):
                        following[child] += probability*conditional
                distribution = dict(following)
        if n <= 12 or n % 10 == 0 or n == args.max_population:
            coefficient_rows.append({
                "population": n, "nonzero_stocks": len(vector),
                "a_n_at_2": str(value),
                "decimal_display_only": decimal_display(value),
                "numerator_bits": abs(value.numerator).bit_length(),
                "denominator_bits": value.denominator.bit_length()})
        if n < args.max_population:
            vector = stock_step(vector, n)
    jet = verify_resolvent_jet(args.jet_order)
    checks["scalar_resolvent_jet_coefficients"] = args.jet_order+2
    checks["pending_activation_jet_coefficients"] = args.jet_order+2
    report = {
        "status": "PASS",
        "model": "Original free friend tree, signed integer tilt z=2",
        "max_population": args.max_population,
        "original_tree_cutoff": args.tree_cutoff,
        "checks_by_category": dict(checks),
        "tree_comparison": tree_rows,
        "stock_coefficients": coefficient_rows,
        "resolvent_expansion": jet,
        "scope": (
            "Exact finite-population rational checks and formal resolvent jets. "
            "The all-population closure and analytic half-plane formula use "
            "the accompanying proof. No estimate or arithmetic classification "
            "of the original exponent mu is asserted.")}
    serialized = json.dumps(report, indent=2)+"\n"
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(serialized)
    print(serialized, end="")


if __name__ == "__main__":
    main()
