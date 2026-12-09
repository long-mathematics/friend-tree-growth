"""Exact rational reciprocal-series certificates for fixed core geometries.

The phase ends at the next promotion.  Every leaf gain at every physical
degree is retained.  This is a local resolvent calculation, not a value of
the complete friend-tree trigger or its critical exponent.

No dependencies beyond Python's standard library are used.
"""
from collections import defaultdict
from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING
from fractions import Fraction as Q
from itertools import product
from math import comb
from pathlib import Path
import json
import time


def indices(k, total):
    if k == 1:
        yield (total,)
    else:
        for first in range(total + 1):
            for rest in indices(k - 1, total - first):
                yield (first,) + rest


def shift(alpha, coordinate, increment=1):
    result = list(alpha)
    result[coordinate] += increment
    return tuple(result)


def power(x, alpha):
    result = Q(1)
    for xx, aa in zip(x, alpha):
        result *= xx ** aa
    return result


def binomial_coefficient(m, r):
    if m == 0:
        return Q(int(r == 0))
    return Q((-1) ** r * comb(m + r - 1, r))


def geometry(edges, root=0):
    """Return core degrees, including the single exterior root slot."""
    k = 1 + max((max(edge) for edge in edges), default=-1)
    k = max(k, root + 1)
    assert len(edges) == k - 1
    adjacency = [set() for _ in range(k)]
    for i, j in edges:
        assert i != j and j not in adjacency[i]
        adjacency[i].add(j)
        adjacency[j].add(i)
    reached = {root}
    pending = [root]
    while pending:
        i = pending.pop()
        for j in adjacency[i] - reached:
            reached.add(j)
            pending.append(j)
    assert len(reached) == k
    c = tuple(len(neighbors) + int(i == root)
              for i, neighbors in enumerate(adjacency))
    arrows = tuple((i, j) for i in range(k) for j in sorted(adjacency[i]))
    return c, arrows


def action(lam, c, arrows, root, alpha, order):
    """A polynomial matching (lambda-M)x^alpha through total degree order.

    The additional degree-order+1 and degree-order+2 terms are retained
    explicitly.  The exact analytic remainder is bounded separately.
    """
    k = len(c)
    out = defaultdict(Q)
    out[alpha] += lam + k
    rmax = order - sum(alpha) + 1
    assert rmax >= 1
    for i, m in enumerate(alpha):
        if not m:
            continue
        for r in range(1, rmax + 1):
            term = binomial_coefficient(m, r)
            out[shift(alpha, i, r - 1)] -= term
            out[shift(alpha, i, r)] += c[i] * term
    out[shift(alpha, root)] -= 1
    for i, j in arrows:
        m = alpha[j]
        for r in range(rmax + 1 if m else 1):
            out[shift(shift(alpha, i), j, r)] -= binomial_coefficient(m, r)
    return {key: value for key, value in out.items() if value}


def coefficients(lam, c, arrows, root, order, rhs):
    k = len(c)
    accumulated = defaultdict(Q)
    coeff = {}
    for total in range(order + 1):
        for alpha in indices(k, total):
            value = (rhs.get(alpha, Q(0)) - accumulated[alpha]) / (lam + k + total)
            coeff[alpha] = value
            if value:
                terms = action(lam, c, arrows, root, alpha, order)
                assert terms[alpha] == lam + k + total
                assert all(sum(beta) >= total for beta in terms)
                for beta, rate in terms.items():
                    accumulated[beta] += value * rate
    for beta, value in rhs.items():
        accumulated[beta] -= value
    assert all(value == 0 for beta, value in accumulated.items()
               if sum(beta) <= order)
    residual = {beta: value for beta, value in accumulated.items() if value}
    return coeff, residual


def residual_bound(c, arrows, order, coeff, residual, degrees):
    x = tuple(Q(1, degree) for degree in degrees)
    result = sum(abs(value) * power(x, alpha)
                 for alpha, value in residual.items())
    for alpha, value in coeff.items():
        if not value:
            continue
        rmax = order - sum(alpha) + 1
        base = abs(value) * power(x, alpha)
        for i, m in enumerate(alpha):
            if m:
                # |(1/x_i-c_i) remainder| <= C x_i^rmax.
                result += base * comb(m + rmax, rmax + 1) * x[i] ** rmax
        for i, j in arrows:
            m = alpha[j]
            if m:
                result += (base * x[i] * comb(m + rmax, rmax + 1)
                           * x[j] ** (rmax + 1))
    return result


def certify(lam, edges, degrees, order, source="root_promotion", root=0):
    lam = Q(lam)
    c, arrows = geometry(edges, root)
    k = len(c)
    assert len(degrees) == k and lam > 0 and order >= 1
    assert all(d >= max(2, ci) for d, ci in zip(degrees, c))
    zero = (0,) * k
    rhs = {zero: Q(1)}
    if source == "root_promotion":
        rhs[shift(zero, root)] = Q(-c[root])
    elif source != "discounted_lifetime":
        raise ValueError(source)
    coeff, residual = coefficients(lam, c, arrows, root, order, rhs)
    epsilon = residual_bound(c, arrows, order, coeff, residual, degrees)
    b = sum(Q(ci, di) for ci, di in zip(c, degrees))
    killing_lower = lam + k - b
    assert killing_lower > 0
    error = epsilon / killing_lower
    x = tuple(Q(1, degree) for degree in degrees)
    center = sum(value * power(x, alpha) for alpha, value in coeff.items())
    return center - error, center + error, {
        "center": center, "residual_bound": epsilon, "error": error,
        "killing_lower": killing_lower,
        "coefficient_count": len(coeff),
        "neumann_contraction": b / (lam + k),
        "coefficients": coeff,
    }


def decimal(value, precision=65, rounding=ROUND_FLOOR):
    with localcontext() as context:
        context.prec = precision
        context.rounding = rounding
        return str(Decimal(value.numerator) / Decimal(value.denominator))


def verify_operator_identity():
    """Check the exact M0-B identity at several rational points and scores."""
    checks = 0
    for edges in ((), ((0, 1),), ((0, 1), (0, 2)), ((0, 1), (1, 2))):
        c, arrows = geometry(edges)
        k = len(c)
        for add in product(range(3), repeat=k):
            d = tuple(max(2, ci) + a for ci, a in zip(c, add))
            lam = Q(373, 350)
            def f(dd):
                return sum(Q(i + 1, dd[i] + 1) for i in range(k))
            base = f(d)
            y = sum((d[i] - c[i]) * (f(shift(d, i)) - base) for i in range(k))
            direct = lam * base - y
            direct -= sum(Q(1, d[i]) * (f(shift(d, j)) - base)
                          for i, j in arrows)
            direct += sum(Q(d[i] - c[i], d[i]) for i in range(k)) * base
            split = (lam + k) * base - y - Q(1, d[0]) * base
            split -= sum(Q(1, d[i]) * f(shift(d, j)) for i, j in arrows)
            assert direct == split
            checks += 1
    return checks


def main():
    print(json.dumps({"operator_identity_checks": verify_operator_identity()}), flush=True)
    lam = Q(373, 350)  # s=99/175 and exterior mark a=1/2.
    results = []
    examples = (("two_core", ((0, 1),), (20, 20)),
                ("three_core_fork", ((0, 1), (0, 2)), (20, 20, 20)),
                ("three_core_path", ((0, 1), (1, 2)), (20, 20, 20)))
    for name, edges, degrees in examples:
        for order in (6, 10, 14, 18):
            start = time.perf_counter()
            low, high, proof = certify(lam, edges, degrees, order)
            row = {"geometry": name, "degrees": list(degrees), "order": order,
                   "lambda": str(lam), "source": "root_promotion",
                   "lower": decimal(low),
                   "upper": decimal(high, rounding=ROUND_CEILING),
                   "width": decimal(high - low, rounding=ROUND_CEILING),
                   "width_below_1e_minus_20": high - low < Q(1, 10**20),
                   "coefficient_count": proof["coefficient_count"],
                   "neumann_contraction": str(proof["neumann_contraction"]),
                   "seconds": time.perf_counter() - start}
            results.append(row)
            print(json.dumps(row), flush=True)
    Path(__file__).with_name("fixed_core_phase.json").write_text(json.dumps(results, indent=2) + "\n")


if __name__ == "__main__":
    main()
