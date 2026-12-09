"""Geometry-generic global residual certificates with all low-degree strips.

Requires the accompanying fixed_core_phase.py, and otherwise standardlib only.
All coefficient rounding is included in the exact final residual certificate.
The next promotion terminates this phase; this is not the full trigger.
"""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb
from pathlib import Path
from decimal import ROUND_CEILING
import json
import time

from fixed_core_phase import geometry, shift, power, indices, binomial_coefficient, decimal


def embedded_indices(k, high, total):
    if not high:
        if total == 0:
            yield (0,) * k
        return
    for small in indices(len(high), total):
        alpha = [0] * k
        for i, value in zip(high, small):
            alpha[i] = value
        yield tuple(alpha)


def local_action(lam, c, arrows, root, state, high, alpha, order):
    k = len(c)
    low = [i for i in range(k) if i not in high]
    out = defaultdict(Q)
    out[alpha] += lam + k + sum(state[i] - c[i] for i in low)
    if root in low:
        out[alpha] -= Q(1, state[root])
    else:
        out[shift(alpha, root)] -= 1
    rmax = order - sum(alpha) + 1
    for i in high:
        m = alpha[i]
        if m:
            for r in range(1, rmax + 1):
                term = binomial_coefficient(m, r)
                out[shift(alpha, i, r - 1)] -= term
                out[shift(alpha, i, r)] += c[i] * term
    for i, j in arrows:
        if j not in high:
            continue
        m = alpha[j]
        beta = shift(alpha, i) if i in high else alpha
        rate = Q(1) if i in high else Q(1, state[i])
        for r in range(rmax + 1 if m else 1):
            out[shift(beta, j, r)] -= rate * binomial_coefficient(m, r)
    return {key: value for key, value in out.items() if value}


def local_bound(c, arrows, state, high, order, cutoff, coeff, residual):
    k = len(c)
    x = tuple(Q(1, cutoff) if i in high else Q(1) for i in range(k))
    result = sum(abs(value) * power(x, alpha) for alpha, value in residual.items())
    for alpha, value in coeff.items():
        if not value:
            continue
        base = abs(value) * power(x, alpha)
        rmax = order - sum(alpha) + 1
        for j in high:
            m = alpha[j]
            if m:
                result += base * comb(m + rmax, rmax + 1) * x[j] ** rmax
        for i, j in arrows:
            if j not in high or not alpha[j]:
                continue
            rate = x[i] if i in high else Q(1, state[i])
            result += (base * rate * comb(alpha[j] + rmax, rmax + 1)
                       * x[j] ** (rmax + 1))
    return result


def certify_all(lam, edges, minimum, cutoff, order, source="root_promotion", root=0,
                decimal_places=70, rhs_factory=None, return_table=False):
    """Certify a phase resolvent at ``minimum`` and uniformly on its orthant.

    ``rhs_factory(state, high)`` can supply a different bounded payoff. It
    returns ``(polynomial, uniform_error)`` on that piece; indices refer to
    the original geometry's coordinates, and low-coordinate exponents are
    zero. The uniform payoff error is included in the final residual.
    A zero state entry denotes the region D_i>=cutoff, not physical degree0.
    With ``return_table=True``, the result also includes all piece polynomials.
    """
    lam = Q(lam)
    c, arrows = geometry(edges, root)
    k = len(c)
    minimum = tuple(minimum)
    assert all(max(2, ci) <= di < cutoff for ci, di in zip(c, minimum))
    assert lam > 0 and order >= 1 and decimal_places >= 10
    zero = (0,) * k
    scale = 10 ** decimal_places
    table = {}
    evaluated_boundaries = {}
    epsilon = Q(0)
    worst = None
    count = 0
    for high_count in range(k, -1, -1):
        for high_tuple in combinations(range(k), high_count):
            high = frozenset(high_tuple)
            low = tuple(i for i in range(k) if i not in high)
            alpha_order = [alpha for total in range(order + 1)
                           for alpha in embedded_indices(k, high_tuple, total)]
            for low_degrees in product(*(range(cutoff - 1, minimum[i] - 1, -1)
                                         for i in low)):
                state_list = [0] * k
                for i, d in zip(low, low_degrees):
                    state_list[i] = d
                state = tuple(state_list)
                rhs = defaultdict(Q)
                source_error = Q(0)
                if rhs_factory is not None:
                    polynomial, source_error = rhs_factory(state, high)
                    source_error = Q(source_error)
                    assert source_error >= 0
                    for alpha, value in polynomial.items():
                        assert len(alpha) == k and all(alpha[i] == 0 for i in low)
                        rhs[alpha] += Q(value)
                elif source == "root_promotion":
                    rhs[zero] = Q(1)
                    if root in high:
                        rhs[shift(zero, root)] -= c[root]
                    else:
                        rhs[zero] -= Q(c[root], state[root])
                elif source == "discounted_lifetime":
                    rhs[zero] = Q(1)
                else:
                    raise ValueError(source)
                for j in low:
                    nxt = shift(state, j)
                    if nxt[j] == cutoff:
                        key = shift(nxt, j, -cutoff)
                        cache_key = (key, j)
                        if cache_key not in evaluated_boundaries:
                            evaluated = defaultdict(Q)
                            for alpha, value in table[key].items():
                                evaluated[shift(alpha, j, -alpha[j])] += value / Q(cutoff) ** alpha[j]
                            evaluated_boundaries[cache_key] = dict(evaluated)
                        continuation = evaluated_boundaries[cache_key]
                    else:
                        continuation = table[nxt]
                    constant_rate = Q(state[j] - c[j])
                    constant_rate += sum(Q(1, state[i]) for i, jj in arrows
                                         if jj == j and i not in high)
                    for alpha, value in continuation.items():
                        rhs[alpha] += constant_rate * value
                        for i, jj in arrows:
                            if jj == j and i in high:
                                rhs[shift(alpha, i)] += value
                accumulated = defaultdict(Q)
                coeff = {}
                for alpha in alpha_order:
                    terms = local_action(lam, c, arrows, root, state, high, alpha, order)
                    diagonal = terms[alpha]
                    assert diagonal > 0
                    target = (rhs[alpha] - accumulated[alpha]) / diagonal
                    value = Q(round(target * scale), scale)
                    coeff[alpha] = value
                    if value:
                        for beta, rate in terms.items():
                            accumulated[beta] += value * rate
                for beta, value in rhs.items():
                    accumulated[beta] -= value
                residual = {beta: value for beta, value in accumulated.items() if value}
                bound = local_bound(c, arrows, state, high, order, cutoff, coeff, residual) + source_error
                if bound > epsilon:
                    epsilon, worst = bound, state
                table[state] = coeff
                count += len(coeff)
    killing_lower = lam + k - sum(Q(ci, di) for ci, di in zip(c, minimum))
    assert killing_lower > 0
    error = epsilon / killing_lower
    center = table[minimum][zero]
    proof = {
        "center": center, "residual_bound": epsilon, "error": error,
        "killing_lower": killing_lower, "coefficient_count": count,
        "piece_count": len(table), "worst_piece": worst,
        "rounded_decimal_places": decimal_places,
    }
    if return_table:
        proof["table"] = table
    return center - error, center + error, proof


def main():
    lam = Q(373, 350)
    results = []
    examples = (("two_core", ((0, 1),), (2, 2)),
                ("three_core_fork", ((0, 1), (0, 2)), (3, 2, 2)),
                ("three_core_path", ((0, 1), (1, 2)), (2, 2, 2)))
    for name, edges, minimum in examples:
        for order, cutoff in ((8, 12), (16, 20), (22, 24)):
            start = time.perf_counter()
            low, high, proof = certify_all(lam, edges, minimum, cutoff, order)
            row = {"geometry": name, "minimum_degrees": list(minimum),
                   "order": order, "cutoff": cutoff, "lambda": str(lam),
                   "source": "root_promotion", "lower": decimal(low),
                   "upper": decimal(high, rounding=ROUND_CEILING),
                   "width": decimal(high - low, rounding=ROUND_CEILING),
                   "width_below_1e_minus_20": high - low < Q(1, 10**20),
                   "coefficient_count": proof["coefficient_count"],
                   "piece_count": proof["piece_count"],
                   "worst_piece": proof["worst_piece"],
                   "seconds": time.perf_counter() - start}
            results.append(row)
            print(json.dumps(row), flush=True)
            Path(__file__).with_name("fixed_core_all_degrees.json").write_text(
                json.dumps(results, indent=2) + "\n")


if __name__ == "__main__":
    main()
