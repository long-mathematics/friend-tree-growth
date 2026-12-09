#!/usr/bin/env python3
"""Exact audits for growth_arithmetic.tex; no exponent estimate is claimed.

Run next to core_clock_kernel.py with Python 3.10 or later.  Only standard
library arithmetic is used.  The finite compressed histories are enumerated
independently of that module's one_core_ring routine, using its CoreState
representation and allocation iterator.  All comparisons are exact.

Checks:
  * the arithmetic-progression factorial/lcm cancellation;
  * binomial divisibility and the lower bound on the lcm clearing factor;
  * full and one-permanent-stub compressed history denominators;
  * nonnegative integral cleared coefficients, heights, rational separation;
  * the resultant separation inequality at sqrt(2), using exact quadratic
    arithmetic, including small Pell residuals.

These are finite checks of formulas and edge cases.  The general proofs are
in the accompanying LaTeX fragment.  In particular the script does not
prove a spectral gap or irrationality of the friend-tree exponent.
"""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as F
from math import comb, factorial, gcd, lcm, prod
import json

from core_clock_kernel import CoreState, allocations, burst_weight


def lcm_upto(bound: int) -> int:
    return lcm(*range(1, bound + 1))


def poly_add(a: list[int], b: list[int]) -> list[int]:
    out = [0] * max(len(a), len(b))
    for i, x in enumerate(a):
        out[i] += x
    for i, x in enumerate(b):
        out[i] += x
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def poly_mul(a: list[int], b: list[int]) -> list[int]:
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def poly_eval(a: list[int], x: F) -> F:
    value = F()
    for coefficient in reversed(a):
        value = value * x + coefficient
    return value


def linear_product(factors: Counter[int], scale: int = 1) -> list[int]:
    answer = [scale]
    for j, count in sorted(factors.items()):
        assert count >= 0
        for _ in range(count):
            answer = poly_mul(answer, [j, 1])
    return answer


@dataclass
class History:
    state: CoreState
    constant: F
    holding: Counter[int]
    births: int


def finite_histories(seed: CoreState, rings: int, births_cut: int) -> list[History]:
    """Every retained history has exactly `rings` attempted core rings.

    All orderings inside a complete Yule leaf burst are summed before the
    next core choice.  Leaf and core births count against births_cut;
    the one inert outward choice is a null event and still counts as a ring.
    """
    assert sum(seed.stubs) in (0, 1)
    rows = [History(seed, F(1), Counter(), 0)]
    for _ in range(rings):
        following: list[History] = []
        for old in rows:
            state = old.state
            population = state.k + sum(state.leaves)
            remaining = births_cut - old.births
            for extra in range(remaining + 1):
                for added in allocations(state.leaves, extra):
                    coefficient = factorial(extra)
                    for leaves, gain in zip(state.leaves, added):
                        if leaves:
                            coefficient *= comb(leaves + gain - 1, gain)
                        else:
                            assert gain == 0
                    middle = state.with_leaves(tuple(x + y for x, y in
                                                     zip(state.leaves, added)))
                    holding = old.holding.copy()
                    holding.update(range(population, population + extra + 1))
                    neighbors = middle.neighbors()
                    for source, degree in enumerate(middle.degrees()):
                        base = old.constant * F(coefficient, degree)
                        if extra < remaining:
                            if middle.leaves[source]:
                                following.append(History(
                                    middle.promote(source),
                                    base * middle.leaves[source],
                                    holding.copy(), old.births + extra + 1))
                            for target in neighbors[source]:
                                following.append(History(
                                    middle.add_leaf(target), base,
                                    holding.copy(), old.births + extra + 1))
                        if middle.stubs[source]:
                            following.append(History(
                                middle, base * middle.stubs[source],
                                holding.copy(), old.births + extra))
        rows = following
    return rows


def common_denominator(n: int, births_cut: int, rings: int, inert: bool):
    scale = lcm_upto(n + births_cut) ** rings
    if inert:
        factors = Counter({j: rings for j in range(n, n + births_cut + 1)})
    else:
        factors = Counter({j: 1 for j in range(n, n + births_cut)})
    return scale, factors, linear_product(factors, scale)


def history_value(history: History, x: F) -> F:
    return history.constant / prod((x + j) ** count
                                   for j, count in history.holding.items())


def sign_sqrt2(a: F, b: F) -> int:
    """Sign of a+b*sqrt(2), using rational operations and integer comparisons."""
    if b == 0:
        return (a > 0) - (a < 0)
    if a == 0:
        return (b > 0) - (b < 0)
    if a > 0 and b > 0:
        return 1
    if a < 0 and b < 0:
        return -1
    comparison = (a * a > 2 * b * b) - (a * a < 2 * b * b)
    return comparison if a > 0 else -comparison


def eval_sqrt2(coefficients: list[int]) -> tuple[F, F]:
    return (F(sum(c * 2 ** (i // 2) for i, c in enumerate(coefficients) if i % 2 == 0)),
            F(sum(c * 2 ** (i // 2) for i, c in enumerate(coefficients) if i % 2 == 1)))


def assert_sqrt2_separation(poly: list[int], degree_bound: int, height_bound: int):
    """Check |P(sqrt(2))| >= [(degree_bound+1)H]^-1 2^-degree_bound."""
    a, b = eval_sqrt2(poly)
    resultant = a * a - 2 * b * b
    assert resultant.denominator == 1
    assert resultant != 0
    assert abs(resultant) >= 1
    sign = sign_sqrt2(a, b)
    lower = F(1, (degree_bound + 1) * height_bound * 2 ** degree_bound)
    assert sign_sqrt2(sign * a - lower, sign * b) >= 0


def run_checks() -> dict[str, object]:
    progression_checks = 0
    for d in range(1, 6):
        for p in range(7):
            if gcd(p, d) != 1:
                continue
            for n in range(2, 7):
                for extra in range(7):
                    bound = d * (n + extra) + p
                    clearing = lcm_upto(bound)
                    weight = F(factorial(extra) * d ** (extra + 1),
                               prod(d * (n + v) + p for v in range(extra + 1)))
                    assert (weight * clearing).denominator == 1
                    for degree in range(1, n + extra + 1):
                        assert (weight * clearing ** 2 / degree).denominator == 1
                    progression_checks += 1

    binomial_checks = 0
    for bound in range(1, 101):
        clearing = lcm_upto(bound)
        for j in range(bound + 1):
            assert clearing % comb(bound, j) == 0
            binomial_checks += 1
        assert clearing * (bound + 1) >= 2 ** bound
    # Exact exponentiated form of the quadratic-growth lower bound.
    for generation in range(1, 26):
        clearing = lcm_upto(generation) ** (2 * generation)
        assert (clearing * (generation + 1) ** (2 * generation)
                >= 2 ** (2 * generation ** 2))

    seeds = [CoreState((), (2,)), CoreState(((0, 1),), (1, 1)),
             CoreState((), (1,), (1,))]
    table = []
    history_checks = rational_checks = polynomial_checks = 0
    for seed in seeds:
        inert = bool(sum(seed.stubs))
        n = seed.k + sum(seed.leaves)
        for rings in (1, 2):
            for births_cut in (1, 2, 3, 4):
                histories = finite_histories(seed, rings, births_cut)
                scale, factors, denominator = common_denominator(n, births_cut, rings, inert)
                numerator = [0]
                for history in histories:
                    for population, multiplicity in history.holding.items():
                        assert multiplicity <= factors[population]
                    constant = scale * history.constant
                    assert constant.denominator == 1
                    missing = factors.copy()
                    missing.subtract(history.holding)
                    term = linear_product(missing, int(constant))
                    assert all(coefficient >= 0 for coefficient in term)
                    numerator = poly_add(numerator, term)
                    history_checks += 1
                value1 = sum((history_value(h, F(1)) for h in histories), F())
                d1, a1 = sum(denominator), sum(numerator)
                assert value1 == F(a1, d1)
                assert 0 <= a1 <= d1
                assert max(numerator) <= d1
                assert len(numerator) <= len(denominator)
                residual_poly = poly_add(poly_mul([36, 12], denominator),
                                         [-x for x in numerator])
                nu = len(denominator) - 1
                assert len(residual_poly) - 1 <= nu + 1
                assert max(map(abs, residual_poly)) <= 49 * d1
                assert_sqrt2_separation(residual_poly, nu + 1, 49 * d1)
                for candidate in (F(0), F(1, 2), F(13, 23), F(7, 5)):
                    p, d = candidate.numerator, candidate.denominator
                    clearing = lcm_upto(d * (n + births_cut) + p) ** (2 * rings)
                    value = sum((history_value(h, candidate) for h in histories), F())
                    assert value == poly_eval(numerator, candidate) / poly_eval(denominator, candidate)
                    assert (clearing * value).denominator == 1
                    for history in histories:
                        assert (clearing * history_value(history, candidate)).denominator == 1
                    residual = 1 - value / (12 * (candidate + 3))
                    if residual:
                        assert abs(residual) >= F(1, 12 * (p + 3 * d) * clearing)
                    rational_checks += 1
                table.append({"inert": inert, "initial_population": n,
                              "rings": rings, "birth_cut": births_cut,
                              "histories": len(histories), "mass_at_s_1": str(value1),
                              "denominator_degree": nu})
                polynomial_checks += 1

    # Small values exercise resultant separation close to zero: (3-2sqrt(2))^j.
    a, b = 1, 0
    for _ in range(1, 21):
        a, b = 3 * a - 4 * b, -2 * a + 3 * b
        assert a * a - 2 * b * b == 1
        assert sign_sqrt2(F(a), F(b)) > 0
        assert_sqrt2_separation([a, b], 1, max(abs(a), abs(b)))

    # Cross-check symbolic one-ring sums against the supplied independent
    # numerical-rational burst implementation, including zero Yule families.
    burst_comparisons = 0
    for leaves in ((2,), (1, 1), (1, 0, 2)):
        for extra in range(5):
            for added in allocations(leaves, extra):
                coefficient = factorial(extra) * prod(
                    comb(l + m - 1, m) if l else 1 for l, m in zip(leaves, added))
                alpha = F(len(leaves)) + F(13, 23)
                expected = F(coefficient) / prod(alpha + sum(leaves) + j
                                                for j in range(extra + 1))
                assert expected == burst_weight(leaves, added, alpha)
                burst_comparisons += 1

    return {"status": "PASS", "arithmetic_progression_cases": progression_checks,
            "binomial_divisibility_cases": binomial_checks,
            "compressed_history_checks": history_checks,
            "polynomial_height_cases": polynomial_checks,
            "rational_separation_cases": rational_checks,
            "pell_resultant_cases": 20, "burst_formula_comparisons": burst_comparisons,
            "finite_history_table": table,
            "scope": "Exact finite arithmetic checks, not an exponent or irrationality certificate."}


if __name__ == "__main__":
    print(json.dumps(run_checks(), indent=2))
