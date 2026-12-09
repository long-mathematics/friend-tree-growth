#!/usr/bin/env python3
"""Exact checks for signed acceleration of the actual newborn Mellin period.

Standard library only. Finite checks supplement the all-parameter proofs in
accelerated_mellin_continuation.tex; they do not prove irrationality of mu.
"""

from __future__ import annotations

import argparse
import json
from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial, gcd, lcm, prod
from pathlib import Path


def prime_divisors(n: int) -> list[int]:
    out = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            out.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        out.append(n)
    return out


def supported_part(n: int, q: int) -> int:
    out = 1
    for ell in prime_divisors(q):
        while n % ell == 0:
            n //= ell
            out *= ell
    return out


def valuation(n: int, ell: int) -> int:
    n = abs(n)
    assert n
    result = 0
    while n % ell == 0:
        n //= ell
        result += 1
    return result


def rising(x: F, n: int) -> F:
    return prod((x + j for j in range(n)), start=F(1))


def harmonic(n: int, a: F = F(0), power: int = 1) -> F:
    return sum((1 / (a + j) ** power for j in range(1, n + 1)), F(0))


@lru_cache(maxsize=None)
def coefficients(n: int, a: F) -> tuple[list[F], list[F], F, F]:
    c, d = [], []
    for k in range(n + 1):
        ck = F(comb(n, k) ** 2, factorial(n)) * rising(a + k + 1, n)
        dk = ck * (
            -sum((1 / (a + k + j) for j in range(1, n + 1)), F(0))
            + 2 * harmonic(k)
            - 2 * harmonic(n - k)
        )
        c.append(ck)
        d.append(dk)
    an = sum(c, F(0))
    bn = sum(
        (c[k] * harmonic(k, a, 2) + d[k] * harmonic(k, a)
         for k in range(n + 1)),
        F(0),
    )
    return c, d, an, bn


def direct_r(n: int, a: F, t: int) -> F:
    return F(factorial(n) * prod(t - j for j in range(1, n + 1))) / rising(
        a + t, n + 1
    ) ** 2


def recurrence_data(n: int, a: F | int):
    h = lambda j: 2 * a * a + 6 * a * j + 5 * j * j
    x, w = n * (n + 1), 2 * n + 1
    pp = (n + 1) ** 2 * (a + n + 1) ** 2 * h(n)
    pm = -n * n * (a + n) ** 2 * h(n + 1)
    p0 = (
        4 * w * a ** 5 + 14 * w * w * a ** 4
        + 16 * w * (5 * x + 1) * a ** 3
        + 2 * (117 * x * x + 41 * x + 3) * a * a
        + 2 * x * w * (44 * x + 9) * a
        + 5 * x * x * (11 * x + 3)
    )
    u2 = (a + n) ** 2 * h(n + 1)
    u0 = (n + 1) ** 4 * h(n) - p0 - (a + n) ** 4 * h(n + 1)
    # V=(n+1)Sigma has polynomial coefficients; no division is used.
    v0 = (n + 1) * u0
    v1 = (5 * n * n + 4 * a * n + 2 * n + 2 * a) * u2 - p0
    v2 = (n + 1) * u2
    return pp, p0, pm, u2, (v0, v1, v2)


def cleared_telescoper(n: int, a: int, t: int) -> int:
    pp, p0, _, u2, (v0, v1, v2) = recurrence_data(n, a)
    v = lambda u: v0 + v1 * u + v2 * u * u
    denominator = (t - n) * (t + a + n + 1) ** 2
    left = t * (t + a) ** 2 * v(t + 1) - denominator * v(t)
    right = (n + 1) * (
        pp * (n + 1) * (t - n - 1) * (t - n)
        + p0 * denominator
        - n * u2 * (t + a + n) ** 2 * (t + a + n + 1) ** 2
    )
    return left - right


def decimal_string(x: F) -> str:
    with localcontext() as context:
        context.prec = 24
        return str(Decimal(x.numerator) / Decimal(x.denominator))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    counts: Counter[str] = Counter()
    parameters = {F(0), F(36, 23), F(313, 200), F(3133, 2000)}
    parameters.update(
        F(r, q)
        for q in range(1, 12)
        for r in range(1, 3 * q + 1)
        if gcd(r, q) == 1
    )
    for a in sorted(parameters):
        r0, q = a.numerator, a.denominator
        for n in range(9):
            c, d, an, bn = coefficients(n, a)
            assert an > 0
            assert sum(d, F(0)) == 0
            counts["simple_pole_cancellation"] += 1

            fn = q ** n * supported_part(factorial(n), q)
            lam = lcm(*range(1, n + 1))
            ln = lcm(*(r0 + q * j for j in range(1, n + 1)))
            tn = lcm(lam, ln)
            dn = fn * tn * tn
            assert lcm(*(value.denominator for value in c)) == fn
            counts["exact_individual_c_lcd"] += 1
            assert tn == supported_part(lam, q) * ln
            counts["progression_lcm_factorization"] += 1
            for ck, dk in zip(c, d):
                assert (fn * ck).denominator == 1
                assert (fn * lam * dk).denominator == 1
                counts["coefficient_clearing"] += 2
            assert (dn * an).denominator == 1
            assert (dn * bn).denominator == 1
            assert (q * dn * (an - a * bn)).denominator == 1
            counts["summed_form_clearing"] += 3

            if n >= 1:
                pp, p0, pm, _, _ = recurrence_data(n, a)
                _, _, prev_a, prev_b = coefficients(n - 1, a)
                _, _, next_a, next_b = coefficients(n + 1, a)
                assert pp * next_a - p0 * an + pm * prev_a == 0
                assert pp * next_b - p0 * bn + pm * prev_b == 0
                counts["rational_recurrences"] += 2

            for t in sorted({1, 2, 3, n + 1, n + 3, 2 * n + 5}):
                rhs = (-1) ** n * sum(
                    (c[k] / (t + a + k) ** 2 + d[k] / (t + a + k)
                     for k in range(n + 1)),
                    F(0),
                )
                assert direct_r(n, a, t) == rhs
                counts["partial_fraction_identity"] += 1
                if t <= n:
                    assert rhs == 0
                else:
                    assert rhs > 0
                counts["remainder_term_sign"] += 1

            for limit in sorted({1, n + 1, n + 4}):
                finite_sum = sum(
                    (direct_r(n, a, t) for t in range(1, limit + 1)), F(0)
                )
                endpoint = sum(
                    (
                        c[k] * (harmonic(limit + k, a, 2) - harmonic(limit, a, 2))
                        + d[k] * (harmonic(limit + k, a) - harmonic(limit, a))
                        for k in range(n + 1)
                    ),
                    F(0),
                )
                assert finite_sum == (-1) ** n * (
                    an * harmonic(limit, a, 2) - bn + endpoint
                )
                counts["finite_endpoint_identity"] += 1

    # Universal polynomial certificate, not an arbitrary finite sample:
    # the displayed cleared identity has degree at most 8 in a, 10 in n,
    # and 5 in t. Vanishing at this full tensor grid proves it identically
    # by repeated univariate interpolation over Q.
    for a in range(9):
        for n in range(11):
            for t in range(6):
                assert cleared_telescoper(n, a, t) == 0
                counts["universal_telescoper_interpolation_certificate"] += 1

    for ell, exponent, m in [
        (3, 1, 1), (3, 1, 2), (3, 2, 2), (3, 3, 3),
        (5, 1, 1), (5, 2, 1), (7, 1, 1), (11, 1, 1), (23, 1, 1),
    ]:
        q = ell ** exponent
        n = ell ** m
        for r0 in [1, q + 1, 2 * q - 1]:
            a = F(r0, q)
            _, _, an, _ = coefficients(n, a)
            actual_v = valuation(an.numerator, ell) - valuation(an.denominator, ell)
            assert actual_v == -n * exponent - valuation(factorial(n), ell)
            assert an.denominator == q ** n * supported_part(factorial(n), q)
            counts["primitive_prime_power_subsequence"] += 2

    _, _, first_a, first_b = coefficients(1, F(36, 23))
    assert first_a == F(141, 23)
    assert first_b == F(10205, 3481)
    counts["first_actual_row_example"] += 2

    # Negative controls: changing the simple-pole sign destroys the identity;
    # dropping the denominator-q factor destroys the exact c coefficient LCD.
    a = F(36, 23)
    c, d, _, _ = coefficients(3, a)
    wrong = (-1) ** 3 * sum(
        (c[k] / (5 + a + k) ** 2 - d[k] / (5 + a + k)
         for k in range(4)), F(0)
    )
    assert wrong != direct_r(3, a, 5)
    fn = 23 ** 3 * supported_part(factorial(3), 23)
    assert ((fn // 23) * c[0]).denominator != 1
    counts["negative_controls"] += 2

    samples = []
    for n in [1, 2, 4, 8, 16]:
        a = F(36, 23)
        _, _, an, bn = coefficients(n, a)
        center = 1 - a * bn / an
        error = a * (a + 2) / ((a + 1) ** 2 * an * 11 ** n)
        lower, upper = ((center - error, center) if n % 2 == 0
                        else (center, center + error))
        samples.append({
            "s": "13/23",
            "n": n,
            "rational_lower": str(lower),
            "rational_upper": str(upper),
            "lower_decimal": decimal_string(lower),
            "upper_decimal": decimal_string(upper),
            "certified_width": decimal_string(error),
            "A_denominator": str(an.denominator),
            "joint_coefficient_denominator_bits": lcm(
                an.denominator, bn.denominator
            ).bit_length(),
        })

    result = {
        "status": "PASS",
        "rational_parameters_checked": len(parameters),
        "counts": dict(counts),
        "total_exact_checks": sum(counts.values()),
        "actual_row_enclosures": samples,
        "all_assertions_exact": True,
        "telescoper_certificate_degree_bounds": {"a": 8, "n": 10, "t": 5},
        "telescoper_certificate_is_universal": True,
        "scope": "Exact accelerated local Mellin forms; no irrationality claim for mu.",
    }
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(result, indent=2) + "\n")
    concise = dict(result)
    concise["actual_row_enclosures"] = [
        {key: value for key, value in sample.items()
         if not key.startswith("rational_")}
        for sample in samples
    ]
    print(json.dumps(concise, indent=2))


if __name__ == "__main__":
    main()
