#!/usr/bin/env python3
"""Exact checks for mellin_exceptional_locus.tex.

Dependencies: Python 3.9+ and SymPy. No numerical integration, floating-point
root fitting, or external data is used for any mathematical assertion checked.
The reported decimal is informational; the bracket comparison uses rationals.

Run from any directory:
    python3 check_mellin_exceptional_locus.py --output /path/report.json

Finite monomial checks supplement the induction in the note; they do not
replace its proof for all degrees. The symbolic identities, polynomial gcds,
and rational interval comparisons in the report are exact.
"""

from __future__ import annotations

import argparse
import json
import platform
from decimal import Decimal, localcontext
from pathlib import Path

try:
    import sympy as sp
except ImportError as exc:
    raise SystemExit("This checker requires SymPy (python -m pip install sympy).") from exc


def run_checks(max_degree: int) -> dict:
    if max_degree < 6:
        raise ValueError("max_degree must be at least 6")
    s, x, b, c, t = sp.symbols("s x b c t")
    checks = []

    def check(name: str, condition: bool, details=None) -> None:
        passed = bool(condition)
        entry = {"name": name, "passed": passed}
        if details is not None:
            entry["details"] = details
        checks.append(entry)
        if not passed:
            raise AssertionError(name)

    def zero(expr) -> bool:
        return sp.cancel(expr) == 0

    def twisted(r):
        return x * sp.diff(r, x) + (s + 1 + x) * r

    # The recurrence is distinct from the closed formulas in the note.
    primitives = [sp.Integer(0)]
    remainders = [sp.Integer(1)]
    for n in range(1, max_degree + 1):
        primitives.append(sp.expand(x ** (n - 1) - (s + n) * primitives[-1]))
        remainders.append(sp.expand(-(s + n) * remainders[-1]))

    monomial_report = []
    for n in range(max_degree + 1):
        closed_r = sp.Add(*[
            (-1) ** k * sp.ff(s + n, k) * x ** (n - 1 - k)
            for k in range(n)
        ])
        closed_c = (-1) ** n * sp.rf(s + 1, n)
        check(f"monomial_identity_{n}", zero(twisted(primitives[n]) + remainders[n] - x ** n))
        check(f"closed_primitive_{n}", zero(primitives[n] - closed_r))
        check(f"closed_remainder_{n}", zero(remainders[n] - closed_c))
        check(f"integer_coefficients_{n}", all(
            coefficient.is_Integer
            for expr in (primitives[n], remainders[n])
            for coefficient in sp.Poly(expr, s, x).coeffs()
        ))
        check(f"remainder_degree_{n}", sp.Poly(remainders[n], s).degree() == n)
        monomial_report.append({"degree": n, "passed": True})

    def normal_form(p):
        px = sp.Poly(p, x)
        rr = sp.Add(*[
            coefficient * primitives[power]
            for (power,), coefficient in px.terms()
        ])
        cc = sp.Add(*[
            coefficient * remainders[power]
            for (power,), coefficient in px.terms()
        ])
        return sp.cancel(rr), sp.cancel(rr.subs(x, 1)), sp.cancel(cc)

    simple_p = c * (1 - x) + 2 * x ** 2 + x ** 3
    simple_r, simple_B, simple_C = normal_form(simple_p)
    minimal = (s + 1) ** 2 - c
    check("simple_twisted_identity", zero(twisted(simple_r) + simple_C - simple_p))
    check("simple_boundary_formula", zero(simple_B - 1 - minimal))
    check("simple_remainder_formula", zero(simple_C + (s + 2) * minimal))
    simple_gcd = sp.Poly(sp.gcd(simple_C, simple_B - 1), s).monic().as_expr()
    check("simple_exceptional_gcd", zero(simple_gcd - minimal))

    # Check the direct primitive modulo b^2=c, independently of normal_form.
    simple_R = b * (1 - x) + x ** 2
    simple_derivative = x * sp.diff(simple_R, x) + (b + x) * simple_R
    check("simple_direct_primitive", zero(sp.rem(
        sp.expand(simple_derivative - simple_p), b ** 2 - c, b
    )))
    check("simple_direct_boundary", simple_R.subs(x, 1) == 1)

    Dc = 2 * c ** 2 + 70 * c - 39
    gc = c ** 3 + 44 * c ** 2 - 147 * c + 78
    numerator = (
        c * (c - 1) * (c + 39)
        - gc * x ** 2
        + (14 * c ** 2 + 153 * c - 39) * x ** 3
        + c * x ** 6
    )
    positive_p = numerator / Dc
    V = (1 - x) * (
        (c - 1) * (c + 39) + c * (c + 39) * x - 8 * c * x ** 2 + c * x ** 3
    )

    def D(expr):
        return x * sp.diff(expr, x) + x * expr

    check("positive_family_operator_identity", zero(c * V - D(D(V)) - numerator))
    check("positive_family_V_boundary", V.subs(x, 1) == 0)
    check("positive_family_V_derivative", zero(-sp.diff(V, x).subs(x, 1) - Dc))
    positive_R = (b * V - D(V)) / Dc
    check("positive_family_direct_primitive", zero(sp.rem(
        sp.cancel(Dc * (D(positive_R) + b * positive_R - positive_p)),
        b ** 2 - c, b,
    )))
    check("positive_family_direct_boundary", zero(positive_R.subs(x, 1) - 1))

    _, positive_B, positive_C = normal_form(positive_p)
    check("positive_family_remainder_divisibility", zero(sp.rem(
        sp.cancel(Dc * positive_C), minimal, s
    )))
    check("positive_family_boundary_divisibility", zero(sp.rem(
        sp.cancel(Dc * (positive_B - 1)), minimal, s
    )))

    # Symbolic certificate of coefficient positivity on 2 <= c <= 49/20.
    # D, p0 numerator, p3 numerator and p6 numerator have positive constant
    # terms and nonnegative coefficients after c=2+t. For p2, g increases
    # on this interval and remains negative at its upper endpoint.
    positive_interval = []
    for name, polynomial in [
        ("denominator", Dc),
        ("constant_numerator", c * (c - 1) * (c + 39)),
        ("cubic_numerator", 14 * c ** 2 + 153 * c - 39),
        ("sixth_numerator", c),
        ("g_derivative", sp.diff(gc, c)),
    ]:
        shifted = sp.Poly(polynomial.subs(c, 2 + t), t)
        check(f"interval_positivity_{name}", shifted.nth(0) > 0 and all(v >= 0 for v in shifted.all_coeffs()))
        positive_interval.append({"polynomial": name, "at_c_2_plus_t": str(shifted.as_expr())})
    upper_g = sp.cancel(gc.subs(c, sp.Rational(49, 20)))
    check("g_negative_at_upper_endpoint", upper_g == -sp.Rational(26671, 8000))

    coefficient_cases = {
        sp.Integer(2): {
            0: sp.Rational(82, 109), 2: sp.Rational(32, 109),
            3: sp.Rational(323, 109), 6: sp.Rational(2, 109),
        },
        sp.Rational(49, 20): {
            0: sp.Rational(1178009, 1156040), 2: sp.Rational(26671, 1156040),
            3: sp.Rational(83977, 28901), 6: sp.Rational(490, 28901),
        },
    }
    cases_report = []
    for cv, expected_coefficients in coefficient_cases.items():
        case_p = sp.Poly(positive_p.subs(c, cv), x)
        expected = sum(v * x ** k for k, v in expected_coefficients.items())
        check(f"explicit_coefficients_c_{cv}", zero(case_p.as_expr() - expected))
        check(f"nonnegative_coefficients_c_{cv}", case_p.nth(0) > 0 and all(v >= 0 for v in case_p.all_coeffs()))
        Bc = sp.cancel(positive_B.subs(c, cv))
        Cc = sp.cancel(positive_C.subs(c, cv))
        gcd = sp.Poly(sp.gcd(Cc, Bc - 1), s).monic().as_expr()
        check(f"exact_gcd_c_{cv}", zero(gcd - ((s + 1) ** 2 - cv)))
        cases_report.append({
            "c": str(cv),
            "p_coefficients": {str(k): str(v) for k, v in expected_coefficients.items()},
            "exceptional_gcd": str(gcd),
        })

    lower = sp.Rational(113, 200)
    upper = sp.Rational(2832242711, 5000000000)
    root_square = sp.Rational(49, 20)
    lower_margin = root_square - (lower + 1) ** 2
    upper_margin = (upper + 1) ** 2 - root_square
    check("exact_friend_tree_bracket", lower_margin > 0 and upper_margin > 0)
    check("nonsquare_rational_parameter", not sp.sqrt(root_square).is_Rational)

    with localcontext() as ctx:
        ctx.prec = 50
        decimal_root = str((Decimal(49) / Decimal(20)).sqrt() - Decimal(1))

    return {
        "schema_version": 1,
        "status": "PASS",
        "dependencies": {"python": platform.python_version(), "sympy": sp.__version__},
        "checks_passed": len(checks),
        "max_monomial_degree": max_degree,
        "monomials": monomial_report,
        "simple_example": {
            "boundary_minus_one": str(sp.expand(simple_B - 1)),
            "remainder_factorization": str(sp.factor(simple_C)),
            "exceptional_gcd": str(simple_gcd),
        },
        "positive_coefficient_interval_certificate": {
            "interval": ["2", "49/20"],
            "shifted_polynomials": positive_interval,
            "g_at_upper_endpoint": str(upper_g),
        },
        "positive_coefficient_examples": cases_report,
        "bracket": {
            "lower": str(lower), "upper": str(upper),
            "root": "sqrt(49/20)-1",
            "squared_lower_margin": str(lower_margin),
            "squared_upper_margin": str(upper_margin),
            "decimal_root_informational_only": decimal_root,
        },
        "checks": checks,
        "scope": [
            "Polynomial identities, divisibility, gcds and rational comparisons are exact.",
            "Monomial tests are finite; the accompanying induction proves the general normal form.",
            "The positivity certificate uses exact polynomial coefficients and an exact endpoint sign.",
            "No assertion about the original friend-tree exponent is proved by this checker.",
            "No arithmetic specialization theorem at an algebraic irrational parameter is assumed or checked.",
        ],
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-degree", type=int, default=20)
    parser.add_argument(
        "--output", type=Path,
        default=Path(__file__).resolve().parent / "tmp" / "mellin_exceptional_locus_checks.json",
    )
    args = parser.parse_args()
    report = run_checks(args.max_degree)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({
        "status": report["status"], "checks_passed": report["checks_passed"],
        "max_monomial_degree": report["max_monomial_degree"], "output": str(args.output),
    }, sort_keys=True))


if __name__ == "__main__":
    main()
