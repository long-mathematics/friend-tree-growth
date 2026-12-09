#!/usr/bin/env python3
"""Reproduce the exact finite Padé audit for the Mellin specialization note.

Dependencies: Python 3.9+ and SymPy. The default run performs the same 148
symbolic checks already used in the independent audit, for n=0,...,7.
There are no floating-point evaluations or external data dependencies.

Run:
    python3 check_mellin_pade.py --output /path/mellin_pade_checks.json

The finite checks support the displayed identities; the Vandermonde proof
in the accompanying note is the proof for all n. This script does not
prove a theorem about irrationality or transcendence of a special value.
"""

from __future__ import annotations

import argparse
import json
import platform
from pathlib import Path

try:
    import sympy as sp
except ImportError as exc:
    raise SystemExit("This checker requires SymPy (python -m pip install sympy).") from exc


def run_checks(max_n: int) -> dict:
    if max_n < 0:
        raise ValueError("max_n must be nonnegative")
    b, z = sp.symbols("b z")
    checks = []
    denominators = []

    def check(name, condition, details=None):
        passed = bool(condition)
        entry = {"name": name, "passed": passed}
        if details is not None:
            entry["details"] = details
        checks.append(entry)
        if not passed:
            raise AssertionError(name)

    for n in range(max_n + 1):
        Q = sp.Poly(sum(
            (-1) ** j * sp.binomial(n, j) * sp.rf(b + n, n - j) * z ** j
            for j in range(n + 1)
        ), z)
        coefficients = {}

        def coeff(k):
            if k not in coefficients:
                coefficients[k] = sp.cancel(sum(
                    Q.nth(j) / sp.rf(b, k - j)
                    for j in range(min(n, k) + 1)
                ))
            return coefficients[k]

        P = sp.Poly(sum(coeff(k) * z ** k for k in range(n + 1)), z)
        check(
            f"top_taylor_coefficient_n_{n}",
            sp.cancel(coeff(n) - sp.factorial(n) / sp.rf(b, n)) == 0,
        )
        denominator_lcm = sp.lcm([
            sp.denom(sp.cancel(value)) for value in P.all_coeffs()
        ])
        actual_denominator = sp.Poly(denominator_lcm, b).monic()
        expected_denominator = sp.Poly(sp.rf(b, n), b).monic()
        check(
            f"minimal_formal_polynomial_denominator_n_{n}",
            actual_denominator == expected_denominator,
        )
        denominators.append({
            "n": n, "minimal_monic_denominator": str(actual_denominator.as_expr()),
        })

        # Includes the top coefficient, all required Padé cancellations,
        # and the next six nonzero remainder coefficients.
        for k in range(n, 2 * n + 7):
            claimed = (-1) ** n * sp.rf(k - 2 * n, n) / sp.rf(b, k)
            check(
                f"vandermonde_coefficient_n_{n}_k_{k}",
                sp.cancel(coeff(k) - claimed) == 0,
            )

        for r in range(6):
            k = 2 * n + 1 + r
            claimed = (
                (-1) ** n * sp.factorial(n) * sp.rf(n + 1, r)
                / (
                    sp.rf(b + n, n + 1)
                    * sp.rf(b + 2 * n + 1, r)
                    * sp.factorial(r)
                )
            )
            check(
                f"normalized_kummer_remainder_n_{n}_r_{r}",
                sp.cancel(sp.rf(b, n) * coeff(k) - claimed) == 0,
            )

    return {
        "schema_version": 1,
        "status": "PASS",
        "dependencies": {"python": platform.python_version(), "sympy": sp.__version__},
        "max_n": max_n,
        "checks_passed": len(checks),
        "formal_denominators": denominators,
        "checks": checks,
        "scope": [
            "All checked equalities and denominator computations are exact in Q(b).",
            "The default n=0,...,7 run reproduces the original 148-check audit.",
            "Finite coefficient checks do not replace the Vandermonde proof for all n.",
            "Minimal formal polynomial denominators need not be minimal after algebraic specialization.",
            "Functional independence, asymptotics and the ideal-norm denominator bound require the mathematical proofs in the note.",
            "No arithmetic classification of J(a) at an algebraic irrational a, or of the original friend-tree exponent, is inferred.",
        ],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-n", type=int, default=7)
    parser.add_argument(
        "--output", type=Path,
        default=Path(__file__).resolve().parent / "tmp" / "mellin_pade_checks.json",
    )
    args = parser.parse_args()
    report = run_checks(args.max_n)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({
        "status": report["status"], "checks_passed": report["checks_passed"],
        "max_n": report["max_n"], "output": str(args.output),
    }, sort_keys=True))


if __name__ == "__main__":
    main()
