#!/usr/bin/env python3
"""Exact finite Gram-determinant denominator diagnostics for twisted Mellin periods.

For a > -1 let dnu_a=(xy)^a/(1-xy) dx dy and X=trigamma(a+1).
Every matrix entry is computed as an exact rational linear form A*X+B.
The determinant is a polynomial in the FORMAL variable X: no unproved
irrationality or numerical evaluation of trigamma enters the computation.

Families:
  one:  basis {f^i: 0 <= i < n}, f=xy(1-x)(1-y)/(1-xy).
  two:  basis {f1^i f2^j: 0 <= i,j < n},
        f1=y(1-x)/(1-xy), f2=x(1-y).
  five: basis {1} union {u_i^h u_(i+1)^j: h>=1,j>=0,h+j<=n},
        u=(x,(1-x)/(1-xy),(1-y)/(1-xy),y,1-xy), cyclic indices.

The reported d is the LEAST POSITIVE INTEGER clearing every coefficient of
the determinant polynomial. It is not asserted to equal an optimal row/column
matrix clearer. All entries, interpolation, denominator LCMs, and factorizations
are exact. Logarithms are floating-point display values only.

Default: three twists a=0,36/23,-10/23; one-variable n=2,3;
two-variable n=2,3; five-coordinate n=1. The --full option also checks
one-variable n=4,5,6 and five-coordinate n=2. At these sizes both modes are quick.

Examples:
  python check_mellin_gram_denominators.py
  python check_mellin_gram_denominators.py --full --output mellin_gram_denominator_report.json
  python check_mellin_gram_denominators.py --a 36/23 --output report.json

FINITE OBSERVATIONS DO NOT PROVE ASYMPTOTIC FAILURE OR IRRATIONALITY.
The thresholds are sufficient ASYMPTOTIC arithmetic targets. The one-variable
threshold follows from the Chebyshev bound proved in the companion fragment;
the two/five thresholds use Brown's 2026 geometric bounds. No external source
PDFs are bundled by this script.

References:
  https://arxiv.org/pdf/2604.20741 (Brown, Cor. 7.3, Prop. 9.3, Section 9.5)
  https://arxiv.org/pdf/1507.05697 (Zudilin, Proposition 2)
Dependency: Python 3.10+ and SymPy.
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from math import comb, factorial, lcm, log, prod, sqrt
from pathlib import Path
import json
import platform

import sympy as sp

F = Fraction
X = sp.Symbol("X")


def _validate(a: F, indices: tuple[int, ...]) -> None:
    if a <= -1 or any(not isinstance(i, int) or i < 0 for i in indices):
        raise ValueError("Require a > -1 and nonnegative integer indices.")


def _sum_partial_fractions(
    a: F, multiplicities: dict[int, int], numerator_prefactor: F,
    numerator_degree: int,
) -> tuple[F, F]:
    """Sum P(k)/prod(k+a+j)^r_j over k>=0, with P(k)=pref*(k+1)_d.

    The caller supplies a proper rational function decaying at least k^-2.
    This routine computes P and P' by products, so zeros of P at poles cause
    no division-by-zero issue. The cancellation of all simple residues is
    checked exactly before their finite harmonic contributions are summed.
    """
    aa, bb, simple_sum = F(0), F(0), F(0)
    for j, multiplicity in multiplicities.items():
        z = -a-j
        factors = [z+h for h in range(1, numerator_degree+1)]
        p = numerator_prefactor*prod(factors)
        q = prod(F(ell-j)**r for ell, r in multiplicities.items() if ell != j)
        if multiplicity == 2:
            dp = numerator_prefactor*sum(
                (prod(factors[:i]+factors[i+1:]) for i in range(len(factors))), F(0)
            )
            c2 = p/q
            c1 = dp/q-c2*sum(
                (F(r, ell-j) for ell, r in multiplicities.items() if ell != j), F(0)
            )
        elif multiplicity == 1:
            c2, c1 = F(0), p/q
        else:
            raise ValueError("Only simple and double poles are supported.")
        aa += c2
        simple_sum += c1
        bb -= c2*sum((1/(a+h)**2 for h in range(1, j)), F(0))
        bb -= c1*sum((1/(a+h) for h in range(1, j)), F(0))
    if simple_sum != 0:
        raise ArithmeticError("Simple-pole coefficients did not cancel.")
    return aa, bb


@lru_cache(maxsize=None)
def two_parameter_coefficients(m: int, n: int, a: F) -> tuple[F, F]:
    """Return A,B with integral f1^m f2^n dnu_a = A*trigamma(a+1)+B.

    Beta integration yields the rational summand
       n!*(k+1)_m / ((k+a+n+1)_(m+1)*(k+a+m+1)_(n+1)).
    """
    _validate(a, (m, n))
    poles = {
        j: int(n+1 <= j <= n+m+1)+int(m+1 <= j <= m+n+1)
        for j in range(min(m, n)+1, m+n+2)
    }
    return _sum_partial_fractions(a, poles, F(factorial(n)), m)


@lru_cache(maxsize=None)
def five_parameter_coefficients(s: tuple[int, ...], a: F) -> tuple[F, F]:
    """Return A,B for integral prod(u_i^s_i) dnu_a.

    If c=s2+s3-s5+1>0, beta integration produces
      s2!*s3!/(c-1)! * (k+1)_(c-1)
      / ((k+a+s1+1)_(s2+1)*(k+a+s4+1)_(s3+1)).
    If c<=0 the integral is a finite rational sum of beta products.
    """
    if len(s) != 5:
        raise ValueError("Exactly five exponents are required.")
    _validate(a, s)
    h, i, j, k, ell = s
    c = i+j-ell+1

    def beta_integer_second(z: F, r: int) -> F:
        return F(factorial(r))/prod(z+t for t in range(r+1))

    if c <= 0:
        bb = sum((
            F((-1)**d*comb(-c, d))
            *beta_integer_second(a+h+d+1, i)
            *beta_integer_second(a+k+d+1, j)
            for d in range(-c+1)
        ), F(0))
        return F(0), bb
    poles = {
        r: int(h+1 <= r <= h+i+1)+int(k+1 <= r <= k+j+1)
        for r in range(min(h, k)+1, max(h+i, k+j)+2)
    }
    poles = {r: multiplicity for r, multiplicity in poles.items() if multiplicity}
    prefactor = F(factorial(i)*factorial(j), factorial(c-1))
    return _sum_partial_fractions(a, poles, prefactor, c-1)


def gram_entries(a: F, n: int, family: str) -> list[list[tuple[F, F]]]:
    if n < 1:
        raise ValueError("Require n >= 1.")
    if family in {"one", "two"}:
        basis = [(i, i) for i in range(n)] if family == "one" else [
            (i, j) for i in range(n) for j in range(n)
        ]
        return [[two_parameter_coefficients(i+k, j+ell, a)
                 for k, ell in basis] for i, j in basis]
    if family == "five":
        basis = [(0,)*5]
        for i in range(5):
            for h in range(1, n+1):
                for j in range(n-h+1):
                    exponents = [0]*5
                    exponents[i], exponents[(i+1) % 5] = h, j
                    basis.append(tuple(exponents))
        return [[five_parameter_coefficients(tuple(x+y for x, y in zip(s, t)), a)
                 for t in basis] for s in basis]
    raise ValueError(f"Unknown family: {family}")


def determinant_polynomial(entries: list[list[tuple[F, F]]]) -> sp.Poly:
    """Recover the degree<=N determinant using N+1 exact evaluations.

    An additional evaluation at N+1 independently checks the interpolation.
    """
    size = len(entries)
    if any(len(row) != size for row in entries):
        raise ValueError("Square matrix required.")

    def value(t: int) -> sp.Rational:
        matrix = sp.Matrix([
            [sp.Rational(a.numerator, a.denominator)*t
             +sp.Rational(b.numerator, b.denominator) for a, b in row]
            for row in entries
        ])
        return matrix.det(method="domain-ge")

    polynomial = sp.Poly(sp.interpolate([(t, value(t)) for t in range(size+1)], X), X)
    if polynomial.degree() > size or polynomial.eval(size+1) != value(size+1):
        raise ArithmeticError("Determinant interpolation check failed.")
    if polynomial.is_zero:
        raise ArithmeticError("Unexpected identically zero determinant polynomial.")
    return polynomial


def coefficient_clearer(polynomial: sp.Poly) -> int:
    return lcm(*(int(c.q) for c in polynomial.all_coeffs()))


def normalization(family: str, n: int) -> tuple[int, str, float]:
    rho = (5*sqrt(5)-11)/2
    if family == "one":
        return n*(n-1), "4/rho; rho=(5*sqrt(5)-11)/2", log(4/rho)
    if family == "two":
        return n*n*(n-1), "1000/23", -log(0.023)
    if family == "five":
        return 5*n*(n+1)*(2*n+1)//6, "(1000/23)^(3/2)", -1.5*log(0.023)
    raise ValueError(f"Unknown family: {family}")


def check_initial_identities(parameters: list[F]) -> list[str]:
    for a in parameters:
        expected = {
            (0, 0): (F(1), F(0)),
            (1, 0): (a+1, F(-1)),
            (0, 1): (F(-1), (a+2)/(a+1)**2),
            (1, 1): (-2*a-3, F(2)+(2*a+3)/(a+1)**2),
        }
        for (m, n), coefficients in expected.items():
            if two_parameter_coefficients(m, n, a) != coefficients:
                raise ArithmeticError(f"Closed initial identity failed for {(m,n,a)}.")
    return [f"J00,J10,J01,J11 closed identities at a={a}" for a in parameters]


def run(full: bool, parameters: list[F]) -> dict:
    checks = check_initial_identities(parameters)
    cases = [("one", n) for n in (range(2, 7) if full else [2, 3])]
    cases += [("two", n) for n in [2, 3]]
    cases += [("five", n) for n in ([1, 2] if full else [1])]
    rows = []
    for a in parameters:
        for family, n in cases:
            entries = gram_entries(a, n, family)
            polynomial = determinant_polynomial(entries)
            denominator = coefficient_clearer(polynomial)
            if a == 0 and family == "two" and n == 2:
                known = -(8*X**2-X-20)*(16*X**2-44*X+29)/16
                if polynomial != sp.Poly(known, X):
                    raise ArithmeticError("Untwisted two-variable factorization failed.")
                checks.append("Untwisted two-variable n=2 displayed polynomial factorization")
            if a == 0 and family == "five" and n == 1:
                known = (8*X**2-X-20)*(16*X**2-44*X+29)**2/1024
                if polynomial != sp.Poly(known, X):
                    raise ArithmeticError("Untwisted five-coordinate factorization failed.")
                checks.append("Untwisted five-coordinate n=1 displayed polynomial factorization")
            factors = sp.factorint(denominator)
            if prod(int(p)**int(e) for p, e in factors.items()) != denominator:
                raise ArithmeticError("Factorization product check failed.")
            exponent, threshold_expression, log_threshold = normalization(family, n)
            row = {
                "a": str(a), "trigamma_argument": str(a+1), "family": family, "n": n,
                "matrix_size": len(entries), "polynomial_degree": polynomial.degree(),
                "polynomial_coefficients_high_to_low": [str(c) for c in polynomial.all_coeffs()],
                "least_integer_coefficient_clearer": str(denominator),
                "clearer_prime_factorization": {str(p): int(e) for p, e in sorted(factors.items())},
                "normalizing_exponent": exponent,
                "log_clearer_divided_by_exponent_approx": log(denominator)/exponent,
                "sufficient_asymptotic_root_threshold": threshold_expression,
                "log_threshold_approx": log_threshold,
                "extra_exact_interpolation_check": True,
            }
            rows.append(row)
            print(f"a={str(a):>6}  {family:>4}  n={n}  N={len(entries):>2}  "
                  f"e={exponent:>3}  log(d)/e={log(denominator)/exponent:.10f}", flush=True)
    checks.append("N+1 interpolation samples plus one extra exact sample for every determinant")
    checks.append("Exact zero sum of simple-pole coefficients for every partial-fraction entry")
    return {
        "report_version": 1,
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "python_version": platform.python_version(), "sympy_version": sp.__version__,
        "mode": "full" if full else "default",
        "parameters": [str(a) for a in parameters],
        "arithmetic": "Exact rational arithmetic, polynomial interpolation, LCM, factorization",
        "interpretation": (
            "Finite observations do not prove asymptotic failure or irrationality. "
            "Thresholds are sufficient asymptotic conditions; approximate logarithms "
            "are display values, not interval certificates."
        ),
        "source_urls": ["https://arxiv.org/pdf/2604.20741", "https://arxiv.org/pdf/1507.05697"],
        "checks_executed": checks, "cases": rows,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--full", action="store_true", help="Include one-variable n=4..6 and five-coordinate n=2.")
    parser.add_argument("--a", action="append", help="Rational twist; repeat to select several (default 0,36/23,-10/23).")
    parser.add_argument("--output", type=Path, help="Write the executed-case report as JSON to this path.")
    args = parser.parse_args()
    try:
        parameters = [F(s) for s in (args.a or ["0", "36/23", "-10/23"])]
        for a in parameters:
            _validate(a, ())
    except (ValueError, ZeroDivisionError) as error:
        parser.error(str(error))
    report = run(args.full, parameters)
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(report, indent=2)+"\n", encoding="utf-8")
        print(f"Wrote {len(report['cases'])} exact cases to {args.output}")


if __name__ == "__main__":
    main()
