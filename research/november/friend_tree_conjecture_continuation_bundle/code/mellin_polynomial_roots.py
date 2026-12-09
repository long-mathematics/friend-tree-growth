#!/usr/bin/env python3
"""Certified roots for a finite polynomial Mellin class; NOT a friend-tree solver.

For rational p(x)>0 on [0,1], solve
    I_p(s) = integral_0^1 x^s p(x) exp(x-1) dx = 1,  s>-1.
Every decision and interval certificate uses exact rational arithmetic. SymPy
is used for polynomial arithmetic, factorization, and Sturm root counts.

Usage (coefficients are in ASCENDING powers of x):
    python mellin_polynomial_roots.py '["2", "1"]'
    python mellin_polynomial_roots.py '["2"]' --epsilon 1/10000000000
    python mellin_polynomial_roots.py --output mellin_polynomial_roots_report.json
With no coefficient argument, run and verify the four documented examples.
Requires Python 3.10+ and SymPy. Decimal input strings are interpreted exactly;
JSON floating-point numbers are rejected. No symbolic expression is evaluated.

Normal form:
    p = x*dR/dx + (s+1+x)*R + C(s), B(s)=R(s,1),
    I_p(s)=B(s)+C(s)*J(s), G(s)=monic gcd(C(s),B(s)-1).
The established rational-parameter transcendence of J implies that rational
critical roots are EXACTLY the rational roots of G in (-1,infinity).
Every real G-root in that domain is an exact critical root, independently of
any conjecture. If there is no such G-root, the root is proven irrational;
transcendence is conditional on (MS): J(a) not in Q(a) for real algebraic a>-1.

For rational r>-1, the series S_N=sum_{n=0}^N (1/n!)*sum_m p_m/(r+n+m+1)
satisfies I_p(r)=exp(-1)*S_infinity. Positivity of p gives a nonnegative tail,
bounded above by
    sum_m abs(p_m)/(r+1) * (N+2)/((N+1)*(N+1)!).
Alternating rational bounds for exp(-1) therefore certify the sign of I_p(r)-1.
The G-test handles exact equality first; otherwise this sign test terminates.
Strict monotonicity, divergence at -1, and decay at infinity prove that the
bracket search and bisection terminate for every positive rational epsilon.
"""

from __future__ import annotations

import argparse
from decimal import Decimal, localcontext
from fractions import Fraction
import json
from pathlib import Path
import platform
import sys

try:
    import sympy as sp
except ImportError as exc:
    raise SystemExit("Requires SymPy: python -m pip install sympy") from exc

S, X = sp.symbols("s x")
SCOPE = "Finite rational-polynomial Mellin class only; no equation for the original friend-tree exponent is asserted."


def as_sympy(q: Fraction) -> sp.Rational:
    return sp.Rational(q.numerator, q.denominator)


def as_fraction(q) -> Fraction:
    return Fraction(int(q.p), int(q.q))


def parse_coefficients(value: str) -> list[Fraction]:
    raw = json.loads(value)
    if not isinstance(raw, list) or not raw:
        raise ValueError("Coefficients must be a nonempty JSON array of rational strings.")
    if any(isinstance(v, bool) or not isinstance(v, (str, int)) for v in raw):
        raise ValueError("Use rational strings or integers, not JSON floating-point numbers.")
    coefficients = [Fraction(v) for v in raw]
    while len(coefficients) > 1 and coefficients[-1] == 0:
        coefficients.pop()
    return coefficients


def decimal_midpoint(lo: Fraction, hi: Fraction) -> str:
    midpoint = (lo + hi) / 2
    with localcontext() as ctx:
        ctx.prec = 30
        return str(Decimal(midpoint.numerator) / Decimal(midpoint.denominator))


class MellinProblem:
    def __init__(self, coefficients: list[Fraction]):
        self.coefficients = coefficients
        self.p = sp.Poly(sum(as_sympy(c) * X**m for m, c in enumerate(coefficients)), X, domain=sp.QQ)
        p0, p1 = self.p.eval(0), self.p.eval(1)
        if p0 <= 0 or p1 <= 0 or self.p.count_roots(0, 1) != 0:
            raise ValueError("The polynomial must be strictly positive on the closed interval [0,1].")
        self.positivity = {
            "method": "Exact endpoint signs and Sturm root count on [0,1]",
            "p_at_zero": str(p0), "p_at_one": str(p1), "real_roots_in_unit_interval": 0,
        }

        # Descending elimination in x, independent of the closed factorial formula.
        remainder, R = self.p.as_expr(), sp.Integer(0)
        for degree in range(self.p.degree(), 0, -1):
            leading = sp.Poly(remainder, X).nth(degree)
            term = leading * X**(degree - 1)
            R += term
            remainder = sp.expand(remainder - X * sp.diff(term, X) - (S + 1 + X) * term)
        self.R = sp.expand(R)
        self.C = sp.Poly(remainder, S, domain=sp.QQ)
        self.B = sp.Poly(self.R.subs(X, 1), S, domain=sp.QQ)
        self.G = sp.gcd(self.C, self.B - 1).monic()
        assert not self.C.is_zero and not self.G.is_zero
        assert sp.expand(X * sp.diff(self.R, X) + (S + 1 + X) * self.R + self.C.as_expr() - self.p.as_expr()) == 0
        self.rational_roots = sorted(self.G.ground_roots())
        self.admissible_rational_roots = [a for a in self.rational_roots if a > -1]
        self.real_exceptional_count = int(self.G.sqf_part().count_roots(-1, sp.oo))
        assert self.G.eval(-1) != 0
        assert self.real_exceptional_count <= 1  # Consequence of strict monotonicity.
        self.sign_cache: dict[Fraction, dict] = {}
        self.max_series_cutoff = 0

    def sign(self, r: Fraction) -> dict:
        """Return a rational certificate for sign(I_p(r)-1); never use floats."""
        if r <= -1:
            raise ValueError("Mellin parameter must exceed -1.")
        if r in self.sign_cache:
            return self.sign_cache[r]
        sr = as_sympy(r)
        if self.G.eval(sr) == 0:
            assert self.C.eval(sr) == 0 and self.B.eval(sr) == 1
            result = {"parameter": str(r), "sign": 0, "method": "Exact G-root: C(r)=0 and B(r)=1", "integral_bounds": ["1", "1"]}
        elif self.C.eval(sr) == 0:
            value = as_fraction(self.B.eval(sr))
            result = {"parameter": str(r), "sign": 1 if value > 1 else -1,
                      "method": "Exact boundary value: C(r)=0", "integral_bounds": [str(value), str(value)]}
        else:
            absolute_sum = sum(abs(c) for c in self.coefficients)
            partial, exponential_partial, factorial = Fraction(0), Fraction(0), 1
            n = 0
            while True:
                if n:
                    factorial *= n
                reciprocal = Fraction(1, factorial)
                term = sum(c / (r + n + m + 1) for m, c in enumerate(self.coefficients))
                assert term > 0  # It equals integral x^(r+n) p(x) dx.
                partial += reciprocal * term
                exponential_partial += reciprocal if n % 2 == 0 else -reciprocal
                next_term = Fraction(1, (n + 1) * factorial)
                if n % 2 == 0:
                    e_lo, e_hi = exponential_partial - next_term, exponential_partial
                else:
                    e_lo, e_hi = exponential_partial, exponential_partial + next_term
                tail = absolute_sum / (r + 1) * Fraction(n + 2, (n + 1)**2 * factorial)
                lower, upper = e_lo * partial, e_hi * (partial + tail)
                if lower > 1 or upper < 1:
                    result = {
                        "parameter": str(r), "sign": 1 if lower > 1 else -1,
                        "method": "Rational series and alternating exp(-1) bounds",
                        "cutoff": n, "exp_minus_one_bounds": [str(e_lo), str(e_hi)],
                        "unnormalized_partial_sum": str(partial),
                        "unnormalized_tail_upper": str(tail),
                        "integral_bounds": [str(lower), str(upper)],
                    }
                    self.max_series_cutoff = max(self.max_series_cutoff, n)
                    break
                n += 1
        self.sign_cache[r] = result
        return result

    def isolate(self, epsilon: Fraction) -> tuple[Fraction, Fraction, int]:
        if self.admissible_rational_roots:
            r = as_fraction(self.admissible_rational_roots[0])
            self.sign(r)
            return r, r, 0
        # Both searches terminate because p(0)>0 and p is bounded on [0,1].
        k = 1
        while True:
            lo, hi = -1 + Fraction(1, k), Fraction(k)
            left, right = self.sign(lo), self.sign(hi)
            if left["sign"] > 0 and right["sign"] < 0:
                break
            assert left["sign"] != 0 and right["sign"] != 0
            k *= 2
        bisections = 0
        while hi - lo > epsilon:
            midpoint = (lo + hi) / 2
            certificate = self.sign(midpoint)
            assert certificate["sign"] != 0  # All rational critical roots were already enumerated.
            if certificate["sign"] > 0:
                lo = midpoint
            else:
                hi = midpoint
            bisections += 1
        return lo, hi, bisections


def solve(problem: MellinProblem, epsilon: Fraction) -> dict:
    if epsilon <= 0:
        raise ValueError("epsilon must be a positive rational number.")
    lo, hi, bisections = problem.isolate(epsilon)
    root = {
        "domain": "(-1, infinity)", "unique": True,
        "interval": [str(lo), str(hi)], "width": str(hi - lo),
        "requested_epsilon": str(epsilon),
        "decimal_midpoint_informational_only": decimal_midpoint(lo, hi),
    }
    if problem.admissible_rational_roots:
        root.update({"classification": "rational", "exact_value": str(lo),
                     "rationality_proven": True, "algebraicity_proven": True})
    elif problem.real_exceptional_count:
        factors = sp.factor_list(problem.G)[1]
        minimal = next(f.monic() for f, _ in factors if f.count_roots(-1, sp.oo))
        index = int(minimal.count_roots(-sp.oo, -1))
        assert minimal.degree() > 1 and minimal.count_roots(as_sympy(lo), as_sympy(hi)) == 1
        assert problem.C.rem(minimal).is_zero and (problem.B - 1).rem(minimal).is_zero
        root.update({
            "classification": "algebraic_irrational", "irrationality_proven": True,
            "algebraicity_proven": True, "minimal_polynomial_monic": str(minimal.as_expr()),
            "exact_value": str(sp.CRootOf(minimal.as_expr(), index)),
            "algebraic_certificate": {"root_index_among_ordered_real_roots": index,
                "roots_of_minimal_polynomial_in_interval": 1,
                "minimal_polynomial_divides_C_and_B_minus_one": True},
        })
    else:
        root.update({
            "classification": "irrational_algebraic_status_open", "irrationality_proven": True,
            "algebraicity_status": "open", "transcendence_proven": False,
            "conditional_transcendence": {
                "assumption": "(MS): J(a) is not in Q(a) for every real algebraic a>-1.",
                "conclusion": "Under (MS), this critical root is transcendental.",
                "assumption_established_here": False,
            },
        })
    return {
        "scope": SCOPE, "input_coefficients_ascending": [str(c) for c in problem.coefficients],
        "polynomial": str(problem.p.as_expr()), "strict_positivity_certificate": problem.positivity,
        "normal_form": {"R": str(problem.R), "B": str(problem.B.as_expr()),
                        "C": str(problem.C.as_expr()), "G_monic": str(problem.G.as_expr()),
                        "twisted_identity_checked_exactly": True},
        "exceptional_roots": {
            "all_rational_roots": [str(r) for r in problem.rational_roots],
            "rational_roots_in_domain": [str(r) for r in problem.admissible_rational_roots],
            "distinct_real_roots_in_domain": problem.real_exceptional_count,
        },
        "root": root,
        "endpoint_certificates": [problem.sign(lo)] if lo == hi else [problem.sign(lo), problem.sign(hi)],
        "work": {"rational_parameters_certified": len(problem.sign_cache),
                 "bisections": bisections, "largest_series_cutoff": problem.max_series_cutoff},
        "arithmetic_input": "Established rational-parameter theorem: J(r) is transcendental for rational r>-1.",
    }


def run_demonstrations(epsilon: Fraction) -> dict:
    cases = [
        ("rational_root", '["2","1"]'),
        ("algebraic_irrational_root", '["82/109","0","32/109","323/109","0","0","2/109"]'),
        ("irrational_root_with_open_algebraicity", '["2"]'),
        ("positive_kernel_with_negative_coefficient", '["49/20","-49/20","2","1"]'),
    ]
    checks, results = [], []

    def check(name: str, condition: bool) -> None:
        if not condition:
            raise AssertionError(name)
        checks.append({"name": name, "passed": True})

    for name, raw in cases:
        problem = MellinProblem(parse_coefficients(raw))
        result = solve(problem, epsilon)
        result["example"] = name
        results.append(result)
        lo, hi = map(Fraction, result["root"]["interval"])
        check(name + ": requested width", 0 <= hi - lo <= epsilon)
        if lo != hi:
            left, right = result["endpoint_certificates"]
            check(name + ": strict rational endpoint signs", Fraction(left["integral_bounds"][0]) > 1 > Fraction(right["integral_bounds"][1]))
        if name == "rational_root":
            check("p=2+x: exact root 1", lo == hi == 1 and result["root"]["classification"] == "rational")
            check("p=2+x: exact boundary certificate", problem.B.eval(1) == 1 and problem.C.eval(1) == 0 and problem.G.as_expr() == S - 1)
        elif name == "algebraic_irrational_root":
            check("degree-six example: exact exceptional polynomial", problem.G.as_expr() == S**2 + 2*S - 1)
            check("degree-six example: certified sqrt(2)-1 enclosure", lo > -1 and (lo + 1)**2 < 2 < (hi + 1)**2)
            check("degree-six example: irreducible minimal polynomial", problem.G.is_irreducible and result["root"]["classification"] == "algebraic_irrational")
            result["root"]["equivalent_exact_value"] = "sqrt(2)-1"
        elif name == "irrational_root_with_open_algebraicity":
            check("p=2: normal form C=2, B=0, G=1", problem.C.as_expr() == 2 and problem.B.is_zero and problem.G.as_expr() == 1)
            check("p=2: irrationality proven, transcendence unproved", result["root"]["classification"] == "irrational_algebraic_status_open" and result["root"]["irrationality_proven"] and not result["root"]["transcendence_proven"])
        else:
            check("negative-coefficient example: exact exceptional polynomial", problem.G.as_expr() == S**2 + 2*S - sp.Rational(29, 20))
            check("negative-coefficient example: certified sqrt(49/20)-1 enclosure", lo > -1 and (lo + 1)**2 < Fraction(49, 20) < (hi + 1)**2)
            check("negative-coefficient example: exact root inside cited friend-tree bracket", (Fraction(113, 200) + 1)**2 < Fraction(49, 20) < (Fraction(2832242711, 5000000000) + 1)**2)
            check("negative-coefficient example: genuinely signed coefficient input", any(c < 0 for c in problem.coefficients) and result["root"]["classification"] == "algebraic_irrational")
            result["root"]["equivalent_exact_value"] = "sqrt(49/20)-1"
    for raw in ('["1","-4","4"]', '["-1"]'):
        try:
            MellinProblem(parse_coefficients(raw))
        except ValueError:
            check("reject invalid strict-positivity input " + raw, True)
        else:
            raise AssertionError("Invalid input was accepted: " + raw)
    return {"mode": "verified_demonstrations", "status": "PASS", "checks_passed": len(checks),
            "verification": checks, "examples": results}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("coefficients", nargs="?", help="JSON array of rational strings, in ascending powers")
    parser.add_argument("--epsilon", default="1/100000000", help="Positive rational requested interval width")
    parser.add_argument("--output", type=Path, help="Save the complete JSON certificate; print a short summary")
    args = parser.parse_args()
    try:
        epsilon = Fraction(args.epsilon)
        if epsilon <= 0:
            raise ValueError("epsilon must be positive")
        if args.coefficients is None:
            report = run_demonstrations(epsilon)
        else:
            report = {"mode": "single_polynomial", "status": "PASS",
                      "result": solve(MellinProblem(parse_coefficients(args.coefficients)), epsilon)}
    except (ValueError, ZeroDivisionError, json.JSONDecodeError) as exc:
        parser.error(str(exc))
    report.update({"schema_version": 1, "scope": SCOPE,
                   "dependencies": {"python": platform.python_version(), "sympy": sp.__version__}})
    text = json.dumps(report, indent=2, sort_keys=True) + "\n"
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(text, encoding="utf-8")
        results = report.get("examples", [report.get("result")])
        print(json.dumps({"status": report["status"], "output": str(args.output.resolve()),
                          "checks_passed": report.get("checks_passed"),
                          "roots": [r["root"] for r in results]}, indent=2))
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
