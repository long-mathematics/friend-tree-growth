#!/usr/bin/env python3
"""Verify the exact star waiting-phase reduction for the random friend tree.

This script checks a first-promotion kernel, not a characteristic equation for
the growth exponent.  Exact arithmetic proves the finite identities and the
displayed tail enclosures.  Quadrature and special-function evaluations are
independent numerical consistency checks, not transcendence certificates.

Dependencies: Python 3, mpmath, sympy.
Run: python verify_friend_waiting.py

Definitions
-----------
The initial star has k >= 2 leaves.  Its first core-promotion time tau is an
independent Exp(1) clock; the leaf count before tau is a Yule process.  If N is
the centre's degree at tau, then, for n >= k,

  J_s(k,n) = E[exp(-s*tau); N=n]
           = product_{j=k}^{n-1} j/(j+s+1) / (n+s+1).

Set R_k=1 and R_{n+1}=R_n*n/(n+s+1).  Since

  R_n - R_{n+1} = (s+1)*J_s(k,n),

the tail after n=N is exactly R_{N+1}/(s+1), for s>=0.  Thus truncating
H_k(s)=sum_n J_s(k,n)/n gives the rigorous rational enclosure

  sum_{n=k}^N J_s(k,n)/n <= H_k(s)
  <= sum_{n=k}^N J_s(k,n)/n + R_{N+1}/((s+1)*(N+1)).

For k=2, the exact integral/series resummation is

  H_2(s) = (s+2)*integral_0^1 u^(s+1)*(-log(u)/(1-u)-1) du
         = (s+2)*psi_1(s+2)-1.

The integral is analytic on Re(s)>-2.  Its meromorphic continuation has a
simple pole at -2 and double poles at -3,-4,... .  The script verifies the
finite polynomial identities underlying the general normal form

  H_k(s) = p_k(s)*psi_1(s+2) - Q_k(s),
  p_k(s) = (s+2)_{k-1}/(k-1)!,
  Q_k(s) = p_k(s)*sum_{n=1}^{k-1} (n-1)!/[n*(s+2)_n].

Each Q_k is a polynomial.  Therefore any finite rational combination is
A(s)*psi_1(s+2)+B(s), with A,B rational.  Such a combination is in the finite
EIT class with rational parameter data if and only if A is identically zero:
if A is nonzero, finitely many zeros/poles of A and B cannot cancel the
infinitely many trigamma poles.  If A=0, the expression is rational and is
in the class as B(s)*exp(0).  This is a structural statement about these
coefficients, not a claim that no scalar EIT equation for the exponent exists.
"""

from __future__ import annotations

import argparse
from fractions import Fraction as Q
from math import comb, factorial

import mpmath as mp
import sympy as sp


def mpq(value: Q) -> mp.mpf:
    """Convert without routing through a binary float."""
    return mp.mpf(value.numerator) / value.denominator


def outward_decimal(value: Q, places: int, upper: bool) -> str:
    """Format an exact fraction with mathematically outward decimal rounding."""
    scale = 10**places
    numerator = value.numerator * scale
    units = -((-numerator) // value.denominator) if upper else numerator // value.denominator
    sign = "-" if units < 0 else ""
    units = abs(units)
    return f"{sign}{units // scale}.{units % scale:0{places}d}"


def kernel_rows(k: int, s: Q, last_n: int):
    """Yield (n,J_s(k,n),R_{n+1}) using only exact fractions."""
    survival = Q(1)
    for n in range(k, last_n + 1):
        value = survival / (n + s + 1)
        next_survival = survival * n / (n + s + 1)
        assert survival - next_survival == (s + 1) * value
        yield n, value, next_survival
        survival = next_survival


def kernel_entry(k: int, n: int, s: Q) -> Q:
    if n < k:
        return Q(0)
    return list(kernel_rows(k, s, n))[-1][1]


def beta_kernel_entry(k: int, n: int, s: Q) -> Q:
    """Independent beta-integral evaluation from the Yule distribution.

    binom(n-1,k-1)*B(s+k+1,n-k+1); the second beta argument is an integer.
    """
    if n < k:
        return Q(0)
    denominator = Q(1)
    for j in range(n - k + 1):
        denominator *= s + k + 1 + j
    return Q(comb(n - 1, k - 1) * factorial(n - k), 1) / denominator


def determinant(matrix: list[list[Q]]) -> Q:
    """Fraction Gaussian elimination; does not assume triangular form."""
    rows = [row[:] for row in matrix]
    result = Q(1)
    for j in range(len(rows)):
        pivot = next((i for i in range(j, len(rows)) if rows[i][j]), None)
        if pivot is None:
            return Q(0)
        if pivot != j:
            rows[pivot], rows[j] = rows[j], rows[pivot]
            result = -result
        value = rows[j][j]
        result *= value
        for i in range(j + 1, len(rows)):
            multiplier = rows[i][j] / value
            for col in range(j, len(rows)):
                rows[i][col] -= multiplier * rows[j][col]
    return result


def h_kernel_enclosure(k: int, s: Q, last_n: int) -> tuple[Q, Q]:
    total_mass = Q(0)
    reciprocal_sum = Q(0)
    survival = Q(1)
    for n, value, survival in kernel_rows(k, s, last_n):
        total_mass += value
        reciprocal_sum += value / n
    exact_mass_tail = survival / (s + 1)
    assert total_mass + exact_mass_tail == Q(1) / (s + 1)
    reciprocal_tail_bound = exact_mass_tail / (last_n + 1)
    return reciprocal_sum, reciprocal_sum + reciprocal_tail_bound


def h_square_series_enclosure(s: Q, terms: int) -> tuple[Q, Q]:
    """Elementary integral-test bounds for the positive reciprocal-square tail.

    For z>0: 1/z <= sum_{j>=0} 1/(z+j)^2 <= 1/z+1/z^2.
    """
    x = s + 2
    finite = sum((Q(1) / (x + j) ** 2 for j in range(terms)), Q(0))
    z = x + terms
    return x * (finite + Q(1) / z) - 1, x * (finite + Q(1) / z + Q(1) / z**2) - 1


def h_quadrature(s: Q) -> mp.mpf:
    """Evaluate the integral independently of the polygamma implementation."""
    x = mpq(s) + 2

    def integrand(u):
        if u == 0 or u == 1:
            return mp.mpf(0)
        delta = 1 - u
        if abs(delta) < mp.mpf("1e-8"):
            # -log(u)/(1-u)-1 = sum_{j>=1} (1-u)^j/(j+1).
            bracket = sum(delta**j / (j + 1) for j in range(1, 12))
        else:
            bracket = -mp.log(u) / delta - 1
        return x * u ** (x - 1) * bracket

    return mp.quad(integrand, [0, mp.mpf("0.25"), mp.mpf("0.75"), 1])


def verify_symbolic_normal_forms() -> None:
    s, psi = sp.symbols("s psi")
    a, b = sp.symbols("a b")
    commutator = ((a + 1/(b+1)) * (b + 1/(a+2))
                  - (b + 1/(a+1)) * (a + 1/(b+2)))
    expected_commutator = (a-b)*(a*b-1)/((a+1)*(a+2)*(b+1)*(b+2))
    assert sp.cancel(commutator - expected_commutator) == 0
    assert commutator.subs({a: 2, b: 1}) == sp.Rational(1, 72)
    print("PASS  exact two-core path-product discrepancy; value 1/72 at (2,1)")
    forms = {}
    for k in range(2, 13):
        p = sp.rf(s + 2, k - 1) / sp.factorial(k - 1)
        q = sp.cancel(p * sum(sp.factorial(n - 1) / (n * sp.rf(s + 2, n)) for n in range(1, k)))
        assert sp.denom(q) == 1 or sp.denom(q).is_number
        sp.Poly(q, s)  # Fails if a parameter denominator remains.
        forms[k] = (sp.expand(p), sp.expand(q))
    for k in range(2, 12):
        p, q = forms[k]
        p_next, q_next = forms[k + 1]
        assert sp.simplify((p_next * psi - q_next) - (s + k + 1) / k * (p * psi - q) + sp.Rational(1, k**2)) == 0

    h = (s + 2) * psi - 1
    h_next = (s + 3) * (psi - 1 / (s + 2) ** 2) - 1
    assert sp.cancel((s + 2) ** 2 * h_next - (s + 2) * (s + 3) * h + 1) == 0

    p2, q2 = forms[2]
    p3, q3 = forms[3]
    cancellation = sp.simplify((p3 * psi - q3) - (s + 3) / 2 * (p2 * psi - q2))
    assert cancellation == -sp.Rational(1, 4)
    print("PASS  symbolic normal forms H_k=p_k*psi_1(s+2)-Q_k, k=2..12")
    print("PASS  H_(k+1)=((s+k+1)/k)*H_k-1/k^2, k=2..11")
    print("PASS  (s+2)^2*H(s+1)-(s+2)*(s+3)*H(s)+1 = 0")
    print("PASS  rational cancellation: H_3-(s+3)*H_2/2 = -1/4")
    print("FORM  H_2+H_3 = ((s+2)*(s+5)/2)*psi_1(s+2)-(2*s+11)/4")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cutoff", type=int, default=2048, help="terminal degree cutoff for exact kernel enclosures")
    parser.add_argument("--square-terms", type=int, default=1024, help="terms in exact reciprocal-square enclosures")
    args = parser.parse_args()
    if args.cutoff < 8 or args.square_terms < 1:
        parser.error("cutoff must be at least 8 and square-terms positive")
    mp.mp.dps = 70
    samples = (Q(0), Q(113, 200), Q(1133, 2000), Q(2))

    for s in samples:
        for k in range(2, 8):
            for n in range(k, 25):
                assert kernel_entry(k, n, s) == beta_kernel_entry(k, n, s)
        matrix = [[kernel_entry(k, n, s) for n in range(2, 8)] for k in range(2, 8)]
        det = determinant(matrix)
        expected = Q(1)
        for k in range(2, 8):
            expected /= k + s + 1
        assert det == expected and det > 0
        print(f"PASS  exact kernel, beta formula, telescoping recurrence; s={s}")
        print(f"RANK  det J_s[k,n]_(k,n=2..7) = {det}")

    verify_symbolic_normal_forms()

    for s in samples:
        kernel_lo, kernel_hi = h_kernel_enclosure(2, s, args.cutoff)
        square_lo, square_hi = h_square_series_enclosure(s, args.square_terms)
        lo, hi = max(kernel_lo, square_lo), min(kernel_hi, square_hi)
        assert lo <= hi
        special = (mpq(s) + 2) * mp.polygamma(1, mpq(s) + 2) - 1
        integral = h_quadrature(s)
        assert abs(special - integral) < mp.mpf("1e-55")
        assert mpq(lo) <= special <= mpq(hi)
        assert mpq(lo) <= integral <= mpq(hi)
        residual = (mpq(s) + 2) ** 2 * ((mpq(s) + 3) * mp.polygamma(1, mpq(s) + 3) - 1)
        residual -= (mpq(s) + 2) * (mpq(s) + 3) * special
        residual += 1
        assert abs(residual) < mp.mpf("1e-60")
        print(f"VALUE s={s}: H(s) = {mp.nstr(special, 40)}")
        print("BOUND exact positive-series enclosure, rounded outward: ["
              + outward_decimal(lo, 18, False) + ", " + outward_decimal(hi, 18, True) + "]")
        print(f"CHECK quadrature difference={mp.nstr(abs(integral-special), 5)}; recurrence residual={mp.nstr(abs(residual), 5)}")

    h0 = 2 * mp.polygamma(1, 2) - 1
    assert abs(h0 - (mp.pi**2 / 3 - 3)) < mp.mpf("1e-60")
    print("PASS  H(0)=pi^2/3-3 (numerical consistency)")
    print("NOTE  No finite characteristic equation for the friend-tree exponent is asserted.")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
