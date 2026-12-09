"""Exact algebra checks for the physical factorial signed filters.

Run with Python 3 and SymPy.  The checks do not assert positivity of
(A+2)^m h for m>1 or a real-error bound for the selected-prime square.
"""
from fractions import Fraction as F
import json
from pathlib import Path
import sympy as S


def main():
    x, s, c, p, k = S.symbols("x s c p k")
    ell, v0, v1, denominator = S.symbols("ell v0 v1 denominator")

    # c=N+5/2 and denominator=(s+5/2)_N.  These are formal variables.
    l1 = ell - v0 / (denominator * (s + c))
    l2 = l1 - v1 / (denominator * (s + c) * (s + c + 1))

    first_alpha = ((2-c)/(s+2), (s+c)/(s+2))
    assert S.cancel(sum(first_alpha)-1) == 0
    first_finite = ell-v0/((s+2)*denominator)
    assert S.cancel(first_alpha[0]*ell+first_alpha[1]*l1-first_finite) == 0
    first_q = first_alpha[0]+first_alpha[1]*(x+c)/(s+c)
    assert S.cancel(first_q-(x+2)/(s+2)) == 0

    alpha = (
        (1-p*c)**2/(p*s+1)**2,
        (2*p-p**2*(2*c+1))*(s+c)/(p*s+1)**2,
        p**2*(s+c)*(s+c+1)/(p*s+1)**2,
    )
    assert S.cancel(sum(alpha)-1) == 0
    prime_q = sum(alpha[j]*S.rf(x+c,j)/S.rf(s+c,j) for j in range(3))
    assert S.cancel(prime_q-(p*x+1)**2/(p*s+1)**2) == 0
    prime_finite = ell-(p**2*v1+(p**2*(s-c)+2*p)*v0)/((p*s+1)**2*denominator)
    assert S.cancel(sum(a*l for a,l in zip(alpha,(ell,l1,l2)))-prime_finite) == 0

    # After a common (-1)^k/2 is removed, the three leading residues
    # are k, -2(k+1), and k+2.  No heuristic p-adic limit is taken.
    assert S.expand(k-2*(k+1)+(k+2)) == 0

    # For every tested degree, division followed by conversion into
    # the monic rising basis retains the highest moment coefficient.
    leading_checks=[]
    for m in range(1,7):
        q=(x+2)**m/(s+2)**m
        d=S.cancel((q-1)/(x-s))
        remaining=S.Poly(d,x)
        coefficients={}
        for j in reversed(range(m)):
            coef=remaining.coeff_monomial(x**j)
            coefficients[j]=coef
            remaining=S.Poly(S.expand(remaining.as_expr()-coef*S.rf(x+c,j)),x)
        assert remaining.as_expr()==0
        assert S.cancel(coefficients[m-1]-1/(s+2)**m)==0
        leading_checks.append(m)

    # U has mark 1/2 and two leaf children.  Its four row contributions
    # are: leaf gain at 2, promotion at 2/3, direct birth at 2/3,
    # and diagonal -19/6.  The corresponding Ah scores follow directly
    # from the direct-virgin/copy rates.
    ah_u=F(1,3)
    a2h_u=2*F(3,8)+F(2,3)*F(1,6)+F(2,3)*F(-11,12)-F(19,6)*ah_u
    assert a2h_u==F(-29,36)
    counterexamples={}
    for prime in (23,29,31):
        value=prime**2*a2h_u+2*prime*ah_u
        assert value==F(prime*(24-29*prime),36)<0
        counterexamples[str(prime)]=str(value)

    output={
        "status":"all exact assertions passed",
        "symbolic_checks":[
            "first-filter normalization, basis expansion, finite residual",
            "prime-square normalization, basis expansion, finite residual",
            "selected-prime leading residue cancellation",
        ],
        "monic_rising_basis_leading_coefficient_degrees":leading_checks,
        "size_three_star_Ah":str(ah_u),
        "size_three_star_A2h":str(a2h_u),
        "prime_square_negative_score_values":counterexamples,
        "scope":"No positivity assertion for (A+2)^m h with m>1; no real-error or nonvanishing assertion for the selected-prime filter.",
    }
    target=Path(__file__).with_name("signed_filter_checkdata.json")
    target.write_text(json.dumps(output,indent=2)+"\n")
    print(json.dumps(output,indent=2))


if __name__=="__main__":
    main()
