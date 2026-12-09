"""Finite exact checks of the denominator budget and cofactor recovery.

Uses the actual moment data already loaded by pade_probe.py.  No
asymptotic height or critical-error conclusion is inferred from these
finite checks.
"""
from fractions import Fraction as Q
from math import factorial, lcm
from pathlib import Path
import json

from pade_probe import D

BASE = Path(__file__).resolve().parent


def poly_product(a,b):
    out=[Q(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            out[i+j]+=x*y
    return out


def main():
    budget=[1]
    for k in range(1,len(D)+1):
        budget.append(budget[-1]*lcm(*range(1,max(k+2,20)+1)))
        assert (budget[k]*D[k-1]).denominator==1
    reciprocal=[Q(1)]
    for k in range(1,len(D)+1):
        reciprocal.append(sum(D[i-1]*reciprocal[k-i] for i in range(1,k+1)))
        assert (budget[k]*reciprocal[k]).denominator==1
        assert abs(reciprocal[k])<=8**k*factorial(k)
    for a in range(len(budget)):
        for b in range(len(budget)-a):
            assert budget[a+b]%(budget[a]*budget[b])==0

    records=json.loads((BASE/"pade_probe.json").read_text())["pade"]
    previous_r=[Q(1)]
    previous_q=[Q(1)]
    checks=[]
    for row in records:
        degree=row["order"]
        r=list(map(Q,row["primitive_critical_polynomial_s_ascending"]))
        monic_q=list(reversed(list(map(Q,row["pade_denominator_z"]))))
        q=[r[-1]*x for x in monic_q]
        recovered=[sum(r[u]*reciprocal[u-e] for u in range(e,degree+1))
                   for e in range(degree+1)]
        assert q==recovered
        assert all((budget[degree]*x).denominator==1 for x in q)
        left=poly_product(r,previous_q)
        right=poly_product(previous_r,q)
        constant=[x-y for x,y in zip(left,right)]
        assert constant[0]!=0 and all(x==0 for x in constant[1:])
        assert (budget[degree]*constant[0]).denominator==1
        assert abs(constant[0])>=Q(1,budget[degree])
        checks.append({"degree":degree,
                       "budget_decimal_digits":len(str(budget[degree])),
                       "cofactor_recovered":True,
                       "constant_bezout_identity":True,
                       "budget_clears_bezout_constant":True})
        previous_r,previous_q=r,q

    output={"status":"all exact assertions passed",
            "moment_and_reciprocal_coefficients_checked":len(D),
            "paired_polynomials":checks,
            "scope":"Finite verification only; no subquadratic primitive-height bound or critical-value decay is asserted."}
    (BASE/"paired_height_checkdata.json").write_text(json.dumps(output,indent=2)+"\n")
    print(json.dumps(output,indent=2))


if __name__=="__main__":
    main()
