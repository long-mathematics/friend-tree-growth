"""Exact rational asymptotic barriers for the physical one-core sector.

The output encloses c_D(lambda), the discounted first-promotion mass
(equivalently direct-birth toll with unit newborn payoff) before the
first promotion or root death.  It is not the full physical trigger.
"""
from fractions import Fraction as Q
from math import comb
from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING
import json
from pathlib import Path


def add(p,q):
    z=[Q(0)]*max(len(p),len(q))
    for i,a in enumerate(p):z[i]+=a
    for i,a in enumerate(q):z[i]+=a
    return z


def scale(p,a):return [a*x for x in p]


def mul(p,q):
    z=[Q(0)]*(len(p)+len(q)-1)
    for i,a in enumerate(p):
        for j,b in enumerate(q):z[i+j]+=a*b
    return z


def shifted(p):
    return [sum(p[i]*comb(i,j) for i in range(j,len(p)))
            for j in range(len(p))]


def coefficients(lam,order,reward=(Q(1),Q(-1))):
    assert lam>0 and order>=0 and len(reward)<=order+2
    a=[reward[0]/(lam+1)]
    for m in range(1,order+1):
        total=Q(0)
        for k in range(m):
            r=m-k
            if k==0:factor=-1 if r==1 else 0
            else:
                factor=(-1)**r*(comb(k+r,r+1)+comb(k+r-1,r))-(r==1)
            total+=a[k]*factor
        target=reward[m] if m<len(reward) else Q(0)
        a.append((target-total)/(lam+m+1))
    return a


def residual_numerator(lam,a,reward=(Q(1),Q(-1))):
    m=len(a)-1
    numerator=list(reversed(a))
    one_plus=[Q(comb(m,j)) for j in range(m+1)]
    first=mul(mul([Q(-1),lam,Q(1)],numerator),one_plus)
    second=[Q(0)]*(m+1)+mul([Q(-1),Q(1)],shifted(numerator))
    third=[Q(0)]*(2*m+2)
    for exponent,coefficient in enumerate(reward):
        assert m+1-exponent>=0
        term=[Q(0)]*(m+1-exponent)+scale(one_plus,coefficient)
        third=add(third,term)
    residual=add(add(first,scale(second,-1)),scale(third,-1))
    assert all(x==0 for x in residual[m+1:])
    return residual[:m+1]


def barrier(lam,cutoff,order,reward=(Q(1),Q(-1))):
    assert lam>0 and cutoff>=2 and order>=0
    a=coefficients(lam,order,reward)
    residual=residual_numerator(lam,a,reward)
    C=sum(abs(c)*Q(cutoff)**(i-order) for i,c in enumerate(residual))
    power=order+1
    kappa=lam+1-Q(1,cutoff)+Q(power*(cutoff-1),cutoff+power)
    error=C/kappa/Q(cutoff)**power
    center=sum(c/Q(cutoff)**i for i,c in enumerate(a))
    return center-error,center+error, {"residual_C":C,"kappa":kappa,
                                    "center":center,"error":error}


def enclosure(lam,start,cutoff,order,reward=(Q(1),Q(-1))):
    assert lam>0 and start>=2 and cutoff>=start and order>=0
    low,high,proof=barrier(lam,cutoff,order,reward)
    for d in reversed(range(start,cutoff)):
        denominator=lam+d-Q(1,d)
        current_reward=sum(x/Q(d)**i for i,x in enumerate(reward))
        low=((d-1)*low+current_reward)/denominator
        high=((d-1)*high+current_reward)/denominator
    return low,high,proof


def decimal(x,precision=65,rounding=ROUND_FLOOR):
    with localcontext() as c:
        c.prec=precision
        c.rounding=rounding
        return str(Decimal(x.numerator)/Decimal(x.denominator))


def main():
    s=Q(99,175)
    rows=[]
    for mark in (Q(1,2),Q(1,20)):
        lam=s+mark
        for cutoff,order in ((20,8),(20,16),(32,16),(32,24),(64,24),(64,40),(96,48)):
            low,high,proof=enclosure(lam,20,cutoff,order)
            assert low>0 and high<1/(lam+1)
            row={"s":str(s),"mark":str(mark),"lambda":str(lam),
                 "start_degree":20,"cutoff":cutoff,"asymptotic_order":order,
                 "lower":decimal(low),"upper":decimal(high,rounding=ROUND_CEILING),
                 "width":decimal(high-low,rounding=ROUND_CEILING),
                 "width_below_1e_minus_25":high-low<Q(1,10**25)}
            rows.append(row)
            print(json.dumps(row),flush=True)
            if cutoff==32 and order==24:
                row["exact_lower_fraction"]=str(low)
                row["exact_upper_fraction"]=str(high)
    Path(__file__).with_name("star_boundary_probe.json").write_text(json.dumps(rows,indent=2)+"\n")
    first_promotion=[]
    for mark in (Q(1,2),Q(1,20)):
        lam=s+mark
        cl,ch,_=enclosure(lam,20,32,24)
        ml,mh,_=enclosure(lam,20,32,24,(Q(0),Q(1),Q(-1)))
        coeff_low=(1+1/lam)*cl-2*mh/lam
        coeff_high=(1+1/lam)*ch-2*ml/lam
        copy_low=(Q(1,20)*cl-mh)/(lam+Q(3,2)+Q(1,20))
        copy_high=(Q(1,20)*ch-ml)/(lam+Q(3,2)+Q(1,20))
        v20_lower=1/(2*(s+Q(1,20)+Q(3,2)))
        assert coeff_low>ch
        assert copy_low>0
        first_promotion.append({
            "s":str(s),"mark":str(mark),"start_degree":20,
            "promotion_inverse_degree_moment_lower":decimal(ml),
            "promotion_inverse_degree_moment_upper":decimal(mh,rounding=ROUND_CEILING),
            "root_direct_coefficient_lower":decimal(coeff_low),
            "root_direct_coefficient_upper":decimal(coeff_high,rounding=ROUND_CEILING),
            "coefficient_width":decimal(coeff_high-coeff_low,rounding=ROUND_CEILING),
            "unconditional_full_response_lower":decimal(v20_lower*coeff_low),
            "one_core_birth_only_lower":decimal(v20_lower*cl),
            "additional_virgin_copy_coefficient_lower":decimal(copy_low),
            "additional_virgin_copy_coefficient_upper":decimal(copy_high,rounding=ROUND_CEILING),
            "copy_augmented_full_response_lower":decimal(v20_lower*(coeff_low+copy_low)),
            "copy_augmented_lower_fraction":str(v20_lower*(coeff_low+copy_low)),
            "full_response_lower_fraction":str(v20_lower*coeff_low),
            "scope":"The coefficient includes the first-promotion continuation lower bound; it is a lower bound on the full response, not an enclosure of it."
        })
    Path(__file__).with_name("star_first_promotion.json").write_text(json.dumps(first_promotion,indent=2)+"\n")
    print(json.dumps(first_promotion,indent=2))


if __name__=="__main__":main()
