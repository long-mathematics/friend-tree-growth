"""Rational global residual certificates for the two-core gain phase.

States have root degree D>=D0 and one child of degree E>=2.  The
phase ends when either vertex promotes a leaf, or the root dies.
All leaf gains, including the two reciprocal cross-inputs, are kept.
The output is not the full friend-tree renewal exponent.
"""
from fractions import Fraction as Q
from math import comb
from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING
from collections import defaultdict
from pathlib import Path
import json
import time


def neg_binom(n,r):
    if n==0:return Q(int(r==0))
    return Q((-1)**r*comb(n+r-1,r))


def action(lam,i,j,M,K):
    out=defaultdict(Q)
    out[i,j]+=lam-1
    out[i-1,j]+=1
    out[i,j-1]+=1
    out[i+1,j]-=1
    for r in range(M-i+2):
        t=neg_binom(i,r)
        out[i+r-1,j]-=t
        out[i+r,j]+=2*t
        out[i+r,j+1]-=t
    for r in range(K-j+2):
        t=neg_binom(j,r)
        out[i,j+r-1]-=t
        out[i,j+r]+=t
        out[i+1,j+r]-=t
    return {key:value for key,value in out.items() if value}


def bivariate(lam,M,K,rhs):
    accumulated=defaultdict(Q)
    coeff={}
    for total in range(M+K+1):
        for i in range(max(0,total-K),min(M,total)+1):
            j=total-i
            ai=(rhs.get((i,j),Q(0))-accumulated[i,j])/(lam+2+i+j)
            coeff[i,j]=ai
            if not ai:continue
            terms=action(lam,i,j,M,K)
            assert terms[i,j]==lam+2+i+j
            for key,value in terms.items():accumulated[key]+=ai*value
    for key,value in rhs.items():accumulated[key]-=value
    for (i,j),value in accumulated.items():
        if i<0 or j<0 or (i<=M and j<=K):assert value==0
    residual={key:value for key,value in accumulated.items() if value}
    return coeff,residual


def tail_bound(coeff,residual,D0,P,M,K):
    x,y=Q(1,D0),Q(1,P)
    bound=sum(abs(value)*x**i*y**j for (i,j),value in residual.items())
    for (i,j),value in coeff.items():
        if i:
            first=comb(M+1,M-i+2)
            bound+=abs(value)*y**j*first*(x**(M+1)+(2+y)*x**(M+2))
        if j:
            first=comb(K+1,K-j+2)
            bound+=abs(value)*x**i*first*(y**(K+1)+(1+x)*y**(K+2))
    return bound


def strip_coefficients(lam,coeff,P,M,K,rhs):
    table=[{} for _ in range(M+1)]
    for i in range(M+1):
        table[i][P]=sum(coeff[i,j]/Q(P)**j for j in range(K+1))
        for E in range(P-1,1,-1):
            target=sum(value/Q(E)**j for (ii,j),value in rhs.items() if ii==i)
            if i:target+=table[i-1][E]+table[i-1][E+1]
            for ell in range(1,i):
                r=i-ell
                factor=-neg_binom(ell,r+1)+(2-Q(1,E))*neg_binom(ell,r)
                target-=factor*table[ell][E]
            table[i][E]=((E-1)*table[i][E+1]+target)/(lam+i+1+E-Q(1,E))
    return table


def strip_bound(lam,table,E,D0,M,rhs):
    out=defaultdict(Q)
    for i in range(M+1):
        ai,bi=table[i][E],table[i][E+1]
        out[i]+=(lam+E-1)*ai-(E-1)*bi
        out[i-1]+=ai
        out[i+1]-=ai+bi
        for r in range(M-i+2):
            t=neg_binom(i,r)
            out[i+r-1]-=ai*t
            out[i+r]+=(2-Q(1,E))*ai*t
    for (i,j),value in rhs.items():out[i]-=value/Q(E)**j
    assert all(out[i]==0 for i in range(-1,M+1))
    x=Q(1,D0)
    bound=sum(abs(value)*x**i for i,value in out.items() if value)
    for i in range(1,M+1):
        first=comb(M+1,M-i+2)
        bound+=abs(table[i][E])*first*(x**(M+1)+(2+Q(1,E))*x**(M+2))
    return bound


def root_strip_coefficients(lam,coeff,D0,M,K,rhs):
    table=[{} for _ in range(K+1)]
    for j in range(K+1):
        table[j][D0]=sum(coeff[i,j]/Q(D0)**i for i in range(M+1))
        for D in range(D0-1,1,-1):
            target=sum(value/Q(D)**i for (i,jj),value in rhs.items() if jj==j)
            if j:target+=table[j-1][D+1]
            for ell in range(1,j):
                r=j-ell
                factor=-neg_binom(ell,r+1)+(1-Q(1,D))*neg_binom(ell,r)
                target-=factor*table[ell][D]
            table[j][D]=((D-2)*table[j][D+1]+target)/(lam+j+D-Q(2,D))
    return table


def root_strip_bound(lam,table,D,P,K,rhs):
    out=defaultdict(Q)
    for j in range(K+1):
        aj,bj=table[j][D],table[j][D+1]
        out[j]+=(lam+D-1-Q(1,D))*aj-(D-2)*bj
        out[j-1]+=aj
        out[j+1]-=bj
        for r in range(K-j+2):
            t=neg_binom(j,r)
            out[j+r-1]-=aj*t
            out[j+r]+=(1-Q(1,D))*aj*t
    for (i,j),value in rhs.items():out[j]-=value/Q(D)**i
    assert all(out[j]==0 for j in range(-1,K+1))
    y=Q(1,P)
    bound=sum(abs(value)*y**j for j,value in out.items() if value)
    for j in range(1,K+1):
        first=comb(K+1,K-j+2)
        bound+=abs(table[j][D])*first*(y**(K+1)+(1+Q(1,D))*y**(K+2))
    return bound


def certify(lam,D0,P,M,K,rhs):
    assert lam>0 and D0>=2 and P>=3 and M>=1 and K>=1
    coeff,residual=bivariate(lam,M,K,rhs)
    table=strip_coefficients(lam,coeff,P,M,K,rhs)
    root_table=root_strip_coefficients(lam,coeff,D0,M,K,rhs)
    bounds=[("corner",tail_bound(coeff,residual,D0,P,M,K))]
    bounds.extend((f"E={E}",strip_bound(lam,table,E,D0,M,rhs)) for E in range(2,P))
    bounds.extend((f"D={D}",root_strip_bound(lam,root_table,D,P,K,rhs)) for D in range(2,D0))
    worst_E,eps=max(bounds,key=lambda item:item[1])
    killing=lam+Q(1,2)
    error=eps/killing
    values={}
    for E in range(2,P+1):
        values[D0,E]=sum(table[i][E]/Q(D0)**i for i in range(M+1))
    for D in range(2,D0):
        values[D,P]=sum(root_table[j][D]/Q(P)**j for j in range(K+1))
    for D in range(D0-1,1,-1):
        for E in range(P-1,1,-1):
            source=sum(v/Q(D)**i/Q(E)**j for (i,j),v in rhs.items())
            values[D,E]=((D-2+Q(1,E))*values[D+1,E]
                         +(E-1+Q(1,D))*values[D,E+1]+source)/(lam+D+E-1-Q(1,D))
    center=values[2,2]
    return center-error,center+error,{"center":center,"error":error,
            "residual":eps,"worst_E":worst_E,"killing_lower":killing,
            "value_at_D0_E2":values[D0,2]}


def decimal(value,precision=55,rounding=ROUND_FLOOR):
    with localcontext() as c:
        c.prec=precision;c.rounding=rounding
        return str(Decimal(value.numerator)/Decimal(value.denominator))


def main():
    s=Q(99,175);mark=Q(1,2);lam=s+mark
    sources={"root_promotion":{(0,0):Q(1),(1,0):Q(-2)},
             "child_promotion":{(0,0):Q(1),(0,1):Q(-1)},
             "discounted_lifetime":{(0,0):Q(1)}}
    output=[]
    for M,K,P in ((6,6,20),(10,10,24),(14,14,32),(18,18,40),(22,22,48)):
        for label,rhs in sources.items():
            start=time.perf_counter()
            low,high,proof=certify(lam,20,P,M,K,rhs)
            row={"source":label,"s":str(s),"root_mark":str(mark),"D":2,"E":2,
                 "D_asymptotic_cutoff":20,
                 "D_order":M,"E_order":K,"E_cutoff":P,
                 "lower":decimal(low),"upper":decimal(high,rounding=ROUND_CEILING),
                 "width":decimal(high-low,rounding=ROUND_CEILING),
                 "worst_E":proof["worst_E"],"seconds":time.perf_counter()-start,
                 "width_below_1e_minus_20":high-low<Q(1,10**20)}
            output.append(row);print(json.dumps(row),flush=True)
    Path(__file__).with_name("two_core_phase.json").write_text(json.dumps(output,indent=2)+"\n")


if __name__=="__main__":main()
