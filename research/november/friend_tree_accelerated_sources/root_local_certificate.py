#!/usr/bin/env python3
"""All-tree residual certificate for a bounded quadratic root-local score.

Only standard-library exact fractions are used. This certifies a global
primal starting score, not a new exponent endpoint.
"""
from fractions import Fraction as Q
from itertools import product
from math import comb
from pathlib import Path
import json
import time

DIM=4
ZERO=(0,)*DIM

def const(x):return {ZERO:Q(x)} if x else {}
def variable(i):
    k=list(ZERO);k[i]=1;return {tuple(k):Q(1)}
def add(*ps):
    out={}
    for p in ps:
        for k,v in p.items():out[k]=out.get(k,Q(0))+v
    return {k:v for k,v in out.items() if v}
def scale(p,a):return {k:v*a for k,v in p.items() if v*a}
def mul(p,q):
    out={}
    for a,x in p.items():
        for b,y in q.items():
            k=tuple(i+j for i,j in zip(a,b));out[k]=out.get(k,Q(0))+x*y
    return {k:v for k,v in out.items() if v}
def power(p,n):
    out=const(1)
    for _ in range(n):out=mul(out,p)
    return out

def compose(p,args):
    out={}
    for a,v in p.items():
        term=const(v)
        for t,n in zip(args,a):term=mul(term,power(t,n))
        out=add(out,term)
    return out

# F(p,b)=553777/10^6 +856952/10^6 b -816192/10^6 p
#       -142754/10^6 b^2 -177920/10^6 pb +1632384/10^6 p^2.
FCOEFF={(0,0):Q(553777,10**6),(0,1):Q(856952,10**6),
        (1,0):Q(-816192,10**6),(0,2):Q(-142754,10**6),
        (1,1):Q(-177920,10**6),(2,0):Q(1632384,10**6)}
S=Q(99,175)
EPS=Q(8,25)


def residual_polynomials():
    p,b,q,c=[variable(i) for i in range(4)]
    onep=add(const(1),p);oneq=add(const(1),q)
    dp=power(onep,2);dq=power(oneq,2)
    f={}
    sharp={}
    for (i,j),v in FCOEFF.items():
        f=add(f,scale(mul(power(p,i),power(b,j)),v))
        sharp=add(sharp,scale(mul(mul(power(p,i),power(add(b,p),j)),
                                  power(onep,2-i-j)),v))
    dn=add(sharp,scale(mul(dp,f),-1))
    assert all(k[0]>=1 for k in dn)
    an={tuple([k[0]-1,*k[1:]]):v for k,v in dn.items()}
    minus=add(compose(f,[p,add(b,scale(p,-1)),q,c]),scale(f,-1))
    child_dn=compose(dn,[q,c,p,b])
    w=add(const(1),scale(b,-1),scale(p,-1))
    base=add(b,scale(f,-S),mul(b,minus))
    denominator=mul(dp,dq)
    numerator=add(mul(base,denominator),
                  mul(mul(add(b,mul(w,q)),an),dq),
                  mul(mul(w,child_dn),dp))
    # Map p=x/2, b=(1-x/2)u, q=y/2, c=(1-y/2)v.
    x,u,y,v=[variable(i) for i in range(4)]
    args=[scale(x,Q(1,2)),mul(add(const(1),scale(x,Q(-1,2))),u),
          scale(y,Q(1,2)),mul(add(const(1),scale(y,Q(-1,2))),v)]
    n=compose(numerator,args);d=compose(denominator,args)
    return add(scale(d,EPS),n),add(scale(d,EPS),scale(n,-1))


def bernstein(poly):
    degrees=tuple(max((k[i] for k in poly),default=0) for i in range(DIM))
    out={}
    for k in product(*(range(n+1) for n in degrees)):
        total=Q(0)
        for a,v in poly.items():
            if all(ai<=ki for ai,ki in zip(a,k)):
                factor=v
                for ki,ai,di in zip(k,a,degrees):factor*=Q(comb(ki,ai),comb(di,ai))
                total+=factor
        out[k]=total
    return degrees,out


def split(coeff,degrees,axis):
    left={};right={};n=degrees[axis]
    others=[i for i in range(DIM) if i!=axis]
    for vals in product(*(range(degrees[i]+1) for i in others)):
        key=[0]*DIM
        for i,a in zip(others,vals):key[i]=a
        keys=[]
        for a in range(n+1):key[axis]=a;keys.append(tuple(key))
        line=[coeff[k] for k in keys]
        left[keys[0]]=line[0];right[keys[n]]=line[n]
        for level in range(1,n+1):
            line=[(line[i]+line[i+1])/2 for i in range(len(line)-1)]
            left[keys[level]]=line[0];right[keys[n-level]]=line[-1]
    return left,right


def certify(poly):
    degrees,initial=bernstein(poly)
    queue=[(initial,0)]
    accepted=0;maxdepth=0;minlower=None;split_count=0
    while queue:
        coeff,depth=queue.pop()
        lower=min(coeff.values())
        if lower>=0:
            accepted+=1;maxdepth=max(maxdepth,depth)
            minlower=lower if minlower is None else min(minlower,lower)
            continue
        assert max(coeff.values())>0,'negative box'
        assert depth<40,'subdivision budget exhausted'
        scores=[]
        for i,n in enumerate(degrees):
            diffs=[]
            for k,v in coeff.items():
                if k[i]<n:
                    kk=list(k);kk[i]+=1
                    diffs.append(abs(coeff[tuple(kk)]-v))
            scores.append(max(diffs,default=Q(0)))
        axis=max(range(DIM),key=lambda i:scores[i])
        a,b=split(coeff,degrees,axis)
        queue.append((a,depth+1));queue.append((b,depth+1));split_count+=1
    return {'degrees':degrees,'accepted_boxes':accepted,'splits':split_count,
            'maximum_depth':maxdepth,'minimum_Bernstein_lower':str(minlower)}


def main():
    start=time.perf_counter()
    polys=residual_polynomials()
    proof=[certify(p) for p in polys]
    fJ=sum(v*Q(1,2)**(i+j) for (i,j),v in FCOEFF.items())
    receipt={'status':'PASS','s':str(S),'global_primal_defect_bound':str(EPS),
        'score_coefficients_p_b':[[i,j,str(v)] for (i,j),v in FCOEFF.items()],
        'score_at_newborn':str(fJ),'score_at_newborn_decimal':float(fJ),
        'certificate':'Exact nonnegative Bernstein coefficients after subdivision for epsilon times denominator plus/minus the all-tree residual numerator.',
        'domain':'p,q in[0,1/2], b in[0,1-p], c in[0,1-q]; contains every physical root and child degree/core-degree pair.',
        'inequalities':proof,'seconds':time.perf_counter()-start,
        'scope':'Global bounded primal starting score; no new exponent endpoint and no geometric convergence claimed.'}
    Path(__file__).with_suffix('.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(receipt,indent=2))

if __name__=='__main__':main()
