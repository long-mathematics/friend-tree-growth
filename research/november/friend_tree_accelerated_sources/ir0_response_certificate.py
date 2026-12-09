"""All-degree certificate for the IR-0 first interaction response.

Exact rational tail barriers and positive recurrences prepare input for the
integer pair-resolvent checker.  The independent-core genealogy is already
resummed; no bound on the total number of cores is imposed.
"""
from collections import defaultdict
from fractions import Fraction as Q
from math import comb
from pathlib import Path
from decimal import Decimal, localcontext, ROUND_CEILING, ROUND_FLOOR
import argparse
import json
import subprocess
import time

HERE=Path(__file__).parent
SCALE=1<<52
DEN=10**12
MU_LO=482266918323
MU_HI=482266918324


def down(x):
    x=Q(x)*SCALE
    return x.numerator//x.denominator


def up(x):
    x=Q(x)*SCALE
    return -((-x.numerator)//x.denominator)


def ceildiv(a,b):
    return (a+b-1)//b


def dec(x,rounding=ROUND_CEILING):
    with localcontext() as ctx:
        ctx.prec=45;ctx.rounding=rounding
        return str(Decimal(x.numerator)/Decimal(x.denominator))


def polynomial_coefficients(s,order):
    p={0:[1/s]}
    # p_j are coefficients of H_s=1/s+sum p_j(c)/D^j.
    for n in range(1,order+1):
        rhs=[Q(0)]*(n+1)
        if n==1:
            rhs[1]=-1
        for j in range(1,n):
            for r,value in enumerate(p[j]):
                rhs[r]-=(-1)**(n-j)*comb(n,j-1)*value
                rhs[r+1]+=(-1)**(n-1-j)*comb(n-1,j-1)*value
        if n>=2:
            old=p[n-1]
            for k in range(n):
                rhs[k+1]+=old[k]-sum(old[r]*comb(r,k) for r in range(k,n))
        a=[Q(0)]*(n+1)
        for k in range(n,-1,-1):
            a[k]=(rhs[k]+sum(a[r]*comb(r,k) for r in range(k+1,n+1)))/(s+n)
        p[n]=a
    return p


def cleared_residual(s,p,order):
    """Coefficients of (1+x)^order [(s-G)F-b], x=1/D."""
    out=defaultdict(Q)
    for j,poly in p.items():
        for r,a in enumerate(poly):
            for k in range(order+1):
                out[j+k,r]+=s*a*comb(order,k)
            # Difference F(x,c)-F(x/(1+x),c), denominator cleared.
            for k in range(order+1):
                difference=comb(order,k)-(comb(order-j,k) if k<=order-j else 0)
                if difference:
                    out[j+k-1,r]+=a*difference
                    out[j+k,r+1]-=a*difference
            # Difference F(c)-F(c+1).
            for rr in range(r):
                shifted=-a*comb(r,rr)
                for k in range(order+1):
                    v=shifted*comb(order,k)
                    out[j+k,rr]+=v
                    out[j+k+1,rr+1]-=v
    for k in range(order+1):
        out[k,0]-=comb(order,k)
        out[k+1,1]+=comb(order,k)
    out={key:value for key,value in out.items() if value}
    assert all(j>=order+1 and r<=order+1 for (j,r) in out)
    return out


class Barriers:
    def __init__(self,s,cutoff,order):
        self.s=Q(s);self.cutoff=cutoff;self.order=order
        self.p=polynomial_coefficients(self.s,order)
        residual=cleared_residual(self.s,self.p,order)
        self.power=order+1;self.shift=3*self.power
        self.M=sum(abs(v)*Q(cutoff)**(self.power-j)*Q(self.shift)**(r-self.power)
                   for (j,r),v in residual.items())
        self.weights=[]
        for j in range(1,order+1):
            shift=3*(j+1)
            coefficient=j*sum(abs(v)*Q(shift)**(r-j-1) for r,v in enumerate(self.p[j]))
            self.weights.append((coefficient,j+1,shift))
        self.weights.append((2*self.M/self.s,self.power,self.shift))
        assert all(Q(1)+Q(1,a)>1 and (1+Q(1,a))**k<Q(3,2)
                   for _,k,a in self.weights)

    def trial(self,d,c):
        return sum(sum(a*c**r for r,a in enumerate(poly))/Q(d)**j
                   for j,poly in self.p.items())

    def error(self,d,c):
        return self.M/self.s*Q(c+self.shift,d)**self.power

    def q_upper(self,d,c,delta):
        assert d>=self.cutoff
        return min(1/self.s,
                   sum(a*Q(c+shift,d)**k for a,k,shift in self.weights)+delta/self.s**2)


def prepare_one_core(lower,upper,cutoff,cap,order):
    lower=Q(lower);upper=Q(upper)
    tails=Barriers(lower,cutoff,order)
    delta=upper-lower
    maximum=up(1/lower)
    states=[(d,c) for d in range(2,cutoff) for c in range(1,min(d+1,cap))]
    values={}
    tail_cache={}
    def h(x):
        d,c=x
        if d==c:
            return 0,0
        if x in values:
            return values[x]
        if d>=cutoff:
            if x not in tail_cache:
                trial=tails.trial(d,c);error=tails.error(d,c)
                lo=max(Q(0),trial-error-delta/lower**2)
                hi=min(1/lower,trial+error)
                assert lo<=hi
                tail_cache[x]=(max(0,down(lo)),min(maximum,up(hi)))
            return tail_cache[x]
        assert c>=cap
        return 0,maximum
    for d,c in reversed(states):
        leaves=d-c
        if not leaves:
            values[d,c]=(0,0)
            continue
        nextd=h((d+1,c));nextc=h((d,c+1))
        lo_n=leaves*(d*nextd[0]+nextc[0]+SCALE)
        hi_n=leaves*(d*nextd[1]+nextc[1]+SCALE)
        lo_d=upper*d+leaves*(d+1)
        hi_d=lower*d+leaves*(d+1)
        values[d,c]=(lo_n*lo_d.denominator//lo_d.numerator,
                     ceildiv(hi_n*hi_d.denominator,hi_d.numerator))
    scores={}
    for d,c in states:
        now=h((d,c));nxt=h((d+1,c))
        scores[d,c]=(max(0,nxt[0]-now[1]),min(maximum,nxt[1]-now[0]))
        assert scores[d,c][0]<=scores[d,c][1]
    superharmonic={}
    def bar(x):
        d,c=x
        if x in superharmonic:
            return superharmonic[x]
        if d>=cutoff:
            return up(tails.q_upper(d,c,delta))
        assert c>=cap
        return maximum
    for d,c in reversed(states):
        bound=scores[d,c][1]
        if d>c:
            bound=max(bound,ceildiv(d*bar((d+1,c))+bar((d,c+1)),d+1))
        superharmonic[d,c]=bound
    return states,values,scores,superharmonic,h,bar,tails


def denominator_certificate():
    delta=Q(1,10**5)
    lo=Q(MU_LO,DEN);hi=Q(MU_HI,DEN)
    left=lo-delta;right=hi+delta
    rows=[]
    for s in (left,right):
        prepared=prepare_one_core(s,s,512,64,16)
        bounds=prepared[1][2,1]
        rows.append((Q(bounds[0],SCALE),Q(bounds[1],SCALE)))
    denominator_low=(1-rows[1][1])/(delta+hi-lo)
    denominator_high=(rows[0][1]-1)/delta
    assert 0<denominator_low<denominator_high
    return denominator_low,denominator_high,rows


def build(cutoff,cap,order,binary):
    start=time.perf_counter()
    lower=Q(MU_LO,DEN);upper=Q(MU_HI,DEN)
    states,hs,qs,bars,h,bar,tails=prepare_one_core(lower,upper,cutoff,cap,order)
    index={x:i for i,x in enumerate(states)}
    qj=bars[2,1]
    cap_upper=up(1/lower)
    boundary=[]
    def lookup(x):
        if x in index:
            return index[x]
        if x not in boundary:
            boundary.append(x)
        return -1-boundary.index(x)
    rows=[]
    for d,c in states:
        nd=lookup((d+1,c)) if d>c else -999999
        nc=lookup((d,c+1)) if d>c else -999999
        rows.append((d,c,*qs[d,c],bars[d,c],nd,nc))
    boundary_rows=[]
    for d,c in boundary:
        bq=bar((d,c))
        if d>=cutoff:
            nb=(Q(qj,SCALE*d)+Q(3*bq,2*SCALE*2))/lower**2
        else:
            nb=Q(cap_upper,SCALE)/lower**2
        boundary_rows.append((d,c,bq,up(nb)))
    path=HERE/f'ir0_response_input_{cutoff}.txt'
    with path.open('w') as out:
        out.write(f'{len(states)} {len(boundary)} {SCALE} {MU_LO} {MU_HI} {DEN} {index[2,1]}\n')
        for row in rows+boundary_rows:
            out.write(' '.join(map(str,row))+'\n')
    result=subprocess.run([str(binary),str(path)],capture_output=True,text=True,check=True)
    computed=json.loads(result.stdout)
    nlo=Q(computed['numerator_lower_integer'],SCALE)
    nhi=Q(computed['numerator_upper_integer'],SCALE)
    dlo,dhi,dchecks=denominator_certificate()
    receipt={'scope':'All-degree, all-core-genealogy enclosure of the IR-0 first interaction secular coefficient N/D0; no differentiability or eta=1 convergence is asserted.',
             'certified':True,'degree_boundary':cutoff,'core_degree_boundary':cap,'asymptotic_order':order,
             'mu0_lower_exact':str(lower),'mu0_upper_exact':str(upper),
             'scale':SCALE,'retained_one_core_states':len(states),
             'tail_residual_constant_exact':str(tails.M),
             'tail_residual_constant_upper':dec(tails.M),
             'H_mu0_newborn_lower':dec(Q(hs[2,1][0],SCALE),ROUND_FLOOR),
             'H_mu0_newborn_upper':dec(Q(hs[2,1][1],SCALE)),
             'q_superharmonic_newborn_upper':dec(Q(qj,SCALE)),
             'N_lower_exact':str(nlo),'N_upper_exact':str(nhi),
             'N_lower':dec(nlo,ROUND_FLOOR),'N_upper':dec(nhi),
             'D0_lower_exact':str(dlo),'D0_upper_exact':str(dhi),
             'D0_lower':dec(dlo,ROUND_FLOOR),'D0_upper':dec(dhi),
             'response_lower_exact':str(nlo/dhi),'response_upper_exact':str(nhi/dlo),
             'response_lower':dec(nlo/dhi,ROUND_FLOOR),'response_upper':dec(nhi/dlo),
             'response_interval_width':dec(nhi/dlo-nlo/dhi),
             'integer_checker':computed,'seconds':time.perf_counter()-start}
    (HERE/f'ir0_response_certificate_{cutoff}.json').write_text(json.dumps(receipt,indent=2)+'\n')
    return receipt


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--degree',type=int,default=64)
    parser.add_argument('--cap',type=int,default=24)
    parser.add_argument('--order',type=int,default=12)
    args=parser.parse_args()
    print(json.dumps(build(args.degree,args.cap,args.order,HERE/'ir0_pair_integer'),indent=2),flush=True)
