"""Numerical proposal of bounded root-local scores; no certificate claimed."""
import numpy as np
from scipy.optimize import linprog
from fractions import Fraction
from pathlib import Path
import json

s=99/175

def grid(maxD, infinity=51):
    p=[];b=[]
    for D in range(2,maxD+1):
        for L in range(D):p.append(1/D);b.append(L/D)
    for x in np.linspace(0,1,infinity):p.append(0);b.append(x)
    return np.array(p),np.array(b)

def features(p,b,degree):
    inds=[(j,i) for total in range(degree+1) for j in range(total+1) for i in [total-j]]
    phi=np.array([(2*p)**j*b**i for j,i in inds]).T
    plus=np.array([(2*p/(1+p))**j*((b+p)/(1+p))**i for j,i in inds]).T-phi
    minus=np.array([(2*p)**j*(b-p)**i for j,i in inds]).T-phi
    ratio=np.zeros_like(plus)
    mask=p>0;ratio[mask]=plus[mask]/p[mask,None]
    for n,(j,i) in enumerate(inds):
        if j==0 and i:ratio[~mask,n]=i*(1-b[~mask])*b[~mask]**(i-1)
    return inds,phi,plus,minus,ratio

def solve(degree,maxD=50,childD=100):
    p,b=grid(maxD);pc,bc=grid(childD,1)
    inds,phi,plus,minus,A=features(p,b,degree)
    _,_,dc,_,_=features(pc,bc,degree)
    w=1-b-p
    base=-s*phi+b[:,None]*(A+minus)
    rows=[];bounds=[];seen=set()
    def add(i,j,sgn):
        key=(i,j,sgn)
        if key in seen:return
        seen.add(key)
        row=base[i]+w[i]*(pc[j]*A[i]+dc[j])
        rows.append(np.r_[sgn*row,-1.]);bounds.append(-sgn*b[i])
    for i in range(len(p)):
        for j in (0,1,len(pc)-1):
            for sign in (-1,1):add(i,j,sign)
    objective=np.zeros(len(inds)+1);objective[-1]=1
    out=None
    for iteration in range(30):
        sol=linprog(objective,A_ub=np.array(rows),b_ub=np.array(bounds),bounds=[(None,None)]*len(inds)+[(0,None)],method='highs')
        assert sol.success,sol.message
        c=sol.x[:-1];eps=sol.x[-1]
        rr=b+base@c
        aa=A@c;dd=dc@c
        vals=aa[:,None]*pc[None,:]+dd[None,:]
        lo=vals.argmin(axis=1);hi=vals.argmax(axis=1)
        maxerr=0;added=0
        for i in range(len(p)):
            for j in (lo[i],hi[i]):
                val=rr[i]+w[i]*vals[i,j]
                maxerr=max(maxerr,abs(val))
                if abs(val)>eps+1e-8:
                    before=len(rows);add(i,int(j),1 if val>0 else -1);added+=len(rows)-before
        print(degree,iteration,eps,maxerr,added,flush=True)
        if added==0:break
    return {'degree':degree,'grid_root_degree':maxD,'grid_child_degree':childD,'sample_defect':maxerr,'coefficients':[[j,i,float(x),str(Fraction(float(x)).limit_denominator(10**9))] for (j,i),x in zip(inds,c)],'root_grid_size':len(p),'child_grid_size':len(pc)}

if __name__=='__main__':
    out=[]
    for degree in (1,2,3,4,5):
        out.append(solve(degree))
        Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
