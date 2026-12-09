"""Diagnostic first interaction response around the independent IR-0 model.

This computes the exact one-/two-particle formula with finite numerical
cutoffs.  The cutoffs and floating quadrature are NOT a certificate for the
coefficient, and no radius of convergence in the interaction parameter is
asserted.  Requires NumPy/SciPy.  The all-degree formula is in the companion
ir0_interaction_section.tex.
"""
import argparse
from math import comb
from pathlib import Path
import json
import time

import numpy as np
from scipy.integrate import simpson
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import expm_multiply


MU0 = 0.482266918323368718268897622913549185185240982589329346611091


def deficit_polynomials(s, order):
    p = {}
    for n in range(1, order + 1):
        rhs = np.zeros(n + 1, dtype=complex)
        if n == 1:
            rhs[1] = 1
        for j in range(1, n):
            rhs[:j+1] -= (-1)**(n-j) * comb(n,j-1) * p[j]
            rhs[1:j+2] += (-1)**(n-1-j) * comb(n-1,j-1) * p[j]
        if n >= 2:
            old = p[n-1]
            translated = np.array([sum(old[r]*comb(r,k) for r in range(k,n))
                                   for k in range(n)])
            rhs[1:n+1] += old-translated
        a = np.zeros(n+1, dtype=complex)
        for k in range(n,-1,-1):
            a[k] = (rhs[k]+sum(a[r]*comb(r,k) for r in range(k+1,n+1)))/(s+n)
        p[n] = a
    return p


def birth_response(s, dmax, cmax, order=12):
    p = deficit_polynomials(s,order)
    h = np.zeros((dmax+3,cmax+2),dtype=complex)
    def asym(d,c):
        return 1/s-sum(np.polynomial.polynomial.polyval(c,p[j])/d**j
                       for j in range(1,order+1))
    for d in (dmax+1,dmax+2):
        for c in range(1,cmax+2):
            if c<d:
                h[d,c]=asym(d,c)
    for d in range(dmax,1,-1):
        if d>4*(cmax+1):
            h[d,cmax+1]=asym(d,cmax+1)
        for c in range(min(cmax,d-1),0,-1):
            leaves=d-c
            b=leaves/d
            h[d,c]=(b+leaves*h[d+1,c]+b*h[d,c+1])/(s+leaves+b)
    return h


def probe(dmax,cmax=32,step=.1,horizon=60):
    start=time.perf_counter()
    states=[(d,c) for d in range(2,dmax+1) for c in range(1,min(cmax,d)+1)]
    index={x:i for i,x in enumerate(states)}
    h=birth_response(MU0+1e-20j,dmax,cmax)
    derivative=-h[2,1].imag/1e-20
    hh=h.real
    occupation=np.zeros(len(states))
    newborn=np.zeros(len(states)); newborn[index[2,1]]=1
    nu=np.zeros(len(states))
    rr=[];cc=[];vv=[]
    for i,(d,c) in enumerate(states):
        leaves=d-c; b=leaves/d
        occupation[i]=(newborn[i]+occupation[i])/(MU0+leaves+b)
        if leaves:
            rr.append(i); cc.append(i); vv.append(-leaves-b)
            for nxt,rate in (((d+1,c),leaves),((d,c+1),b)):
                j=index.get(nxt)
                if j is not None:
                    rr.append(i);cc.append(j);vv.append(rate)
                    occupation[j]+=rate*occupation[i]
            j=index.get((d,c+1))
            if j is not None:
                nu[j]+=b*occupation[i]
    generator=csr_matrix((vv,(rr,cc)),shape=(len(states),len(states)))
    score=np.array([[1/d,hh[d+1,c]-hh[d,c]] for d,c in states])
    count=round(horizon/step)
    times=np.linspace(0,horizon,count+1)
    evolved=expm_multiply(generator,score,start=0,stop=horizon,num=count+1,
                           endpoint=True,traceA=generator.diagonal().sum())
    from_newborn=evolved[:,index[2,1],:]
    from_parent=np.einsum('tij,i->tj',evolved,nu)
    integrand=np.exp(-MU0*times)*(from_parent[:,0]*from_newborn[:,1]
                               +from_parent[:,1]*from_newborn[:,0])
    numerator=float(simpson(integrand,x=times))
    return {'degree_cutoff':dmax,'core_degree_cap':cmax,'states':len(states),
            'time_step':step,'time_horizon':horizon,
            'H_mu0_newborn':float(h[2,1].real),
            'minus_H_prime':float(derivative),
            'retained_postbirth_measure_mass':float(nu.sum()),
            'interaction_numerator':numerator,
            'first_response_ratio':numerator/derivative,
            'diagnostic_last_integrand':float(integrand[-1]),
            'seconds':time.perf_counter()-start,
            'certified':False,
            'scope':'Finite-cutoff numerical evaluation of exact first-interaction formula; no eta=1 error estimate.'}


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--degrees',nargs='+',type=int,default=[32,64,128])
    parser.add_argument('--step',type=float,default=.1)
    args=parser.parse_args()
    output=Path(__file__).with_suffix('.json')
    results=json.loads(output.read_text()) if output.exists() else []
    for d in args.degrees:
        row=probe(d,min(32,d-1),args.step)
        results.append(row)
        print(json.dumps(row),flush=True)
        output.write_text(json.dumps(results,indent=2)+'\n')
