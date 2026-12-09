"""Find a finite exact dual obstruction for any root-only score F(D,L)."""
from fractions import Fraction as Q
from pathlib import Path
import json
import numpy as np
from scipy.optimize import linprog
import sympy as sp
S=Q(99,175)


def make(maxd):
    states=[(d,l) for d in range(2,maxd+2) for l in range(d)]
    index={x:i for i,x in enumerate(states)}
    roots=[x for x in states if x[0]<=maxd]
    fixtures=[];rows=[];rhs=[]
    for d,l in roots:
        k=d-1-l
        children=roots if k else [(2,1)]
        for e,m in children:
            row={}
            def add(x,a):
                idx=index[x];row[idx]=row.get(idx,Q(0))+a
            gain=l+Q(k,e);promo=Q(l,d)
            add((d,l),S+gain+promo);add((d+1,l+1),-gain)
            if l:add((d,l-1),-promo)
            add((e,m),Q(k,d));add((e+1,m+1),-Q(k,d))
            fixtures.append((d,l,e,m));rows.append({i:a for i,a in row.items() if a});rhs.append(promo)
    return states,fixtures,rows,rhs


def main():
    for maxd in (3,):
        states,fixtures,rows,rhs=make(maxd)
        A=np.zeros((len(rows),len(states)))
        for k,row in enumerate(rows):
            for i,a in row.items():A[k,i]=float(a)
        bb=np.array([float(x) for x in rhs]);cost=np.r_[np.zeros(len(states)),1.]
        U=np.r_[np.c_[A,-np.ones(len(rows))],np.c_[-A,-np.ones(len(rows))]]
        bounds=np.r_[bb,-bb]
        sol=linprog(cost,A_ub=U,b_ub=bounds,bounds=[(None,None)]*len(states)+[(0,None)],method='highs')
        assert sol.success,sol.message
        dual=sol.ineqlin.marginals[:len(rows)]-sol.ineqlin.marginals[len(rows):]
        support=[i for i,v in enumerate(dual) if abs(v)>1e-8]
        print('D',maxd,'defect',sol.fun,'support',len(support),flush=True)
        if sol.fun<.02:continue
        matrix=sp.Matrix([[sp.Rational(rows[j].get(i,0).numerator,rows[j].get(i,Q(0)).denominator)
                           if rows[j].get(i) else sp.Rational(0)
                           for j in support] for i in range(len(states))])
        null=matrix.nullspace();print('nullity',len(null),flush=True)
        assert len(null)==1
        vec=[Q(int(x.p),int(x.q)) for x in null[0]]
        norm=sum(abs(x) for x in vec);vec=[x/norm for x in vec]
        val=sum(x*rhs[j] for x,j in zip(vec,support))
        if val<0:vec=[-x for x in vec];val=-val
        assert all(sum(x*rows[j].get(i,0) for x,j in zip(vec,support))==0 for i in range(len(states)))
        out={'s':str(S),'max_fixture_root_or_child_degree':maxd,
             'lower_bound':str(val),'lower_bound_decimal':float(val),
             'l1_norm':str(sum(abs(x) for x in vec)),
             'fixtures':[{'root_D':fixtures[j][0],'root_L':fixtures[j][1],
                'child_D':fixtures[j][2],'child_L':fixtures[j][3],'signed_weight':str(x)}
                for x,j in zip(vec,support)],
             'scope':'Every score depending only on root degree and root leaf count; no continuity, polynomial, boundedness, or norm assumptions.'}
        Path(__file__).with_name('root_only_obstruction.json').write_text(json.dumps(out,indent=2)+'\n')
        print(json.dumps(out,indent=2),flush=True)
        break
if __name__=='__main__':main()
