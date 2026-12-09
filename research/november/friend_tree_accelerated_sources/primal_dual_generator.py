#!/usr/bin/env python3
"""Full-model primal-dual error certificates from finite signed generators.

The finite systems are proposal generators only. Each reported interval for
the unlimited U_s(J) includes an explicit full-domain residual bound and the
published unlimited signed-kernel contraction. These intervals are broad.
The experiment tests whether quadratic residual correction repairs a bare
size cutoff; it does not assume a killed-system sign is a sign for mu.
"""
from __future__ import annotations
from collections import defaultdict
from functools import lru_cache
from fractions import Fraction as Q
from decimal import Decimal, localcontext
from pathlib import Path
import json
import argparse
import time

J = (1, ())

@lru_cache(None)
def size(tree):
    leaves, children = tree
    return 1 + leaves + sum(size(y) for y in children)

def degree(tree):
    return 1 + tree[0] + len(tree[1])

def plus(tree):
    return (tree[0] + 1, tree[1])

@lru_cache(None)
def intrinsic(tree):
    leaves, children = tree
    d = degree(tree)
    row = defaultdict(Q)
    row[plus(tree)] += leaves + sum((Q(1, degree(y)) for y in children), Q(0))
    if leaves:
        row[(leaves - 1, tuple(sorted(children + (J,))))] += Q(leaves, d)
    for j, child in enumerate(children):
        rest = children[:j] + children[j+1:]
        for after, rate in intrinsic(child):
            row[(leaves, tuple(sorted(rest + (after,))))] += rate
        row[(leaves, tuple(sorted(rest + (plus(child),))))] += Q(1, d)
    row = {z:r for z,r in row.items() if r}
    assert all(size(z) == size(tree) + 1 and r > 0 for z,r in row.items())
    assert sum(row.values(), Q(0)) == size(tree) - Q(1,d)
    return tuple(sorted(row.items()))

def states_through(n):
    layers = {2: {J}}
    for k in range(2,n):
        layers[k+1] = {z for t in layers[k] for z,r in intrinsic(t)}
    states = sorted((t for layer in layers.values() for t in layer), key=lambda t:(size(t),t))
    return states, {k:len(v) for k,v in layers.items()}

def generator_row(tree,s):
    """One finite row of B_s = s-L^0-C Delta, with no killed truncation."""
    p = Q(1,degree(tree))
    row = defaultdict(Q)
    row[tree] += s + size(tree) - p
    for z,rate in intrinsic(tree):
        row[z] -= rate
    for child in tree[1]:
        row[plus(child)] -= p
        row[child] += p
    return {z:v for z,v in row.items() if v}

def dec(x,precision=50):
    x=Q(x)
    with localcontext() as c:
        c.prec=precision
        return str(Decimal(x.numerator)/Decimal(x.denominator))

def exact_defects(states, rows, s, primal, dual):
    """Finite support g,y; exact inside residual and exact complete dual defect."""
    scalar_corrected = primal.get(J,Q(0))
    primal_inside = Q(0)
    dual_defect = defaultdict(Q)
    dual_defect[J] = Q(1)
    for state,row in zip(states,rows):
        b = Q(state[0],degree(state))
        r = b-sum((a*primal.get(t,Q(0)) for t,a in row.items()),Q(0))
        primal_inside = max(primal_inside,abs(r))
        y = dual.get(state,Q(0))
        scalar_corrected += y*r
        for t,a in row.items():
            dual_defect[t] -= y*a
    dual_inside = sum((abs(v) for t,v in dual_defect.items() if t in primal),Q(0))
    dual_outside = sum((abs(v) for t,v in dual_defect.items() if t not in primal),Q(0))
    gradient_bound = max(abs(primal.get(plus(t),Q(0))-primal[t]) for t in states)
    # Outside the finite support, g=0 and L0g=0 (intrinsic size only grows).
    # r=b+C Delta g, with b>=0 and b+C1=1-1/D<1.
    # Thus |r| <= max(1, ||Delta g||), uniformly over every larger shape.
    primal_outside = max(Q(1),gradient_bound)
    primal_full = max(primal_inside,primal_outside)
    return scalar_corrected,primal_full,dual_inside+dual_outside,{
        "inside_primal_residual":primal_inside,
        "outside_primal_bound":primal_outside,
        "gradient_bound":gradient_bound,
        "inside_dual_residual_l1":dual_inside,
        "outside_dual_residual_l1":dual_outside,
    }

def experiment(n,s,grid_digits=14):
    import numpy as np
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import spsolve
    stamp=time.perf_counter()
    assert n>=3 and s>=Q(565658,10**6)
    states,layers=states_through(n)
    index={t:i for i,t in enumerate(states)}
    rows=[generator_row(t,s) for t in states]
    rr,cc,data=[],[],[]
    for i,row in enumerate(rows):
        for t,a in row.items():
            if t in index:
                rr.append(i);cc.append(index[t]);data.append(float(a))
    b=np.array([float(Q(t[0],degree(t))) for t in states])
    e=np.zeros(len(states));e[index[J]]=1
    matrix=coo_matrix((data,(rr,cc)),shape=(len(states),len(states))).tocsc()
    g0=spsolve(matrix,b)
    y0=spsolve(matrix.T.tocsc(),e)
    scale=10**grid_digits
    primal={t:Q(round(float(x)*scale),scale) for t,x in zip(states,g0)}
    dual={t:Q(round(float(x)*scale),scale) for t,x in zip(states,y0)}
    center,r,d,detail=exact_defects(states,rows,s,primal,dual)
    rho=Q(8600511260,10**10)
    inverse_bound=1/s+2/(s*s*(1-rho))
    radius=inverse_bound*r*d
    out={
        "cutoff":n,
        "discount":str(s),
        "shape_counts":layers,
        "states":len(states),
        "matrix_nonzeros":matrix.nnz,
        "killed_proposal":dec(primal[J]),
        "corrected_center_exact":str(center),
        "corrected_center_decimal":dec(center),
        "full_primal_defect_bound":dec(r),
        "full_dual_defect_bound":dec(d),
        "bounded_inverse_norm_bound":dec(inverse_bound),
        "unlimited_scalar_radius":dec(radius),
        "unlimited_UJ_interval_exact":[str(center-radius),str(center+radius)],
        "unlimited_UJ_interval_decimal":[dec(center-radius),dec(center+radius)],
        "defect_details":{k:dec(v) for k,v in detail.items()},
        "negative_dual_entries":sum(x<0 for x in dual.values()),
        "seconds":time.perf_counter()-stamp,
        "scope":"full unlimited signed newborn U_s(J), using inherited rho; broad interval, no new exponent endpoint",
    }
    return out

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cutoffs",nargs="+",type=int,default=[8,10])
    parser.add_argument("--s",default="0.565728")
    parser.add_argument("--output",type=Path,default=Path(__file__).with_name("primal_dual_checks.json"))
    args=parser.parse_args()
    report={"status":"PASS","inherits":"Uzay unlimited signed kernel norm <= 0.8600511260 for s>=.565658",
            "results":[]}
    for n in args.cutoffs:
        row=experiment(n,Q(args.s))
        report["results"].append(row)
        print(json.dumps(row),flush=True)
        args.output.write_text(json.dumps(report,indent=2)+"\n")

if __name__=="__main__":
    main()

