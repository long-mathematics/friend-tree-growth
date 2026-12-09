#!/usr/bin/env python3
"""First p-adic correction for a degree-p root-star continuation.

This is a local continuation calculation. Prefix corrections for the original
newborn-start derivative must be treated separately before claiming a theorem.
"""
from collections import defaultdict
from fractions import Fraction as Q
import json
from pathlib import Path


def observables(state):
    c = 1 + len(state)
    v = state.count(2)
    S = sum((Q(1, d) for d in state), Q(0))
    R = sum((Q(1,d*(d+1)) for d in state), Q(0))
    return {
        "base": Q(1,2) + Q(v,40),
        "exit": Q(31,40)*c+Q(41,40)*v+R/2,
        "U": 1+c*c-c*S-Q(c,2),
        "V": 1+c*v-v*S-2*v,
        "cS": c*S,
        "vS": v*S,
    }


def moments(max_order):
    row = {(): 1}
    output = []
    for order in range(max_order+1):
        vals = {k: Q(0) for k in observables(())}
        for state, weight in row.items():
            for key, val in observables(state).items():
                vals[key] += weight*val
        output.append(vals)
        if order == max_order:
            break
        new = defaultdict(int)
        for state, weight in row.items():
            new[state] += weight
            new[tuple(sorted(state+(2,)))] -= (1+len(state))*weight
            for i, d in enumerate(state):
                target = state[:i]+(d+1,)+state[i+1:]
                new[tuple(sorted(target))] += weight
        row = {state: weight for state, weight in new.items() if weight}
    return output


def corrections(max_k):
    values = moments(max_k-1)
    out = []
    for k in range(1,max_k+1):
        value = values[k-1]["base"]
        for j in range(1,k):
            t = k-1-j
            value += Q((-1)**j,2)*(j*values[t]["U"]+values[t]["V"])
        if k >= 2:
            value += values[k-2]["exit"]
        out.append(value)
    return out


def main():
    values = corrections(21)
    fourth = [sum(Q(c)*values[k+j] for j,c in enumerate([1,4,6,4,1]))
              for k in range(len(values)-4)]
    target = Path(__file__).resolve().parent / "star_subleading.json"
    target.write_text(json.dumps({"b_k_k_starts_at_one":list(map(str,values)),
                                  "fourth_plus_difference":list(map(str,fourth)),
                                  "scope":"Local star continuation; no original-prefix theorem claimed by this script."},indent=2)+"\n")
    for k,x in enumerate(values[:10],1):
        print(k,x)
    print("Fourth plus differences:")
    for k,x in enumerate(fourth[:10],1):
        print(k,x)


if __name__ == "__main__":
    main()
