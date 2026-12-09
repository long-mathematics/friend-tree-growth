"""Independent exact rational certificate for the all-degree core-cap2 row sums.

The C++ file is only a fast source of candidate star functions. This verifier
reconstructs all two-core continuations using the independent generic solver,
then bounds the actual coupled generator residual uniformly over every physical
degree. No floating-point error estimate is used in the proof.
"""
from collections import defaultdict
from decimal import ROUND_CEILING
from fractions import Fraction as Q
from math import comb
from pathlib import Path
import json
import time
import sys

from fixed_core_all_degrees import certify_all
from fixed_core_phase import action, residual_bound, decimal, binomial_coefficient

HERE = Path(__file__).parent
S = Q(99, 175)


def load_stars(path):
    words = iter(path.read_text().split())
    order, cutoff = int(next(words)), int(next(words))
    stars = {}
    for _ in range(19):
        mark = int(next(words))
        hi = [Q(next(words)) for _ in range(order + 1)]
        low = {d: Q(next(words)) for d in range(2, cutoff)}
        stars[mark] = (hi, low)
    assert next(words, None) is None
    return order, cutoff, stars


def evaluate(star, d, cutoff):
    hi, low = star
    return low[d] if d < cutoff else sum(a / Q(d) ** j for j, a in enumerate(hi))


def phase_source(star, bden, order, cutoff, births=None):
    births = births or {j:Q(1) for j in range(2,21)}
    hi, _ = star
    shifted = [sum(hi[j] * binomial_coefficient(j, m-j)
                   for j in range(m+1)) for m in range(order+1)]
    # Taylor's integral remainder, uniform for E>=cutoff.
    shift_error = sum(abs(hi[j]) * comb(order, order-j+1)
                      for j in range(1, order+1)) / Q(cutoff) ** (order+1)
    b = Q(1, bden)
    def factory(state, high):
        d, e = state
        rhs = defaultdict(Q)
        if 0 in high:
            rhs[(0, 0)] = births[20]
            rhs[(1, 0)] = -2*births[20]
        else:
            rhs[(0, 0)] = births[min(d,20)]*(1-Q(2,d))
        x = Q(1, cutoff if 0 in high else d)
        if 1 in high:
            for j in range(order+1):
                rhs[(0, j)] += b*hi[j]
                if 0 in high:
                    rhs[(1, j)] += shifted[j]-hi[j]
                else:
                    rhs[(0, j)] += (shifted[j]-hi[j])/d
            error = x*shift_error
        else:
            now = evaluate(star, e, cutoff)
            nxt = evaluate(star, e+1, cutoff)
            rhs[(0, 0)] += b*now
            if 0 in high:
                rhs[(1, 0)] += nxt-now
            else:
                rhs[(0, 0)] += (nxt-now)/d
            error = Q(0)
        return dict(rhs), error
    return factory


def star_residual(lam, star, projections, order, cutoff, births=None):
    births = births or {j:Q(1) for j in range(2,21)}
    hi, low = star
    residual = defaultdict(Q)
    coefficients = {(j,): a for j, a in enumerate(hi)}
    for alpha, a in coefficients.items():
        for beta, value in action(lam, (1,), (), 0, alpha, order).items():
            residual[beta] += a*value
    g = projections[20][0]
    for j in range(order+1):
        value = g[j] + (births[20] if j == 0 else 0)
        residual[(j,)] -= value
        residual[(j+1,)] += value
    eps = residual_bound((1,), (), order, coefficients,
                         dict(residual), (cutoff,))
    worst = "tail"
    for d in range(2, cutoff):
        gval = projections[min(d, 20)][1][d]
        rr = ((lam+d-Q(1,d))*low[d]
              -(d-1)*evaluate(star,d+1,cutoff)
              -(1-Q(1,d))*(births[min(d,20)]+gval))
        if abs(rr) > eps:
            eps, worst = abs(rr), d
    return eps, worst


def main():
    start = time.perf_counter()
    trigger = '--trigger' in sys.argv
    stem = 'coupled_cap2_trigger' if trigger else 'coupled_cap2'
    order, cutoff, stars = load_stars(HERE / (stem+'_stars.txt'))
    births = {j:(stars[j][1][2] if trigger and j>2 else Q(1)) for j in range(2,21)}
    total_eps = Q(0)
    worst = None
    rows = []
    for aden in range(2,21):
        a_start = time.perf_counter()
        lam = S+Q(1,aden)
        projections = {}
        phase_eps = Q(0)
        phase_worst = None
        for bden in range(2,21):
            _, _, proof = certify_all(lam, ((0,1),), (bden,2), cutoff, order,
                decimal_places=70, rhs_factory=phase_source(stars[bden],bden,order,cutoff,births),
                return_table=True)
            if proof['residual_bound'] > phase_eps:
                phase_eps = proof['residual_bound']
                phase_worst = (bden,proof['worst_piece'])
            table = proof['table']
            hi = [table[(0,2)].get((i,0),Q(0)) for i in range(order+1)]
            low = {d:table[(d,2)][(0,0)] for d in range(bden,cutoff)}
            projections[bden] = hi,low
        star_eps, star_worst = star_residual(lam,stars[aden],projections,order,cutoff,births)
        eps = max(phase_eps,star_eps)
        if eps > total_eps:
            total_eps = eps
            worst = (aden, 'phase' if phase_eps>=star_eps else 'star',
                     phase_worst if phase_eps>=star_eps else star_worst)
        row = {'root_mark_denominator':aden,
               'phase_residual_bound':decimal(phase_eps,30,ROUND_CEILING),
               'phase_worst':phase_worst,
               'star_residual_bound':decimal(star_eps,30,ROUND_CEILING),
               'star_worst':star_worst,
               'seconds':time.perf_counter()-a_start}
        rows.append(row)
        print(json.dumps(row),flush=True)
    resolvent_norm = 1/(S+Q(1,20))
    row_bound = None
    if trigger:
        previous = json.loads((HERE/'coupled_cap2_certificate.json').read_text())
        _,_,row_stars = load_stars(HERE/'coupled_cap2_stars.txt')
        row_error = Q(previous['global_uniform_error_bound'])
        row_bound = Q(27,40)
        assert max(v[1][2] for v in row_stars.values())+row_error<row_bound
        resolvent_norm /= 1-row_bound
    error = total_eps*resolvent_norm
    results = []
    for aden in (2,20):
        center = stars[aden][1][2]
        results.append({'root_mark_denominator':aden,
            'lower':decimal(center-error,70),
            'upper':decimal(center+error,70,ROUND_CEILING),
            'width':decimal(2*error,30,ROUND_CEILING),
            'width_below_1e_minus_20':2*error<Q(1,10**20)})
    receipt = {'quantity':('T_cap2(s)=f_s(J_2), and f_s(J_20)' if trigger else '(K_cap2(s) times all-ones)(newborn mark)'),
        'scope':'All physical degrees retained; intrinsic promotions to three cores killed; every retained child copy included.',
        's':str(S),'order':order,'cutoff':cutoff,
        'verification':'Exact rational global coupled-generator residual; independent reconstruction from candidate star functions.',
        'newborn_error_multiplier':str(resolvent_norm),
        'primitive_kernel_row_bound':str(row_bound) if row_bound else None,
        'global_residual_bound':decimal(total_eps,40,ROUND_CEILING),
        ('newborn_uniform_error_bound' if trigger else 'global_uniform_error_bound'):decimal(error,40,ROUND_CEILING),
        'worst':worst,'results':results,'rows':rows,
        'seconds':time.perf_counter()-start}
    (HERE/(stem+'_certificate.json')).write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps({k:v for k,v in receipt.items() if k!='rows'},indent=2),flush=True)

if __name__=='__main__':
    main()
