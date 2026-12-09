#!/usr/bin/env python3
"""Combine repaired physical rewards with sharper Gold2 aggregation.

The published Gold2 local certificate, physical reward floors, and 299
host-potential ceilings are inherited inputs. This independently replays
the finite Bellman comparisons and the new composition in exact fractions.
It does not rebuild the multi-gigabyte upstream potential tables.
"""
from pathlib import Path
from fractions import Fraction as Q
from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING
import hashlib
import json
import re

BASE = Path(__file__).resolve().parent
INPUT = BASE / 'upstream_occupation'
GOLD = INPUT / 'occupation-quintet-gold2'
RECEIPT_PIN = '5e11f9c0b6eb3bd43e880be608c37d6f0b1fdbcc632b91bb5e8037db52e13284'
CELLS_PIN = '3f98385e0662b4a5aea71dcfef03cdbd66012de01f0083456e243592007de790'
SIBLING_PIN = 'c3d7d979fe82c4ac626cbdbef5f461411e966abd4e53ab35529a9cd5bb75c02a'
SMALL_PIN = 'eded191d098bb2c9296c5d7d2861a051bc303bce122953c518ebf1981d22d521'


def pinned(path, digest):
    data = path.read_bytes()
    assert hashlib.sha256(data).hexdigest() == digest, path
    return data


def dec(x, places=45, upper=False):
    with localcontext() as c:
        c.prec = 100
        c.rounding = ROUND_CEILING if upper else ROUND_FLOOR
        return str((Decimal(x.numerator) / Decimal(x.denominator)).quantize(
            Decimal(1).scaleb(-places)))


def bellman(cut, ceiling, local_upper, discount):
    values = {}
    checks = 0
    for degree in range(cut, 1, -1):
        for cores in range(degree, 0, -1):
            leaves = degree-cores
            reward = ceiling-local_upper[degree, cores]
            assert reward >= 0
            promotion = Q(leaves, degree)
            gain_next = values.get((degree+1, cores), 0)
            birth_next = values.get((degree, cores+1), 0)
            def terms(receive):
                gain = leaves+receive
                return (reward+gain*gain_next+promotion*birth_next,
                        discount+gain+promotion)
            edges = [terms(0), terms(Q(cores, 2))]
            values[degree, cores] = min(num//den for num, den in edges)
            assert values[degree, cores] >= 0
            for num, den in edges:
                assert num-den*values[degree, cores] >= 0
                checks += 1
    return values[2, 1], checks


def quadratic_endpoint(side, nominal, ceiling, lifetime, net, left, right):
    """Exact rational isolation of the small relevant quadratic root."""
    def gap(x):
        shift = x-nominal if side == 'lower' else nominal-x
        return shift*(ceiling-x*lifetime)-net
    if side == 'lower':
        assert ceiling+nominal*lifetime-2*right*lifetime > 0
        assert gap(left) < 0 < gap(right)
    else:
        assert -ceiling-nominal*lifetime+2*right*lifetime < 0
        assert gap(left) > 0 > gap(right)
    while right-left > Q(1, 10**45):
        mid = (left+right)/2
        if (gap(mid) < 0) == (side == 'lower'):
            left = mid
        else:
            right = mid
    assert left < right
    return left, right


def main():
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    original = json.loads(pinned(INPUT/'attacks/neon2-quintet/gold2/production.json', RECEIPT_PIN))
    host = json.loads(pinned(GOLD/'host/conditioned24.json', CELLS_PIN))
    assert host['original_receipt_sha256'] == RECEIPT_PIN
    sibling_text = pinned(GOLD/'diagnostic/lower-sibling/compact.log', SIBLING_PIN).decode()
    sibling_matches = re.findall(r'^exact sibling ticks/core (\d+/\d+) ', sibling_text, re.M)
    assert len(sibling_matches) == 1
    sibling = Q(sibling_matches[0])
    small_text = pinned(GOLD/'edges/absorb12.log', SMALL_PIN).decode()
    small_matches = re.findall(r'^TOTAL (\d+/\d+) ', small_text, re.M)
    assert len(small_matches) == 1
    small = 2**40*Q(small_matches[0])
    components = host['results']['lower']['edge_components_ticks']
    assert small == Q(components['absorb12'])
    older = Q(components['old_payer'])
    assert older == 2**40*Q(host['results']['lower']['old_payer_normalized'])
    singleton = {s:Q(host['results'][s]['f_floor']) for s in ('lower','upper')}
    assert singleton == {'lower':Q('207990.215716345'), 'upper':Q('296272.606830282')}
    assert [x.numerator//x.denominator for x in
            (singleton['lower'], small, older, sibling)] == [207990,395261,52341,251635]
    rewards = {'lower':singleton['lower']+small+older+sibling,
               'upper':singleton['upper']}
    errors = {'lower':Q(3628),'upper':Q(9629,2)}
    old_lo,old_hi = (Q(original[s]['certified_exact']) for s in ('lower','upper'))
    result = {'status':'PASS','source_commit':'56f2d807ba63d19e9cb0e56d7678ae50843d3f6a',
              'scope':'New exact endpoint composition conditional on published local Gold2 rows, repaired reward floors, physical stationary law, and pinned host-potential ceiling export. Original payloads and physical reward sweeps are not replayed here.',
              'withdrawn_H3_floor_used':False,
              'source_authentication':{'original_receipt_sha256':RECEIPT_PIN,
                'host_export_sha256':CELLS_PIN,'sibling_receipt_sha256':SIBLING_PIN,
                'small_payer_receipt_sha256':SMALL_PIN},'results':{}}
    exact_bounds = {}
    for side in ('lower','upper'):
        doc = original[side]
        cells = host['results'][side]['cells']
        ceilings = {(d,c):int(cells[f'{d},{c-1}'][1])
                    for d in range(2,25) for c in range(1,d+1)}
        ceiling, nominal = doc['m_max'], Q(doc['nominal'])
        reward, error = rewards[side], errors[side]
        net = reward-error
        assert net > 0
        rows = []
        for cut in (6,18,24):
            lifetime,checks = bellman(cut,ceiling,ceilings,old_hi)
            mean_ceiling = Q(ceiling)-old_lo*lifetime
            endpoint = nominal+(1 if side=='lower' else -1)*net/mean_ceiling
            rows.append({'degree_cut':cut,'states':cut*(cut+1)//2-1,
                'exact_Bellman_corner_checks':checks,'lifetime_newborn':str(lifetime),
                'stationary_potential_ceiling_exact':str(mean_ceiling),
                'linear_endpoint_exact':str(endpoint),'linear_endpoint_decimal':dec(endpoint,upper=side=='upper')})
        if side=='lower':
            assert [int(x['lifetime_newborn']) for x in rows] == [619269501408,680528936614,686326891945]
            # Reproduce the repaired integer-floor endpoint using the old error.
            repaired = nominal+Q(907227-19217,1420338814887)
            assert repaired == Q(10043824822832044427,17754235186087500000)
        qleft,qright = quadratic_endpoint(side,nominal,ceiling,lifetime,net,old_lo,old_hi)
        chosen = qleft if side=='lower' else qright
        exact_bounds[side] = chosen
        result['results'][side] = {'singleton_floor_exact':str(singleton[side]),
            'total_reward_floor_exact':str(reward),'new_error_per_core':str(error),
            'net_reward_exact':str(net),'original_global_potential_ceiling':ceiling,
            'nominal':str(nominal),'finite_runs':rows,
            'quadratic_root_bracket_exact':[str(qleft),str(qright)],
            'endpoint_decimal_45_places':dec(chosen,upper=side=='upper')}
    lo,hi = exact_bounds['lower'],exact_bounds['upper']
    assert Q(99,175)<lo<hi<Q(142,251)
    result['certified_interval_exact'] = [str(lo),str(hi)]
    result['certified_interval_outward_20_places'] = [dec(lo,20),dec(hi,20,True)]
    result['certified_width_upper'] = dec(hi-lo,45,True)
    previous_width = Q(895954594322810301,1583694840350000000)-Q(214826690138359329,379744571862500000)
    result['width_reduction_percent_vs_previous_Gold_only_interval'] = dec(100*(1-(hi-lo)/previous_width))
    result['certified_rounded_decimal_places'] = 4
    result['dependency_note'] = ('The pinned host export already records the exact singleton and older-payer floors. The historical repaired checker cannot run unchanged on the released singleton README because its old document hash differs; no hash is bypassed here. This checker reads the authenticated numerical export and replays the finite inequalities independently.')
    (BASE/'occupation_composition.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))


if __name__=='__main__':
    main()
