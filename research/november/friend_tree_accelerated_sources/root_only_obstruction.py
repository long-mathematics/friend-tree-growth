#!/usr/bin/env python3
"""Replay the nine-fixture obstruction to every root-only score.

No optimization library is used here. The certificate is checked against
full physical generator rows, with each value collapsed only by its root
(degree, leaf count). Thus all root-only scores are covered simultaneously.
"""
from collections import defaultdict
from fractions import Fraction as Q
from pathlib import Path
import json
from primal_dual_generator import J, degree, size, generator_row

BASE=Path(__file__).parent


def main():
    certificate=json.loads((BASE/'root_only_obstruction.json').read_text())
    s=Q(certificate['s'])
    balance=defaultdict(Q)
    source=Q(0);norm=Q(0);max_size=0
    for fixture in certificate['fixtures']:
        d,l,e,m=(fixture[k] for k in ('root_D','root_L','child_D','child_L'))
        weight=Q(fixture['signed_weight'])
        assert 2<=d and 0<=l<=d-1 and 2<=e and 0<=m<=e-1
        child=(m,tuple([J]*(e-1-m)))
        tree=(l,tuple([child]*(d-1-l)))
        assert degree(tree)==d and degree(child)==e
        row=defaultdict(Q)
        for after,rate in generator_row(tree,s).items():
            row[(degree(after),after[0])]+=rate
        row={x:a for x,a in row.items() if a}
        # Independently derived homogeneous-child formula.
        direct=defaultdict(Q);k=d-1-l
        gain=Q(l)+Q(k,e);promotion=Q(l,d)
        direct[(d,l)]+=s+gain+promotion
        direct[(d+1,l+1)]-=gain
        if l:direct[(d,l-1)]-=promotion
        direct[(e,m)]+=Q(k,d)
        direct[(e+1,m+1)]-=Q(k,d)
        assert row=={x:a for x,a in direct.items() if a}
        for x,a in row.items():balance[x]+=weight*a
        source+=weight*promotion
        norm+=abs(weight)
        max_size=max(max_size,size(tree))
    assert not any(balance.values())
    assert norm==1 and source==Q(5075306775,204166678921)>Q(1,41)
    rho=Q(8600511260,10**10)
    slow=Q(565658,10**6);shigh=Q(565798,10**6)
    assert 1/slow+2/(slow*slow*(1-rho))<47
    delta=max(abs(s-slow),abs(shigh-s))
    assert delta==Q(293,3500000)
    nearby=(source-47*delta)/(1+47*delta)
    assert nearby==Q(14951994377078909,717394955558921091)>Q(1,49)
    report={'status':'PASS','s':str(s),'fixtures_checked':len(certificate['fixtures']),
        'largest_physical_fringe_size':max_size,
        'full_generator_rows_checked':True,'exact_null_balance':True,
        'signed_weight_l1_norm':str(norm),'source_sum':str(source),
        'universal_root_only_defect_lower_bound':str(source),
        'simpler_strict_lower_bound':'1/41',
        'bounded_score_operator_window':['.565658','.565798'],
        'bounded_score_window_defect_lower_bound':str(nearby),
        'bounded_score_window_simpler_lower_bound':'1/49',
        'scope':'Any score determined by root degree and root leaf count; no regularity, boundedness, or polynomial assumptions.'}
    (BASE/'root_only_obstruction_check.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))

if __name__=='__main__':main()
