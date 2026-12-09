"""Exact checks for a bounded all-depth signed-fringe message hierarchy.

The actual global proposal is g=F-(1/100)Cg, where F is the accompanying
certified quadratic root score. Its global defect is below .373, not1e-13.
The two finite-fixture fits at the end are diagnostics, not global bounds.
Requires root_local_certificate.py and primal_dual_generator.py from this
bundle. All calculations use only Python's standard library.
"""
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
import json
import time

import root_local_certificate as root
from primal_dual_generator import J, degree, plus, states_through, generator_row, dec


S = Q(99, 175)
ALPHA = Q(-1, 100)
NORM_F = Q(50719, 40000)
BASE_DEFECT = Q(8, 25)
NORM_BF = 1 + BASE_DEFECT


def value(coeff, p, b):
    return sum(v * p**i * b**j for (i, j), v in coeff.items())


def local_message(leaves, children, alpha, coeff):
    """children consists of (multiplicity, message) pairs.

    The five entries are p, g, Delta g, C Delta g, B_s g.
    """
    k = sum(n for n, _ in children)
    p = Q(1, 1 + leaves + k)
    b = leaves * p
    cg = p * sum(n * message[1] for n, message in children)
    cd = p * sum(n * message[2] for n, message in children)
    c2d = p * sum(n * message[3] for n, message in children)
    cbg = p * sum(n * message[4] for n, message in children)
    nu = leaves + sum(n * message[0] for n, message in children)
    f = value(coeff, p, b)
    qf = value(coeff, p/(1+p), (b+p)/(1+p)) - f
    promotion_difference = value(coeff, p, b-p) - f
    gj = value(coeff, Q(1,2), Q(1,2))
    g = f + alpha * cg
    delta = qf - alpha * p/(1+p) * cg
    bg = (alpha*cbg + S*f - nu*delta - b*promotion_difference
          - alpha*p*b*gj + alpha*c2d - (1+alpha*p)*cd)
    return p, g, delta, cd, bg


def tree_messages(alpha, coeff):
    @lru_cache(None)
    def message(tree):
        leaves, children = tree
        return local_message(leaves, [(1, message(y)) for y in children], alpha, coeff)
    return message


def graph_tail(gamma, order, norm_f=NORM_F, norm_bf=NORM_BF):
    return gamma**(order+1) * (
        norm_bf/(1-gamma)
        + 3*norm_f*((order+1)/(1-gamma)+gamma/(1-gamma)**2))


def dag_fixtures():
    """Physical finite trees stored with repeated subtrees compressed."""
    nodes = []
    lookup = {}
    def node(leaves, children):
        key = leaves, tuple(sorted(children))
        if key not in lookup:
            assert leaves + sum(n for _, n in children) >= 1
            assert all(i < len(nodes) and n >= 1 for i, n in children)
            lookup[key] = len(nodes)
            nodes.append(key)
        return lookup[key]
    newborn = node(1, ())
    base = []
    for d in (2,3,4,5,8,12,20,50,100,1000,1000000):
        for c in sorted({1,2,d//2,d-1,d}):
            if 1 <= c <= d:
                base.append(node(d-c, ((newborn,c-1),) if c>1 else ()))
    for _ in range(5):
        old = list(base)
        for child in old:
            for d in (2,3,8,50,1000,1000000):
                for c in (2,d//2,d):
                    if 1 <= c <= d:
                        node(d-c, ((child,c-1),) if c>1 else ())
        base = [node(d-c, ((base[-1],c-1),) if c>1 else ())
                for d,c in ((2,2),(50,50),(1000,1000),(1000000,1000000),(1000000,500000))]
    return nodes


def finite_fit_check(nodes, alpha, rounded_coefficients):
    exponents = ((0,0),(0,1),(1,0),(0,2),(1,1),(2,0))
    coeff = dict(zip(exponents, map(Q, rounded_coefficients)))
    messages = []
    defects = []
    core_counts = []
    for leaves, children in nodes:
        message = local_message(leaves, [(n,messages[i]) for i,n in children], alpha, coeff)
        messages.append(message)
        defects.append(abs(leaves*message[0]-message[4]))
        core_counts.append(1+sum(n*core_counts[i] for i,n in children))
    maximum = max(defects)
    return {"alpha":str(alpha), "coefficients": [[i,j,str(v)] for (i,j),v in coeff.items()],
            "fixture_count":len(nodes), "maximum_fixture_core_count":str(max(core_counts)),
            "maximum_finite_fixture_defect_exact":str(maximum),
            "maximum_finite_fixture_defect_decimal":dec(maximum),
            "scope":"Exact evaluation of a rounded floating-point fit on a finite fixture set only; no global defect claim."}


def main():
    started = time.perf_counter()
    # Replay the previously established global root-local certificate.
    base_proof = [root.certify(p) for p in root.residual_polynomials()]

    # Independently bound the quadratic on its full continuous physical box.
    p,b,q,c = [root.variable(i) for i in range(4)]
    f = {}
    for (i,j),v in root.FCOEFF.items():
        f = root.add(f, root.scale(root.mul(root.power(p,i),root.power(b,j)),v))
    x,u,y,v = [root.variable(i) for i in range(4)]
    transformed = root.compose(f, [root.scale(x,Q(1,2)),
        root.mul(root.add(root.const(1),root.scale(x,Q(-1,2))),u),y,v])
    _,coefficients = root.bernstein(transformed)
    assert min(coefficients.values()) > 0
    assert max(coefficients.values()) == NORM_F

    states,_ = states_through(8)
    identity_checks = 0
    for alpha in (ALPHA, Q(1,2), Q(-1,2)):
        message = tree_messages(alpha, root.FCOEFF)
        for tree in states:
            current = message(tree)
            direct = sum(rate*message(after)[1] for after,rate in generator_row(tree,S).items())
            assert current[4] == direct
            assert current[2] == message(plus(tree))[1]-current[1]
            identity_checks += 2

    gamma = abs(ALPHA)
    norm_g = NORM_F/(1-gamma)
    defect = BASE_DEFECT + gamma/(1-gamma)*NORM_BF + 3*gamma/(1-gamma)**2*NORM_F
    assert defect < Q(373,1000)
    tail = graph_tail(gamma,7)
    assert tail < Q(1,10**13)

    nodes = dag_fixtures()
    fits = [
        finite_fit_check(nodes,Q(0),('.551550','.900985','-.784463','-.196192','-.160393','1.568918')),
        finite_fit_check(nodes,Q(-1,2),('.866635','.015788','-.705347','.276281','.493491','-.903343')),
    ]
    assert Q(fits[0]["maximum_finite_fixture_defect_exact"]) < Q(fits[1]["maximum_finite_fixture_defect_exact"])
    receipt = {
        "status":"PASS", "s":str(S), "alpha":str(ALPHA),
        "global_score_definition":"g=F+alpha*C*g on every finite planted fringe",
        "background_global_defect":str(BASE_DEFECT), "background_norm":str(NORM_F),
        "commutator_bound":3, "global_message_norm_bound_exact":str(norm_g),
        "global_message_defect_bound_exact":str(defect),
        "global_message_defect_bound_decimal":dec(defect),
        "depth_order":7,"full_generator_tail_bound_exact":str(tail),
        "full_generator_tail_bound_decimal":dec(tail),
        "exact_generator_and_gradient_identity_checks":identity_checks,
        "background_certificate_replay":base_proof,
        "finite_fit_diagnostics":fits,
        "scope":"A bounded computable all-depth hierarchy with a global defect below.373. This bound is weaker than the background's .32. No global1e-13 witness or new exponent endpoint is claimed.",
        "seconds":time.perf_counter()-started,
    }
    Path(__file__).with_suffix('.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(receipt,indent=2))


if __name__=='__main__':
    main()
