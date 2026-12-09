#!/usr/bin/env python3
"""Exact exploratory Padé calculations for the actual physical trigger.

Uses published d_0,...,d_12, with no convergence claim at the critical point.
"""
import json
import math
from fractions import Fraction as Q
from pathlib import Path

BASE = Path(__file__).resolve().parent
DATA = json.loads((BASE.parent / "research_irrationality/prime_checkdata.json").read_text())
D = list(map(Q, DATA["d"]))
V = list(map(Q, DATA["v"]))
FRESH = BASE / "derivatives_extended.json"
INPUT_KIND = "published physical derivative coefficients"
if FRESH.exists():
    fresh = json.loads(FRESH.read_text())
    candidate = list(map(Q, fresh["d"]))
    assert candidate[:min(len(candidate),len(D))] == D[:min(len(candidate),len(D))]
    if len(candidate) >= len(D):
        D = candidate
        INPUT_KIND = "fresh generator enumeration, matched to published prefix"
        polynomial = [Q(1)]
        V = []
        for n in range(len(D)):
            V.append(sum(c*D[j] for j,c in enumerate(polynomial)))
            new = [Q(0)]*(len(polynomial)+1)
            for j,c in enumerate(polynomial):
                new[j] += (Q(5,2)+n)*c
                new[j+1] += c
            polynomial = new


def solve(a, b):
    a = [list(map(Q, row)) + [Q(rhs)] for row, rhs in zip(a, b)]
    size = len(b)
    for j in range(size):
        pivot = next((i for i in range(j, size) if a[i][j]), None)
        if pivot is None:
            raise ValueError("singular Padé system")
        a[j], a[pivot] = a[pivot], a[j]
        t = a[j][j]
        a[j] = [x / t for x in a[j]]
        for i in range(size):
            if i != j:
                t = a[i][j]
                a[i] = [x - t*y for x,y in zip(a[i], a[j])]
    return [row[-1] for row in a]


def determinant(a):
    a = [list(map(Q, row)) for row in a]
    det = Q(1)
    for j in range(len(a)):
        pivot = next((i for i in range(j, len(a)) if a[i][j]), None)
        if pivot is None:
            return Q(0)
        if pivot != j:
            a[j], a[pivot] = a[pivot], a[j]
            det *= -1
        x = a[j][j]
        det *= x
        for i in range(j+1, len(a)):
            c = a[i][j]/x
            for k in range(j+1, len(a)):
                a[i][k] -= c*a[j][k]
    return det


def vp(x, p):
    if not x:
        return None
    x = Q(x)
    value = 0
    numerator, denominator = abs(x.numerator), x.denominator
    while numerator % p == 0:
        numerator //= p
        value += 1
    while denominator % p == 0:
        denominator //= p
        value -= 1
    return value


def primitive(coefficients):
    common = math.lcm(*(x.denominator for x in coefficients))
    integers = [int(x*common) for x in coefficients]
    content = math.gcd(*integers)
    if next((x for x in reversed(integers) if x), 1) < 0:
        content = -content
    return [x//content for x in integers]


def pade(m):
    # [m-1/m] approximant to f(z)=sum d_n z^n; T(s)=z*f(z).
    den = [Q(1)] + solve(
        [[D[k-j] for j in range(1, m+1)] for k in range(m, 2*m)],
        [-D[k] for k in range(m, 2*m)],
    )
    num = [sum(den[j]*D[k-j] for j in range(k+1)) for k in range(m)]
    # Critical residual denominator-minus-z*numerator; coefficients in z.
    residual = den[:]
    for j, x in enumerate(num):
        residual[j+1] -= x
    # Reverse first, then normalize to positive leading coefficient in s.
    p_s = primitive(list(reversed(residual)))
    r = Q(99,175)
    value = sum(Q(x)*r**i for i,x in enumerate(p_s))
    numerator_at_r = sum(x*r**i for i,x in enumerate(reversed(num)))
    denominator_at_r = sum(x*r**i for i,x in enumerate(reversed(den)))
    approximate_trigger = numerator_at_r/denominator_at_r
    hankel = determinant([[D[i+j] for j in range(m)] for i in range(m)])
    common = math.lcm(*(x.denominator for x in D[:2*m]))
    raw = [common**(2*m)*hankel*x for x in reversed(residual)]
    assert all(x.denominator == 1 for x in raw)
    raw = [x.numerator for x in raw]
    content = math.gcd(*raw)
    return {
        "order": m,
        "pade_numerator_z": list(map(str, num)),
        "pade_denominator_z": list(map(str, den)),
        "primitive_critical_polynomial_s_ascending": p_s,
        "height_decimal_digits": len(str(max(map(abs, p_s)))),
        "degree": len(p_s)-1,
        "value_at_99_over_175": str(value),
        "value_at_99_over_175_float": float(value),
        "pade_trigger_at_99_over_175": str(approximate_trigger),
        "pade_trigger_at_99_over_175_float": float(approximate_trigger),
        "coefficient_denominator_max_digits": max(len(str(x.denominator)) for x in num+den),
        "input_common_denominator": str(common),
        "input_common_denominator_digits": len(str(common)),
        "hankel_determinant": str(hankel),
        "integer_determinant_content": str(content),
        "integer_determinant_content_digits": len(str(content)),
        "unreduced_integer_determinant_height_digits": len(str(max(map(abs,raw)))),
        "remaining_prime_exponents_in_primitive_leading_coefficient": {
            str(p): vp(p_s[-1],p) for p in [5,7,11,13,17] if m<p<2*m
        },
    }


def main():
    reports = [pade(m) for m in range(1, len(D)//2+1)]
    hankels = []
    for seq_name, seq in [("d", D), ("v", V)]:
        for p in [5, 7, 11, 13]:
            for m in range(p-1, min(2*p-3, len(seq)-1)+1):
                for size in range(2, 5):
                    if m+2*(size-1) > min(2*p-3, len(seq)-1):
                        continue
                    det = determinant([[seq[m+i+j] for j in range(size)] for i in range(size)])
                    baseline = -size*(m-p+2+size-1)
                    actual = vp(det,p)
                    hankels.append({
                        "sequence": seq_name,"prime":p,"offset":m,"size":size,
                        "baseline_valuation":baseline,"actual_valuation":actual,
                        "gain":None if actual is None else actual-baseline,
                        "determinant":str(det),
                    })
    output = {"source": DATA["source_path"], "input_kind":INPUT_KIND,
              "max_derivative_order":len(D)-1,"pade":reports,"hankel_blocks":hankels,
              "scope":"Exact exploratory calculations. No Padé convergence or irrationality claim."}
    (BASE / "pade_probe.json").write_text(json.dumps(output, indent=2)+"\n")
    for r in reports:
        print("Pade order",r["order"],"primitive height digits",r["height_decimal_digits"],
              "max coefficient denominator digits",r["coefficient_denominator_max_digits"])
    for row in hankels:
        print("Hankel",row["sequence"],row["prime"],row["offset"],row["size"],
              "valuation",row["actual_valuation"],"gain",row["gain"])


if __name__ == "__main__":
    main()
