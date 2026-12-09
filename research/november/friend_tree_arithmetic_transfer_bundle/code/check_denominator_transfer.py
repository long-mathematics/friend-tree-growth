#!/usr/bin/env python3
"""Exact checks of primitive denominator formulas for actual friend-tree bursts.

All assertions use integer or Fraction arithmetic.  This checker verifies
finite instances of the identities proved in denominator_transfer_continuation.tex;
it does not prove irrationality of the friend-tree exponent.
"""

from fractions import Fraction as F
from math import factorial, gcd, lcm, prod
import argparse
import json
from pathlib import Path


def primes_of(n):
    answer = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            answer.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        answer.append(n)
    return answer


def supported_part(n, q):
    answer = 1
    for ell in primes_of(q):
        while n % ell == 0:
            answer *= ell
            n //= ell
    return answer


def rising(a, n):
    return prod((a + j for j in range(n)), start=F(1))


def beta_direct(s, n, j):
    return F(factorial(j)) / rising(F(n) + s, j + 1)


def predicted_beta(s, n, j):
    p, q = s.numerator, s.denominator
    fact = factorial(j)
    supported = supported_part(fact, q)
    numerator = q ** (j + 1) * supported
    progression = prod(p + q * (n + v) for v in range(j + 1))
    complementary = fact // supported
    assert progression % complementary == 0
    denominator = progression // complementary
    return numerator, denominator


def run_checks():
    counts = {key: 0 for key in (
        'primitive_fraction', 'least_common_denominator',
        'newborn_null_denominator', 'newborn_promotion_denominator',
        'tail_telescoping', 'tail_numerator_support',
        'partial_sum_denominator_comparison', 'negative_controls')}

    discounts = sorted({F(p, q) for q in range(1, 16)
                        for p in range(0, 2*q+1) if p > 0 or q == 1})
    discounts += [F(13, 23), F(113, 200), F(1133, 2000)]
    for s in discounts:
        p, q = s.numerator, s.denominator
        for n in (1, 2, 4):
            denominator_lcm = progression_lcm = 1
            for j in range(19):
                value = beta_direct(s, n, j)
                num, den = predicted_beta(s, n, j)
                assert gcd(num, den) == 1
                assert (value.numerator, value.denominator) == (num, den)
                counts['primitive_fraction'] += 1
                denominator_lcm = lcm(denominator_lcm, den)
                progression_lcm = lcm(progression_lcm, p + q*(n+j))
                assert denominator_lcm == progression_lcm
                counts['least_common_denominator'] += 1

                if n == 2:
                    extra = (j+2)//supported_part(j+2, q)
                    null = value/(j+2)
                    promotion = value*(j+1)/(j+2)
                    assert null.denominator == den*extra
                    assert promotion.denominator == den//gcd(den,j+1)*extra
                    counts['newborn_null_denominator'] += 1
                    counts['newborn_promotion_denominator'] += 1

        if s == 0:
            continue
        for k, leaves in ((1,1), (1,3), (2,1), (3,2)):
            a = s+k+leaves
            h = F(k)/(s+k)
            partial = F(0)
            for ncut in range(1, 17):
                j = ncut-1
                partial += F(k)*rising(F(leaves),j)/rising(a,j+1)
                tail = h*rising(F(leaves),ncut)/rising(a,ncut)
                assert partial+tail == h
                counts['tail_telescoping'] += 1
                predicted_support = (q**(ncut+1)*supported_part(k,q)
                    *supported_part(int(rising(F(leaves),ncut)),q))
                assert supported_part(tail.numerator,q) == predicted_support
                counts['tail_numerator_support'] += 1
                assert F(tail.denominator,h.denominator) <= partial.denominator
                assert partial.denominator <= h.denominator*tail.denominator
                counts['partial_sum_denominator_comparison'] += 1

    s, n, j = F(13,23), 2, 8
    actual = beta_direct(s,n,j)
    num, den = predicted_beta(s,n,j)
    assert F(num//s.denominator,den) != actual
    counts['negative_controls'] += 1
    all_den = lcm(*(beta_direct(F(1,2),2,v).denominator for v in range(9)))
    assert all_den != 1+2*(2+8)
    counts['negative_controls'] += 1

    sample=[]
    for s in (F(1,2),F(13,23),F(113,200)):
        for j in (4,8,16):
            num,den=predicted_beta(s,2,j)
            sample.append({'s':str(s),'J':j,
                           'reduced_numerator':str(num),
                           'reduced_denominator':str(den)})
    return {'status':'PASS','discounts_checked':len(discounts),
            'counts':counts,'total_exact_checks':sum(counts.values()),
            'samples':sample,'all_assertions_exact':True,
            'scope':'Primitive beta, actual newborn transition, and exact row-tail arithmetic; no exponent irrationality claim.'}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    report=run_checks()
    text=json.dumps(report,indent=2)+'\n'
    if args.output:
        args.output.write_text(text)
    print(text,end='')


if __name__ == '__main__':
    main()
