#!/usr/bin/env python3
"""Certified infinite-degree, nineteen-mark, one-core trigger block.

This computes a killed lower model of the original scalar trigger, NOT mu.
Every particle is discarded at its first intrinsic root promotion; its
independent direct newborn production is retained. All leaf gains, all
nineteen birth marks, and every generation of retained newborns are kept.

Only Python's standard library is required. The imported star solver uses
exact rational residual barriers, not convergence of an asymptotic series.
Matrix entries are then rounded outwards to integers, and a positive box
iteration encloses the complete infinite-generation response.
"""

import argparse
import json
from fractions import Fraction as Q
from pathlib import Path
from time import perf_counter

from star_boundary_probe import enclosure, decimal


def floor_scaled(value, scale):
    return value.numerator * scale // value.denominator


def ceil_scaled(value, scale):
    return -((-value.numerator * scale) // value.denominator)


def matrix_intervals(s, cutoff=96, order=48, first_promotion=False):
    """Discounted direct offspring before the first intrinsic promotion."""
    low, high = [], []
    for label in range(2, 21):
        lam = s + Q(1, label)
        survival = Q(1)
        row = []
        for degree in range(2, 20):
            rate = lam + degree - Q(1, degree)
            weight = survival * (1 - Q(1, degree)) / rate
            if first_promotion and degree > 2:
                weight *= 1 + (1 - Q(2, degree)) / lam
            row.append(weight)
            survival *= Q(degree - 1) / rate
        tail_low, tail_high, _ = enclosure(lam, 20, cutoff, order)
        assert 0 < tail_low <= tail_high < 1 / (lam + 1)
        if first_promotion:
            ml, mh, _ = enclosure(lam, 20, cutoff, order, (Q(0), Q(1), Q(-1)))
            # In addition to later root-direct births, keep unshifted copies
            # of its first newborn child while that child remains virgin.
            copy_denominator = lam + Q(31, 20)
            c_multiplier = 1 + 1 / lam + Q(1, 20) / copy_denominator
            m_multiplier = 2 / lam + 1 / copy_denominator
            tail_low, tail_high = (c_multiplier * tail_low - m_multiplier * mh,
                                   c_multiplier * tail_high - m_multiplier * ml)
            assert 0 < tail_low <= tail_high
        low.append(row + [survival * tail_low])
        high.append(row + [survival * tail_high])
    return low, high


def solve(s, cutoff=96, order=48, scale_digits=70, iterations=400,
          first_promotion=False):
    before = perf_counter()
    low, high = matrix_intervals(s, cutoff, order, first_promotion)
    scale = 10**scale_digits
    kl = [[floor_scaled(x, scale) for x in row] for row in low]
    ku = [[ceil_scaled(x, scale) for x in row] for row in high]
    # Column zero is the degree-two trigger, which ends a lineage.
    lower_forcing = [row[0] for row in kl]
    upper_forcing = [row[0] for row in ku]
    for row in kl + ku:
        row[0] = 0
    q = max(map(sum, ku))
    assert 0 <= q < scale
    initial_upper = (max(upper_forcing) * scale + scale - q - 1) // (scale - q)
    left = [0] * 19
    right = [initial_upper] * 19
    for _ in range(iterations):
        left = [b + sum(c * x for c, x in zip(row, left)) // scale
                for b, row in zip(lower_forcing, kl)]
        right = [b + (sum(c * x for c, x in zip(row, right)) + scale - 1) // scale
                 for b, row in zip(upper_forcing, ku)]
        assert all(a <= b for a, b in zip(left, right))
    lower, upper = Q(left[0], scale), Q(right[0], scale)
    assert upper - lower < Q(1, 10**60)
    return {
        's': str(s),
        's_decimal': decimal(s),
        'model': ('positive lower comparison with postpromotion root-direct births and first-child virgin copies'
                  if first_promotion else
                  'physical nineteen-mark trigger, killed at each particle first intrinsic promotion'),
        'includes': 'all degrees and all untriggered direct-newborn generations',
        'excludes': ('remaining old-child copies and the difference between the bounded and true postpromotion root response'
                     if first_promotion else
                     'continuation of the source particle after its first promotion and resulting old-child copies'),
        'first_promotion_lower_continuation': first_promotion,
        'start_mark': '1/2',
        'tail_cutoff': cutoff,
        'asymptotic_order': order,
        'integer_scale_digits': scale_digits,
        'positive_box_iterations': iterations,
        'upper_untriggered_row_sum_exact': str(Q(q, scale)),
        'upper_untriggered_row_sum_decimal': decimal(Q(q, scale)),
        'initial_global_upper_exact': str(Q(initial_upper, scale)),
        'lower_exact': str(lower),
        'upper_exact': str(upper),
        'lower_decimal': decimal(lower, 80),
        'upper_decimal': decimal(upper, 80),
        'interval_width_exact': str(upper - lower),
        'interval_width_decimal': decimal(upper - lower),
        'seconds': perf_counter() - before,
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--s', action='append', help='Rational discount; may be repeated.')
    ap.add_argument('--first-promotion', action='store_true',
                    help='Include the proved postpromotion lower continuation; this remains a lower comparison.')
    ap.add_argument('--output', type=Path,
                    default=Path(__file__).with_name('one_core_solver_receipt.json'))
    args = ap.parse_args()
    discounts = list(map(Q, args.s)) if args.s else [Q(14141, 25000), Q(99, 175), Q(28286183, 50000000)]
    results = [solve(s, first_promotion=args.first_promotion) for s in discounts]
    document = {'status': 'PASS', 'scope': 'Certified auxiliary blocks; these are not values or bounds for mu.',
                'results': results}
    args.output.write_text(json.dumps(document, indent=2) + '\n')
    print(json.dumps(document, indent=2))


if __name__ == '__main__':
    main()
