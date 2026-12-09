#!/usr/bin/env python3
"""Exact finite enclosures for the actual discounted core-count resolvent.

Uses the corrected supersolution for s>=BETA and the eliminated core-ring
kernel. Every retained value and error bound is rational. The certified
interval is usually very wide at small depth; this is an effective-convergence
calculator, not a claim of a useful small-depth numerical approximation.
"""
import argparse
from fractions import Fraction as Q
from functools import lru_cache
import json
from pathlib import Path

from core_clock_kernel import CoreState, one_core_ring
from continuation_supersolution import (
    CorrectedSupersolution, BETA, TAU, GROUPED_UPPER, NU,
)


def relative_max_added(state, s, relative_cutoff):
    """Retain burst-final leaf total strictly below ceil(P*(ell+k+s))."""
    if relative_cutoff < 2 or not isinstance(relative_cutoff, int):
        raise ValueError('P must be an integer at least 2.')
    boundary = relative_cutoff * (sum(state.leaves) + state.k + Q(s))
    ceiling = -(-boundary.numerator // boundary.denominator)
    return ceiling - sum(state.leaves) - 1


class ResolventSeries:
    """Memoized positive recurrence L_0=0, L_r=h+Q^[P] L_(r-1)."""
    def __init__(self, model, s, relative_cutoff=2):
        self.model = model
        self.s = Q(s)
        self.P = relative_cutoff
        if self.s < BETA or not isinstance(self.P, int) or self.P < 2:
            raise ValueError(f'Need rational s>={BETA} and integer P>=2.')
        self.a = (GROUPED_UPPER + TAU) / model.denominator(self.s)
        self.c = 1 / self.a
        self.row = lru_cache(maxsize=None)(self._row)
        self.lower = lru_cache(maxsize=None)(self._lower)

    def _row(self, state):
        cutoff = relative_max_added(state, self.s, self.P)
        failures, promotions, missing = one_core_ring(state, self.s, cutoff)
        transitions = dict(failures)
        for next_state, mass in promotions.items():
            transitions[next_state] = transitions.get(next_state, Q()) + mass
        assert sum(transitions.values(), Q()) + missing == Q(state.k) / (state.k + self.s)
        return tuple(transitions.items()), missing

    def _lower(self, state, depth):
        if not isinstance(depth, int) or depth < 0:
            raise ValueError('Depth n must be a nonnegative integer.')
        if depth == 0:
            return Q()
        reward = Q(state.k) / (self.s + state.k)
        if depth == 1:
            return reward
        transitions, _ = self.row(state)
        return reward + sum((mass * self.lower(next_state, depth - 1)
                             for next_state, mass in transitions), Q())

    def tail_product(self, core_count, depth):
        product = Q(1)
        for j in range(depth):
            factor = 1 - self.c / (self.s + core_count + j)
            if not 0 <= factor <= 1:
                raise AssertionError('Invalid contraction factor for the certified seed.')
            product *= factor
        return product

    def interval(self, state, depth):
        lower = self.lower(state, depth)
        seed = self.model.u0(state, self.s)
        product = self.tail_product(state.k, depth)
        series_tail = seed * product
        burst_error = Q(depth * (state.k + depth), self.P ** state.k) * self.a
        uncapped_upper = lower + series_tail + burst_error
        upper = min(seed, uncapped_upper)
        assert Q() <= lower <= upper
        return {
            'lower': lower, 'upper': upper, 'uncapped_upper': uncapped_upper,
            'seed_upper': seed, 'tail_product': product,
            'series_tail_bound': series_tail, 'burst_error_bound': burst_error,
        }


def run_checks(model):
    states = [CoreState((), (1,), (1,)),
              CoreState(((0, 1),), (0, 1), (1, 0)),
              CoreState(((0, 1),), (1, 1), (1, 0))]
    discounts = [BETA, NU, Q(3, 5)]
    recurrences = mass_checks = omitted_checks = monotone_checks = interval_checks = 0
    for state in states:
        for s in discounts:
            previous_lower = None
            for P in (2, 3):
                calc = ResolventSeries(model, s, P)
                cutoff = relative_max_added(state, s, P)
                failures, promotions, omitted = one_core_ring(state, s, cutoff)
                nonpromotion_mass = sum(failures.values(), Q())
                promotion_mass = sum(promotions.values(), Q())
                h = Q(state.k) / (s + state.k)
                assert nonpromotion_mass + promotion_mass + omitted == h
                transitions, cached_missing = calc.row(state)
                assert cached_missing == omitted
                assert sum((mass for _, mass in transitions), Q()) == nonpromotion_mass + promotion_mass
                mass_checks += 1
                assert omitted <= Q(1, P ** state.k)
                omitted_checks += 1
                expected = [Q(), h,
                            h + nonpromotion_mass * h
                            + promotion_mass * Q(state.k + 1) / (s + state.k + 1)]
                for n, value in enumerate(expected):
                    assert calc.lower(state, n) == value
                    recurrences += 1
                    result = calc.interval(state, n)
                    assert value <= result['upper'] <= result['seed_upper']
                    interval_checks += 1
                assert calc.tail_product(state.k, 0) == 1
                assert calc.tail_product(state.k, 1) == 1 - calc.c / (s + state.k)
                assert calc.tail_product(state.k, 2) == ((1 - calc.c / (s + state.k))
                                                       * (1 - calc.c / (s + state.k + 1)))
                if previous_lower is not None:
                    assert previous_lower <= calc.lower(state, 2)
                    monotone_checks += 1
                previous_lower = calc.lower(state, 2)
    return {
        'status': 'PASS', 'depths_checked': [0, 1, 2], 'relative_cutoffs': [2, 3],
        'states': len(states), 'discounts': [str(s) for s in discounts],
        'closed_form_recurrence_checks': recurrences,
        'original_kernel_mass_checks': mass_checks,
        'omitted_mass_bound_checks': omitted_checks,
        'interval_consistency_checks': interval_checks,
        'cutoff_monotonicity_checks': monotone_checks,
        'scope': 'Small finite recurrence/mass checks against the original kernel; the infinite resolvent enclosure uses the accompanying theorem.',
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--certificate', type=Path, required=True)
    ap.add_argument('--s', default='1133/2000')
    ap.add_argument('--n', type=int, default=2, help='Number of positive-series reward terms.')
    ap.add_argument('--P', type=int, default=2, help='Integer relative burst cutoff, at least 2.')
    ap.add_argument('--state', help='JSON with edges, leaves and stubs; default is the newborn component.')
    ap.add_argument('--check', action='store_true', help='Run only the small n=0/1/2 recurrence/mass checks.')
    ap.add_argument('--output', type=Path)
    args = ap.parse_args()
    with CorrectedSupersolution(args.certificate) as model:
        if args.check:
            report = run_checks(model)
        else:
            state_data = json.loads(args.state) if args.state else {'edges': [], 'leaves': [1], 'stubs': [1]}
            state = CoreState(tuple(tuple(edge) for edge in state_data['edges']),
                              tuple(state_data['leaves']), tuple(state_data['stubs']))
            calc = ResolventSeries(model, Q(args.s), args.P)
            values = calc.interval(state, args.n)
            report = {
                'object': 'V_s(y) = E_y integral_0^infinity exp(-s*t) C(X_t) dt',
                's': str(calc.s), 'n': args.n, 'P': args.P, 'state': state_data,
                'proved_discount_range': f's>={BETA}',
                'a': str(calc.a), 'c': str(calc.c),
                **{key: str(value) for key, value in values.items()},
                'memoized_values': calc.lower.cache_info().currsize,
                'memoized_kernel_rows': calc.row.cache_info().currsize,
                'interpretation': 'Rigorous enclosure. At small n this bound is generally too wide to provide a useful numerical approximation.',
            }
    if args.output:
        args.output.write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
