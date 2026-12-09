#!/usr/bin/env python3
"""Exact checks for friend-tree arithmetic transfer and finite cancellation.

The infinite nonvanishing, asymptotic, and operator statements are proved
in the accompanying note. This script cross-checks independent finite
representations of the actual kernel, plus primitive denominator identities.
Only integer and Fraction arithmetic makes verification decisions.
"""

from collections import defaultdict
from fractions import Fraction as F
from math import lcm, prod
from pathlib import Path
import argparse
import json

from core_clock_kernel import CoreState, one_core_ring
from inert_growth_kernel import canonical_state
from check_denominator_transfer import run_checks as denominator_checks
from check_arithmetic_waiting_determinants import run_checks as determinant_checks


INITIAL = CoreState((), (1,), (1,))


def population(state):
    return state.k + sum(state.leaves)


def rates(state):
    """Separate leaf-source and core-source rates, including the null ring."""
    leaf, core = defaultdict(F), defaultdict(F)
    for i, count in enumerate(state.leaves):
        if count:
            leaf[canonical_state(state.add_leaf(i))] += count
    adjacency = state.neighbors()
    for i, degree in enumerate(state.degrees()):
        if state.leaves[i]:
            core[canonical_state(state.promote(i))] += F(state.leaves[i], degree)
        for target in adjacency[i]:
            core[canonical_state(state.add_leaf(target))] += F(1, degree)
        if state.stubs[i]:
            core[canonical_state(state)] += F(state.stubs[i], degree)
    return dict(leaf), dict(core)


def enumerate_states(cutoff):
    seen, queue = {INITIAL}, [INITIAL]
    for state in queue:
        if population(state) == cutoff:
            continue
        leaf, core = rates(state)
        for new in set(leaf) | set(core):
            if population(new) <= cutoff and new not in seen:
                seen.add(new)
                queue.append(new)
    return sorted(seen, key=lambda x: (population(x), x.k, x.edges, x.leaves))


def zero_matrix(size):
    return [[F(0) for _ in range(size)] for _ in range(size)]


def solve_upper(matrix, rhs):
    size = len(rhs)
    result = [F(0)] * size
    for i in range(size - 1, -1, -1):
        assert all(matrix[i][j] == 0 for j in range(i))
        result[i] = (rhs[i] - sum(
            (matrix[i][j] * result[j] for j in range(i + 1, size)), F(0)
        )) / matrix[i][i]
    return result


def clearer(s, start, cutoff):
    p, q = s.numerator, s.denominator
    degree_factors = prod(lcm(*range(1, n + 1)) for n in range(start, cutoff))
    holding_factors = prod(d * (p + q * n) - q
                           for n in range(start, cutoff + 1)
                           for d in range(2, n + 1))
    return degree_factors * holding_factors


def cancellation_checks():
    cases, entries, rewards, cleared, negative_controls = 0, 0, 0, 0, 0
    examples = []
    for cutoff in range(2, 7):
        states = enumerate_states(cutoff)
        index = {state: i for i, state in enumerate(states)}
        size = len(states)
        leaf, core = zero_matrix(size), zero_matrix(size)
        for i, state in enumerate(states):
            leaf_rates, core_rates = rates(state)
            assert sum(leaf_rates.values(), F()) == sum(state.leaves)
            assert sum(core_rates.values(), F()) == state.k
            for new, rate in leaf_rates.items():
                if new in index:
                    leaf[i][index[new]] += rate
            for new, rate in core_rates.items():
                if new in index:
                    core[i][index[new]] += rate

        for s in (F(1, 2), F(13, 23), F(1), F(2)):
            a_matrix, g_resolvent = zero_matrix(size), zero_matrix(size)
            q_matrix = zero_matrix(size)
            for i, state in enumerate(states):
                n = population(state)
                for j in range(size):
                    a_matrix[i][j] = -leaf[i][j]
                    g_resolvent[i][j] = -leaf[i][j] - core[i][j]
                a_matrix[i][i] += s + n
                g_resolvent[i][i] += s + n
                failures, successes, _ = one_core_ring(state, s, cutoff - n)
                for measure in (failures, successes):
                    for new, value in measure.items():
                        new = canonical_state(new)
                        if new in index:
                            q_matrix[i][index[new]] += value
                assert q_matrix[i][i] == 1 / (state.degrees()[0] * (s + n))

            # A Q = B compares the closed beta burst enumeration with
            # independent continuous-time leaf/core transition rates.
            for i in range(size):
                for j in range(size):
                    actual = sum((a_matrix[i][k] * q_matrix[k][j]
                                  for k in range(size)), F())
                    assert actual == core[i][j]
                    entries += 1

            c_reward = [F(state.k) for state in states]
            h_killed = solve_upper(a_matrix, c_reward)
            i_minus_q = [[F(i == j) - q_matrix[i][j]
                          for j in range(size)] for i in range(size)]
            value_ct = solve_upper(g_resolvent, c_reward)
            value_core = solve_upper(i_minus_q, h_killed)
            assert value_ct == value_core
            for i, state in enumerate(states):
                assert h_killed[i] < F(state.k) / (s + state.k)
                assert value_ct[i] >= 0
                assert (clearer(s, population(state), cutoff) * value_ct[i]).denominator == 1
                rewards += 1
                cleared += 1
            # Keeping the uncut reward after truncation is a real error.
            h_uncut = [F(state.k) / (s + state.k) for state in states]
            wrong = solve_upper(i_minus_q, h_uncut)
            assert wrong[index[INITIAL]] != value_ct[index[INITIAL]]
            negative_controls += 1
            if cutoff == 3:
                explicit = (1 + 1 / (s + F(8, 3)) + 1 / (s + F(5, 2))) / (s + F(3, 2))
                assert explicit == value_ct[index[INITIAL]]
                examples.append({'s': str(s), 'V_s_population_3': str(explicit)})
            cases += 1

    telescopes = 0
    for s in (F(1, 2), F(13, 23), F(1), F(2)):
        a = s + 2
        for j in range(25):
            r = lambda z: (z + a) / (a - 1)
            assert r(j) - F(j + 1) / (j + a + 1) * r(j + 1) == 1
            telescopes += 1
    return {
        'status': 'PASS', 'all_decisions_exact': True,
        'population_cutoffs': [2, 6], 'parameter_cutoff_cases': cases,
        'independent_matrix_entries_checked': entries,
        'finite_reward_checks': rewards, 'integer_clearer_checks': cleared,
        'killed_reward_negative_controls': negative_controls,
        'rational_telescope_identity_checks': telescopes,
        'explicit_cutoff_3_examples': examples,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    report = {
        'status': 'PASS',
        'denominators': denominator_checks(),
        'determinants': determinant_checks(),
        'finite_cancellation': cancellation_checks(),
        'scope': 'Exact finite cross-checks only. General nonvanishing, denominator asymptotics, and infinite operator statements rely on the written proofs. No claim of irrationality of mu.',
    }
    rendered = json.dumps(report, indent=2) + '\n'
    if args.output:
        args.output.write_text(rendered)
    print(rendered, end='')


if __name__ == '__main__':
    main()
