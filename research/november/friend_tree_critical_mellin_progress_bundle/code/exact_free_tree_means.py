#!/usr/bin/env python3
"""Exact expected core counts for the original free friend tree.

Enumerates unrooted core trees with integer leaf multiplicities. Rates are
assembled directly from the source-clock rule; all probabilities are exact.
This is a finite diagnostic, not an asymptotic exponent or irrationality proof.
"""

from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import lcm
from pathlib import Path
import argparse
import json

from core_clock_kernel import CoreState


@lru_cache(maxsize=None)
def canonical_free(state):
    assert not any(state.stubs)
    adj = state.neighbors()
    live = set(range(state.k))
    degrees = [len(row) for row in adj]
    layer = [i for i in live if degrees[i] <= 1]
    while len(live) > 2:
        following = []
        for i in layer:
            live.remove(i)
            for j in adj[i]:
                if j in live:
                    degrees[j] -= 1
                    if degrees[j] == 1:
                        following.append(j)
        layer = following

    def encode(i, parent):
        return state.leaves[i], tuple(sorted(encode(j, i) for j in adj[i] if j != parent))

    code = min(encode(i, -1) for i in live)
    leaves, edges = [], []

    def decode(node, parent=None):
        vertex = len(leaves)
        leaves.append(node[0])
        if parent is not None:
            edges.append((parent, vertex))
        for child in node[1]:
            decode(child, vertex)

    decode(code)
    return CoreState(tuple(edges), tuple(leaves))


def mean_sequence(max_n, progress=False):
    if max_n < 3:
        raise ValueError('Need max_n >= 3')
    current = {CoreState((), (2,)): F(1)}
    rows = [{'n': 2, 'mean': '0', 'states': 1}]
    means = {2: F(0)}
    for n in range(3, max_n + 1):
        assert sum(current.values(), F()) == 1
        mean = sum((state.k * mass for state, mass in current.items()), F())
        promotion = sum((state.promotion_rate() * mass for state, mass in current.items()), F())
        means[n] = mean
        row = {'n': n, 'mean': str(mean), 'mean_numerator': str(mean.numerator),
               'mean_denominator': str(mean.denominator),
               'mean_promotion_rate': str(promotion), 'states': len(current)}
        rows.append(row)
        if progress:
            print(json.dumps({'n': n, 'states': len(current), 'mean': str(mean)}), flush=True)
        if n == max_n:
            break
        following = defaultdict(F)
        for state, mass in current.items():
            adj, full_degree = state.neighbors(), state.degrees()
            rate_sum = F()
            for i, count in enumerate(state.leaves):
                leaf_gain = F(count) + sum((F(1, full_degree[j]) for j in adj[i]), F())
                if leaf_gain:
                    following[canonical_free(state.add_leaf(i))] += mass * leaf_gain / n
                rate_sum += leaf_gain
                promotion_rate = F(count, full_degree[i])
                if promotion_rate:
                    following[canonical_free(state.promote(i))] += mass * promotion_rate / n
                rate_sum += promotion_rate
            assert rate_sum == n
        next_mean = sum((state.k * mass for state, mass in following.items()), F())
        assert next_mean == mean + promotion / n
        current = dict(following)

    # Full trees on n vertices have one of these classical small tree counts;
    # these are diagnostics of unrooted isomorphism reduction, not proof inputs.
    known = {3:1, 4:2, 5:3, 6:6, 7:11, 8:23, 9:47, 10:106,
             11:235, 12:551, 13:1301, 14:3159, 15:7741, 16:19320}
    for row in rows:
        if row['n'] in known:
            assert row['states'] == known[row['n']]

    increments = [means[n + 1] - means[n] for n in range(3, max_n)]
    difference_rows = []
    layer = increments
    for order in range(len(increments)):
        signed = [((-1) ** order) * value for value in layer]
        difference_rows.append({'order': order, 'signed_values': list(map(str, signed)),
                                'all_nonnegative': all(x >= 0 for x in signed)})
        layer = [layer[i + 1] - layer[i] for i in range(len(layer) - 1)]
    return {'status': 'PASS', 'all_decisions_exact': True, 'max_n': max_n,
            'means': rows, 'alternating_increment_differences': difference_rows,
            'scope': 'Exact finite original-model means, with no asymptotic or irrationality conclusion.'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--max-n', type=int, default=14)
    parser.add_argument('--output', type=Path)
    parser.add_argument('--progress', action='store_true')
    args = parser.parse_args()
    report = mean_sequence(args.max_n, args.progress)
    rendered = json.dumps(report, indent=2) + '\n'
    if args.output:
        args.output.write_text(rendered)
    if not args.progress:
        print(rendered, end='')
