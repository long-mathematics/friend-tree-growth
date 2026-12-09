#!/usr/bin/env python3
"""Exact finite checks for the signed friend-tree defect identities.

These validate formula bookkeeping, not the unproved uniform growth estimate.
Only Python's standard library and the included core_clock_kernel are used.
"""
from __future__ import annotations

import argparse
import itertools
import json
from dataclasses import dataclass
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial
from pathlib import Path

from core_clock_kernel import allocations, burst_tail, burst_weight, rising


@dataclass(frozen=True)
class Tree:
    edges: tuple[tuple[int, int], ...]
    root: int

    @property
    def n(self):
        return len(self.edges) + 1


@lru_cache(None)
def neighbors(t):
    out = [[] for _ in range(t.n)]
    for i, j in t.edges:
        out[i].append(j)
        out[j].append(i)
    return tuple(tuple(row) for row in out)


@lru_cache(None)
def degrees(t):
    return tuple(len(row) + (i == t.root) for i, row in enumerate(neighbors(t)))


@lru_cache(None)
def add(t, a):
    return Tree(tuple(sorted(t.edges + ((a, t.n),))), t.root)


@lru_cache(None)
def rates(t):
    d = degrees(t)
    return tuple(sum((F(1, d[v]) for v in row), F()) for row in neighbors(t))


@lru_cache(None)
def generator_power(t, k):
    if k == 0:
        return F(sum(d >= 2 for d in degrees(t)))
    base = generator_power(t, k - 1)
    return sum((r * (generator_power(add(t, a), k - 1) - base)
                for a, r in enumerate(rates(t))), F())


def gradient(t, a, k):
    return generator_power(add(t, a), k) - generator_power(t, k)


def signed_defect(t, a, k):
    base = gradient(t, a, k)
    value = sum((r * (gradient(add(t, w), a, k) - base)
                 for w, r in enumerate(rates(t))), F())
    ta, d = add(t, a), degrees(t)[a]
    value += gradient(ta, a, k) + gradient(ta, t.n, k) / (d + 1)
    value -= sum((gradient(ta, w, k) for w in neighbors(t)[a]), F()) / (d * (d + 1))
    return value


def prufer_edges(n, word):
    d = [1] * n
    for v in word:
        d[v] += 1
    edges = []
    for v in word:
        leaf = next(i for i in range(n) if d[i] == 1)
        edges.append(tuple(sorted((leaf, v))))
        d[leaf] -= 1
        d[v] -= 1
    tail = [i for i in range(n) if d[i] == 1]
    edges.append(tuple(tail))
    return tuple(sorted(edges))


def run_checks():
    counts = {"gradient_intertwinings": 0, "initial_core_slopes": 0,
              "paired_burst_marginals": 0, "paired_prefix_masses": 0,
              "coupling_probability_rows": 0}
    shapes = []
    for n in range(2, 5):
        shapes.extend(prufer_edges(n, word) for word in itertools.product(range(n), repeat=n-2))
    shapes.extend([
        ((0, 1), (1, 2), (2, 3), (3, 4)),
        ((0, 1), (0, 2), (0, 3), (0, 4)),
        ((0, 1), (0, 2), (0, 3), (3, 4)),
    ])
    for edges in shapes:
        n = len(edges) + 1
        for root in range(n):
            t = Tree(edges, root)
            for a in range(n):
                for k in range(3):
                    assert gradient(t, a, k + 1) == signed_defect(t, a, k), (t, a, k)
                    counts["gradient_intertwinings"] += 1
                d = degrees(t)[a]
                if d >= 2:
                    c = (a == root) + sum(degrees(t)[w] >= 2 for w in neighbors(t)[a])
                    assert gradient(t, a, 1) == F(c, d*(d+1))
                    counts["initial_core_slopes"] += 1

    for leaves in [(0,), (1,), (2,), (0, 1), (1, 1), (2, 1), (1, 0, 2)]:
        k, ell = len(leaves), sum(leaves)
        for index in range(k):
            larger = tuple(l + (i == index) for i, l in enumerate(leaves))
            for s in [F(1, 2), F(1133, 2000), F(1), F(2)]:
                alpha = s + k
                prefix = F()
                for j in range(4):
                    for extra in allocations(larger, j):
                        terminal = tuple(l + z for l, z in zip(larger, extra))
                        total = F()
                        for common_i in range(leaves[index], terminal[index]):
                            if leaves[index] == 0 and common_i != 0:
                                continue
                            common = list(terminal)
                            common[index] = common_i
                            z = terminal[index] - common_i
                            coefficient = 1
                            for l, m in zip(leaves, common):
                                if l == 0:
                                    assert m == 0
                                else:
                                    coefficient *= comb(m - 1, l - 1)
                            second_beta = sum(common) + z - ell
                            total += F(coefficient * factorial(second_beta - 1)) / rising(s+k+ell+1, second_beta)
                        expected = burst_weight(larger, extra, alpha)
                        assert total == expected, (leaves, index, s, extra)
                        prefix += total
                        counts["paired_burst_marginals"] += 1
                expected_prefix = (1 - burst_tail(ell+1, alpha, 4)) / alpha
                assert prefix == expected_prefix
                counts["paired_prefix_masses"] += 1

    for l, c, z in itertools.product(range(5), range(1, 6), range(1, 6)):
        d = l + c
        if d < 2:
            continue
        promotion = F(l, d)
        common_neighbor = F(1, d+z)
        mismatch_neighbor = F(z, d*(d+z))
        assert promotion + c*(common_neighbor + mismatch_neighbor) == 1
        assert promotion + c*mismatch_neighbor == F(l+z, d+z)
        assert common_neighbor + mismatch_neighbor == F(1, d)
        counts["coupling_probability_rows"] += 1

    return {"status": "PASS", "counts": counts,
            "functions_checked": ["C", "L C", "L^2 C"],
            "scope": "Finite exact implementation checks; all-state proofs are in the note. No lambda=mu or irrationality claim.",
            "generator_cache_entries": generator_power.cache_info().currsize}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    report = run_checks()
    text = json.dumps(report, indent=2) + "\n"
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(text)
    print(text, end="")


if __name__ == "__main__":
    main()
