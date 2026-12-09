#!/usr/bin/env python3
"""Exact genealogy coefficients for the ORIGINAL random friend tree.

This module reuses only the canonical rooted-tree utilities from
``killed_kernel.py``.  The attachment rates here have NO root modification,
external boundary, or killing.  The initial state is T_3 rooted at its
degree-two centre.

Let p[m,n] be the probability that the birth producing the n-vertex tree
promotes a leaf at distance m from the original centre.  Core genealogy is
exactly distance in the rooted core tree.  All p[m,n] below are computed
with fractions.Fraction, aggregating histories by canonical rooted trees.

The discounted generation coefficient has the explicit positive series

    A_m(s) = sum(p[m,n] * product(j/(j+s), j=3,...,n-1), n=4,...).

Finite partial sums are exact at rational s.  For every s > 0 and m >= 1,
A_m(s) <= s**(-m).  An explicit omitted-tail bound is implemented both as
a floating evaluation (NOT an interval certificate) and as a deliberately
loose, completely rational bound at time k*log(2).

The script verifies the independent first-birth calculations
p[1,4]=1/3, p[1,5]=5/24, p[2,5]=1/24, and the exact mean core counts
at n=3,...,10 published in uzay-eth/friend-tree-exponent.  It does not
compute a useful approximation to the exponent, claim an effective
generation-truncation rate, or claim a numerical bracket improvement.
"""

from __future__ import annotations

import argparse
import math
from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction
from functools import cache
from pathlib import Path as FilePath
from typing import Iterable

from killed_kernel import (
    Path,
    Tree,
    add_leaf,
    core_count,
    size,
    subtree_at,
    vertex_paths,
)


CENTER_STAR: Tree = ((), ())

# Third column of verify/motif-bracket/exact_rationals_n21.txt at commit
# ba2ec2e1935e0858e6bae2b40a9ee07c9b5665aa of
# https://github.com/uzay-eth/friend-tree-exponent .
KNOWN_CORE_MEANS = {
    3: Fraction(1),
    4: Fraction(4, 3),
    5: Fraction(19, 12),
    6: Fraction(647, 360),
    7: Fraction(17189, 8640),
    8: Fraction(4717423, 2177280),
    9: Fraction(101568829, 43545600),
    10: Fraction(200684675729, 80621568000),
}


@cache
def original_transitions(tree: Tree) -> tuple[tuple[Tree, int, Fraction], ...]:
    """Return (next tree, promoted generation or 0, original birth rate).

    The root must already be core.  Symmetric sources/targets retain their
    multiplicities before equal results are aggregated.  In particular the
    distinguished root uses denominator degree(root), with no added 1.
    """
    if len(tree) < 2:
        raise ValueError("The distinguished root must already be core.")
    target_rates: dict[Path, Fraction] = defaultdict(Fraction)
    for source in vertex_paths(tree):
        children = subtree_at(tree, source)
        degree = len(children) + bool(source)
        rate = Fraction(1, degree)
        if source:
            target_rates[source[:-1]] += rate
        for index in range(len(children)):
            target_rates[source + (index,)] += rate

    result: dict[tuple[Tree, int], Fraction] = defaultdict(Fraction)
    for target, rate in target_rates.items():
        degree = len(subtree_at(tree, target)) + bool(target)
        generation = len(target) if degree == 1 else 0
        result[add_leaf(tree, target), generation] += rate
    if sum(result.values(), Fraction()) != size(tree):
        raise AssertionError("Original birth rates must sum to population size.")
    return tuple((state, generation, rate)
                 for (state, generation), rate in sorted(result.items()))


@dataclass(frozen=True)
class GenealogyCoefficients:
    max_vertices: int
    birth_probabilities: dict[tuple[int, int], Fraction]
    core_means: dict[int, Fraction]
    state_counts: dict[int, int]

    def probability(self, generation: int, vertices: int) -> Fraction:
        if not 4 <= vertices <= self.max_vertices:
            raise ValueError("Requested birth is outside the enumerated sizes.")
        if generation < 1:
            raise ValueError("New core generations start at 1.")
        return self.birth_probabilities.get((generation, vertices), Fraction())


def enumerate_genealogy(max_vertices: int = 10) -> GenealogyCoefficients:
    """Enumerate exact original-model probabilities from centre-rooted T_3."""
    if max_vertices < 3:
        raise ValueError("Require max_vertices >= 3.")
    weights: dict[Tree, Fraction] = {CENTER_STAR: Fraction(1)}
    births: dict[tuple[int, int], Fraction] = defaultdict(Fraction)
    means: dict[int, Fraction] = {}
    state_counts: dict[int, int] = {}
    cumulative_generation: dict[int, Fraction] = defaultdict(Fraction)
    for n in range(3, max_vertices + 1):
        if sum(weights.values(), Fraction()) != 1:
            raise AssertionError(f"Probability mass is not one at n={n}.")
        means[n] = sum((weight * core_count(tree)
                        for tree, weight in weights.items()), Fraction())
        state_counts[n] = len(weights)
        # Independent evaluation of generation counts from the current trees.
        direct_generation: dict[int, Fraction] = defaultdict(Fraction)
        for tree, weight in weights.items():
            for vertex in vertex_paths(tree):
                if vertex and len(subtree_at(tree, vertex)) + 1 >= 2:
                    direct_generation[len(vertex)] += weight
        if dict(direct_generation) != dict(cumulative_generation):
            raise AssertionError(f"Birth increments disagree with generation counts at n={n}.")
        if means[n] != 1 + sum(cumulative_generation.values(), Fraction()):
            raise AssertionError(f"Generation totals disagree with core count at n={n}.")
        if n == max_vertices:
            break
        following: dict[Tree, Fraction] = defaultdict(Fraction)
        for tree, weight in weights.items():
            for new_tree, generation, rate in original_transitions(tree):
                probability = weight * rate / n
                following[new_tree] += probability
                if generation:
                    births[generation, n + 1] += probability
                    cumulative_generation[generation] += probability
        weights = dict(following)
    return GenealogyCoefficients(max_vertices, dict(births), means, state_counts)


def coefficient_partial(
    data: GenealogyCoefficients, generation: int, s: Fraction,
    max_vertices: int | None = None,
) -> Fraction:
    """Compute the exact rational A_{m,N}(s), a lower bound on A_m(s)."""
    s = Fraction(s)
    N = data.max_vertices if max_vertices is None else max_vertices
    if generation < 1 or s <= 0 or not 3 <= N <= data.max_vertices:
        raise ValueError("Require m >= 1, s > 0 and 3 <= N <= enumerated size.")
    discount = Fraction(1)
    answer = Fraction()
    for n in range(4, N + 1):
        discount *= Fraction(n - 1) / (n - 1 + s)
        answer += data.birth_probabilities.get((generation, n), Fraction()) * discount
    return answer


def coefficient_tail_bound_float(
    generation: int, s: float, max_vertices: int, time: float,
) -> float:
    """Evaluate an analytic tail bound in floats; NOT certified interval arithmetic.

    Split omitted births into times beyond ``time`` and births by ``time``
    occurring after population exceeds ``max_vertices``.  The first part is
    a gamma-integral bound; the second is a size-biased Yule tail.
    """
    if generation < 1 or s <= 0 or max_vertices < 3 or time <= 0:
        raise ValueError("Require m >= 1, s,time > 0 and N >= 3.")
    gamma_tail = s ** (-generation) * math.exp(-s * time) * sum(
        (s * time) ** j / math.factorial(j) for j in range(generation)
    )
    p = math.exp(-time)
    yule_tail = 3 / p * sum(
        math.comb(max_vertices + 1, j) * p**j * (1 - p) ** (max_vertices + 1 - j)
        for j in range(4)
    )
    return min(s ** (-generation), gamma_tail + yule_tail)


def coefficient_tail_bound_dyadic(
    generation: int, s: Fraction, max_vertices: int, time_units: int,
) -> Fraction:
    """Return a completely rational upper bound for the omitted coefficient.

    Use time = time_units*log(2).  The Yule tail is exactly rational.  For the
    gamma tail use log(2) <= 1 and
    2**(-s*time_units) <= 2**(-floor(s*time_units)).  These inequalities make
    the answer looser, but every calculation and the final bound are exact.
    """
    s = Fraction(s)
    if generation < 1 or s <= 0 or max_vertices < 3 or time_units < 1:
        raise ValueError("Require m >= 1, s > 0, N >= 3 and integer time_units >= 1.")
    x = s * time_units
    floor_x = x.numerator // x.denominator
    gamma_tail = s ** (-generation) * Fraction(1, 2**floor_x) * sum(
        (x**j / math.factorial(j) for j in range(generation)), Fraction()
    )
    p = Fraction(1, 2**time_units)
    yule_tail = 3 / p * sum(
        (math.comb(max_vertices + 1, j) * p**j
         * (1 - p) ** (max_vertices + 1 - j) for j in range(4)),
        Fraction(),
    )
    return min(s ** (-generation), gamma_tail + yule_tail)


def check_known_values(
    data: GenealogyCoefficients, reference_table: FilePath | None = None,
) -> None:
    """Check non-implementation-derived low-order values and published means."""
    first_births = {(1, 4): Fraction(1, 3), (1, 5): Fraction(5, 24),
                    (2, 5): Fraction(1, 24)}
    for key, expected in first_births.items():
        if key[1] <= data.max_vertices and data.birth_probabilities.get(key) != expected:
            raise AssertionError(f"p{key} differs from the hand calculation {expected}.")
    reference = dict(KNOWN_CORE_MEANS)
    if reference_table is not None:
        for line in reference_table.read_text().splitlines():
            fields = line.split()
            if fields and not fields[0].startswith("#"):
                reference[int(fields[0])] = Fraction(fields[2])
    for n, expected in reference.items():
        if n <= data.max_vertices and data.core_means[n] != expected:
            raise AssertionError(f"Mean at n={n}: {data.core_means[n]} != {expected}.")


def main(argv: Iterable[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-vertices", type=int, default=10)
    parser.add_argument("--s", type=Fraction, default=Fraction(113, 200))
    parser.add_argument("--generations", type=int, default=3)
    parser.add_argument("--tail-time-units", type=int, default=2)
    parser.add_argument("--reference-table", type=FilePath)
    args = parser.parse_args(list(argv) if argv is not None else None)
    if args.s <= 0 or args.generations < 1 or args.tail_time_units < 1:
        parser.error("Require s > 0 and positive generations/tail-time-units.")
    data = enumerate_genealogy(args.max_vertices)
    check_known_values(data, args.reference_table)
    print("PASS: original rates, probability mass, generation counts and exact reference means.")
    print("Original model; no killing or distinguished-root rate modification.")
    print("n | canonical ROOTED states | exact E[C_n] | promotion probabilities p[m,n]")
    for n in range(3, args.max_vertices + 1):
        probabilities = ", ".join(
            f"m={m}: {p}" for (m, birth_n), p in sorted(data.birth_probabilities.items())
            if birth_n == n
        ) or "initial state"
        print(f"{n} | {data.state_counts[n]} | {data.core_means[n]} | {probabilities}")
    print(f"Exact coefficient partials at s={args.s}, N={args.max_vertices}:")
    for m in range(1, args.generations + 1):
        partial = coefficient_partial(data, m, args.s)
        tail = coefficient_tail_bound_dyadic(m, args.s, args.max_vertices, args.tail_time_units)
        # A_m <= s^(-m) supplies a further exact upper bound on the remainder.
        tail = min(tail, args.s ** (-m) - partial)
        print(f"m={m}: partial={partial} ({float(partial):.10g}); rational omitted-tail bound={tail}")
    print("Small-population coefficients do not approximate the exponent reliably.")
    print("No effective generation-truncation rate or improved exponent bracket is claimed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
