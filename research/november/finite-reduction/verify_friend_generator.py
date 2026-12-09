#!/usr/bin/env python3
"""Exact checks for an infinite generator hierarchy in the friend tree.

The initial state is a star with d leaves, where d is a symbolic variable.
Only the original hub has a leaf count depending on d.  All full core-state
transitions are enumerated with exact rational rates; no pole-residue formula
is used to compute the generator iterates.

For k >= 2 the theorem being checked is

    Res_{d=-(k-2)} (L**k C)(star_d)
        = (-1)**(k-1) * rising_factorial(5/2, k-2).

These finite checks support the symbolic proof, but are not a proof for all k.
Requires Python 3 and SymPy.  Run: python verify_friend_generator.py
"""

from __future__ import annotations

import argparse
from collections import defaultdict
from dataclasses import dataclass
from functools import lru_cache
from time import perf_counter

import sympy as sp


d = sp.Symbol("d")


@dataclass(frozen=True)
class CoreState:
    # At vertex zero, this is the offset in L_0 = d + leaves[0].
    # At all other vertices it is the ordinary integer leaf count.
    leaves: tuple[int, ...]
    edges: tuple[tuple[int, int], ...]

    def leaf_count(self, i: int) -> sp.Expr:
        return d + self.leaves[0] if i == 0 else sp.Integer(self.leaves[i])

    def neighbors(self) -> tuple[tuple[int, ...], ...]:
        out: list[list[int]] = [[] for _ in self.leaves]
        for i, j in self.edges:
            out[i].append(j)
            out[j].append(i)
        return tuple(tuple(row) for row in out)

    def add_leaf(self, i: int) -> CoreState:
        leaves = list(self.leaves)
        leaves[i] += 1
        return CoreState(tuple(leaves), self.edges)

    def promote_leaf(self, i: int) -> CoreState:
        leaves = list(self.leaves)
        leaves[i] -= 1
        new_vertex = len(leaves)
        leaves.append(1)
        return CoreState(tuple(leaves), self.edges + ((i, new_vertex),))


INITIAL = CoreState((0,), ())


@lru_cache(maxsize=None)
def transitions(state: CoreState) -> tuple[tuple[CoreState, sp.Expr], ...]:
    """Every exact off-diagonal transition, followed by the diagonal term."""
    neighbors = state.neighbors()
    leaves = [state.leaf_count(i) for i in range(len(state.leaves))]
    degrees = [leaves[i] + len(neighbors[i]) for i in range(len(leaves))]
    out: list[tuple[CoreState, sp.Expr]] = []
    total = sp.Integer(0)
    for i in range(len(leaves)):
        gain_rate = leaves[i] + sum(1 / degrees[j] for j in neighbors[i])
        gain_rate = sp.cancel(gain_rate)
        out.append((state.add_leaf(i), gain_rate))
        total += gain_rate
        # A fixed ordinary zero leaf count forbids promotion.  The symbolic
        # hub leaf count stays positive for all sufficiently large d.
        if i == 0 or state.leaves[i] > 0:
            birth_rate = sp.cancel(leaves[i] / degrees[i])
            out.append((state.promote_leaf(i), birth_rate))
            total += birth_rate
    total = sp.cancel(total)
    population = len(leaves) + sum(leaves)
    assert sp.cancel(total - population) == 0
    out.append((state, -total))
    return tuple(out)


@lru_cache(maxsize=None)
def birth_intensity(state: CoreState) -> sp.Expr:
    neighbors = state.neighbors()
    return sp.cancel(sum(
        state.leaf_count(i) / (state.leaf_count(i) + len(neighbors[i]))
        for i in range(len(state.leaves))
    ))


def apply_generator_to_weights(
    weights: dict[CoreState, sp.Expr],
) -> dict[CoreState, sp.Expr]:
    """Forward signed expansion for applying one additional generator."""
    new: dict[CoreState, sp.Expr] = defaultdict(lambda: sp.Integer(0))
    for state, coefficient in weights.items():
        for target, rate in transitions(state):
            new[target] += coefficient * rate
    return {state: coefficient for state, expression in new.items()
            if (coefficient := sp.cancel(expression)) != 0}


def evaluate(weights: dict[CoreState, sp.Expr], observable) -> sp.Expr:
    return sp.cancel(sum(weight * observable(state)
                         for state, weight in weights.items()))


def check_generator(max_k: int) -> list[sp.Expr]:
    start = perf_counter()
    # Use C for the first step to verify LC=B from full transitions too.
    first_weights = apply_generator_to_weights({INITIAL: sp.Integer(1)})
    first = evaluate(first_weights, lambda state: len(state.leaves))
    assert sp.cancel(first - birth_intensity(INITIAL)) == 0

    values = [sp.Integer(1), first]
    weights = {INITIAL: sp.Integer(1)}
    print("Full symbolic core-state generator enumeration")
    print(f"k=0: {values[0]}")
    print(f"k=1: {values[1]}")
    for k in range(2, max_k + 1):
        # L^k C = L^(k-1) B; weights enumerate the full generator,
        # including off-diagonal transitions and diagonal terms.
        weights = apply_generator_to_weights(weights)
        value = evaluate(weights, birth_intensity)
        values.append(value)
        j = k - 2
        actual = sp.limit((d + j) * value, d, -j)
        expected = (-1) ** (j + 1) * sp.rf(sp.Rational(5, 2), j)
        assert sp.cancel(actual - expected) == 0, (k, actual, expected)
        # The highest new pole is simple and absent from all lower iterates.
        assert actual.is_finite and actual != 0
        for lower in values[:-1]:
            assert sp.limit((d + j) * lower, d, -j) == 0
        print(f"k={k}: {sp.apart(value, d)}")
        print(f"  expanded_states={len(weights)}, new_pole={-j}, "
              f"residue={actual}, expected={expected}: PASS")

    assert values[2] == sp.cancel(sp.Rational(1, 2) - 1/d)
    if max_k >= 3:
        reference = (sp.Rational(1, 6) + sp.Rational(5, 2)/(d+1)
                     - sp.Rational(5, 6)/d + 1/d**2)
        assert sp.cancel(values[3] - reference) == 0
    print(f"Full-generator checks passed in {perf_counter() - start:.3f}s")
    return values


def check_residue_histories(max_j: int = 10) -> None:
    print("Exact finite-history residue check")
    for j in range(max_j + 1):
        history_sum = sp.Integer(0)
        for a in range(j + 1):
            before = sp.prod(-j + r for r in range(a))
            after = sp.prod(-j + r - sp.Rational(1, 2)
                            for r in range(a, j))
            history_sum -= before * after
        expected = (-1) ** (j + 1) * sp.rf(sp.Rational(5, 2), j)
        assert history_sum == expected
        print(f"j={j}: residue={history_sum}: PASS")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-k", type=int, default=5,
                        help="maximum full-generator iterate (default: 5)")
    args = parser.parse_args()
    if args.max_k < 2:
        parser.error("--max-k must be at least 2")
    check_generator(args.max_k)
    check_residue_histories()
    print("ALL EXACT CHECKS PASSED")


if __name__ == "__main__":
    main()
