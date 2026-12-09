#!/usr/bin/env python3
"""Exact signed pole filters and depth-sensitive proper-birth envelopes.

The residue coordinates use coefficients constant in the discount. Polynomial
weights are deliberately separate. Prescribed rational zeros below are exact
interpolation examples, not nonvanishing witnesses or evaluations at mu.
Only Python's standard library is used; no floating-point proof decisions.
"""

from __future__ import annotations

import argparse
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
import json
from math import comb, factorial
from pathlib import Path

from check_critical_root_forms import poly_add, poly_multiply, poly_value
from inert_growth_kernel import INERT_INITIAL, core_depths
from primitive_population_tools import (
    lower, pole_pairs, primitive_form, proper_channels, require,
)


def valid_budget(births: int) -> None:
    if not isinstance(births, int) or births < 1:
        raise ValueError("Require a positive integer proper-birth budget.")


@lru_cache(maxsize=None)
def terminal_residue_matrix(births: int) -> tuple[tuple[F, ...], ...]:
    """Rows: d=N+1,...,2 at population N+1. Columns: m=1,...,N."""
    valid_budget(births)
    data = [primitive_form(m, births) for m in range(1, births + 1)]
    rows = []
    for degree in range(births + 1, 1, -1):
        root = -F(degree * (births + 1) - 1, degree)
        row = []
        for generation, (B, kappa, Q, _, _) in enumerate(data, 1):
            if (births + 1, degree) not in pole_pairs(generation, births):
                row.append(F(0))
            else:
                derivative = [j * B[j] for j in range(1, len(B))]
                row.append(poly_value(Q, root) /
                           (kappa * poly_value(derivative, root)))
        rows.append(tuple(row))
    return tuple(rows)


def weights_for_terminal_residues(births: int, residues) -> tuple[F, ...]:
    """Invert the exact triangular residue coordinates by forward substitution."""
    matrix = terminal_residue_matrix(births)
    target = tuple(F(value) for value in residues)
    if len(target) != births:
        raise ValueError("Require one target residue per terminal pole.")
    weights = []
    for i, row in enumerate(matrix):
        value = target[i] - sum((row[j] * weights[j] for j in range(i)), F(0))
        weights.append(value / row[i])
    return tuple(weights)


def elementary(values) -> list[F]:
    coefficients = [F(1)]
    for value in values:
        coefficients = poly_multiply(coefficients, [1, F(value)])
    return coefficients


def depth_envelope(discount, generation: int, births: int) -> F:
    """Sum e_(k-m)(2,...,k)/(s+3/2)_k, with no tree enumeration."""
    valid_budget(births)
    s = F(discount)
    if s < 0 or not isinstance(generation, int) or not 1 <= generation <= births:
        raise ValueError("Require s>=0 and integer 1<=m<=N.")
    denominator = F(1)
    symmetric = [F(1)]
    result = F(0)
    for k in range(1, births + 1):
        denominator *= s + k + F(1, 2)
        if k >= generation:
            result += symmetric[k - generation] / denominator
        symmetric = poly_multiply(symmetric, [1, k + 1])
    return result


def rational_depth_bound(min_generation: int, births: int) -> F:
    valid_budget(births)
    if not isinstance(min_generation, int) or not 1 <= min_generation <= births:
        raise ValueError("Require integer 1<=M<=N.")
    return F(births * 6**births, min_generation**min_generation)


def prescribed_zero_weights(discount, births: int) -> tuple[F, ...]:
    """Force a zero at a supplied rational q, not at the unknown mu."""
    valid_budget(births)
    s = F(discount)
    if s <= 0 or births < 2:
        raise ValueError("Require q>0 and N>=2.")
    u, v = lower(s, births - 1, births), lower(s, births, births)
    require(u > v, "strict gap between the last two retained generations")
    weight = (12 * (s + 3) - v) / (u - v)
    return (F(0),) * (births - 2) + (weight, 1 - weight)


def run_checks(max_births: int = 6) -> dict:
    valid_budget(max_births)
    counts = Counter()

    def check(condition: bool, category: str) -> None:
        require(condition, category)
        counts[category] += 1

    def rejects(function, *args) -> None:
        try:
            function(*args)
        except ValueError:
            check(True, "invalid_inputs_rejected")
        else:
            check(False, "invalid_inputs_rejected")

    for bad in (0, -1, F(3, 2)):
        rejects(terminal_residue_matrix, bad)
    rejects(weights_for_terminal_residues, 2, [1])
    for args in ((-1, 1, 2), (0, 0, 2), (0, 3, 2), (0, F(3, 2), 2)):
        rejects(depth_envelope, *args)
    rejects(prescribed_zero_weights, 0, 2)
    rejects(prescribed_zero_weights, F(1, 2), 1)
    rejects(rational_depth_bound, 0, 2)
    rejects(rational_depth_bound, 3, 2)

    examples = []
    discounts = (F(0), F(1, 2), F(113, 200), F(2, 3), F(2))
    for N in range(1, max_births + 1):
        matrix = terminal_residue_matrix(N)
        for i, row in enumerate(matrix):
            check(row[i] * (-1)**(N - 1) > 0, "terminal_diagonal_residue_sign")
            for j in range(i + 1, N):
                check(row[j] == 0, "terminal_matrix_triangular")
        for column in range(N):
            target = tuple(F(i == column) for i in range(N))
            weights = weights_for_terminal_residues(N, target)
            for i, row in enumerate(matrix):
                check(sum((a * b for a, b in zip(row, weights)), F(0)) == target[i],
                      "terminal_residue_inverse")
            for i in range(column):
                check(weights[i] == 0, "filter_forces_early_weights_zero")
        for r in range(2, N + 2):
            M = N - r + 2
            for m in range(M, N + 1):
                check(all(d <= r for _, d in pole_pairs(m, N)),
                      "remaining_generations_have_only_allowed_degrees")

        for s in discounts:
            # Independent coefficient extraction from products of (n+z).
            product = [F(1)]
            denominator = F(1)
            envelope_vector = [F(0)] * (N + 1)
            for k in range(1, N + 1):
                denominator *= s + k + F(1, 2)
                for m in range(1, k + 1):
                    envelope_vector[m] += product[m - 1] / denominator
                product = poly_multiply(product, [k + 1, 1])
            for m in range(1, N + 1):
                envelope = depth_envelope(s, m, N)
                check(envelope == envelope_vector[m], "independent_envelope_coefficient_formula")
                check(lower(s, m, N) <= envelope, "actual_full_tree_reward_below_envelope")
                check(envelope < rational_depth_bound(m, N), "rational_factorial_scale_bound")
            if N >= 2 and s > 0:
                weights = prescribed_zero_weights(s, N)
                values = [lower(s, m, N) for m in range(1, N + 1)]
                threshold = 12 * (s + 3)
                norm = sum(map(abs, weights), F(0))
                check(sum(weights, F(0)) == 1, "forced_zero_weights_normalized")
                check(sum((c * v for c, v in zip(weights, values)), F(0)) == threshold,
                      "prescribed_rational_zero_exact")
                check(norm * rational_depth_bound(N - 1, N) >= threshold,
                      "forced_zero_respects_weight_lower_bound")
                diagonal = F(1)
                for n in range(2, N + 1):
                    diagonal *= 2 * s + 2 * n - 1
                upper = threshold * diagonal / (1 - 1 / (2 * s + 2 * N + 1))
                check(0 < weights[-2] <= upper and norm <= 1 + 2 * upper,
                      "forced_zero_weight_upper_bound")
                if s == F(113, 200):
                    examples.append({"N": N, "q": str(s),
                                     "weights": [str(c) for c in weights],
                                     "l1_norm": str(norm),
                                     "residual_at_q": "0"})

    # Check the conditional observable inequality on every enumerated state.
    states = {INERT_INITIAL}
    for _ in range(max_births):
        following = set()
        for old in states:
            n = old.k + sum(old.leaves)
            depths = core_depths(old)
            Z = [F(0)] * (max(depths) + 1)
            for depth in depths:
                Z[depth] += 1
            image = [F(0)]
            for new, _, rate in proper_channels(old):
                following.add(new)
                for depth in core_depths(new):
                    if len(image) <= depth:
                        image += [F(0)] * (depth + 1 - len(image))
                    image[depth] += rate
            dominant = poly_multiply([n, 1], Z)
            for i in range(max(len(image), len(dominant))):
                left = image[i] if i < len(image) else 0
                right = dominant[i] if i < len(dominant) else 0
                check(left <= right, "conditional_depth_polynomial_domination")
        states = following

    # Two independent symbolic rational identities, checked by multiplication.
    # L_1,2 = 3(s+4)/[(2s+3)(3s+8)], L_2,2 = 1/[(2s+3)(2s+5)].
    common = poly_multiply(poly_multiply([3, 2], [8, 3]), [5, 2])
    A1 = poly_multiply([12, 3], [5, 2])
    A2 = [8, 3]
    left = poly_add([7 * a for a in A1], [-30 * a for a in A2])
    check(left == poly_multiply([60, 21], [3, 2]), "constant_weight_cancellation_identity")
    left = poly_add(poly_multiply([16, 6], A1), poly_multiply([-15, -6], A2))
    right = poly_multiply([21, 6], poly_multiply([8, 3], [5, 2]))
    check(left == right, "polynomial_weight_bypass_identity")
    check(poly_add([16, 6], [-15, -6]) == [1], "polynomial_weights_sum_to_one")
    check(poly_value(common, F(-3, 2)) == 0, "cancelled_initial_pole_location")

    # Finite checks of the elementary and factorial inequalities used in the proof.
    for k in range(1, 41):
        symmetric = elementary(range(2, k + 1))
        for m in range(1, k + 1):
            check(symmetric[k - m] <= comb(k - 1, m - 1) * k**(k - m),
                  "elementary_symmetric_majorant")
        check(3**k * factorial(k) >= k**k, "rational_factorial_majorant")

    return {
        "status": "PASS", "total_checks": sum(counts.values()),
        "checks": dict(sorted(counts.items())), "max_births": max_births,
        "arithmetic": "Exact integers and fractions.Fraction",
        "prescribed_zero_examples": examples,
        "scope": "Finite checks of terminal residue inversion, constant-weight pole "
                 "filters, conditional depth envelopes, sharp weight-cost examples, "
                 "and a polynomial-weight bypass. The all-budget proofs are written "
                 "in the manuscript. Prescribed rational zeros are not nonvanishing "
                 "witnesses; no irrationality proof or new mu bracket is claimed.",
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="run the finite audit (default)")
    parser.add_argument("--max-births", type=int, default=6)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.max_births < 1:
        parser.error("--max-births must be positive")
    serialized = json.dumps(run_checks(args.max_births), indent=2) + "\n"
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(serialized)
    print(serialized, end="")


if __name__ == "__main__":
    main()
