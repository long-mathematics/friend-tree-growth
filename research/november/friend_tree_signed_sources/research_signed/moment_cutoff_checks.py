#!/usr/bin/env python3
"""Exact checks for original-tree moment cutoffs and signed integer forms.

Standard library only. The original unlabelled free-tree law is rebuilt
from source/neighbor choices through population 11. This checks finite
algebraic identities, not the asymptotic Laplace-principle proofs or the
unimplemented nineteen-label residual generator.
"""

from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import comb, factorial, gcd, lcm, log10
from pathlib import Path
import argparse
import json


@lru_cache(maxsize=None)
def canonical(adjacency):
    def rooted(vertex, parent):
        return tuple(sorted(rooted(neighbor, vertex)
                            for neighbor in adjacency[vertex]
                            if neighbor != parent))
    return min(rooted(v, -1) for v in range(len(adjacency)))


@lru_cache(maxsize=None)
def adjacency(code):
    rows = []

    def add(subtree, parent=None):
        vertex = len(rows)
        rows.append([])
        if parent is not None:
            rows[vertex].append(parent)
            rows[parent].append(vertex)
        for child in subtree:
            add(child, vertex)
    add(code)
    return tuple(tuple(row) for row in rows)


@lru_cache(maxsize=None)
def attach(code, target):
    rows = [list(row) for row in adjacency(code)]
    n = len(rows)
    rows[target].append(n)
    rows.append([target])
    return canonical(tuple(tuple(row) for row in rows))


def original_means(max_population):
    distribution = {canonical(((1,), (0,))): Q(1)}
    means = {}
    tree_counts = {}
    for n in range(2, max_population + 1):
        assert sum(distribution.values(), Q(0)) == 1
        means[n] = sum((probability * sum(len(row) >= 2
                                        for row in adjacency(code))
                        for code, probability in distribution.items()), Q(0))
        tree_counts[n] = len(distribution)
        if n == max_population:
            break
        following = defaultdict(Q)
        for code, probability in distribution.items():
            for neighbors in adjacency(code):
                step = probability / (n * len(neighbors))
                for target in neighbors:
                    following[attach(code, target)] += step
        distribution = dict(following)
    assert [means[n] for n in range(2, 7)] == [
        Q(0), Q(1), Q(4, 3), Q(19, 12), Q(647, 360)]
    return means, tree_counts


def homogeneous(values, order):
    result = [Q(1)] + [Q(0)] * order
    for value in values:
        for m in range(1, order + 1):
            result[m] += value * result[m - 1]
    return result


def beta_weight(s, n):
    result = Q(factorial(n - 1))
    for j in range(2, n + 1):
        result /= s + j
    return result


def moments(means, s, cutoff, order):
    result = [Q(0)] * (order + 1)
    for n in range(3, cutoff + 1):
        h = homogeneous([1 / (s + j) for j in range(2, n + 1)], order)
        weight = means[n] * beta_weight(s, n)
        for m in range(order + 1):
            result[m] += weight * h[m]
    return result


def residues(means, cutoff):
    return {j: (-1) ** (j - 2) * sum(
        ((n - 1) * means[n] * comb(n - 2, j - 2)
         for n in range(max(j, 3), cutoff + 1)), Q(0))
        for j in range(2, cutoff + 1)}


def determinant(matrix):
    matrix = [list(map(Q, row)) for row in matrix]
    result = Q(1)
    for j in range(len(matrix)):
        pivot = next((i for i in range(j, len(matrix)) if matrix[i][j]), None)
        if pivot is None:
            return Q(0)
        if pivot != j:
            matrix[j], matrix[pivot] = matrix[pivot], matrix[j]
            result *= -1
        value = matrix[j][j]
        result *= value
        for i in range(j + 1, len(matrix)):
            multiplier = matrix[i][j] / value
            for k in range(j + 1, len(matrix)):
                matrix[i][k] -= multiplier * matrix[j][k]
    return result


def hankel_expansion(residue, s, m, size, pencil=None):
    total = Q(0)
    for indices in combinations(residue, size):
        value = Q(1)
        for j in indices:
            x = 1 / (s + j)
            value *= residue[j] * x ** (m + 1)
            if pencil is not None:
                value *= x - pencil
        for i, j in combinations(indices, 2):
            value *= (1 / (s + i) - 1 / (s + j)) ** 2
        total += value
    return total


def lcm_upto(n):
    return lcm(*range(1, n + 1))


def path_denominator(n):
    result = factorial(n - 1)
    for j in range(1, n - 1):
        result *= lcm_upto(j)
    return result


def quadratic_form(first, second, m, cutoff):
    # ell(X) = b + a X at discount s=2.
    denominator = path_denominator(cutoff + 1) * lcm_upto(cutoff + 3) ** (m + 4)
    a1, b1 = first[m + 1], first[m] - 2 * first[m + 1]
    a2, b2 = second[m + 1], second[m] - 2 * second[m + 1]
    assert all((denominator * value).denominator == 1 for value in (a1, b1, a2, b2))
    coefficients = [denominator ** 2 * (b1 * b1 + b2 * b2),
                    2 * denominator ** 2 * (a1 * b1 + a2 * b2),
                    denominator ** 2 * (a1 * a1 + a2 * a2)]
    assert all(x.denominator == 1 for x in coefficients)
    integers = [x.numerator for x in coefficients]
    assert integers[2] > 0
    assert integers[1] ** 2 - 4 * integers[0] * integers[2] < 0
    assert max(map(abs, integers)) <= 128 * denominator ** 2
    content = gcd(*integers)
    return denominator, integers, [x // content for x in integers]


def derivative_tail(s, cutoff, order):
    variables = [1 / (s + j) for j in range(2, cutoff + 1)]
    first = homogeneous([*variables, 1 / (s - 1)], order)
    second = homogeneous([*variables, 1 / s, 1 / (s - 1)], order)
    factor = cutoff * beta_weight(s, cutoff)
    return [factor * ((cutoff - 1) * first[m] / (s - 1)
                      + 2 * second[m] / (s * (s - 1)))
            for m in range(order + 1)]


def check():
    means, tree_counts = original_means(11)
    counts = defaultdict(int)
    cache = {}
    for n, mean in means.items():
        assert (path_denominator(n) * mean).denominator == 1
        counts["original_path_denominator"] += 1

    for s in (Q(3, 2), Q(2), Q(5)):
        for cutoff in range(3, 12):
            values = moments(means, s, cutoff, 25)
            cache[s, cutoff] = values
            residue = residues(means, cutoff)
            assert all((-1) ** (j - 2) * value > 0 for j, value in residue.items())
            counts["nonzero_residues"] += len(residue)
            for m in range(24):
                partial_fractions = sum((value / (s + j) ** (m + 1)
                                        for j, value in residue.items()), Q(0))
                assert values[m] == partial_fractions
                counts["moment_partial_fraction_identity"] += 1
                theta = s - values[m] / values[m + 1]
                assert theta > -2
                assert theta.denominator * (theta + 2) >= 1
                counts["primitive_denominator_bound"] += 1
                ratio = (s + 2) / (s + 3)
                lower = 1 - (cutoff - 2) * ratio ** (m + 2)
                if lower > 0:
                    upper = (s + 2) * (cutoff - 2) * ratio ** (m + 1) / lower
                    assert theta + 2 <= upper
                    counts["elementary_wrong_pole_error_bound"] += 1
                if cutoff > 3:
                    previous = cache[s, cutoff - 1]
                    previous_theta = s - previous[m] / previous[m + 1]
                    assert previous_theta < theta
                    counts["strict_cutoff_monotonicity"] += 1

            now = derivative_tail(s, cutoff, 8)
            following = derivative_tail(s, cutoff + 1, 8)
            h = homogeneous([1 / (s + j) for j in range(2, cutoff + 2)], 8)
            for m in range(9):
                assert now[m] > following[m] > 0
                assert now[m] - following[m] == (cutoff - 1) * beta_weight(s, cutoff + 1) * h[m]
                counts["exact_tail_telescoping"] += 1

    for cutoff in range(3, 9):
        s = Q(2)
        values = cache[s, cutoff]
        residue = residues(means, cutoff)
        for size in range(1, min(3, cutoff - 1) + 1):
            for m in range(4):
                matrix = [[values[m + i + j] for j in range(size)] for i in range(size)]
                assert determinant(matrix) == hankel_expansion(residue, s, m, size)
                counts["hankel_vandermonde_identity"] += 1
                for y in (Q(0), Q(1, 5), Q(2, 7)):
                    matrix = [[values[m + i + j + 1] - y * values[m + i + j]
                               for j in range(size)] for i in range(size)]
                    assert determinant(matrix) == hankel_expansion(residue, s, m, size, y)
                    counts["shifted_hankel_pencil_identity"] += 1

    example = None
    for cutoff in range(3, 11):
        for m in range(13):
            denominator, polynomial, primitive = quadratic_form(
                cache[Q(2), cutoff], cache[Q(2), cutoff + 1], m, cutoff)
            counts["integer_positive_quadratic"] += 1
            if cutoff == 5 and m == 4:
                example = {"discount": "2", "moment_order": m, "cutoff": cutoff,
                           "clearing_denominator": str(denominator),
                           "primitive_coefficients_ascending": primitive,
                           "primitive_height_decimal_digits": len(str(max(map(abs, primitive))))}

    # Illustrate the primitive obstruction with actual means at a fixed cutoff.
    # The lower endpoint is the published certified enclosure, not a conjecture.
    mu_lower = Q(35083855339718511, 62017003637500000)
    values = moments(means, Q(2), 11, 130)
    table = []
    for m in (8, 16, 32, 64, 128):
        theta = 2 - values[m] / values[m + 1]
        assert theta < mu_lower
        lower_form = theta.denominator * mu_lower - theta.numerator
        assert lower_form > 0
        table.append({
            "moment_order": m,
            "population_cutoff": 11,
            "theta": float(theta),
            "log10_theta_plus_2": log10((theta + 2).numerator) - log10((theta + 2).denominator),
            "primitive_denominator_decimal_digits": len(str(theta.denominator)),
            "log10_certified_lower_bound_for_Q_mu_minus_P": log10(lower_form.numerator) - log10(lower_form.denominator),
        })

    return {
        "status": "PASS",
        "scope": "Exact finite algebra only. No numerical verification of the asymptotic phase diagram, no finite residual generator implementation, and no irrationality claim.",
        "source_model": "Original free friend tree from one edge; uniform source followed by uniform neighbor.",
        "max_population": 11,
        "unlabelled_tree_counts": tree_counts,
        "total_tree_shapes": sum(tree_counts.values()),
        "a_n_expected_cores": {n: str(value) for n, value in means.items()},
        "checks": dict(counts),
        "total_exact_checks": sum(counts.values()),
        "positive_integer_quadratic_example": example,
        "fixed_cutoff_primitive_obstruction": table,
        "certified_mu_lower_endpoint": str(mu_lower),
    }


def main():
    if not __debug__:
        raise SystemExit("Run without -O or PYTHONOPTIMIZE.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    report = check()
    serialized = json.dumps(report, indent=2) + "\n"
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(serialized)
    print(serialized, end="")


if __name__ == "__main__":
    main()
