#!/usr/bin/env python3
"""Exact finite checks for critical_arithmetic_witness_continuation.tex.

Uses only the Python standard library. The input is the independent exact
enumeration of original friend-tree means. No floating-point decision is made.
"""
from __future__ import annotations

import argparse
import json
from fractions import Fraction as F
from pathlib import Path


def determinant(matrix):
    a = [row[:] for row in matrix]
    answer = F(1)
    for i in range(len(a)):
        pivot = next((j for j in range(i, len(a)) if a[j][i]), None)
        if pivot is None:
            return F(0)
        if pivot != i:
            a[i], a[pivot] = a[pivot], a[i]
            answer = -answer
        v = a[i][i]
        answer *= v
        for j in range(i + 1, len(a)):
            ratio = a[j][i] / v
            for k in range(i + 1, len(a)):
                a[j][k] -= ratio * a[i][k]
    return answer


def solve(matrix, rhs):
    a = [row[:] + [v] for row, v in zip(matrix, rhs)]
    n = len(a)
    for i in range(n):
        if not a[i][i]:
            j = next(j for j in range(i + 1, n) if a[j][i])
            a[i], a[j] = a[j], a[i]
        p = a[i][i]
        for j in range(i + 1, n):
            ratio = a[j][i] / p
            for k in range(i + 1, n + 1):
                a[j][k] -= ratio * a[i][k]
            a[j][i] = F(0)
    x = [F(0)] * n
    for i in reversed(range(n)):
        x[i] = (a[i][-1] - sum(a[i][j] * x[j] for j in range(i + 1, n))) / a[i][i]
    return x


def intensity(adj, leaves):
    return sum((F(leaves[i], len(adj[i]) + leaves[i]) for i in range(len(adj))), F(0))


def intensity_generator(adj, leaves):
    old = intensity(adj, leaves)
    degrees = [len(adj[i]) + leaves[i] for i in range(len(adj))]
    answer = F(0)
    total_rate = F(0)
    for i in range(len(adj)):
        gain_rate = leaves[i] + sum((F(1, degrees[j]) for j in adj[i]), F(0))
        changed = leaves[:]
        changed[i] += 1
        answer += gain_rate * (intensity(adj, changed) - old)
        total_rate += gain_rate
        if leaves[i]:
            promotion_rate = F(leaves[i], degrees[i])
            changed = leaves[:]
            changed[i] -= 1
            changed.append(1)
            new_adj = [list(row) for row in adj] + [[i]]
            new_adj[i].append(len(adj))
            answer += promotion_rate * (intensity(new_adj, changed) - old)
            total_rate += promotion_rate
    assert total_rate == len(adj) + sum(leaves)
    return answer


def run(input_path, output_path, completion_path):
    data = json.loads(input_path.read_text())
    rows = [row for row in data["means"] if 2 <= row["n"] <= 14]
    assert [row["n"] for row in rows] == list(range(2, 15))
    means = [F(row["mean"]) for row in rows]
    c = [v - u for u, v in zip(means, means[1:])]
    assert c[:4] == [F(1), F(1, 3), F(1, 4), F(77, 360)]

    minors = []
    for family in ["G", "B", "G-B"]:
        for r in range(1, 7):
            matrix = [[c[i + j] if family == "G" else
                       c[i + j + 1] if family == "B" else
                       c[i + j] - c[i + j + 1]
                       for j in range(r)] for i in range(r)]
            value = determinant(matrix)
            assert value > 0
            minors.append({"matrix": family, "size": r, "determinant": str(value)})

    # Check the displayed rank-two Padé formula without symbolic software.
    pade = []
    for j in range(4):
        numerator = F(300 if j == 0 else -182 if j == 1 else 0)
        if j >= 1:
            numerator += 282 * pade[j - 1]
        if j >= 2:
            numerator -= 19 * pade[j - 2]
        pade.append(numerator / 300)
    assert pade == c[:4]

    centers = [84395331089501441897715, 1232981352134718926372621,
               3431567346586792138501943, 6159951050057916578244184,
               8578732676335752070290410, 9860233754414318317393693]
    nodes = [F(center, 10**25) + sign * F(1, 10000)
             for center in centers for sign in [-1, 1]]
    assert all(F(0) < x < F(1) for x in nodes)
    assert len(set(nodes)) == 12
    vandermonde = [[x**j for x in nodes] for j in range(12)]
    weights = solve(vandermonde, c)
    assert all(F(1, 25) < w < F(1, 5) for w in weights)
    for j in range(12):
        assert sum(w * x**j for w, x in zip(weights, nodes)) == c[j]

    theta = F(13, 23)
    beta_moments = [F(1)]
    for j in range(1, 12):
        beta_moments.append(beta_moments[-1] * j / (j + 1 - theta))
    corrections = solve(vandermonde, beta_moments)
    epsilon = F(1, 1000)
    adjusted = [w - epsilon * d for w, d in zip(weights, corrections)]
    assert all(F(1, 100) < w < F(1, 5) for w in adjusted)
    for j in range(12):
        assert sum(w * x**j for w, x in zip(adjusted, nodes)) + epsilon * beta_moments[j] == c[j]

    paths = []
    for k in range(2, 13):
        adj = [[j for j in [i - 1, i + 1] if 0 <= j < k] for i in range(k)]
        leaves = [1] + [0] * (k - 2) + [1]
        a = intensity(adj, leaves)
        la = intensity_generator(adj, leaves)
        n = k + 2
        first = a / n
        second = (a + la / n) / (n + 1)
        assert a == 1
        assert la == F(k - 2, 3) + F(1, 2)
        assert second - first == F(2 * k - 7, 6 * (k + 2) * (k + 3))
        paths.append({"cores": k, "first": str(first), "second": str(second),
                      "difference": str(second - first)})
    assert paths[2]["first"] == "1/6"
    assert paths[2]["second"] == "43/252"
    assert paths[2]["difference"] == "1/252"

    completion = {
        "theta": str(theta), "beta_mass": str(epsilon),
        "beta_density": "(10/23)*(1-x)^(-13/23)",
        "nodes": [str(x) for x in nodes],
        "atom_weights": [str(w) for w in adjusted],
        "moments_prefix": [str(x) for x in c],
        "scope": "Comparison sequence with exponent13/23, exactly matching actual means through14; it is not asserted to obey friend-tree dynamics."
    }
    report = {
        "status": "PASS", "all_decisions_exact": True,
        "principal_minor_checks": len(minors), "pade_coefficient_checks": 4,
        "positive_rational_atom_checks": 24, "exact_prefix_moment_checks": 24,
        "path_generator_checks": len(paths), "principal_minors": minors,
        "path_increment_data": paths,
        "scope": "Finite exact certificates only. Infinite positivity and asymptotics of the comparison sequence follow from its explicit measure. No global moment claim is made for the actual friend tree."
    }
    output_path.parent.mkdir(parents=True, exist_ok=True)
    completion_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(json.dumps(report, indent=2) + "\n")
    completion_path.write_text(json.dumps(completion, indent=2) + "\n")
    print(json.dumps({key: report[key] for key in ["status", "all_decisions_exact", "principal_minor_checks", "pade_coefficient_checks", "positive_rational_atom_checks", "exact_prefix_moment_checks", "path_generator_checks"]}, indent=2))


if __name__ == "__main__":
    root = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=Path, default=root / "tmp/exact_free_tree_means_14.json")
    parser.add_argument("--output", type=Path, default=root / "tmp/critical_moment_witness_checks.json")
    parser.add_argument("--completion", type=Path, default=root / "tmp/rational_hausdorff_completion_13_23.json")
    args = parser.parse_args()
    run(args.input, args.output, args.completion)
