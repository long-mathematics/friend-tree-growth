#!/usr/bin/env python3
"""Exact finite checks for the friend-tree arithmetic research note.

Standard library only. Run beside prime_checkdata.json:
    python3 friend_tree_arithmetic_checks.py --output arithmetic_checks.json

The full marked-fringe generator is reconstructed independently below.
It checks derivatives through order eight and rising-factorial coefficients
by two methods. Higher derivatives in the data file are published inputs,
not claimed as a fresh full-tree enumeration. The singular-band checks
start at the earliest degree-p star, so they check the local leading-pole
calculation, not an enumeration of every original path of length p.
"""

import argparse
import json
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from pathlib import Path


# A planted type is (reciprocal-mark denominator, leaf count, child tuple).
# Children are sorted recursively. The exterior parent slot is inert.
def newborn(mark_denominator=2):
    return (mark_denominator, 1, ())


def add_leaf(tree):
    return (tree[0], tree[1] + 1, tree[2])


@cache
def population(tree):
    return 1 + tree[1] + sum(population(c) for c in tree[2])


@cache
def degree(tree):
    return 1 + tree[1] + len(tree[2])


def virgin(tree):
    return tree[1:] == (1, ())


@cache
def intrinsic_rates(tree, parent_rate=Q(0)):
    """Original intrinsic growth, including all descendant changes."""
    out = defaultdict(Q)
    gain = tree[1] + parent_rate + sum(Q(1, degree(c)) for c in tree[2])
    if gain:
        out[add_leaf(tree)] += gain
    if tree[1]:
        child = newborn(min(degree(tree), 20))
        target = (tree[0], tree[1] - 1, tuple(sorted(tree[2] + (child,))))
        out[target] += Q(tree[1], degree(tree))
    for j, child in enumerate(tree[2]):
        for target_child, rate in intrinsic_rates(child, Q(1, degree(tree))):
            children = tree[2][:j] + (target_child,) + tree[2][j + 1:]
            out[(tree[0], tree[1], tuple(sorted(children)))] += rate
    return tuple(out.items())


@cache
def generator_rates(tree):
    """Physical residual A: set aside degree-two direct productions."""
    out = defaultdict(Q, intrinsic_rates(tree))
    reciprocal_degree = Q(1, degree(tree))
    assert sum(rate for _, rate in intrinsic_rates(tree)) == population(tree) - reciprocal_degree
    out[tree] -= Q(1, tree[0]) + population(tree) - reciprocal_degree
    for child in tree[2]:
        out[child] += Q(1, child[0]) - reciprocal_degree
        out[add_leaf(child)] += reciprocal_degree
    if degree(tree) > 2:
        out[newborn(min(degree(tree), 20))] += Q(tree[1], degree(tree))
    return tuple((target, rate) for target, rate in out.items() if rate)


@cache
def derivative_at(tree, order):
    if order == 0:
        return Q(int(virgin(tree)), 2)
    return sum(rate * derivative_at(target, order - 1)
               for target, rate in generator_rates(tree))


def direct_factorial_coefficients(max_order):
    row = {newborn(): Q(1)}
    answer = []
    for j in range(max_order + 1):
        answer.append(sum(weight * Q(int(virgin(tree)), 2)
                          for tree, weight in row.items()))
        if j == max_order:
            break
        next_row = defaultdict(Q)
        for tree, weight in row.items():
            next_row[tree] += weight * (Q(5, 2) + j)
            for target, rate in generator_rates(tree):
                next_row[target] += weight * rate
        row = {tree: weight for tree, weight in next_row.items() if weight}
        assert all(weight > 0 for weight in row.values())
        assert max(map(population, row)) <= j + 3
    return answer


def triangular_factorial_coefficients(derivatives):
    polynomial = [Q(1)]
    answer = []
    for n in range(len(derivatives)):
        answer.append(sum(c * d for c, d in zip(polynomial, derivatives)))
        next_polynomial = [Q(0)] * (len(polynomial) + 1)
        for j, coefficient in enumerate(polynomial):
            next_polynomial[j] += (Q(5, 2) + n) * coefficient
            next_polynomial[j + 1] += coefficient
        polynomial = next_polynomial
    return answer


def determinant(matrix):
    matrix = [list(map(Q, row)) for row in matrix]
    result = Q(1)
    for j in range(len(matrix)):
        if not matrix[j][j]:
            pivot = next((k for k in range(j + 1, len(matrix)) if matrix[k][j]), None)
            if pivot is None:
                return Q(0)
            matrix[j], matrix[pivot] = matrix[pivot], matrix[j]
            result = -result
        pivot = matrix[j][j]
        result *= pivot
        for k in range(j + 1, len(matrix)):
            multiplier = matrix[k][j] / pivot
            for ell in range(j + 1, len(matrix)):
                matrix[k][ell] -= multiplier * matrix[j][ell]
    return result


def valuation(number, prime):
    number = Q(number)
    if not number:
        raise ValueError('Valuation of zero is infinite')
    def integer_valuation(n):
        v = 0
        while n % prime == 0:
            n //= prime
            v += 1
        return v
    return integer_valuation(number.numerator) - integer_valuation(number.denominator)


def modulo(number, prime):
    number = Q(number)
    assert number.denominator % prime
    return number.numerator * pow(number.denominator, -1, prime) % prime


def singular_star_check(prime, max_steps=6):
    """Use actual generator entries to compute (p A)^k h modulo p."""
    assert prime > 20 and max_steps < prime
    row = {(2, prime - 1, ()): 1}
    results = []
    for k in range(1, max_steps + 1):
        next_row = defaultdict(int)
        for tree, weight in row.items():
            for target, rate in generator_rates(tree):
                singular_rate = modulo(prime * rate, prime)
                next_row[target] = (next_row[target] + weight * singular_rate) % prime
        row = {tree: weight for tree, weight in next_row.items() if weight}
        actual = sum(weight for tree, weight in row.items() if virgin(tree)) * pow(2, -1, prime) % prime
        expected = modulo(Q((-1) ** k * k, 2), prime)
        assert actual == expected, (prime, k, actual, expected)
        results.append({'k': k, 'residue': actual, 'states': len(row)})
    return {'prime': prime, 'checks': results}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--max-order', type=int, default=8)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    data = json.loads(Path(__file__).with_name('prime_checkdata.json').read_text())
    published_d = list(map(Q, data['d']))
    assert 4 <= args.max_order < len(published_d)
    reconstructed_d = [derivative_at(newborn(), j) for j in range(args.max_order + 1)]
    assert reconstructed_d == published_d[:args.max_order + 1]
    transformed_v = triangular_factorial_coefficients(published_d)
    assert list(map(str, transformed_v)) == data['v']
    direct_v = direct_factorial_coefficients(args.max_order)
    assert direct_v == transformed_v[:args.max_order + 1]
    hankel = determinant([[reconstructed_d[i+j] for j in range(3)] for i in range(3)])
    assert hankel == Q(-61, 207360)
    shifted_hankel = reconstructed_d[1] * reconstructed_d[3] - reconstructed_d[2] ** 2
    assert shifted_hankel == Q(-17, 144)
    a = Q(data['candidate_r']) + Q(5, 2)
    prime_checks = []
    for entry in data['checks']:
        p = entry['p']
        residual = Q(1)
        rising = Q(1)
        for n in range(p):
            rising *= a + n
            residual -= transformed_v[n] / rising
        assert str(residual) == entry['residual']
        assert valuation(residual, p) == -2
        assert modulo(p*p*residual, p) == entry['expected_residue_mod_p']
        prime_checks.append({'prime': p, 'residual': str(residual),
                             'valuation': valuation(residual, p),
                             'scaled_residue': modulo(p*p*residual, p)})
    report = {
        'status': 'all exact assertions passed',
        'full_generator_recomputed_through_derivative': args.max_order,
        'full_generator_derivatives': list(map(str, reconstructed_d)),
        'factorial_coefficients_two_independent_methods': list(map(str, direct_v)),
        'hankel_3_by_3': str(hankel),
        'shifted_hankel_2_by_2': str(shifted_hankel),
        'prime_specializations': prime_checks,
        'singular_star_leading_pole_checks': [singular_star_check(p) for p in (23, 29, 31)],
        'scope': 'Finite checks support but do not replace the proofs in the note. Orders 9 through 12 use published derivative inputs.'
    }
    serialized = json.dumps(report, indent=2) + '\n'
    if args.output:
        args.output.write_text(serialized)
    print(serialized)


if __name__ == '__main__':
    main()
