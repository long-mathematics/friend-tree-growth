#!/usr/bin/env python3
"""Exact finite checks for actual friend-tree waiting-kernel minors.

Analytic Schatten and limiting claims are proved in the accompanying note;
this script verifies the finite combinatorics and primitive fractions.
All assertions use integers or fractions, never floating-point decisions.
"""

from fractions import Fraction as F
from math import comb, gcd
import argparse
import json
from pathlib import Path


def run_checks():
    candidates = [F(1, 2), F(13, 23), F(17, 30), F(113, 200), F(3, 5)]
    combinatorial_checks = primitive_checks = determinant_checks = 0
    samples = []
    for k in range(2, 13):
        r = (k - 2) // 2
        population = k + 1 + r
        multiplicity = comb(k - 2, r)
        assert multiplicity * (k - 1) >= 2 ** (k - 2)
        combinatorial_checks += 1
        for candidate in candidates:
            p, q = candidate.numerator, candidate.denominator
            divisor = gcd(q, 2)
            denominator = 2 * (p + q * population) // divisor
            numerator = denominator - q // divisor
            assert gcd(numerator, denominator) == 1
            factor = 1 - 1 / (2 * (candidate + population))
            assert factor == F(numerator, denominator)
            primitive_checks += 2
            minor = factor ** multiplicity
            assert minor.numerator == numerator ** multiplicity
            assert minor.denominator == denominator ** multiplicity
            assert minor.denominator * minor == numerator ** multiplicity
            assert minor.denominator * minor >= 1
            determinant_checks += 4
            if k in (2, 6, 10) and candidate == F(13, 23):
                samples.append({
                    'core_count': k,
                    'real_population': population,
                    'number_of_states': multiplicity,
                    'candidate': str(candidate),
                    'scalar_diagonal': str(1 / (2 * (candidate + population))),
                    'reduced_scalar_factor': str(factor),
                    'determinant': str(minor),
                    'reduced_denominator': str(minor.denominator),
                    'cleared_nonzero_integer': str(minor.numerator),
                })

    # A positive-operator root limit does not alone imply an adjacent ratio limit.
    # This logical counterexample is not asserted to be the friend-tree kernel.
    two_type_checks = 0
    u, v, critical = F(1, 2), F(2, 1), F(1)
    generation = [F(1)]
    for m in range(1, 13):
        generation.append(generation[-1] * (u if m % 2 else v) / critical)
        assert generation[-1] == (F(1, 2) if m % 2 else F(1))
        two_type_checks += 1
    assert generation[2] / generation[1] == 2
    assert generation[3] / generation[2] == F(1, 2)
    two_type_checks += 2

    return {
        'status': 'PASS',
        'all_decisions_exact': True,
        'caterpillar_core_counts': [2, 12],
        'rational_candidates': [str(x) for x in candidates],
        'combinatorial_checks': combinatorial_checks,
        'primitive_fraction_checks': primitive_checks,
        'determinant_checks': determinant_checks,
        'two_type_logical_counterexample_checks': two_type_checks,
        'samples': samples,
        'scope': 'Finite primitive-denominator identities and counting checks; infinite Schatten and determinant-limit statements rely on the proof.',
    }


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', type=Path)
    arguments = parser.parse_args()
    result = json.dumps(run_checks(), indent=2) + '\n'
    if arguments.output:
        arguments.output.write_text(result)
    print(result)
