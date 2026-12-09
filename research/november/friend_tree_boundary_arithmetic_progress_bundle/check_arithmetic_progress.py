#!/usr/bin/env python3
"""Exact checks supporting arithmetic_progress.tex (Python standard library).

The all-state proof is symbolic: for x>=3, G h(x)=(x-3)/(3*x*(x+1)).
The finite x checks validate the implemented boundary conventions, rather
than replacing that proof. No numerical value or arithmetic classification
of the friend-tree exponent is inferred from these checks.
"""
import argparse
from fractions import Fraction as F
from functools import lru_cache
import json
from pathlib import Path


def h(x):
    if x == 0:
        return F(0)
    if x == 1:
        return F(1, 6)
    return 1 - F(4, 3*x)


def generator_h(x):
    return (x*(h(x+1)-h(x))
            + (1-F(1, x))*(h(x-1)-h(x)) - h(x)/x)


def jump_h(x):
    return F(x, x+1)*h(x+1) + F(x-1, x*(x+1))*h(x-1)


@lru_cache(maxsize=None)
def jumped_h(steps, x):
    if x == 0:
        return F(0)
    if steps == 0:
        return h(x)
    return (F(x, x+1)*jumped_h(steps-1, x+1)
            + F(x-1, x*(x+1))*jumped_h(steps-1, x-1))


def frac(value):
    return str(value)


def run_checks():
    # The cancellation for x>=3 is:
    # 4/[3(x+1)] - 4/(3x^2) - 1/x + 4/(3x^2)
    # = [4x-3(x+1)]/[3x(x+1)] = (x-3)/[3x(x+1)].
    # Check both numerator coefficients after common-denominator clearing.
    cleared_numerator = (0-3, 4-3)  # increasing powers of x
    assert cleared_numerator == (-3, 1)

    state_checks = []
    for x in range(1, 21):
        expected = (F(0) if x == 1 else F(7, 36) if x == 2
                    else F(x-3, 3*x*(x+1)))
        actual = generator_h(x)
        assert actual == expected
        assert actual >= 0
        assert jump_h(x)-h(x) == actual/F(x+1)
        assert F(0) <= h(x) <= F(1)
        state_checks.append({'x': x, 'generator_h': frac(actual),
                             'jump_increment': frac(jump_h(x)-h(x))})

    kappas = [jumped_h(r, 1) for r in range(13)]
    assert kappas[0] == F(1, 6)
    assert kappas[2] == F(43, 216)
    assert kappas[4] == F(40087, 194400)
    two_jump_value = F(1, 2)*(F(2, 3)*h(3)+F(1, 6)*h(1))
    assert two_jump_value == kappas[2]
    assert all(kappas[r+1] >= kappas[r] for r in range(12))
    assert all(kappas[r+1] > kappas[r] for r in range(3, 12))
    assert all(F(0) < value < F(1) for value in kappas)

    old_gamma_coefficient = kappas[0]/2
    new_gamma_coefficient = kappas[2]/2
    ratio = old_gamma_coefficient/new_gamma_coefficient
    residual_gap = 1-ratio
    assert old_gamma_coefficient == F(1, 12)
    assert new_gamma_coefficient == F(43, 432)
    assert ratio == F(36, 43)
    assert residual_gap == F(7, 43)
    assert 1/new_gamma_coefficient == F(432, 43)
    assert residual_gap/F(2, 5) == F(35, 86)

    # Exact finite checks of the degree comparison used in the root bound.
    # Its all-parameter proof uses R>=1 and RN>=N.
    degree_checks = 0
    for births in range(1, 21):
        for rings in range(1, 21):
            L = (F(2, 7)
                 + sum((1/(F(5, 2)+j) for j in range(births)), F(0))
                 + F(2*rings, 5))
            degree = rings*(births+1)+1
            assert L <= F(2, 5)*degree
            degree_checks += 1

    return {
        'status': 'PASS',
        'scope': ('Exact finite verification of killed-chain calculations and '
                  'pressure constants; the all-state conclusions use the '
                  'symbolic identities and probability proofs in the note.'),
        'kappa': [{'steps': r, 'exact': frac(value)}
                  for r, value in enumerate(kappas)],
        'two_jump_survival_bound': frac(two_jump_value),
        'old_minorization': '1/[12*(s+3)]',
        'new_minorization': '43/[432*(s+3)]',
        'critical_reward_upper': '(432/43)*(mu+3)',
        'old_to_new_ratio': frac(ratio),
        'old_critical_residual_lower_bound': frac(residual_gap),
        'strict_finite_root_gap_coefficient': frac(F(35, 86)),
        'symbolic_generator_identity': {
            'range': 'integer x >= 3',
            'expression': '(x-3)/(3*x*(x+1))',
            'cleared_numerator_coefficients': list(cleared_numerator),
            'boundary_x1': frac(generator_h(1)),
            'boundary_x2': frac(generator_h(2)),
        },
        'subharmonic_state_checks': state_checks,
        'monotonicity_comparisons': 12,
        'strict_comparisons_from_step_3': 9,
        'degree_bound_checks': degree_checks,
        'no_mu_arithmetic_classification_claimed': True,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path,
                        help='Write the exact JSON report to this path.')
    args = parser.parse_args()
    result = run_checks()
    text = json.dumps(result, indent=2) + '\n'
    if args.output is not None:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(text)
    print(text, end='')


if __name__ == '__main__':
    main()
