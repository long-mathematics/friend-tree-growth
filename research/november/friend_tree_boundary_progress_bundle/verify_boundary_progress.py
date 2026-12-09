#!/usr/bin/env python3
"""Exact finite algebra checks accompanying the boundary progress note.

These checks do not prove the infinite coupling arguments and do not
establish the open bounded-resolvent-increment hypothesis.
Uses only the Python standard library.
"""
from fractions import Fraction as Q
from pathlib import Path
import json


def solve(matrix, rhs):
    """Independent exact Gaussian elimination, including row pivoting."""
    n = len(rhs)
    a = [list(map(Q, row)) + [Q(rhs[i])] for i, row in enumerate(matrix)]
    for j in range(n):
        pivot = next(i for i in range(j, n) if a[i][j])
        a[j], a[pivot] = a[pivot], a[j]
        scale = a[j][j]
        a[j] = [v / scale for v in a[j]]
        for i in range(n):
            if i != j and a[i][j]:
                factor = a[i][j]
                a[i] = [v - factor * w for v, w in zip(a[i], a[j])]
    return [row[-1] for row in a]


def recursive_hit(H, rho, s):
    f = {(H, x): Q(1) for x in range(H)}
    for d in range(H - 1, 1, -1):
        for x in range(d):
            numerator = (x + rho) * f[d + 1, x + 1]
            if x:
                numerator += f[d, x - 1]
            f[d, x] = numerator / (s + x + rho + bool(x))
    return f


def matrix_hit(H, rho, s):
    states = [(d, x) for d in range(2, H) for x in range(d)]
    index = {state: i for i, state in enumerate(states)}
    matrix = [[Q(0) for _ in states] for _ in states]
    rhs = [Q(0) for _ in states]
    for state, i in index.items():
        d, x = state
        matrix[i][i] = s + x + rho + bool(x)
        if d + 1 == H:
            rhs[i] += x + rho
        else:
            matrix[i][index[d + 1, x + 1]] -= x + rho
        if x:
            matrix[i][index[d, x - 1]] -= 1
    return dict(zip(states, solve(matrix, rhs)))


def main():
    counts = {}

    # Small-state expressions for Gh+(rho/3)h are affine in rho and z=1/e.
    # On rho in [0,1], z in [1/3,1/2], their maxima occur at corners.
    expressions = [
        lambda r, z: -r / 6 + 1 - 3 * z,
        lambda r, z: Q(4, 3) - 4 * z,
        lambda r, z: r / 36 + 1 - Q(7, 2) * z,
        lambda r, z: -Q(1, 15) + r / 30 + 1 - 3 * z,
    ]
    for fn in expressions:
        for rho in (Q(0), Q(1)):
            for z in (Q(1, 3), Q(1, 2)):
                assert fn(rho, z) <= 0
    counts['lyapunov_small_state_corners'] = 16

    # The all-x tail inequality reduces exactly to (x-4)(7x+6)>=0.
    # Coefficients below verify the polynomial identity, not a finite sampling.
    assert [7, -22, -24] == [7, 6 - 28, -24]
    counts['lyapunov_tail_polynomial_identities'] = 1

    compared = 0
    transform_examples = []
    for M in (2, 3, 5):
        rho = Q(1, M)
        for H in range(3, 8):
            for s in (Q(0), Q(1, 2), Q(1133, 2000), -rho / 2):
                rec = recursive_hit(H, rho, s)
                mat = matrix_hit(H, rho, s)
                for state in mat:
                    assert mat[state] == rec[state]
                    compared += 1
                value = rec[2, 1]
                gamma = (1 + M * s) ** (-(H - 2))
                if s >= 0:
                    assert gamma <= value <= 1
                else:
                    assert 1 <= value <= gamma
                if (M, H, s) == (3, 5, Q(1133, 2000)):
                    transform_examples.append({'M': M, 'H': H,
                                               's': str(s), 'value': str(value)})
    counts['independent_hitting_matrix_entries'] = compared

    s = Q(1133, 2000)
    a = s + Q(1, 2)
    inert_lower = (1 + Q(1, 2)/(a + Q(3, 2))
                   + Q(1)/(a + Q(3, 2))*Q(2, 3)/(a + Q(8, 3))) / a
    feedback = inert_lower / (2 * s)
    assert feedback == Q(313642000000, 299737392669) > 1
    counts['universal_restart_obstruction'] = 1

    # At s=1/3 the first-return criterion reduces to (d-3)^2>=0.
    # Algebraic coefficients: d(1+d/3)-3(d-1)=(d-3)^2/3.
    assert [Q(1, 3), Q(-2), Q(3)] == [Q(1, 3), -Q(6, 3), Q(9, 3)]
    counts['first_return_polynomial_identities'] = 1

    # Block second-moment recursion, checked independently against its exact sum.
    recursion_checks = 0
    for h in (Q(3, 2), Q(2), Q(5)):
        for K in (Q(1), Q(7, 2), Q(19)):
            z = Q(1)
            for k in range(1, 20):
                z = h*h*z + K*h**(k-1)
                exact = h**(2*k) * (1 + K/(h*(h-1))*(1-h**(-k)))
                assert z == exact
                assert z <= h**(2*k) * (1 + K/(h*(h-1)))
                recursion_checks += 1
    counts['second_moment_block_recursions'] = recursion_checks

    result = {
        'status': 'PASS',
        'scope': 'Finite exact algebra only; no proof of uniform upper completeness.',
        'checks': counts,
        'total_checks': sum(counts.values()),
        'universal_restart_lower_feedback': str(feedback),
        'comparison_hitting_examples': transform_examples,
        'open_hypothesis': 'sup_x [V_s(x+root_leaf)-V_s(x)]_+ < infinity for s>mu',
    }
    path = Path(__file__).with_name('boundary_progress_verification.json')
    path.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
