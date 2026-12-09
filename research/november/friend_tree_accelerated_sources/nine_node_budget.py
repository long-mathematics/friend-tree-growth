#!/usr/bin/env python3
"""Exact accuracy budget for a nine-node approximation to the ORIGINAL mu.

This verifies an implication, not nine computed full-model samples.
If each signed-resolvent sample has globally certified primal and dual
defects at most 1e-13, the corrected interpolating polynomial localizes mu
to the error bound printed here. No missing sample values are invented.
"""

from fractions import Fraction as Q
from math import comb
from decimal import Decimal, localcontext, ROUND_CEILING
from pathlib import Path
import json


def add(a, b):
    out = [Q(0)] * max(len(a), len(b))
    for i, x in enumerate(a):
        out[i] += x
    for i, x in enumerate(b):
        out[i] += x
    return out


def scale(a, c):
    return [x * c for x in a]


def mul(a, b):
    out = [Q(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def value(a, x):
    out = Q(0)
    for c in reversed(a):
        out = out * x + c
    return out


def bernstein_on(a, left, right):
    n = len(a) - 1
    power = [Q(0)] * (n + 1)
    for i, x in enumerate(a):
        for j in range(i + 1):
            power[j] += x * comb(i, j) * left**(i-j) * (right-left)**j
    return [sum(power[j] * Q(comb(i, j), comb(n, j)) for j in range(i+1))
            for i in range(n+1)]


def interpolation_constants(nodes, subdivisions=16):
    basis = []
    omega = [Q(1)]
    for x in nodes:
        omega = mul(omega, [-x, Q(1)])
    for j, x in enumerate(nodes):
        p = [Q(1)]
        for k, y in enumerate(nodes):
            if k != j:
                p = scale(mul(p, [-y, Q(1)]), 1/(x-y))
        assert all(value(p, y) == int(j == k) for k, y in enumerate(nodes))
        basis.append(p)
    assert add(sum_polynomials(basis), [Q(-1)]) == [Q(0)] * len(basis[0])
    lebesgue, product = Q(0), Q(0)
    for left, right in zip(nodes, nodes[1:]):
        midpoint = (left + right) / 2
        signed_sum = [Q(0)]
        for p in basis:
            sign = 1 if value(p, midpoint) > 0 else -1
            signed_sum = add(signed_sum, scale(p, sign))
        sign = 1 if value(omega, midpoint) > 0 else -1
        for j in range(subdivisions):
            l = left + (right-left) * Q(j, subdivisions)
            r = left + (right-left) * Q(j+1, subdivisions)
            lebesgue = max(lebesgue, *bernstein_on(signed_sum, l, r))
            product = max(product, *bernstein_on(scale(omega, sign), l, r))
    return basis, omega, lebesgue, product


def sum_polynomials(items):
    out = [Q(0)]
    for item in items:
        out = add(out, item)
    return out


def dec(x, digits=50):
    with localcontext() as ctx:
        ctx.prec = digits
        ctx.rounding = ROUND_CEILING
        return str(Decimal(x.numerator) / Decimal(x.denominator))


def main():
    if not __debug__:
        raise SystemExit('Run without Python optimization flags.')
    a, b = Q(56571365, 10**8), Q(56573690, 10**8)
    center, half_width = (a+b)/2, (b-a)/2
    nodes = [Q(j, 4) for j in range(-4, 5)]
    _, omega, lebesgue, product = interpolation_constants(nodes)
    rho = Q(8600511260, 10**10)
    resolvent = 1/a + 2/(a*a*(1-rho))
    assert resolvent < 47
    coarse_inverse = Q(471522)
    local_inverse = Q(846)
    derivative_at_root = Q(1, 845)
    second_derivative = Q(2*47**3)
    bootstrap_threshold = Q(1, 10**18)
    assert (derivative_at_root-second_derivative*coarse_inverse*bootstrap_threshold
            > 1/local_inverse)
    interpolation_error = product * half_width**9 * resolvent**10
    defect = Q(1, 10**13)
    node_error = resolvent * defect**2
    scalar_error = lebesgue*node_error + interpolation_error
    polynomial_solve_residual = Q(1, 10**26)
    total_scalar_error = scalar_error + polynomial_solve_residual
    assert total_scalar_error < bootstrap_threshold
    root_error = local_inverse * total_scalar_error
    assert 2*root_error < Q(1, 10**20)
    lower = Q(214826690138359329, 379744571862500000)
    upper = Q(895954594322810301, 1583694840350000000)
    endpoint_margin = min(lower-a, b-upper) / coarse_inverse
    assert endpoint_margin > scalar_error
    report = {
        'status': 'PASS',
        'scope': 'Sufficient certificate for the original exponent; the required nine full-domain approximations have not been constructed.',
        'window': [str(a), str(b)],
        'rational_nodes': [str(center+half_width*x) for x in nodes],
        'polynomial_degree': 8,
        'lebesgue_upper_exact': str(lebesgue),
        'lebesgue_upper_decimal': dec(lebesgue),
        'unit_interval_product_upper_exact': str(product),
        'unit_interval_product_upper_decimal': dec(product),
        'inherited_signed_kernel_norm': str(rho),
        'resolvent_norm_upper_exact': str(resolvent),
        'resolvent_norm_upper_decimal': dec(resolvent),
        'second_derivative_bound': str(second_derivative),
        'coarse_inverse_factor': str(coarse_inverse),
        'local_inverse_factor': str(local_inverse),
        'bootstrap_scalar_threshold': str(bootstrap_threshold),
        'required_primal_defect': str(defect),
        'required_dual_defect': str(defect),
        'single_corrected_sample_error_upper': dec(node_error),
        'operator_interpolation_error_upper': dec(interpolation_error),
        'uniform_scalar_error_upper': dec(scalar_error),
        'permitted_polynomial_root_residual': str(polynomial_solve_residual),
        'resulting_mu_absolute_error_upper': dec(root_error),
        'resulting_mu_interval_width_upper': dec(2*root_error),
        'certified_opposite_endpoint_sign_margin': dec(endpoint_margin),
        'checks': 'Exact Lagrange interpolation identities; piecewise Bernstein bounds; derivative bootstrap; original-model root-error and endpoint-sign budgets.'
    }
    target = Path(__file__).with_suffix('.json')
    target.write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
