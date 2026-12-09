#!/usr/bin/env python3
"""Construct one-burst joint harmonic Mellin moments exactly.

Requires SymPy. The optional --check numerical audit also requires mpmath.
Example:
    python3 mellin_polygamma.py --sites '1,1;1,1'
    python3 mellin_polygamma.py --check

For sites (ell_i,c_i), computes rational R_0(a) and polynomial R_j(a) in
    integral_0^1 q^(a-1) product_i E[1/(Y_ell_i(-log q)+c_i)] dq
      = R_0(a) + sum_{j=1}^r R_j(a) polygamma(j,a+1).
This does not classify arbitrary multi-ring compositions or the exponent.
"""
from __future__ import annotations

import argparse
import json
from functools import lru_cache

import sympy as sp

a, q, log_variable = sp.symbols('a q L')


def _numerator(ell: int, core_degree: int):
    """Numerator over (1-q)^(ell+c), with L standing for -log(q)."""
    if ell < 1 or core_degree < 0:
        raise ValueError('Require ell>=1 and c>=0 at every site.')
    total = sp.S.Zero
    for v in range(ell + core_degree):
        power = v - ell + 1
        integral = (log_variable if power == 0 else
                    (1 - q**power) * sp.Rational(1, power))
        total += (-1)**v * sp.binomial(ell + core_degree - 1, v) * integral
    return sp.expand(q**ell * total)


def _shift(order: int, offset: int):
    """polygamma(order,a+offset) - polygamma(order,a+1)."""
    factor = (-1)**order * sp.factorial(order)
    if offset >= 1:
        return factor * sum((a + h)**(-order - 1) for h in range(1, offset))
    return -factor * sum((a + h)**(-order - 1) for h in range(offset, 1))


@lru_cache(maxsize=64)
def decompose(sites: tuple[tuple[int, int], ...]):
    """Return (rational_part, polygamma_coefficients), all exact SymPy data."""
    if not sites:
        raise ValueError('Supply at least one site.')
    total_leaf = sum(ell for ell, _ in sites)
    total_core = sum(c for _, c in sites)
    n = total_leaf + total_core - 1
    numerator = sp.prod(_numerator(ell, c) for ell, c in sites)
    polynomial = sp.Poly(sp.expand(numerator), q, log_variable)
    coefficients = [sp.S.Zero] * (len(sites) + 1)
    rational = sp.S.Zero
    residue = sp.S.Zero
    for (power, log_order), weight in polynomial.terms():
        beta_residue = ((-1)**n * sp.prod(a + power - h for h in range(1, n + 1))
                        / sp.factorial(n))
        residue += weight * (-1)**log_order * sp.diff(beta_residue, a, log_order)
        for order in range(log_order + 1):
            factor = (-weight * (-1)**log_order * sp.binomial(log_order, order)
                      * sp.diff(beta_residue, a, log_order - order))
            coefficients[order] += factor
            rational += factor * _shift(order, power - n)
    assert sp.expand(residue) == 0, 'Uncanceled beta-regularization residue.'
    coefficients = tuple(sp.factor(c) for c in coefficients)
    assert coefficients[0] == 0, 'Uncanceled digamma term.'
    rational = sp.factor(sp.cancel(rational))
    top = ((-1)**total_core
           * sp.prod(sp.binomial(ell + c - 1, ell - 1) for ell, c in sites)
           * sp.prod(a + total_leaf - 1 - h for h in range(n)) / sp.factorial(n))
    assert sp.expand(coefficients[-1] - top) == 0
    return rational, coefficients[1:]


def expression(sites: tuple[tuple[int, int], ...]):
    rational, coefficients = decompose(sites)
    return rational + sum(c * sp.polygamma(j, a + 1)
                          for j, c in enumerate(coefficients, start=1))


def run_checks():
    import mpmath as mp
    exact_examples = [
        (((1, 0),), sp.S.Zero, (sp.S.One,)),
        (((1, 1),), sp.S.One, (-a,)),
        (((2, 0),), -sp.S.One, (a + 1,)),
        (((1, 2),), sp.Rational(3, 4) - a/2, (a*(a-1)/2,)),
        (((1, 1), (1, 1)), (a+5)/6,
         (-(3*a+1)/3, a*(a*a-1)/6)),
    ]
    for sites, expected_constant, expected_coefficients in exact_examples:
        constant, coefficients = decompose(sites)
        assert sp.cancel(constant - expected_constant) == 0
        assert all(sp.expand(x-y) == 0 for x, y in zip(coefficients, expected_coefficients))
        assert len(coefficients) == len(expected_coefficients)
    extra_sites = [((2, 1), (1, 0)), ((1, 1),)*3, ((2, 0), (1, 2), (1, 0))]
    for sites in extra_sites:
        decompose(sites)
    numerical = []
    with mp.workdps(65):
        cases = [(((1, 1), (1, 1)), mp.mpf(1)/2),
                 (((1, 1), (1, 1)), mp.mpf(2)),
                 (((1, 1), (1, 1)), mp.mpf(13)/3),
                 (((2, 1), (1, 0)), mp.mpf(7)/3)]
        for sites, parameter in cases:
            def single(ell, c, value):
                if value == 0:
                    return mp.mpf(0)
                if value == 1:
                    return mp.mpf(1)/(ell+c)
                return (value**ell/(ell+c)
                        * mp.hyp2f1(ell, ell+c, ell+c+1, 1-value))
            def integrand(value):
                if value == 0:
                    return mp.mpf(0)
                return value**(parameter-1)*mp.fprod(single(ell,c,value) for ell,c in sites)
            direct = mp.quad(integrand, [0, mp.mpf(1)/4, mp.mpf(3)/4, 1])
            constant, coefficients = decompose(sites)
            evaluated = sp.lambdify(a, constant, 'mpmath')(parameter)
            for order, coefficient in enumerate(coefficients, start=1):
                evaluated += sp.lambdify(a, coefficient, 'mpmath')(parameter)*mp.polygamma(order, parameter+1)
            error = abs(direct-evaluated)
            assert error < mp.mpf('1e-50'), (sites, parameter, error)
            numerical.append({'sites':sites,'a':str(parameter),'absolute_error':mp.nstr(error,5)})
    return {'status':'PASS','exact_reference_identities':len(exact_examples),
            'additional_symbolic_decompositions':len(extra_sites),
            'independent_hypergeometric_quadrature':numerical,
            'scope':'One-burst identities; no arithmetic classification of the exponent.'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sites', default='1,1;1,1')
    parser.add_argument('--check', action='store_true')
    args = parser.parse_args()
    if args.check:
        print(json.dumps(run_checks(),indent=2))
        return
    sites = tuple(tuple(map(int, item.split(','))) for item in args.sites.split(';'))
    if any(len(site) != 2 for site in sites):
        parser.error('Sites must have the form ell,c;ell,c;...')
    constant, coefficients = decompose(sites)
    print(json.dumps({'sites':sites,'rational_part':str(constant),
                      'polygamma_coefficients':{str(j):str(c) for j,c in enumerate(coefficients,1)}},indent=2))


if __name__ == '__main__':
    main()
