#!/usr/bin/env python3
"""Exact finite checks of the one-selected-prime Padé countermodel."""

from fractions import Fraction as F
from math import gcd, lcm
from pathlib import Path
import argparse
import json


def multiply(a, b):
    result = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            result[i + j] += x * y
    return result


def subtract(a, b):
    result = [F(0)] * max(len(a), len(b))
    for i, x in enumerate(a):
        result[i] += x
    for i, x in enumerate(b):
        result[i] -= x
    while len(result) > 1 and not result[-1]:
        result.pop()
    return result


def valuation(x, p):
    x = F(x)
    if not x:
        return float("inf")
    a, b = abs(x.numerator), x.denominator
    result = 0
    while a % p == 0:
        a //= p
        result += 1
    while b % p == 0:
        b //= p
        result -= 1
    return result


def mod(x, p):
    x = F(x)
    assert x.denominator % p
    return x.numerator * pow(x.denominator, -1, p) % p


def determinant(matrix):
    matrix = [list(map(F, row)) for row in matrix]
    result = F(1)
    for j in range(len(matrix)):
        pivot = next((i for i in range(j, len(matrix)) if matrix[i][j]), None)
        if pivot is None:
            return F(0)
        if pivot != j:
            matrix[j], matrix[pivot] = matrix[pivot], matrix[j]
            result = -result
        value = matrix[j][j]
        result *= value
        for i in range(j + 1, len(matrix)):
            multiplier = matrix[i][j] / value
            for k in range(j + 1, len(matrix)):
                matrix[i][k] -= multiplier * matrix[j][k]
    return result


def example(p, degree):
    assert p > 20 and degree < p and degree - (p - 1) // 2 > 2
    q0 = [F(1)]
    for j in range(1, degree - 1):
        q0 = multiply(q0, [F(j), F(1)])
    p0 = [j * q0[j] for j in range(1, len(q0))]
    double = [F(1, p * p), F(2, p), F(1)]
    star_num = [F(p ** (p - 3) * (p - 1), 2), F(p ** (p - 2) * (p - 2), 2)]
    denominator = multiply(double, q0)
    numerator = subtract(multiply(double, p0), [-x for x in multiply(star_num, q0)])
    residual = subtract(denominator, numerator)
    assert len(residual) == degree + 1 and residual[-1] == 1
    assert min(valuation(x, p) for x in residual) == -2
    expected = subtract(q0, p0) + [F(0), F(0)]
    assert [mod(p * p * x, p) for x in residual] == [mod(x, p) for x in expected]
    common = lcm(*(x.denominator for x in residual))
    integers = [int(common * x) for x in residual]
    content = gcd(*integers)
    primitive = [x // content for x in integers]
    assert valuation(primitive[-1], p) == 2

    coefficients = []
    for n in range(2 * p - 2):
        star = F((-1) ** n * (p - 2 - n), 2) * F(p) ** (p - 2 - n)
        value = sum((-j) ** n for j in range(1, degree - 1)) + star
        coefficients.append(value)
        if n < p - 1:
            assert valuation(value, p) >= 0
        else:
            k = n - p + 2
            assert valuation(value, p) == -k
            assert mod(p ** k * value, p) == mod(F((-1) ** k * k, 2), p)

    for i in range(degree):
        assert sum((denominator[j] * coefficients[i + j]
                    for j in range(degree + 1)), F(0)) == 0
    hankel = determinant([[coefficients[i + j] for j in range(degree)]
                          for i in range(degree)])
    assert hankel != 0
    return {
        "selected_prime": p,
        "Pade_degree": degree,
        "larger_unforced_exponent": degree - (p - 1) // 2,
        "primitive_leading_coefficient_p_valuation": 2,
        "primitive_height_decimal_digits": len(str(max(map(abs, primitive)))),
        "hankel_nonsingular": True,
        "all_first_band_coefficients_checked": p - 1,
    }


def main():
    if not __debug__:
        raise SystemExit("Run without -O or PYTHONOPTIMIZE.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    report = {
        "status": "PASS",
        "scope": "One selected prime in each independent rational countermodel. These do not represent the actual trigger or a simultaneous all-prime construction.",
        "examples": [example(23, 15), example(29, 19), example(31, 20)],
    }
    serialized = json.dumps(report, indent=2) + "\n"
    if args.output:
        args.output.write_text(serialized)
    print(serialized, end="")


if __name__ == "__main__":
    main()
