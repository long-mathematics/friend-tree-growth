"""Uniform rational phase interpolation, with independent derivative data.

Build five all-degree two-core phase certificates, then interpolate both
u(s)=R(s)f and u'(s)=-R(s)^2 f across the stated rational exponent window.
The exact resolvent identity supplies uniform interpolation remainders.
The accompanying fixed_core_phase.py and fixed_core_all_degrees.py are
required; all remaining dependencies belong to Python's standard library.

Usage:
  python phase_interpolation.py
  python phase_interpolation.py --evaluate 99/175

The second command uses the saved exact rational certificate without
running another phase solve. These quantities are not the full trigger.
"""
from fractions import Fraction as Q
from math import comb
from pathlib import Path
from decimal import ROUND_CEILING
import argparse
import json
import time

from fixed_core_phase import decimal
from fixed_core_all_degrees import certify_all


LEFT = Q(56571365, 10**8)
RIGHT = Q(56573690, 10**8)
MID = (LEFT + RIGHT) / 2
HALF = (RIGHT - LEFT) / 2
NODES = (Q(-1), Q(-1, 2), Q(0), Q(1, 2), Q(1))
MARK = Q(1, 2)
BETA_MIN = Q(1, 2)
KAPPA = LEFT + MARK + BETA_MIN


def multiply(a, b):
    result = [Q(0)] * (len(a) + len(b) - 1)
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            result[i + j] += u * v
    return result


def polynomial_value(coeff, x):
    result = Q(0)
    for value in reversed(coeff):
        result = result * x + value
    return result


def bernstein(coeff, left, right):
    n = len(coeff) - 1
    shifted = [sum(coeff[j] * comb(j, i) * left ** (j - i) * (right - left) ** i
                   for j in range(i, n + 1)) for i in range(n + 1)]
    return [sum(shifted[i] * Q(comb(k, i), comb(n, i))
                for i in range(k + 1)) for k in range(n + 1)]


def lagrange_basis():
    result = []
    for j, node in enumerate(NODES):
        coeff, denominator = [Q(1)], Q(1)
        for i, other in enumerate(NODES):
            if i != j:
                coeff = multiply(coeff, [-other, Q(1)])
                denominator *= node - other
        result.append([value / denominator for value in coeff])
    for i, node in enumerate(NODES):
        assert [polynomial_value(coeff, node) for coeff in result] == [Q(int(i == j)) for j in range(5)]
    return result


def exact_norm_checks(basis):
    omega = [Q(1)]
    for node in NODES:
        omega = multiply(omega, [-node, Q(1)])
    rows = []
    for left, right in zip(NODES, NODES[1:]):
        midpoint = (left + right) / 2
        signs = [1 if polynomial_value(coeff, midpoint) > 0 else -1 for coeff in basis]
        absolute_sum = [sum(signs[j] * basis[j][i] for j in range(5)) for i in range(5)]
        lebesgue = max(bernstein(absolute_sum, left, right))
        derivative_norm = sum(max(abs(v) for v in bernstein(
            [i * coeff[i] for i in range(1, len(coeff))], left, right)) for coeff in basis)
        omega_norm = max(abs(v) for v in bernstein(omega, left, right))
        assert lebesgue <= Q(21, 8)
        assert derivative_norm <= Q(64, 3)
        assert omega_norm <= Q(3, 20)
        rows.append({"left": str(left), "right": str(right),
                     "lebesgue_bernstein_bound": str(lebesgue),
                     "derivative_bernstein_bound": str(derivative_norm),
                     "omega_bernstein_bound": str(omega_norm)})

    # Independent exact scalar checks of both operator identities.
    for t in (Q(-7, 8), Q(1, 7), Q(9, 10)):
        s = MID + HALF * t
        points = [MID + HALF * node for node in NODES]
        r = lambda v: Q(1) / (v + Q(1, 3))
        p = sum(polynomial_value(coeff, t) * r(node) for coeff, node in zip(basis, points))
        g = sum(polynomial_value(coeff, t) * (-r(node)**2) for coeff, node in zip(basis, points))
        w = Q(1)
        product_r = r(s)
        for node in points:
            w *= s - node
            product_r *= r(node)
        assert r(s) - p == -w * product_r
        assert -r(s)**2 - g == w * product_r * (r(s) + sum(r(node) for node in points))
    return rows


def solve_phase_and_derivative(s):
    started = time.perf_counter()
    lam = s + MARK
    low, high, proof = certify_all(lam, ((0, 1),), (2, 2), 24, 22, return_table=True)
    table = proof["table"]
    def rhs(state, high_coordinates):
        return table[state], proof["error"]
    second_low, second_high, second = certify_all(
        lam, ((0, 1),), (2, 2), 24, 22, rhs_factory=rhs)
    return {
        "s": s, "value_center": proof["center"], "value_error": proof["error"],
        "value_low": low, "value_high": high,
        "derivative_center": -second["center"], "derivative_error": second["error"],
        "derivative_low": -second_high, "derivative_high": -second_low,
        "seconds": time.perf_counter() - started,
    }


def record_node(node):
    return {"s": str(node["s"]),
            "value_center_exact": str(node["value_center"]),
            "value_error_exact": str(node["value_error"]),
            "value_lower": decimal(node["value_low"]),
            "value_upper": decimal(node["value_high"], rounding=ROUND_CEILING),
            "derivative_center_exact": str(node["derivative_center"]),
            "derivative_error_exact": str(node["derivative_error"]),
            "derivative_lower": decimal(node["derivative_low"]),
            "derivative_upper": decimal(node["derivative_high"], rounding=ROUND_CEILING),
            "seconds": node["seconds"]}


def evaluate(s, receipt):
    s = Q(s)
    assert Q(receipt["window_left_exact"]) <= s <= Q(receipt["window_right_exact"])
    t = (s - Q(receipt["midpoint_exact"])) / Q(receipt["half_width_exact"])
    value = polynomial_value([Q(v) for v in receipt["value_polynomial_exact"]], t)
    derivative = polynomial_value([Q(v) for v in receipt["derivative_polynomial_exact"]], t)
    value_error = Q(receipt["uniform_value_error_exact"])
    derivative_error = Q(receipt["uniform_derivative_error_exact"])
    return value - value_error, value + value_error, derivative - derivative_error, derivative + derivative_error


def build():
    started = time.perf_counter()
    basis = lagrange_basis()
    norms = exact_norm_checks(basis)
    nodes = []
    for t in NODES:
        node = solve_phase_and_derivative(MID + HALF * t)
        nodes.append(node)
        print(json.dumps({"node_s": str(node["s"]),
                          "value": decimal(node["value_center"], 35),
                          "derivative": decimal(node["derivative_center"], 35),
                          "seconds": node["seconds"]}), flush=True)
    p = [sum(nodes[j]["value_center"] * basis[j][i] for j in range(5)) for i in range(5)]
    g = [sum(nodes[j]["derivative_center"] * basis[j][i] for j in range(5)) for i in range(5)]
    operator_error = Q(3, 20) * HALF**5 / KAPPA**6
    derivative_operator_error = 6 * Q(3, 20) * HALF**5 / KAPPA**7
    value_error = Q(21, 8) * max(node["value_error"] for node in nodes) + operator_error
    derivative_error = Q(21, 8) * max(node["derivative_error"] for node in nodes) + derivative_operator_error
    derivative_coefficients = bernstein(g, Q(-1), Q(1))
    derivative_global_low = min(derivative_coefficients) - derivative_error
    derivative_global_high = max(derivative_coefficients) + derivative_error
    assert derivative_global_high < 0
    assert 2 * value_error < Q(1, 10**20)
    assert 2 * derivative_error < Q(1, 10**20)
    receipt = {
        "scope": "All-degree two-core phase, killed at next promotion; root-promotion payoff. Not the full trigger or mu.",
        "window_left_exact": str(LEFT), "window_right_exact": str(RIGHT),
        "midpoint_exact": str(MID), "half_width_exact": str(HALF),
        "root_mark_exact": str(MARK), "promotion_hazard_lower_exact": str(BETA_MIN),
        "kappa_exact": str(KAPPA),
        "normalized_nodes_exact": [str(node) for node in NODES],
        "norm_certificate": norms,
        "value_polynomial_exact": [str(value) for value in p],
        "derivative_polynomial_exact": [str(value) for value in g],
        "exact_operator_interpolation_error": str(operator_error),
        "exact_derivative_operator_interpolation_error": str(derivative_operator_error),
        "operator_interpolation_error_upper": decimal(operator_error, rounding=ROUND_CEILING),
        "derivative_operator_interpolation_error_upper": decimal(derivative_operator_error, rounding=ROUND_CEILING),
        "uniform_value_error_exact": str(value_error),
        "uniform_derivative_error_exact": str(derivative_error),
        "uniform_value_interval_width_upper": decimal(2 * value_error, rounding=ROUND_CEILING),
        "uniform_derivative_interval_width_upper": decimal(2 * derivative_error, rounding=ROUND_CEILING),
        "derivative_global_lower": decimal(derivative_global_low),
        "derivative_global_upper": decimal(derivative_global_high, rounding=ROUND_CEILING),
        "nodes": [record_node(node) for node in nodes],
    }
    trial = Q(99, 175)
    assert trial not in [node["s"] for node in nodes]
    independent = solve_phase_and_derivative(trial)
    low, high, derivative_low, derivative_high = evaluate(trial, receipt)
    assert low <= independent["value_low"] <= independent["value_high"] <= high
    assert derivative_low <= independent["derivative_low"] <= independent["derivative_high"] <= derivative_high
    receipt["independent_nonnode_check"] = {
        "s": str(trial), "is_interpolation_node": False,
        "interpolated_value_lower": decimal(low),
        "interpolated_value_upper": decimal(high, rounding=ROUND_CEILING),
        "interpolated_derivative_lower": decimal(derivative_low),
        "interpolated_derivative_upper": decimal(derivative_high, rounding=ROUND_CEILING),
        "direct": record_node(independent),
        "direct_value_interval_contained": True,
        "direct_derivative_interval_contained": True,
    }
    receipt["total_seconds"] = time.perf_counter() - started
    return receipt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--evaluate", help="rational discount in the certified window, using saved data")
    args = parser.parse_args()
    path = Path(__file__).with_suffix(".json")
    if args.evaluate:
        receipt = json.loads(path.read_text())
        low, high, derivative_low, derivative_high = evaluate(Q(args.evaluate), receipt)
        print(json.dumps({"s": args.evaluate,
                          "value_lower": decimal(low),
                          "value_upper": decimal(high, rounding=ROUND_CEILING),
                          "derivative_lower": decimal(derivative_low),
                          "derivative_upper": decimal(derivative_high, rounding=ROUND_CEILING)}, indent=2))
        return
    receipt = build()
    path.write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps({key: receipt[key] for key in (
        "uniform_value_interval_width_upper", "uniform_derivative_interval_width_upper",
        "operator_interpolation_error_upper", "derivative_operator_interpolation_error_upper",
        "derivative_global_lower", "derivative_global_upper", "total_seconds")}, indent=2))


if __name__ == "__main__":
    main()
