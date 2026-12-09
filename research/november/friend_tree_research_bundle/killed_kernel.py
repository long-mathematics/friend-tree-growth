#!/usr/bin/env python3
"""Exact finite killed-seed kernels for the original random friend tree.

The distinguished root is preserved.  A rooted tree is an unordered nested
tuple of its child subtrees; for example ``((),)`` is an edge rooted at one
endpoint and ``((), ())`` is a two-leaf star rooted at its centre.

At a non-root source u, each internal neighbour receives a birth at rate
1 / degree(u).  At the distinguished root v, the rate to each internal
neighbour is 1 / (degree(v) + 1); the remaining root rate kills the process.
There is also an independent killing rate 1/M.  Thus the diagonal of the
killed generator on a tree of n vertices is -(n + 1/M).

Let B_n be the matrix of accepted birth rates from size n to n+1 and let
c(H) count INTERNAL vertices of degree at least two.  For a seed T of size k,

    A_j = e_T^T B_k ... B_(k+j-1) c_(k+j).

These nonnegative rational coefficients are obtained by aggregating weighted
birth histories by canonical rooted tree.  If births beyond population R are
killed, its exact expected terminal internal core count is

    f_R(s) = exp(-(k + 1/M)s)
             * sum(A_j * (1 - exp(-s))**j / j!, 0 <= j <= R-k).

At s = M*m*log(2), with integer M >= 2 and m >= 1, this is rational.  A
rational planting probability pi gives block factor b = pi*f_R/4 and block
length H*log(2), H = k+1+M*m.  A proposed rational exponent a/d is certified
as a lower bound by the exact comparison b**d >= 2**(a*H).

This module implements a finite kernel, its explicit truncation error bound,
and the finite comparison.  It does not implement the enormous outer search
over all seeds and parameters, supply an outer convergence rate, or claim a
numerical improvement of the known exponent bracket.

Run the edge-seed demo with:

    python killed_kernel.py

An arbitrary rooted seed may be supplied as a nested JSON list, e.g.:

    python killed_kernel.py --seed '[[], []]' --max-vertices 8

The coefficient checks use independent hand calculations for A_1 and A_2.
If SciPy is installed, the demo also compares the polynomial with a direct
matrix-exponential calculation for the finite killed generator.
"""

from __future__ import annotations

import argparse
import json
import math
from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction
from functools import cache
from typing import Iterable


Tree = tuple["Tree", ...]
Path = tuple[int, ...]
EDGE: Tree = ((),)


def canonical_tree(raw: object) -> Tree:
    """Validate and canonicalize a nested tuple/list without moving its root."""
    if not isinstance(raw, (tuple, list)):
        raise TypeError("A rooted tree must be a nested tuple or list.")
    return tuple(sorted(canonical_tree(child) for child in raw))


@cache
def vertex_paths(tree: Tree) -> tuple[Path, ...]:
    paths: list[Path] = [()]
    for index, child in enumerate(tree):
        paths.extend((index,) + path for path in vertex_paths(child))
    return tuple(paths)


def subtree_at(tree: Tree, path: Path) -> Tree:
    for index in path:
        tree = tree[index]
    return tree


@cache
def size(tree: Tree) -> int:
    return 1 + sum(size(child) for child in tree)


@cache
def core_count(tree: Tree) -> int:
    """Count non-leaves using internal degrees, including at the root."""
    return sum(
        len(subtree_at(tree, path)) + bool(path) >= 2
        for path in vertex_paths(tree)
    )


def add_leaf(tree: Tree, target: Path) -> Tree:
    """Attach one child to target, then canonicalize with the same root."""
    children = list(tree)
    if not target:
        children.append(())
    else:
        index = target[0]
        children[index] = add_leaf(children[index], target[1:])
    return tuple(sorted(children))


@cache
def accepted_transitions(tree: Tree) -> tuple[tuple[Tree, Fraction], ...]:
    """Return aggregated rational birth rates, with no killing entries.

    Sources and targets related by a rooted automorphism are still counted
    with their full multiplicity before equal resulting trees are combined.
    """
    if size(tree) < 2:
        raise ValueError("Seeds and states must have at least two vertices.")
    target_rates: dict[Path, Fraction] = defaultdict(Fraction)
    for source in vertex_paths(tree):
        children = subtree_at(tree, source)
        degree = len(children) + bool(source)
        denominator = degree + (source == ())
        rate = Fraction(1, denominator)
        if source:
            target_rates[source[:-1]] += rate
        for index in range(len(children)):
            target_rates[source + (index,)] += rate

    result: dict[Tree, Fraction] = defaultdict(Fraction)
    for target, rate in target_rates.items():
        result[add_leaf(tree, target)] += rate

    # Original clock rate n minus the distinguished-root rejection rate.
    expected_total = Fraction(size(tree)) - Fraction(1, len(tree) + 1)
    if sum(result.values(), Fraction()) != expected_total:
        raise AssertionError("Accepted rates do not conserve clock mass.")
    return tuple(sorted(result.items()))


@dataclass(frozen=True)
class KernelCoefficients:
    seed: Tree
    coefficients: tuple[Fraction, ...]
    state_counts: tuple[int, ...]

    @property
    def seed_size(self) -> int:
        return size(self.seed)

    @property
    def max_vertices(self) -> int:
        return self.seed_size + len(self.coefficients) - 1


def enumerate_coefficients(seed: object, max_vertices: int) -> KernelCoefficients:
    """Compute A_0,...,A_(R-k) exactly by finite rooted-tree enumeration."""
    tree = canonical_tree(seed)
    k = size(tree)
    if k < 2 or max_vertices < k:
        raise ValueError("Require a seed of size k >= 2 and R >= k.")

    weights: dict[Tree, Fraction] = {tree: Fraction(1)}
    coefficients: list[Fraction] = []
    state_counts: list[int] = []
    for n in range(k, max_vertices + 1):
        coefficients.append(
            sum((weight * core_count(state) for state, weight in weights.items()),
                Fraction())
        )
        state_counts.append(len(weights))
        if n == max_vertices:
            break
        following: dict[Tree, Fraction] = defaultdict(Fraction)
        for state, weight in weights.items():
            for new_state, rate in accepted_transitions(state):
                following[new_state] += weight * rate
        weights = dict(following)
    return KernelCoefficients(tree, tuple(coefficients), tuple(state_counts))


def _validate_parameters(M: int, m: int, k: int, R: int) -> None:
    if M < 2 or m < 1 or k < 2 or R < k:
        raise ValueError("Require M >= 2, m >= 1, k >= 2, and R >= k.")


def dyadic_kernel(
    data: KernelCoefficients, M: int, m: int, R: int | None = None
) -> Fraction:
    """Evaluate f_R(M*m*log(2)) as an exact positive rational polynomial."""
    k = data.seed_size
    R = data.max_vertices if R is None else R
    _validate_parameters(M, m, k, R)
    if R > data.max_vertices:
        raise ValueError("Coefficients have not been enumerated to this R.")
    x = Fraction(1, 2 ** (M * m))
    prefactor = Fraction(1, 2 ** (m * (M * k + 1)))
    polynomial = sum(
        (
            data.coefficients[j] * (1 - x) ** j / math.factorial(j)
            for j in range(R - k + 1)
        ),
        Fraction(),
    )
    return prefactor * polynomial


def dyadic_tail_bound(k: int, R: int, M: int, m: int) -> Fraction:
    """Upper bound f_infinity - f_R by a size-biased Yule tail.

    With x = exp(-s), N_k(s) is negative binomial and

        E[N_k(s); N_k(s)>R]
          = (k/x) * P(Binomial(R+1, x) <= k).

    Multiply by exp(-s/M).  At the dyadic time all quantities are rational.
    """
    _validate_parameters(M, m, k, R)
    x = Fraction(1, 2 ** (M * m))
    binomial_tail = sum(
        (
            math.comb(R + 1, a) * x**a * (1 - x) ** (R + 1 - a)
            for a in range(k + 1)
        ),
        Fraction(),
    )
    return k * 2 ** (m * (M - 1)) * binomial_tail


def planting_probability(M: int, k: int) -> Fraction:
    """A uniform rational lower bound for the finite planting script.

    Preparation lasts (k+1)*log(2).  The four probability lower bounds are
    1/16, 2**(-M-2)/M!, M/[16(M+2)], and the product of the prescribed
    seed-growth probabilities.  This deliberately loose bound suffices for
    the completeness argument; it is not optimized for numerical work.
    """
    if M < 2 or k < 2:
        raise ValueError("Require M >= 2 and k >= 2.")
    exponent = M + (k + 2) * (k + 3) // 2
    return Fraction(
        M,
        (M + 2) * math.factorial(M) * (k + 1) ** (k - 2) * 2**exponent,
    )


def block_factor(
    data: KernelCoefficients, M: int, m: int, R: int | None = None
) -> Fraction:
    """Return b = pi*f_R/4, whose logarithmic rate is a lower bound."""
    return planting_probability(M, data.seed_size) * dyadic_kernel(data, M, m, R) / 4


def block_units(k: int, M: int, m: int) -> int:
    """The block duration is this integer times log(2)."""
    _validate_parameters(M, m, k, k)
    return k + 1 + M * m


def power_of_two(exponent: int) -> Fraction:
    return Fraction(2**exponent) if exponent >= 0 else Fraction(1, 2 ** (-exponent))


def certifies_lower_exponent(b: Fraction, H: int, candidate: Fraction) -> bool:
    """Test b**den >= 2**(num*H) exactly for candidate=num/den.

    The implication to the original-model exponent uses the mathematical
    planting comparison, not just this arithmetic test.
    """
    if b < 0 or H <= 0:
        raise ValueError("Require b >= 0 and H > 0.")
    return b ** candidate.denominator >= power_of_two(candidate.numerator * H)


def check_edge_coefficients() -> None:
    """Independent small-state calculation: A_0=0, A_1=3/2, A_2=61/12.

    First birth: attach to the distinguished root at rate 1, or to the
    other endpoint at rate 1/2; either result has one core vertex.

    For the rooted centre-star, the next sum(rate * resulting core count)
    is 2*1 + (2/3)*2 = 10/3.  For the rooted endpoint-path, it is
    (3/2)*1 + (1/2 + 1/2)*2 = 7/2.  The incoming weights are 1 and 1/2,
    so A_2 = 10/3 + (1/2)*(7/2) = 61/12.
    """
    actual = enumerate_coefficients(EDGE, 4).coefficients
    expected = (Fraction(0), Fraction(3, 2), Fraction(61, 12))
    if actual != expected:
        raise AssertionError(f"Edge coefficients: {actual!r} != {expected!r}")


def scipy_generator_check(
    data: KernelCoefficients, M: int, m: int
) -> tuple[float, float] | None:
    """Compare with an independently assembled finite generator/expm.

    Return None when SciPy is unavailable.  This is a floating-point
    verification of the polynomial identity, not an exact certificate.
    """
    try:
        import numpy as np
        from scipy.linalg import expm
    except ImportError:
        return None

    levels: list[tuple[Tree, ...]] = [(data.seed,)]
    for _ in range(data.seed_size, data.max_vertices):
        following = {
            child
            for state in levels[-1]
            for child, _ in accepted_transitions(state)
        }
        levels.append(tuple(sorted(following)))
    states = [state for level in levels for state in level]
    index = {state: i for i, state in enumerate(states)}
    Q = np.zeros((len(states), len(states)), dtype=float)
    c = np.array([core_count(state) for state in states], dtype=float)
    for state, i in index.items():
        Q[i, i] = -float(Fraction(size(state)) + Fraction(1, M))
        if size(state) < data.max_vertices:
            for child, rate in accepted_transitions(state):
                Q[i, index[child]] += float(rate)
    matrix_value = float((expm(M * m * math.log(2) * Q) @ c)[index[data.seed]])
    polynomial_value = float(dyadic_kernel(data, M, m))
    if not math.isclose(matrix_value, polynomial_value, rel_tol=1e-11, abs_tol=1e-13):
        raise AssertionError(
            f"Matrix exponential {matrix_value:.17g} != polynomial {polynomial_value:.17g}"
        )
    return matrix_value, polynomial_value


def main(argv: Iterable[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", default="[[]]", help="Rooted tree as a nested JSON list.")
    parser.add_argument("--max-vertices", type=int, default=8)
    parser.add_argument("--M", type=int, default=2)
    parser.add_argument("--m", type=int, default=1)
    parser.add_argument("--no-scipy", action="store_true")
    args = parser.parse_args(list(argv) if argv is not None else None)
    seed = canonical_tree(json.loads(args.seed))
    data = enumerate_coefficients(seed, args.max_vertices)
    _validate_parameters(args.M, args.m, data.seed_size, data.max_vertices)
    check_edge_coefficients()
    print("Independent edge checks passed: A_0=0, A_1=3/2, A_2=61/12.")
    print(f"Seed (root preserved): {json.dumps(seed)}")
    print(f"M={args.M}, m={args.m}, observation time={args.M * args.m}*log(2)")
    print("Exact coefficients A_j and number of canonical rooted states:")
    for j, (coefficient, count) in enumerate(zip(data.coefficients, data.state_counts)):
        print(f"  j={j}, n={data.seed_size + j}: A_j={coefficient}; states={count}")
    print("Exact finite kernels and explicit upper bounds on their omitted tails:")
    for R in range(data.seed_size, data.max_vertices + 1):
        value = dyadic_kernel(data, args.M, args.m, R)
        tail = dyadic_tail_bound(data.seed_size, R, args.M, args.m)
        print(f"  R={R}: f_R={value}; tail_bound={tail}")
    pi = planting_probability(args.M, data.seed_size)
    b = block_factor(data, args.M, args.m)
    H = block_units(data.seed_size, args.M, args.m)
    print(f"Planting probability lower bound pi={pi}")
    print(f"Block factor b={b}; duration={H}*log(2)")
    print(f"Certifies candidate 113/200: {certifies_lower_exponent(b, H, Fraction(113, 200))}")
    if b <= 1:
        print("This small demo supplies no positive exponent bound; no numerical improvement is claimed.")
    else:
        print("This demo evaluates a finite lower certificate; it does not claim a bracket improvement.")
    if not args.no_scipy:
        check = scipy_generator_check(data, args.M, args.m)
        if check is None:
            print("SciPy unavailable; independent matrix-exponential check skipped.")
        else:
            print(f"Finite-generator check passed: expm={check[0]:.16g}, polynomial={check[1]:.16g}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
