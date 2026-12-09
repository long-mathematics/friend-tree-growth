#!/usr/bin/env python3
"""Exact improved Gold2 aggregation and analytic comparability checks.

Uses the published certificate receipt, not the multi-gigabyte potential
tables. Exhaustive small-core-tree checks support the new combinatorial
allocation; the general proof is in gold2_joint_reaggregation.tex.
"""

from collections import defaultdict
from decimal import Decimal, localcontext
from fractions import Fraction as F
from functools import lru_cache
from math import comb
from pathlib import Path
import argparse
import json

BASE = Path(__file__).resolve().parent


def choose(n, k):
    return comb(n, k) if n >= k else 0


def centered(c, caps):
    return (F(caps["h3"] * c, 2) * (2 <= c <= 10)
            + F(caps["s3"] * c * (c - 2), 6) * (3 <= c <= 7)
            + F(caps["s4"] * c * (c - 2) * (c - 3), 24) * (4 <= c <= 6))


def joint(c, p, caps):
    return (centered(c, caps)
            + caps["p4"] * (p - 1) * (2 <= c <= 7 and 2 <= p <= 7)
            + caps["b5"] * choose(p - 1, 2) * (2 <= c <= 5 and 3 <= p <= 6)
            + F(caps["b5"] * (c - 2) * (p - 1), 2) * (3 <= c <= 6 and 2 <= p <= 5)
            + 2 * p * caps["p5"] * (2 <= c <= 5 and 2 <= p <= 5))


def motif_counts(adjacency):
    degree = [len(row) for row in adjacency]
    counts = dict.fromkeys(("h3", "p4", "s3", "p5", "b5", "s4"), 0)
    for u, neighbors in enumerate(adjacency):
        c = degree[u]
        if 2 <= c <= 10:
            counts["h3"] += choose(c, 2)
        if 3 <= c <= 7:
            counts["s3"] += choose(c, 3)
        if 4 <= c <= 6:
            counts["s4"] += choose(c, 4)
        if 2 <= c <= 5:
            eligible = [degree[v] - 1 for v in neighbors if 2 <= degree[v] <= 5]
            counts["p5"] += sum(x * y for i, x in enumerate(eligible) for y in eligible[i + 1:])
        for v in neighbors:
            cv = degree[v]
            if u < v and 2 <= c <= 7 and 2 <= cv <= 7:
                counts["p4"] += (c - 1) * (cv - 1)
            if 3 <= c <= 6 and 2 <= cv <= 5:
                counts["b5"] += choose(c - 1, 2) * (cv - 1)
    return counts


def check_allocation(adjacency, caps, maximum):
    population = len(adjacency)
    counts = motif_counts(adjacency)
    weighted = sum(caps[name] * value for name, value in counts.items())
    if population == 1:
        assert weighted == 0
        return counts, weighted
    degree = [len(row) for row in adjacency]
    root = next(v for v, c in enumerate(degree) if c == 1)
    parents = {root: None}
    pending = [root]
    for u in pending:
        for v in adjacency[u]:
            if v != parents[u]:
                parents[v] = u
                pending.append(v)
    total = F(0)
    for v in range(population):
        if v == root:
            continue
        u = parents[v]
        c, p = degree[v], degree[u]
        av, au = c - 1, p - 1
        charge = av * centered(c, caps)
        if 2 <= c <= 7 and 2 <= p <= 7:
            charge += caps["p4"] * av * au
        if 2 <= c <= 5 and 3 <= p <= 6:
            charge += caps["b5"] * choose(au, 2) * av
        if 3 <= c <= 6 and 2 <= p <= 5:
            charge += caps["b5"] * choose(av, 2) * au
        if 2 <= c <= 5 and 2 <= p <= 5:
            grandparent = parents[u]
            assert grandparent is not None  # The root was chosen to be a leaf.
            grand_charge = degree[grandparent] - 1 if 2 <= degree[grandparent] <= 5 else 0
            siblings = sum(degree[w] - 1 for w in adjacency[u]
                           if w not in (v, grandparent) and 2 <= degree[w] <= 5)
            charge += caps["p5"] * av * (grand_charge + F(siblings, 2))
        assert charge <= av * joint(c, p, caps)
        assert av * joint(c, p, caps) <= maximum * av
        total += charge
    assert total == weighted
    assert sum(c - 1 for c in degree) == population - 2
    assert weighted <= maximum * (population - 2)
    return counts, weighted


@lru_cache(maxsize=None)
def canonical(adjacency):
    def rooted(v, parent):
        return tuple(sorted(rooted(w, v) for w in adjacency[v] if w != parent))
    return min(rooted(v, -1) for v in range(len(adjacency)))


@lru_cache(maxsize=None)
def decode(code):
    result = []

    def add(subtree, parent=None):
        v = len(result)
        result.append([])
        if parent is not None:
            result[v].append(parent)
            result[parent].append(v)
        for child in subtree:
            add(child, v)
    add(code)
    return tuple(tuple(row) for row in result)


def unlabelled_core_trees(maximum):
    current = {()}
    for n in range(1, maximum + 1):
        yield n, current
        if n == maximum:
            break
        following = set()
        for code in current:
            old = decode(code)
            for target in range(n):
                rows = [list(row) for row in old]
                rows[target].append(n)
                rows.append([target])
                following.add(canonical(tuple(tuple(row) for row in rows)))
        current = following


def fill_degrees(adjacency, desired):
    rows = [list(row) for row in adjacency]
    for u in range(len(adjacency)):
        for _ in range(desired - len(adjacency[u])):
            v = len(rows)
            rows[u].append(v)
            rows.append([u])
    return tuple(tuple(row) for row in rows)


def lower_extremal(n):
    rows = [[] for _ in range(n)]
    for i in range(n - 1):
        rows[i].append(i + 1)
        rows[i + 1].append(i)
    return fill_degrees(rows, 7)


def upper_extremal(internal_nodes):
    rows = [[1], [0]]
    for _ in range(internal_nodes):
        leaf = next(v for v, row in enumerate(rows) if len(row) == 1)
        for _ in range(4):
            new = len(rows)
            rows[leaf].append(new)
            rows.append([leaf])
    n = len(rows)
    assert n == 4 * internal_nodes + 2
    assert all(len(row) in (1, 5) for row in rows)
    return n, fill_degrees(rows, 5)


def directed_decimal(q, digits, upper):
    scale = 10 ** digits
    value = F(q) * scale
    integer = -(-value.numerator // value.denominator) if upper else value.numerator // value.denominator
    return f"{integer // scale}.{integer % scale:0{digits}d}"


def decimal(q, digits=60):
    q = F(q)
    with localcontext() as context:
        context.prec = digits
        return str(Decimal(q.numerator) / Decimal(q.denominator))


def check():
    original = json.loads((BASE / "gold2_original_receipt.json").read_text())
    assert original["lower_sha256"] == "41565d49c10809eb1f732794822359410af3ed804577476563bef17f27946413"
    assert original["upper_sha256"] == "f1dcd7ad3e6df82a985eb3dd6fd793b5a3e38c78368d94e4b135ab174ab92876"
    caps = {side: original[side]["verify"]["caps"] for side in ("lower", "upper")}
    maxima, tables, locations = {}, {}, {}
    for side in caps:
        table = {c: max(joint(c, p, caps[side]) for p in range(1, 9)) for c in range(2, 11)}
        maxima[side] = max(table.values())
        tables[side] = {c: str(v) for c, v in table.items()}
        locations[side] = [(c, p) for c in range(2, 11) for p in range(1, 9)
                           if joint(c, p, caps[side]) == maxima[side]]
    assert maxima == {"lower": F(2781), "upper": F(3985, 2)}
    assert locations == {"lower": [(7, 7)], "upper": [(5, 5)]}

    shape_counts, side_checks = {}, 0
    for n, trees in unlabelled_core_trees(12):
        shape_counts[n] = len(trees)
        for code in trees:
            adjacency = decode(code)
            for side in caps:
                check_allocation(adjacency, caps[side], maxima[side])
                side_checks += 1

    extremals = []
    for n in (2, 3, 10, 50):
        adjacency = lower_extremal(n)
        counts, weighted = check_allocation(adjacency, caps["lower"], maxima["lower"])
        assert len(adjacency) == 6 * n + 2
        assert weighted == 16686 * n - 2448
        assert maxima["lower"] * (len(adjacency) - 2) - weighted == 2448
        extremals.append({"side": "lower", "base_vertices": n, "core_vertices": len(adjacency),
                          "counts": counts, "weighted_cap": weighted})
    for branching in (1, 2, 5, 20):
        n, adjacency = upper_extremal(branching)
        counts, weighted = check_allocation(adjacency, caps["upper"], maxima["upper"])
        assert len(adjacency) == 4 * n + 2
        assert weighted == 7970 * n - 6080
        assert maxima["upper"] * (len(adjacency) - 2) - weighted == 6080
        extremals.append({"side": "upper", "base_vertices": n, "core_vertices": len(adjacency),
                          "counts": counts, "weighted_cap": weighted})

    lower = original["lower"]
    scale = lower["verify"]["S"]
    alpha = lower["verify"]["alpha_ticks"]
    assert scale == 2 ** 40 and alpha == scale // 4
    finite = lower["verify"]["comp_fin"]
    tail = lower["tail"]
    far = finite["g_far_min"]
    analytic_branches = {
        "c0": F(tail["w_c0_min_ticks"]),
        "c1": F(tail["w_c1_min_ticks"] + far - alpha),
        "c2": F(tail["w_c2_min_ticks"] + far),
        "c3": F(tail["w_c2_min_ticks"] + far + alpha) - F(64 * scale, tail["DF"]),
        "c_ge_4": F(tail["w_min_ticks"] + far + 2 * alpha),
    }
    lower_comparability = min(F(finite["min_W_c0"]), F(finite["min_W"]), *analytic_branches.values())
    assert lower_comparability == 151897828745
    assert all(v > lower_comparability for v in analytic_branches.values())
    upper_comparability = F(original["upper"]["m_min"])
    assert upper_comparability == 158369484035

    errors = {side: F(original[side]["cap_f"] + max(0, original[side]["cap_g"])) + maxima[side]
              for side in caps}
    assert errors == {"lower": F(3628), "upper": F(9629, 2)}
    lo = F(original["lower"]["nominal"]) - errors["lower"] / lower_comparability
    hi = F(original["upper"]["nominal"]) + errors["upper"] / upper_comparability
    old_lo = F(original["lower"]["certified_exact"])
    old_hi = F(original["upper"]["certified_exact"])
    assert old_lo < lo < hi < old_hi
    width = hi - lo
    gain = 100 * (1 - width / (old_hi - old_lo))

    return {
        "status": "PASS",
        "scope": "New exact aggregation and analytic comparability proof, conditional on the published Gold2 local verifier outputs. No full local-row replay is claimed.",
        "source_commit": "56f2d807ba63d19e9cb0e56d7678ae50843d3f6a",
        "source_receipt": "gold2_original_receipt.json",
        "new_higher_constants": {k: str(v) for k, v in maxima.items()},
        "maximizers_child_parent": locations,
        "per_child_degree_maxima": tables,
        "unlabelled_core_tree_counts": shape_counts,
        "total_unlabelled_shapes": sum(shape_counts.values()),
        "exact_tree_side_allocation_checks": side_checks,
        "extremal_examples": extremals,
        "analytic_lower_comparability_branches": {k: str(v) for k, v in analytic_branches.items()},
        "new_comparability": {"lower": str(lower_comparability), "upper": str(upper_comparability)},
        "new_error_per_core": {k: str(v) for k, v in errors.items()},
        "certified_interval_exact": [str(lo), str(hi)],
        "certified_interval_outward_20_places": [directed_decimal(lo, 20, False), directed_decimal(hi, 20, True)],
        "certified_width_exact": str(width),
        "certified_width_decimal": decimal(width),
        "width_reduction_percent": decimal(gain),
    }


def main():
    if not __debug__:
        raise SystemExit("Run without -O or PYTHONOPTIMIZE.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    report = check()
    serialized = json.dumps(report, indent=2) + "\n"
    if args.output:
        args.output.write_text(serialized)
    print(serialized, end="")


if __name__ == "__main__":
    main()
