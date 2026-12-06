"""Aggregate the inherited roots, independent coefficient controls and PMS scans."""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import factorial, log
import json
from pathlib import Path

from gem import ANSAETZE, GATE, coefficients, follow, solve
from planar import pairs, polynomial

ROOT = Path(__file__).resolve().parent


def independent_boson_control(order):
    """Two flavors at unit covariance. Compute full moments in the color rank.

    For each color-preserving Wick matching, propagate matrix index equalities
    directly on the incoming indices. Extract the planar connected term only
    after taking the logarithm of the rank-dependent moment polynomial.
    """
    moments = [Counter({0: 1})]
    for k in range(1, order+1):
        terms = Counter()
        successor = [4*(i//4)+(i+1)%4 for i in range(4*k)]
        for interaction in product((0, 1), repeat=k):
            words = [(0, 1, 1, 0) if v == 0 else (0, 1, 0, 1) for v in interaction]
            slots = [[4*j+i for j, word in enumerate(words) for i, v in enumerate(word)
                      if v == flavor] for flavor in (0, 1)]
            for a, b in product(*(pairs(tuple(x)) for x in slots)):
                parent = list(range(4*k))

                def label(x):
                    while x != parent[x]:
                        x = parent[x]
                    return x

                for i, j in a+b:
                    parent[label(i)] = label(successor[j])
                    parent[label(j)] = label(successor[i])
                faces = len({label(x) for x in range(4*k)})
                terms[faces-k] += (-1)**(k-sum(interaction))
        moments.append(Counter({p: Fraction(v, factorial(k)) for p, v in terms.items()}))
    logs = [Counter()]
    for k in range(1, order+1):
        terms = moments[k].copy()
        for j in range(1, k):
            for p, a in logs[j].items():
                for q, b in moments[k-j].items():
                    terms[p+q] -= j*a*b/k
        logs.append(terms)
    return -logs[order][2]


def validate_coefficients():
    # The compressed Wick sum must reproduce the direct labelled route and
    # inherited polynomial snapshot before it is used at fourth order.
    rows = json.loads((ROOT / "inherited_polynomials.json").read_text())
    for row in rows:
        axes = tuple(i for i, length in enumerate(row["trial_groups"]) for _ in range(length))
        form = tuple(tuple(term) for term in row["form_bitmasks"])
        values, counts = polynomial(row["order"], axes, form)
        assert values == {tuple(p): Fraction(v) for p, v in row["terms"]}, row["label"]
        assert counts == {(q, f): n for q, f, n in row["planar_pairings"]}
    independent = independent_boson_control(4)
    check, _ = polynomial(4, (0, 1), (), spin=0)
    assert sum(check.values()) == independent
    pure_single, _ = polynomial(4, (0,), (), spin=0)
    assert pure_single == {}
    # Exact weight contraction is invariant under simultaneous rotation of
    # vector flavors and the three-form (even permutation).
    chart = ANSAETZE[0]
    axes = tuple(i for i, length in enumerate(chart.groups) for _ in range(length))
    permutation = (2, 0, 1, 3, 4, 5, 6, 7, 8, 9)
    rotated_axes = tuple(axes[i] for i in permutation)
    inv = tuple(permutation.index(i) for i in range(10))
    rotated = tuple((sum(1 << inv[i] for i in range(10) if mask & (1 << i)), a, v)
                    for mask, a, v in chart.form)
    assert polynomial(4, rotated_axes, rotated) == coefficients(chart)[3]
    counts = coefficients(chart)[3][1]
    assert set(counts) == {(q, 8-2*q) for q in range(5)}
    return {
        "inherited_exact_polynomials_matched": len(rows),
        "independent_two_flavor_order4_coefficient": str(independent),
        "order4_planar_wick_counts": [[q, f, n] for (q, f), n in sorted(counts.items())],
        "single_flavor_order4_commutator_zero": True,
        "order4_flavor_permutation_invariance": True,
    }


def distance(a, b):
    return max(abs(log(float(x))-log(float(y))) for x, y in zip(a, b))


def in_window(row):
    lo, hi = GATE["compact_extent_window"]
    return row["strictly_extended"] and lo <= float(row["r2"]) <= hi


def qualified(row):
    return in_window(row) and row["plateau"]["radius"] >= GATE["width_min"]


def row_summary(result):
    output = []
    for dimension in GATE["dimensions"]:
        group = [r for r in result if r["spatial"] == dimension]
        summaries = {}
        for order in GATE["orders"]:
            roots = [(r["label"], x) for r in group if r["order"] == order for x in r["roots"]]
            window = [(label, x) for label, x in roots if in_window(x)]
            extended = [(label, x) for label, x in roots if x["strictly_extended"]]
            pick = lambda candidates: min(candidates, key=lambda item: float(item[1]["f"]), default=None)
            summaries[order] = {
                "root_count": len(roots), "window_root_count": len(window),
                "qualified_root_count": sum(qualified(x) for _, x in window),
                "lowest_window": pick(window), "lowest_extended": pick(extended),
            }
        output.append({"d": dimension, "order3": summaries[3], "order4": summaries[4]})
    return output


def run(progress=lambda _: None):
    upstream = {r["label"]: r["roots"] for r in json.loads(
        (ROOT / "inherited_order3.json").read_text()
    )}
    result, track = [], []
    for spec in ANSAETZE:
        known = upstream[spec.label]
        third = solve(spec, 3, [x["covariances"] for x in known])
        assert all(any(distance(x["covariances"], y["covariances"]) < 1e-8
                       and abs(float(x["f"])-float(y["f"])) < 1e-9
                       for y in third["roots"]) for x in known), spec.label
        continuations = [follow(spec, x["covariances"]) for x in third["roots"]]
        warm = [x["covariances"] for x in third["roots"]]
        warm += [x["endpoint"] for x in continuations if x["endpoint"] is not None]
        fourth = solve(spec, 4, warm)
        result.extend((third, fourth))
        for index, (old, cont) in enumerate(zip(third["roots"], continuations)):
            matches = [x for x in fourth["roots"] if cont["endpoint"] is not None
                       and distance(x["covariances"], cont["endpoint"]) < 1e-6]
            new = matches[0] if matches else None
            shift = float(new["f"])-float(old["f"]) if new else None
            stable = (new is not None and qualified(old) and qualified(new)
                      and abs(shift) <= GATE["order_shift_max"]
                      and cont["log_covariance_shift"] <= GATE["log_covariance_shift_max"])
            track.append(dict(
                label=spec.label, spatial=spec.spatial, start_index=index,
                f3=old["f"], f4=new["f"] if new else None,
                delta_f=round(shift, 10) if shift is not None else None, stable=stable, **cont,
            ))
        progress(f"{spec.label} order 3/4 roots {len(third['roots'])}/{len(fourth['roots'])}")
    validations = validate_coefficients()
    max_residual = max(float(x["residual"]) for r in result for x in r["roots"])
    assert max_residual <= GATE["pms_residual_max"]
    return {
        "validations": validations, "max_pms_residual": format(max_residual, ".8g"),
        "by_dimension": row_summary(result), "roots": result, "continuation": track,
    }
