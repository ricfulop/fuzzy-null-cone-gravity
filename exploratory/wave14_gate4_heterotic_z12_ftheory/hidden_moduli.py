"""Exact E8 Wilson-line classification and scoped leading-order EFT tests."""
from collections import Counter
from itertools import combinations, product
from math import exp, gcd, pi

import sympy as sp


MARKS = (1, 2, 3, 4, 6, 5, 4, 3, 2)
# Bourbaki simple roots in doubled orthonormal coordinates. Node 0 is -theta.
SIMPLE = sp.Matrix([
    [1, -1, -1, -1, -1, -1, -1, 1],
    [2, 2, 0, 0, 0, 0, 0, 0],
    [-2, 2, 0, 0, 0, 0, 0, 0],
    [0, -2, 2, 0, 0, 0, 0, 0],
    [0, 0, -2, 2, 0, 0, 0, 0],
    [0, 0, 0, -2, 2, 0, 0, 0],
    [0, 0, 0, 0, -2, 2, 0, 0],
    [0, 0, 0, 0, 0, -2, 2, 0],
])
ALPHA_ZERO = -(sp.Matrix([MARKS[1:]]) * SIMPLE)


def root_coefficients():
    roots = []
    for i, j in combinations(range(8), 2):
        for x, y in product((-2, 2), repeat=2):
            root = [0]*8
            root[i], root[j] = x, y
            roots.append(root)
    roots.extend(signs for signs in product((-1, 1), repeat=8) if sum(signs) % 4 == 0)
    coefficients = sp.Matrix(roots) * SIMPLE.inv()
    if any(not value.is_Integer for value in coefficients):
        raise ValueError("E8 roots must lie in the simple root lattice")
    return [tuple(map(int, row)) for row in coefficients.tolist()]


def kac_labels(total, marks=MARKS):
    if not marks:
        if total == 0:
            yield ()
        return
    for count in range(total//marks[0]+1):
        for suffix in kac_labels(total-count*marks[0], marks[1:]):
            yield (count,) + suffix


def factors(labels):
    affine = ALPHA_ZERO.col_join(SIMPLE)
    gram = affine * affine.T
    nodes = {i for i, label in enumerate(labels) if label == 0}
    graph = {i: {j for j in nodes if gram[i, j] == -4} for i in nodes}
    result = []
    while nodes:
        component = {min(nodes)}
        while True:
            expanded = component.union(*(graph[i] for i in component))
            if expanded == component:
                break
            component = expanded
        nodes -= component
        rank = len(component)
        branch_nodes = [i for i in component if len(graph[i]) == 3]
        if not branch_nodes:
            result.append((f"A{rank}", rank+1, rank*(rank+1)))
            continue
        (branch,) = branch_nodes
        arms = []
        for neighbor in graph[branch]:
            previous, current, length = branch, neighbor, 1
            while graph[current] - {previous}:
                (following,) = graph[current] - {previous}
                previous, current, length = current, following, length+1
            arms.append(length)
        if sorted(arms)[:2] == [1, 1]:
            result.append((f"D{rank}", 2*rank-2, 2*rank*(rank-1)))
        else:
            dual_coxeter, nroots = {6: (12, 72), 7: (18, 126), 8: (30, 240)}[rank]
            result.append((f"E{rank}", dual_coxeter, nroots))
    return sorted(result)


def classify_hidden():
    roots = root_coefficients()
    rows = []
    for labels in kac_labels(12):
        semisimple = factors(labels)
        root_count = sum(sum(a*b for a, b in zip(root, labels[1:])) % 12 == 0 for root in roots)
        if sum(entry[2] for entry in semisimple) != root_count:
            raise ValueError(f"root and affine classifications disagree at {labels}")
        u1 = 8-labels.count(0)
        rows.append({"labels": labels, "order": 12//gcd(12, *labels),
                     "factors": [entry[0] for entry in semisimple],
                     "min_dual_coxeter": min((entry[1] for entry in semisimple), default=None),
                     "u1": u1, "light_helicities_before_confinement": 4*(8+root_count)})
    return rows


def gap_ratio(alpha, dual_coxeter):
    """One-loop strong scale / matching scale for pure N=1 SYM."""
    return exp(-2*pi / (3*dual_coxeter*alpha))


def no_scale_analysis():
    """Exact T dependence after the no-scale cancellation in reduced Planck units."""
    t = sp.Symbol("t", positive=True)
    u = sp.Symbol("u", real=True)
    # u is the complete T-independent numerator, including any S and U F-terms.
    potential = u/(2*t)**3
    gradient = sp.diff(potential, t)
    critical_numerator = sp.solve(gradient, u)[0]
    hessian = sp.diff(potential, t, 2).subs(u, critical_numerator)
    s, a = sp.symbols("s a", positive=True)
    # W0=0, W=A exp(-a S), no U F-term, A normalized to 1.
    dilaton = sp.exp(-2*a*s)*(1+2*a*s)**2/(2*s)
    log_derivative = sp.factor(sp.diff(sp.log(dilaton), s))
    return {
        "t_potential": str(potential),
        "t_gradient": str(gradient),
        "t_hessian_when_critical": str(hessian),
        "im_t_flat": True,
        "w0_zero_log_derivative_s": str(log_derivative),
        "positive_definite_hessian_possible": False,
        "hypotheses": "Tree K with one overall T; W independent of T, no T-dependent uplift or D term",
    }


def hidden_summary():
    rows = classify_hidden()
    full_rank_breakings = [row for row in rows if row["u1"] == 0 and row["order"] != 1]
    best = max(row["min_dual_coxeter"] for row in full_rank_breakings)
    alpha = sp.Rational(1, 25)
    return {
        "classes": rows,
        "order_counts": dict(sorted(Counter(row["order"] for row in rows).items())),
        "faithful_classes_with_photons": sum(row["order"] == 12 and row["u1"] > 0 for row in rows),
        "faithful_classes": sum(row["order"] == 12 for row in rows),
        "d8_wilson_shift_in_orthonormal_coordinates": [0, 0, 0, 0, 0, 0, 0, 1],
        "classes_with_photons": sum(row["u1"] > 0 for row in rows),
        "fully_semisimple_nontrivial_classes": len(full_rank_breakings),
        "best_bottleneck_dual_coxeter_after_breaking": best,
        "best_examples": [row for row in full_rank_breakings if row["min_dual_coxeter"] == best],
        "benchmark_alpha": str(alpha),
        "benchmark_best_broken_last_gap_over_matching": gap_ratio(float(alpha), best),
        "benchmark_unbroken_e8_gap_over_matching": gap_ratio(float(alpha), 30),
        "matched_hidden_mass_gap_GeV": None,
        "moduli": no_scale_analysis(),
    }
