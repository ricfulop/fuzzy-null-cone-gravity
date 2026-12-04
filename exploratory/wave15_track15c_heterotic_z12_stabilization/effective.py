"""Parameterized heterotic effective theory and physical control conditions."""

from collections import Counter
from itertools import combinations, product
from math import exp, gcd, pi, sqrt

import sympy as sp
from scipy.optimize import brentq


MARKS = (1, 2, 3, 4, 6, 5, 4, 3, 2)
SIMPLE = sp.Matrix([[1, -1, -1, -1, -1, -1, -1, 1], [2, 2, 0, 0, 0, 0, 0, 0],
                    [-2, 2, 0, 0, 0, 0, 0, 0], [0, -2, 2, 0, 0, 0, 0, 0],
                    [0, 0, -2, 2, 0, 0, 0, 0], [0, 0, 0, -2, 2, 0, 0, 0],
                    [0, 0, 0, 0, -2, 2, 0, 0], [0, 0, 0, 0, 0, -2, 2, 0]])
AFFINE = (-sp.Matrix([MARKS[1:]])*SIMPLE).col_join(SIMPLE)
GRAM = AFFINE*AFFINE.T
BETA = 3/(2*pi)
MPL_GEV = 2.435e18


def labels(total, marks=MARKS):
    if not marks:
        if total == 0:
            yield ()
        return
    for j in range(total//marks[0]+1):
        for suffix in labels(total-j*marks[0], marks[1:]):
            yield (j,)+suffix


def root_system():
    roots = []
    for i, j in combinations(range(8), 2):
        for x, y in product((2, -2), repeat=2):
            v = [0]*8
            v[i], v[j] = x, y
            roots.append(v)
    roots.extend(v for v in product((-1, 1), repeat=8) if sum(v) % 4 == 0)
    coefficients = sp.Matrix(roots)*SIMPLE.inv()
    assert all(c.is_Integer for c in coefficients)
    return [tuple(map(int, coeff)) for coeff in coefficients.tolist()]


def factors(zero_nodes):
    pending = set(zero_nodes)
    result = []
    while pending:
        component = {min(pending)}
        while (new := component | {i for i in pending if any(GRAM[i, j] == -4 for j in component)}) != component:
            component = new
        pending -= component
        rank = len(component)
        neighbors = {i: {j for j in component if GRAM[i, j] == -4} for i in component}
        branches = [i for i in component if len(neighbors[i]) == 3]
        if not branches:
            result.append((f"A{rank}", rank+1, rank*(rank+1)))
            continue
        branch, = branches
        arms = []
        for first in neighbors[branch]:
            parent, current, length = branch, first, 1
            while neighbors[current]-{parent}:
                following, = neighbors[current]-{parent}
                parent, current, length = current, following, length+1
            arms.append(length)
        if sorted(arms)[:2] == [1, 1]:
            result.append((f"D{rank}", 2*rank-2, 2*rank*(rank-1)))
        else:
            coxeter, roots = {6: (12, 72), 7: (18, 126), 8: (30, 240)}[rank]
            result.append((f"E{rank}", coxeter, roots))
    return sorted(result)


def strong_scale(alpha, coxeter):
    return exp(-2*pi/(3*coxeter*alpha))


def hidden_holonomies():
    roots = root_system()
    dual = 2*SIMPLE.inv()
    found = []
    for coordinates in labels(12):
        semisimple = factors([i for i in range(9) if not coordinates[i]])
        surviving = sum(sum(c*m for c, m in zip(root, coordinates[1:])) % 12 == 0
                        for root in roots)
        assert surviving == sum(row[2] for row in semisimple)
        cocharacter = dual*sp.Matrix(coordinates[1:])
        norm_half = (cocharacter.T*cocharacter)[0]/2
        assert norm_half.is_Integer
        found.append({"alcove_labels": coordinates,
                      "image_order": 12//gcd(12, *coordinates),
                      "simple_factors": [name for name, _, _ in semisimple],
                      "coxeter_numbers": [h for _, h, _ in semisimple],
                      "abelian_rank": 8-coordinates.count(0),
                      "helicities_above_strong_scales": 4*(8+surviving),
                      "one_loop_gap_ratios_at_alpha_1_over_25":
                          [strong_scale(1/25, h) for _, h, _ in semisimple],
                      "multiple_distinct_exponents": len({h for _, h, _ in semisimple}) > 1,
                      "flat_hidden_cs_universal_mod_12": int(norm_half % 12)})
    return {
        "classes": found, "order_counts": dict(Counter(row["image_order"] for row in found)),
        "total": len(found),
        "abelian_classes": sum(row["abelian_rank"] > 0 for row in found),
        "fully_semisimple_nontrivial_classes": sum(
            not row["abelian_rank"] and row["image_order"] > 1 for row in found),
        "distinct_exponent_candidates": sum(row["multiple_distinct_exponents"] for row in found),
    }


def stationary_controls():
    t, s, x, b = sp.symbols("t s x b", positive=True)
    real_p, imaginary_p, real_w, imaginary_w = sp.symbols("p_r p_i w_r w_i", real=True)
    p_abs = real_p**2+imaginary_p**2
    g_term = sp.symbols("G", nonnegative=True)
    raw = (2*s*real_p-real_w)**2+(2*s*imaginary_p-imaginary_w)**2
    raw += sp.Rational(4, 3)*b**2*t**2*p_abs+4*b*t*(real_p*real_w+imaginary_p*imaginary_w)+g_term
    constant = (2*x*real_p-real_w)**2+(2*x*imaginary_p-imaginary_w)**2+g_term
    expected = constant + 8*x*b*p_abs*t + sp.Rational(16, 3)*b**2*p_abs*t**2
    assert sp.expand(raw.subs(s, x+b*t)-expected) == 0
    coefficients = [sp.factor(sp.diff(t**k/((x+b*t)*t**3), t)) for k in range(3)]
    assert all(could_be_negative.is_negative for could_be_negative in coefficients)
    power, delta = sp.symbols("m delta", real=True)
    kt = -3/t+sp.diff(delta*t**(-power), t)
    ktt = sp.diff(kt, t)
    linear_break = sp.factor(sp.diff(kt**2/ktt-3, delta).subs(delta, 0))
    a = 8*pi*pi/14
    alpha_example = 1/25
    upper = brentq(lambda tx: 3*tx**3+6*tx-25, 1, 3)
    plot_t = [1+(upper-1)*k/120 for k in range(121)]
    return {
        "primitive_volume_function": "v=3*t^3",
        "linear_topological_threshold_beta_visible": "3/(2*pi)",
        "linear_topological_threshold_beta_hidden": "-3/(2*pi)",
        "s_normalization": "s=v/(4*pi*g_s^2)",
        "threshold_only": {
            "domain": "x=s-beta*t>0, t>0; factorized tree K; W=W(X,U,Z)",
            "n0": str(constant), "n1": str(8*x*b*p_abs), "n2": str(sp.Rational(16, 3)*b**2*p_abs),
            "volume_direction_term_derivatives": [str(c) for c in coefficients],
            "stationary_with_nonzero_F_or_W": False,
            "exact_flat_axion_direction": "delta Im(S)=beta*delta Im(T)",
            "supersymmetric_AdS_ratio_condition": "-beta=3*s/t",
        },
        "corrections": {
            "heterotic_alpha2": "+g(U,Z)/v^(2/3), g>=0 at this order",
            "standard_embedding_alpha3_reference": "-xi/(2*v)",
            "xi_reference": float(3*sp.zeta(3)/(2*sp.pi)**3),
            "T_plus_Tbar_exponent_in_reference": -3,
            "linear_no_scale_break_per_correction_delta_t_minus_m": str(linear_break),
            "flat_axion_under_axion_independent_K_if_W_depends_on_X_only": True,
            "first_eligible_worldsheet_degree": 2,
            "first_eligible_single_exponential_factor_at_t_1": exp(-4*pi),
            "one_term_D8_susy_AdS_two_required_ratios": [
                "(d_T W_ws)/W = beta/(2*s) - K_T",
                "(W_0+W_ws)/(A*exp(-a*X)) = -(1+2*a*s)",
            ],
            "D8_exponent_a": a,
        },
        "visible_alpha_1_over_25_control": {
            "assumption": "linear topological threshold only, no finite gauge correction",
            "weak_coupling_upper_t": upper, "weak_coupling_upper_v": 3*upper**3,
            "hidden_positive_upper_t": 25/12, "D8_scale_ratio_if_hidden_alpha_matches_reference":
                strong_scale(alpha_example, 14),
            "D8_universal_flat_cs_mod_12": (12**2//2) % 12,
            "D8_ratio_range_at_visible_reference": [
                strong_scale(1/(25-12*tx), 14) for tx in (1, upper)],
            "curve": [{"t": tx, "g_s": sqrt(3*tx**3/(25-6*tx)),
                       "degree_two_exponential": exp(-4*pi*tx),
                       "D8_gap_ratio": strong_scale(1/(25-12*tx), 14)} for tx in plot_t],
        },
    }


def gauge_and_species():
    q = sp.Rational
    # Gauge indices T_i include dimensions of the other gauge factors.
    reps = [
        (3, (q(1, 10), q(3, 2), 1), (q(1, 60), q(3, 4), q(4, 3))),
        (3, (q(4, 5), 0, q(1, 2)), (q(4, 15), 0, q(4, 3))),
        (4, (q(1, 5), 0, q(1, 2)), (q(1, 15), 0, q(4, 3))),
        (3, (q(3, 10), q(1, 2), 0), (q(3, 20), q(3, 4), 0)),
        (3, (q(3, 5), 0, 0), (q(3, 5), 0, 0)),
        (1, (q(1, 5), 0, q(1, 2)), (q(1, 15), 0, q(4, 3))),
    ]
    adjoint = (0, 2, 3)
    index = [sum(m*t[i] for m,t,_ in reps) for i in range(3)]
    b = [index[i]-3*adjoint[i] for i in range(3)]
    b2 = [[int(i == j)*(-6*adjoint[i]**2+2*adjoint[i]*index[i])
           + 4*sum(m*t[i]*c[j] for m,t,c in reps) for j in range(3)] for i in range(3)]
    # GUT-normalized visible gauge algebra plus the supersymmetric chiral helicities.
    visible = 4*(12 + 3*15 + 2*3)
    partial = visible+4+4*(2+4)
    return {
        "scheme": "N=1 corrected generic spectrum, gauge contributions in DRbar",
        "one_loop_b": list(map(str, b)), "two_loop_gauge_bij": [list(map(str, row)) for row in b2],
        "visible_helicities": visible, "partial_known_helicities_below_hidden": partial,
        "partial_known_helicities_above_D8": partial+480,
        "partial_species_reference_scales_GeV": [MPL_GEV/sqrt(n) for n in (partial, partial+480)],
        "alpha_s_MZ": None, "sin2_theta_W_MZ": None, "M_GUT_GeV": None, "proton_lifetime_years": None,
        "matching": "alpha_i^-1=4*pi*Re(f_visible)+Delta_i(U,Z,T)+running_and_scheme_terms",
    }
