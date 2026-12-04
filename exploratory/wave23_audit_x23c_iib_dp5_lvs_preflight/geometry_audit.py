"""Probe 1: rebuild the Model I geometry and orientifold of arXiv:2106.11964 (Table 3, Sec. 4.2).

Writes outputs/geometry_audit.json. All numbers are exact; the only floating-point step is
the LP bounding of lattice-point boxes inside toric_core (boxes are then enumerated exactly).
"""

from fractions import Fraction
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path
import random

import sympy as sp
from sympy.matrices.normalforms import smith_normal_decomp

from toric_core import Poly, ToricSpace, les_kernel, les_quotient

HERE = Path(__file__).resolve().parent
Q = [[1, 0, 0, 0, 2, 2, 1, 1, 1],
     [0, 1, 0, 0, 1, 1, 0, 0, 1],
     [0, 0, 1, 0, 1, 1, 0, 1, 0],
     [0, 0, 0, 1, 1, 1, 1, 0, 0]]
SR = [(2, 3), (2, 4), (2, 9), (3, 4), (4, 7), (1, 7, 9), (3, 5, 6, 8), (1, 5, 6, 7, 8), (1, 5, 6, 8, 9)]
L_CLASS = (4, 2, 2, 2)
N = 9
SOURCE = {  # arXiv:2106.11964v2, Table 3 and Secs. 4.1-4.2 as printed
    "hodge_printed_order": "(h21, h11)", "hodge_printed": [52, 4], "euler": -96,
    "kappa_diagonal": [4, 4, 4, 4], "c2_coefficients": [10, 1, 1, 1],
    "divisor_types": ["NdP17", "dP5", "dP5", "dP5", "SD1", "SD1", "SD2", "SD2", "SD2"],
    "SD1_h20_h11": [8, 70], "SD2_h20_h11": [1, 24],
    "D5_cubed": 20, "chi_O7": 88, "h21_plus_minus": [7, 45], "h11_minus": 0,
}


def space():
    return ToricSpace(Q, SR)


def divisor_polys():
    D = [Poly.linear(N, [int(i == j) for j in range(N)]) for i in range(N)]
    L = Poly.linear(N, list(L_CLASS) + [0] * 5)
    Db = D[0] + D[1] + D[2] + D[3]
    return D, L, [Db, D[1], D[2], D[3]]


def chern(D, L):
    e2, e3 = Poly(), Poly()
    for i, j in combinations(range(N), 2):
        e2 = e2 + D[i] * D[j]
    for i, j, k in combinations(range(N), 3):
        e3 = e3 + D[i] * D[j] * D[k]
    c2 = e2 - L * L
    c3 = e3 - (L * e2).scale(2) + (L * L * L).scale(2)
    return c2, c3


def column(i):
    return tuple(Q[a][i] for a in range(4))


def shift(q, k):
    return tuple(x - k * y for x, y in zip(q, L_CLASS))


def cohomology_on_X(Y, q):
    """h^p(O_X(q)) for the complete intersection of two sections of L, via Koszul."""
    h0 = Y.line_bundle_cohomology(q)
    h1 = Y.line_bundle_cohomology(shift(q, 1))
    h2 = Y.line_bundle_cohomology(shift(q, 2))
    h1 = [2 * x for x in h1]
    K = les_quotient(h2, h1)  # 0 -> O(q-2L) -> O(q-L)^2 -> K -> 0
    if K is None:
        return None, (h0, h1, h2)
    if q == L_CLASS:
        # H^0(K) = span of the two equations, which inject into H^0(O_Y(L)): rank 2 map.
        assert K == [2, 0, 0, 0, 0, 0] and h0[1:] == [0] * 5
        return [h0[0] - 2, 0, 0, 0], (h0, h1, h2)
    X = les_quotient(K, h0)
    if X is None:
        return None, (h0, h1, h2)
    assert all(x == 0 for x in X[4:])
    return X[:4], (h0, h1, h2)


def kahler_data(Y):
    curves = Y.mori_generators()
    # D_rho . C in terms of the class q = sum_a q_a D_a: pairing is sum_a q_a (D_a . C)
    forms = sorted({tuple(c[a] for a in range(4)) for c in curves})
    # J = t_b D_b + t_2 D_2 + t_3 D_3 + t_4 D_4 has class q = (t_b, t_b+t_2, t_b+t_3, t_b+t_4)
    t_forms = sorted({(f[0] + f[1] + f[2] + f[3], f[1], f[2], f[3]) for f in forms})
    def ample(q):
        return all(sum(f[a] * q[a] for a in range(4)) > 0 for f in forms)
    contract = (2, 2, 1, 1)
    ample_t = (5, 4 - 5, 2 - 5, 4 - 5)
    swiss = {
        # F03: (2,2,1,1) is nef on the ambient (hence on X); its restriction degree in units of H
        # is q1 - q2 on D2, q1 - q3 on D3, q1 - q4 on D4 (dP5 slices, -K = H)
        "character_2_2_1_1_nef": all(sum(f[a] * contract[a] for a in range(4)) >= 0 for f in forms),
        "character_2_2_1_1_degree_on_D2_D3_D4": [contract[0] - contract[k] for k in (1, 2, 3)],
        "character_2_2_1_1_zero_curve_forms": [list(f) for f in forms
                                               if sum(f[a] * contract[a] for a in range(4)) == 0],
        # diagonal kappa_iii = 4: V = (2/3) sum t_i^3; in the chamber t_2, t_3, t_4 < 0, so with
        # tau_i = 2 t_i^2, V = (tau_b^{3/2} - tau_2^{3/2} - tau_3^{3/2} - tau_4^{3/2}) / (3 sqrt 2)
        "ample_point_t": list(ample_t),
        "small_t_negative_at_ample_point": all(t < 0 for t in ample_t[1:]),
    }
    return {"mori_curve_forms_on_q": [list(f) for f in forms], "swiss_cheese": swiss,
            "ambient_nef_inequalities_in_t": [list(f) for f in t_forms],
            "character_5_4_2_4_ample": ample((5, 4, 2, 4)),
            "L_nef": all(sum(f[a] * L_CLASS[a] for a in range(4)) >= 0 for f in forms),
            "source_cone_point_t": [3, -1, -1, -1],
            "source_cone_point_ample_in_this_ambient_chamber": ample((3, 2, 2, 2))}


def vertex_monomials(Y, q):
    """Exponent vectors of the vertex monomials of O(q) on every maximal cone."""
    a = list(q) + [0] * 5
    out = []
    for cone in Y.max_cones:
        dual = Y.dual_basis(cone)
        m = [0] * 5
        for i in cone:
            for k in range(5):
                m[k] -= a[i] * dual[i][k]
        exps = [Y.pair(m, rho) + a[rho] for rho in range(N)]
        out.append((sorted(i + 1 for i in cone), exps))
    return out


def fixed_strata(Y, eqs_exps):
    """Torus-orbit strata off D_5 that are pointwise fixed by x5 -> -x5 up to the C*^4 action."""
    strata = []
    for size in range(0, 6):
        for Z in combinations([i for i in range(N) if i != 4], size):
            if not Y.is_cone(Z):
                continue
            U = [i for i in range(N) if i not in Z and i != 4]
            A = sp.Matrix([[Q[a][i] for a in range(4)] for i in U]) if U else sp.zeros(0, 4)
            q5 = sp.Matrix(column(4))
            if U:
                Dm, Um, Vm = smith_normal_decomp(A)
                rank = sum(1 for j in range(min(Dm.shape)) if Dm[j, j] != 0)
                w = Vm.T * q5
                free = any(w[j] != 0 for j in range(rank, 4))
                if free:
                    flips = True
                else:
                    dens = [sp.Rational(w[j], Dm[j, j]).q for j in range(rank)]
                    order = sp.ilcm(*dens) if dens else 1
                    flips = order % 2 == 0
            else:
                flips = True
            if not flips:
                continue
            # Restrict both invariant equations to the orbit {x_i = 0, i in Z}.
            surviving = [[e for e in exps if all(e[i] == 0 for i in Z)] for exps in eqs_exps]
            empty_on_X = any(len(s) == 1 for s in surviving)
            strata.append({"zero_coordinates": [i + 1 for i in Z],
                           "surviving_monomials_per_equation": [len(s) for s in surviving],
                           "empty_on_generic_invariant_X": empty_on_X,
                           "orbit_meets_X_expected_dim": 3 - len(Z)})
    return strata


def invariant_member(Y, seed=20261204):
    """Integer-coefficient invariant pair (P1, P2) of class L, even in x5."""
    rng = random.Random(seed)
    xs = sp.symbols("x1:10")
    exps = [e for e in Y.monomials(L_CLASS) if e[4] % 2 == 0]
    polys = []
    for _ in range(2):
        polys.append(sum(rng.randint(-9, 9) * sp.Mul(*[x ** k for x, k in zip(xs, e)]) for e in exps))
    return xs, exps, polys


def quadric_matrix(q, vars_):
    return sp.Matrix(len(vars_), len(vars_), lambda i, j: sp.diff(q, vars_[i], vars_[j]) / 2)


def binary_discriminant_nonzero(poly_t, t, degree):
    p = sp.Poly(sp.expand(poly_t), t)
    if p.degree() != degree:
        return False
    return sp.discriminant(p, t) != 0


def dp5_slice(xs, polys, x_zero, gauge_one, residual_weight):
    """Restricted quadrics on a dP5 slice, with exact smoothness and fixed-curve certificates."""
    sub = {xs[x_zero - 1]: 0}
    sub.update({xs[g - 1]: 1 for g in gauge_one})
    qs = [sp.expand(p.subs(sub)) for p in polys]
    vars_ = [xs[i - 1] for i in range(1, 10) if i != x_zero and i not in gauge_one]
    weights = [residual_weight(column(i - 1)) for i in range(1, 10) if i != x_zero and i not in gauge_one]
    assert weights == [1] * 5
    for q in qs:
        assert sp.Poly(q, *vars_).is_homogeneous and sp.Poly(q, *vars_).total_degree() == 2
    t = sp.Symbol("t")
    A1, A2 = (quadric_matrix(q, vars_) for q in qs)
    smooth_S = binary_discriminant_nonzero((A1 + t * A2).det(), t, 5) and A2.det() != 0
    x5 = xs[4]
    odd_terms = [sp.Poly(q, x5).degree() for q in qs]
    c = [sp.Poly(q, x5).coeff_monomial(x5 ** 2) for q in qs]
    rest = [sp.expand(q - ci * x5 ** 2) for q, ci in zip(qs, c)]
    assert all(sp.Poly(r, x5).degree() <= 0 for r in rest)
    v4 = [v for v in vars_ if v != x5]
    B1, B2 = (quadric_matrix(r, v4) for r in rest)
    smooth_C = binary_discriminant_nonzero((B1 + t * B2).det(), t, 4) and B2.det() != 0
    quotient = sp.expand(c[1] * rest[0] - c[0] * rest[1])
    quotient_rank = quadric_matrix(quotient, v4).rank()
    return {"coordinates": [str(v) for v in vars_], "residual_weights": weights,
            "x5_degree_in_equations": odd_terms, "x5_squared_coefficients": [int(ci) for ci in c],
            "pencil_det_degree5_distinct_roots": bool(smooth_S),
            "fixed_curve_pencil_det_degree4_distinct_roots": bool(smooth_C),
            "quotient_quadric_rank": int(quotient_rank),
            "monomials_per_restricted_equation": [len(sp.Poly(q, *vars_).terms()) for q in qs]}


def x8_exclusion(xs, polys):
    """On D3 with x8 = 0: equations reduce to binary forms in (x5, x6); SR forbids x5 = x6 = 0."""
    sub = {xs[2]: 0, xs[7]: 0, xs[1]: 1, xs[3]: 1}
    qs = [sp.expand(p.subs(sub)) for p in polys]
    free = sorted({str(s) for q in qs for s in q.free_symbols})
    x5, x6 = xs[4], xs[5]
    # The residual torus acting here leaves x1,x7,x9 with weights that force them to vanish
    # only if they appear; report the restricted equations' variables and the 2x2 determinant.
    coeffs = [[sp.Poly(q, x5, x6).coeff_monomial(m) for m in (x5 ** 2, x6 ** 2)] for q in qs]
    mixed = [sp.Poly(q, x5, x6).coeff_monomial(x5 * x6) for q in qs]
    return {"variables_left": free, "x5x6_coefficients": [str(m) for m in mixed],
            "binary_coefficients": [[str(c) for c in row] for row in coeffs],
            "determinant_nonzero": bool(sp.Matrix(coeffs).det() != 0),
            "pure_binary": all(set(map(str, q.free_symbols)) <= {"x5", "x6"} for q in qs)}


def compute():
    Y = space()
    D, L, J = divisor_polys()
    L2 = L * L
    fan = Y.check_fan()
    ints = {}
    names = ["b", "2", "3", "4"]
    for i, j, k in combinations_with_replacement(range(4), 3):
        v = Y.integrate(J[i] * J[j] * J[k] * L2)
        if v:
            ints["k_" + names[i] + names[j] + names[k]] = int(v)
    c2, c3 = chern(D, L)
    c2J = [int(Y.integrate(c2 * x * L2)) for x in J]
    euler = int(Y.integrate(c3 * L2))
    # c2 = sum_i a_i J_i^2 with diagonal kappa: c2.J_i = 4 a_i
    c2_coeff = [Fraction(v, 4) for v in c2J]
    cube = [int(Y.integrate(D[i] ** 3 * L2)) for i in range(N)]
    c2D = [int(Y.integrate(c2 * D[i] * L2)) for i in range(N)]
    chi_top = [cube[i] + c2D[i] for i in range(N)]
    chi_hol = [Fraction(cube[i], 6) + Fraction(c2D[i], 12) for i in range(N)]
    hX, hodge_div = [], []
    for i in range(N):
        h, raw = cohomology_on_X(Y, column(i))
        assert h is not None
        hX.append(h)
        h10 = h[1]
        h20 = h[0] - 1
        h11 = chi_top[i] - 2 + 4 * h10 - 2 * h20
        hodge_div.append({"h00": 1, "h10": h10, "h20": h20, "h11": h11})
    for i in range(N):  # Riemann-Roch check chi(O_X(D_i)) = D^3/6 + c2.D/12
        assert sum((-1) ** p * hX[i][p] for p in range(4)) == Fraction(cube[i], 6) + Fraction(c2D[i], 12)
    hL, _ = cohomology_on_X(Y, L_CLASS)
    sum_h0 = sum(h[0] for h in hX)
    sum_h1 = sum(h[1] for h in hX)
    h21 = 2 * hL[0] + 4 - (sum_h0 - sum_h1)
    h11 = h21 + euler // 2
    L3 = int(Y.integrate(L ** 5))
    kahler = kahler_data(Y)
    verts = vertex_monomials(Y, L_CLASS)
    even_x5 = all(e[4] % 2 == 0 and min(e) >= 0 for _, e in verts)
    labels = []
    for i in range(N):
        hd = hodge_div[i]
        if hd["h20"] == 0 and hd["h10"] == 0 and cube[i] > 0 and chi_hol[i] == 1 and cube[i] == 4:
            labels.append("dP5")
        elif hd["h20"] == 0 and hd["h10"] == 0:
            labels.append("NdP%d" % (hd["h11"] - 1))
        elif hd["h20"] == 8 and hd["h11"] == 70:
            labels.append("SD1")
        elif hd["h20"] == 1 and hd["h11"] == 24:
            labels.append("SD2")
        else:
            labels.append("other")
    # orientifold
    xs, eq_exps, polys = invariant_member(Y)
    strata = fixed_strata(Y, [eq_exps, eq_exps])
    chi_fix = chi_top[4]
    # Lefschetz: 2 + 2*h11 - (2(h+ - h-) - 2) = chi_fix with sigma* = +1 on H^{1,1}, -1 on H^{3,0}
    diff = (2 + 2 * h11 + 2 - chi_fix) // 2
    h21p = (h21 + diff) // 2
    h21m = h21 - h21p
    assert 2 + 2 * h11 - (2 * (h21p - h21m) - 2) == chi_fix
    slices = {
        "D3": dp5_slice(xs, polys, 3, [2, 4, 8], lambda q: q[0] - q[2]),
        "D4": dp5_slice(xs, polys, 4, [2, 3, 7], lambda q: q[0] - q[3]),
        "D2": dp5_slice(xs, polys, 2, [3, 4, 9], lambda q: q[0] - q[1]),
    }
    restriction = {
        "D3": {str(i + 1): column(i)[0] - column(i)[2] for i in range(N)},
        "D4": {str(i + 1): column(i)[0] - column(i)[3] for i in range(N)},
    }
    out = {
        "fan": fan, "rays": [list(r) for r in Y.rays],
        "intersections_J_basis": ints, "c2_dot_J": c2J,
        "c2_coefficients_on_J_squares": [str(x) for x in c2_coeff], "euler": euler,
        "divisor_cubes": cube, "c2_dot_D": c2D, "chi_top_D": chi_top,
        "chi_hol_D": [str(x) for x in chi_hol],
        "h_OX_Di": hX, "h_OX_L": hL, "sum_h0_Di": sum_h0, "sum_h1_Di": sum_h1,
        "h21": h21, "h11": h11, "L_cubed_on_X": L3, "divisor_hodge": hodge_div,
        "divisor_labels": labels, "kahler": kahler,
        "L_vertex_monomials_even_in_x5": even_x5, "n_invariant_monomials_of_L": len(eq_exps),
        "orientifold": {"fixed_strata_off_D5": strata,
                        "all_strata_empty_on_X": all(s["empty_on_generic_invariant_X"] for s in strata),
                        "o3_count": 0 if all(s["empty_on_generic_invariant_X"] for s in strata) else None,
                        "chi_O7": chi_fix, "D5_cubed": cube[4], "c2_dot_D5": c2D[4],
                        "h11_plus_minus": [h11, 0], "h21_plus_minus": [h21p, h21m],
                        "dim_H3_minus": 2 * h21m + 2},
        "dp5_slices": slices, "line_bundle_restriction_degrees": restriction,
        "x8_exclusion_on_D3": x8_exclusion(xs, polys),
        "source_printed": SOURCE,
    }
    out["comparison"] = {
        "hodge": [h21, h11] == SOURCE["hodge_printed"],
        "euler": euler == SOURCE["euler"],
        "kappa": [ints.get("k_" + n * 3, 0) for n in names] == SOURCE["kappa_diagonal"]
                 and len(ints) == 4,
        "c2": [int(x) for x in c2_coeff] == SOURCE["c2_coefficients"],
        "divisor_types": labels == SOURCE["divisor_types"],
        "D5_cubed": cube[4] == SOURCE["D5_cubed"],
        "chi_O7": chi_fix == SOURCE["chi_O7"],
        "h21_plus_minus": [h21p, h21m] == SOURCE["h21_plus_minus"],
        "kahler_cone_note": "this ambient chamber's nef cone is listed in t-coordinates; the source "
                            "cone is a union over triangulations (its footnote)",
    }
    return out


def main():
    out = compute()
    path = HERE / "outputs" / "geometry_audit.json"
    path.write_text(json.dumps(out, indent=1, sort_keys=True, allow_nan=False) + "\n")
    return out


if __name__ == "__main__":
    res = main()
    print(json.dumps(res["comparison"], indent=1))
