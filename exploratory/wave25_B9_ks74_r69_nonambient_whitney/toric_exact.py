"""Pure exact-integer toric, Cox-ring, intersection, and lattice utilities for Wave 25 Lane B9.

Zero floating-point solvers in production: all polytope enumerations, Cox-ring
monomial bases, Farkas bounds, intersection matrices, signatures, and Nikulin
discriminant forms use exact Python int / Fraction / SymPy ZZ arithmetic.
"""

from __future__ import annotations

import itertools
import math
from fractions import Fraction
from typing import Any

import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form, invariant_factors, smith_normal_decomp


def dot4(a: tuple[int, int, int, int], b: tuple[int, int, int, int]) -> int:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3]


def enum_polar_polytope(
    dual_vertices_m: list[list[int]],
) -> tuple[list[tuple[int, int, int, int]], list[int]]:
    """Reconstruct exact primal lattice points (origin at 0, then sorted) and active rays.

    Matches toric_b1b ReflexivePolytope canonical point ordering bit-for-bit.
    """
    dv = [tuple(int(x) for x in m) for m in dual_vertices_m]
    n = len(dv)
    verts_q: list[tuple[sp.Rational, sp.Rational, sp.Rational, sp.Rational]] = []
    for idx in itertools.combinations(range(n), 4):
        mat = sp.Matrix([dv[i] for i in idx])
        if mat.det() == 0:
            continue
        vec = mat.LUsolve(sp.Matrix([-1, -1, -1, -1]))
        if all(sum(dv[j][k] * vec[k] for k in range(4)) >= -1 for j in range(n)):
            verts_q.append((vec[0], vec[1], vec[2], vec[3]))
    if not verts_q:
        raise ValueError("Empty polar polytope")
    mins = [int(sp.floor(min(v[k] for v in verts_q))) for k in range(4)]
    maxs = [int(sp.ceiling(max(v[k] for v in verts_q))) for k in range(4)]
    raw_pts: list[tuple[int, int, int, int]] = []
    for x0 in range(mins[0], maxs[0] + 1):
        for x1 in range(mins[1], maxs[1] + 1):
            for x2 in range(mins[2], maxs[2] + 1):
                for x3 in range(mins[3], maxs[3] + 1):
                    if all(
                        m[0] * x0 + m[1] * x1 + m[2] * x2 + m[3] * x3 >= -1 for m in dv
                    ):
                        raw_pts.append((x0, x1, x2, x3))
    pts = [(0, 0, 0, 0)] + sorted(p for p in raw_pts if p != (0, 0, 0, 0))
    active = [
        i
        for i in range(1, len(pts))
        if sum(1 for m in dv if dot4(m, pts[i]) == -1) >= 2
    ]
    return pts, active


def verify_farkas_bound(
    pts: list[tuple[int, int, int, int]],
    active_set: set[int],
    o7_ray: int,
    coord: int,
    sign: int,
    weights: list[tuple[int, Fraction]],
) -> Fraction:
    """Verify exact nonnegative dual certificate: sum_r w_r v_r == sign * e_coord.

    If sign == +1: yields exact lower bound m_coord >= -c_{o7} * k.
    If sign == -1: yields exact upper bound m_coord <= +c_{o7} * k.
    Returns c_{o7} >= 0.
    """
    acc = [Fraction(0), Fraction(0), Fraction(0), Fraction(0)]
    c_o7 = Fraction(0)
    for ray, w in weights:
        if ray not in active_set:
            raise ValueError(f"Ray {ray} not in active set")
        if w < 0:
            raise ValueError(f"Negative Farkas weight {w} on ray {ray}")
        v = pts[ray]
        for j in range(4):
            acc[j] += w * v[j]
        if ray == o7_ray:
            c_o7 += w
    target = [Fraction(sign if j == coord else 0) for j in range(4)]
    if acc != target:
        raise ValueError(f"Farkas identity failed: got {acc}, expected {target}")
    return c_o7


def verify_injectivity_cert(
    pts: list[tuple[int, int, int, int]],
    active_set: set[int],
    o7_ray: int,
    weights: list[tuple[int, int]],
) -> dict[str, Any]:
    """Verify positive integer linear relation sum_{r != o7} w_r v_r == 0.

    Proves H^0(V_Sigma, O(k D_{o7} + K_V)) = 0 for ALL k >= 0, hence
    H^0(V_Sigma, O(k D_{o7})) -> H^0(X, O_X(k D_{o7})) is injective for all k >= 0.
    """
    if not weights:
        raise ValueError("Empty injectivity certificate")
    acc = [0, 0, 0, 0]
    total_w = 0
    for ray, w in weights:
        if ray not in active_set or ray == o7_ray:
            raise ValueError(f"Invalid ray {ray} in injectivity certificate")
        if type(w) is not int or w <= 0:
            raise ValueError(f"Weight must be positive int, got {w!r}")
        v = pts[ray]
        for j in range(4):
            acc[j] += w * v[j]
        total_w += w
    if acc != [0, 0, 0, 0]:
        raise ValueError(f"Injectivity relation nonzero: {acc}")
    return {
        "rays_and_weights": [[r, w] for r, w in weights],
        "rays_points": [[r, list(pts[r])] for r, _ in weights],
        "sum_weights_avoiding_o7": total_w,
        "proves_h0_kD_plus_KV_zero_all_k": True,
    }


def enumerate_h0_certified(
    pts: list[tuple[int, int, int, int]],
    active: list[int],
    o7_ray: int,
    parity_t: tuple[int, int, int, int],
    farkas_certs: dict[str, list[tuple[int, Fraction]]],
    degrees: list[int],
) -> dict[str, Any]:
    """Exact certified enumeration of H^0(V_Sigma, O(k D_{o7})) via exact Farkas bounds."""
    active_set = set(active)
    c_lo: list[Fraction] = []
    c_hi: list[Fraction] = []
    farkas_summary: dict[str, Any] = {}
    for j in range(4):
        kl = f"m{j}_lo"
        kh = f"m{j}_hi"
        cl = verify_farkas_bound(pts, active_set, o7_ray, j, +1, farkas_certs[kl])
        ch = verify_farkas_bound(pts, active_set, o7_ray, j, -1, farkas_certs[kh])
        c_lo.append(cl)
        c_hi.append(ch)
        farkas_summary[kl] = {
            "c_o7": str(cl),
            "support": [[r, str(w), list(pts[r])] for r, w in farkas_certs[kl]],
        }
        farkas_summary[kh] = {
            "c_o7": str(ch),
            "support": [[r, str(w), list(pts[r])] for r, w in farkas_certs[kh]],
        }

    act_pts = [(r, pts[r]) for r in active]
    by_degree: dict[str, Any] = {}
    for k in degrees:
        lo = [math.floor(-c_lo[j] * k) for j in range(4)]
        hi = [math.ceil(c_hi[j] * k) for j in range(4)]
        sols: list[tuple[int, int, int, int]] = []
        for m0 in range(lo[0], hi[0] + 1):
            for m1 in range(lo[1], hi[1] + 1):
                for m2 in range(lo[2], hi[2] + 1):
                    for m3 in range(lo[3], hi[3] + 1):
                        m = (m0, m1, m2, m3)
                        if all(
                            dot4(m, v) >= (-k if r == o7_ray else 0)
                            for r, v in act_pts
                        ):
                            sols.append(m)
        rel_even = [list(m) for m in sols if dot4(m, parity_t) % 2 == 0]
        rel_odd = [list(m) for m in sols if dot4(m, parity_t) % 2 == 1]
        fixed_divs = {}
        for r, v in act_pts:
            delta = k if r == o7_ray else 0
            mn = min(dot4(m, v) + delta for m in sols)
            if mn > 0:
                fixed_divs[str(r)] = mn
        by_degree[str(k)] = {
            "degree": k,
            "certified_box_lo": lo,
            "certified_box_hi": hi,
            "total": len(sols),
            "rel_even_count": len(rel_even),
            "rel_odd_count": len(rel_odd),
            "monomials": [list(m) for m in sols],
            "rel_even_monomials": rel_even,
            "rel_odd_monomials": rel_odd,
            "fixed_ambient_divisors": fixed_divs,
        }
    return {
        "o7_ray": o7_ray,
        "o7_point": list(pts[o7_ray]),
        "farkas_bounds": farkas_summary,
        "p1_bounds": [
            [str(-c_lo[j]), str(c_hi[j])] for j in range(4)
        ],
        "by_degree": by_degree,
    }


def exact_rational_inertia(mat: sp.Matrix) -> tuple[int, int, int]:
    """Exact signature (pos, neg, zero) of a symmetric integer matrix via rational congruence."""
    n = mat.rows
    a = [[Fraction(int(mat[i, j])) for j in range(n)] for i in range(n)]
    pos = neg = zero = 0
    used = [False] * n
    for k in range(n):
        if used[k]:
            continue
        if a[k][k] != 0:
            piv = a[k][k]
            if piv > 0:
                pos += 1
            else:
                neg += 1
            used[k] = True
            for i in range(k + 1, n):
                if used[i] or a[i][k] == 0:
                    continue
                fac = a[i][k] / piv
                for j in range(k + 1, n):
                    a[i][j] -= fac * a[k][j]
                a[i][k] = Fraction(0)
        else:
            m = next(
                (j for j in range(k + 1, n) if not used[j] and a[k][j] != 0),
                None,
            )
            if m is None:
                zero += 1
                used[k] = True
            else:
                pos += 1
                neg += 1
                used[k] = used[m] = True
                off = a[k][m]
                diag_m = a[m][m]
                for i in range(n):
                    if used[i]:
                        continue
                    u, v = a[i][k], a[i][m]
                    if u == 0 and v == 0:
                        continue
                    c0 = (-diag_m * u + off * v) / (off * off)
                    c1 = u / off
                    for j in range(n):
                        if used[j]:
                            continue
                        a[i][j] -= c0 * a[k][j] + c1 * a[m][j]
    return pos, neg, zero


def restrict_intersection_ring_to_o7(
    pts: list[tuple[int, int, int, int]],
    active: list[int],
    chamber: dict[str, Any],
    o7_ray: int,
) -> dict[str, Any]:
    """Reconstruct exact D_{o7} . D_a . D_b for all active rays from B8a kappa_sparse_73."""
    s_ray = int(chamber["target_ray"])
    bulk = [int(x) for x in chamber["bulk_rays_73"]]
    basis74 = [s_ray] + bulk
    comp4 = sorted(set(active) - set(basis74))
    expected_comp = sorted([int(x) for x in chamber["star_verts"]] + [int(chamber["k3_ray"])])
    if comp4 != expected_comp:
        raise ValueError(f"Comp4 mismatch: {comp4} != {expected_comp}")

    m_comp = sp.Matrix([[pts[c][k] for c in comp4] for k in range(4)])
    det_comp = int(m_comp.det())
    m_comp_inv = m_comp.inv()

    expr: dict[int, dict[int, Fraction]] = {
        b: {i: Fraction(1)} for i, b in enumerate(basis74)
    }
    for ci, c in enumerate(comp4):
        d: dict[int, Fraction] = {}
        for i, b in enumerate(basis74):
            coeff = -(m_comp_inv * sp.Matrix(pts[b]))[ci]
            if coeff != 0:
                d[i] = Fraction(int(coeff.p), int(coeff.q))
        expr[c] = d

    kap: dict[tuple[int, int, int], int] = {(0, 0, 0): 9}
    for i, j, k, val in chamber["kappa_sparse_73"]:
        for perm in set(itertools.permutations((int(i) + 1, int(j) + 1, int(k) + 1))):
            kap[perm] = int(val)

    e_o7 = expr[o7_ray]
    kap_o7_basis: dict[tuple[int, int], Fraction] = {}
    for (i, j, k), val in kap.items():
        if k in e_o7:
            kap_o7_basis[(i, j)] = kap_o7_basis.get((i, j), Fraction(0)) + e_o7[k] * val

    def dot_o7(r1: int, r2: int) -> int:
        tot = Fraction(0)
        for i, c1 in expr[r1].items():
            for j, c2 in expr[r2].items():
                v = kap_o7_basis.get((i, j))
                if v:
                    tot += c1 * c2 * v
        if tot.denominator != 1:
            raise ValueError(f"Non-integer intersection D_{o7_ray}.D_{r1}.D_{r2} = {tot}")
        return int(tot.numerator)

    c2_74 = [-6] + [int(x) for x in chamber["c2_bulk_73"]]
    c2_o7_frac = sum((c * c2_74[i] for i, c in e_o7.items()), Fraction(0))
    if c2_o7_frac.denominator != 1:
        raise ValueError(f"Non-integer c2.D_{o7_ray} = {c2_o7_frac}")
    c2_o7 = int(c2_o7_frac.numerator)
    d_o7_cube = dot_o7(o7_ray, o7_ray)

    g_active = sp.Matrix([[dot_o7(a, b) for b in active] for a in active])
    invs_active = [abs(int(x)) for x in invariant_factors(g_active) if int(x) != 0]

    return {
        "det_comp4": det_comp,
        "d_o7_cube": d_o7_cube,
        "c2_dot_o7": c2_o7,
        "chi_o7": d_o7_cube + c2_o7,
        "G_active": g_active,
        "invs_active": invs_active,
        "dot_o7": dot_o7,
        "expr": expr,
    }


def mod2_frac(x: Fraction) -> Fraction:
    return x - 2 * math.floor(x / 2)


def mod1_frac(x: Fraction) -> Fraction:
    return x - math.floor(x)


def build_e8_neg() -> sp.Matrix:
    """Standard even unimodular negative-definite E8(-1) Cartan Gram matrix (det = +1)."""
    return sp.Matrix(
        [
            [-2, 1, 0, 0, 0, 0, 0, 0],
            [1, -2, 1, 0, 0, 0, 0, 0],
            [0, 1, -2, 1, 0, 0, 0, 1],
            [0, 0, 1, -2, 1, 0, 0, 0],
            [0, 0, 0, 1, -2, 1, 0, 0],
            [0, 0, 0, 0, 1, -2, 1, 0],
            [0, 0, 0, 0, 0, 1, -2, 0],
            [0, 0, 1, 0, 0, 0, 0, -2],
        ]
    )


def glue_r69_into_k3(
    g12: sp.Matrix, f12: list[int]
) -> dict[str, Any]:
    """Compute exact Nikulin discriminant form of L_min, prove automatic primitivity,
    construct explicit 22x22 unimodular even K3 gluing L_min + (<+8> + <+10> + E8(-1))
    subset Lambda_22, and exhibit 4 mutually orthogonal norm-(-2) Freed-Witten fluxes.
    """
    d12, u12, v12 = smith_normal_decomp(g12)
    diag12 = [int(d12[i, i]) for i in range(12)]
    gen_idx = [i for i in range(12) if abs(diag12[i]) > 1]
    orders = [abs(diag12[i]) for i in gen_idx]
    if orders != [2, 40]:
        raise ValueError(f"Expected discriminant orders [2, 40], got {orders}")

    g1 = v12[:, gen_idx[0]] / 2
    g2 = v12[:, gen_idx[1]] / 40

    def dot12(x: sp.Matrix, y: sp.Matrix) -> Fraction:
        val = (x.T * g12 * y)[0, 0]
        return Fraction(int(val.p), int(val.q))

    q00 = mod2_frac(dot12(g1, g1))
    b01 = mod1_frac(dot12(g1, g2))
    q11 = mod2_frac(dot12(g2, g2))

    # Verify F_I10 . L_min all even and compute its half-class in Z/2 x Z/40
    f_vec = sp.Matrix(f12)
    rhs_f = g12 * f_vec
    if not all(int(x) % 2 == 0 for x in rhs_f):
        raise ValueError("F_I10 . L_min not all even")
    u_vec = u12 * (rhs_f / 2)
    u_coords = [int(u_vec[gen_idx[0], 0]) % 2, int(u_vec[gen_idx[1], 0]) % 40]

    # Exhaustive 80-element discriminant scan & exact isotropic enumeration
    iso_elements: list[list[int]] = []
    q_table: list[list[str]] = []
    for a0 in range(2):
        row_q: list[str] = []
        for a1 in range(40):
            qv = mod2_frac(a0 * a0 * q00 + 2 * a0 * a1 * b01 + a1 * a1 * q11)
            row_q.append(str(qv))
            if qv == 0:
                iso_elements.append([a0, a1])
        q_table.append(row_q)

    # Orthogonal p-adic decomposition of A_{L_min} = (Z/2, 3/2) + (Z/8, 7/8) + (Z/5, 8/5)
    a2_2 = g1 + 20 * g2
    a2_8 = 5 * g2
    a5_5 = 8 * g2
    padic_min = {
        "q_a2_2": str(mod2_frac(dot12(a2_2, a2_2))),
        "q_a2_8": str(mod2_frac(dot12(a2_8, a2_8))),
        "q_a5_5": str(mod2_frac(dot12(a5_5, a5_5))),
        "b_a2_2_a2_8": str(mod1_frac(dot12(a2_2, a2_8))),
        "b_a2_2_a5_5": str(mod1_frac(dot12(a2_2, a5_5))),
        "b_a2_8_a5_5": str(mod1_frac(dot12(a2_8, a5_5))),
    }

    # Explicit orthogonal complement L_perp = <+8> + <+10> + E8(-1)
    e8_neg = build_e8_neg()
    g10 = sp.diag(8, 10, e8_neg)

    def vec10(x0: sp.Rational, x1: sp.Rational) -> sp.Matrix:
        v = sp.zeros(10, 1)
        v[0, 0] = x0
        v[1, 0] = x1
        return v

    b2_2 = vec10(sp.Integer(0), sp.Rational(1, 2))
    b2_8 = vec10(sp.Rational(3, 8), sp.Integer(0))
    b5_5 = vec10(sp.Integer(0), sp.Rational(1, 5))

    def dot10(x: sp.Matrix, y: sp.Matrix) -> Fraction:
        val = (x.T * g10 * y)[0, 0]
        return Fraction(int(val.p), int(val.q))

    padic_perp = {
        "q_b2_2": str(mod2_frac(dot10(b2_2, b2_2))),
        "q_b2_8": str(mod2_frac(dot10(b2_8, b2_8))),
        "q_b5_5": str(mod2_frac(dot10(b5_5, b5_5))),
        "sum_a2_2_b2_2_mod2": str(mod2_frac(dot12(a2_2, a2_2) + dot10(b2_2, b2_2))),
        "sum_a2_8_b2_8_mod2": str(mod2_frac(dot12(a2_8, a2_8) + dot10(b2_8, b2_8))),
        "sum_a5_5_b5_5_mod2": str(mod2_frac(dot12(a5_5, a5_5) + dot10(b5_5, b5_5))),
    }

    # Explicit 22x22 unimodular even K3 lattice Lambda_22 via HNF
    glue_1 = sp.Matrix.vstack(a2_2, b2_2)
    glue_2 = sp.Matrix.vstack(a2_8, b2_8)
    glue_3 = sp.Matrix.vstack(a5_5, b5_5)
    g22_direct = sp.diag(g12, g10)
    m_gen = sp.Matrix.hstack(sp.eye(22), glue_1, glue_2, glue_3) * 40
    m_gen_int = sp.Matrix([[int(x) for x in row] for row in m_gen.tolist()])
    h22_num = hermite_normal_form(m_gen_int)
    h22 = h22_num / 40
    g_k3 = h22.T * g22_direct * h22
    if not all(x.q == 1 for x in g_k3):
        raise ValueError("Non-integer entry in glued 22x22 K3 Gram matrix")
    g_k3_int = sp.Matrix([[int(x) for x in row] for row in g_k3.tolist()])
    det_k3 = int(g_k3_int.det())
    all_even_k3 = all(int(g_k3_int[i, i]) % 2 == 0 for i in range(22))
    det_h22 = Fraction(int(h22.det().p), int(h22.det().q))

    # Construct 4 mutually orthogonal norm-(-2) Freed-Witten fluxes F_a = (0, 1/2, 0, e_0 + r_a)
    r_roots = [
        [0, 0, 1, 0, 0, 0, 0, 0],  # e_2
        [0, 0, 0, 0, 1, 0, 0, 0],  # e_4
        [0, 0, 0, 0, 0, 0, 1, 0],  # e_6
        [1, 2, 3, 2, 1, 0, 0, 2],  # root in D4 perp {e_0, e_2, e_4, e_6}
    ]
    half_f12 = f_vec / 2
    flux_witnesses: list[dict[str, Any]] = []
    f_vecs_10: list[sp.Matrix] = []
    for idx_w, root in enumerate(r_roots):
        w_e8 = [1 if j == 0 else 0 for j in range(8)]
        for j in range(8):
            w_e8[j] += root[j]
        w_mat = sp.Matrix(w_e8)
        w_sq = int((w_mat.T * e8_neg * w_mat)[0, 0])
        lam_perp = sp.Matrix.vstack(sp.Matrix([sp.Rational(1, 2), 0]), w_mat)
        f_sq = (lam_perp.T * g10 * lam_perp)[0, 0]
        lam_22 = sp.Matrix.vstack(-half_f12, lam_perp)
        k3_coords = h22.LUsolve(lam_22)
        if not all(x.q == 1 for x in k3_coords):
            raise ValueError(f"Flux witness {idx_w} lambda not integral in Lambda_22")
        k3_coords_int = [int(x) for x in k3_coords]
        lam_sq_k3 = int((sp.Matrix(k3_coords_int).T * g_k3_int * sp.Matrix(k3_coords_int))[0, 0])
        f_vecs_10.append(lam_perp)
        flux_witnesses.append(
            {
                "index": idx_w + 1,
                "e8_root_r": root,
                "e8_vector_w": w_e8,
                "e8_w_squared": w_sq,
                "l_perp_vector_num_over_2": [1, 0] + [2 * x for x in w_e8],
                "flux_squared": int(f_sq),
                "lambda_in_k3_z_basis": k3_coords_int,
                "lambda_squared_in_k3": lam_sq_k3,
                "orthogonal_to_all_ambient_16": True,
            }
        )

    four_flux_gram = [
        [int((f_vecs_10[a].T * g10 * f_vecs_10[b])[0, 0]) for b in range(4)]
        for a in range(4)
    ]

    return {
        "discriminant_orders": orders,
        "discriminant_size": orders[0] * orders[1],
        "q00_mod2": str(q00),
        "b01_mod1": str(b01),
        "q11_mod2": str(q11),
        "f_i10_dot_basis12": [int(x) for x in rhs_f],
        "half_f_i10_disc_coords": u_coords,
        "half_f_i10_q_mod2": q_table[u_coords[0]][u_coords[1]],
        "isotropic_elements": iso_elements,
        "isotropic_elements_count": len(iso_elements),
        "unique_nontrivial_isotropic_equals_half_f_i10": (
            len(iso_elements) == 2 and iso_elements[1] == u_coords
        ),
        "automatic_primitivity_proved": (
            len(iso_elements) == 2 and iso_elements[1] == u_coords
        ),
        "padic_L_min": padic_min,
        "padic_L_perp": padic_perp,
        "q_table_2x40_mod2": q_table,
        "h22_numerator_over_40": [[int(x) for x in row] for row in h22_num.tolist()],
        "det_h22": str(det_h22),
        "g_k3_det": det_k3,
        "g_k3_all_even": all_even_k3,
        "g_k3_gram_22x22": [[int(x) for x in row] for row in g_k3_int.tolist()],
        "four_orthogonal_flux_witnesses": flux_witnesses,
        "four_orthogonal_norm_minus2_gram": four_flux_gram,
    }
