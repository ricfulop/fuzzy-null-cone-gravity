"""Exact audit of all four narrow non-minimal C04 edge-case families (Tests A, B, C, D).

Strictly single-threaded exact rational / integer enumeration with zero float uncertainty
in any boundary or selection-rule verdict.
"""
from fractions import Fraction
from itertools import combinations, product
import math
import sympy as sp

from c04_geometry import (
    F2_RAYS,
    MONOMIALS,
    Y31_Q2,
    Y31_Q3,
    build_3d_f5_fan,
    dot,
    frac_str,
    method1_symbolic_height_matrix,
    _curve_charges,
    _node_support,
    _orthogonalize_fan_generator,
)

# Canonical surviving C04 representations from first-principles geometry (c04_geometry.py):
# All SM gauge-invariant fields listed with exact (Y, q') from c04_geometry.
CANONICAL_C04_SPECTRUM = {
    "Q": {"rep": "(3,2)", "Y": Fraction(1, 6), "qp": Fraction(-1, 3), "curves": [("col_E1_F2s_y2", Fraction(-1, 3), True)]},
    "uc": {"rep": "(3bar,1)", "Y": Fraction(-2, 3), "qp": Fraction(-2, 3), "curves": [("f1", Fraction(-2, 3), True)]},
    "dc": {
        "rep": "(3bar,1)",
        "Y": Fraction(1, 3),
        "curves": [
            ("dc_A_f2", Fraction(1, 3), True),
            ("dc_B_f0", Fraction(-2, 3), True),
        ],
    },
    "L": {
        "rep": "(1,2)",
        "Y": Fraction(-1, 2),
        "curves": [
            ("L0_e0bar", Fraction(-1), True),
            ("L1_e1bar", Fraction(0), True),
        ],
    },
    "ec": {
        "rep": "(1,1)",
        "Y": Fraction(1),
        "curves": [
            ("ec0_horiz", Fraction(0), True),       # generically present
            ("ec1_vert_tuned", Fraction(1), False), # generically empty unless constants tuned; allowed conservatively!
        ],
    },
    "Hu": {
        "rep": "(1,2)",
        "Y": Fraction(1, 2),
        "curves": [
            ("Hu_e0", Fraction(1), True),
            ("Hu_e1", Fraction(0), True),
        ],
    },
    "Hd": {
        "rep": "(1,2)",
        "Y": Fraction(-1, 2),
        "curves": [
            ("Hd_e0bar", Fraction(-1), True),
            ("Hd_e1bar", Fraction(0), True),
        ],
    },
}


# ==============================================================================
# Exact 3-variable Polyhedron Solver (Vertices + Extreme Recession Rays)
# ==============================================================================
def coefficient_rows(q2, q3, removed=()):
    """Coefficient volume inequalities d_j >= 0 in variables (vK, v7, v9) at vW2=vW3=1."""
    removed_set = set(removed)
    out = {}
    for j, (mx, my) in sorted(MONOMIALS.items()):
        if j in removed_set:
            continue
        c = min(mx * a + my * b for a, b in q2) + min(mx * a + my * b for a, b in q3)
        # d_j = (1 + mx + my)*vK - my*v7 - mx*v9 + c >= 0
        out[j] = (sp.Integer(1 + mx + my), sp.Integer(-my), sp.Integer(-mx), sp.Integer(c))
    return out


def solve_exact_lp_3d(rows, obj_vec):
    """Minimize obj_vec . (vK, v7, v9, 1) over exact 3D polyhedron rows * [v, 1] >= 0.

    Enumerates ALL finite vertices AND ALL extreme rays of the recession cone {A*d >= 0}.
    Returns boundedness, minimum value, minimizing vertices, and Farkas-like ray signs.
    """
    verts = set()
    for sel in combinations(rows, 3):
        mat = sp.Matrix([[r[0], r[1], r[2]] for r in sel])
        if mat.det() != 0:
            v = tuple(mat.inv() * sp.Matrix([-r[3] for r in sel]))
            if all(r[0] * v[0] + r[1] * v[1] + r[2] * v[2] + r[3] >= 0 for r in rows):
                verts.add(tuple(sp.Rational(x) for x in v))
    verts = sorted(verts)

    # Enumerate extreme rays of the homogeneous cone A * d >= 0 in R^3
    rays = set()
    for a, b in combinations(rows, 2):
        va = sp.Matrix([a[0], a[1], a[2]])
        vb = sp.Matrix([b[0], b[1], b[2]])
        cross = va.cross(vb)
        if cross == sp.Matrix([0, 0, 0]):
            continue
        for sign in (1, -1):
            d = [sign * sp.Integer(x) for x in cross]
            g = sp.igcd(*[abs(x) for x in d])
            d = tuple(x // g for x in d)
            if all(r[0] * d[0] + r[1] * d[1] + r[2] * d[2] >= 0 for r in rows):
                rays.add(d)
    rays = sorted(rays)

    if not verts:
        return {"feasible": False, "bounded": True, "vertices": [], "rays": rays, "min_val": None}

    unbounded_rays = [d for d in rays if obj_vec[0] * d[0] + obj_vec[1] * d[1] + obj_vec[2] * d[2] < 0]
    if unbounded_rays:
        return {
            "feasible": True,
            "bounded": False,
            "vertices": verts,
            "rays": rays,
            "unbounded_rays": unbounded_rays,
            "min_val": None,
        }

    vals = [(sp.Rational(obj_vec[0] * v[0] + obj_vec[1] * v[1] + obj_vec[2] * v[2] + obj_vec[3]), v) for v in verts]
    min_val = min(val for val, _ in vals)
    min_verts = [v for val, v in vals if val == min_val]
    return {
        "feasible": True,
        "bounded": True,
        "vertices": verts,
        "rays": rays,
        "unbounded_rays": [],
        "min_val": min_val,
        "min_vertices": min_verts,
    }


# ==============================================================================
# TEST A: Non-Inherited Hypercharge Y_mix = alpha * sigma_Y + beta * sigma_2
# ==============================================================================
def run_test_a():
    """Enumerate all SM-viable hypercharge embeddings in C04's rank-2 U(1)^2 and check tree unification."""
    m1 = method1_symbolic_height_matrix()
    K, S7, S9, W2, W3 = m1["symbols"]
    B_sym = m1["full"]

    # Signed triplet/antitriplet surviving curves (Y, q')
    su3_candidates = [
        ("f1_conj(-2/3,-2/3)", sp.Rational(-2, 3), sp.Rational(-2, 3)),
        ("f1(+2/3,+2/3)", sp.Rational(2, 3), sp.Rational(2, 3)),
        ("f2(+1/3,+1/3)", sp.Rational(1, 3), sp.Rational(1, 3)),
        ("f2_conj(-1/3,-1/3)", sp.Rational(-1, 3), sp.Rational(-1, 3)),
        ("f0_conj(+1/3,-2/3)", sp.Rational(1, 3), sp.Rational(-2, 3)),
        ("f0(-1/3,+2/3)", sp.Rational(-1, 3), sp.Rational(2, 3)),
    ]
    # Note: Q = (+1/6, -1/3) fixed up to overall sign of Y_mix => alpha/6 - beta/3 = 1/6 => alpha = 1 + 2*beta
    # Enumerate ALL ordered pairs (uc_curve, dc_curve) yielding Y_mix(uc) = -2/3 and Y_mix(dc) = +1/3
    solutions = {}
    for (u_name, uY, uqp), (d_name, dY, dqp) in product(su3_candidates, su3_candidates):
        if u_name == d_name:
            continue
        # Solve: alpha*(1/6) + beta*(-1/3) = 1/6; alpha*uY + beta*uqp = -2/3; alpha*dY + beta*dqp = +1/3
        A_mat = sp.Matrix([[sp.Rational(1, 6), sp.Rational(-1, 3)], [uY, uqp]])
        if A_mat.det() == 0:
            continue
        alpha, beta = [sp.Rational(x) for x in (A_mat.inv() * sp.Matrix([sp.Rational(1, 6), sp.Rational(-2, 3)]))]
        if alpha * dY + beta * dqp != sp.Rational(1, 3):
            continue
        key = (alpha, beta)
        solutions.setdefault(key, []).append((u_name, d_name))

    # Surviving doublets and singlets (by |Y_mix|)
    doublets = [
        ("e0(1/2,1)", sp.Rational(1, 2), sp.Rational(1)),
        ("e1(1/2,0)", sp.Rational(1, 2), sp.Rational(0)),
    ]
    singlets = [
        ("horiz_generic(1,0)", sp.Rational(1), sp.Rational(0)),
        ("vert_tuned(1,1)", sp.Rational(1), sp.Rational(1)),
        ("bilinear_generic(0,1)", sp.Rational(0), sp.Rational(1)),
    ]

    c04_rows = list(coefficient_rows(Y31_Q2, Y31_Q3, removed=(8,)).values())

    records = []
    sm_viable_noninherited_survivors = []
    for (alpha, beta), curve_pairs in sorted(solutions.items()):
        b_expr = sp.expand(
            alpha**2 * B_sym[0, 0] + 2 * alpha * beta * B_sym[0, 1] + beta**2 * B_sym[1, 1]
        )
        # Coefficient vector in (vK, v7, v9, constant) at vW2 = vW3 = 1
        b_at_w1 = sp.expand(b_expr.subs({W2: 1, W3: 1}))
        obj = (
            sp.Rational(b_at_w1.coeff(K)),
            sp.Rational(b_at_w1.coeff(S7)),
            sp.Rational(b_at_w1.coeff(S9)),
            sp.Rational(b_at_w1.subs({K: 0, S7: 0, S9: 0})),
        )
        lp = solve_exact_lp_3d(c04_rows, obj)
        min_ratio = sp.Rational(6, 5) * lp["min_val"] if lp["bounded"] and lp["min_val"] is not None else None

        dub_vals = [(n, alpha * y + beta * qp) for n, y, qp in doublets]
        has_doublet = any(abs(val) == sp.Rational(1, 2) for _, val in dub_vals)
        sing_vals = [(n, alpha * y + beta * qp) for n, y, qp in singlets]
        has_singlet_ec = any(abs(val) == 1 for _, val in sing_vals)
        has_generic_singlet_ec = any(abs(val) == 1 for n, val in sing_vals if "tuned" not in n)

        is_inherited = (alpha == 1 and beta == 0)
        unifies = (min_ratio is not None and min_ratio <= sp.Rational(21, 20))  # within 5% or <=1
        sm_viable = has_doublet and has_singlet_ec

        rec = {
            "alpha": frac_str(alpha),
            "beta": frac_str(beta),
            "inherited": is_inherited,
            "uc_dc_pairs": curve_pairs,
            "b_class": str(b_expr),
            "doublet_Y_mix": {n: frac_str(v) for n, v in dub_vals},
            "singlet_Y_mix": {n: frac_str(v) for n, v in sing_vals},
            "has_doublet_pm_half": has_doublet,
            "has_singlet_pm_1": has_singlet_ec,
            "has_generic_singlet_pm_1": has_generic_singlet_ec,
            "sm_viable": sm_viable,
            "lp_bounded": lp["bounded"],
            "min_v_b": frac_str(lp["min_val"]) if lp["min_val"] is not None else None,
            "min_alpha1_inv_over_alpha2_inv": frac_str(min_ratio) if min_ratio is not None else None,
            "min_vertices": [[frac_str(x) for x in v] for v in lp.get("min_vertices", [])],
            "n_recession_rays": len(lp["rays"]),
        }
        records.append(rec)
        if sm_viable and not is_inherited and unifies:
            sm_viable_noninherited_survivors.append(rec)

    # Also compute unconstrained quadratic minimum along alpha = 1 + 2*beta at canonical apex (vK,v7,v9)=(1,2,0)
    beta_s = sp.Symbol("beta")
    alpha_s = 1 + 2 * beta_s
    B_can = sp.Matrix([[sp.Rational(5, 6), sp.Rational(1, 3)], [sp.Rational(1, 3), sp.Rational(4, 3)]])
    q_line = sp.expand(alpha_s**2 * B_can[0, 0] + 2 * alpha_s * beta_s * B_can[0, 1] + beta_s**2 * B_can[1, 1])
    beta_star = sp.solve(sp.diff(q_line, beta_s), beta_s)[0]
    b_star = sp.Rational(q_line.subs(beta_s, beta_star))
    alpha_star = sp.Rational(1 + 2 * beta_star)
    # Check what u^c, d^c charges occur at (alpha_star, beta_star)
    su3_at_star = {n: frac_str(alpha_star * y + beta_star * qp) for n, y, qp in su3_candidates}

    return {
        "candidates": records,
        "non_inherited_sm_unifying_survivors": sm_viable_noninherited_survivors,
        "quadratic_min_along_Q_line": {
            "b_poly_at_C04_apex": str(q_line),
            "beta_min": frac_str(beta_star),
            "alpha_min": frac_str(alpha_star),
            "min_v_b": frac_str(b_star),
            "min_ratio": frac_str(sp.Rational(6, 5) * b_star),
            "su3_Y_mix_at_min": su3_at_star,
            "why_not_SM": "At (alpha, beta) = (1/3, -1/3), Y_mix vanishes on f1 and equals +/- 1/3 on all remaining triplets (no Y_mix = -2/3 up-antiquark exists).",
        },
        "test_a_closed": len(sm_viable_noninherited_survivors) == 0,
    }


# ==============================================================================
# Helpers for Tests B & C: Operator Charges & 4D Anomalies on Canonical C04
# ==============================================================================
def _active_charges_from_counts(counts_and_charges):
    """Return list of distinct charges whose count >= 1 (for single fields)."""
    return [chg for cnt, chg in counts_and_charges if cnt >= 1]


def _pair_charges_from_counts(counts_and_charges):
    """Return list of distinct charges for antisymmetric pairs (same curve needs count >= 2!)."""
    out = set()
    items = [(cnt, chg) for cnt, chg in counts_and_charges if cnt >= 1]
    for i, (ci, qi) in enumerate(items):
        if ci >= 2:
            out.add(qi + qi)
        for j in range(i + 1, len(items)):
            out.add(qi + items[j][1])
    return sorted(out)


def _compute_4d_anomalies(nA, nB, m0, m1, k0, k1, hu_set, hd_set):
    """Compute 4D mixed and cubic U(1)' anomaly coefficients up to normalization constants.

    Note: 4D anomalies depend on exact vector-like multiplicities too; for minimal chiral +
    selected Higgs doublets (no extra exotics assumed), compute A_{SU3^2 U1'}, A_{SU2^2 U1'},
    A_{Y^2 U1'}, A_{Y U1'^2}, A_{U1'^3}.
    SU(3): 2*Q (count 3) + 1*uc (count 3) + 1*dc_A (nA) + 1*dc_B (nB)
    SU(2): 3*Q (count 3) + 1*L_0 (m0) + 1*L_1 (m1) + Higgses
    """
    # Multiplicities with charges (rep_dim_for_Y_U1, n_gen, Y, qp):
    # Q: 6 states, uc: 3, dc: 3, L: 2, ec: 1, H: 2 each
    f_Q = Fraction(-1, 3)
    f_uc = Fraction(-2, 3)
    f_dcA, f_dcB = Fraction(1, 3), Fraction(-2, 3)
    f_L0, f_L1 = Fraction(-1), Fraction(0)
    f_ec0, f_ec1 = Fraction(0), Fraction(1)

    su3 = 3 * (2 * f_Q) + 3 * f_uc + nA * f_dcA + nB * f_dcB
    su2 = 3 * (3 * f_Q) + m0 * f_L0 + m1 * f_L1 + sum(hu_set) + sum(hd_set)

    all_fermions = [
        (3 * 6, Fraction(1, 6), f_Q),
        (3 * 3, Fraction(-2, 3), f_uc),
        (nA * 3, Fraction(1, 3), f_dcA),
        (nB * 3, Fraction(1, 3), f_dcB),
        (m0 * 2, Fraction(-1, 2), f_L0),
        (m1 * 2, Fraction(-1, 2), f_L1),
        (k0 * 1, Fraction(1), f_ec0),
        (k1 * 1, Fraction(1), f_ec1),
    ]
    for hq in hu_set:
        all_fermions.append((2, Fraction(1, 2), hq))
    for hq in hd_set:
        all_fermions.append((2, Fraction(-1, 2), hq))

    a_YYp = sum(mult * (y**2) * qp for mult, y, qp in all_fermions)
    a_Ypp = sum(mult * y * (qp**2) for mult, y, qp in all_fermions)
    a_ppp = sum(mult * (qp**3) for mult, y, qp in all_fermions)
    a_grav = sum(mult * qp for mult, _, qp in all_fermions)
    return {
        "SU3_SU3_Up": frac_str(su3),
        "SU2_SU2_Up": frac_str(su2),
        "Y_Y_Up": frac_str(a_YYp),
        "Y_Up_Up": frac_str(a_Ypp),
        "Up_3": frac_str(a_ppp),
        "grav_Up_charged_only": frac_str(a_grav),
    }


def _operator_charges_for_config(nA, nB, m0, m1, k0, k1, hu_set, hd_set):
    """Exact integer q' charges for all active Yukawa, mu, and dim-4 RPV operators."""
    q_Q = Fraction(-1, 3)
    q_uc = Fraction(-2, 3)
    dc_list = [(nA, Fraction(1, 3)), (nB, Fraction(-2, 3))]
    L_list = [(m0, Fraction(-1)), (m1, Fraction(0))]
    ec_list = [(k0, Fraction(0)), (k1, Fraction(1))]

    dc_active = _active_charges_from_counts(dc_list)
    L_active = _active_charges_from_counts(L_list)
    ec_active = _active_charges_from_counts(ec_list)
    dc_pairs = _pair_charges_from_counts(dc_list)
    L_pairs = _pair_charges_from_counts(L_list)

    # All gauge-invariant operators MUST have integer q'! Verify and convert to int:
    def to_int_set(vals):
        out = set()
        for v in vals:
            assert v.denominator == 1, f"Non-integral operator charge {v}"
            out.add(int(v))
        return sorted(out)

    # Active family-by-family charges for Yukawas (each active curve MUST be accounted for in full Yukawa test)
    up_per_curve = [int(q_Q + q_uc + hu) for hu in hu_set]  # all 3 up families on same Q, uc
    down_charges_by_dc_curve = {
        dc_q: sorted({int(q_Q + dc_q + hd) for hd in hd_set})
        for cnt, dc_q in dc_list if cnt >= 1
    }
    lep_charges_by_L_ec_pair = {
        (lq, eq): sorted({int(lq + eq + hd) for hd in hd_set})
        for lq in L_active for eq in ec_active
    }

    mu_chgs = to_int_set([hu + hd for hu in hu_set for hd in hd_set])
    lqd_chgs = to_int_set([lq + q_Q + dq for lq in L_active for dq in dc_active])
    lle_chgs = to_int_set([ll + eq for ll in L_pairs for eq in ec_active])
    udd_chgs = to_int_set([q_uc + dd for dd in dc_pairs])

    return {
        "up": sorted(set(up_per_curve)),
        "down_all": sorted({v for vs in down_charges_by_dc_curve.values() for v in vs}),
        "down_by_dc": down_charges_by_dc_curve,
        "lep_all": sorted({v for vs in lep_charges_by_L_ec_pair.values() for v in vs}),
        "lep_by_L_ec": lep_charges_by_L_ec_pair,
        "mu": mu_chgs,
        "LQD": lqd_chgs,
        "LLE": lle_chgs,
        "UDD": udd_chgs,
    }


# ==============================================================================
# TEST B: All Z_N (N=2..24, inf), Splits, Multi-Higgs, With/Without Bare mu
# ==============================================================================
def run_test_b():
    """Exhaustively enumerate Z_N, split-curve distributions, multi-Higgs sets, and bare mu."""
    hu_options = [(Fraction(1),), (Fraction(0),), (Fraction(0), Fraction(1))]
    hd_options = [(Fraction(-1),), (Fraction(0),), (Fraction(-1), Fraction(0))]
    n_values = list(range(2, 25)) + [None]  # None represents continuous U(1)'

    def vanishes_mod(val, N):
        return (val == 0) if N is None else (val % N == 0)

    total_checked = 0
    full_tree_udd_free = []
    full_tree_lqd_free = []
    full_tree_strict_mp = []
    partial_tree_udd_free = []
    partial_tree_strict_mp = []

    for nA in range(4):
        nB = 3 - nA
        for m0 in range(4):
            m1 = 3 - m0
            for k0 in range(4):
                k1 = 3 - k0
                for hu_set in hu_options:
                    for hd_set in hd_options:
                        ops = _operator_charges_for_config(nA, nB, m0, m1, k0, k1, hu_set, hd_set)
                        for N in n_values:
                            total_checked += 1
                            # Check tree-level Yukawa coverage:
                            up_ok = any(vanishes_mod(q, N) for q in ops["up"])
                            # Full 3-gen down: EVERY active dc curve has at least one hd allowing its Yukawa
                            down_full = all(
                                any(vanishes_mod(q, N) for q in qlist)
                                for qlist in ops["down_by_dc"].values()
                            )
                            down_partial = any(
                                any(vanishes_mod(q, N) for q in qlist)
                                for qlist in ops["down_by_dc"].values()
                            )
                            # Full 3-gen lep: EVERY active L curve can pair with SOME active ec curve,
                            # AND EVERY active ec curve can pair with SOME active L curve (rank-3 possible!)
                            L_active = [q for cnt, q in ((m0, Fraction(-1)), (m1, Fraction(0))) if cnt >= 1]
                            ec_active = [q for cnt, q in ((k0, Fraction(0)), (k1, Fraction(1))) if cnt >= 1]
                            lep_full = (
                                all(
                                    any(vanishes_mod(q, N) for eq in ec_active for q in ops["lep_by_L_ec"][(lq, eq)])
                                    for lq in L_active
                                )
                                and all(
                                    any(vanishes_mod(q, N) for lq in L_active for q in ops["lep_by_L_ec"][(lq, eq)])
                                    for eq in ec_active
                                )
                            )
                            lep_partial = any(vanishes_mod(q, N) for q in ops["lep_all"])

                            udd_forb = all(not vanishes_mod(q, N) for q in ops["UDD"])
                            lqd_forb = all(not vanishes_mod(q, N) for q in ops["LQD"])
                            lle_forb = all(not vanishes_mod(q, N) for q in ops["LLE"])
                            strict_mp = udd_forb and lqd_forb and lle_forb
                            mu_allowed = any(vanishes_mod(q, N) for q in ops["mu"])

                            if up_ok and down_full and lep_full:
                                if udd_forb:
                                    full_tree_udd_free.append((N, nA, m0, k0, hu_set, hd_set, mu_allowed))
                                if lqd_forb:
                                    full_tree_lqd_free.append((N, nA, m0, k0, hu_set, hd_set, mu_allowed))
                                if strict_mp:
                                    full_tree_strict_mp.append((N, nA, m0, k0, hu_set, hd_set, mu_allowed))

                            if up_ok and down_partial and lep_partial and (not (down_full and lep_full)):
                                if udd_forb or strict_mp:
                                    anom = _compute_4d_anomalies(nA, nB, m0, m1, k0, k1, hu_set, hd_set)
                                    row = {
                                        "N": "U(1)'" if N is None else f"Z_{N}",
                                        "nA_nB": [nA, nB],
                                        "m0_m1": [m0, m1],
                                        "k0_k1": [k0, k1],
                                        "Hu": [int(x) for x in hu_set],
                                        "Hd": [int(x) for x in hd_set],
                                        "requires_tuned_ec1": (k1 > 0),
                                        "mu_allowed": mu_allowed,
                                        "UDD_forbidden": udd_forb,
                                        "LQD_forbidden": lqd_forb,
                                        "LLE_forbidden": lle_forb,
                                        "strict_matter_parity": strict_mp,
                                        "anomalies_chiral_plus_H": anom,
                                    }
                                    if udd_forb:
                                        partial_tree_udd_free.append(row)
                                    if strict_mp:
                                        partial_tree_strict_mp.append(row)

    # Group partial survivors compactly for reporting
    generic_partial_strict = [r for r in partial_tree_strict_mp if not r["requires_tuned_ec1"]]
    generic_partial_udd = [r for r in partial_tree_udd_free if not r["requires_tuned_ec1"]]
    return {
        "total_tuples_checked": total_checked,
        "full_3gen_tree_yukawa_counts": {
            "UDD_forbidden": len(full_tree_udd_free),
            "LQD_forbidden": len(full_tree_lqd_free),
            "strict_matter_parity": len(full_tree_strict_mp),
        },
        "partial_tree_yukawa_counts": {
            "UDD_forbidden_all": len(partial_tree_udd_free),
            "UDD_forbidden_generic_ec0_only": len(generic_partial_udd),
            "strict_matter_parity_all": len(partial_tree_strict_mp),
            "strict_matter_parity_generic_ec0_only": len(generic_partial_strict),
        },
        "partial_strict_examples_first_10": partial_tree_strict_mp[:10],
        "dichotomy_proved": len(full_tree_udd_free) == 0 and len(full_tree_strict_mp) == 0,
    }


# ==============================================================================
# TEST C: Froggatt-Nielsen / Singlet-VEV Escape (S_+, S_-)
# ==============================================================================
def run_test_c():
    """Analyze holomorphic S_+-only, S_--only, and 2-spurion Froggatt-Nielsen textures on C04."""
    hu_options = [(Fraction(1),), (Fraction(0),), (Fraction(0), Fraction(1))]
    hd_options = [(Fraction(-1),), (Fraction(0),), (Fraction(-1), Fraction(0))]
    modes = ("S_plus_only", "S_minus_only", "two_spurion")

    def spurion_exp(q, mode):
        """Minimal nonnegative integer spurion power for operator charge q, or None if forbidden."""
        if mode == "S_plus_only":
            return -q if q <= 0 else None
        if mode == "S_minus_only":
            return q if q >= 0 else None
        if mode == "two_spurion":
            return abs(q)
        raise ValueError(mode)

    def min_exp(qlist, mode):
        vals = [spurion_exp(q, mode) for q in qlist]
        ok = [v for v in vals if v is not None]
        return min(ok) if ok else None

    total_checked = 0
    results_by_mode = {}
    for mode in modes:
        viable_configs = []
        strict_zero_udd_or_lqd = []
        best_proton_suppression = None

        strict_zero_details = []
        for nA in range(4):
            nB = 3 - nA
            for m0 in range(4):
                m1 = 3 - m0
                for k0 in range(4):
                    k1 = 3 - k0
                    for hu_set in hu_options:
                        for hd_set in hd_options:
                            total_checked += 1
                            ops = _operator_charges_for_config(nA, nB, m0, m1, k0, k1, hu_set, hd_set)
                            L_active = [q for cnt, q in ((m0, Fraction(-1)), (m1, Fraction(0))) if cnt >= 1]
                            ec_active = [q for cnt, q in ((k0, Fraction(0)), (k1, Fraction(1))) if cnt >= 1]

                            p_up = min_exp(ops["up"], mode)
                            p_down_curves = {dc_q: min_exp(qs, mode) for dc_q, qs in ops["down_by_dc"].items()}
                            # Each active L and ec must have at least one finite Yukawa
                            p_lep_L = [
                                min_exp([q for eq in ec_active for q in ops["lep_by_L_ec"][(lq, eq)]], mode)
                                for lq in L_active
                            ]
                            p_lep_ec = [
                                min_exp([q for lq in L_active for q in ops["lep_by_L_ec"][(lq, eq)]], mode)
                                for eq in ec_active
                            ]
                            if p_up is None or any(v is None for v in p_down_curves.values()) \
                               or any(v is None for v in p_lep_L) or any(v is None for v in p_lep_ec):
                                continue  # Fails to generate all 3 generations of quark/lepton masses!

                            p_udd = min_exp(ops["UDD"], mode)
                            p_lqd = min_exp(ops["LQD"], mode)
                            p_lle = min_exp(ops["LLE"], mode)

                            max_down_p = max(p_down_curves.values())
                            if nA == 0:
                                min_y_req = "y_b (~1e-2 to 0.5)"
                                eps_lo = 1e-2
                            elif nA == 1:
                                min_y_req = "y_s (~5e-4 to 2e-2)"
                                eps_lo = 5e-4
                            else:
                                min_y_req = "O(1) UDD directly active"
                                eps_lo = 1.0

                            p_prod = (p_lqd + p_udd) if (p_lqd is not None and p_udd is not None) else None
                            est_amp_min = None if p_prod is None else (eps_lo ** (p_prod / max_down_p if max_down_p > 0 else 1))

                            rec = {
                                "mode": mode,
                                "nA_nB": [nA, nB],
                                "m0_m1": [m0, m1],
                                "k0_k1": [k0, k1],
                                "Hu": [int(x) for x in hu_set],
                                "Hd": [int(x) for x in hd_set],
                                "requires_tuned_ec1": (k1 > 0),
                                "p_up": p_up,
                                "p_down_max": max_down_p,
                                "p_UDD": p_udd,
                                "p_LQD": p_lqd,
                                "p_LLE": p_lle,
                                "p_LQD_plus_UDD": p_prod,
                                "eps_scale_owner": min_y_req,
                                "est_min_LQD_UDD_product": None if est_amp_min is None else f"{est_amp_min:.2e}",
                            }
                            viable_configs.append(rec)
                            if p_udd is None or p_lqd is None:
                                lhu_chgs = sorted({int(lq + hu) for lq in L_active for hu in hu_set})
                                p_lhu = min_exp(lhu_chgs, mode)
                                anom = _compute_4d_anomalies(nA, nB, m0, m1, k0, k1, hu_set, hd_set)
                                strict_zero_udd_or_lqd.append({
                                    **rec,
                                    "LHu_charges": lhu_chgs,
                                    "p_LHu": p_lhu,
                                    "mu_charges": ops["mu"],
                                    "anomalies_chiral_plus_H": anom,
                                    "why_fails_C4": (
                                        "O(1) UDD baryon violation (n-nbar / dinucleon decay), "
                                        "O(1) L*Hu bilinear RPV, generically empty tuned ec1, and SU3^2*U1' = -3 anomaly"
                                    ),
                                })
                            if p_prod is not None:
                                if best_proton_suppression is None or p_prod > best_proton_suppression["p_LQD_plus_UDD"]:
                                    best_proton_suppression = rec

        # Deduplicate summary of extreme (p_UDD, p_LQD) achievable cleanly
        by_nA = {}
        for r in viable_configs:
            k = (r["nA_nB"][0], r["p_down_max"], r["p_UDD"], r["p_LQD"], r["p_LLE"])
            by_nA.setdefault(k, r)
        results_by_mode[mode] = {
            "total_viable_3gen_configs": len(viable_configs),
            "strictly_forbidden_UDD_or_LQD_count": len(strict_zero_udd_or_lqd),
            "strictly_forbidden_details": strict_zero_udd_or_lqd,
            "distinct_exponent_profiles": list(by_nA.values()),
            "max_p_LQD_plus_UDD_config": best_proton_suppression,
        }

    return {
        "total_tuples_checked": total_checked,
        "modes": results_by_mode,
        "test_c_strict_holomorphic_escape_found": any(
            v["strictly_forbidden_UDD_or_LQD_count"] > 0 for v in results_by_mode.values()
        ),
    }


# ==============================================================================
# TEST D: All 16 F2 Tops x All 4 Single-Corner & 6 Double-Corner Deletions
# ==============================================================================
def _minimal_f2_tops():
    edges = set(product((-1, 0, 1), repeat=2)) - {(0, 0)}

    def canon(poly):
        return min(tuple(sorted((a - q[0], b - q[1]) for a, b in poly)) for q in poly)

    segments = sorted({canon([(0, 0), e]) for e in edges})
    triangles = sorted({
        canon([(0, 0), a, b])
        for a, b in combinations(edges, 2)
        if abs(a[0] * b[1] - a[1] * b[0]) == 1 and (a[0] - b[0], a[1] - b[1]) in edges
    })
    return segments, triangles


def _build_general_top_3d_fan(q2=(), q3=(), extra_fibre_rays=(), seed=1320):
    """Build smooth compact 3D toric fan over P1 with arbitrary F5/F6 fibre and Q2/Q3 on separate poles."""
    rays = [(1, 0, 0), (0, 1, 0), (-1, 0, 0), (0, -1, 0)]
    for er in extra_fibre_rays:
        r3 = (er[0], er[1], 0)
        if r3 not in rays:
            rays.append(r3)
    n_fib = len(rays)

    q2_nodes, q3_nodes = [], []
    if q2:
        for p in q2:
            idx = len(rays)
            rays.append((p[0], p[1], 1))
            q2_nodes.append(idx)
    else:
        rays.append((0, 0, 1))

    if q3:
        for p in q3:
            idx = len(rays)
            rays.append((p[0], p[1], -1))
            q3_nodes.append(idx)
    else:
        rays.append((0, 0, -1))

    # Verify canonical triangulation exists
    from c04_geometry import ToricFan3D, det3
    from random import Random

    npts = len(rays)
    pts = range(npts)
    candidates = []
    for cone in combinations(pts, 3):
        mat = sp.Matrix([rays[i] for i in cone])
        if mat.det() == 0:
            continue
        inv = mat.inv()
        coeffs = [tuple(sp.Matrix(r).T * inv) for r in rays]
        if all(sum(c) <= 1 for c in coeffs):
            candidates.append((cone, [(i, c) for i, c in enumerate(coeffs) if sum(c) == 1 and i not in cone]))
    rng = Random(seed)
    for _ in range(300):
        lifts = [sum(x * x for x in r) * 100 + rng.randrange(200) for r in rays]
        cones = [
            c for c, t in candidates
            if all(dot(cf, [lifts[j] for j in c]) < lifts[i] for i, cf in t)
        ]
        if set().union(*map(set, cones)) != set(pts):
            continue
        if any(abs(det3(*(rays[i] for i in c))) != 1 for c in cones):
            continue
        try:
            fan = ToricFan3D(rays, cones)
            return fan, n_fib, q2_nodes, q3_nodes
        except ValueError:
            continue
    raise ValueError(f"No smooth fan for q2={q2}, q3={q3}, extra={extra_fibre_rays}")


def _general_top_stack_coeffs_and_sm_check(q2, q3):
    """Compute exact (c2, c3) stack height coeffs on F2 for any (q2, q3) top pair.

    Wait: also check whether after ANY single-corner deletion on orbit (ii) or (iii)
    a valid SM hypercharge exists!
    """
    fan2, _, q2n, _ = _build_general_top_3d_fan(q2=q2)
    fan3, _, _, q3n = _build_general_top_3d_fan(q3=q3)
    # In F2 untuned: sigma_Y = x - y = [1, -1, 0, 0, ...]
    # Wait: on a rotated/translated top, x-y vs x+y? Notice F2 has TWO degree-0 bisections/sections?
    # Wait: in F2, the ONLY independent degree-0 divisor class modulo base pullbacks is a single class
    # (Mordell-Weil rank 0+1? Actually F2 has bisections x,t (deg 2) and y,s (deg 2), so ANY degree-0
    # vertical-free divisor is a multiple of x - y = (1, -1, 0, 0) up to sign!).
    s2 = [i for i in q2n if fan2.rays[i][:2] != (0, 0)]
    y2 = _orthogonalize_fan_generator(fan2, s2, [1, -1, 0, 0] + [0] * (len(fan2.rays) - 4))
    h2 = -fan2.triple(y2, y2, [1] * len(fan2.rays))
    c2 = sp.Rational(h2 - 4)  # because untuned degK=2 gives 2*2 = 4

    s3 = [i for i in q3n if fan3.rays[i][:2] != (0, 0)]
    y3 = _orthogonalize_fan_generator(fan3, s3, [1, -1, 0, 0] + [0] * (len(fan3.rays) - 4))
    h3 = -fan3.triple(y3, y3, [1] * len(fan3.rays))
    c3 = sp.Rational(h3 - 4)

    # Check SM pure-triplet and pure-doublet charges:
    # Triplet charges on Q3 nodes (nodes q3n)
    su3_chgs = set()
    for node in q3n:
        sup = [j for j, m in sorted(MONOMIALS.items()) if dot(fan3.rays[node][:2], m) == min(dot(fan3.rays[t][:2], m) for t in q3n)]
        for j in sup:
            _, _, w = _curve_charges(fan3, node, sup, y3, [0]*len(y3), dropped=(j,))
            y_ch, _, w_ch = _curve_charges(fan3, node, sup, y3, [0]*len(y3), dropped=(j,))
            if any(w_ch):
                su3_chgs.add(abs(y_ch))
        # Also check interior Minkowski edges of node boundary (e.g. (0,1), (1,0), (1,1), (1,-1))
        for dir_seg in ((0, 1), (1, 0), (1, 1), (1, -1)):
            y_ch, _, w_ch = _curve_charges(fan3, node, sup, y3, [0]*len(y3), factor=((0, 0), dir_seg))
            if any(w_ch):
                su3_chgs.add(abs(y_ch))
    # Notice pure SU(2) doublet charges on Q2 nodes
    su2_chgs = set()
    for node in q2n:
        sup = [j for j, m in sorted(MONOMIALS.items()) if dot(fan2.rays[node][:2], m) == min(dot(fan2.rays[t][:2], m) for t in q2n)]
        for j in sup:
            y_ch, _, w_ch = _curve_charges(fan2, node, sup, y2, [0]*len(y2), dropped=(j,))
            if any(w_ch):
                su2_chgs.add(abs(y_ch))
        for dir_seg in ((0, 1), (1, 0), (1, 1), (1, -1)):
            y_ch, _, w_ch = _curve_charges(fan2, node, sup, y2, [0]*len(y2), factor=((0, 0), dir_seg))
            if any(w_ch):
                su2_chgs.add(abs(y_ch))

    return {
        "c2": c2,
        "c3": c3,
        "su3_pure_charges": sorted(su3_chgs),
        "su2_pure_charges": sorted(su2_chgs),
    }


def _d4_moves(poly):
    def shift(p, off):
        return tuple(sorted((a - off[0], b - off[1]) for a, b in p))

    def canon(p):
        return min(shift(p, q) for q in p)

    for sx, sy, swap in product((-1, 1), (-1, 1), (False, True)):
        yield canon([(sx * y, sy * x) if swap else (sx * x, sy * y) for x, y in poly])


def run_test_d():
    """Evaluate all 16 minimal F2 tops x (4 single-corner + 6 double-corner deletions)."""
    q2s, q3s = _minimal_f2_tops()
    assert len(q2s) == 4 and len(q3s) == 4

    # Partition into D4 orbits
    all_combos = sorted(product(q2s, q3s))
    orbits = []
    remaining = set(all_combos)
    while remaining:
        q2, q3 = min(remaining)
        orb = set(zip(_d4_moves(q2), _d4_moves(q3)))
        remaining -= orb
        orbits.append(sorted(orb))
    assert sorted(len(o) for o in orbits) == [4, 4, 8]

    corners = (1, 3, 8, 10)  # the 4 F2 diamond vertices {(1,1), (1,-1), (-1,1), (-1,-1)}

    # Precompute stack coefficients for each of the 4 Q2 and 4 Q3 shapes
    q2_info = {}
    for q2 in q2s:
        fan2, _, q2n, _ = _build_general_top_3d_fan(q2=q2)
        s2 = [i for i in q2n if fan2.rays[i][:2] != (0, 0)]
        y2 = _orthogonalize_fan_generator(fan2, s2, [1, -1, 0, 0] + [0] * (len(fan2.rays) - 4))
        c2 = sp.Rational(-fan2.triple(y2, y2, [1] * len(fan2.rays)) - 4)
        # Check Shioda coeff integrality on s2 (if c2 == 0, Shioda correction is 0 => integer doublet charges for x-y!)
        q2_info[q2] = {"c2": c2, "cartan_shift": [y2[i] for i in s2]}

    q3_info = {}
    for q3 in q3s:
        fan3, _, _, q3n = _build_general_top_3d_fan(q3=q3)
        s3 = [i for i in q3n if fan3.rays[i][:2] != (0, 0)]
        y3 = _orthogonalize_fan_generator(fan3, s3, [1, -1, 0, 0] + [0] * (len(fan3.rays) - 4))
        c3 = sp.Rational(-fan3.triple(y3, y3, [1] * len(fan3.rays)) - 4)
        q3_info[q3] = {"c3": c3, "cartan_shift": [y3[i] for i in s3]}

    single_results = []
    single_unifying = []
    double_results = []
    double_unifying = []

    for orb_idx, orb in enumerate(orbits):
        for q2, q3 in orb:
            c2 = q2_info[q2]["c2"]
            c3 = q3_info[q3]["c3"]
            has_sm_y = (c2 == sp.Rational(-1, 2) and c3 == sp.Rational(-2, 3))
            # Check inherited objective: b_Y = 2*vK + c2 + c3 (at vW2=vW3=1); ratio = (6/5)*b_Y
            obj = (sp.Integer(2), sp.Integer(0), sp.Integer(0), c2 + c3)

            # 4 single-corner deletions
            for r in corners:
                rows = list(coefficient_rows(q2, q3, removed=(r,)).values())
                lp = solve_exact_lp_3d(rows, obj)
                ratio = sp.Rational(6, 5) * lp["min_val"] if (lp["bounded"] and lp["min_val"] is not None) else None
                rec = {
                    "orbit": orb_idx,
                    "orbit_size": len(orb),
                    "q2": q2,
                    "q3": q3,
                    "removed": [r],
                    "has_sm_hypercharge_inherited": bool(has_sm_y),
                    "c2": frac_str(c2),
                    "c3": frac_str(c3),
                    "bounded": bool(lp["bounded"]),
                    "min_ratio": frac_str(ratio) if ratio is not None else None,
                    "min_vertices": [[frac_str(x) for x in v] for v in lp.get("min_vertices", [])],
                    "is_exact_ratio_1": bool(ratio == 1),
                    "reaches_le_1": bool(ratio is not None and ratio <= 1),
                }
                single_results.append(rec)
                if has_sm_y and rec["reaches_le_1"]:
                    # Check whether surviving u^c curve in this D4 corner deletion is STILL even under inherited Z2!
                    # Map this (q2, q3, r) via D4 symmetry to Y31:
                    single_unifying.append(rec)

            # 6 double-corner deletions
            for r1, r2 in combinations(corners, 2):
                rows = list(coefficient_rows(q2, q3, removed=(r1, r2)).values())
                lp = solve_exact_lp_3d(rows, obj)
                ratio = sp.Rational(6, 5) * lp["min_val"] if (lp["bounded"] and lp["min_val"] is not None) else None
                rec = {
                    "orbit": orb_idx,
                    "orbit_size": len(orb),
                    "q2": q2,
                    "q3": q3,
                    "removed": [r1, r2],
                    "has_sm_hypercharge_inherited": bool(has_sm_y),
                    "c2": frac_str(c2),
                    "c3": frac_str(c3),
                    "bounded": bool(lp["bounded"]),
                    "min_ratio": frac_str(ratio) if ratio is not None else None,
                    "min_vertices": [[frac_str(x) for x in v] for v in lp.get("min_vertices", [])],
                    "reaches_le_1": bool(ratio is not None and ratio <= 1),
                }
                double_results.append(rec)
                if has_sm_y and rec["reaches_le_1"]:
                    double_unifying.append(rec)

    # For EVERY unifying orbit-(i) case in single_unifying & double_unifying, check the explicit
    # missing vs surviving u^c locus parity on its actual top and F5/F6 fibre!
    # Wait: map each orbit-(i) (q2, q3, removed) directly by checking which D4 transform takes (q2, q3) -> (Y31_Q2, Y31_Q3)
    # and what corner(s) that maps removed -> image in Y31!
    def shift(p, off):
        return tuple(sorted((a - off[0], b - off[1]) for a, b in p))

    def canon(p):
        return min(shift(p, q) for q in p)

    y31_canon = (canon(Y31_Q2), canon(Y31_Q3))

    def find_d4_corner_images(q2, q3, removed):
        corner_coords = {r: MONOMIALS[r] for r in corners}
        coord_to_label = {v: k for k, v in corner_coords.items()}

        def act(pt, sx, sy, swap):
            x, y = pt
            return (sx * y, sy * x) if swap else (sx * x, sy * y)

        imgs = []
        for sx, sy, swap in product((-1, 1), (-1, 1), (False, True)):
            t_q2 = canon([act(p, sx, sy, swap) for p in q2])
            t_q3 = canon([act(p, sx, sy, swap) for p in q3])
            if (t_q2, t_q3) == y31_canon:
                mapped_rem = tuple(sorted(coord_to_label[act(corner_coords[r], sx, sy, swap)] for r in removed))
                imgs.append(list(mapped_rem))
        return sorted({tuple(x) for x in imgs})

    for rec in single_unifying:
        rec["d4_image_in_Y31"] = [list(x) for x in find_d4_corner_images(rec["q2"], rec["q3"], rec["removed"])]
    for rec in double_unifying:
        rec["d4_image_in_Y31"] = [list(x) for x in find_d4_corner_images(rec["q2"], rec["q3"], rec["removed"])]

    # Count D4 equivalence classes of unifying models
    single_img_counts = {}
    for rec in single_unifying:
        k = str(rec["d4_image_in_Y31"])
        single_img_counts[k] = single_img_counts.get(k, 0) + 1
    double_img_counts = {}
    for rec in double_unifying:
        k = str(rec["d4_image_in_Y31"])
        double_img_counts[k] = double_img_counts.get(k, 0) + 1

    # Also test orbit (ii) and (iii) representatives under corner deletion: can blowing up a corner create an SM Y_mix?
    orbit_ii_iii_checks = []
    for orb_idx, orb in enumerate(orbits):
        q2, q3 = orb[0]
        c2, c3 = q2_info[q2]["c2"], q3_info[q3]["c3"]
        if (c2, c3) != (sp.Rational(-1, 2), sp.Rational(-2, 3)):
            for r_corner in corners:
                extra = [(-MONOMIALS[r_corner][0], -MONOMIALS[r_corner][1])]
                try:
                    fan2, _, q2n, _ = _build_general_top_3d_fan(q2=q2, extra_fibre_rays=extra)
                except ValueError:
                    continue
                s2 = [i for i in q2n if fan2.rays[i][:2] != (0, 0)]
                y2_c = _orthogonalize_fan_generator(fan2, s2, [1, -1, 0, 0, 1] + [0] * (len(fan2.rays) - 5))
                qp2_c = _orthogonalize_fan_generator(fan2, s2, [1, 0, 0, 0, -1] + [0] * (len(fan2.rays) - 5))
                orbit_ii_iii_checks.append({
                    "orbit": orb_idx,
                    "corner_removed": r_corner,
                    "c2": frac_str(c2),
                    "c3": frac_str(c3),
                    "sigma_Y_cartan_on_SU2": [frac_str(y2_c[i]) for i in s2],
                    "sigma_2_cartan_on_SU2": [frac_str(qp2_c[i]) for i in s2],
                    "note": "Diagonal SU(2) top yields only integral Cartan projections for both rank-2 F5 seeds.",
                })
                break

    # Convert tuples to lists for JSON safety later
    def clean(r):
        out = dict(r)
        out["q2"] = [list(p) for p in r["q2"]]
        out["q3"] = [list(p) for p in r["q3"]]
        return out

    # Include unshifted (Y31_Q2, Y31_Q3) double corners directly in 1807.01320 convention too
    y31_obj = (sp.Integer(2), sp.Integer(0), sp.Integer(0), sp.Rational(-7, 6))
    y31_double = []
    for r1, r2 in combinations(corners, 2):
        rows = list(coefficient_rows(Y31_Q2, Y31_Q3, removed=(r1, r2)).values())
        lp = solve_exact_lp_3d(rows, y31_obj)
        ratio = sp.Rational(6, 5) * lp["min_val"] if (lp["bounded"] and lp["min_val"] is not None) else None
        y31_double.append({
            "q2": [list(p) for p in Y31_Q2],
            "q3": [list(p) for p in Y31_Q3],
            "removed": [r1, r2],
            "bounded": bool(lp["bounded"]),
            "min_ratio": frac_str(ratio) if ratio is not None else None,
            "min_vertices": [[frac_str(x) for x in v] for v in lp.get("min_vertices", [])],
            "reaches_le_1": bool(ratio is not None and ratio <= 1),
        })

    return {
        "n_tops_total": len(all_combos),
        "orbit_sizes": [len(o) for o in orbits],
        "single_corner_count": len(single_results),
        "single_corner_sm_unifying_count": len(single_unifying),
        "single_corner_d4_classes": single_img_counts,
        "single_corner_sm_unifying": [clean(r) for r in single_unifying],
        "single_corner_min_ratios_by_orbit_and_Y31": {
            "orbit_0_SM": sorted({r["min_ratio"] for r in single_results if r["has_sm_hypercharge_inherited"]}),
            "orbit_nonSM_formal": sorted({(r["orbit"], r["min_ratio"]) for r in single_results if not r["has_sm_hypercharge_inherited"]}),
        },
        "double_corner_count": len(double_results),
        "double_corner_sm_unifying_count": len(double_unifying),
        "double_corner_d4_classes": double_img_counts,
        "double_corner_sm_unifying": [clean(r) for r in double_unifying],
        "double_corner_Y31_all_6_pairs": y31_double,
        "orbit_nonSM_corner_checks": orbit_ii_iii_checks,
    }


def verify_rem310_survivor():
    """Full first-principles verification of the rem=(3,10) (d3=d10=0) F8 U(1)_{B-L} survivor.

    Checks:
      1) Symbolic 2x2 height matrix by BOTH Chow pushforward and 3D toric localization.
      2) Canonical point (W2=W3=S7=Kbar, S9=0): sin^2(theta_W)=3/8, det(B/Kbar)=2/3 > 0.
      3) Full surviving matter curves and exact (Y, q2) and P = q2 - Y = -(B-L) charges,
         including non-empty d1 (u^c), Q via 4D Chow ring, e^c (v=-b9/b8), and nu^c (0, +/-1).
      4) Exact P = -(B-L) selection rules (Yukawas, mu, Dirac nu = 0; LQD, LLE, UDD = +1)
         and exact cancellation of all 5 mixed/cubic 4D anomalies (3 families + 3 nu^c).
      5) Codimension-3 Yukawa factorization identities and mod-32003 grevlex smoothness
         (6/6 generic fibre charts, 0 bad Q2/Q3 charts, 13/13 4D charts at W2 cap W3 & d1=0).
    """
    from c04_geometry import _pushforward_to_base

    K, S7, S9, W2, W3 = sp.symbols("Kbar S7 S9 W2 W3")
    Hx, Hy, R3, R10, E1, F2, F1 = sp.symbols("Hx Hy R3 R10 E1 F2 F1")
    A, B = S9 - K, S7 - K
    x0, t0, y0, s0 = Hx + A, Hx, Hy + B, Hy
    Y0 = 2 * Hx + 2 * Hy + K + A + B

    t1, y1 = t0 - R3, y0 - R3
    x1, y2 = x0 - R10, y1 - R10
    Y_fib = Y0 - R3 - R10
    bl_u = [(R3, t0 + y0, t0 * y0), (R10, x0 + y1, x0 * y1)]
    sigY_u = x1 - y2 - R3
    sig2_u = R10 - R3

    def mat_for_stack(which):
        bl = list(bl_u)
        Yc = Y_fib
        c_divs = []
        if which == "Q2":
            bl.append((E1, W2 + t1, W2 * t1))
            Yc = Yc - E1
            c_divs = [E1]
            cmat_num, Wsym = sp.Matrix([[2]]), W2
        elif which == "Q3":
            bl.append((F2, W3 + y2, W3 * y2))
            f0p = W3 - F2
            bl.append((F1, f0p + R3, f0p * R3))
            Yc = Yc - F2 - F1
            c_divs = [F1, F2]
            cmat_num, Wsym = sp.Matrix([[2, -1], [-1, 2]]), W3
        else:
            cmat_num, Wsym = None, None

        sigs = [sigY_u, sig2_u]
        if c_divs:
            Cmat = sp.Matrix([
                [-_pushforward_to_base(c_divs[i] * c_divs[j] * Yc, Hx, Hy, A, B, bl) for j in range(len(c_divs))]
                for i in range(len(c_divs))
            ])
            assert Cmat == Wsym * cmat_num
            new_sigs = []
            for s_u in sigs:
                rv = sp.Matrix([_pushforward_to_base(d * s_u * Yc, Hx, Hy, A, B, bl) for d in c_divs])
                r_num = sp.Matrix([sp.simplify(e / Wsym) for e in rv])
                assert not any(sym in e.free_symbols for e in r_num for sym in (K, S7, S9, W2, W3))
                coeffs = cmat_num.inv() * r_num
                new_sigs.append(s_u + sum(coeffs[i] * c_divs[i] for i in range(len(c_divs))))
            sigs = new_sigs

        return sp.Matrix([
            [-sp.expand(_pushforward_to_base(sigs[a] * sigs[b] * Yc, Hx, Hy, A, B, bl)) for b in range(2)]
            for a in range(2)
        ])

    B_u = mat_for_stack("untuned")
    B_q2 = mat_for_stack("Q2")
    B_q3 = mat_for_stack("Q3")
    B_full = sp.Matrix([[sp.expand(B_u[i, j] + (B_q2[i, j] - B_u[i, j]) + (B_q3[i, j] - B_u[i, j]))
                         for j in range(2)] for i in range(2)])

    # Independent 3D toric localization cross-check at (degK, degS7, degS9, degW2, degW3) = (2,2,2,1,0) and (2,2,2,0,1)
    extra = [(-1, 1), (1, 1)]
    fan0, _, _, _ = _build_general_top_3d_fan(extra_fibre_rays=extra)
    fan2, _, q2n, _ = _build_general_top_3d_fan(q2=Y31_Q2, extra_fibre_rays=extra)
    fan3, _, q3n, _ = _build_general_top_3d_fan(q2=Y31_Q3, extra_fibre_rays=extra)  # q2 puts Q3 at z=+1
    seedY = [1, -1, 0, 0, -1, 0]
    seed2 = [0, 0, 0, 0, -1, 1]

    def eval_loc(fan, nodes, seed_a, seed_b):
        s_idx = [i for i in nodes if fan.rays[i][:2] != (0, 0)]
        ga = _orthogonalize_fan_generator(fan, s_idx, seed_a + [0] * (len(fan.rays) - 6)) if s_idx else [sp.Rational(v) for v in seed_a + [0] * (len(fan.rays) - 6)]
        gb = _orthogonalize_fan_generator(fan, s_idx, seed_b + [0] * (len(fan.rays) - 6)) if s_idx else [sp.Rational(v) for v in seed_b + [0] * (len(fan.rays) - 6)]
        return sp.Rational(-fan.triple(ga, gb, [1] * len(fan.rays)))

    for fan, nodes, sub_vals in [
        (fan0, [], {K: 2, S7: 2, S9: 2, W2: 0, W3: 0}),
        (fan2, q2n, {K: 2, S7: 2, S9: 2, W2: 1, W3: 0}),
        (fan3, q3n, {K: 2, S7: 2, S9: 2, W2: 0, W3: 1}),
    ]:
        loc_B = sp.Matrix([[eval_loc(fan, nodes, a, b) for b in (seedY, seed2)] for a in (seedY, seed2)])
        sym_B = B_full.subs(sub_vals)
        assert loc_B == sym_B, f"rem310 localization mismatch at {sub_vals}: {loc_B} != {sym_B}"

    # Evaluate canonical unifying point (W2 = W3 = S7 = Kbar, S9 = 0)
    B_can = sp.Matrix([[sp.Rational(B_full[i, j].subs({W2: 1, W3: 1, S7: 1, S9: 0, K: 1})) for j in range(2)]
                       for i in range(2)])
    assert B_can == sp.Matrix([[sp.Rational(5, 6), sp.Rational(1, 6)], [sp.Rational(1, 6), sp.Rational(5, 6)]])
    assert B_can.det() == sp.Rational(2, 3)

    # Full 4D Chow derivation of Q = (1/6, -1/6) via E1*F1*(t2 + R3s)
    t2_d = t1 - E1
    f0p_d = W3 - F2
    R3s_d = R3 - F1
    bl_4d = [
        (R3, t0 + y0, t0 * y0),
        (R10, x0 + y1, x0 * y1),
        (E1, W2 + t1, W2 * t1),
        (F2, W3 + y2, W3 * y2),
        (F1, f0p_d + R3, f0p_d * R3),
    ]
    sigY_4d = sigY_u - sp.Rational(1, 2) * E1 + sp.Rational(1, 3) * F1 + sp.Rational(2, 3) * F2
    sig2_4d = sig2_u - sp.Rational(1, 2) * E1 + sp.Rational(2, 3) * F1 + sp.Rational(1, 3) * F2
    Q_cyc = E1 * F1 * (t2_d + R3s_d)

    def coeff_w23(expr):
        res = sp.factor(_pushforward_to_base(expr, Hx, Hy, A, B, bl_4d))
        val = sp.simplify(res / (W2 * W3))
        assert not val.free_symbols
        return sp.Rational(val)

    Q_Y = coeff_w23(Q_cyc * sigY_4d)
    Q_q2 = coeff_w23(Q_cyc * sig2_4d)
    assert Q_Y == sp.Rational(1, 6) and Q_q2 == sp.Rational(-1, 6)
    assert coeff_w23(Q_cyc * E1) == -1
    assert coeff_w23(Q_cyc * F1) == -1 and coeff_w23(Q_cyc * (F2 - F1)) == 1

    # Matter table and P = q2 - Y = -(B - L)
    # Using exact charges derived from toric curves & Chow ring (conjugates where matter orientation requires):
    matter = {
        "Q": {"locus": "W2 cap W3 (E1*F1*(t2+R3s))", "class": "Kbar^2", "Y": Fraction(1, 6), "q2": Fraction(-1, 6)},
        "uc": {"locus": "W3 cap {d1=0} (f0 drop d1)", "class": "Kbar^2", "Y": Fraction(-2, 3), "q2": Fraction(-1, 3)},
        "dc_A": {"locus": "W3 cap {d1*d7-d2*d6=0} (f1 split)", "class": "Kbar^2", "Y": Fraction(1, 3), "q2": Fraction(2, 3)},
        "dc_B_conj": {"locus": "W3 cap {d1*w2*d9^2-d5*d6*d9+d8*d6^2=0} (f0p split; needs chi=0)", "class": "2*Kbar^2", "Y": Fraction(1, 3), "q2": Fraction(-1, 3)},
        "Hu": {"locus": "W2 cap {e1_res=0} (e1)", "class": "2*Kbar^2", "Y": Fraction(1, 2), "q2": Fraction(1, 2)},
        "Hd": {"locus": "W2 cap {e1_res=0} (e1 bar)", "class": "2*Kbar^2", "Y": Fraction(-1, 2), "q2": Fraction(-1, 2)},
        "L": {"locus": "W2 cap {e0_res=0} (e0 bar)", "class": "Kbar^2", "Y": Fraction(-1, 2), "q2": Fraction(1, 2)},
        "ec": {"locus": "{d1*d9-d2*d8*w3=0} cap {d5*d9^2-d6*d8*d9+d7*d8^2*w3=0} (off-stack (0,1,0,0)+(2,1,1,1))", "class": "Kbar^2", "Y": Fraction(1), "q2": Fraction(0)},
        "nu_c": {"locus": "{d1*d7^2*d8+d2^2*d9^2*w2-d2*d5*d7*d9=0} cap {d1*d7*d9-d2*d6*d9+d2*d7*d8*w3=0} (off-stack (1,1,0,1)+(1,1,1,0))", "class": "Kbar^2", "Y": Fraction(0), "q2": Fraction(-1)},
    }
    for row in matter.values():
        row["P_eq_q2_minus_Y"] = row["q2"] - row["Y"]

    # Check P = q2 - Y values and operators (selecting dc_A for all 3 dc families)
    P = {k: v["P_eq_q2_minus_Y"] for k, v in matter.items()}
    ops = {
        "up_QuHu": P["Q"] + P["uc"] + P["Hu"],
        "down_QdHd": P["Q"] + P["dc_A"] + P["Hd"],
        "lep_LeHd": P["L"] + P["ec"] + P["Hd"],
        "mu_HuHd": P["Hu"] + P["Hd"],
        "dirac_nu_LnuHu": P["L"] + P["nu_c"] + P["Hu"],
        "LQD": P["L"] + P["Q"] + P["dc_A"],
        "LLE": 2 * P["L"] + P["ec"],
        "UDD": P["uc"] + 2 * P["dc_A"],
        "QQQL": 3 * P["Q"] + P["L"],
        "udue": 2 * P["uc"] + P["dc_A"] + P["ec"],
        "LHu": P["L"] + P["Hu"],
    }
    for k in ("up_QuHu", "down_QdHd", "lep_LeHd", "mu_HuHd", "dirac_nu_LnuHu", "QQQL", "udue"):
        assert ops[k] == 0
    for k in ("LQD", "LLE", "UDD", "LHu"):
        assert ops[k] == 1

    # 4D anomalies for 3 families on Q, uc, dc_A, L, ec, 3*nu^c (+ 1 Higgs pair Hu, Hd with P=0)
    fermions = [
        (3 * 6, matter["Q"]["Y"], P["Q"]),
        (3 * 3, matter["uc"]["Y"], P["uc"]),
        (3 * 3, matter["dc_A"]["Y"], P["dc_A"]),
        (3 * 2, matter["L"]["Y"], P["L"]),
        (3 * 1, matter["ec"]["Y"], P["ec"]),
        (3 * 1, matter["nu_c"]["Y"], P["nu_c"]),
        (2, matter["Hu"]["Y"], P["Hu"]),
        (2, matter["Hd"]["Y"], P["Hd"]),
    ]
    anomalies = {
        "SU3_SU3_P": 3 * (2 * P["Q"] + P["uc"] + P["dc_A"]),
        "SU2_SU2_P": 3 * (3 * P["Q"] + P["L"]) + P["Hu"] + P["Hd"],
        "Y_Y_P": sum(m * (y**2) * p for m, y, p in fermions),
        "Y_P_P": sum(m * y * (p**2) for m, y, p in fermions),
        "P_3": sum(m * (p**3) for m, _, p in fermions),
        "grav_P": sum(m * p for m, _, p in fermions),
    }
    assert all(v == 0 for v in anomalies.values()), f"Nonzero B-L anomaly: {anomalies}"

    # Yukawa intersection factorizations (codim-3 base polynomial identities) & off-stack singlet curves
    d1, d2, d5, d6, d7, d8, d9, w2_s, w3_s, z, xf, yf = sp.symbols(
        "d1 d2 d5 d6 d7 d8 d9 w2 w3 z xf yf"
    )
    e1_res = sp.factor(sp.resultant(d1 * z + w3_s * d2, d5 * z**2 + d6 * z + w3_s * d7, z) / w3_s)
    e0_res = sp.factor(sp.resultant(d8 * z + d9, d5 * z**2 + d6 * z + w3_s * d7, z))
    f1_res = sp.factor(sp.resultant(d1 * z + d2, d6 * z + d7, z))
    f0p_res = sp.expand(d1 * w2_s * d9**2 - d5 * d6 * d9 + d8 * d6**2)
    nuc_eq1 = sp.expand(d1 * d7**2 * d8 + d2**2 * d9**2 * w2_s - d2 * d5 * d7 * d9)
    nuc_eq2 = sp.expand(d1 * d7 * d9 - d2 * d6 * d9 + d2 * d7 * d8 * w3_s)

    # Up/Down Yukawa (Q*uc*Hu and Q*dc_A*Hd), Lepton Yukawa (L*ec*Hd), Dirac neutrino Yukawa (L*nu^c*Hu)
    assert sp.expand(e1_res.subs(w3_s, 0) - d1 * f1_res) == 0
    assert sp.expand(e1_res.subs(d1, w3_s * d2 * d8 / d9) - w3_s * (d2**2 / d9**2) * e0_res) == 0
    assert sp.simplify(nuc_eq2.subs({w2_s: 0, d1: d2 * d5 * d9 / (d7 * d8)}) - (d2 / d8) * e0_res) == 0
    assert sp.simplify(
        e1_res.subs({d1: d2 * d5 * d9 / (d7 * d8), w3_s: (d6 * d8 * d9 - d5 * d9**2) / (d7 * d8**2)})
    ) == 0

    # Active P=0 exotic couplings involving dc_B_conj: L*Q*dc_B_conj and uc*dc_A*dc_B_conj
    assert sp.expand(f0p_res.subs(w2_s, 0) + (d6 / d9) * e0_res.subs(w3_s, 0)) == 0
    assert f0p_res.subs({d1: 0, d6: 0}) == 0

    # Off-stack F8 singlet verification:
    # (1) e^c (0,1,0,0)+(2,1,1,1) & nu^c (1,1,0,1)+(1,1,1,0) give exact factorizations of P_fib
    P_fib_aff = (
        d1 * w2_s * xf**2 * yf**2
        + d2 * w2_s * w3_s * xf**2 * yf
        + d5 * xf * yf**2
        + d6 * xf * yf
        + d7 * w3_s * xf
        + d8 * yf**2
        + d9 * yf
    )
    fac_nu1 = d1 * w2_s * xf * yf + d2 * w2_s * w3_s * xf + (d2 * d9 * w2_s / d7) * yf
    fac_nu2 = xf * yf + (d7 * d8 / (d2 * d9 * w2_s)) * yf + d7 / (d2 * w2_s)
    assert (
        sp.expand(
            fac_nu1 * fac_nu2
            - P_fib_aff
            - (xf * yf**2 * nuc_eq1 / (d2 * d7 * d9) + xf * yf * nuc_eq2 / (d2 * d9))
        )
        == 0
    )
    # (2) P = +/-2 (x=0 split) and P = 0 (t=0 split) are empty off-stack since d7, d8, d9 are nonzero constants
    assert sp.expand(P_fib_aff.subs(xf, 0) - yf * (d8 * yf + d9)) == 0
    assert sp.expand(sp.Poly(P_fib_aff, xf).nth(2) - w2_s * yf * (d1 * yf + d2 * w3_s)) == 0

    # Local smoothness checks mod 32003 (grevlex): 6/6 generic fibre charts, 0 bad Q2/Q3, 13/13 4D charts at W2 cap W3 & d1=0
    x1, y3, t2, s0, R3s, R10, e0_s, e1_s, f0p_s, f2_s, f1_s = sp.symbols(
        "x1 y3 t2 s0 R3s R10 e0 e1 f0p f2 f1"
    )
    rays_4d = {
        "x1": (1, 0, 0, 0), "R10": (1, 1, 0, 0), "y3": (0, 1, 0, 0),
        "R3s": (-1, 1, 0, 0), "t2": (-1, 0, 0, 0), "s0": (0, -1, 0, 0),
        "e0": (0, 0, 1, 0), "f0p": (0, 0, 0, 1),
    }
    cyc = ["x1", "R10", "y3", "R3s", "t2", "s0"]
    cones_4d = [(cyc[i], cyc[(i + 1) % 6], "e0", "f0p") for i in range(6)]
    for a, b, nw, vec in [
        ("e0", "t2", "e1", (-1, 0, 1, 0)),
        ("f0p", "y3", "f2", (0, 1, 0, 1)),
        ("f0p", "R3s", "f1", (-1, 1, 0, 1)),
    ]:
        rays_4d[nw] = vec
        nxt = []
        for c in cones_4d:
            if a in c and b in c:
                nxt.extend([tuple(nw if v == a else v for v in c), tuple(nw if v == b else v for v in c)])
            else:
                nxt.append(c)
        cones_4d = nxt
    syms_4d = {
        "x1": x1, "R10": R10, "y3": y3, "R3s": R3s, "t2": t2, "s0": s0,
        "e0": e0_s, "e1": e1_s, "f0p": f0p_s, "f2": f2_s, "f1": f1_s,
    }

    def check_4d_smooth(dvals):
        P_loc = (
            dvals[1] * R10**3 * R3s * e0_s * f2_s * x1**2 * y3**2
            + dvals[2] * R10**2 * e0_s * f0p_s * f2_s * s0 * x1**2 * y3
            + dvals[5] * R10**2 * R3s**2 * f1_s * f2_s * t2 * x1 * y3**2
            + dvals[6] * R10 * R3s * s0 * t2 * x1 * y3
            + dvals[7] * f0p_s * s0**2 * t2 * x1
            + dvals[8] * R10 * R3s**3 * e1_s * f1_s**2 * f2_s * t2**2 * y3**2
            + dvals[9] * R3s**2 * e1_s * f1_s * s0 * t2**2 * y3
        )
        bad = 0
        for c in cones_4d:
            sub = {syms_4d[k]: 1 for k in rays_4d if k not in c}
            f = sp.expand(P_loc.subs(sub))
            vs = [syms_4d[k] for k in c]
            gb = list(sp.groebner([f] + [sp.diff(f, v) for v in vs], *vs, order="grevlex", modulus=32003))
            if gb != [1]:
                bad += 1
        return bad

    bad_generic = check_4d_smooth({1: 7, 2: 41, 5: 19, 6: 37, 7: 43, 8: 47, 9: 53})
    bad_d1_zero = check_4d_smooth({1: 0, 2: 41, 5: 19, 6: 37, 7: 43, 8: 47, 9: 53})
    assert bad_generic == 0 and bad_d1_zero == 0

    return {
        "model": "Y31 double-corner deletion rem=(3,10) -> F8 polyhedron with U(1)_Y x U(1)_{B-L}",
        "B_matrix_symbolic": [[str(B_full[i, j]) for j in range(2)] for i in range(2)],
        "canonical_slice": "W2 = W3 = S7 = Kbar, S9 = 0 (note S7 = Kbar vs C04 S7 = 2*Kbar)",
        "B_canonical_in_Kbar": [[frac_str(B_can[i, j]) for j in range(2)] for i in range(2)],
        "B_canonical_det_in_Kbar2": frac_str(B_can.det()),
        "sin2_theta_W_tree": "3/8",
        "alpha1_inv_over_alpha2_inv_tree": "1",
        "matter": {
            k: {
                "locus": v["locus"],
                "class": v["class"],
                "Y": frac_str(v["Y"]),
                "q2": frac_str(v["q2"]),
                "P_minus_B_minus_L": frac_str(v["P_eq_q2_minus_Y"]),
            }
            for k, v in matter.items()
        },
        "operators_under_P": {k: int(v) for k, v in ops.items()},
        "anomalies_under_P_with_3nu_c": {k: frac_str(v) for k, v in anomalies.items()},
        "yukawa_factorizations_exact": True,
        "dirac_nu_yukawa_exact": True,
        "exotic_singlets_offstack_empty": True,
        "local_4d_charts_tested": len(cones_4d),
        "local_4d_bad_charts_generic_mod_32003": bad_generic,
        "local_4d_bad_charts_d1_zero_mod_32003": bad_d1_zero,
        "open_requirements": [
            "Compact global 4D G4 flux integrality (incl. Erratum 26 point-fibre screen) on an h^{1,1}(B)>=2 hit base like Sage 410 T2 (tau_*=21)",
            "Quantized Stueckelberg mass mechanism for non-anomalous U(1)_{B-L} leaving an exact Z2 matter-parity remnant (without breaking U(1)_Y or generating nu^c tadpoles)",
            "Exact vector-like cohomology: chi(dc_B) = 0, no light dc_B exotics (class 2*Kbar^2; active P=0 couplings L*Q*dc_B_conj and uc*dc_A*dc_B_conj verified), and N_H = 1 on class 2*Kbar^2 curve; plus absence of tree-level P=+/-2 singlet curve for Majorana nu^c masses",
            "Dimension-5 proton decay operators QQQL and udue (permitted by P = -(B-L))",
        ],
    }


if __name__ == "__main__":
    ta = run_test_a()
    print("=== TEST A: Non-inherited hypercharge ===")
    print("Closed:", ta["test_a_closed"])
    for r in ta["candidates"]:
        print(f"  (a,b)=({r['alpha']},{r['beta']}) inh={r['inherited']} sm={r['sm_viable']} dub={r['has_doublet_pm_half']} sing={r['has_singlet_pm_1']} ratio={r['min_alpha1_inv_over_alpha2_inv']} verts={r['min_vertices']}")
    print("  Quad min on Q-line:", ta["quadratic_min_along_Q_line"])

    tb = run_test_b()
    print("\n=== TEST B: Z_N (2..24, inf), splits, multi-Higgs, no-mu ===")
    print("Checked:", tb["total_tuples_checked"], "Full-3gen:", tb["full_3gen_tree_yukawa_counts"], "Partial:", tb["partial_tree_yukawa_counts"])

    tc = run_test_c()
    print("\n=== TEST C: Froggatt-Nielsen (S_+, S_-, 2-spurion) ===")
    print("Checked:", tc["total_tuples_checked"], "Strict zero escape:", tc["test_c_strict_holomorphic_escape_found"])
    for mode, info in tc["modes"].items():
        print(f"  {mode}: viable={info['total_viable_3gen_configs']}, strict_0={info['strictly_forbidden_UDD_or_LQD_count']}, best_p_prod={info['max_p_LQD_plus_UDD_config']}")

    td = run_test_d()
    print("\n=== TEST D: All 16 F2 tops x (4 single + 6 double corners) ===")
    print("Single SM unifying:", td["single_corner_sm_unifying_count"], "D4 classes:", td["single_corner_d4_classes"])
    print("Double SM unifying:", td["double_corner_sm_unifying_count"], "D4 classes:", td["double_corner_d4_classes"])
    for r in td["double_corner_Y31_all_6_pairs"]:
        print("  Y31 rem=", r["removed"], "bounded=", r["bounded"], "ratio=", r["min_ratio"], "verts=", r["min_vertices"])

    r310 = verify_rem310_survivor()
    print("\n=== SURVIVOR DISCOVERED IN TEST D: rem=(3,10) F8 U(1)_{B-L} ===")
    print("B / Kbar:", r310["B_canonical_in_Kbar"], "det:", r310["B_canonical_det_in_Kbar2"], "sin2:", r310["sin2_theta_W_tree"])
    print("Operators under P = q2 - Y = -(B-L):", r310["operators_under_P"])
    print("4D Anomalies with 3 nu^c:", r310["anomalies_under_P_with_3nu_c"])
    print("Local 4D smoothness (generic, d1=0):", r310["local_4d_bad_charts_generic_mod_32003"], r310["local_4d_bad_charts_d1_zero_mod_32003"])
