"""Probe K4: Complete moduli inventory and exact 4D N=1 SUGRA dilaton stabilization analysis (F1/F5 vs F2/F6)."""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any

import numpy as np
import sympy as sp

from spectra import (
    F1_SPECTRUM,
    F2_SPECTRUM,
    F5_SPECTRUM,
    F6_SPECTRUM,
    MatterRow,
    write_strict_json,
)

HERE = Path(__file__).resolve().parent


def _hidden_beta_f1_f5(rows: tuple[MatterRow, ...]) -> dict[str, Any]:
    """Compute exact 1-loop SU(3)_1 hidden beta function b_0 = 3 N_c - N_f."""
    n3 = sum(r.multiplicity for r in rows if r.hid_rep == "3")
    n3b = sum(r.multiplicity for r in rows if r.hid_rep == "3bar")
    assert n3 == n3b
    b0_bare = 9 - n3
    return {
        "hidden_group": "SU(3)_1",
        "N_c": 3,
        "N_f_bare": n3,
        "b0_bare": b0_bare,
        "b0_pure_sym_upper_bound": 9,
        "asymptotically_free_bare": b0_bare > 0,
        "condensate_count": 1,
    }


def _hidden_beta_f2_f6(rows: tuple[MatterRow, ...]) -> dict[str, Any]:
    """Compute exact 1-loop SU(2)_a x SU(2)_b hidden beta functions b_0 = 6 - n_pairs."""
    n2a = sum(r.multiplicity * r.hid_dynkin_2t()[0] for r in rows)
    n2b = sum(r.multiplicity * r.hid_dynkin_2t()[1] for r in rows)
    assert n2a % 2 == 0 and n2b % 2 == 0
    nf_a_bare = n2a // 2
    nf_b_bare = n2b // 2
    b_a_bare = 6 - nf_a_bare
    b_b_bare = 6 - nf_b_bare
    # After <S0> lifts U-sector doublets (1 pair of SU(2)_a, 2 pairs of SU(2)_b)
    b_a_after_s0 = b_a_bare + 1
    b_b_after_s0 = b_b_bare + 2
    # After bare Q=0 mass lifts Hab_T2p * Hab_T2m (2 pairs of SU(2)_a, 2 pairs of SU(2)_b)
    b_a_after_hab = b_a_after_s0 + 2
    b_b_after_hab = b_b_after_s0 + 2
    return {
        "hidden_group": "SU(2)_a(1) x SU(2)_b(1)",
        "N_c_each": 2,
        "doublets_bare": {"SU(2)_a": n2a, "SU(2)_b": n2b},
        "N_f_bare": {"SU(2)_a": nf_a_bare, "SU(2)_b": nf_b_bare},
        "b0_bare": {"SU(2)_a": b_a_bare, "SU(2)_b": b_b_bare},
        "b0_after_S0_lift": {"SU(2)_a": b_a_after_s0, "SU(2)_b": b_b_after_s0},
        "b0_after_S0_and_Hab_lift": {"SU(2)_a": b_a_after_hab, "SU(2)_b": b_b_after_hab},
        "both_asymptotically_free_bare": (b_a_bare > 0 and b_b_bare > 0),
        "condensate_count": 2,
    }


def verify_single_condensate_runaway() -> dict[str, Any]:
    """Exact 4D N=1 SUGRA single-condensate Dine-Seiberg runaway theorem for F1/F5."""
    x = sp.Symbol("x", positive=True)  # x = 2 * a * s > 0
    v_dimless = ((x + 1) ** 2 - 3) * sp.exp(-x) / x
    dv_dx = sp.factor(sp.diff(v_dimless, x))
    expected_dv = -(x + 1) * (x**2 - 2) * sp.exp(-x) / (x**2)
    assert sp.simplify(dv_dx - expected_dv) == 0

    sols = sp.solve(sp.Eq(dv_dx, 0), x)
    assert len(sols) == 1 and sp.simplify(sols[0] - sp.sqrt(2)) == 0
    x_star = float(sp.N(sols[0], 20))
    v_star = float(sp.N(v_dimless.subs(x, sp.sqrt(2)), 20))
    v_star_exact = float(sp.N(2 * sp.exp(-sp.sqrt(2)), 20))
    assert abs(v_star - v_star_exact) < 1e-15
    d2v_star = float(sp.N(sp.diff(v_dimless, x, 2).subs(x, sp.sqrt(2)), 20))
    assert d2v_star < 0

    return {
        "kahler": "K = -ln(S + Sbar)",
        "superpotential": "W = A * exp(-a * S)",
        "dimensionless_variable": "x = 2 * a * Re(S) > 0",
        "V_over_a_absA_sq": "((x + 1)^2 - 3) * exp(-x) / x",
        "dV_dx_factored": "-(x + 1) * (x^2 - 2) * exp(-x) / x^2",
        "unique_positive_critical_point_x_star": round(x_star, 12),
        "critical_point_exact_formula": "sqrt(2)",
        "V_at_x_star_exact_formula": "2 * exp(-sqrt(2))",
        "V_at_x_star": round(v_star, 12),
        "d2V_dx2_at_x_star": round(d2v_star, 12),
        "critical_point_type": "UNSTABLE_GLOBAL_MAXIMUM",
        "local_minima_count_on_positive_reals": 0,
        "limits": {
            "x_to_0_plus": "-infinity (strong-coupling collapse)",
            "x_to_plus_infinity": "0+ from above (weak-coupling runaway)",
        },
    }


def verify_f2_holomorphic_meson_protection_and_gauge_invariance() -> dict[str, Any]:
    """Prove 5*Q_3 - Q_4 <= 0 on all F2/F6 singlets vs +30 on -(Hb_T2p + Hb_T2m) and check instanton Q_3 invariance."""
    f2_by = {r.name: r for r in F2_SPECTRUM}
    f6_by = {r.name: r for r in F6_SPECTRUM}

    def inv_5q3_minus_q4(q: tuple[int, int, int, int]) -> int:
        return 5 * q[2] - q[3]

    f2_singlet_vals = {
        nm: inv_5q3_minus_q4(f2_by[nm].charges)
        for nm in ("S0", "ST3_p", "ST3_m", "ST6_p", "ST6_m")
    }
    f6_extra_vals = {
        nm: inv_5q3_minus_q4(f6_by[nm].charges)
        for nm in ("SF6_p", "SF6_m")
    }
    hb_t2_sum_q = tuple(f2_by["Hb_T2p"].charges[a] + f2_by["Hb_T2m"].charges[a] for a in range(4))
    required_singlet_q = tuple(-x for x in hb_t2_sum_q)
    required_inv = inv_5q3_minus_q4(required_singlet_q)  # +30

    assert all(v <= 0 for v in f2_singlet_vals.values())
    assert all(v <= 0 for v in f6_extra_vals.values())
    assert required_inv == 30

    # Instanton Q_3 charges: sum_{doublets} (2*T(2)) * Q_3 = +6 for both SU(2)_a and SU(2)_b
    inst_q3_a = sum(r.multiplicity * r.hid_dynkin_2t()[0] * r.charges[2] for r in F2_SPECTRUM)
    inst_q3_b = sum(r.multiplicity * r.hid_dynkin_2t()[1] * r.charges[2] for r in F2_SPECTRUM)
    q3_s0 = f2_by["S0"].charges[2]
    q3_m = hb_t2_sum_q[2]
    # W_a = 2*(m_ab^2 * S0 * exp(-2 pi S))^{1/2}: Q_3(S0 * exp(-2 pi S)) = -6 + 6 = 0
    # W_b = (m_ab^2 * S0^2 / M) * exp(-2 pi S): Q_3(S0^2 * M^{-1} * exp(-2 pi S)) = -12 - (-6) + 6 = 0
    wa_q3_sum = q3_s0 + inst_q3_a
    wb_q3_sum = 2 * q3_s0 - q3_m + inst_q3_b
    assert inst_q3_a == 6 and inst_q3_b == 6
    assert wa_q3_sum == 0 and wb_q3_sum == 0

    return {
        "holomorphic_invariant": "5*Q_3 - Q_4",
        "f2_singlet_values": f2_singlet_vals,
        "f6_extra_singlet_values": f6_extra_vals,
        "hb_t2_bilinear_charge": list(hb_t2_sum_q),
        "required_lifting_monomial_charge": list(required_singlet_q),
        "required_5q3_minus_q4": required_inv,
        "hb_t2_unliftable_by_any_holomorphic_singlet_monomial": True,
        "effective_light_flavors_after_S0_and_Hab_lift": {"SU(2)_a": 0, "SU(2)_b": 1},
        "effective_exponents_in_S_eq_inv_alpha_hid": {
            "a_a_exact": "pi",
            "a_b_exact": "2*pi",
            "exponent_ratio_a_b_over_a_a": 2,
        },
        "instanton_u1_3_gauge_invariance": {
            "instanton_Q3_SU2a": inst_q3_a,
            "instanton_Q3_SU2b": inst_q3_b,
            "Q3_S0": q3_s0,
            "Q3_meson_M": q3_m,
            "Wa_arg_Q3_sum": wa_q3_sum,
            "Wb_Q3_sum": wb_q3_sum,
            "both_nonperturbative_superpotentials_exact_U1_invariant": True,
        },
    }


def analyze_f2_racetrack_and_coupled_sugra() -> dict[str, Any]:
    """Solve exact F2 fixed-prefactor 2-condensate racetrack and coupled (S, S0, Hb_T2) 4D N=1 SUGRA."""
    # Exact heterotic FI scale at alpha_GUT^{-1} = 24 => s = 1/alpha_hid = 8.0
    # Tr(Q_3) = 72, r_3 = 1/(3*sqrt(2)) => Tr(Q_3_hat) = 12*sqrt(2)
    # g_hid^2 = 4*pi/s => xi_FI / M_P^2 = (g_hid^2 / (192*pi^2)) * Tr(Q_3_hat)
    # D_3_hat = -sqrt(2) |S0|^2 - (1/sqrt(2)) (|Hb_+|^2 + |Hb_-|^2) + xi_FI = 0
    # => |S0|^2 + |Hb|^2 = xi_FI / sqrt(2) = 1 / (4 * pi * s) = 1 / (32 * pi) at s = 8!
    s_ref = 8.0
    r3 = 1.0 / (3.0 * math.sqrt(2.0))
    tr_q3_hat = 72.0 * r3
    g_hid_sq_ref = 4.0 * math.pi / s_ref
    xi_fi_ref = (g_hid_sq_ref / (192.0 * math.pi**2)) * tr_q3_hat
    v_fi_sq_ref = xi_fi_ref / (6.0 * r3)
    v_fi_ref = math.sqrt(v_fi_sq_ref)
    # Exact analytic check: v_fi_sq = (4*pi/s) * (12*sqrt(2)) / (192*pi^2 * sqrt(2)) = 1 / (4 * pi * s)
    assert abs(v_fi_sq_ref - 1.0 / (4.0 * math.pi * s_ref)) < 1e-15

    # Symbolic 2x2 canonical Hessian for W = A1 e^{-a1 S} - A2 e^{-a2 S} at SUSY AdS point D_S W = 0
    s_sym, th_sym, a1_sym, a2_sym, A1_sym, A2_sym = sp.symbols("s th a1 a2 A1 A2", real=True, positive=True)
    c1 = 2 * a1_sym * s_sym + 1
    c2 = 2 * a2_sym * s_sym + 1
    V_st = (1 / (2 * s_sym)) * (
        (c1**2 - 3) * A1_sym**2 * sp.exp(-2 * a1_sym * s_sym)
        + (c2**2 - 3) * A2_sym**2 * sp.exp(-2 * a2_sym * s_sym)
        - 2 * (c1 * c2 - 3) * A1_sym * A2_sym * sp.exp(-(a1_sym + a2_sym) * s_sym) * sp.cos((a2_sym - a1_sym) * th_sym)
    )
    dV_ds_expr = sp.diff(V_st, s_sym)
    Hss_expr = sp.diff(V_st, s_sym, 2)
    Htt_expr = sp.diff(V_st, th_sym, 2)
    Hst_expr = sp.diff(V_st, s_sym, th_sym)

    a1_val = math.pi
    a2_val = 2.0 * math.pi
    scan_rows = []
    for alpha_gut_inv in (18.0, 20.0, 24.0, 25.0, 30.0):
        s0 = alpha_gut_inv / 3.0
        R_req = ((2.0 * a1_val * s0 + 1.0) / (2.0 * a2_val * s0 + 1.0)) * math.exp((a2_val - a1_val) * s0)
        subs_pt = {s_sym: s0, th_sym: 0.0, a1_sym: a1_val, a2_sym: a2_val, A1_sym: 1.0, A2_sym: R_req}
        V0 = float(V_st.subs(subs_pt))
        dVs = float(dV_ds_expr.subs(subs_pt))
        Hss = float(Hss_expr.subs(subs_pt))
        Htt = float(Htt_expr.subs(subs_pt))
        Hst = float(Hst_expr.subs(subs_pt))
        assert abs(dVs) < 1e-20 and abs(Hst) < 1e-20
        m32_sq = -V0 / 3.0
        ms_sq_ratio = (2.0 * s0**2 * Hss) / m32_sq
        mt_sq_ratio = (2.0 * s0**2 * Htt) / m32_sq
        assert ms_sq_ratio > 0.0 and mt_sq_ratio > 0.0

        # EFT scales at m_ab = M_str = 1, v0 = v_fi(s0) = 1/sqrt(4*pi*s0)
        v0 = 1.0 / math.sqrt(4.0 * math.pi * s0)
        lam_a = (v0 ** (1.0 / 6.0)) * math.exp(-math.pi * s0 / 3.0)
        lam_b = (v0 ** (2.0 / 5.0)) * math.exp(-2.0 * math.pi * s0 / 5.0)
        A1_eff = 2.0 * math.sqrt(v0)
        A2_req_eff = R_req * A1_eff
        M_req = (v0**2) / A2_req_eff
        vb_req = math.sqrt(M_req)
        vb_over_lam_b = vb_req / lam_b
        loop_ctrl = 2.0 / (4.0 * math.pi * s0)

        scan_rows.append(
            {
                "alpha_gut_inv": alpha_gut_inv,
                "s_star_inv_alpha_hid": round(s0, 6),
                "required_prefactor_ratio_A2_over_A1": R_req,
                "log10_R_required": round(math.log10(R_req), 4),
                "canonical_ms_sq_over_m32_sq": round(ms_sq_ratio, 3),
                "canonical_mtheta_sq_over_m32_sq": round(mt_sq_ratio, 3),
                "hessian_positive_definite": True,
                "loop_control_Nc_alpha_hid_over_4pi": round(loop_ctrl, 6),
                "v_fi_over_Mp": round(v0, 6),
                "Lambda_a_over_Mstr": lam_a,
                "Lambda_b_over_Mstr": lam_b,
                "vb_req_over_Mstr": vb_req,
                "vb_req_over_Lambda_b": round(vb_over_lam_b, 6),
                "canonical_kahler_control_vb_gt_Lambda_b": vb_over_lam_b > 1.0,
            }
        )

    # Coupled 4D N=1 SUGRA minimization along compact FI D-flat locus |S0|^2 + |Hb|^2 = v_fi(s)^2
    # Evaluate over s = 1, 2, 4, 6, 8, 10 to prove strict runaway V_min(s) -> 0+ as s -> infinity
    def v_sugra_coupled(s_val: float, chi_val: float) -> float:
        v_fi = 1.0 / math.sqrt(4.0 * math.pi * s_val)
        v0_v = v_fi * math.cos(chi_val)
        vb_v = v_fi * math.sin(chi_val)
        e_k = math.exp(v0_v**2 + 2.0 * vb_v**2) / (2.0 * s_val)
        Wa = 2.0 * math.sqrt(v0_v) * math.exp(-math.pi * s_val)
        Wb = (v0_v**2 / vb_v**2) * math.exp(-2.0 * math.pi * s_val)
        W = Wa - Wb
        W_S = -math.pi * Wa + 2.0 * math.pi * Wb
        D_S = W_S - W / (2.0 * s_val)
        W_v0 = (1.0 / math.sqrt(v0_v)) * math.exp(-math.pi * s_val) - (2.0 * v0_v / vb_v**2) * math.exp(
            -2.0 * math.pi * s_val
        )
        W_hb = (v0_v**2 / vb_v**3) * math.exp(-2.0 * math.pi * s_val)
        D_v0 = W_v0 + v0_v * W
        D_hb = W_hb + vb_v * W
        return e_k * (4.0 * s_val**2 * D_S**2 + D_v0**2 + 2.0 * D_hb**2 - 3.0 * W**2)

    chis = np.concatenate(
        [np.logspace(-8, -1, 300), np.linspace(0.1, math.pi / 2.0 - 1e-4, 400)]
    )
    coupled_profile = []
    for s_val in (1.0, 2.0, 3.0, 4.0, 6.0, 8.0, 10.0):
        vals = [v_sugra_coupled(s_val, float(c)) for c in chis]
        best_i = int(np.argmin(vals))
        c_best = float(chis[best_i])
        v_fi = 1.0 / math.sqrt(4.0 * math.pi * s_val)
        v0_best = v_fi * math.cos(c_best)
        vb_best = v_fi * math.sin(c_best)
        lam_a = (v0_best ** (1.0 / 6.0)) * math.exp(-math.pi * s_val / 3.0)
        coupled_profile.append(
            {
                "s_inv_alpha_hid": s_val,
                "alpha_gut_inv": round(3.0 * s_val, 3),
                "chi_min_rad": round(c_best, 6),
                "v0_min_over_Mp": round(v0_best, 6),
                "vb_min_over_Mp": round(vb_best, 6),
                "v0_over_Lambda_a": v0_best / lam_a,
                "V_sugra_min": vals[best_i],
                "asymp_4pi_exp_minus_2pi_s": 4.0 * math.pi * math.exp(-2.0 * math.pi * s_val),
            }
        )

    strictly_decreasing = all(
        coupled_profile[i + 1]["V_sugra_min"] < coupled_profile[i]["V_sugra_min"]
        for i in range(len(coupled_profile) - 1)
    )
    all_positive = all(row["V_sugra_min"] > 0.0 for row in coupled_profile)
    assert strictly_decreasing and all_positive

    return {
        "heterotic_fi_scale_at_alpha_gut_inv_24": {
            "Tr_Q3_hat": round(tr_q3_hat, 6),
            "xi_FI_over_Mp_sq": round(xi_fi_ref, 6),
            "v_FI_over_Mp": round(v_fi_ref, 6),
            "exact_analytic_v_FI_sq": "1 / (4 * pi * s) = 1 / (32 * pi) at s = 8",
        },
        "fixed_prefactor_racetrack_scan": scan_rows,
        "eft_exponent_mismatch_theorem": {
            "vb_req_scaling": "exp(-pi * s / 2)",
            "Lambda_b_scaling": "exp(-2 * pi * s / 5)",
            "ratio_vb_req_over_Lambda_b_scaling": "exp(-pi * s / 10)",
            "all_gut_window_points_violate_canonical_kahler_control": all(
                not r["canonical_kahler_control_vb_gt_Lambda_b"] for r in scan_rows
            ),
        },
        "coupled_sugra_dflat_slice_profile": coupled_profile,
        "coupled_sugra_strictly_decreasing_runaway_to_zero_plus": strictly_decreasing and all_positive,
    }


def run_k4_audit() -> dict[str, Any]:
    moduli_inventory = {
        "geometric_torus_narain_moduli": 0,
        "geometric_freezing_reason": "Asymmetric Z_6 orbifold freezes all 6 internal torus Kähler/complex-structure Narain moduli.",
        "dilaton_S": 1,
        "gauge_neutral_untwisted_singlets_2_1_1_0000": 2,
        "gauge_neutral_adjoint_24_0000": 1,
        "charged_fi_singlets": {"F1": 8, "F2": 5, "F5": 8, "F6": 7},
        "unstabilized_flat_directions_remaining": [
            "2 neutral untwisted singlets 2(1,1)(0,0,0,0) (worldsheet flat directions b/g in Fig. 1 of hep-th/9701057v3)",
            "1 neutral adjoint 24(0,0,0,0) (GUT-breaking flat direction)",
            "AdS-to-dS uplift mechanism (not derived)",
        ],
    }

    betas = {
        "F1": _hidden_beta_f1_f5(F1_SPECTRUM),
        "F5": _hidden_beta_f1_f5(F5_SPECTRUM),
        "F2": _hidden_beta_f2_f6(F2_SPECTRUM),
        "F6": _hidden_beta_f2_f6(F6_SPECTRUM),
    }
    runaway = verify_single_condensate_runaway()
    f2_hol = verify_f2_holomorphic_meson_protection_and_gauge_invariance()
    f2_race = analyze_f2_racetrack_and_coupled_sugra()

    obstructed = (
        runaway["local_minima_count_on_positive_reals"] == 0
        and f2_hol["hb_t2_unliftable_by_any_holomorphic_singlet_monomial"]
        and f2_race["eft_exponent_mismatch_theorem"]["all_gut_window_points_violate_canonical_kahler_control"]
        and f2_race["coupled_sugra_strictly_decreasing_runaway_to_zero_plus"]
        and not betas["F6"]["both_asymptotically_free_bare"]
    )
    if not obstructed:
        raise RuntimeError("K4 structural checks failed unexpectedly")

    return {
        "schema": "wave25.XC2a.k4_dilaton_stabilization.v1",
        "probe": "K4_c1_dilaton_stabilization",
        "grade": "OBSTRUCTED_SCOPED",
        "moduli_inventory": moduli_inventory,
        "hidden_sector_beta_functions": betas,
        "f1_f5_single_condensate_runaway_theorem": runaway,
        "f2_holomorphic_meson_protection": f2_hol,
        "f2_racetrack_and_coupled_sugra": f2_race,
        "obstruction_statement": (
            "F1 and F5 have a single SU(3)_1 hidden condensate and obey the exact 4D N=1 SUGRA Dine-Seiberg "
            "runaway theorem (dV/dx = -(x+1)(x^2-2)e^{-x}/x^2, zero local minima on (0,inf)). "
            "In F2, the exact 5*Q_3 - Q_4 holomorphic invariant prevents lifting Hb_T2p*Hb_T2m (N_f^light(b)=1, "
            "a_b = 2*pi = 2*a_a), yielding a coupled (S, S0, Hb_T2) 4D N=1 SUGRA runaway V_min(s) ~ 4*pi*e^{-2*pi*s} -> 0+ "
            "along the compact FI D-flat locus, while a fixed-prefactor racetrack at alpha_GUT^-1 = 24 requires "
            "R = A_2/A_1 = 4.152e10 and forces v_b/Lambda_b ~ exp(-pi*s/10) = 0.036 << 1 (outside canonical Kahler control). "
            "In addition, 2(1,1)(0,0,0,0), adjoint 24, and dS uplift remain unstabilized (and F6 SU(2)_a is bare IR-free, b0=-1)."
        ),
    }


def main() -> None:
    result = run_k4_audit()
    out_path = HERE / "k4_dilaton_stabilization.json"
    digest = write_strict_json(out_path, result)
    r24 = next(
        row
        for row in result["f2_racetrack_and_coupled_sugra"]["fixed_prefactor_racetrack_scan"]
        if row["alpha_gut_inv"] == 24.0
    )
    print(
        f"K4 grade={result['grade']} R(24)={r24['required_prefactor_ratio_A2_over_A1']:.3e} "
        f"vb/Lam_b={r24['vb_req_over_Lambda_b']} sha256={digest[:16]}"
    )


if __name__ == "__main__":
    main()
