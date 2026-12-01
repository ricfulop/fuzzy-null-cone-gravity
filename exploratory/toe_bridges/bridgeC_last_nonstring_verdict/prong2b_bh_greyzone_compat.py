#!/usr/bin/env python3
"""Prong 2B: Bekenstein-Hawking Entropy, Attack 1 Zero-Truncation, Attack 4 Non-Projective,
and Moonshot 1 Minimal-Greyzone Compatibility Audit of Moonshot 2's 3 Non-10D 4D Windows.

Evaluates exact 40-digit 4D EFT couplings (g0, a3, f0, g4, |g3|) for:
  - Ctrl_VS_typeII, Ctrl_VS_heterotic, NegCtrl_GR_R3_a3_0.65
  - Window (i): Parity-split all-plus VS + c_h H_3^(2) (literal and Regge-safe)
  - Window (ii): Massive single-minus Heterotic + c_g (stu)^2 S_{2,4} (h=0 and parity-split)
  - Window (iii): Parity-tuned Bosonic R^3 (a3 = 0.65, plus a3 scan)
and tests exact compatibility with:
  1. Attack 1 zero-truncation R=10/12 coupled 2x2 PSD islands (std, pg_gap4, no_j0) + dual functionals.
  2. Attack 2 BH-entropy absorption (r_min=0.84, beta=0.84, c_BH=0.5) at rho_max=2.0 and rho_max=1.0
     (Moonshot 1 purely absorptive greyzone ceiling & minimum greyzone L_1 weight W_grey_min).
  3. Attack 4 non-projective BH-entropy LP48 + 2x2 coupled SOCP32 islands.
"""

from __future__ import annotations

import math
import time
from typing import Any, Dict, List, Optional, Tuple

import mpmath as mp
import numpy as np

import common_bridgeC as cb


def compute_exact_4d_eft_table(dps: int = 40) -> Dict[str, Dict[str, float]]:
    """Compute exact 40-digit low-energy EFT invariants (g0, a3, f0_ms2, f0_as) for all models."""
    cb.load_moonshot2_modules()
    from core_moonshot2 import eval_H_gam_mp, eval_Skm_mp  # noqa: E402

    with mp.workdps(dps):
        g0_vs = 2 * mp.zeta(3)
        g0_het = g0_vs + 1
        g0_bos = g0_vs + 3
        s24_0 = eval_Skm_mp(mp.mpf("1e-12"), mp.mpf("2e-12"), 2, 2)
        h3_0 = eval_H_gam_mp(mp.mpf("1e-12"), mp.mpf("2e-12"), "3.0", m=2, dps=dps, N_cut=140, K_fit=14)

        specs = [
            ("Ctrl_VS_typeII", g0_vs, mp.mpf(0), mp.mpf(0)),
            ("Ctrl_VS_heterotic", g0_het, mp.mpf(0), mp.mpf(0)),
            ("NegCtrl_GR_R3_a3_0.65", mp.mpf(0), mp.mpf("0.65"), mp.mpf(0)),
            ("Win1_PureAllPlus_VS_10H3", g0_vs, mp.mpf(0), 10 * h3_0),
            ("Win1_ReggeSafe_VS_5H3_4H3", g0_vs + 5 * h3_0, mp.mpf(0), 4 * h3_0),
            ("Win1_Literal_VS_5H3_0.6_4H3", g0_vs + 5 * h3_0, mp.mpf(0), mp.mpf("0.6") * g0_vs + 4 * h3_0),
            ("Win2_Het_0.5gS24_h0", g0_het, mp.mpf(0), mp.mpf(0)),
            ("Win2_Het_3.25gS24_h0", g0_het, mp.mpf(0), mp.mpf(0)),
            ("Win2_Het_Literal_h0.5_0.2gS24", g0_het, mp.mpf(0), mp.mpf("0.5") * g0_het),
            ("Win3_Bosonic_ReggeSafe_a3_0.65", g0_bos + mp.mpf("0.5") * s24_0, mp.mpf("0.65"), mp.mpf("0.5") * (g0_bos - g0_vs) + mp.mpf("0.25") * s24_0),
            ("Win3_Bosonic_Literal_a3_0.65", g0_bos + mp.mpf("0.5") * s24_0, mp.mpf("0.65"), mp.mpf("0.5") * g0_bos + mp.mpf("0.25") * s24_0),
        ]

        out: Dict[str, Dict[str, float]] = {}
        for name, g0_v, a3_v, h0_v in specs:
            out[name] = {
                "g0": float(mp.re(g0_v)),
                "a3": float(mp.re(a3_v)),
                "a3_sq": float(mp.re(a3_v) ** 2),
                "h_lowE_0": float(mp.re(h0_v)),
                "f0": float(0.5 * mp.re(h0_v)),  # 2*f0*sigma2^2 convention
                "s24_0": float(mp.re(s24_0)),
                "h3_0": float(mp.re(h3_0)),
            }
        return out


def _eval_dual_margin(ctx: Dict[str, Any], c_raw: np.ndarray, g0: float, a3: float, f0: float) -> float:
    v_eft = (
        ctx["v_pole_f"]
        + float(g0) * ctx["v_g0_f"]
        + float(a3) * ctx["v_a3_f"]
        + float(a3 * a3) * ctx["v_a3sq_f"]
        + float(f0) * ctx["v_f0_f"]
    )
    vg0_scale = max(1e-15, abs(float(c_raw @ ctx["v_g0_f"])))
    return float(c_raw @ v_eft) / vg0_scale


def run_prong2b() -> Dict[str, Any]:
    t0 = time.time()
    cb.ensure_out_dirs()
    ups = cb.load_bh_and_greyzone_modules()
    esr, sis, c2, g4 = ups["esr"], ups["sis"], ups["c2"], ups["g4"]
    bh_np, sm1 = ups["bh_np"], ups["sm1"]

    eft_table = compute_exact_4d_eft_table(dps=40)
    print(f"[Prong 2B] Computed exact 40-digit EFT table for {len(eft_table)} models", flush=True)

    # 1. Attack 1 zero-truncation islands at R=10 and R=12 (std, pg_gap4, no_j0)
    ctx_r10 = esr.build_context(mode=esr.MODE_COUPLED, R=10, p_max_f=0.995, p_ir_f=0.01, min_j0_m2=0.0, n_m2=76, n_b=110, dps=60, j_max_discrete=36)
    ctx_r12 = esr.build_context(mode=esr.MODE_COUPLED, R=12, p_max_f=0.995, p_ir_f=0.01, min_j0_m2=0.0, n_m2=100, n_b=160, dps=60, j_max_discrete=40)

    a1_corners: Dict[str, Any] = {}
    dual_vecs: Dict[str, Dict[str, Any]] = {}
    for corner in ("std", "pg_gap4", "no_j0"):
        rg_max = sis.solve_coupled_socp_clarabel(ctx_r12, objective="g0_max", a3=0.0, corner=corner, audit_mp=False)
        rg_min = sis.solve_coupled_socp_clarabel(ctx_r10, objective="g0_min", a3=0.0, corner=corner, audit_mp=False)
        rf_max = sis.solve_coupled_socp_clarabel(ctx_r10, objective="f0_max", a3=0.0, corner=corner, audit_mp=False)
        rf_min = sis.solve_coupled_socp_clarabel(ctx_r10, objective="f0_min", a3=0.0, corner=corner, audit_mp=False)
        a3_r12, res_a3 = sis.solve_coupled_a3_max(ctx_r12, corner=corner, n_bisect=6, tol_a3=5e-3, audit_mp=False)
        # Also evaluate g0 bounds AT a3 = 0.65 (Bosonic Window (iii))
        rg_max_065 = sis.solve_coupled_socp_clarabel(ctx_r12, objective="g0_max", a3=0.65, corner=corner, audit_mp=False)
        rg_min_065 = sis.solve_coupled_socp_clarabel(ctx_r10, objective="g0_min", a3=0.65, corner=corner, audit_mp=False)

        a1_corners[corner] = {
            "r12_g0_max_a3_0": float(rg_max["obj_val"]),
            "r10_g0_min_a3_0": float(rg_min["obj_val"]),
            "r10_f0_min": float(rf_min["obj_val"]),
            "r10_f0_max": float(rf_max["obj_val"]),
            "r12_a3_max": float(a3_r12),
            "r12_a3_sq_max": float(a3_r12 ** 2),
            "r12_g0_max_at_a3_0p65": float(rg_max_065["obj_val"]) if rg_max_065["feasible"] else None,
            "r10_g0_min_at_a3_0p65": float(rg_min_065["obj_val"]) if rg_min_065["feasible"] else None,
        }
        dual_vecs[corner] = {
            "c_r12_g0max": np.asarray(rg_max["c_raw"], dtype=np.float64),
            "c_r10_g0min": np.asarray(rg_min["c_raw"], dtype=np.float64),
            "c_r10_f0min": np.asarray(rf_min["c_raw"], dtype=np.float64),
            "c_r10_f0max": np.asarray(rf_max["c_raw"], dtype=np.float64),
        }
        print(f"  [Attack 1 {corner:<8s}] g0 in [{a1_corners[corner]['r10_g0_min_a3_0']:.4f}, {a1_corners[corner]['r12_g0_max_a3_0']:.4f}], a3<={a3_r12:.4f}, g0(a3=0.65)<={a1_corners[corner]['r12_g0_max_at_a3_0p65']:.4f}", flush=True)

    # Check direct inclusion + exact dual margin for each model
    attack1_model_audit: Dict[str, Any] = {}
    for mname, eft in eft_table.items():
        inc = {}
        margins = {}
        for corner, bd in a1_corners.items():
            g0, a3, f0 = eft["g0"], eft["a3"], eft["f0"]
            g_lo = bd["r10_g0_min_at_a3_0p65"] if abs(a3 - 0.65) < 1e-6 else bd["r10_g0_min_a3_0"]
            g_hi = bd["r12_g0_max_at_a3_0p65"] if abs(a3 - 0.65) < 1e-6 else bd["r12_g0_max_a3_0"]
            ok = (
                (g_lo is not None and g0 >= g_lo - 1e-5)
                and (g_hi is not None and g0 <= g_hi + 1e-5)
                and (abs(a3) <= bd["r12_a3_max"] + 1e-5)
                and (f0 >= bd["r10_f0_min"] - 1e-5)
                and (f0 <= bd["r10_f0_max"] + 1e-5)
            )
            inc[corner] = bool(ok)
            # Evaluate dual margins at R=12/R=10
            m_gmax = _eval_dual_margin(ctx_r12, dual_vecs[corner]["c_r12_g0max"], g0, a3, f0)
            m_gmin = _eval_dual_margin(ctx_r10, dual_vecs[corner]["c_r10_g0min"], g0, a3, f0)
            margins[corner] = {"g0max_margin": m_gmax, "g0min_margin": m_gmin}
        attack1_model_audit[mname] = {"eft": eft, "inside_island": inc, "dual_margins": margins}

    # 2. Attack 2 BH-entropy + Moonshot 1 greyzone bounds (beta=0.84, c_BH=0.5, ir_rs_plus_uv, r_min=0.84)
    basis_r8 = c2.build_smearing_basis(R=8, p_ir=0.01, p_max=0.85)
    a2_scans: Dict[str, List[Dict[str, Any]]] = {}
    for tag, rho_max in [("BH_rho2.0", 2.0), ("BH_Moonshot1_rho1.0", 1.0)]:
        pts = []
        for gn in (0.005, 0.02, 0.05, 0.10, 0.25, 0.50, 0.80):
            sys_uv, _, vr1, vr2, geom = sm1.build_attack2_system(
                ups, basis_r8, G_N=gn, r_min=0.84, b_min=2.0, j_eik_min=20,
                eik_model="ir_rs_plus_uv", s_grid_max=320.0, n_s_main=65, n_s_tail=15, j_disc_cap=64, b_bins_per_s=16,
            )
            bm = sm1.build_attack2_bounds_and_masks(
                sys_uv, geom, gn, beta=0.84, c_BH=0.5, e_min_over_m_new=1.0, rho_max_grey=rho_max,
            )
            r_gmax = sm1.solve_attack2_lp_general(ups, sys_uv, vr1, obj_kind="g0_max", rho_lo=bm["rho_lo"], rho_hi=bm["rho_hi"])
            if not r_gmax["feasible"]:
                pts.append({"G_N": gn, "M_over_MPl_std": math.sqrt(gn), "feasible": False})
                continue
            r_gmin = sm1.solve_attack2_lp_general(ups, sys_uv, vr1, obj_kind="g0_min", rho_lo=bm["rho_lo"], rho_hi=bm["rho_hi"])
            r_a3sq = sm1.solve_attack2_lp_general(ups, sys_uv, vr1, obj_kind="a3sq_max", rho_lo=bm["rho_lo"], rho_hi=bm["rho_hi"])
            # Also check 2x2 SDP g0 bounds at a3=0.65 (Bosonic) and a3=0.0 (VS/Het)
            r_gmax_065 = sm1.solve_attack2_lp_general(ups, sys_uv, vr1, obj_kind="g0_max_at_a3sq", fixed_a3sq=0.4225, rho_lo=bm["rho_lo"], rho_hi=bm["rho_hi"])
            r_gmin_065 = sm1.solve_attack2_lp_general(ups, sys_uv, vr1, obj_kind="g0_min_at_a3sq", fixed_a3sq=0.4225, rho_lo=bm["rho_lo"], rho_hi=bm["rho_hi"])
            c_l1 = sm1.build_attack2_grey_weights(sys_uv, geom, bm["grey_mask"], "l1")
            r_wmin = sm1.solve_attack2_lp_general(ups, sys_uv, vr1, obj_kind="min_weighted_rho", c_rho=c_l1, rho_lo=bm["rho_lo"], rho_hi=bm["rho_hi"])
            # Evaluate dual gap & model containment
            g_lo, g_hi = float(r_gmin["g0_val"]), float(r_gmax["g0_val"])
            a3_hi = math.sqrt(max(0.0, float(r_a3sq["a3sq_val"])))
            g_lo_065 = float(r_gmin_065["g0_val"]) if r_gmin_065["feasible"] else None
            g_hi_065 = float(r_gmax_065["g0_val"]) if r_gmax_065["feasible"] else None
            pts.append({
                "G_N": gn,
                "M_over_MPl_std": math.sqrt(gn),
                "M_over_MPl_red": math.sqrt(8.0 * math.pi * gn),
                "feasible": True,
                "g0_min": g_lo,
                "g0_max": g_hi,
                "a3_abs_max": a3_hi,
                "g0_min_at_a3_0p65": g_lo_065,
                "g0_max_at_a3_0p65": g_hi_065,
                "min_greyzone_L1_weight": float(r_wmin["primal_val"]) if r_wmin["feasible"] else None,
                "vs_inside": bool(g_lo - 1e-4 <= eft_table["Ctrl_VS_typeII"]["g0"] <= g_hi + 1e-4),
                "het_win2_inside": bool(g_lo - 1e-4 <= eft_table["Win2_Het_0.5gS24_h0"]["g0"] <= g_hi + 1e-4),
                "bos_win3_inside": bool(g_lo_065 is not None and g_hi_065 is not None and g_lo_065 - 1e-4 <= eft_table["Win3_Bosonic_ReggeSafe_a3_0.65"]["g0"] <= g_hi_065 + 1e-4),
            })
        a2_scans[tag] = pts
        print(f"  [Attack 2 {tag}] feasible G_N points: {[p['G_N'] for p in pts if p['feasible']]}", flush=True)

    # Exact BH-entropy M_max / M_Pl,std bisection pinned to each window's (g0, a3)
    # Using Attack 2 exact bisection on G_N when imposing fixed_a3sq = a3^2 and g0 check!
    pinned_ceilings: Dict[str, Any] = {}
    for wname, mkey in [
        ("Ctrl_VS_typeII", "Ctrl_VS_typeII"),
        ("Win1_VS_5H3", "Win1_ReggeSafe_VS_5H3_4H3"),
        ("Win2_Het_gS24", "Win2_Het_0.5gS24_h0"),
        ("Win3_Bosonic_a3_0.65", "Win3_Bosonic_ReggeSafe_a3_0.65"),
    ]:
        g0_t = eft_table[mkey]["g0"]
        a3sq_t = eft_table[mkey]["a3_sq"]
        pinned_ceilings[wname] = {}
        for rho_max in (2.0, 1.0):
            def _chk_win(gn: float) -> Tuple[bool, Dict[str, Any]]:
                sys_u, _, vr1, _, geom = sm1.build_attack2_system(
                    ups, basis_r8, G_N=gn, r_min=0.84, b_min=2.0, j_eik_min=20,
                    eik_model="ir_rs_plus_uv", s_grid_max=320.0, n_s_main=65, n_s_tail=15, j_disc_cap=64, b_bins_per_s=16,
                )
                bm = sm1.build_attack2_bounds_and_masks(sys_u, geom, gn, beta=0.84, c_BH=0.5, e_min_over_m_new=1.0, rho_max_grey=rho_max)
                r_hi = sm1.solve_attack2_lp_general(ups, sys_u, vr1, obj_kind="g0_max_at_a3sq", fixed_a3sq=a3sq_t, rho_lo=bm["rho_lo"], rho_hi=bm["rho_hi"])
                r_lo = sm1.solve_attack2_lp_general(ups, sys_u, vr1, obj_kind="g0_min_at_a3sq", fixed_a3sq=a3sq_t, rho_lo=bm["rho_lo"], rho_hi=bm["rho_hi"])
                ok = bool(r_hi["feasible"] and r_lo["feasible"] and (float(r_lo["g0_val"]) - 1e-5 <= g0_t <= float(r_hi["g0_val"]) + 1e-5))
                return ok, {
                    "feasible": ok,
                    "g0_min": float(r_lo["g0_val"]) if r_lo["feasible"] else None,
                    "g0_max": float(r_hi["g0_val"]) if r_hi["feasible"] else None,
                }
            bres = sm1.bisect_monotone_threshold(_chk_win, 0.01, 1.2, feasible_at_low=True, log_mid=False, n_bisect=9, expand_lo_min=1e-4)
            gn_f = bres["x_feas"]
            pinned_ceilings[wname][f"rho_{rho_max:.1f}"] = {
                "gn_max_feas": gn_f,
                "M_max_over_MPl_std": math.sqrt(gn_f) if gn_f else 0.0,
                "M_max_over_MPl_red": math.sqrt(8.0 * math.pi * gn_f) if gn_f else 0.0,
                "status": bres["status"],
                "feas_info": bres.get("feas_info"),
                "infeas_info": bres.get("infeas_info"),
            }
        print(f"  [Pinned BH Ceiling {wname:<22s}] rho=2.0 -> {pinned_ceilings[wname]['rho_2.0']['M_max_over_MPl_std']:.4f} M_Pl,std; rho=1.0 -> {pinned_ceilings[wname]['rho_1.0']['M_max_over_MPl_std']:.4f} M_Pl,std", flush=True)

    # 3. Attack 4 Non-Projective BH-entropy LP48 + 2x2 SOCP32 bounds at fixed k2 = 8*pi*G_N
    cfg_lp48 = g4.SamplingConfig(Jmax=48, Na_low=16, Na_mid=6, Nmu=180, Na_high=0, min_j0_m2=1.0, mode="mhv_lp", nonproj=True)
    sys_lp48 = g4.build_4d_system(cfg_lp48)
    cfg_socp32 = g4.SamplingConfig(Jmax=32, Na_low=11, Na_mid=4, Nmu=140, Na_high=0, min_j0_m2=1.0, rules=("B1_2", "B3_2", "B2_3", "B3_4", "B1_4", "B4_2", "B5_2"), mode="coupled_socp", nonproj=True)
    sys_socp32 = g4.build_4d_system(cfg_socp32)

    a4_results: Dict[str, Any] = {"LP48": [], "SOCP32": []}
    for k2v in (0.5, 1.5, 3.0, 5.0):
        rlp_max = bh_np.solve_bh_mhv_lp(sys_lp48, "g4_max", k2v, beta=0.84, c_BH=0.5)
        rlp_min = bh_np.solve_bh_mhv_lp(sys_lp48, "g4_min", k2v, beta=0.84, c_BH=0.5)
        rlp_q3 = bh_np.solve_bh_mhv_lp(sys_lp48, "q3_max", k2v, beta=0.84, c_BH=0.5)
        a4_results["LP48"].append({
            "k2": k2v, "M_over_MPl_red": math.sqrt(k2v), "M_over_MPl_std": math.sqrt(k2v / (8.0 * math.pi)),
            "g0_equiv_min": float(rlp_min["eft"]["g4"] / k2v) if rlp_min["feasible"] else None,
            "g0_equiv_max": float(rlp_max["eft"]["g4"] / k2v) if rlp_max["feasible"] else None,
            "a3_abs_max": float(0.5 * rlp_q3["g3_abs"]) if rlp_q3["feasible"] else None,
        })
        rs_max = bh_np.solve_bh_coupled_socp(sys_socp32, "g4_max", k2v, beta=0.84, c_BH=0.5)
        rs_min = bh_np.solve_bh_coupled_socp(sys_socp32, "g4_min", k2v, beta=0.84, c_BH=0.5)
        rs_q3 = bh_np.solve_bh_coupled_socp(sys_socp32, "q3_max", k2v, beta=0.84, c_BH=0.5)
        a4_results["SOCP32"].append({
            "k2": k2v, "M_over_MPl_red": math.sqrt(k2v), "M_over_MPl_std": math.sqrt(k2v / (8.0 * math.pi)),
            "g0_equiv_min": float(rs_min["eft"]["g4"] / k2v) if rs_min["feasible"] else None,
            "g0_equiv_max": float(rs_max["eft"]["g4"] / k2v) if rs_max["feasible"] else None,
            "a3_abs_max": float(0.5 * rs_q3["g3_abs"]) if rs_q3["feasible"] else None,
        })

    # Clean non-JSON numpy items
    payload = {
        "eft_table_40digit": eft_table,
        "attack1_corners_r10_r12": a1_corners,
        "attack1_model_audit": attack1_model_audit,
        "attack2_bh_and_moonshot1_scans": a2_scans,
        "attack2_pinned_bh_ceilings": pinned_ceilings,
        "attack4_nonproj_bh_islands": a4_results,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    out_p = cb.save_json("prong2b_bh_greyzone_compat_results.json", payload)
    cb.append_decision(
        "Prong2B",
        "Completed Attack 1 R=10/12 + Attack 2 BH-entropy (beta=0.84) + Moonshot 1 (rho_max=1.0) + Attack 4 SOCP32/LP48 compatibility audit",
        "Quantify EFT island survival, dual margins, and maximum UV cutoff scale M_max/M_Pl under BH absorption and absorptive greyzones",
        f"R12 no_j0 g0<={a1_corners['no_j0']['r12_g0_max_a3_0']:.4f}; NegCtrl_GR_R3 inside_std={attack1_model_audit['NegCtrl_GR_R3_a3_0.65']['inside_island']['std']}",
        f"Win3_Bos_rho2.0 M_max={pinned_ceilings['Win3_Bosonic_a3_0.65']['rho_2.0']['M_max_over_MPl_std']:.4f}, "
        f"Win2_Het_rho1.0 M_max={pinned_ceilings['Win2_Het_gS24']['rho_1.0']['M_max_over_MPl_std']:.4f}",
    )
    print(f"=== Prong 2B Complete ({payload['elapsed_sec']}s) -> {out_p} ===", flush=True)
    return payload


if __name__ == "__main__":
    run_prong2b()
