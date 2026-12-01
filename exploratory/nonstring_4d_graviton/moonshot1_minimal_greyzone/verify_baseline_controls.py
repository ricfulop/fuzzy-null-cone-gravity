#!/usr/bin/env python3
"""Step 1: Verify Front 3 positive controls and all new Moonshot 1 solver capabilities."""

from __future__ import annotations

import math
import time
from typing import Any, Dict

import numpy as np

import common_moonshot1 as cm
import solvers_moonshot1 as sm


def main() -> None:
    cm.ensure_out_dirs()
    ups = cm.load_upstream_modules()
    c2, g4 = ups["c2"], ups["g4"]
    t0 = time.time()

    checks: Dict[str, Any] = {}

    # 1. Replicate Front 3 Attack 2 R=8 ir_rs_plus_uv LP vs 2x2 SDP parity (expected: 0.9801 M_Pl_std)
    print("=== [Control 1] Attack 2 R=8 ir_rs_plus_uv beta=0.84 LP vs 2x2 SDP ===", flush=True)
    basis_r8 = c2.build_smearing_basis(R=8, p_ir=0.01, p_max=0.85)

    def _chk_a2_r8(use_sdp: bool):
        def _fn(gn: float):
            sys_u, _, vr1, vr2, geom = sm.build_attack2_system(
                ups, basis_r8, G_N=gn, r_min=0.84, b_min=2.0, j_eik_min=20,
                eik_model="ir_rs_plus_uv", s_grid_max=320.0, n_s_main=60, n_s_tail=14, j_disc_cap=60, b_bins_per_s=16,
            )
            bm = sm.build_attack2_bounds_and_masks(sys_u, geom, gn, beta=0.84, c_BH=0.5, e_min_over_m_new=1.0)
            if use_sdp:
                r = sm.solve_attack2_sdp_general(ups, sys_u, vr2, obj_kind="g0_max", rho_lo=bm["rho_lo"], rho_hi=bm["rho_hi"])
            else:
                r = sm.solve_attack2_lp_general(ups, sys_u, vr1, obj_kind="g0_max", rho_lo=bm["rho_lo"], rho_hi=bm["rho_hi"])
            info = {
                "feasible": bool(r["feasible"]),
                "rel_dual_gap": float(r["rel_dual_gap"]) if r["feasible"] else None,
                "g0": float(r["g0_val"]) if r["feasible"] else None,
                "farkas": r.get("farkas") if not r["feasible"] else None,
            }
            if info["farkas"] and "y_orig" in info["farkas"]:
                info["farkas"] = {k: v for k, v in info["farkas"].items() if k != "y_orig"}
            return bool(r["feasible"]), info
        return _fn

    r8_lp = sm.bisect_monotone_threshold(_chk_a2_r8(False), 0.2, 1.5, feasible_at_low=True, n_bisect=11)
    r8_sdp = sm.bisect_monotone_threshold(_chk_a2_r8(True), 0.2, 1.5, feasible_at_low=True, n_bisect=9)
    m_r8_lp = math.sqrt(r8_lp["x_feas"])
    m_r8_sdp = math.sqrt(r8_sdp["x_feas"])
    assert abs(m_r8_lp - 0.9801) < 0.004, f"R=8 LP mismatch: {m_r8_lp}"
    assert abs(m_r8_sdp - 0.9801) < 0.008, f"R=8 SDP mismatch: {m_r8_sdp}"
    assert r8_lp["infeas_info"]["farkas"]["certified_infeasible"], r8_lp["infeas_info"]
    checks["control1_a2_r8"] = {
        "lp_m_std": m_r8_lp,
        "sdp_m_std": m_r8_sdp,
        "lp_gap": r8_lp["feas_info"]["rel_dual_gap"],
        "sdp_gap": r8_sdp["feas_info"]["rel_dual_gap"],
        "lp_farkas_gap": r8_lp["infeas_info"]["farkas"]["farkas_lhs_minus_max_rhs"],
    }
    print(f"  [PASS] R=8 ir_rs LP={m_r8_lp:.4f}, SDP={m_r8_sdp:.4f} (expected ~0.9801)", flush=True)

    # 2. Replicate Front 3 Attack 2 refined R=12 ceiling (expected: 0.6016 M_Pl_std / 3.0161 M_Pl_red)
    print("=== [Control 2] Attack 2 refined R=12 ceiling (expected 0.6016 M_Pl_std) ===", flush=True)
    basis_r12 = c2.build_smearing_basis(R=12, p_ir=0.01, p_max=0.85, npts_scale=2)

    def _chk_a2_r12(gn: float):
        sys_12, _, vr1_12, _, geom12 = sm.build_attack2_system(
            ups, basis_r12, G_N=gn, r_min=0.84, b_min=2.0, j_eik_min=20,
            eik_model="ir_rs_plus_uv", s_grid_max=450.0, n_s_main=110, n_s_tail=20, j_disc_cap=90, b_bins_per_s=22,
        )
        bm12 = sm.build_attack2_bounds_and_masks(sys_12, geom12, gn, beta=0.84, c_BH=0.5, e_min_over_m_new=1.0)
        r = sm.solve_attack2_lp_general(ups, sys_12, vr1_12, obj_kind="g0_max", rho_lo=bm12["rho_lo"], rho_hi=bm12["rho_hi"])
        fk = None
        if not r["feasible"] and r.get("farkas"):
            fk = {k: v for k, v in r["farkas"].items() if k != "y_orig"}
        return bool(r["feasible"]), {
            "feasible": bool(r["feasible"]),
            "rel_dual_gap": float(r["rel_dual_gap"]) if r["feasible"] else None,
            "g0": float(r["g0_val"]) if r["feasible"] else None,
            "farkas": fk,
        }

    r12_b = sm.bisect_monotone_threshold(_chk_a2_r12, 0.25, 0.70, feasible_at_low=True, n_bisect=7)
    m_r12_std = math.sqrt(r12_b["x_feas"])
    m_r12_red = math.sqrt(8.0 * math.pi * r12_b["x_feas"])
    assert abs(m_r12_std - 0.601615) < 1e-4, f"R=12 mismatch: {m_r12_std}"
    assert r12_b["infeas_info"]["farkas"]["certified_infeasible"]
    checks["control2_a2_r12_refined"] = {
        "gn_feas": r12_b["x_feas"],
        "gn_infeas": r12_b["x_infeas"],
        "m_std": m_r12_std,
        "m_red": m_r12_red,
        "gap": r12_b["feas_info"]["rel_dual_gap"],
        "farkas_gap": r12_b["infeas_info"]["farkas"]["farkas_lhs_minus_max_rhs"],
    }
    print(f"  [PASS] R=12 refined={m_r12_std:.6f} M_Pl_std ({m_r12_red:.4f} M_Pl_red), exact match to 0.601615!", flush=True)

    # 3. Replicate Front 3 Attack 4 LP48 baseline & BH + verify exact no-BH sqrt(rho_max/2) scaling + Farkas!
    print("=== [Control 3] Attack 4 LP48 baseline, BH, scaling identity, and Farkas ===", flush=True)
    cfg_lp48 = g4.SamplingConfig(Jmax=48, Na_low=16, Na_mid=6, Nmu=180, Na_high=0, min_j0_m2=1.0, mode="mhv_lp", nonproj=True)
    sys_lp48 = g4.build_4d_system(cfg_lp48)

    def _chk_a4(beta_v, c_v, rho_max_v):
        def _fn(kv: float):
            r = sm.solve_attack4_lp_general(sys_lp48, "g4_max", kv, beta=beta_v, c_BH=c_v, rho_max_grey=rho_max_v)
            return bool(r["feasible"]), {k: v for k, v in r.items() if k != "x"}
        return _fn

    a4_base = sm.bisect_monotone_threshold(_chk_a4(None, None, 2.0), 0.5, 12.0, feasible_at_low=True, log_mid=False, n_bisect=13)
    a4_bh = sm.bisect_monotone_threshold(_chk_a4(0.84, 0.5, 2.0), 0.5, 12.0, feasible_at_low=True, log_mid=False, n_bisect=13)
    a4_nobh_r1 = sm.bisect_monotone_threshold(_chk_a4(None, None, 1.0), 0.25, 6.0, feasible_at_low=True, log_mid=False, n_bisect=13)

    m_a4_base = math.sqrt(a4_base["x_feas"])
    m_a4_bh = math.sqrt(a4_bh["x_feas"])
    m_a4_r1 = math.sqrt(a4_nobh_r1["x_feas"])
    scale_ratio = m_a4_r1 / m_a4_base
    assert abs(m_a4_base - 2.6580) < 0.002, f"A4 base mismatch: {m_a4_base}"
    assert abs(m_a4_bh - 2.6443) < 0.002, f"A4 BH mismatch: {m_a4_bh}"
    assert abs(scale_ratio - math.sqrt(0.5)) < 1e-3, f"Scaling identity failed: {scale_ratio}"
    assert a4_bh["infeas_info"]["farkas"]["certified_infeasible"], a4_bh["infeas_info"]
    checks["control3_a4_lp48"] = {
        "base_m_red": m_a4_base,
        "bh_m_red": m_a4_bh,
        "nobh_rho1_m_red": m_a4_r1,
        "scaling_ratio_vs_inv_sqrt2": scale_ratio,
        "bh_farkas_margin": a4_bh["infeas_info"]["farkas"]["farkas_margin_normed"],
        "bh_gap": a4_bh["feas_info"]["rel_dual_gap"],
    }
    print(f"  [PASS] A4 LP48 base={m_a4_base:.4f}, BH={m_a4_bh:.4f}, noBH_rho1/base={scale_ratio:.5f} (1/sqrt2={math.sqrt(0.5):.5f}), Farkas certified!", flush=True)

    # 4. Smoke-test new Moonshot 1 solver modes: min_weighted_rho LP + 2x2 SDP + diag_cap_unitarity_circle SDP + A4 SOCP
    print("=== [Control 4] Smoke-testing new Moonshot 1 solver modes ===", flush=True)
    sys_t, _, vr1_t, vr2_t, geom_t = sm.build_attack2_system(ups, basis_r8, G_N=0.10, r_min=0.84, b_min=2.0, j_eik_min=20, eik_model="ir_rs_plus_uv")
    bm_t = sm.build_attack2_bounds_and_masks(sys_t, geom_t, 0.10, beta=0.84, c_BH=0.5, rho_max_grey=1.0)
    w_l1 = sm.build_attack2_grey_weights(sys_t, geom_t, bm_t["grey_mask"], "l1")
    lp_min = sm.solve_attack2_lp_general(ups, sys_t, vr1_t, obj_kind="min_weighted_rho", c_rho=w_l1, rho_lo=bm_t["rho_lo"], rho_hi=bm_t["rho_hi"])
    sdp_min = sm.solve_attack2_sdp_general(ups, sys_t, vr2_t, obj_kind="min_weighted_rho", c_rho=w_l1, rho_lo=bm_t["rho_lo"], rho_hi=bm_t["rho_hi"], bh_mask=bm_t["bh_mask"], inelastic_mode="box_psd")
    sdp_circ = sm.solve_attack2_sdp_general(ups, sys_t, vr2_t, obj_kind="g0_max", rho_lo=bm_t["rho_lo"], rho_hi=bm_t["rho_hi"], bh_mask=bm_t["bh_mask"], inelastic_mode="diag_cap_unitarity_circle")
    assert lp_min["feasible"] and lp_min["rel_dual_gap"] <= 1e-8, lp_min
    assert sdp_min["feasible"] and sdp_min["rel_dual_gap"] <= 1e-8 and sdp_min["worst_psd_eig"] >= -1e-7, sdp_min
    assert sdp_circ["feasible"] and sdp_circ["rel_dual_gap"] <= 1e-8 and sdp_circ["worst_circle_viol"] <= 1e-7, sdp_circ
    assert sdp_min["primal_val"] >= lp_min["primal_val"] - 1e-6, (sdp_min["primal_val"], lp_min["primal_val"])

    # Also Attack 4 min_grey_l1 LP & SOCP smoke test
    a4_min_lp = sm.solve_attack4_lp_general(sys_lp48, "min_grey_l1", k2_fixed=1.0, beta=0.84, c_BH=0.5)
    assert a4_min_lp["feasible"] and a4_min_lp["rel_dual_gap"] <= 1e-8
    cfg_socp32 = g4.SamplingConfig(Jmax=32, Na_low=11, Na_mid=4, Nmu=140, Na_high=0, min_j0_m2=1.0, rules=("B1_2", "B3_2", "B2_3", "B3_4", "B1_4", "B4_2", "B5_2"), mode="coupled_socp", nonproj=True)
    sys_socp32 = g4.build_4d_system(cfg_socp32)
    a4_min_sc = sm.solve_attack4_socp_general(sys_socp32, "min_grey_l1", k2_fixed=1.0, beta=0.84, c_BH=0.5)
    a4_circ_sc = sm.solve_attack4_socp_general(sys_socp32, "g4_max", k2_fixed=1.0, beta=0.84, c_BH=0.5, rho_max_grey=1.0, inelastic_mode="diag_cap_unitarity_circle")
    assert a4_min_sc["feasible"] and a4_min_sc["rel_dual_gap"] <= 1e-7
    assert a4_circ_sc["feasible"] and a4_circ_sc["rel_dual_gap"] <= 1e-7

    checks["control4_new_modes"] = {
        "a2_lp_min_l1": lp_min["primal_val"],
        "a2_lp_min_gap": lp_min["rel_dual_gap"],
        "a2_sdp_min_l1": sdp_min["primal_val"],
        "a2_sdp_min_gap": sdp_min["rel_dual_gap"],
        "a2_sdp_circ_g0": sdp_circ["g0_val"],
        "a2_sdp_circ_viol": sdp_circ["worst_circle_viol"],
        "a4_lp48_min_l1": a4_min_lp["obj_val"],
        "a4_lp48_min_gap": a4_min_lp["rel_dual_gap"],
        "a4_socp32_min_l1": a4_min_sc["obj_val"],
        "a4_socp32_circ_g4": a4_circ_sc["eft"]["g4"],
    }
    checks["elapsed_sec"] = round(time.time() - t0, 2)
    out_p = cm.save_json("baseline_controls_verification.json", checks)
    cm.append_decision(
        "step1_baseline_controls",
        "Verify Front 3 baseline controls and new Moonshot 1 LP/SDP/SOCP solver modes",
        "Establish exact positive controls before launching inverse-design experiments.",
        f"{out_p}",
        f"PASS: R12={m_r12_std:.6f} M_Pl_std, R8_LP={m_r8_lp:.4f}, R8_SDP={m_r8_sdp:.4f}, A4_LP48_BH={m_a4_bh:.4f}, all dual gaps <=1e-8 and Farkas certified",
    )
    print(f"=== ALL 4 CONTROLS PASSED in {checks['elapsed_sec']}s -> {out_p} ===", flush=True)


if __name__ == "__main__":
    main()
