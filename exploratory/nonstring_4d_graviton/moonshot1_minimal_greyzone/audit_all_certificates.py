#!/usr/bin/env python3
"""Unified numerical & Farkas-certificate audit across all Moonshot 1 JSON outputs,
plus explicit certification of small-k2 Attack 4 LP, power-law, vs_socp48, and Attack 2 2x2 SDP conic Farkas rays.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any, Dict

import numpy as np

import common_moonshot1 as cm
import run_exp1_spin_trajectories as re1
import solvers_moonshot1 as sm


def audit_existing_jsons(out_dir: Path) -> Dict[str, Any]:
    report: Dict[str, Any] = {}
    for jf in sorted(out_dir.glob("*.json")):
        if jf.name in ("figures_font_audit.json", "certificate_audit_summary.json"):
            continue
        data = json.loads(jf.read_text(encoding="utf-8"))
        st = {
            "total_solves": 0,
            "feas_solves": 0,
            "infeas_solves": 0,
            "max_rel_dual_gap": 0.0,
            "max_rel_dual_gap_path": "",
            "n_gaps_gt_1e8": 0,
            "max_rel_eq_res": 0.0,
            "worst_psd_eig": 0.0,
            "farkas_dicts_total": 0,
            "farkas_dicts_certified": 0,
            "nan_count": 0,
        }

        def _walk(obj: Any, path: str = "") -> None:
            if isinstance(obj, dict):
                if "farkas" in obj and isinstance(obj["farkas"], dict):
                    st["farkas_dicts_total"] += 1
                    if obj["farkas"].get("certified_infeasible") is True:
                        st["farkas_dicts_certified"] += 1
                if isinstance(obj.get("feasible"), bool):
                    st["total_solves"] += 1
                    if obj["feasible"]:
                        st["feas_solves"] += 1
                        g = obj.get("rel_dual_gap")
                        if g is not None and math.isfinite(g):
                            if g > st["max_rel_dual_gap"]:
                                st["max_rel_dual_gap"] = float(g)
                                st["max_rel_dual_gap_path"] = path
                            if g > 1e-8:
                                st["n_gaps_gt_1e8"] += 1
                        eq = obj.get("rel_eq_res")
                        if eq is not None and math.isfinite(eq) and eq > st["max_rel_eq_res"]:
                            st["max_rel_eq_res"] = float(eq)
                        wp = obj.get("worst_psd_eig")
                        if wp is not None and math.isfinite(wp) and wp < st["worst_psd_eig"]:
                            st["worst_psd_eig"] = float(wp)
                    else:
                        st["infeas_solves"] += 1
                for k, v in obj.items():
                    _walk(v, f"{path}.{k}" if path else k)
            elif isinstance(obj, list):
                for i, v in enumerate(obj):
                    _walk(v, f"{path}[{i}]")
            elif isinstance(obj, float) and not math.isfinite(obj):
                st["nan_count"] += 1

        _walk(data)
        report[jf.name] = st
    return report


def certify_edge_boundaries() -> Dict[str, Any]:
    ups = cm.load_upstream_modules()
    c2, g4 = ups["c2"], ups["g4"]

    cfgs = {
        "vs64": re1._build_a4_sys(ups, "vs64"),
        "vs96": re1._build_a4_sys(ups, "vs96"),
        "vs128": g4.build_4d_system(
            g4.SamplingConfig(Jmax=128, Na_low=6, Na_mid=3, Nmu=180, Na_high=0, min_j0_m2=1.0, mode="mhv_lp", nonproj=True)
        ),
        "vs_socp48": re1._build_a4_sys(ups, "vs_socp48"),
    }

    # 1. Small-k2 Attack 4 linear-Regge boundaries (k2-normalized Phase-I -> verified on unscaled A_sub)
    a4_tests = [
        ("vs64", 0.01, 1.060),
        ("vs64", 0.10, 1.240),
        ("vs96", 0.01, 1.900),
        ("vs96", 0.10, 1.950),
        ("vs96", 0.25, 2.040),
        ("vs96", 0.50, 2.420),
        ("vs128", 0.01, 1.300),
        ("vs128", 0.10, 1.350),
        ("vs128", 0.50, 1.860),
    ]
    a4_edge = []
    for ck, k2, alpha in a4_tests:
        env = sm.make_linear_regge_envelope(alpha, j0=2.0)
        r = sm.solve_attack4_lp_general(cfgs[ck], "feasibility", k2, beta=0.84, c_BH=0.5, envelope_fn=env, compute_farkas=True)
        fk = r.get("farkas") or {}
        margin = float(fk.get("farkas_lhs_minus_max_rhs", 0.0))
        eft_viol = float(fk.get("max_eft_viol", 1.0))
        a4_edge.append({
            "cfg_key": ck,
            "k2": k2,
            "alpha_infeas": alpha,
            "feasible": bool(r["feasible"]),
            "status": r.get("status"),
            "farkas_lhs_minus_max_rhs": margin,
            "farkas_margin_over_k2": margin / max(k2, 1e-12),
            "farkas_margin_normed": float(fk.get("farkas_margin_normed", 0.0)),
            "max_eft_viol": eft_viol,
            "certified_strict_pos": bool((not r["feasible"]) and margin > 0.0 and (margin / max(k2, 1e-12)) > 1e-10 and eft_viol <= 1e-15),
            "farkas_method": fk.get("farkas_method"),
        })

    # 2. Power-law Attack 4 boundaries flagged with status=4 or missing Farkas
    pl_tests = [
        ("vs128", 1.50, 1.0, 0.5292 * 0.990, "cmin"),
        ("vs96",  0.75, 1.0, 6.4084 * 0.990, "cmin"),
        ("vs64",  1.50, 1.0, 0.6492 * 0.990, "cmin"),
        ("vs96",  1.00, 0.190, 2.0,          "ceil"),
        ("vs128", 0.75, 0.1, 3.5990 * 0.990, "cmin"),
        ("vs128", 1.00, 3.0, 3.7030 * 0.990, "cmin"),
        ("vs128", 1.50, 0.1, 0.1865 * 0.990, "cmin"),
    ]
    a4_pl_edge = []
    for ck, gam, k2, cval, kind in pl_tests:
        env = sm.make_power_law_envelope(cval, gam, j0=2.0)
        r = sm.solve_attack4_lp_general(cfgs[ck], "feasibility", k2, beta=0.84, c_BH=0.5, envelope_fn=env, compute_farkas=True)
        fk = r.get("farkas") or {}
        margin = float(fk.get("farkas_lhs_minus_max_rhs", 0.0))
        eft_viol = float(fk.get("max_eft_viol", 1.0))
        a4_pl_edge.append({
            "cfg_key": ck,
            "gamma": gam,
            "k2": k2,
            "c_infeas": cval,
            "kind": kind,
            "feasible": bool(r["feasible"]),
            "status": r.get("status"),
            "farkas_lhs_minus_max_rhs": margin,
            "farkas_margin_over_k2": margin / max(k2, 1e-12),
            "max_eft_viol": eft_viol,
            "certified_strict_pos": bool((not r["feasible"]) and margin > 0.0 and (margin / max(k2, 1e-12)) > 1e-11 and eft_viol <= 1e-15),
            "farkas_method": fk.get("farkas_method"),
        })

    # 3. vs_socp48 k2=0.05 conic Farkas ray at alpha=1.50 (with alpha=1.56 feasible)
    r_socp_f = sm.solve_attack4_socp_general(cfgs["vs_socp48"], "feasibility", 0.05, beta=0.84, c_BH=0.5, envelope_fn=sm.make_linear_regge_envelope(1.56, 2.0))
    r_socp_i = sm.solve_attack4_socp_general(cfgs["vs_socp48"], "feasibility", 0.05, beta=0.84, c_BH=0.5, envelope_fn=sm.make_linear_regge_envelope(1.50, 2.0))
    vs_socp_edge = {
        "k2": 0.05,
        "alpha_feas": 1.56,
        "feas_status": r_socp_f.get("status"),
        "alpha_infeas": 1.50,
        "infeas_status": r_socp_i.get("status"),
        "farkas": r_socp_i.get("farkas"),
    }

    # 4. Attack 2 R=8 2x2 SDP conic Farkas rays on Exp 1 alpha_min (4 points) and Exp 3 box_psd ceilings (5 points)
    e1 = json.loads((cm.OUT_DIR / "exp1_spin_trajectories.json").read_text(encoding="utf-8"))
    e3 = json.loads((cm.OUT_DIR / "exp3_inelastic_greyzone.json").read_text(encoding="utf-8"))
    basis8 = c2.build_smearing_basis(R=8, p_ir=0.01, p_max=0.85)

    sdp_exp1_edge = []
    for row in e1["attack2_linear_regge"][46:50]:
        gn = float(row["G_N"])
        a_inf = float(row["alpha_max_infeas"])
        sys_uv, _, _, vr2, geom = sm.build_attack2_system(
            ups, basis8, G_N=gn, r_min=0.84, b_min=2.0, j_eik_min=20, eik_model="ir_rs_plus_uv",
            s_grid_max=320.0, n_s_main=65, n_s_tail=15, j_disc_cap=64, b_bins_per_s=16,
        )
        bm = sm.build_attack2_bounds_and_masks(sys_uv, geom, gn, beta=0.84, c_BH=0.5, envelope_fn=sm.make_linear_regge_envelope(a_inf, 2.0))
        r_sdp = sm.solve_attack2_sdp_general(
            ups, sys_uv, vr2, obj_kind="min_weighted_rho", c_rho=np.zeros(len(sys_uv.W_rho)),
            rho_lo=bm["rho_lo"], rho_hi=bm["rho_hi"], keep_mask=bm["keep_mask"],
            bh_mask=bm["bh_mask"], inelastic_mode="box_psd",
        )
        sdp_exp1_edge.append({
            "G_N": gn,
            "alpha_min_feas": float(row["alpha_min_feas"]),
            "alpha_infeas": a_inf,
            "feasible": bool(r_sdp["feasible"]),
            "status": r_sdp.get("status"),
            "farkas": r_sdp.get("farkas"),
        })

    sdp_exp3_edge = []
    for row in e3["attack2_inelastic_ceilings"]:
        if row.get("use_sdp") and row.get("inelastic_mode") == "box_psd":
            gn_inf = float(row["gn_min_infeas"])
            rm = float(row["rho_max"])
            sys_uv, _, _, vr2, geom = sm.build_attack2_system(
                ups, basis8, G_N=gn_inf, r_min=0.84, b_min=2.0, j_eik_min=20, eik_model="ir_rs_plus_uv",
                s_grid_max=320.0, n_s_main=65, n_s_tail=15, j_disc_cap=64, b_bins_per_s=16,
            )
            bm = sm.build_attack2_bounds_and_masks(sys_uv, geom, gn_inf, beta=0.84, c_BH=0.5, rho_max_grey=rm)
            r_sdp = sm.solve_attack2_sdp_general(
                ups, sys_uv, vr2, obj_kind="min_weighted_rho", c_rho=np.zeros(len(sys_uv.W_rho)),
                rho_lo=bm["rho_lo"], rho_hi=bm["rho_hi"], keep_mask=bm["keep_mask"],
                bh_mask=bm["bh_mask"], inelastic_mode="box_psd",
            )
            sdp_exp3_edge.append({
                "rho_max": rm,
                "gn_infeas": gn_inf,
                "M_infeas_MPl_std": math.sqrt(gn_inf),
                "feasible": bool(r_sdp["feasible"]),
                "status": r_sdp.get("status"),
                "farkas": r_sdp.get("farkas"),
            })

    return {
        "a4_small_k2_farkas": a4_edge,
        "a4_powerlaw_edge_farkas": a4_pl_edge,
        "a4_vs_socp48_k2_005": vs_socp_edge,
        "a2_sdp_exp1_alpha_farkas": sdp_exp1_edge,
        "a2_sdp_exp3_box_psd_farkas": sdp_exp3_edge,
    }


def main() -> None:
    json_audit = audit_existing_jsons(cm.OUT_DIR)
    edge_certs = certify_edge_boundaries()
    out = {"json_audit": json_audit, "edge_certifications": edge_certs}
    out_p = cm.save_json("certificate_audit_summary.json", out)

    tot_solves = sum(v["total_solves"] for v in json_audit.values())
    tot_nans = sum(v["nan_count"] for v in json_audit.values())
    tot_fk_ok = sum(v["farkas_dicts_certified"] for v in json_audit.values())
    n_edge_ok = (
        sum(1 for r in edge_certs["a4_small_k2_farkas"] if r["certified_strict_pos"])
        + sum(1 for r in edge_certs["a4_powerlaw_edge_farkas"] if r["certified_strict_pos"])
        + (1 if (edge_certs["a4_vs_socp48_k2_005"]["farkas"] or {}).get("certified_infeasible") else 0)
        + sum(1 for r in edge_certs["a2_sdp_exp1_alpha_farkas"] if (r["farkas"] or {}).get("certified_infeasible"))
        + sum(1 for r in edge_certs["a2_sdp_exp3_box_psd_farkas"] if (r["farkas"] or {}).get("certified_infeasible"))
    )
    print(f"Total solves: {tot_solves} | NaNs: {tot_nans} | Inline certified Farkas: {tot_fk_ok} | Edge re-certified: {n_edge_ok}/26")
    print(f"Saved -> {out_p}")


if __name__ == "__main__":
    main()
