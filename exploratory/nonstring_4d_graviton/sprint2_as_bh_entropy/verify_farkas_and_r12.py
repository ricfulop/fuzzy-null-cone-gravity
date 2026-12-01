#!/usr/bin/env python3
"""Verify exact finite Farkas margins (zero NaNs) and R=12 refined-grid convergence."""

from __future__ import annotations

import math
import time
from typing import Any, Dict

import numpy as np

import common_sprint2 as cs
import run_part_b_eikonal_bh as rbe


def main() -> None:
    cs.ensure_out_dirs()
    ups = cs.load_upstream_modules()
    c2 = ups["c2"]
    s2 = ups["s2"]
    t0 = time.time()

    basis_r8 = c2.build_smearing_basis(R=8, p_ir=0.01, p_max=0.85)

    # 1. Exact Farkas margins on key certified infeasibilities (strict pure-BH + no-greyzone boundaries)
    farkas_certs = []
    cases = [
        ("strict_bh_only_std_E1", 1.0, 0.84, 2.0, 20, "ir_full_plus_uv", True),
        ("strict_bh_only_std_E3", 9.0, 0.84, 2.0, 20, "ir_full_plus_uv", True),
        ("ir_rs_nogrey_std_E1", 1.0, 0.84, 2.0, 20, "ir_rs_plus_uv", False),
        ("ir_rs_nogrey_red_E5", 25.0 / (8.0 * math.pi), 0.84, 2.0, 20, "ir_rs_plus_uv", False),
        ("ir_full_nogrey_above_ceil_beta0.84", 5.10, 0.84, 2.0, 20, "ir_full_plus_uv", False),
        ("uv_only_nogrey_above_ceil", 0.130, 0.84, 2.0, 20, "uv_only", False),
    ]
    for label, gn, rmin, bmin, jmin, emod, strict_bh in cases:
        sys_u, eik_u, vr1_u, _ = rbe.build_cached_system(
            ups, basis_r8, G_N=gn, r_min=rmin, b_min=bmin, j_eik_min=jmin, eik_model=emod,
            s_grid_max=320.0, n_s_main=65, n_s_tail=15, j_disc_cap=64, b_bins_per_s=16,
        )
        rlo, rhi, st = rbe.build_bh_rho_bounds(sys_u, gn, beta=0.84, c_BH=0.5, e_min_over_m_new=1.0)
        km = (sys_u.s_arr >= 1.0 - 1e-12) & (sys_u.b_over_rs <= 0.84 + 1e-12) if strict_bh else None
        res_f = s2.solve_lp_certified(sys_u, vr1_u, obj_kind="g0_max", rho_lo=rlo, rho_hi=rhi, keep_mask=km, compute_farkas=True)
        assert not res_f["feasible"], f"Expected infeasible for {label}"
        fk = res_f["farkas"]
        assert fk is not None and fk["certified_infeasible"], f"Missing Farkas for {label}: {fk}"
        rec = {
            "label": label,
            "G_N": gn,
            "M_over_MPl_std": math.sqrt(gn),
            "M_over_MPl_red": math.sqrt(8.0 * math.pi * gn),
            "certified_infeasible": bool(fk["certified_infeasible"]),
            "farkas_lhs_minus_max_rhs": float(fk["farkas_lhs_minus_max_rhs"]),
            "max_eft_viol": float(fk["max_eft_viol"]),
            "farkas_method": str(fk["farkas_method"]),
        }
        farkas_certs.append(rec)
        print(
            f"  [Farkas {label:32s}] gap={rec['farkas_lhs_minus_max_rhs']:.3e}, max_eft_viol={rec['max_eft_viol']:.2e}",
            flush=True,
        )

    # 2. Check R=12 with refined discrete+s grid (n_s_main=110, j_disc_cap=90, b_bins_per_s=24) at G_N=0.02..1.0
    print("=== Checking R=12 refined discretization ===", flush=True)
    basis_r12 = c2.build_smearing_basis(R=12, p_ir=0.01, p_max=0.85, npts_scale=2)
    r12_checks = []
    for emod in ("ir_full_plus_uv", "ir_rs_plus_uv"):
        for gn_p in (0.01, 0.05, 0.25, 0.70):
            sys_12, _, vr1_12, _ = rbe.build_cached_system(
                ups, basis_r12, G_N=gn_p, r_min=0.84, b_min=2.0, j_eik_min=20, eik_model=emod,
                s_grid_max=450.0, n_s_main=110, n_s_tail=20, j_disc_cap=90, b_bins_per_s=22,
            )
            rlo12, rhi12, _ = rbe.build_bh_rho_bounds(sys_12, gn_p, beta=0.84, c_BH=0.5, e_min_over_m_new=1.0)
            res12 = s2.solve_lp_certified(sys_12, vr1_12, obj_kind="g0_max", rho_lo=rlo12, rho_hi=rhi12, compute_farkas=True)
            fk12 = res12.get("farkas") or {}
            r12_checks.append({
                "eik_model": emod,
                "G_N": gn_p,
                "M_over_MPl_std": math.sqrt(gn_p),
                "feasible": bool(res12["feasible"]),
                "g0_max": float(res12["primal_val"]) if res12["feasible"] else None,
                "farkas_gap": float(fk12["farkas_lhs_minus_max_rhs"]) if not res12["feasible"] and fk12 else None,
            })
            print(f"  [R=12 refined {emod:14s} GN={gn_p:4.2f}] feas={res12['feasible']} g0={res12.get('primal_val')}", flush=True)

    # Quick 7-step bisection at R=12 refined between G_N=0.25 and G_N=0.70
    r12_bisect = {}
    for emod in ("ir_full_plus_uv", "ir_rs_plus_uv"):
        glo, ghi = 0.25, 0.70
        g_best_f = 0.25
        for _ in range(7):
            gm = math.sqrt(glo * ghi)
            sys_12, _, vr1_12, _ = rbe.build_cached_system(
                ups, basis_r12, G_N=gm, r_min=0.84, b_min=2.0, j_eik_min=20, eik_model=emod,
                s_grid_max=450.0, n_s_main=110, n_s_tail=20, j_disc_cap=90, b_bins_per_s=22,
            )
            rlo12, rhi12, _ = rbe.build_bh_rho_bounds(sys_12, gm, beta=0.84, c_BH=0.5, e_min_over_m_new=1.0)
            res12 = s2.solve_lp_certified(sys_12, vr1_12, obj_kind="g0_max", rho_lo=rlo12, rho_hi=rhi12, compute_farkas=True)
            if res12["feasible"]:
                glo = gm
                g_best_f = gm
                last_gap = float(res12["rel_dual_gap"])
            else:
                ghi = gm
                last_fk = res12.get("farkas") or {}
        r12_bisect[emod] = {
            "gn_max_feas": g_best_f,
            "gn_min_infeas": ghi,
            "m_over_mpl_std_max": math.sqrt(g_best_f),
            "m_over_mpl_red_max": math.sqrt(8.0 * math.pi * g_best_f),
            "farkas_gap_infeas": float(last_fk.get("farkas_lhs_minus_max_rhs", 0.0)),
        }
        print(f"  [R=12 refined bisect {emod:14s}] M/MPl_std<={math.sqrt(g_best_f):.4f} (red<={math.sqrt(8*math.pi*g_best_f):.4f})", flush=True)

    out_p = cs.save_json("part_b_farkas_and_r12_audit.json", {
        "farkas_certificates": farkas_certs,
        "r12_refined_checks": r12_checks,
        "r12_refined_bisect": r12_bisect,
        "elapsed_sec": round(time.time() - t0, 2),
    })
    print(f"Saved clean Farkas + R=12 check to {out_p}", flush=True)


if __name__ == "__main__":
    main()
