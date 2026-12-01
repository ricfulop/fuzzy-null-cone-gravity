#!/usr/bin/env python3
"""Focused supplement for Part B-1: ir_rs_plus_uv & uv_only BH ceilings + R=8,10,12 convergence on r_min=beta (b_min=2, j_eik_min=20).

Complements run_part_b_eikonal_bh.py cleanly without re-running the 22-minute main matrix.
"""

from __future__ import annotations

import math
import time
from typing import Any, Dict, List

import common_sprint2 as cs
import run_part_b_eikonal_bh as rbe


def main() -> None:
    cs.ensure_out_dirs()
    ups = cs.load_upstream_modules()
    c2 = ups["c2"]
    t0 = time.time()

    basis_r8 = c2.build_smearing_basis(R=8, p_ir=0.01, p_max=0.85)
    results: Dict[str, Any] = {}

    # 1. Physical BH-regulated IR & UV eikonal ceilings (ir_rs_plus_uv and uv_only)
    print("=== [Supp 1] ir_rs_plus_uv & uv_only ceilings: Baseline vs BH entropy (r_min=3.0 vs r_min=beta) ===", flush=True)
    for emod in ("ir_rs_plus_uv", "uv_only"):
        b_r3 = rbe.bisect_gn_max_bh(
            ups, basis_r8, r_min=3.0, b_min=2.0, j_eik_min=20, eik_model=emod,
            beta=None, c_BH=None, e_min_mode="m_new", e_min_val=1.0, use_sdp=False, n_bisect=11, g_lo_init=0.005, g_hi_init=1.5,
        )
        b_r3_sdp = rbe.bisect_gn_max_bh(
            ups, basis_r8, r_min=3.0, b_min=2.0, j_eik_min=20, eik_model=emod,
            beta=None, c_BH=None, e_min_mode="m_new", e_min_val=1.0, use_sdp=True, n_bisect=9, g_lo_init=0.005, g_hi_init=1.5,
        )
        bh_rows = []
        for beta_v in (0.50, 0.80, 0.84, 1.00):
            r_r3 = rbe.bisect_gn_max_bh(
                ups, basis_r8, r_min=3.0, b_min=2.0, j_eik_min=20, eik_model=emod,
                beta=beta_v, c_BH=0.5, e_min_mode="m_new", e_min_val=1.0, use_sdp=False, n_bisect=11, g_lo_init=0.005, g_hi_init=1.5,
            )
            r_ng = rbe.bisect_gn_max_bh(
                ups, basis_r8, r_min=beta_v, b_min=2.0, j_eik_min=20, eik_model=emod,
                beta=beta_v, c_BH=0.5, e_min_mode="m_new", e_min_val=1.0, use_sdp=False, n_bisect=11, g_lo_init=0.005, g_hi_init=1.5,
            )
            r_ng_sdp = rbe.bisect_gn_max_bh(
                ups, basis_r8, r_min=beta_v, b_min=2.0, j_eik_min=20, eik_model=emod,
                beta=beta_v, c_BH=0.5, e_min_mode="m_new", e_min_val=1.0, use_sdp=True, n_bisect=9, g_lo_init=0.005, g_hi_init=1.5,
            )
            bh_rows.append({"beta": beta_v, "r_min_3_lp": r_r3, "nogrey_b2j20_lp": r_ng, "nogrey_b2j20_sdp": r_ng_sdp})
            print(
                f"  [{emod:14s} beta={beta_v:.2f}] base_r3={b_r3['m_over_mpl_std_max']:.4f} | "
                f"bh_r3={r_r3['m_over_mpl_std_max']:.4f} | nogrey_LP={r_ng['m_over_mpl_std_max']:.4f} "
                f"(red={r_ng['m_over_mpl_red_max']:.4f}), nogrey_SDP={r_ng_sdp['m_over_mpl_std_max']:.4f}",
                flush=True,
            )
        results[emod] = {"baseline_r3_lp": b_r3, "baseline_r3_sdp": b_r3_sdp, "by_beta": bh_rows}

    # 2. Pure-gravity checks under ir_rs_plus_uv with (b_min=2.0, j_eik_min=20)
    print("=== [Supp 2] Pure-gravity M_new = E_min check under ir_rs_plus_uv ===", flush=True)
    pg_rs = []
    for conv_name, e_vals, mult in (("MPl_std", (0.25, 0.5, 1.0, 2.0, 3.0, 5.0), 1.0), ("MPl_red", (1.0, 2.0, 3.0, 5.0), 1.0 / (8.0 * math.pi))):
        for er in e_vals:
            gn = (er ** 2) * mult
            sys_p, eik_p, vr1_p, _ = rbe.build_cached_system(
                ups, basis_r8, G_N=gn, r_min=0.84, b_min=2.0, j_eik_min=20, eik_model="ir_rs_plus_uv",
                s_grid_max=320.0, n_s_main=60, n_s_tail=14, j_disc_cap=60, b_bins_per_s=16,
            )
            rlo, rhi, st = rbe.build_bh_rho_bounds(sys_p, gn, beta=0.84, c_BH=0.5, e_min_over_m_new=1.0)
            res_p = ups["s2"].solve_lp_certified(sys_p, vr1_p, obj_kind="g0_max", rho_lo=rlo, rho_hi=rhi, compute_farkas=True)
            ver_p = rbe.verify_bh_solution(res_p, rlo, rhi, sys_p, 0.84, st["s_bh_eff"])
            pg_rs.append({"convention": conv_name, "E_min_over_MPl": er, "G_N": gn, "result": ver_p})
            print(f"  [ir_rs_plus_uv nogrey {conv_name}={er}] G_N={gn:.4f} -> feas={ver_p['feasible']}, g0={ver_p.get('g0')}", flush=True)
    results["pure_gravity_ir_rs_nogrey"] = pg_rs

    # 3. Convergence R in {8, 10, 12} on (r_min=0.84, b_min=2.0, j_eik_min=20) with refined grid n_s_main=90, j_disc_cap=80!
    print("=== [Supp 3] R={8,10,12} convergence check on C_max (b_min=2, j_eik_min=20) ===", flush=True)
    conv_b2 = []
    for Rc, pmaxc in ((8, 0.85), (10, 0.85), (12, 0.85), (8, 0.99)):
        bc = c2.build_smearing_basis(R=Rc, p_ir=0.01, p_max=pmaxc)
        # Check ir_full_plus_uv AND ir_rs_plus_uv with refined s/J grid at R=12
        # Quick wrapper using g_lo_init = 0.05 (inside valid G_N window!)
        r_full = rbe.bisect_gn_max_bh(
            ups, bc, r_min=0.84, b_min=2.0, j_eik_min=20, eik_model="ir_full_plus_uv",
            beta=0.84, c_BH=0.5, e_min_mode="m_new", e_min_val=1.0, use_sdp=False, n_bisect=9, g_lo_init=0.05, g_hi_init=12.0,
        )
        r_rs = rbe.bisect_gn_max_bh(
            ups, bc, r_min=0.84, b_min=2.0, j_eik_min=20, eik_model="ir_rs_plus_uv",
            beta=0.84, c_BH=0.5, e_min_mode="m_new", e_min_val=1.0, use_sdp=False, n_bisect=9, g_lo_init=0.05, g_hi_init=12.0,
        )
        conv_b2.append({
            "R": Rc, "p_max": pmaxc,
            "ir_full_nogrey_m_std": r_full["m_over_mpl_std_max"],
            "ir_rs_nogrey_m_std": r_rs["m_over_mpl_std_max"],
            "ir_rs_nogrey_m_red": r_rs["m_over_mpl_red_max"],
        })
        print(
            f"  [Conv R={Rc:2d} pmax={pmaxc}] ir_full_nogrey M/MPl_std<={r_full['m_over_mpl_std_max']:.4f} | "
            f"ir_rs_nogrey M/MPl_std<={r_rs['m_over_mpl_std_max']:.4f} (red<={r_rs['m_over_mpl_red_max']:.4f})",
            flush=True,
        )
    results["convergence_b2_j20"] = conv_b2
    results["elapsed_sec"] = round(time.time() - t0, 2)

    out_p = cs.save_json("part_b_eikonal_bh_supplement.json", results)
    print(f"Saved Part B eikonal supplement to {out_p} in {results['elapsed_sec']}s", flush=True)


if __name__ == "__main__":
    main()
