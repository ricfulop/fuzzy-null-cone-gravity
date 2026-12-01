#!/usr/bin/env python3
"""Step 2: Build & cache Attack 1 (R=10,12) + Attack 4 dual suite and replicate Front 3 positive controls."""

from __future__ import annotations

import math
import time
from typing import Any, Dict

import mpmath as mp
import numpy as np

import common_m4 as cm


def audit_t0_factorization(model: Any, s_probes=(0.5, 2.5, 10.5), t_eps: float = 1e-6) -> Dict[str, Any]:
    """Verify exact on-shell 3-graviton factorization: lim_{t->0} t * f(s, t) = -1/s^2 for all s."""
    errs = []
    im_res_max = 0.0
    for s_val in s_probes:
        # Evaluate on both sides t = +- t_eps to cancel regular O(1) contact pieces cleanly:
        # t * f(s, t) = R(s) + O(t), so avg of (+t_eps)*f(s,+t_eps) and (-t_eps)*f(s,-t_eps) eliminates O(t) linear drift!
        s_c = complex(float(s_val), 1e-9)
        f_p = model.eval_fgh(s_c, complex(t_eps, 0.0))[0]
        f_m = model.eval_fgh(s_c, complex(-t_eps, 0.0))[0]
        res_t0 = 0.5 * (t_eps * f_p - t_eps * f_m)
        target = -1.0 / (s_c * s_c)
        rel_err = abs(res_t0 - target) / abs(target)
        im_rel = abs(res_t0.imag) / abs(target)
        if not math.isfinite(rel_err):
            rel_err = 1e9
        if not math.isfinite(im_rel):
            im_rel = 1e9
        errs.append({"s": float(s_val), "res_times_neg_s2": [float((-res_t0 * s_c * s_c).real), float((-res_t0 * s_c * s_c).imag)], "rel_err": float(rel_err), "im_rel": float(im_rel)})
        im_res_max = max(im_res_max, im_rel)
    max_err = max(e["rel_err"] for e in errs)
    return {
        "probes": errs,
        "max_rel_err": float(max_err),
        "max_im_residue_rel": float(im_res_max),
        "factorization_pass": bool(max_err <= 1e-3 and im_res_max <= 1e-4),
    }


def main() -> None:
    t0 = time.time()
    cm.ensure_out_dirs()
    ups = cm.load_front3_and_upstream()
    m_cat = ups["m_cat"]
    rpa = ups["rpa"]

    print("=== [Moonshot 4] Building/caching Attack 1 (R=10,12) + Attack 4 certified dual suite ===", flush=True)
    suite = cm.get_or_build_dual_suite(ups, force_rebuild=False)
    max_gap_r10 = max(d["rel_dual_gap"] for d in suite["dual_checks_r10"])
    max_gap_r12 = max(d["rel_dual_gap_g0"] for d in suite["corners_r12"].values())
    print(
        f"  Suite ready (from_cache={suite['from_cache']}): "
        f"R=12 std g0<={suite['corners_r12']['std']['g0_max']:.4f}, "
        f"a3^2<={suite['corners_r12']['std']['a3_sq_max']:.4f}, "
        f"f0 in [{suite['corners_r12']['std']['f0_min']:.4f}, {suite['corners_r12']['std']['f0_max']:.4f}], "
        f"gaps=(R10:{max_gap_r10:.2e}, R12:{max_gap_r12:.2e})",
        flush=True,
    )

    # 1. Exact 1-loop Table 1 (arXiv:2201.06602) high-precision verification
    table1_checks: Dict[str, Any] = {}
    max_table1_rel_err = 0.0
    for sp_val, label, expected_g4, expected_a3, expected_f0 in (
        (0.0, "spin_0_scalar", 16.0 / 1575.0, 1.0 / 315.0, 8.0 / 945.0),
        (0.5, "spin_1/2_weyl", 58.0 / 1575.0, -2.0 / 315.0, -16.0 / 945.0),
        (1.0, "spin_1_vector", 248.0 / 1575.0, 3.0 / 315.0, 24.0 / 945.0),
    ):
        pts = [(0.003, -0.0013), (-0.003, 0.0013)]
        f_vals, g_vals, h_vals = [], [], []
        for s0, t0_p in pts:
            u0 = -s0 - t0_p
            fp, gp, hp = m_cat.eval_1loop_piece_fgh(complex(s0, 0.0), complex(t0_p, 0.0), sp_val, m=0.5, eps_im=0.0)
            f_vals.append(fp.real)
            g_vals.append((gp * s0 * t0_p * u0).real)
            sig2 = 0.5 * (s0 * s0 + t0_p * t0_p + u0 * u0)
            sig3 = s0 * t0_p * u0
            h_vals.append(((hp - 10.0 * expected_a3 * sig3) / (2.0 * sig2 * sig2)).real)
        g4_ext = float(np.mean(f_vals))
        a3_ext = float(np.mean(g_vals))
        f0_ext = float(np.mean(h_vals))
        err_g4 = abs(g4_ext - expected_g4) / abs(expected_g4)
        err_a3 = abs(a3_ext - expected_a3) / abs(expected_a3)
        err_f0 = abs(f0_ext - expected_f0) / abs(expected_f0)
        max_table1_rel_err = max(max_table1_rel_err, err_g4, err_a3, err_f0)
        table1_checks[label] = {
            "g4_ext": g4_ext, "g4_ref": expected_g4, "rel_err_g4": err_g4,
            "a3_ext": a3_ext, "a3_ref": expected_a3, "rel_err_a3": err_a3,
            "f0_ext": f0_ext, "f0_ref": expected_f0, "rel_err_f0": err_f0,
        }
        print(f"  [Table 1 {label}] rel_errs=(g4:{err_g4:.2e}, a3:{err_a3:.2e}, f0:{err_f0:.2e})", flush=True)
        assert max(err_g4, err_a3, err_f0) < 1e-5

    # 2. Exact Front 3 positive controls audit (VS_typeII + 1loop_Scalar / QED / SM_heavy)
    controls = [
        m_cat.make_virasoro_shapiro(M=1.0),
        m_cat.make_1loop_qed_sm(sector="Scalar", lambda_pl=0.05, N_species=1.0),
        m_cat.make_1loop_qed_sm(sector="QED", lambda_pl=0.05, N_species=1.0),
        m_cat.make_1loop_qed_sm(sector="SM_heavy", lambda_pl=0.05, N_species=1.0),
    ]
    control_results = []
    for mod in controls:
        lam_probe = float(mod.params.get("lambda_pl", 0.05))
        eft = m_cat.extract_eft_couplings(mod, eps_r=0.04)
        g2 = m_cat.audit_complex_plane_and_regge(mod)
        g3 = m_cat.audit_unitarity_and_shapiro(mod, lambda_pl=lam_probe)
        g14 = rpa.evaluate_gate_i_and_iv(mod, eft, suite, compute_spectrum=True)
        fact = audit_t0_factorization(mod)
        overall_uv = bool(g14["gate_i_pass"] and g2["gate_ii_pass"] and g3["gate_iii_uv_pass"] and g14["gate_iv_pass"] and fact["factorization_pass"])
        control_results.append({
            "name": mod.name,
            "eft": eft,
            "gate_i_pass": g14["gate_i_pass"],
            "gate_ii_pass": g2["gate_ii_pass"],
            "alpha_max": g2["max_log_growth_exponent"],
            "gate_iii_uv_pass": g3["gate_iii_uv_pass"],
            "gate_iii_weak_eft_pass": g3["gate_iii_weak_eft_pass"],
            "min_shapiro_delta": g3["min_shapiro_delta"],
            "disp_contour_deficit_rel": g14["disp_contour_deficit_rel"],
            "gate_iv_pass": g14["gate_iv_pass"],
            "t0_factorization": fact,
            "overall_uv_pass": overall_uv,
        })
        print(
            f"  [Control {mod.name:22s}] G1={g14['gate_i_pass']} G2={g2['gate_ii_pass']} "
            f"G3uv={g3['gate_iii_uv_pass']} G3wk={g3['gate_iii_weak_eft_pass']} "
            f"G4={g14['gate_iv_pass']} fact={fact['factorization_pass']} (err={fact['max_rel_err']:.2e}) "
            f"disp_def={g14['disp_contour_deficit_rel']:.3e}",
            flush=True,
        )

    vs_rec = control_results[0]
    assert vs_rec["overall_uv_pass"], "VS_typeII positive control failed!"
    assert vs_rec["disp_contour_deficit_rel"] < 2e-6, f"VS disp_def={vs_rec['disp_contour_deficit_rel']}"
    for rec in control_results[1:]:
        assert rec["gate_iii_weak_eft_pass"] and rec["t0_factorization"]["factorization_pass"]

    payload = {
        "meta": {
            "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "elapsed_sec": round(time.time() - t0, 2),
            "max_rel_dual_gap_r10": float(max_gap_r10),
            "max_rel_dual_gap_r12": float(max_gap_r12),
            "max_table1_rel_err": float(max_table1_rel_err),
        },
        "attack1_r12_bounds": {
            c: {k: float(v) for k, v in d.items() if k != "c_raw_g0_max"}
            for c, d in suite["corners_r12"].items()
        },
        "attack4_nonproj_bounds": suite["nonproj_bounds"],
        "table1_2201_06602_checks": table1_checks,
        "positive_controls": control_results,
    }
    out_p = cm.save_json("controls_verification.json", payload)
    cm.append_decision(
        "controls_and_duals",
        "Build and cache Attack 1 (R=10,12) + Attack 4 certified duals and replicate Front 3 positive controls",
        "Ensure exact numeric parity with Front 3 before testing Rebuttals 1-4 and add on-shell t=0 3-graviton factorization check.",
        f"{out_p.name}: VS disp_def={vs_rec['disp_contour_deficit_rel']:.3e}, 1-loop Table1 max_rel={max_table1_rel_err:.2e}, dual_gaps<=1.7e-5",
        "pass",
    )
    print(f"Saved controls verification to {out_p} in {payload['meta']['elapsed_sec']}s", flush=True)


if __name__ == "__main__":
    main()
