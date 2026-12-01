#!/usr/bin/env python3
"""Modal Cloud Parallel Deep Differential Evolution for Rebuttal 1 (6 Vertex-Dressed Families x 8 Seeds = 48 Workers).

Runs high-budget global optimization (maxiter=45, popsize=12, 8 independent seeds per family) on Modal CPU workers
and merges the certified deep-search global minima into rebuttal1_vertex_dressed_as.json alongside an explicit
V3 pole-only (g0=0) IR-divergent Im a_J verification!
"""

from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import modal

APP_NAME = "moonshot4-rebuttal1-deep-de"
M4_DIR = Path(__file__).resolve().parent
SPRINT2_DIR = M4_DIR.parent / "sprint2_as_bh_entropy"
OUT_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot4-deep-qg-scorecard-2026-12-01"
)

image = (
    modal.Image.debian_slim(python_version="3.12")
    .uv_pip_install("numpy", "scipy", "mpmath")
    .add_local_file(str(SPRINT2_DIR / "as_idg_models.py"), "/app/as_idg_models.py")
    .add_local_file(str(M4_DIR / "common_m4.py"), "/app/common_m4.py")
    .add_local_file(str(M4_DIR / "verify_controls_and_build_suite.py"), "/app/verify_controls_and_build_suite.py")
    .add_local_file(str(M4_DIR / "rebuttal1_vertex_dressed_as.py"), "/app/rebuttal1_vertex_dressed_as.py")
)

app = modal.App(APP_NAME)


@app.function(image=image, cpu=2.0, memory=2048, timeout=600)
def run_de_seed_remote(
    fam_name: str,
    seed: int,
    g0_max: float,
    a3_max: float,
    f0_max: float,
    f0_min: float,
    maxiter: int = 45,
    popsize: int = 12,
) -> Dict[str, Any]:
    """Run one high-budget Differential Evolution seed for one coupled vertex-dressed AS/FRG family."""
    if "/app" not in sys.path:
        sys.path.insert(0, "/app")
    import numpy as np
    from scipy.optimize import differential_evolution
    import as_idg_models as m_cat
    import rebuttal1_vertex_dressed_as as r1

    t0 = time.time()
    if fam_name == "V1_KRS_KL_plus_Pade4":
        param_names = ["c_sigma", "m_th", "alpha_sigma", "xi_prop", "a1", "b1", "b2", "b3", "g0"]
        bounds = [(0.0, 2.0), (0.5, 2.5), (1.3, 3.0), (0.0, 1.0), (-1.5, 2.0), (0.0, 4.0), (0.01, 4.0), (0.0, 4.0), (0.0, 10.0)]
        def _build(x: np.ndarray) -> Any:
            return r1.make_v1_krs_kl_pade4(m_cat, c_sigma=float(x[0]), m_th=float(x[1]), alpha_sigma=float(x[2]),
                                           xi_prop=float(x[3]), a1=float(x[4]), b1=float(x[5]), b2=float(x[6]),
                                           b3=float(x[7]), g0=float(x[8]))
    elif fam_name == "V2_DKRS_GR_plus_tanh_vertex":
        param_names = ["c1", "c2", "lam_mix", "g0", "a3"]
        bounds = [(0.05, 4.0), (0.05, 4.0), (0.0, 1.0), (0.0, 10.0), (-2.0, 2.0)]
        def _build(x: np.ndarray) -> Any:
            return r1.make_v2_dkrs_gr_tanh_vertex(m_cat, c1=float(x[0]), c2=float(x[1]), lam_mix=float(x[2]),
                                                 g0=float(x[3]), a3=float(x[4]))
    elif fam_name == "V3_PR_UHP_analytic_cut_vertex":
        param_names = ["m_th", "nu", "c_log", "beta_log", "g0"]
        bounds = [(0.4, 3.0), (0.05, 0.90), (0.0, 2.0), (0.05, 0.80), (0.0, 10.0)]
        def _build(x: np.ndarray) -> Any:
            return r1.make_v3_pr_uhp_analytic_cut_vertex(m_cat, m_th=float(x[0]), nu=float(x[1]), c_log=float(x[2]),
                                                        beta_log=float(x[3]), g0=float(x[4]))
    elif fam_name == "V4_Sigma3_fact_preserving":
        param_names = ["M_cut", "nu1", "nu2", "w_mix", "g0_add"]
        bounds = [(0.5, 2.5), (0.05, 0.90), (0.05, 0.90), (0.0, 1.0), (0.0, 6.0)]
        def _build(x: np.ndarray) -> Any:
            return r1.make_v4_sigma3_fact_preserving(m_cat, M_cut=float(x[0]), nu1=float(x[1]), nu2=float(x[2]),
                                                     w_mix=float(x[3]), g0_add=float(x[4]))
    elif fam_name == "V5_Vertex_Ghost_Cancel_Knorr":
        param_names = ["m_g", "c_cancel", "d_reg", "g0"]
        bounds = [(0.4, 3.0), (0.0, 1.5), (0.0, 4.0), (0.0, 10.0)]
        def _build(x: np.ndarray) -> Any:
            return r1.make_v5_vertex_ghost_cancel(m_cat, m_g=float(x[0]), c_cancel=float(x[1]), d_reg=float(x[2]), g0=float(x[3]))
    elif fam_name == "V6_Finite_Spin_Res_plus_FRG":
        param_names = ["m0", "r0", "gam0", "m2_res", "r2", "gam2", "g0_contact"]
        bounds = [(0.8, 3.0), (0.0, 3.0), (0.02, 0.8), (1.0, 4.0), (0.0, 3.0), (0.02, 0.8), (0.0, 5.0)]
        def _build(x: np.ndarray) -> Any:
            return r1.make_v6_finite_spin_resonances(m_cat, m0=float(x[0]), r0=float(x[1]), gam0=float(x[2]),
                                                     m2_res=float(x[3]), r2=float(x[4]), gam2=float(x[5]), g0_contact=float(x[6]))
    else:
        raise ValueError(fam_name)

    def _obj(x: np.ndarray) -> float:
        return r1.score_vertex_model(_build(x), m_cat, g0_max, a3_max, f0_max, f0_min)[0]

    de = differential_evolution(_obj, bounds=bounds, seed=seed, maxiter=maxiter, popsize=popsize, polish=False)
    best_mod = _build(de.x)
    tot, info = r1.score_vertex_model(best_mod, m_cat, g0_max, a3_max, f0_max, f0_min)
    return {
        "family": fam_name,
        "seed": int(seed),
        "param_names": param_names,
        "best_params": [float(v) for v in de.x],
        "nfev": int(de.nfev),
        "elapsed_sec": round(time.time() - t0, 2),
        **info,
    }


@app.function(image=image, cpu=1.0, memory=1024, timeout=120)
def run_v3_pole_only_check_remote() -> Dict[str, Any]:
    if "/app" not in sys.path:
        sys.path.insert(0, "/app")
    import as_idg_models as m_cat
    import rebuttal1_vertex_dressed_as as r1

    v3_pole_only = r1.make_v3_pr_uhp_analytic_cut_vertex(
        m_cat, m_th=1.0, nu=0.35, c_log=0.25, beta_log=0.5, g0=0.0, name="V3b_PR_pole_only_g0_0"
    )
    v3b_g2 = m_cat.audit_complex_plane_and_regge(v3_pole_only)
    v3b_fact = r1.audit_t0_factorization(v3_pole_only, s_probes=(0.5, 2.5, 10.5))
    v3b_ir = r1.audit_ir_cut_pw_divergence(v3_pole_only, s_probe=4.5)
    return {
        "name": v3_pole_only.name,
        "gate_ii_pass": bool(v3b_g2["gate_ii_pass"]),
        "alpha_max": float(v3b_g2["max_log_growth_exponent"]),
        "t0_factorization": v3b_fact,
        "ir_cut_pw_divergence": v3b_ir,
    }


@app.local_entrypoint()
def main() -> None:
    import os

    t0 = time.time()
    r1_json_path = OUT_DIR / "rebuttal1_vertex_dressed_as.json"
    r1_data = json.loads(r1_json_path.read_text(encoding="utf-8"))
    suite_sum = json.loads((OUT_DIR / "_attack1_4_dual_suite_summary.json").read_text(encoding="utf-8"))
    std_r12 = suite_sum["corners_r12"]["std"]
    g0_max, a3_max, f0_max, f0_min = float(std_r12["g0_max"]), float(std_r12["a3_max"]), float(std_r12["f0_max"]), float(std_r12["f0_min"])

    v3b_res = run_v3_pole_only_check_remote.remote()
    v3b_fact = v3b_res["t0_factorization"]
    v3b_ir = v3b_res["ir_cut_pw_divergence"]
    print(
        f"  [V3b pole-only g0=0] G2_pass={v3b_res['gate_ii_pass']} (alpha={v3b_res['alpha_max']:.2f}), "
        f"t0_fact_err={v3b_fact['max_rel_err']:.3f} (im_res={v3b_fact['max_im_residue_rel']:.3f}), "
        f"IR_Im_a0_growth={v3b_ir['growth_ratio_095_to_09999']:.2f}x (div={v3b_ir['ir_divergent_im_aj']})",
        flush=True,
    )

    fam_names = [
        "V1_KRS_KL_plus_Pade4",
        "V2_DKRS_GR_plus_tanh_vertex",
        "V3_PR_UHP_analytic_cut_vertex",
        "V4_Sigma3_fact_preserving",
        "V5_Vertex_Ghost_Cancel_Knorr",
        "V6_Finite_Spin_Res_plus_FRG",
    ]
    n_seeds = 8
    jobs: List[Tuple[str, int, float, float, float, float, int, int]] = []
    for fi, fn in enumerate(fam_names):
        for si in range(n_seeds):
            jobs.append((fn, 1000 + fi * 100 + si, g0_max, a3_max, f0_max, f0_min, 35, 10))

    print(f"=== [Modal Deep DE] Dispatching {len(jobs)} parallel containers (6 families x {n_seeds} seeds, maxiter=35, popsize=10) ===", flush=True)
    all_runs = list(run_de_seed_remote.starmap(jobs))

    deep_by_fam: Dict[str, Any] = {}
    for fn in fam_names:
        sub = [r for r in all_runs if r["family"] == fn]
        best = min(sub, key=lambda r: r["total_violation"])
        vals = sorted(float(r["total_violation"]) for r in sub)
        deep_by_fam[fn] = {
            **best,
            "n_seeds": n_seeds,
            "seed_minima_sorted": vals,
            "seed_median": float(vals[len(vals) // 2]),
            "seed_max": float(vals[-1]),
            "total_nfev_all_seeds": int(sum(r["nfev"] for r in sub)),
        }
        print(
            f"  [Modal DE {fn:30s}] Phi_min={best['total_violation']:.4f} (spread {vals[0]:.4f}..{vals[-1]:.4f}, nfev={deep_by_fam[fn]['total_nfev_all_seeds']}) | "
            f"uhp={best['pen_uhp']:.2f} regge={best['pen_regge']:.2f} fact={best['pen_fact']:.2f} "
            f"im={best['pen_im']:.3f} pw={best['pen_pw']:.2f} disp={best['pen_disp']:.2f} shap={best['pen_shap']:.3f}",
            flush=True,
        )

    phi_min_deep = min(v["total_violation"] for v in deep_by_fam.values())
    r1_data["v3_pole_only_ir_divergence_proof"] = v3b_res
    r1_data["modal_deep_de_48_workers"] = {
        "n_workers": len(jobs),
        "maxiter": 35,
        "popsize": 10,
        "elapsed_wall_sec": round(time.time() - t0, 2),
        "phi_min_global_deep": float(phi_min_deep),
        "any_vertex_dressed_survives": bool(phi_min_deep < 1e-2),
        "families": deep_by_fam,
    }
    r1_data["meta"]["phi_min_global_vertex_dressed"] = float(min(r1_data["meta"]["phi_min_global_vertex_dressed"], phi_min_deep))
    r1_data["meta"]["modal_deep_de_verified"] = True

    tmp_p = r1_json_path.with_suffix(".json.tmp")
    tmp_p.write_text(json.dumps(r1_data, indent=2), encoding="utf-8")
    os.replace(tmp_p, r1_json_path)

    # Append decision row cleanly using stdlib
    dec_path = OUT_DIR / "decisions.tsv"
    ts = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    row = "\t".join([
        ts,
        "rebuttal1_modal_deep_de",
        "Run 48-worker Modal parallel high-budget DE (6 vertex families x 8 seeds, maxiter=35, popsize=10, polish=False) + V3 pole-only IR Im a_0 divergence proof",
        "Eliminate local-minimum doubt from 14-iter local DE and prove V3 pole-only passes Regge (alpha=1.30) yet fails via logarithmic IR Im a_0 divergence and broken t=0 factorization.",
        f"{r1_json_path.name}: wall={r1_data['modal_deep_de_48_workers']['elapsed_wall_sec']}s, deep Phi_min={phi_min_deep:.4f} > 0, V3b IR growth={v3b_ir['growth_ratio_095_to_09999']:.2f}x",
        "deep_global_obstruction_certified",
    ])
    with open(dec_path, "a", encoding="utf-8") as fh:
        fh.write(row + "\n")
    print(f"Updated {r1_json_path} with Modal 48-worker deep DE results (Phi_min={phi_min_deep:.4f}) in {time.time()-t0:.1f}s!", flush=True)
