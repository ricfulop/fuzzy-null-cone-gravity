"""Module 3D (Stage 2): Fuzzy-Sphere Quantum Scar Cutoff Convergence, BPS vs Non-BPS Phase Scan
against Clarabel KMS SDP, and Fine-Grid SU(N<=12) Myers Trapping Transition mu_c(N, eps).
"""

from __future__ import annotations

import math
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import scipy.linalg as la

PILLAR3_DIR = Path(__file__).resolve().parent
BMN3_DIR = PILLAR3_DIR.parent / "bmn_3mat_kms_bootstrap"
if str(PILLAR3_DIR) not in sys.path:
    sys.path.insert(0, str(PILLAR3_DIR))
if str(BMN3_DIR) not in sys.path:
    sys.path.insert(0, str(BMN3_DIR))

from common_pillar3 import append_decision, save_json_strict
from module3b_sun_benettin_lyapunov_mps import run_benettin_trajectory
from module3c_eth_fuzzy_scars_vs_kms_sdp import (
    _build_angular_j0_vectors,
    analyze_eth_and_scars,
    build_fuzzy_coherent_state,
    build_su2_kms_sdp_clarabel,
)
from su2_3mat_ed import SU2ThreeMatrixED


def _extract_breather_ladder(eth_res: Dict, mu: float) -> Dict:
    """Identify the primary radial breather scar states v=0, 1, 2 across 4*mu windows."""
    # Window centers around ground/first scar ~ E0 + mu, +4*mu, +8*mu (for mu=4.5: ~24.5, 42.2, 59.8)
    states = eth_res["eth_states"]
    top = eth_res["top_scar_candidates"]
    all_high = {r["n"]: r for r in top}
    for r in states:
        if r["ov_fuzzy"] > 0.005:
            all_high[r["n"]] = r
    cands = sorted(all_high.values(), key=lambda r: r["E"])

    E_base = cands[0]["E"] if cands else eth_res["E0"] + mu
    step = 4.0 * mu
    windows = [
        (E_base - 0.35 * step, E_base + 0.35 * step),
        (E_base + 0.65 * step, E_base + 1.35 * step),
        (E_base + 1.65 * step, E_base + 2.35 * step),
    ]
    ladder: List[Optional[Dict]] = []
    for lo, hi in windows:
        in_w = [r for r in cands if lo <= r["E"] <= hi]
        if in_w:
            best = max(in_w, key=lambda r: r["ov_fuzzy"])
            ladder.append(best)
        else:
            ladder.append(None)

    spacings = []
    if ladder[0] is not None and ladder[1] is not None:
        spacings.append(float(ladder[1]["E"] - ladder[0]["E"]))
    if ladder[1] is not None and ladder[2] is not None:
        spacings.append(float(ladder[2]["E"] - ladder[1]["E"]))
    return {
        "ladder_states": ladder,
        "breather_spacings": spacings,
    }


def analyze_eth_from_prebuilt_ops(
    ed: SU2ThreeMatrixED,
    ops: Dict[str, np.ndarray],
    H_ang: np.ndarray,
    sw: np.ndarray,
    p3_hat: np.ndarray,
    mu: float,
    g: float,
    alpha: float,
    omega: float,
    N_cut: int,
) -> Dict:
    """Fast variant of analyze_eth_and_scars reusing prebuilt Fock operator matrices."""
    K, R2, M3, Y4 = ops["K"], ops["R2"], ops["M3"], ops["Y4"]
    H = K + 0.5 * (mu ** 2) * R2 + 0.25 * (g ** 2) * Y4 + alpha * M3
    ev, U = la.eigh(H)
    r2_diag = np.sum(U * (R2 @ U), axis=0)
    m3_diag = np.sum(U * (M3 @ U), axis=0)

    c_cl = (3.0 * alpha + math.sqrt(max(0.0, 9.0 * alpha * alpha - 8.0 * g * g * mu * mu))) / (4.0 * g * g)
    r2_cl = 1.5 * (c_cl ** 2)
    psi_fuzzy = build_fuzzy_coherent_state(
        ed, H_ang, sw, p3_hat, R2_target=r2_cl, omega=omega, N_cut=N_cut, kappa_ang=20.0, kappa_r=2.5
    )
    ov_fuzzy = np.abs(U.T @ psi_fuzzy) ** 2
    E_fuzzy = float(psi_fuzzy @ H @ psi_fuzzy)
    R2_fuzzy = float(psi_fuzzy @ R2 @ psi_fuzzy)
    M3_fuzzy = float(psi_fuzzy @ M3 @ psi_fuzzy)

    target_E_ctrl = max(E_fuzzy, float(ev[min(25, len(ev) - 1)]))
    best_ctrl = None
    best_gap = float("inf")
    for r2_try in (1.5, 2.5, 3.5, 5.0, 7.0, 9.0):
        psi_try = build_fuzzy_coherent_state(
            ed, H_ang, sw, p3_hat, R2_target=r2_try, omega=omega, N_cut=N_cut, kappa_ang=0.0, kappa_r=2.5
        )
        E_try = float(psi_try @ H @ psi_try)
        if abs(E_try - target_E_ctrl) < best_gap:
            best_gap = abs(E_try - target_E_ctrl)
            best_ctrl = psi_try
    ov_triv = np.abs(U.T @ best_ctrl) ** 2
    ipr_fuzzy = float(np.sum(ov_fuzzy ** 2))
    ipr_triv = float(np.sum(ov_triv ** 2))

    ts = np.linspace(0.0, 35.0, 701)
    phases = np.exp(-1j * ts[:, None] * ev[None, :])
    F_fuzzy = np.abs(phases @ ov_fuzzy) ** 2
    F_triv = np.abs(phases @ ov_triv) ** 2

    n_analyze = min(550, int(0.45 * len(ev)))
    dE_win = max(6.0, 0.10 * (ev[n_analyze - 1] - ev[0]))
    high_ov_mask = ov_fuzzy > 0.005
    eth_rows: List[Dict] = []

    for idx in range(n_analyze):
        in_win = np.where((np.abs(ev - ev[idx]) <= dE_win) & (np.arange(len(ev)) != idx))[0]
        if len(in_win) < 12:
            lo = max(0, idx - 12)
            hi = min(len(ev), idx + 13)
            in_win = np.array([j for j in range(lo, hi) if j != idx])
        in_bulk = in_win[~high_ov_mask[in_win]]
        if len(in_bulk) < 10:
            in_bulk = in_win

        mu_m3_std = float(np.mean(m3_diag[in_win]))
        sd_m3_std = float(np.std(m3_diag[in_win]))
        mu_r2_std = float(np.mean(r2_diag[in_win]))
        sd_r2_std = float(np.std(r2_diag[in_win]))

        med_m3 = float(np.median(m3_diag[in_bulk]))
        mad_m3 = 1.4826 * float(np.median(np.abs(m3_diag[in_bulk] - med_m3)))
        med_r2 = float(np.median(r2_diag[in_bulk]))
        mad_r2 = 1.4826 * float(np.median(np.abs(r2_diag[in_bulk] - med_r2)))

        z_m3_std = float((m3_diag[idx] - mu_m3_std) / max(sd_m3_std, 1e-8))
        z_r2_std = float((r2_diag[idx] - mu_r2_std) / max(sd_r2_std, 1e-8))
        z_m3_bulk = float((m3_diag[idx] - med_m3) / max(mad_m3, 1e-8))
        z_r2_bulk = float((r2_diag[idx] - med_r2) / max(mad_r2, 1e-8))
        eth_rows.append(
            {
                "n": int(idx),
                "E": float(ev[idx]),
                "R2": float(r2_diag[idx]),
                "M3": float(m3_diag[idx]),
                "ov_fuzzy": float(ov_fuzzy[idx]),
                "z_M3_std": z_m3_std,
                "z_R2_std": z_r2_std,
                "z_M3_bulk_mad": z_m3_bulk,
                "z_R2_bulk_mad": z_r2_bulk,
            }
        )

    hi_ov_rows = [r for r in eth_rows if r["ov_fuzzy"] > 0.005]
    top_scars = sorted(eth_rows, key=lambda r: r["ov_fuzzy"], reverse=True)[:12]
    return {
        "mu": float(mu),
        "g": float(g),
        "alpha": float(alpha),
        "omega": float(omega),
        "N_cut": int(N_cut),
        "dim_J0": int(H.shape[0]),
        "E0": float(ev[0]),
        "R2_fuzzy_cl": float(r2_cl),
        "E_fuzzy_coh": E_fuzzy,
        "R2_fuzzy_coh": R2_fuzzy,
        "M3_fuzzy_coh": M3_fuzzy,
        "revival_max_t_ge_2": float(np.max(F_fuzzy[ts >= 2.0])),
        "revival_mean_t_ge_5": float(np.mean(F_fuzzy[ts >= 5.0])),
        "ipr_fuzzy": ipr_fuzzy,
        "ipr_triv_control": ipr_triv,
        "control_triv_revival_max_t_ge_2": float(np.max(F_triv[ts >= 2.0])),
        "control_triv_revival_mean_t_ge_5": float(np.mean(F_triv[ts >= 5.0])),
        "max_abs_z_std_high_ov": float(max((max(abs(r["z_M3_std"]), abs(r["z_R2_std"])) for r in hi_ov_rows), default=0.0)),
        "max_abs_z_bulk_mad_high_ov": float(
            max((max(abs(r["z_M3_bulk_mad"]), abs(r["z_R2_bulk_mad"])) for r in hi_ov_rows), default=0.0)
        ),
        "n_gt3sigma_bulk_high_ov": int(
            sum(1 for r in hi_ov_rows if max(abs(r["z_M3_bulk_mad"]), abs(r["z_R2_bulk_mad"])) > 3.0)
        ),
        "n_gt3sigma_std_all": int(sum(1 for r in eth_rows if max(abs(r["z_M3_std"]), abs(r["z_R2_std"])) > 3.0)),
        "top_scar_candidates": top_scars,
        "eth_states": eth_rows,
    }


def _pinpoint_cliff(rows: List[Dict]) -> Dict:
    """Extract 50%-drop midpoint mu_c and max negative slope d(lambda_max)/d(mu)."""
    mus = np.array([r["mu"] for r in rows], dtype=np.float64)
    lams = np.array([r["lambda_max"] for r in rows], dtype=np.float64)
    lam_hi = float(np.max(lams[: min(2, len(lams))]))
    lam_lo = float(np.min(lams[-min(2, len(lams)) :]))
    mid = 0.5 * (lam_hi + lam_lo)

    mu_c = float(mus[0])
    for i in range(len(mus) - 1):
        if lams[i] >= mid >= lams[i + 1]:
            denom = max(lams[i] - lams[i + 1], 1e-12)
            frac = (lams[i] - mid) / denom
            mu_c = float(mus[i] + frac * (mus[i + 1] - mus[i]))
            break

    slopes = np.diff(lams) / np.diff(mus)
    idx_min = int(np.argmin(slopes))
    max_neg_slope = float(slopes[idx_min])
    mu_steepest = float(0.5 * (mus[idx_min] + mus[idx_min + 1]))

    hks = np.array([r["h_KS_per_N2"] for r in rows], dtype=np.float64)
    return {
        "mu_c_midpoint": mu_c,
        "mu_steepest_slope": mu_steepest,
        "max_neg_slope_dlmax_dmu": max_neg_slope,
        "lambda_pre_cliff": lam_hi,
        "lambda_post_cliff": lam_lo,
        "suppression_ratio": float(lam_lo / max(lam_hi, 1e-12)),
        "hks_pre_cliff": float(hks[0]),
        "hks_post_cliff": float(hks[-1]),
    }


def run_module3d() -> Dict:
    t0 = time.time()

    # 1. Fuzzy-Sphere Quantum Scar Convergence across N_cut in {52, 64, 72, 80}
    scar_conv: List[Dict] = []
    cache_64: Dict = {}
    for nc in (52, 64, 72, 80):
        ts0 = time.time()
        ed = SU2ThreeMatrixED(N_cut=nc, J_max=0, n_u=76)
        H_ang, sw, p3_hat = _build_angular_j0_vectors(N_cut=nc, n_u=76)
        ops = ed.build_J_operators(0, omega=2.2, N_cut_eff=nc)
        res = analyze_eth_from_prebuilt_ops(
            ed, ops, H_ang, sw, p3_hat, mu=4.5, g=1.0, alpha=4.5, omega=2.2, N_cut=nc
        )
        lad = _extract_breather_ladder(res, mu=4.5)
        dt_s = time.time() - ts0
        summary = {
            "N_cut": int(nc),
            "dim_J0": res["dim_J0"],
            "wall_sec": float(dt_s),
            "E0": res["E0"],
            "revival_max_t_ge_2": res["revival_max_t_ge_2"],
            "revival_mean_t_ge_5": res["revival_mean_t_ge_5"],
            "control_triv_revival_max_t_ge_2": res["control_triv_revival_max_t_ge_2"],
            "ipr_fuzzy": res["ipr_fuzzy"],
            "ipr_triv_control": res["ipr_triv_control"],
            "n_gt3sigma_bulk_high_ov": res["n_gt3sigma_bulk_high_ov"],
            "max_abs_z_bulk_mad_high_ov": res["max_abs_z_bulk_mad_high_ov"],
            "max_abs_z_std_high_ov": res["max_abs_z_std_high_ov"],
            "ladder_states": lad["ladder_states"],
            "breather_spacings": lad["breather_spacings"],
        }
        scar_conv.append(summary)
        if nc == 64:
            cache_64 = {
                "ed": ed,
                "ops_22": ops,
                "H_ang": H_ang,
                "sw": sw,
                "p3_hat": p3_hat,
                "bps_45": summary,
                "bps_45_raw": res,
            }
        sp_str = [round(x, 3) for x in lad["breather_spacings"]]
        print(
            f"  [Scar Conv N_cut={nc}] dim={res['dim_J0']}, E0={res['E0']:.6f}, "
            f"spacings={sp_str}, n>3={res['n_gt3sigma_bulk_high_ov']}, "
            f"max|z|={res['max_abs_z_bulk_mad_high_ov']:.2f}, rev={res['revival_max_t_ge_2']:.4f}, wall={dt_s:.2f}s",
            flush=True,
        )

    # 2. BPS (alpha = mu) vs Non-BPS (alpha = 1.5*mu) Scar Phase Diagram across mu in {1.5, 2.5, 3.5, 4.5}
    ed52 = SU2ThreeMatrixED(N_cut=52, J_max=0, n_u=76)
    H52, sw52, p52 = _build_angular_j0_vectors(N_cut=52, n_u=76)
    ops52_22 = ed52.build_J_operators(0, omega=2.2, N_cut_eff=52)
    ed64 = cache_64["ed"]
    ops64_22 = cache_64["ops_22"]
    H64, sw64, p64 = cache_64["H_ang"], cache_64["sw"], cache_64["p3_hat"]

    phase_diagram: Dict[str, List[Dict]] = {"bps_a_eq_mu": [], "nonbps_a_eq_1.5mu": []}
    for branch_key, fac in [("bps_a_eq_mu", 1.0), ("nonbps_a_eq_1.5mu", 1.5)]:
        for mu in (1.5, 2.5, 3.5, 4.5):
            alpha = fac * mu
            c_cl = (3.0 * alpha + math.sqrt(max(0.0, 9.0 * alpha * alpha - 8.0 * mu * mu))) / 4.0
            r2_cl = 1.5 * c_cl * c_cl
            om = 2.2 if r2_cl <= 32.0 else min(2.2, max(0.8, 1.4 * 52.0 / max(15.0, r2_cl)))

            if fac == 1.0 and mu == 4.5:
                r64 = cache_64["bps_45_raw"]
                r52_ops = ops52_22
                r52 = analyze_eth_from_prebuilt_ops(ed52, r52_ops, H52, sw52, p52, mu=mu, g=1.0, alpha=alpha, omega=2.2, N_cut=52)
            else:
                ops64 = ops64_22 if abs(om - 2.2) < 1e-12 else ed64.build_J_operators(0, omega=om, N_cut_eff=64)
                ops52 = ops52_22 if abs(om - 2.2) < 1e-12 else ed52.build_J_operators(0, omega=om, N_cut_eff=52)
                r64 = analyze_eth_from_prebuilt_ops(ed64, ops64, H64, sw64, p64, mu=mu, g=1.0, alpha=alpha, omega=om, N_cut=64)
                r52 = analyze_eth_from_prebuilt_ops(ed52, ops52, H52, sw52, p52, mu=mu, g=1.0, alpha=alpha, omega=om, N_cut=52)

            dE0_52_64 = abs(r64["E0"] - r52["E0"])
            phase_diagram[branch_key].append(
                {
                    "mu": float(mu),
                    "alpha": float(alpha),
                    "omega": float(om),
                    "r2_cl": float(r2_cl),
                    "E0_Ncut52": float(r52["E0"]),
                    "E0_Ncut64": float(r64["E0"]),
                    "dE0_52_to_64": float(dE0_52_64),
                    "revival_max_t_ge_2": float(r64["revival_max_t_ge_2"]),
                    "revival_mean_t_ge_5": float(r64["revival_mean_t_ge_5"]),
                    "control_triv_revival_max_t_ge_2": float(r64["control_triv_revival_max_t_ge_2"]),
                    "ipr_fuzzy": float(r64["ipr_fuzzy"]),
                    "ipr_triv_control": float(r64["ipr_triv_control"]),
                    "n_gt3sigma_bulk_high_ov": int(r64["n_gt3sigma_bulk_high_ov"]),
                    "max_abs_z_bulk_mad_high_ov": float(r64["max_abs_z_bulk_mad_high_ov"]),
                    "top_scar_summary": [
                        {k: s[k] for k in ("n", "E", "M3", "R2", "ov_fuzzy", "z_M3_bulk_mad", "z_R2_bulk_mad")}
                        for s in r64["top_scar_candidates"][:4]
                    ],
                }
            )
            print(
                f"  [{branch_key} mu={mu:.1f} a={alpha:.2f}] E0={r64['E0']:.3f} (dE0={dE0_52_64:.1e}), "
                f"rev={r64['revival_max_t_ge_2']:.4f}, ipr={r64['ipr_fuzzy']:.4f}, "
                f"n>3={r64['n_gt3sigma_bulk_high_ov']}, max|z|={r64['max_abs_z_bulk_mad_high_ov']:.2f}",
                flush=True,
            )

    # Matched-temperature (T=2.0) Clarabel degree-8 KMS SDP bounds across the BPS vs non-BPS transition
    ed_full = SU2ThreeMatrixED(N_cut=26, J_max=10, n_u=40)
    kms_phase_cmp: List[Dict] = []
    for label, mu, alpha, om_ed in [
        ("bps_mu1.5_a1.5", 1.5, 1.5, 1.8),
        ("bps_mu2.5_a2.5", 2.5, 2.5, 2.0),
        ("nonbps_mu1.5_a2.25", 1.5, 2.25, 2.0),
    ]:
        sdp_eng = build_su2_kms_sdp_clarabel(mu=mu, g=1.0, alpha=alpha)
        ed_row = ed_full.solve_thermal(mu=mu, g=1.0, alpha=alpha, T_vals=[2.0], omega=om_ed, N_cut_eff=26)["rows"][0]
        kms_row = sdp_eng["solve_T"](2.0, targets=("H", "M3"), use_kappa_lmi=True, enforce_gibbs_sign=True)
        ok_H = bool(kms_row["H"]["min"] - 1e-6 <= ed_row["E"] <= kms_row["H"]["max"] + 1e-6)
        ok_M3 = bool(kms_row["M3"]["min"] - 1e-6 <= ed_row["M3"] <= kms_row["M3"]["max"] + 1e-6)
        kms_phase_cmp.append(
            {
                "label": label,
                "mu": float(mu),
                "alpha": float(alpha),
                "T": 2.0,
                "eq_res": sdp_eng["eq_res"],
                "ed_thermal": ed_row,
                "kms_sdp": kms_row,
                "contained": {"H": ok_H, "M3": ok_M3},
            }
        )
        print(
            f"  [KMS Phase {label}] ED_H={ed_row['E']:.3f} in [{kms_row['H']['min']:.3f}, {kms_row['H']['max']:.3f}], "
            f"ED_M3={ed_row['M3']:.3f} in [{kms_row['M3']['min']:.3f}, {kms_row['M3']['max']:.3f}], ok={(ok_H, ok_M3)}",
            flush=True,
        )

    # 3. Fine-Grid SU(N <= 12) Myers Trapping Transition mu_c(N, eps)
    sweep_specs = [
        ("N4_eps0.25", 4, 0.25, [0.6, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.5], 32, 18.0, 4.5),
        ("N4_eps0.50", 4, 0.50, [0.7, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.6], 32, 18.0, 4.5),
        ("N4_eps1.00", 4, 1.00, [0.8, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.7], 32, 18.0, 4.5),
        ("N6_eps0.25", 6, 0.25, [0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2], 32, 16.0, 4.0),
        ("N6_eps0.50", 6, 0.50, [0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2], 32, 16.0, 4.0),
        ("N6_eps1.00", 6, 1.00, [0.5, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.4], 32, 16.0, 4.0),
        ("N8_eps0.50", 8, 0.50, [0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2], 10, 16.0, 4.0),
        ("N12_eps0.50", 12, 0.50, [0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0], 6, 14.0, 4.0),
    ]

    myers_fine: Dict[str, Dict] = {}
    for skey, N, eps, mu_grid, K_tan, T_tot, T_warm in sweep_specs:
        g_val = 1.0 / math.sqrt(float(N))
        rows_s: List[Dict] = []
        for mu in mu_grid:
            dt = min(0.004, 0.004 / max(1.0, mu * ((N / 4.0) ** 0.75)))
            res_t = run_benettin_trajectory(
                N=N,
                d=3,
                mu=mu,
                g=g_val,
                alpha=g_val * mu,
                E_target=eps * (N * N),
                K_tan=K_tan,
                T_tot=T_tot,
                T_warm=T_warm,
                dt=dt,
                qr_every=25,
                fuzzy_init=True,
                seed=70 + int(round(100.0 * mu)),
            )
            rows_s.append(
                {
                    "N": int(N),
                    "eps": float(eps),
                    "mu": float(mu),
                    "K_tan": int(res_t["K_tan"]),
                    "dt": float(dt),
                    "lambda_max": float(res_t["lambda_max"]),
                    "h_KS_per_N2": float(res_t["h_KS_per_N2"]),
                    "h_KS_full_exact": bool(res_t["h_KS_full_exact"]),
                    "max_rel_dE": float(res_t["max_rel_dE"]),
                    "max_G_norm": float(res_t["max_G_norm"]),
                    "mean_R2": float(res_t["mean_R2"]),
                    "mean_M3": float(res_t["mean_M3"]),
                }
            )
        cliff = _pinpoint_cliff(rows_s)
        myers_fine[skey] = {
            "N": int(N),
            "eps": float(eps),
            "g2N": 1.0,
            "rows": rows_s,
            "cliff": cliff,
        }
        print(
            f"  [Fine Myers {skey:12s}] mu_c={cliff['mu_c_midpoint']:.3f}, steepest={cliff['mu_steepest_slope']:.2f}, "
            f"lmax: {cliff['lambda_pre_cliff']:.3f}->{cliff['lambda_post_cliff']:.3f} "
            f"(ratio={cliff['suppression_ratio']:.3f}), h_KS/N2: {cliff['hks_pre_cliff']:.3f}->{cliff['hks_post_cliff']:.3f}",
            flush=True,
        )

    # Fit scaling exponents of mu_c(N, eps) vs eps at fixed N and vs N at fixed eps=0.50
    eps_list = [0.25, 0.50, 1.00]
    muc_N4 = [myers_fine[f"N4_eps{e:.2f}"]["cliff"]["mu_c_midpoint"] for e in eps_list]
    muc_N6 = [myers_fine[f"N6_eps{e:.2f}"]["cliff"]["mu_c_midpoint"] for e in eps_list]
    beta_eps_N4 = float(np.polyfit(np.log(eps_list), np.log(muc_N4), 1)[0])
    beta_eps_N6 = float(np.polyfit(np.log(eps_list), np.log(muc_N6), 1)[0])

    N_list = [4, 6, 8, 12]
    muc_eps05 = [myers_fine[f"N{n}_eps0.50"]["cliff"]["mu_c_midpoint"] for n in N_list]
    gamma_N = float(np.polyfit(np.log(N_list), np.log(muc_eps05), 1)[0])
    # Also compute (g^2 N eps)^{1/4} normalized critical ratio mu_c / eps^{1/4}
    scaling_summary = {
        "N4_mu_c_vs_eps": dict(zip([str(e) for e in eps_list], muc_N4)),
        "N6_mu_c_vs_eps": dict(zip([str(e) for e in eps_list], muc_N6)),
        "fitted_eps_exponent_N4": beta_eps_N4,
        "fitted_eps_exponent_N6": beta_eps_N6,
        "N_mu_c_at_eps0.50": dict(zip([str(n) for n in N_list], muc_eps05)),
        "fitted_N_exponent_eps0.50": gamma_N,
        "N4_muc_over_eps_quarter": [float(m / (e ** 0.25)) for m, e in zip(muc_N4, eps_list)],
        "N6_muc_over_eps_quarter": [float(m / (e ** 0.25)) for m, e in zip(muc_N6, eps_list)],
    }
    print(
        f"  [Myers Scaling] beta_eps(N=4)={beta_eps_N4:.3f}, beta_eps(N=6)={beta_eps_N6:.3f}, "
        f"gamma_N(eps=0.5)={gamma_N:.3f}, mu_c(N=4,6,8,12)={[round(x,3) for x in muc_eps05]}",
        flush=True,
    )

    elapsed = time.time() - t0
    payload = {
        "module": "module3d_scar_convergence_and_myers_transition",
        "elapsed_sec": float(elapsed),
        "scar_cutoff_convergence": scar_conv,
        "bps_vs_nonbps_phase_diagram": phase_diagram,
        "kms_sdp_phase_comparison": kms_phase_cmp,
        "myers_fine_cliff": myers_fine,
        "scaling_summary": scaling_summary,
    }
    out_path = PILLAR3_DIR / "module3d_results.json"
    save_json_strict(out_path, payload)
    append_decision(
        "module3d",
        "executed Stage 2 scar convergence (N_cut<=80), BPS vs non-BPS phase scan, KMS checks, and fine mu_c(N<=12,eps) grid",
        "test truncation stability of fuzzy-sphere scar tower and measure exact SU(N<=12) Myers cliff scaling",
        "exploratory/wave12_pillar3_matrix_chaos_and_eth/module3d_results.json",
        f"done in {elapsed:.2f}s; beta_eps(N4,N6)=({beta_eps_N4:.3f},{beta_eps_N6:.3f}), mu_c(N=4..12)={[round(x,3) for x in muc_eps05]}",
    )
    return payload


if __name__ == "__main__":
    res = run_module3d()
    print(f"=== Module 3D Complete ({res['elapsed_sec']:.2f}s) ===", flush=True)
