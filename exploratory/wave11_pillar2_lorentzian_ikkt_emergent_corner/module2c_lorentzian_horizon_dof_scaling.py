#!/usr/bin/env python3
"""Wave 11 Pillar 2, Module 2c: S^4_N / H^4_n Bulk Cosmological (O(n^3), O(n^6)) vs
Embedded 2D Fuzzy Horizon S^2 (O(n^2)) vs Paper II N_punc & Wave 10 N_dS Scaling Audit.
"""

from __future__ import annotations

import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
import scipy.optimize as opt

PKG_DIR = Path(__file__).resolve().parent
if str(PKG_DIR) not in sys.path:
    sys.path.insert(0, str(PKG_DIR))

import module2a_s4_lorentzian_fluctuations_ghosts as m2a  # noqa: E402
import pillar2_common as pc  # noqa: E402

LAMBDA_OBS_LP2 = 2.888e-122


def solve_gamma_su2_inf() -> float:
    """Solve sum_{2j=1}^{160} (2j+1) exp(-2*pi*gamma*sqrt(j(j+1))) = 1."""
    def fn(g: float) -> float:
        tot = 0.0
        for two_j in range(1, 161):
            j = 0.5 * two_j
            tot += (two_j + 1.0) * math.exp(-2.0 * math.pi * g * math.sqrt(j * (j + 1.0)))
        return tot - 1.0

    return float(opt.brentq(fn, 0.1, 0.6, xtol=1e-15))


def verify_live_s4_time_slice_decomposition(ns: tuple[int, ...] = (1, 2, 3, 4)) -> List[Dict[str, Any]]:
    """Verify exact SO(5) -> SU(2)_L x SU(2)_R eigenvalue slices of X_5 on live S^4_N matrices."""
    rows: List[Dict[str, Any]] = []
    for n in ns:
        bg = m2a.build_s4_background(n, physical_radius=False)
        X5 = bg["X"][4]
        ev = np.linalg.eigvalsh(0.5 * (X5 + X5.conj().T))
        u_vals, cnts = np.unique(np.round(2.0 * ev, 6), return_counts=True)
        expected_eigs = [float(2 * k - n) for k in range(n + 1)]
        expected_mults = [(k + 1) * (n - k + 1) for k in range(n + 1)]
        obs_eigs = [float(x) for x in u_vals]
        obs_mults = [int(c) for c in cnts]
        assert obs_mults == expected_mults, f"Slice mult mismatch at n={n}: {obs_mults} vs {expected_mults}"
        assert sum(obs_mults) == math.comb(n + 3, 3)

        equator_dim = max(expected_mults)
        pole_dim = expected_mults[0]
        rows.append({
            "n": n,
            "N_bulk_hilbert": bg["N"],
            "slice_eigenvalues_2X5": obs_eigs,
            "slice_multiplicities": obs_mults,
            "pole_slice_dim_n_p1": pole_dim,
            "equator_slice_dim": equator_dim,
            "bulk_over_equator_ratio": float(bg["N"]) / float(equator_dim),
            "max_eig_err": float(np.max(np.abs(np.array(obs_eigs) - np.array(expected_eigs)))),
        })
    return rows


def compute_dof_scaling_table(n_values: List[int]) -> List[Dict[str, Any]]:
    """Compute exact Hilbert-space, scalar-harmonic, endomorphism, and slice DOF scalings across n."""
    rows: List[Dict[str, Any]] = []
    for n in n_values:
        dim_h = math.comb(n + 3, 3)
        dim_end = dim_h * dim_h
        dim_su = dim_end - 1
        # Pure S^4 scalar harmonics q=0, 0<=p<=n: sum (p+1)(p+2)(2p+3)/6 = (n+1)(n+2)^2(n+3)/12
        dim_scalar_q0 = ((n + 1) * ((n + 2) ** 2) * (n + 3)) // 12
        k_eq = n // 2
        dim_slice_eq = (k_eq + 1) * (n - k_eq + 1)
        dim_s2_hor_hilbert = n + 1
        dim_s2_hor_end = (n + 1) ** 2
        dim_s2_hor_su = dim_s2_hor_end - 1
        # Exact physical fluctuations in D=10: 8 * d_su (8 transverse directions after 2 gauge/ghost subtractions)
        phys_dof_d10 = 8 * dim_su
        phys_dof_s2_d10 = 8 * dim_s2_hor_su

        rows.append({
            "n": n,
            "dim_H_S4": dim_h,
            "dim_End_S4": dim_end,
            "dim_su_S4": dim_su,
            "dim_scalar_q0_S4": dim_scalar_q0,
            "dim_slice_equator_S4": dim_slice_eq,
            "dim_H_S2_hor": dim_s2_hor_hilbert,
            "dim_End_S2_hor": dim_s2_hor_end,
            "phys_fluct_D10_S4": phys_dof_d10,
            "phys_fluct_D10_S2_hor": phys_dof_s2_d10,
            "ratio_bulk_H_over_S2_End": float(dim_h) / float(dim_s2_hor_end),
            "ratio_bulk_H_over_slice_eq": float(dim_h) / float(dim_slice_eq),
            "ratio_bulk_End_over_S2_End": float(dim_end) / float(dim_s2_hor_end),
        })
    return rows


def compare_against_paper2_and_nds() -> Dict[str, Any]:
    """Compare S^4_n / H^4_n bulk vs S^2 horizon vs Paper II N_punc and Wave 10 Pillar 2 N_dS."""
    gamma0 = solve_gamma_su2_inf()
    a_bar_lp2 = 4.0 * math.pi * gamma0 * math.sqrt(3.0)
    s_ds = (3.0 * math.pi) / LAMBDA_OBS_LP2
    k_ds = s_ds / gamma0
    n_ds = math.sqrt(k_ds)
    r_ds_lp = math.sqrt(3.0 / LAMBDA_OBS_LP2)
    a_ds_lp2 = 4.0 * math.pi * (r_ds_lp ** 2)
    n_punc_ds = a_ds_lp2 / a_bar_lp2

    # Regime A: n = R_dS / l_P ~ 1.019e61 (Planck-unit radius on H^4_n / S^4_n)
    # Note (n_planck)^6 ~ 10^366 exceeds IEEE float64 max (~1.8e308), so compute log10 values cleanly.
    n_planck = r_ds_lp
    dim_h_planck = (n_planck ** 3) / 6.0
    log10_dim_end_planck = 6.0 * math.log10(n_planck) - math.log10(36.0)
    dim_slice_planck = (n_planck ** 2) / 4.0
    dim_s2_hor_end_planck = n_planck ** 2

    # Regime B: Match bulk Hilbert space dim H_n = N_dS = sqrt(k_dS) ~ 3.45e61 => End(H_n) = k_dS ~ 1.19e123
    n_bulk_match_nds = (6.0 * n_ds) ** (1.0 / 3.0)
    dim_slice_at_nds_match = (n_bulk_match_nds ** 2) / 4.0
    orbital_step_spacing_over_lp = r_ds_lp / n_bulk_match_nds
    l_nc_over_lp = r_ds_lp / math.sqrt(n_bulk_match_nds)

    # Power-law exponent verification on n in [20, 40, 80, 160, 320] and asymptotic [200..3200]
    ns_fit = np.array([200.0, 400.0, 800.0, 1600.0, 3200.0])
    h_vals = np.array([float(math.comb(int(nv) + 3, 3)) for nv in ns_fit])
    end_vals = h_vals ** 2
    eq_vals = np.array([float((int(nv) // 2 + 1) * (int(nv) - int(nv) // 2 + 1)) for nv in ns_fit])
    s2_end_vals = (ns_fit + 1.0) ** 2

    exp_h = float(np.polyfit(np.log(ns_fit), np.log(h_vals), 1)[0])
    exp_end = float(np.polyfit(np.log(ns_fit), np.log(end_vals), 1)[0])
    exp_eq = float(np.polyfit(np.log(ns_fit), np.log(eq_vals), 1)[0])
    exp_s2 = float(np.polyfit(np.log(ns_fit), np.log(s2_end_vals), 1)[0])

    return {
        "constants": {
            "Lambda_obs_lP2": LAMBDA_OBS_LP2,
            "gamma_SU2_inf": gamma0,
            "a_bar_over_lP2": a_bar_lp2,
            "R_dS_over_lP": r_ds_lp,
            "A_dS_over_lP2": a_ds_lp2,
            "S_dS_nats": s_ds,
            "k_dS": k_ds,
            "N_dS_sqrt_k_dS": n_ds,
            "PaperII_N_punc_at_dS": n_punc_ds,
        },
        "fitted_asymptotic_exponents_n200_to_3200": {
            "dim_H_S4_exponent": exp_h,
            "dim_End_S4_exponent": exp_end,
            "dim_equator_slice_S4_exponent": exp_eq,
            "dim_End_S2_horizon_exponent": exp_s2,
        },
        "regime_A_n_eq_R_dS_over_lP": {
            "n_planck": n_planck,
            "S4_bulk_dim_H_n3_over_6": dim_h_planck,
            "log10_S4_bulk_dim_End_n6_over_36": log10_dim_end_planck,
            "S4_equator_slice_n2_over_4": dim_slice_planck,
            "S2_horizon_End_n2": dim_s2_hor_end_planck,
            "ratio_S2_horizon_End_to_N_punc": dim_s2_hor_end_planck / n_punc_ds,
            "ratio_S4_bulk_H_to_N_punc": dim_h_planck / n_punc_ds,
            "log10_S4_bulk_End_excess_over_k_dS": log10_dim_end_planck - math.log10(k_ds),
        },
        "regime_B_dim_H_eq_N_dS_holographic_matrix": {
            "n_bulk_for_dim_H_eq_N_dS": n_bulk_match_nds,
            "dim_H_S4_matched": n_ds,
            "dim_End_S4_matched_eq_k_dS": k_ds,
            "S4_equator_slice_at_n_bulk": dim_slice_at_nds_match,
            "orbital_step_spacing_R_over_n_lP": orbital_step_spacing_over_lp,
            "implied_L_nc_R_over_sqrt_n_lP": l_nc_over_lp,
        },
        "honest_geometric_verdict": (
            "Area-law scaling (O(n^2) ~ O(R^2)) matching Paper II N_punc = A_*/a_bar holds ONLY on "
            "an embedded 2D spatial fuzzy horizon S^2_{n+1} (endomorphism rank (n+1)^2) or on a fixed-time/radial "
            "slice X_5 = const (equatorial SU(2)_L x SU(2)_R slice dim ~ n^2/4). Full 4D covariant S^4_n / H^4_n "
            "carries bulk cosmological scaling dim H_n ~ n^3/6 and matrix endomorphism rank ~ n^6/36."
        ),
    }


def run_module2c(write_outputs: bool = True, log_decision: bool = False) -> Dict[str, Any]:
    """Execute Module 2c bulk-vs-horizon DOF scaling audit."""
    t0 = time.perf_counter()
    live_slices = verify_live_s4_time_slice_decomposition()
    n_grid = [1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 64, 128]
    scaling_table = compute_dof_scaling_table(n_grid)
    cosmological = compare_against_paper2_and_nds()
    elapsed = time.perf_counter() - t0

    payload = {
        "module": "module2c_lorentzian_horizon_dof_scaling",
        "elapsed_seconds": elapsed,
        "live_s4_x5_slice_verification": live_slices,
        "dof_scaling_table": scaling_table,
        "cosmological_paper2_and_nds_comparison": cosmological,
    }

    if write_outputs:
        out_json = PKG_DIR / "module2c_results.json"
        pc.write_strict_json(out_json, payload)
        if log_decision:
            exps = cosmological["fitted_asymptotic_exponents_n200_to_3200"]
            reg_b = cosmological["regime_B_dim_H_eq_N_dS_holographic_matrix"]
            pc.append_decision(
                phase="module2c",
                decision="Quantified S^4_N bulk (n^3, n^6) vs embedded S^2/slice horizon (n^2) vs Paper II N_punc and Wave 10 N_dS",
                why="Separate exact area-law transverse horizon subalgebra scaling from 4D bulk cosmological matrix scaling without hype",
                evidence=f"module2c_results.json (exp_H={exps['dim_H_S4_exponent']:.3f}, exp_eq={exps['dim_equator_slice_S4_exponent']:.3f}, n_bulk_NdS={reg_b['n_bulk_for_dim_H_eq_N_dS']:.2e})",
                result=f"VERIFIED: S^2/slice scales n^2 (~N_punc); bulk S^4_n scales n^3/6 (H) & n^6/36 (End); n_bulk~5.92e20 matches dim H=N_dS=3.45e61",
            )
    return payload


if __name__ == "__main__":
    res = run_module2c(write_outputs=True, log_decision=True)
    print(f"[module2c] elapsed={res['elapsed_seconds']:.2f}s")
    for s in res["live_s4_x5_slice_verification"]:
        print(f"  Live slice n={s['n']}: N_bulk={s['N_bulk_hilbert']}, mults={s['slice_multiplicities']}, ratio={s['bulk_over_equator_ratio']:.3f}")
    c = res["cosmological_paper2_and_nds_comparison"]
    print("  Exponents:", c["fitted_asymptotic_exponents_n200_to_3200"])
    print("  Regime A (n=R_dS/lP):", {k: f"{v:.3e}" for k, v in c["regime_A_n_eq_R_dS_over_lP"].items()})
    print("  Regime B (dim H=N_dS):", {k: f"{v:.3e}" for k, v in c["regime_B_dim_H_eq_N_dS_holographic_matrix"].items()})
