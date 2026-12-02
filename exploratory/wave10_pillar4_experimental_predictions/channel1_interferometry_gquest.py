#!/usr/bin/env python3
"""Channel 1: Interferometry (Holometer, LIGO O3/O4, GQuEST) and Smooth-Gamma Clock Variance.

Computes:
  1. Exact modular-energy variance ratio alpha_eff(k_cl) = <Delta K^2> / S_diamond
     from Moonshot 3's smooth-Gamma Type II_1 observer-clock distribution
     f_k(q) ~ q^{k_cl/2} exp(-beta q / 2), comparing:
       - Pure clock modular statistics (<K_cl> = k_cl + 1, Var(K_cl) = k_cl + 1,
         and exact digamma offset Delta S_clock^{II_1}(k_cl)) verified on a
         continuous lattice against exact analytic Gamma/digamma identities;
       - Finite-cavity regime (A_*/l_P^2 = 400..25600) vs. macroscopic interferometer
         causal diamonds (L in {5, 40, 4000} m, S_diamond ~ 10^71..10^77),
         showing honestly that fixed k_cl = O(1) adds O(10^-70) to alpha_VZ = 1;
       - Model-dependence note distinguishing Tier A/B VZ/BZ transverse-correlated
         sqrt(l_P L) accumulation from local un-enhanced Tier C l_P/L scaling.
  2. Exact SI strain PSD S_h(f), displacement ASD sqrt(S_L(f)), and RMS delta L / L
     for Fermilab Holometer (L = 40 m), LIGO O3/O4 (L = 4000 m), and GQuEST
     (L = 5 m, f ~ 10-30 MHz), plus explicit dimensional checks and current/projected
     exclusion bands on alpha_eff(k_cl).
"""

from __future__ import annotations

import math
import sys
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
from scipy.special import digamma, gammaln

THIS_DIR = Path(__file__).resolve().parent
if str(THIS_DIR) not in sys.path:
    sys.path.insert(0, str(THIS_DIR))

import common_pillar4 as cp


def gamma_clock_analytic_moments(k_cl: float) -> Dict[str, float]:
    """Exact moments and II_1 KL entropy shift of p_k(q) ~ q^k exp(-beta q), q >= 0."""
    if k_cl < 0.0:
        raise ValueError("k_cl must be non-negative")
    mean_k = k_cl + 1.0
    var_k = k_cl + 1.0
    rel_width = 1.0 / math.sqrt(k_cl + 1.0)
    ds_clock = float(gammaln(k_cl + 1.0) - k_cl * digamma(k_cl + 1.0))
    return {
        "k_cl": float(k_cl),
        "mean_K_cl": mean_k,
        "var_K_cl": var_k,
        "std_K_cl": math.sqrt(var_k),
        "rel_std_over_mean": rel_width,
        "delta_S_clock_II1_nats": ds_clock,
    }


def gamma_clock_lattice_verify(k_cl: float, beta: float = 1.0, dq: float = 0.002, q_max: float = 200.0) -> Dict[str, float]:
    """Verify analytic Gamma moments and II_1 entropy shift on a midpoint quadrature lattice."""
    q = np.arange(0.5 * dq, q_max, dq, dtype=np.float64)
    if k_cl == 0.0:
        f = np.exp(-0.5 * beta * q)
    else:
        log_f = 0.5 * k_cl * np.log(q) - 0.5 * beta * q
        log_f -= np.max(log_f)
        f = np.exp(log_f)
    f /= np.linalg.norm(f)
    p = f * f
    k_vals = beta * q
    mean_num = float(np.sum(p * k_vals))
    var_num = float(np.sum(p * ((k_vals - mean_num) ** 2)))
    p_nz = p[p > 1e-30]
    s_disc = float(-np.sum(p_nz * np.log(p_nz)))
    s_clk_ii1 = s_disc - mean_num + math.log(beta * dq)
    ana = gamma_clock_analytic_moments(k_cl)
    return {
        "k_cl": float(k_cl),
        "beta": float(beta),
        "dq": float(dq),
        "mean_K_cl_num": mean_num,
        "mean_K_cl_ana": ana["mean_K_cl"],
        "var_K_cl_num": var_num,
        "var_K_cl_ana": ana["var_K_cl"],
        "delta_S_clock_num": s_clk_ii1,
        "delta_S_clock_ana": ana["delta_S_clock_II1_nats"],
        "abs_err_var": abs(var_num - ana["var_K_cl"]),
        "abs_err_entropy": abs(s_clk_ii1 - ana["delta_S_clock_II1_nats"]),
    }


def compute_alpha_eff_diamond(
    area_over_lp2: float,
    k_cl: float,
    alpha_vz: float = 1.0,
    c_log: float = -1.5,
) -> Dict[str, float]:
    """Compute alpha_eff(k_cl) = (<Delta K_grav^2> + <Delta K_cl^2>) / S_diamond(k_cl)."""
    if area_over_lp2 <= 0.0:
        raise ValueError("area_over_lp2 must be positive")
    s_bh = area_over_lp2 / 4.0
    clk = gamma_clock_analytic_moments(k_cl)
    # Moonshot 3 physical SU(2)_k Verlinde + Type II_1 Gamma clock expansion
    s_uni = s_bh + c_log * math.log(area_over_lp2) + clk["delta_S_clock_II1_nats"]
    dk2_grav = alpha_vz * s_bh
    dk2_tot = dk2_grav + clk["var_K_cl"]
    alpha_eff_exact = dk2_tot / s_uni if s_uni > 0.0 else float("inf")
    alpha_eff_clock_only_shift = alpha_vz + clk["var_K_cl"] / s_bh
    return {
        "area_over_lp2": float(area_over_lp2),
        "S_BH_nats": float(s_bh),
        "S_uni_nats": float(s_uni),
        "k_cl": float(k_cl),
        "var_K_cl": clk["var_K_cl"],
        "delta_S_clock_II1_nats": clk["delta_S_clock_II1_nats"],
        "alpha_VZ_baseline": float(alpha_vz),
        "alpha_eff_finite_S_uni": float(alpha_eff_exact),
        "alpha_eff_additive_clock_over_SBH": float(alpha_eff_clock_only_shift),
        "fractional_clock_shift": float((alpha_eff_exact - alpha_vz) / alpha_vz),
    }


def si_diamond_metrics(length_m: float, alpha_eff: float) -> Dict[str, float]:
    """Exact SI displacement variance, RMS strain, peak PSD, and dimensional checks.

    Uses the Verlinde-Zurek / GQuEST reduced Planck convention:
      l_Pl_red = sqrt(8*pi*G*hbar / c^3) = 8.102701e-35 m
      <delta L^2> = alpha_eff * l_Pl_red * L / (4 * pi)
      S_L_pk(L)   = alpha_eff * l_Pl_red * L^2 / (8 * pi^2 * c)   [m^2 / Hz]
      S_h_pk      = S_L_pk / L^2 = alpha_eff * l_Pl_red / (8 * pi^2 * c)  [1 / Hz]
      Delta f_eff = 2 * pi * c / L   =>   S_h_pk * Delta f_eff == <delta L^2> / L^2.
    """
    if length_m <= 0.0 or alpha_eff < 0.0:
        raise ValueError("Require length_m > 0 and alpha_eff >= 0")

    area_m2 = 4.0 * math.pi * (length_m ** 2)
    area_lp2_std = area_m2 / (cp.L_PL_STD_M ** 2)
    s_diamond_std = area_lp2_std / 4.0

    delta_l2_m2 = alpha_eff * cp.L_PL_RED_M * length_m / (4.0 * math.pi)
    delta_l_rms_m = math.sqrt(delta_l2_m2)
    rms_strain = delta_l_rms_m / length_m

    s_l_pk_m2_hz = alpha_eff * cp.L_PL_RED_M * (length_m ** 2) / (8.0 * (math.pi ** 2) * cp.C_M_S)
    asd_l_pk_m_rthz = math.sqrt(s_l_pk_m2_hz)
    s_h_pk_inv_hz = s_l_pk_m2_hz / (length_m ** 2)
    asd_h_pk_inv_rthz = math.sqrt(s_h_pk_inv_hz)

    f_cross_c_over_2l_hz = cp.C_M_S / (2.0 * length_m)
    f_pk_c_over_2pi_l_hz = cp.C_M_S / (2.0 * math.pi * length_m)
    df_eff_hz = 2.0 * math.pi * cp.C_M_S / length_m
    bandwidth_identity_err = abs(s_h_pk_inv_hz * df_eff_hz - (rms_strain ** 2))

    # Local un-enhanced Planck strain for Tier C contrast
    local_planck_strain = cp.L_PL_STD_M / length_m
    ir_enhancement_factor = rms_strain / local_planck_strain if alpha_eff > 0.0 else 0.0

    return {
        "arm_length_m": float(length_m),
        "alpha_eff": float(alpha_eff),
        "area_m2": float(area_m2),
        "area_over_lp_std_sq": float(area_lp2_std),
        "S_diamond_std_nats": float(s_diamond_std),
        "delta_L_sq_m2": float(delta_l2_m2),
        "delta_L_rms_m": float(delta_l_rms_m),
        "rms_strain_deltaL_over_L": float(rms_strain),
        "S_L_pk_m2_per_Hz": float(s_l_pk_m2_hz),
        "sqrt_S_L_pk_m_per_sqrtHz": float(asd_l_pk_m_rthz),
        "S_h_pk_per_Hz": float(s_h_pk_inv_hz),
        "sqrt_S_h_pk_per_sqrtHz": float(asd_h_pk_inv_rthz),
        "f_light_crossing_c_over_2L_Hz": float(f_cross_c_over_2l_hz),
        "f_peak_c_over_2piL_Hz": float(f_pk_c_over_2pi_l_hz),
        "delta_f_eff_2pic_over_L_Hz": float(df_eff_hz),
        "dimensional_bandwidth_identity_err": float(bandwidth_identity_err),
        "local_unenhanced_planck_strain_lP_over_L": float(local_planck_strain),
        "ir_collective_enhancement_factor": float(ir_enhancement_factor),
    }


def pixellon_psd_profile(freqs_hz: np.ndarray, length_m: float, alpha_eff: float, ir_cutoff: bool = True) -> np.ndarray:
    """Evaluate benchmark geontropic / pixellon strain PSD S_h(f) across frequency.

    Follows the Vermeulen et al. (PRX 2025, arXiv:2404.07524) causal-diamond spectrum:
      - Above f_c = c / (2*pi*L), transverse-arm averaging decays as 1 / (1 + (f/f_c)^2)
        with Michelson transfer roll-off above f_FSR = c / (2*L);
      - With an IR diamond cutoff at f_c, low-frequency modes f << f_c turn over as
        (f/f_c)^2 / (1 + (f/f_c)^2)^2 * 4, peaking at f = f_c with S_h_pk;
      - Without an IR cutoff, S_h(f) remains flat at S_h_pk down to audio bands.
    """
    base = si_diamond_metrics(length_m, alpha_eff)
    s_h_pk = base["S_h_pk_per_Hz"]
    f_c = base["f_peak_c_over_2piL_Hz"]
    u = np.asarray(freqs_hz, dtype=np.float64) / f_c
    if ir_cutoff:
        return s_h_pk * (4.0 * (u ** 2) / ((1.0 + u * u) ** 2))
    return s_h_pk / (1.0 + u * u)


def run_channel1_analysis() -> Dict[str, Any]:
    """Run complete Channel 1 calculations and experimental comparison."""
    k_grid = [0.0, 2.0, 4.0, 8.0, 16.0, 24.0, 28.0, 36.0, 48.0]
    clock_lattice_checks = [gamma_clock_lattice_verify(k_val) for k_val in (0.0, 4.0, 16.0, 28.0, 36.0)]

    # Finite cavity vs macroscopic diamond alpha_eff(k_cl)
    finite_cavity_rows = [compute_alpha_eff_diamond(400.0, k_val) for k_val in k_grid]
    mesoscopic_cavity_rows = [compute_alpha_eff_diamond(51200.0, k_val) for k_val in (0.0, 16.0, 28.0, 36.0)]

    # Interferometer specifications (published baselines + GQuEST target band)
    detectors = [
        {
            "name": "Fermilab Holometer",
            "arm_length_m": 40.0,
            "actual_arm_note": "39.2 m nominal 40 m power-recycled cross-correlated arms",
            "band_hz": [1.0e6, 13.0e6],
            "representative_f_hz": 3.0e6,
            "exp_sqrt_S_L_m_rthz": 2.0e-21,
            "exp_sqrt_S_h_inv_rthz": 2.0e-21 / 40.0,
            "alpha_limit_with_ir_cutoff": 0.7,
            "alpha_limit_no_ir_cutoff": 0.6,
            "status": "Excluded above bound",
        },
        {
            "name": "LIGO O3/O4",
            "arm_length_m": 4000.0,
            "actual_arm_note": "4000 m Fabry-Perot Michelson (100 Hz peak audio band)",
            "band_hz": [50.0, 500.0],
            "representative_f_hz": 100.0,
            "exp_sqrt_S_L_m_rthz": 3.0e-24 * 4000.0,
            "exp_sqrt_S_h_inv_rthz": 3.0e-24,
            "alpha_limit_with_ir_cutoff": 3.0,
            "alpha_limit_no_ir_cutoff": 0.1,
            "status": "Excluded above bound",
        },
        {
            "name": "Caltech/Fermilab GQuEST",
            "arm_length_m": 5.0,
            "actual_arm_note": "5 m photon-counting interferometer (SNSPD signal-sideband readout)",
            "band_hz": [1.0e7, 3.0e7],
            "representative_f_hz": 1.76e7,
            "exp_sqrt_S_L_m_rthz": 2.9e-22 * math.sqrt(0.6),
            "exp_sqrt_S_h_inv_rthz": (2.9e-22 * math.sqrt(0.6)) / 5.0,
            "alpha_limit_with_ir_cutoff": 0.6,
            "alpha_limit_no_ir_cutoff": 0.1,
            "discovery_band_alpha": [0.1, 0.6],
            "integration_note": "~60 hr for alpha < 0.6 (3-sigma); extended dual-IFO reach down to alpha ~ 0.1",
            "status": "Projected discovery / falsification band",
        },
    ]

    detector_predictions: List[Dict[str, Any]] = []
    for det in detectors:
        L = float(det["arm_length_m"])
        si_base = si_diamond_metrics(L, alpha_eff=1.0)
        s_diam = si_base["S_diamond_std_nats"]
        area_lp2 = si_base["area_over_lp_std_sq"]
        # Moonshot 3 Goldilocks clock k_cl = 28, 36
        alpha_k0 = compute_alpha_eff_diamond(area_lp2, 0.0)
        alpha_k28 = compute_alpha_eff_diamond(area_lp2, 28.0)
        alpha_k36 = compute_alpha_eff_diamond(area_lp2, 36.0)
        # Also logarithmic scaling k_cl = ln(A / l_P^2)
        k_log = math.log(area_lp2)
        alpha_klog = compute_alpha_eff_diamond(area_lp2, k_log)

        # Evaluate PSD at representative frequency in both IR-cutoff and flat-plateau models
        f_rep = float(det["representative_f_hz"])
        sh_ir = float(pixellon_psd_profile(np.array([f_rep]), L, alpha_eff=1.0, ir_cutoff=True)[0])
        sh_no_ir = float(pixellon_psd_profile(np.array([f_rep]), L, alpha_eff=1.0, ir_cutoff=False)[0])

        # Compute exact direct SI sensitivity bound on alpha at peak resonance (S_h_exp / S_h_pk)
        exp_sh = float(det["exp_sqrt_S_h_inv_rthz"]) ** 2
        alpha_direct_peak_ratio = exp_sh / si_base["S_h_pk_per_Hz"]

        # Compare predicted alpha_eff(k_cl=36) ~ 1.0 against experimental exclusion / reach
        margin_ir = float(det["alpha_limit_with_ir_cutoff"]) / alpha_k36["alpha_eff_finite_S_uni"]
        margin_no_ir = float(det["alpha_limit_no_ir_cutoff"]) / alpha_k36["alpha_eff_finite_S_uni"]

        detector_predictions.append(
            {
                **det,
                "si_at_alpha_1": si_base,
                "alpha_eff_k0": alpha_k0["alpha_eff_finite_S_uni"],
                "alpha_eff_k28": alpha_k28["alpha_eff_finite_S_uni"],
                "alpha_eff_k36": alpha_k36["alpha_eff_finite_S_uni"],
                "alpha_eff_log_clock": alpha_klog["alpha_eff_finite_S_uni"],
                "clock_shift_k36_over_S_diamond": alpha_k36["fractional_clock_shift"],
                "S_h_at_f_rep_with_ir_per_Hz": sh_ir,
                "sqrt_S_h_at_f_rep_with_ir": math.sqrt(sh_ir),
                "S_h_at_f_rep_no_ir_per_Hz": sh_no_ir,
                "sqrt_S_h_at_f_rep_no_ir": math.sqrt(sh_no_ir),
                "alpha_direct_psd_ratio_at_peak": float(alpha_direct_peak_ratio),
                "ratio_limit_to_M3_ir_cutoff": float(margin_ir),
                "ratio_limit_to_M3_no_ir_cutoff": float(margin_no_ir),
            }
        )

    # Frequency grid for plotting GQuEST (1..100 MHz) & Holometer
    freqs_mhz = np.geomspace(1.0e5, 1.0e8, 120)
    gquest_ir_asd = np.sqrt(pixellon_psd_profile(freqs_mhz, 5.0, 1.0, ir_cutoff=True))
    gquest_noir_asd = np.sqrt(pixellon_psd_profile(freqs_mhz, 5.0, 1.0, ir_cutoff=False))
    holo_ir_asd = np.sqrt(pixellon_psd_profile(freqs_mhz, 40.0, 1.0, ir_cutoff=True))

    return {
        "channel": "Channel 1: Laser & Photon-Counting Interferometry (Holometer, LIGO, GQuEST)",
        "tier": cp.TestabilityTier.TIER_B.value,
        "tier_rationale": (
            "Tier B (Collective-enhancement / IR-accumulation dependent; Tier A at GQuEST if VZ/BZ "
            "sqrt(l_P L) transverse shockwave scaling holds). Under Moonshot 3 fixed k_cl = O(1), "
            "alpha_eff(k_cl) = 1 + O(10^-70) sits squarely inside GQuEST's 0.1-0.6 reach and tests "
            "the IR-cutoff VZ/BZ hypothesis cleanly, whereas local non-enhanced Planck noise (l_P/L ~ 10^-36) "
            "would sit in Tier C."
        ),
        "planck_conventions": {
            "L_PL_STD_m": cp.L_PL_STD_M,
            "L_PL_RED_m": cp.L_PL_RED_M,
            "ratio_red_over_std": cp.L_PL_RED_M / cp.L_PL_STD_M,
            "formula_rms_variance": "<delta L^2> = alpha_eff * l_Pl_red * L / (4 pi)",
            "formula_peak_S_h": "S_h_pk = alpha_eff * l_Pl_red / (8 pi^2 c)",
            "formula_peak_S_L": "S_L_pk = alpha_eff * l_Pl_red * L^2 / (8 pi^2 c)",
        },
        "gamma_clock_lattice_checks": clock_lattice_checks,
        "finite_cavity_alpha_eff_A400": finite_cavity_rows,
        "mesoscopic_cavity_alpha_eff_A51200": mesoscopic_cavity_rows,
        "detectors": detector_predictions,
        "spectral_curves": {
            "freqs_Hz": freqs_mhz.tolist(),
            "gquest_L5m_ir_sqrt_Sh": gquest_ir_asd.tolist(),
            "gquest_L5m_no_ir_sqrt_Sh": gquest_noir_asd.tolist(),
            "holometer_L40m_ir_sqrt_Sh": holo_ir_asd.tolist(),
        },
        "honest_caveats": [
            "Fixed O(1) Gamma-clock shape k_cl in [0, 36] contributes delta alpha ~ (k_cl+1)/S_diamond ~ 1e-69 at L >= 5 m, so Moonshot 3 predicts alpha_eff = 1.000000 (not an O(1) boost above alpha_VZ = 1).",
            "Even logarithmic scaling k_cl = ln(A/l_P^2) ~ 163 shifts alpha_eff by only O(10^-69). Extensive k_cl ~ S_diamond is ruled out by Moonshot 3's Goldilocks E_max ceiling.",
            "Fermilab Holometer (alpha <= 0.7 with IR cutoff) already lightly tensions alpha_VZ = 1.0; LIGO O3/O4 allows alpha <= 3 with IR cutoff c/L and rules out alpha >= 0.1 without IR cutoff.",
            "GQuEST (L = 5 m, f ~ 10-30 MHz) probes directly at the causal-diamond peak f_c = c/(2*pi*L) = 9.54 MHz (c/(2L) = 30.0 MHz), cleanly resolving the 0.1-0.6 alpha_eff band independent of deep-IR extrapolation.",
        ],
    }


def main() -> None:
    res = run_channel1_analysis()
    out_path = cp.PILLAR4_DIR / "channel1_results.json"
    cp.save_json_strict(out_path, res)
    cp.append_decision(
        phase="channel1",
        decision="Computed Gamma-clock alpha_eff(k_cl) and mapped Holometer, LIGO O3/O4, and GQuEST SI strain PSDs",
        why="Quantify exact fixed-k_cl clock contribution vs. Verlinde-Zurek baseline alpha_VZ = 1 in SI units",
        evidence="channel1_interferometry_gquest.py -> channel1_results.json",
        result=f"max_lattice_err={max(r['abs_err_entropy'] for r in res['gamma_clock_lattice_checks']):.2e}; GQuEST S_h_pk^(1/2)={res['detectors'][2]['si_at_alpha_1']['sqrt_S_h_pk_per_sqrtHz']:.3e} Hz^-1/2",
    )
    print(f"Saved {out_path}")
    for d in res["detectors"]:
        si = d["si_at_alpha_1"]
        print(
            f"  [{d['name']}] L={d['arm_length_m']}m | f_pk={si['f_peak_c_over_2piL_Hz']:.2e} Hz | "
            f"sqrt(S_h_pk)={si['sqrt_S_h_pk_per_sqrtHz']:.3e} Hz^-1/2 | sqrt(S_L_pk)={si['sqrt_S_L_pk_m_per_sqrtHz']:.3e} m/rtHz | "
            f"dL/L={si['rms_strain_deltaL_over_L']:.3e} | alpha_k36={d['alpha_eff_k36']:.12f} | "
            f"lim(IR/noIR)={d['alpha_limit_with_ir_cutoff']}/{d['alpha_limit_no_ir_cutoff']}"
        )


if __name__ == "__main__":
    main()
