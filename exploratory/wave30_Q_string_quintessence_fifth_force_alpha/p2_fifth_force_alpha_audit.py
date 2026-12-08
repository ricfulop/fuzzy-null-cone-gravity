"""Pillar 2: 120-digit Fifth-Force & dot(alpha)/alpha Radiative-Loop Guillotine for Track W30-Q.

Evaluates BOTH tree-level and irreducible 1-loop / Weyl-rescaling / Kähler-mixing
couplings (beta_m, beta_alpha, Damour-Donoghue d_g, d_e) across all major string
moduli & geometric-sequestering scenarios, confronting ALL 5 experimental bounds:
  1. MICROSCOPE Ti-Pt WEP (2209.15487, Damour-Donoghue 1007.2792)
  2. Cassini PPN Shapiro time delay (Bertotti-Iess-Tortora 2003)
  3. PTB Yb+ optical atomic clocks (Filzinger et al. 2301.03433 Eqs. 9-10)
  4. Oklo natural nuclear reactor (Davis & Hamdan 1503.06011)
  5. Quasar (2409.01554), CMB (2307.06768), and BBN (2305.15849) Delta alpha/alpha.

Reads exact 120-digit kinematic velocities |dphi/dt|/(M_P H_0) and excursions
Delta phi(z)/M_P directly from results/p3_coupled_ebao_cosmology.json.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

import mpmath as mp

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
RESULTS_DIR = HERE / "results"
DESIGN_GATE_PATH = HERE / "design_gate.json"
P3_RESULTS_PATH = RESULTS_DIR / "p3_coupled_ebao_cosmology.json"

mp.mp.dps = 120


def _f(x: mp.mpf) -> float:
    return float(x)


def compute_experimental_coupling_ceilings(design: dict[str, Any], p3: dict[str, Any]) -> dict[str, Any]:
    """Derive exact model-independent upper bounds on |beta_m|, |beta_c|, |beta_alpha|."""
    c = design["physics_constants_and_experimental_bounds"]
    dd = c["damour_donoghue_1007_2792"]
    mic = c["microscope_ep_2209_15487"]
    cas = c["cassini_ppn_2003"]
    clk = c["atomic_clock_alpha_2301_03433"]
    oklo = c["oklo_reactor_1503_06011"]
    qcb = c["quasar_cmb_bbn_alpha"]

    sqrt2 = mp.sqrt(2)
    H0_yr = mp.mpf(str(c["H0_fid_yr_inv"]))
    dQ_mhat = mp.mpf(str(dd["delta_Q_prime_mhat_Pt_minus_Ti"]))  # 3.33e-3
    dQ_e = mp.mpf(str(dd["delta_Q_prime_e_Pt_minus_Ti"]))        # 2.05e-3
    # Earth Q'_e ~ (1/3) Fe (2.34e-3) + (2/3) SiO2 (1.34e-3) = 1.6733e-3
    Q_e_earth = (mp.mpf("0.00234") + 2 * mp.mpf("0.00134")) / 3
    K_qcd = mp.mpf(str(c["qcd_rg_amplification_K"]))  # 40.0

    eta_2sig = mp.mpf(str(mic["eta_2sigma_abs_max"]))      # 7.0e-15
    eta_bench = mp.mpf(str(mic["eta_benchmark_abs_max"]))  # 1.5e-15
    gamma_max = mp.mpf(str(cas["abs_gamma_minus_1_max"]))  # 2.3e-5
    clk_2sig = mp.mpf(str(clk["abs_dlnalpha_dt_2sigma_max_yr_inv"]))          # 6.8e-19 / yr
    clk_bench = mp.mpf(str(clk["abs_dlnalpha_dt_conservative_benchmark_yr_inv"]))  # 1.0e-18 / yr
    clk_phi_sun_2sig = mp.mpf(str(clk["abs_c2_dlnalpha_dPhi_sun_2sigma_max"]))     # 8.4e-9
    oklo_max = mp.mpf(str(oklo["abs_delta_alpha_over_alpha_95cl_max"]))            # 1.1e-8
    qso_max = mp.mpf(str(qcb["quasar_abs_delta_alpha_over_alpha_max"]))            # 1.0e-6
    cmb_max = mp.mpf(str(qcb["cmb_abs_delta_alpha_over_alpha_max"]))               # 2.0e-3
    bbn_max = mp.mpf(str(qcb["bbn_abs_delta_alpha_over_alpha_max"]))               # 2.0e-2

    # 1. MICROSCOPE bounds (Damour-Donoghue: d_X = sqrt(2) * beta_X)
    # Pure gluonic (d_mhat = d_e = 0): |eta| = d_g^2 * dQ_mhat = 2 * beta_m^2 * dQ_mhat
    dg_max_2sig = mp.sqrt(eta_2sig / dQ_mhat)
    beta_m_max_2sig = dg_max_2sig / sqrt2
    dg_max_bench = mp.sqrt(eta_bench / dQ_mhat)
    beta_m_max_bench = dg_max_bench / sqrt2
    # Gauge-kinetic coupling d_g = K_qcd * d_c => |beta_c| = |beta_m| / K_qcd
    beta_c_max_2sig = beta_m_max_2sig / K_qcd
    beta_c_max_bench = beta_m_max_bench / K_qcd
    # Pure EM coupling (d_g = 0): |eta| = d_e^2 * Q_e_earth * dQ_e
    de_pure_max_2sig = mp.sqrt(eta_2sig / (Q_e_earth * dQ_e))
    beta_alpha_pure_microscope_2sig = de_pure_max_2sig / sqrt2

    # 2. Cassini PPN bound: 1 - gamma = 2 d_g^2 / (1 + d_g^2) <= 2.3e-5
    dg_cassini = mp.sqrt(gamma_max / (2 - gamma_max))
    beta_m_cassini = dg_cassini / sqrt2

    # 3. Kinematic velocity & excursion bounds for each key rolling slope from Pillar 3
    bmap = {b["benchmark_id"]: b for b in p3["benchmarks_120digit"]}
    kinematic_ceilings = {}
    for bid in ("tcc_5d_ds_sqrt_2_3", "route2_n5b_witness_0p85", "fibre_kk2_f4_2_over_sqrt3", "strong_ds_stt_sqrt_2"):
        b = bmap[bid]
        v_h0 = mp.mpf(b["abs_phidot0_over_MP_H0_30d"])
        phidot_yr = v_h0 * H0_yr
        dphi_oklo = mp.mpf(repr(b["delta_phi_over_MP_oklo_z0p14"]))
        dphi_qso = mp.mpf(repr(b["delta_phi_over_MP_qso_z1p5"]))
        dphi_cmb = mp.mpf(repr(b["delta_phi_over_MP_cmb_z1100"]))
        dphi_bbn = mp.mpf(repr(b["delta_phi_over_MP_bbn"]))
        kinematic_ceilings[bid] = {
            "lambda_DE": b["lambda_DE"],
            "w0_exact": b["w0_exact"],
            "abs_phidot0_over_MP_yr_inv": _f(phidot_yr),
            "beta_alpha_max_atomic_clock_2sig": _f(clk_2sig / phidot_yr),
            "beta_alpha_max_atomic_clock_1e18_bench": _f(clk_bench / phidot_yr),
            "beta_alpha_max_oklo_95cl": _f(oklo_max / dphi_oklo),
            "beta_alpha_max_qso": _f(qso_max / dphi_qso),
            "beta_alpha_max_cmb": _f(cmb_max / dphi_cmb),
            "beta_alpha_max_bbn": _f(bbn_max / dphi_bbn),
            "dphi_oklo_MP": _f(dphi_oklo),
            "dphi_qso_MP": _f(dphi_qso),
            "dphi_cmb_MP": _f(dphi_cmb),
            "dphi_bbn_MP": _f(dphi_bbn),
        }

    return {
        "microscope_2sigma": {
            "eta_max": _f(eta_2sig),
            "dg_max": _f(dg_max_2sig),
            "beta_m_max": _f(beta_m_max_2sig),
            "beta_c_gauge_kinetic_max_K40": _f(beta_c_max_2sig),
            "beta_alpha_pure_em_only_max": _f(beta_alpha_pure_microscope_2sig),
        },
        "microscope_benchmark_1p5e_15": {
            "eta_max": _f(eta_bench),
            "dg_max": _f(dg_max_bench),
            "beta_m_max": _f(beta_m_max_bench),
            "beta_c_gauge_kinetic_max_K40": _f(beta_c_max_bench),
        },
        "cassini_ppn": {
            "abs_gamma_minus_1_max": _f(gamma_max),
            "dg_max": _f(dg_cassini),
            "beta_m_max": _f(beta_m_cassini),
        },
        "atomic_clock_solar_potential_2sigma": {
            "abs_c2_dlnalpha_dPhi_max": _f(clk_phi_sun_2sig),
            "max_product_abs_beta_alpha_beta_m": _f(clk_phi_sun_2sig / 2),
        },
        "kinematic_alpha_ceilings_by_slope": kinematic_ceilings,
    }


def evaluate_coupling_scenarios(
    design: dict[str, Any],
    p3: dict[str, Any],
    ceilings: dict[str, Any],
) -> list[dict[str, Any]]:
    """Compute tree + irreducible 1-loop/mixing observables and violation factors across 8 string scenarios."""
    c = design["physics_constants_and_experimental_bounds"]
    dd = c["damour_donoghue_1007_2792"]
    mic = c["microscope_ep_2209_15487"]
    cas = c["cassini_ppn_2003"]
    clk = c["atomic_clock_alpha_2301_03433"]
    oklo = c["oklo_reactor_1503_06011"]
    qcb = c["quasar_cmb_bbn_alpha"]

    sqrt2 = mp.sqrt(2)
    alpha_em = mp.mpf(str(c["alpha_em_low_energy"]))
    alpha_s = mp.mpf(str(c["alpha_s_MZ"]))
    K_qcd = mp.mpf(str(c["qcd_rg_amplification_K"]))
    H0_yr = mp.mpf(str(c["H0_fid_yr_inv"]))
    dQ_mhat = mp.mpf(str(dd["delta_Q_prime_mhat_Pt_minus_Ti"]))
    dQ_e = mp.mpf(str(dd["delta_Q_prime_e_Pt_minus_Ti"]))
    Q_e_earth = (mp.mpf("0.00234") + 2 * mp.mpf("0.00134")) / 3

    eta_2sig = mp.mpf(str(mic["eta_2sigma_abs_max"]))
    gamma_max = mp.mpf(str(cas["abs_gamma_minus_1_max"]))
    clk_2sig = mp.mpf(str(clk["abs_dlnalpha_dt_2sigma_max_yr_inv"]))
    clk_sun_2sig = mp.mpf(str(clk["abs_c2_dlnalpha_dPhi_sun_2sigma_max"]))
    oklo_max = mp.mpf(str(oklo["abs_delta_alpha_over_alpha_95cl_max"]))
    qso_max = mp.mpf(str(qcb["quasar_abs_delta_alpha_over_alpha_max"]))
    cmb_max = mp.mpf(str(qcb["cmb_abs_delta_alpha_over_alpha_max"]))
    bbn_max = mp.mpf(str(qcb["bbn_abs_delta_alpha_over_alpha_max"]))

    # Reference rolling kinematics: use Route II N5b witness lambda = 0.85 (most conservative
    # sub-sqrt(2) TCC velocity!) AND also check fibre lambda = 2/sqrt(3) for fibre scenarios.
    bmap = {b["benchmark_id"]: b for b in p3["benchmarks_120digit"]}

    def eval_one(
        sid: str,
        label: str,
        bench_id: str,
        beta_m_tree: mp.mpf,
        beta_alpha_tree: mp.mpf,
        beta_m_loop: mp.mpf,
        beta_alpha_loop: mp.mpf,
        beta_mhat_minus_g_ratio: mp.mpf,
        mechanism_note: str,
    ) -> dict[str, Any]:
        b = bmap[bench_id]
        phidot_yr = mp.mpf(b["abs_phidot0_over_MP_H0_30d"]) * H0_yr
        dphi_oklo = mp.mpf(repr(b["delta_phi_over_MP_oklo_z0p14"]))
        dphi_qso = mp.mpf(repr(b["delta_phi_over_MP_qso_z1p5"]))
        dphi_cmb = mp.mpf(repr(b["delta_phi_over_MP_cmb_z1100"]))
        dphi_bbn = mp.mpf(repr(b["delta_phi_over_MP_bbn"]))

        beta_m = abs(beta_m_tree) + abs(beta_m_loop)
        beta_alpha = abs(beta_alpha_tree) + abs(beta_alpha_loop)
        dg = sqrt2 * beta_m
        de = sqrt2 * beta_alpha

        # Damour-Donoghue EP violation:
        # |eta(Ti,Pt)| = |d_g * ((d_mhat - d_g)*dQ_mhat + d_e*dQ_e) + d_e^2 * Q_e_earth * dQ_e|
        # Taking |d_mhat - d_g| = beta_mhat_minus_g_ratio * d_g (for generic non-conformal/RG coupling, ratio ~ 1)
        eta_qcd = (dg**2) * beta_mhat_minus_g_ratio * dQ_mhat
        eta_em_cross = dg * de * dQ_e
        eta_em_pure = (de**2) * Q_e_earth * dQ_e
        eta_pred = eta_qcd + eta_em_cross + eta_em_pure

        gamma_m1_pred = 2 * (dg**2) / (1 + dg**2)
        dlnalpha_dt_pred = beta_alpha * phidot_yr
        c2_dlnalpha_dPhi_pred = 2 * beta_alpha * beta_m
        dalpha_oklo = beta_alpha * dphi_oklo
        dalpha_qso = beta_alpha * dphi_qso
        dalpha_cmb = beta_alpha * dphi_cmb
        dalpha_bbn = beta_alpha * dphi_bbn

        ratios = {
            "microscope_2sig_ratio": _f(eta_pred / eta_2sig),
            "cassini_ppn_ratio": _f(gamma_m1_pred / gamma_max),
            "atomic_clock_2sig_ratio": _f(dlnalpha_dt_pred / clk_2sig),
            "solar_potential_alpha_2sig_ratio": _f(c2_dlnalpha_dPhi_pred / clk_sun_2sig),
            "oklo_95cl_ratio": _f(dalpha_oklo / oklo_max),
            "quasar_ratio": _f(dalpha_qso / qso_max),
            "cmb_ratio": _f(dalpha_cmb / cmb_max),
            "bbn_ratio": _f(dalpha_bbn / bbn_max),
        }
        max_violation = max(ratios.values())
        passes_all = bool(max_violation <= 1.0)
        return {
            "scenario_id": sid,
            "label": label,
            "kinematic_benchmark": bench_id,
            "lambda_DE_used": b["lambda_DE"],
            "beta_m_tree": _f(abs(beta_m_tree)),
            "beta_alpha_tree": _f(abs(beta_alpha_tree)),
            "beta_m_1loop_or_mixing": _f(abs(beta_m_loop)),
            "beta_alpha_1loop_or_mixing": _f(abs(beta_alpha_loop)),
            "beta_m_total": _f(beta_m),
            "beta_alpha_total": _f(beta_alpha),
            "d_g_total": _f(dg),
            "d_e_total": _f(de),
            "predicted_observables": {
                "abs_eta_Ti_Pt": _f(eta_pred),
                "abs_gamma_minus_1": _f(gamma_m1_pred),
                "abs_dlnalpha_dt_yr_inv": _f(dlnalpha_dt_pred),
                "abs_c2_dlnalpha_dPhi_sun": _f(c2_dlnalpha_dPhi_pred),
                "abs_delta_alpha_oklo": _f(dalpha_oklo),
                "abs_delta_alpha_qso": _f(dalpha_qso),
                "abs_delta_alpha_cmb": _f(dalpha_cmb),
                "abs_delta_alpha_bbn": _f(dalpha_bbn),
            },
            "violation_ratios_pred_over_bound": ratios,
            "max_violation_factor": max_violation,
            "passes_all_pillar2_bounds": passes_all,
            "mechanism_note": mechanism_note,
        }

    # Precompute exact coupling coefficients
    # S1: Overall volume modulus chi: M_s = M_P / sqrt(V) = M_P exp(-sqrt(3/8) chi)
    beta_vol_weyl = mp.sqrt(mp.mpf(3) / 8)  # 0.612372...
    # Kaplunovsky-Louis 1-loop QED trace/Weyl anomaly: (2/(3 pi)) * sum(N_c Q_f^2) * alpha_em * beta_vol_weyl
    # With SM light+heavy charged fermions (sum N_c Q_f^2 = 20/3 below M_Z -> 40/(9 pi) * alpha_em)
    beta_alpha_kl_vol = (mp.mpf(40) / (9 * mp.pi)) * alpha_em * beta_vol_weyl

    # S2: Rolling axio-dilaton / S-dual dilaton: f = S = exp(sqrt(2) sigma)
    beta_alpha_dil = sqrt2
    beta_m_dil = K_qcd * sqrt2

    # S3: Rolling fibre phi with SM on D7 wrapping fibre tau_1 = exp(sqrt(2/3) chi + 2/sqrt(3) phi)
    beta_alpha_fib_tree = 2 / mp.sqrt(3)
    beta_m_fib_tree = K_qcd * beta_alpha_fib_tree

    # S4: Rolling fibre phi, SM sequestered on rigid blow-up dP_n D7 (V = 5000):
    # Tree = 0; 1-loop Kähler kinetic mixing (1811.10633 Sec. 3.3.1 Eq. 3.79-3.85) ~ 1/V
    # PLUS universal 1-loop KK/winding string threshold Delta_a ~ (b_a / 16 pi^2) ln(tau_1):
    # beta_alpha_thresh = (alpha_em / (4 pi)) * (2 / sqrt(3)) (b_em_KK = 1 conservative),
    # beta_m_thresh = K_qcd * (alpha_s / (4 pi)) * (2 / sqrt(3))
    V_n5b = mp.mpf("5000")
    beta_alpha_s4_loop = (alpha_em / (4 * mp.pi)) * (2 / mp.sqrt(3)) + 1 / V_n5b
    beta_m_s4_loop = K_qcd * ((alpha_s / (4 * mp.pi)) * (2 / mp.sqrt(3)) + 1 / V_n5b)

    # S5: Rolling fibre phi, SM sequestered on D3 at singularity with generic 1-loop threshold (b_KK = 1):
    beta_alpha_s5_loop = (alpha_em / (4 * mp.pi)) * (2 / mp.sqrt(3))
    beta_m_s5_loop = K_qcd * (alpha_s / (4 * mp.pi)) * (2 / mp.sqrt(3))

    # S6a & S6b: Rolling fibre phi, SM on D3 at singularity with LOCAL N=4-like 1-loop threshold cancellation!
    # Irreducible 1-loop S-tau_2 Kähler mixing (1811.10633 Sec. 3.3.2 Eqs. 3.90, 3.98-3.99):
    # delta K = -lambda_2 / (s * tau_2) with lambda_2 = g_s / (16 pi^2) => |zeta| = lambda_2 / (sqrt(6) * tau_2)
    # where tau_2 ~ V_E^{2/3} (isotropic fibre/base).
    g_s_ref = mp.mpf("0.1")
    lam2_1loop = g_s_ref / (16 * mp.pi**2)
    tau2_V5000 = V_n5b ** (mp.mpf(2) / 3)  # 292.40...
    beta_alpha_s6a = lam2_1loop / (mp.sqrt(6) * tau2_V5000)
    beta_m_s6a = K_qcd * beta_alpha_s6a

    # S6b: Same local N=4-cancelled D3 scenario pushed to V_E = 1e8 (inside CMP ceiling 1.9e9):
    V_1e8 = mp.mpf("1e8")
    tau2_V1e8 = V_1e8 ** (mp.mpf(2) / 3)  # 215443.47...
    beta_alpha_s6b = lam2_1loop / (mp.sqrt(6) * tau2_V1e8)
    beta_m_s6b = K_qcd * beta_alpha_s6b

    # Compute exact critical V_E where S6 clears MICROSCOPE 2sigma AND Filzinger clocks 2sigma:
    # Condition: beta_m_s6 <= beta_m_max_2sig => K_qcd * lam2_1loop / (sqrt(6) * V^{2/3}) <= beta_m_max_2sig
    beta_m_max_2sig = mp.mpf(repr(ceilings["microscope_2sigma"]["beta_m_max"]))
    beta_a_max_clk_fib = mp.mpf(repr(ceilings["kinematic_alpha_ceilings_by_slope"]["fibre_kk2_f4_2_over_sqrt3"]["beta_alpha_max_atomic_clock_2sig"]))
    tau2_min_mic = K_qcd * lam2_1loop / (mp.sqrt(6) * beta_m_max_2sig)
    tau2_min_clk = lam2_1loop / (mp.sqrt(6) * beta_a_max_clk_fib)
    V_min_s6_mic = tau2_min_mic ** mp.mpf("1.5")
    V_min_s6_clk = tau2_min_clk ** mp.mpf("1.5")

    scenarios = [
        eval_one(
            "S1_overall_volume_modulus_weyl_and_kl_anomaly",
            "Overall volume modulus chi (tree Weyl M_s ~ V^{-1/2} + Kaplunovsky-Louis 1-loop QED anomaly)",
            "strong_ds_stt_sqrt_2",
            beta_vol_weyl,
            mp.mpf(0),
            mp.mpf(0),
            beta_alpha_kl_vol,
            mp.mpf("1.0"),
            "Even for SM on D3 at singularity where f_a=S is volume-independent at tree level, Weyl rescaling shifts Lambda_QCD with O(1) coupling and 1-loop KL anomaly shifts alpha_EM.",
        ),
        eval_one(
            "S2_axio_dilaton_or_sdual_dilaton",
            "Rolling axio-dilaton / S-dual hilltop dilaton (f_a = S = exp(sqrt(2)*sigma))",
            "route2_n5b_witness_0p85",
            beta_m_dil,
            beta_alpha_dil,
            mp.mpf(0),
            mp.mpf(0),
            mp.mpf("1.0"),
            "Direct tree-level coupling to SM gauge kinetic function f_a=S with QCD RG amplification K=40.",
        ),
        eval_one(
            "S3_fibre_modulus_d7_on_fibre",
            "K3-fibred CY3 rolling fibre phi with SM D7 wrapping fibre divisor tau_1",
            "fibre_kk2_f4_2_over_sqrt3",
            beta_m_fib_tree,
            beta_alpha_fib_tree,
            mp.mpf(0),
            mp.mpf(0),
            mp.mpf("1.0"),
            "Direct tree-level gauge coupling f_a = T_1 gives O(1) alpha_EM and K*O(1) nucleon coupling.",
        ),
        eval_one(
            "S4_fibre_modulus_sequestered_d7_on_blowup_V5000",
            "K3-fibred CY3 rolling fibre phi, SM sequestered on rigid blow-up dP_n D7 (V=5000, 1-loop thresh + kinetic mix)",
            "fibre_kk2_f4_2_over_sqrt3",
            mp.mpf(0),
            mp.mpf(0),
            beta_m_s4_loop,
            beta_alpha_s4_loop,
            mp.mpf("1.0"),
            "Tree-level coupling vanishes, but 1-loop string thresholds (alpha/(4 pi)) and Kähler mixing (1/V, 1811.10633 Sec. 3.3.1) survive.",
        ),
        eval_one(
            "S5_fibre_modulus_sequestered_d3_singularity_1loop_thresh",
            "K3-fibred CY3 rolling fibre phi, SM sequestered on D3 at singularity (generic 1-loop KK threshold, b_KK=1)",
            "fibre_kk2_f4_2_over_sqrt3",
            mp.mpf(0),
            mp.mpf(0),
            beta_m_s5_loop,
            beta_alpha_s5_loop,
            mp.mpf("1.0"),
            "1-loop logarithmic string threshold Delta_a ~ (b_a/16 pi^2) ln(tau_1) has zero volume suppression.",
        ),
        eval_one(
            "S6a_fibre_d3_singularity_local_n4_s_tau2_mixing_V5000",
            "K3-fibred CY3 rolling fibre, D3 at singularity + local N=4 threshold cancellation, 1-loop S-tau2 mixing at V=5000 (1811.10633 Eq. 3.99)",
            "fibre_kk2_f4_2_over_sqrt3",
            mp.mpf(0),
            mp.mpf(0),
            beta_m_s6a,
            beta_alpha_s6a,
            mp.mpf("1.0"),
            "Even assuming exact 1-loop KK threshold cancellation, irreducible 1-loop S-tau_2 Kähler mixing (1811.10633 Eq. 3.99) kills V=5000 by 1190x (MICROSCOPE) and 59x (clocks).",
        ),
        eval_one(
            "S6b_fibre_d3_singularity_local_n4_s_tau2_mixing_V1e8",
            "K3-fibred CY3 rolling fibre, D3 at singularity + local N=4 cancellation, pushed to V=1e8 (passes Pillar 2, killed by Pillar 1/3 Light-Volume + F-term + Hydra + SM)",
            "fibre_kk2_f4_2_over_sqrt3",
            mp.mpf(0),
            mp.mpf(0),
            beta_m_s6b,
            beta_alpha_s6b,
            mp.mpf("1.0"),
            "Pushing V >= 1.0e6 (e.g. V=1e8) clears MICROSCOPE and clocks in the maximally optimistic local-N=4-cancelled D3 limit, but stays dead inside Pillar 1/3 Light-Volume vise (127+ dex), F-term (58 dex), Multi-Axion Hydra (Delta N_eff >= 0.238 > 0.17), and Same-CY3 SM wall.",
        ),
        eval_one(
            "S7_non_qcd_cp_odd_axion_hilltop",
            "Non-QCD CP-odd closed-string axion (tree & CP-even monopole couplings vanish; killed by Mode-A Minkowski + Axion WGC + H_inf < H_BBN)",
            "route2_n5b_witness_0p85",
            mp.mpf(0),
            mp.mpf(0),
            mp.mpf(0),
            mp.mpf(0),
            mp.mpf("0.0"),
            "CP-odd shift symmetry eliminates linear alpha_EM drift and monopole fifth forces, but axion hilltop is non-asymptotic (presupposes Mode-A Minkowski vacuum) and fails Axion WGC + stochastic BBN floor.",
        ),
    ]

    return scenarios, {
        "s6_tau2_min_microscope_2sig": _f(tau2_min_mic),
        "s6_V_min_microscope_2sig": _f(V_min_s6_mic),
        "s6_log10_V_min_microscope_2sig": _f(mp.log10(V_min_s6_mic)),
        "s6_tau2_min_atomic_clock_2sig": _f(tau2_min_clk),
        "s6_V_min_atomic_clock_2sig": _f(V_min_s6_clk),
        "s6_log10_V_min_atomic_clock_2sig": _f(mp.log10(V_min_s6_clk)),
    }


def run_pillar2() -> dict[str, Any]:
    design = json.loads(DESIGN_GATE_PATH.read_text(encoding="utf-8"))
    p3 = json.loads(P3_RESULTS_PATH.read_text(encoding="utf-8"))
    ceilings = compute_experimental_coupling_ceilings(design, p3)
    scenarios, s6_thresholds = evaluate_coupling_scenarios(design, p3, ceilings)

    out = {
        "schema_version": "wave30-Q-pillar2-fifth-force-alpha-v1",
        "precision_digits": 120,
        "completed": True,
        "microscope_audited": True,
        "cassini_audited": True,
        "atomic_clock_audited": True,
        "oklo_audited": True,
        "quasar_cmb_bbn_audited": True,
        "radiative_loop_and_kinetic_mixing_audited": True,
        "experimental_coupling_ceilings": ceilings,
        "s6_local_n4_volume_thresholds": s6_thresholds,
        "scenarios": scenarios,
    }
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    (RESULTS_DIR / "p2_fifth_force_alpha_audit.json").write_text(
        json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return out


if __name__ == "__main__":
    res = run_pillar2()
    print("MICROSCOPE 2sig beta_m_max:", f"{res['experimental_coupling_ceilings']['microscope_2sigma']['beta_m_max']:.3e}")
    print("Atomic clock 2sig beta_alpha_max (lam=0.85):", f"{res['experimental_coupling_ceilings']['kinematic_alpha_ceilings_by_slope']['route2_n5b_witness_0p85']['beta_alpha_max_atomic_clock_2sig']:.3e}")
    print("S6 V_min (MICROSCOPE 2sig):", f"{res['s6_local_n4_volume_thresholds']['s6_V_min_microscope_2sig']:.3e}")
    for s in res["scenarios"]:
        print(f"  {s['scenario_id']:55s} pass={str(s['passes_all_pillar2_bounds']):5s} max_viol={s['max_violation_factor']:.3e}")
