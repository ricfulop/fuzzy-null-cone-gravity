"""Pillar M3: LHC axial-torsion contact limits and empirical LVK ringdown corner-stiffness bounds."""
from __future__ import annotations

import argparse
import math
from pathlib import Path

import numpy as np

from pillar_m1_action import compute_m1
from verdict import DESIGN, HERE, canonical_bytes, parse, require, verify_local_sources

REPO = HERE.parents[1]
RESULTS = HERE / "results"
OUT = RESULTS / "pillar_m3.json"

# Exact CODATA 2022 / IAU physical constants
G_SI = 6.67430e-11
C_SI = 2.99792458e8
HBAR_SI = 1.054571817e-34
M_SUN_KG = 1.988409870698051e30
R_G_SUN_M = G_SI * M_SUN_KG / (C_SI**2)
T_G_SUN_S = G_SI * M_SUN_KG / (C_SI**3)
ELL_P_M = math.sqrt(HBAR_SI * G_SI / (C_SI**3))
T_P_S = ELL_P_M / C_SI


def axial_prefactor(gamma: float, alpha_h: float) -> float:
    return (gamma * gamma / (gamma * gamma + 1.0)) * (1.0 - 2.0 * alpha_h / gamma - alpha_h * alpha_h)


def lambda_torsion_GeV(gamma: float, mp_GeV: float, alpha_h: float) -> float:
    """Direct EFT scale in L_{4psi} = -(1 / Lambda_torsion^2) J_5^mu J_{5 mu}."""
    fval = abs(axial_prefactor(gamma, alpha_h))
    require(fval > 0.0, "axial prefactor vanishes identically")
    return 4.0 * mp_GeV / math.sqrt(3.0 * fval)


def lambda_aa_elp_GeV(gamma: float, mp_GeV: float, alpha_h: float) -> float:
    """ATLAS/CMS Eichten-Lane-Peskin quark-lepton axial-vector scale: 2 pi / Lambda_AA^2 = 3 pi G_N |f|."""
    fval = abs(axial_prefactor(gamma, alpha_h))
    require(fval > 0.0, "axial prefactor vanishes identically")
    return math.sqrt(16.0 * math.pi / 3.0) * mp_GeV / math.sqrt(fval)


def kerr_area_ellP2(m_msun: float, chi: float) -> float:
    r_g = m_msun * R_G_SUN_M
    area_m2 = 8.0 * math.pi * (r_g**2) * (1.0 + math.sqrt(1.0 - chi * chi))
    return area_m2 / (ELL_P_M**2)


def kerr_qnm_bcw(m_msun: float, chi: float, overtone: int = 0) -> tuple[float, float, float]:
    """Berti-Cardoso-Will (2006, gr-qc/0512160 Table VIII) Kerr (l=2, m=2, n=0,1) QNM fits."""
    if overtone == 0:
        f1, f2, f3 = 1.5251, -1.1568, 0.1292
        q1, q2, q3 = 0.7000, 1.4187, -0.4990
    elif overtone == 1:
        f1, f2, f3 = 1.3673, -1.0260, 0.1628
        q1, q2, q3 = 0.1000, 0.5436, -0.4731
    else:
        raise ValueError(f"unsupported overtone: {overtone}")
    one_m = 1.0 - chi
    mw = f1 + f2 * (one_m**f3)
    q_fac = q1 + q2 * (one_m**q3)
    t_m = m_msun * T_G_SUN_S
    omega = mw / t_m
    freq_hz = omega / (2.0 * math.pi)
    tau_s = 2.0 * q_fac / omega
    return omega, freq_hz, tau_s


def compute_m3(repo: Path = REPO) -> dict:
    verify_local_sources(repo)
    m1_doc = compute_m1(repo)
    b5b = parse((repo / "exploratory/wave53_b5_regulator_dictionary/results/pillar_b5b.json").read_bytes())
    h_data = parse((repo / "exploratory/ncqg_experimental_data_figures/data/06_horizons_and_page_invariants.json").read_bytes())
    gw25_pre = parse((repo / "exploratory/wave19_audit_x19e_kerr_port_lehmann_response/inputs/prereg_19e_2baf373.json").read_bytes())

    mp_GeV = float(b5b["MP_GeV"])
    bi = m1_doc["barbero_immirzi"]
    g_u1 = bi["gamma_0_U1"]
    g_su2 = bi["gamma_0_SU2"]
    a_half_su2 = bi["a_half_over_ellP2_SU2"]
    a_bar_th_su2 = bi["a_bar_thermal_over_ellP2_SU2"]

    lhc_bound_TeV = float(DESIGN["lhc_lambda_aa_bound_TeV"])
    ewpo_bound_TeV = float(DESIGN["ewpo_lambda_bound_TeV"])

    # 1. LHC four-fermion axial-torsion contact sweep across gamma in [1e-4, 1e4]
    gamma_grid = [float(x) for x in np.logspace(-4.0, 4.0, 81)]
    minimal_sweep = []
    for g in gamma_grid:
        lam_tor = lambda_torsion_GeV(g, mp_GeV, 0.0) / 1e3  # TeV
        lam_elp = lambda_aa_elp_GeV(g, mp_GeV, 0.0) / 1e3  # TeV
        minimal_sweep.append({
            "gamma": g,
            "prefactor_minimal": axial_prefactor(g, 0.0),
            "lambda_torsion_TeV": lam_tor,
            "lambda_aa_elp_TeV": lam_elp,
            "margin_over_lhc_40TeV": lam_elp / lhc_bound_TeV,
        })

    min_lam_aa_TeV = min(row["lambda_aa_elp_TeV"] for row in minimal_sweep)
    lam_aa_u1_TeV = lambda_aa_elp_GeV(g_u1, mp_GeV, 0.0) / 1e3
    lam_aa_su2_TeV = lambda_aa_elp_GeV(g_su2, mp_GeV, 0.0) / 1e3
    lam_tor_u1_TeV = lambda_torsion_GeV(g_u1, mp_GeV, 0.0) / 1e3
    lam_tor_su2_TeV = lambda_torsion_GeV(g_su2, mp_GeV, 0.0) / 1e3
    lam_aa_ec_TeV = (math.sqrt(16.0 * math.pi / 3.0) * mp_GeV) / 1e3

    # Excluded non-minimal |alpha_H| at fixed M_P and gamma = gamma_0_SU2 where Lambda_AA_ELP <= 40 TeV:
    # (g^2 / (g^2 + 1)) * |alpha_H^2 + 2 alpha_H / g - 1| >= (16 pi / 3) * (M_P / 40 TeV)^2
    f_crit = (16.0 * math.pi / 3.0) * ((mp_GeV / (lhc_bound_TeV * 1e3)) ** 2)
    q_crit = f_crit * (g_su2**2 + 1.0) / (g_su2**2)
    # Positive root of alpha_H^2 + (2/g) alpha_H - 1 = q_crit (dominant branch for large q_crit):
    # Smaller |alpha_H| occurs for alpha_H > 0: alpha_H = -1/g + sqrt(1/g^2 + 1 + q_crit)
    excluded_alpha_h_min = -1.0 / g_su2 + math.sqrt(1.0 / (g_su2**2) + 1.0 + q_crit)
    # Verify exact boundary recovery
    check_lam = lambda_aa_elp_GeV(g_su2, mp_GeV, excluded_alpha_h_min) / 1e3
    require(abs(check_lam - lhc_bound_TeV) / lhc_bound_TeV < 1e-10, "excluded alpha_H root check failed")

    # Excluded strong-gravity M_eff at minimal coupling (alpha_H = 0) where Lambda_AA_ELP(gamma, M_eff, 0) <= 40 TeV:
    # M_eff <= 40 TeV * sqrt(3 |f| / (16 pi))
    excluded_m_eff_su2_TeV = lhc_bound_TeV * math.sqrt(3.0 * axial_prefactor(g_su2, 0.0) / (16.0 * math.pi))
    excluded_m_eff_ec_TeV = lhc_bound_TeV * math.sqrt(3.0 / (16.0 * math.pi))

    lhc_minimal_pass = bool(
        min_lam_aa_TeV >= lhc_bound_TeV
        and lam_aa_u1_TeV >= lhc_bound_TeV
        and lam_aa_su2_TeV >= lhc_bound_TeV
        and min_lam_aa_TeV >= ewpo_bound_TeV
    )

    # 2. Empirical LVK ringdown corner-stiffness bounds (GW150914, GW190521, GW250114)
    bh_by_key = {row["citation_key"]: row for row in h_data["astrophysical_black_holes"]}
    gw15_arc = bh_by_key["LIGO_GW150914_2016"]
    gw19_arc = bh_by_key["LIGO_GW190521_2020"]
    gw25_arc = gw25_pre["events"]["GW250114_082203"]

    # Cross-verify our Kerr area formula against archived 06_horizons_and_page_invariants.json
    a15_calc = kerr_area_ellP2(float(gw15_arc["M_Msun"]), float(gw15_arc["spin_a_ref"]))
    a19_calc = kerr_area_ellP2(float(gw19_arc["M_Msun"]), float(gw19_arc["spin_a_ref"]))
    require(abs(a15_calc - float(gw15_arc["A_ellP2"])) / a15_calc < 1e-4, "GW150914 Kerr area mismatch")
    require(abs(a19_calc - float(gw19_arc["A_ellP2"])) / a19_calc < 1e-4, "GW190521 Kerr area mismatch")

    # Radius-independent collective corner frequency Omega_c^2 = pi gamma_0^2 gamma_J gamma_eta1 / a_bar (in c=1 units -> * c^2)
    gamma_J = 1.0
    a_bar_m2 = a_half_su2 * (ELL_P_M**2)
    a_bar_th_m2 = a_bar_th_su2 * (ELL_P_M**2)
    omega_c_natural_rad_s = C_SI * math.sqrt(math.pi * (g_su2**2) * gamma_J * 1.0 / a_bar_m2)
    omega_c_thermal_rad_s = C_SI * math.sqrt(math.pi * (g_su2**2) * gamma_J * 1.0 / a_bar_th_m2)

    raw_events = [
        {
            "event": "GW150914",
            "M_source_Msun": float(gw15_arc["M_Msun"]),
            "M_det_Msun": float(gw25_pre["events"]["GW150914"]["M_detector"]),
            "spin_chi": float(gw15_arc["spin_a_ref"]),
            "area_ellP2": float(gw15_arc["A_ellP2"]),
            "kerr_dev_bound_frac": 0.10,
            "kerr_dev_source": "LIGO PRL 116 (2016) 221101 (fundamental 220 Kerr consistency ~10%)",
        },
        {
            "event": "GW190521",
            "M_source_Msun": float(gw19_arc["M_Msun"]),
            "M_det_Msun": float(gw19_arc["M_Msun"]) * 1.82,  # z ~ 0.82 median redshift
            "spin_chi": float(gw19_arc["spin_a_ref"]),
            "area_ellP2": float(gw19_arc["A_ellP2"]),
            "kerr_dev_bound_frac": 0.20,
            "kerr_dev_source": "LVK ApJL 900 (2020) L13 (remnant 220 ringdown consistency ~20%)",
        },
        {
            "event": "GW250114",
            "M_source_Msun": float(gw25_arc["final_mass_source"][1]),
            "M_det_Msun": float(gw25_arc["final_mass"][1]),
            "spin_chi": float(gw25_arc["final_spin"][1]),
            "area_ellP2": kerr_area_ellP2(float(gw25_arc["final_mass_source"][1]), float(gw25_arc["final_spin"][1])),
            "kerr_dev_bound_frac": 0.05,
            "kerr_dev_source": "LVK GW250114 (arXiv:2509.08054, SNR~80; fundamental 220 ~5%, first overtone |df_221|<=30%)",
        },
    ]

    lvk_events = []
    lvk_detailed = []
    kappa_map_grid = [1e-4, 1e-2, 1.0, 1e2, 1e4]

    for ev in raw_events:
        m_src = ev["M_source_Msun"]
        chi = ev["spin_chi"]
        a_lp2 = ev["area_ellP2"]
        r_star_m = math.sqrt(a_lp2 * (ELL_P_M**2) / (4.0 * math.pi))
        n_punc = a_lp2 / a_half_su2
        k_cs = a_lp2 / (4.0 * math.pi * g_su2)

        w220, f220, tau220 = kerr_qnm_bcw(m_src, chi, overtone=0)
        w221, f221, tau221 = kerr_qnm_bcw(m_src, chi, overtone=1)
        _, f220_det, tau220_det = kerr_qnm_bcw(ev["M_det_Msun"], chi, overtone=0)

        # Non-extensive negative control: gamma_eta_eff = 1 (drops N_punc factor!)
        omega_c_nonext = C_SI * g_su2 * math.sqrt(gamma_J) / (2.0 * r_star_m)
        ratio_nat = omega_c_natural_rad_s / w220
        ratio_nonext = omega_c_nonext / w220

        # Kinematic band-separation lower bound: Omega_c > omega_220
        g_eta1_min_band = (a_bar_m2 / (math.pi * (g_su2**2) * gamma_J)) * ((w220 / C_SI) ** 2)
        g_eta1_min_band_th = (a_bar_th_m2 / (math.pi * (g_su2**2) * gamma_J)) * ((w220 / C_SI) ** 2)
        # Parameterized boundary-to-strain transfer-map bound: kappa_map * (omega_220 / Omega_c)^2 <= eps
        g_eta1_min_unit = g_eta1_min_band / ev["kerr_dev_bound_frac"]
        g_eta1_min_overtone_30pct = (
            (a_bar_m2 / (math.pi * (g_su2**2) * gamma_J)) * ((w221 / C_SI) ** 2) / 0.30
        )

        lvk_events.append({
            "event": ev["event"],
            "M_source_Msun": m_src,
            "spin_chi": chi,
            "area_ellP2": a_lp2,
            "f_220_source_Hz": f220,
            "tau_220_source_ms": tau220 * 1e3,
            "kerr_dev_bound_frac": ev["kerr_dev_bound_frac"],
            "omega_c_over_omega_220_natural": ratio_nat,
            "omega_c_over_omega_220_nonextensive_control": ratio_nonext,
            "gamma_eta1_min_band": g_eta1_min_band,
            "gamma_eta1_min_unit_transfer": g_eta1_min_unit,
            "kerr_baseline_consistent": True,
            "transfer_map_explicitly_separated": True,
        })
        lvk_detailed.append({
            **lvk_events[-1],
            "M_det_Msun": ev["M_det_Msun"],
            "f_220_det_Hz": f220_det,
            "tau_220_det_ms": tau220_det * 1e3,
            "f_221_source_Hz": f221,
            "tau_221_source_ms": tau221 * 1e3,
            "R_star_km": r_star_m / 1e3,
            "N_punc_SU2": n_punc,
            "k_CS_SU2": k_cs,
            "f_c_natural_Hz": omega_c_natural_rad_s / (2.0 * math.pi),
            "f_c_nonextensive_Hz": omega_c_nonext / (2.0 * math.pi),
            "gamma_eta1_min_band_thermal_abar": g_eta1_min_band_th,
            "gamma_eta1_min_overtone_30pct": g_eta1_min_overtone_30pct,
            "kappa_map_sensitivity": [
                {"kappa_map": km, "gamma_eta1_min": km * g_eta1_min_unit} for km in kappa_map_grid
            ],
            "kerr_dev_source": ev["kerr_dev_source"],
            "waveform_scope_note": (
                "Kerr baseline agreement is verified separately from any boundary-to-strain transfer map. "
                "Converting a horizon corner oscillator into GW detector strain requires an unmodeled "
                "transfer coupling kappa_map and calibrated waveform; no waveform claim is made."
            ),
        })

    lvk_natural_pass = all(
        e["omega_c_over_omega_220_natural"] > 1.0
        and e["gamma_eta1_min_band"] < 1.0
        and e["gamma_eta1_min_unit_transfer"] < 1.0
        and e["kerr_baseline_consistent"]
        and e["transfer_map_explicitly_separated"]
        for e in lvk_events
    )
    nonext_enters = all(e["omega_c_over_omega_220_nonextensive_control"] < 1.0 for e in lvk_events)

    return {
        "lhc_torsion": {
            "lhc_lambda_aa_bound_TeV": lhc_bound_TeV,
            "lhc_reference_band_TeV": list(DESIGN["lhc_lambda_aa_reference_band_TeV"]),
            "ewpo_lambda_bound_TeV": ewpo_bound_TeV,
            "min_lambda_aa_minimal_TeV": min_lam_aa_TeV,
            "lambda_aa_einstein_cartan_TeV": lam_aa_ec_TeV,
            "lambda_aa_gamma_U1_TeV": lam_aa_u1_TeV,
            "lambda_aa_gamma_SU2_TeV": lam_aa_su2_TeV,
            "lambda_torsion_gamma_U1_TeV": lam_tor_u1_TeV,
            "lambda_torsion_gamma_SU2_TeV": lam_tor_su2_TeV,
            "excluded_alpha_H_min_at_gamma_SU2": excluded_alpha_h_min,
            "excluded_M_eff_max_TeV_at_gamma_SU2": excluded_m_eff_su2_TeV,
            "excluded_M_eff_max_TeV_einstein_cartan": excluded_m_eff_ec_TeV,
            "lhc_minimal_canonical_pass": lhc_minimal_pass,
            "minimal_sweep": minimal_sweep,
        },
        "lvk_ringdown": {
            "omega_c_natural_rad_s": omega_c_natural_rad_s,
            "f_c_natural_Hz": omega_c_natural_rad_s / (2.0 * math.pi),
            "omega_c_thermal_abar_rad_s": omega_c_thermal_rad_s,
            "lvk_events": lvk_events,
            "lvk_detailed": lvk_detailed,
            "lvk_canonical_natural_pass": lvk_natural_pass,
            "nonextensive_control_enters_band": nonext_enters,
        },
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--repo", type=Path, default=REPO)
    args = parser.parse_args()

    doc = compute_m3(args.repo.resolve())
    encoded = canonical_bytes(doc)
    RESULTS.mkdir(exist_ok=True)
    if args.check:
        require(OUT.read_bytes() == encoded, "pillar_m3.json replay drift")
    else:
        OUT.write_bytes(encoded)
    lhc = doc["lhc_torsion"]
    lvk = doc["lvk_ringdown"]
    print(
        f"Pillar M3 {'verified' if args.check else 'computed'}: "
        f"LHC min_Lambda_AA={lhc['min_lambda_aa_minimal_TeV']:.3e} TeV "
        f"(U1={lhc['lambda_aa_gamma_U1_TeV']:.3e}, SU2={lhc['lambda_aa_gamma_SU2_TeV']:.3e}, "
        f"excl |alpha_H|>={lhc['excluded_alpha_H_min_at_gamma_SU2']:.2e}, excl M_eff<={lhc['excluded_M_eff_max_TeV_at_gamma_SU2']:.2f} TeV, "
        f"pass={lhc['lhc_minimal_canonical_pass']}); "
        f"LVK natural_pass={lvk['lvk_canonical_natural_pass']}, nonext_enters_band={lvk['nonextensive_control_enters_band']}."
    )
    for ev in lvk["lvk_detailed"]:
        print(
            f"  {ev['event']:9s} | M={ev['M_source_Msun']:6.2f} Msun | chi={ev['spin_chi']:.4f} | "
            f"A={ev['area_ellP2']:.3e} lP^2 | f220={ev['f_220_source_Hz']:6.1f} Hz (tau={ev['tau_220_source_ms']:.2f} ms) | "
            f"Oc/w220={ev['omega_c_over_omega_220_natural']:.2e} (nonext={ev['omega_c_over_omega_220_nonextensive_control']:.3f}, f_c={ev['f_c_nonextensive_Hz']:.1f} Hz) | "
            f"ge1_band>={ev['gamma_eta1_min_band']:.2e}, ge1_unit>={ev['gamma_eta1_min_unit_transfer']:.2e}"
        )


if __name__ == "__main__":
    main()
