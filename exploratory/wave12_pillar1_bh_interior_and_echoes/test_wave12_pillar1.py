"""Verification test suite for Wave 12 Pillar 1: BH Interior Bounce, RW/Z Echoes & Page Remnants.

Exercises live out-of-sample numerical checks, positive and negative controls,
strict RFC-8259 JSON hygiene, offline Lean 4.36.0 proof compilation, Arial-only PDF
typography via pdffonts, and repository/banned-token guardrails.
"""

from __future__ import annotations

import csv
import json
import math
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

THIS_DIR = Path(__file__).resolve().parent
if str(THIS_DIR) not in sys.path:
    sys.path.insert(0, str(THIS_DIR))

import common_pillar1 as cp  # noqa: E402
from module1a_interior_bounce_wdw import (  # noqa: E402
    run_wdw_lattice_propagator,
    solve_aos_ks,
    solve_mubar_or_mu0_ks,
)
from module1b_rw_zerilli_echo_microphysics import (  # noqa: E402
    comb_visibility_analytic,
    compute_bh_scattering_coefficients,
    delta_omega_uq_over_kappa_h,
    reflectivity_boltzmann,
    reflectivity_uq_cfk_comb,
)
from module1c_bounce_page_remnant_audit import (  # noqa: E402
    apply_two_qubit_gate,
    random_su4,
)
from module1d_kerr_superradiant_echo_phase import (  # noqa: E402
    BERTI_BENCHMARK_220,
    compute_kerr_sn_scattering,
    kerr_horizon_thermo,
    solve_leaver_kerr_qnm_220,
)


def test_uq_area_spectrum_and_live_bounce_out_of_sample() -> None:
    """Verify U_q(sl_2)_k area gaps and run live out-of-sample M=500, k=8 bounce ODEs."""
    # Area spectrum monotonicity in k
    d_k4 = cp.delta_q_sinc(4)
    d_k16 = cp.delta_q_sinc(16)
    d_inf = cp.delta_q_sinc(None)
    assert 0.0 < d_k4 < d_k16 < d_inf
    assert d_inf == pytest.approx(4.0 * math.pi * cp.GAMMA_ENP_INF * math.sqrt(3.0), rel=1e-12)
    assert cp.singlet_pair_area_uq(None) == pytest.approx(2.0 * d_inf, rel=1e-12)

    # Live out-of-sample bounce at M = 500 M_Pl, k = 8
    d_k8 = cp.delta_q_sinc(8)
    mb_500 = solve_mubar_or_mu0_ks(500.0, d_k8, scheme="mubar")
    aos_500 = solve_aos_ks(500.0, d_k8)
    assert mb_500["bounced"] is True and mb_500["H_rel_err_max"] < 1.0e-9
    assert mb_500["nec_violated_at_bounce"] is True
    assert aos_500["bounced"] is True and aos_500["H_rel_err_max"] < 1.0e-10
    assert 0.94 < aos_500["M_WH_over_M_BH"] < 1.00

    # Saved Module 1A assertions & negative controls
    m1a = cp.load_json(cp.PILLAR1_DIR / "module1a_results.json")
    sc = m1a["scaling_exponents_summary"]
    assert abs(sc["mubar_K_max_M_exponent"]) < 0.05
    assert sc["aos_r_min_M_exponent"] == pytest.approx(1.0 / 3.0, abs=0.01)
    assert abs(sc["aos_K_max_M_exponent"]) < 0.01
    assert sc["mu0_r_min_M_exponent"] == pytest.approx(0.5, abs=0.01)
    assert sc["mu0_K_max_M_exponent"] < -0.9
    for grp in ("mubar_mass_sweep_k_inf", "aos_mass_sweep_k_inf", "mu0_fixed_param_control_sweep"):
        assert all(r["bounced"] is True for r in m1a[grp])
        assert all(r["nec_violated_at_bounce"] is True for r in m1a[grp])

    neg = m1a["negative_controls"]
    assert neg["classical_Delta_q_to_zero"]["K_rel_err_vs_classical"] < 1.0e-10
    assert neg["hyperbolic_sinh_sign_tamper"]["bounced"] is False
    assert neg["hyperbolic_sinh_sign_tamper"]["failed_to_bounce_singular"] is True

    # 1D WdW unitary lattice propagator
    wdw = m1a["wdw_1d_unitary_lattice"]["k_inf"]
    assert wdw["max_norm_drift"] < 1.0e-12
    assert wdw["bounced_cleanly"] is True
    assert wdw["r_turning_point_expectation"] > wdw["r_min_wall"]
    # Live WdW check with different r_min
    wdw_live = run_wdw_lattice_propagator(r_min=1.25, mass_m=10.0, n_sites=200, n_steps=60)
    assert wdw_live["max_norm_drift"] < 1.0e-12
    assert wdw_live["bounced_cleanly"] is True


def test_module1b_isospectrality_comb_monotonicity_and_snr() -> None:
    """Verify live RW/Zerilli scattering isospectrality, comb monotonicity, Boltzmann & |R|>1."""
    # Live out-of-sample scattering at intermediate M*omega values
    w_test = np.array([0.25, 0.37367168, 0.45, 0.60], dtype=float)
    s_rw = compute_bh_scattering_coefficients(w_test, potential="rw")
    s_z = compute_bh_scattering_coefficients(w_test, potential="z")
    assert s_rw["max_wronskian_err"] < 1.0e-4
    assert s_z["max_wronskian_err"] < 1.0e-4
    assert float(np.max(np.abs(s_rw["T_sq"] - s_z["T_sq"]))) < 1.0e-4

    # Boltzmann and comb bounds
    rb = reflectivity_boltzmann(np.array([cp.LEAVER_M_OMEGA_220_REAL]))
    assert abs(rb[0]) == pytest.approx(math.exp(-4.0 * math.pi * cp.LEAVER_M_OMEGA_220_REAL), rel=1e-12)
    assert delta_omega_uq_over_kappa_h(None) == pytest.approx(cp.GAMMA_ENP_INF * math.sqrt(3.0), rel=1e-12)

    rc = reflectivity_uq_cfk_comb(w_test, r0=0.85, eta_broad=0.35, level_k=8)
    assert np.all(np.abs(rc) <= 0.85 + 1e-12)

    m1b = cp.load_json(cp.PILLAR1_DIR / "module1b_results.json")
    pc = m1b["positive_controls"]
    assert pc["freq_domain_shooting_RW"]["rel_err_vs_leaver"] < 1.0e-4
    assert pc["freq_domain_shooting_Zerilli"]["rel_err_vs_leaver"] < 1.0e-4
    assert pc["freq_domain_isospectrality_rel_diff"] < 1.0e-5
    assert pc["real_omega_RW_Z_Tsq_max_diff"] < 1.0e-7
    assert pc["time_domain_RW_QNM"]["rel_err_vs_leaver"] < 0.005
    assert pc["time_domain_Zerilli_QNM"]["rel_err_vs_leaver"] < 0.005
    assert pc["time_domain_isospectrality_rel_diff"] < 1.0e-3

    # Comb monotonicity across eta_broad in [0.02, 5.0]
    sweep = m1b["reflectivity_law_comparison"]["Uq_comb_eta_sweep_R085"]
    etas = [r["eta_broad"] for r in sweep]
    vis = [r["V_comb_analytic"] for r in sweep]
    e_cfk = [r["cfk_E_echo_over_E_QNM"] for r in sweep]
    assert etas == sorted(etas)
    assert all(vis[i] > vis[i + 1] for i in range(len(vis) - 1))
    assert all(e_cfk[i] > e_cfk[i + 1] for i in range(len(e_cfk) - 1))
    for r in sweep:
        assert r["V_comb_analytic"] == pytest.approx(comb_visibility_analytic(r["eta_broad"]), rel=1e-12)

    # Superradiant negative control |R| > 1
    nc = m1b["negative_control_superradiant_R_gt_1"]
    assert nc["blowup_detected"] is True
    assert nc["energy_amplification_factor"] > 100.0

    # Detector hierarchy check
    benches = {(b["detector"], int(b["mass_Msun"]), int(b["d_L_Mpc"])): b for b in m1b["detector_snr_phase_diagram"]}
    assert benches[("ET", 100, 400)]["critical_washout_eta_c"]["R0_0.85"] > benches[("ET", 30, 400)]["critical_washout_eta_c"]["R0_0.85"]
    assert benches[("ET", 30, 400)]["critical_washout_eta_c"]["R0_0.85"] > benches[("LIGO_O5", 30, 100)]["critical_washout_eta_c"]["R0_0.85"]


def test_module1c_14qubit_page_and_bekenstein_audit() -> None:
    """Verify 14-qubit Page purification, remnant bounds, Bekenstein violations, and live 6-qubit circuit."""
    # Live 6-qubit pure unitary circuit sanity check
    rng = np.random.default_rng(1234)
    psi = np.zeros((2,) * 6, dtype=np.complex128)
    psi[(0,) * 6] = 1.0
    for q in range(5):
        psi = apply_two_qubit_gate(psi, random_su4(rng), q, q + 1)
    assert abs(float(np.sum(np.abs(psi) ** 2)) - 1.0) < 1.0e-13

    m1c = cp.load_json(cp.PILLAR1_DIR / "module1c_results.json")
    assert m1c["n_qubits"] == 14
    assert m1c["d_tot"] == 16384

    runs = m1c["circuit_runs"]
    assert runs["n_core_0"]["purified_to_1e_13"] is True
    assert runs["n_core_0"]["final_S_rad_nats"] < 1.0e-13
    for nc in (0, 2, 4, 6):
        r = runs[f"n_core_{nc}"]
        assert r["max_unitary_norm_err"] < 1.0e-12
        assert r["satisfies_S_rad_le_n_core_ln2"] is True
        assert r["max_abs_diff_vs_page_formula"] < 0.02

    assert m1c["negative_control_unscrambled"]["peak_S_rad_nats"] < 1.0e-12

    # Bekenstein obstruction checks
    bek_inf = [b for b in m1c["bekenstein_bound_audit_by_k"] if b["k_label"] == "inf"][0]
    tests_by_n = {t["n_core"]: t for t in bek_inf["core_tests"]}
    assert tests_by_n[0]["violates_bekenstein_Delta_q"] is False
    assert tests_by_n[4]["violates_bekenstein_Delta_q"] is True
    assert tests_by_n[6]["violates_bekenstein_Delta_q"] is True
    assert tests_by_n[6]["violates_bekenstein_singlet_2a_half"] is True
    assert bek_inf["f_rel_min_circuit_Delta_q"] > 0.84


def test_module1d_kerr_superradiance_and_td_multiecho() -> None:
    """Verify live Kerr Leaver QNMs, Sasaki-Nakamura chi=0 match & superradiance, SNR thresholds, and TD-vs-FD echoes."""
    # 1. Live out-of-sample Kerr QNM check at chi = 0.72 (between 0.68 and 0.85) + chi=0.68 Berti check
    q68 = solve_leaver_kerr_qnm_220(0.68, complex(0.50, -0.08))
    assert q68["converged"] is True
    ref68 = BERTI_BENCHMARK_220[0.68]
    assert abs(complex(q68["M_omega_real"], q68["M_omega_imag"]) - ref68) < 1.0e-6

    q72 = solve_leaver_kerr_qnm_220(0.72, complex(q68["M_omega_real"], q68["M_omega_imag"]))
    assert q72["converged"] is True
    assert q68["M_omega_real"] < q72["M_omega_real"] < 0.62

    # 2. Live SN scattering vs RW at chi=0 & step-size convergence + superradiance across spins
    w_probe = np.array([0.25, 0.40, 0.60])
    rw_p = compute_bh_scattering_coefficients(w_probe, "rw", rs_min=-50.0, rs_max=150.0, h_target=0.05)
    sn_p = compute_kerr_sn_scattering(0.0, w_probe, h_target=0.004)
    assert float(np.max(np.abs(sn_p["R_sq"] - rw_p["R_sq"]))) < 1.0e-8

    # Live step-size convergence near |eta(r)| dip (chi=0.99, w=0.75803 & superradiant peak 0.8348)
    sn99_c = compute_kerr_sn_scattering(0.99, np.array([0.75803, 0.8348]), h_target=0.004)
    sn99_f = compute_kerr_sn_scattering(0.99, np.array([0.75803, 0.8348]), h_target=0.002)
    assert float(np.max(np.abs(sn99_c["R_sq"] - sn99_f["R_sq"]))) < 1.0e-6
    assert 1.37 < sn99_c["R_sq"][0] < 1.38
    assert 1.54 < sn99_c["R_sq"][1] < 1.56

    th98 = kerr_horizon_thermo(0.98)
    sn98 = compute_kerr_sn_scattering(0.98, np.array([0.78, th98["two_Omega_H_M"] + 0.04]), h_target=0.004)
    assert sn98["R_sq"][0] > 1.25  # superradiant gain in (0, 2*Omega_H)
    assert sn98["R_sq"][1] < 0.50  # sub-unit reflection above superradiant threshold

    # 3. Saved module1d_results.json full audit
    m1d = cp.load_json(cp.PILLAR1_DIR / "module1d_results.json")
    ctrl = m1d["positive_controls"]
    assert ctrl["sn_chi0_vs_module1b_rw_max_Rsq_diff"] < 1.0e-8
    assert ctrl["berti_max_rel_err_at_0_0p68_0p98"] < 1.0e-6
    assert ctrl["all_leaver_converged"] is True
    assert ctrl["all_chi_boltzmann_ergoregion_stable"] is True

    sw = m1d["kerr_spin_sweep"]
    # Schwarzschild baseline match & monotonic Boltzmann amplitude enhancement with spin
    assert abs(sw[0]["R_B_at_QNM_amp"] - 0.009135) < 5.0e-5
    amps = [r["R_B_at_QNM_amp"] for r in sw]
    assert all(amps[i] < amps[i + 1] for i in range(len(amps) - 1))
    # All non-zero spins exhibit superradiant gain > 1, while Boltzmann stays < 1 everywhere
    assert all(r["max_R_BH_sq_superradiant"] > 1.0 for r in sw[1:])
    assert sw[-1]["max_loop_gain_unit_mirror"] > 1.24
    assert sw[-1]["max_loop_gain_Boltzmann"] < 1.0

    # Harmonic crossings solved cleanly
    hc = m1d["harmonic_crossings"]["two_OmegaH_vs_Uq"]["k_inf"]
    assert len(hc) == 5 and all(0.0 < row["chi_star"] < 1.0 and row["chi_star_analytic_err"] < 1.0e-12 for row in hc)

    # Critical spin ordering across detectors
    crit = m1d["critical_spins_and_thresholds"]
    assert 0.70 < crit["LIGO_O5_100Msun_400Mpc"]["chi_c_Boltzmann_SNR5"] < 0.80
    assert 0.12 < crit["ET_100Msun_400Mpc"]["chi_c_Boltzmann_SNR5"] < 0.22
    assert crit["LISA_1e6Msun_z1"]["chi_c_Boltzmann_SNR5"] == 0.0
    assert crit["LISA_1e6Msun_z1"]["max_eta_c_at_0p99"] > m1d["physical_invariants"]["eta_Lyap_spin_invariant"]

    # TD multi-echo PDE vs FD Parseval checks (< 3%) + washout ordering
    td_cases = m1d["td_multiecho_verification"]["cases"]
    assert td_cases["GR_R0"]["E_tot_over_E_QNM_TD"] == 0.0
    for key in ("Mirror_R0_0p90", "Uq_comb_coherent_eta0p05", "Uq_comb_Hawking_eta0p335", "Uq_comb_Lyapunov_eta2p11"):
        assert td_cases[key]["td_vs_fd_rel_diff_pct"] < 3.0
    assert td_cases["Mirror_R0_0p90"]["E1_over_E_QNM_TD"] > td_cases["Mirror_R0_0p90"]["E2_over_E_QNM_TD"] > td_cases["Mirror_R0_0p90"]["E3_over_E_QNM_TD"] > 0.0
    assert td_cases["Uq_comb_Lyapunov_eta2p11"]["E_tot_over_E_QNM_TD"] < td_cases["Mirror_R0_0p90"]["E_tot_over_E_QNM_TD"] / 200.0


def test_lean4_theorems_compile_clean_offline() -> None:
    """Invoke offline Lean 4.36.0 and verify exit 0, zero warnings, zero sorryAx, and clean axioms."""
    lean_file = cp.PILLAR1_DIR / "wave12_pillar1_bh_interior_theorems.lean"
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    proc = subprocess.run(
        [str(cp.LEAN_BIN), str(lean_file)],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )
    combined = proc.stdout + "\n" + proc.stderr
    assert proc.returncode == 0, f"Lean 4 failed:\n{combined}"
    assert "warning:" not in combined.lower(), f"Lean 4 emitted warning:\n{combined}"
    assert "sorryAx" not in combined, f"Lean 4 proof depends on sorryAx:\n{combined}"
    for thm in (
        "Wave12Pillar1.polymer_bounce_positive_radius_bounds_kretschmann",
        "Wave12Pillar1.boltzmann_reflectivity_unitarity_no_ergo_blowup",
        "Wave12Pillar1.broadening_washout_visibility_ceiling",
        "Wave12Pillar1.broadening_cosh_visibility_monotone",
        "Wave12Pillar1.remnant_bekenstein_entropy_obstruction",
        "Wave12Pillar1.echo_delay_logarithmic_wall_scaling",
        "Wave12Pillar1.kerr_superradiant_boltzmann_gap_reduction",
    ):
        assert thm in proc.stdout, f"Missing #print axioms output for {thm}"


def test_figures_json_tsv_and_repo_guardrails() -> None:
    """Verify 4 PNG/PDF/SVG figure triplets, Arial-only PDF fonts, strict JSON, TSV, and banned tokens."""
    stems = (
        "fig1_interior_bounce_kretschmann_and_wdw",
        "fig2_rwz_echo_comb_and_snr_phase_diagram",
        "fig3_page_curve_remnant_and_bekenstein_audit",
        "fig4_kerr_superradiant_echo_and_td_waveforms",
    )
    for stem in stems:
        for ext in ("png", "pdf", "svg"):
            p = cp.FIG_DIR / f"{stem}.{ext}"
            assert p.exists() and p.stat().st_size > 1000, f"Missing/tiny figure {p}"
        fonts = cp.verify_pdf_arial_only(cp.FIG_DIR / f"{stem}.pdf")
        assert len(fonts) >= 1

    # Check TSV format
    tsv_path = cp.PILLAR1_DIR / "decisions.tsv"
    assert tsv_path.exists()
    with tsv_path.open("r", encoding="utf-8") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    assert rows[0] == ["ts", "phase", "decision", "why", "evidence", "result"]
    assert len(rows) >= 4
    for r in rows[1:]:
        assert len(r) == 6

    # Check all artifacts for banned tokens, NaNs, and strict relative links in report.md
    for path in sorted(cp.PILLAR1_DIR.rglob("*")):
        if not path.is_file():
            continue
        if path.suffix in (".py", ".json", ".lean", ".svg", ".md", ".tsv"):
            text = path.read_text(encoding="utf-8", errors="ignore")
            cp.assert_no_banned_tokens(text, context=str(path.relative_to(cp.PILLAR1_DIR)))
            if path.suffix == ".json":
                cp.check_no_nans(json.loads(text), path.name)
        if path.name == "report.md":
            md_text = path.read_text(encoding="utf-8")
            assert "file://" not in md_text, "report.md must use strictly relative links"
            assert "worktrees/" not in md_text, "report.md must not contain worktrees/ paths"
