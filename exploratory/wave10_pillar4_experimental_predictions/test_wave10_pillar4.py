"""Verification test suite for Wave 10 Pillar 4: 5-Channel Falsifiability Dossier.

Checks SI <-> natural unit conversions, Channel 1-5 quantitative bounds,
strict Tier A/B/C scorecard ranking, Lean 4.36.0 formal verification
(0 sorry, 0 warnings, clean axioms), Arial-only PDF fonts via pdffonts,
and banned-token / relative-link guardrails.
"""

from __future__ import annotations

import json
import math
import os
import subprocess

import pytest

from common_pillar4 import (
    BRIDGE_B_K2_MAX,
    BRIDGE_B_MNEW_MAX_GEV,
    BRIDGE_B_MNEW_MIN_GEV,
    C_M_S,
    FIG_DIR,
    GAMMA_ENP_INF,
    G_SI,
    HBAR_J_S,
    LEAN_BIN,
    L_PL_RED_M,
    L_PL_STD_M,
    M_PL_RED_GEV,
    M_PL_STD_GEV,
    PILLAR4_DIR,
    TIER_DEFINITIONS,
    TestabilityTier as TierEnum,
    assert_no_banned_tokens,
    check_no_nans,
    load_json,
    verify_pdf_arial_only,
)
from channel1_interferometry_gquest import (
    compute_alpha_eff_diamond,
    gamma_clock_analytic_moments,
    gamma_clock_lattice_verify,
    si_diamond_metrics,
)
from channel2_dark_energy_nonphantom import (
    bulk_entropy_loophole_budget,
    cpl_w,
    linear_constraint_tension_sigma,
    non_phantom_check_cpl,
)
from channel345_gw_cmb_sm_bounds import (
    bh_echo_metrics,
    h_inf_from_r,
    run_channel5_photon_graviton_and_patisalam,
)


def test_si_and_planck_unit_conventions() -> None:
    """Verify exact SI <-> Planck identities and Bridge B k2 = (M_new / M_Pl_red)^2."""
    expected_lpl_std = math.sqrt(HBAR_J_S * G_SI / (C_M_S ** 3))
    assert L_PL_STD_M == pytest.approx(expected_lpl_std, rel=1e-12)
    assert L_PL_RED_M / L_PL_STD_M == pytest.approx(math.sqrt(8.0 * math.pi), rel=1e-12)
    assert M_PL_STD_GEV / M_PL_RED_GEV == pytest.approx(math.sqrt(8.0 * math.pi), rel=1e-12)

    k2_min = (BRIDGE_B_MNEW_MIN_GEV / M_PL_RED_GEV) ** 2
    k2_max = (BRIDGE_B_MNEW_MAX_GEV / M_PL_RED_GEV) ** 2
    assert 0.0 < k2_min < k2_max < BRIDGE_B_K2_MAX


def test_channel1_gamma_clock_and_interferometer_identities() -> None:
    """Check lattice-verified Gamma clock moments, bandwidth identity, and GQuEST dilution."""
    for k_cl in (0.0, 4.0, 28.0, 36.0):
        ana = gamma_clock_analytic_moments(k_cl)
        assert ana["mean_K_cl"] == pytest.approx(k_cl + 1.0, rel=1e-12)
        assert ana["var_K_cl"] == pytest.approx(k_cl + 1.0, rel=1e-12)
        chk = gamma_clock_lattice_verify(k_cl)
        assert chk["abs_err_var"] < 1e-6
        assert chk["abs_err_entropy"] < 1e-6

    # Finite cavity A*=400 shows strong Moonshot 3 enhancement; L=5 m dilutes to 1 + O(1e-70)
    cav = compute_alpha_eff_diamond(400.0, 36.0)
    assert cav["alpha_eff_finite_S_uni"] > 2.2
    assert cav["alpha_eff_additive_clock_over_SBH"] == pytest.approx(1.0 + 37.0 / 100.0, rel=1e-12)

    for length_m in (5.0, 40.0, 4000.0):
        si = si_diamond_metrics(length_m, alpha_eff=1.0)
        assert si["dimensional_bandwidth_identity_err"] < 1e-45
        assert si["sqrt_S_h_pk_per_sqrtHz"] == pytest.approx(5.850725e-23, rel=1e-5)
        mac = compute_alpha_eff_diamond(si["area_over_lp_std_sq"], 36.0)
        assert abs(mac["alpha_eff_additive_clock_over_SBH"] - 1.0) < 1e-60

    c1 = load_json(PILLAR4_DIR / "channel1_results.json")
    assert c1["tier"] == TierEnum.TIER_B.value
    dets = {d["name"]: d for d in c1["detectors"]}
    assert 0.5 < dets["Caltech/Fermilab GQuEST"]["alpha_limit_with_ir_cutoff"] < 0.7
    assert dets["Fermilab Holometer"]["alpha_limit_with_ir_cutoff"] < 1.0


def test_channel2_cpl_non_phantom_desi_tension_and_flrw() -> None:
    """Check CPL affine theorem, LambdaCDM vertex, DESI tension, and FLRW apparent horizon."""
    # Affine CPL check: non-phantom on z in [0, 3] iff w0 >= -1 and w0 + 0.75 * wa >= -1
    lcdm = non_phantom_check_cpl(-1.0, 0.0, z_max=3.0)
    assert lcdm["satisfies_non_phantom_z0_to_3"] is True
    assert lcdm["satisfies_non_phantom_all_a0_to_1"] is True
    assert lcdm["margin_z0_to_3"] == pytest.approx(0.0, abs=1e-12)

    # Point inside z in [0, 3] allowed wedge but violating a -> 0: w0=-0.7, wa=-0.35
    # w(z=3) = -0.7 - 0.35*0.75 = -0.9625 >= -1, while w(a=0) = -1.05 < -1
    wedge = non_phantom_check_cpl(-0.70, -0.35, z_max=3.0)
    assert wedge["satisfies_non_phantom_z0_to_3"] is True
    assert wedge["satisfies_non_phantom_all_a0_to_1"] is False

    c2 = load_json(PILLAR4_DIR / "channel2_results.json")
    assert c2["tier"] == TierEnum.TIER_A.value
    desi = {r["label"]: r for r in c2["desi_constraints"]}
    dr2_desy5 = desi["DESI DR2 + CMB + DESY5"]
    assert dr2_desy5["satisfies_non_phantom_z0_to_3"] is False
    assert dr2_desy5["tensions_sigma_below_nonphantom"]["z3_rho_0"] > 2.0
    assert dr2_desy5["tensions_sigma_below_nonphantom"]["z3_rho_m0p88"] > 3.2
    assert dr2_desy5["bulk_loophole_budget"]["required_Delta_S_bulk_min_nats"] > 3.0e122
    assert dr2_desy5["bulk_loophole_budget"]["full_FLRW_apparent_horizon_GSL_holds"] is True
    assert dr2_desy5["bulk_loophole_budget"]["full_FLRW_w_tot_min_z0_to_3"] > -1.0

    # Cross-check independent budget helper directly
    b = bulk_entropy_loophole_budget(-0.752, -0.86, z_max=3.0)
    assert b["excess_factor_over_SMBH_bulk_entropy"] > 1e18
    assert linear_constraint_tension_sigma(-1.0, 0.0, 0.05, 0.2, 0.75, -0.88) == pytest.approx(0.0, abs=1e-12)
    assert cpl_w(-0.752, -0.86, 3.0) == pytest.approx(-0.752 - 0.86 * 0.75, rel=1e-12)


def test_channels345_bounds_normalizations_and_tiers() -> None:
    """Verify Ch3 BK18 suppression & a3=0 null, Ch4 kappa_H audit & Love Tier C, Ch5 bounds."""
    c345 = load_json(PILLAR4_DIR / "channel345_results.json")

    ch3 = c345["channel3"]
    assert ch3["tier_uv_eft"] == TierEnum.TIER_C.value
    assert ch3["wall1_null_parity_prediction"]["a3_tree_R3"] == 0.0
    bk18 = ch3["experiments"][0]
    assert bk18["H_inf_GeV"] == pytest.approx(h_inf_from_r(0.036), rel=1e-10)
    assert bk18["H_inf_GeV"] < 5.0e13
    assert bk18["R4_dim8_suppression_at_Mnew_min_(H_over_Mnew)^6"] < 1.0e-25

    ch4 = c345["channel4"]
    assert ch4["tier_echoes_and_area_gap"] == TierEnum.TIER_B.value
    assert ch4["tier_tidal_love"] == TierEnum.TIER_C.value
    rat = ch4["dimensionless_area_vs_qnm_ratios"]
    assert rat["omega_min_singlet_2xhalf_over_kappa_H"] == pytest.approx(
        GAMMA_ENP_INF * math.sqrt(3.0), rel=1e-12
    )
    assert rat["leaver_omega_220_over_kappa_H_exact"] == pytest.approx(2.0 * rat["leaver_Rs_omega_220_eq_omega220_over_2kappaH"], rel=1e-12)
    assert rat["ratio_singlet_over_exact_omega220_kappaH"] == pytest.approx(0.31759011, rel=1e-6)
    assert rat["ratio_singlet_over_Rs_omega220_2M_convention"] == pytest.approx(0.63518022, rel=1e-6)

    echo10 = bh_echo_metrics(10.0, L_PL_STD_M)
    assert 20.0 < echo10["f_echo_Hz"] < 40.0
    assert echo10["tidal_love_k2_R4_max"] < 1e-225

    ch5 = c345["channel5"]
    assert ch5["tier_photon_graviton"] == TierEnum.TIER_C.value
    assert ch5["tier_pati_salam"] == TierEnum.TIER_B.value
    assert ch5["magnetar_birefringence_ixpe"]["ratio_delta_n_RF2_over_QED"] < 1e-70
    assert ch5["upc_light_by_light"][0]["rel_shift_dim8_EFT_over_QED"] < 1e-60
    ps = run_channel5_photon_graviton_and_patisalam()["pati_salam_rg_and_proton_decay"]
    assert ps["alpha_inv_at_M_PS"]["matching_residual"] < 1e-12
    assert 1e13 < ps["M_PS_1loop_LR_GeV"] < 1e14


def test_scorecard_strict_ranking_and_no_nans() -> None:
    """Confirm falsifiability_scorecard.json ranks strictly Tier A -> B -> C with 0 NaNs."""
    sc = load_json(PILLAR4_DIR / "falsifiability_scorecard.json")
    check_no_nans(sc, "falsifiability_scorecard")
    assert set(sc["tier_definitions"].keys()) == set(TIER_DEFINITIONS.keys())
    assert sc["tier_counts"] == {"Tier A": 1, "Tier B": 3, "Tier C": 3}

    rank_order = {"Tier A": 0, "Tier B": 1, "Tier C": 2}
    tiers = [rank_order[item["tier"]] for item in sc["ranked_observables"]]
    assert tiers == sorted(tiers)
    assert len(sc["ranked_observables"]) == 7


def test_lean4_theorems_compile_clean_offline() -> None:
    """Invoke offline Lean 4.36.0 and demand exit 0, zero warnings, zero sorryAx."""
    lean_file = PILLAR4_DIR / "wave10_pillar4_falsifiability_theorems.lean"
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    proc = subprocess.run(
        [str(LEAN_BIN), str(lean_file)],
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
        "Wave10Pillar4.vz_modular_variance_strain_scaling",
        "Wave10Pillar4.non_phantom_dark_energy_from_gsl",
        "Wave10Pillar4.phantom_requires_positive_bulk_entropy",
        "Wave10Pillar4.cpl_non_phantom_endpoint_conditions",
        "Wave10Pillar4.cpl_z0_to_3_non_phantom_conditions",
        "Wave10Pillar4.sqrt3_and_sqrt2_rational_brackets",
        "Wave10Pillar4.area_gap_qnm_frequency_ratio_bound",
        "Wave10Pillar4.planck_suppression_honesty_bound",
        "Wave10Pillar4.channel3_bk18_r4_tier_c_witness",
    ):
        assert thm in proc.stdout, f"Missing #print axioms output for {thm}"


def test_figures_arial_only_and_repo_guardrails() -> None:
    """Verify 3 PNG/PDF/SVG figures, strictly ArialMT/Arial-BoldMT PDF fonts, and zero banned tokens."""
    stems = (
        "fig1_channel1_interferometry_alpha_psd",
        "fig2_channel2_cpl_desi_and_bulk_budget",
        "fig3_channels345_tier_landscape_and_echoes",
    )
    for stem in stems:
        for ext in ("png", "pdf", "svg"):
            p = FIG_DIR / f"{stem}.{ext}"
            assert p.exists() and p.stat().st_size > 1000, f"Missing/tiny figure {p}"
        fonts = verify_pdf_arial_only(FIG_DIR / f"{stem}.pdf")
        assert len(fonts) >= 1

    # Check all JSON files have no NaNs and check all text artifacts have zero banned tokens
    for path in sorted(PILLAR4_DIR.rglob("*")):
        if not path.is_file():
            continue
        if path.suffix in (".py", ".json", ".lean", ".svg", ".md", ".tsv"):
            text = path.read_text(encoding="utf-8", errors="ignore")
            assert_no_banned_tokens(text, context=str(path.relative_to(PILLAR4_DIR)))
            if path.suffix == ".json":
                check_no_nans(json.loads(text), path.name)
        if path.name == "report.md":
            md_text = path.read_text(encoding="utf-8")
            assert "file://" not in md_text, "report.md must use strictly relative links"
            assert "worktrees/" not in md_text, "report.md must not contain worktrees/ paths"
