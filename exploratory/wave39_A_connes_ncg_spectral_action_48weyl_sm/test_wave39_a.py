"""End-to-end verification tests for Wave 39 Track W39-A."""
from __future__ import annotations

import json
from pathlib import Path
import subprocess

from strict_json import BANNED_ACRONYM, HOME_LEAK_TOKEN
from verdict import OBSTRUCTION, evaluate_verdict, load_design_gate

TRACK_DIR = Path(__file__).resolve().parent
REPO_ROOT = TRACK_DIR.parents[1]
RESULTS_DIR = TRACK_DIR / "results"
FIG_DIR = TRACK_DIR / "figures"


def _load_json(path: Path) -> dict:
    raw = path.read_text(encoding="utf-8")
    data = json.loads(raw)
    json.dumps(data, allow_nan=False)
    assert HOME_LEAK_TOKEN not in raw
    assert BANNED_ACRONYM not in raw.lower()
    return data


def test_pillar1_spectral_triple_and_heat_kernel() -> None:
    p1 = _load_json(RESULTS_DIR / "p1_results.json")
    assert all(p1["verdict_inputs"].values())
    ax = p1["finite_spectral_triple"]["axiom_errors"]
    assert ax["order_zero_max_error_576_pairs"] < 1e-13
    assert ax["order_one_max_error_576_pairs"] < 1e-13
    assert ax["negative_control_left_majorana_order1_violation"] > 0.5
    unim = p1["finite_spectral_triple"]["unimodularity_and_hypercharges"]
    assert unim["anomaly_tr_Y_1gen_exact"] == "0"
    assert unim["anomaly_tr_Y3_1gen_exact"] == "0"
    assert unim["anomaly_tr_SU2sq_Y_1gen_exact"] == "0"
    assert unim["anomaly_tr_SU3sq_Y_1gen_exact"] == "0"
    assert unim["gut_u1_normalization_exact"] == "5/3"
    ccm = p1["seeley_dewitt_heat_kernel"]["ccm_48weyl_spectral_action_exact"]
    assert ccm["a0_f4_Lambda4_over_pi2"] == "48"
    assert ccm["a2_f2_Lambda2_Rgilkey_over_pi2"] == "4"
    assert ccm["a4_f0_C2_eucl_over_pi2"] == "-3/10"
    assert ccm["a4_f0_E4_eucl_over_pi2"] == "11/60"
    assert ccm["a4_f0_R2_exact"] == "0"
    s2 = p1["seeley_dewitt_heat_kernel"]["bare_eigenvalue_s2xs2_verification"]
    assert s2["matches_gilkey_exact"] is True
    assert s2["a4_rel_err"] < 1e-14
    tor = p1["finite_spectral_triple"]["internal_spectral_torsion_2511_08159"]
    assert tor["torsion_nonvanishing"] is True
    assert tor["majorana_D_R_commutes_with_all_A_F_max_err"] < 1e-13


def test_pillar2_phenomenology_ghost_and_cc() -> None:
    p2 = _load_json(RESULTS_DIR / "p2_results.json")
    assert all(p2["verdict_inputs"].values())
    tri2 = p2["gauge_unification_and_repairs"]["sm_2loop_triangle"]
    assert tri2["triangle_width_decades"] > 3.0
    assert tri2["midpoint_rel_alpha_inv_spread"] > 0.08
    # Pati-Salam repairs match published 1507.08161 scales within ~15%
    ps = p2["gauge_unification_and_repairs"]["pati_salam_1507_08161_repairs"]
    for spec in ps.values():
        assert 0.8 <= spec["m_R_GeV"] / spec["published_1507_08161_m_R_GeV"] <= 1.2
        assert 0.8 <= spec["Lambda_unif_GeV"] / spec["published_1507_08161_Lambda_GeV"] <= 1.2
    higgs = p2["higgs_and_sigma_stabilization"]
    assert 9.5 < higgs["pure_sm_2loop_vacuum_instability"]["log10_instability_scale"] < 10.8
    assert higgs["minimal_ccm_higgs_range_GeV"][0] > 155.0
    assert higgs["sigma_singlet_can_reconcile_125GeV"] is True
    grav = p2["gravity_weyl_ghost_and_cc"]
    assert grav["exact_gravitational_identities"]["matches_W35_C2_stelle_A1c_breach"] is True
    for b in grav["ghost_benchmarks"]:
        assert b["alpha_0_eucl"] < 0.0
        assert b["alpha_0_lor_mostly_plus"] > 0.0
        assert 0.5 < b["M2_bare_over_MP"] < 1.0
    cc = grav["cosmological_constant_audit"]
    assert cc["cauchy_schwarz_floor_overshoot_dex"] > 119.0
    assert 54.0 < cc["ew_tree_latent_heat_dex"] < 55.5
    assert 43.0 < cc["qcd_bag_latent_heat_dex"] < 44.5
    assert cc["dynamical_screening_dex"] == 0.0


def test_pillar3_lorentzian_and_nonlocal_bv() -> None:
    p3 = _load_json(RESULTS_DIR / "p3_results.json")
    assert p3["verdict_inputs"]["lorentzian_bosonic_spectral_action_constructed"] is False
    assert p3["verdict_inputs"]["nonlocal_entire_cutoff_hits_dispersion_or_tachyon_wall"] is True
    assert p3["verdict_inputs"]["nonperturbative_lorentzian_qg_path_integral_constructed"] is False
    bv = p3["barvinsky_vilkovisky_nonlocal_audit"]
    assert bv["closed_form_vs_quadrature_max_err"] < 1e-75
    ez = bv["exact_gaussian_cutoff_eucl_tachyon_zero"]
    assert 6.768 < ez["z_star_float"] < 6.769
    assert ez["relative_residue_vs_graviton"] < -2.0
    assert bv["complex_plane_conjugate_zero_tower"]["n_complex_pairs_certified"] == 5
    for rt in bv["complex_plane_conjugate_zero_tower"]["zeros_upper_half_plane"]:
        assert rt["residual_abs"] < 1e-75


def test_pillar4_wave25_lean_and_crosscheck() -> None:
    p4 = _load_json(RESULTS_DIR / "p4_results.json")
    xc = _load_json(RESULTS_DIR / "crosscheck_results.json")
    assert p4["wave25_pinned_floor"]["wave25_all_5_sha256_and_fractions_verified"] is True
    ln = p4["lean_certificate"]
    assert ln["lean_pure_init_verified"] is True
    assert ln["theorem_count"] >= 14
    assert ln["live_mutations_rejected"] >= 10
    assert ln["warnings"] == 0
    assert ln["forbidden_tokens"] == 0
    assert ln["kernel_axiom_audit_zero_classical_choice"] is True
    assert xc["ast_audit"]["zero_local_imports_verified"] is True
    assert xc["crosscheck_zero_local_imports_and_pass"] is True


def test_figures_verdict_and_hygiene() -> None:
    fig = _load_json(RESULTS_DIR / "figure_font_audit.json")
    assert fig["all_arial_only_and_embedded"] is True
    assert len(fig["pdffonts_audits"]) >= 2
    for fname in fig["figures_generated"]:
        assert (FIG_DIR / fname).exists()

    summary = _load_json(RESULTS_DIR / "summary_verdict.json")
    iface = _load_json(TRACK_DIR / "w39a_interface.json")
    gate = load_design_gate()
    recheck = evaluate_verdict(summary["evidence"], gate)
    assert recheck == summary["verdict_evaluation"]
    assert summary["verdict_evaluation"]["verdict"] == OBSTRUCTION
    assert summary["verdict_evaluation"]["integrity_passed"] is True
    assert iface["verdict"] == OBSTRUCTION
    assert iface["governance"]["link1_global_verdict"] == "LINK1-CONDITIONAL"
    assert iface["governance"]["link1_full_pass"] is False
    assert iface["governance"]["remote_cloud_spend_usd"] == 0

    # Quarantine non-ancestry live verification
    for sha in gate["quarantined_commits"]:
        proc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", sha, "HEAD"],
            cwd=str(REPO_ROOT),
            capture_output=True,
            text=True,
        )
        assert proc.returncode == 1

    # Zero home-path leaks and zero banned 3-letter runner acronym across all text files in track
    for fp in sorted(TRACK_DIR.rglob("*")):
        if fp.is_file() and fp.suffix in (".py", ".json", ".lean", ".md"):
            txt = fp.read_text(encoding="utf-8")
            assert HOME_LEAK_TOKEN not in txt, f"Home leak in {fp.name}"
            assert BANNED_ACRONYM not in txt.lower(), f"Banned acronym in {fp.name}"
