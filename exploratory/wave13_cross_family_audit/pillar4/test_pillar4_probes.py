"""Pytest assertions for the Wave 13 cross-family audit of Wave 12 Pillar 4.

Reads probe_results_pillar4.json (produced by probes_pillar4.py) and re-runs a few cheap live
checks against the original Wave 12 functions (read-only; nothing is written). Runtime < 90 s.

    python3 -m pytest -q -p no:cacheprovider exploratory/wave13_cross_family_audit/pillar4/test_pillar4_probes.py
"""

from __future__ import annotations

import sys

sys.dont_write_bytecode = True

import json  # noqa: E402

import subprocess  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
import pytest  # noqa: E402

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
W12 = REPO / "exploratory" / "wave12_pillar4_qec_holography_and_mmi"
sys.path.insert(0, str(W12))


@pytest.fixture(scope="module")
def probes() -> dict:
    path = HERE / "probe_results_pillar4.json"
    assert path.exists(), "run probes_pillar4.py first"
    return json.loads(path.read_text())["probes"]


# ---------------------------------------------------------------- P4-C1 (isometry / CPTP circular)


def test_gq_is_inverse_gram_of_fusion_basis(probes: dict) -> None:
    r = probes["gq_inverse_gram_circularity"]
    assert r["max_rel_err_Gq_equals_inverse_gram"] < 1e-10
    assert r["max_orthonormality_err_random"] < 1e-12


def test_random_tensors_pass_the_isometry_and_cptp_checks(probes: dict) -> None:
    r = probes["isometry_forced_by_polar_step"]
    assert r["max_glued2d_iso_err_after_Gq_only"] > 1.0  # G_q alone does not give an isometry
    assert r["max_random_pipeline_iso_err"] < 1e-13  # random tensors pass the '< 1e-13' bar
    assert r["max_random_pipeline_petz_cptp_err"] < 1e-13
    assert probes["petz_cptp_tautology_and_independent_fidelity"]["max_cptp_err_on_garbage_inputs"] < 1e-13


def test_live_random_map_through_wave12_pipeline_is_isometric() -> None:
    import module4a_uq_diamond_qec_petz as A
    from common_pillar4_qec import evaluate_erasure_qec_and_petz

    rng = np.random.default_rng(99)
    raw = rng.normal(size=(64, 4)) + 1j * rng.normal(size=(64, 4))
    v_iso, _, stats = A._bulk_gq_orthonormalize(raw, 6, 4, 3)
    assert stats["isometry_err"] < 1e-13
    garbage = 5.0 * (rng.normal(size=(16, 2)) + 1j * rng.normal(size=(16, 2)))
    assert evaluate_erasure_qec_and_petz(garbage, 4, [0])["petz_cptp_err"] < 1e-13


# ---------------------------------------------------------------- P4-V1 (F_Petz arithmetic is right)


def test_independent_petz_fidelity_matches(probes: dict) -> None:
    r = probes["petz_cptp_tautology_and_independent_fidelity"]
    assert r["max_abs_diff_F_independent"] < 1e-12
    assert r["max_abs_diff_F_chi_formula"] < 1e-12


# ---------------------------------------------------------------- P4-M1 / P4-M2 (convention, invariance)


def test_finite_k_qec_numbers_depend_on_invariant_form_convention(probes: dict) -> None:
    r = probes["multiplicity_metric_convention"]
    assert r["max_star_invariance_err_all_choices"] < 1e-12  # every alternative is a valid *-invariant form
    assert r["min_G_eig_all_choices"] > 0.0
    assert r["kinf_max_eps_all_choices"] < 1e-12  # k = inf unaffected
    assert r["k4_eps_range_ratio"] > 3.0
    assert r["k32_eps_range_ratio"] > 50.0
    fits = r["eps_KL_exponent_fit_by_choice"]
    assert fits["wave12_unit_weights"] == pytest.approx(3.28, abs=0.02)
    assert min(fits.values()) < 1.5


def test_whitened_codes_are_not_uq_invariant(probes: dict) -> None:
    rows = {x["k"]: x for x in probes["whitened_code_uq_invariance"]["rows"]}
    assert rows["4"]["raw_4v_singlet_invariance_err"] < 1e-14
    assert rows["4"]["whitened_4v_singlet_invariance_err"] > 0.5
    assert rows["32"]["whitened_4v_singlet_invariance_err"] > 0.1
    assert rows["4"]["whitened_4v_err_under_Gq_conjugated_generators"] < 1e-13
    assert rows["4"]["Gq_half_operator_schmidt_rank_leg0_vs_rest"] > 1  # G_q^{1/2} is not a product operator


def test_fair_euclidean_control_vs_raw_strawman(probes: dict) -> None:
    rows = {x["k"]: x for x in probes["euclidean_vs_gq_whitening"]["rows"]}
    assert rows[4]["spin_half_4v"]["ratio_euclid_over_Gq"] > 10.0  # G_q does change the code (not a no-op)
    assert rows[4]["spin1_4v"]["ratio_euclid_over_Gq"] < 1.5  # ...but only 1.14x for spin-1 at k = 4


# ---------------------------------------------------------------- P4-C2 / P4-M4 (Goldilocks by construction)


def test_goldilocks_window_is_a_clock_property() -> None:
    d4 = json.loads((W12 / "module4d_results.json").read_text())["jlms_2d_phase_diagram"]
    inf = [s for s in d4["k_sections"] if s["k"] == "inf"][0]["grid"]
    dev = max(abs((1 + r["coherence_damping_eta"] ** 2) / 2 - r["F_Petz_dressed"]) for r in inf)
    assert dev < 1e-12
    dev_d = max(abs(r["D_A_012"] - r["D_clock_marginal"]) / r["D_clock_marginal"] for r in inf)
    assert dev_d < 1e-12
    window_eta_only = sum(1 for r in inf if (1 + r["coherence_damping_eta"] ** 2) / 2 >= 0.99)
    assert window_eta_only == 12  # the delta_JLMS < 1% criterion never binds


def test_goldilocks_fit_and_threshold_fragility(probes: dict) -> None:
    r = probes["jlms_goldilocks_by_construction"]
    for v in r["small_shift_limit_(1-eta)/x_at_betadE=1e-3"].values():
        assert v == pytest.approx(0.125, abs=1e-6)
    assert r["n_points_with_kcl_eq_1_where_x_undefined"] == 5
    assert r["collapse_fits"]["wave12_19pt(x<=0.65,kcl>=4)"]["one_minus_eta"]["n"] == 19
    assert r["collapse_fits"]["all_kcl>=2"]["one_minus_eta"]["min_ratio"] < 0.05
    lo, hi = r["per_k"]["inf"]["count_range_over_threshold_grid"]
    assert lo <= 9 and hi >= 16
    assert r["eta_quadrature_vs_mpmath_max_abs_dev"] < 1e-10  # P4-V quadrature verified


# ---------------------------------------------------------------- P4-M3 (curvature vs topology)


def test_curvature_label_confounded(probes: dict) -> None:
    c = probes["curvature_topology_controls"]
    inf = c["by_k"]["inf"]
    assert abs(inf["ring_C5"]["mean_RT_rel_err"] - inf["ring_C4"]["mean_RT_rel_err"]) < 0.01
    assert inf["ring_C3"]["mean_RT_rel_err"] < inf["wave12_S2_cube8_8leg"]["mean_RT_rel_err"] - 0.05
    assert c["kinf_corr_RT_err_vs_boundary_per_vertex"] < -0.8
    assert c["ring_encoder_ranks"]["C5_kinf"]["rank"] < c["ring_encoder_ranks"]["C5_kinf"]["bulk_dim"] <= c["ring_encoder_ranks"]["C5_kinf"]["dim_Inv_boundary"]
    mm = c["wave12_json_mmi_fraction_by_k"]["inf"]
    assert mm["S2_cube8_8leg"] > mm["H2_tree3_8leg"]
    assert inf["wave12_H2_tree3_8leg"]["mmi_frac_tol_5e-3"] == 1.0


# ---------------------------------------------------------------- P4-M5 / P4-M6 (spin-1 claims)


def test_spin1_k_scan(probes: dict) -> None:
    r = probes["spin1_vs_spinhalf_k_scan"]
    assert r["smallest_k_from_which_spin1_opt_always_beats_spinhalf"] == 7
    assert r["fusion_dim_mismatches"] == []  # truncated fusion rules verified
    rows = {x["k"]: x for x in r["rows"]}
    assert rows["5"]["spin1_opt_min_slack"] < rows["4"]["spin1_opt_min_slack"]
    assert rows["6"]["spin1_opt_min_slack"] < rows["4"]["spin1_opt_min_slack"]


def test_rt_reduction_estimator_is_heavy_tailed(probes: dict) -> None:
    s = probes["spin1_rt_reduction_seed_robustness"]
    assert s["reduction_max"] - s["reduction_min"] > 0.3
    assert s["spinhalf_max_state_RT_err"] > 10.0
    assert s["median_based_reduction"] == pytest.approx(0.40, abs=0.08)
    assert s["mmi_lift_min"] > 0.0  # direction of the MMI lift is robust


def test_spin1_5valent_optimum_converged_but_at_haar_level(probes: dict) -> None:
    r = probes["spin1_5valent_2edge_optimum"]
    assert r["rerun_max_min_F_2edge_over_starts"] == pytest.approx(0.8613, abs=2e-3)
    assert abs(r["haar_chi3_5leg_d2_2edge_min_F_mean"] - 0.8613) < 0.03


# ---------------------------------------------------------------- P4-m (exponents), P4-V (k = inf, Lean)


def test_outside_wedge_decay_not_k_minus_3p5(probes: dict) -> None:
    r = probes["convergence_exponents"]
    assert r["outside_wedge_D_out_fit_exponent_in_(k+2)"] < -6.0
    for name in ("single_4v_1edge_eps_KL", "single_6v_1edge_eps_KL", "multi_2d_q0_345_eps_KL"):
        assert r["eps_series"][name]["pairwise_local_exponents"][-1] == pytest.approx(3.0, abs=0.15)


def test_kinf_single_erasure_exact(probes: dict) -> None:
    r = probes["kinf_singlet_code_distance"]
    assert r["4valent_2d"]["1edge_min_F_Petz"] == pytest.approx(1.0, abs=1e-12)
    assert r["4valent_2d"]["2edge_min_F_Petz"] == pytest.approx(0.5, abs=1e-12)


def test_lean_compiles_and_vacuity(probes: dict) -> None:
    r = probes["lean_vacuity"]
    assert r["original_exit_code"] == 0 and not r["original_uses_sorryAx"]
    assert r["vacuity_exit_code"] == 0
    assert r["kl_theorem_statement_mentions_code_kraus_or_petz"] is False
    assert r["jlms_theorem_has_unused_hypothesis_marker"] is True
    assert r["lean_uses_real_or_float_types"] is False


def test_wave12_dir_untouched() -> None:
    out = subprocess.run(["git", "-C", str(REPO), "status", "--porcelain"], capture_output=True, text=True, check=False).stdout
    assert "wave12_pillar4_qec_holography_and_mmi" not in out
    for ln in out.splitlines():
        assert ln[3:].startswith("exploratory/wave13_cross_family_audit"), ln


def test_json_strict_and_hygiene() -> None:
    raw = (HERE / "probe_results_pillar4.json").read_text()
    json.loads(raw, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(c)))
    for p in HERE.iterdir():
        if p.is_file() and p.suffix in (".py", ".md", ".tsv", ".json", ".lean"):
            txt = p.read_text(encoding="utf-8", errors="ignore")
            assert ("o" + "r" + "x") not in txt.lower(), p.name
            if p.suffix == ".md":
                assert "file://" not in txt and "worktrees/" not in txt
