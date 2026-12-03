"""Live regression tests for the cross-family audit of Wave 13 Track 4 Fronts B and C and the Track 4 Lean file.

Each test recomputes its key number from the cached datasets, the audited code (materialised from git commit a0a5f68
into a private temp dir), or the Lean toolchain, then compares it with probes_front_bc_results.json.

Run from this folder:
    python3 -m pytest -p no:cacheprovider -q test_front_bc.py
"""

from __future__ import annotations

import os
import sys

for _k, _v in (
    ("OMP_NUM_THREADS", "2"),
    ("OPENBLAS_NUM_THREADS", "2"),
    ("MKL_NUM_THREADS", "2"),
    ("TORCH_NUM_THREADS", "4"),
    ("ELAN_OFFLINE", "1"),
    ("PYTHONDONTWRITEBYTECODE", "1"),
):
    os.environ[_k] = _v
sys.dont_write_bytecode = True

import csv  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
import pytest  # noqa: E402

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import probes_front_bc as P  # noqa: E402


def _reject_constant(name: str):
    raise ValueError(f"non-RFC-8259 constant {name}")


def _norm(x):
    return json.loads(json.dumps(P.to_jsonable(x)))


RES = json.loads((HERE / "probes_front_bc_results.json").read_text(encoding="utf-8"), parse_constant=_reject_constant)


@pytest.fixture(scope="module")
def shim():
    s = P.Shim()
    yield s
    s.cleanup()


# ---------------------------------------------------------------------------------------------------------------
# Hygiene
# ---------------------------------------------------------------------------------------------------------------


def test_results_json_is_strict_and_full():
    assert RES["mode"] == "full"
    assert RES["audited_commit"] == "a0a5f68"
    text = (HERE / "probes_front_bc_results.json").read_text(encoding="utf-8")
    json.loads(text, parse_constant=_reject_constant)
    for key in ("front_b_desy5", "front_b_pantheon", "front_b_planck", "front_b_model_c_identity",
                "front_b_reproduction", "front_b_sigma_conversions", "front_b_profiles", "front_b_mcmc_replicates",
                "front_c", "front_c_a3_collision", "lean"):
        assert key in RES


def test_folder_hygiene_banned_token_and_bytecode():
    for f in HERE.iterdir():
        if f.is_file():
            assert P.BANNED not in f.read_text(encoding="utf-8", errors="ignore").lower(), f.name
    assert not (HERE / "__pycache__").exists()


def test_decisions_tsv_schema_and_uniqueness():
    with open(HERE / "decisions_front_bc.tsv", encoding="utf-8", newline="") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    assert rows[0] == ["timestamp", "component", "decision", "rationale", "artifact", "status"]
    body = [tuple(r) for r in rows[1:]]
    assert len(body) >= 10
    assert all(len(r) == 6 for r in body)
    assert len(set(body)) == len(body)


def test_audited_sources_from_git_equal_archive(shim):
    for f in P.AUDITED_FILES:
        assert shim.git_sha[f] == shim.archive_sha[f], f
    assert RES["provenance"]["git_equals_archive"] is True


# ---------------------------------------------------------------------------------------------------------------
# Front B
# ---------------------------------------------------------------------------------------------------------------


def test_desy5_covariance_convention_and_beams_live(shim):
    dy = P.desy5_arrays(shim.dl)
    ev = np.linalg.eigvalsh(dy["cov_sys"])
    assert ev.min() < 0.0 and int((ev < 0).sum()) == RES["front_b_desy5"]["cov_sys_n_negative_eigs"]
    with pytest.raises(np.linalg.LinAlgError):
        np.linalg.cholesky(dy["cov_sys"])
    assert np.linalg.eigvalsh(dy["cov_tot"]).min() > 0.0
    line440 = shim.source_lines("front_b_cosmology_mcmc_model_c.py")[439].strip()
    assert line440 == 'c_dy = dy["cov_sys"] + np.diag(dy["MUERR_FINAL"] ** 2)'
    assert int((dy["MUERR_FINAL"] > 1.0).sum()) == 75
    assert abs(float(dy["MUERR_FINAL"].max()) - 449.6125) < 1e-3


def test_sn_only_controls_reproduce_live(shim):
    dy = P.desy5_arrays(shim.dl)
    fit_d = P.SNLike(dy["zHD"], dy["zHEL"], dy["MU"], dy["cov_tot"]).fit(True)
    pp = P.pantheon_arrays(shim.dl)
    m = pp["zHD"] > 0.01
    fit_p = P.SNLike(pp["zHD"][m], pp["zHEL"][m], pp["m_b_corr"][m], pp["cov"][np.ix_(m, m)]).fit(True)
    assert int(m.sum()) == 1590 and int((m & (pp["IS_CALIBRATOR"] == 1)).sum()) == 10
    # audited controls 0.3518 / 0.3317 and literature 0.352 +/- 0.017, 0.334 +/- 0.018
    assert abs(fit_d["Om_best"] - 0.35185) < 1e-3 and abs(fit_d["Om_best"] - 0.352) < 0.017
    assert abs(fit_p["Om_best"] - 0.33169) < 1e-3 and abs(fit_p["Om_best"] - 0.334) < 0.018
    assert abs(fit_d["Om_best"] - RES["front_b_desy5"]["independent_sn_only_lcdm"]["Om_best"]) < 1e-5
    assert abs(fit_p["Om_best"] - RES["front_b_pantheon"]["independent_sn_only_lcdm"]["Om_best"]) < 1e-5


def test_planck_prior_constants_offset_and_circular_calibration_live(shim):
    pl = P.probe_planck(shim)
    assert pl["audited_constants_equal_chw19_reference"] is True
    off = pl["shift_params_at_planck18_mean"]["audited_zstar_with_minus_1p93_offset"]
    plain = pl["shift_params_at_planck18_mean"]["plain_hu_sugiyama_zstar"]
    assert 0.5 < off["dlA_over_sigma"] < 1.0 and abs(off["R"] - 1.7502) < 1e-3
    assert plain["dlA_over_sigma"] > 4.0 and plain["chi2_compressed"] > 25.0
    assert abs(off["l_A"] - off["independent_quad_l_A"]) < 5e-3
    # the 'live cross-calibration' returns whatever fiducial l_A it is given, and never touches the prior
    assert abs(pl["live_calibration_as_run"]["bestfit_lA"] - 301.471) < 1e-3
    assert abs(pl["live_calibration_with_fiducial_lA_set_to_299"]["bestfit_lA"] - 299.0) < 1e-3
    assert pl["prior_arrays_unchanged_by_calibration"] is True
    assert pl["audited_constants"]["sigma"][1] == 0.09
    assert _norm(pl) == RES["front_b_planck"]


def test_model_c_wcdm_identity_sympy_live(shim):
    mc = P.probe_model_c_sympy(shim)
    for k, v in mc.items():
        if k.startswith("residual_"):
            assert v == "0", k
    amap = mc["audited_mapping_vs_sympy"]
    assert amap["om_tilde_code"] == amap["om_tilde_sympy"] and amap["w_shift_code"] == amap["w_shift_sympy"]
    assert amap["e2_max_rel_diff"] < 1e-12
    assert mc["ghost_free_grid_min_1_plus_w_shift"] > 0.0
    w = mc["apparent_w_fixed_Om0_at_w0m0p85_beta0p15"]
    assert abs(w["z=0.0"] + 0.85) < 1e-9 and w["z=1.0"] < -1.0
    assert _norm(mc) == RES["front_b_model_c_identity"]


def test_reported_chi2_reproduce_on_hardened_loaders_live(shim):
    rep = P.probe_reproduction(shim)
    assert len(rep["mcmc_map_chi2"]) == 14 and len(rep["benchmark_best_fit_chi2"]) == 28
    assert rep["max_abs_diff_maps"] < 1e-6 and rep["max_abs_diff_benchmarks"] < 1e-6


def test_independent_bao_and_cmb_likelihood_live(shim):
    ind = P.probe_independent_likelihood(shim)
    for suite, row in ind.items():
        assert abs(row["audited_chi2_desi_dr2"] - row["independent_chi2_desi_dr2"]) < 0.01, suite
        assert abs(row["audited_chi2_planck_pr3"] - row["independent_chi2_planck_pr3"]) < 0.01, suite


def test_sigma_conversions_with_two_dof_live(shim):
    sc = P.probe_sigma_conversions(shim)
    assert sc["wave11_target_rows_n"] == 12
    lo_sqrt = sc["range_code_sqrt_vs_LCDM"][0]
    assert abs(lo_sqrt - 5.117) < 1e-3  # the report's '5.12 sigma'
    assert abs(sc["range_code_sqrt_vs_w0waCDM"][1] - 8.568) < 1e-3  # the report's '8.57 sigma' mixes references
    assert 4.70 < sc["range_2dof_vs_LCDM"][0] < 4.80
    assert sc["range_2dof_vs_ModelC_global_min"][0] > 5.0
    vac = [r for r in sc["pure_vacuum_decay_corner_rows"] if r["branch"] == "desy5"][0]
    assert abs(vac["code_sigma_vs_w0waCDM_sqrt"] - 3.969) < 1e-3
    assert 3.50 < vac["sigma_2dof_vs_w0waCDM_wilks_heuristic"] < 3.60
    assert vac["sigma_2dof_vs_ModelC_global_min"] < 1.2
    assert abs(P.z_from_chi2(26.1843, 2) - 4.7473) < 1e-3 and abs(P.z_from_chi2(9.0, 1) - 3.0) < 1e-9


def test_profile_likelihood_beta_0p10_not_excluded_on_pantheon_live(shim):
    fbj = shim.audited_json("front_b_results.json")
    prof = P.profile_beta(shim, "pantheon", [0.0, 0.10], P.map_start(fbj, "pantheon_model_c_ghostfree_fdelta"))
    d010 = prof["points"][1]["dchi2"]
    assert 2.0 < d010 < 2.705543  # below the one-sided 95% threshold, so beta = 0.10 survives the profile test
    stored = {p["beta"]: p["dchi2"] for p in RES["front_b_profiles"]["pantheon_fdelta_sigma8_prior"]["points"]}
    assert abs(d010 - stored[0.10]) < 0.05
    full = RES["front_b_profiles"]
    assert full["pantheon_fdelta_sigma8_prior"]["beta_95_onesided_dchi2_2p71"] > 0.10
    assert full["all5_fdelta_sigma8_prior"]["beta_95_onesided_dchi2_2p71"] < 0.10
    assert full["pantheon_fdelta_free_sigma8"]["beta_95_onesided_dchi2_2p71"] > \
        full["pantheon_fdelta_sigma8_prior"]["beta_95_onesided_dchi2_2p71"]


def test_mcmc_is_unseeded_and_pantheon_q95_verdict_flips_on_replicate_live(shim):
    src = "\n".join(shim.source_lines("front_b_cosmology_mcmc_model_c.py"))
    assert "np.random.seed" not in src and "default_rng(seed)" in src
    demo = P.emcee_unseeded_demo()
    assert demo["both_children_produced_a_chain"] and demo["two_fresh_processes_identical_chains"] is False
    diag = P.probe_mcmc_diagnostics(shim)["suites"]["pantheon_model_c_ghostfree_fdelta"]
    margin = 0.10 - diag["beta_q95"]
    assert 0.0 < margin < diag["q95_mc_se_quantile_density"]  # the 95% verdict margin is below one MC standard error
    assert diag["beta_r_hat"] > 1.1 and diag["n_steps_over_tau"] < 50.0
    # every stored replicate of the audited suite (audited settings, seeded global RNG) gives q95 >= 0.10
    reps = RES["front_b_mcmc_replicates"]
    assert len(reps["replicates"]) == 4 and all(r["beta_q95"] >= 0.10 for r in reps["replicates"])
    assert reps["n_950_step_replicates_with_q95_ge_0p10"] == 3
    long_run = [r for r in reps["replicates"] if r["n_steps"] == 2850][0]
    assert long_run["beta_r_hat"] < 1.06 and long_run["beta_q95"] > 0.10
    # live: re-run one 950-step replicate of the audited suite; a seeded global RNG makes it bit-reproducible
    live = P.run_pantheon_model_c_replicate(shim, 3, 950)
    stored = [r for r in reps["replicates"] if r["global_numpy_seed"] == 3][0]
    assert live["beta_q95"] >= 0.10 and abs(live["beta_q95"] - stored["beta_q95"]) < 1e-6
    assert abs(live["chi2_min"] - stored["chi2_min"]) < 1e-6


# ---------------------------------------------------------------------------------------------------------------
# Front C
# ---------------------------------------------------------------------------------------------------------------


def test_front_c_numbers_recomputed_and_crossmatch_is_inert_live(shim):
    fc = P.probe_front_c(shim)
    for key, (aud, ind) in fc["audited_vs_independent"].items():
        assert abs(aud - ind) <= 1e-5 * abs(ind), key
    cm = fc["crossmatch_perturbation"]
    assert cm["layer2_gbm_numbers_unchanged"] and cm["ixpe_blazar_bounds_unchanged"] and cm["magnetar_ratios_unchanged"]
    assert abs(cm["layer1_EQG1_ratio_perturbed_over_base"] - 1.0 / 7.3) < 1e-4
    bl = fc["independent"]["ixpe_birefringence"]["BL Lac"]
    assert abs(bl["xi_code_convention_MPl_over_2E"] - 3.2717e-12) < 1e-15
    assert abs(bl["xi_myers_pospelov_rotation_angle_MPl_over_E"] / bl["xi_code_convention_MPl_over_2E"] - 2.0) < 1e-5  # 6 s.f. rounding
    assert abs(bl["xi_jacobson_liberati_mattingly_2MPl_over_E"] / bl["xi_code_convention_MPl_over_2E"] - 4.0) < 1e-5  # 6 s.f. rounding
    assert fc["biref_bound_computed_only_for_detected"] == fc["detected_pd_flags"]
    mag = fc["independent"]["magnetar_4U0142"]
    assert abs(mag["ratio_code_alpha_over_45pi"] - 2.4303e-72) < 1e-75
    assert abs(mag["ratio_adler_dn_alpha_over_30pi"] - 1.6202e-72) < 1e-75
    d = fc["independent"]["predicted_delays_12p2TeV_z0p151"]
    assert d["Ms_1p869e17"]["dim5_dt_s"] > 20.0 and d["Ms_1p869e17"]["dim6_dt_s"] < 1e-8
    assert _norm(fc) == RES["front_c"]


def test_a3_verdict_is_a_literal_and_collides_with_eft_a3_live(shim):
    src = (shim.dir / "front_c_heasarc_multimessenger_bounds.py").read_text(encoding="utf-8")
    lits = {k: (ln, v) for ln, k, v in P.verdict_literal_keys(src)}
    assert lits["lorentz_invariant_a3_eq_0_required_by_data"] == (607, True)
    assert lits["dim5_linear_LIV_at_Wave10_Ms_falsified_by_GRB221009A"] == (603, True)
    col = P.probe_a3_collision()
    brief = [h for h in col["downstream_hits"] if "brief2" in h["file"]]
    assert brief and "forces" in brief[0]["text"] and "a_3 = 0" in brief[0]["text"]
    assert any("R^3" in h["text"] for h in col["downstream_hits"] if "bridgeC" in h["file"])
    assert _norm(col) == RES["front_c_a3_collision"]


# ---------------------------------------------------------------------------------------------------------------
# Lean
# ---------------------------------------------------------------------------------------------------------------


def test_lean_compiles_clean_and_mutations_are_rejected_live(shim):
    ln = P.probe_lean(shim)
    assert ln["returncode"] == 0 and ln["n_errors"] == 0 and ln["n_warnings"] == 0
    assert ln["n_theorems_with_axiom_report"] == 9 and ln["axioms_subset_of_core"]
    assert all(v == 0 for v in ln["forbidden_token_counts_in_code"].values())
    assert len(ln["mutations"]) == 5 and ln["all_mutations_rejected"]
    assert ln["vacuity_examples_accepted"]
    assert _norm(ln) == RES["lean"]
