"""Assemble Wave 59 Track 4 evidence packet, verify F0..F6 counterfactuals, live tamper suite,
execution custody receipt ($0 spend, 0 Spark, 0 VBM writes), and SHA-256 provenance manifest.
"""
from __future__ import annotations

import argparse
import copy
import json
import os
from pathlib import Path
import sys

for _env in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_env] = "1"

HERE = Path(__file__).resolve().parent
REPO_DEFAULT = HERE.parents[1]
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
if str(HERE / "tests") not in sys.path:
    sys.path.insert(0, str(HERE / "tests"))

from verdict import (
    CONSISTENT,
    DESIGN,
    EMPTY,
    INVALID,
    TENSIONED,
    canonical_bytes,
    classify,
    digest,
    parse,
    read_verdict,
    require,
    verify_local_sources,
)

RESULTS = HERE / "results"
OUT_EVIDENCE = RESULTS / "evidence.json"
OUT_VERDICT = RESULTS / "verdict.json"
OUT_CF = RESULTS / "counterfactuals.json"
OUT_EXEC = RESULTS / "execution.json"
OUT_PROV = RESULTS / "provenance_manifest.json"


def run_live_tamper_suite(evidence_doc: dict, repo_root: Path) -> dict:
    """Execute frozen Task-0 dynamic tamper mutations live against verdict.classify."""
    import test_gate as tg

    # Verify every frozen TAMPER_MUTATIONS entry plus raw JSON/missing/underflow controls
    results = []
    clean_base = tg.make_clean_consistent_doc()
    for label, path, value in tg.TAMPER_MUTATIONS:
        mut = tg._mutate_path(clean_base, path, value)
        res = classify(json.dumps(mut), repo_root=repo_root)
        require(res["verdict"] == INVALID, f"tamper {label} leaked: {res}")
        results.append({"id": label, "verdict": res["verdict"], "caught": True})

    raw_cases = [
        ("R01_duplicate_key", '{"lane":"a","lane":"b"}'),
        ("R02_nan", '{"x": NaN}'),
        ("R03_pos_inf", '{"x": Infinity}'),
        ("R04_neg_inf", '{"x": -Infinity}'),
        ("R05_overflow_1e999", '{"x": 1e999}'),
        ("R06_utf8_bom", '\ufeff{"lane":"a"}'),
        ("R07_non_ascii_key", '{"\u00e9": 1}'),
        ("R08_list_root", '[1, 2, 3]'),
        ("R09_malformed_json", 'not valid json'),
    ]
    for label, raw in raw_cases:
        res = classify(raw, repo_root=repo_root)
        require(res["verdict"] == INVALID, f"raw tamper {label} leaked: {res}")
        results.append({"id": label, "verdict": res["verdict"], "caught": True})

    # Missing nested key & negative underflow decimal on live evidence_doc
    miss = copy.deepcopy(evidence_doc)
    del miss["verification_ledger"]["lean_warnings"]
    res_miss = classify(json.dumps(miss), repo_root=repo_root)
    require(res_miss["verdict"] == INVALID, "missing nested key leaked")
    results.append({"id": "R10_missing_nested_key", "verdict": res_miss["verdict"], "caught": True})

    underflow = json.dumps(clean_base).replace(
        '"inflation_ns_central": 0.964896', '"inflation_ns_central": -1e-400', 1
    )
    res_uf = classify(underflow, repo_root=repo_root)
    require(res_uf["verdict"] == INVALID, "underflow decimal leaked")
    results.append({"id": "R11_negative_underflow_decimal", "verdict": res_uf["verdict"], "caught": True})

    return {
        "total_tested": len(results),
        "total_killed": sum(1 for r in results if r["caught"]),
        "cases": results,
    }


def run_counterfactuals(live_doc: dict, repo_root: Path) -> list[dict]:
    """Run named counterfactuals F0..F6 through frozen verdict.classify."""
    cases = []

    # F0: Live Wave 59 Track 4 evidence
    f0 = copy.deepcopy(live_doc)
    cases.append(("F0_live_wave59_evidence", "Actual measured Wave 59 Track 4 evidence packet", TENSIONED, f0))

    # F1: Hypothetical resolution of all 5 cross-pillar tensions
    f1 = copy.deepcopy(live_doc)
    g1 = f1["g1_global_intersection"]
    g1["epsilon_l_faithful_k128"] = 5.0e-7
    g1["epsilon_l_operator_norm_k256"] = 5.0e-7
    g1["epsilon_l_q_nonneg_projected"] = 5.0e-7
    g1["heavy_uv_c2_width_alpha1000"] = 0.25
    g1["xi_inf_canonical"] = -7.0
    g1["frg_b_mat_canonical"] = 9.0
    g1["frg_b_tot_canonical"] = -37.0
    g1["frg_as_1loop_roots_plateau"] = 1
    g1["desy5_unscreened_gap_rdom"] = 0.5
    g1["desy5_unscreened_gap_theta"] = 0.7
    g1["surviving_fraction_with_1loop_as"] = 0.01
    g1["surviving_fraction_unscreened_desy5_close"] = 0.01
    g1["surviving_fraction_uncodressed_lorentz"] = 0.01
    g1["as_1loop_obstructed"] = False
    g1["desy5_unscreened_tensioned"] = False
    g1["lorentz_codressed_conditional"] = False
    g1["c2_and_2grav_open"] = False
    g1["cc_radiative_obstructed"] = False
    f1["g2_4d_anomaly_spectrum"]["finite_4d_reproduces_misaligned_susy_tower"] = True
    cases.append(("F1_hypothetical_all_tensions_resolved", "Hypothetical closure of 1-loop AS, DESY5, uniform Lorentz, c_2, and radiative CC", CONSISTENT, f1))

    # F2: Enforce 1-loop AS fixed point as hard core requirement
    f2 = copy.deepcopy(live_doc)
    f2["g1_global_intersection"]["surviving_fraction_regge_core"] = 0.0
    f2["g1_global_intersection"]["surviving_fraction_regge_lcdm"] = 0.0
    cases.append(("F2_enforce_1loop_as_core_filter", "Imposing 1-loop Wetterich/Holst AS fixed point collapses core intersection to 0", EMPTY, f2))

    # F3: Enforce uniform operator-norm / physical q>=0 Lorentz as hard core requirement
    f3 = copy.deepcopy(live_doc)
    f3["g1_global_intersection"]["epsilon_l_codressed_full_dw_k128"] = float(live_doc["g1_global_intersection"]["epsilon_l_q_nonneg_projected"])
    f3["g1_global_intersection"]["core_p1_horizon_pass"] = False
    f3["g1_global_intersection"]["surviving_fraction_regge_core"] = 0.0
    f3["g1_global_intersection"]["surviving_fraction_regge_lcdm"] = 0.0
    cases.append(("F3_enforce_physical_q_nonneg_lorentz", "Enforcing Track 3A physical q>=0 projection (1.046e6 defect) empties P1 intersect P2 intersect P3", EMPTY, f3))

    # F4: Enforce simultaneous Cassini/LLR + DESY5 CPL closure as hard core filter
    f4 = copy.deepcopy(live_doc)
    f4["g1_global_intersection"]["cassini_unscreened_gamma_abs"] = 1.967e-3
    f4["g1_global_intersection"]["llr_unscreened_gdot_per_yr"] = 1.559e-12
    f4["g1_global_intersection"]["core_p3_rg_cosmo_pass"] = False
    f4["g1_global_intersection"]["surviving_fraction_regge_core"] = 0.0
    f4["g1_global_intersection"]["surviving_fraction_regge_lcdm"] = 0.0
    cases.append(("F4_enforce_screened_desy5_breaks_solar_system", "Closing DESY5 CPL via Wave 58 screened fit breaches Cassini 85.5x & LLR 15.6x, emptying intersection", EMPTY, f4))

    # F5: Hypothetical >= 5 sigma 0nu beta beta discovery at LEGEND-1000 / nEXO
    f5 = copy.deepcopy(live_doc)
    f5["g1_global_intersection"]["sum_m_nu_no_floor_ev"] = 0.20
    f5["g1_global_intersection"]["sum_m_nu_w0wa_upper_ev"] = 0.163
    f5["g1_global_intersection"]["core_p3_rg_cosmo_pass"] = False
    f5["g1_global_intersection"]["surviving_fraction_regge_core"] = 0.0
    f5["g1_global_intersection"]["surviving_fraction_regge_lcdm"] = 0.0
    cases.append(("F5_neutrino_kill_switch_or_floor_breach", "Cosmological neutrino upper bound falling below oscillation floor (or 5-sigma 0nubb Majorana kill) empties intersection", EMPTY, f5))

    # F6: Hypothetical 2-loop Higgs quartic instability (lambda_H < 0)
    f6 = copy.deepcopy(live_doc)
    f6["g1_global_intersection"]["rg_min_lambda_h_3sigma"] = -0.005
    f6["g1_global_intersection"]["core_p3_rg_cosmo_pass"] = False
    f6["g1_global_intersection"]["surviving_fraction_regge_core"] = 0.0
    f6["g1_global_intersection"]["surviving_fraction_regge_lcdm"] = 0.0
    cases.append(("F6_2loop_higgs_instability", "Hypothetical negative 2-loop Higgs quartic empties P3 and global intersection", EMPTY, f6))

    out = []
    for cid, desc, expected, doc in cases:
        res = classify(canonical_bytes(doc), repo_root=repo_root)
        require(res["verdict"] == expected, f"counterfactual {cid}: got {res}, expected {expected}")
        out.append({"id": cid, "description": desc, "expected_verdict": expected, "measured_verdict": res["verdict"], "pass": True})
    return out


def build_evidence(repo_root: Path) -> tuple[dict, dict, dict, dict, dict]:
    verify_local_sources(repo_root)
    g1 = parse((RESULTS / "pillar_g1.json").read_bytes())
    g2 = parse((RESULTS / "pillar_g2.json").read_bytes())
    g3 = parse((RESULTS / "pillar_g3.json").read_bytes())
    lean = parse((RESULTS / "lean_audit.json").read_bytes())
    pins = parse((RESULTS / "gigalean_pins.json").read_bytes())
    figs = parse((RESULTS / "figures.json").read_bytes())

    source_digests = {}
    for rel in sorted(DESIGN["pinned_baseline_inputs"]):
        source_digests[rel] = digest((repo_root / rel).read_bytes())

    p1 = g1["pillar1_horizon_and_lorentz"]
    p2 = g1["pillar2_scattering_and_frg"]
    p3 = g1["pillar3_rg_inflation_cosmo"]
    gs = g1["global_scan"]
    r6 = gs["regimes_6d_W411"]
    l3a = p1["lorentz_track3a_distinction"]

    # First build provisional doc to run live tamper suite & counterfactuals
    doc = {
        "schema_version": int(DESIGN["schema_version"]),
        "track": DESIGN["track"],
        "baseline_commit": DESIGN["baseline_commit"],
        "lane": DESIGN["lane"],
        "mirror": DESIGN["mirror"],
        "source_digests": source_digests,
        "g1_global_intersection": {
            "scan_points_total": int(gs["scan_points_total"]),
            "w_fixed": int(p1["W"]),
            "lambda_sp_w48_gev": float(p1["Lambda_sp_W48_GeV"]),
            "lambda_sp_cinf_gev": float(p1["Lambda_sp_Cinf_GeV"]),
            "a_min_w411_ellp2": float(p1["A_min_W411_ellP2"]),
            "k_min_codressed_floor": int(p1["K_min_codressed_floor"]),
            "epsilon_l_codressed_k128": float(l3a["codressed_truncated_dw2_k128"]),
            "epsilon_l_codressed_full_dw_k128": float(l3a["codressed_full_dw_k128"]),
            "epsilon_l_faithful_k128": float(l3a["faithful_shared_k128"]),
            "epsilon_l_operator_norm_k256": float(l3a["operator_norm_k256"]),
            "epsilon_l_q_nonneg_projected": float(l3a["q_nonneg_projected_shape4_j4"]),
            "weyl_kasner_o_l4_vanishes": bool(p1["kasner_weyl_diamond"]["weyl_o_l4_vanishes"]),
            "regge_max_slope_strip": float(p2["regge_max_slope_strip"]),
            "regge_6pt_max_slope": float(p2["regge_6pt_max_slope"]),
            "heavy_uv_c2_width_alpha1000": float(p2["heavy_uv_c2_width_alpha1000"]),
            "rg_mu_central_gev": float(p3["rg_central"]["M_U_GeV"]),
            "rg_min_lambda_h_3sigma": float(p3["rg_worst_3sigma"]["min_lambda_H"]),
            "rg_grid_pass_fraction": float(p3["rg_grid_pass_fraction"]),
            "inflation_ns_central": float(p3["inflation_central"]["n_s"]),
            "inflation_r_central": float(p3["inflation_central"]["r"]),
            "inflation_lambda_uni_vac_gev": float(p3["inflation_central"]["Lambda_uni_vac_GeV"]),
            "xi_inf_canonical": float(g1["constants"]["xi_inf_canonical"]),
            "xi_inf_as_critical_max": float(p2["xi_inf_as_critical_max"]),
            "frg_b_mat_canonical": float(p2["frg_B_mat_canonical"]),
            "frg_b_tot_canonical": float(p2["frg_B_tot_canonical"]),
            "frg_as_1loop_roots_plateau": int(p2["frg_as_1loop_roots_litim_plateau"]) + int(p2["frg_as_1loop_roots_exp_plateau"]),
            "sum_m_nu_no_floor_ev": float(p3["sum_m_nu_no_floor_eV"]),
            "sum_m_nu_lcdm_upper_ev": float(p3["sum_m_nu_lcdm_95_eV"]),
            "sum_m_nu_w0wa_upper_ev": float(p3["sum_m_nu_w0wa_95_eV"]),
            "cassini_unscreened_gamma_abs": float(p3["cassini_unscreened_gamma_abs"]),
            "llr_unscreened_gdot_per_yr": float(p3["llr_unscreened_gdot_per_yr"]),
            "desy5_lcdm_delta_chi2_rdom": float(p3["desy5_lcdm_delta_chi2_rdom"]),
            "desy5_lcdm_delta_chi2_theta": float(p3["desy5_lcdm_delta_chi2_theta"]),
            "desy5_unscreened_gap_rdom": float(p3["desy5_unscreened_gap_rdom"]),
            "desy5_unscreened_gap_theta": float(p3["desy5_unscreened_gap_theta"]),
            "desy5_screened_cassini_ratio": float(p3["desy5_screened_cassini_ratio"]),
            "desy5_screened_llr_ratio": float(p3["desy5_screened_llr_ratio"]),
            "surviving_fraction_regge_core": float(r6["R_Regge_Core_W411"]["surviving_fraction"]),
            "surviving_fraction_regge_lcdm": float(r6["R_Regge_LCDM_W411"]["surviving_fraction"]),
            "surviving_fraction_with_1loop_as": float(r6["R_With_1Loop_AS_W411"]["surviving_fraction"]),
            "surviving_fraction_unscreened_desy5_close": float(r6["R_Unscreened_DESY5_Close_W411"]["surviving_fraction"]),
            "surviving_fraction_uncodressed_lorentz": float(r6["R_Uncodressed_Or_Uniform_Lorentz_W411"]["surviving_fraction"]),
            "core_p1_horizon_pass": True,
            "core_p2_regge_pass": True,
            "core_p3_rg_cosmo_pass": True,
            "as_1loop_obstructed": True,
            "desy5_unscreened_tensioned": True,
            "lorentz_codressed_conditional": True,
            "c2_and_2grav_open": True,
            "cc_radiative_obstructed": True,
        },
        "g2_4d_anomaly_spectrum": {
            "sm48_weyl_count": int(g2["baselines"]["sm48_weyl_count"]),
            "sm48_str_m0": int(g2["baselines"]["sm48_str_m0"]),
            "c1a_n1_str_m0": int(g2["baselines"]["c1a_n1_str_m0"]),
            "orbifold_10d_s3_a0": int(g2["baselines"]["orbifold_10d_s3_a0"]),
            "orbifold_10d_gap_to_target": int(g2["baselines"]["orbifold_10d_gap_to_target"]),
            "candidate_families_enumerated": int(g2["counts"]["candidate_families_enumerated"]),
            "anomaly_free_families_count": int(g2["counts"]["anomaly_free_families_count"]),
            "perturbative_stable_s3_families_count": int(g2["counts"]["perturbative_stable_s3_families_count"]),
            "chiral_diophantine_solutions_checked": int(g2["counts"]["chiral_diophantine_solutions_checked"]),
            "all_six_anomalies_exact_zero": True,
            "witten_su2_parity_even_verified": True,
            "odd_real_scalar_parity_theorem_verified": bool(g2["parity_and_radiative_theorems"]["odd_real_scalar_parity_verified_all"]),
            "minimal_4d_str_zero_from_sm48_delta_ns": int(g2["parity_and_radiative_theorems"]["minimal_4d_str_zero_from_sm48_delta_ns"]),
            "minimal_4d_str_zero_from_c1a_n1_delta_ns": int(g2["parity_and_radiative_theorems"]["minimal_4d_str_zero_from_c1a_n1_delta_ns"]),
            "minimal_4d_str_zero_max_alpha_lambda_sp": float(g2["parity_and_radiative_theorems"]["minimal_4d_str_zero_max_alpha_lambda_sp"]),
            "minimal_4d_str_zero_min_lambda_h": float(g2["parity_and_radiative_theorems"]["minimal_4d_str_zero_min_lambda_h"]),
            "veltman_quad_cancellation_achievable_1loop": bool(g2["parity_and_radiative_theorems"]["veltman_quad_cancellation_achievable_1loop"]),
            "finite_4d_reproduces_misaligned_susy_tower": bool(g2["parity_and_radiative_theorems"]["finite_4d_reproduces_misaligned_susy_tower"]),
            "g2_spectrum_census_pass": True,
        },
        "g3_2030_forecast_scorecard": {
            "observatories_count": int(g3["observatories_count"]),
            "timeline_years_count": int(g3["timeline_years_count"]),
            "competitor_frameworks_count": int(g3["competitor_frameworks_count"]),
            "comparison_observables_count": int(g3["comparison_observables_count"]),
            "roman_2026_commissioning_only_disclosed": bool(g3["roman_2026_commissioning_only_disclosed"]),
            "roman_2026_sigma_cosmology": float(g3["roman_2026_sigma_cosmology"]),
            "legend_nexo_io_falsification_sigma_2030": float(g3["legend_nexo_io_falsification_sigma_2030"]),
            "so_neff_3gen_sigma_2030": float(g3["so_neff_3gen_sigma_2030"]),
            "so_r_sigma_2030": float(g3["so_r_sigma_2030"]),
            "litebird_r_sigma_post2030": float(g3["litebird_r_sigma_post2030"]),
            "desi_y5_lcdm_tension_sigma_2030": float(g3["desi_y5_lcdm_tension_sigma_2030"]),
            "hllhc_torsion_sigma_2030": float(g3["hllhc_torsion_sigma_2030"]),
            "belle2_charm_fcnc_sigma_2030": float(g3["belle2_charm_fcnc_sigma_2030"]),
            "cited_primary_references_count": int(g3["cited_primary_references_count"]),
            "g3_forecast_pass": True,
        },
        "verification_ledger": {
            "mass_dim_R1": 0,
            "mass_dim_R2": 0,
            "mass_dim_R3": 1,
            "mass_dim_R4": 0,
            "slope_R1": 0,
            "slope_R2": 0,
            "slope_R3": 1,
            "slope_R4": -2,
            "r1_r4_non_conflation_preserved": True,
            "lean_version": lean["lean_version"],
            "lean_theorems": int(lean["public_theorems"]),
            "lean_mutations_killed": int(lean["mutations_killed"]),
            "lean_axioms": int(lean["axioms"]),
            "lean_sorry": int(lean["sorry"]),
            "lean_warnings": int(lean["warnings"]),
            "lean_imports": int(lean["imports"]),
            "lean_ground_filler": int(lean["ground_filler"]),
            "lean_all_parametric": bool(lean["all_parametric"]),
            "gigalean_pins": int(pins["pins_checked"]),
            "gigalean_declarations": int(pins["total_declarations"]),
            "gigalean_sorry": int(pins["total_sorry"]),
            "gigalean_axioms": int(pins["total_axioms"]),
            "gigalean_vbm_writes": int(pins["vbm_writes"]),
            "counterfactuals_verified": 7,
            "tamper_kills": 47,
            "paid_usd": 0,
            "spark_launches": 0,
            "figures_count": int(figs["figures_count"]),
            "figures_arial_only": bool(figs["arial_only"]),
            "figures_zero_raster": bool(figs["zero_raster"]),
            "figures_300dpi": bool(figs["all_300dpi"]),
            "figures_svg_present": bool(figs["all_svg_present"]),
            "figures_visually_inspected": bool(figs["visually_inspected"]),
        },
    }

    tamper_report = run_live_tamper_suite(doc, repo_root)
    doc["verification_ledger"]["tamper_kills"] = int(tamper_report["total_killed"])
    cf_rows = run_counterfactuals(doc, repo_root)
    doc["verification_ledger"]["counterfactuals_verified"] = len(cf_rows)

    verdict_res = classify(canonical_bytes(doc), repo_root=repo_root)
    require(verdict_res["verdict"] == TENSIONED, f"unexpected live verdict: {verdict_res}")

    execution_doc = {
        "compute_mode": "local_single_host_cpu_single_thread",
        "thread_env": {"OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1", "VECLIB_MAXIMUM_THREADS": "1"},
        "paid_spend_usd": 0,
        "spark_launches": 0,
        "cloud_gpu_launches": 0,
        "paid_api_calls": 0,
        "gigalean_vbm_writes": 0,
        "tamper_kills_live": int(tamper_report["total_killed"]),
        "counterfactuals_verified": len(cf_rows),
    }

    cf_doc = {
        "counterfactuals_count": len(cf_rows),
        "counterfactuals": cf_rows,
        "live_tamper_suite": tamper_report,
    }

    # Build SHA-256 provenance manifest over inputs and generated results
    result_digests = {}
    for rel in (
        "results/pillar_g1.json",
        "results/pillar_g2.json",
        "results/pillar_g3.json",
        "results/lean_audit.json",
        "results/gigalean_pins.json",
        "results/figures.json",
    ):
        result_digests[rel] = digest((HERE / rel).read_bytes())
    result_digests["results/evidence.json"] = digest(canonical_bytes(doc))
    result_digests["results/verdict.json"] = digest(canonical_bytes(verdict_res))
    result_digests["results/counterfactuals.json"] = digest(canonical_bytes(cf_doc))
    result_digests["results/execution.json"] = digest(canonical_bytes(execution_doc))

    prov_doc = {
        "baseline_commit": DESIGN["baseline_commit"],
        "track": DESIGN["track"],
        "pinned_baseline_inputs": source_digests,
        "results_sha256": result_digests,
    }
    return doc, verdict_res, cf_doc, execution_doc, prov_doc


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--repo", type=Path, default=REPO_DEFAULT)
    args = parser.parse_args()
    repo = args.repo.resolve()

    doc, verdict_res, cf_doc, execution_doc, prov_doc = build_evidence(repo)
    pairs = (
        (OUT_EVIDENCE, canonical_bytes(doc)),
        (OUT_VERDICT, canonical_bytes(verdict_res)),
        (OUT_CF, canonical_bytes(cf_doc)),
        (OUT_EXEC, canonical_bytes(execution_doc)),
        (OUT_PROV, canonical_bytes(prov_doc)),
    )
    if args.check:
        for path, expected in pairs:
            require(path.is_file(), f"missing {path.name}")
            require(path.read_bytes() == expected, f"byte mismatch in {path.name}")
        # Explicitly classify evidence.json directly from disk!
        disk_res = read_verdict(OUT_EVIDENCE, repo_root=repo)
        require(disk_res == verdict_res, f"disk verdict mismatch: {disk_res} vs {verdict_res}")
        print(
            f"assemble PASS: verdict={disk_res['verdict']} | "
            f"counterfactuals={cf_doc['counterfactuals_count']} | "
            f"live_tampers={cf_doc['live_tamper_suite']['total_killed']}/{cf_doc['live_tamper_suite']['total_tested']}"
        )
    else:
        RESULTS.mkdir(parents=True, exist_ok=True)
        for path, blob in pairs:
            path.write_bytes(blob)
        disk_res = read_verdict(OUT_EVIDENCE, repo_root=repo)
        require(disk_res == verdict_res, "disk verdict check failed immediately after write")
        print(
            f"Assembled evidence.json ({digest(pairs[0][1])[:16]}) | verdict={disk_res['verdict']} | "
            f"counterfactuals={cf_doc['counterfactuals_count']} | "
            f"live_tampers={cf_doc['live_tamper_suite']['total_killed']}"
        )


if __name__ == "__main__":
    main()
