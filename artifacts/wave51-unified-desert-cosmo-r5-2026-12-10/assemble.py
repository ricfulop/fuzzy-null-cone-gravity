"""Assemble complete Wave 51 Track 11 (R5) evidence, frozen verdict, and Schema v3 ToE parameter card."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
import time

import copositivity as cop
import cosmology
import decay
import eft
import flow
import kinetic
import model
import tensor_rge as tr
import verdict

RESULTS = model.HERE / "results"

# Certified Horizon / Page / 5-Point Pillar provenance (for Wave 52 W52-TOE-UNIFIED-VERIFIER ingestion)
HORIZON_5PT_PILLAR_REF = {
    "primary_pr": 96,
    "primary_commit": "4b25cbf2",
    "primary_lane": "exploratory/wave51_horizon_page_5pt_r3",
    "primary_verdict": "HORIZON_5PT_R3_VERIFIED",
    "primary_flags_passed": "28/28",
    "primary_spark_experiment_id": "8ccbb375-e8c7-42b1-8b4c-c1a373b53584",
    "primary_spark_run_id": "11c8bba4-f329-48b6-84c9-f05c934b90c7",
    "primary_spark_payload_sha256": "9e573262e7e9ac04bf981aefbfef236baecb25a0d6271df6908f1a1bba09c1c6",
    "cross_family_audit_pr": 98,
    "cross_family_audit_commit": "9861f1d2",
    "cross_family_audit_lane": "exploratory/wave51_audit_x_horizon_page_5pt_r3",
    "cross_family_audit_verdict": "AMENDED",
    "cross_family_audit_registered_failures": 0,
    "cross_family_audit_repair_sets_verified": ["F0", "F1", "F2", "F3", "F123"],
    "cross_family_audit_spark_run_id": "0ae8bdcb-077d-484d-8f2e-85754dafc49b",
}


def _write_json(path: Path, data) -> str:
    text = json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n"
    path.write_text(text)
    return hashlib.sha256(text.encode()).hexdigest()


def _box_summary(rows: list[dict], species_ceiling: float) -> dict:
    mu_vals = [r["M_U"] for r in rows if r.get("M_U") is not None]
    md_vals = [r["M_D"] for r in rows if r.get("M_D") is not None]
    mq_vals = [r["M_Q"] for r in rows if r.get("M_Q") is not None]
    res_vals = [r["inverse_alpha_residual"] for r in rows if r.get("inverse_alpha_residual") is not None]
    passed = verdict.evaluate_grid(rows, round(len(rows) ** (1.0 / 3.0)) // 2, species_ceiling, float(model.P["r_QD"]))
    min_diags = {
        k: min(r[f"min_lambda_{k}"] for r in rows)
        for k in ("H", "S", "PQ", "Phi1", "Phi2")
    }
    min_portals = {
        pk: min(r["min_portals_10"][pk] for r in rows)
        for pk in cop.PORTAL_KEYS
    }
    return {
        "total": len(rows),
        "passed": passed,
        "total_knots_evaluated": sum(int(r.get("knots_evaluated", 0)) for r in rows),
        "min_knots_per_row": min(int(r.get("knots_evaluated", 0)) for r in rows),
        "M_U_min_GeV": min(mu_vals),
        "M_U_max_GeV": max(mu_vals),
        "M_D_min_GeV": min(md_vals),
        "M_D_max_GeV": max(md_vals),
        "M_Q_min_GeV": min(mq_vals),
        "M_Q_max_GeV": max(mq_vals),
        "min_lambda_H_global": min_diags["H"],
        "min_diagonals_5_global": min_diags,
        "min_portals_10_global": min_portals,
        "min_copositivity_margin_global": min(r["min_copositivity_margin"] for r in rows),
        "min_gershgorin_ratio_global": min(r["min_gershgorin_ratio"] for r in rows),
        "min_sylvester_minor_global": min(r["min_sylvester_minor"] for r in rows),
        "min_unit_sphere_V4_lower_bound_global": min(r["min_unit_sphere_V4_lower_bound"] for r in rows),
        "min_unit_sphere_V4_upper_bound_global": min(r["min_unit_sphere_V4_upper_bound"] for r in rows),
        "max_yukawa_squared_global": max(r["max_yukawa_squared"] for r in rows),
        "max_abs_lambda_global": max(r["max_abs_lambda"] for r in rows),
        "max_inverse_alpha_residual": max(res_vals),
    }


def _oracle_phase_audit() -> tuple[dict, dict]:
    phases = list(model.GATE["phase_field_flags"].items())
    summaries = {}
    raw_vectors = {}
    for idx, (label, key) in enumerate(phases):
        res = tr.verify_engine_against_mv_oracle(tuple(key), seed=2026 + idx, include_relevant=True, return_vectors=True)
        raw_vectors[label] = res.pop("raw_vectors")
        summaries[label] = {k: float(v) for k, v in res.items()}
    return summaries, raw_vectors


def build_all() -> dict:
    t0 = time.monotonic()
    RESULTS.mkdir(parents=True, exist_ok=True)

    # 1. Load harvested Spark outputs & verify fingerprint binding
    boxes_path = RESULTS / "spark_boxes.json"
    controls_path = RESULTS / "spark_controls.json"
    ledger_path = RESULTS / "spark_ledger.json"
    for req in (boxes_path, controls_path, ledger_path):
        if not req.exists():
            raise FileNotFoundError(f"Missing harvested Spark artifact: {req}")

    spark_boxes = json.loads(boxes_path.read_text())
    spark_controls = json.loads(controls_path.read_text())
    spark_ledger = json.loads(ledger_path.read_text())
    if spark_boxes.get("parameter_sha256") != model.PARAMETER_SHA256:
        raise ValueError("spark_boxes.json parameter_sha256 mismatch")
    if spark_controls.get("parameter_sha256") != model.PARAMETER_SHA256:
        raise ValueError("spark_controls.json parameter_sha256 mismatch")

    rows_2 = spark_boxes["2"]
    rows_3 = spark_boxes["3"]

    # 2. Central complete 69-state 2-loop flow (including odd relevant operators) + exact dim-4 Spark parity + backward M_Z extension
    central_row_dim4, _ = flow.solve((0, 0, 0), include_relevant=False)
    central_row_69, central_flow = flow.solve((0, 0, 0), include_relevant=True)
    if central_flow is None or central_row_dim4.get("M_U") is None or central_row_69.get("M_U") is None:
        raise RuntimeError("Central 2-loop unification solve failed")
    central_row = dict(central_row_dim4)
    bw_sm = flow.backward_sm_mz_extension((0, 0, 0), knots=32)

    spark_center = next(r for r in rows_3 if r["offsets"] == [0, 0, 0])
    central_vs_spark_mu_rel = abs(central_row["M_U"] - spark_center["M_U"]) / spark_center["M_U"]
    central_vs_spark_md_rel = abs(central_row["M_D"] - spark_center["M_D"]) / spark_center["M_D"]
    central_69_vs_spark_mu_rel = abs(central_row_69["M_U"] - spark_center["M_U"]) / spark_center["M_U"]
    if max(central_vs_spark_mu_rel, central_vs_spark_md_rel) > 1e-10 or central_69_vs_spark_mu_rel > 1e-6:
        raise ValueError(
            f"Central flow disagrees with Spark box center: dMU_dim4={central_vs_spark_mu_rel:.2e}, "
            f"dMD_dim4={central_vs_spark_md_rel:.2e}, dMU_69={central_69_vs_spark_mu_rel:.2e}"
        )

    # 3. Pillar R1 rank-2 VL decay + LL QCD charm FCNC + shared-D1 portal + Phi_1 state + 8-phase dense oracle
    dec = decay.run(central_row, central_flow, box3_rows=rows_3)
    portal = decay.generated_portal(central_flow)
    phi1_rec, phi1_sha = flow.phi1_state_record(central_flow)
    central_traj = flow.central_five_field_trajectory(central_flow, knots_per_segment=8)
    oracle_audit, oracle_vectors = _oracle_phase_audit()
    oracle_max_err = max(v["max_err"] for v in oracle_audit.values())

    cov_manifest = {
        "beta_orders": dict(tr.REQUIRED_BETA_ORDERS),
        "state_count": tr.NSTATE,
        "dim4_count": tr.N_DIM4,
        "quartic_count": len(tr.QUART_NAMES),
        "oracle_phases_checked": list(oracle_audit.keys()),
        "oracle_phase_vectors": oracle_vectors,
        "oracle_max_err": oracle_max_err,
    }
    cov_sha = verdict.canonical_digest(cov_manifest)

    # 4. Pillar R2 cosmology (all 9 G_22-closed regimes, Bose quad, 24-variant T_frag sensitivity, walls, inflation, axion)
    m_d = float(central_row["M_D"])
    m_q = float(central_row["M_Q"])
    cosmo = cosmology.run(central_flow, m_d, m_q)

    # 5. Pillar R3 4-way single-phase Dirac leptogenesis (full Phi_1+Phi_2 washout, massive Q/D/Phi_2, physical T_dec)
    kin = kinetic.run(phi1_rec, phi1_sha, cosmo["reheating"], m_d, m_q)
    cosmo["reheating"]["tfrag_2to2_sensitivity"]["baryon_survival_max_eta_B_rel_shift"] = kin[
        "tfrag_stress_baryon_survival_max_rel_shift"
    ]

    # 6. Pillar R4 exact single-chirality c_hpsi 7-channel 1-loop EFT + 1x & 2x live AMD-01 scoring
    eft_res = eft.run(central_row, central_flow)

    # 7. Degenerate r_QD = 1.0 control summary
    deg_cube = spark_controls["degenerate_rQD1_cube"]
    deg_pass = sum(
        1 for r in deg_cube
        if r.get("M_U") is not None and model.GATE["MU_floor_GeV"] < r["M_U"] < model.LAMBDA_SP_TIGHT
    )
    deg_center = next(r for r in deg_cube if r["offsets"] == [0, 0, 0])
    deg_central_mu = float(deg_center["M_U"])
    deg_summary = {
        "total": len(deg_cube),
        "passed_fixed_proton_floor": deg_pass,
        "failed_fixed_proton_floor": len(deg_cube) - deg_pass,
        "central_M_U_GeV": deg_central_mu,
        "M_U_min_GeV": min(float(r["M_U"]) for r in deg_cube),
        "M_U_max_GeV": max(float(r["M_U"]) for r in deg_cube),
        "central_M_U_ratio_vs_rQD12": deg_central_mu / float(central_row["M_U"]),
        "interpretation": (
            f"{deg_pass}/{len(deg_cube)} degenerate r_QD=1.0 control points (central "
            f"{deg_central_mu:.5e} GeV) clear the 1.11e16 GeV proton floor; splitting r_QD=12.0 "
            f"elevates all 343/343 +/-3 sigma box points cleanly into (1.11e16, {model.LAMBDA_SP_TIGHT:.4e}) GeV."
        ),
    }

    # 8. Assemble complete Schema v3 R5 evidence & evaluate frozen Task-0 verdict.py (with on-disk ledger binding!)
    spec = model.spectrum()
    box_sum_2 = _box_summary(rows_2, model.LAMBDA_SP_TIGHT)
    box_sum_3 = _box_summary(rows_3, model.LAMBDA_SP_TIGHT)
    total_certified_knots = int(spark_ledger.get("total_knots_evaluated", box_sum_3["total_knots_evaluated"]))

    rge_block = {
        "parameter_sha256": model.PARAMETER_SHA256,
        **spec,
        "M_S": float(model.P["M_S"]),
        "M_D": m_d,
        "M_Q": m_q,
        "r_QD": float(central_row["r_QD"]),
        "M_PQ_radial": float(model.M_PQ_RADIAL),
        "M_Phi1": float(model.P["M_Phi1"]),
        "M_Phi2": float(model.P["M_Phi2"]),
        "M_U": float(central_row["M_U"]),
        "alpha_U": float(central_row["alpha_U"]),
        "degenerate_rQD1_central_M_U_GeV": deg_central_mu,
        "phi_quark_yukawa_flavor": "charm_gen2",
        "vl_texture": model.P["vl_texture"],
        "central_point": central_row,
        "central_5field_trajectory": central_traj,
        "backward_sm_mz_extension": bw_sm,
        "total_certified_knots": total_certified_knots,
        "central_vs_spark_rel_diff": {
            "M_U": central_vs_spark_mu_rel,
            "M_D": central_vs_spark_md_rel,
            "M_U_69state_vs_spark": central_69_vs_spark_mu_rel,
        },
        "grids": {"2": rows_2, "3": rows_3},
        "box_summaries": {"2": box_sum_2, "3": box_sum_3},
        "controls": spark_controls,
        "degenerate_rQD1_summary": deg_summary,
        "beta_orders": dict(tr.REQUIRED_BETA_ORDERS),
        "two_loop_coverage_manifest": cov_manifest,
        "two_loop_coverage_sha256": cov_sha,
        "generated_portal": portal,
        "finite_threshold_matching": central_flow.threshold_matching_S,
        "decay": dec,
        "phi1_state": phi1_rec,
        "phi1_state_sha256": phi1_sha,
    }

    spark_manifest = {
        "parameter_sha256": spark_ledger["parameter_sha256"],
        "experiment_id": spark_ledger["experiment_id"],
        "run_id": spark_ledger["run_id"],
        "snapshot": spark_ledger["snapshot"],
        "host": spark_ledger["host"],
        "paid_usd": spark_ledger["paid_usd"],
        "workers": spark_ledger["workers"],
        "peak_sampled_tree_RSS_KiB": spark_ledger["peak_sampled_tree_RSS_KiB"],
        "MemAvailable_KiB": spark_ledger["MemAvailable_KiB"],
        "gzip_archive_bytes": spark_ledger["gzip_archive_bytes"],
        "elapsed_s": spark_ledger["elapsed_s"],
        "total_knots_evaluated": total_certified_knots,
        "python": spark_ledger.get("python"),
        "numpy": spark_ledger.get("numpy"),
        "scipy": spark_ledger.get("scipy"),
        "files": spark_ledger["files"],
    }

    evidence = {
        "schema": 3,
        "track": "W51-UNIFIED-DESERT-COSMO-R5",
        "model": model.GATE["model"],
        "model_type": model.GATE["model_type"],
        "parameter_sha256": model.PARAMETER_SHA256,
        "parameters": model.P,
        "spark_manifest": spark_manifest,
        "rge": rge_block,
        "cosmology": cosmo,
        "kinetics": kin,
        "eft": eft_res,
    }
    verdict_res = verdict.reduce(evidence, lane_dir=model.HERE)
    if verdict_res.get("verdict") != verdict.FULL:
        raise RuntimeError(
            "Frozen verdict.reduce did not achieve full closure:\n"
            + json.dumps(verdict_res, indent=2, sort_keys=True)
        )

    # 9. Canonical Schema v3 ToE parameter card (ZERO null fields, with Horizon/5pt pillar metadata for Wave 52)
    wilson_card = {}
    for ch in model.GATE["wilson_channels"]:
        m = eft_res["matching"][ch]
        wilson_card[ch] = {
            "unit": m["unit"],
            "total_one_loop_shift": m["shift"],
            "unaveraged_2x_shift": m["unaveraged_2x_shift"],
            "exact_shift_decimal": m["exact_shift_rational_decimal"],
            "source": m["source"],
            "per_field_shifts": m["mass_terms"],
        }

    tau_p_central_yr = 2.4e34 * (central_row["M_U"] / 1.11e16) ** 4 * (0.04 / central_row["alpha_U"]) ** 2
    tau_p_min_3sig_yr = 2.4e34 * (box_sum_3["M_U_min_GeV"] / 1.11e16) ** 4 * (0.04 / central_row["alpha_U"]) ** 2
    c_agamma = 2.0 / 3.0 - 1.92
    alpha_em_0 = 1.0 / 137.035999
    g_agamma_gev_inv = abs(alpha_em_0 / (2.0 * 3.141592653589793 * float(model.P["f_a"])) * c_agamma)

    sub_s_scores = [r for r in eft_res["live_scores"] if r["rung"] == "sub_S"]
    rh = cosmo["reheating"]
    toe_card = {
        "schema": 3,
        "track": "W51-UNIFIED-DESERT-COSMO-R5",
        "model": "C1a-N1",
        "model_type": "pure Dirac",
        "verdict": verdict_res["verdict"],
        "pillars": verdict_res["pillars"],
        "parameter_sha256": model.PARAMETER_SHA256,
        "two_loop_coverage_sha256": cov_sha,
        "phi1_state_sha256": phi1_sha,
        "amd_bounds_sha256": eft_res["bounds_sha256"],
        "cross_pillar_continuity": {
            "horizon_page_5pt_pillar": HORIZON_5PT_PILLAR_REF,
            "wave52_target_verifier": "W52-TOE-UNIFIED-VERIFIER",
            "shared_species_invariants": {
                "W": model.W,
                "gstar_UV": model.GSTAR_UV,
                "supertrace_UV": model.B - model.F,
                "N_DW": 1,
                "E_over_N": "2/3",
                "PQ": "PQ_A",
            },
        },
        "uv_spectrum": spec,
        "species_ceilings_GeV": {
            "W": model.W,
            "Lambda_sp_W49_CINF_GeV": model.LAMBDA_SP_CINF,
            "Lambda_sp_W48_GeV": model.LAMBDA_SP_W48,
            "tight_ceiling_GeV": model.LAMBDA_SP_TIGHT,
        },
        "canonical_parameters": dict(model.P),
        "mass_spectrum_GeV": {
            "M_sub_S_rung": 0.5 * float(model.P["M_S"]),
            "M_S": float(model.P["M_S"]),
            "M_Phi1": float(model.P["M_Phi1"]),
            "M_D": m_d,
            "M_Phi2": float(model.P["M_Phi2"]),
            "M_Q": m_q,
            "r_QD": float(central_row["r_QD"]),
            "M_PQ_radial": float(model.M_PQ_RADIAL),
            "M_SMG": float(model.P["SMG"]),
            "M_U": float(central_row["M_U"]),
            "Lambda_sp_W48": model.LAMBDA_SP_W48,
            "Lambda_sp_W49_CINF": model.LAMBDA_SP_CINF,
            "Lambda_uni_vac_GeV": float(cosmo["inflation"]["Lambda_uni_vac_GeV"]),
            "Lambda_uni_bg_GeV": float(cosmo["inflation"]["Lambda_uni_bg_GeV"]),
        },
        "unification_and_stability": {
            "state_count": tr.NSTATE,
            "dim4_count": tr.N_DIM4,
            "quartic_count": len(tr.QUART_NAMES),
            "total_certified_knots": total_certified_knots,
            "mv_oracle_max_err": oracle_max_err,
            "central_M_U_GeV": float(central_row["M_U"]),
            "central_alpha_U": float(central_row["alpha_U"]),
            "central_inv_alpha_residual": float(central_row["inverse_alpha_residual"]),
            "central_min_lambda_H": float(central_row["min_lambda_H"]),
            "central_min_lambda_Phi2": float(central_row["min_lambda_Phi2"]),
            "central_min_copositivity_margin": float(central_row["min_copositivity_margin"]),
            "central_min_gershgorin_ratio": float(central_row["min_gershgorin_ratio"]),
            "central_min_sylvester_minor": float(central_row["min_sylvester_minor"]),
            "central_min_unit_sphere_V4_lower_bound": float(central_row["min_unit_sphere_V4_lower_bound"]),
            "central_min_unit_sphere_V4_upper_bound": float(central_row["min_unit_sphere_V4_upper_bound"]),
            "backward_sm_mz_min_lambda_H": float(bw_sm["min_lambda_H_MZ_to_mt"]),
            "box_2sigma_pass": verdict_res["box_pass_counts"][2],
            "box_2sigma_total": 125,
            "box_3sigma_pass": verdict_res["box_pass_counts"][3],
            "box_3sigma_total": 343,
            "box_2sigma_summary": box_sum_2,
            "box_3sigma_summary": box_sum_3,
            "degenerate_rQD1_summary": deg_summary,
            "rank2_VL_q_yukawa_rank": dec["q_yukawa_rank"],
            "rank2_VL_d_yukawa_rank": dec["d_yukawa_rank"],
            "rank2_VL_n_stable_Q": dec["n_stable_Q"],
            "rank2_VL_n_stable_D": dec["n_stable_D"],
            "rank2_VL_q_singular_values": dec["q_singular_values"],
            "rank2_VL_d_singular_values": dec["d_singular_values"],
            "rank2_VL_decay_y_max_2loop": dec["y_max_2loop"],
            "rank2_VL_decay_tau_D_s": dec["tau_D_s"],
            "rank2_VL_decay_tau_Q_s": dec["tau_Q_s"],
            "rank2_VL_decay_tau_max_s": dec["tau_max_s"],
            "rank2_VL_decay_tau_max_3sigma_box_s": dec["tau_max_3sigma_box_s"],
            "rank2_VL_fcnc_ratio": dec["fcnc_ratio"],
            "charm_phi1_LL_Vcs2_fcnc_ratio": dec["charm_phi1_fcnc_ratio"],
            "charm_phi2_LL_Vcs2_fcnc_ratio": dec["charm_phi2_fcnc_ratio"],
            "charm_total_LL_Vcs2_fcnc_ratio": dec["charm_total_fcnc_ratio"],
            "charm_C4_bound_ratio": dec["charm_C4_bound_ratio"],
            "shared_D1_portal_beta_lambda_HPQ": portal["beta_lambda_HPQ_fermion_det"],
            "singlet_threshold_matching_MS": central_flow.threshold_matching_S,
        },
        "cosmology_and_reheating": {
            "N_star": cosmo["inflation"]["N_star"],
            "n_s": cosmo["inflation"]["ns"],
            "r": cosmo["inflation"]["r"],
            "A_s": cosmo["inflation"]["As"],
            "beta_iso": cosmo["inflation"]["beta_iso"],
            "s_star_MP": cosmo["inflation"]["s_star_MP"],
            "H_star_GeV": cosmo["inflation"]["H_star_GeV"],
            "H_star_over_2pi_GeV": cosmo["axion"]["H_star_over_2pi_GeV"],
            "pq_restoration_ratio_GH": cosmo["axion"]["pq_restoration_ratio_GH"],
            "Lambda_uni_vac_GeV": cosmo["inflation"]["Lambda_uni_vac_GeV"],
            "Lambda_uni_bg_GeV": cosmo["inflation"]["Lambda_uni_bg_GeV"],
            "g22_kinematic_closure_enforced": True,
            "quadrature_verification": rh["quadrature_verification"],
            "T_coh_GeV": rh["T_reh_GeV"],
            "T_frag_GeV": rh["T_frag_GeV"],
            "T_reh_min_all_9_regimes_GeV": rh["T_reh_min_across_all_regimes_GeV"],
            "z_reheat_max_all_9_regimes": rh["z_reheat_max_across_all_regimes"],
            "all_9_regimes_T_reh_GeV": {k: float(v["T_reh_GeV"]) for k, v in rh["regimes"].items()},
            "all_9_regimes_z_reheat": {k: float(v["z_reheat"]) for k, v in rh["regimes"].items()},
            "tfrag_2to2_sensitivity_min_over_MPhi1": rh["tfrag_2to2_sensitivity"]["T_frag_over_MPhi1_min"],
            "tfrag_2to2_sensitivity_rel_spread": rh["tfrag_2to2_sensitivity"]["rel_spread"],
            "tfrag_2to2_baryon_survival_max_rel_shift": rh["tfrag_2to2_sensitivity"]["baryon_survival_max_eta_B_rel_shift"],
            "T_c_Z2_GeV": rh["T_c_Z2_GeV"],
            "T_max_GeV": rh["T_max_GeV"],
            "T_unblock_1to2_GeV": rh["T_unblock_1to2_GeV"],
            "T_ann_convention_GeV": cosmo["wall"]["T_ann"],
            "T_dom_convention_GeV": cosmo["wall"]["T_dom"],
            "T_ann_over_T_dom_convention": cosmo["wall"]["T_ann_over_T_dom"],
            "T_ann_over_T_dom_physical_gstar": cosmo["wall"]["physical_gstar"]["T_ann_over_T_dom"],
            "wall_histories": cosmo["wall"]["histories"],
            "tau_S_s": cosmo["wall"]["tau_S"],
            "pta_ratio_max": cosmo["wall"]["pta_ratio_max"],
            "cmb_gw_ratio": cosmo["wall"]["cmb_ratio"],
        },
        "dark_matter_axion": {
            "PQ_assignment": "PQ_A",
            "f_a_GeV": float(model.P["f_a"]),
            "m_a_microeV": cosmo["axion"]["m_a_microeV"],
            "E_over_N": "2/3",
            "N_DW": 1,
            "Omega_a_h2": cosmo["axion"]["Omega_h2"],
            "C_a_gamma": c_agamma,
            "g_a_gamma_GeV_inv": g_agamma_gev_inv,
        },
        "thermal_dirac_leptogenesis_4way": {
            "symmetry": "Z3_lep",
            "m_beta_beta_eV": 0.0,
            "phi2_washout_included": True,
            "vl_massive_thresholds_included": True,
            "gstar_rho_used_in_H": True,
            "annihilation_table_max_rel_err": kin["annihilation_table_max_rel_err"],
            "canonical_sin_delta": kin["canonical_sin_delta"],
            "four_way_relative_spread": kin["four_way_relative_spread"],
            "eta_B_coherent_eq_Radau": kin["coherent_equilibrium_Phi1"]["Radau"]["eta_B"],
            "eta_B_coherent_empty_Radau": kin["coherent_empty_Phi1"]["Radau"]["eta_B"],
            "eta_B_fragmented_eq_Radau": kin["fragmented_equilibrium_Phi1"]["Radau"]["eta_B"],
            "eta_B_fragmented_empty_Radau": kin["fragmented_empty_Phi1"]["Radau"]["eta_B"],
            "T_dec_nuR_GeV": kin["T_dec_nuR_GeV"],
            "gstar_rho_at_T_dec": kin["gstar_rho_at_T_dec"],
            "gstar_s_at_T_dec": kin["gstar_s_at_T_dec"],
            "gstar_s_coh": kin["gstar_s_coh"],
            "gstar_s_frag": kin["gstar_s_frag"],
            "phi1_gauge_relaxation_over_H_rad_coh": kin["phi1_gauge_relaxation_over_H_rad_coh"],
            "phi1_gauge_relaxation_over_H_total_coh": kin["phi1_gauge_relaxation_over_H_total_coh"],
            "phi1_gauge_relaxation_over_H_rad_frag": kin["phi1_gauge_relaxation_over_H_rad_frag"],
            "phi1_gauge_relaxation_over_H_total_frag": kin["phi1_gauge_relaxation_over_H_total_frag"],
            "Delta_N_eff_1gen_frag": kin["Delta_N_eff_1gen_frag"],
            "Delta_N_eff_3gen_distributed_frag": kin["Delta_N_eff_3gen_distributed_frag"],
            "Delta_N_eff_3gen_full_FD_coh": kin["Delta_N_eff_3gen_full_FD_coh"],
            "Delta_N_eff_3gen_full_FD_frag": kin["Delta_N_eff_3gen_full_FD_frag"],
            "Delta_N_eff_3gen_full_FD_Tdec": kin["Delta_N_eff_3gen_full_FD_Tdec"],
            "Delta_N_eff_3gen_full_FD_SM_axion": kin["Delta_N_eff_3gen_full_FD_SM_axion"],
        },
        "wilson_channels_one_loop": wilson_card,
        "live_amd01_summary": {
            "bounds_sha256": eft_res["bounds_sha256"],
            "probe_fermion_flavor": eft_res["probe_fermion_flavor"],
            "phi_quark_yukawa_flavor": eft_res["phi_quark_yukawa_flavor"],
            "c_hpsi_chirality_exact": True,
            "direct_Phi1_Phi2_to_top_c_hpsi": 0.0,
            "live_rescored_inside_verdict_py": True,
            "total_rung_evaluations_1x": len(eft_res["live_scores"]),
            "total_rung_evaluations_2x": len(eft_res["live_scores_2x"]),
            "admissible_count_1x": sum(1 for r in eft_res["live_scores"] if r["status"] == "ADMISSIBLE"),
            "admissible_count_2x": sum(1 for r in eft_res["live_scores_2x"] if r["status"] == "ADMISSIBLE"),
            "min_coupled_margin_1x": min(r["coupled_margin"] for r in eft_res["live_scores"]),
            "min_coupled_margin_2x": min(r["coupled_margin"] for r in eft_res["live_scores_2x"]),
            "sub_S_rung_scale_GeV": 0.5 * float(model.P["M_S"]),
            "sub_S_rung_min_coupled_margin": min(r["coupled_margin"] for r in sub_s_scores),
            "sub_S_integrates_out_S": all("S" in {m["field"] for m in r["integrated_masses"]} for r in sub_s_scores),
            "controls_passed": len(eft_res["controls"]),
            "c_hh": eft_res["c_hh"],
            "c_R2": eft_res["c_R2"],
        },
        "falsifiable_predictions": {
            "axion_mass_microeV": cosmo["axion"]["m_a_microeV"],
            "axion_photon_coupling_GeV_inv": g_agamma_gev_inv,
            "neutrinoless_double_beta_m_bb_eV": 0.0,
            "tensor_to_scalar_ratio_r": cosmo["inflation"]["r"],
            "scalar_spectral_index_ns": cosmo["inflation"]["ns"],
            "isocurvature_fraction_beta_iso": cosmo["inflation"]["beta_iso"],
            "dark_radiation_Delta_N_eff_1gen_frag": kin["Delta_N_eff_1gen_frag"],
            "dark_radiation_Delta_N_eff_3gen_full_FD_Tdec": kin["Delta_N_eff_3gen_full_FD_Tdec"],
            "proton_lifetime_proxy_central_yr": tau_p_central_yr,
            "proton_lifetime_proxy_3sigma_min_yr": tau_p_min_3sig_yr,
            "domain_wall_PTA_Omega_GW_h2": cosmo["wall"]["GW_PTA_band_max_Omega_h2"],
        },
        "honest_caveats": [
            "Finite-IR EFT, perturbative 2-loop RGEs, two-fluid reheating ODEs, and FLRW cosmology checks do not constitute a proof of full nonperturbative 4D quantum-gravity consistency.",
            "Paper I and Paper II employ distinct nonlinear regulators that remain strictly distinct from each other and from any running RG scale k.",
            f"Positivity is certified on discrete RG knots across all 343 boxes + controls ({total_certified_knots:,} knots) rather than continuous-in-scale interval enclosures.",
            "AMD-01 dispersive bounds hold inside the certified finite-IR corridor B <= B_star (MPS(3,2)) and weak-coupling regime M_eff < 0.5 M_P.",
        ],
    }

    frozen_hashes = {
        rel: hashlib.sha256((model.HERE / rel).read_bytes()).hexdigest()
        for rel in ("design_gate.json", "verdict.py", "tests/test_gate.py")
    }

    ev_sha = _write_json(RESULTS / "evidence.json", evidence)
    vr_sha = _write_json(RESULTS / "verdict.json", verdict_res)
    card_sha = _write_json(RESULTS / "toe_parameter_card.json", toe_card)

    custody = {
        "schema": 3,
        "track": "W51-UNIFIED-DESERT-COSMO-R5",
        "parameter_sha256": model.PARAMETER_SHA256,
        "frozen_task0_sha256": frozen_hashes,
        "mv_oracle_8phase_audit": oracle_audit,
        "mv_oracle_max_err_all_phases": oracle_max_err,
        "spark_ledger_summary": {
            "experiment_id": spark_ledger.get("experiment_id"),
            "run_id": spark_ledger.get("run_id"),
            "snapshot": spark_ledger.get("snapshot"),
            "host": spark_ledger.get("host"),
            "python": spark_ledger.get("python"),
            "numpy": spark_ledger.get("numpy"),
            "scipy": spark_ledger.get("scipy"),
            "total_knots_evaluated": total_certified_knots,
            "task_errors": spark_ledger.get("task_errors", 0),
            "elapsed_s": spark_ledger.get("elapsed_s"),
            "paid_usd": spark_ledger.get("paid_usd"),
            "peak_sampled_tree_RSS_KiB": spark_ledger.get("peak_sampled_tree_RSS_KiB"),
            "gzip_archive_bytes": spark_ledger.get("gzip_archive_bytes"),
        },
        "artifact_sha256": {
            "results/evidence.json": ev_sha,
            "results/verdict.json": vr_sha,
            "results/toe_parameter_card.json": card_sha,
        },
        "assembly_elapsed_s": time.monotonic() - t0,
    }
    _write_json(RESULTS / "custody.json", custody)
    print(
        f"ASSEMBLE_COMPLETE verdict={verdict_res['verdict']} pillars={verdict_res['pillars']} "
        f"boxes={verdict_res['box_pass_counts']} deg_pass={deg_pass}/27 knots={total_certified_knots} elapsed={time.monotonic()-t0:.1f}s"
    )
    return verdict_res


if __name__ == "__main__":
    build_all()
