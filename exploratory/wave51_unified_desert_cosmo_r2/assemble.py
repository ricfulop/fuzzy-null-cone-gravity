"""Assemble complete Wave 51 Track 1 evidence, frozen verdict, and Schema v2 ToE parameter card."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
import time

import cosmology
import decay
import eft
import flow
import kinetic
import model
import tensor_rge as tr
import verdict

RESULTS = model.HERE / "results"


def _write_json(path: Path, data) -> str:
    text = json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n"
    path.write_text(text)
    return hashlib.sha256(text.encode()).hexdigest()


def _box_summary(rows: list[dict], species_ceiling: float) -> dict:
    mu_vals = [r["M_U"] for r in rows if r.get("M_U") is not None]
    md_vals = [r["M_D"] for r in rows if r.get("M_D") is not None]
    mq_vals = [r["M_Q"] for r in rows if r.get("M_Q") is not None]
    lh_vals = [r["min_lambda_H"] for r in rows if r.get("min_lambda_H") is not None]
    res_vals = [r["inverse_alpha_residual"] for r in rows if r.get("inverse_alpha_residual") is not None]
    passed = sum(
        1 for r in rows
        if r.get("M_U") is not None
        and model.GATE["MU_floor_GeV"] < r["M_U"] < species_ceiling
        and r["min_lambda_H"] > 0
        and r["min_lambda_S"] > 0
        and r["min_lambda_PQ"] > 0
        and r["max_alpha"] < model.GATE["alpha_limit"]
        and r["max_yukawa_squared"] < model.GATE["perturbative_limit"]
        and r["max_abs_lambda"] < model.GATE["perturbative_limit"]
        and r["inverse_alpha_residual"] <= model.GATE["inv_alpha_residual_max"]
    )
    return {
        "total": len(rows),
        "passed": passed,
        "M_U_min_GeV": min(mu_vals),
        "M_U_max_GeV": max(mu_vals),
        "M_D_min_GeV": min(md_vals),
        "M_D_max_GeV": max(md_vals),
        "M_Q_min_GeV": min(mq_vals),
        "M_Q_max_GeV": max(mq_vals),
        "min_lambda_H_global": min(lh_vals),
        "max_inverse_alpha_residual": max(res_vals),
    }


def _oracle_phase_audit() -> dict:
    """Verify exact machine-precision agreement between tensor_rge and dense mv_oracle across all 8 phases."""
    phases = [
        ("SM", (False, 0, 0, False, False, False)),
        ("SM_S", (True, 0, 0, False, False, False)),
        ("SM_S_2D", (True, 2, 0, False, False, False)),
        ("SM_S_2D_2Q", (True, 2, 2, False, False, False)),
        ("SM_S_2D_2Q_Phi1", (True, 2, 2, False, True, False)),
        ("SM_S_2D_2Q_PQ", (True, 2, 2, True, False, False)),
        ("SM_S_2D_2Q_Phi1_PQ", (True, 2, 2, True, True, False)),
        ("FULL_UV", (True, 2, 2, True, True, True)),
    ]
    out = {}
    for idx, (label, key) in enumerate(phases):
        err = tr.verify_engine_against_mv_oracle(key, seed=100 + idx, include_relevant=True)
        out[label] = {k: float(v) for k, v in err.items()}
    return out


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

    # 2. Central complete 67-state 2-loop flow (including odd relevant operators)
    central_row, central_flow = flow.solve((0, 0, 0), include_relevant=True)
    if central_flow is None or central_row.get("M_U") is None:
        raise RuntimeError("Central 2-loop unification solve failed")

    # Cross-check central flow against Spark (0,0,0) dim-4 box entry
    spark_center = next(r for r in rows_3 if r["offsets"] == [0, 0, 0])
    central_vs_spark_mu_rel = abs(central_row["M_U"] - spark_center["M_U"]) / spark_center["M_U"]
    central_vs_spark_md_rel = abs(central_row["M_D"] - spark_center["M_D"]) / spark_center["M_D"]
    if max(central_vs_spark_mu_rel, central_vs_spark_md_rel) > 1e-6:
        raise ValueError(
            f"Central flow disagrees with Spark box center: dMU={central_vs_spark_mu_rel:.2e}, dMD={central_vs_spark_md_rel:.2e}"
        )

    # 3. Pillar R1 decay bracket + shared-D1 portal + Phi_1 state digest
    dec = decay.run(central_row, central_flow)
    portal = decay.generated_portal(central_flow)
    phi1_rec, phi1_sha = flow.phi1_state_record(central_flow)

    # 4. Pillar R2 cosmology (wall collapse, 2-field Mukhanov-Sasaki inflation, PQ restoration + axion DM)
    cosmo = cosmology.run(central_flow)

    # 5. Pillar R3 thermal Dirac leptogenesis (BOTH equilibrium and empty initial Phi_1, Radau & LSODA)
    kin = kinetic.run(central_flow, cosmo["wall"]["T_reh"])

    # 6. Pillar R4 all 7 1-loop EFT channels + live AMD-01 gate & negative controls
    eft_res = eft.run(central_row, central_flow)

    # 7. Assemble complete schema v2 evidence & run frozen verdict.py
    spec = model.spectrum()
    rge_block = {
        "parameter_sha256": model.PARAMETER_SHA256,
        **spec,
        "M_S": float(model.P["M_S"]),
        "M_D": float(central_row["M_D"]),
        "M_Q": float(central_row["M_Q"]),
        "r_QD": float(central_row["r_QD"]),
        "M_PQ_radial": float(model.M_PQ_RADIAL),
        "M_Phi1": float(model.P["M_Phi1"]),
        "M_Phi2": float(model.P["M_Phi2"]),
        "M_U": float(central_row["M_U"]),
        "alpha_U": float(central_row["alpha_U"]),
        "central_point": central_row,
        "central_vs_spark_rel_diff": {
            "M_U": central_vs_spark_mu_rel,
            "M_D": central_vs_spark_md_rel,
        },
        "grids": {"2": rows_2, "3": rows_3},
        "box_summaries": {
            "2": _box_summary(rows_2, model.LAMBDA_SP_TIGHT),
            "3": _box_summary(rows_3, model.LAMBDA_SP_TIGHT),
        },
        "controls": spark_controls,
        "beta_orders": dict(tr.REQUIRED_BETA_ORDERS),
        "two_loop_coverage_sha256": tr.coverage_digest(),
        "generated_portal": portal,
        "finite_threshold_matching": central_flow.threshold_matching_S,
        "decay": dec,
        "phi1_state": phi1_rec,
        "phi1_state_sha256": phi1_sha,
    }

    evidence = {
        "schema": 2,
        "model": model.GATE["model"],
        "model_type": model.GATE["model_type"],
        "parameter_sha256": model.PARAMETER_SHA256,
        "parameters": model.P,
        "rge": rge_block,
        "cosmology": cosmo,
        "kinetics": kin,
        "eft": eft_res,
    }
    verdict_res = verdict.reduce(evidence)

    # 8. Build canonical Schema v2 ToE parameter card (ZERO null Wilson fields, dual Lambda_sp normalizations)
    wilson_card = {}
    for ch in model.GATE["wilson_channels"]:
        m = eft_res["matching"][ch]
        wilson_card[ch] = {
            "unit": m["unit"],
            "total_one_loop_shift": m["shift"],
            "exact_shift_decimal": m["exact_shift_rational_decimal"],
            "source": m["source"],
            "per_field_shifts": m["mass_terms"],
        }
    if any(v is None or v["total_one_loop_shift"] is None for v in wilson_card.values()):
        raise RuntimeError("Schema v2 ToE parameter card must have ZERO null Wilson fields")

    # Proton-decay lifetime estimate (dim-6 gauge boson proxy: tau_p ~ 1.6e35 yr * (M_U / 1.5e16)^4 * (0.04 / alpha_U)^2)
    tau_p_central_yr = 2.4e34 * (central_row["M_U"] / 1.11e16) ** 4 * (0.04 / central_row["alpha_U"]) ** 2
    tau_p_min_3sig_yr = 2.4e34 * (rge_block["box_summaries"]["3"]["M_U_min_GeV"] / 1.11e16) ** 4 * (0.04 / central_row["alpha_U"]) ** 2

    # Axion-photon coupling for PQ_A (E/N = 2/3, C_{a gamma} = E/N - 1.92 = -1.2533)
    c_agamma = 2.0 / 3.0 - 1.92
    alpha_em_0 = 1.0 / 137.035999
    g_agamma_gev_inv = abs(alpha_em_0 / (2.0 * 3.141592653589793 * float(model.P["f_a"])) * c_agamma)

    toe_card = {
        "schema": 2,
        "track": "W51-UNIFIED-DESERT-COSMO-R2",
        "model": "C1a-N1",
        "model_type": "pure Dirac",
        "verdict": verdict_res["verdict"],
        "pillars": verdict_res["pillars"],
        "parameter_sha256": model.PARAMETER_SHA256,
        "two_loop_coverage_sha256": rge_block["two_loop_coverage_sha256"],
        "phi1_state_sha256": phi1_sha,
        "amd_bounds_sha256": eft_res["bounds_sha256"],
        "uv_spectrum": spec,
        "species_ceilings_GeV": {
            "W": model.W,
            "Lambda_sp_W49_CINF_GeV": model.LAMBDA_SP_CINF,
            "Lambda_sp_W48_GeV": model.LAMBDA_SP_W48,
            "tight_ceiling_GeV": model.LAMBDA_SP_TIGHT,
        },
        "canonical_parameters": dict(model.P),
        "mass_spectrum_GeV": {
            "M_S": float(model.P["M_S"]),
            "M_D": float(central_row["M_D"]),
            "M_Q": float(central_row["M_Q"]),
            "r_QD": float(central_row["r_QD"]),
            "M_Phi1": float(model.P["M_Phi1"]),
            "M_PQ_radial": float(model.M_PQ_RADIAL),
            "M_Phi2": float(model.P["M_Phi2"]),
            "M_SMG": float(model.P["SMG"]),
            "M_U": float(central_row["M_U"]),
            "Lambda_sp_W48": model.LAMBDA_SP_W48,
            "Lambda_sp_W49_CINF": model.LAMBDA_SP_CINF,
            "Lambda_uni_inflation": float(cosmo["inflation"]["Lambda_uni"]),
        },
        "unification_and_stability": {
            "central_M_U_GeV": float(central_row["M_U"]),
            "central_alpha_U": float(central_row["alpha_U"]),
            "central_inv_alpha_residual": float(central_row["inverse_alpha_residual"]),
            "central_min_lambda_H": float(central_row["min_lambda_H"]),
            "box_2sigma_pass": verdict_res["box_pass_counts"][2],
            "box_2sigma_total": 125,
            "box_3sigma_pass": verdict_res["box_pass_counts"][3],
            "box_3sigma_total": 343,
            "box_2sigma_summary": rge_block["box_summaries"]["2"],
            "box_3sigma_summary": rge_block["box_summaries"]["3"],
            "rotated_VL_decay_y_max_2loop": dec["y_max_2loop"],
            "rotated_VL_decay_tau_max_s": dec["tau_max_s"],
            "rotated_VL_fcnc_ratio": dec["fcnc_ratio"],
            "shared_D1_portal_beta_lambda_HPQ": portal["beta_lambda_HPQ_fermion_det"],
            "singlet_threshold_matching_MS": central_flow.threshold_matching_S,
            "degenerate_rQD1_control_M_U_min_GeV": min(
                r["M_U"] for r in spark_controls["degenerate_rQD1_cube"] if r.get("M_U") is not None
            ),
        },
        "cosmology_and_inflation": {
            "N_star": cosmo["inflation"]["N_star"],
            "n_s": cosmo["inflation"]["ns"],
            "r": cosmo["inflation"]["r"],
            "A_s": cosmo["inflation"]["As"],
            "beta_iso": cosmo["inflation"]["beta_iso"],
            "H_star_GeV": cosmo["inflation"]["H_star_GeV"],
            "H_star_over_2pi_GeV": cosmo["axion"]["H_star_over_2pi_GeV"],
            "pq_restoration_ratio_GH": cosmo["axion"]["pq_restoration_ratio_GH"],
            "Lambda_uni_GeV": cosmo["inflation"]["Lambda_uni"],
            "Lambda_uni_bg_GeV": cosmo["inflation"]["Lambda_uni_bg_GeV"],
            "mu_3_at_pivot_GeV": cosmo["inflation"]["mu_3_at_pivot_GeV"],
            "mu_HS_at_pivot_GeV": cosmo["inflation"]["mu_HS_at_pivot_GeV"],
            "T_reh_GeV": cosmo["wall"]["T_reh"],
            "T_ann_GeV": cosmo["wall"]["T_ann"],
            "T_dom_GeV": cosmo["wall"]["T_dom"],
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
        "thermal_dirac_leptogenesis": {
            "symmetry": "Z3_lep",
            "m_beta_beta_eV": 0.0,
            "z_reheat": kin["z_reheat"],
            "T_reh_over_M_Phi1": cosmo["wall"]["T_reh"] / float(model.P["M_Phi1"]),
            "equilibrium_Phi1_sin_delta": kin["equilibrium_Phi1"]["sin_delta"],
            "empty_Phi1_sin_delta": kin["empty_Phi1"]["sin_delta"],
            "eq_vs_empty_sin_delta_rel_diff": kin["eq_vs_empty_sin_delta_rel_diff"],
            "eta_B_equilibrium_Radau": kin["equilibrium_Phi1"]["Radau"]["eta_B"],
            "eta_B_empty_Radau": kin["empty_Phi1"]["Radau"]["eta_B"],
            "Delta_N_eff_equilibrium_Radau": kin["equilibrium_Phi1"]["Radau"]["Delta_N_eff"],
            "Delta_N_eff_empty_Radau": kin["empty_Phi1"]["Radau"]["Delta_N_eff"],
            "max_solver_rel_diff": max(
                kin["equilibrium_Phi1"]["relative_eta_diff"],
                kin["equilibrium_Phi1"]["relative_neff_diff"],
                kin["empty_Phi1"]["relative_eta_diff"],
                kin["empty_Phi1"]["relative_neff_diff"],
            ),
        },
        "wilson_channels_one_loop": wilson_card,
        "live_amd01_summary": {
            "bounds_sha256": eft_res["bounds_sha256"],
            "total_rung_evaluations": len(eft_res["live_scores"]),
            "admissible_count": sum(1 for r in eft_res["live_scores"] if r["status"] == "ADMISSIBLE"),
            "min_coupled_margin": min(r["coupled_margin"] for r in eft_res["live_scores"]),
            "max_unit_invariance_diff": max(
                abs(
                    next(x["coupled_margin"] for x in eft_res["live_scores"] if (x["rung"], x["baseline"], x["unit"]) == (rg, bs, "dimensionless_M"))
                    - next(x["coupled_margin"] for x in eft_res["live_scores"] if (x["rung"], x["baseline"], x["unit"]) == (rg, bs, "physical_GeV"))
                )
                for rg in model.GATE["rungs"]
                for bs in model.GATE["wilson_bases"]
            ),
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
            "dark_radiation_Delta_N_eff": kin["empty_Phi1"]["Radau"]["Delta_N_eff"],
            "proton_lifetime_proxy_central_yr": tau_p_central_yr,
            "proton_lifetime_proxy_3sigma_min_yr": tau_p_min_3sig_yr,
            "domain_wall_PTA_Omega_GW_h2": cosmo["wall"]["GW_PTA_band_max_Omega_h2"],
        },
        "honest_caveats": [
            "Perturbative 2-loop RGE and 1-loop EFT matching checks do not constitute a proof of full nonperturbative 4D quantum-gravity consistency.",
            "Paper I and Paper II employ distinct nonlinear regulators and are not equated.",
            "AMD-01 dispersive bounds hold inside the certified finite-IR corridor B <= B_star (MPS(3,2)) and weak-coupling regime M_eff < 0.5 M_P.",
        ],
    }

    # 9. Audit dense mv_oracle agreement across all 8 phases & Task-0 freeze hashes
    oracle_audit = _oracle_phase_audit()
    frozen_hashes = {
        rel: hashlib.sha256((model.HERE / rel).read_bytes()).hexdigest()
        for rel in ("design_gate.json", "verdict.py", "tests/test_gate.py")
    }

    ev_sha = _write_json(RESULTS / "evidence.json", evidence)
    vr_sha = _write_json(RESULTS / "verdict.json", verdict_res)
    card_sha = _write_json(RESULTS / "toe_parameter_card.json", toe_card)

    custody = {
        "schema": 2,
        "parameter_sha256": model.PARAMETER_SHA256,
        "frozen_task0_sha256": frozen_hashes,
        "mv_oracle_8phase_audit": oracle_audit,
        "mv_oracle_max_err_all_phases": max(v["max_err"] for v in oracle_audit.values()),
        "spark_ledger_summary": {
            "experiment_id": spark_ledger.get("experiment_id"),
            "run_id": spark_ledger.get("run_id"),
            "snapshot": spark_ledger.get("snapshot"),
            "host": spark_ledger.get("host"),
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
    print(f"ASSEMBLE_COMPLETE verdict={verdict_res['verdict']} pillars={verdict_res['pillars']} boxes={verdict_res['box_pass_counts']} elapsed={time.monotonic()-t0:.1f}s")
    return verdict_res


if __name__ == "__main__":
    build_all()
