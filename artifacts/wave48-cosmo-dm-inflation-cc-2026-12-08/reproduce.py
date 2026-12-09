"""Portable deterministic replay, Spark hash audit, verdict assembly, and figure checker.

NEVER launches SSH or remote compute runs. Verifies archived DGX Spark ledger and
SHA-256 digests, independently replays anchor physics calculations locally (including
full Pillar M3 19-decade vacuum-energy budget, live W26-1R2 gate + AMD-01 acceptance +
5 negative controls, exact 2-field Mukhanov-Sasaki benchmark, and M1 axion/singlet/BBN
anchors), assembles results/verdict.json through unchanged verdict.py, and renders or
byte-checks all three Arial-only PDF + 300 dpi PNG figures.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import sys
from pathlib import Path
from typing import Any

for _env in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_env] = "1"

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from cosmo_rge import load_w47_baselines, repo_root  # noqa: E402
from pillar_m1 import (  # noqa: E402
    compute_ndw_catalog,
    singlet_sigma_v_mol,
    solve_axion_ode_exact,
    solve_singlet_boltzmann,
)
from pillar_m2 import (  # noqa: E402
    EXPECTED_BOUNDS_SHA256,
    TwoFieldInflationModel,
    load_w26_1r2_gate,
    run_w261r2_negative_controls,
    score_inflation_point_w261r2,
)
from pillar_m3 import run_pillar_m3  # noqa: E402
from verdict import (  # noqa: E402
    ARCH_REQUIREMENTS,
    CANDIDATE_FAMILIES,
    DESIGN,
    GLOBAL_REQUIREMENTS,
    verdict,
)

RESULTS_DIR = HERE / "results"


def normalized(value: Any) -> Any:
    if isinstance(value, dict):
        return {k: normalized(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [normalized(v) for v in value]
    if isinstance(value, bool):
        return value
    if isinstance(value, float):
        if not math.isfinite(value):
            raise ValueError(f"Non-finite float encountered: {value}")
        return float(f"{value:.11g}")
    return value


def verify_spark_archive() -> tuple[dict[str, Any], dict[str, Any], dict[str, Any], dict[str, Any], dict[str, Any]]:
    """Verify archived Spark ledger provenance and SHA-256 digests of all four Spark JSON files."""
    ledger = json.loads((RESULTS_DIR / "spark_ledger.json").read_text(encoding="utf-8"))
    th = DESIGN["thresholds"]
    assert ledger["host"] == th["spark_expected_host"], f"Unexpected host: {ledger['host']}"
    assert ledger["arch"] == th["spark_expected_arch"], f"Unexpected arch: {ledger['arch']}"
    assert float(ledger["paid_usd"]) <= float(th["spark_max_paid_usd"])
    assert ledger["summary_complete"] is True
    assert ledger["grid_counts"]["dm_grid_points"] >= int(th["spark_min_dm_grid_points"])
    assert ledger["grid_counts"]["inflation_grid_points"] >= int(th["spark_min_inflation_grid_points"])

    loaded: dict[str, Any] = {}
    for fname, expected_sha in ledger["file_sha256"].items():
        path = RESULTS_DIR / fname
        raw = path.read_bytes()
        actual = hashlib.sha256(raw).hexdigest()
        if actual != expected_sha:
            raise RuntimeError(f"Archived Spark SHA-256 mismatch for {fname}: {actual} vs {expected_sha}")
        loaded[fname] = json.loads(raw.decode("utf-8"))
    return ledger, loaded["m1_spark.json"], loaded["m2_spark.json"], loaded["m3_spark.json"], loaded["spark_summary.json"]


def local_independent_replay(
    w47: dict[str, Any],
    m1_spark: dict[str, Any],
    m2_spark: dict[str, Any],
    m3_spark: dict[str, Any],
) -> dict[str, Any]:
    """Independently replay core anchors locally (no SSH) and cross-check against Spark outputs."""
    # 1) Verify AMD-01 acceptance JSON and live W26-1R2 gate + 5 negative controls
    acc_path = repo_root() / DESIGN["pinned_readonly_sources"]["w43_amd01_acceptance"]
    amd01_verified = False
    if acc_path.is_file():
        acc = json.loads(acc_path.read_text(encoding="utf-8"))
        amd01_verified = bool(
            acc.get("status") == "ACCEPTED"
            and acc.get("accepted_verdict") == "PATCH_VERIFIED"
            and acc.get("bounds_sha256") == EXPECTED_BOUNDS_SHA256
        )
    gate, bounds, gate_sha = load_w26_1r2_gate()
    assert bounds["sha256"] == EXPECTED_BOUNDS_SHA256
    neg_local = run_w261r2_negative_controls(gate, bounds, w47["clean_uv_baselines"]["mech_b_sm48_pole_free"])

    # Live replay of C1a-N1 singlet-valley safe benchmark on W26-1R2 at M_U (strict c_hh=c_R2=0)
    n1_u = w47["C1a_N1"]
    lHS_safe = math.sqrt(4.0 * 5.0e-7 * 0.05)
    w26_local = score_inflation_point_w261r2(
        gate, bounds, w47["clean_uv_baselines"], "C1a_N1", n1_u["M_U_GeV"], n1_u["alpha_U"], lHS_safe
    )
    w26_spark_cm = m2_spark["architectures"]["C1a_N1_unbroken_Z3lep"]["benchmarks"]["singlet_valley_unitarity_safe"][
        "w261r2_live_at_min_Luni_MU"
    ]["by_uv_baseline"]["mech_b_sm48_pole_free"]["min_coupled_margin"]
    w26_local_cm = w26_local["by_uv_baseline"]["mech_b_sm48_pole_free"]["min_coupled_margin"]
    w26_rel_diff = abs(w26_local_cm / w26_spark_cm - 1.0)

    # 2) M1 local anchors: N_DW exact catalog, DOP853 axion anchor, singlet Goldstone check + 1e7 check
    ndw_local = compute_ndw_catalog(w47["C1a_N1"]["M_VL_GeV"], w47["C1a_N2"]["M_VL_GeV"])
    assert ndw_local["ndw1_viable_ids"] == m1_spark["ndw_catalog"]["ndw1_viable_ids"]
    ax_val = m1_spark["axion_misalignment"]["dop853_validation"][0]
    ax_local = solve_axion_ode_exact(ax_val["f_a_GeV"], ax_val["theta_i"])
    ax_rel_diff = abs(ax_local["omega_a_h2"] / ax_val["dop853_omega_h2"] - 1.0)
    s_1e7_local = solve_singlet_boltzmann(1.0e7, 0.0894427191, exact_radau=True)
    s_1e7_rel_diff = abs(
        s_1e7_local["omega_S_h2"] / m1_spark["singlet_boltzmann"]["w47_S_1e7_comparison"]["if_Z2_symmetric_thermal_omega_h2"] - 1.0
    )
    sv_num = singlet_sigma_v_mol(4.0 * (1e5 ** 2) * 1.0001, 1e5, 0.1)
    sv_gs = (0.1 ** 2) / (16.0 * math.pi * (1e5 ** 2))
    gs_rel_err = abs(sv_num / sv_gs - 1.0)

    # 3) M2 local anchor: replay C1a-N1 singlet_valley_unitarity_safe Mukhanov-Sasaki at N_* = 55
    from cosmo_rge import evolve_architecture
    b_sp = m2_spark["architectures"]["C1a_N1_unbroken_Z3lep"]["benchmarks"]["singlet_valley_unitarity_safe"]
    ev_loc = evolve_architecture("C1a_N1", n1_u["M_VL_GeV"], lambda_s=5.0e-7, delta_lH=0.05, top_sigma=0, rtol=1e-10)
    mod_loc = TwoFieldInflationModel(b_sp["xi_H"], b_sp["xi_S"], ev_loc["eval_at_mu"], prescription="einstein")
    bg_loc = mod_loc.solve_background(0.5 * math.pi)
    assert bg_loc["success"]
    ms_loc = mod_loc.solve_mukhanov_sasaki_exact(bg_loc, 55.0)
    ms_sp = b_sp["observables_by_Nstar"]["55"]["mukhanov_sasaki"]
    ms_ns_diff = abs(ms_loc["n_s_ms"] - ms_sp["n_s_ms"])
    ms_r_rel = abs(ms_loc["r_ms"] / ms_sp["r_ms"] - 1.0)

    # 4) M3 full local replay (takes ~0.2s) and exact agreement check vs Spark m3_spark.json
    m3_local = run_pillar_m3(w47)
    m3_str0_match = bool(
        m3_local["C1a_N1_w47_lS0p04"]["Str_M0_uv"] == m3_spark["C1a_N1_w47_lS0p04"]["Str_M0_uv"] == -130
        and m3_local["C1a_N2_w47_lS0p04"]["Str_M0_uv"] == m3_spark["C1a_N2_w47_lS0p04"]["Str_M0_uv"] == -136
    )
    m3_desert_rel = abs(
        m3_local["C1a_N1_w47_lS0p04"]["totals"]["modeled_desert_total_over_rho_Lambda"]
        / m3_spark["C1a_N1_w47_lS0p04"]["totals"]["modeled_desert_total_over_rho_Lambda"]
        - 1.0
    )

    all_match = bool(
        neg_local["all_negative_controls_rejected"]
        and w26_local["all_baselines_admissible_dual_units"]
        and w26_rel_diff < 1e-11
        and ax_rel_diff < 1e-4
        and s_1e7_rel_diff < 1e-4
        and gs_rel_err < 1e-3
        and ms_ns_diff < 1e-4
        and ms_r_rel < 1e-3
        and m3_str0_match
        and m3_desert_rel < 1e-9
        and m3_local["rg_invariance_2loop_qcd_check"]["ln_cancellation_exact"]
    )
    return {
        "amd01_acceptance_verified": amd01_verified,
        "gate_source_sha256": gate_sha,
        "bounds_sha256": bounds["sha256"],
        "negative_controls_5of5_rejected": neg_local["all_negative_controls_rejected"],
        "w26_coupled_margin_local_vs_spark_rel_diff": w26_rel_diff,
        "axion_anchor_local_vs_spark_rel_diff": ax_rel_diff,
        "singlet_1e7_local_vs_spark_rel_diff": s_1e7_rel_diff,
        "singlet_goldstone_rel_err": gs_rel_err,
        "mukhanov_sasaki_ns_local_vs_spark_diff": ms_ns_diff,
        "mukhanov_sasaki_r_local_vs_spark_rel_diff": ms_r_rel,
        "m3_str0_exact_match": m3_str0_match,
        "m3_desert_total_local_vs_spark_rel_diff": m3_desert_rel,
        "m3_2loop_rg_invariance_verified": m3_local["rg_invariance_2loop_qcd_check"]["ln_cancellation_exact"],
        "all_local_replay_checks_passed": all_match,
    }


def assemble_verdict() -> tuple[dict[str, Any], dict[str, Any], dict[str, Any], dict[str, Any]]:
    """Verify Spark archive, run local replay, verify Lean record, and compute frozen verdict."""
    w47 = load_w47_baselines()
    ledger, m1, m2, m3, spark_summary = verify_spark_archive()
    replay = local_independent_replay(w47, m1, m2, m3)

    lean_status = json.loads((RESULTS_DIR / "lean_status.json").read_text(encoding="utf-8"))
    lean_ok = bool(
        lean_status["version"] == "4.36.0"
        and lean_status["theorems"] == 20
        and lean_status["import_statements"] == 0
        and lean_status["sorry"] == 0
        and lean_status["warnings"] == 0
        and lean_status["all_mutations_rejected"] is True
        and lean_status["mutations_killed"] == lean_status["mutations_total"] == 20
    )

    th = DESIGN["thresholds"]
    candidates: dict[str, dict[str, bool]] = {}
    for fam, short in (("C1a_N1_unbroken_Z3lep", "C1a_N1"), ("C1a_N2_broken_Z3lep_flavon", "C1a_N2")):
        m1_f = m1["arch_flags"][fam]
        m2_arch = m2["architectures"][fam]
        m3_w47 = m3[f"{short}_w47_lS0p04"]
        m3_inf = m3[f"{short}_inflation_corridor_lS5e_7"]

        b_safe = m2_arch["benchmarks"]["singlet_valley_unitarity_safe"]
        o55 = b_safe["observables_by_Nstar"]["55"]
        ms55 = o55["mukhanov_sasaki"]
        sr55 = o55["slow_roll"]

        m2_planck = bool(
            abs(ms55["A_s_ms"] / th["planck_As_target"] - 1.0) <= th["planck_As_rel_tol"]
            and th["planck_ns_min"] <= ms55["n_s_ms"] <= th["planck_ns_max"]
            and ms55["r_ms"] < th["bicep_keck_r_max"]
            and sr55["H_inf_GeV"] < sr55["Lambda_uni_GeV"]
            and b_safe["rge_2sigma_stable_perturbative"]
            and m2_arch["dense_scan"]["singlet_planck_pass_count"] > 0
        )
        m2_species_w26 = bool(
            m2_planck
            and b_safe["Lambda_uni_GeV"] >= m2_arch["ceiling_100p5_GeV"]
            and b_safe["Lambda_uni_GeV"] >= m2_arch["M_U_GeV"]
            and b_safe["w261r2_all_admissible"]
            and m2["negative_controls"]["all_negative_controls_rejected"]
            and m2_arch["dense_scan"]["singlet_species_unitarity_pass_count"] > 0
        )
        m3_cancel = bool(
            (m3_w47["Str_M0_uv"] == 0 and m3_w47["totals"]["modeled_desert_total_over_rho_Lambda"] <= th["cc_untuned_max_ratio"])
            or (m3_inf["Str_M0_uv"] == 0 and m3_inf["totals"]["modeled_desert_total_over_rho_Lambda"] <= th["cc_untuned_max_ratio"])
        )

        candidates[fam] = {
            "m1_dm_dw_isocurvature_viable": bool(m1_f["m1_dm_dw_isocurvature_viable"]),
            "m1_vl_2qd_bbn_fcnc_stability_safe": bool(m1_f["m1_vl_2qd_bbn_fcnc_stability_safe"]),
            "m2_inflation_planck_bk_viable": m2_planck,
            "m2_inflation_species_unitarity_and_w261r2_admissible": m2_species_w26,
            "m3_cc_structural_cancellation_found": m3_cancel,
        }
    assert set(candidates) == CANDIDATE_FAMILIES
    for row in candidates.values():
        assert set(row) == ARCH_REQUIREMENTS

    cc_obstruction = bool(
        m3["C1a_N1_w47_lS0p04"]["Str_M0_uv"] != 0
        and m3["C1a_N2_w47_lS0p04"]["Str_M0_uv"] != 0
        and m3["C1a_N1_w47_lS0p04"]["totals"]["modeled_desert_rad_over_rho_Lambda"] > th["cc_obstruction_min_ratio"]
        and m3["C1a_N2_w47_lS0p04"]["totals"]["modeled_desert_rad_over_rho_Lambda"] > th["cc_obstruction_min_ratio"]
        and m3["rg_invariance_2loop_qcd_check"]["ln_cancellation_exact"]
    )

    global_checks = {
        "m1_ndw_and_dm_sweep_completed": bool(
            m1["grid_counts"]["total_dm_grid_points"] >= th["spark_min_dm_grid_points"]
            and len(m1["ndw_catalog"]["assignments"]) == 8
            and m1["axion_misalignment"]["max_rk4_vs_dop853_rel_err"] < 1e-2
        ),
        "m2_inflation_sweep_and_controls_verified": bool(
            m2["grid_counts"]["total_inflation_grid_points"] >= th["spark_min_inflation_grid_points"]
            and m2["negative_controls"]["all_negative_controls_rejected"]
            and m2["gate_provenance"]["bounds_sha256"] == EXPECTED_BOUNDS_SHA256
            and m2["gate_provenance"]["strict_c_hh_zero"] is True
            and m2["gate_provenance"]["strict_c_R2_zero"] is True
        ),
        "m3_cc_19decade_budget_and_supertraces_computed": bool(
            len(m3["C1a_N1_w47_lS0p04"]["rungs"]) == 6
            and len(m3["C1a_N2_w47_lS0p04"]["rungs"]) == 9
            and m3["rg_invariance_2loop_qcd_check"]["ln_cancellation_exact"]
        ),
        "spark_provenance_verified": bool(
            ledger["host"] == th["spark_expected_host"]
            and ledger["arch"] == th["spark_expected_arch"]
            and ledger["paid_usd"] == 0.0
            and ledger["summary_complete"] is True
        ),
        "lean_certificate_and_reproducibility_verified": bool(lean_ok and replay["all_local_replay_checks_passed"]),
    }
    assert set(global_checks) == GLOBAL_REQUIREMENTS

    controls_resolved = bool(
        replay["all_local_replay_checks_passed"]
        and m2["negative_controls"]["all_negative_controls_rejected"]
        and lean_ok
        and ledger["summary_complete"]
    )

    frozen_verdict = verdict(candidates, global_checks, cc_obstruction, False, controls_resolved)

    verdict_doc = {
        "track": "W48-COSMO-DM-INFLATION-CC",
        "baseline_main_sha": DESIGN["baseline"],
        "verdict": frozen_verdict,
        "candidates": candidates,
        "global_checks": global_checks,
        "cc_obstruction_certified": cc_obstruction,
        "exact_global_nogo_proven": False,
        "controls_resolved": controls_resolved,
        "spark_provenance": {
            "host": ledger["host"],
            "arch": ledger["arch"],
            "exp_id": ledger["exp_id"],
            "run_id": ledger["run_id"],
            "spark_snapshot_commit": ledger["spark_snapshot_commit"],
            "wall_s": ledger["wall_s"],
            "peak_rss_mb": ledger["peak_rss_mb"],
            "paid_usd": ledger["paid_usd"],
            "grid_counts": ledger["grid_counts"],
            "file_sha256": ledger["file_sha256"],
        },
        "local_replay_verification": replay,
        "lean_summary": {
            "version": lean_status["version"],
            "theorems": lean_status["theorems"],
            "import_statements": lean_status["import_statements"],
            "sorry": lean_status["sorry"],
            "warnings": lean_status["warnings"],
            "mutations_killed": lean_status["mutations_killed"],
            "mutations_total": lean_status["mutations_total"],
        },
        "gigalean_readonly_crosscheck": {
            "read_only_only": True,
            "repo": "leanprover-community/physlib",
            "path": "Physlib/Particles/StandardModel/AnomalyCancellation/Basic.lean",
            "head_sha": "a710980296f52359659be8abd30a2b1b3b254713",
            "decl_count": 27,
            "sorry_count": 0,
            "axiom_count": 0,
        },
        "headline_metrics": {
            "C1a_N1": {
                "N_DW_viable_assignments": m1["ndw_catalog"]["ndw1_viable_ids"],
                "post_inf_fa_pure_misalignment_GeV": m1["axion_misalignment"]["post_inf_fa_xi1_GeV"],
                "vl_safe_yukawa_decades": m1["vl_2qd_bbn_decay"]["C1a_N1"]["safe_yukawa_window_decades"],
                "singlet_safe_xi_S": m2["architectures"]["C1a_N1_unbroken_Z3lep"]["benchmarks"]["singlet_valley_unitarity_safe"]["xi_S"],
                "singlet_safe_Lambda_uni_GeV": m2["architectures"]["C1a_N1_unbroken_Z3lep"]["benchmarks"]["singlet_valley_unitarity_safe"]["Lambda_uni_GeV"],
                "species_ceiling_100p5_GeV": m2["architectures"]["C1a_N1_unbroken_Z3lep"]["ceiling_100p5_GeV"],
                "ms_N55_As": m2["architectures"]["C1a_N1_unbroken_Z3lep"]["benchmarks"]["singlet_valley_unitarity_safe"]["observables_by_Nstar"]["55"]["mukhanov_sasaki"]["A_s_ms"],
                "ms_N55_ns": m2["architectures"]["C1a_N1_unbroken_Z3lep"]["benchmarks"]["singlet_valley_unitarity_safe"]["observables_by_Nstar"]["55"]["mukhanov_sasaki"]["n_s_ms"],
                "ms_N55_r": m2["architectures"]["C1a_N1_unbroken_Z3lep"]["benchmarks"]["singlet_valley_unitarity_safe"]["observables_by_Nstar"]["55"]["mukhanov_sasaki"]["r_ms"],
                "higgs_only_Lambda_uni_GeV": m2["architectures"]["C1a_N1_unbroken_Z3lep"]["benchmarks"]["higgs_only_w47"]["Lambda_uni_GeV"],
                "Str_M0_uv": m3["C1a_N1_w47_lS0p04"]["Str_M0_uv"],
                "cc_modeled_desert_tuning_digits": m3["C1a_N1_w47_lS0p04"]["totals"]["modeled_desert_tuning_digits"],
                "cc_MU_tuning_digits": m3["C1a_N1_w47_lS0p04"]["totals"]["uv_MU_tuning_digits"],
                "cc_species_tuning_digits": m3["C1a_N1_w47_lS0p04"]["totals"]["uv_species_tuning_digits"],
            },
            "C1a_N2": {
                "N_DW_viable_assignments": m1["ndw_catalog"]["ndw1_viable_ids"],
                "post_inf_fa_pure_misalignment_GeV": m1["axion_misalignment"]["post_inf_fa_xi1_GeV"],
                "vl_safe_yukawa_decades": m1["vl_2qd_bbn_decay"]["C1a_N2"]["safe_yukawa_window_decades"],
                "singlet_safe_xi_S": m2["architectures"]["C1a_N2_broken_Z3lep_flavon"]["benchmarks"]["singlet_valley_unitarity_safe"]["xi_S"],
                "singlet_safe_Lambda_uni_GeV": m2["architectures"]["C1a_N2_broken_Z3lep_flavon"]["benchmarks"]["singlet_valley_unitarity_safe"]["Lambda_uni_GeV"],
                "species_ceiling_100p5_GeV": m2["architectures"]["C1a_N2_broken_Z3lep_flavon"]["ceiling_100p5_GeV"],
                "ms_N55_As": m2["architectures"]["C1a_N2_broken_Z3lep_flavon"]["benchmarks"]["singlet_valley_unitarity_safe"]["observables_by_Nstar"]["55"]["mukhanov_sasaki"]["A_s_ms"],
                "ms_N55_ns": m2["architectures"]["C1a_N2_broken_Z3lep_flavon"]["benchmarks"]["singlet_valley_unitarity_safe"]["observables_by_Nstar"]["55"]["mukhanov_sasaki"]["n_s_ms"],
                "ms_N55_r": m2["architectures"]["C1a_N2_broken_Z3lep_flavon"]["benchmarks"]["singlet_valley_unitarity_safe"]["observables_by_Nstar"]["55"]["mukhanov_sasaki"]["r_ms"],
                "higgs_only_Lambda_uni_GeV": m2["architectures"]["C1a_N2_broken_Z3lep_flavon"]["benchmarks"]["higgs_only_w47"]["Lambda_uni_GeV"],
                "Str_M0_uv": m3["C1a_N2_w47_lS0p04"]["Str_M0_uv"],
                "cc_modeled_desert_tuning_digits": m3["C1a_N2_w47_lS0p04"]["totals"]["modeled_desert_tuning_digits"],
                "cc_MU_tuning_digits": m3["C1a_N2_w47_lS0p04"]["totals"]["uv_MU_tuning_digits"],
                "cc_species_tuning_digits": m3["C1a_N2_w47_lS0p04"]["totals"]["uv_species_tuning_digits"],
            },
        },
        "honest_scope_invariants": {
            "full_4d_qg_consistency_claimed": False,
            "paper_regulators_equated": False,
            "cc_cancellation_fabricated": False,
            "spark_relaunch_performed_by_reproduce": False,
        },
    }
    return verdict_doc, m1, m2, m3


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Verify committed verdict.json and figures byte-for-byte")
    parser.add_argument("--numerics-only", action="store_true", help="Skip figure generation/checks")
    args = parser.parse_args()

    verdict_doc, m1, m2, m3 = assemble_verdict()
    encoded = (json.dumps(normalized(verdict_doc), sort_keys=True, indent=2, allow_nan=False) + "\n").encode("utf-8")

    def _compare_or_write(path: Path, data: bytes) -> None:
        if args.check:
            if not path.is_file() or path.read_bytes() != data:
                raise SystemExit(f"Reproduction byte mismatch: {path.relative_to(HERE)}")
        else:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(data)

    _compare_or_write(RESULTS_DIR / "verdict.json", encoded)
    if not args.numerics_only:
        from make_figures import render_all
        for rel, content in render_all(m1, m2, m3).items():
            _compare_or_write(HERE / rel, content)
    print(verdict_doc["verdict"])


if __name__ == "__main__":
    main()
