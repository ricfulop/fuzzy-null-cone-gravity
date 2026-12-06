"""Task-0 (D00) pre-execution gate & anti-laundering test suite for Wave 25 Lane C2c.

Runs with 0 skipped tests in BOTH git worktrees and .git-less scratch mirrors.
"""

from __future__ import annotations

import copy
import hashlib
import json
import subprocess
from pathlib import Path
from typing import Any, Dict

import pytest

from verdict import (
    GateValidationError,
    REQUIRED_PROBES,
    VERDICT_INCOMPLETE_OR_FAILED,
    VERDICT_OBSTRUCTED_BOTH,
    VERDICT_OBSTRUCTED_DILATON_HESSIAN,
    VERDICT_OBSTRUCTED_SPECTRUM_PARITY,
    VERDICT_SURVIVES_CONDITIONAL,
    VERDICT_SYNTHETIC_ONLY,
    evaluate_from_result_files,
    evaluate_synthetic_control,
    evaluate_verdict,
    strict_json_loads,
)

LANE_DIR = Path(__file__).resolve().parent
GATE_PATH = LANE_DIR / "design_gate.json"
PROV_PATH = LANE_DIR / "provenance_record.json"
BANNED_TOKEN = chr(111) + chr(114) + chr(120)


def _load_gate() -> Dict[str, Any]:
    return strict_json_loads(GATE_PATH.read_text(encoding="utf-8"))


def _passing_physical_probes() -> Dict[str, Dict[str, Any]]:
    return {
        "P1_narain_spectrum_and_rigidity": {
            "probe_id": "P1_narain_spectrum_and_rigidity",
            "model_id": "BKK_Z3_L30_1603_08313",
            "control_classification": "physical",
            "claimed_grade": "VERIFIED_PASS",
            "narain_even_self_dual": True,
            "modular_3vl2_even": True,
            "bad_shift_control_rejected": True,
            "table1_rows_reconstructed": 48,
            "untwisted_rows": 12,
            "twisted_rows": 36,
            "twisted_degeneracy_D": 3,
            "net_chiral_generations": 3,
            "untwisted_geometric_moduli_count": 0,
            "nonstandard_neutral_marginal_currents": 0,
            "dfp_nonclass3_controls_verified": True,
        },
        "P2_gs_anomalies_and_ky_unification": {
            "probe_id": "P2_gs_anomalies_and_ky_unification",
            "model_id": "BKK_Z3_L30_1603_08313",
            "control_classification": "physical",
            "claimed_grade": "VERIFIED_PASS",
            "nonabelian_cubic_anomalies_zero": True,
            "gs_nonabelian_universality_exact": True,
            "gs_abelian_cubic_universality_exact": True,
            "gs_gravitational_universality_exact": True,
            "qy_qa_orthogonal_exact": True,
            "gs_delta_sq_exact": "5/12",
            "k_Y_exact": "5/3",
            "tree_sin2_theta_W_exact": "3/8",
            "hidden_su4_confined_electric_charges_integral": True,
            "k_Y_gauge_unification_compatible": True,
        },
        "P3_dflat_fflat_and_discrete_parity": {
            "probe_id": "P3_dflat_fflat_and_discrete_parity",
            "model_id": "BKK_Z3_L30_1603_08313",
            "control_classification": "physical",
            "claimed_grade": "PASS_CONDITIONAL",
            "abelian_dflat_fi_cancelled_exact": True,
            "nonabelian_su2_dflat_exact": True,
            "tree_superpotential_fflat_exact": True,
            "extra_continuous_u1_remaining": 0,
            "breaking_lattice_snf_invariants": [1, 1, 1, 1, 1, 1, 1, 1, 2],
            "surviving_sm_discrete_parity_order": 2,
            "dim4_proton_decay_forbidden": True,
            "c3_yukawa_mc_mt_caveat_logged": True,
        },
        "P4_holomorphic_masses_and_dilaton_racetrack": {
            "probe_id": "P4_holomorphic_masses_and_dilaton_racetrack",
            "model_id": "BKK_Z3_L30_1603_08313",
            "control_classification": "physical",
            "claimed_grade": "PASS_CONDITIONAL",
            "su3_2_mass_operators_holomorphically_allowed": True,
            "su4_mass_operators_holomorphically_allowed": True,
            "su3_1_mass_operators_holomorphically_allowed": True,
            "racetrack_stationary_point_certified": True,
            "dilaton_hessian_positive_definite": True,
            "certified_ReS_exact": "1",
            "flavor_decoupling_m_gt_lambda_ok": True,
            "weak_coupling_and_kahler_control_ok": True,
            "iss_metastable_uplift_controlled": True,
        },
        "P5_lean_formalization": {
            "probe_id": "P5_lean_formalization",
            "model_id": "BKK_Z3_L30_1603_08313",
            "control_classification": "physical",
            "claimed_grade": "VERIFIED_PASS",
            "theorem_count": 24,
            "live_mutations_killed": 10,
            "live_mutations_total": 10,
            "compiler_warnings": 0,
            "pure_init_zero_imports": True,
            "axioms_used": ["propext"],
        },
        "P6_repro_hygiene_and_handoff": {
            "probe_id": "P6_repro_hygiene_and_handoff",
            "model_id": "BKK_Z3_L30_1603_08313",
            "control_classification": "physical",
            "claimed_grade": "VERIFIED_PASS",
            "reproduce_check_passed": True,
            "all_jsons_strict_rfc8259": True,
            "zero_banned_tokens": True,
            "mirror_diff_exit_zero": True,
            "figure_arial_only_verified": True,
            "link3_full_pass_granted": False,
        },
    }


def test_01_gate_and_hygiene_strict_rfc8259_and_zero_banned_tokens() -> None:
    gate = _load_gate()
    assert gate["lane_id"] == "wave25_C2c_nonclass3_asym_orbifold"
    assert tuple(gate["allowed_probe_ids"]) == REQUIRED_PROBES
    assert gate["scope_and_disjointness"]["link3_full_pass_granted_ceiling"] is False
    for path in sorted(LANE_DIR.rglob("*")):
        if path.is_file():
            raw = path.read_bytes()
            for byte in raw:
                if byte < 32 and byte not in (9, 10, 13):
                    raise AssertionError(f"Forbidden C0 control byte {byte} in {path.name}")
            text = raw.decode("utf-8")
            assert BANNED_TOKEN not in text.lower(), f"Banned token in {path.name}"
            if path.suffix == ".json":
                strict_json_loads(text)


def test_02_provenance_and_quarantine_zero_skipped_in_git_and_mirror() -> None:
    gate = _load_gate()
    prov = strict_json_loads(PROV_PATH.read_text(encoding="utf-8"))
    pins = gate["upstream_pins"]
    assert prov["origin_main_commit"] == pins["origin_main_commit"]
    assert prov["required_ancestor_commit"] == pins["required_ancestor_commit"]
    assert prov["required_ancestor_is_ancestor_of_origin_main"] is True
    for q in pins["quarantined_commits"]:
        assert prov["quarantined_commits_checked"][q] is False

    # When inside a git repo, additionally live-check git ancestry; outside git,
    # the pinned provenance record still runs cleanly with 0 skipped tests.
    git_probe = subprocess.run(
        ["git", "-C", str(LANE_DIR), "rev-parse", "--is-inside-work-tree"],
        capture_output=True,
        text=True,
        check=False,
    )
    if git_probe.returncode == 0 and git_probe.stdout.strip() == "true":
        anc = subprocess.run(
            ["git", "-C", str(LANE_DIR), "merge-base", "--is-ancestor", pins["required_ancestor_commit"], "HEAD"],
            check=False,
        )
        assert anc.returncode == 0
        for q in pins["quarantined_commits"]:
            q_rc = subprocess.run(
                ["git", "-C", str(LANE_DIR), "merge-base", "--is-ancestor", q, "HEAD"],
                check=False,
            )
            assert q_rc.returncode != 0


def test_03_all_five_physical_verdicts_cleanly_reachable() -> None:
    gate = _load_gate()

    # 1. Conditional survival
    res1 = evaluate_verdict(_passing_physical_probes(), gate)
    assert res1["verdict"] == VERDICT_SURVIVES_CONDITIONAL
    assert res1["link3_full_pass_granted"] is False

    # 2. Spectrum/parity obstruction only (e.g. non-canonical k_Y or no discrete parity)
    p_sp = _passing_physical_probes()
    p_sp["P3_dflat_fflat_and_discrete_parity"]["surviving_sm_discrete_parity_order"] = 1
    p_sp["P3_dflat_fflat_and_discrete_parity"]["dim4_proton_decay_forbidden"] = False
    p_sp["P3_dflat_fflat_and_discrete_parity"]["claimed_grade"] = "OBSTRUCTED_SCOPED"
    p_sp["P3_dflat_fflat_and_discrete_parity"]["obstruction_code"] = "NO_DISCRETE_PARITY"
    p_sp["P3_dflat_fflat_and_discrete_parity"]["obstruction_witness_file"] = "results/p3_parity.json"
    res2 = evaluate_verdict(p_sp, gate)
    assert res2["verdict"] == VERDICT_OBSTRUCTED_SPECTRUM_PARITY
    assert res2["link3_full_pass_granted"] is False

    # 3. Dilaton/Hessian obstruction only (e.g. holomorphic mass protection or runaway)
    p_dil = _passing_physical_probes()
    p_dil["P4_holomorphic_masses_and_dilaton_racetrack"]["weak_coupling_and_kahler_control_ok"] = False
    p_dil["P4_holomorphic_masses_and_dilaton_racetrack"]["claimed_grade"] = "OBSTRUCTED_SCOPED"
    p_dil["P4_holomorphic_masses_and_dilaton_racetrack"]["obstruction_code"] = "KAHLER_CONTROL_FAIL"
    p_dil["P4_holomorphic_masses_and_dilaton_racetrack"]["obstruction_witness_file"] = "results/p4_dilaton.json"
    res3 = evaluate_verdict(p_dil, gate)
    assert res3["verdict"] == VERDICT_OBSTRUCTED_DILATON_HESSIAN

    # 4. Both C1 and C2/C4 obstructed
    p_both = copy.deepcopy(p_sp)
    p_both["P4_holomorphic_masses_and_dilaton_racetrack"] = copy.deepcopy(
        p_dil["P4_holomorphic_masses_and_dilaton_racetrack"]
    )
    res4 = evaluate_verdict(p_both, gate)
    assert res4["verdict"] == VERDICT_OBSTRUCTED_BOTH

    # 5. Consistency failure (e.g. bad shift control not rejected) -> INCOMPLETE/FAILED
    p_fail = _passing_physical_probes()
    p_fail["P1_narain_spectrum_and_rigidity"]["bad_shift_control_rejected"] = False
    p_fail["P1_narain_spectrum_and_rigidity"]["claimed_grade"] = "FAIL_CONSISTENCY"
    res5 = evaluate_verdict(p_fail, gate)
    assert res5["verdict"] == VERDICT_INCOMPLETE_OR_FAILED


def test_04_missing_fields_never_launder_to_obstructed() -> None:
    gate = _load_gate()
    p = _passing_physical_probes()
    del p["P3_dflat_fflat_and_discrete_parity"]["dim4_proton_decay_forbidden"]
    p["P3_dflat_fflat_and_discrete_parity"]["claimed_grade"] = "OBSTRUCTED_SCOPED"
    res = evaluate_verdict(p, gate)
    assert res["verdict"] == VERDICT_INCOMPLETE_OR_FAILED
    assert any("Missing required field" in e for e in res["errors"])


def test_05_strict_typing_and_unknown_probe_or_model_rejected() -> None:
    gate = _load_gate()

    # int 1 where strict bool required
    p_int = _passing_physical_probes()
    p_int["P1_narain_spectrum_and_rigidity"]["narain_even_self_dual"] = 1
    res_int = evaluate_verdict(p_int, gate)
    assert res_int["verdict"] == VERDICT_INCOMPLETE_OR_FAILED
    assert any("strict bool" in e for e in res_int["errors"])

    # bool True where strict int required
    p_bool = _passing_physical_probes()
    p_bool["P5_lean_formalization"]["theorem_count"] = True
    res_bool = evaluate_verdict(p_bool, gate)
    assert res_bool["verdict"] == VERDICT_INCOMPLETE_OR_FAILED
    assert any("strict int" in e for e in res_bool["errors"])

    # Unknown model_id rejected
    p_mod = _passing_physical_probes()
    p_mod["P1_narain_spectrum_and_rigidity"]["model_id"] = "UNKNOWN_FAMILY_Z"
    res_mod = evaluate_verdict(p_mod, gate)
    assert res_mod["verdict"] == VERDICT_INCOMPLETE_OR_FAILED

    # Unknown probe ID rejected
    p_extra = _passing_physical_probes()
    p_extra["P99_rogue"] = {"probe_id": "P99_rogue"}
    with pytest.raises(GateValidationError, match="Unknown probe IDs"):
        evaluate_verdict(p_extra, gate)

    # Attempting to claim link3_full_pass_granted=True is rejected
    p_over = _passing_physical_probes()
    p_over["P6_repro_hygiene_and_handoff"]["link3_full_pass_granted"] = True
    res_over = evaluate_verdict(p_over, gate)
    assert res_over["verdict"] == VERDICT_INCOMPLETE_OR_FAILED

    # Lean forbidden axiom (Classical.choice) rejected
    p_ax = _passing_physical_probes()
    p_ax["P5_lean_formalization"]["axioms_used"] = ["propext", "Classical.choice"]
    res_ax = evaluate_verdict(p_ax, gate)
    assert res_ax["verdict"] == VERDICT_INCOMPLETE_OR_FAILED


def test_06_synthetic_control_rejected_by_production_and_isolated() -> None:
    gate = _load_gate()
    p_syn = _passing_physical_probes()
    p_syn["P4_holomorphic_masses_and_dilaton_racetrack"]["control_classification"] = (
        "SYNTHETIC_PIPELINE_VERIFICATION_NOT_PHYSICAL_VACUUM"
    )
    prod = evaluate_verdict(p_syn, gate)
    assert prod["verdict"] == VERDICT_INCOMPLETE_OR_FAILED
    assert any("non-physical" in e for e in prod["errors"])

    ctrl = evaluate_synthetic_control(p_syn, gate)
    assert ctrl["verdict"] == VERDICT_SYNTHETIC_ONLY
    assert ctrl["synthetic_control_only"] is True
    assert ctrl["link3_full_pass_granted"] is False

    # Passing all-physical to synthetic helper fails loudly
    with pytest.raises(GateValidationError, match="non-physical"):
        evaluate_synthetic_control(_passing_physical_probes(), gate)


def test_07_manifest_digest_and_obstruction_witness_pin_kills_tamper(tmp_path: Path) -> None:
    probes = _passing_physical_probes()
    probes["P2_gs_anomalies_and_ky_unification"]["k_Y_exact"] = "11/3"
    probes["P2_gs_anomalies_and_ky_unification"]["tree_sin2_theta_W_exact"] = "3/14"
    probes["P2_gs_anomalies_and_ky_unification"]["k_Y_gauge_unification_compatible"] = False
    probes["P2_gs_anomalies_and_ky_unification"]["claimed_grade"] = "OBSTRUCTED_SCOPED"
    probes["P2_gs_anomalies_and_ky_unification"]["obstruction_code"] = "NONCANONICAL_KY"
    probes["P2_gs_anomalies_and_ky_unification"]["obstruction_witness_file"] = "results/p2_witness.json"

    res_dir = tmp_path / "results"
    res_dir.mkdir()
    witness_path = res_dir / "p2_witness.json"
    witness_bytes = json.dumps({"k_Y_exact": "11/3"}, sort_keys=True).encode("utf-8")
    witness_path.write_bytes(witness_bytes)

    manifest_probes: Dict[str, Dict[str, str]] = {}
    for pid, payload in probes.items():
        fpath = res_dir / f"{pid}.json"
        b = json.dumps(payload, indent=2, sort_keys=True).encode("utf-8")
        fpath.write_bytes(b)
        manifest_probes[pid] = {
            "file": f"results/{pid}.json",
            "sha256": hashlib.sha256(b).hexdigest(),
        }

    manifest_path = tmp_path / "manifest.json"
    manifest = {
        "probes": manifest_probes,
        "obstruction_witnesses": {
            "results/p2_witness.json": hashlib.sha256(witness_bytes).hexdigest(),
        },
    }
    manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True), encoding="utf-8")

    ok = evaluate_from_result_files(manifest_path, GATE_PATH)
    assert ok["verdict"] == VERDICT_OBSTRUCTED_SPECTRUM_PARITY

    # 1. Tamper 1 byte in obstruction witness -> caught immediately
    witness_path.write_bytes(witness_bytes + b" ")
    with pytest.raises(GateValidationError, match="SHA-256 mismatch on obstruction witness"):
        evaluate_from_result_files(manifest_path, GATE_PATH)
    witness_path.write_bytes(witness_bytes)

    # 2. Omit obstruction witness from manifest -> rejected
    manifest_no_w = copy.deepcopy(manifest)
    manifest_no_w["obstruction_witnesses"] = {}
    manifest_path.write_text(json.dumps(manifest_no_w, indent=2, sort_keys=True), encoding="utf-8")
    res_no_w = evaluate_from_result_files(manifest_path, GATE_PATH)
    assert res_no_w["verdict"] == VERDICT_INCOMPLETE_OR_FAILED
    assert any("not SHA-pinned in manifest" in e for e in res_no_w["errors"])
    manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True), encoding="utf-8")

    # 3. Tamper 1 byte in a probe file -> caught immediately
    target = res_dir / "P2_gs_anomalies_and_ky_unification.json"
    target.write_bytes(target.read_bytes() + b" ")
    with pytest.raises(GateValidationError, match="SHA-256 tamper"):
        evaluate_from_result_files(manifest_path, GATE_PATH)


def test_08_claimed_grade_lie_and_inconsistent_sin2_theta_w_rejected() -> None:
    gate = _load_gate()

    # Claiming VERIFIED_PASS when raw data is obstructed -> rejected
    p_lie = _passing_physical_probes()
    p_lie["P2_gs_anomalies_and_ky_unification"]["k_Y_gauge_unification_compatible"] = False
    p_lie["P2_gs_anomalies_and_ky_unification"]["claimed_grade"] = "VERIFIED_PASS"
    res_lie = evaluate_verdict(p_lie, gate)
    assert res_lie["verdict"] == VERDICT_INCOMPLETE_OR_FAILED

    # Inconsistent sin^2(theta_W) vs 1/(1+k_Y) -> FAIL_CONSISTENCY
    p_bad = _passing_physical_probes()
    p_bad["P2_gs_anomalies_and_ky_unification"]["k_Y_exact"] = "11/3"
    p_bad["P2_gs_anomalies_and_ky_unification"]["tree_sin2_theta_W_exact"] = "3/8"
    p_bad["P2_gs_anomalies_and_ky_unification"]["claimed_grade"] = "FAIL_CONSISTENCY"
    res_bad = evaluate_verdict(p_bad, gate)
    assert res_bad["verdict"] == VERDICT_INCOMPLETE_OR_FAILED

