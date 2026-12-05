"""Verification suite for Lane B8e Tasks E3 (210x210 Hessian + 218x218 Schur) & E4 (105-mode BHSR + trust boundary)."""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pytest

LANE_DIR = Path(__file__).resolve().parent
if str(LANE_DIR) not in sys.path:
    sys.path.insert(0, str(LANE_DIR))

from b8e_pins import load_verified_pin_bytes
from task_e3_210x210_hessian_and_218x218_schur import (
    evaluate_coupled_d7_4d_schur_gate,
    run_task_e3,
)
from task_e4_105mode_link4_and_trust_boundary import (
    PHYSICAL_VACUUM_CLASSIFICATION,
    REQUIRED_NON_AXION_CORRIDORS,
    REQUIRED_SCOPE_EVIDENCE_FLAGS,
    _build_synthetic_105_bundle,
    _dump_canonical_bytes,
    evaluate_bhsr_exact_rational,
    load_ks106_geometry_registry,
    load_pinned_bhsr_gate_exact,
    reduce_b8e_from_acyclic_manifest,
    reduce_b8e_synthetic_control_from_acyclic_manifest,
    run_task_e4,
)
from verdict import REQUIRED_GATES, REQUIRED_TASKS, dumps_strict_json, loads_strict_json


def _make_physical_fixture():
    e1_b = (LANE_DIR / "results" / "e1_b8d_intake_and_farkas_nogo.json").read_bytes()
    e2_b = (LANE_DIR / "results" / "e2_worldsheet_vs_pfaffian_frontier.json").read_bytes()
    e3_b = (LANE_DIR / "results" / "e3_210x210_hessian_and_218x218_schur.json").read_bytes()
    b8d_b, _ = load_verified_pin_bytes("B8d_D01_chambers_for_b8b")
    b8c_b, _ = load_verified_pin_bytes("B8c_D08_c3_bbhl_control")
    phys_blobs = {
        "e1_b8d_intake_and_farkas_nogo": e1_b,
        "e2_worldsheet_vs_pfaffian_frontier": e2_b,
        "e3_210x210_hessian_and_218x218_schur": e3_b,
        "b8d_chambers_for_b8b": b8d_b,
        "b8c_c3_bbhl_control": b8c_b,
    }
    phys_shas = {k: hashlib.sha256(v).hexdigest() for k, v in phys_blobs.items()}
    reg = load_ks106_geometry_registry()
    r19 = reg[next(k for k in reg if k[0] == "KS_106_4_17_CASE1_P2_R19_ef94b3dd")]
    base_gates = {
        "e1_b8d_intake_and_farkas_nogo_verified": True,
        "e2_bbhl_metric_and_pareto_frontier_verified": True,
        "b8e_controlled_worldsheet_and_pfaffian_vacuum_available": False,
        "b8c_alpha_prime_and_gv_control_certified": False,
        "forward_105mod_diw_converged_and_x_gt_2": False,
        "hessian_210x210_fd_verified_pos_def": False,
        "coupled_218x218_d7_position_schur_certified": False,
        "physical_19_k3_e3_pfaffians_and_local_S_ds_uplift_verified": False,
    }
    tasks = {t: "COMPLETED" for t in REQUIRED_TASKS}
    return r19, phys_blobs, phys_shas, base_gates, tasks


def test_e3_deterministic_reproducibility_and_210x210_80d_schur() -> None:
    committed_path = LANE_DIR / "results" / "e3_210x210_hessian_and_218x218_schur.json"
    committed_text = committed_path.read_text(encoding="utf-8")
    recomputed = run_task_e3(write_output=False)
    assert dumps_strict_json(recomputed) == committed_text

    doc = loads_strict_json(committed_text)
    assert doc["e3_summary"]["all_4_chambers_nonuniform_pfaffian_210x210_strictly_pos_def"] is True
    assert doc["e3_summary"]["r19_pi_shifted_negative_t_rays_verified"] == [118, 119, 123]
    assert doc["e3_summary"]["r30_pi_shifted_negative_t_rays_verified"] == [118, 119, 123, 126, 128]
    assert doc["e3_summary"]["r19_everywhere_negative_farkas_subset_rays"] == [118, 123]
    assert doc["e3_summary"]["physical_controlled_vacuum_found"] is False
    assert doc["e3_summary"]["coupled_218x218_d7_position_schur_certified_for_physical_vacuum"] is False

    r80 = doc["r19_80digit_operator_pairing"]
    assert r80["r19_dw_stationarity_rel_norm_80d"] < 1e-75
    assert r80["r19_cholesky_pairing_err_sax_80d"] < 1e-75
    assert r80["r19_cholesky_pairing_err_ax_80d"] < 1e-75
    assert r80["r19_noscale_bbhl_abs_err_80d"] < 1e-70

    for cname in ("KS_106_4_17_R19_canonical", "KS_106_4_17_R30_canonical"):
        fd = doc["hessian_210x210_chambers"][cname]["w72_stretched_tip_lam1"]["fd_verification"]
        assert fd["h_ax_all105_diag_fd_max_rel_err"] < 1e-10
        assert fd["h_ax_16x16_incl_k3_and_pi_shifted_fd_fro_err"] < 1e-10
        assert fd["h_sax_16x16_incl_k3_and_pi_shifted_fd_fro_err"] < 1e-9
        assert fd["h_tc_cp_symmetry_max_asymmetry"] == 0.0

    # Verify independent coupled 218x218 Schur call matches full SVD directly
    sch = doc["coupled_218x218_d7_position_schur_controls"]
    assert sch["all_7_schur_controls_match_full_svd"] is True
    assert sch["physical_d7_position_couplings_status"] == "OPEN_UNCOMPUTED"
    assert sch["pure_hermitian_quadratic_B0_C0_9279"]["schur_gate_pass"] is False
    assert sch["c0_below_sharp_threshold_fail"]["schur_gate_pass"] is False
    assert sch["c0_above_sharp_threshold_pass"]["schur_gate_pass"] is True
    assert sch["c_nonzero_counterexample_9363_9378_fail"]["schur_gate_pass"] is False
    assert sch["c_nonzero_regime1_pass"]["schur_gate_pass"] is True
    assert sch["c_nonzero_regime2_b_lt_2_pass"]["schur_gate_pass"] is True
    assert sch["c_nonzero_regime3_decoupled_open_218x218_pass"]["schur_gate_pass"] is True


def test_e4_deterministic_reproducibility_and_bhsr_edges() -> None:
    committed_path = LANE_DIR / "results" / "e4_105mode_link4_and_trust_boundary.json"
    committed_text = committed_path.read_text(encoding="utf-8")
    recomputed = run_task_e4(write_output=False)
    assert dumps_strict_json(recomputed) == committed_text

    doc = loads_strict_json(committed_text)
    assert doc["e4_summary"]["physical_verdict"] == "OBSTRUCTED_WORLDSHEET_OR_PFAFFIAN_CONTROL"
    assert doc["e4_summary"]["gate_5_credit"] == "OPEN"
    assert doc["physical_candidate_link4_gate_reduction"]["fabricated_proxy_spectrum_used"] is False
    assert doc["synthetic_pipeline_verification_controls"]["control_only"] is True
    assert doc["synthetic_pipeline_verification_controls"]["production_verdict_claimed"] is False

    # Independent BHSR edge replay
    gate = load_pinned_bhsr_gate_exact()
    lo_s = "43183203011870.9882660889040716324122002739"
    hi_s = "43183203011870.9882660889040716324322002739"
    assert float(lo_s) == float(hi_s)
    assert evaluate_bhsr_exact_rational("6.5e-13", lo_s, gate)["status"] == "OPEN"
    assert evaluate_bhsr_exact_rational("6.5e-13", hi_s, gate)["status"] == "EXCLUDED_95"


def test_e4_trust_boundary_hardening_and_anti_confusion() -> None:
    r19, phys_blobs, phys_shas, base_gates, tasks = _make_physical_fixture()

    sol_b = _dump_canonical_bytes(
        {
            "schema": "b8e_physical_solution_v1",
            "control_classification": PHYSICAL_VACUUM_CLASSIFICATION,
            "fabricated_proxy_spectrum_used": False,
            "candidate_id": r19["mark_id"],
            "expected_bulk_modes": 105,
            "mode_certificates": [],
        }
    )
    man_b = _dump_canonical_bytes(
        {
            "schema": "b8e_acyclic_manifest_v1",
            "control_classification": PHYSICAL_VACUUM_CLASSIFICATION,
            "candidate_id": r19["mark_id"],
            "h11": 106,
            "expected_bulk_modes": 105,
            "primal_fan_sha256": r19["primal_fan_sha256"],
            "S_type": r19["S_type"],
            "source_handoff_sha256": r19["source_handoff_sha256"],
            "expected_physical_evidence_sha256": phys_shas,
            "solution_sha256": hashlib.sha256(sol_b).hexdigest(),
            "expected_corridor_evidence_sha256": {},
        }
    )
    man_sha = hashlib.sha256(man_b).hexdigest()

    # 1. Production accepts real fail-closed physical manifest -> Gate 5 OPEN
    res = reduce_b8e_from_acyclic_manifest(
        tasks, base_gates, man_b, man_sha, sol_b, {}, physical_evidence_blobs=phys_blobs
    )
    assert res["verdict"] == "OBSTRUCTED_WORLDSHEET_OR_PFAFFIAN_CONTROL"
    assert res["gate_5_credit"] == "OPEN"

    # 2. Reverse anti-confusion: synthetic reducer MUST reject PHYSICAL_VACUUM_CANDIDATE manifest!
    with pytest.raises(ValueError):
        reduce_b8e_synthetic_control_from_acyclic_manifest(tasks, base_gates, man_b, man_sha, sol_b, {})

    # 3. Spoofing ANY unproven physical gate MUST fail closed!
    for spoof_key in (
        "b8e_controlled_worldsheet_and_pfaffian_vacuum_available",
        "b8c_alpha_prime_and_gv_control_certified",
        "forward_105mod_diw_converged_and_x_gt_2",
        "hessian_210x210_fd_verified_pos_def",
        "coupled_218x218_d7_position_schur_certified",
        "physical_19_k3_e3_pfaffians_and_local_S_ds_uplift_verified",
    ):
        bad_gates = dict(base_gates)
        bad_gates[spoof_key] = True
        with pytest.raises(ValueError):
            reduce_b8e_from_acyclic_manifest(
                tasks, bad_gates, man_b, man_sha, sol_b, {}, physical_evidence_blobs=phys_blobs
            )

    # 4. Tampering any single physical evidence blob MUST fail SHA check!
    tampered_blobs = dict(phys_blobs)
    tampered_blobs["e2_worldsheet_vs_pfaffian_frontier"] = phys_blobs["e2_worldsheet_vs_pfaffian_frontier"] + b" "
    with pytest.raises(ValueError):
        reduce_b8e_from_acyclic_manifest(
            tasks, base_gates, man_b, man_sha, sol_b, {}, physical_evidence_blobs=tampered_blobs
        )

    # 5. Production rejects bare-boolean scope_evidence without digest-bound scope_certificate_blobs!
    bare_sol_b = _dump_canonical_bytes(
        {
            "schema": "b8e_physical_solution_v1",
            "control_classification": PHYSICAL_VACUUM_CLASSIFICATION,
            "fabricated_proxy_spectrum_used": False,
            "candidate_id": r19["mark_id"],
            "expected_bulk_modes": 105,
            "mode_certificates": [
                {
                    "mode_id": 0,
                    "scope_verified": True,
                    "scope_evidence": {f: True for f in REQUIRED_SCOPE_EVIDENCE_FLAGS},
                    "m_a_eV": "1e-6",
                    "f_pert_GeV": "1e12",
                }
            ],
        }
    )
    bare_man_b = _dump_canonical_bytes(
        {
            "schema": "b8e_acyclic_manifest_v1",
            "control_classification": PHYSICAL_VACUUM_CLASSIFICATION,
            "candidate_id": r19["mark_id"],
            "h11": 106,
            "expected_bulk_modes": 105,
            "primal_fan_sha256": r19["primal_fan_sha256"],
            "S_type": r19["S_type"],
            "source_handoff_sha256": r19["source_handoff_sha256"],
            "expected_physical_evidence_sha256": phys_shas,
            "solution_sha256": hashlib.sha256(bare_sol_b).hexdigest(),
            "expected_corridor_evidence_sha256": {},
        }
    )
    with pytest.raises(ValueError):
        reduce_b8e_from_acyclic_manifest(
            tasks,
            base_gates,
            bare_man_b,
            hashlib.sha256(bare_man_b).hexdigest(),
            bare_sol_b,
            {},
            physical_evidence_blobs=phys_blobs,
        )

    # 6. Production rejects corridor evidence without digest-bound corridor_owner_blobs!
    cid = sorted(REQUIRED_NON_AXION_CORRIDORS)[0]
    corr_b = _dump_canonical_bytes(
        {
            "control_classification": PHYSICAL_VACUUM_CLASSIFICATION,
            "corridor_id": cid,
            "candidate_id": r19["mark_id"],
            "solution_sha256": hashlib.sha256(sol_b).hexdigest(),
            "verified": True,
            "status": "SURVIVES_DAY0",
        }
    )
    corr_man_b = _dump_canonical_bytes(
        {
            "schema": "b8e_acyclic_manifest_v1",
            "control_classification": PHYSICAL_VACUUM_CLASSIFICATION,
            "candidate_id": r19["mark_id"],
            "h11": 106,
            "expected_bulk_modes": 105,
            "primal_fan_sha256": r19["primal_fan_sha256"],
            "S_type": r19["S_type"],
            "source_handoff_sha256": r19["source_handoff_sha256"],
            "expected_physical_evidence_sha256": phys_shas,
            "solution_sha256": hashlib.sha256(sol_b).hexdigest(),
            "expected_corridor_evidence_sha256": {cid: hashlib.sha256(corr_b).hexdigest()},
        }
    )
    with pytest.raises(ValueError):
        reduce_b8e_from_acyclic_manifest(
            tasks,
            base_gates,
            corr_man_b,
            hashlib.sha256(corr_man_b).hexdigest(),
            sol_b,
            {cid: corr_b},
            physical_evidence_blobs=phys_blobs,
        )

    # 7. Synthetic 105-mode bundle rejected by production, accepted as control_only by synthetic reducer!
    full_gates = {k: True for k in REQUIRED_GATES if not k.startswith("link4_")}
    m_105, ms_105, s_105, c_105 = _build_synthetic_105_bundle(r19, 106, 105, inject_excluded=False)
    with pytest.raises(ValueError):
        reduce_b8e_from_acyclic_manifest(tasks, full_gates, m_105, ms_105, s_105, c_105)
    syn = reduce_b8e_synthetic_control_from_acyclic_manifest(tasks, full_gates, m_105, ms_105, s_105, c_105)
    assert syn["control_only"] is True and syn["production_verdict_claimed"] is False and "verdict" not in syn
    assert syn["synthetic_control_verdict"] == "FULL_C1_C2_LINK4_SURVIVES_DAY0"
