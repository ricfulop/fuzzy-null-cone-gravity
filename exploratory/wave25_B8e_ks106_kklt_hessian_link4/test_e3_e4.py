"""Verification suite for Lane B8e Tasks E3 (210x210 Hessian + 218x218 Schur) & E4 (105-mode BHSR + trust boundary)."""
from __future__ import annotations

import hashlib
import json
import sys
import tempfile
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
    PINNED_AMD02_TRUST_ROOT_SHA256,
    PINNED_PHYSICAL_EVIDENCE_SHA256,
    REQUIRED_NON_AXION_CORRIDORS,
    REQUIRED_SCOPE_EVIDENCE_FLAGS,
    _build_synthetic_105_bundle,
    _dump_canonical_bytes,
    _reduce_b8e_acyclic_core,
    _verify_physical_base_gates,
    evaluate_bhsr_exact_rational,
    load_ks106_geometry_registry,
    load_pinned_bhsr_gate_exact,
    load_trusted_production_root,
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

    # 8. Close @swift-basalt #11423/#11451/#11472 & @cipher #11456/#11476 coherent-forgery probe:
    # Exact 4-step mutation on real c0a30011 blobs (e2 ctrl_vac=True, e3 phys_vac=True + schur=True,
    # b8c alpha_prime_gv_control_certified=True), recomputing all 5 digests + manifest SHA and passing
    # all 8 non-Link-4 gates True -> MUST raise ValueError against frozen B8e-AMD-02!
    assert phys_shas == PINNED_PHYSICAL_EVIDENCE_SHA256
    forged_e2 = json.loads(phys_blobs["e2_worldsheet_vs_pfaffian_frontier"].decode("utf-8"))
    forged_e2["e2_summary"]["b8e_controlled_worldsheet_and_pfaffian_vacuum_available"] = True
    forged_e3 = json.loads(phys_blobs["e3_210x210_hessian_and_218x218_schur"].decode("utf-8"))
    forged_e3["e3_summary"]["physical_controlled_vacuum_found"] = True
    forged_e3["e3_summary"]["coupled_218x218_d7_position_schur_certified_for_physical_vacuum"] = True
    forged_b8c = json.loads(phys_blobs["b8c_c3_bbhl_control"].decode("utf-8"))
    forged_b8c["chamber_verdicts_preview"]["KS_106_4_17"]["alpha_prime_gv_control_certified"] = True

    forged_blobs = dict(phys_blobs)
    forged_blobs["e2_worldsheet_vs_pfaffian_frontier"] = _dump_canonical_bytes(forged_e2)
    forged_blobs["e3_210x210_hessian_and_218x218_schur"] = _dump_canonical_bytes(forged_e3)
    forged_blobs["b8c_c3_bbhl_control"] = _dump_canonical_bytes(forged_b8c)
    forged_shas = {k: hashlib.sha256(v).hexdigest() for k, v in forged_blobs.items()}
    forged_man_b = _dump_canonical_bytes(
        {
            "schema": "b8e_acyclic_manifest_v1",
            "control_classification": PHYSICAL_VACUUM_CLASSIFICATION,
            "candidate_id": r19["mark_id"],
            "h11": 106,
            "expected_bulk_modes": 105,
            "primal_fan_sha256": r19["primal_fan_sha256"],
            "S_type": r19["S_type"],
            "source_handoff_sha256": r19["source_handoff_sha256"],
            "expected_physical_evidence_sha256": forged_shas,
            "solution_sha256": hashlib.sha256(sol_b).hexdigest(),
            "expected_corridor_evidence_sha256": {},
        }
    )
    forged_man_sha = hashlib.sha256(forged_man_b).hexdigest()
    with pytest.raises(ValueError, match="unpinned/forged physical evidence SHA-256"):
        reduce_b8e_from_acyclic_manifest(
            tasks,
            full_gates,
            forged_man_b,
            forged_man_sha,
            sol_b,
            {},
            physical_evidence_blobs=forged_blobs,
        )

    # 9. Close @pumice #11467, @cipher #11471/#11476, & @swift-basalt #11482 exact B8d fan-SHA match:
    # (a) Confirm canonical (ef94b3dd...) and flop (4369f859...) share mark_id, yet flipping flop feasible
    #     does NOT certify R19_canonical when matching exclusively by exact primal_fan_sha256!
    b8d_doc = json.loads(phys_blobs["b8d_chambers_for_b8b"].decode("utf-8"))
    r19_can_rec = b8d_doc["chambers"]["KS_106_4_17_R19_canonical"]
    r19_flop_rec = b8d_doc["chambers"]["KS_106_4_17_R19_best_2face_flop"]
    assert r19_can_rec["mark_id"] == r19_flop_rec["mark_id"] == r19["mark_id"]
    assert r19_can_rec["primal_fan_sha256"] == r19["primal_fan_sha256"]
    assert r19_flop_rec["primal_fan_sha256"] != r19["primal_fan_sha256"]

    b8d_flop_flip = json.loads(phys_blobs["b8d_chambers_for_b8b"].decode("utf-8"))
    b8d_flop_flip["chambers"]["KS_106_4_17_R19_best_2face_flop"]["stretched_aligned_feasible"] = True
    e2_ctrl_only = json.loads(phys_blobs["e2_worldsheet_vs_pfaffian_frontier"].decode("utf-8"))
    e2_ctrl_only["e2_summary"]["b8e_controlled_worldsheet_and_pfaffian_vacuum_available"] = True
    flop_flip_blobs = dict(phys_blobs)
    flop_flip_blobs["b8d_chambers_for_b8b"] = _dump_canonical_bytes(b8d_flop_flip)
    flop_flip_blobs["e2_worldsheet_vs_pfaffian_frontier"] = _dump_canonical_bytes(e2_ctrl_only)
    flop_flip_shas = {k: hashlib.sha256(v).hexdigest() for k, v in flop_flip_blobs.items()}
    claim_ws = dict(base_gates)
    claim_ws["b8e_controlled_worldsheet_and_pfaffian_vacuum_available"] = True
    with pytest.raises(ValueError, match="b8e_controlled_worldsheet_and_pfaffian_vacuum_available"):
        _verify_physical_base_gates(
            candidate_id=r19["mark_id"],
            bound_fan_sha=r19["primal_fan_sha256"],
            manifest={"expected_physical_evidence_sha256": flop_flip_shas},
            base_physics_gates=claim_ws,
            physical_evidence_blobs=flop_flip_blobs,
            pinned_physical_shas=flop_flip_shas,
        )
    # (b) Manifest for R19_canonical carrying flop fan SHA (4369f859...) MUST fail closed!
    flop_fan_man_b = _dump_canonical_bytes(
        {
            "schema": "b8e_acyclic_manifest_v1",
            "control_classification": PHYSICAL_VACUUM_CLASSIFICATION,
            "candidate_id": r19["mark_id"],
            "h11": 106,
            "expected_bulk_modes": 105,
            "primal_fan_sha256": r19_flop_rec["primal_fan_sha256"],
            "S_type": r19["S_type"],
            "source_handoff_sha256": r19["source_handoff_sha256"],
            "expected_physical_evidence_sha256": phys_shas,
            "solution_sha256": hashlib.sha256(sol_b).hexdigest(),
            "expected_corridor_evidence_sha256": {},
        }
    )
    with pytest.raises(ValueError, match="not in code-pinned B1c registry"):
        reduce_b8e_from_acyclic_manifest(
            tasks,
            base_gates,
            flop_fan_man_b,
            hashlib.sha256(flop_fan_man_b).hexdigest(),
            sol_b,
            {},
            physical_evidence_blobs=phys_blobs,
        )

    # 10. Close @helix #11480 & @cipher #11490 forged 105-mode Link-4 ledger + corridors attack:
    forged_scope_blobs: dict[str, bytes] = {}
    forged_105_modes: list[dict[str, object]] = []
    for mid in range(105):
        cb = _dump_canonical_bytes(
            {
                "control_classification": PHYSICAL_VACUUM_CLASSIFICATION,
                "candidate_id": r19["mark_id"],
                "mode_id": mid,
                "provenance_commit_ref": "c0a30011",
                **{f: True for f in REQUIRED_SCOPE_EVIDENCE_FLAGS},
            }
        )
        csha = hashlib.sha256(cb).hexdigest()
        forged_scope_blobs[csha] = cb
        forged_105_modes.append(
            {
                "mode_id": mid,
                "scope_verified": True,
                "scope_evidence": {
                    **{f: True for f in REQUIRED_SCOPE_EVIDENCE_FLAGS},
                    "certificate_sha256": csha,
                    "provenance_commit_ref": "c0a30011",
                },
                "m_a_eV": "1e-6",
                "f_pert_GeV": "1e12",
            }
        )
    forged_l4_sol_b = _dump_canonical_bytes(
        {
            "schema": "b8e_physical_solution_v1",
            "control_classification": PHYSICAL_VACUUM_CLASSIFICATION,
            "fabricated_proxy_spectrum_used": False,
            "candidate_id": r19["mark_id"],
            "expected_bulk_modes": 105,
            "mode_certificates": forged_105_modes,
        }
    )
    forged_l4_sol_sha = hashlib.sha256(forged_l4_sol_b).hexdigest()
    forged_owner_blobs: dict[str, bytes] = {}
    forged_corr_blobs: dict[str, bytes] = {}
    forged_corr_shas: dict[str, str] = {}
    for cid_k in sorted(REQUIRED_NON_AXION_CORRIDORS):
        ob = _dump_canonical_bytes({"lane": "E_corridor_owner", "corridor_id": cid_k, "status": "SURVIVES_DAY0"})
        osha = hashlib.sha256(ob).hexdigest()
        forged_owner_blobs[cid_k] = ob
        cblob = _dump_canonical_bytes(
            {
                "control_classification": PHYSICAL_VACUUM_CLASSIFICATION,
                "corridor_id": cid_k,
                "candidate_id": r19["mark_id"],
                "solution_sha256": forged_l4_sol_sha,
                "verified": True,
                "status": "SURVIVES_DAY0",
                "owner_commit_ref": "c0a30011",
                "owner_evidence_sha256": osha,
            }
        )
        forged_corr_blobs[cid_k] = cblob
        forged_corr_shas[cid_k] = hashlib.sha256(cblob).hexdigest()

    # (10a) Public API with honest pinned physical evidence + forged 105-mode ledger + 5 surviving corridors -> REJECTED!
    forged_l4_man_pub = _dump_canonical_bytes(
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
            "solution_sha256": forged_l4_sol_sha,
            "expected_corridor_evidence_sha256": forged_corr_shas,
        }
    )
    with pytest.raises(ValueError, match="unpinned/forged solution SHA-256"):
        reduce_b8e_from_acyclic_manifest(
            tasks,
            base_gates,
            forged_l4_man_pub,
            hashlib.sha256(forged_l4_man_pub).hexdigest(),
            forged_l4_sol_b,
            forged_corr_blobs,
            physical_evidence_blobs=phys_blobs,
            scope_certificate_blobs=forged_scope_blobs,
            corridor_owner_blobs=forged_owner_blobs,
        )

    # (10b) Future honest-base-gates-True fixture: honest empty ledger gives CONDITIONAL_OPEN, while
    # forged 105-survivor ledger + corridors re-hashed into manifest MUST be rejected (never SURVIVES_DAY0)!
    future_true_base_root = {
        "candidate_id": r19["mark_id"],
        "primal_fan_sha256": r19["primal_fan_sha256"],
        "b8d_chamber_matching_rule": "exact_primal_fan_sha256_only",
        "physical_evidence_sha256": forged_shas,
        "expected_manifest_sha256": forged_man_sha,
        "solution_sha256": hashlib.sha256(sol_b).hexdigest(),
        "expected_corridor_evidence_sha256": {},
        "expected_corridor_owner_evidence_sha256": {},
    }
    hon_future = _reduce_b8e_acyclic_core(
        tasks,
        full_gates,
        forged_man_b,
        forged_man_sha,
        sol_b,
        {},
        synthetic_control_mode=False,
        physical_evidence_blobs=forged_blobs,
        _trusted_root=future_true_base_root,
    )
    assert hon_future["verdict"] == "BULK_105MOD_KKLT_CERTIFIED_CONDITIONAL_OPEN"
    assert hon_future["gate_5_credit"] == "OPEN"

    forged_l4_man_fut = _dump_canonical_bytes(
        {
            "schema": "b8e_acyclic_manifest_v1",
            "control_classification": PHYSICAL_VACUUM_CLASSIFICATION,
            "candidate_id": r19["mark_id"],
            "h11": 106,
            "expected_bulk_modes": 105,
            "primal_fan_sha256": r19["primal_fan_sha256"],
            "S_type": r19["S_type"],
            "source_handoff_sha256": r19["source_handoff_sha256"],
            "expected_physical_evidence_sha256": forged_shas,
            "solution_sha256": forged_l4_sol_sha,
            "expected_corridor_evidence_sha256": forged_corr_shas,
        }
    )
    with pytest.raises(ValueError, match="unpinned/forged solution SHA-256"):
        _reduce_b8e_acyclic_core(
            tasks,
            full_gates,
            forged_l4_man_fut,
            hashlib.sha256(forged_l4_man_fut).hexdigest(),
            forged_l4_sol_b,
            forged_corr_blobs,
            synthetic_control_mode=False,
            physical_evidence_blobs=forged_blobs,
            scope_certificate_blobs=forged_scope_blobs,
            corridor_owner_blobs=forged_owner_blobs,
            _trusted_root=future_true_base_root,
        )

    # 11. Tampered amendment_02.json on disk MUST be rejected by code-pinned PINNED_AMD02_TRUST_ROOT_SHA256!
    assert hashlib.sha256((LANE_DIR / "amendment_02.json").read_bytes()).hexdigest() == PINNED_AMD02_TRUST_ROOT_SHA256
    with tempfile.TemporaryDirectory(prefix="b8e_amd02_tamper_") as td:
        bad_amd = Path(td) / "amendment_02.json"
        bad_amd.write_bytes((LANE_DIR / "amendment_02.json").read_bytes() + b" ")
        with pytest.raises(ValueError, match="Trusted production governance amendment SHA-256 mismatch"):
            load_trusted_production_root(bad_amd)

    # 12. Kill blob-bytes mutant (#11575/#11587/#11730): under PINNED declared digests, every single forged
    # physical blob slot (trailing space) and full forged set MUST hit the blob-bytes check!
    for _slot in sorted(phys_blobs):
        _one = dict(phys_blobs)
        _one[_slot] = phys_blobs[_slot] + b" "
        with pytest.raises(ValueError, match=f"Physical evidence SHA mismatch on '{_slot}'"):
            reduce_b8e_from_acyclic_manifest(
                tasks, base_gates, man_b, man_sha, sol_b, {}, physical_evidence_blobs=_one
            )
    with pytest.raises(ValueError, match="Physical evidence SHA mismatch on 'b8c_c3_bbhl_control'"):
        reduce_b8e_from_acyclic_manifest(
            tasks, base_gates, man_b, man_sha, sol_b, {}, physical_evidence_blobs=forged_blobs
        )
    hon_ctrl = reduce_b8e_from_acyclic_manifest(
        tasks, base_gates, man_b, man_sha, sol_b, {}, physical_evidence_blobs=phys_blobs
    )
    assert hon_ctrl["acyclic_manifest_audit"]["trusted_root_override"] is False
    assert hon_ctrl["acyclic_manifest_audit"]["trusted_governance_amendment_sha256"] == PINNED_AMD02_TRUST_ROOT_SHA256

    # 13. Kill corridor-map, corridor-owner, and manifest pins via _trusted_root (#11707/#11715/#11752):
    sol_b_sha = hashlib.sha256(sol_b).hexdigest()
    corr_empty_sol_blobs: dict[str, bytes] = {}
    corr_empty_sol_shas: dict[str, str] = {}
    for cid_k in sorted(REQUIRED_NON_AXION_CORRIDORS):
        osha = hashlib.sha256(forged_owner_blobs[cid_k]).hexdigest()
        cblob = _dump_canonical_bytes(
            {
                "control_classification": PHYSICAL_VACUUM_CLASSIFICATION,
                "corridor_id": cid_k,
                "candidate_id": r19["mark_id"],
                "solution_sha256": sol_b_sha,
                "verified": True,
                "status": "SURVIVES_DAY0",
                "owner_commit_ref": "c0a30011",
                "owner_evidence_sha256": osha,
            }
        )
        corr_empty_sol_blobs[cid_k] = cblob
        corr_empty_sol_shas[cid_k] = hashlib.sha256(cblob).hexdigest()
    man_corr_only = _dump_canonical_bytes(
        {
            "schema": "b8e_acyclic_manifest_v1",
            "control_classification": PHYSICAL_VACUUM_CLASSIFICATION,
            "candidate_id": r19["mark_id"],
            "h11": 106,
            "expected_bulk_modes": 105,
            "primal_fan_sha256": r19["primal_fan_sha256"],
            "S_type": r19["S_type"],
            "source_handoff_sha256": r19["source_handoff_sha256"],
            "expected_physical_evidence_sha256": forged_shas,
            "solution_sha256": sol_b_sha,
            "expected_corridor_evidence_sha256": corr_empty_sol_shas,
        }
    )
    msha_corr_only = hashlib.sha256(man_corr_only).hexdigest()
    # (13a) Forged corridor map alone (keeping honest pinned empty solution) -> rejected!
    with pytest.raises(ValueError, match="unpinned/forged corridor evidence SHA-256 map"):
        _reduce_b8e_acyclic_core(
            tasks,
            full_gates,
            man_corr_only,
            msha_corr_only,
            sol_b,
            corr_empty_sol_blobs,
            synthetic_control_mode=False,
            physical_evidence_blobs=forged_blobs,
            corridor_owner_blobs=forged_owner_blobs,
            _trusted_root=future_true_base_root,
        )
    # (13b) Positive control + corridor-owner pin + manifest pin via _trusted_root:
    o_map = {k: hashlib.sha256(v).hexdigest() for k, v in forged_owner_blobs.items()}
    root_ok = dict(
        future_true_base_root,
        solution_sha256=sol_b_sha,
        expected_corridor_evidence_sha256=dict(corr_empty_sol_shas),
        expected_corridor_owner_evidence_sha256=dict(o_map),
        expected_manifest_sha256=msha_corr_only,
    )

    def _core_e4(root):
        return _reduce_b8e_acyclic_core(
            tasks,
            full_gates,
            man_corr_only,
            msha_corr_only,
            sol_b,
            corr_empty_sol_blobs,
            synthetic_control_mode=False,
            physical_evidence_blobs=forged_blobs,
            corridor_owner_blobs=forged_owner_blobs,
            _trusted_root=root,
        )

    ok_e4 = _core_e4(root_ok)
    assert ok_e4["acyclic_manifest_audit"]["trusted_governance_amendment_sha256"] is None
    assert ok_e4["acyclic_manifest_audit"]["trusted_root_override"] is True
    bad_owner = dict(o_map)
    bad_owner[sorted(bad_owner)[0]] = "0" * 64
    with pytest.raises(ValueError, match="unpinned/forged corridor .* owner SHA-256"):
        _core_e4(dict(root_ok, expected_corridor_owner_evidence_sha256=bad_owner))
    with pytest.raises(ValueError, match="unpinned/forged manifest SHA-256"):
        _core_e4(dict(root_ok, expected_manifest_sha256="0" * 64))

    # 14. Kill manifest pin via the PUBLIC API (#11715/#11727/#11752) + reject _trusted_root on public API (#12124):
    assert man_sha == load_trusted_production_root()["expected_manifest_sha256"]
    man_rs = json.dumps(json.loads(man_b.decode("utf-8")), indent=1).encode("utf-8") + b"\n"
    assert json.loads(man_rs) == json.loads(man_b) and man_rs != man_b
    with pytest.raises(ValueError, match="unpinned/forged manifest SHA-256"):
        reduce_b8e_from_acyclic_manifest(
            tasks,
            base_gates,
            man_rs,
            hashlib.sha256(man_rs).hexdigest(),
            sol_b,
            {},
            physical_evidence_blobs=phys_blobs,
        )
    with pytest.raises(TypeError):
        reduce_b8e_from_acyclic_manifest(  # type: ignore[call-arg]
            tasks,
            base_gates,
            man_b,
            man_sha,
            sol_b,
            {},
            physical_evidence_blobs=phys_blobs,
            _trusted_root=root_ok,
        )
