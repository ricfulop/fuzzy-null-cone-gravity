"""Verification, mutation, tamper, and hygiene test suite for X25-E-QCD audit."""

from __future__ import annotations

import copy
import hashlib
import json
import math
from pathlib import Path

import pytest

from audit_verify import (
    FROZEN_AUDIT_GATE_SHA256,
    GATE_PATH,
    HANDOFF_PATH,
    SUMMARY_PATH,
    classify_audit_verdict,
    load_frozen_audit_gate,
    parse_strict_json,
)
from lean_verify import verify_lean
from make_figures import PDF_PATH, PNG_PATH, verify_pdf_fonts
from reproduce import canonical_bytes


ROOT = Path(__file__).resolve().parent


def _leaf_paths(obj, path=()):
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from _leaf_paths(v, path + (k,))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            yield from _leaf_paths(v, path + (i,))
    else:
        yield path


def _get(obj, path):
    for p in path:
        obj = obj[p]
    return obj


def _set(obj, path, val):
    cur = obj
    for p in path[:-1]:
        cur = cur[p]
    cur[path[-1]] = val


def _mutate_leaf(val):
    if isinstance(val, bool):
        return not val
    if isinstance(val, int):
        return val + 1
    if isinstance(val, float):
        return math.nextafter(val, math.inf)
    if isinstance(val, str):
        return val + "_tampered"
    return "tampered"


def test_01_frozen_gate_and_strict_json(tmp_path: Path):
    gate, sha = load_frozen_audit_gate()
    assert sha == FROZEN_AUDIT_GATE_SHA256
    assert gate["audit_id"] == "X25-E-QCD"
    assert gate["gate_revision"] == 2
    assert parse_strict_json(GATE_PATH.read_bytes()) == gate
    with pytest.raises(ValueError, match="Non-RFC-8259"):
        parse_strict_json(b'{"x": NaN}')
    with pytest.raises(ValueError, match="Duplicate JSON"):
        parse_strict_json(b'{"x": 1, "x": 2}')
    tampered = tmp_path / "design_gate.json"
    tampered.write_bytes(GATE_PATH.read_bytes().replace(b"X25-E-QCD", b"X25-TAMPR"))
    assert hashlib.sha256(tampered.read_bytes()).hexdigest() != FROZEN_AUDIT_GATE_SHA256


def test_02_dynamic_four_class_verdict_reachability():
    assert classify_audit_verdict(0, 0, 0) == "CONFIRMED-EXACT"
    assert classify_audit_verdict(0, 0, 3) == "CONFIRMED-WITH-MINOR-NOTES"
    assert classify_audit_verdict(0, 1, 3) == "AMENDED-WITH-MAJOR-CORRECTIONS"
    assert classify_audit_verdict(1, 0, 0) == "AMENDED-WITH-CRITICAL-CORRECTIONS"
    assert classify_audit_verdict(2, 5, 9) == "AMENDED-WITH-CRITICAL-CORRECTIONS"
    with pytest.raises(ValueError):
        classify_audit_verdict(-1, 0, 0)


def test_03_provenance_eqcd01_and_tip_93638e7_closeout():
    summary = parse_strict_json(SUMMARY_PATH.read_bytes())
    prov = summary["provenance_and_replay"]
    assert prov["baseline_ancestor_ok"] is True
    assert prov["quarantine_all_excluded"] is True
    assert prov["all_target_blobs_match_pins"] is True
    assert prov["target_pytest_passed"] is True
    assert prov["target_pytest_count"] == 22
    assert prov["patterns_unmatched_count"] == 0
    assert prov["target_banned_token_hits"] == []
    assert prov["target_control_byte_hits"] == []
    # EQCD01 reproduced at pinned b5df557
    assert prov["eqcd01_sha_mismatch"] is True
    assert prov["eqcd01_matches_superseded_v1_sha"] is True
    assert prov["eqcd01_actual_gate_sha256"].startswith("9140dc16")
    assert prov["eqcd01_handoff_gate_sha256"].startswith("7f5526c6")
    # EQCD01 RESOLVED at live closeout tip 93638e7
    assert prov["tip_baseline_ancestor_ok"] is True
    assert prov["tip_quarantine_all_excluded"] is True
    assert prov["mirror_byte_identical_to_tip_93638e7"] is True
    assert prov["tip_pytest_passed"] is True
    assert prov["tip_pytest_count"] == 22
    assert prov["tip_eqcd01_resolved"] is True
    assert prov["verdict_at_tip_93638e7"] == "CONFIRMED-WITH-MINOR-NOTES"


def test_04_precision_60d_structural_theorems_and_probes():
    summary = parse_strict_json(SUMMARY_PATH.read_bytes())
    p60 = summary["precision_60d"]
    assert p60["rows_verified"] == 564
    assert p60["fa_points_verified"] == 141
    assert p60["max_theta_abs_err"] < 1e-14
    assert p60["max_theta_rel_err"] < 1e-11
    assert p60["max_D_rel_err"] < 1e-9
    assert p60["max_H_iso_rel_err"] < 1e-9
    assert p60["max_r_iso_rel_err"] < 2e-9
    assert p60["max_portability_rel_err"] < 1e-14

    st = summary["structural_theorems"]
    assert st["D_min"] == pytest.approx(1.5158170803839464, rel=1e-12)
    assert st["theta_at_D_min"] == pytest.approx(2.1243688121219746, rel=1e-12)
    assert st["universal_max_H_iso_over_H_PQ"] < 5e-6
    assert st["pq_limited_rows_grid"] == 0
    assert st["max_r_iso_grid"] < 2e-8
    assert st["r_iso_single_scale_MPl"] < 2e-9
    assert st["r_iso_max_sub_planck_fI_at_Dmin"] > 0.08
    assert st["max_R_omega_quad"] < 1e-4
    assert st["super_planck_fI_rows"] == 0
    assert st["super_planck_HPQ_rows"] == 9
    assert st["bk18_exceed_rows"] == 0

    probes = summary["adversarial_probes"]
    assert probes["probe_A_unphysical_D_1e6"]["verdict"] == "CONDITIONAL_SURVIVES"
    assert probes["probe_B_decoupled_D_1000_at_1e12"]["verdict"] == "EXCLUDED_BY_CDI"
    assert probes["probe_C_zero_H_I"]["verdict"] == "CONDITIONAL_SURVIVES"
    assert probes["probe_D_mutated_exponent_1p5"]["rel_err"] > 0.025
    assert probes["boundary_contact_exact"] == "UNDETERMINED"
    assert probes["boundary_below_1e11"] == "CONDITIONAL_SURVIVES"
    assert probes["boundary_above_1e11"] == "EXCLUDED_BY_CDI"

    sym = summary["symbolic_verification"]
    assert sym["d_ln_G_d_theta_exact"] is True
    assert sym["r_iso_independent_of_As_and_pi"] is True
    assert sym["dln_beta_dln_H_equals_2_one_minus_beta"] is True


def test_05_lean_pure_init_and_four_live_mutations():
    res = verify_lean(run_mutations=True)
    assert res["status"] == "PASS"
    assert res["pure_init"] is True
    assert res["theorem_count"] == 12
    assert res["warnings"] == 0
    assert res["sorry_count"] == 0
    assert res["native_decide_count"] == 0
    assert set(res["axioms_used"]).issubset({"propext", "Classical.choice", "Quot.sound"})
    assert res["mutations_tested"] == 4
    assert res["mutations_killed"] == 4


def test_06_every_leaf_handoff_tamper_detection():
    handoff = parse_strict_json(HANDOFF_PATH.read_bytes())
    ref_bytes = canonical_bytes(handoff)
    summary_sha = hashlib.sha256(SUMMARY_PATH.read_bytes()).hexdigest()
    assert handoff["audit_gate_sha256"] == FROZEN_AUDIT_GATE_SHA256
    assert handoff["audit_summary_sha256"] == summary_sha
    assert handoff["verdict_at_pinned_b5df557"] == "AMENDED-WITH-MAJOR-CORRECTIONS"
    assert handoff["verdict_at_tip_93638e7"] == "CONFIRMED-WITH-MINOR-NOTES"
    assert handoff["eqcd01_resolved_at_tip_93638e7"] is True

    leaves = list(_leaf_paths(handoff))
    assert len(leaves) >= 40
    for path in leaves:
        mutant = copy.deepcopy(handoff)
        _set(mutant, path, _mutate_leaf(_get(mutant, path)))
        assert canonical_bytes(mutant) != ref_bytes, f"Tamper undetected at {path}"


def test_07_figures_arial_only_and_folder_hygiene():
    assert PNG_PATH.exists() and PNG_PATH.stat().st_size > 20000
    assert PDF_PATH.exists() and PDF_PATH.stat().st_size > 10000
    fonts = verify_pdf_fonts(PDF_PATH)
    assert all(f.split("+")[-1].startswith("Arial") for f in fonts)

    banned = "".join(chr(c) for c in (111, 114, 120))
    for path in ROOT.rglob("*"):
        if not path.is_file():
            continue
        if "__pycache__" in path.parts or path.suffix in {".png", ".pdf", ".pyc"}:
            continue
        raw = path.read_bytes()
        assert not any(
            (b < 32 and b not in (9, 10, 13)) or b == 127 for b in raw
        ), f"Forbidden control byte in {path.name}"
        text = raw.decode("utf-8")
        assert banned not in text.lower(), f"Banned token found in {path.name}"
