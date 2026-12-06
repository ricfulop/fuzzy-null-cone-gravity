"""Comprehensive verification, mutation, tamper, and hygiene test suite for X25-E1a-PROTON."""

from __future__ import annotations

import copy
import hashlib
import math
import re
from fractions import Fraction
from pathlib import Path

import pytest

from audit_verify import (
    EXACT_TAU_HK10,
    EXACT_TAU_SK,
    FROZEN_AUDIT_GATE_SHA256,
    GATE_PATH,
    HANDOFF_PATH,
    SUMMARY_PATH,
    classify_audit_verdict,
    exact_interval_class,
    exact_point_class,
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
    assert gate["audit_id"] == "X25-E1a-PROTON"
    assert parse_strict_json(GATE_PATH.read_bytes()) == gate
    with pytest.raises(ValueError, match="Non-RFC-8259"):
        parse_strict_json(b'{"x": NaN}')
    with pytest.raises(ValueError, match="Duplicate JSON"):
        parse_strict_json(b'{"x": 1, "x": 2}')
    tampered = tmp_path / "design_gate.json"
    tampered.write_bytes(GATE_PATH.read_bytes().replace(b"X25-E1a-PROTON", b"X25-E1a-TAMPRD"))
    assert hashlib.sha256(tampered.read_bytes()).hexdigest() != FROZEN_AUDIT_GATE_SHA256


def test_02_dynamic_four_class_verdict_reachability():
    assert classify_audit_verdict(0, 0, 0) == "CONFIRMED-EXACT"
    assert classify_audit_verdict(0, 0, 3) == "CONFIRMED-WITH-MINOR-NOTES"
    assert classify_audit_verdict(0, 2, 3) == "AMENDED-WITH-MAJOR-CORRECTIONS"
    assert classify_audit_verdict(1, 0, 0) == "AMENDED-WITH-CRITICAL-CORRECTIONS"
    with pytest.raises(ValueError):
        classify_audit_verdict(-1, 0, 0)
    with pytest.raises(ValueError):
        classify_audit_verdict(True, 0, 0)


def test_03_provenance_pins_mirror_and_isolated_replay():
    summary = parse_strict_json(SUMMARY_PATH.read_bytes())
    prov = summary["provenance"]
    assert prov["baseline_ancestor_ok"] is True
    assert prov["quarantine_all_excluded"] is True
    assert prov["freeze_strictly_precedes_output"] is True
    assert prov["freeze_commit_gate_only"] is True
    assert prov["freeze_gate_unchanged_at_output"] is True
    assert prov["pinned_sha256_count"] == 14
    assert prov["all_14_pins_match"] is True
    assert prov["mirror_byte_identical_to_fa8f21fe"] is True
    assert prov["security_scan_hits"] == []
    assert prov["target_reproduce_B_passed"] is True
    assert prov["target_reproduce_B_pytest_count"] == 100
    assert prov["plain_pytest_fails_bytecode_test"] is True


def test_04_60digit_rge_corridor_and_live_major_findings():
    summary = parse_strict_json(SUMMARY_PATH.read_bytes())
    rge = summary["rge_and_scaling_60d"]
    assert rge["anchor_count"] == 6
    assert rge["all_anchor_classes_match"] is True
    assert rge["max_rel_err_anchor_scale_exact_b2"] < 1e-13
    assert rge["max_rel_err_anchor_tau_exact_b2"] < 1e-13
    assert rge["corridor_row_count"] == 81
    assert rge["max_rel_err_corridor_81_rows"] < 1e-14
    assert rge["scaling_audit_row_count"] == 3
    assert rge["max_rel_err_scaling_audit"] < 1e-14
    assert rge["scale_gain_10yr_rel_err"] < 1e-15
    assert rge["scale_gain_20yr_rel_err"] < 1e-15
    assert rge["reachability_points_ok"] == 5
    assert rge["reachability_intervals_ok"] == 5
    assert rge["yoo_minimal_su5_lattice_benchmarks"]["A_R_2.5"]["ratio_to_tau_ref_1e35"] > 20.0

    bp = summary["boundary_and_tamper_probes"]
    assert bp["binary64_offsets_yr"]["exact_SK_minus_float64_SK"] == 1306194456310972416
    assert bp["binary64_offsets_yr"]["exact_HK10_minus_float64_HK10"] == -3825318549237268480
    assert bp["e1a_f01_verified"] is True
    assert bp["e1a_f02_verified"] is True
    assert bp["ematrix_uses_strict_lt_7p8e34"] is True

    # Independent exact-Fraction boundary sanity checks
    assert exact_point_class(EXACT_TAU_SK) == "AT_THRESHOLD_NOT_EXCLUDED"
    assert exact_point_class(EXACT_TAU_SK - 1) == "EXCLUDED_NOW"
    assert exact_point_class(EXACT_TAU_HK10) == "HYPERK_10YR_FALSIFIABLE"
    assert exact_point_class(EXACT_TAU_HK10 + 1) == "BEYOND_HYPERK_10YR"
    assert exact_interval_class(EXACT_TAU_SK, EXACT_TAU_SK) == "AT_THRESHOLD_NOT_EXCLUDED"
    assert exact_interval_class(EXACT_TAU_SK - 10**18, EXACT_TAU_SK - 1) == "ALREADY_EXCLUDED"

    for f in summary["findings"]:
        assert f["verified"] is True, f"Finding {f['id']} not verified"


def test_05_lean_16_theorems_and_six_live_mutations():
    res = verify_lean(run_mutations=True)
    assert res["status"] == "PASS"
    assert res["pure_init"] is True
    assert res["theorem_count"] == 16
    assert res["warnings"] == 0
    assert res["sorry_count"] == 0
    assert res["native_decide_count"] == 0
    assert set(res["axioms_used"]).issubset({"propext", "Classical.choice", "Quot.sound"})
    assert res["mutations_tested"] == 6
    assert res["mutations_killed"] == 6


def test_06_every_leaf_handoff_tamper_detection():
    handoff = parse_strict_json(HANDOFF_PATH.read_bytes())
    ref_bytes = canonical_bytes(handoff)
    summary_sha = hashlib.sha256(SUMMARY_PATH.read_bytes()).hexdigest()
    assert handoff["audit_gate_sha256"] == FROZEN_AUDIT_GATE_SHA256
    assert handoff["audit_summary_sha256"] == summary_sha
    assert handoff["verdict"] == "AMENDED-WITH-MAJOR-CORRECTIONS"
    assert handoff["counts"] == {"critical": 0, "major": 2, "minor": 3, "open": 2, "verified_pass": 8}

    leaves = list(_leaf_paths(handoff))
    assert len(leaves) >= 40
    for path in leaves:
        mutant = copy.deepcopy(handoff)
        _set(mutant, path, _mutate_leaf(_get(mutant, path)))
        assert canonical_bytes(mutant) != ref_bytes, f"Tamper undetected at {path}"


def test_07_figures_arial_only_and_security_hygiene():
    assert PNG_PATH.exists() and PNG_PATH.stat().st_size > 20000
    assert PDF_PATH.exists() and PDF_PATH.stat().st_size > 10000
    fonts = verify_pdf_fonts(PDF_PATH)
    assert all(f.split("+")[-1].startswith("Arial") for f in fonts)

    banned = "".join(chr(c) for c in (111, 114, 120))
    sec_pat = re.compile(
        r"HF_TOKEN|TINKER_API_KEY|WANDB_API_KEY|OPENAI_API_KEY|ANTHROPIC_API_KEY|GEMINI_API_KEY|launch\.json",
        re.I,
    )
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
        if path.name not in {"audit_verify.py", "test_audit.py"}:
            assert not sec_pat.search(text), f"Security pattern hit in {path.name}"
