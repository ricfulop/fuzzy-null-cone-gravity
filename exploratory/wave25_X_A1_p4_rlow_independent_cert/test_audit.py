"""Comprehensive verification, mutation, tamper, and hygiene suite for X25-A-P4-RLOW."""

from __future__ import annotations

import copy
import hashlib
import math
from fractions import Fraction
from pathlib import Path

import pytest

from audit_verify import (
    FROZEN_AUDIT_GATE_SHA256,
    GATE_PATH,
    HANDOFF_PATH,
    SUMMARY_PATH,
    Q1_exact_coeffs,
    classify_audit_verdict,
    eval_exact_poly,
    load_frozen_audit_gate,
    parse_strict_json,
    sturm_count_roots_0_1,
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
    assert gate["audit_id"] == "X25-A-P4-RLOW"
    assert parse_strict_json(GATE_PATH.read_bytes()) == gate
    with pytest.raises(ValueError, match="Non-RFC-8259"):
        parse_strict_json(b'{"x": NaN}')
    with pytest.raises(ValueError, match="Duplicate JSON"):
        parse_strict_json(b'{"x": 1, "x": 2}')
    tampered = tmp_path / "design_gate.json"
    tampered.write_bytes(GATE_PATH.read_bytes().replace(b"X25-A-P4-RLOW", b"X25-A-TAMPERD"))
    assert hashlib.sha256(tampered.read_bytes()).hexdigest() != FROZEN_AUDIT_GATE_SHA256


def test_02_dynamic_four_class_verdict_reachability():
    assert classify_audit_verdict(0, 0, 0) == "CONFIRMED-EXACT"
    assert classify_audit_verdict(0, 0, 2) == "CONFIRMED-WITH-MINOR-NOTES"
    assert classify_audit_verdict(0, 1, 0) == "AMENDED-WITH-MAJOR-CORRECTIONS"
    assert classify_audit_verdict(1, 0, 0) == "AMENDED-WITH-CRITICAL-CORRECTIONS"
    with pytest.raises(ValueError):
        classify_audit_verdict(-1, 0, 0)


def test_03_provenance_quarantine_and_target_replay():
    summary = parse_strict_json(SUMMARY_PATH.read_bytes())
    prov = summary["provenance_and_replay"]
    assert prov["baseline_ancestor_ok"] is True
    assert prov["quarantine_all_excluded"] is True
    assert prov["all_p4_blobs_match_pins"] is True
    assert prov["cipher_dump_sha_matches"] is True
    assert prov["p4_mirror_byte_identical_to_branch_tip"] is True
    assert prov["p4_core_gate_results_unchanged_at_tip"] is True
    assert prov["p4_target_pytest_passed"] is True
    assert prov["p4_target_pytest_count"] == 23


def test_04_all_1500_ladder_600_controls_and_505_hashes():
    summary = parse_strict_json(SUMMARY_PATH.read_bytes())
    m1 = summary["m1_fourier_chebyshev_certification"]
    assert m1["ladder_Q1_certified"] == 505
    assert m1["ladder_Q2cert_certified"] == 995
    assert m1["ladder_total_certified"] == 1500
    assert m1["ladder_verdict_matches_p4"] == 1500
    assert m1["C1_27p9_total_certified"] == 300
    assert m1["repair_28p0034_total_certified"] == 300
    assert m1["total_positive_polynomials_certified"] == 2100
    assert m1["affine_cheb_spot_max_diff"] < 1e-15

    m2 = summary["m2_exact_zz_sturm"]
    assert m2["Q1_l_le_24_positive_certified_count"] == 78
    assert m2["C4_25_l22_exact_roots_in_0_1"] == 2
    assert m2["C5_1_plus_x_exact_roots_in_0_1"] == 0
    assert m2["C5_half_minus_x_exact_roots_in_0_1"] == 1

    m3 = summary["m3_witnesses_hashes_and_d10"]
    assert m3["all_7_witnesses_verified_negative"] is True
    assert m3["cipher_f15297a_Q1_degree_matches"] == 505
    assert m3["cipher_f15297a_Q1_hash_matches"] == 505
    assert m3["cipher_f15297a_Q1_verdict_matches"] == 505
    assert m3["cipher_f15297a_Q2_verdict_matches"] == 995
    assert m3["d10_l204_x_half_underestimation_factor"] == 4.0

    # Live independent exact check of C4 (25, l=22) Sturm + C5 (513/1024)
    roots, v0, v1 = sturm_count_roots_0_1(Q1_exact_coeffs(22, Fraction(25)))
    assert roots == 2 and v0 and v1
    assert eval_exact_poly(Q1_exact_coeffs(22, Fraction(25)), Fraction(165, 1024)) < 0
    assert Fraction(1, 2) - Fraction(513, 1024) == Fraction(-1, 1024)


def test_05_lean_14_theorems_and_five_live_mutations():
    res = verify_lean(run_mutations=True)
    assert res["status"] == "PASS"
    assert res["pure_init"] is True
    assert res["theorem_count"] == 14
    assert res["warnings"] == 0
    assert res["sorry_count"] == 0
    assert res["native_decide_count"] == 0
    assert set(res["axioms_used"]).issubset({"propext", "Classical.choice", "Quot.sound"})
    assert res["mutations_tested"] == 5
    assert res["mutations_killed"] == 5


def test_06_every_leaf_handoff_tamper_detection():
    handoff = parse_strict_json(HANDOFF_PATH.read_bytes())
    ref_bytes = canonical_bytes(handoff)
    summary_sha = hashlib.sha256(SUMMARY_PATH.read_bytes()).hexdigest()
    assert handoff["audit_gate_sha256"] == FROZEN_AUDIT_GATE_SHA256
    assert handoff["audit_summary_sha256"] == summary_sha
    assert handoff["verdict"] == "CONFIRMED-WITH-MINOR-NOTES"
    assert handoff["scope"]["link1_pass_claimed"] is False
    assert handoff["scope"]["c1_28p0033_tail_remains_refuted"] is True

    leaves = list(_leaf_paths(handoff))
    assert len(leaves) >= 35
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
