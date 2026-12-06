"""Comprehensive verification, mutation, tamper, and hygiene test suite for X25-A-U2T3."""

from __future__ import annotations

import copy
import hashlib
import math
import re
from pathlib import Path

import mpmath as mp
import pytest

from audit_verify import (
    FROZEN_AUDIT_GATE_SHA256,
    GATE_PATH,
    HANDOFF_PATH,
    SUMMARY_PATH,
    S_avg_exact,
    S_opp_exact,
    S_same_exact,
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
    assert gate["audit_id"] == "X25-A-U2T3"
    assert parse_strict_json(GATE_PATH.read_bytes()) == gate
    with pytest.raises(ValueError, match="Non-RFC-8259"):
        parse_strict_json(b'{"x": NaN}')
    with pytest.raises(ValueError, match="Duplicate JSON"):
        parse_strict_json(b'{"x": 1, "x": 2}')
    tampered = tmp_path / "design_gate.json"
    tampered.write_bytes(GATE_PATH.read_bytes().replace(b"X25-A-U2T3", b"X25-A-TAMP"))
    assert hashlib.sha256(tampered.read_bytes()).hexdigest() != FROZEN_AUDIT_GATE_SHA256


def test_02_dynamic_four_class_verdict_reachability():
    assert classify_audit_verdict(0, 0, 0) == "CONFIRMED-EXACT"
    assert classify_audit_verdict(0, 0, 2) == "CONFIRMED-WITH-MINOR-NOTES"
    assert classify_audit_verdict(0, 1, 0) == "AMENDED-WITH-MAJOR-CORRECTIONS"
    assert classify_audit_verdict(1, 0, 0) == "AMENDED-WITH-CRITICAL-CORRECTIONS"
    with pytest.raises(ValueError):
        classify_audit_verdict(-1, 0, 0)
    with pytest.raises(ValueError):
        classify_audit_verdict(True, 0, 0)


def test_03_provenance_pins_immutability_and_hygiene():
    summary = parse_strict_json(SUMMARY_PATH.read_bytes())
    prov = summary["provenance"]
    assert prov["baseline_ancestor_ok"] is True
    assert prov["quarantine_all_excluded"] is True
    assert prov["pinned_sha256_count"] == 8
    assert prov["all_8_pins_match"] is True
    assert prov["unit2_design_gate_immutable_vs_f3b687e"] is True
    assert prov["results_sha256_manifest_ok"] is True
    assert prov["security_scan_hits"] == []
    assert prov["f02_missing_dup_key_guard_verified"] is True


def test_04_symbolic_qft_closed_forms_moments_67_entries_and_f01():
    summary = parse_strict_json(SUMMARY_PATH.read_bytes())
    qft = summary["symbolic_qft_and_closed_forms"]

    cd = qft["cd_identity_proof"]
    assert all(cd.values()), f"CD identity proof had False entries: {cd}"
    assert len(cd) == 11

    cf = qft["closed_forms_verified"]
    assert cf["diff_same_exact_symbolic_match"] is True
    assert cf["diff_opp_exact_symbolic_match"] is True
    assert cf["max_quadrature_rel_err_60d"] < 1e-50

    mom = qft["dispersive_moments_exact"]
    assert mom["same"]["n1"] == "4/45"
    assert mom["same"]["n1_over_4pow"] == "1/45"
    assert mom["opp"]["n1"] == "LOG_DIVERGENT"
    assert mom["avg"]["n1"] == "LOG_DIVERGENT"
    assert mom["same"]["n2"] == mom["opp"]["n2"] == mom["avg"]["n2"] == "52/1575"
    assert mom["same"]["n2_over_4pow"] == "13/6300"
    assert mom["same"]["n3"] == "76/4725"
    assert mom["opp"]["n3"] == "8/675"
    assert mom["avg"]["n3"] == "22/1575"
    assert mom["same"]["n4"] == "3328/363825"
    assert mom["opp"]["n4"] == "1984/363825"
    assert mom["avg"]["n4"] == "2656/363825"
    assert qft["n2_crossing_sum_rule_equality"] is True

    t67 = qft["target_67_entries_verification"]
    assert t67["overall_67_max_rel_err"] < 1e-29
    assert t67["threshold_18_max_rel_err"] < 1e-29
    assert t67["uv_15_max_rel_err"] < 1e-29
    assert t67["exponents_3_max_rel_err"] < 1e-29
    assert t67["uv_slopes_3_max_rel_err"] < 1e-29
    assert all(v < 1e-29 for v in t67["mutations_24_max_rel_err"].values())
    assert t67["frozen_outcome_if_run_confirmed_FAIL"] is True

    f01 = qft["linear_vs_helicity_f01_probe"]
    assert f01["f01_import_time_53bit_truncation_verified"] is True
    assert f01["rel_err_vs_exact_08_03"] > 1e-16
    assert f01["rel_err_vs_f64_08_03"] < 1e-29

    # Independent high-precision closed-form sanity checks
    with mp.workdps(60):
        b_th = mp.mpf("1e-5")
        assert abs(S_same_exact(b_th) / (b_th**3 / 3) - 1) < mp.mpf("1e-9")
        assert abs(S_opp_exact(b_th) / (8 * b_th**5 / 15) - 1) < mp.mpf("1e-9")
        b_uv = mp.mpf(1) - mp.mpf("1e-12")
        assert abs(S_opp_exact(b_uv) - mp.mpf(2) / 3) < mp.mpf("1e-9")
        assert abs(S_avg_exact(b_uv) - mp.mpf(1) / 3) < mp.mpf("1e-9")
        b_mid = mp.mpf("0.7")
        L_mid = mp.log((1 + b_mid) / (1 - b_mid))
        diff_expected = b_mid * (9 - 7 * b_mid**2) / 3 - 3 * (1 - b_mid**2) / 2 * L_mid
        assert abs((S_opp_exact(b_mid) - S_same_exact(b_mid)) - diff_expected) < mp.mpf("1e-55")

    for f in summary["findings"]:
        assert f["verified"] is True, f"Finding {f['id']} not verified"


def test_05_lean_18_theorems_and_six_live_mutations():
    res = verify_lean(run_mutations=True)
    assert res["status"] == "PASS"
    assert res["pure_init"] is True
    assert res["theorem_count"] == 18
    assert res["warnings"] == 0
    assert res["sorry_count"] == 0
    assert res["admit_count"] == 0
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
    assert handoff["verdict"] == "CONFIRMED-WITH-MINOR-NOTES"
    assert handoff["counts"] == {"critical": 0, "major": 0, "minor": 2, "open": 2, "verified_pass": 8}

    leaves = list(_leaf_paths(handoff))
    assert len(leaves) >= 35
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
