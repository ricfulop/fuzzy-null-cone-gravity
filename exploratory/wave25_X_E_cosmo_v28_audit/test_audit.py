"""Comprehensive verification, mutation, tamper, and hygiene test suite for X25-E-COSMO-V28."""

from __future__ import annotations

import copy
import hashlib
import math
import re
from pathlib import Path

import pytest

from audit_verify import (
    FROZEN_AUDIT_GATE_SHA256,
    GATE_PATH,
    HANDOFF_PATH,
    SUMMARY_PATH,
    classify_audit_verdict,
    classify_interval,
    classify_joint,
    classify_point,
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
    assert gate["audit_id"] == "X25-E-COSMO-V28"
    assert parse_strict_json(GATE_PATH.read_bytes()) == gate
    with pytest.raises(ValueError, match="Non-RFC-8259"):
        parse_strict_json(b'{"x": NaN}')
    with pytest.raises(ValueError, match="Duplicate JSON"):
        parse_strict_json(b'{"x": 1, "x": 2}')
    tampered = tmp_path / "design_gate.json"
    tampered.write_bytes(GATE_PATH.read_bytes().replace(b"X25-E-COSMO-V28", b"X25-E-COSMO-TMP"))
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


def test_03_provenance_pins_isolated_replay_and_findings():
    summary = parse_strict_json(SUMMARY_PATH.read_bytes())
    prov = summary["provenance"]
    assert prov["baseline_ancestor_ok"] is True
    assert prov["quarantine_all_excluded"] is True
    assert prov["pinned_sha256_count"] == 9
    assert prov["all_9_pins_match"] is True
    assert prov["strict_json_all_pinned_ok"] is True
    assert prov["security_scan_hits"] == []
    assert prov["isolated_pytest_passed"] == 22
    assert prov["isolated_pytest_22_ok"] is True
    assert prov["f01_missing_hooks_static"] is True
    assert prov["f01_live_dup_and_overflow_accepted"] is True
    for f in summary["findings"]:
        assert f["verified"] is True, f"Finding {f['id']} not verified"


def test_04_primary_pdfs_116_fixtures_100d_derived_and_t32():
    summary = parse_strict_json(SUMMARY_PATH.read_bytes())
    v28 = summary["v28_exact_audit"]

    ps = v28["primary_sources_verified"]
    assert ps["nufit6_2410_05380v2_table1_match"] is True
    assert ps["desi_dr2_2503_14744v3_13_values_match"] is True

    fx = v28["fixtures_116_exact_fraction_replay"]
    assert fx["total_fixtures"] == 116
    assert fx["rows_count"] == 29
    assert fx["rows_flag_checks"] == 203
    assert fx["box_fixtures_count"] == 30
    assert fx["interval_fixtures_count"] == 43
    assert fx["subregion_probes_count"] == 14
    assert fx["mismatches_count"] == 0
    assert fx["all_116_exact_match"] is True

    de = v28["derived_expected_100d"]
    assert de["values_decimal_max_abs_err"] < 1e-60
    assert de["box_edges_checked"] == 26
    assert de["box_edges_max_abs_err"] < 1e-41
    assert all(v < 1e-40 for v in de["box_roots_abs_err"].values())
    assert de["f60_and_24d_brackets_all_exact"] is True

    bt = v28["boundaries_and_t32"]
    assert bt["all_6_boundary_references_match"] is True
    assert bt["i05_i11_upper_edges_verified"]["I05"]["straddles_S_max"] is True
    assert bt["i05_i11_upper_edges_verified"]["I11"]["straddles_S_max"] is True
    assert bt["t32_total_pairs_exact"] == 218
    assert bt["t32_total_pairs_binary64"] == 216
    assert bt["json_float_token_count"] == 68
    assert v28["f02_v28_metadata_and_ref_nits"]["all_three_verified"] is True

    # Independent live edge sanity checks on zero-import classifier
    with pytest.raises(TypeError):
        classify_point("NO", "LCDM", 0.08)
    with pytest.raises(ValueError):
        classify_point("NO", "LCDM", "0.0674", "0.0225")
    assert classify_point("NO", "LCDM", "0.101") == "UNRESOLVED_CONTACT"
    assert classify_point("NO", "LCDM", "0.105") == "UNRESOLVED_CONVENTION"
    assert classify_point("NO", "LCDM", "0.1051") == "KILLED_OSC_95"
    assert classify_interval("NO", "LCDM", "0.1005", "0.1025", "0.0225") == "UNRESOLVED_INTERVAL"
    assert (
        classify_joint(
            "NO",
            "LCDM",
            "0.0600",
            "0.067500000000000000000000000009",
            "0.022500000000000000000000000003",
            "0.022500000000000000000000000004",
        )
        == "FAIL_OSC"
    )


def test_05_lean_20_theorems_and_six_live_mutations():
    res = verify_lean(run_mutations=True)
    assert res["status"] == "PASS"
    assert res["pure_init"] is True
    assert res["theorem_count"] == 20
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
