"""End-to-end tests for Wave 25 A4a: M3 C5 v2.2 replay, Arial-only PDFs, reproduce --check,
input/grade mutations, and EVERY-LEAF tamper tests on wave25_handoff.json.
"""
from __future__ import annotations

import copy
import json
from pathlib import Path
import subprocess
import sys

import pytest

import reproduce as rep
import verdict as v

ROOT = Path(__file__).resolve().parent
M3_JSON = ROOT / "results" / "m3_c5_v22_classify.json"
HANDOFF_JSON = ROOT / "wave25_handoff.json"
PDFFONTS_BIN = Path("/opt/homebrew/bin/pdffonts")


def _load_strict(path: Path) -> dict:
    raw = path.read_text(encoding="utf-8")
    return json.loads(raw, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(f"Non-RFC8259: {c}")))


def _iter_leaf_paths(obj, prefix=()):
    if isinstance(obj, dict):
        for k in sorted(obj.keys()):
            yield from _iter_leaf_paths(obj[k], prefix + (k,))
    elif isinstance(obj, list):
        for i, item in enumerate(obj):
            yield from _iter_leaf_paths(item, prefix + (i,))
    else:
        yield prefix, obj


def _set_leaf(obj, path, new_val):
    cur = obj
    for key in path[:-1]:
        cur = cur[key]
    cur[path[-1]] = new_val


def _mutate_scalar(val):
    if isinstance(val, bool):
        return not val
    if isinstance(val, int):
        return val + 1
    if isinstance(val, float):
        return val + (1e-3 if val == 0.0 else abs(val) * 0.05 + 1e-6)
    if isinstance(val, str):
        return val + "_TAMPERED"
    if val is None:
        return "TAMPERED"
    raise TypeError(f"Unhandled leaf type: {type(val)}")


def test_m3_c5_v22_certified_and_negative_controls():
    m3 = _load_strict(M3_JSON)
    gb = m3["gate_booleans"]
    assert gb == {
        "t6_classified_valid": True,
        "t6_class": "PASS",
        "bare_keyhole_undecided": True,
        "reversed_invalid": True,
        "shifted_outside_nonpass": True,
    }
    assert v.grade_m3_c5(**gb) == "CERTIFIED"

    cls = m3["classifications"]
    assert cls["t6_n8_exact_conversion"]["qualified_class"] == "PASS[REVIEWED-CONVERSION]"
    assert cls["t6_n8_plus_24e_disc_sensitivity"]["qualified_class"] == "PASS[REVIEWED-CONVERSION]"
    assert cls["t6_n8_against_empty_production_registry"]["qualified_class"] == "UNDECIDED[UNVERIFIED]"

    nc = m3["negative_controls"]
    assert nc["NC1_bare_keyhole_unconverted"]["qualified_class"] == "UNDECIDED[UNVERIFIED]"
    assert nc["NC2_reversed_interval"]["qualified_class"] == "INVALID[PARSE]"
    assert nc["NC3_shifted_outside_outer_support"]["qualified_class"] == "REJECT[REVIEWED-CONVERSION]"
    assert nc["NC4_tampered_conversion_missing_shift"]["qualified_class"] == "UNDECIDED[UNVERIFIED]"
    assert m3["extra_checks"]["tampered_conversion_blocked"] is True

    # Corner headroom strictly > 300x inside certified inner wall for both boxes
    assert m3["corner_slack_diagnostics"]["t6_n8_exact"]["min_inner_headroom_factor"] > 300.0
    assert m3["corner_slack_diagnostics"]["t6_n8_plus_24e_disc_sensitivity"]["min_inner_headroom_factor"] > 300.0


def test_m3_grade_mutations():
    m3 = _load_strict(M3_JSON)
    base = m3["gate_booleans"]
    for key in ("t6_classified_valid", "bare_keyhole_undecided", "reversed_invalid", "shifted_outside_nonpass"):
        mut = copy.deepcopy(base)
        mut[key] = False
        assert v.grade_m3_c5(**mut) == "FAIL"
    mut_open = copy.deepcopy(base)
    mut_open["t6_class"] = "UNDECIDED"
    assert v.grade_m3_c5(**mut_open) == "OPEN"
    mut_rej = copy.deepcopy(base)
    mut_rej["t6_class"] = "REJECT"
    assert v.grade_m3_c5(**mut_rej) == "FAIL"


def test_reproduce_check_cli_readonly():
    before = HANDOFF_JSON.read_bytes()
    proc = subprocess.run(
        [sys.executable, "-B", str(ROOT / "reproduce.py"), "--check"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, f"reproduce --check failed: {proc.stdout}\n{proc.stderr}"
    assert "L1D-CERTIFIED-T6-SLICE" in proc.stdout
    assert HANDOFF_JSON.read_bytes() == before


def test_handoff_every_single_leaf_tamper_caught():
    handoff = _load_strict(HANDOFF_JSON)
    assert rep.verify_handoff(handoff) == []
    assert handoff["overall_verdict"] == "L1D-CERTIFIED-T6-SLICE"
    assert handoff["link1_full_pass_granted"] is False

    leaves = list(_iter_leaf_paths(handoff))
    assert len(leaves) >= 70, f"Expected >=70 leaves in handoff, got {len(leaves)}"
    for path, val in leaves:
        tampered = copy.deepcopy(handoff)
        _set_leaf(tampered, path, _mutate_scalar(val))
        errs = rep.verify_handoff(tampered)
        assert len(errs) >= 1, f"Tampering leaf {path} was NOT caught!"


def test_figures_exist_and_arial_only_pdfs():
    pdfs = [
        ROOT / "figures" / "fig1_rho_and_c211_convergence.pdf",
        ROOT / "figures" / "fig2_t6_c5_v22_margins_and_discrepancy.pdf",
    ]
    pngs = [p.with_suffix(".png") for p in pdfs]
    for p in pdfs + pngs:
        assert p.is_file() and p.stat().st_size > 10_000, f"Missing/tiny figure: {p}"

    assert PDFFONTS_BIN.is_file(), f"pdffonts missing at {PDFFONTS_BIN}"
    for pdf in pdfs:
        proc = subprocess.run([str(PDFFONTS_BIN), str(pdf)], capture_output=True, text=True, check=True)
        lines = [ln for ln in proc.stdout.splitlines()[2:] if ln.strip()]
        assert len(lines) >= 1, f"No fonts reported in {pdf}"
        for ln in lines:
            font_name = ln.split()[0]
            assert "Arial" in font_name, f"Non-Arial font {font_name!r} embedded in {pdf}"


def test_report_md_required_sections_and_honest_limits():
    text = (ROOT / "report.md").read_text(encoding="utf-8")
    for token in (
        "L1D-CERTIFIED-T6-SLICE",
        "MAJOR",
        "VERIFIED_PASS",
        "OPEN",
        "Honest Open Limits",
        "link1_full_pass_granted",
        "F-M1-DRESS",
        "0.7937178679922",
        "PASS[REVIEWED-CONVERSION]",
    ):
        assert token in text, f"Missing expected section/token {token!r} in report.md"
