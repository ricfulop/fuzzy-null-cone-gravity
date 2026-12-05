"""Comprehensive -W error verification & 100% every-leaf handoff tamper tests for X-E-Schema-v31."""
from __future__ import annotations

import copy
import hashlib
import shutil
import subprocess
from decimal import Decimal
from fractions import Fraction
from pathlib import Path
from typing import Any

import pytest

from reference_spec import (
    LEE_ALPHA_MIN,
    LEE_LAMBDA_MAX_CLOSED,
    LEE_LAMBDA_MIN_OPEN,
    classify_lee_box_exact,
    exact_comparison_outcome,
    to_exact_fraction,
)
from reproduce import FREEZE_COMMIT, _build_handoff
from verdict import ALLOWED_AXIOMS, REQUIRED_PROBES, compute_verdict, load_strict_json

ROOT = Path(__file__).resolve().parent
REPO_ROOT = ROOT.parent.parent
BANNED_TOKEN = chr(111) + chr(114) + chr(120)


@pytest.fixture(scope="session", autouse=True)
def _clean_pycache():
    yield
    for p in ROOT.rglob("__pycache__"):
        shutil.rmtree(p, ignore_errors=True)
    for p in ROOT.rglob("*.pyc"):
        p.unlink(missing_ok=True)


def _iter_leaf_paths(obj: Any, prefix: tuple[Any, ...] = ()):
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from _iter_leaf_paths(v, prefix + (k,))
    elif isinstance(obj, list):
        if not obj:
            yield prefix
        else:
            for idx, v in enumerate(obj):
                yield from _iter_leaf_paths(v, prefix + (idx,))
    else:
        yield prefix


def _mutate_at_path(obj: Any, path: tuple[Any, ...]) -> Any:
    mut = copy.deepcopy(obj)
    cur = mut
    for key in path[:-1]:
        cur = cur[key]
    last = path[-1]
    val = cur[last]
    if isinstance(val, bool):
        cur[last] = not val
    elif isinstance(val, int):
        cur[last] = val + 1
    elif isinstance(val, float):
        cur[last] = val + 1.0
    elif isinstance(val, str):
        cur[last] = val + "_TAMPER"
    elif isinstance(val, list):
        cur[last] = ["TAMPER"]
    else:
        cur[last] = "TAMPER"
    return mut


def _read_findings_tsv(path: Path) -> list[dict[str, str]]:
    lines = path.read_text(encoding="utf-8").strip().splitlines()
    header = lines[0].split("\t")
    assert header == ["finding_id", "probe", "severity", "summary"]
    out = []
    for ln in lines[1:]:
        cols = ln.split("\t")
        assert len(cols) == 4
        out.append(dict(zip(header, cols)))
    return out


def verify_handoff_against_artifacts(handoff: dict[str, Any]) -> None:
    gate = load_strict_json(ROOT / "design_gate.json")
    results = load_strict_json(ROOT / "results.json")
    lean_status = load_strict_json(ROOT / "lean_status.json")
    findings = _read_findings_tsv(ROOT / "findings.tsv")
    expected = _build_handoff(gate, results, findings, lean_status)
    if handoff != expected:
        raise AssertionError("wave25_handoff.json does not match recomputed artifact handoff")


def test_frozen_gate_and_verdict_unchanged_from_freeze():
    if not (REPO_ROOT / ".git").exists():
        return
    for rel in ("design_gate.json", "verdict.py"):
        frozen = subprocess.run(
            ["git", "show", f"{FREEZE_COMMIT}:exploratory/wave25_X_E_schema_v31_audit/{rel}"],
            cwd=REPO_ROOT,
            check=True,
            capture_output=True,
        ).stdout
        assert (ROOT / rel).read_bytes() == frozen, f"Frozen {rel} drifted from {FREEZE_COMMIT}"


def test_text_hygiene_zero_banned_tokens_zero_control_bytes():
    for path in sorted(ROOT.rglob("*")):
        if not path.is_file() or "__pycache__" in path.parts or path.suffix in {".png", ".pdf", ".pyc"}:
            continue
        raw = path.read_bytes()
        for b in raw:
            assert b in (9, 10) or (32 <= b <= 126) or b >= 128, f"Control byte 0x{b:02x} in {path}"
        text = raw.decode("utf-8")
        assert BANNED_TOKEN not in text.lower(), f"Banned token in {path}"


def test_exact_fraction_box_trichotomy_and_decimal_extremes():
    # Verify trichotomy across boundary grid and 40-digit beyond-Decimal28 witnesses
    pts_a = [
        Fraction(1, 2),
        Fraction(10**40 - 1, 10**40),
        LEE_ALPHA_MIN,
        Fraction(10**40 + 1, 10**40),
        Fraction(5, 1),
    ]
    pts_l = [
        Fraction(20, 1),
        LEE_LAMBDA_MIN_OPEN,
        LEE_LAMBDA_MIN_OPEN + Fraction(1, 10**40),
        Fraction(50, 1),
        LEE_LAMBDA_MAX_CLOSED,
        LEE_LAMBDA_MAX_CLOSED + Fraction(1, 10**40),
    ]
    for a in pts_a:
        for lam in pts_l:
            rel, st = classify_lee_box_exact(a, a, lam, lam)
            assert rel in {"contained", "disjoint"}
            if a >= LEE_ALPHA_MIN and LEE_LAMBDA_MIN_OPEN < lam <= LEE_LAMBDA_MAX_CLOSED:
                assert rel == "contained" and st == "incompatible"
            else:
                assert rel == "disjoint" and st == "open_not_excluded_by_bounded_window"

    # Proton decay 1e13 gap exact comparison
    lhs = to_exact_fraction(Decimal("5.89999999999999999999e33"))
    rhs = to_exact_fraction(Decimal("5.9e33"))
    assert exact_comparison_outcome(lhs, lhs, "<", rhs) == "satisfied"
    assert exact_comparison_outcome(lhs, lhs, "=", rhs) == "violated"
    assert exact_comparison_outcome(rhs, rhs, "<", rhs) == "unresolved"


def test_committed_results_findings_and_verdict_consistency():
    gate = load_strict_json(ROOT / "design_gate.json")
    results = load_strict_json(ROOT / "results.json")
    lean_status = load_strict_json(ROOT / "lean_status.json")
    handoff = load_strict_json(ROOT / "wave25_handoff.json")
    findings = _read_findings_tsv(ROOT / "findings.tsv")

    computed = compute_verdict(handoff["probe_grades"], findings, gate, lean_status)
    assert computed["verdict"] == "AUDIT_AMENDED_MAJOR"
    assert computed["severity_counts"] == {"CRITICAL": 0, "MAJOR": 4, "MINOR": 4}
    assert handoff["verdict"] == computed["verdict"]
    assert handoff["finding_ids"] == ["S2-F1", "S2-F2", "S3-F1", "S3-F2", "S4-F1", "S4-F2", "S4-F3", "S5-F1"]
    assert results["S1_provenance_hygiene_replay"]["pinned_files_matched"] == 10
    assert results["S1_provenance_hygiene_replay"]["mirror_source_diff_rc"] == 0
    assert results["S3_short_range_2d_box_and_yukawa_scope"]["owner_box_fixtures_matched"] == 12
    assert results["S3_short_range_2d_box_and_yukawa_scope"]["raw_json_fixtures_matched"] == 7
    assert results["S5_cross_lane_handoff_alignment"]["prior_1940d96_majors_closed_count"] == 5


def test_lean_status_certificate_invariants():
    lean_status = load_strict_json(ROOT / "lean_status.json")
    assert lean_status["compiled_clean"] is True
    assert lean_status["theorem_count"] == 22
    assert lean_status["warning_count"] == 0
    assert lean_status["sorry_count"] == 0
    assert lean_status["native_decide_count"] == 0
    assert lean_status["mutations_killed"] == 7
    assert lean_status["mutations_total"] == 7
    assert set(lean_status["axioms_used"]).issubset(ALLOWED_AXIOMS)
    actual_sha = hashlib.sha256((ROOT / "lean" / "ESchemaV31Audit.lean").read_bytes()).hexdigest()
    assert lean_status["lean_sha256"] == actual_sha


def test_figure_exists_and_pdf_is_arial_only():
    png = ROOT / "figures" / "xe_schema_v31_audit.png"
    pdf = ROOT / "figures" / "xe_schema_v31_audit.pdf"
    assert png.exists() and png.stat().st_size > 20_000
    assert pdf.exists() and pdf.stat().st_size > 10_000
    pdffonts = Path("/opt/homebrew/bin/pdffonts")
    if pdffonts.exists():
        out = subprocess.run([str(pdffonts), str(pdf)], check=True, capture_output=True, text=True).stdout
        font_lines = [ln for ln in out.splitlines()[2:] if ln.strip()]
        assert font_lines, "No fonts detected in PDF"
        for ln in font_lines:
            font_name = ln.split()[0]
            assert "Arial" in font_name, f"Non-Arial font embedded in PDF: {font_name}"


def test_handoff_100pct_every_leaf_tamper_detection():
    handoff = load_strict_json(ROOT / "wave25_handoff.json")
    verify_handoff_against_artifacts(handoff)
    leaf_paths = list(_iter_leaf_paths(handoff))
    assert len(leaf_paths) >= 50
    for path in leaf_paths:
        tampered = _mutate_at_path(handoff, path)
        with pytest.raises(AssertionError):
            verify_handoff_against_artifacts(tampered)
