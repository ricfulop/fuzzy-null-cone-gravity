"""Comprehensive -W error verification & 100% every-leaf handoff tamper tests for X-U2-T1."""
from __future__ import annotations

import copy
import hashlib
import shutil
import subprocess
from pathlib import Path
from typing import Any

import pytest

from qft_independent import bw_exact_60d
from reproduce import FREEZE_COMMIT, _build_handoff
from verdict import ALLOWED_AXIOMS, compute_verdict, load_strict_json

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
        cur[last] = val + 1.0 if val != 0.0 else 1.0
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
        raise AssertionError("wave25_handoff.json mismatch against recomputed artifacts")


def test_frozen_gate_and_verdict_unchanged_from_freeze():
    if not (REPO_ROOT / ".git").exists():
        return
    for rel in ("design_gate.json", "verdict.py"):
        frozen = subprocess.run(
            ["git", "show", f"{FREEZE_COMMIT}:exploratory/wave25_X_U2_T1_photon_control_audit/{rel}"],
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


def test_60d_helicity_average_identity():
    for r_str in ("4.5", "10", "1e4"):
        d = bw_exact_60d(r_str)
        assert d["unpol_vs_hel_avg_rel_err"] < 1e-55
        assert d["pp_over_pm_ratio"] > 0.0


def test_committed_results_findings_and_verdict_consistency():
    gate = load_strict_json(ROOT / "design_gate.json")
    results = load_strict_json(ROOT / "results.json")
    lean_status = load_strict_json(ROOT / "lean_status.json")
    handoff = load_strict_json(ROOT / "wave25_handoff.json")
    findings = _read_findings_tsv(ROOT / "findings.tsv")

    computed = compute_verdict(handoff["probe_grades"], findings, gate, lean_status)
    assert computed["verdict"] == "AUDIT_CONFIRMED_WITH_MINOR_NOTES"
    assert computed["severity_counts"] == {"CRITICAL": 0, "MAJOR": 0, "MINOR": 3}
    assert handoff["verdict"] == computed["verdict"]
    assert handoff["finding_ids"] == ["U2-F1", "U3-F1", "U4-F1"]
    assert results["U1_provenance_hygiene_replay"]["pinned_files_matched"] == 7
    assert results["U1_provenance_hygiene_replay"]["regen_results_byte_identical"] is True
    assert results["U2_independent_symbolic_qft_and_helicity"]["bw_closed_form_integral_exact"] is True
    assert results["U2_independent_symbolic_qft_and_helicity"]["mostly_plus_signature_exact_match"] is True
    assert results["U2_independent_symbolic_qft_and_helicity"]["swap_unpol_pointwise_invariant"] is True
    assert results["U3_60digit_numerical_and_ward_verification"]["within_1e_28_audit_bar"] is True
    assert results["U4_implementation_and_mutation_audit"]["im_over_alpha2_non_circular"] is True
    assert results["U4_implementation_and_mutation_audit"]["fail_verdict_reachable_live"] is True


def test_lean_status_certificate_invariants():
    lean_status = load_strict_json(ROOT / "lean_status.json")
    assert lean_status["compiled_clean"] is True
    assert lean_status["theorem_count"] == 23
    assert lean_status["warning_count"] == 0
    assert lean_status["sorry_count"] == 0
    assert lean_status["native_decide_count"] == 0
    assert lean_status["mutations_killed"] == 7
    assert lean_status["mutations_total"] == 7
    assert set(lean_status["axioms_used"]).issubset(ALLOWED_AXIOMS)
    actual_sha = hashlib.sha256((ROOT / "lean" / "PhotonControlAudit.lean").read_bytes()).hexdigest()
    assert lean_status["lean_sha256"] == actual_sha


def test_figure_exists_and_pdf_is_arial_only():
    png = ROOT / "figures" / "xu2_t1_photon_control_audit.png"
    pdf = ROOT / "figures" / "xu2_t1_photon_control_audit.pdf"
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
    assert len(leaf_paths) >= 45
    for path in leaf_paths:
        tampered = _mutate_at_path(handoff, path)
        with pytest.raises(AssertionError):
            verify_handoff_against_artifacts(tampered)
