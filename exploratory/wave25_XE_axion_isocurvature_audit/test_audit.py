"""Comprehensive verification, mutation, figure-font, Lean, and tamper suite."""

from __future__ import annotations

import copy
import csv
import hashlib
import json
import math
import os
import re
import shutil
import struct
import subprocess
from pathlib import Path
from typing import Any

import pytest

import lean_check
import reproduce
import verdict

HERE = Path(__file__).resolve().parent
FREEZE_GATE_SHA256 = "fcf6b5f89544e45a10bfbefaa67e194e30077c65b72a2283a1d3ed3da842108a"
FREEZE_VERDICT_SHA256 = "613bc38fca1fb1a9a227b67db98d0f6973be384dd88580103027c6f943d8946b"
BANNED_TOKEN = chr(111) + chr(114) + chr(120)
ALLOWED_PDF_FONTS = frozenset({"ArialMT", "Arial-BoldMT"})


def _strict_constant(name: str) -> None:
    raise ValueError(f"Non-RFC-8259 JSON constant: {name}")


def _load_json(path: Path) -> Any:
    raw = path.read_text(encoding="utf-8")
    assert "NaN" not in raw and "Infinity" not in raw, f"Forbidden constant in {path}"
    return json.loads(raw, parse_constant=_strict_constant)


def _walk_leaves(obj: Any, prefix: str = "") -> list[tuple[str, Any]]:
    leaves: list[tuple[str, Any]] = []
    if isinstance(obj, dict):
        for k, v in sorted(obj.items()):
            p = f"{prefix}.{k}" if prefix else k
            leaves.extend(_walk_leaves(v, p))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            leaves.extend(_walk_leaves(v, f"{prefix}[{i}]"))
    else:
        leaves.append((prefix, obj))
    return leaves


def _set_leaf(obj: Any, path_str: str, new_val: Any) -> None:
    parts = re.findall(r"[^.\[\]]+|\[\d+\]", path_str)
    cur = obj
    for tok in parts[:-1]:
        idx = int(tok[1:-1]) if tok.startswith("[") else tok
        cur = cur[idx]
    last_tok = parts[-1]
    last_idx = int(last_tok[1:-1]) if last_tok.startswith("[") else last_tok
    cur[last_idx] = new_val


def _verify_handoff_against_results(handoff: dict[str, Any], results: dict[str, Any], gate_sha: str) -> bool:
    expected = reproduce.build_handoff_from_results(results, gate_sha)
    if set(handoff.keys()) != set(expected.keys()):
        return False
    for path_str, exp_val in _walk_leaves(expected):
        parts = re.findall(r"[^.\[\]]+|\[\d+\]", path_str)
        cur = handoff
        try:
            for tok in parts:
                idx = int(tok[1:-1]) if tok.startswith("[") else tok
                cur = cur[idx]
        except (KeyError, IndexError, TypeError):
            return False
        if isinstance(exp_val, float):
            if not isinstance(cur, (int, float)) or isinstance(cur, bool):
                return False
            if not math.isclose(float(cur), exp_val, rel_tol=1e-12, abs_tol=0.0):
                return False
        elif cur != exp_val or type(cur) is not type(exp_val):
            return False
    return True


def _read_png_dpi(png_path: Path) -> tuple[int, int]:
    data = png_path.read_bytes()
    assert data[:8] == b"\x89PNG\r\n\x1a\n"
    pos = 8
    while pos < len(data):
        length = struct.unpack(">I", data[pos : pos + 4])[0]
        ctype = data[pos + 4 : pos + 8]
        chunk = data[pos + 8 : pos + 8 + length]
        if ctype == b"pHYs":
            x_ppm, y_ppm, unit = struct.unpack(">IIB", chunk)
            assert unit == 1, "PNG pHYs unit must be meters"
            return round(x_ppm * 0.0254), round(y_ppm * 0.0254)
        pos += 12 + length
    raise AssertionError("PNG pHYs DPI chunk missing")


@pytest.fixture(scope="session", autouse=True)
def _teardown_pycache():
    yield
    for p in list(HERE.rglob("*.pyc")):
        p.unlink(missing_ok=True)
    for d in list(HERE.rglob("__pycache__")):
        shutil.rmtree(d, ignore_errors=True)


def test_freeze_files_unchanged() -> None:
    gate_sha = hashlib.sha256((HERE / "design_gate.json").read_bytes()).hexdigest()
    verdict_sha = hashlib.sha256((HERE / "verdict.py").read_bytes()).hexdigest()
    assert gate_sha == FREEZE_GATE_SHA256
    assert verdict_sha == FREEZE_VERDICT_SHA256


def test_no_banned_tokens_or_control_bytes_anywhere() -> None:
    text_suffixes = {".json", ".py", ".md", ".tsv", ".lean"}
    for path in HERE.rglob("*"):
        if not path.is_file() or path.suffix not in text_suffixes:
            continue
        raw = path.read_bytes()
        bad = [
            (i, b)
            for i, b in enumerate(raw)
            if (b < 0x20 and b not in (0x09, 0x0A)) or b == 0x7F
        ]
        assert not bad, f"Control byte in {path.relative_to(HERE)}: {bad[:5]}"
        txt = raw.decode("utf-8").lower()
        assert BANNED_TOKEN not in txt, f"Banned token in {path.relative_to(HERE)}"


def test_decisions_tsv_complete_and_unique() -> None:
    tsv_path = HERE / "decisions.tsv"
    with tsv_path.open("r", encoding="utf-8", newline="") as handle:
        rows = list(csv.reader(handle, delimiter="\t"))
    assert rows[0] == ["id", "decision", "reason"]
    ids = [r[0] for r in rows[1:]]
    assert len(ids) >= 8
    assert len(ids) == len(set(ids))


def test_all_json_artifacts_strict_rfc8259() -> None:
    for rel in ("design_gate.json", "audit_handoff.json", "results/audit_results.json", "results/lean_status.json"):
        obj = _load_json(HERE / rel)
        assert isinstance(obj, dict)


def test_audit_results_verdict_and_headline_verified() -> None:
    results = _load_json(HERE / "results" / "audit_results.json")
    handoff = _load_json(HERE / "audit_handoff.json")
    recomputed = verdict.compute_audit_verdict(results["verdict"]["probe_grades"])
    assert recomputed == results["verdict"]
    assert _verify_handoff_against_results(handoff, results, FREEZE_GATE_SHA256)

    p3 = results["probes"]["P3_independent_numeric_replay"]
    assert p3["max_rel_diff"] < 1e-14
    assert p3["interval_stress_benchmark"]["total_points"] == 80000
    assert p3["interval_stress_benchmark"]["violations"] == 0

    p4 = results["probes"]["P4_adversarial_edge_and_physics_scope"]
    assert p4["bool_subclass_leak"] is True
    assert p4["missing_pq_restoration_guard"] is True
    assert p4["linearization_false_exclusion"] is True
    assert p4["false_exclusion_counterexample"]["target_class"] == "EXCLUDED"
    assert p4["false_exclusion_counterexample"]["exact_class"] == "SURVIVES_CURRENT"
    assert results["verdict"]["overall_verdict"] == "AMENDED"


def test_lean_live_compile_and_status() -> None:
    lean_status = _load_json(HERE / "results" / "lean_status.json")
    assert lean_status["passed"] is True
    assert lean_status["pure_init_only"] is True
    assert lean_status["exit_code"] == 0
    assert lean_status["warning_count"] == 0
    assert lean_status["has_sorry"] is False
    assert lean_status["has_native_decide"] is False
    assert lean_status["axioms_valid"] is True
    assert lean_status["mutations_killed"] >= 4
    assert lean_status["theorem_count"] == 16

    # Live re-compile of unmutated Lean file (without duplicating all 5 slow mutations)
    proc = lean_check._run_lean(lean_check.LEAN_FILE)
    assert proc.returncode == 0
    assert "warning:" not in (proc.stdout + proc.stderr).lower()
    axioms_map = lean_check._parse_axioms(proc.stdout)
    assert set(axioms_map.keys()) == set(lean_check.EXPECTED_THEOREMS)
    used_axioms = {ax for axs in axioms_map.values() for ax in axs}
    assert used_axioms.issubset(lean_check.ALLOWED_AXIOMS)


def test_figure_png_dpi_and_arial_only_pdf_fonts() -> None:
    png_path = HERE / "figures" / "axion_isocurvature_corridor_audit.png"
    pdf_path = HERE / "figures" / "axion_isocurvature_corridor_audit.pdf"
    assert png_path.is_file() and pdf_path.is_file()
    dpi_x, dpi_y = _read_png_dpi(png_path)
    assert (dpi_x, dpi_y) == (300, 300)

    proc = subprocess.run(
        ["/opt/homebrew/bin/pdffonts", str(pdf_path)],
        capture_output=True,
        text=True,
        check=True,
    )
    lines = [ln for ln in proc.stdout.splitlines()[2:] if ln.strip()]
    assert lines, "No fonts listed by pdffonts"
    fonts = set()
    for ln in lines:
        raw_name = ln.split()[0]
        base_name = raw_name.split("+", 1)[1] if "+" in raw_name else raw_name
        fonts.add(base_name)
    assert fonts.issubset(ALLOWED_PDF_FONTS), f"Disallowed fonts in PDF: {fonts}"


def test_verdict_mutation_sensitivity_on_measured_findings() -> None:
    results = _load_json(HERE / "results" / "audit_results.json")
    grades = copy.deepcopy(results["verdict"]["probe_grades"])
    assert verdict.compute_audit_verdict(grades)["overall_verdict"] == "AMENDED"

    # Mutate key finding: remove P4 major defects -> CONFIRMED-WITH-CORRECTIONS
    grades_no_major = copy.deepcopy(grades)
    grades_no_major["P4_adversarial_edge_and_physics_scope"] = "CONFIRMED_WITH_CORRECTIONS"
    assert verdict.compute_audit_verdict(grades_no_major)["overall_verdict"] == "CONFIRMED-WITH-CORRECTIONS"

    # Mutate all minor corrections to PASS -> CONFIRMED
    grades_all_pass = {k: "VERIFIED_PASS" for k in verdict.PROBE_IDS}
    assert verdict.compute_audit_verdict(grades_all_pass)["overall_verdict"] == "CONFIRMED"

    # Mutate P3 numeric replay to critical -> REFUTED
    grades_crit = copy.deepcopy(grades)
    grades_crit["P3_independent_numeric_replay"] = "CRITICAL_DEFECT"
    assert verdict.compute_audit_verdict(grades_crit)["overall_verdict"] == "REFUTED"


_SAMPLE_HANDOFF = _load_json(HERE / "audit_handoff.json")
_ALL_HANDOFF_LEAVES = _walk_leaves(_SAMPLE_HANDOFF)


@pytest.mark.parametrize("leaf_path,orig_val", _ALL_HANDOFF_LEAVES)
def test_exhaustive_handoff_leaf_tamper_detected(leaf_path: str, orig_val: Any) -> None:
    results = _load_json(HERE / "results" / "audit_results.json")
    handoff = _load_json(HERE / "audit_handoff.json")
    assert _verify_handoff_against_results(handoff, results, FREEZE_GATE_SHA256)

    tampered = copy.deepcopy(handoff)
    if isinstance(orig_val, bool):
        new_val: Any = not orig_val
    elif isinstance(orig_val, int):
        new_val = orig_val + 1
    elif isinstance(orig_val, float):
        new_val = (orig_val * 1.0001) if orig_val != 0.0 else 1e-6
    elif isinstance(orig_val, str):
        new_val = orig_val + "-TAMPERED"
    else:
        new_val = "TAMPERED"
    _set_leaf(tampered, leaf_path, new_val)
    assert not _verify_handoff_against_results(tampered, results, FREEZE_GATE_SHA256)
