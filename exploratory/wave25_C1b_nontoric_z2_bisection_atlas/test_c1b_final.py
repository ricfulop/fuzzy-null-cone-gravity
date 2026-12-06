"""Final Task F4 & End-to-End Integrity Test Suite for Wave 25 C1b.

Verifies:
  1. Pure-Init Lean 4.36.0 certificate status (28 theorems, 0 Classical.choice, 12/12 mutations).
  2. AST-audited zero-import pure-stdlib cross-check (144/144 bases, 0 residuals).
  3. Publication figure existence and Arial-only PDF embedding (0 skips).
  4. reproduce.py --check full handoff, frozen D00/D02 pin integrity, and hygiene.
  5. 100% exhaustive leaf-tamper test across every leaf in wave25_c1b_handoff.json.
"""
from __future__ import annotations

import copy
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
from typing import Any

import reproduce as rep

LANE_DIR = Path(__file__).resolve().parent


def _sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def test_f4_lean_certificate_status_and_pin() -> None:
    st_path = LANE_DIR / "results" / "f4_lean_status.json"
    lean_path = LANE_DIR / "lean" / "C1bAtlasCert.lean"
    assert st_path.is_file() and lean_path.is_file()
    st = json.loads(st_path.read_text(encoding="utf-8"))
    assert st["import_count"] == 0
    assert st["theorem_count"] == 28
    assert st["classical_choice_count"] == 0
    assert st["forbidden_axioms_found"] == []
    assert st["zero_warnings_sorry"] is True
    assert st["mutations_total"] == 12
    assert st["mutations_rejected"] == 12
    assert st["lean_file_sha256"] == _sha256(lean_path)
    assert all(a in {"propext", "Quot.sound"} for a in st["all_axioms_used"])


def test_f4_zero_import_crosscheck() -> None:
    zi_path = LANE_DIR / "results" / "f4_zero_import_crosscheck.json"
    assert zi_path.is_file()
    zi = json.loads(zi_path.read_text(encoding="utf-8"))
    assert zi["passed"] is True
    assert zi["zero_lane_imports_verified"] is True
    assert zi["total_candidates_checked"] == 615
    assert zi["admissible_bases_recomputed"] == 144
    assert zi["max_chi_y4_residual"] == 0
    assert zi["max_kbar_cubed_residual"] == 0
    assert zi["max_n_d3_residual"] == "0"
    assert zi["all_144_chi_quarter_integer_mod24"] is True
    assert zi["b1_exact_replay_verified"] is True
    assert all(zi["primes_verified"].values())
    assert len(zi["tower_7_pairs_verified"]) == 7


def test_f4_figure_exists_and_arial_only() -> None:
    pdf_p = LANE_DIR / "figures" / "c1b_atlas_overview.pdf"
    png_p = LANE_DIR / "figures" / "c1b_atlas_overview.png"
    svg_p = LANE_DIR / "figures" / "c1b_atlas_overview.svg"
    for p in (pdf_p, png_p, svg_p):
        assert p.is_file() and p.stat().st_size > 5000, f"Missing or tiny figure {p}"

    pdffonts = shutil.which("pdffonts")
    if pdffonts:
        out = subprocess.run([pdffonts, str(pdf_p)], capture_output=True, text=True, check=True).stdout
        font_lines = [ln.strip() for ln in out.splitlines()[2:] if ln.strip()]
        assert len(font_lines) >= 1, f"No fonts reported in PDF:\n{out}"
        for ln in font_lines:
            fname = ln.split()[0]
            assert "Arial" in fname, f"Non-Arial font embedded in PDF: {fname}"
    else:
        raw = pdf_p.read_bytes()
        assert b"Arial" in raw
        for bad in (b"DejaVu", b"STIX", b"CMR", b"CMMI"):
            assert bad not in raw


def test_reproduce_check_passes_cleanly() -> None:
    handoff = json.loads((LANE_DIR / "wave25_c1b_handoff.json").read_text(encoding="utf-8"))
    errs = rep.check_handoff_dict(handoff, LANE_DIR)
    assert errs == [], f"reproduce check failed: {errs}"
    assert handoff["verdict"] == "C1B_OBSTRUCTED_SCOPED"
    assert handoff["scope_locks"] == {
        "link3_full_pass_claimed": False,
        "link4_day0_pass_claimed": False,
        "gate_5_credit": "OPEN",
        "moduli_stabilization_claimed": False,
    }


def _collect_leaf_paths(obj: Any, prefix: tuple[Any, ...] = ()) -> list[tuple[Any, ...]]:
    paths: list[tuple[Any, ...]] = []
    if isinstance(obj, dict):
        for k, v in obj.items():
            paths.extend(_collect_leaf_paths(v, prefix + (k,)))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            paths.extend(_collect_leaf_paths(v, prefix + (i,)))
    else:
        paths.append(prefix)
    return paths


def _mutate_leaf(obj: Any, path: tuple[Any, ...]) -> None:
    cur = obj
    for key in path[:-1]:
        cur = cur[key]
    last = path[-1]
    val = cur[last]
    if isinstance(val, bool):
        cur[last] = not val
    elif isinstance(val, int):
        cur[last] = val + 1
    elif isinstance(val, str):
        cur[last] = val + "_TAMPERED"
    elif val is None:
        cur[last] = "TAMPERED"
    else:
        cur[last] = "TAMPERED"


def test_exhaustive_100pct_leaf_tamper_on_handoff() -> None:
    handoff = json.loads((LANE_DIR / "wave25_c1b_handoff.json").read_text(encoding="utf-8"))
    expected = rep.compute_expected_handoff(LANE_DIR)
    leaves = _collect_leaf_paths(handoff)
    assert len(leaves) >= 80, f"Expected substantial handoff schema, got {len(leaves)} leaves"

    caught = 0
    for path in leaves:
        tampered = copy.deepcopy(handoff)
        _mutate_leaf(tampered, path)
        errs = rep._diff_json(expected, tampered)
        assert len(errs) >= 1, f"Leaf tamper went undetected at path {path}!"
        caught += 1
    assert caught == len(leaves)
