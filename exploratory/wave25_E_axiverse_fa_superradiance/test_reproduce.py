"""End-to-end verification, Lean check, pdffonts, and exhaustive every-leaf handoff tamper tests."""

from __future__ import annotations

import copy
import csv
import math
import shutil
import struct
import subprocess
import sys
from pathlib import Path
from typing import Any

import pytest

LANE_DIR = Path(__file__).resolve().parent
if str(LANE_DIR) not in sys.path:
    sys.path.insert(0, str(LANE_DIR))

import lean_check  # noqa: E402
import reproduce  # noqa: E402
import verdict  # noqa: E402

BANNED_TOKEN = (chr(111) + chr(114) + chr(120)).lower()
FROZEN_GATE_SHA256 = "b01857af259bd12ed67b08492c5b3ba8b603afdcd0c855a3af1cff7559709268"
VERDICT_FREEZE_SHA256 = "bab361e52ab8a2967e58198a8f6cc664e890fc766a59958acec5348ddbaad990"
FREEZE_COMMIT = "67e39a20d3a81ce9aa9762fc38b91b1f6ddfb312"


@pytest.fixture(scope="session", autouse=True)
def cleanup_pycache() -> None:
    yield
    for pycache in LANE_DIR.rglob("__pycache__"):
        shutil.rmtree(pycache, ignore_errors=True)
    for pyc in LANE_DIR.rglob("*.pyc"):
        pyc.unlink(missing_ok=True)


def _iter_leaf_paths(obj: Any, prefix: tuple[Any, ...] = ()) -> list[tuple[tuple[Any, ...], Any]]:
    leaves: list[tuple[tuple[Any, ...], Any]] = []
    if isinstance(obj, dict):
        for k, v in obj.items():
            leaves.extend(_iter_leaf_paths(v, prefix + (k,)))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            leaves.extend(_iter_leaf_paths(v, prefix + (i,)))
    else:
        leaves.append((prefix, obj))
    return leaves


def _mutate_at_path(obj: Any, path: tuple[Any, ...]) -> Any:
    copied = copy.deepcopy(obj)
    cur = copied
    for key in path[:-1]:
        cur = cur[key]
    last = path[-1]
    val = cur[last]
    if isinstance(val, bool):
        cur[last] = not val
    elif isinstance(val, int):
        cur[last] = val + 1 if val != 0 else 1
    elif isinstance(val, float):
        cur[last] = val * 1.0001 + 1e-12 if val != 0.0 else 1e-6
    elif isinstance(val, str):
        cur[last] = val + "_tampered"
    else:
        cur[last] = "tampered_null"
    return copied


def _verify_handoff_matches_expected(observed: dict[str, Any], expected: dict[str, Any]) -> None:
    obs_leaves = dict(_iter_leaf_paths(observed))
    exp_leaves = dict(_iter_leaf_paths(expected))
    assert set(obs_leaves.keys()) == set(exp_leaves.keys()), "Handoff schema keys mismatch"
    for path, exp_val in exp_leaves.items():
        obs_val = obs_leaves[path]
        if isinstance(exp_val, float) and isinstance(obs_val, float):
            assert math.isclose(obs_val, exp_val, rel_tol=1e-12, abs_tol=1e-18), f"Mismatch at {path}: {obs_val} != {exp_val}"
        else:
            assert obs_val == exp_val, f"Mismatch at {path}: {obs_val!r} != {exp_val!r}"


def test_freeze_immutability_and_git_provenance() -> None:
    assert reproduce.sha256_file(LANE_DIR / "design_gate.json") == FROZEN_GATE_SHA256
    git_gate_bytes = subprocess.check_output(
        ["git", "show", f"{FREEZE_COMMIT}:exploratory/wave25_E_axiverse_fa_superradiance/design_gate.json"],
        cwd=LANE_DIR.parent.parent,
    )
    assert (LANE_DIR / "design_gate.json").read_bytes() == git_gate_bytes, (
        f"design_gate.json mutated after freeze {FREEZE_COMMIT}"
    )

    git_verdict_bytes = subprocess.check_output(
        ["git", "show", f"{FREEZE_COMMIT}:exploratory/wave25_E_axiverse_fa_superradiance/verdict.py"],
        cwd=LANE_DIR.parent.parent,
    )
    import hashlib

    assert hashlib.sha256(git_verdict_bytes).hexdigest() == VERDICT_FREEZE_SHA256
    assert reproduce.sha256_file(LANE_DIR / "verdict.py") != VERDICT_FREEZE_SHA256

    handoff = verdict.load_strict_json(LANE_DIR / "handoff.json")
    assert handoff["verdict_amendment"] == "AMD-01"
    assert handoff["verdict_freeze_sha256"] == VERDICT_FREEZE_SHA256
    assert handoff["verdict_py_sha256"] == reproduce.sha256_file(LANE_DIR / "verdict.py")


def test_folder_hygiene_strict_json_and_decisions() -> None:
    text_suffixes = {".json", ".py", ".tsv", ".md", ".lean"}
    for p in sorted(LANE_DIR.rglob("*")):
        if not p.is_file() or "__pycache__" in p.parts or p.suffix not in text_suffixes:
            continue
        raw = p.read_bytes()
        text = raw.decode("utf-8")
        assert BANNED_TOKEN not in text.lower(), f"Banned token in {p}"
        for idx, b in enumerate(raw):
            if (b < 0x20 and b not in (0x09, 0x0A, 0x0D)) or b == 0x7F:
                pytest.fail(f"Control byte {hex(b)} at {idx} in {p}")
        if p.suffix == ".json":
            verdict.load_strict_json(p)

    with (LANE_DIR / "decisions.tsv").open("r", encoding="utf-8", newline="") as f:
        rows = list(csv.reader(f, delimiter="\t"))
    assert len(rows) >= 13  # header + D01..D12
    ids = [r[0] for r in rows[1:]]
    assert "D12" in ids
    d12_rows = [r for r in rows[1:] if r[0] == "D12"]
    assert len(d12_rows) == 1 and "AMD-01" in "\t".join(d12_rows[0])
    assert len(ids) == len(set(ids))
    assert len(rows[1:]) == len({tuple(r) for r in rows[1:]})


def test_handoff_recomputation_and_exhaustive_leaf_tamper() -> None:
    gate = verdict.load_strict_json(LANE_DIR / "design_gate.json")
    handoff = verdict.load_strict_json(LANE_DIR / "handoff.json")
    lean_status = verdict.load_strict_json(LANE_DIR / "results" / "lean_status.json")

    assert handoff["engine_crosscheck_max_rel_err"] < 1e-11
    assert handoff["gate_5_credit"] == "OPEN"
    assert handoff["vacuum_level_gate5_credit"] is False
    assert handoff["physical_vacua_scored"] == 0
    assert handoff["new_prospective_conditional_tests"] == 0

    recomputed_corridors = reproduce.compute_all_corridors(gate)
    expected = reproduce.build_handoff_payload(
        gate,
        recomputed_corridors,
        lean_status,
        handoff["figure_verification"],
    )
    _verify_handoff_matches_expected(handoff, expected)

    # Every single leaf mutation in handoff.json must fail verification (0 escapes)
    leaves = _iter_leaf_paths(handoff)
    assert len(leaves) >= 120
    for path, _val in leaves:
        tampered = _mutate_at_path(handoff, path)
        with pytest.raises(AssertionError):
            _verify_handoff_matches_expected(tampered, expected)


def test_lean_formalization_live_and_status() -> None:
    lean_status = verdict.load_strict_json(LANE_DIR / "results" / "lean_status.json")
    assert lean_status["exit_code"] == 0
    assert lean_status["pure_init"] is True
    assert lean_status["warnings"] == 0
    assert lean_status["sorry_count"] == 0
    assert lean_status["native_decide_count"] == 0
    assert lean_status["axioms_clean"] is True
    assert lean_status["theorem_count"] == 11
    assert lean_status["live_mutations_failed"] == 4
    assert lean_status["live_mutations_total"] == 4

    # Live recompile of AxiverseBounds.lean directly
    proc = lean_check._run_lean(LANE_DIR / "lean" / "AxiverseBounds.lean")
    assert proc.returncode == 0
    assert "warning:" not in (proc.stdout + proc.stderr).lower()


def test_figures_png_dpi_and_pdf_arial_fonts() -> None:
    for stem in ("fig1_bhsr_fa_corridor", "fig2_string_tau_and_ula_filter"):
        png_path = LANE_DIR / "figures" / f"{stem}.png"
        pdf_path = LANE_DIR / "figures" / f"{stem}.pdf"
        assert png_path.exists() and png_path.stat().st_size > 20_000
        assert pdf_path.exists() and pdf_path.stat().st_size > 10_000

        # Check PNG signature and dimensions >= 2000 px wide (300 dpi)
        data = png_path.read_bytes()
        assert data[:8] == b"\x89PNG\r\n\x1a\n"
        width, height = struct.unpack(">II", data[16:24])
        assert width >= 2000 and height >= 1200

        fonts = reproduce.verify_pdf_fonts_arial_only(pdf_path)
        assert set(fonts).issubset({"ArialMT", "Arial-BoldMT"})


def test_report_md_required_sections_and_honesty() -> None:
    rep = (LANE_DIR / "report.md").read_text(encoding="utf-8")
    for required in (
        "VERIFIED_PASS",
        "OPEN",
        "AMD-01",
        "## Honest Open Limits",
        "Zero vacuum-level Gate 5 credit",
    ):
        assert required in rep, f"Missing {required!r} in report.md"
