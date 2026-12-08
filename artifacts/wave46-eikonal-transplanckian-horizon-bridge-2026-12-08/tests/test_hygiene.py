"""Hygiene, PDF-stream, figures, git-scope, freeze-immutability, and mirror tests
for W46-EIKONAL-BRIDGE."""
from __future__ import annotations

import sys
from pathlib import Path

LANE = Path(__file__).resolve().parents[1]
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import common as C  # noqa: E402
import hygiene as HYG  # noqa: E402


def test_git_baseline_quarantine_scope_and_freeze() -> None:
    inv = HYG.check_git_invariants()
    assert inv["branch_ok"] is True
    assert inv["base_commit_is_ancestor"] is True
    assert inv["freeze_commit_is_ancestor"] is True
    assert inv["quarantine_clean"] is True
    assert inv["file_scope_clean"] is True, f"Out-of-scope files: {inv['out_of_scope_files']}"
    assert inv["frozen_gate_unchanged"] is True


def test_pinned_w45_inputs_verified() -> None:
    pins = C.verify_pinned_inputs()
    assert pins["all_pins_ok"] is True


def test_lane_and_mirror_hygiene_and_byte_identity() -> None:
    res = HYG.run_hygiene(require_mirror=True, write_output=False)
    assert res["lane_scan"]["clean"] is True, f"Lane violations: {res['lane_scan']['violations']}"
    assert res["mirror_scan"]["clean"] is True, f"Mirror violations: {res['mirror_scan']['violations']}"
    assert res["mirror_comparison"]["identical"] is True
    assert all(res["flags"].values())


def test_figures_arial_only_300dpi_and_clean() -> None:
    fa = C.read_json(C.RESULTS / "figures_audit.json")
    assert fa["all_figures_ok"] is True
    assert len(fa["figures"]) == 3
    for key, row in fa["figures"].items():
        assert row["arial_only"] is True, f"{key} fonts: {row['pdf_fonts']}"
        assert row["dpi_300_ok"] is True, f"{key} dpi: {row['png_info']}"
        assert row["clean_bytes"] is True
        assert (C.FIGURES / row["pdf"]).exists()
        assert (C.FIGURES / row["png"]).exists()
