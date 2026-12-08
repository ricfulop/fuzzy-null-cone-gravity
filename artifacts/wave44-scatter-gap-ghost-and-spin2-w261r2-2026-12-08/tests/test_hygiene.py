"""Hygiene, PDF-stream, Arial-font, 300-dpi PNG, git-scope, freeze, and mirror tests."""
from __future__ import annotations

import sys
from pathlib import Path

LANE = Path(__file__).resolve().parents[1]
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import common as C  # noqa: E402
import hygiene as HYG  # noqa: E402


def test_live_hygiene_git_freeze_and_mirror() -> None:
    res = HYG.run_hygiene(check_mirror=True, write_output=False)
    assert res["hygiene_clean"] is True, (
        res["lane_scan"]["violations"],
        res["mirror_scan"]["violations"],
    )
    assert res["all_scope_ok"] is True, (res["git"], res["pins"])
    assert res["git"]["branch_ok"] is True
    assert res["git"]["base_commit_ancestor_ok"] is True
    assert res["git"]["freeze_commit_ancestor_ok"] is True
    assert res["git"]["all_quarantined_excluded"] is True
    assert res["git"]["file_scope_ok"] is True
    assert res["git"]["frozen_gate_unchanged"] is True
    assert res["pins"]["all_pins_ok"] is True
    assert res["pins"]["amd01_accepted_ok"] is True
    assert res["mirror_comparison"]["mirror_identical"] is True, res["mirror_comparison"]["diffs"]


def test_figures_arial_only_and_300dpi() -> None:
    fa = C.read_json(C.RESULTS / "figures_audit.json")
    assert fa["all_figures_ok"] is True
    assert set(fa["figures"].keys()) == {
        "fig1_s1_gap_ghost_amplification",
        "fig2_s2_scattering_and_w261r2",
    }
    for info in fa["figures"].values():
        assert info["arial_only"] is True
        assert info["all_embedded"] is True
        assert info["dpi_300_ok"] is True
        assert info["pdf_banned_token_free"] is True
        assert info["png_banned_token_free"] is True
        assert info["ok"] is True
        assert (C.FIGURES / info["pdf"]).exists()
        assert (C.FIGURES / info["png"]).exists()


def test_honest_scope_and_report_present() -> None:
    report = LANE / "report.md"
    assert report.exists()
    text = report.read_text(encoding="utf-8")
    assert C.BANNED_TOKEN not in text.lower()
    assert "PARTIAL_S1_OR_S2_ONLY" in text
    assert "625/36" in text
    assert "W26-1R2" in text
    assert "ADMISSIBLE" in text
    assert "Open Limits" in text
