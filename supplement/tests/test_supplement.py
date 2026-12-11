"""Offline pytest verification suite for the NCQG Master Technical Supplementary Reference."""

from __future__ import annotations

import sys
from pathlib import Path

sys.dont_write_bytecode = True

SUPP_DIR = Path(__file__).resolve().parent.parent
if str(SUPP_DIR) not in sys.path:
    sys.path.insert(0, str(SUPP_DIR))

import reproduce  # noqa: E402


def test_required_deliverables_exist() -> None:
    required = [
        "README.md",
        "ncqg_technical_supplementary.tex",
        "references_supp.bib",
        "ncqg_technical_supplementary.pdf",
        "reproduce.py",
        "tests/test_supplement.py",
    ]
    for rel in required:
        assert (SUPP_DIR / rel).is_file(), f"Missing deliverable: {rel}"


def test_pinned_numerical_and_ledger_parity() -> None:
    report = reproduce.verify_pinned_parity()
    assert report["lean_baseline_total"] == 9361
    assert report["lean_frontier_added"] == 208
    assert report["lean_merged_total"] == 9569
    assert report["lean_historical_tally"] == 9587
    assert report["fortress_rejected"] == 137
    assert report["formal_pins"] == 12
    assert report["formal_pin_declarations"] == 320
    assert report["datasets"] == 40
    assert report["data_files"] == 17


def test_algebraic_and_gaunt_identities() -> None:
    report = reproduce.verify_algebraic_identities()
    assert report["paper2_gaunt_tuples_verified"] is True
    assert report["exact_rational_identities"] is True
    assert report["paper1_channel_bound_verified"] is True
    assert report["paper6_partial_trace_verified"] is True
    assert report["frontier_algebraic_identities_verified"] is True


def test_prose_source_and_pdf_hygiene() -> None:
    report = reproduce.verify_hygiene()
    assert report["violations"] == 0
    assert any(name.endswith(".tex") for name in report["scanned"])
    assert any(name.endswith(".bib") for name in report["scanned"])
    assert any(name.endswith(".md") for name in report["scanned"])
    assert any(name.endswith(".py") for name in report["scanned"])
    assert any("pdftotext" in name for name in report["scanned"])


def test_clean_deterministic_pdf_rebuild() -> None:
    report = reproduce.build_pdf(overwrite_target=False)
    assert reproduce.PAGE_MIN <= report["pages"] <= reproduce.PAGE_MAX
    assert report["log_issues"] == 0
    assert report["bibtex_issues"] == 0
    assert report["text_matches_checked_in"] is True


def test_git_custody_and_clean_tree() -> None:
    report = reproduce.verify_git_custody()
    assert report["forbidden_ancestors_checked"] == 4
    assert report["stray_files"] == 0
