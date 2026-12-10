"""Offline verification and negative-control tests for Paper 0."""

from __future__ import annotations

import copy
import json
from pathlib import Path
import subprocess
import sys

import pytest

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parent.parent
REPO = ROOT.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from audit_prose import CATEGORIES, findings, scan
from reproduce import check_figure_fonts_and_rasters, run_check
from telemetry_audit import DEFAULT_BASE, count_visual_map_nodes, verify_invariants


def test_full_offline_reproduce_check() -> None:
    run_check(REPO, ROOT, DEFAULT_BASE)


def test_reproduce_cli_exit_zero() -> None:
    res = subprocess.run(
        [sys.executable, "-B", str(ROOT / "reproduce.py"), "--check"],
        cwd=ROOT,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        encoding="utf-8",
        check=False,
    )
    assert res.returncode == 0, res.stdout
    assert "PASS" in res.stdout


def test_editorial_and_hygiene_scan_clean() -> None:
    totals, problems = scan(ROOT, include_pdfs=True)
    assert not problems, "\n".join(problems)
    assert all(totals[cat] == 0 for cat in CATEGORIES)


def test_editorial_scanner_catches_negative_controls() -> None:
    short_tok = "".join(["o", "r", "x"])
    priv_path = "/" + "Users" + "/alice/secret.db"
    fake_ip = ".".join(["100", "76", "107", "42"])

    cases = [
        ("This result is crucial for physics.", ".tex", "prose"),
        ("We do not only verify, but also celebrate.", ".tex", "prose"),
        ("In Wave 55 and PR #123 we ran Task-0.", ".tex", "jargon"),
        (f"Internal client {short_tok} ran locally.", ".py", "short_token"),
        (r"\begin{itemize}\item one\end{itemize}", ".tex", "tex_lists"),
        ("Range 1\u201310 in markdown.", ".md", "markdown_dashes"),
        (f"Loaded from {priv_path}", ".json", "private_path"),
        (f"Host {fake_ip} responded.", ".json", "ip_address"),
    ]
    for text, suffix, expected_cat in cases:
        cats = {cat for cat, _ln, _m in findings(text, suffix)}
        assert expected_cat in cats, f"missed {expected_cat} in {text!r}"


def test_telemetry_invariants_reject_tamper() -> None:
    telemetry_path = ROOT / "results" / "campaign_telemetry_waves1_55.json"
    base_payload = json.loads(telemetry_path.read_text(encoding="utf-8"))
    verify_invariants(base_payload, REPO, DEFAULT_BASE)

    bad_io = copy.deepcopy(base_payload)
    bad_io["sqlite_telemetry"]["campaign_project"]["tokens"]["total_io"] += 1
    with pytest.raises(ValueError, match="total_io"):
        verify_invariants(bad_io, REPO, DEFAULT_BASE)

    bad_vbm = copy.deepcopy(base_payload)
    bad_vbm["gigalean_live_summary"]["vbm_writes"] = 1
    with pytest.raises(ValueError, match="VBM"):
        verify_invariants(bad_vbm, REPO, DEFAULT_BASE)


def test_figure_fonts_and_zero_rasters() -> None:
    check_figure_fonts_and_rasters(ROOT / "figures")


def test_visual_map_node_counter_matches_v16() -> None:
    raw = subprocess.check_output(
        [
            "git",
            "-C",
            str(REPO),
            "show",
            f"{DEFAULT_BASE}:presentations/mit-2026-12-01/campaign_visual_map_v16.html",
        ]
    ).decode("utf-8", errors="replace")
    counts = count_visual_map_nodes(raw)
    assert counts == {"base_nodes": 236, "appended_nodes": 16, "total_nodes": 252}
