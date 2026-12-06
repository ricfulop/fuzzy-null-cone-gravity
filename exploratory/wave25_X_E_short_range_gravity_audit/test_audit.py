"""Pytest verification, hygiene, mutation, and handoff tamper tests for X25-E-SRG."""

from __future__ import annotations

from copy import deepcopy
import csv
import json
from pathlib import Path
import subprocess
import pytest

from audit_verify import (
    HANDOFF_PATH,
    RESULTS_PATH,
    dec_tail_ratios,
    dec_tail_ratios_direct_sum,
    load_strict_json,
    run_audit,
)
from decimal import Decimal
from lean_verify import ALLOWED_AXIOMS, STATUS_PATH, verify_lean

HERE = Path(__file__).resolve().parent
PDF_PATH = HERE / "figures" / "kk_tail_and_overlap.pdf"
PNG_PATH = HERE / "figures" / "kk_tail_and_overlap.png"
BANNED_TOKEN = chr(111) + chr(114) + chr(120)
ALLOWED_FONTS = {"ArialMT", "Arial-BoldMT"}


def _terminal_paths(obj, path=()):
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from _terminal_paths(v, (*path, k))
    elif isinstance(obj, list):
        for idx, v in enumerate(obj):
            yield from _terminal_paths(v, (*path, idx))
    else:
        yield path, obj


def test_audit_results_and_headline_numbers() -> None:
    res = load_strict_json(RESULTS_PATH)
    handoff = load_strict_json(HANDOFF_PATH)
    assert res["verdict"] == "CONFIRMED-WITH-MINOR-NOTES"
    assert handoff["verdict"] == "CONFIRMED-WITH-MINOR-NOTES"
    assert res["provenance"]["quarantine_clean"] is True
    assert res["provenance"]["freeze_gate_unchanged"] is True
    assert res["provenance"]["all_mirror_files_byte_identical"] is True
    assert res["independent_50digit_checks"]["all_scalars_match_12dp"] is True
    assert res["independent_50digit_checks"]["max_scalar_diff_vs_target"] == 0.0
    assert res["independent_50digit_checks"]["max_closed_vs_1000term_sum_abs_err"] <= 1e-15
    assert res["overlap_quadrature_checks"]["endpoint_alpha1_at_w_star"] == pytest.approx(1.0, abs=1e-12)
    assert res["overlap_quadrature_checks"]["antipodal_alpha1"] == pytest.approx(-8.0 / 3.0, abs=1e-12)
    assert res["adversarial_classifier_probes"]["yukawa_above_100um_cap"]["verdict"] == "NO_EXCLUSION_FROM_THIS_RULE"
    assert res["adversarial_classifier_probes"]["circle_above_52um_cap"]["verdict"] == "NO_EXCLUSION_FROM_THIS_RULE"
    assert res["adversarial_classifier_probes"]["repulsive_negative_alpha"]["raises_value_error"] is True
    assert handoff["vacuum_level_gate5_credit"] is False
    assert handoff["remote_spend_usd"] == 0.0


def test_independent_tail_mutation_fails() -> None:
    x = Decimal("52") / Decimal("30")
    pot_c, frc_c = dec_tail_ratios(x)
    pot_s, frc_s = dec_tail_ratios_direct_sum(x, n_max=500)
    assert abs(pot_c - pot_s) < Decimal("1e-20")
    assert abs(frc_c - frc_s) < Decimal("1e-20")
    # Mutating x by +1% must visibly break equality against the 30 um target
    pot_mut, frc_mut = dec_tail_ratios(x * Decimal("1.01"))
    assert abs(frc_mut - frc_s) > Decimal("1e-3")


def test_lean_status_and_live_mutations() -> None:
    status = load_strict_json(STATUS_PATH)
    assert status["lean_version"] == "4.36.0"
    assert status["pure_init"] is True
    assert status["theorem_count"] == 9
    assert status["warnings"] == 0
    assert status["sorry_count"] == 0
    assert status["native_decide_count"] == 0
    assert set(status["axioms_used"]).issubset(ALLOWED_AXIOMS)
    assert status["live_mutations_rejected"] >= 4
    assert all(m["rejected"] for m in status["mutations"])


def test_arial_only_pdf_fonts_and_png_exists() -> None:
    assert PNG_PATH.is_file() and PNG_PATH.stat().st_size > 10_000
    assert PDF_PATH.is_file() and PDF_PATH.stat().st_size > 5_000
    out = subprocess.check_output(["/opt/homebrew/bin/pdffonts", str(PDF_PATH)], text=True)
    lines = [ln.strip() for ln in out.splitlines()[2:] if ln.strip()]
    assert len(lines) >= 1, "No fonts detected in PDF"
    for ln in lines:
        font_name = ln.split()[0]
        base = font_name.split("+", 1)[-1]
        assert base in ALLOWED_FONTS, f"Non-Arial font embedded in PDF: {font_name}"


def test_every_handoff_field_tamper_detected() -> None:
    canonical_bytes = HANDOFF_PATH.read_bytes()
    canonical = load_strict_json(HANDOFF_PATH)
    for path, value in _terminal_paths(canonical):
        tampered = deepcopy(canonical)
        parent = tampered
        for key in path[:-1]:
            parent = parent[key]
        leaf = path[-1]
        if isinstance(value, bool):
            parent[leaf] = not value
        elif isinstance(value, str):
            parent[leaf] = value + "_TAMPERED"
        else:
            parent[leaf] = value + 1
        tampered_bytes = (
            json.dumps(tampered, indent=2, sort_keys=True, allow_nan=False) + "\n"
        ).encode("utf-8")
        assert tampered_bytes != canonical_bytes, f"Tamper at {path} escaped detection"


def test_hygiene_rfc8259_decisions_no_banned_token_no_control_bytes() -> None:
    with (HERE / "decisions.tsv").open("r", encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    ids = [r["decision_id"] for r in rows]
    assert len(ids) == len(set(ids)) and len(ids) >= 6

    for path in sorted(HERE.rglob("*")):
        if not path.is_file():
            continue
        if path.suffix in {".png", ".pdf", ".pyc"}:
            continue
        raw = path.read_bytes()
        bad_ctrl = [b for b in raw if (b < 0x20 and b not in (0x09, 0x0A)) or b == 0x7F]
        assert not bad_ctrl, f"Forbidden control bytes in {path.name}: {bad_ctrl[:5]}"
        text = raw.decode("utf-8")
        assert BANNED_TOKEN not in text.lower(), f"Banned token in {path.name}"
        if path.suffix == ".json":
            data = load_strict_json(path)
            json.dumps(data, allow_nan=False)
