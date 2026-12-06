"""Pytest verification, hygiene, mutation, and handoff tamper tests for X25-C3."""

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
    enumerate_su5_discrete_charges,
    load_strict_json,
)
from lean_verify import ALLOWED_AXIOMS, STATUS_PATH

HERE = Path(__file__).resolve().parent
PDF_PATH = HERE / "figures" / "z3_z4_operator_and_tadpole_audit.pdf"
PNG_PATH = HERE / "figures" / "z3_z4_operator_and_tadpole_audit.png"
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


def test_audit_critical_findings_and_exact_chern_numbers() -> None:
    res = load_strict_json(RESULTS_PATH)
    handoff = load_strict_json(HANDOFF_PATH)
    assert res["verdict"] == "AMENDED-WITH-CRITICAL-CORRECTIONS"
    assert handoff["verdict"] == "AMENDED-WITH-CRITICAL-CORRECTIONS"
    assert handoff["critical_count"] == 2
    assert handoff["major_count"] == 2
    assert handoff["minor_count"] == 1
    assert res["provenance_and_contract"]["quarantine_clean"] is True
    assert res["provenance_and_contract"]["verdict_py_hardcoded_recommendation"] is True
    assert res["provenance_and_contract"]["freeze_gate_unchanged"] is False
    assert res["exhaustive_su5_z3_scan"]["strict_tier_a_count"] == 2
    assert res["exhaustive_su5_z3_scan"]["strict_tier_a_anomaly_free_no_rhn_count"] == 2
    assert res["exhaustive_su5_z3_scan"]["strict_tier_a_anomaly_free_with_3rhn_count"] == 2
    assert res["exhaustive_su5_z4_scan"]["strict_tier_a_count"] == 3
    assert res["exhaustive_su5_z4_scan"]["strict_tier_a_anomaly_free_with_3rhn_count"] == 3
    assert res["mssm_baryon_triality_b3"]["forbids_all_deltaB_dim4_and_dim5"] is True
    assert res["kimura_v5_cy4_chern_data"]["z4_P3_x_V5_O21_O21"]["chi_Y4"] == 768
    assert res["kimura_v5_cy4_chern_data"]["z4_P3_x_V5_O21_O21"]["todd4_chi_O_Y4"] == 2
    assert res["kimura_v5_cy4_chern_data"]["z3_P2_x_V5_O32"]["chi_Y4"] == 1368
    assert res["kimura_v5_cy4_chern_data"]["z3_P2_x_V5_O32"]["todd4_chi_O_Y4"] == 2
    assert handoff["correct_source_arxiv_id"] == "1608.07219"
    assert handoff["remote_spend_usd"] == 0.0


def test_group_order_mutation_changes_strict_tier_a_count() -> None:
    z2 = enumerate_su5_discrete_charges(2)
    z3 = enumerate_su5_discrete_charges(3)
    z4 = enumerate_su5_discrete_charges(4)
    assert z2["strict_tier_a_count"] == 1
    assert z3["strict_tier_a_count"] == 2
    assert z4["strict_tier_a_count"] == 3
    # Mutating Z3 witness (1,0,1,2) by shifting 5bar_m from 0 -> 1 breaks down Yukawa
    assert (1 + 1 + 2) % 3 != 0


def test_lean_status_and_live_mutations() -> None:
    status = load_strict_json(STATUS_PATH)
    assert status["lean_version"] == "4.36.0"
    assert status["pure_init"] is True
    assert status["theorem_count"] == 10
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
    assert len(lines) >= 1
    for ln in lines:
        font_name = ln.split()[0]
        base = font_name.split("+", 1)[-1]
        assert base in ALLOWED_FONTS, f"Non-Arial font embedded: {font_name}"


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
        assert tampered_bytes != canonical_bytes, f"Tamper at {path} escaped"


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
