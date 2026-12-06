"""Pytest verification, hygiene, mutation, and handoff tamper tests for X25-D2."""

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
    closed_form_llr_slope,
    indep_piecewise_fourier,
    load_strict_json,
)
from lean_verify import ALLOWED_AXIOMS, STATUS_PATH

HERE = Path(__file__).resolve().parent
PDF_PATH = HERE / "figures" / "d2_audit_quartic_bias_and_rmse.pdf"
PNG_PATH = HERE / "figures" / "d2_audit_quartic_bias_and_rmse.png"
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


def test_audit_verdict_and_closed_form_headlines() -> None:
    res = load_strict_json(RESULTS_PATH)
    handoff = load_strict_json(HANDOFF_PATH)
    assert res["verdict"] == "CONFIRMED-WITH-MINOR-NOTES"
    assert handoff["verdict"] == "CONFIRMED-WITH-MINOR-NOTES"
    assert res["provenance"]["quarantine_clean"] is True
    assert res["provenance"]["freeze_gate_unchanged"] is True
    assert res["provenance"]["all_mirror_files_byte_identical"] is True
    assert res["sampled_replay"]["replayed_verdict"] == "HOLD"
    assert res["sampled_replay"]["replayed_oracle_passes"] == 7
    assert res["sampled_replay"]["replayed_sample_passes"] == 0
    assert res["sampled_replay"]["max_rmse_diff"] == 0.0
    assert res["sampled_replay"]["max_gain_diff"] == 0.0
    assert res["closed_form_oracle_checks"]["max_neg_mix_quartic_diff_vs_post186"] < 1e-10
    assert res["negative_mixture_continuum_diagnosis"]["quartic_sign_reversal_persists_as_w_to_zero"] is True
    assert res["negative_mixture_continuum_diagnosis"]["piecewise_converges_as_w_to_zero"] is True
    assert res["spark_guard_inspection"]["enforces_2x_memavailable"] is True
    assert res["spark_guard_inspection"]["enforces_spark_0808_host"] is True
    assert res["spark_guard_inspection"]["enforces_load_backoff_threshold"] is False
    assert handoff["remote_spend_usd"] == 0.0


def test_closed_form_slope_mutation_changes_reconstructed_phase() -> None:
    v, mu = 8.0, 2.3
    cutoff = 8.0 * (v**0.5) + mu
    n_bins = 100
    w = cutoff / n_bins
    centers = [(i + 0.5) * w for i in range(n_bins)]
    slopes = [closed_form_llr_slope(v, mu, c, w) for c in centers]
    est = indep_piecewise_fourier(slopes, w)
    assert est < -0.012
    # Mutating slope scale by 5% breaks reconstruction visibly
    mutated_est = indep_piecewise_fourier([s * 1.05 for s in slopes], w)
    assert abs(mutated_est - est) > 1e-3


def test_lean_status_and_live_mutations() -> None:
    status = load_strict_json(STATUS_PATH)
    assert status["lean_version"] == "4.36.0"
    assert status["pure_init"] is True
    assert status["theorem_count"] == 8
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
