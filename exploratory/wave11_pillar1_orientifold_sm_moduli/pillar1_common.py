#!/usr/bin/env python3
"""Shared IO, physical constants, structural hygiene, and decision-trail utilities for Wave 11 Pillar 1."""

from __future__ import annotations

import csv
import datetime
import json
import math
from pathlib import Path
from typing import Any, Dict

import numpy as np

PKG_DIR = Path(__file__).resolve().parent
FIG_DIR = PKG_DIR / "figures"
DECISIONS_TSV = PKG_DIR / "decisions.tsv"

M_PL_STD_GEV = 1.22089e19
LAMBDA_OBS_LP2 = 2.888e-122
ALPHA_SLOPE_VS = 2.0

M_Z_GEV = 91.1876
ALPHA_EM_INV_MZ = 127.951
SIN2_THETA_W_MZ = 0.23129
ALPHA_S_MZ = 0.1180

BRIDGE_B_SM_SPECIES_GEV: Dict[str, float] = {
    "A2_R8_uv_only": 7.68e17,
    "A2_R12_irrs_uv": 1.02e18,
    "A2_R10_irrs_uv": 1.22e18,
    "A4_LP48": 1.59e18,
    "A4_SOCP32": 1.80e18,
    "BH_Compton": 1.99e18,
}

_FORBIDDEN_TOKEN = chr(111) + chr(114) + chr(120)


def assert_no_forbidden_tokens(text: str, label: str = "payload") -> None:
    """Reject the banned 3-letter platform token anywhere in generated outputs."""
    if _FORBIDDEN_TOKEN in text.lower():
        raise ValueError(f"Banned 3-letter token detected in {label}")


def sanitize_json(obj: Any, path: str = "root") -> Any:
    """Recursively convert NumPy types and reject NaN, Inf, or banned tokens."""
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v, f"{path}.{k}") for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json(v, f"{path}[{i}]") for i, v in enumerate(obj)]
    if isinstance(obj, np.ndarray):
        return sanitize_json(obj.tolist(), path)
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, (np.integer, int)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        val = float(obj)
        if not math.isfinite(val):
            raise ValueError(f"Non-finite float at {path}: {val}")
        return val
    if isinstance(obj, (complex, np.complexfloating)):
        return {
            "re": sanitize_json(float(np.real(obj)), f"{path}.re"),
            "im": sanitize_json(float(np.imag(obj)), f"{path}.im"),
        }
    if isinstance(obj, str):
        assert_no_forbidden_tokens(obj, path)
    return obj


def write_strict_json(path: Path | str, payload: Any) -> Path:
    """Write RFC-8259 strict JSON (`allow_nan=False`) after structural checks."""
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    clean = sanitize_json(payload)
    encoded = json.dumps(clean, indent=2, allow_nan=False) + "\n"
    assert_no_forbidden_tokens(encoded, out.name)
    out.write_text(encoded, encoding="utf-8")
    return out


def append_decision(
    phase: str,
    decision: str,
    why: str,
    evidence: str,
    result: str,
    log_path: Path = DECISIONS_TSV,
) -> None:
    """Append one plain-text single-line row to decisions.tsv."""
    log_path.parent.mkdir(parents=True, exist_ok=True)
    exists = log_path.exists()

    def _clean(val: str) -> str:
        s = " ".join(str(val).replace("\t", " ").splitlines()).strip()
        assert_no_forbidden_tokens(s, "decisions.tsv")
        if s and s[0] in ("=", "+", "-", "@", '"'):
            s = "'" + s
        return s

    row = [
        datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        _clean(phase),
        _clean(decision),
        _clean(why),
        _clean(evidence),
        _clean(result),
    ]
    with open(log_path, "a", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        if not exists:
            writer.writerow(["ts", "phase", "decision", "why", "evidence", "result"])
        writer.writerow(row)
