#!/usr/bin/env python3
"""Shared IO, structural hygiene, and decision-trail utilities for Wave 10 Pillar 2."""

from __future__ import annotations

import csv
import datetime
import hashlib
import json
import math
from pathlib import Path
from typing import Any

import numpy as np

PKG_DIR = Path(__file__).resolve().parent
REPO_ROOT = PKG_DIR.parents[1]
FIG_DIR = PKG_DIR / "figures"
DECISIONS_TSV = PKG_DIR / "decisions.tsv"
MIRROR_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/"
    "wave10-pillar2-unified-master-action-2026-12-01"
)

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


def sha256_file(path: Path) -> str:
    """Compute SHA-256 hex digest of a file."""
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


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
