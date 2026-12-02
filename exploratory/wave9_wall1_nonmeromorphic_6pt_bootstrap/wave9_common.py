#!/usr/bin/env python3
"""Shared helpers for Wave 9 Wall 1B (Non-Meromorphic Unitarity & 6-Pt Closure).

Provides finite RFC-8259 JSON export, banned-token hygiene verification,
append-only 6-column decisions.tsv logging, dual repo+scratch mirroring,
and /opt/homebrew/bin/pdffonts Arial-only validation.
"""

from __future__ import annotations

import json
import math
import os
import re
import shutil
import subprocess
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

REPO_DIR = Path(__file__).resolve().parent
REPO_ROOT = REPO_DIR.parents[1]
SCRATCH_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/"
    "wave9-wall1-nonmeromorphic-6pt-2026-12-01"
)
PDF_FONTS_BIN = Path("/opt/homebrew/bin/pdffonts")
_BANNED_RE = re.compile(r"\b" + "".join(("o", "r", "x")) + r"\b", re.IGNORECASE)


def ensure_dirs() -> None:
    """Create repo and scratch output/figure directories."""
    for base in (REPO_DIR, SCRATCH_DIR):
        base.mkdir(parents=True, exist_ok=True)
        (base / "figures").mkdir(parents=True, exist_ok=True)


def _sanitize_tsv_cell(text: str) -> str:
    clean = " ".join(str(text).replace("\t", " ").replace("\n", " ").replace("\r", " ").split())
    if clean and clean[0] in ("=", "+", "-", "@", '"'):
        clean = "'" + clean
    if _BANNED_RE.search(clean):
        raise AssertionError(f"Banned 3-letter token detected in TSV cell: {clean!r}")
    return clean


def append_decision(
    phase: str,
    decision: str,
    why: str,
    evidence: str,
    result: str,
) -> None:
    """Append one row to both repo and scratch decisions.tsv (6-column schema)."""
    ensure_dirs()
    header = "ts\tphase\tdecision\twhy\tevidence\tresult\n"
    ts = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    row = "\t".join(_sanitize_tsv_cell(c) for c in (ts, phase, decision, why, evidence, result)) + "\n"
    for base in (REPO_DIR, SCRATCH_DIR):
        tsv_path = base / "decisions.tsv"
        if not tsv_path.exists() or tsv_path.stat().st_size == 0:
            tsv_path.write_text(header, encoding="utf-8")
        with open(tsv_path, "a", encoding="utf-8") as fh:
            fh.write(row)


def _json_default(obj: Any) -> Any:
    import numpy as np

    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, np.generic):
        return obj.item()
    raise TypeError(f"Object of type {type(obj).__name__} is not JSON serializable")


def check_clean_and_finite(obj: Any, path: str = "root") -> None:
    """Validate strictly finite numbers and zero occurrences of banned token."""
    if isinstance(obj, float):
        if math.isnan(obj) or math.isinf(obj):
            raise AssertionError(f"Non-finite float {obj} at {path}")
    elif isinstance(obj, str):
        if _BANNED_RE.search(obj):
            raise AssertionError(f"Banned 3-letter token detected at {path}")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            check_clean_and_finite(k, f"{path}.<key>")
            check_clean_and_finite(v, f"{path}.{k}")
    elif isinstance(obj, (list, tuple)):
        for idx, item in enumerate(obj):
            check_clean_and_finite(item, f"{path}[{idx}]")


def save_json_both(filename: str, payload: Dict[str, Any]) -> Tuple[Path, Path]:
    """Atomically write strict RFC-8259 finite JSON to repo and scratch."""
    ensure_dirs()
    check_clean_and_finite(payload, filename)
    text = json.dumps(payload, indent=2, allow_nan=False, default=_json_default)
    if _BANNED_RE.search(text):
        raise AssertionError(f"Banned 3-letter token detected in serialized {filename}")
    parsed = json.loads(text)
    check_clean_and_finite(parsed, f"{filename}.reparse")
    paths: List[Path] = []
    for base in (REPO_DIR, SCRATCH_DIR):
        dest = base / filename
        tmp = dest.with_suffix(".json.tmp")
        tmp.write_text(text, encoding="utf-8")
        os.replace(tmp, dest)
        paths.append(dest)
    return paths[0], paths[1]


def verify_pdf_arial_only(pdf_path: Path) -> Dict[str, Any]:
    """Run pdffonts on a single PDF and assert only ArialMT / Arial-BoldMT fonts."""
    if not PDF_FONTS_BIN.exists():
        raise FileNotFoundError(f"Missing pdffonts at {PDF_FONTS_BIN}")
    proc = subprocess.run(
        [str(PDF_FONTS_BIN), str(pdf_path)],
        check=True,
        capture_output=True,
        text=True,
    )
    lines = [ln.strip() for ln in proc.stdout.splitlines() if ln.strip()]
    fonts: List[str] = []
    for ln in lines[2:]:
        cols = ln.split()
        if cols:
            fonts.append(cols[0])
    bad = [fn for fn in fonts if "Arial" not in fn]
    if not fonts or bad:
        raise AssertionError(f"PDF font audit failed for {pdf_path}: fonts={fonts}, non_arial={bad}")
    return {"pdf": str(pdf_path), "fonts": sorted(set(fonts)), "arial_only": True}


def mirror_file_to_scratch(rel_path: str) -> Path:
    """Copy a file inside REPO_DIR to SCRATCH_DIR preserving relative path."""
    src = REPO_DIR / rel_path
    dst = SCRATCH_DIR / rel_path
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(src, dst)
    return dst
