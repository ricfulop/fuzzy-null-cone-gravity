"""Shared strict JSON/TSV helpers, Okabe-Ito palette, and Arial-only figure utilities for Wave 12 Pillar 3."""

from __future__ import annotations

import csv
import datetime as dt
import hashlib
import json
import math
import os
import shutil
import subprocess
from enum import Enum
from pathlib import Path
from typing import Any, Dict, List

import numpy as np


PILLAR3_DIR = Path(__file__).resolve().parent
REPO_ROOT = PILLAR3_DIR.parents[1]
EXPLORATORY_DIR = PILLAR3_DIR.parent
BMN3_DIR = EXPLORATORY_DIR / "bmn_3mat_kms_bootstrap"
FIG_DIR = PILLAR3_DIR / "figures"
DECISIONS_TSV = PILLAR3_DIR / "decisions.tsv"
PDF_FONTS_BIN = Path(shutil.which("pdffonts") or "/opt/homebrew/bin/pdffonts")
LEAN_BIN = Path(
    shutil.which("lean")
    or "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
)

BANNED_TOKEN = "o" + "r" + "x"

OKABE_ITO: Dict[str, str] = {
    "black": "#000000",
    "orange": "#E69F00",
    "sky_blue": "#56B4E9",
    "bluish_green": "#009E73",
    "yellow": "#F0E442",
    "blue": "#0072B2",
    "vermilion": "#D55E00",
    "reddish_purple": "#CC79A7",
    "grey": "#666666",
}


def assert_no_banned_tokens(text: str, context: str = "payload") -> None:
    """Reject any accidental occurrence of the banned 3-letter CLI token."""
    if BANNED_TOKEN in text.lower():
        raise ValueError(f"Banned 3-letter token detected in {context}")


def check_no_nans(obj: Any, path: str = "root") -> None:
    """Recursively verify finite floats across a nested JSON structure."""
    if isinstance(obj, float):
        if not math.isfinite(obj):
            raise ValueError(f"Non-finite float at {path}: {obj}")
    elif isinstance(obj, (np.floating, np.integer)):
        if not np.isfinite(float(obj)):
            raise ValueError(f"Non-finite numpy scalar at {path}: {obj}")
    elif isinstance(obj, np.ndarray):
        if np.issubdtype(obj.dtype, np.number) and not np.all(np.isfinite(obj)):
            raise ValueError(f"Non-finite numpy array entry at {path}")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            check_no_nans(v, f"{path}.{k}")
    elif isinstance(obj, (list, tuple)):
        for i, v in enumerate(obj):
            check_no_nans(v, f"{path}[{i}]")


def _json_default(obj: Any) -> Any:
    if isinstance(obj, Enum):
        return obj.value
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, (np.floating, np.integer)):
        return obj.item()
    if isinstance(obj, np.bool_):
        return bool(obj)
    if isinstance(obj, Path):
        return str(obj)
    raise TypeError(f"Object of type {type(obj).__name__} is not JSON serializable")


def save_json_strict(path: Path | str, payload: Any) -> Path:
    """Atomically write JSON with allow_nan=False and banned-token verification."""
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    check_no_nans(payload, path=p.name)
    raw = json.dumps(payload, indent=2, default=_json_default, allow_nan=False)
    assert_no_banned_tokens(raw, context=p.name)
    tmp = p.with_suffix(p.suffix + ".tmp")
    tmp.write_text(raw + "\n", encoding="utf-8")
    os.replace(tmp, p)
    return p


def load_json(path: Path | str) -> Any:
    return json.loads(Path(path).read_text(encoding="utf-8"))


def append_decision(
    phase: str,
    decision: str,
    why: str,
    evidence: str,
    result: str,
    tsv_path: Path = DECISIONS_TSV,
) -> None:
    """Append one auditable decision row to decisions.tsv (show-me-your-work schema)."""
    tsv_path.parent.mkdir(parents=True, exist_ok=True)
    ts = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    def _clean(val: Any) -> str:
        s = " ".join(str(val).replace("\t", " ").splitlines()).strip()
        assert_no_banned_tokens(s, context="decisions.tsv")
        if s and s[0] in ("=", "+", "-", "@", '"'):
            s = "'" + s
        return s

    row = [ts, _clean(phase), _clean(decision), _clean(why), _clean(evidence), _clean(result)]
    exists = tsv_path.exists() and tsv_path.stat().st_size > 0
    with tsv_path.open("a", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        if not exists:
            writer.writerow(["ts", "phase", "decision", "why", "evidence", "result"])
        writer.writerow(row)


def apply_arial_pub_style() -> None:
    """Configure Matplotlib strictly with Arial fonts and zero mathtext TeX fallback."""
    import matplotlib as mpl

    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "axes.unicode_minus": False,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "font.size": 10,
            "axes.titlesize": 11,
            "axes.labelsize": 10.5,
            "xtick.labelsize": 9.5,
            "ytick.labelsize": 9.5,
            "legend.fontsize": 8.8,
            "axes.linewidth": 0.9,
            "xtick.major.width": 0.8,
            "ytick.major.width": 0.8,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "figure.dpi": 150,
            "savefig.dpi": 300,
        }
    )


def verify_pdf_arial_only(pdf_path: Path | str) -> List[str]:
    """Verify embedded PDF fonts via pdffonts are strictly ArialMT / Arial-BoldMT."""
    p = Path(pdf_path)
    if not PDF_FONTS_BIN.exists():
        raise FileNotFoundError(f"pdffonts binary missing at {PDF_FONTS_BIN}")
    out = subprocess.check_output([str(PDF_FONTS_BIN), str(p)], text=True)
    lines = [ln.strip() for ln in out.splitlines() if ln.strip()]
    if len(lines) < 3:
        raise RuntimeError(f"No embedded fonts found in {p}: {out}")
    fonts: List[str] = []
    for ln in lines[2:]:
        name = ln.split()[0]
        fonts.append(name)
        clean = name.split("+", 1)[-1]
        if clean not in ("ArialMT", "Arial-BoldMT"):
            raise AssertionError(f"Disallowed PDF font '{name}' in {p} (expected ArialMT/Arial-BoldMT)")
    return fonts


def save_figure_triplet(fig: Any, stem: str, out_dir: Path = FIG_DIR) -> Dict[str, str]:
    """Save 300-dpi PNG, Arial-verified PDF, and banned-token-checked SVG."""
    out_dir.mkdir(parents=True, exist_ok=True)
    png_path = out_dir / f"{stem}.png"
    pdf_path = out_dir / f"{stem}.pdf"
    svg_path = out_dir / f"{stem}.svg"
    fig.savefig(png_path, dpi=300, bbox_inches="tight", pad_inches=0.06)
    fig.savefig(pdf_path, dpi=300, bbox_inches="tight", pad_inches=0.06)
    fig.savefig(svg_path, bbox_inches="tight", pad_inches=0.06)
    fonts = verify_pdf_arial_only(pdf_path)
    svg_txt = svg_path.read_text(encoding="utf-8", errors="ignore")
    assert_no_banned_tokens(svg_txt, context=svg_path.name)
    return {
        "png": str(png_path),
        "pdf": str(pdf_path),
        "svg": str(svg_path),
        "pdf_fonts": ",".join(fonts),
    }


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()
