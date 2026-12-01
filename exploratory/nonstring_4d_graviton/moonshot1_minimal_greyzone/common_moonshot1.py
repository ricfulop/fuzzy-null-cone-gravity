#!/usr/bin/env python3
"""Shared configuration, upstream loader, decision logger, and Arial figure helpers for Moonshot 1."""

from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from pathlib import Path
from typing import Any, Dict

OUT_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot1-minimal-greyzone-2026-12-01"
)
FIG_DIR = OUT_DIR / "figures"
DECISIONS_TSV = OUT_DIR / "decisions.tsv"
REPO_EXPLORATORY = Path(__file__).resolve().parent.parent
SPRINT2_DIR = REPO_EXPLORATORY / "sprint2_as_bh_entropy"
UPSTREAM_DIR = SPRINT2_DIR / "upstream"
PDF_FONTS_BIN = Path("/opt/homebrew/bin/pdffonts")


def ensure_out_dirs() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)


def _sanitize_tsv_cell(text: str) -> str:
    clean = " ".join(str(text).replace("\t", " ").replace("\n", " ").replace("\r", " ").split())
    if clean and clean[0] in ("=", "+", "-", "@", '"'):
        clean = "'" + clean
    return clean


def append_decision(
    phase: str,
    decision: str,
    why: str,
    evidence: str,
    result: str,
) -> None:
    """Append an auditable row to OUT_DIR/decisions.tsv (show-me-your-work schema)."""
    ensure_out_dirs()
    header = "ts\tphase\tdecision\twhy\tevidence\tresult\n"
    if not DECISIONS_TSV.exists() or DECISIONS_TSV.stat().st_size == 0:
        DECISIONS_TSV.write_text(header, encoding="utf-8")
    ts = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    row = "\t".join(
        _sanitize_tsv_cell(c) for c in (ts, phase, decision, why, evidence, result)
    )
    with open(DECISIONS_TSV, "a", encoding="utf-8") as fh:
        fh.write(row + "\n")


def _json_default(obj: Any) -> Any:
    import numpy as np

    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, np.generic):
        return obj.item()
    raise TypeError(f"Object of type {type(obj).__name__} is not JSON serializable")


def save_json(filename: str, payload: Any) -> Path:
    ensure_out_dirs()
    path = OUT_DIR / filename
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(payload, indent=2, default=_json_default), encoding="utf-8")
    os.replace(tmp, path)
    return path


def load_json(filename: str) -> Any:
    path = OUT_DIR / filename
    return json.loads(path.read_text(encoding="utf-8"))


def load_upstream_modules(upstream_dir: Path | None = None) -> Dict[str, Any]:
    """Import Attacks 2 & 4 core engines cleanly without writing to upstream paths."""
    up = upstream_dir if upstream_dir is not None else UPSTREAM_DIR
    up_str = str(up)
    if up_str not in sys.path:
        sys.path.insert(0, up_str)

    import core_4d_eikonal_bootstrap as c2
    import solvers_lp_sdp as s2
    import graviton4d_sampler as g4

    if OUT_DIR.parent.exists():
        c2.ART_DIR = OUT_DIR
        c2.DECISIONS_TSV = DECISIONS_TSV

    return {
        "c2": c2,
        "s2": s2,
        "g4": g4,
    }


OKABE_ITO = [
    "#0072B2",  # blue
    "#D55E00",  # vermilion
    "#009E73",  # bluish green
    "#E69F00",  # orange
    "#CC79A7",  # reddish purple
    "#56B4E9",  # sky blue
    "#F0E442",  # yellow
    "#000000",  # black
]


def apply_arial_pub_style() -> None:
    """Configure Matplotlib for publication styling with Arial-only fonts."""
    import matplotlib as mpl

    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "mathtext.fontset": "custom",
            "mathtext.rm": "Arial",
            "mathtext.it": "Arial:italic",
            "mathtext.bf": "Arial:bold",
            "mathtext.sf": "Arial",
            "mathtext.tt": "Arial",
            "mathtext.cal": "Arial:italic",
            "mathtext.default": "regular",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "path",
            "axes.unicode_minus": False,
            "font.size": 9.5,
            "axes.titlesize": 10.5,
            "axes.labelsize": 9.5,
            "xtick.labelsize": 8.5,
            "ytick.labelsize": 8.5,
            "legend.fontsize": 8.2,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.grid": True,
            "grid.alpha": 0.25,
            "grid.linewidth": 0.6,
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "savefig.facecolor": "white",
        }
    )


def verify_pdf_arial_only(pdf_path: Path) -> Dict[str, Any]:
    """Run /opt/homebrew/bin/pdffonts and assert every embedded font is Arial."""
    if not PDF_FONTS_BIN.exists():
        raise FileNotFoundError(f"Missing pdffonts binary at {PDF_FONTS_BIN}")
    proc = subprocess.run(
        [str(PDF_FONTS_BIN), str(pdf_path)],
        check=True,
        capture_output=True,
        text=True,
    )
    lines = [ln.strip() for ln in proc.stdout.splitlines() if ln.strip()]
    font_names = []
    for ln in lines[2:]:
        cols = ln.split()
        if cols:
            font_names.append(cols[0])
    non_arial = [fn for fn in font_names if "Arial" not in fn]
    if not font_names or non_arial:
        raise AssertionError(
            f"PDF font audit failed for {pdf_path}: fonts={font_names}, non_arial={non_arial}"
        )
    return {"pdf": str(pdf_path), "fonts": sorted(set(font_names)), "arial_only": True}


def save_figure_triplet(fig: Any, stem: str, dpi: int = 300) -> Dict[str, Any]:
    """Save 300-dpi PNG, PDF, and SVG to FIG_DIR and verify Arial-only PDF fonts."""
    ensure_out_dirs()
    paths: Dict[str, str] = {}
    for ext in ("png", "pdf", "svg"):
        out_p = FIG_DIR / f"{stem}.{ext}"
        fig.savefig(out_p, dpi=dpi, bbox_inches="tight", facecolor="white")
        paths[ext] = str(out_p)
    font_check = verify_pdf_arial_only(FIG_DIR / f"{stem}.pdf")
    return {"paths": paths, "font_audit": font_check}
