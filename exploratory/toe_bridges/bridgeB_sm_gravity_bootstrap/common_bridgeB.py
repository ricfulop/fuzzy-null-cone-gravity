"""Shared helpers, paths, logging, Arial plotting, and sanity checks for Bridge B."""

from __future__ import annotations

import csv
import datetime as dt
import importlib
import json
import math
import os
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict, List

import numpy as np


BRIDGEB_DIR = Path(__file__).resolve().parent
REPO_ROOT = BRIDGEB_DIR.parents[2]
EXPLORATORY_DIR = BRIDGEB_DIR.parents[1]
SPRINT2_DIR = EXPLORATORY_DIR / "nonstring_4d_graviton" / "sprint2_as_bh_entropy"
UPSTREAM_DIR = SPRINT2_DIR / "upstream"
MOONSHOT1_DIR = EXPLORATORY_DIR / "nonstring_4d_graviton" / "moonshot1_minimal_greyzone"
MOONSHOT2_DIR = EXPLORATORY_DIR / "nonstring_4d_graviton" / "moonshot2_regime2_finitewidth"

ARTIFACT_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/toe-bridgeB-sm-gravity-bootstrap-2026-12-01"
)
OUT_DIR = ARTIFACT_DIR / "outputs"
FIG_DIR = ARTIFACT_DIR / "figures"
DECISIONS_TSV = ARTIFACT_DIR / "decisions.tsv"
PDF_FONTS_BIN = Path(shutil.which("pdffonts") or "/opt/homebrew/bin/pdffonts")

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
}


def ensure_bridgeb_dirs() -> None:
    ARTIFACT_DIR.mkdir(parents=True, exist_ok=True)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)


def assert_no_banned_tokens(text: str, context: str = "payload") -> None:
    """Reject accidental occurrences of the forbidden 3-letter CLI token."""
    if BANNED_TOKEN in text.lower():
        raise ValueError(f"Forbidden token detected in {context}")


def check_no_nans(obj: Any, path: str = "root") -> None:
    """Recursively fail if any float in obj is NaN."""
    if isinstance(obj, float):
        if math.isnan(obj):
            raise ValueError(f"NaN detected at {path}")
    elif isinstance(obj, (np.floating, np.integer)):
        if np.isnan(obj):
            raise ValueError(f"NaN numpy scalar detected at {path}")
    elif isinstance(obj, np.ndarray):
        if np.issubdtype(obj.dtype, np.number) and np.any(np.isnan(obj)):
            raise ValueError(f"NaN in numpy array at {path}")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            check_no_nans(v, f"{path}.{k}")
    elif isinstance(obj, (list, tuple)):
        for i, v in enumerate(obj):
            check_no_nans(v, f"{path}[{i}]")


def _json_default(obj: Any) -> Any:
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
    """Atomically write JSON after strict NaN and banned-token verification."""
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
    """Append one auditable decision row to decisions.tsv."""
    ensure_bridgeb_dirs()
    ts = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    row = [ts, phase, decision, why, evidence, result]
    for item in row:
        assert_no_banned_tokens(str(item), context="decisions.tsv")
    exists = tsv_path.exists()
    with tsv_path.open("a", newline="", encoding="utf-8") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        if not exists:
            writer.writerow(["ts", "phase", "decision", "why", "evidence", "result"])
        writer.writerow(row)


def load_upstream_modules() -> Dict[str, Any]:
    """Import upstream Sprint 2 / Moonshot 1 / Moonshot 2 modules cleanly."""
    for d in (UPSTREAM_DIR, SPRINT2_DIR, MOONSHOT1_DIR, MOONSHOT2_DIR):
        s = str(d)
        if s not in sys.path:
            sys.path.insert(0, s)
    names = {
        "cm1": "common_moonshot1",
        "c2": "core_4d_eikonal_bootstrap",
        "ex": "exact_sum_rules_4d",
        "g4": "graviton4d_sampler",
        "s2": "solvers_lp_sdp",
        "sm1": "solvers_moonshot1",
        "am": "as_idg_models",
        "cm2": "core_moonshot2",
    }
    return {k: importlib.import_module(mod) for k, mod in names.items()}


def apply_arial_pub_style() -> None:
    """Configure publication-grade Matplotlib style strictly with Arial fonts."""
    import matplotlib as mpl

    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "mathtext.fontset": "custom",
            "mathtext.rm": "Arial",
            "mathtext.it": "Arial:italic",
            "mathtext.bf": "Arial:bold",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "font.size": 10,
            "axes.titlesize": 11,
            "axes.labelsize": 10.5,
            "xtick.labelsize": 9.5,
            "ytick.labelsize": 9.5,
            "legend.fontsize": 9.0,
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
    """Verify embedded PDF fonts via /opt/homebrew/bin/pdffonts are strictly Arial."""
    p = Path(pdf_path)
    if not PDF_FONTS_BIN.exists():
        raise FileNotFoundError(f"pdffonts binary missing at {PDF_FONTS_BIN}")
    out = subprocess.check_output([str(PDF_FONTS_BIN), str(p)], text=True)
    lines = [ln.strip() for ln in out.splitlines() if ln.strip()]
    if len(lines) < 3:
        raise RuntimeError(f"No embedded fonts found in {p}: {out}")
    fonts = []
    for ln in lines[2:]:
        name = ln.split()[0]
        fonts.append(name)
        clean = name.split("+", 1)[-1]
        if not clean.startswith("Arial"):
            raise AssertionError(f"Non-Arial font '{name}' embedded in {p}")
    return fonts


def save_figure_triplet(fig: Any, stem: str, out_dir: Path = FIG_DIR) -> Dict[str, str]:
    """Save crisp 300-dpi PNG, PDF (Arial-verified), and SVG outputs."""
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


def solve_primal_dual_gap(res_primal_obj: float, res_dual_obj: float) -> float:
    denom = max(1.0, abs(res_primal_obj), abs(res_dual_obj))
    return abs(res_primal_obj - res_dual_obj) / denom
