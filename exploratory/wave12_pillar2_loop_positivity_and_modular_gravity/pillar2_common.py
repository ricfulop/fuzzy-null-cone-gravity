#!/usr/bin/env python3
"""Shared physical constants, strict JSON/TSV helpers, Arial plotting, and Clarabel checks."""

from __future__ import annotations

import csv
import datetime
import hashlib
import json
import math
import subprocess
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mpmath as mp
import numpy as np

PKG_DIR = Path(__file__).resolve().parent
REPO_ROOT = PKG_DIR.parents[1]
FIG_DIR = PKG_DIR / "figures"
DECISIONS_TSV = PKG_DIR / "decisions.tsv"
PDF_FONTS_BIN = Path("/opt/homebrew/bin/pdffonts")
LEAN_BIN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")

_FORBIDDEN_TOKEN = chr(111) + chr(114) + chr(120)

# Exact Wave 10 Pillar 2, Bridge B, and Attack 1 repository constants
M_PL_GEV = 1.22089e19
M_PL_RED_GEV = M_PL_GEV / math.sqrt(8.0 * math.pi)
M_Z_GEV = 91.1876

V6_BENCHMARK = 3.0
A_BENCHMARK = (0.75, 2.0, 2.0)
G_S_BENCHMARK = 0.4710906443961555
ALPHA_GUT_BENCHMARK = 0.03768725155169244
KAPPA_DBI_BENCHMARK = 25.0 / 12.0
M_S_BENCHMARK_GEV = 1.8685104316903216e17
M_GAP_BENCHMARK_GEV = 2.0 * M_S_BENCHMARK_GEV

N_S_SM = 4
N_F_SM = 45
N_V_SM = 12
N_SP_SM = 118
N_EFF_PURE_GR = 2
N_EFF_SM_GR = N_EFF_PURE_GR + 1 * N_S_SM + 2 * N_V_SM - 2 * N_F_SM  # 2 + 4 + 24 - 90 = -60
N_T_SM_GR = 283
M_NEW_BRIDGEB_LO_GEV = 7.68e17
M_NEW_BRIDGEB_HI_GEV = 1.80e18

ZETA2 = float(mp.zeta(2))
ZETA3 = float(mp.zeta(3))
ZETA5 = float(mp.zeta(5))
VS_TREE_G0 = 2.0 * ZETA3
VS_TREE_G2 = ZETA5
VS_TREE_G3 = 2.0 * (ZETA3 ** 2)

ATTACK1_BENCHMARKS: Dict[str, Dict[str, float]] = {
    "std": {"g0_max": 35.2881, "a3sq_max": 8.6870},
    "pg_gap4": {"g0_max": 9.5486, "a3sq_max": 3.7620},
    "no_j0": {"g0_max": 5.8553, "a3sq_max": 1.6731},
}

# Okabe-Ito colorblind-safe palette
OKABE_ITO = {
    "black": "#000000",
    "orange": "#E69F00",
    "sky": "#56B4E9",
    "green": "#009E73",
    "yellow": "#F0E442",
    "blue": "#0072B2",
    "vermillion": "#D55E00",
    "purple": "#CC79A7",
    "grey": "#666666",
}


def gn_ms2_4d(g_s: float, v_6: float) -> float:
    """Return dimensionless G_N * M_s^2 = g_s^2 / (32 * pi^2 * v_6) on (T^2)^3."""
    return (float(g_s) ** 2) / (32.0 * (math.pi ** 2) * float(v_6))


def gn_mgap2_4d(g_s: float, v_6: float) -> float:
    """Return dimensionless G_N * M_gap^2 = 4 * G_N * M_s^2 = g_s^2 / (8 * pi^2 * v_6)."""
    return (float(g_s) ** 2) / (8.0 * (math.pi ** 2) * float(v_6))


def assert_no_forbidden_tokens(text: str, label: str = "payload") -> None:
    """Reject the banned 3-letter platform token anywhere in text or serialized files."""
    if _FORBIDDEN_TOKEN in text.lower():
        raise ValueError(f"Banned 3-letter token detected in {label}")


def sanitize_json(obj: Any, path: str = "root") -> Any:
    """Recursively convert NumPy/mpmath types and reject NaN, Inf, or banned tokens."""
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
    if isinstance(obj, (mp.mpf,)):
        val = float(obj)
        if not math.isfinite(val):
            raise ValueError(f"Non-finite mpf at {path}: {val}")
        return val
    if isinstance(obj, (complex, np.complexfloating, mp.mpc)):
        re_v = float(obj.real)
        im_v = float(obj.imag)
        if not (math.isfinite(re_v) and math.isfinite(im_v)):
            raise ValueError(f"Non-finite complex at {path}: {obj}")
        return {"re": re_v, "im": im_v}
    if isinstance(obj, str):
        assert_no_forbidden_tokens(obj, path)
    return obj


def save_json_strict(path: Path | str, payload: Any) -> Path:
    """Write strict RFC-8259 JSON (`allow_nan=False`) after validating finiteness and tokens."""
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    clean = sanitize_json(payload)
    encoded = json.dumps(clean, indent=2, allow_nan=False) + "\n"
    assert_no_forbidden_tokens(encoded, out.name)
    out.write_text(encoded, encoding="utf-8")
    return out


def load_json_strict(path: Path | str) -> Any:
    """Load JSON and verify zero NaNs/Infs and zero forbidden tokens."""
    raw = Path(path).read_text(encoding="utf-8")
    assert_no_forbidden_tokens(raw, Path(path).name)
    return json.loads(raw, parse_constant=_reject_json_constant)


def _reject_json_constant(val: str) -> None:
    raise ValueError(f"Non-standard JSON constant {val!r} rejected")


def sha256_file(path: Path) -> str:
    """Return SHA-256 hex digest of a file."""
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
    """Append one single-line row (`ts\\tphase\\tdecision\\twhy\\tevidence\\tresult`) to decisions.tsv."""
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
    with open(log_path, "a", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        if not exists or log_path.stat().st_size == 0:
            writer.writerow(["ts", "phase", "decision", "why", "evidence", "result"])
        writer.writerow(row)


def apply_arial_style() -> None:
    """Configure strictly Arial-only publication rcParams with zero LaTeX/mathtext."""
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "axes.unicode_minus": False,
            "text.usetex": False,
            "mathtext.default": "regular",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "font.size": 10.0,
            "axes.titlesize": 11.0,
            "axes.titleweight": "bold",
            "axes.labelsize": 10.0,
            "xtick.labelsize": 9.0,
            "ytick.labelsize": 9.0,
            "legend.fontsize": 8.5,
            "figure.titlesize": 12.0,
            "figure.titleweight": "bold",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.linewidth": 0.9,
            "lines.linewidth": 1.8,
            "grid.alpha": 0.25,
            "grid.linewidth": 0.6,
            "savefig.bbox": "tight",
            "savefig.pad_inches": 0.12,
        }
    )


def save_fig_triplet(fig: matplotlib.figure.Figure, stem: str, out_dir: Path = FIG_DIR) -> Dict[str, str]:
    """Save figure as 300-dpi PNG, SVG, and PDF and enforce Arial-only font audit."""
    out_dir.mkdir(parents=True, exist_ok=True)
    paths: Dict[str, str] = {}
    for ext in ("png", "svg", "pdf"):
        out = out_dir / f"{stem}.{ext}"
        kwargs: Dict[str, Any] = {"format": ext}
        if ext == "png":
            kwargs["dpi"] = 300
        fig.savefig(out, **kwargs)
        paths[ext] = str(out)
    fonts = verify_pdf_arial_only(Path(paths["pdf"]))
    paths["pdf_fonts"] = ",".join(fonts)
    return paths


def verify_pdf_arial_only(pdf_path: Path) -> List[str]:
    """Run `/opt/homebrew/bin/pdffonts` on a PDF and assert every embedded font is Arial."""
    if not PDF_FONTS_BIN.exists():
        raise FileNotFoundError(f"Missing pdffonts binary at {PDF_FONTS_BIN}")
    proc = subprocess.run(
        [str(PDF_FONTS_BIN), str(pdf_path)],
        check=True,
        capture_output=True,
        text=True,
    )
    lines = [ln.strip() for ln in proc.stdout.splitlines() if ln.strip()]
    if len(lines) < 3:
        raise ValueError(f"Unexpected pdffonts output for {pdf_path}:\n{proc.stdout}")
    fonts: List[str] = []
    for ln in lines[2:]:
        toks = ln.split()
        if not toks:
            continue
        fname = toks[0]
        base = fname.split("+")[-1]
        if base not in ("ArialMT", "Arial-BoldMT", "Arial-ItalicMT", "Arial-BoldItalicMT"):
            raise ValueError(f"Non-Arial font {fname!r} in {pdf_path}")
        fonts.append(fname)
    if not fonts:
        raise ValueError(f"Zero fonts extracted from {pdf_path}")
    return fonts
