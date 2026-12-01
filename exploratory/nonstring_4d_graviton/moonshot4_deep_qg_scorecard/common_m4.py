#!/usr/bin/env python3
"""Shared configuration, upstream loader, certified dual-suite cache, decision logger, and Arial figure helpers for Moonshot 4."""

from __future__ import annotations

import json
import math
import os
import subprocess
import sys
import time
from pathlib import Path
from typing import Any, Dict, List

import numpy as np

M4_DIR = Path(__file__).resolve().parent
SPRINT2_DIR = M4_DIR.parent / "sprint2_as_bh_entropy"
UPSTREAM_DIR = SPRINT2_DIR / "upstream"

OUT_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot4-deep-qg-scorecard-2026-12-01"
)
FIG_DIR = OUT_DIR / "figures"
DECISIONS_TSV = OUT_DIR / "decisions.tsv"
SUITE_CACHE_NPZ = OUT_DIR / "_attack1_4_dual_suite_cache.npz"
SUITE_CACHE_JSON = OUT_DIR / "_attack1_4_dual_suite_summary.json"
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
    if isinstance(obj, (np.floating,)):
        v = float(obj)
        return None if not math.isfinite(v) else v
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, complex):
        return [float(obj.real), float(obj.imag)]
    raise TypeError(f"Object of type {type(obj).__name__} is not JSON serializable")


def sanitize_for_json(obj: Any) -> Any:
    """Recursively replace non-finite floats with explicit string markers or bounded values? Wait: forbid silent NaN!"""
    if isinstance(obj, dict):
        return {str(k): sanitize_for_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_for_json(v) for v in obj]
    if isinstance(obj, (float, np.floating)):
        v = float(obj)
        if math.isnan(v):
            raise ValueError("Refusing to serialize NaN into Moonshot 4 JSON artifact!")
        if math.isinf(v):
            return "inf" if v > 0 else "-inf"
        return v
    if isinstance(obj, (int, np.integer)):
        return int(obj)
    if isinstance(obj, (bool, np.bool_)):
        return bool(obj)
    if isinstance(obj, np.ndarray):
        return sanitize_for_json(obj.tolist())
    if isinstance(obj, complex):
        return [sanitize_for_json(obj.real), sanitize_for_json(obj.imag)]
    return obj


def save_json(filename: str, payload: Any) -> Path:
    ensure_out_dirs()
    clean = sanitize_for_json(payload)
    path = OUT_DIR / filename
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(clean, indent=2, default=_json_default), encoding="utf-8")
    os.replace(tmp, path)
    return path


def load_front3_and_upstream() -> Dict[str, Any]:
    """Import Front 3 as_idg_models and Attack 1/2/4 upstream engines with isolated Moonshot 4 output paths."""
    ensure_out_dirs()
    for p in (str(UPSTREAM_DIR), str(SPRINT2_DIR)):
        if p not in sys.path:
            sys.path.insert(0, p)

    import exact_sum_rules_4d as esr
    import solve_islands_and_spectra as sis
    import graviton4d_sampler as g4
    import as_idg_models as m_cat
    import run_part_a_as_audit as rpa

    esr.ART_DIR = OUT_DIR
    esr.DECISIONS_TSV = DECISIONS_TSV
    sis.ART_DIR = OUT_DIR
    sis.OUT_JSON = OUT_DIR / "_upstream_attack1_tmp.json"

    return {
        "esr": esr,
        "sis": sis,
        "g4": g4,
        "m_cat": m_cat,
        "rpa": rpa,
    }


def get_or_build_dual_suite(ups: Dict[str, Any], force_rebuild: bool = False) -> Dict[str, Any]:
    """Build or load certified Attack 1 (R=10, R=12) + Attack 4 non-projective dual suite."""
    ensure_out_dirs()
    esr = ups["esr"]
    rpa = ups["rpa"]

    if (not force_rebuild) and SUITE_CACHE_NPZ.exists() and SUITE_CACHE_JSON.exists():
        meta = json.loads(SUITE_CACHE_JSON.read_text(encoding="utf-8"))
        arrs = np.load(SUITE_CACHE_NPZ)
        # Reconstruct lightweight context vectors needed for _eval_dual_on_eft & Gate (iv)
        ctx_r10 = {
            "v_pole_f": arrs["r10_v_pole_f"],
            "v_g0_f": arrs["r10_v_g0_f"],
            "v_a3_f": arrs["r10_v_a3_f"],
            "v_a3sq_f": arrs["r10_v_a3sq_f"],
            "v_f0_f": arrs["r10_v_f0_f"],
            "M_sc_raw": arrs["r10_M_sc_raw"],
            "M_0p_raw": arrs["r10_M_0p_raw"],
            "M_4p_raw": arrs["r10_M_4p_raw"],
            "sc_metas": meta["r10_sc_metas"],
            "psd_metas": meta["r10_psd_metas"],
        }
        ctx_r12 = {
            "v_pole_f": arrs["r12_v_pole_f"],
            "v_g0_f": arrs["r12_v_g0_f"],
            "v_a3_f": arrs["r12_v_a3_f"],
            "v_a3sq_f": arrs["r12_v_a3sq_f"],
            "v_f0_f": arrs["r12_v_f0_f"],
        }
        corners_r10 = meta["corners_r10"]
        for corner in ("std", "pg_gap4", "no_j0"):
            for obj in ("g0_max", "g0_min", "f0_max", "f0_min"):
                corners_r10[corner][obj]["c_raw"] = arrs[f"r10_{corner}_{obj}_c_raw"]
            if f"r10_{corner}_a3_c_raw" in arrs:
                corners_r10[corner]["a3_c_raw"] = arrs[f"r10_{corner}_a3_c_raw"]
        corners_r12 = meta["corners_r12"]
        for corner in ("std", "pg_gap4", "no_j0"):
            corners_r12[corner]["c_raw_g0_max"] = arrs[f"r12_{corner}_c_raw_g0_max"]
        return {
            "ctx_r10": ctx_r10,
            "ctx_r12": ctx_r12,
            "corners_r10": corners_r10,
            "corners_r12": corners_r12,
            "dual_checks_r10": meta["dual_checks_r10"],
            "nonproj_bounds": meta["nonproj_bounds"],
            "elapsed_sec": meta["elapsed_sec"],
            "from_cache": True,
        }

    suite = rpa.build_attack1_dual_audit_suite(ups)
    arr_dict: Dict[str, np.ndarray] = {
        "r10_v_pole_f": np.asarray(suite["ctx_r10"]["v_pole_f"], dtype=np.float64),
        "r10_v_g0_f": np.asarray(suite["ctx_r10"]["v_g0_f"], dtype=np.float64),
        "r10_v_a3_f": np.asarray(suite["ctx_r10"]["v_a3_f"], dtype=np.float64),
        "r10_v_a3sq_f": np.asarray(suite["ctx_r10"]["v_a3sq_f"], dtype=np.float64),
        "r10_v_f0_f": np.asarray(suite["ctx_r10"]["v_f0_f"], dtype=np.float64),
        "r10_M_sc_raw": np.asarray(suite["ctx_r10"]["M_sc_raw"], dtype=np.float64),
        "r10_M_0p_raw": np.asarray(suite["ctx_r10"]["M_0p_raw"], dtype=np.float64),
        "r10_M_4p_raw": np.asarray(suite["ctx_r10"]["M_4p_raw"], dtype=np.float64),
        "r12_v_pole_f": np.asarray(suite["ctx_r12"]["v_pole_f"], dtype=np.float64),
        "r12_v_g0_f": np.asarray(suite["ctx_r12"]["v_g0_f"], dtype=np.float64),
        "r12_v_a3_f": np.asarray(suite["ctx_r12"]["v_a3_f"], dtype=np.float64),
        "r12_v_a3sq_f": np.asarray(suite["ctx_r12"]["v_a3sq_f"], dtype=np.float64),
        "r12_v_f0_f": np.asarray(suite["ctx_r12"]["v_f0_f"], dtype=np.float64),
    }

    corners_r10_ser: Dict[str, Any] = {}
    for corner, d in suite["corners_r10"].items():
        c_ser: Dict[str, Any] = {
            "a3_max": float(d["a3_max"]),
            "a3_sq_max": float(d["a3_sq_max"]),
            "g0_vs_a3_curve": d["g0_vs_a3_curve"],
        }
        for obj in ("g0_max", "g0_min", "f0_max", "f0_min"):
            arr_dict[f"r10_{corner}_{obj}_c_raw"] = np.asarray(d[obj]["c_raw"], dtype=np.float64)
            c_ser[obj] = {k: float(v) for k, v in d[obj].items() if k != "c_raw"}
        if "a3_c_raw" in d:
            arr_dict[f"r10_{corner}_a3_c_raw"] = np.asarray(d["a3_c_raw"], dtype=np.float64)
        corners_r10_ser[corner] = c_ser

    corners_r12_ser: Dict[str, Any] = {}
    for corner, d in suite["corners_r12"].items():
        arr_dict[f"r12_{corner}_c_raw_g0_max"] = np.asarray(d["c_raw_g0_max"], dtype=np.float64)
        corners_r12_ser[corner] = {k: float(v) for k, v in d.items() if k != "c_raw_g0_max"}

    def _clean_metas(ms: List[Any]) -> List[List[Any]]:
        out = []
        for mt in ms:
            row = []
            for item in mt:
                if isinstance(item, (float, np.floating)):
                    row.append(float(item))
                elif isinstance(item, (int, np.integer)):
                    row.append(int(item))
                else:
                    row.append(str(item))
            out.append(row)
        return out

    np.savez_compressed(SUITE_CACHE_NPZ, **arr_dict)
    meta_out = {
        "corners_r10": corners_r10_ser,
        "corners_r12": corners_r12_ser,
        "dual_checks_r10": suite["dual_checks_r10"],
        "nonproj_bounds": suite["nonproj_bounds"],
        "elapsed_sec": suite["elapsed_sec"],
        "r10_sc_metas": _clean_metas(suite["ctx_r10"]["sc_metas"]),
        "r10_psd_metas": _clean_metas(suite["ctx_r10"]["psd_metas"]),
    }
    SUITE_CACHE_JSON.write_text(json.dumps(sanitize_for_json(meta_out), indent=2), encoding="utf-8")
    suite["from_cache"] = False
    return suite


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
    """Configure Matplotlib for clean publication styling with Arial-only fonts (no CM/STIX glyphs)."""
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
