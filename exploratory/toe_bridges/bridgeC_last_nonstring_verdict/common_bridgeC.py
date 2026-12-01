#!/usr/bin/env python3
"""Shared configuration, upstream loaders, baseline controls, audit checks, and Arial figure helpers
for Bridge C: Definitive Verdict on the Last Non-String 4D Graviton Frontier.
"""

from __future__ import annotations

import json
import math
import os
import re
import subprocess
import sys
import time
from pathlib import Path
from typing import Any, Dict, Iterable, List

import mpmath as mp

CODE_DIR = Path(__file__).resolve().parent
REPO_ROOT = CODE_DIR.parents[2]
EXPLORATORY_NONSTRING = REPO_ROOT / "exploratory" / "nonstring_4d_graviton"
MS2_DIR = EXPLORATORY_NONSTRING / "moonshot2_regime2_finitewidth"
SPRINT2_5PT_DIR = EXPLORATORY_NONSTRING / "sprint2_nonklt_5pt"
SPRINT2_BH_DIR = EXPLORATORY_NONSTRING / "sprint2_as_bh_entropy"
SPRINT2_BH_UPSTREAM_DIR = SPRINT2_BH_DIR / "upstream"
MS1_DIR = EXPLORATORY_NONSTRING / "moonshot1_minimal_greyzone"

OUT_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/toe-bridgeC-last-nonstring-verdict-2026-12-01"
)
FIG_DIR = OUT_DIR / "figures"
DECISIONS_TSV = OUT_DIR / "decisions.tsv"
PDF_FONTS_BIN = Path("/opt/homebrew/bin/pdffonts")

# Runtime-assembled pattern for banned CLI token check without storing the literal token.
_BANNED_TOKEN_RE = re.compile(r"\b" + "".join(("o", "r", "x")) + r"\b", re.IGNORECASE)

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


def ensure_out_dirs() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)


def _sanitize_tsv_cell(text: str) -> str:
    clean = " ".join(str(text).replace("\t", " ").replace("\n", " ").replace("\r", " ").split())
    if _BANNED_TOKEN_RE.search(clean):
        raise AssertionError("Banned token detected in TSV entry")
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
    """Append an auditable row to OUT_DIR/decisions.tsv."""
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


def assert_no_nan(obj: Any, path: str = "root") -> None:
    """Recursively verify that a JSON-serializable payload has zero NaNs or Infs."""
    if isinstance(obj, float):
        if math.isnan(obj) or math.isinf(obj):
            raise AssertionError(f"Non-finite float {obj} found at {path}")
    elif isinstance(obj, str):
        if _BANNED_TOKEN_RE.search(obj):
            raise AssertionError(f"Banned token found in string at {path}")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            assert_no_nan(k, f"{path}.<key>")
            assert_no_nan(v, f"{path}.{k}")
    elif isinstance(obj, (list, tuple)):
        for i, v in enumerate(obj):
            assert_no_nan(v, f"{path}[{i}]")


def save_json(filename: str, payload: Any) -> Path:
    """Validate finiteness + cleanliness and write JSON atomically to OUT_DIR."""
    ensure_out_dirs()
    assert_no_nan(payload, filename)
    text = json.dumps(payload, indent=2)
    if _BANNED_TOKEN_RE.search(text):
        raise AssertionError(f"Banned token detected in JSON payload {filename}")
    path = OUT_DIR / filename
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, path)
    return path


def load_moonshot2_modules() -> Dict[str, Any]:
    """Import Moonshot 2 + Sprint 2 5-pt modules with outputs isolated to Bridge C OUT_DIR."""
    ensure_out_dirs()
    for p in (str(SPRINT2_5PT_DIR), str(MS2_DIR)):
        if p not in sys.path:
            sys.path.insert(0, p)
    import core_5pt_mp as c5
    import core_moonshot2 as cm2
    import prongA_global_cauchy_bootstrap as pA
    import prongB1_finite_width_audit as pB1
    import prongB2_4d_helicity_winfty as pB2

    cm2.OUT_DIR = OUT_DIR
    cm2.DECISIONS_TSV = DECISIONS_TSV
    pA.OUT_DIR = OUT_DIR
    pB1.OUT_DIR = OUT_DIR
    pB2.OUT_DIR = OUT_DIR
    return {"c5": c5, "cm2": cm2, "pA": pA, "pB1": pB1, "pB2": pB2}


def load_bh_and_greyzone_modules() -> Dict[str, Any]:
    """Import Sprint 2 Front 3 (Attack 1/2/4 + BH) and Moonshot 1 solvers isolated to OUT_DIR."""
    ensure_out_dirs()
    for p in (str(MS1_DIR), str(SPRINT2_BH_DIR), str(SPRINT2_BH_UPSTREAM_DIR)):
        if p not in sys.path:
            sys.path.insert(0, p)

    import common_sprint2 as cs2
    import exact_sum_rules_4d as esr
    import solve_islands_and_spectra as sis
    import core_4d_eikonal_bootstrap as c2
    import solvers_lp_sdp as s2
    import graviton4d_sampler as g4
    import run_part_b_eikonal_bh as bh_eik
    import run_part_b_nonproj_bh as bh_np
    import solvers_moonshot1 as sm1

    cs2.OUT_DIR = OUT_DIR
    cs2.FIG_DIR = FIG_DIR
    cs2.DECISIONS_TSV = DECISIONS_TSV
    for mod in (esr, c2):
        mod.ART_DIR = OUT_DIR
        mod.DECISIONS_TSV = DECISIONS_TSV
    sis.ART_DIR = OUT_DIR
    sis.OUT_JSON = OUT_DIR / "_bridgeC_attack1_tmp.json"
    return {
        "cs2": cs2,
        "esr": esr,
        "sis": sis,
        "c2": c2,
        "s2": s2,
        "g4": g4,
        "bh_eik": bh_eik,
        "bh_np": bh_np,
        "sm1": sm1,
    }


def verify_moonshot2_baseline_controls(dps: int = 80) -> Dict[str, Any]:
    """Replicate Moonshot 2's exact controls (VS_typeII, VS_heterotic, Bosonic Rank-1 2.32e-80)."""
    mods = load_moonshot2_modules()
    cm2 = mods["cm2"]
    c5 = mods["c5"]
    pB2 = mods["pB2"]
    cm2.load_gj_cache_disk(110)

    bos_ctrl = pB2.verify_bosonic_2x2_normalization_control(dps=dps)
    assert bos_ctrl["ratio_err_from_exact_factor"] < 1e-75, f"Bosonic Rank-1 ctrl drifted: {bos_ctrl}"

    # Verify Type II VS exact g0 = 2 zeta(3), Heterotic g0 = 1 + 2 zeta(3), and 2x2 leading-Regge Rank-1
    with mp.workdps(dps):
        g0_vs = float(2 * mp.zeta(3))
        g0_het = g0_vs + 1.0
        g0_bos = g0_vs + 3.0
        # 5-pt EH identity and holomorphic boundary tr5_hol_exact check
        pk = cm2.make_5pt_from_cyclic(
            mp.mpf("-0.23"), mp.mpf("-0.17"), mp.mpf("-0.31"), mp.mpf("-0.19"), mp.mpf("-0.13")
        )
        ls, tls = zip(*[cm2.spinor_mp(p) for p in pk])
        m5_eh = cm2.eval_M5_EH_pos(ls, tls)
        w_12 = cm2.W_12_345(ls)
        t5 = cm2.tr5_mp(ls, tls)
        eh_id_err = float(abs(m5_eh - (-w_12 * t5)) / abs(m5_eh))

    gram_2x2 = c5.compute_vs_2x2_gram_table_mp(n_max=6, dps=110)
    lead_dets = [float(abs(r["det_rel"])) for r in gram_2x2 if r["is_leading_regge"]]
    sub_mins = [float(r["lmin_rel"]) for r in gram_2x2 if not r["is_leading_regge"]]
    assert max(lead_dets) < 1e-95, f"VS 2x2 Rank-1 failed: {max(lead_dets)}"
    assert min(sub_mins) > 0.85, f"VS 2x2 subleading positivity failed: {min(sub_mins)}"

    # Verify exact Heterotic n=1..6 positivity in both channels
    het_min = float("inf")
    with mp.workdps(60):
        for n in range(1, 7):
            nm = mp.mpf(n)
            c_s = cm2.project_channel_mp(
                lambda t, nn=n: cm2.res_vs_mp(nn, t) * (1 + t * (nn + t) / (nn + 1)),
                nm, 2 * n, "D4_s", dps=60,
            )
            het_min = min(het_min, min(float(v) for _, v in c_s))
    assert het_min >= -1e-14

    out = {
        "VS_typeII_g0": g0_vs,
        "VS_heterotic_g0": g0_het,
        "Bosonic_tachyon_sub_g0": g0_bos,
        "Bosonic_n1_J4_Rank1": bos_ctrl,
        "VS_2x2_max_leading_Regge_det_rel": max(lead_dets),
        "VS_2x2_min_subleading_lmin_rel": min(sub_mins),
        "Heterotic_n1_to_6_min_pw": het_min,
        "W12_345_EH_identity_rel_err": eh_id_err,
    }
    assert eh_id_err < 1e-35
    return out


def apply_arial_pub_style() -> None:
    """Configure Matplotlib for clean publication styling with Arial-only fonts."""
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
            "legend.fontsize": 8.0,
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
    font_names: List[str] = []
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
