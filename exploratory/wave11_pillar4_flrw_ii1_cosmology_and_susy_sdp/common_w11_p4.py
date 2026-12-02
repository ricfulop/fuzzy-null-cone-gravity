#!/usr/bin/env python3
"""Shared constants, strict I/O, font checks, and logging for Wave 11 Pillar 4."""

from __future__ import annotations

import json
import os
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

PILLAR4_W11_DIR = Path(__file__).resolve().parent
REPO_ROOT = PILLAR4_W11_DIR.parents[1]
FIG_DIR = PILLAR4_W11_DIR / "figures"
DECISIONS_TSV = PILLAR4_W11_DIR / "decisions.tsv"

WAVE10_P4_DIR = REPO_ROOT / "exploratory" / "wave10_pillar4_experimental_predictions"
WAVE10_P3_DIR = REPO_ROOT / "exploratory" / "wave10_pillar3_fuzzy_bg_graviton_and_thimbles"
WAVE8_W2_DIR = REPO_ROOT / "exploratory" / "wave8_wall2_nonstring_matrix_gravity"
BRIDGE_D_DIR = REPO_ROOT / "exploratory" / "toe_bridges" / "bridgeD_critical_ikkt"

for _p in (WAVE10_P4_DIR, WAVE10_P3_DIR, WAVE8_W2_DIR, BRIDGE_D_DIR):
    _ps = str(_p)
    if _ps not in sys.path:
        sys.path.insert(0, _ps)

import common_pillar4 as cp4  # noqa: E402

HBAR_J_S = cp4.HBAR_J_S
C_M_S = cp4.C_M_S
G_SI = cp4.G_SI
MPC_M = cp4.MPC_M
L_PL_STD_M = cp4.L_PL_STD_M
T_PL_STD_S = cp4.T_PL_STD_S
M_PL_RED_GEV = cp4.M_PL_RED_GEV
M_PL_STD_GEV = cp4.M_PL_STD_GEV
GAMMA_ENP_INF = cp4.GAMMA_ENP_INF
LAMBDA_OBS_LP2 = cp4.LAMBDA_OBS_LP2
K_DS_OBS = cp4.K_DS_OBS
S_DS_OBS_NATS = cp4.S_DS_OBS_NATS
OKABE_ITO = cp4.OKABE_ITO

assert_no_banned_tokens = cp4.assert_no_banned_tokens
check_no_nans = cp4.check_no_nans
apply_arial_pub_style = cp4.apply_arial_pub_style
verify_pdf_arial_only = cp4.verify_pdf_arial_only
sha256_file = cp4.sha256_file


def save_json_strict(path: str | Path, payload: Any) -> Path:
    """Validate finiteness and zero banned tokens, then write strict RFC-8259 JSON."""
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    check_no_nans(payload, path=out.name)
    raw = json.dumps(payload, indent=2, default=cp4._json_default, sort_keys=False, allow_nan=False) + "\n"
    assert_no_banned_tokens(raw, context=out.name)
    tmp = out.with_suffix(out.suffix + ".tmp")
    tmp.write_text(raw, encoding="utf-8")
    os.replace(tmp, out)
    return out


def _clean_tsv_field(val: Any) -> str:
    return str(val).replace("\t", " ").replace("\r", " ").replace("\n", " ").strip()


def append_decision(
    phase: str,
    decision: str,
    why: str,
    evidence: str,
    result: str,
    tsv_path: Path = DECISIONS_TSV,
) -> Path:
    """Append a structured audit row to Wave 11 Pillar 4 decisions.tsv."""
    tsv_path.parent.mkdir(parents=True, exist_ok=True)
    fields = [_clean_tsv_field(x) for x in (phase, decision, why, evidence, result)]
    ts = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    row = "\t".join([ts, *fields]) + "\n"
    assert_no_banned_tokens(row, context=tsv_path.name)
    if not tsv_path.exists():
        tsv_path.write_text("ts\tphase\tdecision\twhy\tevidence\tresult\n", encoding="utf-8")
    with tsv_path.open("a", encoding="utf-8") as fh:
        fh.write(row)
    return tsv_path


def save_figure_triplet(fig: Any, stem: str, fig_dir: Path = FIG_DIR) -> dict[str, Any]:
    """Save 300-dpi PNG, Arial-checked PDF, and clean SVG triplet inside Wave 11 figures/."""
    fig_dir.mkdir(parents=True, exist_ok=True)
    png_path = fig_dir / f"{stem}.png"
    pdf_path = fig_dir / f"{stem}.pdf"
    svg_path = fig_dir / f"{stem}.svg"
    fig.savefig(png_path, dpi=300, bbox_inches="tight")
    fig.savefig(pdf_path, bbox_inches="tight")
    fig.savefig(svg_path, bbox_inches="tight")
    assert_no_banned_tokens(svg_path.read_text(encoding="utf-8"), context=svg_path.name)
    fonts = verify_pdf_arial_only(pdf_path)
    return {
        "png": str(png_path),
        "pdf": str(pdf_path),
        "svg": str(svg_path),
        "pdf_fonts": fonts,
        "sha256_png": sha256_file(png_path),
        "sha256_pdf": sha256_file(pdf_path),
        "sha256_svg": sha256_file(svg_path),
    }
