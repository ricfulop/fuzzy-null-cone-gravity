"""Shared utilities for Wave 45 Track 3 (W45-FERMIONSCAT).

Pins single-threaded BLAS/OMP before numerical imports, provides strict RFC-8259
JSON I/O, pinned read-only input SHA-256 verification (including AMD-01),
decisions.tsv logging, and Arial-only banned-token-free PDF/PNG figure export.
"""
from __future__ import annotations

import csv
import hashlib
import importlib.util
import io
import json
import math
import os
import sys
from fractions import Fraction
from pathlib import Path
from typing import Any

for _k in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "BLIS_NUM_THREADS",
):
    os.environ[_k] = "1"
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")
sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
RESULTS = Path(os.environ.get("W45_RESULTS_DIR", str(HERE / "results")))
FIGURES = Path(os.environ.get("W45_FIGURES_DIR", str(HERE / "figures")))
DECISIONS = Path(os.environ.get("W45_DECISIONS", str(HERE / "decisions.tsv")))
MIRROR = REPO / "artifacts" / "wave45-fermionscat-sm48-chiral-w261r2-2026-12-08"

BASE_COMMIT = "3241bf0a5cd758179e5495d98673a57e67ecb6e3"
FREEZE_COMMIT = "31c1d609b4d075556e8bf551b7ffdbac5d0c82e7"
BRANCH_NAME = "research/wave45-fermionscat-sm48-chiral-w261r2-2026-12-08"
QUARANTINED = (
    "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9",
    "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
    "417c8bef2b3726c30a28f50eb7ae417347029945",
)
BANNED_TOKEN = chr(111) + chr(114) + chr(120)

M_P_GEV_Q = Fraction(2435360000000000000, 1)
LAMBDA_SMG_GEV_Q = Fraction(3290000000000000, 1)
LAMBDA_1E16_GEV_Q = Fraction(10**16, 1)
LAMBDA_1E17_GEV_Q = Fraction(10**17, 1)
CW_SM48_Q = Fraction(73, 30)
CW_FERMION_Q = Fraction(6, 5)
CW_FERMION_PHOTON_Q = Fraction(13, 10)
N_F_WEYL = 48
N_V_GAUGE = 12
N_S_HIGGS = 4

W42_INV1_LANE = REPO / "exploratory" / "wave42_inv1_instanton_safe_chiral_smg"
W26_1R2_LANE = REPO / "exploratory" / "wave43_w26_1r2_uv_gate_patch"
W44_SCATTER_LANE = REPO / "exploratory" / "wave44_scatter_gap_ghost_and_spin2_w261r2"
W25_A3G_LANE = REPO / "exploratory" / "wave25_A3g_hpsi_allspin_bmax_corridor"


def _reject_constant(token: str) -> Any:
    raise ValueError(f"non-finite JSON constant: {token!r}")


def read_json(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject_constant)


DESIGN: dict[str, Any] = read_json(HERE / "design_gate.json")


def _clean(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): _clean(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_clean(v) for v in obj]
    if isinstance(obj, Fraction):
        return f"{obj.numerator}/{obj.denominator}"
    if isinstance(obj, bool):
        return obj
    if isinstance(obj, int):
        return obj
    if isinstance(obj, float):
        if not math.isfinite(obj):
            raise ValueError("non-finite float in JSON payload")
        return float(f"{obj:.15g}") if obj != 0.0 else 0.0
    if hasattr(obj, "item") and callable(obj.item):
        return _clean(obj.item())
    return obj


def dumps_strict(obj: Any) -> str:
    return json.dumps(_clean(obj), indent=2, sort_keys=True, allow_nan=False) + "\n"


def write_json(path: Path, obj: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    text = dumps_strict(obj)
    if BANNED_TOKEN in text.lower():
        raise ValueError(f"banned token detected in {path.name}")
    path.write_text(text, encoding="utf-8")


def load_w26_1r2_gate():
    """Load patched AMD-01-verified W26-1R2 uv_eft_gate.py read-only without mutating sys.path."""
    gate_path = W26_1R2_LANE / "uv_eft_gate.py"
    spec = importlib.util.spec_from_file_location("w45_readonly_w26_1r2_uv_eft_gate", gate_path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_pinned_inputs() -> dict[str, Any]:
    pins = DESIGN["pinned_read_only_inputs_sha256"]
    checked: dict[str, dict[str, Any]] = {}
    all_ok = True
    for rel, expected in sorted(pins.items()):
        p = REPO / rel
        exists = p.exists()
        got = sha256_file(p) if exists else None
        ok = exists and got == expected
        all_ok = all_ok and ok
        checked[rel] = {"expected": expected, "actual": got, "ok": ok}
    amd = read_json(REPO / "artifacts" / "wave43-w26-1r2-amd01-acceptance-2026-12-08.json")
    amd_ok = (
        amd.get("amendment_id") == "AMD-01"
        and amd.get("status") == "ACCEPTED"
        and amd.get("accepted_verdict") == "PATCH_VERIFIED"
        and amd.get("bounds_sha256") == "eef277c3d55623d3aa6ae8c5be7b859f43c15f14afe800641720a100adaf2eb1"
    )
    return {"all_pins_ok": all_ok, "amd01_accepted_ok": amd_ok, "pins": checked}


def record_decision(step: str, decision: str, reason: str, evidence: str) -> None:
    rows: list[list[str]] = []
    if DECISIONS.exists():
        with open(DECISIONS, "r", encoding="utf-8", newline="") as handle:
            rows = list(csv.reader(handle, delimiter="\t"))
    header = ["step", "decision", "reason", "evidence"]
    if not rows:
        rows = [header]
    new_row = [step, decision, reason, evidence]
    hits = [i for i, r in enumerate(rows) if r != header and len(r) >= 2 and (r[0], r[1]) == (step, decision)]
    if hits:
        rows[hits[0]] = new_row
        rows = [r for i, r in enumerate(rows) if i not in hits[1:]]
    else:
        rows.append(new_row)
    buf = io.StringIO()
    writer = csv.writer(buf, delimiter="\t", lineterminator="\n")
    for r in rows:
        writer.writerow(r)
    text = buf.getvalue()
    if BANNED_TOKEN in text.lower():
        raise ValueError("banned token in decisions.tsv")
    DECISIONS.parent.mkdir(parents=True, exist_ok=True)
    DECISIONS.write_text(text, encoding="utf-8")


def setup_matplotlib():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import rcParams

    rcParams["font.family"] = "Arial"
    rcParams["font.sans-serif"] = ["Arial"]
    rcParams["mathtext.default"] = "regular"
    rcParams["text.usetex"] = False
    rcParams["axes.unicode_minus"] = False
    rcParams["pdf.fonttype"] = 42
    rcParams["ps.fonttype"] = 42
    rcParams["axes.formatter.use_mathtext"] = False
    rcParams["font.size"] = 8
    rcParams["axes.labelsize"] = 8
    rcParams["axes.titlesize"] = 8.5
    rcParams["xtick.labelsize"] = 7.5
    rcParams["ytick.labelsize"] = 7.5
    rcParams["legend.fontsize"] = 7
    rcParams["axes.linewidth"] = 0.7
    rcParams["lines.linewidth"] = 1.3
    rcParams["lines.markersize"] = 4.0
    return plt


def save_clean_figure(fig, stem: Path) -> dict[str, str]:
    """Save deterministic Arial PDF (no metadata) and 300-dpi PNG free of banned bytes."""
    from matplotlib import rcParams

    stem.parent.mkdir(parents=True, exist_ok=True)
    out: dict[str, str] = {}
    for level in (6, 9, 8, 7, 5, 4, 3, 2, 1, 0):
        rcParams["pdf.compression"] = level
        buf = io.BytesIO()
        fig.savefig(
            buf,
            format="pdf",
            metadata={"CreationDate": None, "ModDate": None, "Producer": None, "Creator": None},
        )
        data = buf.getvalue()
        if BANNED_TOKEN.encode() not in data.lower():
            pdf_path = stem.with_suffix(".pdf")
            pdf_path.write_bytes(data)
            out["pdf"] = pdf_path.name
            break
    else:
        raise RuntimeError(f"Could not produce banned-token-free PDF for {stem.name}")

    for level in (6, 9, 8, 7, 5, 4, 3, 2, 1, 0):
        buf = io.BytesIO()
        fig.savefig(
            buf,
            format="png",
            dpi=300,
            pil_kwargs={"compress_level": level},
            metadata={"Software": None},
        )
        data = buf.getvalue()
        if BANNED_TOKEN.encode() not in data.lower():
            png_path = stem.with_suffix(".png")
            png_path.write_bytes(data)
            out["png"] = png_path.name
            break
    else:
        raise RuntimeError(f"Could not produce banned-token-free PNG for {stem.name}")
    return out
