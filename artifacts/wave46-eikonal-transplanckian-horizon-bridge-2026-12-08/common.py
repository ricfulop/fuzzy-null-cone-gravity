"""Shared utilities for Wave 46 Track 3 (W46-EIKONAL-BRIDGE).

Pins single-threaded BLAS/OMP before numerical imports, provides strict RFC-8259
JSON I/O, pinned read-only SHA-256 verification for W45-FERMIONSCAT and
W45-PRINCIPAL3D inputs, decisions.tsv logging, and Arial-only metadata-free
PDF/PNG figure export.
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
RESULTS = Path(os.environ.get("W46_RESULTS_DIR", str(HERE / "results")))
FIGURES = Path(os.environ.get("W46_FIGURES_DIR", str(HERE / "figures")))
DECISIONS = Path(os.environ.get("W46_DECISIONS", str(HERE / "decisions.tsv")))
MIRROR = REPO / "artifacts" / "wave46-eikonal-transplanckian-horizon-bridge-2026-12-08"

BASE_COMMIT = "a3877c2a74acfb918fc71d9095581578be6c5df8"
FREEZE_COMMIT = "6994be7cba82209f0fd13fffc6d6ad5b1b735af5"
BRANCH_NAME = "research/wave46-eikonal-transplanckian-horizon-bridge-2026-12-08"
QUARANTINED = (
    "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9",
    "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
    "417c8bef2b3726c30a28f50eb7ae417347029945",
)
BANNED_TOKEN = chr(111) + chr(114) + chr(120)

# Exact constants (reduced Planck mass M_P = 1 / sqrt(8 pi G_N))
M_P_GEV_Q = Fraction(2435360000000000000, 1)
M_P_GEV = float(M_P_GEV_Q)
G_N_IN_MP = 1.0 / (8.0 * math.pi)
L_P_IN_MP = math.sqrt(G_N_IN_MP)  # ell_P = 1 / sqrt(8 pi) M_P^-1
M_PL_OVER_M_P = math.sqrt(8.0 * math.pi)  # unreduced Planck mass / reduced Planck mass
EULER_GAMMA = 0.57721566490153286060651209008240243104215933593992
EPS_IR = 1e-6

N_F_WEYL = 48
N_V_GAUGE = 12
N_S_HIGGS = 4
CW_SM48_Q = Fraction(73, 30)
CW_FERMION_Q = Fraction(6, 5)

W45_FERMIONSCAT_LANE = REPO / "exploratory" / "wave45_fermionscat_sm48_chiral_w261r2"
W45_PRINCIPAL3D_LANE = REPO / "exploratory" / "wave45_principal3d_unitary_uq_so31"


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
    return {"all_pins_ok": all_ok, "pins": checked}


def load_w45_fermionscat_p1():
    """Load W45-FERMIONSCAT p1_chiral_5channel_smatrix.py READ-ONLY without mutating W45 or common."""
    w45_str = str(W45_FERMIONSCAT_LANE)
    old_path = list(sys.path)
    stashed: dict[str, Any] = {}
    for mod_name in ("common", "sm48_chiral_content"):
        if mod_name in sys.modules:
            stashed[mod_name] = sys.modules.pop(mod_name)
    sys.path.insert(0, w45_str)
    try:
        mod_path = W45_FERMIONSCAT_LANE / "p1_chiral_5channel_smatrix.py"
        spec = importlib.util.spec_from_file_location("w46_readonly_w45_p1", mod_path)
        assert spec is not None and spec.loader is not None
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        return mod
    finally:
        for mod_name in ("common", "sm48_chiral_content"):
            sys.modules.pop(mod_name, None)
        sys.modules.update(stashed)
        sys.path[:] = old_path


def schwarzschild_radius_mp(sqrt_s_mp: float) -> float:
    """R_s(s) = 2 G_N sqrt(s) = sqrt(s) / (4 pi M_P^2) in M_P^-1 units."""
    return 2.0 * G_N_IN_MP * sqrt_s_mp


def horizon_area_planck(sqrt_s_mp: float) -> float:
    """Dimensionless Schwarzschild area A_Pl(s) = A(s) / G_N = 16 pi G_N s = 2 s / M_P^2."""
    return 2.0 * (sqrt_s_mp * sqrt_s_mp)


def level_k_of_area(area_pl: float) -> int:
    """W45-PRINCIPAL3D horizon level k(A) = floor(A / 4)."""
    return int(math.floor(area_pl / 4.0))


def p_of_area(area_pl: float) -> int:
    """W45-PRINCIPAL3D q-parameter denominator p(A) = k(A) + 2."""
    return level_k_of_area(area_pl) + 2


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
