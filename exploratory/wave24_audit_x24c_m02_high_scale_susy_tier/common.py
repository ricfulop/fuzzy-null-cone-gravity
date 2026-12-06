"""Shared constants and helpers for the X24C audit (independent of Track 24C code)."""
from __future__ import annotations

import hashlib
import json
import math
import os
from pathlib import Path

HERE = Path(__file__).resolve().parent
INPUTS = HERE / "inputs" / "frozen_inputs.json"

# Design-gate inputs (24C design_gate.json, frozen at fdb499e); re-typed here, not imported.
MZ = 91.1876
ALPHA_EM_INV_MZ = 127.93
SIN2_MZ = 0.23122
ALPHA_S = 0.118
ALPHA_S_SIGMA = 0.0009
MH = 125.1
MT = 172.57
MT_SIGMA = 0.29
MW = 80.3692
G_STR = 0.7
KAPLUNOVSKY_GEV = 5.27e17          # M_str = 5.27e17 g_str GeV (DR-bar), Dienes hep-th/9602045 Eq. (2.10)
MS_POINTS = (1.0e10, 1.0e11, 1.0e12)
M_PL_REDUCED = 2.435e18
M_PL = 1.2209e19

# Hadron / lifetime constants
M_P = 0.938272
M_PI0 = 0.1349768
M_KP = 0.493677
HBAR_GEV_S = 6.582119569e-25
YEAR_S = 3.15576e7

# Experimental 90% CL partial-lifetime limits and sensitivities (years)
SUPERK_EPI = 2.4e34          # Takenaka et al. 2010.16098
SUPERK_NUK = 5.9e33          # Abe et al. 1408.1195 (published)
SUPERK_NUK_PRELIM = 8.2e33   # preliminary update, label only
HYPERK_EPI_90 = 7.8e34       # Hyper-K design report 1805.04163, 10 yr
HYPERK_NUK_90 = 3.2e34
HYPERK_EPI_3S = 6.3e34
HYPERK_NUK_3S = 2.0e34
DUNE_NUK_90 = 1.3e34         # DUNE TDR 2002.03005, 400 kt yr

BANNED = bytes([111, 114, 120]).decode()


def env_guard() -> None:
    for k, v in (("OMP_NUM_THREADS", "2"), ("OPENBLAS_NUM_THREADS", "2"), ("MKL_NUM_THREADS", "2")):
        os.environ.setdefault(k, v)


def dump_json(obj, path: Path) -> None:
    text = json.dumps(obj, indent=1, sort_keys=True, allow_nan=False, ensure_ascii=True)
    path.write_text(text + "\n", encoding="ascii")


def sha256_file(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def m_str(g_str: float = G_STR) -> float:
    return KAPLUNOVSKY_GEV * g_str


def load_inputs() -> dict:
    return json.loads(INPUTS.read_text())


def rnd(x, n=6):
    """Round floats recursively to n significant digits for serialisation."""
    if isinstance(x, float):
        if x == 0.0 or not math.isfinite(x):
            return x
        return float(f"{x:.{n}g}")
    if isinstance(x, dict):
        return {k: rnd(v, n) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [rnd(v, n) for v in x]
    return x
