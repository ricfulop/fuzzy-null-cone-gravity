"""Shared constants, paths, and strict deterministic I/O for Wave 42 Track W42-INV4."""

from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
from typing import Any

import mpmath as mp

TRACK_DIR = Path(__file__).resolve().parent
REPO_ROOT = TRACK_DIR.parent.parent
RESULTS_DIR = TRACK_DIR / "results"
FIGURES_DIR = TRACK_DIR / "figures"
ARTIFACTS_DIR = (
    REPO_ROOT / "artifacts" / "wave42-inv4-global-topological-cc-architecture-2026-12-07"
)

DESIGN_GATE_PATH = TRACK_DIR / "design_gate.json"

# Standard high-precision working precision (>= 100 dps mandated by design_gate.json)
MP_DPS = 110

# Shared campaign constants (exact match to design_gate.json and W40-D3 / Wave 25 A5)
M_PL_GEV = mp.mpf("1.22089e19")
M_P_GEV = mp.mpf("2.43536e18")
H0_GEV = mp.mpf("1.43692352e-42")
OMEGA_LAMBDA = mp.mpf("0.6847")
OMEGA_M = mp.mpf("0.3153")
OMEGA_R_FID = mp.mpf("9.182e-5")
RHO_LAMBDA_OBS_GEV4 = mp.mpf("2.515447e-47")

# Standard Model phase-transition constants (matching W40-D3 / W31-A)
T_EW_GEV = mp.mpf("159.5")
G_STAR_EW = mp.mpf("106.75")
EW_JUMP_GEV4 = mp.mpf("1.1888e8")

T_QCD_GEV = mp.mpf("0.155")
G_STAR_QCD = mp.mpf("17.25")
QCD_JUMP_GEV4 = mp.mpf("1.6e-3")

T_BBN_GEV = mp.mpf("1.0e-3")
G_STAR_BBN = mp.mpf("10.75")
BBN_REHEAT_FLOOR_MEV = mp.mpf("4.1")
DNEFF_LIMIT = mp.mpf("0.17")

T_CMB_0_GEV = mp.mpf("2.34865e-13")
G_STAR_S_0 = mp.mpf("3.9091")
T_EQ_GEV = mp.mpf("8.0e-10")
RHO_EQ_GEV4 = mp.mpf("2.6e-37")

# Unit conversions (exact PDG / SI)
HBAR_GEV_S = mp.mpf("6.582119569e-25")
HBAR_C_GEV_M = mp.mpf("1.973269804e-16")
GEV_TO_EV = mp.mpf("1e9")
SEC_PER_YEAR = mp.mpf("31557600")
MPC_IN_M = mp.mpf("3.085677581491367e22")

# Observational bounds
CASSINI_GAMMA_MINUS_1 = mp.mpf("2.3e-5")
LEE_2020_LENGTH_UM = mp.mpf("38.6")
LEE_2020_MASS_MEV = mp.mpf("5.112")
GW170817_CT_UPPER = mp.mpf("1.4e-15")
HIGGS_INSTABILITY_GEV = mp.mpf("1.0e10")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _sanitize_strict_json(obj: Any) -> Any:
    """Recursively validate RFC-8259 JSON compliance (reject NaN/Infinity/mpf)."""
    if isinstance(obj, bool) or obj is None or isinstance(obj, (str, int)):
        return obj
    if isinstance(obj, float):
        if not math.isfinite(obj):
            raise ValueError(f"Non-finite float not allowed in strict JSON: {obj!r}")
        return obj
    if isinstance(obj, dict):
        return {str(k): _sanitize_strict_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_sanitize_strict_json(v) for v in obj]
    raise TypeError(f"Unsupported type for strict JSON: {type(obj).__name__}")


def write_strict_json(path: Path, payload: Any) -> str:
    """Write canonical sorted-key RFC-8259 JSON and return its SHA-256 hex digest."""
    clean = _sanitize_strict_json(payload)
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(clean, indent=2, sort_keys=True, allow_nan=False) + "\n"
    path.write_text(text, encoding="utf-8")
    return sha256_file(path)


def load_design_gate() -> dict[str, Any]:
    return json.loads(DESIGN_GATE_PATH.read_text(encoding="utf-8"))


def verify_pinned_wave25_files() -> dict[str, Any]:
    """Verify live SHA-256 of all pinned Wave 25 E-BAO, Link-4, and Link-1 files."""
    gate = load_design_gate()
    pins = gate["pinned_wave25_files"]
    records: dict[str, Any] = {}
    all_ok = True
    for name, spec in pins.items():
        fpath = REPO_ROOT / spec["path"]
        exists = fpath.exists()
        actual = sha256_file(fpath) if exists else None
        ok = exists and (actual == spec["sha256"])
        if not ok:
            all_ok = False
        records[name] = {
            "path": spec["path"],
            "expected_sha256": spec["sha256"],
            "actual_sha256": actual,
            "verified": ok,
        }
    return {
        "all_verified": all_ok,
        "count_verified": sum(1 for r in records.values() if r["verified"]),
        "count_total": len(records),
        "files": records,
    }


def ds_entropy_from_rho(rho_lambda_gev4: mp.mpf) -> mp.mpf:
    """Exact de Sitter Gibbons-Hawking horizon entropy S_dS = 24 pi^2 M_P^4 / rho_Lambda."""
    return mp.mpf(24) * (mp.pi ** 2) * (M_P_GEV ** 4) / rho_lambda_gev4


def rho_from_ds_entropy(s_ds: mp.mpf) -> mp.mpf:
    """Inverse map rho_Lambda = 24 pi^2 M_P^4 / S_dS."""
    return mp.mpf(24) * (mp.pi ** 2) * (M_P_GEV ** 4) / s_ds


def h_from_rho(rho_gev4: mp.mpf) -> mp.mpf:
    """Friedmann Hubble rate H = sqrt(rho / (3 M_P^2))."""
    return mp.sqrt(rho_gev4 / (mp.mpf(3) * M_P_GEV ** 2))
