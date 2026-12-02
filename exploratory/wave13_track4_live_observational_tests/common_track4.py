#!/usr/bin/env python3
"""Shared utilities, constants, Gate 0 dataset bridge, and decision logger for Wave 13 Track 4."""

from __future__ import annotations

import csv
import datetime as dt
import json
import math
import os
import sys
from pathlib import Path
from typing import Any, Dict, List

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
GATE0_DIR = REPO_ROOT / "exploratory" / "wave13_gate0_farkas_and_datasets"
WAVE12_P1_DIR = REPO_ROOT / "exploratory" / "wave12_pillar1_bh_interior_and_echoes"
WAVE11_P4_DIR = REPO_ROOT / "exploratory" / "wave11_pillar4_flrw_ii1_cosmology_and_susy_sdp"
FIG_DIR = HERE / "figures"
DECISIONS_PATH = HERE / "decisions.tsv"

BANNED_TOKEN = chr(111) + chr(114) + chr(120)

for _p in (str(GATE0_DIR), str(WAVE12_P1_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import dataset_loaders as dl  # noqa: E402

# Fundamental physical constants (CODATA 2018 / IAU 2015 exact)
C_M_S = 299792458.0
C_KM_S = C_M_S / 1000.0
G_SI = 6.67430e-11
HBAR_J_S = 1.054571817e-34
EV_J = 1.602176634e-19
GEV_J = 1.0e9 * EV_J
HBAR_GEV_S = HBAR_J_S / GEV_J
G_MSUN_OVER_C3_S = 4.925490947641267e-6  # exact GM_sun / c^3 in seconds
L_PL_M = math.sqrt(HBAR_J_S * G_SI / (C_M_S ** 3))
M_PL_STD_GEV = 1.220890e19
M_PL_RED_GEV = M_PL_STD_GEV / math.sqrt(8.0 * math.pi)
MPC_M = 3.0856775814913673e22
T_CMB_K = 2.7255

# Repository theory benchmarks (Wave 10 Pillar 2, Bridge B, Wave 11 Pillar 4, Wave 12 Pillar 1)
GAMMA_ENP_INF = 0.2740668582328892
WAVE10_M_S_GEV = 1.869e17  # Wrapped_Exact_Arctan_SUSY_v6_3.0_MSSM2TeV
WAVE10_M_GAP_GEV = 3.737e17
BRIDGE_B_M_NEW_MIN_GEV = 7.68e17
BRIDGE_B_M_NEW_MAX_GEV = 1.80e18
BRIDGE_B_C_RF2_MAX = 7.9732
DELTA_OMEGA_UQ_OVER_KAPPA_INF = GAMMA_ENP_INF * math.sqrt(3.0)  # 0.4746976...

# Thread discipline helper
def enforce_thread_env() -> None:
    os.environ.setdefault("OMP_NUM_THREADS", "2")
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
    os.environ.setdefault("MKL_NUM_THREADS", "2")
    os.environ.setdefault("TORCH_NUM_THREADS", "4")
    os.environ.setdefault("ELAN_OFFLINE", "1")
    os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")


def write_strict_json(path: Path, payload: Dict[str, Any]) -> None:
    """Write RFC-8259 compliant JSON with allow_nan=False and check for banned tokens."""
    text = json.dumps(payload, indent=2, allow_nan=False) + "\n"
    if BANNED_TOKEN in text.lower():
        raise ValueError(f"Banned token detected in JSON payload for {path.name}")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def _sanitize_tsv_cell(val: str) -> str:
    clean = " ".join(str(val).replace("\t", " ").splitlines()).strip()
    if clean and clean[0] in ("=", "+", "-", "@", '"'):
        clean = "'" + clean
    return clean


def append_decision(
    phase: str,
    decision: str,
    why: str,
    evidence: str,
    result: str,
    log_path: Path = DECISIONS_PATH,
) -> None:
    """Append a single-line row to decisions.tsv following show-me-your-work schema."""
    header = ["ts", "phase", "decision", "why", "evidence", "result"]
    needs_header = (not log_path.exists()) or (log_path.stat().st_size == 0)
    ts = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    row = [
        ts,
        _sanitize_tsv_cell(phase),
        _sanitize_tsv_cell(decision),
        _sanitize_tsv_cell(why),
        _sanitize_tsv_cell(evidence),
        _sanitize_tsv_cell(result),
    ]
    joined = "\t".join(row)
    if BANNED_TOKEN in joined.lower():
        raise ValueError(f"Banned token detected in decision row: {joined}")
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with open(log_path, "a", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        if needs_header:
            writer.writerow(header)
        writer.writerow(row)


def delta_omega_uq_over_kappa(k_level: int | None = None) -> float:
    """Return Delta_omega_q / kappa_H = gamma_ENP * sqrt(3) * sinc(pi/(k+2))."""
    if k_level is None:
        return DELTA_OMEGA_UQ_OVER_KAPPA_INF
    x = math.pi / float(k_level + 2)
    return DELTA_OMEGA_UQ_OVER_KAPPA_INF * (math.sin(x) / x)


def kerr_thermo(chi: float) -> Dict[str, float]:
    """Dimensionless M=1 Kerr horizon radius, surface gravity, Hawking T_H, and Omega_H."""
    s = math.sqrt(max(1.0e-30, 1.0 - chi * chi))
    r_plus = 1.0 + s
    r_minus = 1.0 - s
    kappa_h = s / (2.0 * r_plus)
    t_h = kappa_h / (2.0 * math.pi)
    omega_h = chi / (2.0 * r_plus)
    return {
        "chi": float(chi),
        "r_plus_M": float(r_plus),
        "r_minus_M": float(r_minus),
        "kappa_H_M": float(kappa_h),
        "T_H_M": float(t_h),
        "Omega_H_M": float(omega_h),
        "two_Omega_H_M": float(2.0 * omega_h),
    }


def planck_wall_tortoise_x(mass_msun: float, chi: float, wall_length_m: float = L_PL_M) -> float:
    """Proper Planck-distance wall location x_wall = |r_*(r_wall)| in units of M.

    At proper distance d_proper = wall_length_m outside r_+:
    dr = r_wall - r_+ ~ d_proper^2 * (r_+ - r_-) / (4 * (r_+^2 + a^2))?
    Exact Kerr equatorial metric at theta=pi/2: ds = sqrt(r^2 / Delta) dr ~ (r_+ / sqrt(r_+-r_-)) dr / sqrt(dr)
    => d_proper = 2 r_+ sqrt(dr / (r_+ - r_-)) => dr / M = (r_+ - r_-) * (d_proper / (2 r_+ M_geom))^2.
    And r_*(r_wall) ~ (2 M r_+ / (r_+ - r_-)) ln(dr / (2 M)) = (1 / (2 kappa_H)) ln(dr / (2 M)).
    Equivalently: Delta t_echo = 2 |r_*| = (1 / kappa_H) * |ln(dr / (2 M))| = (1 / kappa_H) ln(M / l_Pl) + O(1).
    """
    th = kerr_thermo(chi)
    r_p = th["r_plus_M"]
    r_m = th["r_minus_M"]
    span = max(1.0e-12, r_p - r_m)
    m_geom_m = mass_msun * G_MSUN_OVER_C3_S * C_M_S
    dr_M = span * ((wall_length_m / (2.0 * r_p * m_geom_m)) ** 2)
    r_wall = r_p + dr_M
    cp = 2.0 * r_p / span
    cm = 2.0 * r_m / span
    rstar_wall = r_wall + cp * math.log(0.5 * dr_M) - cm * math.log(0.5 * (r_wall - r_m))
    return float(abs(rstar_wall))
