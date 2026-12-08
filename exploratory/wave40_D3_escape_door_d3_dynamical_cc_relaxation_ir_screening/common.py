"""Shared high-precision physical constants and strict RFC-8259 JSON utilities for W40-D3."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

import mpmath as mp

TRACK_DIR = Path(__file__).resolve().parent
REPO_ROOT = TRACK_DIR.parent.parent
RESULTS_DIR = TRACK_DIR / "results"
ARTIFACTS_DIR = (
    REPO_ROOT
    / "artifacts"
    / "wave40-D3-escape-door-d3-dynamical-cc-relaxation-ir-screening-2026-12-07"
)

MP_DPS = 100
mp.mp.dps = MP_DPS


def load_constants() -> dict[str, mp.mpf]:
    """Return 100-digit campaign-aligned CODATA / Planck 2018 / PDG physical constants."""
    mp.mp.dps = MP_DPS
    pi = mp.pi

    # Exact CODATA 2018 conversion factors
    hbar_GeV_s = mp.mpf("6.582119569e-25")
    c_m_s = mp.mpf("2.99792458e8")
    hbar_c_GeV_m = hbar_GeV_s * c_m_s  # ~1.973269804e-16 GeV*m
    kB_GeV_K = mp.mpf("8.617333262e-14")
    Mpc_m = mp.mpf("3.0856775814913673e22")
    AU_m = mp.mpf("1.495978707e11")

    # Campaign-aligned Planck scales (matching W31-A, W34-A, W37-A, W39-C)
    M_Pl = mp.mpf("1.220890e19")  # full Planck mass G_N^{-1/2} [GeV]
    G_N = mp.mpf(1) / (M_Pl ** 2)  # [GeV^{-2}]
    M_P = M_Pl / mp.sqrt(8 * pi)  # reduced Planck mass (8 pi G_N)^{-1/2} ~ 2.435323e18 GeV
    kappa2 = 16 * pi * G_N  # 2 / M_P^2

    # Planck 2018 cosmology (H0 = 67.4 km/s/Mpc, Omega_Lambda = 0.6847)
    H0_km_s_Mpc = mp.mpf("67.4")
    H0_s_inv = (H0_km_s_Mpc * mp.mpf("1e3")) / Mpc_m
    H0 = H0_s_inv * hbar_GeV_s  # ~1.43764e-42 GeV
    Omega_Lambda = mp.mpf("0.6847")
    rho_crit = 3 * (M_P ** 2) * (H0 ** 2)
    rho_Lambda = Omega_Lambda * rho_crit  # ~2.518e-47 GeV^4
    H_Lambda = H0 * mp.sqrt(Omega_Lambda)  # ~1.190e-42 GeV
    S_dS_Lambda = pi * (M_Pl ** 2) / (H_Lambda ** 2)  # = 24 pi^2 M_P^4 / rho_Lambda ~ 3.31e122
    ell_Lambda_m = hbar_c_GeV_m / H_Lambda

    # Standard Model phase-transition scales (matching W31-A, W37-A, W38-B, W39-C)
    m_H = mp.mpf("125.11")  # GeV
    v_EW = mp.mpf("246.22")  # GeV
    DeltaV_EW = (m_H ** 2) * (v_EW ** 2) / 8  # ~1.1888e8 GeV^4 (+54.67 dex)
    T_EW = mp.mpf("159.5")  # GeV (lattice SM crossover)
    g_star_EW = mp.mpf("106.75")

    DeltaV_QCD = mp.mpf("0.2") ** 4  # 1.6e-3 GeV^4 (+43.80 dex)
    f_pi = mp.mpf("0.0922")  # GeV
    m_pi = mp.mpf("0.13957")  # GeV
    DeltaV_QCD_chiral = (f_pi ** 2) * (m_pi ** 2)  # ~1.656e-4 GeV^4 (+42.82 dex)
    T_QCD = mp.mpf("0.155")  # GeV (lattice QCD crossover)
    g_star_QCD_high = mp.mpf("51.25")
    g_star_QCD_low = mp.mpf("17.25")

    # Thermal & inflationary scales
    H_inf = mp.mpf("1.0e13")  # GeV canonical inflation (W37-A)
    H_inf_staro = mp.mpf("1.4e13")  # GeV Starobinsky inflation (W37-A)
    V_GUT = mp.mpf("1.0e16") ** 4  # GeV^4
    T_BBN_floor = mp.mpf("4.1e-3")  # GeV (4.1 MeV, W38-C / W39-C)
    T_BBN = mp.mpf("1.0e-3")  # GeV (1.0 MeV)
    g_star_BBN = mp.mpf("10.75")
    T_CMB_K = mp.mpf("2.7255")
    T_0 = T_CMB_K * kB_GeV_K  # ~2.3487e-13 GeV
    g_stars_0 = mp.mpf(43) / mp.mpf(11)
    z_eq = mp.mpf("3402")
    z_rec = mp.mpf("1089.92")

    # Fifth-force / PPN / multimessenger experimental bounds
    cassini_gamma_m1 = mp.mpf("2.3e-5")  # Bertotti et al. 2003
    lee_2020_length_m = mp.mpf("38.6e-6")  # 38.6 um
    lee_2020_mass_GeV = hbar_c_GeV_m / lee_2020_length_m  # ~5.112e-12 GeV = 5.112 meV
    microscope_eta_EP = mp.mpf("1.5e-15")  # Touboul et al. 2022
    gw170817_cT_upper = mp.mpf("1.4e-15")  # W38-B post-GW170817 beta bound
    bbn_Delta_Neff_max = mp.mpf("0.17")
    chameleon_lambda0_max_m = mp.mpf("1.0") * Mpc_m  # Wang-Hui-Khoury 1208.4612

    return {
        "hbar_GeV_s": hbar_GeV_s,
        "c_m_s": c_m_s,
        "hbar_c_GeV_m": hbar_c_GeV_m,
        "kB_GeV_K": kB_GeV_K,
        "Mpc_m": Mpc_m,
        "AU_m": AU_m,
        "M_Pl": M_Pl,
        "G_N": G_N,
        "M_P": M_P,
        "kappa2": kappa2,
        "H0": H0,
        "Omega_Lambda": Omega_Lambda,
        "rho_crit": rho_crit,
        "rho_Lambda": rho_Lambda,
        "H_Lambda": H_Lambda,
        "S_dS_Lambda": S_dS_Lambda,
        "ell_Lambda_m": ell_Lambda_m,
        "m_H": m_H,
        "v_EW": v_EW,
        "DeltaV_EW": DeltaV_EW,
        "T_EW": T_EW,
        "g_star_EW": g_star_EW,
        "DeltaV_QCD": DeltaV_QCD,
        "DeltaV_QCD_chiral": DeltaV_QCD_chiral,
        "T_QCD": T_QCD,
        "g_star_QCD_high": g_star_QCD_high,
        "g_star_QCD_low": g_star_QCD_low,
        "H_inf": H_inf,
        "H_inf_staro": H_inf_staro,
        "V_GUT": V_GUT,
        "T_BBN_floor": T_BBN_floor,
        "T_BBN": T_BBN,
        "g_star_BBN": g_star_BBN,
        "T_0": T_0,
        "g_stars_0": g_stars_0,
        "z_eq": z_eq,
        "z_rec": z_rec,
        "cassini_gamma_m1": cassini_gamma_m1,
        "lee_2020_length_m": lee_2020_length_m,
        "lee_2020_mass_GeV": lee_2020_mass_GeV,
        "microscope_eta_EP": microscope_eta_EP,
        "gw170817_cT_upper": gw170817_cT_upper,
        "bbn_Delta_Neff_max": bbn_Delta_Neff_max,
        "chameleon_lambda0_max_m": chameleon_lambda0_max_m,
    }


def mpf_float(x: mp.mpf) -> float:
    """Convert mpmath scalar to finite IEEE-754 float (fail closed on non-finite)."""
    val = float(x)
    if val != val or val in (float("inf"), float("-inf")):
        raise ValueError(f"Non-finite float conversion for {x}")
    return val


def mpf_str(x: mp.mpf, digits: int = 20) -> str:
    """Deterministic decimal string representation of mpmath value."""
    return mp.nstr(x, n=digits)


def write_strict_json(path: Path, payload: Any) -> str:
    """Write canonical deterministic RFC-8259 JSON and return its SHA-256 hex digest."""
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n"
    path.write_text(text, encoding="utf-8")
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def sha256_file(path: Path) -> str:
    """Compute SHA-256 hex digest of a file."""
    return hashlib.sha256(path.read_bytes()).hexdigest()
