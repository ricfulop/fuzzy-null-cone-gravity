#!/usr/bin/env python3
"""SHA-256-verified dataset loaders shared across parallel Wave 13 ToE worktrees."""

from __future__ import annotations

import csv
import hashlib
import json
import os
import warnings
from pathlib import Path
from typing import Any, Dict, Tuple

import h5py
import numpy as np
from astropy.io.votable import parse as parse_votable
from astropy.units import UnitsWarning

HERE = Path(__file__).resolve().parent
DEFAULT_DATA_CACHE = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/observational_datasets_cache")
MANIFEST_PATH = HERE / "datasets_manifest.json"


def get_cache_root() -> Path:
    return Path(os.environ.get("QG_DATA_CACHE", str(DEFAULT_DATA_CACHE)))


def load_manifest() -> Dict[str, Any]:
    return json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))


def verified_path(key: str) -> Path:
    """Resolve file path in QG_DATA_CACHE and verify its SHA-256 against datasets_manifest.json."""
    mf = load_manifest()
    entry = mf["files"][key]
    p = get_cache_root() / entry["rel_path"]
    if not p.exists():
        raise FileNotFoundError(f"Missing cached dataset file {p}; run fetch_and_verify_datasets.py")
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    digest = h.hexdigest()
    if digest != entry["sha256"]:
        raise AssertionError(f"SHA-256 mismatch for {key}: {digest} != {entry['sha256']}")
    return p


def load_gwosc_strain(event_name: str, detector: str = "H1") -> Dict[str, Any]:
    """Load verified GWOSC 4 kHz strain array and merger metadata."""
    meta = json.loads(verified_path(f"gwosc_{event_name}_meta").read_text(encoding="utf-8"))
    ev = next(iter(meta["events"].values()))
    p_h5 = verified_path(f"gwosc_{event_name}_{detector}_hdf5")
    with h5py.File(p_h5, "r") as hf:
        strain = np.asarray(hf["/strain/Strain"], dtype=np.float64)
        xstart = float(hf["/strain/Strain"].attrs["Xstart"])
        dt = float(hf["/strain/Strain"].attrs["Xspacing"])
    return {
        "event": event_name,
        "detector": detector,
        "gps_merger": float(ev["GPS"]),
        "gps_start": xstart,
        "dt": dt,
        "strain": strain,
    }


def load_desi_dr2_bao() -> Dict[str, Any]:
    """Load official DESI DR2 BAO mean vector and full covariance matrix."""
    p_mean = verified_path("desi_dr2_mean")
    p_cov = verified_path("desi_dr2_cov")
    zs, vals, qtys = [], [], []
    for ln in p_mean.read_text(encoding="utf-8").splitlines():
        s = ln.strip()
        if not s or s.startswith("#"):
            continue
        parts = s.split()
        zs.append(float(parts[0]))
        vals.append(float(parts[1]))
        qtys.append(parts[2])
    return {
        "z": np.asarray(zs, dtype=np.float64),
        "mean": np.asarray(vals, dtype=np.float64),
        "quantities": qtys,
        "cov": np.loadtxt(p_cov, dtype=np.float64),
    }


def load_sdss_dr12_fs8() -> Dict[str, Any]:
    """Load SDSS DR12 full-shape BAO + f*sigma8 mean vector and full covariance."""
    p_mean = verified_path("sdss_dr12_fs_mean")
    p_cov = verified_path("sdss_dr12_fs_cov")
    zs, vals, tags = [], [], []
    for ln in p_mean.read_text(encoding="utf-8").splitlines():
        s = ln.strip()
        if not s or s.startswith("#"):
            continue
        parts = s.split()
        zs.append(float(parts[0]))
        vals.append(float(parts[1]))
        tags.append(parts[2] if len(parts) > 2 else "")
    return {
        "z": np.asarray(zs, dtype=np.float64),
        "mean": np.asarray(vals, dtype=np.float64),
        "tags": tags,
        "cov": np.loadtxt(p_cov, dtype=np.float64),
    }


def load_desy5_sn() -> Dict[str, Any]:
    """Load DES-SN5YR Hubble diagram and systematic covariance."""
    p_hd = verified_path("desy5_hd")
    p_cov = verified_path("desy5_cov")
    with open(p_hd, encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
    z_hd = np.array([float(r["zHD"]) for r in rows], dtype=np.float64)
    mu = np.array([float(r["MU"]) for r in rows], dtype=np.float64)
    mu_err = np.array([float(r["MUERR_FINAL"]) for r in rows], dtype=np.float64)
    lines = [ln.strip() for ln in p_cov.read_text(encoding="utf-8").splitlines() if ln.strip()]
    n = int(lines[0])
    cov_sys = np.array([float(x) for x in lines[1:]], dtype=np.float64).reshape((n, n))
    return {"zHD": z_hd, "MU": mu, "MUERR_FINAL": mu_err, "cov_sys": cov_sys}


def load_pantheon_plus_sn() -> Dict[str, Any]:
    """Load Pantheon+SH0ES 1,701 SNe Ia dataset and STAT+SYS covariance."""
    p_dat = verified_path("pantheon_dat")
    p_cov = verified_path("pantheon_cov")
    lines = [ln.strip() for ln in p_dat.read_text(encoding="utf-8").splitlines() if ln.strip()]
    hdr = lines[0].split()
    idx_z = hdr.index("zHD")
    idx_m = hdr.index("m_b_corr")
    idx_me = hdr.index("m_b_corr_err_DIAG")
    z_hd, m_b, m_b_err = [], [], []
    for ln in lines[1:]:
        parts = ln.split()
        z_hd.append(float(parts[idx_z]))
        m_b.append(float(parts[idx_m]))
        m_b_err.append(float(parts[idx_me]))
    clines = [ln.strip() for ln in p_cov.read_text(encoding="utf-8").splitlines() if ln.strip()]
    n = int(clines[0])
    cov = np.array([float(x) for x in clines[1:]], dtype=np.float64).reshape((n, n))
    return {
        "zHD": np.asarray(z_hd, dtype=np.float64),
        "m_b_corr": np.asarray(m_b, dtype=np.float64),
        "m_b_corr_err_DIAG": np.asarray(m_b_err, dtype=np.float64),
        "cov": cov,
    }


def load_planck_pr3_spectra() -> Dict[str, np.ndarray]:
    """Load binned ESA Planck PR3 TT, TE, EE spectra."""
    return {
        "TT": np.loadtxt(verified_path("planck_tt"), dtype=np.float64),
        "TE": np.loadtxt(verified_path("planck_te"), dtype=np.float64),
        "EE": np.loadtxt(verified_path("planck_ee"), dtype=np.float64),
    }


def load_heasarc_table(mission_key: str):
    """Load verified NASA HEASARC VOTable ('ixpe_master', 'fermi_gbm_bright', or 'nicer_master_deep')."""
    p = verified_path(f"heasarc_{mission_key}")
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", category=UnitsWarning)
        return parse_votable(str(p)).get_first_table().to_table()
