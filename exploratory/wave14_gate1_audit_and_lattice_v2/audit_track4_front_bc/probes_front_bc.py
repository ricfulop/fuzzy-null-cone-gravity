#!/usr/bin/env python3
"""Cross-family adversarial probes of Wave 13 Track 4 Front B (cosmology), Front C (HEASARC) and the Track 4 Lean file.

Read-only with respect to the audited work. Every audited file is materialised from git commit a0a5f68 into a
private tempfile.mkdtemp() directory, imported there through a shim that supplies the hardened Wave 14 Gate 0
dataset loaders, and never edited. The only file this script writes is probes_front_bc_results.json next to it.

Deterministic: optimisers start from fixed points, and the MCMC replicate study seeds NumPy's global RNG (which
emcee 3.1 copies at sampler construction). Wall-clock timings are printed, never stored.

Usage:
    python3 probes_front_bc.py            # full run (about 15 min on 2 CPU threads)
    python3 probes_front_bc.py --quick    # skip MCMC replicates and use coarse profile grids
"""

from __future__ import annotations

import os

for _k, _v in (
    ("OMP_NUM_THREADS", "2"),
    ("OPENBLAS_NUM_THREADS", "2"),
    ("MKL_NUM_THREADS", "2"),
    ("TORCH_NUM_THREADS", "4"),
    ("ELAN_OFFLINE", "1"),
    ("PYTHONDONTWRITEBYTECODE", "1"),
):
    os.environ[_k] = _v

import argparse  # noqa: E402
import ast  # noqa: E402
import hashlib  # noqa: E402
import importlib  # noqa: E402
import importlib.util  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import re  # noqa: E402
import shutil  # noqa: E402
import subprocess  # noqa: E402
import sys  # noqa: E402
import tempfile  # noqa: E402
import time  # noqa: E402
from pathlib import Path  # noqa: E402
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple  # noqa: E402

sys.dont_write_bytecode = True

import numpy as np  # noqa: E402
from scipy import stats  # noqa: E402
from scipy.integrate import cumulative_trapezoid, quad  # noqa: E402
from scipy.linalg import cho_factor, cho_solve  # noqa: E402
from scipy.optimize import minimize, minimize_scalar  # noqa: E402

# =============================================================================
# Paths, provenance constants
# =============================================================================

OUT = Path(__file__).resolve().parent
REPO = OUT.parents[2]
AUDIT_COMMIT = "a0a5f68"
GATE0_COMMIT = "c47be51"
AUDIT_DIR = "exploratory/wave13_track4_live_observational_tests"
GATE0_DIR = "exploratory/wave13_gate0_farkas_and_datasets"
ARCHIVE = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave13-track4-live-observational-tests-2026-12-02"
)
HARDENED = REPO / "exploratory" / "wave14_gate0_hardening_and_dispatch"
LEAN_BIN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
RESULTS_PATH = OUT / "probes_front_bc_results.json"
BANNED = chr(111) + chr(114) + chr(120)

AUDITED_FILES = (
    "front_b_cosmology_mcmc_model_c.py",
    "front_c_heasarc_multimessenger_bounds.py",
    "common_track4.py",
    "wave13_track4_observational_theorems.lean",
    "front_b_results.json",
    "front_c_results.json",
    "report.md",
    "test_wave13_track4.py",
)

# Literature reference values used by the audit (from the auditor's own knowledge; see findings for uncertainty).
CHW19_REF = {
    "source": "Chen, Huang & Wang 2019, JCAP 02 (2019) 028, Planck 2018 TT,TE,EE+lowE flat-universe distance priors (auditor recollection; not re-read offline)",
    "mean_R_lA_ombh2": [1.7502, 301.471, 0.02236],
    "sigma_R_lA_ombh2": [0.0046, 0.090, 0.00015],
    "corr": [[1.0, 0.46, -0.66], [0.46, 1.0, -0.33], [-0.66, -0.33, 1.0]],
}
# Planck 2018 base_plikHM_TTTEEE_lowl_lowE posterior means (the chain CHW19 compressed): ombh2, omch2, H0.
P18_TTTEEE_LOWE_MEAN = (0.02236, 0.1202, 67.27)
DES_SN5YR_LIT = (0.352, 0.017)   # DES-SN5YR SN-only flat LCDM Omega_m
PANTHEON_LIT = (0.334, 0.018)    # Brout et al. 2022 Pantheon+ SN-only flat LCDM Omega_m

# Independent radiation density (Planck-style, N_eff = 3.044 to match the audited choice)
T_CMB = 2.7255
OMEGA_G_H2_INDEP = 2.469e-5 * (T_CMB / 2.7255) ** 4


def omega_r_h2(n_eff: float) -> float:
    return OMEGA_G_H2_INDEP * (1.0 + (7.0 / 8.0) * (4.0 / 11.0) ** (4.0 / 3.0) * n_eff)


# =============================================================================
# Generic helpers
# =============================================================================


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def git_show(commit: str, relpath: str) -> bytes:
    return subprocess.run(
        ["git", "-C", str(REPO), "show", f"{commit}:{relpath}"], check=True, capture_output=True
    ).stdout


def to_jsonable(x: Any) -> Any:
    if isinstance(x, dict):
        return {str(k): to_jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [to_jsonable(v) for v in x]
    if isinstance(x, (np.bool_, bool)):
        return bool(x)
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.floating, float)):
        v = float(x)
        if not math.isfinite(v):
            raise ValueError(f"non-finite float in results: {v}")
        return v
    if isinstance(x, np.ndarray):
        return to_jsonable(x.tolist())
    return x


def r6(x: float) -> float:
    """Round to 6 significant figures for stable, deterministic JSON."""
    if x == 0.0 or not math.isfinite(x):
        return float(x)
    return float(f"{x:.6g}")


def z_from_chi2(dchi2: float, dof: int) -> float:
    """Two-sided Gaussian-equivalent significance of a chi^2 statistic with `dof` degrees of freedom."""
    if dchi2 <= 0.0:
        return 0.0
    p = float(stats.chi2.sf(dchi2, dof))
    return float(stats.norm.isf(p / 2.0))


def first_crossing(xs: Sequence[float], ys: Sequence[float], thr: float) -> Optional[float]:
    for i in range(1, len(xs)):
        if ys[i - 1] < thr <= ys[i]:
            return float(xs[i - 1] + (thr - ys[i - 1]) * (xs[i] - xs[i - 1]) / (ys[i] - ys[i - 1]))
    return None


# =============================================================================
# Shim: audited files from git + hardened loaders, in a private temp dir
# =============================================================================

STUB_M1D = '''"""Audit stub: the Kerr QNM solver is not exercised by the Front C probes (Kerr rows are ignored)."""
def solve_leaver_kerr_qnm_220(chi, w_prev=None):
    return {"M_omega_real": 0.3737, "M_omega_imag": -0.0890, "converged": True}
'''


class Shim:
    """Materialise the audited Track 4 files from git into mkdtemp and import them against the hardened loaders."""

    def __init__(self) -> None:
        self.root = Path(tempfile.mkdtemp(prefix="t4bc_audit_"))
        # Depth 3 so that common_track4's REPO_ROOT (= HERE.parents[1]) is inside the temp tree: the stale Gate 0
        # loader directory it prepends to sys.path then does not exist and cannot shadow the hardened loader.
        self.dir = self.root / "x" / "y" / "shim"
        self.dir.mkdir(parents=True)
        self.git_sha: Dict[str, str] = {}
        self.archive_sha: Dict[str, str] = {}
        for f in AUDITED_FILES:
            blob = git_show(AUDIT_COMMIT, f"{AUDIT_DIR}/{f}")
            (self.dir / f).write_bytes(blob)
            self.git_sha[f] = sha256_bytes(blob)
            ap = ARCHIVE / f
            self.archive_sha[f] = sha256_bytes(ap.read_bytes()) if ap.exists() else ""
        for f in ("dataset_loaders.py", "datasets_manifest.json"):
            shutil.copy(HARDENED / f, self.dir / f)
        (self.dir / "module1d_kerr_superradiant_echo_phase.py").write_text(STUB_M1D, encoding="utf-8")
        if str(self.dir) not in sys.path:
            sys.path.insert(0, str(self.dir))
        for name in ("dataset_loaders", "common_track4", "front_b_cosmology_mcmc_model_c",
                     "front_c_heasarc_multimessenger_bounds", "module1d_kerr_superradiant_echo_phase"):
            sys.modules.pop(name, None)
        self.dl = importlib.import_module("dataset_loaders")
        self.fb = importlib.import_module("front_b_cosmology_mcmc_model_c")
        self._fc = None
        self._data = None

    @property
    def fc(self):
        if self._fc is None:
            self._fc = importlib.import_module("front_c_heasarc_multimessenger_bounds")
        return self._fc

    @property
    def data(self):
        if self._data is None:
            self._data = self.fb.LiveCosmologyData()
        return self._data

    def source_lines(self, fname: str) -> List[str]:
        return (self.dir / fname).read_text(encoding="utf-8").splitlines()

    def audited_json(self, fname: str) -> Dict[str, Any]:
        return json.loads((self.dir / fname).read_text(encoding="utf-8"))

    def cleanup(self) -> None:
        # The mkdtemp tree is deliberately left in place: deleting the directory of still-imported modules makes
        # CPython 3.13 segfault during interpreter-exit garbage collection on this machine (reproduced, exit 139).
        if str(self.dir) in sys.path:
            sys.path.remove(str(self.dir))


def load_gate0_loader() -> Tuple[Any, Path]:
    """Import the stale Gate 0 loader (c47be51) that the audited code actually ran against, under a private name."""
    tmp = Path(tempfile.mkdtemp(prefix="t4bc_gate0_"))
    for f in ("dataset_loaders.py", "datasets_manifest.json"):
        (tmp / f).write_bytes(git_show(GATE0_COMMIT, f"{GATE0_DIR}/{f}"))
    spec = importlib.util.spec_from_file_location("gate0_stale_dataset_loaders", tmp / "dataset_loaders.py")
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod, tmp


# =============================================================================
# Independent SN likelihood (no audited code)
# =============================================================================


def dm_unitless_grid(z: np.ndarray, om: float, h: float = 0.6736, n: int = 40001) -> np.ndarray:
    """Comoving distance in units of c/H0 for flat LCDM with radiation, fine trapezoid grid (independent code)."""
    zmax = float(np.max(z)) * 1.0001
    zg = np.linspace(0.0, zmax, n)
    or0 = omega_r_h2(3.044) / (h * h)
    e = np.sqrt(om * (1.0 + zg) ** 3 + or0 * (1.0 + zg) ** 4 + (1.0 - om - or0))
    cum = cumulative_trapezoid(1.0 / e, zg, initial=0.0)
    return np.interp(z, zg, cum)


class SNLike:
    """Analytically M-marginalised Gaussian SN likelihood with an explicit covariance."""

    def __init__(self, z_hd: np.ndarray, z_hel: np.ndarray, mag: np.ndarray, cov: np.ndarray) -> None:
        self.z_hd, self.z_hel, self.mag = z_hd, z_hel, mag
        self.cf = cho_factor(cov)
        one = np.ones(len(mag))
        self.c1 = cho_solve(self.cf, one)
        self.s0 = float(one @ self.c1)

    def chi2(self, om: float, use_zhel: bool = True) -> float:
        dm = dm_unitless_grid(self.z_hd, om)
        zfac = self.z_hel if use_zhel else self.z_hd
        d = self.mag - 5.0 * np.log10((1.0 + zfac) * dm)
        s1 = float(self.c1 @ d)
        return float(d @ cho_solve(self.cf, d) - s1 * s1 / self.s0)

    def fit(self, use_zhel: bool = True) -> Dict[str, float]:
        r = minimize_scalar(lambda o: self.chi2(o, use_zhel), bounds=(0.1, 0.7), method="bounded",
                            options={"xatol": 1e-7})
        om = float(r.x)
        # 1-sigma from Delta chi^2 = 1 curvature (central difference)
        h = 0.004
        c0, cp, cm = self.chi2(om, use_zhel), self.chi2(om + h, use_zhel), self.chi2(om - h, use_zhel)
        sig = math.sqrt(2.0 * h * h / max(cp - 2.0 * c0 + cm, 1e-12))
        return {"Om_best": om, "Om_sigma": sig, "chi2_min": c0, "n_sne": int(len(self.mag))}


def desy5_arrays(dl: Any) -> Dict[str, np.ndarray]:
    import csv

    dy = dl.load_desy5_sn()
    with open(dl.verified_path("desy5_hd"), encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
    dy["zHEL"] = np.array([float(r["zHEL"]) for r in rows], dtype=np.float64)
    return dy


def pantheon_arrays(dl: Any) -> Dict[str, Any]:
    pp = dl.load_pantheon_plus_sn()
    lines = [ln.split() for ln in dl.verified_path("pantheon_dat").read_text(encoding="utf-8").splitlines() if ln.strip()]
    hdr = lines[0]
    col = {k: hdr.index(k) for k in ("zHD", "zHEL", "IS_CALIBRATOR", "m_b_corr")}
    pp["zHEL"] = np.array([float(r[col["zHEL"]]) for r in lines[1:]], dtype=np.float64)
    pp["IS_CALIBRATOR"] = np.array([int(float(r[col["IS_CALIBRATOR"]])) for r in lines[1:]], dtype=np.int64)
    return pp


# =============================================================================
# Front B probes
# =============================================================================


def probe_desy5(shim: Shim, gate0: Any) -> Dict[str, Any]:
    dl = shim.dl
    dy = desy5_arrays(dl)
    cov_sys, cov_tot, me = dy["cov_sys"], dy["cov_tot"], dy["MUERR_FINAL"]
    ev_sys = np.linalg.eigvalsh(0.5 * (cov_sys + cov_sys.T))
    chol_sys_fails = False
    try:
        np.linalg.cholesky(cov_sys)
    except np.linalg.LinAlgError:
        chol_sys_fails = True
    old = gate0.load_desy5_sn()
    c_dy_audited = old["cov_sys"] + np.diag(old["MUERR_FINAL"] ** 2)  # exactly what front_b line 440 builds
    # marginalised precision the audited object holds vs one rebuilt from the hardened cov_tot
    cinv = np.linalg.inv(cov_tot)
    c1 = cinv @ np.ones(len(me))
    mm = cinv - np.outer(c1, c1) / float(c1.sum())
    data = shim.data
    rel_mm = float(np.max(np.abs(mm - data.desy5_mmarg)) / np.max(np.abs(mm)))
    src = shim.source_lines("front_b_cosmology_mcmc_model_c.py")
    cov_sys_uses = [(i + 1, s.strip()) for i, s in enumerate(src) if "cov_sys" in s]
    dl_lines = [(i + 1, s.strip()) for i, s in enumerate(src) if "dl_dy =" in s or "dl_pp =" in s]
    out = np.where(me > 1.0)[0]
    w_off = c1 / float(c1.sum())  # weights of each SN in the GLS estimate of the magnitude offset
    like = SNLike(dy["zHD"], dy["zHEL"], dy["MU"], cov_tot)
    fit = like.fit(True)
    fit_zhd = like.fit(False)
    keep = me <= 1.0
    like_drop = SNLike(dy["zHD"][keep], dy["zHEL"][keep], dy["MU"][keep], cov_tot[np.ix_(keep, keep)])
    fit_drop = like_drop.fit(True)
    fb_json = shim.audited_json("front_b_results.json")
    ctrl = fb_json["positive_controls"]["desy5_sn_only_lcdm"]
    return {
        "n_sne": int(len(me)),
        "cov_sys_min_eig": r6(float(ev_sys.min())),
        "cov_sys_n_negative_eigs": int((ev_sys < 0).sum()),
        "cov_sys_cholesky_fails": chol_sys_fails,
        "cov_tot_min_eig": r6(float(np.linalg.eigvalsh(cov_tot).min())),
        "gate0_vs_hardened_cov_sys_max_abs_diff": float(np.max(np.abs(old["cov_sys"] - cov_sys))),
        "audited_c_dy_vs_hardened_cov_tot_max_abs_diff": float(np.max(np.abs(c_dy_audited - cov_tot))),
        "audited_marginalised_precision_rel_diff": r6(rel_mm),
        "audited_cov_sys_source_lines": cov_sys_uses,
        "audited_luminosity_distance_lines": dl_lines,
        "beams_outliers_muerr_gt_1": int(len(out)),
        "beams_outliers_muerr_gt_10": int((me > 10.0).sum()),
        "max_muerr_final": r6(float(me.max())),
        "beams_outliers_total_abs_offset_weight": r6(float(np.sum(np.abs(w_off[out])))),
        "zhd_minus_zhel_max_abs": r6(float(np.max(np.abs(dy["zHD"] - dy["zHEL"])))),
        "independent_sn_only_lcdm": {k: r6(v) if isinstance(v, float) else v for k, v in fit.items()},
        "independent_sn_only_lcdm_with_1pzHD_in_dL": {k: r6(v) if isinstance(v, float) else v for k, v in fit_zhd.items()},
        "independent_sn_only_lcdm_outliers_dropped": {k: r6(v) if isinstance(v, float) else v for k, v in fit_drop.items()},
        "audited_control_Om_chi2": [r6(ctrl["Om_best"]), r6(ctrl["chi2_min"])],
        "literature_Om": list(DES_SN5YR_LIT),
        "pull_independent_vs_literature_sigma": r6((fit["Om_best"] - DES_SN5YR_LIT[0]) / DES_SN5YR_LIT[1]),
        "independent_minus_audited_Om": r6(fit["Om_best"] - ctrl["Om_best"]),
    }


def probe_pantheon(shim: Shim, gate0: Any) -> Dict[str, Any]:
    dl = shim.dl
    pp = pantheon_arrays(dl)
    z, cal = pp["zHD"], pp["IS_CALIBRATOR"]
    mask = z > 0.01
    cov = pp["cov"]
    c_hf = cov[np.ix_(mask, mask)]
    cinv = np.linalg.inv(c_hf)
    c1 = cinv @ np.ones(int(mask.sum()))
    mm = cinv - np.outer(c1, c1) / float(c1.sum())
    data = shim.data
    rel_mm = float(np.max(np.abs(mm - data.pp_mmarg)) / np.max(np.abs(mm)))
    old = gate0.load_pantheon_plus_sn()
    like = SNLike(z[mask], pp["zHEL"][mask], pp["m_b_corr"][mask], c_hf)
    fit = like.fit(True)
    fit_zhd = like.fit(False)
    fb_json = shim.audited_json("front_b_results.json")
    ctrl = fb_json["positive_controls"]["pantheon_plus_sn_only_lcdm"]
    src = shim.source_lines("front_b_cosmology_mcmc_model_c.py")
    return {
        "n_total": int(len(z)),
        "n_zhd_gt_0p01": int(mask.sum()),
        "n_calibrators": int(cal.sum()),
        "n_calibrators_retained_by_cut": int((mask & (cal == 1)).sum()),
        "n_noncalibrators_removed_by_cut": int(((~mask) & (cal == 0)).sum()),
        "audited_cut_and_slice_lines": [(i + 1, s.strip()) for i, s in enumerate(src) if "mask_hf" in s],
        "raw_cov_max_asymmetry": r6(float(np.max(np.abs(old["cov"] - old["cov"].T)))),
        "audited_marginalised_precision_rel_diff_vs_hardened": r6(rel_mm),
        "independent_sn_only_lcdm": {k: r6(v) if isinstance(v, float) else v for k, v in fit.items()},
        "independent_sn_only_lcdm_with_1pzHD_in_dL": {k: r6(v) if isinstance(v, float) else v for k, v in fit_zhd.items()},
        "audited_control_Om_chi2": [r6(ctrl["Om_best"]), r6(ctrl["chi2_min"])],
        "literature_Om": list(PANTHEON_LIT),
        "pull_independent_vs_literature_sigma": r6((fit["Om_best"] - PANTHEON_LIT[0]) / PANTHEON_LIT[1]),
        "independent_minus_audited_Om": r6(fit["Om_best"] - ctrl["Om_best"]),
    }


def hs_zstar_plain(ombh2: float, omh2: float) -> float:
    """Hu & Sugiyama (1996) fitting formula, no offset."""
    g1 = 0.0783 * ombh2 ** -0.238 / (1.0 + 39.5 * ombh2 ** 0.763)
    g2 = 0.560 / (1.0 + 21.1 * ombh2 ** 1.81)
    return 1048.0 * (1.0 + 0.00124 * ombh2 ** -0.738) * (1.0 + g1 * omh2 ** g2)


def shift_params_independent(ombh2: float, omch2: float, h0: float, zstar: float, n_eff: float = 3.044,
                             nu_in_matter: bool = True) -> Dict[str, float]:
    """Independent quad-based R, l_A for flat LCDM (radiation from N_eff; 0.06 eV neutrino as matter)."""
    c = 299792.458
    h = h0 / 100.0
    omnu = 0.06 / 93.14
    om_h2 = ombh2 + omch2 + (omnu if nu_in_matter else 0.0)
    or_h2 = omega_r_h2(n_eff)
    om = om_h2 / h ** 2
    orr = or_h2 / h ** 2
    ol = 1.0 - om - orr
    dm = (c / h0) * quad(lambda zz: 1.0 / math.sqrt(om * (1 + zz) ** 3 + orr * (1 + zz) ** 4 + ol), 0.0, zstar,
                         limit=400, epsabs=0.0, epsrel=1e-11)[0]
    rb = 31500.0 * ombh2 * (T_CMB / 2.7) ** -4
    om_cb_h2 = ombh2 + omch2
    rs = (c / 100.0) * quad(
        lambda a: 1.0 / (a * a * math.sqrt(om_cb_h2 / a ** 3 + or_h2 / a ** 4) * math.sqrt(3.0 * (1.0 + rb * a))),
        1e-9, 1.0 / (1.0 + zstar), limit=400, epsabs=0.0, epsrel=1e-11)[0]
    return {"z_star": zstar, "D_M": dm, "r_s": rs, "l_A": math.pi * dm / rs, "R": math.sqrt(om) * h0 * dm / c}


def probe_planck(shim: Shim) -> Dict[str, Any]:
    fb = shim.fb
    ombh2, omch2, h0 = P18_TTTEEE_LOWE_MEAN
    omnu = fb.OMEGA_NU_H2
    h = h0 / 100.0
    om = (ombh2 + omch2 + omnu) / h ** 2
    om_cb = ombh2 + omch2
    rows = {}
    for lab, zs in (("audited_zstar_with_minus_1p93_offset", fb.z_star_calibrated(om_cb, ombh2)),
                    ("plain_hu_sugiyama_zstar", hs_zstar_plain(ombh2, om_cb))):
        rs = fb.rs_sound_horizon_mpc(zs, om_cb, ombh2)
        dm = fb.comoving_distance_zstar(zs, "lcdm", om, h0)
        la = math.pi * dm / rs
        rr = math.sqrt(om) * h0 * dm / fb.C_KM_S
        v = np.array([rr, la, ombh2]) - fb.PLANCK_PR3_MEAN
        ind = shift_params_independent(ombh2, omch2, h0, zs)
        rows[lab] = {
            "z_star": r6(zs), "r_s_Mpc": r6(rs), "l_A": r6(la), "R": r6(rr),
            "dlA_over_sigma": r6((la - 301.471) / 0.090),
            "chi2_compressed": r6(float(v @ fb.PLANCK_PR3_INVCOV @ v)),
            "independent_quad_l_A": r6(ind["l_A"]), "independent_quad_R": r6(ind["R"]),
        }
    zs_a = fb.z_star_calibrated(om_cb, ombh2)
    base = shift_params_independent(ombh2, omch2, h0, zs_a)
    neff3046 = shift_params_independent(ombh2, omch2, h0, zs_a, n_eff=3.046)

    # Does the 'live cross-calibration' alter the prior?  Run it as-is and with a shifted fiducial l_A.
    data = shim.data
    prior_hash_before = sha256_bytes(fb.PLANCK_PR3_INVCOV.tobytes() + fb.PLANCK_PR3_SIG.tobytes())
    cal = data.calibrate_live_planck_pr3()
    saved = fb.PLANCK_PR3_MEAN.copy()
    try:
        fb.PLANCK_PR3_MEAN[1] = 299.0
        cal_shift = data.calibrate_live_planck_pr3()
    finally:
        fb.PLANCK_PR3_MEAN[:] = saved
    prior_hash_after = sha256_bytes(fb.PLANCK_PR3_INVCOV.tobytes() + fb.PLANCK_PR3_SIG.tobytes())
    src = shim.source_lines("front_b_cosmology_mcmc_model_c.py")
    live_sig_refs = [(i + 1, s.strip()) for i, s in enumerate(src) if "sig_lA_live" in s]
    zstar_line = [(i + 1, s.strip()) for i, s in enumerate(src) if "- 1.93" in s]
    return {
        "chw19_reference": CHW19_REF,
        "audited_constants": {
            "mean": [float(v) for v in fb.PLANCK_PR3_MEAN],
            "sigma": [float(v) for v in fb.PLANCK_PR3_SIG],
            "corr": [[float(v) for v in row] for row in fb.PLANCK_PR3_CORR],
            "sigma8_prior": [fb.PLANCK_SIGMA8_FID, fb.PLANCK_SIGMA8_ERR],
            "N_eff": fb.N_EFF, "omega_r_h2": r6(fb.OMEGA_R_H2), "omega_nu_h2": r6(fb.OMEGA_NU_H2),
        },
        "audited_constants_equal_chw19_reference": bool(
            np.allclose(fb.PLANCK_PR3_MEAN, CHW19_REF["mean_R_lA_ombh2"], rtol=0, atol=1e-12)
            and np.allclose(fb.PLANCK_PR3_SIG, CHW19_REF["sigma_R_lA_ombh2"], rtol=0, atol=1e-12)
            and np.allclose(fb.PLANCK_PR3_CORR, CHW19_REF["corr"], rtol=0, atol=1e-12)
        ),
        "planck18_ttteee_lowE_mean_params": {"ombh2": ombh2, "omch2": omch2, "H0": h0, "Om_incl_nu": r6(om)},
        "shift_params_at_planck18_mean": rows,
        "zstar_offset_source_line": zstar_line,
        "sensitivity_l_A": {
            "base_independent_l_A": r6(base["l_A"]),
            "N_eff_3p046_minus_3p044": r6(neff3046["l_A"] - base["l_A"]),
        },
        "live_calibration_as_run": {
            "bestfit_lA": r6(cal["live_ttteee_dilation_bestfit_lA"]),
            "sigma_lA": r6(cal["live_ttteee_dilation_sigma_lA"]),
        },
        "live_calibration_with_fiducial_lA_set_to_299": {
            "bestfit_lA": r6(cal_shift["live_ttteee_dilation_bestfit_lA"]),
            "sigma_lA": r6(cal_shift["live_ttteee_dilation_sigma_lA"]),
        },
        "prior_arrays_unchanged_by_calibration": prior_hash_before == prior_hash_after,
        "sig_lA_live_source_references": live_sig_refs,
    }


def probe_model_c_sympy(shim: Shim) -> Dict[str, Any]:
    import sympy as sp

    N = sp.symbols("N", real=True)
    w0, beta, om0, ode0 = sp.symbols("w0 beta Omega_m0 Omega_DE0", real=True)
    g = 3 * (1 + w0) + beta
    rho_de = ode0 * sp.exp(-g * N)
    cc = -beta * ode0 / (3 * w0 + beta)
    om_t = om0 - cc
    rho_m = om_t * sp.exp(-3 * N) + cc * sp.exp(-g * N)
    # Q = +beta H rho_DE flows DE -> matter; d/dt = H d/dN
    res_de = sp.simplify(sp.diff(rho_de, N) + 3 * (1 + w0) * rho_de + beta * rho_de)
    res_m = sp.simplify(sp.diff(rho_m, N) + 3 * rho_m - beta * rho_de)
    ic_m = sp.simplify(rho_m.subs(N, 0) - om0)
    w_shift = w0 + beta / 3
    ode_t = 3 * w0 * ode0 / (3 * w0 + beta)
    res_total = sp.simplify(rho_m + rho_de - (om_t * sp.exp(-3 * N) + ode_t * sp.exp(-3 * (1 + w_shift) * N)))
    res_omt = sp.simplify(om_t - (om0 + beta * ode0 / (3 * w0 + beta)))
    # Uniqueness: dsolve of the DE equation alone reproduces rho_de
    f = sp.Function("f")
    sol = sp.dsolve(sp.Eq(f(N).diff(N), -(3 * (1 + w0) + beta) * f(N)), f(N), ics={f(0): ode0})
    res_dsolve = sp.simplify(sol.rhs - rho_de)
    # growth-equation elimination check: delta' = -u - gamma delta ; u' = -A u - 1.5 Om delta
    dl_, gm_, A_, Om_ = (sp.Function(n)(N) for n in ("delta", "gamma", "A", "Om"))
    u_expr = -dl_.diff(N) - gm_ * dl_
    lhs = u_expr.diff(N) - (-A_ * u_expr - sp.Rational(3, 2) * Om_ * dl_)
    code_form = -(dl_.diff(N, 2) + (A_ + gm_) * dl_.diff(N) + (gm_.diff(N) + A_ * gm_ - sp.Rational(3, 2) * Om_) * dl_)
    res_growth = sp.simplify(sp.expand(lhs - code_form))
    gamma_expr = beta * rho_de / rho_m
    res_gamma_p = sp.simplify(gamma_expr.diff(N) - gamma_expr * (3 - g - gamma_expr))

    # Numeric cross-check of the audited mapping (sign convention of Q) and E^2
    fb = shim.fb
    pt = {"om0": 0.33, "w0": -0.91, "beta": 0.12, "h0": 67.0}
    or0 = fb.OMEGA_R_H2 / (pt["h0"] / 100.0) ** 2
    mp = fb.model_c_effective_params(pt["om0"], pt["w0"], pt["beta"], or0)
    ode_num = 1.0 - pt["om0"] - or0
    subs = {om0: pt["om0"], w0: pt["w0"], beta: pt["beta"], ode0: ode_num}
    zt = np.array([0.0, 0.5, 1.0, 3.0, 1100.0])
    e2_code = fb.e2_array(zt, "model_c", pt["om0"], pt["h0"], w0=pt["w0"], beta=pt["beta"])
    tot_f = sp.lambdify(N, (rho_m + rho_de).subs(subs), "numpy")
    e2_sym = tot_f(-np.log1p(zt)) + or0 * (1 + zt) ** 4
    # ghost-free scan: w0 in [-1, -0.4], beta in (0, 0.45]
    W, B = np.meshgrid(np.linspace(-1.0, -0.4, 61), np.linspace(1e-4, 0.45, 46))
    min_1pws = float(np.min(1.0 + W + B / 3.0))
    # apparent w(z) of an observer who holds Omega_m0 fixed (Wave 11's fixed-Omega_m view) at (-0.85, 0.15)
    w_app = {}
    p2 = {om0: 0.315, w0: -0.85, beta: sp.Rational(3, 20), ode0: 0.685}
    x = sp.symbols("x", positive=True)  # x = 1+z
    rho_app = (om_t * x ** 3 + ode_t * x ** (3 * (1 + w_shift)) - om0 * x ** 3).subs(p2)
    wfun = -1 + sp.Rational(1, 3) * sp.diff(rho_app, x) * x / rho_app
    for zz in (0.0, 0.5, 1.0, 2.0):
        w_app[f"z={zz}"] = r6(float(wfun.subs(x, 1 + zz)))
    src = shim.source_lines("front_b_cosmology_mcmc_model_c.py")
    return {
        "residual_rho_de_ode": str(res_de),
        "residual_rho_m_ode": str(res_m),
        "residual_rho_m_initial_condition": str(ic_m),
        "residual_total_vs_wcdm_form": str(res_total),
        "residual_Om_tilde_formula": str(res_omt),
        "residual_dsolve_rho_de": str(res_dsolve),
        "residual_growth_equation_elimination": str(res_growth),
        "residual_gamma_prime_formula": str(res_gamma_p),
        "audited_mapping_vs_sympy": {
            "om_tilde_code": r6(mp["om_tilde"]),
            "om_tilde_sympy": r6(float(om_t.subs(subs))),
            "ode_tilde_code": r6(mp["ode_tilde"]),
            "ode_tilde_sympy": r6(float(ode_t.subs(subs))),
            "w_shift_code": r6(mp["w_shift"]),
            "w_shift_sympy": r6(float(w_shift.subs(subs))),
            "e2_max_rel_diff": r6(float(np.max(np.abs(e2_code - e2_sym) / e2_sym))),
        },
        "audited_coupled_matter_line": [(i + 1, s.strip()) for i, s in enumerate(src) if "om_t = om_tilde" in s],
        "ghost_free_grid_min_1_plus_w_shift": r6(min_1pws),
        "apparent_w_fixed_Om0_at_w0m0p85_beta0p15": w_app,
    }


def chi2_cfg(suite: str) -> Dict[str, Any]:
    branch = suite.split("_")[0]
    inc = {"desy5": (True, False, "fs8_only"), "pantheon": (False, True, "fs8_only"), "all5": (True, True, "full_9x9")}[branch]
    cfg = {"include_desy5": inc[0], "include_pantheon": inc[1], "sdss_mode": inc[2],
           "rsd_mode": "f_theta" if "ftheta" in suite else "f_delta",
           "anchor_sigma8_to_planck": "free_sig8" not in suite}
    if "bg_only" in suite:
        cfg["sdss_mode"] = "none"
    return cfg


def probe_reproduction(shim: Shim) -> Dict[str, Any]:
    data = shim.data
    fbj = shim.audited_json("front_b_results.json")
    maps = {}
    for k, s in fbj["mcmc_suites"].items():
        mp = s["map_params"]
        kw = chi2_cfg(k)
        if s["model"] == "w0wa":
            kw.update(w0=mp["w0"], wa=mp["wa"])
        if s["model"] == "model_c":
            kw.update(w0=mp["w0_micro"], beta=mp["beta"])
        c = data.chi2_components(s["model"], mp["Om0"], mp["H0"], mp["omb"], mp["sig8_init"], **kw)
        maps[k] = {"reported": r6(s["chi2_min"]), "recomputed": r6(c["chi2_total"]),
                   "abs_diff": float(abs(c["chi2_total"] - s["chi2_min"]))}
    bench = []
    for branch, key, inc in (("desy5", "benchmark_profiles_desy5", (True, False)),
                             ("pantheon", "benchmark_profiles_pantheon", (False, True))):
        for row in fbj[key]:
            c = data.chi2_components("model_c", row["best_Om0"], row["best_H0"], row["best_omb"], row["best_sig8_init"],
                                     w0=row["w0_micro"], beta=row["beta"], rsd_mode=row["rsd_mode"],
                                     include_desy5=inc[0], include_pantheon=inc[1], sdss_mode="fs8_only",
                                     anchor_sigma8_to_planck=True)
            bench.append({"branch": branch, "label": row["label"], "rsd_mode": row["rsd_mode"],
                          "reported": r6(row["chi2_total"]), "recomputed": r6(c["chi2_total"]),
                          "abs_diff": float(abs(c["chi2_total"] - row["chi2_total"]))})
    return {"mcmc_map_chi2": maps,
            "max_abs_diff_maps": max(v["abs_diff"] for v in maps.values()),
            "benchmark_best_fit_chi2": bench,
            "max_abs_diff_benchmarks": max(b["abs_diff"] for b in bench)}


def independent_bao_cmb_chi2(shim: Shim, om0: float, h0: float, omb: float) -> Dict[str, float]:
    """Independent flat-LCDM DESI DR2 BAO and CHW19 compressed-CMB chi^2 (quad distances; r_d from the same
    Aubourg+15 fit re-typed here; z_* uses the audited calibrated formula so only the numerics are independent)."""
    dl = shim.dl
    d2 = dl.load_desi_dr2_bao()
    c = 299792.458
    h = h0 / 100.0
    orr = omega_r_h2(3.044) / h ** 2
    ol = 1.0 - om0 - orr
    e = lambda zz: math.sqrt(om0 * (1 + zz) ** 3 + orr * (1 + zz) ** 4 + ol)  # noqa: E731
    omnu = 0.06 / 93.14
    om_cb_h2 = om0 * h * h - omnu
    rd = 55.154 * math.exp(-72.3 * (omnu + 0.0006) ** 2) / (om_cb_h2 ** 0.25351 * omb ** 0.12807)
    pred = []
    for zz, q in zip(d2["z"], d2["quantities"]):
        dm = (c / h0) * quad(lambda t: 1.0 / e(t), 0.0, zz, epsabs=0.0, epsrel=1e-12)[0]
        dh = c / (h0 * e(zz))
        pred.append({"DM_over_rs": dm / rd, "DH_over_rs": dh / rd, "DV_over_rs": (zz * dm * dm * dh) ** (1 / 3) / rd}[q])
    res = d2["mean"] - np.array(pred)
    chi2_bao = float(res @ np.linalg.solve(d2["cov"], res))
    zs = shim.fb.z_star_calibrated(om_cb_h2, omb)
    sp_ = shift_params_independent(omb, om_cb_h2 - omb, h0, zs)
    v = np.array([sp_["R"], sp_["l_A"], omb]) - np.array(CHW19_REF["mean_R_lA_ombh2"])
    sig = np.array(CHW19_REF["sigma_R_lA_ombh2"])
    cov = np.outer(sig, sig) * np.array(CHW19_REF["corr"])
    return {"chi2_desi_dr2": chi2_bao, "chi2_planck_pr3": float(v @ np.linalg.solve(cov, v))}


def probe_independent_likelihood(shim: Shim) -> Dict[str, Any]:
    fbj = shim.audited_json("front_b_results.json")
    out = {}
    for suite in ("pantheon_lcdm", "desy5_lcdm", "all5_lcdm"):
        mp = fbj["mcmc_suites"][suite]["map_params"]
        ind = independent_bao_cmb_chi2(shim, mp["Om0"], mp["H0"], mp["omb"])
        c = shim.data.chi2_components("lcdm", mp["Om0"], mp["H0"], mp["omb"], mp["sig8_init"], **chi2_cfg(suite))
        out[suite] = {
            "audited_chi2_desi_dr2": r6(c["chi2_desi_dr2"]), "independent_chi2_desi_dr2": r6(ind["chi2_desi_dr2"]),
            "audited_chi2_planck_pr3": r6(c["chi2_planck_pr3"]), "independent_chi2_planck_pr3": r6(ind["chi2_planck_pr3"]),
        }
    return out


# ---- statistics -------------------------------------------------------------


def probe_sigma_conversions(shim: Shim) -> Dict[str, Any]:
    fbj = shim.audited_json("front_b_results.json")
    suites = fbj["mcmc_suites"]
    rows = []
    for branch, key in (("desy5", "benchmark_profiles_desy5"), ("pantheon", "benchmark_profiles_pantheon")):
        for row in fbj[key]:
            mc_suite = f"{branch}_model_c_ghostfree_{'fdelta' if row['rsd_mode'] == 'f_delta' else 'ftheta'}"
            chi2_mc = suites[mc_suite]["chi2_min"]
            d_l, d_c = row["delta_chi2_vs_LCDM"], row["delta_chi2_vs_w0waCDM"]
            d_mc = row["chi2_total"] - chi2_mc
            rows.append({
                "branch": branch, "label": row["label"], "rsd_mode": row["rsd_mode"],
                "dchi2_vs_LCDM": r6(d_l), "dchi2_vs_w0waCDM": r6(d_c), "dchi2_vs_ModelC_global_min": r6(d_mc),
                "code_sigma_vs_LCDM_sqrt": r6(row["sigma_excl_vs_LCDM"]),
                "code_sigma_vs_w0waCDM_sqrt": r6(row["sigma_excl_vs_w0waCDM"]),
                "sigma_2dof_vs_LCDM": r6(z_from_chi2(d_l, 2)),
                "sigma_2dof_vs_ModelC_global_min": r6(z_from_chi2(d_mc, 2)),
                "sigma_2dof_vs_w0waCDM_wilks_heuristic": r6(z_from_chi2(d_c, 2)),
            })
    targets = [r for r in rows if ("w0m085" in r["label"] or "w0m088" in r["label"])]

    def rng(key: str) -> List[float]:
        vals = [r[key] for r in targets]
        return [min(vals), max(vals)]

    vac = [r for r in rows if r["label"] == "Wave11_beta_0p10_freew0_m100" and r["rsd_mode"] == "f_delta"]
    return {
        "rows": rows,
        "wave11_target_rows_n": len(targets),
        "report_claimed_range": [5.12, 8.57],
        "range_code_sqrt_vs_LCDM": rng("code_sigma_vs_LCDM_sqrt"),
        "range_code_sqrt_vs_w0waCDM": rng("code_sigma_vs_w0waCDM_sqrt"),
        "range_2dof_vs_LCDM": rng("sigma_2dof_vs_LCDM"),
        "range_2dof_vs_ModelC_global_min": rng("sigma_2dof_vs_ModelC_global_min"),
        "range_2dof_vs_w0waCDM_wilks_heuristic": rng("sigma_2dof_vs_w0waCDM_wilks_heuristic"),
        "pure_vacuum_decay_corner_rows": vac,
        "audited_sigma_lines": [(i + 1, s.strip()) for i, s in enumerate(shim.source_lines("front_b_cosmology_mcmc_model_c.py"))
                                if "sigma_excl_vs" in s],
    }


def probe_mcmc_diagnostics(shim: Shim) -> Dict[str, Any]:
    fbj = shim.audited_json("front_b_results.json")
    out = {}
    for k, s in fbj["mcmc_suites"].items():
        tau = s["max_autocorr_time"]
        ess = s["n_walkers"] * s["n_steps"] / tau
        row = {"n_walkers": s["n_walkers"], "n_steps": s["n_steps"], "max_tau": r6(tau),
               "n_steps_over_tau": r6(s["n_steps"] / tau), "ess_min": r6(ess), "max_r_hat": r6(s["max_r_hat"])}
        if "beta" in s["posteriors"]:
            post = s["posteriors"]["beta"]
            smp = np.array(s["plot_samples"]["beta"])
            dq = float(np.quantile(smp, 0.96) - np.quantile(smp, 0.94))
            dens = 0.02 / max(dq, 1e-12)
            se_q95 = math.sqrt(0.05 * 0.95 / ess) / dens
            sig_hn = post["q95"] / 1.959964
            dens_hn = 2.0 * stats.norm.pdf(1.959964) / sig_hn
            row.update({"beta_q95": r6(post["q95"]), "beta_r_hat": r6(post["r_hat"]),
                        "beta_map": r6(s["map_params"]["beta"]),
                        "q95_mc_se_quantile_density": r6(se_q95),
                        "q95_mc_se_halfnormal": r6(math.sqrt(0.05 * 0.95 / ess) / dens_hn)})
        out[k] = row
    src = shim.source_lines("front_b_cosmology_mcmc_model_c.py")
    seeds_global = [(i + 1, s.strip()) for i, s in enumerate(src) if "np.random.seed" in s]
    return {"suites": out,
            "audited_calls_np_random_seed": seeds_global,
            "audited_seed_usage_lines": [(i + 1, s.strip()) for i, s in enumerate(src) if "default_rng(seed)" in s or "EnsembleSampler(" in s],
            "falsified_flag_line": [(i + 1, s.strip()) for i, s in enumerate(src) if "beta_ge_0p10_falsified_at_95CL" in s]}


def emcee_unseeded_demo() -> Dict[str, Any]:
    """Two fresh interpreters building the same emcee sampler from the same initial ball, no global seed."""
    code = ("import numpy as np, emcee\n"
            "s=emcee.EnsembleSampler(6,2,lambda x:-0.5*float(x@x))\n"
            "p=np.random.default_rng(203).normal(size=(6,2))\n"
            "s.run_mcmc(p,40,progress=False)\n"
            "print(repr(float(s.get_chain()[-1].sum())))\n")
    outs = []
    for _ in range(2):
        r = subprocess.run([sys.executable, "-I", "-c", code], capture_output=True, text=True, check=False,
                           env=dict(os.environ), cwd=tempfile.gettempdir())
        lines = [ln for ln in r.stdout.splitlines() if ln.strip()]
        outs.append(lines[-1] if lines else f"no-output-rc{r.returncode}")
    ok = all(not o.startswith("no-output") for o in outs)
    return {"both_children_produced_a_chain": ok,
            "two_fresh_processes_identical_chains": bool(ok and outs[0] == outs[1])}


# ---- profile likelihood in beta ----------------------------------------------

BRANCHES = {
    "pantheon": {"include_desy5": False, "include_pantheon": True, "sdss_mode": "fs8_only"},
    "desy5": {"include_desy5": True, "include_pantheon": False, "sdss_mode": "fs8_only"},
    "all5": {"include_desy5": True, "include_pantheon": True, "sdss_mode": "full_9x9"},
}


def profile_objective(shim: Shim, beta: float, branch: str, anchor: bool, rsd: str = "f_delta") -> Callable[[np.ndarray], float]:
    """chi^2 at fixed beta over x = (Om_tilde, H0, omb, sig8_init, w_shift); w0_micro = w_shift - beta/3 >= -1."""
    fb, data, cfg = shim.fb, shim.data, BRANCHES[branch]

    def obj(x: np.ndarray) -> float:
        omt, h0, omb, s8, ws = (float(v) for v in x)
        w0 = ws - beta / 3.0
        if w0 < -1.0 - 1e-12 or w0 > -0.4:
            return 1e12
        h = h0 / 100.0
        or0 = fb.OMEGA_R_H2 / (h * h)
        den = 3.0 * w0 + beta
        if abs(1.0 - beta / den) < 1e-9:
            return 1e12
        om0 = (omt - beta * (1.0 - or0) / den) / (1.0 - beta / den)
        if not (0.15 <= om0 <= 0.65):
            return 1e12
        with np.errstate(all="ignore"):
            c = data.chi2_components("model_c", om0, h0, omb, s8, w0=w0, beta=beta, rsd_mode=rsd,
                                     anchor_sigma8_to_planck=anchor, **cfg)
        return 1e12 if c is None or not math.isfinite(c["chi2_total"]) else float(c["chi2_total"])

    return obj


def profile_beta(shim: Shim, branch: str, betas: Sequence[float], start: Sequence[float], anchor: bool = True,
                 n_polish: int = 2) -> Dict[str, Any]:
    s8_bounds = (0.65, 0.98) if anchor else (0.50, 1.25)
    x = np.array(start, dtype=np.float64)
    pts = []
    for b in betas:
        obj = profile_objective(shim, b, branch, anchor)
        lo_ws = -1.0 + b / 3.0
        bnds = [(0.20, 0.45), (60.0, 75.0), (0.0205, 0.0245), s8_bounds, (lo_ws, -0.4 + b / 3.0)]
        starts = []
        for ws0 in (max(x[4], lo_ws + 1e-4), lo_ws + 0.002, max(start[4], lo_ws + 0.004)):
            st = x.copy()
            st[4] = min(ws0, -0.41 + b / 3.0)
            st[3] = min(max(st[3], s8_bounds[0] + 1e-3), s8_bounds[1] - 1e-3)
            starts.append(st)
        best = None
        for st in starts:
            r = minimize(obj, st, method="Nelder-Mead", bounds=bnds,
                         options={"maxiter": 3000, "xatol": 1e-6, "fatol": 1e-5, "adaptive": True})
            for _ in range(n_polish - 1):
                r = minimize(obj, r.x, method="Nelder-Mead", bounds=bnds,
                             options={"maxiter": 2000, "xatol": 1e-7, "fatol": 1e-6, "adaptive": True})
            if best is None or r.fun < best.fun:
                best = r
        x = best.x.copy()
        pts.append({"beta": float(b), "chi2": float(best.fun), "x_Omt_H0_omb_s8_wshift": [r6(v) for v in best.x],
                    "w0_micro": r6(float(best.x[4] - b / 3.0)),
                    "w0_at_ghost_free_boundary": bool(best.x[4] - b / 3.0 < -1.0 + 1e-4)})
    cmin = min(p["chi2"] for p in pts)
    for p in pts:
        p["dchi2"] = r6(p["chi2"] - cmin)
        p["chi2"] = r6(p["chi2"])
    bs = [p["beta"] for p in pts]
    ds = [p["dchi2"] for p in pts]
    return {"branch": branch, "sigma8_prior": anchor, "points": pts,
            "beta_95_onesided_dchi2_2p71": first_crossing(bs, ds, 2.705543),
            "beta_95_twosided_dchi2_3p84": first_crossing(bs, ds, 3.841459)}


def map_start(fbj: Dict[str, Any], suite: str, s8_override: Optional[float] = None) -> List[float]:
    mp = fbj["mcmc_suites"][suite]["map_params"]
    s8 = mp["sig8_init"] if s8_override is None else s8_override
    # MAP has beta ~ 0, so Om_tilde ~ Om0 and w_shift ~ w0_micro
    return [mp["Om0"], mp["H0"], mp["omb"], s8, mp["w0_micro"]]


def probe_profiles(shim: Shim, quick: bool) -> Dict[str, Any]:
    fbj = shim.audited_json("front_b_results.json")
    if quick:
        grids = {"pantheon": [0.0, 0.10], "desy5": [0.0, 0.10], "all5": [0.0, 0.10], "pantheon_free": [0.0, 0.10]}
    else:
        grids = {"pantheon": [0.0, 0.025, 0.05, 0.075, 0.10, 0.125, 0.15, 0.20],
                 "desy5": [0.0, 0.05, 0.075, 0.10, 0.125, 0.15, 0.175, 0.20],
                 "all5": [0.0, 0.025, 0.05, 0.075, 0.10, 0.125],
                 "pantheon_free": [0.0, 0.05, 0.10, 0.125, 0.15, 0.20]}
    out = {}
    t = time.perf_counter()
    out["pantheon_fdelta_sigma8_prior"] = profile_beta(shim, "pantheon", grids["pantheon"],
                                                       map_start(fbj, "pantheon_model_c_ghostfree_fdelta"))
    out["desy5_fdelta_sigma8_prior"] = profile_beta(shim, "desy5", grids["desy5"],
                                                    map_start(fbj, "desy5_model_c_ghostfree_fdelta"))
    out["all5_fdelta_sigma8_prior"] = profile_beta(shim, "all5", grids["all5"],
                                                   map_start(fbj, "all5_model_c_ghostfree_fdelta"))
    out["pantheon_fdelta_free_sigma8"] = profile_beta(shim, "pantheon", grids["pantheon_free"],
                                                      map_start(fbj, "pantheon_model_c_ghostfree_fdelta", 0.80),
                                                      anchor=False)
    print(f"  [profiles] done in {time.perf_counter() - t:.1f}s", flush=True)
    sv = fbj["summary_verdict"]
    out["mcmc_q95_for_comparison"] = {
        "pantheon": sv["PantheonPlus_branch"]["beta_95CL_upper_fdelta"],
        "desy5": sv["DESY5_branch"]["beta_95CL_upper_fdelta"],
        "all5": sv["All5_stress_test"]["beta_95CL_upper_fdelta"],
        "desy5_unrestricted_sigma8_prior": sv["DESY5_ModelC_unrestricted_w0_fdelta_beta_95CL"],
        "desy5_unrestricted_free_sigma8": sv["DESY5_ModelC_unrestricted_free_sig8_beta_95CL"],
        "desy5_bg_only": sv["DESY5_ModelC_ghostfree_bg_only_beta_95CL"],
    }
    return out


def run_pantheon_model_c_replicate(shim: Shim, gseed: int, n_steps: int) -> Dict[str, Any]:
    """One replicate of the audited pantheon_model_c_ghostfree_fdelta suite (audited settings) under a seeded global RNG."""
    fb, data = shim.fb, shim.data
    b_mc_gf = [(0.15, 0.65), (55.0, 82.0), (0.0205, 0.0245), (0.65, 0.98), (-1.0, -0.4), (0.0, 0.45)]
    lp = fb.make_log_prob(data, "model_c", b_mc_gf, False, True, "fs8_only", rsd_mode="f_delta")
    p0 = np.array([0.314, 67.7, 0.0224, 0.811, -0.97, 0.015])
    sc = np.array([0.005, 0.3, 0.0001, 0.005, 0.015, 0.008])
    names = ["Om0", "H0", "omb", "sig8_init", "w0_micro", "beta"]
    np.random.seed(gseed)
    t = time.perf_counter()
    with np.errstate(all="ignore"):
        res = fb.run_mcmc_suite(f"replicate_gseed{gseed}", "model_c", names, p0, sc, b_mc_gf, lp,
                                n_walkers=24, n_burn=350, n_steps=n_steps, seed=203)
    print(f"  [mcmc] replicate gseed={gseed} n_steps={n_steps} in {time.perf_counter() - t:.1f}s", flush=True)
    post = res["posteriors"]["beta"]
    return {"global_numpy_seed": gseed, "n_steps": n_steps, "beta_q95": r6(post["q95"]),
            "beta_r_hat": r6(post["r_hat"]), "max_r_hat": r6(res["max_r_hat"]),
            "max_tau": r6(res["max_autocorr_time"]), "chi2_min": r6(res["chi2_min"])}


def probe_mcmc_replicates(shim: Shim, quick: bool) -> Dict[str, Any]:
    """Re-run the audited Pantheon+ Model C f_delta suite with the audited settings under seeded global RNGs."""
    if quick:
        return {"skipped": True}
    reps = [run_pantheon_model_c_replicate(shim, gseed, n_steps)
            for gseed, n_steps in ((1, 950), (2, 950), (3, 950), (4, 2850))]
    q = [r["beta_q95"] for r in reps if r["n_steps"] == 950]
    return {"suite": "pantheon_model_c_ghostfree_fdelta (audited settings: 24 walkers, 350 burn, 950 steps, seed=203)",
            "replicates": reps, "audited_q95": 0.09731146155312856,
            "q95_range_950_step_replicates": [min(q), max(q)],
            "n_950_step_replicates_with_q95_ge_0p10": int(sum(1 for v in q if v >= 0.10))}


# =============================================================================
# Front C probes
# =============================================================================

H0_C = 67.36
OM_C = 0.3153
MPC_M = 3.0856775814913673e22
HBAR_GEV_S = 1.054571817e-34 / 1.602176634e-10
M_PL_GEV = 1.220890e19
ALPHA = 1.0 / 137.035999084


def k_n(z: float, n: int) -> float:
    return quad(lambda t: (1 + t) ** n / math.sqrt(OM_C * (1 + t) ** 3 + 1 - OM_C), 0.0, z, epsabs=0.0, epsrel=1e-12)[0]


def front_c_recompute() -> Dict[str, Any]:
    h0s = H0_C * 1000.0 / MPC_M
    k1b, k2b = k_n(0.151, 1), k_n(0.151, 2)
    e_boat, dt_boat = 12200.0, 20.0
    out: Dict[str, Any] = {"H0_inv_s": r6(h0s), "K1_0p151": r6(k1b), "K2_0p151": r6(k2b)}
    out["jp_check_EQG1_boat"] = r6(e_boat / dt_boat * k1b / h0s)
    out["jp_check_EQG2_boat"] = r6(math.sqrt(1.5 * e_boat ** 2 / dt_boat * k2b / h0s))
    out["ratio_1e20_over_Ms"] = r6(1e20 / 1.869e17)
    out["ratio_1e20_over_Mnew_min"] = r6(1e20 / 7.68e17)
    delays = {}
    for lab, m in (("Ms_1p869e17", 1.869e17), ("Mnew_min_7p68e17", 7.68e17), ("MPl_1p22089e19", M_PL_GEV)):
        delays[lab] = {"dim5_dt_s": r6(e_boat / m * k1b / h0s), "dim6_dt_s": r6(1.5 * (e_boat / m) ** 2 * k2b / h0s)}
    out["predicted_delays_12p2TeV_z0p151"] = delays
    k1z1, k2z1 = k_n(1.0, 1), k_n(1.0, 2)
    out["layer1_z1_EQG1_BGO40MeV_t90_0p576"] = r6(0.04 / 0.576 * k1z1 / h0s)
    out["layer1_z1_EQG2_BGO40MeV_t90_0p576"] = r6(math.sqrt(1.5 * 0.04 ** 2 / 0.576 * k2z1 / h0s))
    de2 = (8.0e-6) ** 2 - (2.0e-6) ** 2
    biref = {}
    for name, z in (("Mrk 501", 0.034), ("Mrk 421", 0.031), ("1ES 1959+650", 0.048), ("BL Lac", 0.069)):
        eqg = de2 / (0.5 * math.pi) * k_n(z, 1) / (HBAR_GEV_S * h0s)
        biref[name] = {
            "E_QG_biref_GeV": r6(eqg),
            "xi_code_convention_MPl_over_2E": r6(M_PL_GEV / (2.0 * eqg)),
            "xi_myers_pospelov_rotation_angle_MPl_over_E": r6(M_PL_GEV / eqg),
            "xi_jacobson_liberati_mattingly_2MPl_over_E": r6(2.0 * M_PL_GEV / eqg),
        }
    out["ixpe_birefringence"] = biref
    # magnetar 4U 0142+61 (B = 1.3e14 G, M = 1.4 Msun, R = 10 km)
    rs_m = 2.0 * 1.4 * 4.925490947641267e-6 * 299792458.0
    weyl = rs_m / (2.0 * (1.0e4) ** 3)
    weyl_gev2 = weyl * (HBAR_GEV_S * 299792458.0) ** 2
    b_rat = 1.3e14 / 4.414e13
    dn_rf2 = 7.9732 * weyl_gev2 / (7.68e17) ** 2
    out["magnetar_4U0142"] = {
        "weyl_m_inv2": r6(weyl),
        "dn_RF2": r6(dn_rf2),
        "ratio_code_alpha_over_45pi": r6(dn_rf2 / (ALPHA / (45.0 * math.pi) * b_rat ** 2)),
        "ratio_adler_dn_alpha_over_30pi": r6(dn_rf2 / (ALPHA / (30.0 * math.pi) * b_rat ** 2)),
        "B_over_B_QED": r6(b_rat),
    }
    return out


def verdict_literal_keys(src_text: str) -> List[Tuple[int, str, Any]]:
    tree = ast.parse(src_text)
    found = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id == "verdict" for t in node.targets):
            if isinstance(node.value, ast.Dict):
                for k, v in zip(node.value.keys, node.value.values):
                    if isinstance(k, ast.Constant) and isinstance(v, ast.Constant) and isinstance(v.value, bool):
                        found.append((v.lineno, str(k.value), v.value))
    return found


def probe_front_c(shim: Shim) -> Dict[str, Any]:
    fc = shim.fc
    fcj = shim.audited_json("front_c_results.json")
    ind = front_c_recompute()
    g = fcj["fermi_gbm"]
    boat = [r for r in g["layer2_crossmatched_photon_tagged_anchors"] if r["gbm_name"] == "GRB221009553"][0]
    z1 = [r for r in g["layer1_pure_catalog_liv_bounds"] if abs(r["z_fiducial"] - 1.0) < 1e-9][0]
    blaz = {r["target"]: r for r in fcj["ixpe_and_nicer"]["ixpe_blazar_liv_birefringence_bounds"]}
    mag = fcj["ixpe_and_nicer"]["magnetar_vacuum_birefringence_audit"][0]
    compare = {
        "jp_check_EQG1_boat": [r6(boat["jacob_piran_check_E_QG1_GeV"]), ind["jp_check_EQG1_boat"]],
        "jp_check_EQG2_boat": [r6(boat["jacob_piran_check_E_QG2_GeV"]), ind["jp_check_EQG2_boat"]],
        "layer1_EQG1_z1": [r6(z1["E_QG1_GeV_BGO_40MeV_t90_shortest"]), ind["layer1_z1_EQG1_BGO40MeV_t90_0p576"]],
        "layer1_EQG2_z1": [r6(z1["E_QG2_GeV_BGO_40MeV_t90_shortest"]), ind["layer1_z1_EQG2_BGO40MeV_t90_0p576"]],
        "BL_Lac_EQG_biref": [r6(blaz["BL Lac"]["ixpe_2_8keV_E_QG_biref_GeV"]), ind["ixpe_birefringence"]["BL Lac"]["E_QG_biref_GeV"]],
        "BL_Lac_xi": [r6(blaz["BL Lac"]["xi_biref_upper_bound"]), ind["ixpe_birefringence"]["BL Lac"]["xi_code_convention_MPl_over_2E"]],
        "Mrk501_EQG_biref": [r6(blaz["Mrk 501"]["ixpe_2_8keV_E_QG_biref_GeV"]), ind["ixpe_birefringence"]["Mrk 501"]["E_QG_biref_GeV"]],
        "magnetar_ratio": [r6(mag["ratio_RF2_over_QED_BridgeB"]), ind["magnetar_4U0142"]["ratio_code_alpha_over_45pi"]],
    }
    detected_used = {t: (r["ixpe_2_8keV_E_QG_biref_GeV"] is not None) for t, r in blaz.items()}
    detected_flag = {t: r["detected_pd"] for t, r in blaz.items()}

    # Cross-match invariance: perturb every catalog column the code reads; Layer-2 numbers must not move.
    orig = shim.dl.load_heasarc_table

    def perturbed(key: str):
        tbl = orig(key).copy()
        for col, fac in (("t90", 7.3), ("fluence", 0.11), ("flux_1024", 3.7), ("exposure_1", 3.1), ("exposure", 0.37)):
            if col in tbl.colnames:
                tbl[col] = np.asarray(tbl[col], dtype=np.float64) * fac
        return tbl

    base_g = fc.analyze_fermi_gbm_catalog()
    base_x = fc.analyze_ixpe_and_nicer_catalogs()
    try:
        fc.dl.load_heasarc_table = perturbed
        pert_g = fc.analyze_fermi_gbm_catalog()
        pert_x = fc.analyze_ixpe_and_nicer_catalogs()
    finally:
        fc.dl.load_heasarc_table = orig

    def l2(gg):
        return {r["gbm_name"]: (r["published_E_QG1_95CL_GeV"], r["published_E_QG2_95CL_GeV"],
                                r["jacob_piran_check_E_QG1_GeV"], r["jacob_piran_check_E_QG2_GeV"])
                for r in gg["layer2_crossmatched_photon_tagged_anchors"]}

    def bz(xx):
        return {r["target"]: (r["ixpe_2_8keV_E_QG_biref_GeV"], r["xi_biref_upper_bound"])
                for r in xx["ixpe_blazar_liv_birefringence_bounds"]}

    def mg(xx):
        return {r["target"]: r["ratio_RF2_over_QED_BridgeB"] for r in xx["magnetar_vacuum_birefringence_audit"]}

    l1_base = [r["E_QG1_GeV_BGO_40MeV_t90_shortest"] for r in base_g["layer1_pure_catalog_liv_bounds"]]
    l1_pert = [r["E_QG1_GeV_BGO_40MeV_t90_shortest"] for r in pert_g["layer1_pure_catalog_liv_bounds"]]
    src = (shim.dir / "front_c_heasarc_multimessenger_bounds.py").read_text(encoding="utf-8")
    lits = verdict_literal_keys(src)
    lines = src.splitlines()
    return {
        "audited_vs_independent": compare,
        "independent": ind,
        "detected_pd_flags": detected_flag,
        "biref_bound_computed_only_for_detected": detected_used,
        "crossmatch_perturbation": {
            "layer2_gbm_numbers_unchanged": l2(base_g) == l2(pert_g),
            "ixpe_blazar_bounds_unchanged": bz(base_x) == bz(pert_x),
            "magnetar_ratios_unchanged": mg(base_x) == mg(pert_x),
            "layer1_EQG1_ratio_perturbed_over_base": r6(l1_pert[0] / l1_base[0]),
            "n_layer2_anchors_crossmatched": len(base_g["layer2_crossmatched_photon_tagged_anchors"]),
        },
        "verdict_literal_booleans": [{"line": ln, "key": k, "value": v} for ln, k, v in lits],
        "boat_delta_t_hardcoded_lines": [(i + 1, s.strip()) for i, s in enumerate(lines)
                                         if "delta_t_eff_s" in s and ":" in s and "sp[" not in s][:4]
                                        + [(i + 1, s.strip()) for i, s in enumerate(lines) if "dt_lin > 20.0" in s],
        "xi_conversion_line": [(i + 1, s.strip()) for i, s in enumerate(lines) if "xi_bound: Optional" in s],
        "qed_coefficient_lines": [(i + 1, s.strip()) for i, s in enumerate(lines) if s.strip().startswith("dn_qed")],
        "literature_anchor_constants": [
            {"gbm_name": r["gbm_name"], "published_E_QG1": r["published_E_QG1_95CL_GeV"],
             "published_E_QG2": r["published_E_QG2_95CL_GeV"], "jp_check_E_QG1": r6(r["jacob_piran_check_E_QG1_GeV"]),
             "reference": r["reference"]} for r in g["layer2_crossmatched_photon_tagged_anchors"]],
    }


def probe_a3_collision() -> Dict[str, Any]:
    hits = []
    pats = [re.compile(r"a_3\s*=\s*0"), re.compile(r"\ba3\b")]
    files = [
        REPO / "exploratory/wave14_gate0_hardening_and_dispatch/toe_master_roadmap.md",
        REPO / "exploratory/wave14_gate0_hardening_and_dispatch/parallel_chat_briefs/brief2_phase2a_1loop_4d_graviton_dispersion_resolution.md",
        REPO / "exploratory/toe_bridges/bridgeC_last_nonstring_verdict/prong2a_cemz_shockwave.py",
    ]
    for f in files:
        if not f.exists():
            continue
        for i, ln in enumerate(f.read_text(encoding="utf-8").splitlines()):
            if any(p.search(ln) for p in pats) and sum(1 for h in hits if h["file"] == str(f.relative_to(REPO))) < 6:
                hits.append({"file": str(f.relative_to(REPO)), "line": i + 1, "text": ln.strip()[:220]})
    rep = (ARCHIVE / "report.md").read_text(encoding="utf-8").splitlines()
    rep_hits = [{"line": i + 1, "text": ln.strip()[:220]} for i, ln in enumerate(rep) if "a_3" in ln]
    # Is the a3 symbol in the program's local graviton EFT sector?  (Track 1 report at commit 4cea7e9)
    try:
        t1 = git_show("4cea7e9", "exploratory/nonstring_4d_graviton/attack1_extremal_spectrum/report.md").decode("utf-8")
        t1_hits = [{"commit": "4cea7e9", "file": "exploratory/nonstring_4d_graviton/attack1_extremal_spectrum/report.md",
                    "line": i + 1, "text": ln.strip()[:220]}
                   for i, ln in enumerate(t1.splitlines()) if re.search(r"a_3\^2, g_0|a3 = 0, g0", ln)][:3]
    except subprocess.CalledProcessError:
        t1_hits = []
    return {"downstream_hits": hits, "report_hits": rep_hits, "eft_sector_hits": t1_hits}


# =============================================================================
# Lean probes
# =============================================================================

LEAN_MUTATIONS = {
    "M1_ceiling_strict": ("    beta ≤ 3 * (S + w_shift) := by", "    beta < 3 * (S + w_shift) := by"),
    "M2_background_sign_flip": ("    (D * om0 + beta * ode0) * A3 + (3 * w0 * ode0) * Ag := by",
                                "    (D * om0 - beta * ode0) * A3 + (3 * w0 * ode0) * Ag := by"),
    "M3_growth_gap_beta_nonneg": ("    (hb : 0 < beta) (hde : 0 < rho_de) :", "    (hb : 0 ≤ beta) (hde : 0 < rho_de) :"),
    "M4_cauchy_schwarz_reversed": ("      (dotXY ts) * (dotXY ts) ≤ (dotXX ts) * (dotYY ts)",
                                   "      (dotXX ts) * (dotYY ts) ≤ (dotXY ts) * (dotXY ts)"),
    "M5_liv_hierarchy_Eg_nonneg": ("    (hE : 0 < E_g) (hEM : E_g < M_s) (hMQ : M_s < E_QG1) :",
                                   "    (hE : 0 ≤ E_g) (hEM : E_g < M_s) (hMQ : M_s < E_QG1) :"),
}

LEAN_VACUITY = """
-- audit positive controls: the theorems hold for non-physical inputs, so they carry no physics content
-- (negative matter density rho_m = -5; 'scale-factor powers' A3 = -11, Ag = 0)
example (fric f : Int) := Wave13Track4.model_c_growth_friction_and_velocity_gap 1 1 (-5) fric f (by decide) (by decide)
example := Wave13Track4.model_c_exact_wcdm_background_identity 7 5 (-1) 2 (-11) 0
-- theorem 8 holds with E_QG1 one unit above M_s: no delay formula or data enters
example := Wave13Track4.liv_dim5_vs_dim6_scale_hierarchy 1 2 3 (by decide) (by decide) (by decide)
"""


def lean_source(shim: Optional[Shim] = None) -> str:
    if shim is not None:
        return (shim.dir / "wave13_track4_observational_theorems.lean").read_text(encoding="utf-8")
    return git_show(AUDIT_COMMIT, f"{AUDIT_DIR}/wave13_track4_observational_theorems.lean").decode("utf-8")


def compile_lean(text: str) -> Dict[str, Any]:
    tmp = Path(tempfile.mkdtemp(prefix="t4bc_lean_"))
    try:
        f = tmp / "Probe.lean"
        f.write_text(text, encoding="utf-8")
        env = dict(os.environ)
        env["ELAN_OFFLINE"] = "1"
        r = subprocess.run([str(LEAN_BIN), str(f)], cwd=str(tmp), capture_output=True, text=True, env=env, timeout=300)
        out = (r.stdout or "") + (r.stderr or "")
        return {"returncode": r.returncode, "output": out,
                "n_errors": len(re.findall(r":\d+:\d+: error", out)),
                "n_warnings": len(re.findall(r":\d+:\d+: warning", out))}
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def mutate(text: str, old: str, new: str) -> str:
    assert text.count(old) == 1, f"mutation anchor not unique: {old!r}"
    return text.replace(old, new)


def probe_lean(shim: Optional[Shim] = None) -> Dict[str, Any]:
    src = lean_source(shim)
    base = compile_lean(src)
    axioms = {}
    for m in re.finditer(r"'Wave13Track4\.(\w+)' depends on axioms: \[([^\]]*)\]", base["output"]):
        axioms[m.group(1)] = [a.strip() for a in m.group(2).split(",") if a.strip()]
    code_only = "\n".join(ln.split("--")[0] for ln in src.splitlines())
    code_only = re.sub(r"/-.*?-/", "", code_only, flags=re.S)
    forbidden = {k: len(re.findall(pat, code_only)) for k, pat in
                 (("sorry", r"\bsorry\b"), ("native_decide", r"\bnative_decide\b"), ("axiom_decl", r"^\s*axiom\b"),
                  ("admit", r"\badmit\b"), ("implemented_by", r"implemented_by"))}
    muts = {}
    for name, (old, new) in LEAN_MUTATIONS.items():
        r = compile_lean(mutate(src, old, new))
        muts[name] = {"rejected": r["returncode"] != 0 and r["n_errors"] > 0, "n_errors": r["n_errors"]}
    vac = compile_lean(src + LEAN_VACUITY)
    return {
        "returncode": base["returncode"], "n_errors": base["n_errors"], "n_warnings": base["n_warnings"],
        "axioms": axioms, "n_theorems_with_axiom_report": len(axioms),
        "axioms_subset_of_core": all(set(v) <= {"propext", "Classical.choice", "Quot.sound"} for v in axioms.values()),
        "forbidden_token_counts_in_code": forbidden,
        "mutations": muts,
        "all_mutations_rejected": all(v["rejected"] for v in muts.values()),
        "vacuity_examples_accepted": vac["returncode"] == 0 and vac["n_errors"] == 0,
    }


# =============================================================================
# Main
# =============================================================================


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    t0 = time.perf_counter()
    shim = Shim()
    gate0, gate0_tmp = load_gate0_loader()
    try:
        res: Dict[str, Any] = {
            "module": "probes_front_bc",
            "audited_commit": AUDIT_COMMIT,
            "audited_dir": AUDIT_DIR,
            "mode": "quick" if args.quick else "full",
            "provenance": {"git_sha256": shim.git_sha, "archive_sha256": shim.archive_sha,
                           "git_equals_archive": all(shim.git_sha[f] == shim.archive_sha[f] for f in AUDITED_FILES)},
        }
        steps: List[Tuple[str, Callable[[], Any]]] = [
            ("front_b_desy5", lambda: probe_desy5(shim, gate0)),
            ("front_b_pantheon", lambda: probe_pantheon(shim, gate0)),
            ("front_b_planck", lambda: probe_planck(shim)),
            ("front_b_model_c_identity", lambda: probe_model_c_sympy(shim)),
            ("front_b_reproduction", lambda: probe_reproduction(shim)),
            ("front_b_independent_likelihood", lambda: probe_independent_likelihood(shim)),
            ("front_b_sigma_conversions", lambda: probe_sigma_conversions(shim)),
            ("front_b_mcmc_diagnostics", lambda: probe_mcmc_diagnostics(shim)),
            ("front_b_emcee_seeding", emcee_unseeded_demo),
            ("front_b_profiles", lambda: probe_profiles(shim, args.quick)),
            ("front_b_mcmc_replicates", lambda: probe_mcmc_replicates(shim, args.quick)),
            ("front_c", lambda: probe_front_c(shim)),
            ("front_c_a3_collision", probe_a3_collision),
            ("lean", lambda: probe_lean(shim)),
        ]
        for name, fn in steps:
            t = time.perf_counter()
            res[name] = fn()
            print(f"[probe] {name} done in {time.perf_counter() - t:.1f}s", flush=True)
        text = json.dumps(to_jsonable(res), indent=1, allow_nan=False, sort_keys=False) + "\n"
        if BANNED in text.lower():
            raise ValueError("banned token in results payload")
        RESULTS_PATH.write_text(text, encoding="utf-8")
        print(f"[probe] wrote {RESULTS_PATH.name} in {time.perf_counter() - t0:.1f}s")
    finally:
        shim.cleanup()
        del gate0_tmp  # left in its mkdtemp location (see Shim.cleanup)


if __name__ == "__main__":
    main()
