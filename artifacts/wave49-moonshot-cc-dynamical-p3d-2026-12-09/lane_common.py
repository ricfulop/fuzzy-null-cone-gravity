"""Shared helpers for the W49 lane: frozen gate, pinned inputs, strict JSON and the DESI DR2 + Planck likelihood.

Runs with numpy >= 1.26 and scipy >= 1.11 (the Spark stack); nothing here chooses a threshold.
"""
from __future__ import annotations

import functools
import hashlib
import json
import math
import sys
from pathlib import Path

sys.dont_write_bytecode = True

import numpy as np
from scipy import optimize

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
GATE = json.loads((HERE / "design_gate.json").read_text(encoding="utf-8"))
C = GATE["constants"]
MP = C["M_P_GeV"]
RHO_L = C["rho_Lambda_obs_GeV4"]
H0_PLANCK = C["H0_km_s_Mpc"] * C["GeV_per_km_s_Mpc"]
ALPHA = 1.0 / C["alpha_em_inverse"]
ME = C["m_e_GeV"]


def omega_r(h: float) -> float:
    return C["omega_gamma_h2"] * (1.0 + C["neutrino_energy_factor"] * C["N_eff"]) / (h * h)


def sha256_file(path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def pinned_path(key: str) -> Path:
    spec = GATE["pinned_inputs"][key]
    path = HERE / spec["lane_copy"] if "lane_copy" in spec else REPO / spec["path"]
    if sha256_file(path) != spec["sha256"]:
        raise RuntimeError(f"pinned input {key} sha256 mismatch")
    return path


def load_pinned_json(key: str):
    return json.loads(pinned_path(key).read_text(encoding="utf-8"))


def _finite(obj):
    if isinstance(obj, float) and not math.isfinite(obj):
        raise ValueError("non-finite float in results")
    if isinstance(obj, dict):
        return {str(k): _finite(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_finite(v) for v in obj]
    if isinstance(obj, (np.floating,)):
        return _finite(float(obj))
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, np.bool_):
        return bool(obj)
    return obj


def dumps_strict(obj) -> str:
    return json.dumps(_finite(obj), indent=1, sort_keys=True, allow_nan=False) + "\n"


def write_json(path, obj) -> str:
    text = dumps_strict(obj)
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(text, encoding="utf-8")
    return text


# ---------------------------------------------------------------------------------------------------------
# DESI DR2 BAO + Planck 2018 priors (r_d, Omega_m h^2); flat FLRW, E(z) supplied by the caller
# ---------------------------------------------------------------------------------------------------------
@functools.lru_cache(maxsize=None)
def _gl(order: int = 48):
    return np.polynomial.legendre.leggauss(order)


class DesiPlanck:
    """chi2 = BAO (13 DR2 points, full covariance) + ((r_d - 147.09)/0.26)^2 + ((Om h^2 - 0.143)/0.0011)^2.

    e_func(z_array, Om, h, theta) must return E(z) = H(z)/H0 (E(0) = 1) as an array, or None when the
    model has no solution at that parameter point (the point is then excluded).
    """

    def __init__(self):
        rows = []
        for line in pinned_path("desi_dr2_mean").read_text(encoding="utf-8").splitlines():
            if line.strip() and not line.lstrip().startswith("#"):
                z, val, lab = line.split()
                rows.append((float(z), float(val), lab))
        self.rows = rows
        self.z = np.array([r[0] for r in rows])
        self.data = np.array([r[1] for r in rows])
        self.labels = [r[2] for r in rows]
        cov = np.loadtxt(pinned_path("desi_dr2_cov"))
        inv = np.linalg.inv(cov)
        self.icov = 0.5 * (inv + inv.T)
        nodes, weights = _gl(48)
        self.nodes = 0.5 * (nodes[None, :] + 1.0) * self.z[:, None]
        self.weights = 0.5 * weights[None, :] * self.z[:, None]
        self.zall = np.concatenate([self.z, self.nodes.ravel()])

    def bao_chi2(self, ez_all, h: float, rd: float) -> float:
        n = len(self.z)
        ez = ez_all[:n]
        ic = np.sum(self.weights / ez_all[n:].reshape(self.nodes.shape), axis=1)
        pref = C["c_over_100_Mpc"] / (h * rd)
        model = np.empty(n)
        for k, lab in enumerate(self.labels):
            if lab == "DM_over_rs":
                model[k] = pref * ic[k]
            elif lab == "DH_over_rs":
                model[k] = pref / ez[k]
            elif lab == "DV_over_rs":
                model[k] = pref * (self.z[k] * ic[k] ** 2 / ez[k]) ** (1.0 / 3.0)
            else:
                raise ValueError(lab)
        r = model - self.data
        return float(r @ self.icov @ r)

    def chi2(self, e_func, om: float, h: float, theta) -> float:
        if not (0.05 < om < 0.7 and 0.4 < h < 1.0):
            return math.inf
        ez = e_func(self.zall, om, h, theta)
        if ez is None or not np.all(np.isfinite(ez)) or np.any(ez <= 0):
            return math.inf
        prior_om = ((om * h * h - C["planck2018_omega_m_h2"]) / C["planck2018_omega_m_h2_sigma"]) ** 2

        def f(rd):
            return self.bao_chi2(ez, h, rd) + ((rd - C["planck2018_r_d_Mpc"]) / C["planck2018_r_d_sigma_Mpc"]) ** 2

        best = optimize.minimize_scalar(f, bounds=(140.0, 155.0), method="bounded", options={"xatol": 1e-7})
        return float(best.fun) + prior_om

    def fit(self, e_func, theta0=(), extra_bounds=(), starts=None) -> dict:
        """Minimise chi2 over (Om, h, theta) with Nelder-Mead from several starts; returns the best point."""
        theta0 = list(theta0)
        starts = starts or [[C["planck2018_omega_m"], C["planck2018_h"]] + theta0,
                            [0.30, 0.68] + theta0, [0.33, 0.66] + theta0]
        bounds = [(0.05, 0.7), (0.4, 1.0)] + list(extra_bounds)

        def obj(x):
            if any(not (lo <= v <= hi) for v, (lo, hi) in zip(x, bounds)):
                return 1e12
            val = self.chi2(e_func, x[0], x[1], tuple(x[2:]))
            return val if math.isfinite(val) else 1e12

        best = None
        for s in starts:
            r = optimize.minimize(obj, np.array(s, dtype=float), method="Nelder-Mead",
                                  options={"xatol": 1e-7, "fatol": 1e-9, "maxiter": 6000, "maxfev": 12000})
            if best is None or r.fun < best.fun:
                best = r
        x = [float(v) for v in best.x]
        return {"chi2": float(best.fun), "Om": x[0], "h": x[1], "theta": x[2:], "feasible": best.fun < 1e11}


def e_cpl(z, om, h, theta):
    w0, wa = theta
    orr = omega_r(h)
    opz = 1.0 + np.asarray(z, dtype=float)
    ode = 1.0 - om - orr
    e2 = om * opz ** 3 + orr * opz ** 4 + ode * opz ** (3.0 * (1.0 + w0 + wa)) * np.exp(-3.0 * wa * (opz - 1.0) / opz)
    return np.sqrt(e2) if np.all(e2 > 0) else None


def e_lcdm(z, om, h, theta=()):
    return e_cpl(z, om, h, (-1.0, 0.0))


@functools.lru_cache(maxsize=1)
def reference_fits() -> dict:
    lik = DesiPlanck()
    cpl = lik.fit(e_cpl, theta0=(-0.75, -0.8), extra_bounds=[(-3.0, 1.0), (-5.0, 3.0)],
                  starts=[[0.31, 0.68, -0.75, -0.8], [0.32, 0.67, -0.9, -0.3], [0.30, 0.69, -0.6, -1.3]])
    lcdm = lik.fit(e_lcdm)
    return {"cpl": cpl, "lcdm": lcdm}


def q0_from_e(e_func, om: float, h: float, theta, dz: float = 1e-4) -> float:
    z = np.array([0.0, dz, 2.0 * dz])
    e = e_func(z, om, h, theta)
    if e is None:
        return math.nan
    de = (-3.0 * e[0] + 4.0 * e[1] - e[2]) / (2.0 * dz)
    return float(-1.0 + de / e[0])
