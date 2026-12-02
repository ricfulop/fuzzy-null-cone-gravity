#!/usr/bin/env python3
"""Wave 13 cross-family adversarial audit of Wave 12 Pillar 1 (BH interior bounce, echoes, Page remnant).

Standalone probe suite.  Usage:

    python3 probes_pillar1.py [--quick] [--only name1,name2] [--out PATH]

Each probe is a function probe_<name>(quick) -> dict.  Results are written (strict JSON,
allow_nan=False) to probe_results_pillar1.json next to this file unless --out is given.

Safety: the original Wave 12 modules are imported read-only (sys.dont_write_bytecode),
none of their output-writing functions (save_json_strict, append_decision, run_module*,
save_figure_triplet) is ever called, and any source-patched variant is compiled in memory.
"""

from __future__ import annotations

import argparse
import datetime as _dt
import inspect
import json
import math
import os
import re
import subprocess
import sys
import time
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
W12 = REPO / "exploratory" / "wave12_pillar1_bh_interior_and_echoes"
if str(W12) not in sys.path:
    sys.path.insert(0, str(W12))

import numpy as np  # noqa: E402
from scipy.optimize import brentq, minimize_scalar, root  # noqa: E402

import common_pillar1 as cp  # noqa: E402
import module1a_interior_bounce_wdw as m1a  # noqa: E402
import module1b_rw_zerilli_echo_microphysics as m1b  # noqa: E402
import module1c_bounce_page_remnant_audit as m1c  # noqa: E402
import module1d_kerr_superradiant_echo_phase as m1d  # noqa: E402

LEAN_BIN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
W_COARSE = np.linspace(0.04, 1.35, 240)  # Wave 12 module1d coarse SN grid
W_FINE_4500 = np.linspace(0.04, 1.35, 4500)  # Wave 12 module1d fine grid


# =============================================================================
# Generic helpers
# =============================================================================


NON_FINITE_PATHS: List[str] = []


def _to_jsonable(obj: Any, path: str = "") -> Any:
    """Convert to strict JSON. Non-finite floats become null and their paths are recorded in
    NON_FINITE_PATHS (reported in meta) so that json.dumps(..., allow_nan=False) never fails silently."""
    if isinstance(obj, dict):
        return {str(k): _to_jsonable(v, f"{path}/{k}") for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_to_jsonable(v, f"{path}[{i}]") for i, v in enumerate(obj)]
    if isinstance(obj, np.ndarray):
        return [_to_jsonable(v, f"{path}[{i}]") for i, v in enumerate(obj.tolist())]
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        if not math.isfinite(v):
            if path not in NON_FINITE_PATHS:
                NON_FINITE_PATHS.append(path)
            return None
        return v
    if isinstance(obj, complex):
        return {"re": _to_jsonable(obj.real, path + ".re"), "im": _to_jsonable(obj.imag, path + ".im")}
    return obj


def _crossing(xs: Sequence[float], ys: Sequence[float], thr: float) -> Optional[float]:
    """First upward crossing of ys through thr with linear interpolation (Wave 12 find_chi_c logic)."""
    if ys[0] >= thr:
        return 0.0 if xs[0] == 0.0 else float(xs[0])
    for i in range(len(ys) - 1):
        if ys[i] < thr <= ys[i + 1]:
            frac = (thr - ys[i]) / (ys[i + 1] - ys[i])
            return float(xs[i] + frac * (xs[i + 1] - xs[i]))
    return None


def _downward_crossing(xs: Sequence[float], ys: Sequence[float], thr: float) -> Optional[float]:
    if ys[0] < thr:
        return None
    for i in range(len(ys) - 1):
        if ys[i] >= thr >= ys[i + 1]:
            frac = (thr - ys[i]) / (ys[i + 1] - ys[i])
            return float(xs[i] + frac * (xs[i + 1] - xs[i]))
    return float(xs[-1])


def _git_status() -> List[str]:
    out = subprocess.run(["git", "-C", str(REPO), "status", "--porcelain"], capture_output=True, text=True, check=False)
    return [ln for ln in out.stdout.splitlines() if ln.strip()]


def _outside_audit_dir(lines: List[str]) -> List[str]:
    keep = []
    for ln in lines:
        path = ln[3:].strip()
        if not path.startswith("exploratory/wave13_cross_family_audit/"):
            keep.append(ln)
    return keep


# =============================================================================
# Source-patched Sasaki-Nakamura solver (in-memory only) with extra knobs + up-mode
# =============================================================================

_PATCHED_SN: Optional[Callable[..., Dict[str, Any]]] = None


def patched_sn() -> Callable[..., Dict[str, Any]]:
    """Return an in-memory variant of module1d.compute_kerr_sn_scattering.

    Extra keyword knobs: rs_max_override, rs_min_scale, h1 (outer-left step), h3 (far step),
    and return_upmode (also integrate the up-mode inward from rs_max to obtain the
    actual horizon-side reflection ratio B_minus/B_plus of the SN field).
    """
    global _PATCHED_SN
    if _PATCHED_SN is not None:
        return _PATCHED_SN
    src = inspect.getsource(m1d.compute_kerr_sn_scattering)
    reps = [
        (
            "def compute_kerr_sn_scattering(chi: float, m_omegas: np.ndarray, h_target: float = 0.004) -> Dict[str, Any]:",
            "def compute_kerr_sn_scattering_patched(chi, m_omegas, h_target=0.004, rs_max_override=1500.0, "
            "rs_min_scale=1.0, h1=0.04, h3=0.12, return_upmode=False):",
        ),
        ("rs_min = -min(380.0, max(50.0, 14.0 / kappa_h))", "rs_min = -rs_min_scale * min(380.0, max(50.0, 14.0 / kappa_h))"),
        ("rs_max = 1500.0", "rs_max = float(rs_max_override)"),
        ("/ 0.04)) + 1)", "/ h1)) + 1)"),
        ("/ 0.12)) + 1)", "/ h3)) + 1)"),
        (
            "    term1 = ((lam + 2.0) ** 2",
            "    up_ratio = None\n"
            "    if return_upmode:\n"
            "        xu = u_p.copy()\n"
            "        dxu = du_p.copy()\n"
            "        for i in range(len(hs) - 1, -1, -1):\n"
            "            h = -float(hs[i])\n"
            "            f0, u0 = fg[i + 1], ug[i + 1]\n"
            "            fm_i, um_i = fm[i], um[i]\n"
            "            f2, u2 = fg[i], ug[i]\n"
            "            k1x, k1d = dxu, f0 * dxu + u0 * xu\n"
            "            x1, dx1 = xu + 0.5 * h * k1x, dxu + 0.5 * h * k1d\n"
            "            k2x, k2d = dx1, fm_i * dx1 + um_i * x1\n"
            "            x2, dx2 = xu + 0.5 * h * k2x, dxu + 0.5 * h * k2d\n"
            "            k3x, k3d = dx2, fm_i * dx2 + um_i * x2\n"
            "            x3, dx3 = xu + h * k3x, dxu + h * k3d\n"
            "            k4x, k4d = dx3, f2 * dx3 + u2 * x3\n"
            "            xu = xu + (h / 6.0) * (k1x + 2.0 * k2x + 2.0 * k3x + k4x)\n"
            "            dxu = dxu + (h / 6.0) * (k1d + 2.0 * k2d + 2.0 * k3d + k4d)\n"
            "        e_p = np.exp(1j * k_h * rs_min)\n"
            "        b_plus = (1j * k_h * xu + dxu) / (2j * k_h * e_p)\n"
            "        b_minus = (1j * k_h * xu - dxu) * e_p / (2j * k_h)\n"
            "        up_ratio = b_minus / b_plus\n"
            "    term1 = ((lam + 2.0) ** 2",
        ),
        ('        "rs_max": float(rs_max),\n    }', '        "rs_max": float(rs_max),\n        "up_ratio_raw": up_ratio,\n        "a_in": a_in,\n        "a_out": a_out,\n    }'),
    ]
    for old, new in reps:
        if src.count(old) != 1:
            raise RuntimeError(f"source patch anchor not unique/absent: {old[:60]!r} (count={src.count(old)})")
        src = src.replace(old, new)
    ns: Dict[str, Any] = dict(m1d.__dict__)
    exec(compile(src, "<patched_sasaki_nakamura>", "exec"), ns)  # noqa: S102 - audited in-memory patch
    _PATCHED_SN = ns["compute_kerr_sn_scattering_patched"]
    return _PATCHED_SN


def sn_chunked(chi: float, w: np.ndarray, chunk: int = 300, **kw: Any) -> Dict[str, np.ndarray]:
    """Run (patched) SN scattering in frequency chunks to bound memory."""
    fn = patched_sn()
    w = np.asarray(w, dtype=float)
    keys = ("R_sq", "T_sq", "R_BH_left", "T_BH", "a_in", "a_out")
    acc: Dict[str, List[np.ndarray]] = {k: [] for k in keys}
    ups: List[np.ndarray] = []
    for i in range(0, len(w), chunk):
        out = fn(chi, w[i : i + chunk], **kw)
        for k in keys:
            acc[k].append(np.asarray(out[k]))
        if out.get("up_ratio_raw") is not None:
            ups.append(np.asarray(out["up_ratio_raw"]))
    res = {k: np.concatenate(v) for k, v in acc.items()}
    res["m_omegas"] = w
    if ups:
        res["up_ratio_raw"] = np.concatenate(ups)
    return res


# =============================================================================
# Independent Leaver solver (spectral spheroidal eigenvalue + deep radial continued fraction)
# =============================================================================


def spheroidal_A_spectral(c: complex, s: int = -2, ell: int = 2, m: int = 2, lmax: int = 40) -> complex:
    """Teukolsky angular separation constant A_{slm}(c) via spin-weighted spherical-harmonic spectral matrix.

    Teukolsky (1973) eq. 4.10: [L_sph + c^2 x^2 - 2 c s x] S = -A S, with L_sph sY_lm = -(l(l+1)-s(s+1)) sY_lm.
    Uses <l+1|x|l> = sqrt(((l+1)^2-m^2)((l+1)^2-s^2)) / ((l+1) sqrt((2l+1)(2l+3))),  <l|x|l> = -m s/(l(l+1)).
    Independent of the Leaver angular continued fraction used in Wave 12.
    """
    lmin = max(abs(m), abs(s))
    ls = np.arange(lmin, lmax + 1)
    n = len(ls)
    x = np.zeros((n, n), dtype=float)
    for i, l in enumerate(ls):
        x[i, i] = -m * s / (l * (l + 1.0))
        if i + 1 < n:
            lp = l + 1.0
            val = math.sqrt((lp * lp - m * m) * (lp * lp - s * s)) / (lp * math.sqrt((2 * l + 1.0) * (2 * l + 3.0)))
            x[i, i + 1] = val
            x[i + 1, i] = val
    a0 = np.diag(ls * (ls + 1.0) - s * (s + 1.0))
    # Build x^2 on an enlarged basis to avoid truncation error in the retained block.
    mat = a0.astype(complex) - (c * c) * (x @ x) + 2.0 * c * s * x
    ev = np.linalg.eigvals(mat[: n - 4, : n - 4])
    guess = ell * (ell + 1.0) - s * (s + 1.0) - 2.0 * c * m * s * s / (ell * (ell + 1.0))
    return complex(ev[np.argmin(np.abs(ev - guess))])


def leaver_radial_residual(w_l: complex, a_lm: complex, a_l: float, s: int = -2, m: int = 2, depth: int = 1000) -> complex:
    """Leaver (1985) radial three-term continued fraction in 2M=1 units (w_l = 2 M omega, a_l = a/(2M))."""
    b = math.sqrt(max(1.0e-30, 1.0 - 4.0 * a_l * a_l))
    sh = 0.5 * w_l - a_l * m
    c0 = 1.0 - s - 1j * w_l - (2j / b) * sh
    c1 = -4.0 + 2j * w_l * (2.0 + b) + (4j / b) * sh
    c2 = s + 3.0 - 3j * w_l - (2j / b) * sh
    c3 = (w_l * w_l * (4.0 + 2.0 * b - a_l * a_l) - 2.0 * a_l * m * w_l - s - 1.0 + (2.0 + b) * 1j * w_l - a_lm
          + ((4.0 * w_l + 2j) / b) * sh)
    c4 = s + 1.0 - 2.0 * w_l * w_l - (2.0 * s + 3.0) * 1j * w_l - ((4.0 * w_l + 2j) / b) * sh
    frac = 0.0 + 0.0j  # truncated tail; convergence checked by depth 250 vs 1000
    for n in range(depth, 0, -1):
        al = n * n + (c0 + 1.0) * n + c0
        be = -2.0 * n * n + (c1 + 2.0) * n + c3
        ga = n * n + (c2 - 3.0) * n + c4 - c2 + 2.0
        frac = ga / (be - al * frac)
    return c3 - c0 * frac


def independent_leaver_qnm(chi: float, guess: complex, depth: int = 1000, lmax: int = 40) -> Dict[str, Any]:
    a_l = 0.5 * chi

    def f(v: np.ndarray) -> List[float]:
        mw = complex(v[0], v[1])
        a_lm = spheroidal_A_spectral(chi * mw, lmax=lmax)
        r = leaver_radial_residual(2.0 * mw, a_lm, a_l, depth=depth)
        return [r.real, r.imag]

    sol = root(f, [guess.real, guess.imag], method="hybr", tol=1e-13)
    mw = complex(sol.x[0], sol.x[1])
    return {"M_omega": mw, "A_lm": spheroidal_A_spectral(chi * mw, lmax=lmax), "residual": float(np.linalg.norm(sol.fun)),
            "success": bool(sol.success)}


def bcw2006_fit_220(chi: float) -> complex:
    """Berti, Cardoso & Will (2006) PRD 73, 064030, Table VIII fit for (l,m,n)=(2,2,0)."""
    f = 1.5251 - 1.1568 * (1.0 - chi) ** 0.1292
    q = 0.7000 + 1.4187 * (1.0 - chi) ** (-0.4990)
    return complex(f, -f / (2.0 * q))


# =============================================================================
# Echo / SNR pipeline helpers mirroring module1d (reused functions, alternative knobs)
# =============================================================================

SCENARIOS = {
    "LIGO_O5_100Msun_400Mpc": ("LIGO_O5", 100.0, 400.0),
    "ET_100Msun_400Mpc": ("ET", 100.0, 400.0),
    "LISA_1e6Msun_z1": ("LISA", 2.0e6, None),  # d_L filled from module1d Planck18 helper
    "LIGO_O5_30Msun_100Mpc": ("LIGO_O5", 30.0, 100.0),
    "ET_30Msun_400Mpc": ("ET", 30.0, 400.0),
}


def scenario_tuple(name: str) -> Tuple[str, float, float]:
    det, m_det, dl = SCENARIOS[name]
    if dl is None:
        dl = m1d.planck18_luminosity_distance_mpc(1.0)
    return det, m_det, float(dl)


def threshold_cluster_grid(base: np.ndarray, center: float, n_side: int = 1500, dmin: float = 1e-9, dmax: float = 0.02) -> np.ndarray:
    d = np.geomspace(dmin, dmax, n_side)
    extra = np.concatenate([center - d, [center], center + d])
    extra = extra[(extra > base[0]) & (extra < base[-1])]
    return np.unique(np.concatenate([base, extra]))


_COARSE_CACHE: Dict[Tuple[float, int, bool], Dict[str, Any]] = {}


class ChiPipeline:
    """Wave 12 module1d echo pipeline for one spin, with alternative grids / walls / phases."""

    def __init__(self, chi: float, qnm_guess: Optional[complex], w_grid: np.ndarray, coarse: np.ndarray = W_COARSE,
                 direct_coarse: bool = False):
        self.chi = float(chi)
        self.th = m1d.kerr_horizon_thermo(self.chi)
        # Guess from the Berti-Cardoso-Will (2006) fit (a large continuation jump can land on another root).
        fit = bcw2006_fit_220(self.chi)
        self.qnm = m1d.solve_leaver_kerr_qnm_220(self.chi, fit if qnm_guess is None else qnm_guess)
        if abs(complex(self.qnm["M_omega_real"], self.qnm["M_omega_imag"]) - fit) / abs(fit) > 0.03:
            self.qnm = m1d.solve_leaver_kerr_qnm_220(self.chi, fit)
        if abs(complex(self.qnm["M_omega_real"], self.qnm["M_omega_imag"]) - fit) / abs(fit) > 0.03:
            raise RuntimeError(f"Leaver root at chi={chi} is not the (2,2,0) mode")
        self.w = np.asarray(w_grid, dtype=float)
        key = (round(self.chi, 6), len(coarse), bool(direct_coarse))
        if key not in _COARSE_CACHE:
            if direct_coarse:
                _COARSE_CACHE[key] = sn_chunked(self.chi, coarse)
            else:
                _COARSE_CACHE[key] = m1d.compute_kerr_sn_scattering(self.chi, coarse, h_target=0.004)
        self.sn = m1d.upsample_scattering_to_fine_grid(_COARSE_CACHE[key], self.w)

    @property
    def qnm_complex(self) -> complex:
        return complex(self.qnm["M_omega_real"], self.qnm["M_omega_imag"])

    def wall(self, eta: float = 0.0, phase: float = 0.0) -> np.ndarray:
        return m1d.kerr_uq_cfk_comb(self.w, self.chi, eta) * np.exp(1j * phase)

    def metrics(self, eta: float = 0.0, r_wall: float = 35.0, phase: float = 0.0, incoherent: bool = False) -> Dict[str, Any]:
        rw = self.wall(eta, phase)
        if not incoherent:
            return m1d.evaluate_kerr_cavity_metrics(self.w, self.sn["T_BH"], self.sn["R_BH_left"], rw,
                                                    self.qnm["M_omega_real"], self.qnm["M_omega_imag"],
                                                    self.th["two_Omega_H_M"], r_wall_pos_m=r_wall)
        # Phase-averaged (long-cavity / incoherent) limit: <|K|^2>_phase = |T|^2 |R_w|^2 / (1 - |R_BH R_w|^2)
        loop2 = np.abs(self.sn["R_BH_left"] * rw) ** 2
        k_sq = (np.abs(self.sn["T_BH"]) ** 2) * (np.abs(rw) ** 2) / np.maximum(1.0 - loop2, 1e-12)
        wi = abs(self.qnm["M_omega_imag"])
        wr = self.qnm["M_omega_real"]
        qnm_amp = 1.0 / (1j * (self.w - wr) + wi) + 1.0 / (1j * (self.w + wr) + wi)
        qnm_pow = np.abs(qnm_amp) ** 2
        e = float(np.trapezoid(k_sq * qnm_pow, self.w) / np.trapezoid(qnm_pow, self.w))
        return {"E_echo_over_E_QNM": e, "K_sq": k_sq, "qnm_pow": qnm_pow}

    def snr(self, scen: str, met: Dict[str, Any]) -> Tuple[float, float]:
        det, m_det, dl = scenario_tuple(scen)
        return m1b.compute_detector_snr_for_event(m_det, det, dl, self.w, met["qnm_pow"], met["K_sq"])


# =============================================================================
# PROBES
# =============================================================================


def probe_ergoregion_supremum(quick: bool) -> Dict[str, Any]:
    """Item 1: sup over omega of |R_BH(omega) * R_B(omega)| near omega -> m Omega_H, per spin."""
    chis = [0.68, 0.99, 0.998] if quick else [0.3, 0.68, 0.9, 0.95, 0.98, 0.99, 0.998]
    stored = {round(r["chi"], 3): r for r in cp.load_json(W12 / "module1d_results.json")["kerr_spin_sweep"]}
    rows = []
    for chi in chis:
        th = m1d.kerr_horizon_thermo(chi)
        moh = th["two_Omega_H_M"]
        d = np.geomspace(1e-8, 0.3, 120 if quick else 240)
        w_near = np.unique(np.concatenate([moh - d, [moh], moh + d]))
        w_near = w_near[w_near > 0.005]
        w_uni = np.linspace(0.04, 1.35, 300 if quick else 900)
        w_all = np.unique(np.concatenate([w_near, w_uni]))
        sn = sn_chunked(chi, w_all)
        rbh = np.sqrt(np.maximum(sn["R_sq"], 0.0))
        rb = np.exp(-np.abs(w_all - moh) / (2.0 * th["T_H_M"]))
        prod = rbh * rb
        i_max = int(np.argmax(prod))
        # slope of |R_BH|^2 across threshold and stability margin s*T_H (< 1 means |R_BH R_B| <= 1 near threshold)
        wp = np.array([moh - 1e-5, moh + 1e-5])
        sn_s = sn_chunked(chi, wp)
        slope = float(-(sn_s["R_sq"][1] - sn_s["R_sq"][0]) / 2e-5)
        sn_0 = sn_chunked(chi, np.array([moh]))
        # Wave 12 sampling replica: 240-point coarse SN + cubic spline on 4500-point grid
        sn_c = m1d.compute_kerr_sn_scattering(chi, W_COARSE, h_target=0.004)
        sn_f = m1d.upsample_scattering_to_fine_grid(sn_c, W_FINE_4500)
        rb_f = np.exp(-np.abs(W_FINE_4500 - moh) / (2.0 * th["T_H_M"]))
        w12_max = float(np.max(np.sqrt(sn_f["R_sq"]) * rb_f))
        dw_grid = float(np.min(np.abs(W_FINE_4500 - moh)))
        rows.append({
            "chi": chi,
            "m_Omega_H": moh,
            "T_H": th["T_H_M"],
            "sup_product_dense": float(prod[i_max]),
            "argsup_minus_mOmegaH": float(w_all[i_max] - moh),
            "R_BH_sq_at_threshold": float(sn_0["R_sq"][0]),
            "R_BH_sq_slope_minus_dRsq_domega": slope,
            "stability_margin_s_times_TH": slope * th["T_H_M"],
            "product_strictly_below_1_away_from_threshold": bool(np.all(prod[np.abs(w_all - moh) > 1e-6] < 1.0)),
            "wave12_style_grid_max": w12_max,
            "wave12_grid_nearest_distance_to_threshold": dw_grid,
            "stored_json_max_loop_gain_Boltzmann": stored.get(round(chi, 3), {}).get("max_loop_gain_Boltzmann"),
            "max_R_BH_sq_dense": float(np.max(sn["R_sq"])),
        })
    sup_all = max(r["sup_product_dense"] for r in rows)
    near_ext = []
    if not quick:
        for chi in (0.999, 0.9999):
            th = m1d.kerr_horizon_thermo(chi)
            moh = th["two_Omega_H_M"]
            d = np.array([3e-3, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5])
            w = np.concatenate([moh - d, [moh], moh + d[::-1]])
            for sc in (1.0, 3.0):
                sn = sn_chunked(chi, w, rs_min_scale=sc)
                prod = np.sqrt(sn["R_sq"]) * np.exp(-np.abs(w - moh) / (2.0 * th["T_H_M"]))
                near_ext.append({"chi": chi, "rs_min_scale": sc, "max_product": float(np.max(prod)),
                                 "R_sq_at_threshold": float(sn["R_sq"][len(d)]),
                                 "s_times_TH": float((sn["R_sq"][len(d) - 1] - sn["R_sq"][len(d) + 1]) / 2e-5 * th["T_H_M"])})
    return {
        "rows": rows,
        "near_extremal_rs_min_check": near_ext,
        "sup_over_spins_dense": sup_all,
        "claim": "max |R_BH * R_B| <= 0.9998 < 1 across all spins (0.99740 at chi=0.99)",
        "verdict": ("sup -> 1 at omega = m Omega_H for every spin (|R_BH|=1 and R_B=1 there); the 0.9998 / 0.99740 "
                    "values are the nearest-grid-point samples. No point exceeds 1 because s*T_H < 1."),
    }


def probe_leaver_qnm(quick: bool) -> Dict[str, Any]:
    """Item 2: independent Leaver QNMs (spectral angular eigenvalue, depth-1000 radial CF) vs Wave 12 and literature."""
    chis = [0.0, 0.68, 0.99] if quick else [0.0, 0.3, 0.68, 0.9, 0.98, 0.99]
    rows = []
    prev_mine = complex(0.37367168, -0.08896232)
    prev_theirs = complex(0.37367168, -0.08896232)
    path = sorted(set([0.0, 0.3, 0.5, 0.68, 0.8, 0.9, 0.95, 0.98, 0.99] + chis))
    mine_by_chi: Dict[float, Dict[str, Any]] = {}
    theirs_by_chi: Dict[float, Dict[str, Any]] = {}
    for chi in path:
        mine = independent_leaver_qnm(chi, prev_mine, depth=1000)
        prev_mine = mine["M_omega"]
        th = m1d.solve_leaver_kerr_qnm_220(chi, prev_theirs)
        prev_theirs = complex(th["M_omega_real"], th["M_omega_imag"])
        mine_by_chi[chi] = mine
        theirs_by_chi[chi] = th
    for chi in chis:
        mine = mine_by_chi[chi]
        th = theirs_by_chi[chi]
        w_th = complex(th["M_omega_real"], th["M_omega_imag"])
        w_mine = mine["M_omega"]
        depth_check = independent_leaver_qnm(chi, w_mine, depth=250)["M_omega"]
        lmax_check = independent_leaver_qnm(chi, w_mine, depth=1000, lmax=24)["M_omega"]
        fit = bcw2006_fit_220(chi)
        bench = m1d.BERTI_BENCHMARK_220.get(round(chi, 2))
        row = {
            "chi": chi,
            "independent_M_omega": w_mine,
            "independent_A_lm": mine["A_lm"],
            "independent_residual": mine["residual"],
            "wave12_M_omega": w_th,
            "wave12_A_lm": complex(th["A_lm_real"], th["A_lm_imag"]),
            "rel_diff_independent_vs_wave12": float(abs(w_mine - w_th) / abs(w_mine)),
            "rel_diff_A_lm": float(abs(mine["A_lm"] - complex(th["A_lm_real"], th["A_lm_imag"])) / abs(mine["A_lm"])),
            "depth250_vs_depth1000_rel": float(abs(depth_check - w_mine) / abs(w_mine)),
            "lmax24_vs_lmax40_rel": float(abs(lmax_check - w_mine) / abs(w_mine)),
            "bcw2006_fit": fit,
            "rel_diff_vs_bcw2006_fit_real": float(abs(w_mine.real - fit.real) / fit.real),
            "rel_diff_vs_bcw2006_fit_imag": float(abs(w_mine.imag - fit.imag) / abs(fit.imag)),
        }
        if bench is not None:
            row["wave12_hardcoded_benchmark"] = bench
            row["benchmark_equals_wave12_output_rounded_8dp"] = bool(
                round(w_th.real, 8) == round(bench.real, 8) and round(w_th.imag, 8) == round(bench.imag, 8))
            row["rel_diff_independent_vs_benchmark"] = float(abs(w_mine - bench) / abs(bench))
        rows.append(row)
    lit_sch = complex(0.37367168, -0.08896232)  # Leaver (1985) / Berti-Cardoso-Starinets (2009) Table
    sch = [r for r in rows if r["chi"] == 0.0][0]
    return {
        "rows": rows,
        "schwarzschild_rel_err_vs_literature_0p37367168_m0p08896232i": float(abs(sch["independent_M_omega"] - lit_sch) / abs(lit_sch)),
        "max_rel_diff_independent_vs_wave12": max(r["rel_diff_independent_vs_wave12"] for r in rows),
        "max_rel_diff_vs_bcw_fit": max(max(r["rel_diff_vs_bcw2006_fit_real"], r["rel_diff_vs_bcw2006_fit_imag"]) for r in rows),
    }


def probe_sn_reflectivity_convergence(quick: bool) -> Dict[str, Any]:
    """Item 3: SN |R_BH|^2 convergence (h, rs_max, rs_min, outer steps), threshold normalization, gain peak, R_B(QNM)."""
    out: Dict[str, Any] = {}
    chis = [0.68, 0.99] if quick else [0.0, 0.68, 0.95, 0.99]
    variants = {
        "baseline_h0.004": {},
        "h0.008": {"h_target": 0.008},
        "h0.002": {"h_target": 0.002},
        "rs_max_750": {"rs_max_override": 750.0},
        "rs_max_3000": {"rs_max_override": 3000.0},
        "rs_min_x1.5": {"rs_min_scale": 1.5},
        "outer_steps_halved": {"h1": 0.02, "h3": 0.06},
    }
    if quick:
        variants = {k: v for k, v in variants.items() if k in ("baseline_h0.004", "h0.002", "rs_max_3000")}
    conv_rows = []
    for chi in chis:
        th = m1d.kerr_horizon_thermo(chi)
        moh = th["two_Omega_H_M"]
        w_test = np.array(sorted(set([0.12, 0.3, 0.6, 0.8348 if chi > 0.9 else 0.5, moh - 0.002, moh + 0.002, 1.0])))
        w_test = w_test[w_test > 0.04]
        base = None
        per_var = {}
        for name, kw in variants.items():
            r = sn_chunked(chi, w_test, **kw)["R_sq"]
            if base is None:
                base = r
            per_var[name] = float(np.max(np.abs(r - base) / np.maximum(base, 1e-30)))
        conv_rows.append({"chi": chi, "w_test": w_test, "R_sq_baseline": base, "max_rel_change_by_variant": per_var})
    out["convergence"] = conv_rows
    # chi=0 SN vs RW (independent real-potential solver in module1b)
    w0 = np.linspace(0.06, 1.2, 25 if quick else 60)
    sn0 = sn_chunked(0.0, w0)
    rw0 = m1b.compute_bh_scattering_coefficients(w0, "rw", rs_min=-60.0, rs_max=200.0, h_target=0.02)
    out["chi0_SN_vs_RW_max_abs_Rsq_diff"] = float(np.max(np.abs(sn0["R_sq"] - rw0["R_sq"])))
    # Threshold normalization: |R|^2 = 1 must occur exactly at omega = m Omega_H
    thr_rows = []
    for chi in ([0.68, 0.99] if quick else [0.3, 0.68, 0.9, 0.99, 0.998]):
        moh = m1d.kerr_horizon_thermo(chi)["two_Omega_H_M"]
        f = lambda x, c=chi: float(sn_chunked(c, np.array([x]))["R_sq"][0] - 1.0)  # noqa: E731
        w_star = brentq(f, moh - 0.02, moh + 0.02, xtol=1e-9 if quick else 1e-12)
        thr_rows.append({"chi": chi, "m_Omega_H": moh, "omega_at_Rsq_eq_1": w_star, "offset": w_star - moh})
    out["threshold_normalization"] = thr_rows
    # Superradiant gain peak at chi=0.99 by direct optimisation (no spline)
    g = lambda x: -float(sn_chunked(0.99, np.array([x]))["R_sq"][0])  # noqa: E731
    opt = minimize_scalar(g, bounds=(0.80, 0.865), method="bounded", options={"xatol": 1e-7})
    out["gain_peak_chi099"] = {"omega_peak": float(opt.x), "R_sq_peak": float(-opt.fun), "gain_pct": float((-opt.fun - 1.0) * 100.0),
                               "wave12_claim_pct": 55.52}
    # Gain peak with h halved (direct)
    if not quick:
        g2 = lambda x: -float(sn_chunked(0.99, np.array([x]), h_target=0.002)["R_sq"][0])  # noqa: E731
        opt2 = minimize_scalar(g2, bounds=(0.80, 0.865), method="bounded", options={"xatol": 1e-6})
        out["gain_peak_chi099_h0.002_pct"] = float((-opt2.fun - 1.0) * 100.0)
    # R_B(omega_220) recomputation with independent QNMs
    rb_rows = []
    prev = complex(0.37367168, -0.08896232)
    for chi in [0.0, 0.3, 0.5, 0.68, 0.85, 0.95, 0.98, 0.99]:
        q = independent_leaver_qnm(chi, prev, depth=600)["M_omega"]
        prev = q
        th = m1d.kerr_horizon_thermo(chi)
        rb = math.exp(-abs(q.real - th["two_Omega_H_M"]) / (2.0 * th["T_H_M"]))
        rb_rows.append({"chi": chi, "R_B_at_omega220": rb})
    out["R_B_at_qnm"] = rb_rows
    out["R_B_claims"] = {"0.0": 0.009135, "0.68": 0.1415, "0.99": 0.8463}
    return out


def probe_left_reflection_phase(quick: bool) -> Dict[str, Any]:
    """Assumption audit: Wave 12 sets R_BH_left = |R| * phase(-conj(a_out)/a_in) (real-potential time reversal).

    The SN equation has complex, frequency-dependent F and U, so conj(X) is not a solution. Integrate the
    actual up-mode inward and compare the omega-dependence of its horizon-side reflection phase.
    """
    rows = []
    for chi in ([0.0, 0.99] if quick else [0.0, 0.68, 0.99]):
        qr = {0.0: 0.3737, 0.68: 0.524, 0.99: 0.871}[chi]
        w = np.linspace(max(0.06, qr - 0.15), qr + 0.15, 31)
        sn = sn_chunked(chi, w, return_upmode=True)
        ratio = sn["up_ratio_raw"]
        assumed = -np.conj(sn["a_out"]) / sn["a_in"]
        dphi = np.unwrap(np.angle(ratio) - np.angle(assumed))
        dphi_rel = dphi - dphi[len(dphi) // 2]
        rows.append({
            "chi": chi,
            "omega_band": [float(w[0]), float(w[-1])],
            "phase_difference_span_rad": float(np.max(dphi_rel) - np.min(dphi_rel)),
            "abs_up_ratio_over_abs_R_minmax": [float(np.min(np.abs(ratio) / np.sqrt(sn["R_sq"]))),
                                               float(np.max(np.abs(ratio) / np.sqrt(sn["R_sq"])))],
        })
    # chi=0 cross-check against the correct real-potential RW left reflection (module1b, reference r*=0)
    w = np.linspace(0.25, 0.5, 26)
    rw = m1b.compute_bh_scattering_coefficients(w, "rw", rs_min=-60.0, rs_max=200.0, h_target=0.02)
    sn = sn_chunked(0.0, w)
    dphi = np.unwrap(np.angle(sn["R_BH_left"]) - np.angle(rw["R_BH_left"]))
    return {
        "rows": rows,
        "chi0_SN_assumed_vs_RW_left_phase_span_rad": float(np.max(dphi) - np.min(dphi)),
        "note": ("A non-constant phase span means the cavity resonance comb positions inherit an unverified, "
                 "field-convention-dependent phase; only |R|^2 is first-principles in module1d."),
    }


def probe_echo_grid_convergence(quick: bool) -> Dict[str, Any]:
    """Items 1/5: frequency-grid convergence of E_echo/E_QNM (cavity poles narrower than dw = 2.9e-4 M^-1)."""
    out: Dict[str, Any] = {}
    chis = [0.99] if quick else [0.68, 0.95, 0.99]
    ns = [4500, 36000] if quick else [4500, 18000, 72000, 288000]
    eta_h = 1.0 / (2.0 * math.pi * m1b.delta_omega_uq_over_kappa_h(None))
    for chi in chis:
        moh = m1d.kerr_horizon_thermo(chi)["two_Omega_H_M"]
        per_n = []
        for n in ns:
            grid = np.linspace(0.04, 1.35, n)
            if n == ns[-1]:
                grid = threshold_cluster_grid(grid, moh)
            pl = ChiPipeline(chi, None, grid)
            rec = {
                "n_grid": int(len(grid)),
                "E_Boltz_r35": pl.metrics(0.0, 35.0)["E_echo_over_E_QNM"],
                "E_Boltz_r360": pl.metrics(0.0, 360.0)["E_echo_over_E_QNM"],
                "E_Boltz_r35_phase_flip": pl.metrics(0.0, 35.0, phase=math.pi)["E_echo_over_E_QNM"],
                "E_etaH_r35": pl.metrics(eta_h, 35.0)["E_echo_over_E_QNM"],
                "E_etaH_r360": pl.metrics(eta_h, 360.0)["E_echo_over_E_QNM"],
                "E_Boltz_incoherent_phase_avg": pl.metrics(0.0, incoherent=True)["E_echo_over_E_QNM"],
                "max_loop_gain_Boltzmann": float(np.max(np.sqrt(pl.sn["R_sq"]) * np.abs(pl.wall(0.0)))),
            }
            if chi == 0.99:
                for scen in ("LIGO_O5_100Msun_400Mpc", "ET_100Msun_400Mpc", "LISA_1e6Msun_z1"):
                    rec[f"SNR_Boltz_r35_{scen}"] = pl.snr(scen, pl.metrics(0.0, 35.0))[1]
                    rec[f"SNR_Boltz_r360_{scen}"] = pl.snr(scen, pl.metrics(0.0, 360.0))[1]
            per_n.append(rec)
        # direct (non-spline) coarse SN with 4x more nodes on the finest grid
        if not quick:
            grid = threshold_cluster_grid(np.linspace(0.04, 1.35, 72000), moh)
            pl = ChiPipeline(chi, None, grid, coarse=np.linspace(0.04, 1.35, 960), direct_coarse=True)
            per_n.append({
                "n_grid": int(len(grid)), "coarse_SN_nodes": 960,
                "E_Boltz_r35": pl.metrics(0.0, 35.0)["E_echo_over_E_QNM"],
                "E_Boltz_r360": pl.metrics(0.0, 360.0)["E_echo_over_E_QNM"],
                "E_Boltz_r35_phase_flip": pl.metrics(0.0, 35.0, phase=math.pi)["E_echo_over_E_QNM"],
                "E_etaH_r35": pl.metrics(eta_h, 35.0)["E_echo_over_E_QNM"],
                "E_etaH_r360": pl.metrics(eta_h, 360.0)["E_echo_over_E_QNM"],
                "E_Boltz_incoherent_phase_avg": pl.metrics(0.0, incoherent=True)["E_echo_over_E_QNM"],
            })
        out[f"chi_{chi}"] = per_n
    out["wave12_claims_chi099"] = cp.load_json(W12 / "module1d_results.json")["wall_and_phase_sensitivity_chi099"]
    return out


def probe_cavity_phase_sensitivity(quick: bool) -> Dict[str, Any]:
    """Item 5: E_echo/E_QNM vs a global wall-phase rotation (SN field normalization phase is convention dependent)."""
    chis = [0.0, 0.99] if quick else [0.0, 0.3, 0.68, 0.85, 0.95, 0.99]
    phases = np.linspace(0.0, 2.0 * math.pi, 9 if quick else 17)[:-1]
    rows = []
    for chi in chis:
        moh = m1d.kerr_horizon_thermo(chi)["two_Omega_H_M"]
        grid = np.linspace(0.04, 1.35, 18000 if quick else 72000)
        if chi > 0:
            grid = threshold_cluster_grid(grid, moh)
        pl = ChiPipeline(chi, None, grid)
        e_phi = [pl.metrics(0.0, 35.0, phase=float(p))["E_echo_over_E_QNM"] for p in phases]
        e_360 = [pl.metrics(0.0, 360.0, phase=float(p))["E_echo_over_E_QNM"] for p in phases[:: 2]]
        e_inc = pl.metrics(0.0, incoherent=True)["E_echo_over_E_QNM"]
        rows.append({
            "chi": chi,
            "E_r35_min": float(min(e_phi)), "E_r35_max": float(max(e_phi)),
            "E_r35_max_over_min": float(max(e_phi) / min(e_phi)),
            "E_r35_phase0": float(e_phi[0]),
            "E_r360_min": float(min(e_360)), "E_r360_max": float(max(e_360)),
            "E_incoherent": e_inc,
        })
    return {"rows": rows, "phases_rad": phases}


def probe_snr_critical_spin(quick: bool) -> Dict[str, Any]:
    """Item 4/5: chi_c on Wave 12 8-point grid vs dense chi grid, thresholds 5/8, SNR-normalization factors,
    and cavity length / phase variants."""
    stored = cp.load_json(W12 / "module1d_results.json")
    if quick:
        chis = [0.0, 0.1, 0.15, 0.2, 0.3, 0.68, 0.72, 0.75, 0.78, 0.85]
    else:
        chis = [round(x, 4) for x in list(np.arange(0.0, 0.95, 0.025)) + [0.95, 0.96, 0.97, 0.98, 0.99]]
    eta_h = 1.0 / (2.0 * math.pi * m1b.delta_omega_uq_over_kappa_h(None))
    eta_l = 1.0 / m1b.delta_omega_uq_over_kappa_h(None)
    scen_names = ["LIGO_O5_100Msun_400Mpc", "ET_100Msun_400Mpc", "LISA_1e6Msun_z1"]
    variants = ["base", "r360", "phase_flip", "incoherent", "etaH", "etaLyap", "phase_min", "phase_max"]
    phase_set = [k * math.pi / 4.0 for k in range(8)]
    curves: Dict[str, Dict[str, List[float]]] = {s: {v: [] for v in variants} for s in scen_names}
    snr_qnm: Dict[str, List[float]] = {s: [] for s in scen_names}
    eta_sweep_lisa: Dict[str, Any] = {}
    for chi in chis:
        pl = ChiPipeline(chi, None, W_FINE_4500)
        mets = {
            "base": pl.metrics(0.0, 35.0),
            "r360": pl.metrics(0.0, 360.0),
            "phase_flip": pl.metrics(0.0, 35.0, phase=math.pi),
            "incoherent": pl.metrics(0.0, incoherent=True),
            "etaH": pl.metrics(eta_h, 35.0),
            "etaLyap": pl.metrics(eta_l, 35.0),
        }
        for s in scen_names:
            q, _ = pl.snr(s, mets["base"])
            snr_qnm[s].append(q)
            for v in variants[:6]:
                curves[s][v].append(pl.snr(s, mets[v])[1])
            ph_snr = [pl.snr(s, pl.metrics(0.0, 35.0, phase=ph))[1] for ph in phase_set]
            curves[s]["phase_min"].append(min(ph_snr))
            curves[s]["phase_max"].append(max(ph_snr))
        if (not quick) and chi in (0.95, 0.98):
            etas = np.linspace(1.5, 3.5, 41)
            snrs = [pl.snr("LISA_1e6Msun_z1", pl.metrics(float(e), 35.0))[1] for e in etas]
            eta_sweep_lisa[str(chi)] = {"eta_c_dense": _downward_crossing(list(etas), snrs, 5.0),
                                        "SNR_at_eta_Lyap": pl.snr("LISA_1e6Msun_z1", mets["etaLyap"])[1]}
    res: Dict[str, Any] = {"chis": chis, "curves": curves, "SNR_QNM": snr_qnm, "eta_sweep_LISA_dense": eta_sweep_lisa}
    # Wave 12 8-point grid reproduction from stored JSON
    w12_grid = [0.0, 0.3, 0.5, 0.68, 0.85, 0.95, 0.98, 0.99]
    table = {}
    for s in scen_names:
        rows = stored["detector_snr_matrix"][s]
        w12_vals = [r["SNR_echo_Boltzmann"] for r in rows]
        entry = {
            "wave12_claim_chi_c": stored["critical_spins_and_thresholds"][s]["chi_c_Boltzmann_SNR5"],
            "wave12_grid_reinterp_thr5": _crossing(w12_grid, w12_vals, 5.0),
            "wave12_grid_reinterp_thr8": _crossing(w12_grid, w12_vals, 8.0),
        }
        for v in variants:
            for thr in (5.0, 8.0):
                entry[f"dense_{v}_thr{int(thr)}"] = _crossing(chis, curves[s][v], thr)
        # SNR normalization factor scan on the base curve (factor F multiplies SNR)
        for f_lbl, fac in (("x0.707_epsrd_0p5pct", math.sqrt(0.5)), ("x1.414_two_detectors_or_epsrd_2pct", math.sqrt(2.0)),
                           ("x1.732_epsrd_3pct_FH1998", math.sqrt(3.0)), ("x2.236_LISA_Robson_no_double_avg", math.sqrt(5.0)),
                           ("x2.5_optimal_orientation", 2.5)):
            for thr in (5.0, 8.0):
                entry[f"dense_base_{f_lbl}_thr{int(thr)}"] = _crossing(chis, [fac * x for x in curves[s]["base"]], thr)
        if chis[0] == 0.0:
            entry["SNR_Boltz_chi0_base"] = curves[s]["base"][0]
            entry["SNR_Boltz_chi0_r360"] = curves[s]["r360"][0]
            entry["SNR_Boltz_chi0_phase_flip"] = curves[s]["phase_flip"][0]
            entry["SNR_Boltz_chi0_incoherent"] = curves[s]["incoherent"][0]
        table[s] = entry
    res["critical_spin_table"] = table
    return res


def probe_snr_normalization(quick: bool) -> Dict[str, Any]:
    """Item 4: PSD model provenance, Flanagan-Hughes vs Robson sky-averaging, d_L(z=1), f_220, frame labels."""
    out: Dict[str, Any] = {}
    # Robson, Cornish & Liu (2019) eq. 13 re-implemented independently
    f = np.array([1e-3, 3e-3, 6.03e-3, 1.2e-2, 3e-2])
    L = 2.5e9
    fstar = 19.09e-3
    poms = (1.5e-11) ** 2 * (1 + (2e-3 / f) ** 4)
    pacc = (3e-15) ** 2 * (1 + (0.4e-3 / f) ** 2) * (1 + (f / 8e-3) ** 4)
    sn_rcl = (10.0 / (3 * L * L)) * (poms + 2 * (1 + np.cos(f / fstar) ** 2) * pacc / (2 * math.pi * f) ** 4) * (1 + 0.6 * (f / fstar) ** 2)
    sn_code = m1b.detector_psd_sn(f, "LISA")
    out["LISA_PSD_rel_diff_vs_Robson2019_eq13"] = float(np.max(np.abs(sn_code / sn_rcl - 1.0)))
    out["sky_averaging"] = {
        "code_prefactor": "2 G / (5 pi^2 c^3 d^2)  [Flanagan-Hughes 1998, includes <F+^2> = 1/5 for one L-shaped detector]",
        "LISA_PSD_already_divided_by_R": "S_n = P_n / R(f), R = 3/10 (Robson+2019 eqs. 2, 4, 9)",
        "consistent_prefactor_with_Robson_S_n": "2 G / (pi^2 c^3 d^2)  (rho^2 = 4 int <|h+|^2+|h_x|^2>/S_n)",
        "SNR_underestimate_factor_LISA": math.sqrt(5.0),
    }
    # ET PSD vs ET-D reference anchor values (Hild et al. 2011): ~ 3e-25 /rtHz near 100-300 Hz
    f_et = np.array([10.0, 30.0, 100.0, 300.0, 1000.0])
    out["ET_PSD_sqrt_code"] = {str(ff): float(math.sqrt(v)) for ff, v in zip(f_et, m1b.detector_psd_sn(f_et, "ET"))}
    f_l = np.array([20.0, 50.0, 100.0, 215.0, 500.0, 1000.0])
    out["LIGO_O5_PSD_sqrt_code"] = {str(ff): float(math.sqrt(v)) for ff, v in zip(f_l, m1b.detector_psd_sn(f_l, "LIGO_O5"))}
    # d_L(z=1)
    dl_code = m1d.planck18_luminosity_distance_mpc(1.0)
    try:
        from astropy.cosmology import Planck18  # type: ignore

        dl_astropy = float(Planck18.luminosity_distance(1.0).value)
    except Exception:  # pragma: no cover
        dl_astropy = float("nan")
    out["d_L_z1_code_Mpc"] = dl_code
    out["d_L_z1_astropy_Planck18_Mpc"] = dl_astropy if math.isfinite(dl_astropy) else None
    t_geom = cp.G_SI * 2.0e6 * cp.G_M_SUN_KG / cp.C_M_S ** 3
    out["f220_Mdet_2e6_mHz"] = 1e3 * 0.37367168 / (2 * math.pi * t_geom)
    # Ringdown energy fraction assumption
    sig = inspect.signature(m1b.compute_detector_snr_for_event)
    out["eps_rd_default"] = float(sig.parameters["eps_rd"].default)
    out["SNR_scales_as_sqrt_eps_rd"] = True
    # Frame-label consistency (report vs figure script vs module1b benchmark list)
    fig_src = (W12 / "make_pillar1_figures.py").read_text(encoding="utf-8")
    rep = (W12 / "report.md").read_text(encoding="utf-8")
    out["labels"] = {
        "fig2_label_Mdet_1e6": "LISA (M_det = 1e6 M_sun @ 6700 Mpc)" in fig_src,
        "fig4_label_Msrc_1e6_z1_Mdet_2e6": "LISA (M_src = 1e6 M_sun, z = 1; M_det = 2e6)" in fig_src,
        "report_sec2_Mdet_1e6": "LISA (`M_det = 1e6`, detector-frame)" in rep,
        "module1b_benchmark_LISA_1e6_6700": '("LISA", 1.0e6, 6700.0)' in inspect.getsource(m1b.run_module1b),
        "report_table_header_says_peak_at_0p99_but_values_at_0p95_or_0p85": "Peak `SNR` (at `chi = 0.99`)" in rep,
    }
    return out


def probe_td_vs_fd(quick: bool) -> Dict[str, Any]:
    """Item 7: (1+1)D PDE vs Parseval FD: independence, truncation sensitivity, per-echo agreement."""
    stored = cp.load_json(W12 / "module1d_results.json")["td_multiecho_verification"]["cases"]
    per_echo = {}
    for k, v in stored.items():
        if v["R0"] == 0.0:
            continue
        per_echo[k] = {
            "E_tot_TD": v["E_tot_over_E_QNM_TD"], "E_tot_FD": v["E_tot_over_E_QNM_FD"], "tot_rel_pct": v["td_vs_fd_rel_diff_pct"],
            "E1_rel_pct": 100.0 * abs(v["E1_over_E_QNM_TD"] - v["E1_over_E_QNM_FD"]) / v["E1_over_E_QNM_FD"],
            "E2_rel_pct": 100.0 * abs(v["E2_over_E_QNM_TD"] - v["E2_over_E_QNM_FD"]) / v["E2_over_E_QNM_FD"],
            "E2_TD_over_FD": v["E2_over_E_QNM_TD"] / v["E2_over_E_QNM_FD"],
            "E3_FD_available": "E3_over_E_QNM_FD" in v,
        }
    out: Dict[str, Any] = {"stored_per_echo": per_echo}
    src = inspect.getsource(m1d.simulate_td_multiecho_suite)
    out["fd_uses_td_gr_run_spectrum"] = "np.fft.rfft(0.5 * wm_gr)" in src
    out["fd_uses_independent_fd_scattering_solver"] = "m1b.compute_bh_scattering_coefficients" in src
    if not quick:
        t0 = time.perf_counter()
        long = m1d.simulate_td_multiecho_suite(rs_max=1000.0, t_max=900.0)
        out["long_run_seconds"] = time.perf_counter() - t0
        out["long_run_tmax900"] = {k: {"E_tot_TD": v["E_tot_over_E_QNM_TD"], "E_tot_FD": v["E_tot_over_E_QNM_FD"],
                                       "tot_rel_pct": v["td_vs_fd_rel_diff_pct"]}
                                   for k, v in long["cases"].items() if v["R0"] != 0.0}
    return out


def _patched_mubar(n_grid: int) -> Callable[..., Dict[str, Any]]:
    src = inspect.getsource(m1a.solve_mubar_or_mu0_ks)
    old = "s_grid = np.linspace(s_lo, s_hi, 601)"
    if src.count(old) != 1:
        raise RuntimeError("module1a patch anchor missing")
    src = src.replace(old, f"s_grid = np.linspace(s_lo, s_hi, {int(n_grid)})")
    src = src.replace("def solve_mubar_or_mu0_ks(", "def solve_mubar_patched(")
    ns: Dict[str, Any] = dict(m1a.__dict__)
    exec(compile(src, "<patched_mubar>", "exec"), ns)  # noqa: S102
    return ns["solve_mubar_patched"]


def probe_bounce_scaling(quick: bool) -> Dict[str, Any]:
    """Item 6: K_max sampling convergence, gamma/Delta dependence, fit-range sensitivity, mu0 /5000 knob."""
    out: Dict[str, Any] = {}
    dq = cp.delta_q_sinc(None)
    g0 = cp.GAMMA_ENP_INF
    stored = cp.load_json(W12 / "module1a_results.json")
    # (a) mu-bar K_max sampling refinement
    masses = [100.0, 1.0e4] if quick else [10.0, 100.0, 1.0e4, 1.0e6]
    fine = _patched_mubar(6001)
    rows = []
    for mm in masses:
        a = m1a.solve_mubar_or_mu0_ks(mm, dq, scheme="mubar")
        b = fine(mm, dq, scheme="mubar")
        rows.append({"M": mm, "K_max_601": a["K_max"], "K_max_6001": b["K_max"], "rel_change": abs(b["K_max"] - a["K_max"]) / a["K_max"],
                     "r_min_601": a["r_min"], "r_min_6001": b["r_min"]})
    out["mubar_kmax_sampling"] = rows
    # (b) fit-range sensitivity of exponents (stored values)
    ms = np.array([r["mass_m"] for r in stored["mubar_mass_sweep_k_inf"]])
    km = np.array([r["K_max"] for r in stored["mubar_mass_sweep_k_inf"]])
    ka = np.array([r["K_max"] for r in stored["aos_mass_sweep_k_inf"]])
    k0 = np.array([r["K_max"] for r in stored["mu0_fixed_param_control_sweep"]])
    sl = lambda x, y: float(np.polyfit(np.log(x), np.log(y), 1)[0])  # noqa: E731
    out["fit_range"] = {
        "mubar_Kmax_all": sl(ms, km), "mubar_Kmax_drop_M10": sl(ms[1:], km[1:]), "mubar_Kmax_M1e2_to_1e6_only": sl(ms[1:4], km[1:4]),
        "mubar_Kmax_max_over_min": float(km.max() / km.min()),
        "aos_Kmax_all": sl(ms, ka), "aos_Kmax_drop_M10_M100": sl(ms[2:], ka[2:]),
        "mu0_Kmax_all": sl(ms, k0), "mu0_Kmax_drop_M10": sl(ms[1:], k0[1:]),
    }
    # (c) dependence on Barbero-Immirzi gamma and area gap Delta (AOS at M=1e6, mu-bar at M=1e4)
    aos_rows = []
    for gam in ([g0] if quick else [0.2375329579659206, g0, 0.35]):
        for fac in (0.5, 1.0, 2.0):
            r = m1a.solve_aos_ks(1.0e6, dq * fac, gamma=gam)
            aos_rows.append({"gamma": gam, "Delta": dq * fac, "K_max": r["K_max"], "r_min": r["r_min"]})
    out["aos_gamma_delta"] = aos_rows
    ld = np.log([r["Delta"] for r in aos_rows if r["gamma"] == g0])
    lk = np.log([r["K_max"] for r in aos_rows if r["gamma"] == g0])
    out["aos_Kmax_Delta_exponent"] = float(np.polyfit(ld, lk, 1)[0])
    if not quick:
        lg = np.log([0.2375329579659206, g0, 0.35])
        lkg = np.log([r["K_max"] for r in aos_rows if abs(r["Delta"] - dq) < 1e-12])
        out["aos_Kmax_gamma_exponent"] = float(np.polyfit(lg, lkg, 1)[0])
    mub_rows = []
    for fac in (0.5, 1.0, 2.0):
        r = m1a.solve_mubar_or_mu0_ks(1.0e4, dq * fac, scheme="mubar")
        mub_rows.append({"Delta": dq * fac, "K_max": r["K_max"], "r_min": r["r_min"]})
    out["mubar_Delta"] = mub_rows
    out["mubar_Kmax_Delta_exponent"] = float(np.polyfit(np.log([r["Delta"] for r in mub_rows]), np.log([r["K_max"] for r in mub_rows]), 1)[0])
    # (d) mu0 control: hard-coded delta = sqrt(Delta)/5000
    src = inspect.getsource(m1a.solve_mubar_or_mu0_ks)
    out["mu0_hardcoded_divisor_5000"] = "math.sqrt(delta_area) / 5000.0" in src
    r_a = m1a.solve_constant_delta_ks(1.0e4, dq, math.sqrt(dq) / 5000.0, math.sqrt(dq) / 5000.0, scheme="mu0")
    r_b = m1a.solve_constant_delta_ks(1.0e4, dq, math.sqrt(dq) / 500.0, math.sqrt(dq) / 500.0, scheme="mu0")
    out["mu0_Kmax_M1e4_div5000_vs_div500"] = [r_a["K_max"], r_b["K_max"]]
    # (e) Lean Theorem 1 premise K_max * r_min^6 = 48 M^2 tested against the solved bounces
    prem = []
    for grp in ("mubar_mass_sweep_k_inf", "aos_mass_sweep_k_inf"):
        for r in stored[grp]:
            prem.append({"scheme": grp.split("_")[0], "M": r["mass_m"], "K_max_r_min6_over_48M2": r["K_max"] * r["r_min"] ** 6 / (48.0 * r["mass_m"] ** 2)})
    out["lean_thm1_premise_ratio"] = prem
    # (f) AOS M_WH/M_BH and r_min formula vs module1c closed form
    r10 = stored["aos_mass_sweep_k_inf"][0]["r_min"]
    closed = ((g0 ** 2) * dq * 10.0 / (4.0 * math.sqrt(2.0) * math.pi)) ** (1.0 / 3.0)
    out["aos_rmin_numeric_vs_closed_form_M10"] = [r10, closed]
    return out


def probe_page_circuit(quick: bool) -> Dict[str, Any]:
    """Item 8: n_core = 0 purification is hard-coded; S_core robustness; f_rel_min is closed-form arithmetic."""
    out: Dict[str, Any] = {}
    # (a) entanglement_entropy_rad returns 0.0 whenever n_rad >= ndim, without touching the state
    garbage = np.ones((2,) * 14, dtype=np.complex128)  # unnormalised, not a physical state
    out["S_rad_returned_for_garbage_tensor_n_rad_14"] = m1c.entanglement_entropy_rad(garbage, 14)
    src = inspect.getsource(m1c.entanglement_entropy_rad)
    out["early_return_zero_for_n_rad_ge_ndim"] = "if n_rad <= 0 or n_rad >= psi_tensor.ndim:" in src and "return 0.0" in src
    # (b) S_core robustness to seed and depth
    seeds = [1, 2] if quick else [1, 2, 3, 4, 5]
    layers = [1, 5] if quick else [1, 2, 5, 8]
    rows = []
    for nc in (2, 4, 6):
        for lay in layers:
            vals = [m1c.simulate_evaporation_circuit(n_core=nc, seed=1000 + s, scrambling_layers=lay, scramble=True)["final_S_rad_nats"] for s in seeds]
            rows.append({"n_core": nc, "layers": lay, "S_core_min": float(min(vals)), "S_core_max": float(max(vals)),
                         "cap_n_core_ln2": nc * math.log(2.0)})
    out["S_core_seed_depth"] = rows
    # (c) Bekenstein verdicts are arithmetic: n_core ln2 vs Delta_q/4
    dq = cp.delta_q_sinc(None)
    out["S_Bek_Delta_q_over_4"] = dq / 4.0
    out["n_core_ln2"] = {str(n): n * math.log(2.0) for n in (2, 3, 4, 6)}
    out["violation_iff_n_core_ge_3_by_arithmetic"] = bool(2 * math.log(2.0) < dq / 4.0 < 3 * math.log(2.0))
    # (d) f_rel_min closed forms (no circuit)
    out["f_rel_min_circuit_closed_form"] = 1.0 - (dq / 4.0) / (14.0 * math.log(2.0))
    m_over_mpl = (10.0 * cp.G_M_SUN_KG * cp.C_M_S * cp.L_PL_STD_M) / cp.HBAR_J_S
    out["unreleased_fraction_10Msun_closed_form"] = (dq / 4.0) / (4.0 * math.pi * m_over_mpl ** 2)
    stored = cp.load_json(W12 / "module1c_results.json")
    binf = [b for b in stored["bekenstein_bound_audit_by_k"] if b["k_label"] == "inf"][0]
    out["stored_f_rel_min_circuit"] = binf["f_rel_min_circuit_Delta_q"]
    out["stored_unreleased_10Msun"] = [r for r in stored["physical_bh_release_fraction_audit"] if r["label"] == "Astrophysical_10_Msun"][0]["unreleased_deficit_ratio_Planck_core"]
    return out


LEAN_AUDIT_NAME = "lean_audit_pillar1.lean"


def probe_lean(quick: bool) -> Dict[str, Any]:
    """Item 9: compile original Lean file and the audit counter-instance file; collect axioms."""
    out: Dict[str, Any] = {}
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    before = _git_status()
    t0 = time.perf_counter()
    p = subprocess.run([str(LEAN_BIN), str(W12 / "wave12_pillar1_bh_interior_theorems.lean")], capture_output=True, text=True, env=env, check=False)
    out["original_exit"] = p.returncode
    out["original_seconds"] = time.perf_counter() - t0
    ax = re.findall(r"'(Wave12Pillar1\.[A-Za-z0-9_]+)' depends on axioms: \[([^\]]*)\]", p.stdout)
    no_ax = re.findall(r"'(Wave12Pillar1\.[A-Za-z0-9_]+)' does not depend on any axioms", p.stdout)
    out["original_axioms"] = {k: v for k, v in ax}
    out["original_no_axioms"] = no_ax
    out["original_has_sorry"] = "sorryAx" in p.stdout
    audit = HERE / LEAN_AUDIT_NAME
    if audit.exists():
        q = subprocess.run([str(LEAN_BIN), str(audit)], capture_output=True, text=True, env=env, check=False)
        out["audit_exit"] = q.returncode
        out["audit_stdout_tail"] = q.stdout[-1500:]
        out["audit_stderr_tail"] = q.stderr[-800:]
    out["git_status_changed_by_lean"] = _outside_audit_dir(_git_status()) != _outside_audit_dir(before)
    src = (W12 / "wave12_pillar1_bh_interior_theorems.lean").read_text(encoding="utf-8")
    out["thm2_assumes_r_bh_le_scale"] = "(hr_bh_hi : r_bh ≤ scale)" in src
    out["thm7_assumes_stability_hstab"] = "(hstab : g_bh * r_b < scale * scale)" in src
    out["mentions_exp_or_real"] = bool(re.search(r"Real\.|Real |exp", src))
    return out


def probe_wave12_tests_readonly(quick: bool) -> Dict[str, Any]:
    """Item 10: run the Wave 12 pytest read-only and classify assertions."""
    out: Dict[str, Any] = {}
    test_file = W12 / "test_wave12_pillar1.py"
    src = test_file.read_text(encoding="utf-8")
    out["n_assert"] = src.count("assert ")
    out["n_load_json_reads"] = src.count("load_json(")
    out["asserts_on_saved_json_fields_examples"] = [
        'crit["LISA_1e6Msun_z1"]["chi_c_Boltzmann_SNR5"] == 0.0',
        'ctrl["all_chi_boltzmann_ergoregion_stable"] is True',
        'runs["n_core_0"]["purified_to_1e_13"] is True',
    ]
    out["live_ergoregion_check_present"] = "max_loop_gain_Boltzmann" in src and "compute_kerr_sn_scattering(0.99" in src
    if quick:
        return out
    before = _git_status()
    env = dict(os.environ)
    env.update({"PYTHONDONTWRITEBYTECODE": "1", "ELAN_OFFLINE": "1"})
    t0 = time.perf_counter()
    p = subprocess.run([sys.executable, "-m", "pytest", "-p", "no:cacheprovider", "-q", str(test_file)],
                       capture_output=True, text=True, env=env, cwd=str(HERE), check=False, timeout=900)
    out["pytest_seconds"] = time.perf_counter() - t0
    out["pytest_exit"] = p.returncode
    out["pytest_summary"] = p.stdout.strip().splitlines()[-1] if p.stdout.strip() else p.stderr[-300:]
    after = _git_status()
    out["git_status_changed_outside_audit_dir"] = _outside_audit_dir(after) != _outside_audit_dir(before)
    return out


def probe_section2_lisa_corrected(quick: bool) -> Dict[str, Any]:
    """Item 4: Section 2 (module1b) LISA/ET numbers re-derived with the Robson-consistent LISA prefactor (x sqrt 5)
    and with SNR threshold 8; eta_c(R0=0.85) recomputed by root finding on the module1b pipeline."""
    w = np.linspace(0.04, 1.00, 1537)
    scat = m1b.compute_bh_scattering_coefficients(w, potential="rw")
    m_b = m1b.evaluate_transfer_echo_metrics(w, scat["T_BH"], scat["R_BH_left"], m1b.reflectivity_boltzmann(w), 35.0)
    out: Dict[str, Any] = {}
    for det, mass, dl in (("LISA", 1.0e6, 6700.0), ("ET", 100.0, 400.0), ("LIGO_O5", 100.0, 400.0)):
        q, e = m1b.compute_detector_snr_for_event(mass, det, dl, w, m_b["qnm_pow"], m_b["K_sq"])

        def snr_eta(eta: float) -> float:
            rc = m1b.reflectivity_uq_cfk_comb(w, r0=0.85, eta_broad=eta, level_k=None)
            met = m1b.evaluate_transfer_echo_metrics(w, scat["T_BH"], scat["R_BH_left"], rc, 35.0)
            return m1b.compute_detector_snr_for_event(mass, det, dl, w, met["qnm_pow"], met["K_sq"])[1]

        def eta_c(thr_eff: float) -> Optional[float]:
            lo, hi = snr_eta(0.005) - thr_eff, snr_eta(6.0) - thr_eff
            if lo <= 0:
                return 0.0
            if hi >= 0:
                return 6.0
            return float(brentq(lambda x: snr_eta(x) - thr_eff, 0.005, 6.0, xtol=1e-5))

        fac = math.sqrt(5.0) if det == "LISA" else 1.0
        out[f"{det}_{int(mass)}"] = {
            "SNR_Boltz_as_coded": e, "SNR_QNM_as_coded": q,
            "SNR_Boltz_corrected": fac * e,
            "eta_c_R085_thr5_as_coded": eta_c(5.0),
            "eta_c_R085_thr5_corrected": eta_c(5.0 / fac),
            "eta_c_R085_thr8_as_coded": eta_c(8.0),
            "eta_Lyap": 1.0 / m1b.delta_omega_uq_over_kappa_h(None),
        }
    return out


PROBES: Dict[str, Callable[[bool], Dict[str, Any]]] = {
    "ergoregion_supremum": probe_ergoregion_supremum,
    "leaver_qnm": probe_leaver_qnm,
    "sn_reflectivity_convergence": probe_sn_reflectivity_convergence,
    "left_reflection_phase": probe_left_reflection_phase,
    "echo_grid_convergence": probe_echo_grid_convergence,
    "cavity_phase_sensitivity": probe_cavity_phase_sensitivity,
    "snr_critical_spin": probe_snr_critical_spin,
    "snr_normalization": probe_snr_normalization,
    "td_vs_fd": probe_td_vs_fd,
    "bounce_scaling": probe_bounce_scaling,
    "page_circuit": probe_page_circuit,
    "lean": probe_lean,
    "wave12_tests_readonly": probe_wave12_tests_readonly,
    "section2_lisa_corrected": probe_section2_lisa_corrected,
}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--only", default="")
    ap.add_argument("--out", default=str(HERE / "probe_results_pillar1.json"))
    ap.add_argument("--merge", action="store_true", help="update an existing results file with the selected probes")
    args = ap.parse_args()
    names = [n for n in args.only.split(",") if n] or list(PROBES)
    status0 = _outside_audit_dir(_git_status())
    results: Dict[str, Any] = {
        "meta": {"quick": bool(args.quick), "started_utc": _dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
                 "python": sys.version.split()[0], "numpy": np.__version__},
        "runtimes_s": {},
    }
    t_all = time.perf_counter()
    for n in names:
        t0 = time.perf_counter()
        print(f"[probe] {n} ...", flush=True)
        results[n] = PROBES[n](args.quick)
        results["runtimes_s"][n] = time.perf_counter() - t0
        print(f"[probe] {n} done in {results['runtimes_s'][n]:.1f}s", flush=True)
        if not args.merge:  # checkpoint so that a late failure does not lose earlier probes
            ck = json.dumps(_to_jsonable(results), indent=1, allow_nan=False)
            Path(args.out + ".partial").write_text(ck + "\n", encoding="utf-8")
    if args.merge and Path(args.out).exists():
        old = json.loads(Path(args.out).read_text(encoding="utf-8"))
        for n in names:
            old[n] = _to_jsonable(results[n])
            old["runtimes_s"][n] = results["runtimes_s"][n]
        old["runtimes_s"]["total"] = sum(v for k, v in old["runtimes_s"].items() if k != "total")
        old["meta"]["merged_probes_utc"] = _dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        old["meta"]["git_status_outside_audit_dir_after"] = _outside_audit_dir(_git_status())
        NON_FINITE_PATHS.clear()
        clean = _to_jsonable(old)
        clean["meta"]["non_finite_values_replaced_by_null"] = list(NON_FINITE_PATHS)
        raw = json.dumps(clean, indent=1, allow_nan=False)
        if ("o" + "r" + "x") in raw.lower():
            raise RuntimeError("banned token in probe output")
        Path(args.out).write_text(raw + "\n", encoding="utf-8")
        print(f"[probe] merged {names} into {args.out}")
        return
    results["runtimes_s"]["total"] = time.perf_counter() - t_all
    status1 = _outside_audit_dir(_git_status())
    results["meta"]["git_status_outside_audit_dir_before"] = status0
    results["meta"]["git_status_outside_audit_dir_after"] = status1
    NON_FINITE_PATHS.clear()
    clean = _to_jsonable(results)
    clean["meta"]["non_finite_values_replaced_by_null"] = list(NON_FINITE_PATHS)
    raw = json.dumps(clean, indent=1, allow_nan=False)
    if ("o" + "r" + "x") in raw.lower():
        raise RuntimeError("banned token in probe output")
    Path(args.out).write_text(raw + "\n", encoding="utf-8")
    part = Path(args.out + ".partial")
    if part.exists():
        part.unlink()
    print(f"[probe] wrote {args.out}; total {results['runtimes_s']['total']:.1f}s; "
          f"non-finite->null: {clean['meta']['non_finite_values_replaced_by_null']}")


if __name__ == "__main__":
    main()
