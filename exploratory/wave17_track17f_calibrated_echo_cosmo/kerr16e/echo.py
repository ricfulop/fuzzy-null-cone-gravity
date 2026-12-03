# Provenance: verbatim copy of exploratory/wave16_track16e_kerr_wall_response/echo.py at commit 7ae8031 (Wave 16 Track 16E, allowed source); only this line was added.
"""Wall matching at r_wall = r+(1 + eps), loop gain / ergoregion stability, and echo templates.

Conventions (see report.md, decisions.tsv):
  * time dependence e^{-i w t + i m phi}; Fourier h~(w) = Int h(t) e^{i w t} dt; M = 1 (remnant mass).
  * near-horizon field X = a_in e^{-ik r*} + b_out e^{+ik r*},  k = w - m Omega_H (corotating frequency),
    amplitudes flux-normalised and referenced at r* = 0 (tortoise convention of kerr_core.rstar).
  * wall condition b_out = R_w(k) e^{-2ik r*_w} a_in with R_w = (1 - Z)/(1 + Z) from wall_model.
  * exterior: R_bh (horizon-side reflection, continuity convention R_bh_c) and T_bh (to infinity).
  * loop gain L(w) = R_bh(w) R_w(k) e^{-2ik r*_w};  echo-n transfer K_n = T_bh R_bh^{n-1} (R_w e^{-2ik r*_w})^n
    (closure-free, source independent).  The time-domain template closes with the symmetric-source
    assumption a_in^(0)(w) = h~_0(w) (the horizon-going pulse equals the prompt l = m = 2 ringdown).
"""
from __future__ import annotations

import json
import math

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar

import kerr_core as kc
import wall_model as wm

G_MSUN_S = 4.925490947e-6  # G M_sun / c^3 [s] (IAU 2015 nominal GM_sun = 1.3271244e20 m^3 s^-2)
DATA = "data"

REMNANTS = {
    "GW150914": {"a": 0.69, "a_90": [0.65, 0.74], "Mf_source": 63.1, "Mf_90": [60.1, 66.5], "z": 0.09,
                 "grid": "a0p69",
                 "source": "GWTC-1, LVC, PRX 9, 031040 (2019), arXiv:1811.12907v3, Table III, PDF p. 12"},
    "GW190519_153544": {"a": 0.79, "a_90": [0.66, 0.86], "Mf_source": 101.0, "Mf_90": [87.2, 113.4], "z": 0.44,
                        "grid": "a0p79",
                        "source": "GWTC-2, LVC, PRX 11, 021053 (2021), arXiv:2010.14527v3, Table VI, PDF p. 27"},
}
EPSILONS = (1e-10, 1e-20, 1e-40, 1e-80)


# ----------------------------------------------------------------------------------------------
def load_grid(tag):
    with open(f"{DATA}/bh_grid_{tag}.json") as fh:
        return json.load(fh)


def _cl(rows, key):
    return np.array([complex(r[key][0], r[key][1]) for r in rows])


class BHInterp:
    """Cubic-spline interpolation of R_bh_c and T_bh/sqrt|k| (smooth through k = 0)."""

    def __init__(self, tag, m=2):
        d = load_grid(tag)
        self.meta = d["meta"]
        rows = d["rows"]
        self.a = float(self.meta["a"])
        self.mO = m * kc.omega_h(self.a) if self.a > 0 else 0.0
        w = np.array([r["omega"] for r in rows])
        k = w - self.mO
        R = _cl(rows, "R_bh_c")
        T = _cl(rows, "T_bh") / np.sqrt(np.abs(k))
        self.wmin, self.wmax = float(w.min()), float(w.max())
        self.w_nodes = w
        self.sRr, self.sRi = CubicSpline(w, R.real), CubicSpline(w, R.imag)
        self.sTr, self.sTi = CubicSpline(w, T.real), CubicSpline(w, T.imag)
        self.rows = rows

    def __call__(self, w):
        w = np.asarray(w, dtype=float)
        if np.any(w < self.wmin - 1e-12) or np.any(w > self.wmax + 1e-12):
            raise ValueError("frequency outside the exterior grid")
        k = w - self.mO
        R = self.sRr(w) + 1j * self.sRi(w)
        T = (self.sTr(w) + 1j * self.sTi(w)) * np.sqrt(np.abs(k))
        return R, T


def holdout_errors(bh, tag):
    d = load_grid(tag)
    out = []
    for r in d["rows"]:
        R, T = bh(np.array([r["omega"]]))
        Rd = complex(*r["R_bh_c"])
        Td = complex(*r["T_bh"])
        out.append({"omega": r["omega"], "R_abs_err": float(abs(R[0] - Rd)), "T_abs_err": float(abs(T[0] - Td))})
    return out


# ----------------------------------------------------------------------------------------------
# wall response on the corotating axis, with a cached Hilbert transform for family C
# ----------------------------------------------------------------------------------------------
_C_CACHE = {}


def thermal_imz_unit(T):
    """Im Z for g = tanh(|x|/(4T)) (gamma = 1) on a sinh-spaced grid, odd extension, spline."""
    key = round(T, 12)
    if key in _C_CACHE:
        return _C_CACHE[key]
    fam = wm.ThermalOhmic(gamma=1.0, T=T)
    u = np.linspace(0.0, math.asinh(3.5 / 0.01), 900)[1:]
    xp = 0.01 * np.sinh(u)
    im = np.array([fam._hilbert_dev(float(x)) for x in xp])
    x = np.concatenate([-xp[::-1], [0.0], xp])
    y = np.concatenate([-im[::-1], [0.0], im])
    spl = CubicSpline(x, y)
    _C_CACHE[key] = spl
    return spl


def wall_R(fam, wt):
    wt = np.asarray(wt, dtype=float)
    if isinstance(fam, wm.ThermalOhmic):
        spl = thermal_imz_unit(fam.params["T"])
        if np.max(np.abs(wt)) > 3.5:
            raise ValueError("corotating frequency outside cached range")
        Z = fam.g(wt) + 1j * fam.params["gamma"] * spl(wt)
        return (1 - Z) / (1 + Z)
    if isinstance(fam, wm.Gapped):
        nt = fam.params["nu_th"]
        wt = np.where(np.abs(np.abs(wt) - nt) < 1e-12, wt + 2e-12, wt)
    return fam.R(wt)


# ----------------------------------------------------------------------------------------------
# stability (ergoregion) on the real axis
# ----------------------------------------------------------------------------------------------
def _darg(f, w, h):
    """d arg f / dw by a centred complex-log difference (no phase unwrapping)."""
    return np.angle(f(w + h) / f(w - h)) / (2 * h)


def stability(bh, fam, rstar_w, n=6000):
    """sup |R_bh R_w| over the superradiant band 0 < w < m Omega_H and, when it exceeds 1, a first-order
    cavity estimate of the fastest growth rate delta = ln|L| / tau_g with tau_g = d arg L / dw
    = -2 rstar_w + d arg R_bh/dw + d arg R_w/dw.  The estimate is quoted only where the cavity term
    dominates (tau_g >= |rstar_w|); elsewhere (near a wall threshold singularity) the point is counted in
    n_first_order_invalid.  round_trip_rate = ln(sup|L|)/(2|rstar_w|) is the plain cavity proxy."""
    if bh.mO <= 0:
        return {"superradiant_band": None, "sup_absL": None, "ergoregion_unstable": False}
    lo = bh.wmin
    w = np.unique(np.concatenate([np.linspace(lo, bh.mO - 1e-6, n),
                                  bh.mO - np.geomspace(1e-6, 0.05, 800)]))
    w = w[(w >= lo) & (w < bh.mO)]
    R, _ = bh(w)
    Rw = wall_R(fam, w - bh.mO)
    absL = np.abs(R) * np.abs(Rw)
    i = int(np.argmax(absL))
    res = {"superradiant_band": [0.0, bh.mO], "sup_absL": float(absL[i]), "argmax_omega": float(w[i]),
           "ergoregion_unstable": bool(absL[i] > 1.0)}
    if absL[i] > 1.0:
        mask = absL > 1.0
        wu = w[mask]
        h = 1e-7
        wu = wu[(wu - h > lo) & (wu + h < bh.mO)]
        Rbh = lambda x: bh(x)[0]
        Rwf = lambda x: wall_R(fam, x - bh.mO)
        taug = -2 * rstar_w + _darg(Rbh, wu, h) + _darg(Rwf, wu, h)
        lnL = np.log(np.abs(bh(wu)[0]) * np.abs(wall_R(fam, wu - bh.mO)))
        ok = taug >= abs(rstar_w)
        res.update({"unstable_band": [float(w[mask].min()), float(w[mask].max())],
                    "round_trip_rate_per_M": float(math.log(absL[i]) / (2 * abs(rstar_w))),
                    "n_first_order_invalid": int(np.sum(~ok))})
        if np.any(ok):
            delta = np.where(ok, lnL / np.where(ok, taug, 1.0), -np.inf)
            j = int(np.argmax(delta))
            res.update({"max_growth_rate_per_M": float(delta[j]), "growth_omega": float(wu[j]),
                        "tau_g_M": float(taug[j]), "efold_time_M": float(1.0 / delta[j])})
    return res


# ----------------------------------------------------------------------------------------------
# echo templates
# ----------------------------------------------------------------------------------------------
def planck_taper(w, a1, b1, a2, b2):
    w = np.asarray(w, dtype=float)
    out = np.ones_like(w)
    out[(w <= a1) | (w >= b2)] = 0.0
    m = (w > a1) & (w < b1)
    x = (w[m] - a1) / (b1 - a1)
    out[m] = 1.0 / (1.0 + np.exp(np.clip(1.0 / x - 1.0 / (1.0 - x), -700.0, 700.0)))
    m = (w > a2) & (w < b2)
    x = (b2 - w[m]) / (b2 - a2)
    out[m] = 1.0 / (1.0 + np.exp(np.clip(1.0 / x - 1.0 / (1.0 - x), -700.0, 700.0)))
    return out


class EchoEngine:
    def __init__(self, bh, w220, Tw=16384.0, wlo=0.03, whi=2.4, taper=(0.03, 0.12, 1.6, 2.4), nfft=2 ** 18):
        self.bh = bh
        self.w220 = complex(w220)
        self.dw = 2 * math.pi / Tw
        self.Tw = Tw
        N = int(math.floor((whi - wlo) / self.dw)) + 1
        self.w = wlo + self.dw * np.arange(N)
        self.wlo = wlo
        self.k = self.w - bh.mO
        self.R, self.T = bh(self.w)
        self.h0 = planck_taper(self.w, *taper) * 1j / (self.w - self.w220)
        self.p0 = np.abs(self.h0) ** 2
        self.norm0 = float(np.sum(self.p0) * self.dw / (2 * math.pi))
        self.nfft = nfft
        self.iR = int(np.argmin(np.abs(self.w - self.w220.real)))

    def corr(self, F, delta):
        return np.sum(F * np.exp(-1j * self.w * delta)) * self.dw / (2 * math.pi)

    def transfers(self, fam, rstar_w, nmax=3):
        X = wall_R(fam, self.k) * np.exp(-2j * self.k * rstar_w)
        return [self.T * self.R ** (n - 1) * X ** n for n in range(1, nmax + 1)]

    def fit_echo(self, K, dmin=0.0):
        F = self.p0 * K
        if not np.any(np.abs(F) > 0):
            return None
        C = np.fft.fft(F, self.nfft) * self.dw / (2 * math.pi)
        d = 2 * math.pi * np.arange(self.nfft) / (self.nfft * self.dw)
        C = C * np.exp(-1j * self.wlo * d)
        sel = (d >= dmin) & (d < self.Tw / 2)
        j = int(np.flatnonzero(sel)[np.argmax(np.abs(C[sel]))])
        step = d[1] - d[0]
        r = minimize_scalar(lambda x: -abs(self.corr(F, x)), bounds=(d[j] - step, d[j] + step), method="bounded",
                            options={"xatol": 1e-6})
        D = float(r.x)
        c = self.corr(F, D)
        normn = float(np.sum(np.abs(K * self.h0) ** 2) * self.dw / (2 * math.pi))
        A = c / self.norm0
        ph = np.unwrap(np.angle(K))
        gd = float(np.gradient(ph, self.w)[self.iR])
        return {"delay_M": D, "amplitude": float(abs(A)), "phase_rad": float(np.angle(A)),
                "match": float(abs(c) / math.sqrt(self.norm0 * normn)), "rms_ratio": float(math.sqrt(normn / self.norm0)),
                "K_at_omegaR": {"omega_R": float(self.w[self.iR]), "abs": float(abs(K[self.iR])),
                                "arg_rad": float(np.angle(K[self.iR])), "group_delay_M": gd}}

    def template(self, fam, rstar_w, nmax=3):
        Ks = self.transfers(fam, rstar_w, nmax)
        out = []
        prev = 0.0
        for n, K in enumerate(Ks, start=1):
            f = self.fit_echo(K, dmin=prev + 0.5 * abs(rstar_w))
            if f is None:
                out.append({"n": n, "delay_M": None, "amplitude": 0.0, "phase_rad": None, "match": None,
                            "rms_ratio": 0.0, "K_at_omegaR": None})
                continue
            f["n"] = n
            f["spacing_M"] = f["delay_M"] - prev
            prev = f["delay_M"]
            out.append(f)
        return out

    def time_series(self, fam, rstar_w, nmax=3, t_max=None):
        Ks = self.transfers(fam, rstar_w, nmax)
        spec = self.h0 * (1 + sum(Ks))
        hs = np.fft.fft(spec, self.nfft) * self.dw / (2 * math.pi)
        t = 2 * math.pi * np.arange(self.nfft) / (self.nfft * self.dw)
        hs = hs * np.exp(-1j * self.wlo * t)
        h0 = np.fft.fft(self.h0, self.nfft) * self.dw / (2 * math.pi) * np.exp(-1j * self.wlo * t)
        if t_max is not None:
            m = t <= t_max
            return t[m], h0[m], hs[m]
        return t, h0, hs


def remnant_info(name):
    r = dict(REMNANTS[name])
    a = r["a"]
    r["M_det_Msun"] = (1 + r["z"]) * r["Mf_source"]
    r["sec_per_M_detector"] = r["M_det_Msun"] * G_MSUN_S
    r["sec_per_M_source"] = r["Mf_source"] * G_MSUN_S
    r["m_Omega_H"] = 2 * kc.omega_h(a)
    r["T_H"] = kc.hawking_temperature(a)
    r["kappa"] = kc.surface_gravity(a)
    rp, rm = kc.horizons(a)
    r["r_plus"], r["r_minus"] = rp, rm
    return r


def convention_check(families, eps=1e-40, w220=None):
    """Schwarzschild (a = 0): echo template with the Teukolsky flux basis vs the Regge-Wheeler basis."""
    bt, br = BHInterp("a0teuk"), BHInterp("a0rw")
    if w220 is None:
        w220, _ = kc.qnm_leaver(0.0, 2, 2, guess=0.3737 - 0.0890j, nterms=300, dps=25)
    rsw = float(kc.rstar_wall(eps, 0.0))
    et, er = EchoEngine(bt, w220), EchoEngine(br, w220)
    rows = []
    for fam in families:
        tt, trw = et.template(fam, rsw), er.template(fam, rsw)
        for a_, b_ in zip(tt, trw):
            if a_["delay_M"] is None:
                continue
            dphi = (a_["phase_rad"] - b_["phase_rad"] + math.pi) % (2 * math.pi) - math.pi
            rows.append({"family": fam.label(), "n": a_["n"], "delay_teuk_M": a_["delay_M"], "delay_rw_M": b_["delay_M"],
                         "amp_teuk": a_["amplitude"], "amp_rw": b_["amplitude"], "phase_diff_rad": dphi,
                         "rms_teuk": a_["rms_ratio"], "rms_rw": b_["rms_ratio"]})
    w = np.linspace(0.1, 2.0, 400)
    Rt, Tt = bt(w)
    Rr, Tr = br(w)
    return {"epsilon": eps, "rows": rows,
            "max_abs_R_modulus_diff": float(np.max(np.abs(np.abs(Rt) - np.abs(Rr)))),
            "max_abs_T_modulus_diff": float(np.max(np.abs(np.abs(Tt) - np.abs(Tr)))),
            "phase_R_teuk_minus_rw_range_rad": [float(np.min(np.unwrap(np.angle(Rt / Rr)))),
                                                 float(np.max(np.unwrap(np.angle(Rt / Rr))))],
            "dphase_R_domega_range_M": [float(np.min(np.gradient(np.unwrap(np.angle(Rt / Rr)), w))),
                                        float(np.max(np.gradient(np.unwrap(np.angle(Rt / Rr)), w)))]}
