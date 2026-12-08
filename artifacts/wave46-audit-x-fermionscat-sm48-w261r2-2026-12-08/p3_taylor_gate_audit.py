"""Probe 3 of the W46-XFERMIONSCAT audit: independent Taylor extraction and live W26-1R2 scoring.

* Independent 70-digit extraction of the nine W26-1R2 gate inputs (g_2, f_2, g_3, beta, c_R2, c_hpsi,
  c_R2F2, c_hh, c_4psi) and of the A2d R^4, D^4 R^4, D^6 R^4 coefficients from the W45 amplitude
  definitions (p1_chiral_5channel_smatrix.py:939-971 parameters, the smeared Virasoro-Shapiro UV
  amplitude, S_UV from its integral representation), by 64-node Cauchy contours at radii 0.05 and 0.02
  and by closed forms built from weight moments.  Weight moments use this lane's own composite
  Gauss-Legendre panels (48 and 64 nodes) and an adaptive mpmath reference.
* Live scoring through the read-only W26-1R2 gate (w46_gate.load verifies the pinned SHA-256 values):
  units dimensionless_M and physical_GeV, c_hh strict / matched / repaired, all W45 M_UV rungs.
* The c_hpsi / c_4psi wall from the certified bounds (exact rational slope, c_hpsi_max and c_4psi_min
  from the exact margin), checked against the live gate on both sides.
* Negative controls, the W45 P3 flags recomputed under F1 (committed definitions) and F2 (repair rule),
  and the SM48 dimension-6 proton-decay enumeration with exact hypercharges.

No module of the audited lane is imported; its committed JSON is read only as the values under test.
Writes results/p3_taylor_gate_audit.json.
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
from fractions import Fraction
from pathlib import Path

import mpmath as mp
import numpy as np

import w46_amp as A
import w46_gate as G
import w46_mp as WM

LANE = Path(__file__).resolve().parent
REPO = LANE.parents[1]
W45_LANE = REPO / "exploratory" / "wave45_fermionscat_sm48_chiral_w261r2"
RESULTS = LANE / "results"
BOUNDS_PATH = REPO / "exploratory" / "wave43_w26_1r2_uv_gate_patch" / "results" / "gate_bounds.json"

DPS = 70
N_CONTOUR = 64
RADII = ("0.05", "0.02")
M_P = Fraction(2435360000000000000)
M_SMG = Fraction(3290000000000000)
EPS_TEXT = "1/1000000"
EPS = Fraction(1, 1000000)
KEYS9 = ("g_2", "f_2", "g_3", "beta", "c_R2", "c_hpsi", "c_R2F2", "c_hh", "c_4psi")
EXTRA = ("g0_R4", "g2_D4R4", "g3_D6R4")
MECHS = ("mech_b_sm48_pole_free", "mech_c_sm48_hybrid")


def _reject_constant(token):
    raise ValueError(f"non-finite JSON constant: {token!r}")


def load_json(path: Path):
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject_constant)


W45_P3 = load_json(W45_LANE / "results" / "p3_live_w261r2_scoring.json")
W45_P2 = load_json(W45_LANE / "results" / "p2_species_scale_unitarity.json")
W45_SM48 = load_json(W45_LANE / "results" / "sm48_chiral_content.json")
W45_GATE = load_json(W45_LANE / "design_gate.json")


def fnum(x) -> float:
    x = float(x)
    if not math.isfinite(x):
        raise ValueError("non-finite number in a pinned record")
    return float(f"{x:.12e}")


def mstr(x, digits: int = 40) -> str:
    return mp.nstr(mp.mpf(x), digits, min_fixed=0, max_fixed=0)


def rel(a, b) -> float:
    a, b = mp.mpf(a), mp.mpf(b)
    if b == 0:
        return fnum(abs(a))
    return fnum(abs(a - b) / abs(b))


# ---------------------------------------------------------------------------
# Weight quadrature (composite Gauss-Legendre panels; the mech_c peak at u = 1 +- 0.2 i is a panel edge)
# ---------------------------------------------------------------------------
def panels(kind: str):
    a, b = WM.support(kind)
    if kind == "b":
        return [(a, b)]
    return [(a, mp.mpf(1)), (mp.mpf(1), mp.mpf("1.2")), (mp.mpf("1.2"), mp.mpf("1.6")), (mp.mpf("1.6"), b)]


_GL = {}


def gl(n: int):
    key = (n, mp.mp.dps)
    if key not in _GL:
        _GL[key] = WM.gl_nodes(n)
    return _GL[key]


def weight_rule(kind: str, n: int):
    xs, ws = gl(n)
    nodes, wts = [], []
    for lo, hi in panels(kind):
        h, c = (hi - lo) / 2, (hi + lo) / 2
        for x, w in zip(xs, ws):
            u = c + h * x
            nodes.append(u)
            wts.append(h * w * WM.weight(u, kind))
    return nodes, wts


def moments_adaptive(kind: str, ks):
    a, b = WM.support(kind)
    pts = [a, mp.mpf(1), b] if kind == "c" else [a, b]
    if kind == "c":
        pts = [a, mp.mpf("0.95"), mp.mpf(1), mp.mpf("1.05"), mp.mpf("1.2"), mp.mpf("1.6"), b]
    out = {"norm": mp.quad(lambda u: WM.weight(u, kind), pts)}
    for k in ks:
        out[k] = mp.quad(lambda u: WM.weight(u, kind) * u ** (-k), pts)
    return out


def w45_rule_moments(kind: str, ks):
    """The W45 P3 quadrature rule rebuilt independently (p3_live_w261r2_scoring.py:88-126): 48-point
    Gauss-Legendre on the binary-double support; for mech_c the envelope uses the decimal 0.85 and the
    peak / background normalisations are the same 48-point sums.  Used only to attribute deviations."""
    xs, ws = gl(48)
    a, b = WM.support(kind)
    nodes = [(a + b) / 2 + (b - a) * x / 2 for x in xs]
    wq = [(b - a) * w / 2 for w in ws]
    if kind == "b":
        wv = [30 * (u - 1) ** 2 * (2 - u) ** 2 for u in nodes]
    else:
        env = [(u - mp.mpf("0.85")) ** 2 * (mp.mpf("2.5") - u) ** 2 for u in nodes]
        pk = [e / ((u - 1) ** 2 + mp.mpf("0.04")) for e, u in zip(env, nodes)]
        npk = mp.fsum(w * p for w, p in zip(wq, pk))
        nbg = mp.fsum(w * e for w, e in zip(wq, env))
        wv = [mp.mpf("0.70") * p / npk + mp.mpf("0.30") * e / nbg for p, e in zip(pk, env)]
    out = {"norm": mp.fsum(w * v for w, v in zip(wq, wv))}
    for k in ks:
        out[k] = mp.fsum(w * v * u ** (-k) for w, v, u in zip(wq, wv, nodes))
    return out


# ---------------------------------------------------------------------------
# Amplitude pieces in hat units (M = 1, M_P = 1), complex s
# ---------------------------------------------------------------------------
def S_uv(w, m2=1):
    """S_UV(w; m2) = (m2 / w) (I(w; m2) - I(0; m2)), I(w; a) = int_a^inf sqrt(1 - a/x) dx / (x (x - w))."""
    m2 = mp.mpf(m2)
    if w == 0:
        return mp.mpc(4 / (15 * m2))
    return (m2 / w) * (WM.I_thr_c(w, m2) - 2 / (3 * m2))


def S_uv_series(w, m2=1, terms: int = 90):
    """Independent check of S_uv: (1/m2) sum_k B(3/2, k + 2) (w / m2)^k."""
    m2 = mp.mpf(m2)
    x = w / m2
    acc = mp.mpc(0)
    for k in range(terms):
        acc += mp.beta(mp.mpf(3) / 2, k + 2) * x ** k
    return acc / m2


def ds_uv(s, t, u, m2=1):
    a, b, c = S_uv(s, m2), S_uv(t, m2), S_uv(u, m2)
    return a * b + a * c + b * c


class Model:
    def __init__(self, name: str, n_gl: int):
        cfg = A.MECH[name]
        self.name = name
        self.kind = cfg["kind"]
        self.c_eh = mp.mpf(cfg["c_eh"])
        self.c_4psi = mp.mpf(cfg["c_4psi"])
        self.eta_f = mp.mpf(cfg["eta_f"])
        self.beta0 = mp.mpf(cfg["beta0"])
        self.c_beta = 4 * self.beta0 ** 2
        self.g3 = mp.mpf(cfg["g3"])
        self.c_r2f2 = mp.mpf(cfg["c_R2F2"])
        self.m3 = mp.mpf(cfg["m3_mult"])
        self.nodes, self.wts = weight_rule(self.kind, n_gl)

    def f_and_delta(self, s, t, u):
        """f_uv_reg(s, t, u) = int w(m) (V(s/m, t/m, u/m) - 1) / (s t u) dm and the heterotic h-gamma term
        delta(s, t, u) = int w(m) (-c_beta / (s m^2 (1 + s/m))) V(s/m, t/m, u/m) dm."""
        f = mp.mpc(0)
        d = mp.mpc(0)
        if t == 0:
            for m, w in zip(self.nodes, self.wts):
                x = s / m
                f += w * (-(mp.digamma(1 + x) + mp.digamma(1 - x) + 2 * mp.euler) / (m ** 3 * x * x))
                if self.c_beta != 0:
                    d += w * (-self.c_beta / (s * m * m * (1 + x)))  # V(x, 0, -x) = 1
            return f, d
        stu = s * t * u
        for m, w in zip(self.nodes, self.wts):
            v = WM.V(s / m, t / m, u / m)
            f += w * (v - 1) / stu
            if self.c_beta != 0:
                d += w * (-self.c_beta / (s * m * m * (1 + s / m))) * v
        return f, d


def cauchy(fn, ks, r, n: int = N_CONTOUR):
    zs = [r * mp.expjpi(2 * mp.mpf(j) / n) for j in range(n)]
    vals = [fn(z) for z in zs]
    out = {}
    for k in ks:
        c = mp.fsum(v / z ** k for v, z in zip(vals, zs)) / n
        out[k] = c
    return out


def extract(model: Model, r) -> dict:
    """All coefficients as Taylor coefficients of the amplitude pieces on a circle of radius r."""
    r = mp.mpf(r)
    fwd = {}
    cm = {}

    def f_fwd(s):
        if s not in fwd:
            fwd[s] = model.f_and_delta(s, mp.mpc(0), -s)
        return fwd[s]

    def f_cm(s):
        if s not in cm:
            cm[s] = model.f_and_delta(s, -s / 2, -s / 2)
        return cm[s]

    out = {}
    imag = {}
    c = cauchy(lambda s: s ** 4 * f_fwd(s)[0] + s ** 2 * model.c_eh * ds_uv(s, 0, -s), [2], r)
    out["g_2"], imag["g_2"] = c[2].real, c[2].imag
    c = cauchy(lambda s: model.eta_f * s ** 2 * model.c_eh * ds_uv(s, 0, -s), [2], r)
    out["f_2"], imag["f_2"] = c[2].real, c[2].imag
    c = cauchy(lambda s: s ** 4 * f_fwd(s)[0] + s ** 2 * model.c_4psi * ds_uv(s, 0, -s), [2], r)
    out["c_4psi"], imag["c_4psi"] = c[2].real, c[2].imag
    c = cauchy(lambda s: s ** 4 * f_fwd(s)[0], [2, 4, 6], r)
    out["c_hh_strict"], out["g0_R4"], out["g2_D4R4"] = c[2].real, c[4].real, c[6].real
    imag["c_hh_strict"], imag["g0_R4"], imag["g2_D4R4"] = c[2].imag, c[4].imag, c[6].imag
    c = cauchy(lambda s: s * (f_cm(s)[0] + f_cm(s)[1]), [0], r)
    b2 = -c[0].real / 4
    out["beta_squared"], imag["beta_squared"] = b2, c[0].imag
    # beta^2 at the round-off level (|b2| < 10^-(dps - 10)) is an exact zero (c_beta = 0), not sqrt(round-off)
    out["beta"] = mp.sqrt(b2) if b2 > mp.mpf(10) ** (-(mp.mp.dps - 10)) else mp.mpf(0)
    c = cauchy(lambda s: f_cm(s)[0], [0, 3], r)
    out["c_hpsi"], imag["c_hpsi"] = c[0].real, c[0].imag
    out["g3_D6R4"], imag["g3_D6R4"] = 4 * c[3].real, 4 * c[3].imag
    ds0 = 3 * (4 / (15 * model.m3)) ** 2
    c = cauchy(lambda s: model.g3 * (s ** 3 / 16) * ds_uv(s, -s / 2, -s / 2, model.m3) / ds0, [3], r)
    out["g_3"], imag["g_3"] = 16 * c[3].real, 16 * c[3].imag
    su0 = mp.mpf(4) / 15
    c = cauchy(lambda s: model.c_r2f2 * s ** 4 * (S_uv(s) / su0) ** 3, [4], r)
    out["c_R2F2"], imag["c_R2F2"] = c[4].real, c[4].imag
    out["c_R2"] = mp.mpf(0)  # declared zero in W45 (p3_live_w261r2_scoring.py:259, :273), not an amplitude coefficient
    return out, imag


def closed_forms(model: Model, mom: dict) -> dict:
    su0 = mp.mpf(4) / 15
    z3, z5 = mp.zeta(3), mp.zeta(5)
    g2 = 3 * model.c_eh * su0 ** 2
    return {"g_2": g2, "f_2": model.eta_f * g2, "g_3": model.g3, "beta": model.beta0 * mp.sqrt(mom[2]),
            "c_R2": mp.mpf(0), "c_hpsi": 2 * z3 * mom[3], "c_R2F2": model.c_r2f2, "c_hh_strict": mp.mpf(0),
            "c_4psi": 3 * model.c_4psi * su0 ** 2, "g0_R4": 2 * z3 * mom[3], "g2_D4R4": 2 * z5 * mom[5],
            "g3_D6R4": 2 * z3 ** 2 * mom[6]}


# ---------------------------------------------------------------------------
# Float64 cross-check on this lane's own float amplitude (the W45 P3 p1 cross-check, rebuilt)
# ---------------------------------------------------------------------------
def float_crosscheck(name: str, ext: dict) -> dict:
    cfg = A.MECH[name]
    m_lam = float(M_SMG) / float(M_P)
    m2 = m_lam * m_lam
    alpha = 1e-4
    th = np.array([0.5])
    omt = np.array([0.5])
    uvd = A.smeared_uv(alpha, th, omt, cfg["kind"], cfg["beta0"], n_node=32)
    s = alpha * m2
    t0 = -0.5 * s
    u0 = -0.5 * s
    su = [A.S_uv(np.array([x]), m2)[0] for x in (s, t0, u0)]
    ds = su[0] * su[1] + su[0] * su[2] + su[1] * su[2]
    g2_f = float((cfg["c_eh"] * m2 * ds).real * m2)
    c4_f = float((cfg["c_4psi"] * m2 * ds).real * m2)
    chpsi_f = float(uvd["f_uv"][0].real)
    f2_f = cfg["eta_f"] * g2_f
    vals = {"g_2": g2_f, "c_4psi": c4_f, "c_hpsi": chpsi_f, "f_2": f2_f}
    if cfg["beta0"] != 0.0:
        vals["beta"] = math.sqrt(max(float(-(uvd["d_pp"][0]).real * alpha / 4.0), 0.0))
    else:
        vals["beta"] = 0.0
    if cfg["g3"] != 0.0:
        m3 = cfg["m3_mult"] * m2
        ds0 = 3.0 * (4.0 / (15.0 * m3)) ** 2
        s3 = [A.S_uv(np.array([x]), m3)[0] for x in (s, t0, u0)]
        vals["g_3"] = float((cfg["g3"] * (s3[0] * s3[1] + s3[0] * s3[2] + s3[1] * s3[2]) / ds0).real)
    else:
        vals["g_3"] = 0.0
    if cfg["c_R2F2"] != 0.0:
        su0 = 4.0 / (15.0 * m2)
        vals["c_R2F2"] = float((cfg["c_R2F2"] * (su[0] / su0) ** 3).real)
    else:
        vals["c_R2F2"] = 0.0
    errs = {k: fnum(abs(v - float(ext[k])) / max(abs(float(ext[k])), 1.0)) for k, v in vals.items()}
    return {"values": {k: fnum(v) for k, v in vals.items()}, "rel_err": errs, "max_rel_err": max(errs.values())}


# ---------------------------------------------------------------------------
# Live W26-1R2 scoring
# ---------------------------------------------------------------------------
SLOT_EXP = {}  # filled by probe_slot_dimensions: key -> (power of M, power of M_P) that makes the slot dimensionless


def fmt15(x: float) -> str:
    return "0" if x == 0.0 else f"{x:.15g}"


def params_from(vals: dict, m_gev: str, units: str, *, fmt: str, eps: str = EPS_TEXT) -> dict:
    """vals: hat couplings keyed by KEYS9 (mp or float).  fmt = 'w45' (the W45 %.15g floats) or 'mp40'."""
    p = {"M_s": m_gev, "M_KK": m_gev, "units": units, "M_P_GeV": str(M_P.numerator), "m_IR_over_M": eps}
    if units == "dimensionless_M":
        for k in KEYS9:
            p[k] = fmt15(float(vals[k])) if fmt == "w45" else mstr(vals[k])
    else:
        if fmt == "w45":
            mm = float(m_gev)
            M2 = mm * mm
            MP2 = float(M_P) * float(M_P)
            conv = {"g_2": M2 * MP2, "f_2": M2 * MP2, "g_3": M2 * M2, "beta": M2, "c_R2": 1.0,
                    "c_hpsi": (M2 ** 3) * MP2, "c_R2F2": (M2 ** 3) * MP2, "c_hh": M2 * MP2, "c_4psi": M2 * MP2}
            for k in KEYS9:
                p[k] = fmt15(float(vals[k]) / conv[k])
        else:
            mm = mp.mpf(m_gev)
            for k in KEYS9:
                a, b = SLOT_EXP[k]
                p[k] = mstr(mp.mpf(vals[k]) / (mm ** a * mp.mpf(M_P.numerator) ** b))
    return p


def probe_slot_dimensions(gate) -> dict:
    """Measure each slot's (M, M_P) exponents from the gate's own dimensionless_couplings echo."""
    names = {"g_2": "g2_M2_MP2", "f_2": "f2_M2_MP2", "g_3": "g3_M4", "beta": "beta_M2", "c_R2": "c_R2",
             "c_hpsi": "c_hpsi_M6_MP2", "c_R2F2": "c_R2F2_M6_MP2", "c_hh": "c_hh_M2_MP2", "c_4psi": "c_4psi_M2_MP2"}
    out = {}
    base = {k: "0" for k in KEYS9}
    for k in KEYS9:
        echo = []
        for m_gev, mp_gev in (("10", "1000"), ("100", "1000"), ("10", "100000")):
            p = dict(base)
            p.update({"M_s": m_gev, "M_KK": m_gev, "units": "physical_GeV", "M_P_GeV": mp_gev, "m_IR_over_M": EPS_TEXT,
                      k: "1e-3" if k == "g_2" else "1"})
            if k != "g_2":
                p["g_2"] = "1e-3"
            r = gate.evaluate_uv_vacuum(p)
            echo.append(r["dimensionless_couplings"][names[k]] / (1e-3 if k == "g_2" else 1.0))
        a = round(math.log10(echo[1] / echo[0]))
        b = round(math.log10(echo[2] / echo[0]) / 2.0)
        out[k] = (a, b)
        SLOT_EXP[k] = (a, b)
    return {k: {"M_power": v[0], "M_P_power": v[1]} for k, v in out.items()}


def live_block(gate, vals: dict, c_hh: dict, rungs: list, fmt: str) -> dict:
    out = {}
    for mode, chh in c_hh.items():
        v = dict(vals)
        v["c_hh"] = chh
        for units in ("dimensionless_M", "physical_GeV"):
            r = gate.evaluate_uv_vacuum(params_from(v, rungs[0][1], units, fmt=fmt))
            out[f"Lambda_SMG|{mode}|{units}"] = summarize(r)
        for lab, m_gev, _ in rungs:
            r = gate.evaluate_uv_vacuum(params_from(v, m_gev, "dimensionless_M", fmt=fmt))
            out[f"{lab}|{mode}|dimensionless_M"] = summarize(r)
    return out


def summarize(r: dict) -> dict:
    d = {"status": r["status"], "admissible": r["admissible"], "validation_errors": list(r["validation_errors"])}
    if r["status"] not in ("FAIL_CLOSED_INVALID",):
        d.update({"failed_bounds": list(r["failed_bounds"]), "undecided_bounds": list(r["undecided_bounds"]),
                  "excluded_only_by_coupled_sdp": r["excluded_only_by_coupled_sdp"],
                  "single_channel_margins": {k: fnum(x) for k, x in r["single_channel_margins"].items()},
                  "coupled_multichannel_margins": {k: fnum(x) for k, x in r["coupled_multichannel_margins"].items()},
                  "min_single_channel_margin": fnum(r["min_single_channel_margin"]),
                  "min_coupled_margin": fnum(r["min_coupled_margin"])})
    return d


# ---------------------------------------------------------------------------
# Exact c_hpsi / c_4psi wall from the certified bounds
# ---------------------------------------------------------------------------
def margin_parts(spec: dict, terms: dict, polys: dict, eps: Fraction):
    """Rational part R, log-2 coefficient alpha, log(1/eps) coefficient c1 of one certified margin."""
    R = sum((Fraction(c) * terms[t] for t, c in spec["terms"].items()), Fraction(0))
    alpha = Fraction(0)
    R += Fraction(spec["c0_const"])
    for name, scale in spec["c0_polys"].items():
        A_c, B_c = polys[name]
        a_val = sum((Fraction(c) * eps ** i for i, c in enumerate(A_c)), Fraction(0))
        b_val = sum((Fraction(c) * eps ** i for i, c in enumerate(B_c)), Fraction(0))
        R += Fraction(scale) * a_val
        alpha += Fraction(scale) * b_val
    return R, alpha, Fraction(spec["c1"])


def terms_from(v: dict) -> dict:
    q = {k: Fraction(str(mstr(v[k], 45))) if not isinstance(v[k], Fraction) else v[k] for k in KEYS9}
    return {"g2": q["g_2"], "abs_f2": abs(q["f_2"]), "abs_beta": abs(q["beta"]), "beta2": q["beta"] ** 2,
            "c_hh": q["c_hh"], "abs_beta_g3": abs(q["beta"] * q["g_3"]), "abs_c_R2F2": abs(q["c_R2F2"]),
            "abs_g3": abs(q["g_3"]), "c_4psi": q["c_4psi"], "abs_c_hpsi": abs(q["c_hpsi"])}


def margin_value(R, alpha, c1, eps: Fraction):
    L = mp.log(mp.mpf(eps.denominator) / eps.numerator)
    return mp.mpf(R.numerator) / R.denominator + (mp.mpf(alpha.numerator) / alpha.denominator) * mp.log(2) \
        + (mp.mpf(c1.numerator) / c1.denominator) * L


def wall(bounds: dict, vals: dict) -> dict:
    spec5 = bounds["coupled_multichannel"]["rn_wgc_5x5"]["margin"]
    polys = {k: (v["A"], v["B_log2"]) for k, v in bounds["pole_constants"].items()}
    k_c4 = Fraction(spec5["terms"]["c_4psi"])
    k_ch = Fraction(spec5["terms"]["abs_c_hpsi"])
    slope = -k_c4 / k_ch
    others = {k: [t for t in s["terms"]] for k, s in bounds["single_channel"].items()}
    others.update({k: [t for t in s["margin"]["terms"]] for k, s in bounds["coupled_multichannel"].items()
                   if k != "rn_wgc_5x5"})
    exclusive = not any(("c_4psi" in t or "abs_c_hpsi" in t) for t in others.values())
    tv = terms_from(vals)
    t0 = dict(tv)
    t0["abs_c_hpsi"] = Fraction(0)
    R, al, c1 = margin_parts(spec5, t0, polys, EPS)
    base = margin_value(R, al, c1, EPS)  # margin at c_hpsi = 0, the extracted c_4psi
    chpsi_max = base / (-mp.mpf(k_ch.numerator) / k_ch.denominator)
    t1 = dict(tv)
    t1["c_4psi"] = Fraction(0)
    R1, al1, _ = margin_parts(spec5, t1, polys, EPS)
    base1 = margin_value(R1, al1, c1, EPS)  # margin without the c_4psi term, extracted c_hpsi
    c4_min = -base1 / (mp.mpf(k_c4.numerator) / k_c4.denominator)
    full = margin_value(*margin_parts(spec5, tv, polys, EPS), EPS)
    return {"slope_exact": f"{slope.numerator}/{slope.denominator}", "slope_is_780": slope == 780,
            "coef_c_4psi": str(k_c4), "coef_abs_c_hpsi": str(k_ch), "c1": str(c1),
            "only_rn_wgc_5x5_contains_c_4psi_or_c_hpsi": exclusive,
            "c_hpsi_max_at_extracted_c_4psi": mstr(chpsi_max, 30), "c_4psi_min_at_extracted_c_hpsi": mstr(c4_min, 30),
            "rn_wgc_5x5_margin_at_extracted_point": mstr(full, 30), "_chpsi_max": chpsi_max, "_c4_min": c4_min}


def log_dominance(bounds: dict, vals: dict) -> dict:
    polys = {k: (v["A"], v["B_log2"]) for k, v in bounds["pole_constants"].items()}
    tv = terms_from(vals)
    L = mp.log(mp.mpf(EPS.denominator) / EPS.numerator)
    out = {}
    specs = {k: s for k, s in bounds["single_channel"].items()}
    specs.update({"W26_1R_witness_" + k: s["margin"] for k, s in bounds["coupled_multichannel"].items()})
    for k, s in specs.items():
        R, al, c1 = margin_parts(s, tv, polys, EPS)
        lt = (mp.mpf(c1.numerator) / c1.denominator) * L
        rest = mp.mpf(R.numerator) / R.denominator + (mp.mpf(al.numerator) / al.denominator) * mp.log(2)
        out[k] = {"c1_log_term": fnum(lt), "remainder": fnum(rest), "margin": fnum(lt + rest),
                  "log_share": fnum(abs(lt) / (abs(lt) + abs(rest)))}
    return out


# ---------------------------------------------------------------------------
# SM48 dimension-6 proton-decay enumeration
# ---------------------------------------------------------------------------
def sm48_fields():
    """Left-handed Weyl fields of one family: (name, SU(3) dim (+3 / -3 / 1), SU(2) dim, Y, B, L)."""
    F = Fraction
    fam = [("Q", 3, 2, F(1, 6), F(1, 3), F(0)), ("u^c", -3, 1, F(-2, 3), F(-1, 3), F(0)),
           ("d^c", -3, 1, F(1, 3), F(-1, 3), F(0)), ("L", 1, 2, F(-1, 2), F(0), F(1)),
           ("e^c", 1, 1, F(1), F(0), F(-1)), ("nu^c", 1, 1, F(0), F(0), F(-1))]
    return fam


def proton_decay() -> dict:
    F = Fraction
    fam = sm48_fields()
    comps = []  # every Weyl component: (family, field, colour index, isospin index)
    for g in range(3):
        for name, c3, c2, y, b, l in fam:
            for ci in range(abs(c3)):
                for ii in range(c2):
                    comps.append({"family": g, "field": name, "c3": c3, "c2": c2, "Y": y, "B": b, "L": l,
                                  "T3": (F(1, 2) - ii) if c2 == 2 else F(0)})
    n_weyl = len(comps)
    tr = lambda f: sum((f(c) for c in comps), F(0))  # noqa: E731
    # per Weyl component: SU(3)^2 Y weight T(3)/3 = 1/6, SU(2)^2 Y weight T(2)/2 = 1/4, SU(3)^3 weight +-1/3
    anomalies = {
        "sum_Y": tr(lambda c: c["Y"]), "sum_Y3": tr(lambda c: c["Y"] ** 3),
        "SU3sq_Y": sum((F(1, 6) * c["Y"] for c in comps if c["c3"] != 1), F(0)),
        "SU2sq_Y": sum((F(1, 4) * c["Y"] for c in comps if c["c2"] == 2), F(0)),
        "SU3_cubed_net": sum((F(1 if c["c3"] == 3 else -1, 3) for c in comps if c["c3"] != 1), F(0)),
        "SU2_doublets_per_family_even": sum(abs(c3) for _n, c3, c2, *_ in fam if c2 == 2) % 2 == 0,
        "sum_B_minus_L_cubed": tr(lambda c: (c["B"] - c["L"]) ** 3), "sum_B_minus_L": tr(lambda c: c["B"] - c["L"]),
    }
    # family-diagonal component monomials with an epsilon colour contraction (the W45 counting convention)
    qqql_1 = 2 ** 3 * 2  # one Q per colour (isospin 2 each) times the L isospin
    uude_1 = 3  # the colour carried by d^c; the two u^c take the other two
    counts = {"QQQL_family_diagonal_monomials": 3 * qqql_1, "uude_family_diagonal_monomials": 3 * uude_1}
    c_w = F(4 + 3 * n_weyl + 12 * 12, 120)
    ops = {
        "QQQL": [("Q", 3, 2), ("Q", 3, 2), ("Q", 3, 2), ("L", 1, 2)],
        "u^c u^c d^c e^c": [("u^c", -3, 1), ("u^c", -3, 1), ("d^c", -3, 1), ("e^c", 1, 1)],
    }
    fd = {f[0]: f for f in fam}
    op_rows = {}
    for nm, flds in ops.items():
        y = sum((fd[f][3] for f, *_ in flds), F(0))
        b = sum((fd[f][4] for f, *_ in flds), F(0))
        l = sum((fd[f][5] for f, *_ in flds), F(0))
        trip = sum(1 for f, c3, _ in flds if c3 == 3)
        atrip = sum(1 for f, c3, _ in flds if c3 == -3)
        su3_singlet = (trip - atrip) % 3 == 0 and (trip + atrip) in (0, 3)
        dbl = sum(1 for f, _, c2 in flds if c2 == 2)
        su2_singlet = dbl % 2 == 0
        op_rows[nm] = {"Y": str(y), "B": str(b), "L": str(l), "gauge_singlet": bool(y == 0 and su3_singlet and su2_singlet),
                       "violates_B_and_L": bool(b != 0 and l != 0), "mass_dimension": 6}
    # four-fermion structures of the W45 amplitude: graviton exchange and the c_4psi contact couple
    # conserved currents psibar_a psi_a, so every channel is an annihilation a abar -> b bbar or an elastic
    # a b -> a b (W45 channels psipsi_pm, psipsi_pp, gg/hh -> psi psibar).  B and L are additive and flip sign
    # under conjugation; the charges are summed state by state.
    def charge(state, q):
        return sum(((comps[i][q] if sgn > 0 else -comps[i][q]) for i, sgn in state), F(0))
    max_dB = F(0)
    max_dL = F(0)
    n_struct = 0
    for a, b in itertools.product(range(n_weyl), repeat=2):
        for st_in, st_out in (([(a, 1), (a, -1)], [(b, 1), (b, -1)]), ([(a, 1), (b, 1)], [(a, 1), (b, 1)])):
            max_dB = max(max_dB, abs(charge(st_out, "B") - charge(st_in, "B")))
            max_dL = max(max_dL, abs(charge(st_out, "L") - charge(st_in, "L")))
            n_struct += 1
    w45 = W45_SM48["sm48_chiral"]["proton_decay_dim6_audit"]
    return {"n_weyl": n_weyl, "c_W": str(c_w), "c_W_is_73_30": c_w == F(73, 30),
            "anomalies": {k: (str(v) if isinstance(v, Fraction) else v) for k, v in anomalies.items()},
            "anomalies_vanish": all(v == 0 for k, v in anomalies.items() if isinstance(v, Fraction)),
            "operators": op_rows, "w45_amplitude_four_fermion_structures": n_struct, "monomial_counts": counts,
            "monomial_counts_match_w45": counts == {"QQQL_family_diagonal_monomials": w45["QQQL_monomials"],
                                                    "uude_family_diagonal_monomials": w45["uude_monomials"]},
            "max_abs_delta_B": str(max_dB), "max_abs_delta_L": str(max_dL),
            "dim6_proton_decay_overlap_zero": bool(max_dB == 0 and max_dL == 0
                                                   and all(r["violates_B_and_L"] for r in op_rows.values())),
            "w45_committed": {"QQQL_monomials": w45["QQQL_monomials"], "uude_monomials": w45["uude_monomials"],
                              "smatrix_dim6_QQQL_projection": w45["smatrix_dim6_QQQL_projection"],
                              "smatrix_dim6_uude_projection": w45["smatrix_dim6_uude_projection"]},
            "note": "W45 sets smatrix_dim6_*_projection to the literal 0 and chiral_selection_ok = True "
                    "(sm48_chiral_content.py:125, :177-178); the audit derives the zero from B and L conservation."}


# ---------------------------------------------------------------------------
# W45 P3 flag logic (p3_live_w261r2_scoring.py:600-720) applied to recomputed inputs
# ---------------------------------------------------------------------------
def w45_p3_flags(per_mech: dict, boundary_ok: bool, neg_ok: bool) -> dict:
    flags = {"P3.direct_taylor_extraction_verified": all(m["taylor_faithful_extraction"] for m in per_mech.values()),
             "P3.live_w261r2_all_4_sectors_scored": all(m["admissible_all_sectors_both_c_hh_modes"] for m in per_mech.values()),
             "P3.exclusion_boundary_c_hpsi_c_4psi_MUV_mapped": bool(boundary_ok),
             "P3.negative_controls_rejected": bool(neg_ok)}
    return flags


def admissible_all(live: dict, a2d_ok: bool, rungs: list, mode_m: str) -> dict:
    def g(k):
        return live[k]
    sd, sp = g("Lambda_SMG|strict|dimensionless_M"), g("Lambda_SMG|strict|physical_GeV")
    md, mph = g(f"Lambda_SMG|{mode_m}|dimensionless_M"), g(f"Lambda_SMG|{mode_m}|physical_GeV")

    def udiff(a, b):
        ks = list(a["single_channel_margins"])
        kc = list(a["coupled_multichannel_margins"])
        return max([abs(a["single_channel_margins"][k] - b["single_channel_margins"][k]) for k in ks]
                   + [abs(a["coupled_multichannel_margins"][k] - b["coupled_multichannel_margins"][k]) for k in kc])
    rung_ok = all((g(f"{lab}|strict|dimensionless_M")["status"] == "ADMISSIBLE") if expect
                  else (g(f"{lab}|strict|dimensionless_M")["status"] == "FAIL_CLOSED_INVALID") for lab, _, expect in rungs)
    w5 = "W26_1R_witness_rn_wgc_5x5"
    parts = {"four_primary_admissible": all(x["status"] == "ADMISSIBLE" for x in (sd, sp, md, mph)),
             "unit_diff_strict_lt_1e-9": udiff(sd, sp) < 1e-9, "unit_diff_matched_lt_1e-9": udiff(md, mph) < 1e-9,
             "rungs_ok": rung_ok, "a2d_ok": a2d_ok,
             "strict_5x5_positive": sd["coupled_multichannel_margins"][w5] > 0.0,
             "matched_5x5_strictly_above_strict": md["coupled_multichannel_margins"][w5] > sd["coupled_multichannel_margins"][w5]}
    return {"parts": parts, "value": all(parts.values()),
            "unit_diff_strict": fnum(udiff(sd, sp)), "unit_diff_matched": fnum(udiff(md, mph))}


# ---------------------------------------------------------------------------
def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(RESULTS / "p3_taylor_gate_audit.json"))
    ap.add_argument("--quick", action="store_true", help="one contour radius, 48-node panels only")
    args = ap.parse_args()
    mp.mp.dps = DPS
    gate = G.load()
    bounds_doc = load_json(BOUNDS_PATH)
    doc = {"schema_version": "w46_p3_taylor_gate_audit_v1", "dps": DPS, "contour_nodes": N_CONTOUR,
           "contour_radii": list(RADII), "gate_pins": G.verify()["all_ok"]}

    # ---- S_UV check: integral representation vs power series --------------------------------------
    pts = [mp.mpc("0.03", "0.01"), mp.mpc("-0.04", "0.02"), mp.mpc("0.05", "0")]
    doc["S_uv_integral_vs_series_max_rel"] = fnum(max(abs(S_uv(w) - S_uv_series(w)) / abs(S_uv_series(w)) for w in pts))

    # ---- extraction -------------------------------------------------------------------------------
    ext_all = {}
    for name in MECHS:
        kind = A.MECH[name]["kind"]
        mom_ad = moments_adaptive(kind, (2, 3, 5, 6))
        rows = {}
        models = {n: Model(name, n) for n in ((48,) if args.quick else (48, 64))}
        mom_gl = {n: {"norm": mp.fsum(m.wts), **{k: mp.fsum(w * u ** (-k) for u, w in zip(m.nodes, m.wts))
                                                  for k in (2, 3, 5, 6)}} for n, m in models.items()}
        mom_w45 = w45_rule_moments(kind, (2, 3, 5, 6))
        ref = closed_forms(models[48], mom_ad)
        w45rule = closed_forms(models[48], mom_w45)
        cz = {}
        im = {}
        radii = RADII[:1] if args.quick else RADII
        for r in radii:
            cz[r], im[r] = extract(models[48], r)
        if not args.quick:
            cz["0.05@64"], im["0.05@64"] = extract(models[64], "0.05")
        w45_dec = W45_P3["extractions"][name]["extracted_exact_decimal_20d"]
        w45_flt = W45_P3["extractions"][name]["extracted_dimensionless"]
        claimed = W45_P3["extractions"][name]["max_cauchy_rel_err"]
        keys = list(KEYS9[:7]) + ["c_hh_strict", "c_4psi"] + list(EXTRA)
        keys = [k for k in dict.fromkeys(keys) if k != "c_hh"]
        for k in keys:
            vals = {r: cz[r][k] for r in cz}
            spread = max(abs(vals[a] - vals[b]) for a in vals for b in vals) if len(vals) > 1 else mp.mpf(0)
            dev_cf = max(abs(v - ref[k]) for v in vals.values())
            w45v = mp.mpf(w45_dec[k])
            scale = abs(ref[k])
            rd = (abs(w45v - ref[k]) / scale) if scale > 0 else abs(w45v)
            rows[k] = {"audit_reference_closed_form": mstr(ref[k], 50),
                       "audit_cauchy": {r: mstr(v, 50) for r, v in vals.items()},
                       "cauchy_spread_abs": fnum(spread), "cauchy_vs_closed_form_abs": fnum(dev_cf),
                       "max_imag_part_abs": fnum(max(abs(im[r][k]) for r in im) if k in im[next(iter(im))] else 0),
                       "w45_decimal_20d": w45_dec[k], "w45_float": w45_flt[k],
                       "w45_rel_dev_vs_reference": fnum(rd),
                       "w45_rule_rebuild": mstr(w45rule[k], 30),
                       "w45_vs_w45_rule_rebuild_rel": fnum((abs(w45v - w45rule[k]) / abs(w45rule[k])) if w45rule[k] != 0
                                                           else abs(w45v)),
                       "is_zero": bool(ref[k] == 0)}
        a2d_vals = {k: ref[k] for k in EXTRA}
        a2d_ok = bool(a2d_vals["g0_R4"] > 0 and a2d_vals["g2_D4R4"] > 0 and a2d_vals["g3_D6R4"] > 0
                      and a2d_vals["g2_D4R4"] / a2d_vals["g0_R4"] < 1 and a2d_vals["g3_D6R4"] / a2d_vals["g0_R4"] < 1)
        xchk = float_crosscheck(name, {k: ref[k] for k in ("g_2", "f_2", "g_3", "beta", "c_hpsi", "c_R2F2", "c_4psi")})
        max_cauchy = max(fnum(abs(cz[RADII[0]][k] - ref[k]) / abs(ref[k]) if ref[k] != 0 else abs(cz[RADII[0]][k]))
                         for k in keys)
        ext_all[name] = {"ref": ref, "a2d_ok": a2d_ok, "max_cauchy": max_cauchy, "xchk": xchk}
        doc.setdefault("extraction", {})[name] = {
            "rows": rows,
            "weight_moments": {"adaptive": {str(k): mstr(v, 50) for k, v in mom_ad.items()},
                               "gl_panels": {str(n): {str(k): mstr(v, 50) for k, v in m.items()} for n, m in mom_gl.items()},
                               "w45_rule": {str(k): mstr(v, 50) for k, v in mom_w45.items()},
                               "gl_vs_adaptive_max_abs": fnum(max(abs(mom_gl[n][k] - mom_ad[k]) for n in mom_gl
                                                                  for k in mom_ad)),
                               "w45_rule_vs_adaptive_rel": {str(k): fnum(abs(mom_w45[k] - mom_ad[k]) / abs(mom_ad[k]))
                                                            for k in mom_ad}},
            "a2d": {"g0_R4": mstr(a2d_vals["g0_R4"], 30), "g2_D4R4": mstr(a2d_vals["g2_D4R4"], 30),
                    "g3_D6R4": mstr(a2d_vals["g3_D6R4"], 30),
                    "ratio_g2_over_g0": fnum(a2d_vals["g2_D4R4"] / a2d_vals["g0_R4"]),
                    "ratio_g3_over_g0": fnum(a2d_vals["g3_D6R4"] / a2d_vals["g0_R4"]), "a2d_pass": a2d_ok},
            "float64_crosscheck_own_amplitude": xchk,
            "max_cauchy_vs_closed_form_rel": max_cauchy,
            "w45_claimed_max_cauchy_rel_err": claimed,
            "max_w45_rel_dev_vs_reference": max(r["w45_rel_dev_vs_reference"] for r in rows.values()),
            "max_w45_rel_dev_vs_w45_rule_rebuild": max(r["w45_vs_w45_rule_rebuild_rel"] for r in rows.values()),
        }

    # ---- slot dimensions and faithfulness -----------------------------------------------------------
    doc["slot_dimensions_measured"] = probe_slot_dimensions(gate)
    amp_dim = {  # (Taylor order in s of the amplitude piece the input is read from, source)
        # line ranges refer to the W45 file p3_live_w261r2_scoring.py at the audited commit
        "g_2": (2, "s^2 coefficient of the subtracted forward gamma-gamma amplitude (p3:187-191)"),
        "f_2": (2, "s^2 coefficient of the forward helicity-flip gamma-gamma amplitude (p3:193-197)"),
        "c_4psi": (2, "s^2 coefficient of the subtracted forward psi-psi amplitude (p3:199-203)"),
        "c_hh|strict": (2, "s^2 coefficient of the subtracted forward hh amplitude, exactly 0 (p3:235-238)"),
        "c_hh|matched": (4, "s^4 (R^4) coefficient g_0 of the subtracted forward hh amplitude (p3:239, fed at p3:383)"),
        "c_hpsi": (4, "constant term of f_uv in the h-psi amplitude s^(3/2) |u|^(5/2) f, degree 4 (p3:221-224)"),
        "c_R2F2": (4, "s^4 coefficient of hh -> gamma-gamma (p3:227-232)"),
    }
    faith = {}
    for k, (order, src) in amp_dim.items():
        slot = SLOT_EXP[k.split("|")[0]]
        amp = (2 * order - 2, 2)  # coefficient of s^order in (1/M_P^2) sum_k c_k s^k / M^(2k - 2)
        faith[k] = {"source": src, "amplitude_coefficient_dimension": f"M^-{amp[0]} M_P^-{amp[1]}",
                    "slot_dimension": f"M^-{slot[0]} M_P^-{slot[1]}", "faithful": amp == slot}
    faith["g_3"] = {"source": "16 x s^3 coefficient of hh(++) -> hh(+-) at t = u = -s/2 (p3:213-218)",
                    "slot_dimension": "M^-4", "faithful": True,
                    "note": "same hat convention (M = M_P = 1) on both sides; W45 and the gate divide by M^4"}
    faith["beta"] = {"source": "-1/4 x residue of the 1/s pole of the stripped h-gamma amplitude (p3:205-210)",
                     "slot_dimension": "M^-2", "faithful": True, "note": "same hat convention on both sides"}
    faith["c_R2"] = {"source": "declared 0 (p3:259 and p3:273), not an amplitude coefficient",
                     "slot_dimension": "dimensionless",
                     "faithful": True, "note": "a zero input; not a phantom nonzero input"}
    doc["dimensional_faithfulness"] = faith
    nonfaithful = sorted(k for k, v in faith.items() if not v["faithful"])

    # ---- live scoring ---------------------------------------------------------------------------
    lam_w45 = float(W45_P2["exact_species_ceilings_primary"]["full_SM48_cW_73_30"]["lambda_sp_GeV"])
    rungs = [("Lambda_SMG", fmt15(float(M_SMG)), True), ("1e16_GeV", fmt15(1e16), True), ("1e17_GeV", fmt15(1e17), True),
             ("Lambda_sp_exact_SM48", fmt15(lam_w45), True), ("M_P", fmt15(float(M_P)), False)]
    live = {}
    status_mismatch = []
    margin_dev = 0.0
    per_mech_f = {"F1": {}, "F2": {}}
    for name in MECHS:
        ref = ext_all[name]["ref"]
        vals_mp = {k: ref[k] for k in KEYS9 if k != "c_hh"}
        vals_mp["c_hh"] = mp.mpf(0)
        w45f = dict(W45_P3["extractions"][name]["extracted_dimensionless"])
        vals_w45 = {k: w45f[k] for k in KEYS9 if k != "c_hh"}
        vals_w45["c_hh"] = 0.0
        modes_mp = {"strict": mp.mpf(0), "matched": ref["g0_R4"], "repaired": mp.mpf(0)}
        modes_w45 = {"strict": 0.0, "matched": w45f["g0_R4"], "repaired": 0.0}
        lv_mp = live_block(gate, vals_mp, modes_mp, rungs, "mp40")
        lv_w45 = live_block(gate, vals_w45, modes_w45, rungs, "w45")
        live[name] = {"audit_inputs": lv_mp, "w45_inputs_replay": lv_w45}
        # comparison with the W45 committed record
        w45l = W45_P3["live_w261r2_scores"][name]
        pairs = {"Lambda_SMG|strict|dimensionless_M": w45l["primary_strict_c_hh_0_dimensionless_M"],
                 "Lambda_SMG|strict|physical_GeV": w45l["primary_strict_c_hh_0_physical_GeV"],
                 "Lambda_SMG|matched|dimensionless_M": w45l["primary_matched_R4_c_hh_dimensionless_M"],
                 "Lambda_SMG|matched|physical_GeV": w45l["primary_matched_R4_c_hh_physical_GeV"]}
        for row in w45l["multiscale_5rung_scores"]:
            pairs[f"{row['rung']}|strict|dimensionless_M"] = row
        for key, w in pairs.items():
            for src, lv in (("audit_inputs", lv_mp), ("w45_inputs_replay", lv_w45)):
                if lv[key]["status"] != w["status"]:
                    status_mismatch.append({"mech": name, "point": key, "source": src, "audit": lv[key]["status"],
                                            "w45": w["status"]})
                if w.get("min_coupled_margin") is not None and lv[key]["status"] != "FAIL_CLOSED_INVALID":
                    margin_dev = max(margin_dev, abs(lv[key]["min_coupled_margin"] - w["min_coupled_margin"])
                                     / abs(w["min_coupled_margin"]),
                                     abs(lv[key]["min_single_channel_margin"] - w["min_single_channel_margin"])
                                     / abs(w["min_single_channel_margin"]))
        a2d_ok = ext_all[name]["a2d_ok"]
        taylor_ok = bool(ext_all[name]["max_cauchy"] < 1e-10 and ext_all[name]["xchk"]["max_rel_err"] < 1e-4 and a2d_ok)
        for fset, mode in (("F1", "matched"), ("F2", "repaired")):
            adm = admissible_all(lv_mp, a2d_ok, rungs, mode)
            per_mech_f[fset][name] = {"taylor_faithful_extraction": taylor_ok,
                                      "admissible_all_sectors_both_c_hh_modes": adm["value"], "parts": adm["parts"],
                                      "unit_diff_strict": adm["unit_diff_strict"], "unit_diff_matched": adm["unit_diff_matched"]}
    doc["live"] = live
    doc["live_status_mismatches_vs_w45"] = status_mismatch
    doc["live_max_rel_margin_dev_vs_w45"] = fnum(margin_dev)
    sector_names = sorted(set(live[MECHS[0]]["audit_inputs"]["Lambda_SMG|strict|dimensionless_M"]["single_channel_margins"])
                          | set(live[MECHS[0]]["audit_inputs"]["Lambda_SMG|strict|dimensionless_M"]["coupled_multichannel_margins"]))
    doc["gate_sectors_scored"] = {"bounds": sector_names,
                                  "has_A5": any(s.startswith("A5_") for s in sector_names),
                                  "has_A1c": any(s.startswith("A1c_") for s in sector_names),
                                  "has_A2d": any("A2d" in s for s in sector_names),
                                  "has_A3g": any("A3g" in s for s in sector_names)}

    # ---- wall ---------------------------------------------------------------------------------
    walls = {}
    wall_dev = 0.0
    live_wall = {}
    for name in MECHS:
        ref = ext_all[name]["ref"]
        v = {k: ref[k] for k in KEYS9 if k != "c_hh"}
        v["c_hh"] = mp.mpf(0)
        wl = wall(bounds_doc, v)
        bw = W45_P3["exclusion_boundaries"]
        short = "mech_b" if name.startswith("mech_b") else "mech_c"
        w_ch = bw[f"{short}_c_hpsi_max_at_phys_c4psi"]["c_hpsi_max"]
        w_c4 = bw[f"{short}_c_4psi_min_at_phys_chpsi"]["c_4psi_min"]
        d1 = float(abs(wl["_chpsi_max"] - w_ch) / abs(w_ch))
        d2 = float(abs(wl["_c4_min"] - w_c4) / abs(w_c4))
        wall_dev = max(wall_dev, d1, d2)
        # live confirmation on both sides of both walls
        chk = {}
        for lab, over in (("c_hpsi_below", {"c_hpsi": wl["_chpsi_max"] * (1 - mp.mpf("1e-9"))}),
                          ("c_hpsi_above", {"c_hpsi": wl["_chpsi_max"] * (1 + mp.mpf("1e-9"))}),
                          ("c_4psi_above", {"c_4psi": wl["_c4_min"] * (1 - mp.mpf("1e-9"))}),
                          ("c_4psi_below", {"c_4psi": wl["_c4_min"] * (1 + mp.mpf("1e-9"))})):
            vv = dict(v)
            vv.update(over)
            r = gate.evaluate_uv_vacuum(params_from(vv, fmt15(float(M_SMG)), "dimensionless_M", fmt="mp40"))
            chk[lab] = {"status": r["status"], "failed_bounds": list(r.get("failed_bounds", []))}
        live_ok = (chk["c_hpsi_below"]["status"] == "ADMISSIBLE" and chk["c_4psi_above"]["status"] == "ADMISSIBLE"
                   and chk["c_hpsi_above"]["status"] == "REJECT_COUPLED_SDP"
                   and chk["c_4psi_below"]["status"] == "REJECT_COUPLED_SDP"
                   and chk["c_hpsi_above"]["failed_bounds"] == ["W26_1R_witness_rn_wgc_5x5"]
                   and chk["c_4psi_below"]["failed_bounds"] == ["W26_1R_witness_rn_wgc_5x5"])
        live_wall[name] = live_ok
        walls[name] = {k: x for k, x in wl.items() if not k.startswith("_")}
        walls[name].update({"w45_c_hpsi_max": w_ch, "w45_c_4psi_min": w_c4, "rel_dev_c_hpsi_max": fnum(d1),
                            "rel_dev_c_4psi_min": fnum(d2), "live_both_sides": chk, "live_confirms": live_ok,
                            "w45_bisection_slope": bw[f"slope_dchpsi_dc4psi_{short}"]})
    doc["wall"] = walls
    half = M_P / 2
    r_below = gate.evaluate_uv_vacuum(params_from({**{k: ext_all[MECHS[0]]["ref"][k] for k in KEYS9 if k != "c_hh"},
                                                   "c_hh": mp.mpf(0)}, str(half.numerator - 1), "dimensionless_M", fmt="mp40"))
    r_at = gate.evaluate_uv_vacuum(params_from({**{k: ext_all[MECHS[0]]["ref"][k] for k in KEYS9 if k != "c_hh"},
                                                "c_hh": mp.mpf(0)}, str(half.numerator), "dimensionless_M", fmt="mp40"))
    doc["weak_coupling_wall"] = {"M_P_over_2_GeV": str(half.numerator), "status_1_GeV_below": r_below["status"],
                                 "status_at": r_at["status"], "validation_errors_at": list(r_at["validation_errors"])}

    # ---- negative controls ----------------------------------------------------------------------
    refb = ext_all[MECHS[0]]["ref"]
    vb = {k: refb[k] for k in KEYS9 if k != "c_hh"}
    vb["c_hh"] = mp.mpf(0)
    m_smg = fmt15(float(M_SMG))
    controls = {}

    def run(label, over=None, m=m_smg, raw=None, expect=None, extra=None):
        if raw is not None:
            p = raw
        else:
            vv = dict(vb)
            vv.update(over or {})
            p = params_from(vv, m, "dimensionless_M", fmt="mp40")
        r = gate.evaluate_uv_vacuum(p)
        ok = (not r["admissible"]) and (expect is None or r["status"] == expect)
        if extra == "5x5_only":  # W45 requires excluded_only_by_coupled_sdp and the 5x5 witness among the failures
            ok = ok and r["excluded_only_by_coupled_sdp"] is True and "W26_1R_witness_rn_wgc_5x5" in r["failed_bounds"]
        if extra == "weak_coupling":
            ok = ok and any("weak_coupling_scope_violated" in e for e in r["validation_errors"])
        controls[label] = {"status": r["status"], "admissible": r["admissible"],
                           "failed_bounds": list(r.get("failed_bounds", [])),
                           "validation_errors": list(r.get("validation_errors", [])), "expected": expect, "ok": bool(ok)}

    run("w45_overlarge_c_hpsi_3e7", {"c_hpsi": mp.mpf("3e7")}, expect="REJECT_COUPLED_SDP", extra="5x5_only")
    run("w45_overnegative_c_4psi_neg4e4", {"c_4psi": mp.mpf("-4e4")}, expect="REJECT_COUPLED_SDP", extra="5x5_only")
    run("w45_negative_g2_neg1e6", {"g_2": mp.mpf("-1e6")}, expect="REJECT_SINGLE_CHANNEL")
    run("w45_planck_scale_M_P", m=fmt15(float(M_P)), expect="FAIL_CLOSED_INVALID", extra="weak_coupling")
    # the g_2 floor: the tightest single-channel g_2 bound at the extracted point
    polys = {k: (v["A"], v["B_log2"]) for k, v in bounds_doc["pole_constants"].items()}
    floors = []
    for k, s in bounds_doc["single_channel"].items():
        if "g2" in s["terms"]:
            tv = terms_from(vb)
            tv["g2"] = Fraction(0)
            R, al, c1 = margin_parts(s, tv, polys, EPS)
            floors.append((-margin_value(R, al, c1, EPS) / mp.mpf(Fraction(s["terms"]["g2"]).numerator), k))
    g2_floor, g2_floor_bound = max(floors)
    run("audit_g2_just_below_floor", {"g_2": g2_floor * (1 + mp.mpf("1e-9")) if g2_floor > 0 else g2_floor - mp.mpf("1e-6")},
        expect="REJECT_SINGLE_CHANNEL")
    run("audit_at_weak_coupling_guard", m=str(half.numerator), expect="FAIL_CLOSED_INVALID")
    base_raw = params_from(vb, m_smg, "dimensionless_M", fmt="mp40")
    bad = dict(base_raw)
    bad["c_hpsi"] = "nan"
    run("audit_malformed_nan_c_hpsi", raw=bad, expect="FAIL_CLOSED_INVALID")
    bad = dict(base_raw)
    del bad["g_2"]
    run("audit_malformed_missing_g_2", raw=bad, expect="FAIL_CLOSED_INVALID")
    bad = dict(base_raw)
    bad["units"] = "GeV"
    run("audit_malformed_units", raw=bad, expect="FAIL_CLOSED_INVALID")
    bad = dict(base_raw)
    bad["m_IR_over_M"] = "1/10"
    run("audit_m_IR_over_M_out_of_range", raw=bad, expect="FAIL_CLOSED_INVALID")
    bad = dict(base_raw)
    bad["c_X"] = "1"
    run("audit_unknown_key", raw=bad, expect="FAIL_CLOSED_INVALID")
    bad = dict(base_raw)
    bad["M_s"] = "-1e15"
    run("audit_negative_M_s", raw=bad, expect="FAIL_CLOSED_INVALID")
    doc["negative_controls"] = controls
    doc["g2_floor_at_extracted_point"] = {"g2_min": mstr(g2_floor, 20), "binding_bound": g2_floor_bound}
    doc["log_dominance_at_mech_b_point"] = log_dominance(bounds_doc, vb)
    neg_all = all(c["ok"] for c in controls.values())
    w45_neg_ok = all(controls[k]["ok"] for k in controls if k.startswith("w45_"))

    # ---- W45 P3 flags under F1 and F2 ----------------------------------------------------------
    boundary_ok = bool(all(walls[n]["slope_is_780"] for n in MECHS) and all(live_wall.values())
                       and r_below["status"] == "ADMISSIBLE" and r_at["status"] == "FAIL_CLOSED_INVALID")
    doc["w45_p3_flags"] = {f: w45_p3_flags(per_mech_f[f], boundary_ok, w45_neg_ok) for f in ("F1", "F2")}
    doc["w45_p3_per_mechanism"] = per_mech_f
    doc["w45_p3_flags_committed"] = W45_P3["gate_flags"]
    doc["proton_decay"] = proton_decay()

    # ---- trigger components -------------------------------------------------------------------
    cpl_dev = []
    for name in MECHS:
        for k, r in doc["extraction"][name]["rows"].items():
            if k in ("g0_R4", "g2_D4R4", "g3_D6R4", "c_hh_strict") or k in KEYS9:
                bad_ = (abs(mp.mpf(r["w45_decimal_20d"])) > mp.mpf("1e-30")) if r["is_zero"] else (r["w45_rel_dev_vs_reference"] > 1e-10)
                if bad_:
                    cpl_dev.append({"mech": name, "coupling": k, "rel_dev": r["w45_rel_dev_vs_reference"]})
    taylor_gate = bool(cpl_dev or status_mismatch or not all(walls[n]["slope_is_780"] for n in MECHS)
                       or wall_dev > 1e-6 or not neg_all)
    acc = []
    for name in MECHS:
        claimed = doc["extraction"][name]["w45_claimed_max_cauchy_rel_err"]
        for k, r in doc["extraction"][name]["rows"].items():
            if not r["is_zero"] and r["w45_rel_dev_vs_reference"] > max(10 * claimed, 1e-19):
                acc.append({"mech": name, "quantity": k, "rel_dev": r["w45_rel_dev_vs_reference"],
                            "w45_claimed": claimed})
    doc["trigger_components"] = {
        "A.taylor_or_gate_mismatch": taylor_gate,
        "A.taylor_or_gate_mismatch.parts": {"coupling_deviations_over_1e-10": cpl_dev, "status_mismatches": len(status_mismatch),
                                            "slope_exact_780": all(walls[n]["slope_is_780"] for n in MECHS),
                                            "wall_max_rel_dev": fnum(wall_dev), "negative_controls_all_rejected": neg_all},
        "A.dimensional_faithfulness": bool(nonfaithful),
        "A.dimensional_faithfulness.nonfaithful_inputs": nonfaithful,
        "A.accuracy_claim_overstated.p3_evidence": acc,
        "w45_p3_flags_F1_equal_committed": doc["w45_p3_flags"]["F1"] == W45_P3["gate_flags"],
        "w45_p3_flags_F2_equal_committed": doc["w45_p3_flags"]["F2"] == W45_P3["gate_flags"],
        "proton_decay_dim6_zero": doc["proton_decay"]["dim6_proton_decay_overlap_zero"],
    }
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(doc, indent=1, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps(doc["trigger_components"], indent=1, sort_keys=True))
    print(json.dumps(doc["w45_p3_flags"], sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
