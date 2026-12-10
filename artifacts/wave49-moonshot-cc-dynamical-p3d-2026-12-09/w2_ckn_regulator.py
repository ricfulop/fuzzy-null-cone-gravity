#!/usr/bin/env python3
"""W49 mechanism W2: non-local Type II_1 / Principal3D q-deformed mode-density (CKN) regulator of the vacuum energy.

Raw numbers only, on exactly the frozen grids of design_gate.json sections "w2", "constants",
"desi_planck_likelihood" and "result_schemas.w2".  No pass/fail flag and no timing is written; the frozen
reducer verdict.py (w2_metrics, w2_label) decides.

Physics (frozen; see the gate text):
  rho(kappa) = sum_i n_i int d^3k/(2 pi)^3 (1/2) sqrt(k^2 + m_i^2) w(x_i) = sum_i n_i k_c^4/(4 pi^2) G(mu_i),
  mu_i = m_i/k_c, k_c = kappa p_H^gamma H0, p_H = 8 pi^2 M_P^2/H0^2, with
      G_k(mu)     = int_0^inf x^2 sqrt(x^2 + mu^2) w(x) dx                 (argument k)
      G_omega(mu) = int_mu^inf E^2 sqrt(E^2 - mu^2) w(E) dE                (argument omega)
  T1  g-2 shift delta a_e (UNIV), T2 Casimir ratio at 100 nm (UNIV), T3 MICROSCOPE eta (GRAV),
  T4  Minkowski continuation of w/k_E^2 plus the live W43 / W26-1R2 gate on the W48 singlet benchmark,
  T5  self-consistent Friedmann closure on the monotone same-sign branch through each root, fitted to
      DESI DR2 + Planck (lane_common.DesiPlanck).

Accuracy scheme for G (all relative errors checked against mpmath in g_accuracy_check):
  mu < 1e-5                two-term small-mu series G(0) +/- (mu^2/2) M_1 (error ~ mu^4 ln mu)
  HARD                     closed forms (k: mu <= 3, then the convergent 1/mu^2 series; omega: elementary)
  omega GAMMA1/GAMMA2/GAUSS closed forms in modified Bessel functions (scaled kve, no cancellation)
  omega Q, mu >= 0.5       1/sinh E = 2 sum_n exp(-(2n+1)E) gives a K_4/K_2 series (geometric convergence)
  k Q/GAUSS/GAMMA1/GAMMA2  composite Gauss-Legendre in t (x = mu sinh t) for 1e-5 <= mu <= 1e3 tabulated
                           in ln mu with a cubic spline of ln G; mu > 1e3 large-mu series sum_j C(1/2,j) M_{2j+2} mu^(1-2j)
  omega Q, 1e-5 <= mu < 0.5 the same t-quadrature (E = mu cosh t), tabulated.

Interface (identical across the lane's modules):
  MECHANISM, RESULTS_NAME, parts(mode), run_part(part, mode, progress), assemble(part_results, mode),
  run(mode, progress); diagnostics(part_results) collects the report-only side numbers that the results
  schema has no slot for.
"""
from __future__ import annotations

import argparse
import functools
import importlib.util
import math
import sys
from pathlib import Path

sys.dont_write_bytecode = True

import numpy as np  # noqa: E402
from scipy import interpolate, optimize, special  # noqa: E402

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import lane_common as LC  # noqa: E402

MECHANISM = "w2"
RESULTS_NAME = "w2_ckn_regulator.json"
SCHEMA_VERSION = 1

GATE = LC.GATE
W2 = GATE["w2"]
CONST = LC.C
SHAPES = tuple(W2["shapes"])
ARGS = tuple(W2["arguments"])
GAMMAS = tuple(float(g) for g in W2["gamma_grid"])
DOFS = tuple(W2["dof_variants"])
TESTS = W2["tests"]

MP, RHO_L, H0, ALPHA, ME = LC.MP, LC.RHO_L, LC.H0_PLANCK, LC.ALPHA, LC.ME
GEV_PER_KMSMPC = CONST["GeV_per_km_s_Mpc"]
P_H = 8.0 * math.pi ** 2 * MP ** 2 / H0 ** 2          # identical expression to verdict.w2_metrics
LN_RHO_L = math.log(RHO_L)
LN_4PI2 = math.log(4.0 * math.pi ** 2)
LN10 = math.log(10.0)
HBARC = CONST["hbar_c_GeV_m"]
A_CASIMIR = TESTS["T2_casimir"]["separation_nm"] * 1e-9 / HBARC   # plate separation in GeV^-1

PROFILE_KEYS = ("class", "shape", "argument", "gamma", "dof", "n_grid_matched", "min_abs_log10_rho_ratio", "rows")
ROW_KEYS = ("kappa", "root", "k_c_GeV", "rho_GeV4", "T1_delta_a_e", "T2_casimir_ratio", "T3_eta", "T5")

# confined variant (gate text: dof_variants.confined)
CONFINED_REMOVE = ("gluons", "up", "down", "strange")
CONFINED_ADD = (("pi", 3, 0.13957), ("K", 4, 0.4937), ("eta", 1, 0.54786), ("eta_prime", 1, 0.95778))

INPUT_KEYS_PROFILE = ("desi_dr2_mean", "desi_dr2_cov")
INPUT_KEYS_COMMON = INPUT_KEYS_PROFILE + ("w48_m2", "w48_pillar_m2_py", "w48_cosmo_rge_py", "w47_results",
                                          "w43_gate_py", "w43_gate_bounds")


def _check_confined_text() -> None:
    text = W2["dof_variants"]["confined"]
    for name in CONFINED_REMOVE:
        if name not in text:
            raise RuntimeError(f"confined variant text no longer removes {name}")
    for name, n, m in CONFINED_ADD:
        if f"{name} ({n} dof, {m} GeV)" not in text:
            raise RuntimeError(f"confined variant text no longer adds {name} ({n} dof, {m} GeV)")


_check_confined_text()


# ---------------------------------------------------------------------------------------------------------
# field content
# ---------------------------------------------------------------------------------------------------------
def field_rows(dof: str) -> list:
    rows = [(str(r[0]), int(r[1]), float(r[2])) for r in W2["field_table"]]
    if dof == "confined":
        rows = [r for r in rows if r[0] not in CONFINED_REMOVE] + [(a, int(n), float(m)) for a, n, m in CONFINED_ADD]
    elif dof != "free":
        raise ValueError(dof)
    return rows


@functools.lru_cache(maxsize=None)
def spectrum(dof: str):
    """Signed real dof aggregated by mass (identical masses summed first, zero net dof dropped)."""
    agg: dict = {}
    for _, n, m in field_rows(dof):
        agg[m] = agg.get(m, 0) + n
    items = sorted((m, n) for m, n in agg.items() if n != 0)
    return np.array([float(n) for _, n in items]), np.array([m for m, _ in items])


# ---------------------------------------------------------------------------------------------------------
# shapes
# ---------------------------------------------------------------------------------------------------------
def w_real(shape: str, x):
    """w(x) for real x >= 0 (vectorised, no floating-point warnings)."""
    x = np.asarray(x, dtype=float)
    with np.errstate(over="ignore", under="ignore", divide="ignore", invalid="ignore"):
        if shape == "Q":
            out = np.ones_like(x)
            pos = x > 0
            xp = x[pos]
            out[pos] = 2.0 * xp * np.exp(-xp) / (-np.expm1(-2.0 * xp))
            return out
        if shape == "GAUSS":
            xc = np.minimum(x, 1e100)
            return np.exp(-xc * xc)
        if shape == "HARD":
            return np.where(x < 1.0, 1.0, 0.0)
        if shape == "GAMMA1":
            return np.exp(-x)
        if shape == "GAMMA2":
            return (1.0 + x) * np.exp(-x)
        if shape == "MASSIVE_PHOTON":       # control kernel K^2/(K^2 + lambda^2) with k_c = lambda
            xc = np.minimum(x, 1e100)
            return xc * xc / (1.0 + xc * xc)
    raise ValueError(shape)


def wm1_real(shape: str, x):
    """w(x) - 1 without cancellation for small x."""
    x = np.asarray(x, dtype=float)
    with np.errstate(over="ignore", under="ignore", divide="ignore", invalid="ignore"):
        if shape == "Q":
            out = np.empty_like(x)
            small = x < 1.0
            xs = x[small]
            term = xs ** 3 / 6.0
            acc = term.copy()
            for k in range(2, 14):                        # sinh x - x = sum_{k>=1} x^(2k+1)/(2k+1)!
                term = term * xs * xs / ((2 * k) * (2 * k + 1))
                acc = acc + term
            out[small] = -acc / (xs + acc)
            out[~small] = w_real("Q", x[~small]) - 1.0
            return out
        if shape == "GAUSS":
            xc = np.minimum(x, 1e100)
            return np.expm1(-xc * xc)
        if shape == "HARD":
            return np.where(x < 1.0, 0.0, -1.0)
        if shape == "GAMMA1":
            return np.expm1(-x)
        if shape == "GAMMA2":
            out = np.empty_like(x)
            small = x < 1.0
            xs = x[small]
            term = xs * xs / 2.0
            acc = term.copy()
            for k in range(3, 24):                        # e^x - 1 - x = sum_{k>=2} x^k/k!
                term = term * xs / k
                acc = acc + term
            out[small] = -np.exp(-xs) * acc
            out[~small] = w_real("GAMMA2", x[~small]) - 1.0
            return out
        if shape == "MASSIVE_PHOTON":
            xc = np.minimum(x, 1e100)
            return -1.0 / (1.0 + xc * xc)
    raise ValueError(shape)


def w_complex(shape: str, z):
    z = np.asarray(z, dtype=complex)
    with np.errstate(over="ignore", under="ignore", divide="ignore", invalid="ignore"):
        if shape == "Q":
            return z / np.sinh(z)
        if shape == "GAUSS":
            return np.exp(-z * z)
        if shape == "GAMMA1":
            return np.exp(-z)
        if shape == "GAMMA2":
            return (1.0 + z) * np.exp(-z)
    raise ValueError(shape)


def moment(shape: str, n: int) -> float:
    """M_n = int_0^inf x^n w(x) dx."""
    if shape == "Q":
        return 2.0 * (1.0 - 2.0 ** (-(n + 2))) * math.gamma(n + 2) * float(special.zeta(n + 2))
    if shape == "GAUSS":
        return 0.5 * math.gamma(0.5 * (n + 1))
    if shape == "HARD":
        return 1.0 / (n + 1)
    if shape == "GAMMA1":
        return math.gamma(n + 1)
    if shape == "GAMMA2":
        return math.gamma(n + 1) * (n + 2)
    raise ValueError(shape)


# ---------------------------------------------------------------------------------------------------------
# G(mu)
# ---------------------------------------------------------------------------------------------------------
MU_SMALL = 1.0e-5
MU_BIG_K = 1.0e3
MU_HARD_K = 3.0
MU_Q_OMEGA = 0.5
X_CUT = {"Q": 80.0, "GAUSS": 10.0, "GAMMA1": 80.0, "GAMMA2": 80.0}
GL_PANELS, GL_NODES = 40, 20
TAB_STEP = 0.0025
N_SERIES_K = 9          # large-mu k series terms (smooth shapes)
N_SERIES_HARD = 26      # convergent HARD k series terms
N_Q_BESSEL = 48         # omega Q Bessel series terms (exp(-2 n mu) <= e^-47 at mu = 0.5)


@functools.lru_cache(maxsize=None)
def _gl_unit():
    nodes, weights = np.polynomial.legendre.leggauss(GL_NODES)
    edges = np.linspace(0.0, 1.0, GL_PANELS + 1)
    half = 0.5 * (edges[1:] - edges[:-1])
    mid = 0.5 * (edges[1:] + edges[:-1])
    s = (mid[:, None] + half[:, None] * nodes[None, :]).ravel()
    ws = (half[:, None] * weights[None, :]).ravel()
    return s, ws


def g_quad(shape: str, arg: str, mu) -> np.ndarray:
    """G by composite Gauss-Legendre in t (k: x = mu sinh t; omega: E = mu cosh t), smooth shapes only."""
    mu = np.atleast_1d(np.asarray(mu, dtype=float))
    s, ws = _gl_unit()
    cut = X_CUT[shape]
    out = np.empty(mu.size)
    for start in range(0, mu.size, 256):
        m = mu[start:start + 256]
        with np.errstate(over="ignore", under="ignore"):
            if arg == "k":
                tmax = np.arcsinh(cut / m)
                t = tmax[:, None] * s[None, :]
                x = m[:, None] * np.sinh(t)
                c = m[:, None] * np.cosh(t)
                f = x * x * c * c * w_real(shape, x)
            else:
                tmax = np.arccosh(cut / m)
                t = tmax[:, None] * s[None, :]
                e = m[:, None] * np.cosh(t)
                sh = m[:, None] * np.sinh(t)
                f = e * e * sh * sh * w_real(shape, e)
        out[start:start + 256] = tmax * (f @ ws)
    return out


@functools.lru_cache(maxsize=None)
def _table(shape: str, arg: str):
    lo = math.log(MU_SMALL) - 0.05
    hi = (math.log(MU_BIG_K) if arg == "k" else 0.0) + 0.05
    n = int(math.ceil((hi - lo) / TAB_STEP)) + 1
    lam = np.linspace(lo, hi, n)
    return interpolate.CubicSpline(lam, np.log(g_quad(shape, arg, np.exp(lam))))


@functools.lru_cache(maxsize=None)
def _series_k_coeffs(shape: str) -> np.ndarray:
    nterm = N_SERIES_HARD if shape == "HARD" else N_SERIES_K
    return np.array([float(special.binom(0.5, j)) * moment(shape, 2 * j + 2) for j in range(nterm)])


def _series_k(shape: str, v: np.ndarray) -> np.ndarray:
    """G_k(mu)/mu = sum_j C(1/2, j) M_{2j+2} mu^(-2j) (large mu)."""
    c = _series_k_coeffs(shape)
    t = 1.0 / (v * v)
    acc = np.full(v.shape, c[-1])
    for cj in c[-2::-1]:
        acc = acc * t + cj
    return acc


def _hard_f(T: np.ndarray) -> np.ndarray:
    """F(T) = sinh(4T)/32 - T/8 without cancellation at small T."""
    out = np.empty_like(T)
    small = T < 0.3
    y = 4.0 * T[small]
    term = y ** 3 / 6.0
    acc = term.copy()
    for k in range(2, 16):
        term = term * y * y / ((2 * k) * (2 * k + 1))
        acc = acc + term
    out[small] = acc / 32.0
    Tb = T[~small]
    out[~small] = np.sinh(4.0 * Tb) / 32.0 - Tb / 8.0
    return out


KVE_ASYM_Z = 1.0e4


def kve(nu: int, z) -> np.ndarray:
    """exp(z) K_nu(z): scipy below z = 1e4 (AMOS returns NaN for very large z), Hankel expansion above
    (sqrt(pi/(2z)) sum_k prod_{j<=k} (4 nu^2 - (2j-1)^2)/(k! (8z)^k), 12 terms; first omitted term < 1e-40)."""
    z = np.asarray(z, dtype=float)
    out = np.empty(z.shape)
    lo = z <= KVE_ASYM_Z
    out[lo] = special.kve(nu, z[lo])
    zh = z[~lo]
    if zh.size:
        mu4 = 4.0 * nu * nu
        term = np.ones(zh.shape)
        acc = np.ones(zh.shape)
        for k in range(1, 13):
            term = term * (mu4 - (2 * k - 1) ** 2) / (k * 8.0 * zh)
            acc = acc + term
        out[~lo] = np.sqrt(math.pi / (2.0 * zh)) * acc
    return out


def _ln_q_omega_bessel(v: np.ndarray) -> np.ndarray:
    """ln G_omega for w = E/sinh E, mu >= 0.5: G = mu^4 sum_n (K_4(z_n) + K_2(z_n))/(2n+1), z_n = (2n+1) mu.

    1/sinh E = 2 sum_n exp(-(2n+1) E) and int_mu^inf E^3 sqrt(E^2 - mu^2) exp(-a E) dE = mu^4 (K_4 + K_2)(a mu)/(2 a).
    """
    out = np.empty(v.shape)
    # first omitted term is below exp(-2 n v) <= e^-42 relative in every group
    for lo, hi, nterm in ((0.0, 1.0, N_Q_BESSEL), (1.0, 4.0, 21), (4.0, 20.0, 6), (20.0, math.inf, 2)):
        sel = (v >= lo) & (v < hi)
        if not sel.any():
            continue
        vs = v[sel]
        a = 2.0 * np.arange(nterm) + 1.0
        z = a[None, :] * vs[:, None]
        with np.errstate(under="ignore"):
            terms = (kve(4, z) + kve(2, z)) * np.exp(-(z - vs[:, None])) / a[None, :]
        out[sel] = 4.0 * np.log(vs) - vs + np.log(terms.sum(axis=1))
    return out


def lnG(shape: str, arg: str, mu) -> np.ndarray:
    """ln G(mu) for mu >= 0 (array); -inf where G = 0 (HARD omega, mu >= 1)."""
    mu = np.asarray(mu, dtype=float)
    flat = mu.ravel()
    out = np.full(flat.shape, -np.inf)
    m3, m1 = moment(shape, 3), moment(shape, 1)
    sgn = 1.0 if arg == "k" else -1.0
    small = flat < MU_SMALL
    with np.errstate(under="ignore"):
        out[small] = np.log(m3 + sgn * 0.5 * m1 * flat[small] ** 2)
    rest = ~small
    if not rest.any():
        return out.reshape(mu.shape)
    with np.errstate(over="ignore", under="ignore", divide="ignore", invalid="ignore"):
        if arg == "k":
            if shape == "HARD":
                a = rest & (flat <= MU_HARD_K)
                v = flat[a]
                out[a] = np.log((2.0 + v * v) / 8.0 * np.sqrt(1.0 + v * v) - v ** 4 / 8.0 * np.arcsinh(1.0 / v))
                b = flat > MU_HARD_K
            else:
                a = rest & (flat <= MU_BIG_K)
                if a.any():
                    out[a] = _table(shape, "k")(np.log(flat[a]))
                b = flat > MU_BIG_K
            if b.any():
                v = flat[b]
                out[b] = np.log(v) + np.log(_series_k(shape, v))
        elif arg == "omega":
            if shape == "HARD":
                a = rest & (flat <= 0.5)
                v = flat[a]
                out[a] = np.log((2.0 - v * v) / 8.0 * np.sqrt(1.0 - v * v) - v ** 4 / 8.0 * np.arccosh(1.0 / v))
                b = (flat > 0.5) & (flat < 1.0)
                v = flat[b]
                d = (1.0 - v) / v
                T = np.log1p(d + np.sqrt(d * (2.0 + d)))          # arccosh(1/mu) without cancellation
                out[b] = 4.0 * np.log(v) + np.log(_hard_f(T))
            elif shape == "GAMMA1":
                v = flat[rest]
                out[rest] = 3.0 * np.log(v) + np.log(3.0 * kve(3, v) + kve(1, v)) - math.log(4.0) - v
            elif shape == "GAMMA2":
                v = flat[rest]
                # G = mu^3 (3 K_3 + K_1)/4 + mu^4 (K_4 + K_2)/2
                inner = 3.0 * kve(3, v) + kve(1, v) + 2.0 * v * (kve(4, v) + kve(2, v))
                out[rest] = 3.0 * np.log(v) + np.log(inner) - math.log(4.0) - v
            elif shape == "GAUSS":
                v = flat[rest]
                z = 0.5 * v * v
                out[rest] = np.log(0.5 * z) + np.log(kve(1, z)) - 2.0 * z
            elif shape == "Q":
                a = rest & (flat < MU_Q_OMEGA)
                if a.any():
                    out[a] = _table("Q", "omega")(np.log(flat[a]))
                b = flat >= MU_Q_OMEGA
                if b.any():
                    out[b] = _ln_q_omega_bessel(flat[b])
            else:
                raise ValueError(shape)
        else:
            raise ValueError(arg)
    if np.isnan(out).any():
        raise FloatingPointError(f"ln G({shape}, {arg}) is NaN at mu = {flat[np.isnan(out)][:3]}")
    return out.reshape(mu.shape)


def g_reference_mpmath(shape: str, arg: str, mu: float, dps: int = 30):
    """ln G(mu) by mpmath tanh-sinh quadrature at dps digits (independent of every formula above)."""
    import mpmath as mpm
    mpm.mp.dps = dps
    m = mpm.mpf(mu)

    def w(x):
        if shape == "Q":
            return mpm.mpf(1) if x == 0 else x / mpm.sinh(x)
        if shape == "GAUSS":
            return mpm.exp(-x * x)
        if shape == "HARD":
            return mpm.mpf(1) if x < 1 else mpm.mpf(0)
        if shape == "GAMMA1":
            return mpm.exp(-x)
        if shape == "GAMMA2":
            return (1 + x) * mpm.exp(-x)
        raise ValueError(shape)

    if arg == "k":
        if shape == "HARD":
            val = mpm.quad(lambda x: x * x * mpm.sqrt(x * x + m * m), [0, 1])
        else:
            pts = sorted({mpm.mpf(0), mpm.mpf(1), mpm.mpf(5), mpm.mpf(20), mpm.mpf(60)}
                         | ({m / 10, m, 10 * m} if 0 < m < 60 else set()))
            val = mpm.quad(lambda x: x * x * mpm.sqrt(x * x + m * m) * w(x), pts + [mpm.inf])
        return mpm.log(val)
    # omega: E = mu + v, scaled by the leading exponential
    if shape == "HARD":
        if m >= 1:
            return -mpm.inf
        val = mpm.quad(lambda v: (m + v) ** 2 * mpm.sqrt(v * (2 * m + v)), [0, 1 - m])
        return mpm.log(val)
    if shape == "GAUSS":
        scale = m * m
        length = 1 / (2 * m + 1)

        def ws(v):
            return mpm.exp(-2 * m * v - v * v)
    else:
        scale = m
        length = mpm.mpf(1)
        if shape == "GAMMA1":
            def ws(v):
                return mpm.exp(-v)
        elif shape == "GAMMA2":
            def ws(v):
                return (1 + m + v) * mpm.exp(-v)
        else:
            def ws(v):
                e = m + v
                return 2 * e * mpm.exp(-v) / (1 - mpm.exp(-2 * e))
    pts = [0, length / 100, length / 10, length, 5 * length, 20 * length, 80 * length, mpm.inf]
    val = mpm.quad(lambda v: (m + v) ** 2 * mpm.sqrt(v * (2 * m + v)) * ws(v), pts)
    return mpm.log(val) - scale


G_CHECK_MU = {
    "k": (0.0, 1e-8, 9.99e-6, 1e-5, 3e-5, 1e-3, 0.05, 0.5, 1.0, 2.7, 3.0, 3.3, 10.0, 77.0, 999.0, 1000.0, 1001.0,
          1e4, 1e8, 1e20, 1e60),
    "omega": (0.0, 1e-8, 9.99e-6, 1e-5, 2e-5, 1e-3, 0.1, 0.4999, 0.5, 0.5001, 0.9, 0.999, 1.5, 5.0, 20.0, 100.0,
              1e3, 1e4, 1.1e4, 2e4, 1e6, 1e10, 1e30),
}


def g_accuracy_check(points=None) -> dict:
    """max |G_fast/G_mpmath - 1| per (shape, argument), measured as |ln G_fast - ln G_mpmath|."""
    out = {}
    for shape in SHAPES:
        for arg in ARGS:
            mus = (points or G_CHECK_MU)[arg]
            worst, n = 0.0, 0
            for mu in mus:
                ref = g_reference_mpmath(shape, arg, mu)
                fast = float(lnG(shape, arg, np.array([mu]))[0])
                if not math.isfinite(float(ref)):
                    if math.isfinite(fast):
                        worst = math.inf
                    continue
                worst = max(worst, abs(math.expm1(fast - float(ref))))
                n += 1
            out[f"{shape}|{arg}"] = {"max_rel_err": worst, "n_points": n}
    return out


# ---------------------------------------------------------------------------------------------------------
# rho(k_c)
# ---------------------------------------------------------------------------------------------------------
def ln_abs_rho(shape: str, arg: str, dof: str, kc):
    """(ln|rho|, sign rho) at the given k_c values (GeV); rho in GeV^4."""
    n, m = spectrum(dof)
    kc = np.atleast_1d(np.asarray(kc, dtype=float))
    lg = lnG(shape, arg, m[None, :] / kc[:, None])
    L = lg.max(axis=1)
    fin = np.isfinite(L)
    s = np.zeros(kc.size)
    with np.errstate(under="ignore"):
        s[fin] = (n[None, :] * np.exp(lg[fin] - L[fin, None])).sum(axis=1)
    ln_abs = np.full(kc.size, -np.inf)
    nz = fin & (s != 0.0)
    ln_abs[nz] = 4.0 * np.log(kc[nz]) - LN_4PI2 + L[nz] + np.log(np.abs(s[nz]))
    return ln_abs, np.sign(s)


def rho_value(ln_abs: float, sign: float) -> float:
    if not math.isfinite(ln_abs) or sign == 0:
        return 0.0
    return float(sign) * math.exp(ln_abs)


def kc_of(kappa: float, gamma: float) -> float:
    return kappa * P_H ** gamma * H0                  # identical expression to verdict.w2_metrics


def log10_ratio_reducer(rho: float) -> float:
    """verdict.log10_ratio(rho, rho_L)."""
    x = abs(rho)
    return -math.inf if x == 0.0 else math.log10(x / RHO_L)


def kappa_log_grid() -> list:
    kg = W2["kappa_grid"]
    step = (kg["log10_max"] - kg["log10_min"]) / (kg["n"] - 1)
    return [kg["log10_min"] + i * step for i in range(kg["n"])]


def natural_indices() -> list:
    lo, hi = W2["naturalness_kappa_range"]
    return [i for i, x in enumerate(kappa_log_grid()) if math.log10(lo) - 1e-12 <= x <= math.log10(hi) + 1e-12]


# ---------------------------------------------------------------------------------------------------------
# T1: g-2
# ---------------------------------------------------------------------------------------------------------
T1_PANEL, T1_NODES = 0.25, 10


def _t1_quad(shape: str, r: float, breakpoint: bool = False) -> float:
    """delta a_e = (alpha/pi) int_0^inf du 32/(s (u+s)^4) [w(u/r) - 1], s = sqrt(u^2 + 4), u = x/sqrt(1-x).

    The substitution u = K_x/m_e maps (1 - x) dx to 32 du/(s (u + s)^4); the integral runs in ln u with
    composite Gauss-Legendre panels of width 0.25 from min(0, ln r) - 40 to max(0, ln r) + 14.
    """
    lr = math.log(r)
    lo, hi = min(0.0, lr) - 40.0, max(0.0, lr) + 14.0
    segs = [(lo, lr), (lr, hi)] if breakpoint else [(lo, hi)]
    nodes, weights = np.polynomial.legendre.leggauss(T1_NODES)
    total = 0.0
    for a, b in segs:
        npan = max(1, int(math.ceil((b - a) / T1_PANEL)))
        edges = np.linspace(a, b, npan + 1)
        half = 0.5 * (edges[1:] - edges[:-1])
        mid = 0.5 * (edges[1:] + edges[:-1])
        ell = (mid[:, None] + half[:, None] * nodes[None, :]).ravel()
        wts = (half[:, None] * weights[None, :]).ravel()
        with np.errstate(under="ignore", over="ignore"):
            u = np.exp(ell)
            s = np.sqrt(u * u + 4.0)
            kern = 32.0 / (s * (u + s) ** 4)
            f = u * kern * wm1_real(shape, u / r)
        total += float(f @ wts)
    return ALPHA / math.pi * total


def delta_a_e(shape: str, kc: float) -> float:
    r = kc / ME
    if shape == "HARD":       # w = 1 below k_c: delta a = -(alpha/pi) int_{x_r}^1 (1-x) dx = -(alpha/pi) 8/(r+s)^4
        s = math.sqrt(r * r + 4.0)
        return -ALPHA / math.pi * 8.0 / (r + s) ** 4
    return _t1_quad(shape, r)


def g2_massive_photon_closed(r: float) -> float:
    """a = (alpha/pi) int_0^1 x^2 (1-x)/(x^2 + (1-x) r^2) dx in closed form (r = lambda/m_e < 2).

    x^2 (1-x)/D = -x + (1 - r^2) + [r^2 (2 - r^2) x - r^2 (1 - r^2)]/D, D = (x - a)^2 + b^2, a = r^2/2,
    b = r sqrt(1 - r^2/4); int_0^1 x/D = -ln r + a J, int_0^1 1/D = J = [atan((1-a)/b) + atan(a/b)]/b.
    """
    a = r * r / 2.0
    b = r * math.sqrt(1.0 - r * r / 4.0)
    J = (math.atan((1.0 - a) / b) + math.atan(a / b)) / b
    I = 0.5 - r * r - r * r * (2.0 - r * r) * math.log(r) - r * r * (1.0 - 2.0 * r * r + r ** 4 / 2.0) * J
    return ALPHA / math.pi * I


def g2_control() -> dict:
    r = 0.1
    a_quad = ALPHA / (2.0 * math.pi) + _t1_quad("MASSIVE_PHOTON", r)
    a_closed = g2_massive_photon_closed(r)
    return {"lambda_over_me": r, "a_quadrature": a_quad, "a_closed_form": a_closed,
            "rel_err": abs(a_quad - a_closed) / abs(a_closed)}


# ---------------------------------------------------------------------------------------------------------
# T2: Casimir
# ---------------------------------------------------------------------------------------------------------
CAS_UP = 4.0
CAS_M = 60
CAS_TAIL_K = 10
X_H = {"Q": 120.0, "GAUSS": 12.0, "GAMMA1": 120.0, "GAMMA2": 120.0, "HARD": 1.0}


def _h(shape: str, x: np.ndarray) -> np.ndarray:
    """h(x) = x^3 w(x) (HARD: midpoint value 1/2 at the jump, as Poisson summation requires)."""
    if shape == "HARD":
        return np.where(x < 1.0, x ** 3, np.where(x == 1.0, 0.5, 0.0))
    with np.errstate(over="ignore", under="ignore"):
        return x ** 3 * w_real(shape, x)


def casimir_poisson(shape: str, u: float) -> float:
    """(240 u^4/pi^4) [(pi/(2u)) sum_{n>=1} h(n pi/u) - I(0)/2] (exact Poisson resummation)."""
    nmax = int(X_H[shape] * u / math.pi) + 2
    x = np.arange(1, nmax + 1) * (math.pi / u)
    S = math.pi / (2.0 * u) * float(np.sum(_h(shape, x))) - 0.5 * moment(shape, 3)
    return 240.0 * u ** 4 / math.pi ** 4 * S


@functools.lru_cache(maxsize=None)
def _q_taylor_even() -> np.ndarray:
    """w_{2k} of x/sinh x = sum_k 2 (1 - 2^(2k-1)) B_{2k} x^(2k)/(2k)!."""
    B = special.bernoulli(2 * 30)
    return np.array([2.0 * (1.0 - 2.0 ** (2 * k - 1)) * B[2 * k] / math.factorial(2 * k) for k in range(30)])


@functools.lru_cache(maxsize=None)
def _asym_coeffs(shape: str, kmax: int) -> np.ndarray:
    """J(b) = b^4 I(b) ~ sum_k a_k b^(-2k), a_k = (-1)^k (2k+3)! w_{2k} (even Taylor coefficients of w)."""
    out = []
    for k in range(kmax + 1):
        f = math.factorial(2 * k + 3)
        if shape == "GAMMA1":
            a = (-1) ** k * f / math.factorial(2 * k)
        elif shape == "GAMMA2":
            a = (-1) ** k * (1 - 2 * k) * f / math.factorial(2 * k)
        elif shape == "GAUSS":
            a = f / math.factorial(k)
        elif shape == "Q":
            a = (-1) ** k * f * _q_taylor_even()[k]
        elif shape == "W1":
            a = 6.0 if k == 0 else 0.0
        else:
            raise ValueError(shape)
        out.append(float(a))
    return np.array(out)


def _q_em_sum(b: np.ndarray) -> np.ndarray:
    """sum_{n>=0} (2n + 1 - i b)^(-5): 30 explicit terms plus Euler-Maclaurin tail through B_8."""
    nexp = 30
    n = np.arange(nexp)
    z = (2.0 * n + 1.0)[None, :] - 1j * b[:, None]
    S = (z ** -5).sum(axis=1)
    zN = (2.0 * nexp + 1.0) - 1j * b
    S = S + zN ** -4 / 8.0 + 0.5 * zN ** -5
    for k, bern in ((1, 1.0 / 6.0), (2, -1.0 / 30.0), (3, 1.0 / 42.0), (4, -1.0 / 30.0)):
        j = 2 * k - 1
        deriv = (-2.0) ** j * math.factorial(4 + j) / 24.0 * zN ** (-5 - j)
        S = S - bern / math.factorial(2 * k) * deriv
    return S


def casimir_J(shape: str, b: np.ndarray) -> np.ndarray:
    """J(b) = b^4 I(b), I(b) = int_0^inf x^3 w(x) cos(b x) dx (closed forms; b > 0)."""
    b = np.asarray(b, dtype=float)
    with np.errstate(under="ignore", over="ignore"):
        t = 1.0 / (b * b)
        if shape == "GAMMA1":
            return 6.0 * (1.0 - 6.0 * t + t * t) / (1.0 + t) ** 4
        if shape == "GAMMA2":
            return 6.0 * (1.0 - 6.0 * t + t * t) / (1.0 + t) ** 4 + 24.0 * t * (t * t - 10.0 * t + 5.0) / (1.0 + t) ** 5
        if shape == "W1":
            return np.full(b.shape, 6.0)
        out = np.empty(b.shape)
        if shape == "GAUSS":
            lo = b < 14.0
            z = 0.5 * b[lo]
            D = special.dawsn(z)
            out[lo] = b[lo] ** 4 * (-0.125) * ((12.0 * z - 8.0 * z ** 3) * D + 4.0 * z * z - 4.0)
            bh = b[~lo]
            if bh.size:
                nn = np.arange(61)
                lt = (special.gammaln(2 * nn + 4) - special.gammaln(nn + 1))[None, :] - nn[None, :] * np.log(bh * bh)[:, None]
                kstop = np.argmin(lt, axis=1)
                mask = nn[None, :] < kstop[:, None]
                out[~lo] = np.sum(np.where(mask, np.exp(lt), 0.0), axis=1)
            return out
        if shape == "Q":
            lo = b < 40.0
            out[lo] = b[lo] ** 4 * 48.0 * _q_em_sum(b[lo]).real
            bh = b[~lo]
            if bh.size:
                a = _asym_coeffs("Q", 14)
                th = 1.0 / (bh * bh)
                acc = np.full(bh.shape, a[-1])
                for ak in a[-2::-1]:
                    acc = acc * th + ak
                out[~lo] = acc
            return out
    raise ValueError(shape)


def _casimir_hard_closed(u: float) -> float:
    """HARD: sum_m I(2 m u) with I(b) = sin b/b + 3 cos b/b^2 - 6 sin b/b^3 - 6 cos b/b^4 + 6/b^4, summed with the
    Bernoulli-polynomial Fourier series at theta = 2u mod 2 pi (exact; theta loses meaning beyond u ~ 1e15)."""
    pi = math.pi
    th = math.fmod(2.0 * u, 2.0 * pi)
    s1 = 0.5 * (pi - th) if th > 0.0 else 0.0
    c2 = pi ** 2 / 6.0 - pi * th / 2.0 + th ** 2 / 4.0
    s3 = pi ** 2 * th / 6.0 - pi * th ** 2 / 4.0 + th ** 3 / 12.0
    c4 = pi ** 4 / 90.0 - pi ** 2 * th ** 2 / 12.0 + pi * th ** 3 / 12.0 - th ** 4 / 48.0
    return 240.0 / pi ** 4 * (u ** 3 * s1 / 2.0 + 3.0 * u ** 2 * c2 / 4.0 - 3.0 * u * s3 / 4.0 - 3.0 * c4 / 8.0
                              + 3.0 * (pi ** 4 / 90.0) / 8.0)


def casimir_direct(shape: str, u: float) -> float:
    """(15/pi^4) [sum_{m<=60} J(2mu)/m^4 + sum_k a_k (2u)^(-2k) zeta(4 + 2k, 61)] (u > 4)."""
    if shape == "HARD":
        return _casimir_hard_closed(u)
    m = np.arange(1, CAS_M + 1, dtype=float)
    S = float(np.sum(casimir_J(shape, 2.0 * m * u) / m ** 4))
    a = _asym_coeffs(shape, CAS_TAIL_K)
    k = np.arange(a.size)
    with np.errstate(under="ignore"):
        tail = float(np.sum(a * np.power(2.0 * u, -2.0 * k) * special.zeta(4.0 + 2.0 * k, CAS_M + 1.0)))
    return 15.0 / math.pi ** 4 * (S + tail)


def casimir_ratio(shape: str, kc: float) -> float:
    u = kc * A_CASIMIR
    return casimir_poisson(shape, u) if u <= CAS_UP else casimir_direct(shape, u)


def casimir_control() -> dict:
    """w = 1 as the Abel limit of w = exp(-eps k): GAMMA1 with k_c = 1/eps through casimir_direct at u = a/eps."""
    us = (1e3, 1e4, 1e5)
    vals = [casimir_direct("GAMMA1", u) for u in us]
    poisson_vs_direct = 0.0
    for shape in SHAPES:
        for u in (4.5, 6.0, 10.0):
            p, d = casimir_poisson(shape, u), casimir_direct(shape, u)
            poisson_vs_direct = max(poisson_vs_direct, abs(p - d) / max(abs(d), 1e-300))
    return {"u_values": list(us), "gamma1_ratio_minus_1": [v - 1.0 for v in vals],
            "gamma1_eps2_coefficient": [(1.0 - v) * u * u for v, u in zip(vals, us)],
            "rel_err": abs(vals[-1] - 1.0), "poisson_vs_direct_max_rel_diff_u_4p5_6_10": poisson_vs_direct,
            "w1_exact_direct_rel_err": abs(casimir_direct("W1", 10.0) - 1.0)}


# ---------------------------------------------------------------------------------------------------------
# T3: MICROSCOPE
# ---------------------------------------------------------------------------------------------------------
def f_vp(Z: int, A: int) -> float:
    R = 1.2e-15 * A ** (1.0 / 3.0) / HBARC                 # GeV^-1
    ec = 0.6 * Z * (Z - 1) * ALPHA / R                      # GeV
    mass = A * CONST["amu_GeV"]
    return 2.0 * ALPHA / (3.0 * math.pi) * (math.log(1.0 / (ME * R)) - CONST["euler_gamma"] - 5.0 / 6.0) * ec / mass


def f_vp_values() -> dict:
    mats = TESTS["T3_microscope"]["materials"]
    ti, pt = f_vp(*mats["Ti"]), f_vp(*mats["Pt"])
    return {"Ti48": ti, "Pt195": pt, "abs_diff": abs(pt - ti)}


def eta_grav(shape: str, kc: float) -> float:
    return f_vp_values()["abs_diff"] * abs(float(wm1_real(shape, np.array([2.0 * ME / kc]))[0]))


# ---------------------------------------------------------------------------------------------------------
# T4: Minkowski continuation and the live W43 / W26-1R2 gate
# ---------------------------------------------------------------------------------------------------------
def t4_continuation(shape: str) -> dict:
    """x = -i y (y = sqrt(s)/k_c) on the s + i0 side; G_E(-s) = w_M(y)/(-s); a pole contributes Z/(m^2 - s)."""
    if shape == "HARD":
        return {"continuable": False, "n_neg_weight_poles": 0, "min_cut_spectral_weight": None, "growth_excess": None,
                "poles": []}
    y = np.arange(1, 100001) * 1e-4

    def wm(yy):
        return w_complex(shape, -1j * np.asarray(yy, dtype=float))

    with np.errstate(divide="ignore", invalid="ignore", over="ignore", under="ignore"):
        g = 1.0 / wm(y)
    mag = np.abs(g)
    idx = np.where((mag[1:-1] < mag[:-2]) & (mag[1:-1] <= mag[2:]))[0] + 1
    poles = []
    for i in idx:
        lo, hi = max(0, i - 500), min(y.size, i + 501)
        if not mag[i] < 1e-2 * np.median(mag[lo:hi]):
            continue
        yy = float(y[i])
        for _ in range(60):
            hstep = 1e-7 * yy
            gy = complex(1.0 / wm(yy))
            dg = complex((1.0 / wm(yy + hstep) - 1.0 / wm(yy - hstep)) / (2.0 * hstep))
            step = (gy / dg).real
            yy -= step
            if abs(step) < 1e-15 * yy:
                break
        if not (0.0 < yy <= 10.0 and abs(complex(1.0 / wm(yy))) < 1e-10):
            continue
        hstep = 1e-7 * yy
        dg = complex((1.0 / wm(yy + hstep) - 1.0 / wm(yy - hstep)) / (2.0 * hstep))
        z_deriv = (2.0 / (yy * dg)).real
        sp = yy * yy
        zl = []
        for sgn in (1.0, -1.0):
            ye = yy * (1.0 + sgn * 1e-6)
            se = ye * ye
            zl.append(((se - sp) * complex(wm(ye)) / se).real)
        poles.append({"y": yy, "Z_limit": 0.5 * (zl[0] + zl[1]), "Z_derivative": z_deriv})
    y2 = np.arange(1, 10001) * 1e-3
    keep = np.ones(y2.size, dtype=bool)
    for p in poles:
        keep &= np.abs(y2 - p["y"]) >= 0.05
    w2v = wm(y2)
    sw = -(1.0 / math.pi) * w2v.imag / (y2 * y2)
    msw = float(np.min(sw[keep])) + 0.0
    gmask = keep & (y2 >= 1.0)
    with np.errstate(divide="ignore"):
        growth = np.log(np.abs(w2v[gmask])) - 2.0 * np.log(y2[gmask] ** 2)
    return {"continuable": True, "n_neg_weight_poles": int(sum(1 for p in poles if p["Z_limit"] < 0)),
            "min_cut_spectral_weight": msw, "growth_excess": float(np.max(growth)), "poles": poles}


def live_gate() -> dict:
    """Re-evaluate the W43 / W26-1R2 UV gate on the pinned W48 singlet benchmark (two pinned M_eff points)."""
    for key in ("w48_pillar_m2_py", "w48_cosmo_rge_py", "w43_gate_py", "w43_gate_bounds", "w47_results"):
        LC.pinned_path(key)
    d = LC.pinned_path("w48_pillar_m2_py").parent
    sys.path.insert(0, str(d))
    try:
        spec = importlib.util.spec_from_file_location("w49_w2_pillar_m2", d / "pillar_m2.py")
        pm2 = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(pm2)
        import cosmo_rge  # noqa: PLC0415  (the module pillar_m2 just imported from the same directory)
    finally:
        if sys.path and sys.path[0] == str(d):
            sys.path.pop(0)
    gate, bounds, gate_sha = pm2.load_w26_1r2_gate()
    base = cosmo_rge.load_w47_baselines()
    uv, alpha_u = base["clean_uv_baselines"], base["C1a_N1"]["alpha_U"]
    bench = LC.load_pinned_json("w48_m2")["architectures"]["C1a_N1_unbroken_Z3lep"]["benchmarks"][
        "singlet_valley_unitarity_safe"]
    status, max_rel, points = "ADMISSIBLE", 0.0, {}
    for key in ("w261r2_live_at_min_Luni_MU", "w261r2_live_at_min_Luni_SMG"):
        pinned = bench[key]
        rec = pm2.score_inflation_point_w261r2(gate, bounds, uv, "C1a_N1", pinned["M_eff_GeV"], alpha_u,
                                               bench["lambda_HS_init"])
        points[key] = {"M_eff_GeV": pinned["M_eff_GeV"], "by_uv_baseline": {}}
        for name, b in rec["by_uv_baseline"].items():
            points[key]["by_uv_baseline"][name] = {k: b[k] for k in ("status_dimless", "status_phys",
                                                                     "min_single_margin", "min_coupled_margin")}
            if status == "ADMISSIBLE":
                if b["status_dimless"] != "ADMISSIBLE":
                    status = str(b["status_dimless"])
                elif b["status_phys"] != "ADMISSIBLE":
                    status = str(b["status_phys"])
                elif not (b["min_single_margin"] is not None and b["min_single_margin"] > 0
                          and b["min_coupled_margin"] is not None and b["min_coupled_margin"] > 0):
                    status = "NONPOSITIVE_MARGIN"
            pb = pinned["by_uv_baseline"][name]
            for k in ("min_single_margin", "min_coupled_margin"):
                max_rel = max(max_rel, abs(b[k] - pb[k]) / abs(pb[k]))
            if (b["status_dimless"], b["status_phys"]) != (pb["status_dimless"], pb["status_phys"]):
                max_rel = math.inf
    return {"gate_status": status, "gate_sha256": gate_sha, "bounds_sha256": bounds["sha256"],
            "max_rel_diff_live_vs_pinned": max_rel, "points": points}


def t4_records(gate_status: str, conts: dict) -> dict:
    out = {}
    for cls in W2["classes"]:
        for shape in SHAPES:
            c = conts[shape]
            out[f"{cls}|{shape}"] = {"continuable": c["continuable"], "n_neg_weight_poles": c["n_neg_weight_poles"],
                                     "min_cut_spectral_weight": c["min_cut_spectral_weight"],
                                     "growth_excess": c["growth_excess"], "gate_status": gate_status}
    return out


# ---------------------------------------------------------------------------------------------------------
# T5: self-consistent Friedmann closure and DESI DR2 + Planck
# ---------------------------------------------------------------------------------------------------------
@functools.lru_cache(maxsize=1)
def likelihood() -> LC.DesiPlanck:
    return LC.DesiPlanck()


class RootClosure:
    """3 M_P^2 H^2 = rho_m0 (1+z)^3 + rho_r0 (1+z)^4 + F(ln k_c(H)), k_c(H) = kappa (8 pi^2 M_P^2)^gamma H^(1-2 gamma).

    F depends on k_c only, so the monotone branch of rho(kappa) is an interval in ell = ln k_c.  The branch is the
    maximal interval around the root on which F is monotone and keeps the root's sign; for each trial
    (Omega_m, h) ell_0 solves F(ell_0) = 3 M_P^2 H0^2 (1 - Omega_m - Omega_r) on it, and E(z) follows the
    solution of E^2 - F(ell_0 + (1-2 gamma) ln E)/rho_c0 = Omega_m (1+z)^3 + Omega_r (1+z)^4 continuously from E = 1.
    F is tabulated per root as a cubic spline of F exp(-4 ell) (step 0.005 in ell); the spline is checked against the
    exact F at every table midpoint and replaces the exact F only when the worst midpoint deviation is
    <= 1e-11 max(|F/rho_L|, 1) (all smooth shapes); otherwise (HARD omega thresholds) every returned value is
    polished with the exact F.
    """

    SPAN, STEP = 5.0, 0.01
    TAB_TOL = 1e-11
    TAB_STEP = 0.005
    LNE_MAX, LNE_STEP = 6.0, 0.01

    def __init__(self, shape: str, arg: str, dof: str, gamma: float, ell_root: float):
        self.shape, self.arg, self.dof, self.gamma = shape, arg, dof, gamma
        self.p = 1.0 - 2.0 * gamma
        nstep = int(round(self.SPAN / self.STEP))
        ell = ell_root + np.arange(-nstep, nstep + 1) * self.STEP
        f = self.f_exact(ell)
        i0 = nstep
        self.sign = float(np.sign(f[i0]))
        self.ok = self.sign > 0
        direction = np.sign(f[i0 + 1] - f[i0 - 1])
        right = i0
        while right + 1 < ell.size and np.sign(f[right + 1]) == self.sign and np.sign(f[right + 1] - f[right]) == direction:
            right += 1
        left = i0
        while left - 1 >= 0 and np.sign(f[left - 1]) == self.sign and np.sign(f[left] - f[left - 1]) == direction:
            left -= 1
        self.branch_ell = ell[left:right + 1]
        self.branch_f = f[left:right + 1]
        self.direction = float(direction)
        # whether the monotone branch (sign ignored) would continue to the other sign of rho
        r2, l2 = right, left
        while r2 + 1 < ell.size and np.sign(f[r2 + 1] - f[r2]) == direction:
            r2 += 1
        while l2 - 1 >= 0 and np.sign(f[l2] - f[l2 - 1]) == direction:
            l2 -= 1
        self.monotone_crosses_zero = bool(np.any(np.sign(f[l2:r2 + 1]) != self.sign))
        self.monotone_max_f = float(np.max(f[l2:r2 + 1]))      # largest F/rho_L on the sign-ignored monotone branch
        if not self.ok or self.branch_ell.size < 3:
            self.ok = False
            return
        if direction < 0:
            self.fb_sorted, self.eb_sorted = self.branch_f[::-1], self.branch_ell[::-1]
        else:
            self.fb_sorted, self.eb_sorted = self.branch_f, self.branch_ell
        self.fb_slope = np.gradient(self.fb_sorted, self.eb_sorted)
        pad = abs(self.p) * self.LNE_MAX + 0.1
        lo, hi = self.branch_ell[0] - pad, self.branch_ell[-1] + pad
        ntab = int(math.ceil((hi - lo) / self.TAB_STEP)) + 1
        tab_ell = np.linspace(lo, hi, ntab)
        self.tab_lo, self.tab_hi = lo, hi
        self.ell_ref = float(ell_root)
        scaled = self.f_exact(tab_ell) * np.exp(-4.0 * (tab_ell - self.ell_ref))
        self.tab_s = interpolate.CubicSpline(tab_ell, scaled)
        self.tab_s_d = self.tab_s.derivative()
        mids = 0.5 * (tab_ell[1:] + tab_ell[:-1])
        f_mid = self.f_exact(mids)
        dev = np.abs(self.tab(mids) - f_mid) / np.maximum(np.abs(f_mid), 1.0)
        self.table_max_dev = float(np.max(dev))
        self.use_table = self.table_max_dev <= self.TAB_TOL

    def tab(self, ell) -> np.ndarray:
        ell = np.asarray(ell, dtype=float)
        return self.tab_s(ell) * np.exp(4.0 * (ell - self.ell_ref))

    def tab_d(self, ell) -> np.ndarray:
        ell = np.asarray(ell, dtype=float)
        return (self.tab_s_d(ell) + 4.0 * self.tab_s(ell)) * np.exp(4.0 * (ell - self.ell_ref))

    def f_eval(self, ell) -> np.ndarray:
        """F/rho_L: the verified spline when it is accurate to TAB_TOL, else the exact sum."""
        if self.use_table:
            ell = np.asarray(ell, dtype=float)
            if np.all((ell >= self.tab_lo) & (ell <= self.tab_hi)):
                return self.tab(ell)
        return self.f_exact(ell)

    def f_exact(self, ell) -> np.ndarray:
        """F(ell)/rho_L (signed)."""
        la, sg = ln_abs_rho(self.shape, self.arg, self.dof, np.exp(np.asarray(ell, dtype=float)))
        with np.errstate(over="ignore", under="ignore"):
            return sg * np.exp(np.minimum(la - LN_RHO_L, 700.0))

    def solve_ell(self, target: float):
        if not (self.fb_sorted[0] <= target <= self.fb_sorted[-1]):
            return None
        e = float(np.interp(target, self.fb_sorted, self.eb_sorted))
        for _ in range(40):
            fv = float(self.f_eval(np.array([e]))[0])
            res = fv - target
            if abs(res) <= 1e-13 * abs(target):
                return e
            slope = float(np.interp(e, self.eb_sorted, self.fb_slope))
            if slope == 0.0:
                return None
            e = min(max(e - res / slope, float(self.eb_sorted[0])), float(self.eb_sorted[-1]))
        return e if abs(res) <= 1e-11 * abs(target) else None

    def e_of_z(self, z, om: float, h: float):
        """E(z) or None (no solution on the branch, or no continuous increasing-R path to z_max)."""
        z = np.asarray(z, dtype=float)
        h0 = 100.0 * h * GEV_PER_KMSMPC
        rc0 = 3.0 * MP * MP * h0 * h0
        orr = LC.omega_r(h)
        ode = 1.0 - om - orr
        if ode <= 0.0:
            return None
        ell0 = self.solve_ell(rc0 * ode / RHO_L)
        if ell0 is None:
            return None
        c = RHO_L / rc0
        R = om * (1.0 + z) ** 3 + orr * (1.0 + z) ** 4
        rmax = max(float(np.max(R)), om + orr)
        p = self.p
        nst = int(round(self.LNE_MAX / self.LNE_STEP))
        slope0 = 2.0 - c * p * float(self.tab_d(ell0))
        sgn = 1.0 if slope0 > 0 else -1.0
        g = sgn * np.arange(nst + 1) * self.LNE_STEP
        ell_g = ell0 + p * g
        inside = (ell_g >= self.tab_lo) & (ell_g <= self.tab_hi)
        if not inside.all():
            stop = int(np.argmin(inside))
            g, ell_g = g[:stop], ell_g[:stop]
        phi = np.exp(2.0 * g) - c * self.tab(ell_g)
        phi[0] = om + orr                                  # exact by construction of ell0
        reach = np.nonzero(phi >= rmax)[0]
        if reach.size == 0:
            return None
        J = int(reach[0])
        J = max(J, 1)
        phij, gj = phi[:J + 1], g[:J + 1]
        if not np.all(np.diff(phij) > 0):
            return None
        lnE = np.interp(R, phij, gj)
        slope = np.interp(R, phij, np.gradient(phij, gj))   # d phi/d ln E along the branch (phij increasing)
        if p == 0.0:
            fconst = float(self.f_eval(np.array([ell0]))[0])
        for _ in range(16):
            fv = fconst if p == 0.0 else self.f_eval(ell0 + p * lnE)
            res = np.exp(2.0 * lnE) - c * fv - R
            if np.max(np.abs(res) / R) <= 1e-12:
                break
            lnE = lnE - res / slope
        else:
            if np.max(np.abs(res) / R) > 1e-10:
                return None
        return np.exp(lnE)

    def e_func(self, z, om, h, theta=()):
        return self.e_of_z(z, om, h)


def e_trace_norm(z, om, h, theta=()):
    """TRACE_NORM: rho_X = 3 c^2 M_P^2 H^2 with c^2 = 1 - Omega_m - Omega_r re-solved at each (Omega_m, h)."""
    orr = LC.omega_r(h)
    if om + orr >= 1.0:
        return None
    opz = 1.0 + np.asarray(z, dtype=float)
    return np.sqrt((om * opz ** 3 + orr * opz ** 4) / (om + orr))


def t5_fit(e_func) -> dict:
    fit = likelihood().fit(e_func)
    if not fit["feasible"]:
        return {"feasible": False}
    q0 = LC.q0_from_e(e_func, fit["Om"], fit["h"], ())
    return {"feasible": True, "chi2_min": fit["chi2"], "q0": q0, "Om": fit["Om"], "h": fit["h"]}


# ---------------------------------------------------------------------------------------------------------
# profiles
# ---------------------------------------------------------------------------------------------------------
def _bisect_root(fun, a: float, b: float, tol: float = 1e-12) -> float:
    fa = fun(a)
    for _ in range(200):
        if b - a <= tol:
            break
        mid = 0.5 * (a + b)
        fm = fun(mid)
        if (fm >= 0) == (fa >= 0):
            a, fa = mid, fm
        else:
            b = mid
    return 0.5 * (a + b)


def _row(kappa, root, kc, rho, t1, t2, t3, t5):
    return {"kappa": kappa, "root": root, "k_c_GeV": kc, "rho_GeV4": rho, "T1_delta_a_e": t1, "T2_casimir_ratio": t2,
            "T3_eta": t3, "T5": t5}


def run_rho_profile(shape: str, arg: str, gi: int, dof: str, progress=print, do_t5: bool = True) -> dict:
    gamma = GAMMAS[gi]
    xs = kappa_log_grid()
    kappas = [10.0 ** x for x in xs]
    kcs = np.array([kc_of(k, gamma) for k in kappas])
    la, sg = ln_abs_rho(shape, arg, dof, kcs)
    rhos = [rho_value(float(a), float(s)) for a, s in zip(la, sg)]
    absl = np.abs(la - LN_RHO_L) / LN10
    min_abs = float(np.min(absl[np.isfinite(absl)]))
    nat = set(natural_indices())
    match_max = W2["rho_match_max_dex"]
    matched = [abs(log10_ratio_reducer(r)) <= match_max for r in rhos]
    grid_idx = sorted(i for i in range(len(xs)) if i in nat or matched[i])
    d = la - LN_RHO_L

    def fun(x):
        a, _ = ln_abs_rho(shape, arg, dof, np.array([kc_of(10.0 ** x, gamma)]))
        return float(a[0]) - LN_RHO_L

    roots = []
    for i in range(len(xs) - 1):
        if (d[i] >= 0) != (d[i + 1] >= 0):
            x = _bisect_root(fun, xs[i], xs[i + 1])
            kappa = 10.0 ** x
            kc = kc_of(kappa, gamma)
            a, s = ln_abs_rho(shape, arg, dof, np.array([kc]))
            roots.append({"x": x, "kappa": kappa, "kc": kc, "rho": rho_value(float(a[0]), float(s[0]))})
    t5_by_root, root_diag = [], []
    for r in roots:
        info = {"kappa": r["kappa"], "k_c_GeV": r["kc"], "rho_GeV4": r["rho"], "rho_positive": r["rho"] > 0}
        t5 = None
        if do_t5:
            clo = RootClosure(shape, arg, dof, gamma, math.log(r["kc"]))
            info["monotone_branch_crosses_zero"] = clo.monotone_crosses_zero
            info["monotone_branch_max_f_over_rhoL"] = clo.monotone_max_f
            if clo.ok:
                info["branch_ln_kc"] = [float(clo.branch_ell[0]), float(clo.branch_ell[-1])]
                info["branch_f_over_rhoL"] = [float(clo.branch_f[0]), float(clo.branch_f[-1])]
                info["spline_max_dev"], info["spline_used"] = clo.table_max_dev, clo.use_table
                fit = t5_fit(clo.e_func)
                info["fit"] = fit
                if fit["feasible"]:
                    t5 = {"chi2_min": fit["chi2_min"], "q0": fit["q0"]}
                    zall = likelihood().zall
                    e_used = clo.e_func(zall, fit["Om"], fit["h"])
                    use = clo.use_table
                    clo.use_table = False
                    e_ex = clo.e_func(zall, fit["Om"], fit["h"])
                    clo.use_table = use
                    info["best_fit_E_vs_exact_F_max_rel_dev"] = float(np.max(np.abs(e_used / e_ex - 1.0)))
                    if gamma == 0.5:
                        e_mine = clo.e_func(likelihood().zall, CONST["planck2018_omega_m"], CONST["planck2018_h"])
                        e_ref = LC.e_lcdm(likelihood().zall, CONST["planck2018_omega_m"], CONST["planck2018_h"])
                        info["gamma_half_max_rel_dev_from_lcdm_E"] = float(np.max(np.abs(e_mine / e_ref - 1.0)))
            progress(f"w2 {shape} {arg} g{gi} {dof}: root kappa {r['kappa']:.6e} rho>0 {r['rho'] > 0} "
                     f"T5 {'null' if t5 is None else round(t5['chi2_min'], 4)}")
        t5_by_root.append(t5)
        root_diag.append(info)
    fvp = f_vp_values()["abs_diff"]
    profiles = []
    for cls in ("UNIV", "GRAV"):
        rows = []
        for i in grid_idx:
            kc = float(kcs[i])
            rows.append(_row(kappas[i], False, kc, rhos[i], *_tests(cls, shape, kc, fvp), None))
        for r, t5 in zip(roots, t5_by_root):
            rows.append(_row(r["kappa"], True, r["kc"], r["rho"], *_tests(cls, shape, r["kc"], fvp),
                             None if t5 is None else dict(t5)))
        rows.sort(key=lambda row: (row["kappa"], row["root"]))
        profiles.append({"class": cls, "shape": shape, "argument": arg, "gamma": gamma, "dof": dof,
                         "n_grid_matched": int(sum(matched)), "min_abs_log10_rho_ratio": min_abs, "rows": rows})
    return {"profiles": profiles, "roots": root_diag}


def _tests(cls: str, shape: str, kc: float, fvp: float):
    if cls == "UNIV":
        return delta_a_e(shape, kc), casimir_ratio(shape, kc), 0.0
    if cls == "GRAV":
        return 0.0, 1.0, fvp * abs(float(wm1_real(shape, np.array([2.0 * ME / kc]))[0]))
    return 0.0, 1.0, 0.0


def run_trace_norm(progress=print) -> dict:
    gamma = GAMMAS[0]
    xs = kappa_log_grid()
    nat = set(natural_indices())
    c0 = 3.0 * MP ** 2 * H0 ** 2

    def rho_tn(kappa):
        return c0 * kappa * kappa

    rows = []
    rhos = [rho_tn(10.0 ** x) for x in xs]
    matched = [abs(log10_ratio_reducer(r)) <= W2["rho_match_max_dex"] for r in rhos]
    for i, x in enumerate(xs):
        if i in nat or matched[i]:
            k = 10.0 ** x
            rows.append(_row(k, False, kc_of(k, gamma), rhos[i], 0.0, 1.0, 0.0, None))
    d = [math.log(r) - LN_RHO_L for r in rhos]
    fit = t5_fit(e_trace_norm)
    roots = []
    for i in range(len(xs) - 1):
        if (d[i] >= 0) != (d[i + 1] >= 0):
            x = _bisect_root(lambda xx: math.log(rho_tn(10.0 ** xx)) - LN_RHO_L, xs[i], xs[i + 1])
            k = 10.0 ** x
            t5 = {"chi2_min": fit["chi2_min"], "q0": fit["q0"]} if fit["feasible"] else None
            rows.append(_row(k, True, kc_of(k, gamma), rho_tn(k), 0.0, 1.0, 0.0, t5))
            roots.append(k)
    rows.sort(key=lambda row: (row["kappa"], row["root"]))
    progress(f"w2 TRACE_NORM: roots {roots} T5 chi2 {fit.get('chi2_min')}")
    absl = [abs(v) / LN10 for v in d]
    return {"profile": {"class": "TRACE_NORM", "shape": "Q", "argument": "k", "gamma": gamma, "dof": "free",
                        "n_grid_matched": int(sum(matched)), "min_abs_log10_rho_ratio": min(absl), "rows": rows},
            "fit": fit, "roots": roots}


# ---------------------------------------------------------------------------------------------------------
# obstruction bounds (report-only)
# ---------------------------------------------------------------------------------------------------------
OB_LOG10_MIN, OB_LOG10_MAX, OB_STEP = -60.0, 60.0, 0.05


def _lowest_passing_kc(passes) -> float | None:
    """Lower edge of the uppermost k_c interval on which the test passes, reaching the top of the scan
    (log10 k_c in [-60, 60], step 0.05, edge bisected to 1e-10 dex); 0.0 if every scan point passes; None if the
    test fails at the top of the scan."""
    n = int(round((OB_LOG10_MAX - OB_LOG10_MIN) / OB_STEP)) + 1
    xs = [OB_LOG10_MIN + i * OB_STEP for i in range(n)]
    ok = [bool(passes(10.0 ** x)) for x in xs]
    if all(ok):
        return 0.0
    if not ok[-1]:
        return None
    i = max(j for j, v in enumerate(ok) if not v)
    lo, hi = xs[i], xs[i + 1]
    while hi - lo > 1e-10:
        mid = 0.5 * (lo + hi)
        if passes(10.0 ** mid):
            hi = mid
        else:
            lo = mid
    return 10.0 ** hi


def obstruction_bounds() -> dict:
    t1max = TESTS["T1_g2"]["abs_max"]
    t2max = TESTS["T2_casimir"]["rel_dev_max"]
    t3max = TESTS["T3_microscope"]["eta_max"]
    fvp = f_vp_values()["abs_diff"]
    out = {}
    for cls in W2["classes"]:
        for shape in SHAPES:
            if cls == "UNIV":
                b1 = _lowest_passing_kc(lambda kc, s=shape: abs(delta_a_e(s, kc)) <= t1max)
                b2 = _lowest_passing_kc(lambda kc, s=shape: abs(casimir_ratio(s, kc) - 1.0) <= t2max)
                b3 = 0.0
            elif cls == "GRAV":
                b1, b2 = 0.0, 0.0
                b3 = _lowest_passing_kc(
                    lambda kc, s=shape: fvp * abs(float(wm1_real(s, np.array([2.0 * ME / kc]))[0])) <= t3max)
            else:
                b1 = b2 = b3 = 0.0
            out[f"{cls}|{shape}"] = {"k_c_min_T1_GeV": b1, "k_c_min_T2_GeV": b2, "k_c_min_T3_GeV": b3}
    return out


# ---------------------------------------------------------------------------------------------------------
# interface
# ---------------------------------------------------------------------------------------------------------
SMOKE_PROFILES = (("Q", "omega", 0, "free"), ("HARD", "k", 1, "confined"), ("GAMMA2", "omega", 2, "confined"))


def _profile_part(shape, arg, gi, dof) -> str:
    return f"rho-{shape}-{arg}-g{gi}-{dof}"


def _parse_part(part: str):
    tag, shape, arg, g, dof = part.split("-")
    if tag != "rho" or shape not in SHAPES or arg not in ARGS or dof not in DOFS or not g.startswith("g"):
        raise ValueError(part)
    gi = int(g[1:])
    if not 0 <= gi < len(GAMMAS):
        raise ValueError(part)
    return shape, arg, gi, dof


def parts(mode: str = "full") -> list:
    if mode == "smoke":
        profs = SMOKE_PROFILES
    elif mode == "full":
        profs = [(s, a, gi, d) for s in SHAPES for a in ARGS for gi in range(len(GAMMAS)) for d in DOFS]
    else:
        raise ValueError(mode)
    return ["common"] + [_profile_part(*p) for p in profs]


def _inputs(keys) -> dict:
    return {k: LC.sha256_file(LC.pinned_path(k)) for k in keys}


def run_common(mode: str = "full", progress=print) -> dict:
    progress("w2 common: T4 continuation and live W43 / W26-1R2 gate")
    conts = {s: t4_continuation(s) for s in SHAPES}
    gate = live_gate()
    progress(f"w2 common: gate_status {gate['gate_status']}, live vs pinned max rel diff "
             f"{gate['max_rel_diff_live_vs_pinned']:.3e}")
    g2 = g2_control()
    cas = casimir_control()
    progress(f"w2 common: g-2 control rel err {g2['rel_err']:.3e}; Casimir w=1 rel err {cas['rel_err']:.3e}")
    ref = LC.reference_fits()
    progress(f"w2 common: chi2 CPL {ref['cpl']['chi2']:.6f}, LCDM {ref['lcdm']['chi2']:.6f}")
    tn = run_trace_norm(progress)
    progress("w2 common: obstruction bounds")
    ob = obstruction_bounds()
    progress("w2 common: G accuracy versus mpmath")
    gacc = g_accuracy_check() if mode == "full" else g_accuracy_check({"k": (1e-3, 1.0, 1e4), "omega": (1e-3, 0.7, 5.0)})
    return {
        "part": "common",
        "inputs": _inputs(INPUT_KEYS_COMMON),
        "t4": t4_records(gate["gate_status"], conts),
        "controls": {"g2_massive_photon_rel_err": g2["rel_err"], "casimir_w1_rel_err": cas["rel_err"],
                     "chi2_cpl_ref": ref["cpl"]["chi2"], "chi2_lcdm": ref["lcdm"]["chi2"]},
        "obstruction_bounds": ob,
        "trace_norm_profile": tn["profile"],
        "diagnostics": {
            "g_accuracy_vs_mpmath": gacc, "g2_control": g2, "casimir_control": cas, "f_vp": f_vp_values(),
            "t4_continuation": {s: conts[s] for s in SHAPES}, "live_gate": gate,
            "reference_fits": {k: {kk: v[kk] for kk in ("chi2", "Om", "h", "theta")} for k, v in ref.items()},
            "trace_norm_fit": tn["fit"], "trace_norm_roots": tn["roots"],
            "constants": {"p_H": P_H, "H0_GeV": H0, "casimir_a_inv_GeV": A_CASIMIR,
                          "kc_over_kappa": {str(g): P_H ** g * H0 for g in GAMMAS}},
        },
    }


def run_part(part: str, mode: str = "full", progress=print) -> dict:
    if part not in parts(mode):
        raise ValueError(f"unknown part {part} for mode {mode}")
    if part == "common":
        return run_common(mode, progress)
    shape, arg, gi, dof = _parse_part(part)
    res = run_rho_profile(shape, arg, gi, dof, progress)
    return {"part": part, "inputs": _inputs(INPUT_KEYS_PROFILE), "profiles": res["profiles"],
            "diagnostics": {"roots": res["roots"]}}


def _finalize_profile(prof: dict, chi2_cpl: float) -> dict:
    rows = []
    for r in prof["rows"]:
        t5 = r["T5"]
        if t5 is not None:
            t5 = {"delta_chi2": t5["chi2_min"] - chi2_cpl, "q0": t5["q0"]}
        rows.append({k: (t5 if k == "T5" else r[k]) for k in ROW_KEYS})
    return {**{k: prof[k] for k in PROFILE_KEYS if k != "rows"}, "rows": rows}


def assemble(part_results: dict, mode: str = "full") -> dict:
    names = parts(mode)
    missing = [p for p in names if p not in part_results]
    if missing:
        raise ValueError(f"missing parts: {missing}")
    common = part_results["common"]
    chi2_cpl = common["controls"]["chi2_cpl_ref"]
    inputs = {}
    for p in names:
        for k, v in part_results[p]["inputs"].items():
            if inputs.setdefault(k, v) != v:
                raise ValueError(f"input {k} read with two different sha256")
    profiles = []
    for cls in ("UNIV", "GRAV"):
        for p in names[1:]:
            for prof in part_results[p]["profiles"]:
                if prof["class"] == cls:
                    profiles.append(_finalize_profile(prof, chi2_cpl))
    profiles.append(_finalize_profile(common["trace_norm_profile"], chi2_cpl))
    return {"mechanism": MECHANISM, "schema_version": SCHEMA_VERSION, "inputs": dict(sorted(inputs.items())),
            "t4": common["t4"], "profiles": profiles, "controls": dict(common["controls"]),
            "obstruction_bounds": common["obstruction_bounds"]}


def diagnostics(part_results: dict) -> dict:
    """Report-only side numbers (no slot in the results schema): G accuracy, controls detail, f_VP, poles, gate
    comparison, per-root branch and fit detail, the gamma = 0.5 LCDM identity."""
    common = part_results.get("common", {})
    out = dict(common.get("diagnostics", {}))
    roots = {p: r["diagnostics"]["roots"] for p, r in part_results.items() if p != "common"}
    out["roots_by_part"] = roots
    lcdm = common.get("controls", {}).get("chi2_lcdm")
    ident = []
    for p, lst in roots.items():
        if "-g2-" in p:
            for r in lst:
                fit = r.get("fit")
                if fit and fit.get("feasible") and lcdm is not None:
                    ident.append(abs(fit["chi2_min"] - lcdm))
    out["gamma_half_lcdm_identity_max_abs_diff"] = max(ident) if ident else None
    out["gamma_half_lcdm_identity_n_roots"] = len(ident)
    return out


def run(mode: str = "full", progress=print) -> dict:
    return assemble({p: run_part(p, mode, progress) for p in parts(mode)}, mode)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--mode", default="full", choices=("full", "smoke"))
    ap.add_argument("--out", required=True, help="results JSON path (outside the lane for local runs)")
    ap.add_argument("--diagnostics-out", default=None)
    ap.add_argument("--workers", type=int, default=1)
    args = ap.parse_args(argv)
    names = parts(args.mode)
    if args.workers > 1:
        import concurrent.futures as cf
        import multiprocessing as mp
        with cf.ProcessPoolExecutor(max_workers=args.workers, mp_context=mp.get_context("spawn")) as ex:
            futs = {p: ex.submit(run_part, p, args.mode) for p in names}
            results = {p: f.result() for p, f in futs.items()}
    else:
        results = {p: run_part(p, args.mode) for p in names}
    LC.write_json(args.out, assemble(results, args.mode))
    if args.diagnostics_out:
        LC.write_json(args.diagnostics_out, diagnostics(results))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
