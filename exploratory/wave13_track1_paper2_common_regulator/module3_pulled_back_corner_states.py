#!/usr/bin/env python3
"""Wave 13 Track 1, Module 3: pulled-back dynamical corner states and corner-algebra closure.

Brief item 3. We pull the physical (constraint-solving, transverse-traceless) free-graviton vacuum
of linearized gravity back onto a round codimension-2 corner (coordinate sphere r = R at t = 0, TT
gauge) and derive its corner statistics exactly, then test corner-algebra closure under the band-L
regulator, the fuzzy sphere and U_q(sl_2)_k, and compare with Wave 10's imposed corner stiffness.

Units hbar = c = 1, G = l_P^2. Area density n = delta sqrt(q)/sqrt(q) = -h_rr/2 (TT gauge),
expansion kappa = K^(t) = -(1/2) d_t h_rr, intrinsic shear sigma = m^i m^j h_ij = eth^2(eps + i beta).

Exact results checked here (G and R restored):
  * C_l^nn = 4 G / (3 R^2) for every l >= 2 and C_0 = C_1 = 0 (Weber-Schafheitlin), i.e. corner
    white noise with the monopole and dipole removed; position-space Hadamard check of
    <h_rr h_rr>(gamma) = -(16 G/(3 R^2)) (1 + 3 cos gamma)/(4 pi).
  * Cap area variance Var(dA) = (4/3) G R^2 [Omega - Omega^2/(4 pi) - (3 pi/4) sin^4 alpha];
    zero for the full sphere, (pi/3) G R^2 for a hemisphere.
  * C_l^kk = 2 G (l-1)(l+2)/R^4, Im C_l^nk = (4 G/R^3) ((l+2)!/(l-2)!) pi/((2l-1)(2l+1)(2l+3)), and
    the symplectic eigenvalue of each corner mode
        nu_l^2 = (2l-1)^2 (2l+1)^2 (2l+3)^2 / (6 pi^2 (l-1) l^2 (l+1)^2 (l+2))  ->  32/(3 pi^2),
    independent of G and R (every pulled-back corner mode is mixed: nu_l > 1).
  * Corner B-mode shear is pure area-preserving gauge at linear order (exact), so the only
    corner-diffeomorphism invariant of the intrinsic data is Phi = n - Lap(eps).
"""

from __future__ import annotations

import itertools
import math
import sys
import time
from fractions import Fraction
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

PKG_DIR = Path(__file__).resolve().parent
if str(PKG_DIR) not in sys.path:
    sys.path.insert(0, str(PKG_DIR))

import track1_common as tc  # noqa: E402  (sets thread / bytecode discipline before numpy)

import numpy as np  # noqa: E402
import scipy.linalg as la  # noqa: E402
import sympy as sp  # noqa: E402
from numpy.polynomial.legendre import leggauss  # noqa: E402
from scipy import special  # noqa: E402

from track1_common import ExactField  # noqa: E402

OUT_JSON = PKG_DIR / "module3_results.json"


# ----------------------------------------------------------------------------------------------
# Helpers
# ----------------------------------------------------------------------------------------------
def _F(l: int) -> int:
    """(l+2)!/(l-2)! = (l+2)(l+1) l (l-1)."""
    return (l + 2) * (l + 1) * l * (l - 1)


def _panel_nodes(x_max: float, width: float, order: int) -> Tuple[np.ndarray, np.ndarray]:
    """Composite Gauss-Legendre nodes/weights on [0, x_max]."""
    g, w = leggauss(order)
    n_pan = int(math.ceil(x_max / width))
    edges = np.linspace(0.0, n_pan * width, n_pan + 1)
    a, b = edges[:-1, None], edges[1:, None]
    xs = 0.5 * (b - a) * g[None, :] + 0.5 * (b + a)
    ws = 0.5 * (b - a) * w[None, :]
    return xs.ravel(), ws.ravel()


def _fit_slope(x: Sequence[float], y: Sequence[float]) -> float:
    lx, ly = np.log(np.asarray(x, float)), np.log(np.asarray(y, float))
    return float(np.polyfit(lx, ly, 1)[0])


# ----------------------------------------------------------------------------------------------
# 3A. Exact Weber-Schafheitlin integrals and the flat pulled-back area spectrum
# ----------------------------------------------------------------------------------------------
def ws_exact(l: int, p: int) -> sp.Expr:
    """Exact int_0^inf j_l(x)^2 x^(-p) dx via Weber-Schafheitlin (valid for 2l + 2 > p >= 1)."""
    lam = sp.Integer(p + 1)
    nu = sp.Integer(l) + sp.Rational(1, 2)
    val = (sp.pi / 2) * sp.gamma(lam) * sp.gamma(nu + (1 - lam) / 2) / (
        2 ** lam * sp.gamma((1 + lam) / 2) ** 2 * sp.gamma(nu + (1 + lam) / 2))
    return sp.simplify(val)


def ws_closed_forms(l: int) -> Dict[int, sp.Expr]:
    return {1: sp.Rational(1, 2 * l * (l + 1)),
            2: sp.pi / ((2 * l - 1) * (2 * l + 1) * (2 * l + 3)),
            3: sp.Rational(1, 3) * sp.factorial(l - 2) / sp.factorial(l + 2)}


def ws_numeric(l: int, p: int, x_max: float) -> float:
    """Composite Gauss-Legendre on [0, X] with X a multiple of pi (so the leading oscillatory tail
    sin(2X - l pi) vanishes) plus the averaged asymptotic tail: mean j_l^2 = 1/(2x^2) + l(l+1)/(4x^4)."""
    X = 2.0 * math.pi * math.ceil(x_max / (2.0 * math.pi))
    xs, ws = _panel_nodes(X, 0.5 * math.pi, 24)
    f = special.spherical_jn(l, xs) ** 2 * xs ** (-float(p))
    tail = 1.0 / (2.0 * (p + 1) * X ** (p + 1)) + l * (l + 1) / (4.0 * (p + 3) * X ** (p + 3))
    return float(np.sum(ws * f) + tail)


def plane_wave_projection_check(ls: Sequence[int], xs: Sequence[float]) -> Dict[str, Any]:
    """Project the helicity +2 TT wave h_rr = (1/2) sin^2(theta) e^{2 i phi} e^{i x cos(theta)} onto
    Y_l2 numerically and compare |c_l|^2 with pi (2l+1) ((l+2)!/(l-2)!) j_l(x)^2 / x^4."""
    mu, w = leggauss(400)
    rows = []
    worst = 0.0
    for l in ls:
        ylm = tc.swsh_theta(0, l, 2, mu)
        for x in xs:
            f = 0.5 * (1.0 - mu ** 2) * np.exp(1j * x * mu)
            c = 2.0 * math.pi * np.sum(w * ylm * f)
            pred = math.pi * (2 * l + 1) * _F(l) * special.spherical_jn(l, x) ** 2 / x ** 4
            rel = abs(abs(c) ** 2 - pred) / pred
            worst = max(worst, rel)
            rows.append({"l": l, "x": float(x), "abs_c_sq": float(abs(c) ** 2), "predicted": float(pred),
                         "rel_err": float(rel), "phase_over_pi": float(np.angle(c) / math.pi)})
    return {"rows": rows, "max_rel_err": worst}


def hadamard_correlator(gamma: float, n_mu: int = 24, n_phi: int = 32) -> float:
    """<h_rr(R n1) h_rr(R n2)> in units G/R^2 from the equal-time TT Wightman function
    32 pi G int d^3k/((2pi)^3 2k) Pi_{n1 n1 n2 n2}(k) e^{i k.d} = -(2G/(pi^2 d^2)) FP int dOmega Pi/(k.d)^2."""
    s, c = math.sin(0.5 * gamma), math.cos(0.5 * gamma)
    n1, n2 = np.array([s, 0.0, c]), np.array([-s, 0.0, c])
    d_over_R = 2.0 * s  # d = R (n1 - n2) = 2 R sin(gamma/2) x-hat
    mu, wmu = leggauss(n_mu)
    phi = 2.0 * math.pi * np.arange(n_phi) / n_phi

    def G_of(muv: np.ndarray) -> np.ndarray:
        st = np.sqrt(np.clip(1.0 - muv ** 2, 0.0, None))
        kx = muv[:, None] * np.ones_like(phi)[None, :]
        ky = st[:, None] * np.cos(phi)[None, :]
        kz = st[:, None] * np.sin(phi)[None, :]
        k1 = kx * n1[0] + ky * n1[1] + kz * n1[2]
        k2 = kx * n2[0] + ky * n2[1] + kz * n2[2]
        p12 = float(n1 @ n2) - k1 * k2
        p11, p22 = 1.0 - k1 ** 2, 1.0 - k2 ** 2
        pi_val = p12 ** 2 - 0.5 * p11 * p22
        return pi_val.mean(axis=1) * 2.0 * math.pi

    G0 = float(G_of(np.array([0.0]))[0])
    fp = float(np.sum(wmu * (G_of(mu) - G0) / mu ** 2)) - 2.0 * G0
    return -(2.0 / (math.pi ** 2 * d_over_R ** 2)) * fp


def cap_weights(alpha: float, L: int) -> np.ndarray:
    """w_l = int_cap Y_l0 dOmega for l = 0..L (polar cap of half-angle alpha)."""
    c = math.cos(alpha)
    P = [special.eval_legendre(l, c) for l in range(L + 2)]
    w = np.zeros(L + 1)
    w[0] = 2.0 * math.pi * (1.0 - c) / math.sqrt(4.0 * math.pi)
    for l in range(1, L + 1):
        w[l] = 2.0 * math.pi * math.sqrt((2 * l + 1) / (4.0 * math.pi)) * (P[l - 1] - P[l + 1]) / (2 * l + 1)
    return w


def cap_variance_closed(alpha: float) -> float:
    """Var(dA_cap)/(G R^2) = (4/3)[Omega - Omega^2/(4pi) - (3pi/4) sin^4 alpha]."""
    om = 2.0 * math.pi * (1.0 - math.cos(alpha))
    return (4.0 / 3.0) * (om - om ** 2 / (4.0 * math.pi) - 0.75 * math.pi * math.sin(alpha) ** 4)


def area_spectrum_section(fast: bool) -> Dict[str, Any]:
    l_list = list(range(2, 13 if fast else 31))
    x_max = 800.0 if fast else 3000.0
    ws_rows = []
    worst = {1: 0.0, 2: 0.0, 3: 0.0}
    for l in l_list:
        cf = ws_closed_forms(l)
        row: Dict[str, Any] = {"l": l}
        for p in (1, 2, 3):
            ex = ws_exact(l, p)
            assert sp.simplify(ex - cf[p]) == 0, (l, p, ex, cf[p])
            num = ws_numeric(l, p, x_max)
            rel = abs(num - float(cf[p])) / float(cf[p])
            worst[p] = max(worst[p], rel)
            row[f"I_p{p}_exact"] = str(cf[p])
            row[f"I_p{p}_rel_err"] = rel
        ws_rows.append(row)
    # C_l^nn R^2 / G = (8/pi)(1/(2l+1)) * (1/2) * pi (2l+1) F_l * I_3 = 4 F_l I_3 = 4/3 exactly.
    cnn_exact = [sp.simplify(4 * _F(l) * ws_closed_forms(l)[3]) for l in l_list]
    assert all(v == sp.Rational(4, 3) for v in cnn_exact)
    pw = plane_wave_projection_check([2, 3, 5, 8], [1.5, 4.0, 9.0, 20.0, 45.0])
    gammas = [math.pi * f for f in (1 / 6, 1 / 3, 1 / 2, 2 / 3, 5 / 6, 1.0)]
    had = []
    for g in gammas:
        direct = hadamard_correlator(g)
        flat = -(16.0 / 3.0) * (1.0 + 3.0 * math.cos(g)) / (4.0 * math.pi)
        had.append({"gamma_over_pi": g / math.pi, "direct_G_over_R2": direct, "flat_spectrum_prediction": flat,
                    "abs_err": abs(direct - flat)})
    # Cap variances, band-L partial sums (common regulator) and closed form.
    alphas = [math.pi * f for f in (0.05, 0.1, 0.25, 0.5, 0.75, 1.0)]
    L_list = [4, 8, 16, 32, 64, 128, 256, 512, 1024] if not fast else [4, 8, 16, 32, 64, 128]
    caps = []
    for a in alphas:
        w = cap_weights(a, max(L_list))
        part = np.cumsum((4.0 / 3.0) * w ** 2)
        closed = cap_variance_closed(a)
        seq = [float(part[L] - part[1]) for L in L_list]  # l >= 2 only
        errs = [abs(closed - s) for s in seq]
        mono = all(seq[i + 1] >= seq[i] - 1e-15 for i in range(len(seq) - 1))
        caps.append({"alpha_over_pi": a / math.pi, "closed_form_over_GR2": closed, "band_L": L_list,
                     "band_L_partial_sum_over_GR2": seq, "abs_err": errs, "monotone_in_L": mono,
                     "err_slope_vs_L": _fit_slope(L_list[2:], [max(e, 1e-300) for e in errs[2:]])
                     if closed > 0 and errs[-1] > 0 else None})
    hemi = cap_variance_closed(0.5 * math.pi)
    assert abs(hemi - math.pi / 3.0) < 1e-14 and abs(cap_variance_closed(math.pi)) < 1e-13
    small = cap_variance_closed(0.01) / (2.0 * math.pi * (1.0 - math.cos(0.01)))
    local = [{"L": L, "local_variance_times_R2_over_G": ((L + 1) ** 2 - 4) / (3.0 * math.pi),
              "n_corner_area_modes": (L + 1) ** 2 - 4} for L in (2, 4, 8, 16, 32)]
    return {
        "convention": "TT gauge, coordinate sphere r = R at t = 0, n = -h_rr/2, hbar = c = 1, G = l_P^2",
        "C_nn_times_R2_over_G": "4/3 for every l >= 2 (exact); C_0 = C_1 = 0",
        "C_rr_times_R2_over_G": "16/3 for every l >= 2 (exact)",
        "weber_schafheitlin_rows": ws_rows,
        "weber_schafheitlin_max_rel_err": {f"p{p}": worst[p] for p in (1, 2, 3)},
        "plane_wave_projection": pw,
        "position_space_hadamard_check": had,
        "position_space_max_abs_err": max(r["abs_err"] for r in had),
        "cap_area_variance": caps,
        "hemisphere_variance_over_GR2": hemi,
        "full_sphere_variance_over_GR2": cap_variance_closed(math.pi),
        "small_cap_variance_per_area_over_G": small,
        "band_L_local_variance": local,
        "l_list": l_list,
    }


# ----------------------------------------------------------------------------------------------
# 3B. Area-expansion corner modes: exact symplectic spectrum
# ----------------------------------------------------------------------------------------------
def nu_sq_exact(l: int) -> sp.Expr:
    D = (2 * l - 1) * (2 * l + 1) * (2 * l + 3)
    return sp.Rational(D * D, 6 * (l - 1) * l * l * (l + 1) ** 2 * (l + 2)) / sp.pi ** 2


def gaussian_entropy(nu: float) -> float:
    a, b = 0.5 * (nu + 1.0), 0.5 * (nu - 1.0)
    return a * math.log(a) - (b * math.log(b) if b > 0 else 0.0)


def symplectic_section(fast: bool) -> Dict[str, Any]:
    ls = list(range(2, 41 if not fast else 13))
    rows = []
    for l in ls:
        cnn = sp.Rational(4, 3)
        ckk = 2 * (l - 1) * (l + 2)
        im_cnk = 4 * _F(l) * ws_closed_forms(l)[2]
        nu2 = sp.simplify(cnn * ckk / im_cnk ** 2)
        assert sp.simplify(nu2 - nu_sq_exact(l)) == 0
        nu = math.sqrt(float(nu2))
        rows.append({"l": l, "C_kk_R4_over_G": ckk, "Im_C_nk_R3_over_G": str(sp.simplify(im_cnk)),
                     "nu_sq": str(nu2), "nu": nu, "entropy_nats": gaussian_entropy(nu),
                     "stiffness_ratio_Ckk_R2_over_Cnn": 1.5 * (l - 1) * (l + 2)})
    assert all(r["nu"] > 1.0 for r in rows)
    nu_inf = math.sqrt(32.0 / (3.0 * math.pi ** 2))
    s_inf = gaussian_entropy(nu_inf)
    # Independent numeric pipeline: Bessel quadrature for C_kk and Im C_nk.
    x_max = 800.0 if fast else 3000.0
    num_err = 0.0
    for l in ls[:8]:
        ckk_num = 4.0 * _F(l) * ws_numeric(l, 1, x_max)
        imcnk_num = 4.0 * _F(l) * ws_numeric(l, 2, x_max)
        num_err = max(num_err, abs(ckk_num - 2 * (l - 1) * (l + 2)) / (2 * (l - 1) * (l + 2)),
                      abs(imcnk_num - float(4 * _F(l) * ws_closed_forms(l)[2])) / float(4 * _F(l) * ws_closed_forms(l)[2]))
    entropy_band = []
    for L in (4, 8, 16, 32, 40):
        if L > ls[-1]:
            continue
        S = sum((2 * r["l"] + 1) * r["entropy_nats"] for r in rows if r["l"] <= L)
        entropy_band.append({"L": L, "S_band_nats": S, "S_over_(L+1)^2": S / (L + 1) ** 2})
    return {
        "pair": "area density n = -h_rr/2 and expansion kappa = -(1/2) d_t h_rr on the corner",
        "nu_sq_formula": "(2l-1)^2 (2l+1)^2 (2l+3)^2 / (6 pi^2 (l-1) l^2 (l+1)^2 (l+2))",
        "rows": rows,
        "nu_large_l": nu_inf,
        "nu_large_l_exact": "sqrt(32/(3 pi^2))",
        "entropy_per_mode_large_l_nats": s_inf,
        "band_L_corner_entropy": entropy_band,
        "numeric_bessel_cross_check_max_rel_err": num_err,
        "note": ("Different (l, m) are uncorrelated by rotation invariance, so the Gaussian state on the band-L "
                 "corner algebra {n_lm, kappa_lm} has entropy sum_l (2l+1) S(nu_l). G and R cancel in nu_l."),
    }


# ----------------------------------------------------------------------------------------------
# 3C. Shear E/B sector: chirality, parity and the B-mode gauge
# ----------------------------------------------------------------------------------------------
def exact_shear_gauge_checks(L: int = 4) -> Dict[str, Any]:
    """Exact: sdiff gauge sigma = -i eth^2 h (real h) is pure B with beta = -h; gradient gauge
    sigma = eth^2 psi with n = Lap psi is pure E with Phi = n - Lap(eps) = 0."""
    rng = np.random.default_rng(13)
    coeffs: Dict[Tuple[int, int], Any] = {}
    for l in range(0, L + 1):
        coeffs[(l, 0)] = sp.Integer(int(rng.integers(-3, 4)))
        for m in range(1, l + 1):
            re, im = int(rng.integers(-3, 4)), int(rng.integers(-3, 4))
            c = sp.Integer(re) + sp.I * sp.Integer(im)
            coeffs[(l, m)] = c
            coeffs[(l, -m)] = (-1) ** m * sp.conjugate(c)
    h = ExactField(0, coeffs)
    sig = h.eth().eth().scale(-sp.I)
    sigb = sig.conj()
    max_eps, max_beta_dev = sp.Integer(0), sp.Integer(0)
    for (l, m), c in coeffs.items():
        if l < 2:
            continue
        rt = sp.sqrt(_F(l))
        a, ab = sig.c.get((l, m), 0), sigb.c.get((l, m), 0)
        eps = tc.exact_simplify((a + ab) / (2 * rt))
        beta = tc.exact_simplify((a - ab) / (2 * sp.I * rt))
        max_eps = max(max_eps, sp.Abs(eps))
        max_beta_dev = max(max_beta_dev, sp.Abs(tc.exact_simplify(beta + c)))
    low = [k for k in sig.c if k[0] < 2 and sp.simplify(sig.c[k]) != 0]
    psi = h
    sig_g = psi.eth().eth()
    n_g = psi.eth().ethbar()  # ethbar eth = Lap on spin 0 (ordering irrelevant for s = 0 up to sign check)
    lap = ExactField(0, {k: -k[0] * (k[0] + 1) * v for k, v in coeffs.items()})
    lap_dev = max([sp.Abs(tc.exact_simplify(n_g.c.get(k, 0) - lap.c.get(k, 0))) for k in coeffs] + [sp.Integer(0)])
    sigb_g = sig_g.conj()
    max_phi, max_beta_g = sp.Integer(0), sp.Integer(0)
    for (l, m), c in coeffs.items():
        if l < 2:
            continue
        rt = sp.sqrt(_F(l))
        a, ab = sig_g.c.get((l, m), 0), sigb_g.c.get((l, m), 0)
        eps = tc.exact_simplify((a + ab) / (2 * rt))
        beta = tc.exact_simplify((a - ab) / (2 * sp.I * rt))
        phi_inv = tc.exact_simplify(lap.c.get((l, m), 0) + l * (l + 1) * eps)
        max_phi = max(max_phi, sp.Abs(phi_inv))
        max_beta_g = max(max_beta_g, sp.Abs(beta))
    dim_B = (L + 1) ** 2 - 4
    return {
        "band_L": L,
        "sdiff_gauge_E_part_max_abs": str(max_eps),
        "sdiff_gauge_beta_plus_h_max_abs": str(max_beta_dev),
        "l_le_1_shear_components_nonzero": [list(k) for k in low],
        "gradient_gauge_lap_identity_max_abs": str(lap_dev),
        "gradient_gauge_B_part_max_abs": str(max_beta_g),
        "gradient_gauge_Phi_max_abs": str(max_phi),
        "dim_B_sector_band_L": dim_B,
        "dim_sdiff_gauge_orbit_in_B": dim_B,
        "conclusion": ("At linear order every corner B-mode (l >= 2) is an area-preserving gauge direction and the "
                       "gradient gauge moves E and n together; Phi = n - Lap(eps) is the only invariant of the "
                       "pulled-back intrinsic data, and it is parity even."),
        "pass": bool(max_eps == 0 and max_beta_dev == 0 and not low and lap_dev == 0 and max_beta_g == 0 and max_phi == 0),
    }


def shear_spectra_numeric(fast: bool) -> Dict[str, Any]:
    """Regulated E/B, n, Phi spectra of the TT vacuum and of chirally weighted states.
    Spectra in units G/R^2: C^XY_l = (8/(pi (2l+1))) sum_lambda w_lambda int x X conj(Y) e^{-(x eps)^2} dx."""
    ls = list(range(2, 7 if fast else 11))
    eps_list = [0.04, 0.02] if fast else [0.04, 0.02, 0.01]
    out_rows = []
    for eps_R in eps_list:
        x_max = 6.0 / eps_R
        xs, wx = _panel_nodes(x_max, 1.0, 10)
        n_mu = int(x_max) + 120
        mu, wmu = leggauss(n_mu)
        reg = np.exp(-(xs * eps_R) ** 2)
        fn_p = -0.25 * (1.0 - mu ** 2)          # n for helicity +2 (and -2), times e^{+-2 i phi}
        fs_p, fsb_p = 0.25 * (1.0 - mu) ** 2, 0.25 * (1.0 + mu) ** 2
        vecs = []
        keys = []
        for l in ls:
            for hel, m in ((+1, 2), (-1, -2)):
                fs, fsb = (fs_p, fsb_p) if hel > 0 else (fsb_p, fs_p)
                for name, s, f in (("n", 0, fn_p), ("s", 2, fs), ("sb", -2, fsb)):
                    vecs.append(2.0 * math.pi * wmu * tc.swsh_theta(s, l, m, mu) * f)
                    keys.append((l, hel, name))
        V = np.array(vecs).T  # (n_mu, n_vec)
        A = np.zeros((xs.size, V.shape[1]), dtype=complex)
        for i0 in range(0, xs.size, 1500):
            E = np.exp(1j * xs[i0:i0 + 1500, None] * mu[None, :])
            A[i0:i0 + 1500] = E @ V
        col = {k: A[:, i] for i, k in enumerate(keys)}
        for l in ls:
            rt = math.sqrt(_F(l))
            cnn_bessel = 4.0 * _F(l) * float(np.sum(wx * special.spherical_jn(l, xs) ** 2 * xs ** -3.0 * reg))
            comps = {}
            for hel in (+1, -1):
                n_ = col[(l, hel, "n")]
                e_ = (col[(l, hel, "s")] + col[(l, hel, "sb")]) / (2.0 * rt)
                b_ = (col[(l, hel, "s")] - col[(l, hel, "sb")]) / (2.0j * rt)
                comps[hel] = {"n": n_, "e": e_, "b": b_, "phi": n_ + l * (l + 1) * e_}

            def C(X: str, Y: str, wp: float = 1.0, wm: float = 1.0) -> complex:
                tot = 0.0 + 0.0j
                for hel, wt in ((+1, wp), (-1, wm)):
                    tot += wt * np.sum(wx * xs * reg * comps[hel][X] * np.conj(comps[hel][Y]))
                return 8.0 / (math.pi * (2 * l + 1)) * tot

            chi_vals = [0.0, 0.25, 0.5]
            eb_chiral = [C("e", "b", 1.0 + c, 1.0 - c) for c in chi_vals]
            out_rows.append({
                "eps_over_R": eps_R, "l": l,
                "C_nn": C("n", "n").real, "C_nn_bessel_reference": cnn_bessel,
                "C_ee": C("e", "e").real, "C_bb": C("b", "b").real,
                "C_phiphi": C("phi", "phi").real, "C_ne": C("n", "e").real,
                "C_eb_vacuum_abs": abs(C("e", "b")), "C_nb_vacuum_abs": abs(C("n", "b")),
                "C_eb_chiral_re": [z.real for z in eb_chiral], "C_eb_chiral_im": [z.imag for z in eb_chiral],
                "chi_values": chi_vals,
            })
    # Diagnostics: C_nn -> 4/3 as eps -> 0; vacuum parity; chiral linearity; log growth of C_bb.
    best = [r for r in out_rows if r["eps_over_R"] == min(eps_list)]
    cnn_dev = max(abs(r["C_nn"] - 4.0 / 3.0) for r in best)
    pipe_err = max(abs(r["C_nn"] - r["C_nn_bessel_reference"]) / r["C_nn_bessel_reference"] for r in out_rows)
    cnn_mono = all(
        next(r["C_nn"] for r in out_rows if r["l"] == l and r["eps_over_R"] == eps_list[i + 1])
        >= next(r["C_nn"] for r in out_rows if r["l"] == l and r["eps_over_R"] == eps_list[i])
        for l in ls for i in range(len(eps_list) - 1))
    parity = max(max(r["C_eb_vacuum_abs"], r["C_nb_vacuum_abs"]) for r in out_rows)
    scale = max(r["C_bb"] for r in out_rows)
    lin = 0.0
    for r in out_rows:
        z = np.array(r["C_eb_chiral_re"]) + 1j * np.array(r["C_eb_chiral_im"])
        lin = max(lin, abs(z[2] - 2.0 * z[1]) / max(abs(z[2]), 1e-300))
    growth = {}
    for name in ("C_bb", "C_ee", "C_phiphi", "C_nn"):
        per_l = []
        for l in ls:
            vals = [next(r[name] for r in out_rows if r["l"] == l and r["eps_over_R"] == e) for e in eps_list]
            per_l.append(float(np.polyfit(np.log(1.0 / np.array(eps_list)), np.array(vals), 1)[0]))
        growth[name] = {"l": ls, "dC_dlog_inv_eps": per_l}
    return {
        "rows": out_rows, "l_list": ls, "eps_list": eps_list,
        "C_nn_dev_from_4_over_3_at_smallest_eps": cnn_dev,
        "C_nn_projection_pipeline_vs_bessel_rel_err": pipe_err,
        "C_nn_increases_toward_4_over_3_as_eps_decreases": cnn_mono,
        "vacuum_parity_odd_max_abs": parity,
        "vacuum_parity_odd_relative": parity / scale,
        "chiral_C_eb_linearity_defect": lin,
        "log_growth": growth,
        "note": ("n is UV finite (C_nn -> 4/3 G/R^2); intrinsic shear E/B and Phi spectra grow with log(R/eps): the "
                 "corner shear is not a UV-finite pulled-back observable without smearing. Vacuum C_eb = C_nb = 0 "
                 "by parity; a helicity imbalance w = 1 +- chi gives C_eb linear in chi, but beta is pure sdiff "
                 "gauge at linear order, so this chirality is not a corner-diffeomorphism invariant."),
    }


def scalar_mode_negative_control(fast: bool) -> Dict[str, Any]:
    """Negative control: a trace (conformal-type) polarization h_ij = sqrt(16 pi G) phi delta_ij pulls back to
    n = sqrt(16 pi G) phi with C_l^nn = sign * (16 G/R^2) int x j_l^2 e^{-(x eps)^2} dx: nonzero at l = 0,
    log-UV divergent, and negative for the wrong-sign (conformal) kinetic term."""
    eps_list = [0.04, 0.02, 0.01, 0.005] if not fast else [0.04, 0.02, 0.01]
    rows = []
    for eps_R in eps_list:
        xs, wx = _panel_nodes(8.0 / eps_R, 0.5, 12)
        reg = np.exp(-(xs * eps_R) ** 2)
        vals = [float(16.0 * np.sum(wx * xs * special.spherical_jn(l, xs) ** 2 * reg)) for l in range(0, 5)]
        rows.append({"eps_over_R": eps_R, "C_nn_l0_to_4_physical_sign": vals,
                     "C_nn_l0_to_4_conformal_sign": [-v for v in vals]})
    slope0 = float(np.polyfit(np.log(1.0 / np.array(eps_list)), [r["C_nn_l0_to_4_physical_sign"][0] for r in rows], 1)[0])
    return {"rows": rows, "l0_growth_per_log_inv_eps": slope0, "expected_growth": 8.0,
            "conclusion": ("A monopole area fluctuation needs a non-TT scalar sector; the only such sector in GR is "
                           "the constrained conformal mode, whose wrong sign would make Var(dA_0) negative. The "
                           "constraint-solving TT state has Var(dA_0) = 0 exactly.")}


def coulomb_monopole_control() -> Dict[str, Any]:
    """Gauss-law (Coulombic) monopole: isotropic linearized Schwarzschild h_ij = (2GM/r) delta_ij gives
    n = 2GM/R and dA = 8 pi G M R, the single-Hamiltonian identification A = A0 + 8 pi G R H (gauge dependent:
    zero in areal gauge)."""
    G, M, R = sp.symbols("G M R", positive=True)
    h_tan = 2 * G * M / R
    n = sp.Rational(1, 2) * (h_tan + h_tan)
    dA = sp.simplify(4 * sp.pi * R ** 2 * n)
    return {"n": str(n), "dA_isotropic_gauge": str(dA), "matches_8piGRM": bool(sp.simplify(dA - 8 * sp.pi * G * M * R) == 0),
            "dA_areal_gauge": "0",
            "note": ("The l = 0 corner area is fixed by the Gauss-law (Coulombic) energy, not by the radiative TT "
                     "state; its value is gauge dependent until the corner is specified invariantly.")}


# ----------------------------------------------------------------------------------------------
# 3D. Corner-algebra closure: band-L Poisson bracket, fuzzy sphere, U_q(sl_2)_k
# ----------------------------------------------------------------------------------------------
def _pb_exact(a: ExactField, b: ExactField) -> ExactField:
    return (a.eth().mul(b.ethbar()) - a.ethbar().mul(b.eth())).scale(1 / (2 * sp.I))


def _max_abs_field(f: ExactField) -> sp.Expr:
    vals = [sp.Abs(tc.exact_simplify(v)) for v in f.c.values()]
    return max(vals) if vals else sp.Integer(0)


def _jacobiator_rows(trip: Sequence[Tuple[ExactField, ExactField, ExactField]], L_list: Sequence[int]) -> Dict[str, Any]:
    rows = {}
    for L in L_list:
        J = ExactField(0, {})
        flux = ExactField(0, {})
        for a, b, c in trip:
            bc = _pb_exact(b, c)
            J = J + _pb_exact(a, bc.project(L)).project(L)
            flux = flux + _pb_exact(a, bc.complement(L)).project(L)
        J_norm = tc.exact_simplify(tc.exact_inner(J, J))
        rows[f"L{L}"] = {"jacobiator_norm_sq_exact": str(J_norm), "jacobiator_norm_sq": float(J_norm),
                         "flux_identity_residual": str(_max_abs_field(J + flux))}
    full = ExactField(0, {})
    for a, b, c in trip:
        full = full + _pb_exact(a, _pb_exact(b, c))
    rows["continuum_jacobi_residual"] = str(_max_abs_field(full))
    return rows


def exact_band_jacobiator() -> Dict[str, Any]:
    """Exact Jacobiator of the band-L truncated Poisson bracket {a,b}_L = P_L{a,b} on spin-0 corner data.
    J_L = sum_cyc P_L{a, P_L{b,c}} = -sum_cyc P_L{a, Q_L{b,c}} (Q-flux form) because the continuum bracket obeys
    Jacobi exactly."""
    quad = (ExactField(0, {(2, 0): 1}), ExactField(0, {(2, 1): 1, (2, -1): -1}), ExactField(0, {(2, 2): 1, (2, -2): 1}))
    octu = (ExactField(0, {(3, 0): 1}), ExactField(0, {(2, 1): 1, (2, -1): -1}), ExactField(0, {(3, 2): 1, (3, -2): 1}))

    def real_field(modes: Sequence[Tuple[int, int, int]]) -> ExactField:
        """Real field from (l, m, integer amplitude) with m >= 0, completed by the reality condition."""
        co: Dict[Tuple[int, int], Any] = {}
        for l, m, a in modes:
            co[(l, m)] = sp.Integer(a)
            if m > 0:
                co[(l, -m)] = (-1) ** m * sp.Integer(a)
        return ExactField(0, co)

    gen = (real_field([(1, 1, 1), (3, 0, 2)]), real_field([(2, 2, 1), (3, 1, -1)]), real_field([(2, 0, 1), (3, 3, 1)]))
    q_rows = _jacobiator_rows([quad, quad[1:] + quad[:1], quad[2:] + quad[:2]], [2])
    o_rows = _jacobiator_rows([octu, octu[1:] + octu[:1], octu[2:] + octu[:2]], [3, 4, 5])
    g_rows = _jacobiator_rows([gen, gen[1:] + gen[:1], gen[2:] + gen[:2]], [3, 4, 5])
    flux_ok = all(r["flux_identity_residual"] == "0" for d in (q_rows, o_rows, g_rows) for k, r in d.items()
                  if k.startswith("L"))
    ok = (q_rows["L2"]["jacobiator_norm_sq"] == 0.0 and o_rows["L4"]["jacobiator_norm_sq"] > 0.0
          and g_rows["L3"]["jacobiator_norm_sq"] > 0.0 and g_rows["L4"]["jacobiator_norm_sq"] > 0.0
          and o_rows["L5"]["jacobiator_norm_sq"] == 0.0 and g_rows["L5"]["jacobiator_norm_sq"] == 0.0 and flux_ok
          and all(d["continuum_jacobi_residual"] == "0" for d in (q_rows, o_rows, g_rows)))
    return {
        "quadrupole_band2": q_rows,
        "octupole_triple_bands_3_4_5": o_rows,
        "generic_band3_triple_bands_3_4_5": g_rows,
        "pass": bool(ok),
        "statement": ("Quadrupole data at L = 2 close exactly: the l = 1 part of a quadrupole bracket is the matrix "
                      "commutator of the quadrupole tensors, so the band-2 truncation of V_1 + V_2 is an 8-dimensional "
                      "Lie algebra. Generic band-3 data violate Jacobi at L = 3 and L = 4 by exactly minus the cyclic "
                      "Q-flux sum P_L{a, Q_L{b,c}}; at L = 5 the brackets are exact on the data and Jacobi is restored. "
                      "The structured octupole triple closes at L = 3 and fails only at L = 4."),
    }


def numeric_band_jacobiator(fast: bool) -> Dict[str, Any]:
    L_list = [3, 4, 5, 6, 8, 10, 12] if not fast else [3, 4, 6, 8]
    Lg = max(L_list)
    grid = tc.SpinGrid(n_x=2 * Lg + 8, n_phi=4 * Lg + 8, band=2 * Lg + 2, spins=(-1, 0, 1))
    X, PH = np.meshgrid(grid.x, grid.phi, indexing="ij")
    st = np.sqrt(1.0 - X ** 2)
    funcs = [np.exp(0.7 * X), np.exp(0.6 * st * np.cos(PH)) * (1 + 0.2 * X), np.exp(0.5 * st * np.sin(PH) - 0.3 * X ** 2)]
    base = [grid.analyse(0, F) for F in funcs]

    def synth0(c):
        return grid.synth(0, c)

    def pb(ca, cb, L):
        ea, eb = grid.synth(1, grid.eth_coeff(0, ca)), grid.synth(-1, grid.ethbar_coeff(0, cb))
        fa, fb = grid.synth(-1, grid.ethbar_coeff(0, ca)), grid.synth(1, grid.eth_coeff(0, cb))
        return grid.analyse(0, (ea * eb - fa * fb) / 2j, band=L)

    rows = []
    for L in L_list:
        c = [np.where(grid.l_of(0) <= L, b, 0.0) for b in base]
        J = pb(c[0], pb(c[1], c[2], L), L) + pb(c[1], pb(c[2], c[0], L), L) + pb(c[2], pb(c[0], c[1], L), L)
        scale = np.linalg.norm(pb(c[0], pb(c[1], c[2], L), L))
        rows.append({"L": L, "jacobiator_norm": float(np.linalg.norm(J)), "relative": float(np.linalg.norm(J) / scale)})
    rel = [r["relative"] for r in rows]
    return {"rows": rows, "monotone_decrease": all(rel[i + 1] <= rel[i] * 1.0001 for i in range(len(rel) - 1)),
            "log_rate_per_L": float(np.polyfit([r["L"] for r in rows], np.log(rel), 1)[0])}


def _spin_mats(j: float) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    d = int(round(2 * j)) + 1
    m = j - np.arange(d)
    jp = np.zeros((d, d))
    for i in range(1, d):
        jp[i - 1, i] = math.sqrt(j * (j + 1) - m[i] * (m[i] + 1))
    jx = 0.5 * (jp + jp.T)
    jy = -0.5j * (jp - jp.T)
    jz = np.diag(m)
    return jx, jy, jz


def fuzzy_sphere_bracket(fast: bool) -> Dict[str, Any]:
    """Fuzzy sphere X_a = J_a/sqrt(j(j+1)): Jacobi exact for matrix commutators, while
    [f^, g^] - i theta_N {f,g}^ for quadrupole symbols vanishes only as N -> infinity."""
    rng = np.random.default_rng(7)

    def tl(seed_mat):
        s = 0.5 * (seed_mat + seed_mat.T)
        return s - np.trace(s) / 3.0 * np.eye(3)

    c, dmat = tl(rng.normal(size=(3, 3))), tl(rng.normal(size=(3, 3)))
    eps3 = np.zeros((3, 3, 3))
    eps3[0, 1, 2] = eps3[1, 2, 0] = eps3[2, 0, 1] = 1.0
    eps3[0, 2, 1] = eps3[2, 1, 0] = eps3[1, 0, 2] = -1.0
    # {f, g} for f = c_ab x_a x_b, g = d_cd x_c x_d with {x_a, x_b} = eps_abk x_k:
    T = 4.0 * np.einsum("ab,cd,bdk->ack", c, dmat, eps3)
    N_list = [4, 6, 8, 12, 16, 24, 32, 48] if not fast else [4, 8, 16, 32]
    rows = []
    for N in N_list:
        j = 0.5 * (N - 1)
        J = _spin_mats(j)
        th = 1.0 / math.sqrt(j * (j + 1))
        Xs = [Ja * th for Ja in J]

        def sym2(a, b):
            return 0.5 * (Xs[a] @ Xs[b] + Xs[b] @ Xs[a])

        def sym3(a, b, k):
            ps = list(itertools.permutations((a, b, k)))
            return sum(Xs[p[0]] @ Xs[p[1]] @ Xs[p[2]] for p in ps) / 6.0

        fh = sum(c[a, b] * sym2(a, b) for a in range(3) for b in range(3))
        gh = sum(dmat[a, b] * sym2(a, b) for a in range(3) for b in range(3))
        pbh = sum(T[a, b, k] * sym3(a, b, k) for a in range(3) for b in range(3) for k in range(3))
        comm = fh @ gh - gh @ fh
        err = np.linalg.norm(comm - 1j * th * pbh) / np.linalg.norm(th * pbh)
        su2 = max(np.max(np.abs(Xs[0] @ Xs[1] - Xs[1] @ Xs[0] - 1j * th * Xs[2])),
                  np.max(np.abs(sum(Xa @ Xa for Xa in Xs) - np.eye(N))))
        A, B, Cm = fh, gh, pbh
        jac = (A @ (B @ Cm - Cm @ B) - (B @ Cm - Cm @ B) @ A + B @ (Cm @ A - A @ Cm) - (Cm @ A - A @ Cm) @ B
               + Cm @ (A @ B - B @ A) - (A @ B - B @ A) @ Cm)
        rows.append({"N": N, "theta_N": th, "bracket_rel_err": float(err), "su2_and_radius_residual": float(su2),
                     "matrix_jacobi_residual": float(np.max(np.abs(jac)))})
    slope = _fit_slope([r["N"] for r in rows[-4:]], [r["bracket_rel_err"] for r in rows[-4:]])
    return {"rows": rows, "bracket_err_slope_vs_N": slope,
            "max_matrix_jacobi_residual": max(r["matrix_jacobi_residual"] for r in rows),
            "statement": ("The fuzzy sphere keeps an exact Lie algebra (Jacobi to round-off) and deforms the bracket; "
                          "the band-L Galerkin bracket is exact on band-limited data but breaks Jacobi by a Q-flux.")}


def uq_corner_algebra(fast: bool) -> Dict[str, Any]:
    m2a = tc.import_isolated(tc.WAVE10_DIR / "module2a_qdeformed_corner_stiffness.py", "w10_module2a",
                             extra_paths=(tc.WAVE4_DIR, tc.WAVE5_CORNER_DIR))
    k_list = [4, 6, 8, 12, 16, 32] if fast else [4, 6, 8, 12, 16, 32, 64, 128]
    rel_err = 0.0
    defect_rows = []
    for k in k_list:
        for two_j in range(1, min(k, 6) + 1):
            ir = m2a.build_uq_irrep(0.5 * two_j, k)
            rel_err = max(rel_err, ir["comm_err"], ir["k_conj_err"], ir["casimir_err"], ir["herm_err"], ir["radius_err"])
        for two_j in (2, 4):
            if two_j > k:
                continue
            ir = m2a.build_uq_irrep(0.5 * two_j, k)
            L1, L2, L3 = ir["L1"], ir["L2"], ir["L3"]
            d = np.linalg.norm(L1 @ L2 - L2 @ L1 - 1j * L3) / np.linalg.norm(L3)
            defect_rows.append({"k": k, "two_j": two_j, "su2_commutator_defect_rel": float(d)})
    slopes = {}
    for two_j in (2, 4):
        rr = [r for r in defect_rows if r["two_j"] == two_j and r["k"] >= 16]
        if len(rr) >= 2:
            slopes[f"two_j_{two_j}"] = _fit_slope([r["k"] + 2 for r in rr], [r["su2_commutator_defect_rel"] for r in rr])
    # Coproduct homomorphism and Casimir spectrum on V_j1 x V_j2.
    cop_err, cas_rows = 0.0, []
    for k in (4, 6, 8):
        q = np.exp(1j * math.pi / (k + 2))
        for tj1 in range(1, k + 1):
            for tj2 in range(1, k + 1):
                if tj1 + tj2 > 8:
                    continue
                a, b = m2a.build_uq_irrep(0.5 * tj1, k), m2a.build_uq_irrep(0.5 * tj2, k)
                Ka, Kb = a["K"], b["K"]
                Kai, Kbi = np.linalg.inv(Ka), np.linalg.inv(Kb)
                DK = np.kron(Ka, Kb)
                DKi = np.kron(Kai, Kbi)
                DJp = np.kron(a["Jp"], Kb) + np.kron(Kai, b["Jp"])
                DJm = np.kron(a["Jm"], Kb) + np.kron(Kai, b["Jm"])
                e1 = np.max(np.abs(DJp @ DJm - DJm @ DJp - (DK @ DK - DKi @ DKi) / (q - 1 / q)))
                e2 = np.max(np.abs(DK @ DJp @ DKi - q * DJp))
                cop_err = max(cop_err, float(e1), float(e2))
                Hq = (DK - DKi) / (q - 1 / q)
                Hp1 = (q * DK - DKi / q) / (q - 1 / q)
                Cas = DJm @ DJp + Hq @ Hp1
                ev, V = np.linalg.eig(Cas)
                cond = float(np.linalg.cond(V))
                j1, j2 = 0.5 * tj1, 0.5 * tj2
                expect = []
                jj = abs(j1 - j2)
                while jj <= j1 + j2 + 1e-9:
                    val = tc.q_number(jj, k) * tc.q_number(jj + 1, k)
                    expect += [val] * int(round(2 * jj + 1))
                    jj += 1.0
                dev = float(np.max(np.abs(np.sort(ev.real) - np.sort(expect)))) + float(np.max(np.abs(ev.imag)))
                cas_rows.append({"k": k, "two_j1": tj1, "two_j2": tj2, "within_level": bool(tj1 + tj2 <= k),
                                 "casimir_spectrum_dev": dev, "eigvec_condition": cond,
                                 "semisimple": bool(cond < 1e8)})
    # Fusion quantum-dimension sum rule d_j1 d_j2 = sum_{j=|j1-j2|}^{min(j1+j2, k-j1-j2)} d_j.
    fus_err = 0.0
    for k in k_list:
        for tj1 in range(0, k + 1):
            for tj2 in range(0, k + 1):
                lhs = tc.q_number(tj1 + 1, k) * tc.q_number(tj2 + 1, k)
                lo, hi = abs(tj1 - tj2), min(tj1 + tj2, 2 * k - tj1 - tj2)
                rhs = sum(tc.q_number(t + 1, k) for t in range(lo, hi + 1, 2))
                fus_err = max(fus_err, abs(lhs - rhs))
    within = [r for r in cas_rows if r["within_level"]]
    beyond = [r for r in cas_rows if not r["within_level"]]
    return {
        "irrep_relation_max_err": rel_err,
        "q_fuzzy_su2_defect_rows": defect_rows,
        "q_fuzzy_defect_slope_vs_k_plus_2": slopes,
        "coproduct_homomorphism_max_err": cop_err,
        "tensor_casimir_rows": cas_rows,
        "casimir_dev_within_level_max": max(r["casimir_spectrum_dev"] for r in within),
        "all_within_level_semisimple": all(r["semisimple"] for r in within),
        "beyond_level_nonsemisimple_count": sum(1 for r in beyond if not r["semisimple"]),
        "beyond_level_count": len(beyond),
        "fusion_quantum_dimension_max_err": fus_err,
        "k_list": k_list,
    }


def band_level_bridge() -> Dict[str, Any]:
    """Identify the corner band with the U_q level: Mat_N = V_j x V_j = sum_{l<=2j} V_l, truncated fusion keeps
    l <= min(2j, k - 2j), so the q-fuzzy corner carries l <= floor(k/2)."""
    rows = []
    for k in (4, 6, 8, 12, 16, 32):
        L = k // 2
        q_modes = sum(tc.q_number(2 * l + 1, k) for l in range(2, L + 1))
        cl_modes = (L + 1) ** 2 - 4
        rows.append({"k": k, "L_max": L, "classical_area_modes": cl_modes, "quantum_dimension_area_modes": q_modes,
                     "local_area_variance_R2_over_G_classical": cl_modes / (3.0 * math.pi),
                     "local_area_variance_R2_over_G_quantum": q_modes / (3.0 * math.pi),
                     "all_quantum_dimensions_positive": all(tc.q_number(2 * l + 1, k) > 0 for l in range(0, L + 1))})
    return {"rows": rows}


# ----------------------------------------------------------------------------------------------
# 3E. Comparison with Wave 10's imposed corner stiffness
# ----------------------------------------------------------------------------------------------
def wave10_comparison(fast: bool) -> Dict[str, Any]:
    m2a = tc.import_isolated(tc.WAVE10_DIR / "module2a_qdeformed_corner_stiffness.py", "w10_module2a",
                             extra_paths=(tc.WAVE4_DIR, tc.WAVE5_CORNER_DIR))
    level_k, g0, acs = 8, 1.0, 0.8
    ref = m2a.verify_quantum_ladder_r_invariance(level_k=level_k, g_0=g0, alpha_cs=acs)
    hbar, gamma_j = 0.05, 4.0
    gamma_0, gamma_eta1, a_bar = ref["gamma_SU2_k"], ref["gamma_eta1"], ref["a_bar_over_lP2"]
    cq = math.cos(math.pi / (level_k + 2))
    rows = []
    for r_star in ((1.0, 2.0, 4.0) if fast else (1.0, 2.0, 4.0, 8.0)):
        n_punc = 4.0 * math.pi * r_star ** 2 / a_bar
        g_eff = n_punc * gamma_eta1 * cq ** 2
        k_eta, k_a = 0.25 * g_eff * gamma_0 ** 2, gamma_j / r_star ** 2
        da_w = ((hbar ** 2) * k_eta / (4.0 * k_a)) ** 0.25
        step = 0.5 * gamma_0 * hbar
        half = max(24, int(math.ceil(7.0 * da_w / step)))
        a_lad, chi_h, _ = m2a.bc.build_spin_ladder_area_ops(2 * half, hbar, gamma_0, level_k=None)
        dim = a_lad.shape[0]
        da = a_lad - float(np.real(a_lad[half, half])) * np.eye(dim)
        h_lad = 0.5 * gamma_j * (da @ da) / r_star ** 2 + 0.5 * g_eff * (2.0 * np.eye(dim) - chi_h)
        ev, vec = la.eigh(0.5 * (h_lad + h_lad.conj().T))
        g = vec[:, 0]
        mean = float(np.real(np.conj(g) @ da @ g))
        var = float(np.real(np.conj(g) @ da @ da @ g)) - mean ** 2
        rho = np.outer(g, np.conj(g))
        purity = float(np.real(np.trace(rho @ rho)))
        hemi = (math.pi / 3.0) * r_star ** 2
        rows.append({"R_star": r_star, "monopole_var_dA": var, "harmonic_da_w_sq": da_w ** 2,
                     "var_over_hbar": var / hbar, "pulled_back_monopole_var": 0.0,
                     "pulled_back_hemisphere_var_over_hbar": hemi,
                     "ratio_W10_monopole_to_pulled_back_hemisphere": (var / hbar) / hemi,
                     "ground_state_purity": purity, "gap": float(ev[1] - ev[0])})
    expo = _fit_slope([r["R_star"] for r in rows], [r["monopole_var_dA"] for r in rows])
    ratio = float(np.mean([r["ratio_W10_monopole_to_pulled_back_hemisphere"] for r in rows]))
    return {
        "wave10_reference": {"level_k": level_k, "g_0": g0, "alpha_CS": acs, "gamma_J": gamma_j, "hbar": hbar,
                             "gamma_SU2_k": gamma_0, "gamma_eta1": gamma_eta1, "a_bar_over_lP2": a_bar,
                             "max_quantum_gap_R_drift": ref["max_quantum_gap_R_drift"]},
        "rows": rows,
        "monopole_variance_exponent_vs_R": expo,
        "mean_ratio_to_hemisphere": ratio,
        "gamma_J_matching_hemisphere": gamma_j * ratio ** 2,
        "gamma_J_matching_monopole": "infinite (pulled-back monopole variance is exactly zero)",
        "verdict": ("Wave 10 imposes its whole stiffness on the l = 0 area mode, which the constraint-solving TT pullback "
                    "leaves exactly empty; the pullback instead puts area noise in l >= 2 with C_l^nn = 4G/(3R^2) and "
                    "an l-dependent stiffness ratio C_kk R^2/C_nn = 3(l-1)(l+2)/2. Both are scale free (R independent), "
                    "consistent with Wave 10's R_* invariance, but gamma_J = 4 is not derived by the pullback."),
    }


# ----------------------------------------------------------------------------------------------
# Driver
# ----------------------------------------------------------------------------------------------
def run_module3(write_outputs: bool = True, log_decision: bool = False, fast: bool = False) -> Dict[str, Any]:
    t0 = time.time()
    area = area_spectrum_section(fast)
    symp = symplectic_section(fast)
    gauge = exact_shear_gauge_checks(L=3 if fast else 4)
    shear = shear_spectra_numeric(fast)
    neg = scalar_mode_negative_control(fast)
    coul = coulomb_monopole_control()
    jac_exact = exact_band_jacobiator()
    jac_num = numeric_band_jacobiator(fast)
    fuzzy = fuzzy_sphere_bracket(fast)
    uq = uq_corner_algebra(fast)
    bridge = band_level_bridge()
    w10 = wave10_comparison(fast)
    checks = {
        "weber_schafheitlin_numeric": max(area["weber_schafheitlin_max_rel_err"].values()) < 1e-7,
        "plane_wave_projection": area["plane_wave_projection"]["max_rel_err"] < 1e-9,
        "position_space_flat_spectrum": area["position_space_max_abs_err"] < 1e-12,
        "cap_variance_monotone_band_L": all(c["monotone_in_L"] for c in area["cap_area_variance"]),
        "nu_above_one": all(r["nu"] > 1.0 for r in symp["rows"]),
        "symplectic_numeric": symp["numeric_bessel_cross_check_max_rel_err"] < 1e-7,
        "shear_gauge_exact": gauge["pass"],
        "regulated_C_nn_pipeline": (shear["C_nn_projection_pipeline_vs_bessel_rel_err"] < 1e-8
                                    and shear["C_nn_increases_toward_4_over_3_as_eps_decreases"]),
        "vacuum_parity": shear["vacuum_parity_odd_relative"] < 1e-10,
        "chiral_linearity": shear["chiral_C_eb_linearity_defect"] < 1e-10,
        "scalar_control_monopole_nonzero": neg["rows"][-1]["C_nn_l0_to_4_physical_sign"][0] > 1.0,
        "coulomb_monopole": coul["matches_8piGRM"],
        "exact_jacobiator": jac_exact["pass"],
        "numeric_jacobiator_decreasing": jac_num["monotone_decrease"],
        "fuzzy_jacobi_exact": fuzzy["max_matrix_jacobi_residual"] < 1e-10,
        "uq_relations": uq["irrep_relation_max_err"] < 1e-10 and uq["coproduct_homomorphism_max_err"] < 1e-10,
        "uq_fusion": uq["fusion_quantum_dimension_max_err"] < 1e-10,
        "uq_semisimple_within_level": uq["all_within_level_semisimple"] and uq["casimir_dev_within_level_max"] < 1e-8,
        "wave10_monopole_scales_as_area": abs(w10["monopole_variance_exponent_vs_R"] - 2.0) < 0.05,
    }
    payload = {
        "module": "module3_pulled_back_corner_states",
        "pulled_back_area_spectrum": area,
        "area_expansion_symplectic_spectrum": symp,
        "shear_gauge_exact": gauge,
        "shear_spectra_regulated": shear,
        "scalar_mode_negative_control": neg,
        "coulomb_monopole_control": coul,
        "band_L_jacobiator_exact": jac_exact,
        "band_L_jacobiator_numeric": jac_num,
        "fuzzy_sphere_bracket": fuzzy,
        "uq_corner_algebra": uq,
        "band_level_bridge": bridge,
        "wave10_comparison": w10,
        "checks": checks,
        "all_checks_pass": bool(all(checks.values())),
        "runtime_seconds": time.time() - t0,
        "scope_note": ("Linearized gravity, Minkowski vacuum, TT gauge, coordinate-sphere corner at t = 0. The pulled-back "
                       "statistics are exact for that state and corner; they are gauge dependent until the corner is "
                       "defined invariantly, ignore graviton self-interaction (the second-order Coulombic monopole), "
                       "and do not quantize corner edge modes. Corner-algebra checks are finite-dimensional."),
    }
    if write_outputs:
        tc.save_json_strict(OUT_JSON, payload)
    if log_decision:
        tc.append_decision(
            "module3",
            "Pulled the TT free-graviton vacuum back onto a round corner and tested band-L, fuzzy and U_q corner algebras",
            "Brief item 3: compare pulled-back area and chirality fluctuations with Wave 10's imposed corner stiffness",
            "module3_results.json: pulled_back_area_spectrum, area_expansion_symplectic_spectrum, wave10_comparison",
            (f"C_l^nn = 4G/(3R^2) for l >= 2, C_0 = C_1 = 0; nu_l -> sqrt(32/(3 pi^2)) = {symp['nu_large_l']:.6f}; "
             f"B-modes pure gauge; band-2 Jacobiator = -Q-flux; Wave 10 gamma_J = 4 not derived; all checks "
             f"{'pass' if payload['all_checks_pass'] else 'FAIL'}"),
        )
    return payload


if __name__ == "__main__":
    res = run_module3(write_outputs=True, log_decision=False)
    print("all_checks_pass:", res["all_checks_pass"])
    for k, v in res["checks"].items():
        print(f"  {k}: {v}")
    print("runtime_seconds:", round(res["runtime_seconds"], 2))
