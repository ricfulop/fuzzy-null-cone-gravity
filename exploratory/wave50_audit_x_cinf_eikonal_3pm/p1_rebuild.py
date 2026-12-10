"""W50-XCINF-EIKONAL Probe 1: independent high-precision rebuild of the W49 C-infinity model quantities.

Rebuilt here from the model definitions, without importing any W49 or W47 module into this process:
  * the Friedrichs-bump normalisation Z, endpoint densities and moments m_k (mpmath, 80 digits);
  * the Stieltjes / principal-value transform S(w) of rho (mpmath quadrature, 70+ digits);
  * the Virasoro-Shapiro residues along t = -s theta (exact rationals in theta);
  * the low-energy couplings by double Cauchy extraction from the full smeared amplitude (arb balls, 80 digits);
  * the J = 2 level weights c_2[n], n = 1..250 (exact rationals, python-flint);
  * the J = 2 partial-wave coefficients of hh_pp, gg_pm, psipsi_pm and scalar at the five species horizons
    (an independent x-cell x theta tensor projection in arb balls with exact pole subtraction);
  * tau_2, the 4-state unitarity criterion and its root in m (mpmath, 70 digits).

W49 values come from its committed results or from isolated child processes (python -I -B through the pinned
toolchain) that run the pinned W49 code inside a fresh clone of the audited merge commit.  The checks are finite
numerical and exact-arithmetic checks of the W49 model as implemented; they establish nothing beyond that model.

Usage: local.sh -W error exploratory/wave50_audit_x_cinf_eikonal_3pm/p1_rebuild.py [--check]
  default  full rebuild; writes results/p1_rebuild.json and the exact/high-precision cache results/p1_cache/
  --check  recomputes the fast parts and one horizon's partial waves, verifies them against the cache, then
           reassembles results/p1_rebuild.json from the cache (byte-identical to the full run).
"""
import argparse
from fractions import Fraction
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import flint
import mpmath as mp

sys.set_int_max_str_digits(0)

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
RESULTS = HERE / "results"
CACHE = RESULTS / "p1_cache"
W49_REL = "exploratory/wave49_cinf_eikonal_3pm_bridge"
W47_REL = "exploratory/wave47_fermionscat_r2_clean_sm48_w261r2"
AUDITED_MERGE = "731667c77a853149b5156509b66de45c74ccb138"
SCRATCH_ROOT = Path(os.environ.get("W50_SCRATCH_ROOT", tempfile.gettempdir()))

DPS = 70
ARB_DPS = 80
MP_GEV = 2435360000000000000
HORIZONS = ("10.5", "20.5", "40.5", "60.5", "100.5")
N_LEVELS = 250
RES_THETAS = ("0.31", "0.17", "0.43", "0.71", "0.123")
RES_NS = (1, 2, 3, 5, 10, 20, 40)
MOMENT_KS = (1, 2, 3, 5, 6)

mp.mp.dps = DPS


# ---------------------------------------------------------------------------------------------------------------
# Small utilities
# ---------------------------------------------------------------------------------------------------------------
def mstr(x, digits=40):
    """Decimal string of an mpf / mpc (real part) with `digits` significant digits."""
    return mp.nstr(mp.mpf(x), digits, min_fixed=1, max_fixed=0)


def rel_err(a, b):
    """|a - b| / |b| for mp numbers (b is the audit reference)."""
    a, b = mp.mpmathify(a), mp.mpmathify(b)
    return float(abs(a - b) / abs(b))


def arb_to_mp(x):
    return mp.mpf(x.mid().str(ARB_DPS + 5, radius=False, more=True))


def acb_to_mp(z):
    return mp.mpc(arb_to_mp(z.real), arb_to_mp(z.imag))


def mp_to_arb(x):
    return flint.arb(mp.nstr(mp.mpf(x), ARB_DPS + 10, min_fixed=1, max_fixed=0))


def gauss_legendre(n, dps=DPS + 20):
    """n-point Gauss-Legendre nodes and weights on [-1, 1] by Newton iteration on P_n (mpmath, dps digits)."""
    with mp.workdps(dps):
        nodes, weights = [], []
        for i in range(1, n + 1):
            x = mp.cos(mp.pi * (i - mp.mpf(1) / 4) / (n + mp.mpf(1) / 2))
            for _ in range(100):
                p0, p1 = mp.mpf(1), x
                for k in range(2, n + 1):
                    p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
                dp = n * (x * p1 - p0) / (x * x - 1)
                dx = p1 / dp
                x -= dx
                if abs(dx) < mp.mpf(10) ** (-dps + 5):
                    break
            p0, p1 = mp.mpf(1), x
            for k in range(2, n + 1):
                p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = n * (x * p1 - p0) / (x * x - 1)
            nodes.append(x)
            weights.append(2 / ((1 - x * x) * dp * dp))
        return nodes, weights


_GL_CACHE = {}


def gl_mp(n):
    if n not in _GL_CACHE:
        _GL_CACHE[n] = gauss_legendre(n)
    return _GL_CACHE[n]


# ---------------------------------------------------------------------------------------------------------------
# Kernel: rho(u) = exp(-1/(1 - xi^2)) / Z on [1, 2.5], xi = (u - 1.75)/0.75
# ---------------------------------------------------------------------------------------------------------------
A_LO, B_HI = mp.mpf(1), mp.mpf("2.5")
MID, HALF = mp.mpf("1.75"), mp.mpf("0.75")


def phi(u):
    xi = (u - MID) / HALF
    if not -1 < xi < 1:
        return mp.mpf(0)
    return mp.exp(-1 / (1 - xi * xi))


def _z_tanh_sinh(dps):
    with mp.workdps(dps):
        return mp.quad(phi, [A_LO, mp.mpf("1.2"), MID, mp.mpf("2.3"), B_HI])


def ty_rule(h, ymax=mp.mpf("3.45")):
    """Trapezoid rule in Y with u = 1.75 + 0.75 tanh(Y): returns (u_j, raw weights phi(u_j) du/dY h)."""
    nodes, wts = [], []
    m = int(mp.floor(ymax / h))
    for j in range(-m, m + 1):
        y = j * h
        c = mp.cosh(y)
        nodes.append(MID + HALF * mp.tanh(y))
        wts.append(h * HALF * mp.exp(-c * c) / (c * c))
    return nodes, wts


_KERNEL = {}


def kernel():
    """Z (two independent quadratures), endpoint densities, moments and a 70-digit trapezoid rule for rho."""
    if _KERNEL:
        return _KERNEL
    with mp.workdps(DPS + 20):
        z_ts = _z_tanh_sinh(DPS + 20)
        z_ts_hi = _z_tanh_sinh(DPS + 40)
        u1, w1 = ty_rule(mp.mpf(1) / 40)
        u2, w2 = ty_rule(mp.mpf(1) / 80)
        z_ty1, z_ty2 = mp.fsum(w1), mp.fsum(w2)
        z = z_ts_hi
        rho_w = [w / z for w in w2]
        moments = {}
        moments_ts = {}
        for k in MOMENT_KS:
            moments[k] = mp.fsum(w * u ** (-k) for u, w in zip(u2, rho_w))
            moments_ts[k] = mp.quad(lambda u: phi(u) * u ** (-k), [A_LO, mp.mpf("1.2"), MID, mp.mpf("2.3"), B_HI]) / z
        ends_exact = {"1.001": phi(mp.mpf("1.001")) / z, "2.499": phi(mp.mpf("2.499")) / z}
        # The float inputs W49 actually evaluated: A_LO + 0.001 and B_HI - 0.001 in binary64.
        ends_float = {"1.001": phi(mp.mpf(1.0 + 0.001)) / z, "2.499": phi(mp.mpf(2.5 - 0.001)) / z}
        _KERNEL.update(
            z=z,
            z_checks={
                "tanh_sinh_dps90_vs_dps110": float(abs(z_ts - z_ts_hi) / z),
                "trapezoid_h40_vs_tanh_sinh": float(abs(z_ty1 - z) / z),
                "trapezoid_h80_vs_tanh_sinh": float(abs(z_ty2 - z) / z),
            },
            ty_nodes=u2,
            ty_rho=rho_w,
            moments=moments,
            moment_checks={str(k): float(abs(moments[k] - moments_ts[k]) / moments[k]) for k in MOMENT_KS},
            ends_exact=ends_exact,
            ends_float=ends_float,
        )
    return _KERNEL


def rho(u):
    return phi(u) / kernel()["z"]


def stieltjes_ty(w):
    """S(w) = int rho(u)/(u - w) du by the 70-digit trapezoid rule (w off the support, not too close)."""
    k = kernel()
    return mp.fsum(wt / (u - w) for u, wt in zip(k["ty_nodes"], k["ty_rho"]))


def stieltjes_quad(w):
    """S(w) for w off the support by adaptive tanh-sinh quadrature (w real outside [1, 2.5] or complex)."""
    z = kernel()["z"]
    pts = [A_LO, mp.mpf("1.2"), MID, mp.mpf("2.3"), B_HI]
    if mp.im(w) == 0:
        wr = mp.re(w)
        if 0.9 < wr < 1:
            pts = [A_LO, A_LO + (1 - wr), A_LO + 4 * (1 - wr)] + pts[1:]
        if 2.5 < wr < 2.6:
            pts = pts[:-1] + [B_HI - 4 * (wr - B_HI), B_HI - (wr - B_HI), B_HI]
        pts = sorted(set(pts))
    with mp.workdps(DPS + 15):
        val = mp.quad(lambda u: phi(u) / (u - w), pts) / z
    return val


def hilbert_pv(y):
    """Principal value PV int rho(u)/(u - y) du for 1 < y < 2.5, by symmetric folding around y."""
    z = kernel()["z"]
    with mp.workdps(DPS + 25):
        y = mp.mpf(y)
        d = min(y - A_LO, B_HI - y)
        fold = mp.quad(lambda tau: (phi(y + tau) - phi(y - tau)) / tau, [0, d / 4, d / 2, d])
        if y - A_LO > B_HI - y:
            rest = mp.quad(lambda u: phi(u) / (u - y), [A_LO, (A_LO + y - d) / 2, y - d]) if y - d > A_LO else 0
        else:
            rest = mp.quad(lambda u: phi(u) / (u - y), [y + d, (y + d + B_HI) / 2, B_HI]) if y + d < B_HI else 0
        return (fold + rest) / z


def s_plus_i0(y):
    """S(y + i0) = PV + i pi rho(y) on the support; plain transform off it."""
    y = mp.mpf(y)
    if A_LO < y < B_HI:
        return mp.mpc(hilbert_pv(y), mp.pi * rho(y))
    return mp.mpc(stieltjes_quad(y), 0)


# ---------------------------------------------------------------------------------------------------------------
# Virasoro-Shapiro residues along t = -s theta, u = -s (1 - theta)
# ---------------------------------------------------------------------------------------------------------------
def residue_derived(n, th):
    """Res_{s=n} V(s, -s th, -s(1-th)), derived from Res Gamma(1-s) = (-1)^n/(n-1)! and finite Gamma ratios.

    Gamma(1-t)/Gamma(1+t) at t = -n th equals Gamma(1+x)/Gamma(1-x) with x = n th, and
    Gamma(1-u)/Gamma(1+u) at u = -n + x equals Gamma(1+n-x)/Gamma(1-n+x); both are finite products for integer n.
    Exact for rational th (Fraction)."""
    x = n * th
    g_plus = Fraction(1)  # Gamma(1+x)/Gamma(1-n+x) = prod_{k=0}^{n-1} (x - k)
    for k in range(n):
        g_plus *= x - k
    g_minus = Fraction(1)  # Gamma(1+n-x)/Gamma(1-x) = prod_{k=1}^{n} (k - x)
    for k in range(1, n + 1):
        g_minus *= k - x
    res_gamma = Fraction((-1) ** n, math.factorial(n - 1))
    return res_gamma * g_plus * g_minus / math.factorial(n)


def residue_w49_formula(n, th):
    """W49's closed form -(n^2 th (1-th)) prod_{k=1}^{n-1} (k - n th)^2 / ((n-1)! n!), evaluated exactly."""
    prod = Fraction(1)
    for k in range(1, n):
        prod *= (k - n * th) ** 2
    return -(n * n * th * (1 - th)) * prod / (math.factorial(n - 1) * math.factorial(n))


def residue_contour_audit(n, th, rad="0.1", npts=96):
    """Independent mpmath contour integral of V around s = n (radius 0.1, 96 points, 90 digits)."""
    with mp.workdps(90):
        th = mp.mpf(th.numerator) / th.denominator
        r = mp.mpf(rad)
        acc = mp.mpc(0)
        for j in range(npts):
            z = n + r * mp.expjpi(2 * mp.mpf(j) / npts)
            v = mp.gamma(1 - z) * mp.gamma(1 + z * th) * mp.gamma(1 + z * (1 - th)) * mp.rgamma(1 + z) * mp.rgamma(
                1 - z * th) * mp.rgamma(1 - z * (1 - th))
            acc += v * (z - n)
        return acc / npts


# ---------------------------------------------------------------------------------------------------------------
# c_2[n]: exact level weights
# ---------------------------------------------------------------------------------------------------------------
def jacobi_poly_theta(n, a, b):
    """P_n^{(a,b)}(1 - 2 theta) as an exact fmpq_poly in theta (explicit finite sum)."""
    th = flint.fmpq_poly([0, 1])
    one = flint.fmpq_poly([1])
    zp1_half = one - th  # (z + 1)/2
    zm1_half = -th  # (z - 1)/2
    out = flint.fmpq_poly([0])
    for s in range(n + 1):
        out += math.comb(n + a, n - s) * math.comb(n + b, s) * zm1_half ** s * zp1_half ** (n - s)
    return out


def c2_exact(n_max, weight):
    """c[n] = 2 int_0^1 weight(theta) [prod_{k=1}^{n-1}(k - n theta)/n!]^2 d theta, exact (python-flint)."""
    out = [None]
    for n in range(1, n_max + 1):
        prod = flint.fmpq_poly([1])
        for k in range(1, n):
            prod *= flint.fmpq_poly([k, -n])
        integrand = weight * prod * prod
        anti = integrand.integral()
        val = 2 * (anti(flint.fmpq(1)) - anti(flint.fmpq(0))) / (math.factorial(n) ** 2)
        out.append(Fraction(int(val.p), int(val.q)))
    return out


# ---------------------------------------------------------------------------------------------------------------
# Independent J = 2 partial-wave projection (arb balls)
#
#   T_ch^{J=2} = n_ch int_0^1 d theta  d_ch(theta) A_ch(s, t = -s theta, u = -s(1 - theta)),  n_ch = 1/(16 pi),
#   halved for the identical-particle (0, 0) channels; linear part
#     A_lin = s^4 q_ch(theta) [1/((s - mu^2)(t - mu^2)(u - mu^2)) + dv(theta)/(s t u)] + [u^2 C_ch contact(theta)],
#   box part  A_box = s^4 q_ch(theta) box0(theta) (1 + dv(theta)),
#   dv(theta) = int rho(u') (V(s/u', t/u', u/u') - 1) du' with s -> s + i0,
#   box0 = (S_b(s)(S_b(t) + S_b(u)) + S_b(t) S_b(u))/2,  S_b(w) = (B(w) - B(-1))/(w + 1),
#   B(w) = int_0^1 sqrt(1 - y)/(a - w y - i0) dy,  a = 4 mu^2,
#   contact = S(s)(S(t) + S(u)) + S(t) S(u),  S(w) = int rho(u')/(u' - w) du'.
# The u' integral is done in x = s/u' on unit cells around each integer n with the exact Virasoro-Shapiro pole
# r_n/(x - n) subtracted and added back as r_n (log|(hi - n)/(lo - n)| - i pi); the theta integral uses the
# symmetry V(x, theta) = V(x, 1 - theta) on [0, 1/2] with log-graded panels near theta = 0.
# ---------------------------------------------------------------------------------------------------------------
MU2_MP = mp.mpf(1e-12)  # W47 MU2 = 1e-12 (binary64 value)


def _a(x):
    return flint.arb(x) if not isinstance(x, flint.arb) else x


def _arb_str(x):
    return flint.arb(mp.nstr(mp.mpf(x), ARB_DPS + 10, min_fixed=1, max_fixed=0))


def poly_eval(coeffs, x):
    acc = flint.arb(0)
    for c in reversed(coeffs):
        acc = acc * x + c
    return acc


def channel_defs(m1):
    """(norm, d^2 coefficients, q coefficients, contact coefficient) per channel, polynomials in theta (exact)."""
    pi = mp.pi
    # Polynomials as exact Fraction coefficient lists in theta.
    d00 = [Fraction(1), Fraction(-6), Fraction(6)]  # P_2(1 - 2 theta)
    d22 = [Fraction(1), Fraction(-2), Fraction(1)]  # ((1 + z)/2)^2
    d11 = [Fraction(1), Fraction(-5), Fraction(4)]  # ((1 + z)/2)(2 z - 1) = (1 - theta)(1 - 4 theta)
    one = [Fraction(1)]

    def pmul(a, b):
        out = [Fraction(0)] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                out[i + j] += x * y
        return out

    def padd(a, b):
        n = max(len(a), len(b))
        return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]

    omt = [Fraction(1), Fraction(-1)]
    th = [Fraction(0), Fraction(1)]
    omt2 = pmul(omt, omt)
    q_gg = pmul(omt2, omt2)
    q_ff = pmul(omt2, padd(omt2, [Fraction(0), Fraction(3, 2)]))
    q_sc = padd(padd(pmul(th, th), omt2), pmul(pmul(th, th), omt2))
    c_eh = 2 / (3 * m1 * m1)
    c_4p = 1 / (3 * m1 * m1)
    return {
        "hh_pp": (1 / (32 * pi), d00, one, None),
        "gg_pm": (1 / (16 * pi), d22, q_gg, c_eh),
        "psipsi_pm": (1 / (16 * pi), d11, q_ff, c_4p),
        "scalar": (1 / (32 * pi), d00, q_sc, None),
    }, pmul


CHANNELS = ("hh_pp", "gg_pm", "psipsi_pm", "scalar")


def poly_int_over_pole_mp(Q, eps):
    """int_0^1 Q(theta) / ((theta + eps)(1 - theta + eps)) d theta exactly (Q exact coefficients, eps mp)."""

    def one_side(coeffs):
        # int_0^1 P(theta)/(theta + eps): synthetic division by (theta + eps).
        c = [mp.mpf(x.numerator) / x.denominator for x in coeffs]
        n = len(c) - 1
        quot = [mp.mpf(0)] * n
        acc = mp.mpf(0)
        for k in range(n, -1, -1):
            acc = acc * (-eps) + c[k] if k < n else c[k]
            if k > 0:
                quot[k - 1] = acc
        rem = acc  # P(-eps)
        return rem * mp.log((1 + eps) / eps) + mp.fsum(quot[k] / (k + 1) for k in range(n))

    # Q(1 - phi) coefficients for the second pole.
    n = len(Q)
    refl = [Fraction(0)] * n
    for k, ck in enumerate(Q):
        for j in range(k + 1):
            refl[j] += ck * math.comb(k, j) * (-1) ** j
    return (one_side(Q) + one_side(refl)) / (1 + 2 * eps)


def b_func(w, a):
    """B(w) = int_0^1 sqrt(1 - y)/(a - w y - i0) dy (closed forms; w real, w < 0 or w > a); arb or acb."""
    if w < 0:
        q = -w / a
        return 2 * ((1 + 1 / q).sqrt() * q.sqrt().asinh() - 1) / (-w)
    v = (1 - a / w).sqrt()
    one_minus_v = (a / w) / (1 + v)
    re = (2 - v * ((1 + v) / one_minus_v).log()) / w
    im = flint.arb.pi() * v / w
    return flint.acb(re, im)


def sbox(w, a, b_m1):
    """S_b(w) = (B(w) - B(-1))/(w + 1) with the unit subtraction point (m = 1)."""
    return (b_func(w, a) - b_m1) / (w + 1)


def gl_arb(n):
    xs, ws = gl_mp(n)
    return [_arb_str(x) for x in xs], [_arb_str(w) for w in ws]


def tanh_sinh_arb(h_inv, tmax):
    """Tanh-sinh nodes/weights on [-1, 1] (step 1/h_inv, |t| <= tmax), computed in mpmath then held as arb."""
    with mp.workdps(DPS + 30):
        h = mp.mpf(1) / h_inv
        xs, ws = [], []
        m = int(mp.floor(tmax * h_inv))
        for k in range(-m, m + 1):
            t = k * h
            sh = mp.pi / 2 * mp.sinh(t)
            ch = mp.cosh(sh)
            xs.append(mp.tanh(sh))
            ws.append(h * mp.pi / 2 * mp.cosh(t) / (ch * ch))
    return [_arb_str(x) for x in xs], [_arb_str(w) for w in ws]


def theta_rule(alpha, n_a, n_b, theta_min_exp, y_width=2):
    """Nodes/weights on [theta_min, 1/2]: Gauss-Legendre in y = -log(theta) below 1/(2 alpha), then geometric and
    uniform theta panels (width <= 2/alpha) up to 1/2.  Returns arb lists."""
    with mp.workdps(DPS + 20):
        al = mp.mpf(alpha)
        th2 = 1 / (2 * al)
        y_top = -mp.log(th2)
        y_bot = theta_min_exp * mp.log(10)
        nodes, wts = [], []
        gx, gw = gl_mp(n_a)
        npan = int(mp.ceil((y_bot - y_top) / y_width))
        edges = [y_top + (y_bot - y_top) * k / npan for k in range(npan + 1)]
        for lo, hi in zip(edges[:-1], edges[1:]):
            hh, cc = (hi - lo) / 2, (hi + lo) / 2
            for x, w in zip(gx, gw):
                y = cc + hh * x
                th = mp.exp(-y)
                nodes.append(th)
                wts.append(hh * w * th)
        gx, gw = gl_mp(n_b)
        pan = [th2, 1 / al, 2 / al, 4 / al] if 4 / al < mp.mpf("0.5") else [th2, mp.mpf("0.5")]
        if pan[-1] < mp.mpf("0.5"):
            rest = mp.mpf("0.5") - pan[-1]
            m = int(mp.ceil(rest / (2 / al)))
            pan += [pan[-1] + rest * k / m for k in range(1, m + 1)]
        for lo, hi in zip(pan[:-1], pan[1:]):
            hh, cc = (hi - lo) / 2, (hi + lo) / 2
            for x, w in zip(gx, gw):
                nodes.append(cc + hh * x)
                wts.append(hh * w)
        return [_arb_str(t) for t in nodes], [_arb_str(w) for w in wts]


def residue_poly_arb(n, th):
    """R_n(theta) = -n^2 theta(1-theta) prod_{k<n}(k - n theta)^2 / ((n-1)! n!) at arb theta."""
    p = flint.arb(1)
    nt = n * th
    for k in range(1, n):
        d = k - nt
        p *= d * d
    return -(n * n) * th * (1 - th) * p / (math.factorial(n - 1) * math.factorial(n))


def pw_coefficients(alpha, n_a=16, n_b=20, n_x=32, ts_hinv=16, ts_tmax=3.3, theta_min_exp=20, box_min_exp=40):
    """Independent J = 2 partial-wave coefficients [linear, box] of hh_pp, gg_pm, psipsi_pm, scalar at alpha."""
    old = flint.ctx.dps
    flint.ctx.dps = ARB_DPS
    try:
        k = kernel()
        z_arb = _arb_str(k["z"])
        m1 = k["moments"][1]
        defs, _ = channel_defs(m1)
        s = flint.arb(alpha)
        mu2 = flint.arb(1e-12)
        a_box = 4 * mu2
        b_m1 = b_func(flint.arb(-1), a_box)
        bs = sbox(s, a_box, b_m1)  # acb
        ty_u = [_arb_str(u) for u in k["ty_nodes"]]
        ty_w = [_arb_str(w) for w in k["ty_rho"]]

        def stj(w):
            acc = flint.arb(0)
            for u, wt in zip(ty_u, ty_w):
                acc += wt / (u - w)
            return acc

        def rho_arb(u):
            xi = (u - flint.arb("1.75")) / flint.arb("0.75")
            if not (xi > -1 and xi < 1):
                return flint.arb(0)
            return (-1 / (1 - xi * xi)).exp() / z_arb

        def fr(c):
            return flint.arb(c.numerator) / c.denominator

        q_tot = {}  # Q_ch = d_ch * q_ch as arb coefficient lists, and reflected sum handled at nodes
        for ch in CHANNELS:
            norm, dco, qco, _ = defs[ch]
            prod = [Fraction(0)] * (len(dco) + len(qco) - 1)
            for i, x in enumerate(dco):
                for j, y in enumerate(qco):
                    prod[i + j] += x * y
            q_tot[ch] = prod

        # ---- theta rule on [theta_min, 1/2] and the 12 real weight columns ----
        th_nodes, th_w = theta_rule(alpha, n_a, n_b, theta_min_exp)
        cols = {f"{kind}:{ch}": [] for kind in ("F", "B1", "B2") for ch in CHANNELS}
        for th, w in zip(th_nodes, th_w):
            omt = 1 - th
            bt = sbox(-s * th, a_box, b_m1)
            bu = sbox(-s * omt, a_box, b_m1)
            p1 = (bt + bu) / 2
            p2 = bt * bu / 2
            for ch in CHANNELS:
                qc = [fr(c) for c in q_tot[ch]]
                qsum = poly_eval(qc, th) + poly_eval(qc, omt)
                cols[f"F:{ch}"].append(w * qsum / (th * omt))
                cols[f"B1:{ch}"].append(w * qsum * p1)
                cols[f"B2:{ch}"].append(w * qsum * p2)
        col_keys = list(cols)
        n_th = len(th_nodes)
        wmat = flint.arb_mat(n_th, len(col_keys), [cols[key][j] for j in range(n_th) for key in col_keys])

        # ---- box-only theta integrals (deep log-graded rule to theta = 10^-box_min_exp) ----
        bth, bw = theta_rule(alpha, n_a, n_b, box_min_exp)
        box_only = {f"{kind}:{ch}": flint.arb(0) for kind in ("B1", "B2") for ch in CHANNELS}
        for th, w in zip(bth, bw):
            omt = 1 - th
            bt = sbox(-s * th, a_box, b_m1)
            bu = sbox(-s * omt, a_box, b_m1)
            p1 = (bt + bu) / 2
            p2 = bt * bu / 2
            for ch in CHANNELS:
                qc = [fr(c) for c in q_tot[ch]]
                qsum = poly_eval(qc, th) + poly_eval(qc, omt)
                box_only[f"B1:{ch}"] += w * qsum * p1
                box_only[f"B2:{ch}"] += w * qsum * p2

        # ---- contact theta integral (gg_pm, psipsi_pm), on the same theta rule ----
        ss = stj(s)
        contact_int = {ch: flint.arb(0) for ch in CHANNELS}
        for th, w in zip(th_nodes, th_w):
            omt = 1 - th
            st_, su_ = stj(-s * th), stj(-s * omt)
            cont = ss * (st_ + su_) + st_ * su_
            for ch in ("gg_pm", "psipsi_pm"):
                dco = [fr(c) for c in defs[ch][1]]
                # d(theta)(1 - theta)^2 + d(1 - theta) theta^2  (u^2 = s^2 (1 - theta)^2, mirrored node has u^2 -> s^2 theta^2)
                contact_int[ch] += w * cont * (poly_eval(dco, th) * omt * omt + poly_eval(dco, omt) * th * th)

        # ---- x cells and the tensor product ----
        al = flint.arb(alpha)
        x_lo, x_hi = al / flint.arb("2.5"), al
        lo_f, hi_f = alpha / 2.5, float(alpha)
        n_first = int(math.floor(lo_f + 0.5))
        gx, gw = gl_arb(n_x)
        tx, tw = tanh_sinh_arb(ts_hinv, ts_tmax)
        tot = {key: flint.acb(0) for key in col_keys}
        max_rad = 0.0
        cells = []
        n = n_first
        while n - 0.5 < hi_f:
            lo = max(flint.arb(n) - flint.arb("0.5"), x_lo)
            hi = min(flint.arb(n) + flint.arb("0.5"), x_hi)
            cells.append((n, lo, hi, (n - 0.5) <= lo_f or (n + 0.5) >= hi_f))
            n += 1
        for n, lo, hi, edge in cells:
            un = al / n
            rn_w = rho_arb(un) * al / (n * n)
            subtract = bool(rn_w != 0)
            if subtract:
                rrow = flint.arb_mat(1, n_th, [residue_poly_arb(n, th) for th in th_nodes])
                rj = rrow * wmat
                rcol = [rn_w * rj[0, c] for c in range(len(col_keys))]
            pieces = []
            if edge:
                if subtract and lo < n and n < hi:
                    pieces = [(lo, flint.arb(n), tx, tw), (flint.arb(n), hi, tx, tw)]
                else:
                    pieces = [(lo, hi, tx, tw)]
            else:
                pieces = [(lo, hi, gx, gw)]
            for plo, phi_, nx_, nw_ in pieces:
                hh, cc = (phi_ - plo) / 2, (phi_ + plo) / 2
                for xr, wr in zip(nx_, nw_):
                    x = cc + hh * xr
                    if subtract and x == n:
                        continue
                    kx = (1 - x).gamma() * (1 + x).rgamma()
                    row = []
                    for th in th_nodes:
                        y1 = x * th
                        y2 = x - y1
                        g = (1 + y1).gamma() * (1 - y1).rgamma() * (1 + y2).gamma() * (1 - y2).rgamma()
                        row.append(kx * g - 1)
                    jrow = flint.arb_mat(1, n_th, row) * wmat
                    fw = rho_arb(al / x) * al / (x * x)
                    for c, key in enumerate(col_keys):
                        val = fw * jrow[0, c]
                        if subtract:
                            val -= rcol[c] / (x - n)
                        tot[key] += hh * wr * val
                        max_rad = max(max_rad, float(val.rad()))
            if subtract:
                logv = ((hi - n) / (n - lo)).log() if (lo < n and n < hi) else (abs((hi - n) / (lo - n))).log()
                inside = bool(lo < n and n < hi)
                for c, key in enumerate(col_keys):
                    tot[key] += rcol[c] * flint.acb(logv, -flint.arb.pi() if inside else 0)

        # ---- assemble ----
        out = {}
        eps = MU2_MP / mp.mpf(alpha)
        for ch in CHANNELS:
            norm, dco, qco, cc_ = defs[ch]
            norm_a = _arb_str(norm)
            pole_int = poly_int_over_pole_mp(q_tot[ch], eps)
            pole = _arb_str(norm * mp.mpf(alpha) ** 2 / (mp.mpf(alpha) - MU2_MP) * pole_int)
            lin = flint.acb(pole) + norm_a * s * tot[f"F:{ch}"]
            if cc_ is not None:
                lin += norm_a * _arb_str(cc_) * s * s * contact_int[ch]
            box = norm_a * s ** 4 * (bs * (box_only[f"B1:{ch}"] + tot[f"B1:{ch}"]) + box_only[f"B2:{ch}"] + tot[f"B2:{ch}"])
            out[ch] = {
                "linear": acb_to_mp(lin),
                "box": acb_to_mp(box),
                "linear_rad": float(max(lin.real.rad(), lin.imag.rad())),
                "box_rad": float(max(box.real.rad(), box.imag.rad())),
                "parts": {
                    "pole": mp.mpf(arb_to_mp(pole)),
                    "smear": acb_to_mp(norm_a * s * tot[f"F:{ch}"]),
                    "contact": arb_to_mp(norm_a * _arb_str(cc_) * s * s * contact_int[ch]) if cc_ is not None else mp.mpf(0),
                },
            }
        out["_meta"] = {"theta_nodes": n_th, "cells": len(cells), "max_rad": max_rad}
        return out
    finally:
        flint.ctx.dps = old


# ---------------------------------------------------------------------------------------------------------------
# W49 values from isolated child processes (pinned code in a fresh clone of the audited merge commit)
# ---------------------------------------------------------------------------------------------------------------
HILBERT_REAL = (
    "-1000", "-50", "-5", "-0.5", "0", "0.5", "0.9", "0.99", "0.999", "1",
    "1.001", "1.01", "1.05", "1.1", "1.25", "1.5", "1.6", "1.75", "1.9", "2", "2.25", "2.4", "2.45", "2.49", "2.499",
    "2.5", "2.501", "2.51", "2.6", "3", "5", "10", "50", "100.5", "1000",
)
HILBERT_COMPLEX = (
    ("0.5", "0.5"), ("1.75", "0.1"), ("1.75", "-0.1"), ("1.2", "0.01"), ("2.3", "0.01"), ("-3", "2"), ("3", "-1"),
    ("0", "1"), ("1.001", "0.001"), ("2.499", "0.001"),
)

CHILD_SRC = r'''
import json, math, sys, warnings
lane, out_path, spec_path = sys.argv[1], sys.argv[2], sys.argv[3]
sys.path.insert(0, lane)
import numpy as np
spec = json.load(open(spec_path))
part = spec["part"]
res = {"part": part, "warnings": []}

def rec_warn(ws):
    for w in ws:
        res["warnings"].append(f"{w.category.__name__}: {w.message}")

if part == "kernel":
    import cinf_kernel as K
    dec = K.decimal_moments_and_couplings()
    res["Z_INF"] = K.Z_INF
    res["endpoint_left_val"] = float(K.rho_inf(K.A_LO + 0.001))
    res["endpoint_right_val"] = float(K.rho_inf(K.B_HI - 0.001))
    res["decimal"] = {k: str(dec[k]) for k in ("Z_inf", "zeta3", "zeta5", "g0_R4", "g2_D4R4", "g3_D6R4")}
    res["decimal_moments"] = {str(k): str(v) for k, v in dec["moments"].items()}
    res["S_real"] = {}
    for w in spec["real"]:
        v = K.S_uv_inf(np.array([float(w)]))[0]
        res["S_real"][w] = [float(v.real), float(v.imag)]
    res["S_complex_rule"] = {}
    res["S_complex_direct"] = {}
    for re_, im_ in spec["complex"]:
        w = complex(float(re_), float(im_))
        with warnings.catch_warnings(record=True) as ws:
            warnings.simplefilter("always")
            try:
                d = K.S_uv_inf(np.array([w]))[0]
                res["S_complex_direct"][re_ + "," + im_] = {"value": [float(d.real), float(d.imag)]}
            except Exception as exc:
                res["S_complex_direct"][re_ + "," + im_] = {"error": type(exc).__name__ + ": " + str(exc)}
            rec_warn(ws)
        v = complex(K._WR96 @ (1.0 / (K._U96 - w)))
        res["S_complex_rule"][re_ + "," + im_] = [v.real, v.imag]
    res["hilbert_alpha_n"] = {}
    for a in spec["horizons"]:
        al = float(a)
        res["hilbert_alpha_n"][a] = [K.hilbert_rho_inf(al / n) for n in range(1, spec["n_levels"] + 1)]
    # Forward/backward symmetry of the W49 float smear on W49's own angle rule (V(x, th) = V(x, 1 - th)).
    W = K.W
    sym = {}
    for a in spec["horizons"]:
        al = float(a)
        th, omt, w = W.angle_rule(al, 1)
        half = len(th) // 2
        fw = K.smear_cinf(al, th[:half], omt[:half], n=24)
        bw = K.smear_cinf(al, th[half:], omt[half:], n=24)
        stu = al ** 3 * th[:half] * omt[:half]
        d = np.abs(fw - bw) / np.maximum(np.abs(fw), 1e-300)
        dstu = np.abs(fw / stu - bw / stu) / np.maximum(np.abs(fw / stu), 1e-300)
        k = int(np.argmax(dstu))
        picks = sorted({k} | {int(np.argmin(np.abs(np.log(th[:half]) - math.log(q)))) for q in (1e-12, 1e-9, 1e-6, 1e-3)})
        sym[a] = {
            "max_rel_dv": float(np.max(d)),
            "max_rel_dv_over_stu": float(np.max(dstu)),
            "q_at_max": float(th[k]),
            "samples": [
                {"q": repr(float(th[i])), "forward": [float(fw[i].real), float(fw[i].imag)],
                 "backward": [float(bw[i].real), float(bw[i].imag)]}
                for i in picks
            ],
        }
    res["smear_symmetry"] = sym
    # Pole-only J = 2 projection of hh_pp on W49's angle rule and Wigner table (dv = 0).
    pole_only = {}
    for a in spec["horizons"]:
        al = float(a)
        th, omt, w = W.angle_rule(al, 1)
        s, t, u = al, -al * th, -al * omt
        pole = 1.0 / ((s - W.MU2) * (t - W.MU2) * (u - W.MU2))
        d = K.UV.wigner_d_table(0, 0, 12, th, omt)[4]
        norm = 1.0 / (16.0 * math.pi) / 2.0
        pole_only[a] = float(d @ (norm * w * (s ** 4) * pole / 2.0))
    res["hh_pp_pole_only_J2"] = pole_only
    # W48 Wigner d^2 values at sample angles for the three helicity pairs used.
    ths = np.array([0.1, 0.3, 0.5, 0.7, 0.9])
    res["wigner_d2"] = {
        f"{lam},{mu}": K.UV.wigner_d_table(lam, mu, 12, ths, 1 - ths)[4].tolist() for lam, mu in ((0, 0), (4, 4), (2, 2))
    }
    res["wigner_thetas"] = ths.tolist()

elif part == "c2":
    import e1_spark as E
    c2 = E.c2_numeric_all(spec["n_levels"])
    res["c2_numeric_all"] = [float(c2[n]) for n in range(1, spec["n_levels"] + 1)]

elif part == "residues":
    import mpmath as mp
    import e1_precision as P
    out = {}
    with mp.workdps(75):
        for th_s in spec["thetas"]:
            th = mp.mpf(th_s)
            for n in spec["ns"]:
                rad = mp.mpf("0.05")
                n_c = 48
                zs = [n + rad * mp.expjpi(2 * mp.mpf(j) / n_c) for j in range(n_c)]
                c_res = mp.fsum(P._V_mp(z, -z * th, -z * (1 - th)) * (z - n) for z in zs) / n_c
                out[th_s + ":" + str(n)] = [mp.nstr(mp.re(c_res), 70), mp.nstr(mp.im(c_res), 20)]
    res["contour"] = out

elif part == "species":
    import cinf_kernel as K
    import e1_spark as E
    c2 = E.c2_numeric_all(spec["n_levels"])

    def tau2(alpha, n_sum):
        re, im = 0.0, 0.0
        for n in range(1, n_sum + 1):
            y = alpha / n
            if K.A_LO < y < K.B_HI:
                im += n * c2[n] * float(K.rho_inf(y))
            re += n * c2[n] * K.hilbert_rho_inf(y)
        return complex(-alpha / (8.0 * math.pi) + 1.25 / math.pi * alpha * alpha * re, 1.25 * alpha * alpha * im)

    rows = {}
    for a in spec["horizons"]:
        al = float(a)
        t125, t250 = tau2(al, 125), tau2(al, 250)
        _, r125, r250 = E._species_alpha_worker((al, t125, t250))
        cols = K.waves_cinf(al, level=1, limit=12, include_scalar=True)
        rows[a] = {
            "tau125": [t125.real, t125.imag],
            "tau250": [t250.real, t250.imag],
            "r125": r125,
            "r250": r250,
            "pw": {ch: [[complex(z).real, complex(z).imag] for z in cols[ch][4]] for ch in ("hh_pp", "gg_pm", "psipsi_pm", "scalar")},
        }
    res["rows"] = rows
    res["MP_GEV"] = E.MP_GEV

json.dump(res, open(out_path, "w"), indent=1, sort_keys=True)
'''

CHILD_COMMANDS = []


class W49Child:
    """Fresh clone of the audited merge commit; runs pinned W49 code only in isolated child processes."""

    def __init__(self):
        root = SCRATCH_ROOT if SCRATCH_ROOT.is_dir() else Path(tempfile.gettempdir())
        self.tmp = Path(tempfile.mkdtemp(prefix="w50p1_", dir=str(root)))
        self.clone = self.tmp / "clone"
        cmd1 = ["git", "clone", "-q", "--no-hardlinks", str(REPO), str(self.clone)]
        cmd2 = ["git", "-C", str(self.clone), "checkout", "-q", AUDITED_MERGE]
        subprocess.run(cmd1, check=True)
        subprocess.run(cmd2, check=True)
        CHILD_COMMANDS.append("git clone -q --no-hardlinks <worktree> <scratch>/clone")
        CHILD_COMMANDS.append(f"git -C <scratch>/clone checkout -q {AUDITED_MERGE}")
        head = subprocess.run(["git", "-C", str(self.clone), "rev-parse", "HEAD"], check=True, capture_output=True,
                              text=True).stdout.strip()
        if head != AUDITED_MERGE:
            raise RuntimeError("clone HEAD is not the audited merge commit")
        self.script = self.tmp / "child_w49.py"
        self.script.write_text(CHILD_SRC)

    def run(self, spec):
        spec_path = self.tmp / f"spec_{spec['part']}.json"
        out_path = self.tmp / f"out_{spec['part']}.json"
        spec_path.write_text(json.dumps(spec, sort_keys=True))
        local_sh = self.clone / W47_REL / "local.sh"
        lane = self.clone / W49_REL
        cmd = ["nice", "-n", "10", str(local_sh), "-I", "-B", str(self.script), str(lane), str(out_path), str(spec_path)]
        subprocess.run(cmd, check=True, cwd=str(self.clone), stdout=subprocess.DEVNULL)
        CHILD_COMMANDS.append(
            f"cd <scratch>/clone && nice -n 10 {W47_REL}/local.sh -I -B <scratch>/child_w49.py {W49_REL} "
            f"<scratch>/out_{spec['part']}.json <scratch>/spec_{spec['part']}.json   # spec: "
            + json.dumps({k: v for k, v in spec.items()}, sort_keys=True))
        return json.loads(out_path.read_text())

    def close(self):
        shutil.rmtree(self.tmp, ignore_errors=True)


def dv_single(alpha, theta, n_x=40, ts_hinv=24, ts_tmax=3.4):
    """dv(theta) = int rho(u')(V(s/u', -s theta/u', -s(1-theta)/u') - 1) du' at one real theta (arb, s + i0)."""
    old = flint.ctx.dps
    flint.ctx.dps = ARB_DPS
    try:
        z_arb = _arb_str(kernel()["z"])
        th = _arb_str(theta)
        al = flint.arb(alpha)

        def rho_arb(u):
            xi = (u - flint.arb("1.75")) / flint.arb("0.75")
            if not (xi > -1 and xi < 1):
                return flint.arb(0)
            return (-1 / (1 - xi * xi)).exp() / z_arb

        gx, gw = gl_arb(n_x)
        tx, tw = tanh_sinh_arb(ts_hinv, ts_tmax)
        x_lo, x_hi = al / flint.arb("2.5"), al
        lo_f, hi_f = alpha / 2.5, float(alpha)
        total = flint.acb(0)
        n = int(math.floor(lo_f + 0.5))
        while n - 0.5 < hi_f:
            lo = max(flint.arb(n) - flint.arb("0.5"), x_lo)
            hi = min(flint.arb(n) + flint.arb("0.5"), x_hi)
            edge = (n - 0.5) <= lo_f or (n + 0.5) >= hi_f
            rw = rho_arb(al / n) * al / (n * n)
            sub = bool(rw != 0)
            r = rw * residue_poly_arb(n, th) if sub else flint.arb(0)
            if edge:
                pieces = [(lo, flint.arb(n)), (flint.arb(n), hi)] if (sub and lo < n and n < hi) else [(lo, hi)]
                rule = (tx, tw)
            else:
                pieces = [(lo, hi)]
                rule = (gx, gw)
            for plo, phi_ in pieces:
                hh, cc = (phi_ - plo) / 2, (phi_ + plo) / 2
                for xr, wr in zip(*rule):
                    x = cc + hh * xr
                    y1 = x * th
                    y2 = x - y1
                    v = (1 - x).gamma() * (1 + x).rgamma() * (1 + y1).gamma() * (1 - y1).rgamma() * (1 + y2).gamma() * (
                        1 - y2).rgamma()
                    val = rho_arb(al / x) * al / (x * x) * (v - 1)
                    if sub:
                        val -= r / (x - n)
                    total += hh * wr * val
            if sub and lo < n and n < hi:
                total += r * flint.acb(((hi - n) / (n - lo)).log(), -flint.arb.pi())
            n += 1
        return acb_to_mp(total)
    finally:
        flint.ctx.dps = old


# ---------------------------------------------------------------------------------------------------------------
# Low-energy couplings by double Cauchy extraction from the full smeared amplitude (mu -> 0)
#   F(s, t) = int rho(u') V(s/u', t/u', u/u') du',  u = -s - t
#   A_hh_pp = s^4 F/(s t u),  A_gg_pp = A_hh_pp + s^2 C_EH contact,  A_psipsi_pp = s^2 (s^2 - 1.5 t u) F/(s t u) + s^2 C_4psi contact
# The t^0 Laurent coefficient on |t| = r_s/30 is the graviton-pole-subtracted forward amplitude; its s^k Taylor
# coefficients come from a second contour |s| = r_s.  F's double Taylor coefficients give the D^6 R^4 term.
# ---------------------------------------------------------------------------------------------------------------
def couplings_cauchy(n_s=64, n_t=48, r_s="0.03", t_div=30, n_b=48, r_b="0.03"):
    old = flint.ctx.dps
    flint.ctx.dps = ARB_DPS
    try:
        k = kernel()
        z = k["z"]
        with mp.workdps(DPS + 20):
            u40, w40 = ty_rule(mp.mpf(1) / 40)
            ua = [_arb_str(u) for u in u40]
            wa = [_arb_str(w / z) for w in w40]
        m1 = k["moments"][1]
        c_eh = _arb_str(2 / (3 * m1 * m1))
        c_4p = _arb_str(1 / (3 * m1 * m1))

        def vfun(sig, tau):
            ups = -sig - tau
            return ((1 - sig).gamma() * (1 - tau).gamma() * (1 - ups).gamma()
                    * (1 + sig).rgamma() * (1 + tau).rgamma() * (1 + ups).rgamma())

        def fsmear(s, t):
            acc = flint.acb(0)
            for u, w in zip(ua, wa):
                acc += w * vfun(s / u, t / u)
            return acc

        def stj(w):
            acc = flint.acb(0)
            for u, wt in zip(ua, wa):
                acc += wt / (u - w)
            return acc

        def circle(r, n, j, shift=0):
            return flint.acb(_arb_str(r)) * flint.acb(flint.arb(2 * j + shift) / n).exp_pi_i()  # r e^{i pi (2j+shift)/n}

        rs = mp.mpf(r_s)
        rt = rs / t_div
        g = {"hh_pp": [], "gg_pp": [], "psipsi_pp": []}
        s_pts = []
        for l in range(n_s):
            s = circle(rs, n_s, l)
            s_pts.append(s)
            ss = stj(s)
            acc_hh = flint.acb(0)
            acc_ff = flint.acb(0)
            acc_ct = flint.acb(0)
            for j in range(n_t):
                t = circle(rt, n_t, j, shift=1)
                u = -s - t
                f = fsmear(s, t)
                acc_hh += s ** 3 * f / (t * u)
                acc_ff += s * (s * s - flint.acb("1.5") * t * u) * f / (t * u)
                st_, su_ = stj(t), stj(u)
                acc_ct += ss * (st_ + su_) + st_ * su_
            g["hh_pp"].append(acc_hh / n_t)
            g["gg_pp"].append(acc_hh / n_t + s * s * c_eh * acc_ct / n_t)
            g["psipsi_pp"].append(acc_ff / n_t + s * s * c_4p * acc_ct / n_t)
        coeff = {}
        for ch, vals in g.items():
            coeff[ch] = {}
            for kk in range(0, 9):
                acc = flint.acb(0)
                for s, v in zip(s_pts, vals):
                    acc += v / s ** kk
                coeff[ch][kk] = acb_to_mp(acc / n_s)
        rb = mp.mpf(r_b)
        fco = {}
        want = ((2, 1), (1, 2), (4, 1), (3, 2), (4, 2), (3, 3), (2, 0), (0, 2))
        acc = {ab: flint.acb(0) for ab in want}
        for l in range(n_b):
            s = circle(rb, n_b, l)
            for j in range(n_b):
                t = circle(rb, n_b, j, shift=1)
                f = fsmear(s, t)
                for a, b in want:
                    acc[(a, b)] += f / (s ** a * t ** b)
        for ab in want:
            fco[f"{ab[0]},{ab[1]}"] = acb_to_mp(acc[ab] / (n_b * n_b))
        return {"forward": coeff, "double": fco,
                "params": {"n_s": n_s, "n_t": n_t, "r_s": r_s, "r_t": f"{r_s}/{t_div}", "n_b": n_b, "r_b": r_b,
                           "smear_rule": "trapezoid in Y, u = 1.75 + 0.75 tanh Y, h = 1/40, |Y| <= 3.45",
                           "arb_digits": ARB_DPS}}
    finally:
        flint.ctx.dps = old


def closed_couplings():
    k = kernel()
    m = k["moments"]
    with mp.workdps(DPS + 10):
        z3, z5 = mp.zeta(3), mp.zeta(5)
        return {"g0_R4": 2 * z3 * m[3], "g2_D4R4": 2 * z5 * m[5], "g3_D6R4": 2 * z3 * z3 * m[6], "zeta3": z3, "zeta5": z5}


# ---------------------------------------------------------------------------------------------------------------
# SM48 J = 2 species criterion and root (mpmath)
# ---------------------------------------------------------------------------------------------------------------
V_STATES = None


def species_vectors():
    v = [mp.mpf(0), mp.sqrt(mp.mpf(144) / 120), -mp.sqrt(mp.mpf(144) / 120), mp.sqrt(mp.mpf(4) / 120)]
    cw = mp.fsum(x * x for x in v)
    return v, cw, mp.mpf(53) / 30


def tau2(alpha, c2_mp, svals, n_sum):
    """-alpha/(8 pi) + (1.25/pi) alpha^2 sum_n n c2[n] Re S(alpha/n + i0) + i 1.25 alpha^2 sum_n n c2[n] rho(alpha/n)."""
    al = mp.mpf(alpha)
    re = mp.fsum(n * c2_mp[n] * mp.re(svals[n]) for n in range(1, n_sum + 1))
    im = mp.fsum(n * c2_mp[n] * mp.im(svals[n]) for n in range(1, n_sum + 1)) / mp.pi
    return mp.mpc(-al / (8 * mp.pi) + mp.mpf("1.25") / mp.pi * al * al * re, mp.mpf("1.25") * al * al * im)


def criterion(m, tau, pw):
    """Smallest eigenvalue of [Im T - T^dagger T]/x^2, x = m^2, T = (x tau + i opt) v v^T + diag(x a_i + x^2 b_i)."""
    v, cw, cg = species_vectors()
    x = m * m
    opt = (cw + cg) * (x * mp.re(tau)) ** 2
    T = mp.matrix(4, 4)
    for i in range(4):
        for j in range(4):
            T[i, j] = (x * tau + 1j * opt) * v[i] * v[j]
    for i, ch in enumerate(CHANNELS):
        a, b = pw[ch]
        T[i, i] += x * a + x * x * b
    TH = T.transpose_conj()
    U = (T - TH) / (2j) - TH * T
    U = U / (x * x)
    for i in range(4):  # exact Hermitian symmetrisation of rounding residue
        for j in range(i, 4):
            h = (U[i, j] + mp.conj(U[j, i])) / 2
            U[i, j], U[j, i] = h, mp.conj(h)
    ev = mp.eighe(U, eigvals_only=True)
    return min(mp.re(e) for e in ev)


def species_root(tau, pw):
    """W49 scan: m on 64 log-spaced points in [1e-4, 1]; root in the first sign-change bracket (Illinois, 1e-45)."""
    grid = [mp.mpf(10) ** (mp.mpf(-4) + mp.mpf(4) * kk / 63) for kk in range(64)]
    vals = [criterion(m, tau, pw) for m in grid]
    changes = [kk for kk in range(1, 64) if (vals[kk - 1] > 0) != (vals[kk] > 0)]
    if not vals[0] > 0:
        return {"root": None, "reason": "criterion not positive at m = 1e-4", "sign_changes": changes}
    first = next((kk for kk in range(1, 64) if vals[kk] < 0), None)
    if first is None:
        return {"root": None, "reason": "no sign change", "sign_changes": changes}
    a, b = grid[first - 1], grid[first]
    fa, fb = vals[first - 1], vals[first]
    side = 0
    for _ in range(400):
        c = b - fb * (b - a) / (fb - fa)
        fc = criterion(c, tau, pw)
        if (fc > 0) == (fa > 0):
            a, fa = c, fc
            if side == -1:
                fb /= 2
            side = -1
        else:
            b, fb = c, fc
            if side == 1:
                fa /= 2
            side = 1
        if abs(b - a) < mp.mpf(10) ** -45 * abs(c):
            break
    root = (a + b) / 2
    lower = criterion(root * (1 - mp.mpf("1e-6")), tau, pw)
    upper = criterion(root * (1 + mp.mpf("1e-6")), tau, pw)
    return {
        "root": root,
        "bracket_index": first,
        "bracket": [grid[first - 1], grid[first]],
        "sign_changes": changes,
        "lower_val": lower,
        "upper_val": upper,
        "lower_sign": int(lower > 0),
        "upper_sign": int(upper < 0),
    }


# ---------------------------------------------------------------------------------------------------------------
# Assembly
# ---------------------------------------------------------------------------------------------------------------
PW_BASE = dict(n_a=16, n_b=20, n_x=32, ts_hinv=16, ts_tmax=3.3)
PW_FINE = dict(n_a=24, n_b=30, n_x=48, ts_hinv=32, ts_tmax=3.6)
CAUCHY_FULL = dict(n_s=64, n_t=48, r_s="0.03", t_div=30, n_b=48, r_b="0.03")
CAUCHY_CHECK = dict(n_s=24, n_t=16, r_s="0.03", t_div=30, n_b=20, r_b="0.03")


def s45(x, d=45):
    return mp.nstr(mp.mpf(x), d)


def c45(z, d=45):
    z = mp.mpc(z)
    return [s45(mp.re(z), d), s45(mp.im(z), d)]


def from_c(pair):
    return mp.mpc(mp.mpf(pair[0]), mp.mpf(pair[1]))


def dump(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n")


def compute_pw_cache(horizons):
    out = {"rules": {"base": PW_BASE, "fine": PW_FINE}, "horizons": {}}
    for h in horizons:
        base = pw_coefficients(float(h), **PW_BASE)
        fine = pw_coefficients(float(h), **PW_FINE)
        rec = {"fine": {}, "base": {}, "parts_fine": {}, "max_ball_radius_fine": fine["_meta"]["max_rad"],
               "theta_nodes": {"base": base["_meta"]["theta_nodes"], "fine": fine["_meta"]["theta_nodes"]},
               "x_cells": fine["_meta"]["cells"]}
        for ch in CHANNELS:
            rec["fine"][ch] = c45(fine[ch]["linear"]) + c45(fine[ch]["box"])
            rec["base"][ch] = c45(base[ch]["linear"]) + c45(base[ch]["box"])
            rec["parts_fine"][ch] = {k: c45(v) for k, v in fine[ch]["parts"].items()}
        out["horizons"][h] = rec
    return out


def compute_couplings_cache(params):
    c = couplings_cauchy(**params)
    return {
        "params": c["params"],
        "forward": {ch: {str(kk): c45(v, 75) for kk, v in d.items()} for ch, d in c["forward"].items()},
        "double": {kk: c45(v, 75) for kk, v in c["double"].items()},
        "digits": 75,
    }


def stieltjes_table(horizons):
    """S(alpha/n + i0) for n = 1..250 at each horizon (PV on the support, trapezoid off it, two step sizes)."""
    k = kernel()
    with mp.workdps(DPS + 20):
        u40, w40 = ty_rule(mp.mpf(1) / 40)
        w40 = [w / k["z"] for w in w40]
    table, ty_diff, quad_diff = {}, 0.0, 0.0
    for h in horizons:
        al = mp.mpf(h)
        vals = [None]
        for n in range(1, N_LEVELS + 1):
            y = al / n
            if A_LO < y < B_HI:
                vals.append(s_plus_i0(y))
            else:
                v80 = stieltjes_ty(y)
                v40 = mp.fsum(w / (u - y) for u, w in zip(u40, w40))
                ty_diff = max(ty_diff, float(abs(v80 - v40) / abs(v80)))
                vals.append(mp.mpc(v80, 0))
        # adaptive-quadrature cross-check at the off-support points nearest the support
        near = sorted((n for n in range(1, N_LEVELS + 1) if not (A_LO < al / n < B_HI)),
                      key=lambda n: min(abs(al / n - A_LO), abs(al / n - B_HI)))[:3]
        for n in near:
            q = stieltjes_quad(al / n)
            quad_diff = max(quad_diff, float(abs(q - mp.re(vals[n])) / abs(q)))
        table[h] = vals
    return table, {"trapezoid_h80_vs_h40_max_rel": ty_diff, "trapezoid_vs_tanh_sinh_nearest_support_max_rel": quad_diff}


def build(check=False):
    k = kernel()
    e1 = json.loads((REPO / W49_REL / "results" / "e1.json").read_text())
    eft = json.loads((REPO / W49_REL / "results" / "eft.json").read_text())
    kern = e1["kernel"]
    notes = []

    # ---- caches: partial waves and Cauchy couplings ----
    pw_path, cp_path = CACHE / "pw_coeffs.json", CACHE / "couplings.json"
    cache_check = {}
    if check:
        pw_cache = json.loads(pw_path.read_text())
        cp_cache = json.loads(cp_path.read_text())
        re10 = pw_coefficients(10.5, **PW_FINE)
        dev = 0.0
        for ch in CHANNELS:
            got = c45(re10[ch]["linear"]) + c45(re10[ch]["box"])
            dev = max(dev, max(float(abs(mp.mpf(a) - mp.mpf(b)) / max(abs(mp.mpf(b)), mp.mpf(1)))
                               for a, b in zip(got, pw_cache["horizons"]["10.5"]["fine"][ch])))
        small = compute_couplings_cache(CAUCHY_CHECK)
        cdev = 0.0
        for ch in ("hh_pp", "gg_pp", "psipsi_pp"):
            for kk in ("1", "2", "4", "6"):
                a, b = from_c(small["forward"][ch][kk]), from_c(cp_cache["forward"][ch][kk])
                cdev = max(cdev, float(abs(a - b) / max(abs(b), mp.mpf(1))))
        cache_check = {"pw_10.5_fine_max_dev": dev, "couplings_reduced_grid_max_dev": cdev}
        if dev > 1e-30 or cdev > 1e-25:
            raise RuntimeError(f"--check: cache verification failed {cache_check}")
    else:
        pw_cache = compute_pw_cache(HORIZONS)
        cp_cache = compute_couplings_cache(CAUCHY_FULL)
        dump(pw_path, pw_cache)
        dump(cp_path, cp_cache)

    # ---- W49 children ----
    child = W49Child()
    try:
        ck = child.run({"part": "kernel", "real": list(HILBERT_REAL), "complex": [list(c) for c in HILBERT_COMPLEX],
                        "horizons": list(HORIZONS), "n_levels": N_LEVELS})
        cc2 = child.run({"part": "c2", "n_levels": N_LEVELS})
        cres = child.run({"part": "residues", "thetas": list(RES_THETAS), "ns": list(RES_NS)})
        csp = child.run({"part": "species", "horizons": list(HORIZONS), "n_levels": N_LEVELS})
    finally:
        child.close()

    # ---- z_inf ----
    z = k["z"]
    z_errs = {
        "vs_committed_e1": rel_err(mp.mpf(kern["Z_inf"]), z),
        "vs_child_replay_float": rel_err(mp.mpf(ck["Z_INF"]), z),
        "vs_child_decimal_36gl": rel_err(mp.mpf(ck["decimal"]["Z_inf"]), z),
    }
    det_z = {"audit": s45(z, 60), "audit_checks": k["z_checks"], "w49_committed": kern["Z_inf"],
             "w49_replay_float": ck["Z_INF"], "w49_replay_decimal": ck["decimal"]["Z_inf"], "rel_err": z_errs}

    # ---- endpoints ----
    ends = {}
    for key, w49_key in (("1.001", "endpoint_left_val"), ("2.499", "endpoint_right_val")):
        ends[key] = {
            "audit_at_decimal_point": s45(k["ends_exact"][key], 30),
            "audit_at_binary64_input": s45(k["ends_float"][key], 30),
            "w49_committed": kern[w49_key],
            "w49_replay": ck[w49_key],
            "rel_err_decimal_point_vs_committed": rel_err(mp.mpf(kern[w49_key]), k["ends_exact"][key]),
            "rel_err_decimal_point_vs_replay": rel_err(mp.mpf(ck[w49_key]), k["ends_exact"][key]),
            "rel_err_binary64_input_vs_committed": rel_err(mp.mpf(kern[w49_key]), k["ends_float"][key]),
            "rel_err_binary64_input_vs_replay": rel_err(mp.mpf(ck[w49_key]), k["ends_float"][key]),
        }
    rho_end_err = max(max(v["rel_err_decimal_point_vs_committed"], v["rel_err_decimal_point_vs_replay"])
                      for v in ends.values())

    # ---- hilbert ----
    hil_pts = []
    for w in HILBERT_REAL:
        a = s_plus_i0(w)
        got = ck["S_real"][w]
        e = float(abs(mp.mpc(got[0], got[1]) - a) / abs(a))
        hil_pts.append({"w": w, "audit": c45(a, 30), "w49": got, "rel_err": e})
    stab, stab_checks = stieltjes_table(HORIZONS)
    an_max, an_per = 0.0, {}
    for h in HORIZONS:
        vals = ck["hilbert_alpha_n"][h]
        m_h = 0.0
        for n in range(1, N_LEVELS + 1):
            a = stab[h][n]
            m_h = max(m_h, float(abs(mp.mpf(vals[n - 1]) - mp.re(a)) / abs(a)))
        an_per[h] = m_h
        an_max = max(an_max, m_h)
    cplx = []
    for re_, im_ in HILBERT_COMPLEX:
        w = mp.mpc(mp.mpf(re_), mp.mpf(im_))
        a = stieltjes_quad(w)
        key = re_ + "," + im_
        rule = ck["S_complex_rule"][key]
        direct = ck["S_complex_direct"][key]
        cplx.append({"w": [re_, im_], "audit": c45(a, 30), "w49_96node_rule_at_complex_w": rule,
                     "rel_err_96node_rule": float(abs(mp.mpc(rule[0], rule[1]) - a) / abs(a)),
                     "w49_S_uv_inf_direct_call": direct})
    hil_real_designed = max(p["rel_err"] for p in hil_pts)
    hilbert_err = max(hil_real_designed, an_max)
    det_h = {
        "designed_real_points": hil_pts,
        "designed_real_max_rel_err": hil_real_designed,
        "alpha_over_n_points": {"count": len(HORIZONS) * N_LEVELS, "max_rel_err": an_max, "per_horizon_max": an_per,
                                "denominator": "|S(y + i0)| (complex modulus; Re S vanishes at y = 1.75 by symmetry)"},
        "audit_internal_checks": stab_checks,
        "complex_points": cplx,
        "complex_96node_rule_max_rel_err": max(p["rel_err_96node_rule"] for p in cplx),
        "complex_child_warnings": ck["warnings"],
        "metric_definition": "max over the 35 designed real points (complex S(w + i0) compared) and the 1250 points "
                             "y = alpha/n of hilbert_rho_inf (Re S compared); complex w is excluded, see notes",
    }

    # ---- residues ----
    res_rows, max_w49_contour, max_audit_contour, all_equal = [], 0.0, 0.0, True
    for th_s in RES_THETAS:
        th = Fraction(th_s)
        for n in RES_NS:
            d = residue_derived(n, th)
            f = residue_w49_formula(n, th)
            all_equal = all_equal and (d == f)
            dm = mp.mpf(d.numerator) / d.denominator
            w49c = mp.mpf(cres["contour"][f"{th_s}:{n}"][0])
            ac = residue_contour_audit(n, th)
            e_w = float(abs(w49c - dm) / abs(dm))
            e_a = float(abs(ac - dm) / abs(dm))
            max_w49_contour = max(max_w49_contour, e_w)
            max_audit_contour = max(max_audit_contour, e_a)
            res_rows.append({"theta": th_s, "n": n, "exact": s45(dm, 30), "w49_contour": s45(w49c, 30),
                             "rel_err_w49_contour": e_w, "rel_err_audit_contour": e_a})
    residues_err = max(max_w49_contour, 0.0 if all_equal else 1.0)
    det_r = {"derived_equals_w49_closed_form_exactly": all_equal, "rows": res_rows,
             "max_rel_err_w49_contour": max_w49_contour, "max_rel_err_audit_contour": max_audit_contour,
             "derivation": "Res_{s=n} Gamma(1-s) = (-1)^n/(n-1)!; Gamma(1-t)/Gamma(1+t) at t = -n theta and "
                           "Gamma(1-u)/Gamma(1+u) at u = -n + n theta reduce to finite products; exact in theta"}

    # ---- taylor ----
    cl = closed_couplings()
    moms = k["moments"]
    tay_rows = {}
    for kk in MOMENT_KS:
        tay_rows[f"m{kk}"] = {
            "audit": s45(moms[kk], 60),
            "w49_committed_float": kern["moments_float"][str(kk)],
            "w49_replay_decimal": ck["decimal_moments"][str(kk)],
            "rel_err_float": rel_err(mp.mpf(kern["moments_float"][str(kk)]), moms[kk]),
            "rel_err_decimal": rel_err(mp.mpf(ck["decimal_moments"][str(kk)]), moms[kk]),
        }
    for name, key65, keydec in (("g0_R4", "gamma_hh_quartic_65d", "g0_R4"), ("g2_D4R4", "g2_D4R4_65d", "g2_D4R4"),
                                ("g3_D6R4", "g3_D6R4_65d", "g3_D6R4")):
        tay_rows[name] = {
            "audit": s45(cl[name], 60),
            "w49_eft_65d": eft[key65],
            "w49_replay_decimal": ck["decimal"][keydec],
            "rel_err_eft_65d": rel_err(mp.mpf(eft[key65]), cl[name]),
            "rel_err_decimal": rel_err(mp.mpf(ck["decimal"][keydec]), cl[name]),
        }
    tay_rows["g0_R4"]["w49_committed_float"] = kern["a2d_g0_R4"]
    tay_rows["g0_R4"]["rel_err_float"] = rel_err(mp.mpf(kern["a2d_g0_R4"]), cl["g0_R4"])
    for name, key in (("g2_over_g0", "a2d_g2_over_g0"), ("g3_over_g0", "a2d_g3_over_g0")):
        num = cl["g2_D4R4"] if name.startswith("g2") else cl["g3_D6R4"]
        val = num / cl["g0_R4"]
        tay_rows[name] = {"audit": s45(val, 60), "w49_committed_float": kern[key],
                          "rel_err_float": rel_err(mp.mpf(kern[key]), val)}
    fwd = {ch: {int(kk): from_c(v) for kk, v in d.items()} for ch, d in cp_cache["forward"].items()}
    dbl = {kk: from_c(v) for kk, v in cp_cache["double"].items()}
    hh = fwd["hh_pp"]
    cauchy_checks = {
        "hh_pp_s1_minus_1": float(abs(hh[1] - 1)),
        "hh_pp_s2_abs (c_hh)": float(abs(hh[2])),
        "hh_pp_s3_abs": float(abs(hh[3])),
        "hh_pp_s4_vs_2zeta3_m3": float(abs(hh[4] - cl["g0_R4"]) / cl["g0_R4"]),
        "hh_pp_s5_abs": float(abs(hh[5])),
        "hh_pp_s6_vs_2zeta5_m5": float(abs(hh[6] - cl["g2_D4R4"]) / cl["g2_D4R4"]),
        "gg_pp_s2_minus_2 (g_2)": float(abs(fwd["gg_pp"][2] - 2)),
        "psipsi_pp_s2_minus_1 (c_4psi)": float(abs(fwd["psipsi_pp"][2] - 1)),
        "F_s2t_plus_g0": float(abs(dbl["2,1"] + cl["g0_R4"]) / cl["g0_R4"]),
        "F_st2_plus_g0": float(abs(dbl["1,2"] + cl["g0_R4"]) / cl["g0_R4"]),
        "F_s4t_plus_g2": float(abs(dbl["4,1"] + cl["g2_D4R4"]) / cl["g2_D4R4"]),
        "F_s3t2_plus_2g2": float(abs(dbl["3,2"] + 2 * cl["g2_D4R4"]) / cl["g2_D4R4"]),
        "F_s4t2_minus_g3": float(abs(dbl["4,2"] - cl["g3_D6R4"]) / cl["g3_D6R4"]),
        "F_s3t3_minus_2g3": float(abs(dbl["3,3"] - 2 * cl["g3_D6R4"]) / cl["g3_D6R4"]),
        "F_s2_abs": float(abs(dbl["2,0"])),
        "F_t2_abs": float(abs(dbl["0,2"])),
    }
    c_hh_abs = float(abs(hh[2]))
    closed_vs_cauchy = ("hh_pp_s4_vs_2zeta3_m3", "hh_pp_s6_vs_2zeta5_m5", "F_s2t_plus_g0", "F_st2_plus_g0", "F_s4t_plus_g2",
                        "F_s3t2_plus_2g2", "F_s4t2_minus_g3", "F_s3t3_minus_2g3")
    taylor_w49 = max(v for row in tay_rows.values() for kk, v in row.items() if kk.startswith("rel_err"))
    taylor_closed = max(cauchy_checks[kk] for kk in closed_vs_cauchy)
    taylor_err = max(taylor_w49, taylor_closed)
    det_t = {
        "rows": tay_rows,
        "max_rel_err_w49_vs_audit": taylor_w49,
        "max_rel_err_closed_forms_vs_cauchy": taylor_closed,
        "metric_definition": "max of the W49-vs-audit relative errors (moments, g0, g2, g3, ratios; float, decimal and "
                             "65-digit strings) and of the closed-form-vs-Cauchy relative errors of g0, g2, g3",
        "closed_forms": "g0_R4 = 2 zeta(3) m3, g2_D4R4 = 2 zeta(5) m5, g3_D6R4 = 2 zeta(3)^2 m6",
        "cauchy_extraction": {
            "params": cp_cache["params"],
            "forward_pole_subtracted_coefficients": {ch: {kk: v for kk, v in d.items()} for ch, d in cp_cache["forward"].items()},
            "F_double_taylor_coefficients": cp_cache["double"],
            "checks_vs_closed_forms": cauchy_checks,
            "expectation": "pole-subtracted forward hh_pp = s + 2 sum_{k odd >= 3} zeta(k) m_k s^(k+1); F = 1 + stu [g0 + "
                           "(g2/2)(s^2 + t^2 + u^2) + g3 stu + ...]; g_2 and c_4psi are the s^2 coefficients of gg_pp and "
                           "psipsi_pp (contact terms, C_EH = 2/(3 m1^2), C_4psi = 1/(3 m1^2))",
        },
    }

    # ---- c2 ----
    th_poly = flint.fmpq_poly([0, 1])
    w49_weight = (1 - th_poly) ** 5 * jacobi_poly_theta(1, 0, 2)
    brief_weight = (1 - th_poly) ** 5 * jacobi_poly_theta(2, 1, 0)
    c2 = c2_exact(N_LEVELS, w49_weight)
    c2_brief = c2_exact(4, brief_weight)
    c2_mp = [None] + [mp.mpf(x.numerator) / x.denominator for x in c2[1:]]
    exact_blob = "\n".join(f"{x.numerator}/{x.denominator}" for x in c2[1:])
    num_all = cc2["c2_numeric_all"]
    num_errs = [float(abs(mp.mpf(num_all[n - 1]) - c2_mp[n]) / c2_mp[n]) for n in range(1, N_LEVELS + 1)]
    samp = {}
    for n_s, v in e1["species"]["c2_sample"].items():
        n = int(n_s)
        samp[n_s] = {"exact": s45(c2_mp[n], 30), "w49_committed": v, "rel_err": rel_err(mp.mpf(v), c2_mp[n])}
    c2_err = max(max(num_errs), max(r["rel_err"] for r in samp.values()))
    det_c2 = {
        "weight_in_w49_code": "2 (1 - theta)^5 P_1^(0,2)(1 - 2 theta) = 2 (1 - theta)^4 d^2_11(theta), "
                              "P_1^(0,2)(1 - 2 theta) = 1 - 4 theta (scipy eval_jacobi(1, 0, 2, .))",
        "brief_identity_P2_10": {
            "weight": "(1 - theta)^5 P_2^(1,0)(1 - 2 theta), P_2^(1,0)(1 - 2 theta) = 3 - 12 theta + 10 theta^2",
            "c2_1_to_4": [f"{x.numerator}/{x.denominator}" for x in c2_brief[1:]],
            "matches_w49": False,
        },
        "c2_1_to_4_exact": [f"{x.numerator}/{x.denominator}" for x in c2[1:5]],
        "exact_sha256": hashlib.sha256(exact_blob.encode()).hexdigest(),
        "committed_sample": samp,
        "numeric_all_max_rel_err": max(num_errs),
        "numeric_all_argmax_n": 1 + max(range(N_LEVELS), key=lambda i: num_errs[i]),
        "w49_claimed_max_rel": e1["weyl_crossing_regge"]["c2_numeric_vs_flint_exact_max_rel"],
        "numeric_all_identity": "c2_numeric_all uses Gamma(n - x) Gamma(x) sin(pi x)/pi = prod_{k=1}^{n-1} (k - x), "
                                "x = n theta, on strips [k/n, (k+1)/n] (all strips for n <= 80, first 60 and last 12 above)",
    }

    # ---- species ----
    pw_audit = {h: {ch: (from_c(pw_cache["horizons"][h]["fine"][ch][:2]), from_c(pw_cache["horizons"][h]["fine"][ch][2:]))
                    for ch in CHANNELS} for h in HORIZONS}
    sp_rows, pw_rows = {}, {}
    signs_ok = True
    root_errs = {}
    for h in HORIZONS:
        t250 = tau2(h, c2_mp, stab[h], N_LEVELS)
        t125 = tau2(h, c2_mp, stab[h], 125)
        r250 = species_root(t250, pw_audit[h])
        r125 = species_root(t125, pw_audit[h])
        w_row = csp["rows"][h]
        pw_w49 = {ch: (mp.mpc(*w_row["pw"][ch][0]), mp.mpc(*w_row["pw"][ch][1])) for ch in CHANNELS}
        r_w49pw = species_root(t250, pw_w49)
        tau_w49 = mp.mpc(*w_row["tau250"])
        r_w49tau = species_root(tau_w49, pw_audit[h])
        root250 = r250["root"] * MP_GEV
        root125 = r125["root"] * MP_GEV
        committed = e1["species"]["horizons"][h]
        replay = w_row["r250"]["root"]
        errs = {
            "vs_committed": rel_err(mp.mpf(committed["root_gev_250"]), root250),
            "vs_replay": rel_err(mp.mpf(replay), root250),
            "vs_committed_125": rel_err(mp.mpf(committed["root_gev_125"]), root125),
        }
        root_errs[h] = errs
        ok = r250["lower_sign"] == 1 and r250["upper_sign"] == 1
        signs_ok = signs_ok and ok
        pw_rows[h] = {}
        for ch in CHANNELS:
            a_l, a_b = pw_audit[h][ch]
            w_l, w_b = pw_w49[ch]
            base = pw_cache["horizons"][h]["base"][ch]
            pw_rows[h][ch] = {
                "audit_linear": c45(a_l, 30), "audit_box": c45(a_b, 30),
                "w49_linear": w_row["pw"][ch][0], "w49_box": w_row["pw"][ch][1],
                "rel_err_linear": float(abs(w_l - a_l) / abs(a_l)), "rel_err_box": float(abs(w_b - a_b) / abs(a_b)),
                "audit_base_vs_fine_linear": float(abs(from_c(base[:2]) - a_l) / abs(a_l)),
                "audit_base_vs_fine_box": float(abs(from_c(base[2:]) - a_b) / abs(a_b)),
                "audit_parts_fine": pw_cache["horizons"][h]["parts_fine"][ch],
            }
        sp_rows[h] = {
            "root_gev_250": float(root250),
            "root_over_mp_250": float(r250["root"]),
            "root_gev_250_45d": s45(root250),
            "binding_alpha_250": float(h),
            "lower_sign": r250["lower_sign"],
            "upper_sign": r250["upper_sign"],
            "criterion_below": float(r250["lower_val"]),
            "criterion_above": float(r250["upper_val"]),
            "bracket_index": r250["bracket_index"],
            "sign_changes_on_grid": r250["sign_changes"],
            "root_gev_125": float(root125),
            "binding_alpha_125": float(h),
            "lower_sign_125": r125["lower_sign"],
            "upper_sign_125": r125["upper_sign"],
            "rel_truncation_shift": float(abs(root250 - root125) / root250),
            "tau2_250": c45(t250, 30),
            "tau2_125": c45(t125, 30),
            "w49_tau2_250_replay": w_row["tau250"],
            "tau2_250_rel_err_w49": float(abs(tau_w49 - t250) / abs(t250)),
            "w49_committed_root_gev_250": committed["root_gev_250"],
            "w49_replay_root_gev_250": replay,
            "w49_replay_root_gev_125": w_row["r125"]["root"],
            "rel_err": errs,
            "root_gev_audit_tau_w49_pw": float(r_w49pw["root"] * MP_GEV),
            "root_gev_w49_tau_audit_pw": float(r_w49tau["root"] * MP_GEV),
        }
    species_err = max(root_errs["100.5"]["vs_committed"], root_errs["100.5"]["vs_replay"])
    all_h_err = max(max(v["vs_committed"], v["vs_replay"]) for v in root_errs.values())

    # ---- partial-wave diagnostics ----
    sym = {}
    for h in HORIZONS:
        srec = ck["smear_symmetry"][h]
        samples = []
        for smp in srec["samples"]:
            q = mp.mpf(float(smp["q"]))
            a = dv_single(float(h), q)
            fw, bw = mp.mpc(*smp["forward"]), mp.mpc(*smp["backward"])
            samples.append({"q": smp["q"], "audit_dv": c45(a, 25), "w49_forward_node": smp["forward"],
                            "w49_backward_node": smp["backward"],
                            "rel_err_forward": float(abs(fw - a) / abs(a)), "rel_err_backward": float(abs(bw - a) / abs(a))})
        sym[h] = {"w49_max_rel_forward_vs_backward": srec["max_rel_dv"], "q_at_max": srec["q_at_max"], "samples": samples}
    pole_chk = {}
    for h in HORIZONS:
        a = mp.mpf(pw_cache["horizons"][h]["parts_fine"]["hh_pp"]["pole"][0])
        pole_chk[h] = {"audit_exact": s45(a, 30), "w49_angle_rule": ck["hh_pp_pole_only_J2"][h],
                       "rel_err": rel_err(mp.mpf(ck["hh_pp_pole_only_J2"][h]), a)}
    wig = {}
    ths = [mp.mpf(t) for t in ck["wigner_thetas"]]
    forms = {"0,0": lambda t: 1 - 6 * t + 6 * t * t, "4,4": lambda t: (1 - t) ** 2, "2,2": lambda t: (1 - t) * (1 - 4 * t)}
    for key, f in forms.items():
        wig[key] = max(float(abs(mp.mpf(v) - f(t))) for v, t in zip(ck["wigner_d2"][key], ths))

    # ---- couplings handed to the AMD-01 scoring ----
    tol0 = json.loads((HERE / "design_gate.json").read_text())["p1"]["c_hh_structural_zero_tol"]
    c_hh_raw = mp.re(hh[2])
    couplings = {
        "g_2": s45(mp.re(fwd["gg_pp"][2])),
        "c_4psi": s45(mp.re(fwd["psipsi_pp"][2])),
        "c_hh_raw": s45(c_hh_raw),
        "c_hh_abs": c_hh_abs,
        "c_hh_structural_zero_tol": tol0,
        "c_hh_input": "0" if c_hh_abs <= tol0 else s45(c_hh_raw),
        "g0_R4": s45(cl["g0_R4"]),
        "c_hpsi": s45(cl["g0_R4"]),
        "c_R2": "0",
        "f_2": "0",
        "g_3": "0",
        "beta": "0",
        "c_R2F2": "0",
        "provenance": {
            "g_2": "s^2 coefficient of the pole-subtracted forward gg_pp amplitude, double Cauchy extraction",
            "c_4psi": "s^2 coefficient of the pole-subtracted forward psipsi_pp amplitude, double Cauchy extraction",
            "c_hh": "s^2 coefficient of the pole-subtracted forward hh_pp amplitude, double Cauchy extraction; set to 0 "
                    "when |extraction| <= design_gate p1.c_hh_structural_zero_tol",
            "g0_R4": "2 zeta(3) m3 from the audit moment (matches the s^4 Cauchy coefficient)",
            "c_hpsi": "equal to g0_R4, as in the W49 coupling map (crossing-symmetric constant term of the smear)",
            "c_R2": "0: Gauss-Bonnet is topological in 4D and the R^2, Ric^2 terms are removable by field redefinition, so "
                    "no R^2 coefficient is visible in on-shell 4-graviton tree amplitudes; the C-infinity amplitude has no "
                    "helicity-flip structure that would carry one",
            "f_2, g_3, beta, c_R2F2": "0: the W49 C-infinity amplitudes contain no gg_flip, R^3 or R^2 F^2 columns",
        },
    }

    rebuild = {
        "z_inf": max(z_errs.values()),
        "rho_endpoints": rho_end_err,
        "hilbert": hilbert_err,
        "residues": residues_err,
        "taylor": taylor_err,
        "c2": c2_err,
        "species_root": species_err,
    }
    notes += [
        "pw_coeffs_independent: the J = 2 coefficients come from an independent x-cell x theta tensor projection of the "
        "amplitude formulas (W47 polynomials, C-infinity smear with exact Virasoro-Shapiro pole subtraction, the "
        "threshold box) in 80-digit arb balls; base and fine rules agree to the level listed per entry.",
        "hh_pp and scalar (the two (0,0) channels, the only ones with a backward u-channel pole) differ from W49 by "
        "~1e-7 (alpha = 10.5) to ~1.3e-6 (alpha = 100.5); gg_pm and psipsi_pm agree to ~1e-14.  W49's pole-only "
        "projection agrees with the audit's exact closed form to ~1e-15, and W49's float smear is not symmetric under "
        "theta <-> 1 - theta at backward boundary-layer nodes (relative forward/backward mismatch up to ~1e6 at "
        "q ~ 1e-13); the audit dv agrees with W49's forward nodes, not its backward nodes (pw_diagnostics).",
        "hilbert metric: complex w is excluded because W49's S_uv_inf casts its input to float (ComplexWarning, the "
        "imaginary part is discarded) and no W49 code path passes complex w; the 96-node W49 rule extended to complex "
        "w is reported separately in details.hilbert.complex_points.",
        "rho_endpoints: W49 evaluates rho at 1.0 + 0.001 and 2.5 - 0.001 in binary64; the error at the decimal points "
        "is dominated by that input rounding (the exponent changes by ~3.7e5 per unit u), the residual at the binary64 "
        "inputs is float cancellation in 1 - xi^2.",
        "c2: the brief's identity with P_2^(1,0)(1 - 2 theta) does not match W49 (c2[1] = 23/42 vs 1/7); W49's code "
        "and the W46 exact reference use P_1^(0,2)(1 - 2 theta) = 1 - 4 theta, i.e. (1 - theta)^4 d^2_11.",
        "species roots are computed at alpha = horizon only; W49 reports binding_alpha = horizon at every horizon, "
        "so the horizon root equals the alpha = horizon root under W49's own rows.",
        "species root shifts are attributed by cross roots (details.species.horizons): the audit tau_2 with W49's "
        "partial-wave coefficients reproduces W49's root, and W49's tau_2 with the audit coefficients reproduces the "
        "audit root, so the residual root differences come from the hh_pp and scalar coefficients, not from tau_2.",
        "W49's 65-digit coupling strings (eft.json) and its decimal moments agree with the audit only to ~1e-53 "
        "relative (decimal Gauss-Legendre accuracy), not to 65 digits.",
        "couplings cache: Cauchy coefficients are stored to 75 significant digits; the closed-form-vs-Cauchy checks "
        "are limited by that storage and by the 80-digit arb working precision.",
        "Scope: finite numerical and exact-arithmetic checks of the W49 C-infinity model as implemented; nothing here "
        "establishes full quantum-gravity consistency, and the IR regulator mu and the UV mass are model parameters, "
        "not identified with either paper's nonlinear regulator or with a running scale.",
    ]
    return {
        "audit_id": "W50-XCINF-EIKONAL",
        "probe": "P1 independent high-precision rebuild",
        "rebuild": rebuild,
        "c_hh_extracted_abs": c_hh_abs,
        "species_signs_ok": bool(signs_ok),
        "pw_coeffs_independent": True,
        "details": {
            "z_inf": det_z,
            "rho_endpoints": ends,
            "hilbert": det_h,
            "residues": det_r,
            "taylor": det_t,
            "c2": det_c2,
            "species": {"horizons": sp_rows, "rel_err_by_horizon": root_errs, "max_rel_err_all_horizons": all_h_err,
                        "levels": N_LEVELS, "c_grav": "53/30",
                        "states": "v = (0, sqrt(144/120), -sqrt(144/120), sqrt(4/120)) on (hh_pp, gg_pm, psipsi_pm, scalar)",
                        "scan": "m on 64 log-spaced points in [1e-4, 1]; root in the first sign-change bracket"},
            "pw_coeffs": pw_rows,
            "pw_rules": pw_cache["rules"],
            "pw_diagnostics": {"hh_pp_pole_only_vs_w49_angle_rule": pole_chk, "w49_smear_symmetry": sym,
                               "w48_wigner_d2_max_abs_dev_from_standard": wig},
            "couplings_for_amd01": couplings,
            "cache_check": cache_check,
            "precision": {"mpmath_dps": DPS, "arb_digits": ARB_DPS, "kernel_quadrature": "tanh-sinh at 90 and 110 digits, "
                          "trapezoid in Y = atanh(xi) at h = 1/40 and 1/80"},
        },
        "child_commands": CHILD_COMMANDS,
        "notes": notes,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    out = build(check=args.check)
    cc = out["details"].pop("cache_check")  # kept out of the JSON so --check reproduces the full run byte for byte
    if cc:
        print("cache check", json.dumps(cc, sort_keys=True))
    dump(RESULTS / "p1_rebuild.json", out)
    print(json.dumps(out["rebuild"], indent=2, sort_keys=True))
    print("c_hh_extracted_abs", out["c_hh_extracted_abs"], "species_signs_ok", out["species_signs_ok"])


if __name__ == "__main__":
    main()
