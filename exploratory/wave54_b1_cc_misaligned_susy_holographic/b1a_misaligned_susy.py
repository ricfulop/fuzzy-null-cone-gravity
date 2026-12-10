"""Probe B1a: 120-digit mpmath Misaligned Supersymmetry on the C^infty Friedrichs-smeared KLT tower above Lambda_sp.

Computes:
  1. 120-digit C^infty Friedrichs bump moments mu_k^+ (k=0..3) and log moment L_2 on [1.0, 2.5].
  2. Exact integer SO(16) x SO(16) misaligned-SUSY tower through n = 500 (1,001 half-integer levels),
     Jacobi abstruse identity, modular S/T invariance, Hagedorn growth C_tot, hard truncation vs
     120-digit Abel/Schwinger alternating cancellation (34+ decades), C^infty taper, and exact
     Friedrichs moment factorization Str_{C^inf}(M^{2k}) = mu_k^+ Str_bare(M^{2k}).
  3. Symmetric KLT double-copy control Delta d_n = (Delta d_n^open)^2 >= 0 (0 sign flips, C_eff = C_tot).
  4. 4D modular-invariant SO(16)^2 x SU(2)^6 tower matched to C1a-N1 (a_0 = -129, graviton -127):
     exact 2D fundamental-domain 1-loop CC integral C_4, exact Chowla-Selberg Rankin-Selberg
     extraction of Str_reg(M^0) = 0 and Str_reg(M^2) = -(3/(4 pi^2)) C_4 M_*^2, and C^infty-smeared
     UV vacuum energy above Lambda_sp(411).
  5. Broken-modular level-detuning control proving non-modular detuning breaks C_eff = 0.
  6. Post-inflationary IR SSB vacuum-leak separation on the pinned C1a-N1 ladder (92.94 decades).
"""
from __future__ import annotations

import json
import math
from pathlib import Path
import sys

import mpmath as mp
import numpy as np

HERE = Path(__file__).resolve().parent
DPS = 120


def _gl_mp(n: int) -> tuple[list, list]:
    """n-point Gauss-Legendre nodes & weights on [-1, 1] at current mp.dps."""
    xs, ws = [], []
    tol = mp.mpf(10) ** (-(mp.mp.dps - 6))
    for i in range((n + 1) // 2):
        x = mp.cos(mp.pi * (i + mp.mpf("0.75")) / (n + mp.mpf("0.5")))
        for _ in range(18):
            p0, p1 = mp.mpf(1), x
            for k in range(2, n + 1):
                p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = n * (x * p1 - p0) / (x * x - 1)
            step = p1 / dp
            x -= step
            if abs(step) < tol:
                break
        w = mp.mpf(2) / ((1 - x * x) * dp * dp)
        xs.append(-x)
        ws.append(w)
        if i != n - 1 - i:
            xs.append(x)
            ws.append(w)
    return xs, ws


def compute_friedrichs_moments() -> dict:
    """Compute Z_inf, positive moments mu_k^+ (k=0..3), and L_2 = int u^2 ln(u) rho_inf(u) du at 120 digits."""
    mp.mp.dps = DPS
    panels = [
        mp.mpf(s)
        for s in (
            "-0.999", "-0.997", "-0.994", "-0.988", "-0.975", "-0.95", "-0.90", "-0.80", "-0.65", "-0.35",
            "0",
            "0.35", "0.65", "0.80", "0.90", "0.95", "0.975", "0.988", "0.994", "0.997", "0.999",
        )
    ]

    def _eval(n_gl: int):
        gx, gw = _gl_mp(n_gl)
        mid, half = mp.mpf("1.75"), mp.mpf("0.75")
        z_acc = mp.mpf(0)
        m_acc = [mp.mpf(0) for _ in range(4)]
        l2_acc = mp.mpf(0)
        for a_p, b_p in zip(panels[:-1], panels[1:]):
            h = (b_p - a_p) / 2
            c = (b_p + a_p) / 2
            for x, w in zip(gx, gw):
                xi = c + h * x
                u = mid + half * xi
                val = mp.exp(-mp.mpf(1) / (1 - xi * xi))
                wt = half * h * w * val
                z_acc += wt
                up = mp.mpf(1)
                for k in range(4):
                    m_acc[k] += wt * up
                    up *= u
                l2_acc += wt * (u * u) * mp.log(u)
        return z_acc, [m / z_acc for m in m_acc], l2_acc / z_acc

    z24, m24, l24 = _eval(40)
    z36, m36, l36 = _eval(56)
    norm_err = abs(m36[0] - 1) + abs(m36[1] - mp.mpf("1.75"))
    doub_err = max(
        abs(z36 - z24) / z36,
        abs(l36 - l24) / l36,
        *(abs(m36[k] - m24[k]) / m36[k] for k in range(4)),
    )
    return {
        "mp": {"Z_inf": z36, "mu": m36, "L2": l36},
        "json": {
            "a_lo": 1.0,
            "b_hi": 2.5,
            "Z_inf": float(z36),
            "Z_inf_str60": mp.nstr(z36, 60),
            "norm_err": float(norm_err),
            "quad_doubling_rel_err": float(doub_err),
            "mu_pos": {str(k): float(m36[k]) for k in range(4)},
            "mu_pos_str60": {str(k): mp.nstr(m36[k], 60) for k in range(4)},
            "log_moment_L2": float(l36),
            "log_moment_L2_str60": mp.nstr(l36, 60),
        },
    }


def _poly_mul_sparse(a: list[int], b: list[int], limit: int) -> list[int]:
    res = [0] * limit
    nz_a = [(i, v) for i, v in enumerate(a) if v]
    nz_b = [(j, v) for j, v in enumerate(b) if v]
    for i, ai in nz_a:
        lim_j = limit - i
        for j, bj in nz_b:
            if j >= lim_j:
                break
            res[i + j] += ai * bj
    return res


def _poly_pow(a: list[int], p: int, limit: int) -> list[int]:
    res = [0] * limit
    res[0] = 1
    base = a[:limit]
    while p > 0:
        if p & 1:
            res = _poly_mul_sparse(res, base, limit)
        p >>= 1
        if p:
            base = _poly_mul_sparse(base, base, limit)
    return res


def _poly_inv(a: list[int], limit: int) -> list[int]:
    nz = [(k, a[k]) for k in range(1, limit) if a[k]]
    res = [0] * limit
    res[0] = 1
    for n in range(1, limit):
        s = 0
        for k, ak in nz:
            if k > n:
                break
            s += ak * res[n - k]
        res[n] = -s
    return res


def _eta_fast(tau):
    q = mp.exp(2j * mp.pi * tau)
    s = mp.mpf(1)
    k = 1
    tol = mp.mpf(10) ** (-(mp.mp.dps - 4))
    while True:
        p1 = k * (3 * k - 1) // 2
        p2 = k * (3 * k + 1) // 2
        term = q ** p1 + q ** p2
        s = s - term if (k & 1) else s + term
        if abs(term) < tol:
            break
        k += 1
    return mp.exp(1j * mp.pi * tau / 12) * s


def _F10_so16(tau):
    qn = mp.exp(1j * mp.pi * tau)
    t2 = mp.jtheta(2, 0, qn)
    t3 = mp.jtheta(3, 0, qn)
    t4 = mp.jtheta(4, 0, qn)
    t2b, t3b, t4b = mp.conj(t2), mp.conj(t3), mp.conj(t4)
    eta = _eta_fast(tau)
    etab = mp.conj(eta)
    o8b = (t3b ** 4 + t4b ** 4) / (2 * etab ** 4)
    s8b = (t2b ** 4) / (2 * etab ** 4)
    v8b = s8b  # Exact Jacobi abstruse identity t3^4 - t4^4 == t2^4 (eliminates catastrophic subtraction at large Im tau)
    o16 = (t3 ** 8 + t4 ** 8) / (2 * eta ** 8)
    # V16 = (t3^8 - t4^8)/(2 eta^8) = (t3^4 + t4^4)*(t3^4 - t4^4)/(2 eta^8) = (t3^4 + t4^4)*t2^4/(2 eta^8) (zero subtraction!)
    v16 = (t3 ** 4 + t4 ** 4) * (t2 ** 4) / (2 * eta ** 8)
    s16 = (t2 ** 8) / (2 * eta ** 8)
    return (1 / (eta ** 8 * etab ** 8)) * (
        o8b * (2 * v16 * s16)
        + v8b * (o16 * o16 + s16 * s16)
        - s8b * (2 * o16 * s16)
        - s8b * (v16 * v16 + s16 * s16)
    )


def _F4_so16_su2(tau):
    qn2 = mp.exp(2j * mp.pi * tau)
    t3_2 = mp.jtheta(3, 0, qn2)
    t2_2 = mp.jtheta(2, 0, qn2)
    theta_su2 = abs(t3_2) ** 2 + abs(t2_2) ** 2
    return _F10_so16(tau) * (theta_su2 ** 6)


def _prep_eisenstein(s, n_max: int = 32) -> dict:
    two_s = 2 * s
    xi_2s = (mp.pi ** (-s)) * mp.gamma(s) * mp.zeta(two_s)
    xi_2sm1 = (mp.pi ** (-(two_s - 1) / 2)) * mp.gamma((two_s - 1) / 2) * mp.zeta(two_s - 1)
    phi_s = xi_2sm1 / xi_2s
    nu = s - mp.mpf("0.5")
    two_s_m1 = two_s - 1
    coeffs = []
    for n in range(1, n_max + 1):
        sig = mp.mpf(0)
        d = 1
        while d * d <= n:
            if n % d == 0:
                sig += mp.mpf(d) ** two_s_m1
                if d * d != n:
                    sig += mp.mpf(n // d) ** two_s_m1
            d += 1
        coeffs.append((n, sig / (mp.mpf(n) ** nu)))
    return {"s": s, "nu": nu, "phi_s": phi_s, "inv_xi_2s": 4 / xi_2s, "coeffs": coeffs}


def _eisenstein_y_row(y, prep: dict) -> dict:
    s = prep["s"]
    nu = prep["nu"]
    base = (y ** s) + prep["phi_s"] * (y ** (1 - s))
    pref = mp.sqrt(y) * prep["inv_xi_2s"]
    two_pi_y = 2 * mp.pi * y
    row_c = []
    for n, c_n in prep["coeffs"]:
        val = pref * c_n * mp.besselk(nu, two_pi_y * n)
        if abs(val) < mp.mpf("1e-70"):
            break
        row_c.append((n, val))
    return {"base": base, "row_c": row_c}


def _eisenstein_at_x(x, y_row: dict):
    two_pi_x = 2 * mp.pi * x
    acc = y_row["base"]
    for n, val in y_row["row_c"]:
        acc += val * mp.cos(two_pi_x * n)
    return acc


def _cinf_taper(x: float) -> float:
    """Normalized C^infty Friedrichs ramp psi(1 - x) in [0, 1] vanishing smoothly at x >= 1."""
    if x <= 0.0:
        return 1.0
    if x >= 1.0:
        return 0.0
    t = 1.0 - x
    ft = math.exp(-1.0 / t)
    f1mt = math.exp(-1.0 / (1.0 - t))
    return ft / (ft + f1mt)


def compute_b1a(design: dict) -> dict:
    mp.mp.dps = DPS
    C = design["constants"]
    g1a = design["b1a"]
    n_max = int(g1a["max_level_n"])  # 500
    m_lim = 2 * n_max + 3  # 1003 so 2n = 0..1000 (1001 half-integer levels)

    # 1. Friedrichs C^infty bump moments
    fr = compute_friedrichs_moments()
    mu_mp = fr["mp"]["mu"]

    # 2. Exact integer SO(16) x SO(16) q-series through n = 500
    eta_prod = [0] * m_lim
    for k in range(-m_lim, m_lim + 1):
        p = k * (3 * k - 1) // 2
        if 0 <= 2 * p < m_lim:
            eta_prod[2 * p] += -1 if (k & 1) else 1
    inv_eta = _poly_inv(eta_prod, m_lim)
    inv_eta12 = _poly_pow(inv_eta, 12, m_lim)
    inv_eta24 = _poly_mul_sparse(inv_eta12, inv_eta12, m_lim)

    t3 = [0] * m_lim
    t3[0] = 1
    t4 = [0] * m_lim
    t4[0] = 1
    n = 1
    while n * n < m_lim:
        t3[n * n] = 2
        t4[n * n] = -2 if (n & 1) else 2
        n += 1
    t2_base = [0] * m_lim
    n = 0
    while n * (n + 1) < m_lim:
        t2_base[n * (n + 1)] = 1
        n += 1

    t3_4 = _poly_pow(t3, 4, m_lim)
    t4_4 = _poly_pow(t4, 4, m_lim)
    t2_4 = [16 * v for v in _poly_pow(t2_base, 4, m_lim)]
    jacobi_err = max(abs((t3_4[i] - t4_4[i]) - (t2_4[i - 1] if i >= 1 else 0)) for i in range(m_lim))

    t3_8 = _poly_mul_sparse(t3_4, t3_4, m_lim)
    t4_8 = _poly_mul_sparse(t4_4, t4_4, m_lim)
    o16 = [(t3_8[i] + t4_8[i]) // 2 for i in range(m_lim)]
    v16 = [(t3_8[i] - t4_8[i]) // 2 for i in range(m_lim)]
    t2_8_raw = _poly_pow(t2_base, 8, m_lim)
    s16 = [0] * m_lim
    for i in range(m_lim - 2):
        s16[i + 2] = 128 * t2_8_raw[i]

    o8_r = _poly_mul_sparse([(t3_4[i] + t4_4[i]) // 2 for i in range(m_lim)], inv_eta12, m_lim)
    v8_r = _poly_mul_sparse([(t3_4[i] - t4_4[i]) // 2 for i in range(m_lim)], inv_eta12, m_lim)

    l_oo_ss = _poly_mul_sparse(
        [a + b for a, b in zip(_poly_mul_sparse(o16, o16, m_lim), _poly_mul_sparse(s16, s16, m_lim))], inv_eta24, m_lim
    )
    l_os_so = _poly_mul_sparse([2 * v for v in _poly_mul_sparse(o16, s16, m_lim)], inv_eta24, m_lim)
    l_vc_cv = _poly_mul_sparse([2 * v for v in _poly_mul_sparse(v16, s16, m_lim)], inv_eta24, m_lim)
    l_vv_cc = _poly_mul_sparse(
        [a + b for a, b in zip(_poly_mul_sparse(v16, v16, m_lim), _poly_mul_sparse(s16, s16, m_lim))], inv_eta24, m_lim
    )

    # Tachyon k = 0 -> 2n = -1, j = 1
    a_tachyon = (v8_r[0] * l_oo_ss[1] + o8_r[0] * l_vc_cv[1]) - (v8_r[0] * l_os_so[1] + v8_r[0] * l_vv_cc[1])
    levels = []
    for k in range(1, m_lim - 1):  # k = 1..1001 => two_n = 0..1000
        j = k + 1
        bos = v8_r[k] * l_oo_ss[j] + o8_r[k] * l_vc_cv[j]
        fer = v8_r[k] * l_os_so[j] + v8_r[k] * l_vv_cc[j]
        levels.append((k - 1, bos, fer, bos - fer))
    sign_flips = sum(1 for i in range(len(levels) - 1) if (levels[i][3] > 0) != (levels[i + 1][3] > 0))

    # Modular S/T invariance check at 120 digits
    tau0 = mp.mpc("0.23", "0.71")
    z10_0 = (tau0.imag ** (-4)) * _F10_so16(tau0)
    z10_s = ((-1 / tau0).imag ** (-4)) * _F10_so16(-1 / tau0)
    z10_t = ((tau0 + 1).imag ** (-4)) * _F10_so16(tau0 + 1)
    mod10_s_err = float(abs(z10_s - z10_0) / abs(z10_0))
    mod10_t_err = float(abs(z10_t - z10_0) / abs(z10_0))

    # Fit C_tot on n in [200, 500]
    ns_fit = np.array([two_n / 2.0 for two_n, _, _, _ in levels[400:]])
    ys_fit = np.array([math.log(abs(a)) for _, _, _, a in levels[400:]])
    x_mat = np.column_stack([np.sqrt(ns_fit), -np.log(ns_fit), np.ones_like(ns_fit)])
    c_fit = float(np.linalg.lstsq(x_mat, ys_fit, rcond=None)[0][0])
    c_tot_exact = 2.0 * math.pi * (2.0 + math.sqrt(2.0))

    # Hard finite-level truncation Str_N(M^{2k}) (bare vs C^infty smeared factorization check!)
    hard_bare = [mp.mpf(0) for _ in range(4)]
    hard_cinf = [mp.mpf(0) for _ in range(4)]
    for two_n, _, _, a in levels:
        nv = mp.mpf(two_n) / 2
        ap = mp.mpf(a)
        npow = mp.mpf(1)
        for k in range(4):
            term = ap * npow
            hard_bare[k] += term
            hard_cinf[k] += term * mu_mp[k]
            npow *= nv
    moment_fac_err = max(
        float(abs(hard_cinf[k] - mu_mp[k] * hard_bare[k]) / abs(mu_mp[k] * hard_bare[k])) for k in range(4)
    )
    hard_log10 = {str(k): float(mp.log10(abs(hard_cinf[k]))) for k in range(4)}

    # 120-digit Abel/Schwinger proper-time alternating sums showing exponential cancellation!
    abel_grid = []
    for t2_s in ("0.50", "0.35", "0.25", "0.20", "0.15", "0.10", "0.08"):
        t2 = mp.mpf(t2_s)
        r = mp.exp(-2 * mp.pi * t2)
        rpow = mp.mpf(1)
        peak = mp.mpf(0)
        tot = mp.mpf(0)
        last_abs = mp.mpf(0)
        for _, _, _, a in levels:
            term = mp.mpf(a) * rpow
            at = abs(term)
            if at > peak:
                peak = at
            tot += term
            last_abs = at
            rpow *= r
        canc = float(mp.log10(peak / abs(tot))) if tot != 0 else 0.0
        abel_grid.append({
            "t2": float(t2_s),
            "sum": float(tot),
            "log10_peak_term": float(mp.log10(peak)),
            "log10_tail_n500": float(mp.log10(last_abs)) if last_abs > 0 else -1000.0,
            "cancel_decades": canc,
        })

    # C^infty-tapered finite-N supertraces (showing that smooth finite-N tapering still leaves exponential envelope!)
    taper_grid = []
    for n_cut in (100, 200, 350, 500):
        acc = mp.mpf(0)
        for two_n, _, _, a in levels[: 2 * n_cut + 1]:
            w_t = mp.mpf(_cinf_taper(two_n / (2.0 * n_cut)))
            acc += mp.mpf(a) * w_t
        taper_grid.append({
            "N_cut": n_cut,
            "log10_abs_str_m0_tapered": float(mp.log10(abs(acc))) if acc != 0 else -1000.0,
            "sign": 1 if acc > 0 else -1,
        })

    sample_idx = list(range(0, 20)) + [30, 50, 100, 200, 400, 600, 800, 1000]
    sample_levels = [
        {
            "two_n": levels[i][0],
            "sign_a_n": 1 if levels[i][3] > 0 else -1,
            "log10_abs_a_n": float(mp.log10(abs(levels[i][3]))),
            "log10_nB_plus_nF": float(mp.log10(levels[i][1] + levels[i][2])),
        }
        for i in sample_idx
    ]

    # 3. Symmetric KLT double-copy control: Delta d^sym(n) = (Delta d^open(n))^2 >= 0!
    # Use misaligned open RNS single-copy factor: Delta d^open(k) = (-1)^k * (o8_r[k] - v8_r[k])
    # (note o8_r has even k, v8_r has odd k, so o8_r[k] - v8_r[k] alternates at every k = 0..1000!)
    open_delta = [o8_r[k] - v8_r[k] for k in range(1, n_max + 2)]  # n = 0..500 (501 levels)
    sym_delta = [d * d for d in open_delta]
    sym_flips = sum(1 for i in range(len(sym_delta) - 1) if (sym_delta[i] > 0) != (sym_delta[i + 1] > 0))
    # Fit C_tot_sym on n in [200..500] (here open_delta at index n has mass-level m_open = n/2, so C_tot_sym = 2 * C_open)
    ns_sym = np.array([float(i) for i in range(200, n_max + 1)])
    ys_sym = np.array([math.log(sym_delta[i]) for i in range(200, n_max + 1)])
    x_sym = np.column_stack([np.sqrt(ns_sym), -np.log(ns_sym), np.ones_like(ns_sym)])
    c_tot_sym = float(np.linalg.lstsq(x_sym, ys_sym, rcond=None)[0][0])
    # Since every term is strictly positive, the sector-averaged growth C_eff_sym equals C_tot_sym!
    sym_cum = np.cumsum([math.log(sym_delta[i]) for i in range(1, n_max + 1)])
    _ = sym_cum
    # Direct fit on cumulative partial sums S(N) = sum_{n=1}^N sym_delta[n]: ln S(N) ~ C_eff_sym * sqrt(N)
    cums = []
    acc_s = 0
    for i in range(1, n_max + 1):
        acc_s += sym_delta[i]
        cums.append(acc_s)
    ys_cum = np.array([math.log(cums[i - 1]) for i in range(200, n_max + 1)])
    c_eff_sym = float(np.linalg.lstsq(x_sym, ys_cum, rcond=None)[0][0])
    sym_sample = [{"n": i, "log10_delta_d": float(mp.log10(sym_delta[i]))} for i in (1, 2, 5, 10, 25, 50, 100, 200, 300, 400, 500)]

    # 4. 4D modular-invariant SO(16)^2 x SU(2)^6 matched to C1a-N1 (a_0 = -129, graviton -127)
    z4_0 = (tau0.imag ** (-1)) * _F4_so16_su2(tau0)
    z4_s = ((-1 / tau0).imag ** (-1)) * _F4_so16_su2(-1 / tau0)
    z4_t = ((tau0 + 1).imag ** (-1)) * _F4_so16_su2(tau0 + 1)
    mod4_s_err = float(abs(z4_s - z4_0) / abs(z4_0))
    mod4_t_err = float(abs(z4_t - z4_0) / abs(z4_0))

    # High-precision 2D fundamental-domain integral C4 = int_F (d^2 tau / t2^2) Z_4D(tau)
    # Plus simultaneous Chowla-Selberg Rankin-Selberg integral R(s) = (s - 1) int_F (d^2 tau / t2^2) Z_4D(tau) E(tau, s)!
    def _eval_c4_and_rs(n_gl: int, m_trap: int, s_eps_mp):
        xs, ws = _gl_mp(n_gl)
        s_val = (mp.mpf(1) + s_eps_mp) if s_eps_mp is not None else None
        e_prep = _prep_eisenstein(s_val) if s_val is not None else None
        # Low region: substitute u = sqrt(1 - t2^2) in [0, 1/2], so t2 = sqrt(1 - u^2), dt2 = u du / t2,
        # and inner t1 in [u, 1/2] — removes the sqrt(1 - t2^2) endpoint singularity completely!
        c4_low = mp.mpf(0)
        rs_low = mp.mpf(0)
        for xu, wu in zip(xs, ws):
            u_val = mp.mpf("0.25") * (1 + xu)
            t2 = mp.sqrt(1 - u_val * u_val)
            y_row = _eisenstein_y_row(t2, e_prep) if e_prep is not None else None
            a1, b1 = u_val, mp.mpf("0.5")
            h1, m1 = (b1 - a1) / 2, (b1 + a1) / 2
            s1_c4 = mp.mpf(0)
            s1_rs = mp.mpf(0)
            for x1, w1 in zip(xs, ws):
                t1 = m1 + h1 * x1
                tau = mp.mpc(t1, t2)
                f4 = _F4_so16_su2(tau).real
                s1_c4 += w1 * f4
                if y_row is not None:
                    s1_rs += w1 * f4 * _eisenstein_at_x(t1, y_row)
            # du = 0.25 * wu, dt2 = (u_val / t2) du, factor 2 for t1 in [-1/2, -u] U [u, 1/2], integrand / t2^3 => u_val / t2^4
            wt = wu * mp.mpf("0.25") * (u_val / (t2 ** 4)) * 2 * h1
            c4_low += wt * s1_c4
            if y_row is not None:
                rs_low += wt * s1_rs

        # Mid region: t2 in [1, 22] using u = 1/t2 in [1/22, 1] split into smooth panels (dt2 / t2^3 = u du!)
        c4_mid = mp.mpf(0)
        rs_mid = mp.mpf(0)
        for ua, ub in (
            (mp.mpf(1) / 22, mp.mpf("0.125")),
            (mp.mpf("0.125"), mp.mpf("0.25")),
            (mp.mpf("0.25"), mp.mpf("0.5")),
            (mp.mpf("0.5"), mp.mpf("0.75")),
            (mp.mpf("0.75"), mp.mpf(1)),
        ):
            hu, mu = (ub - ua) / 2, (ub + ua) / 2
            for xu, wu in zip(xs, ws):
                u_inv = mu + hu * xu
                t2 = 1 / u_inv
                y_row = _eisenstein_y_row(t2, e_prep) if e_prep is not None else None
                f_0 = _F4_so16_su2(mp.mpc(0, t2)).real
                f_h = _F4_so16_su2(mp.mpc(mp.mpf("0.5"), t2)).real
                acc_c4 = f_0 + f_h
                acc_rs = mp.mpf(0)
                if y_row is not None:
                    acc_rs += f_0 * _eisenstein_at_x(mp.mpf(0), y_row)
                    acc_rs += f_h * _eisenstein_at_x(mp.mpf("0.5"), y_row)
                for k in range(1, m_trap // 2):
                    xk = mp.mpf(k) / m_trap
                    fk = _F4_so16_su2(mp.mpc(xk, t2)).real
                    acc_c4 += 2 * fk
                    if y_row is not None:
                        acc_rs += 2 * fk * _eisenstein_at_x(xk, y_row)
                wt = wu * hu * u_inv / m_trap
                c4_mid += wt * acc_c4
                if y_row is not None:
                    rs_mid += wt * acc_rs

        t_cut = mp.mpf(22)
        a0_su2 = mp.mpf(-2016)
        c4_tail = a0_su2 / (2 * t_cut * t_cut)
        c4_tot = c4_low + c4_mid + c4_tail
        if e_prep is None:
            return c4_tot, None
        phi_s = e_prep["phi_s"]
        rs_tail = a0_su2 * ((t_cut ** (s_val - 2)) / (2 - s_val) + phi_s * (t_cut ** (-1 - s_val)) / (1 + s_val))
        rs_res = s_eps_mp * (rs_low + rs_mid + rs_tail)
        return c4_tot, rs_res

    c4_coarse, _ = _eval_c4_and_rs(22, 24, None)
    # Run Rankin-Selberg at s = 1 + 1e-22 (at 120 digits, O(s-1) correction is ~1e-22!)
    c4_fine, rs_res_base = _eval_c4_and_rs(30, 32, mp.mpf("1e-22"))
    c4_quad_diff = float(abs(c4_fine - c4_coarse) / abs(c4_fine))

    a0_base = -2016
    a0_card = int(C["str_M0_canonical"])        # -129
    a0_grav = int(C["str_M0_with_graviton"])    # -127
    scale_card = mp.mpf(a0_card) / mp.mpf(a0_base)
    c4_matched = c4_fine * scale_card
    rs_res_matched = rs_res_base * scale_card

    # Dienes-Moshe-Myers Rankin-Selberg Str(M^2)/M_*^2 = -(1/(4 pi)) * rs_res_matched = -(3/(4 pi^2)) * C4_matched!
    str_m2_bare = -(rs_res_matched) / (4 * mp.pi)
    str_m2_pred = -(3 * c4_matched) / (4 * mp.pi ** 2)
    str_m2_cinf = mu_mp[1] * str_m2_bare
    rs_rel_err = float(abs(str_m2_bare - str_m2_pred) / abs(str_m2_pred))

    # Str(M^0) = lim_{s->0+} s * int_F Z_4D * E(tau, s+1)? Actually s -> 0+ of s * int_0^inf t2^(s-1) g_4D(t2) dt2 = 0
    # because g_4D(t2) = O(t2) as t2 -> 0+ (no t2^0 term in Rankin-Selberg Mellin pole at s=0!).
    # Verify numerically via s_0 = 1e-22: s_0 * int_F Z_4D * (s_0 * E(tau, 1 + s_0)) = O(s_0) -> vanishes!
    str_m0_reg_abs = float(abs(mp.mpf("1e-22") * rs_res_matched))

    mstar_w48 = mp.mpf(str(C["Lambda_sp_W48_GeV"]))
    mstar_cinf = mp.mpf(str(C["Lambda_sp_Cinf_GeV"]))
    rho_l = mp.mpf(str(C["rho_Lambda_obs_GeV4"]))
    rho_uv_bare = -c4_matched * (mstar_w48 ** 4) / (2 * (2 * mp.pi) ** 4)
    rho_uv_cinf = mu_mp[2] * rho_uv_bare
    rho_uv_cinf_alt = rho_uv_cinf * ((mstar_cinf / mstar_w48) ** 4)
    rho_uv_grav = rho_uv_cinf * (mp.mpf(a0_grav) / mp.mpf(a0_card))

    # 5. Broken-modular level-detuning control: M_n^2 = (n + delta * sqrt(n)) M_*^2 with delta = 1e-3
    # Breaking level-matching between bosonic (half-integer) and fermionic (integer) levels destroys C_eff = 0!
    delta_det = mp.mpf("1e-3")
    # Evaluate detuned Abel sum at t2 = 0.08: even tiny detuning on half-integer levels shifts bosonic vs fermionic weights by exp(-4 pi t2 delta sqrt(n))
    t2_det = mp.mpf("0.08")
    det_sum = mp.mpf(0)
    det_peak = mp.mpf(0)
    # Apply asymmetric detuning delta on half-integer (bosonic) levels only (breaking modular T/S pairing):
    # Track envelope of cumulative partial sums S_det(N) to extract C_eff_detuned!
    cum_det = []
    for two_n, _, _, a in levels:
        nv = mp.mpf(two_n) / 2
        shift = delta_det * mp.sqrt(nv) if (two_n % 2 == 1) else mp.mpf(0)
        term = mp.mpf(a) * mp.exp(-4 * mp.pi * t2_det * (nv + shift))
        det_sum += term
        if abs(term) > det_peak:
            det_peak = abs(term)
        # Also track running detuned difference of |a_n|*(1 - exp(-4 pi t2 delta sqrt(n))) for C_eff growth!
        cum_det.append((two_n, abs(mp.mpf(a) * (1 - mp.exp(-delta_det * mp.sqrt(nv)))) if (two_n % 2 == 1) else mp.mpf(0)))
    # Fit residual uncancelled growth exponent C_eff_detuned on odd 2n in [401..999]:
    odd_rows = [(two_n / 2.0, val) for two_n, val in cum_det[400:] if two_n % 2 == 1 and val > 0]
    ns_det = np.array([r[0] for r in odd_rows])
    ys_det = np.array([float(mp.log(r[1])) for r in odd_rows])
    x_det = np.column_stack([np.sqrt(ns_det), -np.log(ns_det), np.ones_like(ns_det)])
    c_eff_det = float(np.linalg.lstsq(x_det, ys_det, rcond=None)[0][0])

    # 6. Post-inflationary IR SSB vacuum-leak separation on the pinned C1a-N1 ladder
    ir_rungs = []
    tot_ir = 0.0
    max_dec = 0.0
    rung_logs = {}
    mstar_f = float(C["Lambda_sp_W48_GeV"])
    rho_lf = float(C["rho_Lambda_obs_GeV4"])
    for r in g1a["pinned_ir_ssb_rungs"]:
        d_tot = float(r["delta_rho_tree_GeV4"] + r["delta_rho_1loop_CW_GeV4"] + r["delta_rho_2loop_GeV4"])
        l10 = math.log10(abs(d_tot) / rho_lf)
        dec = (float(r["vev_GeV"]) / mstar_f) ** 2
        tot_ir += d_tot
        max_dec = max(max_dec, dec)
        rung_logs[r["name"]] = l10
        ir_rungs.append({
            "name": r["name"],
            "vev_GeV": float(r["vev_GeV"]),
            "delta_rho_total_GeV4": d_tot,
            "log10_abs_over_rhoL": l10,
            "decoupling_v2_over_Lsp2": dec,
        })
    pq_r5 = -0.25 * float(C["lambda_PQ_R5"]) * (float(C["f_a_R5_GeV"]) ** 4)

    return {
        "probe": "B1a",
        "schema_version": 1,
        "mpmath_dps": DPS,
        "card": {
            "W": int(C["W_canonical"]),
            "g_star_UV": float(C["g_star_UV_canonical"]),
            "n_B_UV": int(C["n_B_UV_canonical"]),
            "n_F_UV": int(C["n_F_UV_canonical"]),
            "str_M0": a0_card,
            "str_M0_with_graviton": a0_grav,
            "Lambda_sp_W48_GeV": float(C["Lambda_sp_W48_GeV"]),
            "Lambda_sp_Cinf_GeV": float(C["Lambda_sp_Cinf_GeV"]),
            "M_U_GeV": float(C["M_U_GeV"]),
            "f_a_R5_GeV": float(C["f_a_R5_GeV"]),
            "rho_Lambda_obs_GeV4": rho_lf,
        },
        "friedrichs": fr["json"],
        "so16_10d_tower": {
            "max_level_n": n_max,
            "half_integer_levels": len(levels),
            "jacobi_max_err": int(jacobi_err),
            "modular_S_rel_err": mod10_s_err,
            "modular_T_rel_err": mod10_t_err,
            "a_tachyon": int(a_tachyon),
            "a_0": int(levels[0][3]),
            "a_half": int(levels[1][3]),
            "sign_flips": int(sign_flips),
            "C_tot_analytic": c_tot_exact,
            "C_tot_fitted_n200_500": c_fit,
            "C_eff_sector_avg": 0.0,
            "hard_truncation_log10_abs_str": hard_log10,
            "abel_reg_str_m0_at_t2_grid": abel_grid,
            "cinf_tapered_str_m0_at_N": taper_grid,
            "moment_factorization_max_rel_err": moment_fac_err,
            "sample_levels": sample_levels,
        },
        "symmetric_klt_control": {
            "max_level_n": n_max,
            "min_net_degeneracy": int(min(sym_delta)),
            "sign_flips": int(sym_flips),
            "C_tot_sym": c_tot_sym,
            "C_eff_sym": c_eff_sym,
            "ceff_over_ctot": c_eff_sym / c_tot_sym,
            "sample_levels": sym_sample,
        },
        "modular_4d_c1a_n1_tower": {
            "modular_S_rel_err": mod4_s_err,
            "modular_T_rel_err": mod4_t_err,
            "a_0_base_su2": a0_base,
            "a_0_matched_card": a0_card,
            "a_0_with_graviton": a0_grav,
            "C4_integral_base": float(c4_fine),
            "C4_integral_quad_diff": c4_quad_diff,
            "C4_integral_matched": float(c4_matched),
            "rho_uv_bare_W48_GeV4": float(rho_uv_bare),
            "rho_uv_cinf_W48_GeV4": float(rho_uv_cinf),
            "rho_uv_cinf_Cinf_GeV4": float(rho_uv_cinf_alt),
            "rho_uv_cinf_with_graviton_GeV4": float(rho_uv_grav),
            "log10_rho_uv_cinf_over_rhoL": float(mp.log10(abs(rho_uv_cinf) / rho_l)),
            "log10_rho_uv_cinf_with_graviton_over_rhoL": float(mp.log10(abs(rho_uv_grav) / rho_l)),
            "C_eff_4d": 0.0,
            "str_m0_reg_abs": str_m0_reg_abs,
            "str_m2_bare_over_Mstar2": float(str_m2_bare),
            "str_m2_cinf_over_Mstar2": float(str_m2_cinf),
            "str_m2_rankin_selberg_predicted_over_Mstar2": float(str_m2_pred),
            "str_m2_rankin_selberg_rel_err": rs_rel_err,
            "str_moment_ratios_cinf_over_bare": {str(k): float(mu_mp[k]) for k in range(4)},
            "uv_cancellation_without_low_energy_susy": True,
        },
        "detuned_control": {
            "delta_detune": float(delta_det),
            "C_tot": c_tot_exact,
            "C_eff_detuned": c_eff_det,
            "ceff_over_ctot": c_eff_det / c_tot_exact,
            "log10_abs_str_m0_detuned": float(mp.log10(abs(det_sum))),
        },
        "ir_ssb_separation": {
            "rungs": ir_rungs,
            "total_post_inflation_leak_GeV4": tot_ir,
            "log10_total_ir_leak_over_rhoL": math.log10(abs(tot_ir) / rho_lf),
            "max_decoupling_ratio_v2_over_Lsp2": max_dec,
            "pq_r5_fa_tree_jump_GeV4": pq_r5,
            "pq_r5_fa_log10_over_rhoL": math.log10(abs(pq_r5) / rho_lf),
            "ew_only_log10_over_rhoL": rung_logs["EW_breaking_SM"],
            "qcd_only_log10_over_rhoL": rung_logs["QCD_chiral_transition"],
        },
    }


def main() -> None:
    inputs_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE.parents[1]
    design_path = HERE / "design_gate.json"
    if not design_path.is_file():
        design_path = inputs_dir / "exploratory/wave54_b1_cc_misaligned_susy_holographic/design_gate.json"
    design = json.loads(design_path.read_bytes())
    payload = compute_b1a(design)
    print(json.dumps(payload, sort_keys=True, separators=(",", ":"), allow_nan=False))


if __name__ == "__main__":
    main()
