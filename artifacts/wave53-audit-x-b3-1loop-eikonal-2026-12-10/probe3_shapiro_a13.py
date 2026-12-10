"""Probe 3: Independent 27,620-cell A7 Shapiro scan, mpmath A13 digamma/root audit, and higher-cutoff study."""
from functools import lru_cache
import math

import mpmath as mp
import numpy as np
from scipy.optimize import brentq
from scipy.special import digamma, eval_jacobi, gammaln, jv, k0, k1, polygamma, zeta

import indep_kernel as IK

NCH = len(IK.CHANNELS)
MP_GEV = IK.MP_GEV
M_U_GEV = 1.6789e16
LAMBDA_411_GEV = 3.9890272957338536e16
CALIBRATIONS = {292: LAMBDA_411_GEV * math.sqrt(411.0 / 292.0), 411: LAMBDA_411_GEV}
A13_THRESHOLDS = (0.01, 0.1, 0.5, 1.0, 2.0)
A13_AUDIT_ALPHAS = (10.5, 21.895133042182355, 124.83060149686438, 453.4550865580281, 1000.5, 10000.0)
A13_CURVE_ANCHORS = (
    10.5, 20.5, 40.5, 60.5, 100.5, 150.5, 200.5, 300.5,
    500.5, 700.5, 1000.0, 1000.5, 2000.0, 3000.0, 4000.0, 6000.0, 10000.0,
)
PINNED_W50_ROOT_1000_5 = 10492224237219270.0
OPTICAL_CHANNELS = ("hh_pp", "gg_pm", "psipsi_pm", "scalar")
OPTICAL_V = np.array([0.0, math.sqrt(144.0 / 120.0), -math.sqrt(144.0 / 120.0), math.sqrt(4.0 / 120.0)])
OPTICAL_OUTER = np.outer(OPTICAL_V, OPTICAL_V)
OPTICAL_WEIGHT = float(OPTICAL_V @ OPTICAL_V) + 53.0 / 30.0
MASS_SCAN = np.geomspace(1e-4, 1.0, 64)


@lru_cache(maxsize=8)
def forward_r_rule(order):
    gx, gw = IK.gauss_legendre(order)
    rmax = 1.0 / math.sqrt(2.0)
    r = 0.5 * rmax * (gx + 1.0)
    theta = r * r
    taper = np.exp(1.0 - 1.0 / (1.0 - 2.0 * theta))
    return r, theta, 0.5 * rmax * gw * r * taper


def impact_ladder():
    return np.unique(np.r_[np.geomspace(1.0, 10.0, 52), 1.0 + np.geomspace(1e-8, 0.01, 12)])


def shapiro_alpha_grid():
    base = np.round(np.geomspace(1e-4, 1000.0, 240), 13)
    extra = np.r_[np.linspace(1.65, 2.45, 81), [1.0, 2.5, 25.0, 32.0]]
    return [float(a) for a in np.unique(np.r_[base, extra])]


def shapiro_mu_grid():
    return [float(m) for m in np.geomspace(1e-12, 1e-4, 17)]


@lru_cache(maxsize=16)
def _eikonal_base_components(alpha, order=128, spectral_order=16, use_regge=False):
    r, theta, w = forward_r_rule(order)
    at = alpha * theta
    au = alpha * (1.0 - theta)
    s, t, u = alpha, -at, -au
    dv = IK.smear_regge_cinf(alpha, theta) if use_regge else IK.smear_cinf(alpha, theta, 1.0 - theta, spectral_order=spectral_order)
    fuv = dv / (s * at * au)
    us = IK.stieltjes_uv_inf(s)[0]
    ut = IK.stieltjes_uv_inf(t)
    uu = IK.stieltjes_uv_inf(u)
    contact = us * (ut + uu) + ut * uu
    names = IK.CHANNELS + IK.PAIRS
    p = np.array([IK.helicity_polynomial(name, s, at, au) for name in names])
    a = p * fuv
    for ch in ("gg_pp", "gg_pm", "psipsi_pp", "psipsi_pm"):
        inv = s if ch.endswith("pp") else u
        c_val = IK.C_EH_INF if ch.startswith("gg") else IK.C_4PSI_INF
        a[IK.CHANNELS.index(ch)] += (inv * inv) * c_val * contact
    return r, w, at, au, p, a


def eikonal_kernel(alpha, mu2, order=128, spectral_order=16, use_regge=False):
    r, w, at, au, p, rem = _eikonal_base_components(alpha, order=order, spectral_order=spectral_order, use_regge=use_regge)
    s, t, u = alpha, -at, -au
    a = rem.copy()
    pole = 1.0 / ((s - mu2) * (t - mu2) * (u - mu2))
    diagonal = (s * s) / (at + mu2)
    high = p[:NCH] / (s ** 4)
    corr = (high - 1.0) + (1.0 / (1.0 - mu2 / s) - 1.0) * high
    corr += high / (1.0 - mu2 / s) * (at - mu2) / (s + mu2 - at)
    a[:NCH] += diagonal * corr
    a[NCH:] += p[NCH:] * pole
    return r * math.sqrt(alpha), a * w / (8.0 * IK.PI)


def eikonal_phases(alpha, mass, b, mu2=IK.DEFAULT_MU2, order=128, spectral_order=16, integrands=None, use_regge=False):
    q, a = eikonal_kernel(alpha, mu2, order=order, spectral_order=spectral_order, use_regge=use_regge) if integrands is None else integrands
    b_arr = np.atleast_1d(np.asarray(b, dtype=float))
    b_m = b_arr * mass
    z = b_m[:, None] * q
    x = mass * mass
    s = alpha * x
    out = np.empty((len(b_arr), NCH + len(IK.PAIRS)), dtype=complex)
    out[:, :NCH] = x * (jv(0, z) @ a[:NCH].T)
    mu_b = math.sqrt(mu2) * b_m
    d_1pm = IK.GN * s * np.where(mu_b > 700.0, 0.0, k0(np.minimum(mu_b, 700.0)))
    d_2pm_q = (IK.GN * IK.GN * s) / (IK.PI * (b_arr * b_arr + 1.0 / x))
    mub_k1 = np.where(mu_b > 700.0, 0.0, mu_b * k1(np.minimum(mu_b, 700.0)))
    mb_k1 = np.where(b_m > 700.0, 0.0, b_m * k1(np.minimum(b_m, 700.0)))
    d_3pm = (2.0 * (IK.GN ** 3) * (s * s) / (b_arr * b_arr)) * (mub_k1 - mb_k1)
    out[:, :NCH] += (d_1pm + d_2pm_q + d_3pm)[:, None]
    for offset, nu in enumerate(IK.PAIR_HANKEL_ORDERS, NCH):
        out[:, offset] = x * (jv(nu, z) @ a[offset])
    return out


def _delays_from_stencil(vals, energy):
    h, fh = IK.FD_STEPS
    _, lv, rv, fl, fr = vals
    raw = (rv.real - lv.real) / (2.0 * h * energy)
    fine = (fr.real - fl.real) / (2.0 * fh * energy)
    delay = np.column_stack((fine[:, :NCH], np.linalg.eigvalsh(IK.coupled_matrix(fine))[:, 0]))
    diff = fine - raw
    err = np.column_stack((
        np.abs(diff[:, :NCH]),
        np.max(np.abs(np.linalg.eigvalsh(IK.coupled_matrix(diff))), axis=1),
    ))
    return delay, err


def shapiro_cell(alpha, mu2):
    h, fh = IK.FD_STEPS
    factors = (1.0, 1.0 - h, 1.0 + h, 1.0 - fh, 1.0 + fh)
    stencil = [alpha * f * f for f in factors]
    if min(stencil) <= mu2 <= max(stencil):
        return {"alpha": float(alpha), "mu_squared": float(mu2), "excluded_pole": True}
    integrands = [eikonal_kernel(a, mu2, order=128) for a in stencil]
    eta = impact_ladder()
    rows = []
    for mass in IK.ALL_MASSES:
        energy = mass * math.sqrt(alpha)
        b = IK.schwarzschild_radius(energy) * eta
        kv = k0(math.sqrt(mu2) * mass * b)
        full = [eikonal_phases(a, mass, b, mu2=mu2, integrands=p) for a, p in zip(stencil, integrands)]
        sub = []
        for a, v in zip(stencil, full):
            cp = v.copy()
            cp[:, :NCH] -= (IK.GN * a * mass * mass * kv)[:, None]
            sub.append(cp)
        rec = {"mass": float(mass)}
        for label, vals in (("full", full), ("subtracted", sub)):
            raw, err = _delays_from_stencil(vals, energy)
            upper = np.min(raw + err, axis=1)
            lower = np.min(raw - err, axis=1)
            idx = int(np.argmin(upper))
            rec[label] = {
                "minimum_raw": float(np.min(raw)),
                "minimum_upper": float(upper[idx]),
                "minimum_lower": float(np.min(lower)),
                "binding_b_over_rs": float(eta[idx]),
                "neg_impacts": int(np.count_nonzero(upper < 0.0)),
                "pos_impacts": int(np.count_nonzero(lower > 0.0)),
            }
        rows.append(rec)
    return {"alpha": float(alpha), "mu_squared": float(mu2), "rows": rows}


def run_shapiro_alpha(alpha):
    """Evaluate all 17 regulator values at one alpha and return compact aggregated cell statistics."""
    mus = shapiro_mu_grid()
    excluded = []
    per_mu = []
    for mu2 in mus:
        cell = shapiro_cell(alpha, mu2)
        if cell.get("excluded_pole"):
            excluded.append({"alpha": float(alpha), "mu_squared": float(mu2)})
            continue
        rows = cell["rows"]
        # Store compact per-mass-cell min_upper/min_lower so full 27,620 aggregation is exact
        per_mu.append({
            "mu_squared": float(mu2),
            "full_neg_cells": sum(r["full"]["minimum_upper"] < 0.0 for r in rows),
            "full_pos_cells": sum(r["full"]["minimum_lower"] > 0.0 for r in rows),
            "sub_neg_cells": sum(r["subtracted"]["minimum_upper"] < 0.0 for r in rows),
            "sub_pos_cells": sum(r["subtracted"]["minimum_lower"] > 0.0 for r in rows),
            "full_neg_impacts": sum(r["full"]["neg_impacts"] for r in rows),
            "sub_neg_impacts": sum(r["subtracted"]["neg_impacts"] for r in rows),
            "mass_cells": len(rows),
            "worst_full": min(
                ({"mass": r["mass"], **r["full"]} for r in rows),
                key=lambda x: x["minimum_upper"],
            ),
            "worst_sub": min(
                ({"mass": r["mass"], **r["subtracted"]} for r in rows),
                key=lambda x: x["minimum_upper"],
            ),
            "heavy_full_upper": rows[-1]["full"]["minimum_upper"],
            "heavy_sub_upper": rows[-1]["subtracted"]["minimum_upper"],
        })
    return {"alpha": float(alpha), "excluded": excluded, "per_mu": per_mu}


def refine_lowest_bump_crossing(_=None):
    """Independently refine the full-phase mu^2/M^2 sign crossing across the bump alpha in [1.98, 2.16]."""
    heavy_idx = len(IK.ALL_MASSES) - 1
    results = []
    for k in range(198, 217):
        alpha = round(k * 0.01, 2)
        lo_mu, hi_mu = 1e-7, 1e-4

        def eval_key(log_mu, key):
            return shapiro_cell(alpha, math.exp(log_mu))["rows"][heavy_idx]["full"][key]

        v_lo = eval_key(math.log(lo_mu), "minimum_lower")
        v_hi = eval_key(math.log(hi_mu), "minimum_upper")
        if not (v_lo > 0.0 and v_hi < 0.0):
            continue
        root_raw = math.exp(brentq(lambda lm: eval_key(lm, "minimum_raw"), math.log(lo_mu), math.log(hi_mu), xtol=1e-12))
        root_lo = math.exp(brentq(lambda lm: eval_key(lm, "minimum_lower"), math.log(lo_mu), math.log(hi_mu), xtol=1e-12))
        root_hi = math.exp(brentq(lambda lm: eval_key(lm, "minimum_upper"), math.log(lo_mu), math.log(hi_mu), xtol=1e-12))
        at_zero = shapiro_cell(alpha, root_raw)["rows"][heavy_idx]["full"]
        results.append({
            "alpha": alpha,
            "mass": float(IK.ALL_MASSES[heavy_idx]),
            "zero_mu_squared": root_raw,
            "fd_bracket": sorted([root_lo, root_hi]),
            "binding_b_over_rs": at_zero["binding_b_over_rs"],
            "residual_at_zero": at_zero["minimum_raw"],
        })
    lowest = min(results, key=lambda r: r["zero_mu_squared"])
    return {"bump_crossings": results, "lowest_crossing": lowest}


def _digamma_hurwitz_coeffs_float(x_val):
    """Algebraic digamma/Hurwitz-zeta formula for c_1..c_18 (exact mathematical shortcut)."""
    y = 1.0 - x_val
    neg = y < 0.0
    if neg:
        shift = math.floor(-y) + 1.0
        f = -(y + (shift - 1.0))
        right = y + shift
    else:
        shift = 0.0
        f = 0.0
        right = y
    c = [0.0] * 19
    for k in range(1, 19):
        n = k - 1
        fact_n = math.factorial(n)
        if k == 1:
            p_plus = float(digamma(1.0 + x_val))
            p_minus = float(digamma(right))
            if neg:
                p_minus += float(digamma(f + shift) - digamma(f))
        else:
            p_plus = float(polygamma(n, 1.0 + x_val))
            p_minus = float(polygamma(n, right))
            if neg:
                p_minus += fact_n * float(zeta(k, f) - zeta(k, f + shift))
        val = (((-1.0) ** k) * p_plus - p_minus) / math.factorial(k)
        if k == 1:
            val -= 2.0 * IK.EULER_GAMMA
        elif k % 2 == 1:
            val -= 2.0 * IK.ZETA_ODD[(k - 3) // 2] / k
        c[k] = val
    return c


def audit_digamma_shortcut_mpmath():
    """Compare PR #108's digamma/Hurwitz-zeta shortcut & buggy Horner loop against 60-digit mpmath."""
    ctx = mp.mp.clone()
    ctx.dps = 60

    # Test points: PR #108's 8 replay probes + near-integer and bulk probes from the 6 audit alphas
    probes = [
        ("pr108_probe_0", 0.75),
        ("pr108_probe_1", 1.0000104),
        ("pr108_probe_2", 2.7),
        ("pr108_probe_3", 21.51),
        ("pr108_probe_4", 200.112),
        ("pr108_probe_5", 999.977),
        ("pr108_probe_6", 4000.5),
        ("pr108_probe_7", 9999.123),
    ]
    for a in A13_AUDIT_ALPHAS:
        for u_tag, u_val in (("u1p13", 1.13), ("u1p75", 1.75), ("u2p37", 2.37)):
            xv = a / u_val
            if abs(xv - round(xv)) < 1e-6:
                xv += 1.37e-4
            probes.append((f"alpha_{a:.6g}_{u_tag}", xv))

    rows = []
    for label, x_val in probes:
        dist = abs(x_val - round(x_val))
        eps = min(0.05 * dist, 1e-4)
        xm = ctx.mpf(repr(x_val))
        em = ctx.mpf(repr(eps))
        # Exact 60-digit mpmath ground truth for (V(x,-eps,-(x-eps)) - 1)/(x*eps*(x-eps))
        v_exact = (
            ctx.gamma(1 - xm) * ctx.gamma(1 + em) * ctx.gamma(1 + xm - em)
            / (ctx.gamma(1 + xm) * ctx.gamma(1 - em) * ctx.gamma(1 - xm + em))
        )
        exact_vm1 = (v_exact - 1) / (xm * em * (xm - em))

        # Exact 60-digit Taylor coefficients c_1..c_18 via direct mp.psi (no shortcut)
        c_mp = [ctx.mpf(0)]
        for k in range(1, 19):
            n = k - 1
            pp = ctx.psi(n, 1 + xm)
            pm = ctx.psi(n, 1 - xm)
            val = (((-1) ** k) * pp - pm) / ctx.factorial(k)
            if k == 1:
                val -= 2 * ctx.euler
            elif k % 2 == 1:
                val -= 2 * ctx.zeta(k) / k
            c_mp.append(val)

        c_dh = _digamma_hurwitz_coeffs_float(x_val)
        max_coeff_rel_err = max(
            float(abs(ctx.mpf(repr(c_dh[k])) - c_mp[k]) / max(abs(c_mp[k]), ctx.mpf("1e-30")))
            for k in range(1, 19)
        )

        # (1) Digamma/Hurwitz-zeta coefficients with FIXED Horner (k=18..1, excluding c_0)
        acc_fixed = 0.0
        for k in range(18, 0, -1):
            acc_fixed = acc_fixed * eps + c_dh[k]
        lv_fixed = acc_fixed * eps
        ratio_fixed = 1.0 + 0.5 * lv_fixed if abs(lv_fixed) < 1e-12 else math.expm1(lv_fixed) / lv_fixed
        val_dh_fixed = acc_fixed * ratio_fixed / (x_val * (x_val - eps))

        # (2) PR #108's ACTUAL buggy Horner (for row in coefficients[::-1], including c_0=0)
        acc_buggy = 0.0
        for row_val in c_dh[::-1]:
            acc_buggy = acc_buggy * eps + row_val
        lv_buggy = acc_buggy * eps
        ratio_buggy = 1.0 + 0.5 * lv_buggy if abs(lv_buggy) < 1e-12 else math.expm1(lv_buggy) / lv_buggy
        val_pr108_buggy = acc_buggy * ratio_buggy / (x_val * (x_val - eps))

        # (3) Independent reflection-identity evaluator
        val_indep = float(IK.vm1_over_xyz(np.array([x_val]), np.array([eps]), np.array([x_val - eps]))[0])

        exact_f = float(exact_vm1)
        rows.append({
            "label": label,
            "x": x_val,
            "eps": eps,
            "exact_mpmath_60dps": exact_f,
            "max_c_k_rel_err_digamma_hurwitz_vs_mpmath": max_coeff_rel_err,
            "rel_err_digamma_hurwitz_fixed_horner": float(abs(ctx.mpf(repr(val_dh_fixed)) - exact_vm1) / abs(exact_vm1)),
            "rel_err_pr108_buggy_horner": float(abs(ctx.mpf(repr(val_pr108_buggy)) - exact_vm1) / abs(exact_vm1)),
            "ratio_pr108_buggy_over_exact": val_pr108_buggy / exact_f,
            "rel_err_indep_reflection": float(abs(ctx.mpf(repr(val_indep)) - exact_vm1) / abs(exact_vm1)),
        })

    return {
        "probe_count": len(rows),
        "max_c_k_rel_err_digamma_hurwitz": max(r["max_c_k_rel_err_digamma_hurwitz_vs_mpmath"] for r in rows),
        "max_rel_err_digamma_hurwitz_fixed_horner": max(r["rel_err_digamma_hurwitz_fixed_horner"] for r in rows),
        "min_rel_err_pr108_buggy_horner": min(r["rel_err_pr108_buggy_horner"] for r in rows),
        "max_rel_err_pr108_buggy_horner": max(r["rel_err_pr108_buggy_horner"] for r in rows),
        "max_rel_err_indep_reflection": max(r["rel_err_indep_reflection"] for r in rows),
        "probes": rows,
    }


def compute_c2_coefficients(n_max):
    """Independent computation of spin-2 residue projections c2_n via Clenshaw-Curtis strip quadrature."""
    cx, cw = IK.clenshaw_curtis(20)
    out = np.zeros(n_max + 1, dtype=float)
    for n in range(1, n_max + 1):
        ks = list(range(n)) if n <= 80 else list(range(60)) + list(range(n - 12, n))
        a = np.array(ks, dtype=float)[:, None] / n
        theta = (a + (cx[None, :] + 1.0) / (2.0 * n)).ravel()
        weights = np.tile(cw / (2.0 * n), len(ks))
        x = n * theta
        # Exact limit at x=0: Gamma(n)*1/Gamma(n+1) = 1/n; at x=n: (-1)^(n-1)/n; at interior integers: 0
        s = np.zeros_like(x)
        at0 = x <= 1e-14
        atn = (n - x) <= 1e-14
        interior = (~at0) & (~atn)
        s[at0] = 1.0 / n
        s[atn] = ((-1.0) ** (n - 1)) / n
        xi = x[interior]
        log_beta = gammaln(n - xi) + gammaln(xi) - gammaln(n + 1.0) - math.log(IK.PI)
        s[interior] = np.exp(log_beta) * np.sin(IK.PI * xi)
        d = (1.0 - theta) * eval_jacobi(1, 0, 2, 1.0 - 2.0 * theta)
        out[n] = 2.0 * float(np.sum(weights * d * ((1.0 - theta) ** 4) * s * s))
    return out


def _tau_values(alpha, levels, c2):
    n = np.arange(1, levels[-1] + 1)
    y = alpha / n
    wt = n * c2[n]
    real_cs = np.cumsum(wt * IK.stieltjes_uv_inf(y).real)
    imag_cs = np.cumsum(wt * IK.rho_inf(y))
    return [
        complex(-alpha / (8.0 * IK.PI) + (1.25 / IK.PI) * (alpha * alpha) * real_cs[k - 1],
                1.25 * (alpha * alpha) * imag_cs[k - 1])
        for k in levels
    ]


def _unitarity_matrix(t_mat):
    return ((t_mat - t_mat.conj().T) / (2j)) - (t_mat.conj().T @ t_mat)


def _solve_optical_root(tau, wave_coeffs):
    def criterion(mass):
        x = mass * mass
        opt = OPTICAL_WEIGHT * ((x * tau.real) ** 2)
        mat = (x * tau + 1j * opt) * OPTICAL_OUTER
        mat[np.diag_indices_from(mat)] += x * wave_coeffs[:, 0] + (x * x) * wave_coeffs[:, 1]
        return float(np.linalg.eigvalsh(_unitarity_matrix(mat) / (x * x))[0])

    lo = MASS_SCAN[0]
    if criterion(lo) <= 0.0:
        return {"mass_gev": None, "status": "nonpositive_at_scan_floor"}
    for hi in MASS_SCAN[1:]:
        if criterion(hi) < 0.0:
            mass = float(brentq(criterion, lo, hi, xtol=2e-15))
            return {
                "mass_gev": mass * MP_GEV,
                "mass_over_mp": mass,
                "criterion_at_root": criterion(mass),
                "lower_sign": criterion(mass * (1.0 - 1e-6)) > 0.0,
                "upper_sign": criterion(mass * (1.0 + 1e-6)) < 0.0,
                "status": "bracketed",
            }
        lo = hi
    return {"mass_gev": None, "status": "no_sign_change"}


def _mpmath_high_precision_c2(n_max, dps=50):
    """50-digit mpmath verification of spin-2 coefficients c2_1..c2_{n_max}."""
    ctx = mp.mp.clone()
    ctx.dps = dps
    gx, gw = ctx.gauss_quadrature(16, "legendre")
    out = [ctx.mpf(0)] * (n_max + 1)
    for n in range(1, n_max + 1):
        ks = list(range(n)) if n <= 80 else list(range(60)) + list(range(n - 12, n))
        tot = ctx.mpf(0)
        fn = ctx.mpf(n)
        for k in ks:
            for xi, wi in zip(gx, gw):
                theta = (k + (xi + 1) / 2) / fn
                x = fn * theta
                # s = Gamma(n-x)*Gamma(x)/(Gamma(n+1)*pi) * sin(pi x)
                s_val = ctx.exp(ctx.loggamma(fn - x) + ctx.loggamma(x) - ctx.loggamma(fn + 1)) * ctx.sinpi(x) / ctx.pi
                # P_1^{(0, 2)}(1 - 2 theta) = (1 - 2 theta)*2 - 1 = 1 - 4 theta? Check:
                # P_1^{(a,b)}(z) = 1/2 * ((a - b) + (a + b + 2) z) = 1/2 * (-2 + 4 z) = 2z - 1 = 1 - 4 theta
                d_val = (1 - theta) * (1 - 4 * theta)
                tot += (wi / (2 * fn)) * d_val * ((1 - theta) ** 4) * (s_val * s_val)
        out[n] = 2 * tot
    return out


def _mpmath_tau_check_alpha21(c2_mp, alpha_val, levels, dps=50):
    """50-digit mpmath evaluation of tau(alpha, L) at alpha = 21.895133... for L in {22, 44, 88, 176}."""
    ctx = mp.mp.clone()
    ctx.dps = dps
    a_mp = ctx.mpf(repr(alpha_val))
    mid, half = ctx.mpf("1.75"), ctx.mpf("0.75")

    def raw_b(u):
        xi = (u - mid) / half
        if abs(xi) >= 1:
            return ctx.mpf(0)
        return ctx.exp(-1 / (1 - xi * xi))

    z_inf = ctx.quad(raw_b, [ctx.mpf(1), mid, ctx.mpf("2.5")])

    def s_uv_real(y):
        if y <= 1 or y >= ctx.mpf("2.5"):
            return ctx.quad(lambda u: raw_b(u) / (z_inf * (u - y)), [ctx.mpf(1), mid, ctx.mpf("2.5")])
        ry = raw_b(y) / z_inf
        i1 = ctx.quad(lambda u: (raw_b(u) / z_inf - ry) / (u - y), [ctx.mpf(1), y])
        i2 = ctx.quad(lambda u: (raw_b(u) / z_inf - ry) / (u - y), [y, ctx.mpf("2.5")])
        return i1 + i2 + ry * ctx.log((ctx.mpf("2.5") - y) / (y - 1))

    out = {}
    r_acc = ctx.mpf(0)
    i_acc = ctx.mpf(0)
    l_set = set(levels)
    for n in range(1, max(levels) + 1):
        y = a_mp / n
        wt = n * c2_mp[n]
        r_acc += wt * s_uv_real(y)
        i_acc += wt * (raw_b(y) / z_inf)
        if n in l_set:
            t_re = -a_mp / (8 * ctx.pi) + (ctx.mpf("1.25") / ctx.pi) * (a_mp * a_mp) * r_acc
            t_im = ctx.mpf("1.25") * (a_mp * a_mp) * i_acc
            out[n] = (float(t_re), float(t_im))
    return out


_BASE_VM1 = IK.vm1_over_xyz


def _simulate_pr108_buggy_vm1(x, ay, az):
    """Exact reproduction of PR #108's buggy vm1_over_xyz to measure its quantitative A13 shift."""
    x = np.asarray(x, dtype=float)
    ay = np.asarray(ay, dtype=float)
    az = np.asarray(az, dtype=float)
    x, ay, az = np.broadcast_arrays(x, ay, az)
    out = _BASE_VM1(x, ay, az).copy()
    rest = x > 0.5
    if np.any(rest):
        xr, yr, zr = x[rest], ay[rest], az[rest]
        eps = np.minimum(yr, zr)
        dist = np.abs(xr - np.round(xr))
        use_exp = eps <= 0.1 * dist
        if np.any(use_exp):
            # In PR #108, the buggy Horner loop multiplies by an extra eps
            out_rest = out[rest]
            out_rest[use_exp] = out_rest[use_exp] * eps[use_exp]
            out[rest] = out_rest
    return out


def _waves_with_custom_vm1(alpha, vm1_fn):
    """Project J=2 waves at alpha using a specified vm1_over_xyz function (for bug-impact differential)."""
    orig = IK.vm1_over_xyz
    IK.vm1_over_xyz = vm1_fn
    try:
        cols = IK.project_partial_waves(alpha, level=1, two_j_max=12, include_scalar=True)
        return np.asarray([cols[ch][4] for ch in OPTICAL_CHANNELS])
    finally:
        IK.vm1_over_xyz = orig


def run_a13_audit(_=None):
    """Full Probe 3B: digamma/Hurwitz mpmath audit, A13 roots, 4*ceil(alpha) cutoffs, bug impact, eikonal thresholds."""
    digamma_audit = audit_digamma_shortcut_mpmath()
    c2 = compute_c2_coefficients(4 * math.ceil(10000.0))

    # Verify c2 against 50-digit mpmath up to n=176
    c2_mp = _mpmath_high_precision_c2(176, dps=50)
    c2_mp_max_rel = max(
        abs(c2[n] - float(c2_mp[n])) / abs(float(c2_mp[n]))
        for n in range(1, 177)
    )

    # 50-digit mpmath tau check at alpha = 21.895133042182355 for L = {22, 44, 88, 176}
    a21 = 21.895133042182355
    tau_mp_21 = _mpmath_tau_check_alpha21(c2_mp, a21, (22, 44, 88, 176), dps=50)
    tau_f64_21 = _tau_values(a21, (22, 44, 88, 176), c2)
    tau_mp_rel_diffs = {
        str(lvl): abs(complex(*tau_mp_21[lvl]) - tf) / abs(complex(*tau_mp_21[lvl]))
        for lvl, tf in zip((22, 44, 88, 176), tau_f64_21)
    }

    # Audit all 6 target alphas at levels (1x, 2x, 4x) ceil(alpha) [plus 8x, 16x at alpha=21.895133]
    audit_alpha_rows = []
    for a in A13_AUDIT_ALPHAS:
        n_base = math.ceil(a)
        lvls = (n_base, 2 * n_base, 4 * n_base, 8 * n_base, 16 * n_base) if abs(a - a21) < 1e-9 else (n_base, 2 * n_base, 4 * n_base)
        taus = _tau_values(a, lvls, c2)
        cols = IK.project_partial_waves(a, level=1, two_j_max=12, include_scalar=True)
        waves_exact = np.asarray([cols[ch][4] for ch in OPTICAL_CHANNELS])
        waves_buggy = _waves_with_custom_vm1(a, _simulate_pr108_buggy_vm1)
        wave_rel_diff = float(np.max(np.abs(waves_exact - waves_buggy) / np.maximum(1e-30, np.abs(waves_exact))))

        roots_exact = [_solve_optical_root(t, waves_exact) for t in taus]
        roots_buggy = [_solve_optical_root(t, waves_buggy) for t in taus[:2]]
        m1 = roots_exact[0]["mass_gev"]
        m2 = roots_exact[1]["mass_gev"]
        m4 = roots_exact[2]["mass_gev"]
        row = {
            "alpha": a,
            "levels": list(lvls),
            "roots_gev_exact": [r["mass_gev"] for r in roots_exact],
            "roots_gev_pr108_buggy_vm1": [r["mass_gev"] for r in roots_buggy],
            "wave_j2_max_rel_diff_buggy_vs_exact": wave_rel_diff,
            "root_rel_diff_buggy_vs_exact_at_2n": abs(roots_buggy[1]["mass_gev"] - m2) / m2,
            "shift_1n_to_2n_rel": abs(m1 - m2) / m2,
            "shift_2n_to_4n_rel": abs(m2 - m4) / m4,
            "shift_1n_to_4n_rel": abs(m1 - m4) / m4,
        }
        if len(lvls) > 3:
            m8 = roots_exact[3]["mass_gev"]
            m16 = roots_exact[4]["mass_gev"]
            row["shift_4n_to_8n_rel"] = abs(m4 - m8) / m8
            row["shift_8n_to_16n_rel"] = abs(m8 - m16) / m16
            row["mpmath_tau_rel_diffs"] = tau_mp_rel_diffs
        audit_alpha_rows.append(row)

    # Full optical root curve and reference crossings (matching PR #108 grid)
    alpha_grid = sorted(set(A13_CURVE_ANCHORS) | set(map(float, np.geomspace(10.5, 10000.0, 29))))

    @lru_cache(maxsize=256)
    def optical_mass_2n(alpha):
        n = math.ceil(alpha)
        t = _tau_values(alpha, (2 * n,), c2)[0]
        cols = IK.project_partial_waves(alpha, level=1, two_j_max=12, include_scalar=True)
        waves = np.asarray([cols[ch][4] for ch in OPTICAL_CHANNELS])
        return _solve_optical_root(t, waves)

    curve = []
    for a in alpha_grid:
        res = optical_mass_2n(a)
        curve.append({"alpha": a, "mass_gev": res["mass_gev"], "status": res["status"]})

    refs = {
        "Lambda_sp_411": LAMBDA_411_GEV,
        "M_U": M_U_GEV,
        "W50_root_at_1000_5": PINNED_W50_ROOT_1000_5,
    }
    ref_crossings = {}
    for name, target in refs.items():
        vals = [optical_mass_2n(a)["mass_gev"] - target for a in alpha_grid]
        found = []
        for a0, a1, v0, v1 in zip(alpha_grid, alpha_grid[1:], vals, vals[1:]):
            if (v0 < 0.0 < v1) or (v1 < 0.0 < v0):
                root = float(brentq(lambda x: optical_mass_2n(x)["mass_gev"] - target, a0, a1, xtol=1e-12, rtol=1e-13))
                found.append(root)
        ref_crossings[name] = found

    # Independent W292 & W411 resummed eikonal threshold check (order 256, b = 5/sqrt(s))
    regge_switch = 1000.0
    regge_start = math.nextafter(regge_switch, math.inf)
    phase_grid = sorted(set(alpha_grid) | {regge_start})
    root_energy = PINNED_W50_ROOT_1000_5 * math.sqrt(1000.5)

    def max_2delta(alpha, cal_mass_gev, order=256):
        m = cal_mass_gev / MP_GEV
        b = 5.0 / (m * math.sqrt(alpha))
        vals = eikonal_phases(alpha, m, b, order=order, use_regge=(alpha > regge_switch))
        return float(2.0 * np.max(np.abs(vals[0, :NCH])))

    eikonal_cal = {}
    for w_label, cal_m in CALIBRATIONS.items():
        comp_alpha = (root_energy / cal_m) ** 2
        flip_thr = max_2delta(comp_alpha, cal_m, order=256)
        grid_vals = [max_2delta(a, cal_m, order=256) for a in phase_grid]
        thr_rows = {}
        for thr in A13_THRESHOLDS:
            hit_alpha = None
            for a0, a1, v0, v1 in zip(phase_grid, phase_grid[1:], grid_vals, grid_vals[1:]):
                if a0 == regge_switch and a1 == regge_start:
                    continue
                if (v0 - thr) * (v1 - thr) <= 0.0:
                    hit_alpha = float(brentq(lambda x: max_2delta(x, cal_m, order=256) - thr, a0, a1, xtol=1e-12, rtol=1e-13))
                    break
            e_mp = (cal_m * math.sqrt(hit_alpha)) / MP_GEV if hit_alpha is not None else None
            thr_rows[str(thr)] = {"alpha": hit_alpha, "energy_over_mp": e_mp}
        eikonal_cal[f"W{w_label}"] = {
            "flip_threshold_at_pinned_root_energy": flip_thr,
            "thresholds": thr_rows,
        }

    return {
        "digamma_shortcut_mpmath_audit": digamma_audit,
        "c2_mpmath_50dps_max_rel_diff_1_to_176": c2_mp_max_rel,
        "audit_alpha_rows": audit_alpha_rows,
        "optical_curve_bracketed_all": all(r["status"] == "bracketed" for r in curve),
        "optical_curve_endpoints": {
            "alpha_10_5_gev": curve[0]["mass_gev"],
            "alpha_1000_5_gev": optical_mass_2n(1000.5)["mass_gev"],
            "alpha_10000_gev": curve[-1]["mass_gev"],
            "pinned_1000_5_rel_err": abs(optical_mass_2n(1000.5)["mass_gev"] / PINNED_W50_ROOT_1000_5 - 1.0),
        },
        "optical_reference_crossings": ref_crossings,
        "eikonal_calibrations": eikonal_cal,
    }
