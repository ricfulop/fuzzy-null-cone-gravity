"""Pillar E2: Splice-free C-infinity impact-parameter eikonal + 2PM + 2-loop ACV/DHRV 3PM."""
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import math

import numpy as np
from scipy.linalg import expm
from scipy.special import jv, k0, k1

from cinf_kernel import (
    C_4PSI_INF,
    C_EH_INF,
    S_uv_inf,
    UV,
    W,
    smear_cinf,
    smear_regge_cinf,
    waves_cinf,
)
from verdict import DESIGN

CHANNELS = DESIGN["e2"]["channels"]
PAIRS = ("hh_to_gg_pm", "hh_to_psi_pm", "gg_to_psi_pm")
DIAGONAL = [CHANNELS.index(n) for n in ("hh_pm", "gg_pm", "psipsi_pm")]
ORDERS = [abs(W.CHANNELS[n][0] - W.CHANNELS[n][1]) // 2 for n in PAIRS]
GN = 1.0 / (8.0 * math.pi)
SUB_CEILING_MASSES = tuple(DESIGN["e2"]["sub_ceiling_masses_over_mp"])
HEAVY_MASSES = tuple(DESIGN["e2"]["heavy_masses_over_mp"])
ALL_MASSES = SUB_CEILING_MASSES + HEAVY_MASSES
M_REF = SUB_CEILING_MASSES[0]
SPECIES = SUB_CEILING_MASSES[1]


@lru_cache(maxsize=8)
def momentum_rule(order):
    """Fixed C-infinity forward window in r = q / sqrt(s) on [0, 1/sqrt(2))."""
    nodes, weights = UV.gl(order)
    rmax = 1.0 / math.sqrt(2.0)
    r = rmax * (nodes + 1.0) / 2.0
    theta = r * r
    taper = np.exp(1.0 - 1.0 / (1.0 - 2.0 * theta))
    return r, theta, rmax * weights * r * taper / 2.0


def kernel(alpha, order=128, spectral_order=16, use_regge=False):
    """Hankel integrands for the C-infinity tree+UV+contact remainder after extracting 1PM pole."""
    r, theta, w = momentum_rule(order)
    at, au = alpha * theta, alpha * (1.0 - theta)
    s, t, u = alpha, -at, -au
    dv = smear_regge_cinf(alpha, theta) if use_regge else smear_cinf(alpha, theta, 1.0 - theta, spectral_order)
    fuv = dv / (s * at * au)
    pole = 1.0 / ((s - W.MU2) * (t - W.MU2) * (u - W.MU2))
    us = S_uv_inf(s)[0]
    ut, uu = S_uv_inf(t), S_uv_inf(u)
    contact = us * (ut + uu) + ut * uu
    p = np.array([W.polynomial(name, s, at, au) for name in CHANNELS + list(PAIRS)])
    diagonal = s * s / (at + W.MU2)
    high = p[: len(CHANNELS)] / (s ** 4)
    correction = (high - 1.0) + (1.0 / (1.0 - W.MU2 / s) - 1.0) * high
    correction += high / (1.0 - W.MU2 / s) * (at - W.MU2) / (s + W.MU2 - at)
    a = p * fuv
    a[: len(CHANNELS)] += diagonal * correction
    a[len(CHANNELS) :] += p[len(CHANNELS) :] * pole
    for ch in ("gg_pp", "gg_pm", "psipsi_pp", "psipsi_pm"):
        inv = s if ch.endswith("pp") else u
        a[CHANNELS.index(ch)] += (inv * inv) * (C_EH_INF if ch.startswith("gg") else C_4PSI_INF) * contact
    return r * math.sqrt(alpha), a * w / (8.0 * math.pi)


def phases(alpha, mass, b, order=128, spectral_order=16, integrands=None, use_regge=False, include_quantum_2pm=True):
    """Unified complex eikonal phase matrix delta_0^{C^inf} + delta_1^{2PM} + delta_2^{3PM,ACV}.

    Inputs: b in M_P^-1, mass in M_P.
    - 1PM + C^inf UV/contact: exact K_0(mu*b) + forward Hankel transform of non-pole remainder.
    - 2PM: massless classical 2PM = 0 (exact in 4D massless GR) + UV-regulated quantum 1-loop
      phase G_N^2 s / (pi (b^2 + M^-2)).
    - 3PM: exact 2-loop universal ACV/DHRV phase (2 G_N^3 s^2 / b^2) * [mu*b K_1(mu*b) - M*b K_1(M*b)],
      the exact 2D Hankel transform of G_N^3 s^2 ln((q^2 + M^2)/(q^2 + mu^2)).
    """
    q, a = kernel(alpha, order, spectral_order, use_regge=use_regge) if integrands is None else integrands
    b_arr = np.atleast_1d(np.asarray(b, dtype=float))
    b_m = b_arr * mass
    z = b_m[:, None] * q
    x = mass * mass
    s = alpha * x
    out = np.empty((len(b_arr), len(CHANNELS) + len(PAIRS)), dtype=complex)
    j0 = jv(0, z)
    out[:, : len(CHANNELS)] = x * (j0 @ a[: len(CHANNELS)].T)

    mu_b = math.sqrt(W.MU2) * b_m
    d_1pm = GN * s * np.where(mu_b > 700.0, 0.0, k0(np.minimum(mu_b, 700.0)))
    d_2pm_q = (GN * GN * s) / (math.pi * (b_arr * b_arr + 1.0 / x)) if include_quantum_2pm else 0.0
    mub_k1 = np.where(mu_b > 700.0, 0.0, mu_b * k1(np.minimum(mu_b, 700.0)))
    mb_k1 = np.where(b_m > 700.0, 0.0, b_m * k1(np.minimum(b_m, 700.0)))
    d_3pm = (2.0 * (GN ** 3) * (s * s) / (b_arr * b_arr)) * (mub_k1 - mb_k1)
    out[:, : len(CHANNELS)] += (d_1pm + d_2pm_q + d_3pm)[:, None]

    for offset, nu in enumerate(ORDERS, len(CHANNELS)):
        out[:, offset] = x * (jv(nu, z) @ a[offset])
    return out


def coupled(values):
    block = np.zeros((len(values), 3, 3), dtype=values.dtype)
    for i, col in enumerate(DIAGONAL):
        block[:, i, i] = values[:, col]
    for k, (i, j) in enumerate(((0, 1), (0, 2), (1, 2)), len(CHANNELS)):
        block[:, i, j] = block[:, j, i] = values[:, k]
    return block


def margin(values):
    return np.column_stack((values[:, : len(CHANNELS)], np.linalg.eigvalsh(coupled(values))[:, 0]))


def contraction(phase):
    blocks = coupled(phase)
    svals = np.array([np.linalg.svd(expm(2j * p), compute_uv=False)[0] for p in blocks])
    sing_excess = np.column_stack((np.expm1(-4.0 * phase[:, : len(CHANNELS)].imag), svals * svals - 1.0))
    scaled = margin(phase.imag) / np.maximum(1.0, np.max(np.abs(phase), axis=1))[:, None]
    return sing_excess, float(np.min(scaled))


def radius(e):
    return 2.0 * GN * e


def alpha_ladder():
    edges = np.array(DESIGN["e2"]["boundary_alphas"])
    offsets = np.array([-0.02, -0.01, -0.001, 0.0, 0.001, 0.01, 0.02])
    anchored = np.round((edges[:, None] * (1.0 + offsets)).ravel(), 12)
    geom = np.round(np.geomspace(1e-4, 1000.0, 82), 12)
    bump = np.round(np.linspace(0.9, 2.7, 19), 12)
    energy_pts = [round((0.01 / m) ** 2, 12) for m in ALL_MASSES if 1e-4 <= (0.01 / m) ** 2 <= 1000.0]
    return np.unique(np.r_[geom, bump, anchored, energy_pts, edges])


def impact_ladder():
    return np.unique(np.r_[np.geomspace(1.0, 10.0, 52), 1.0 + np.geomspace(1e-8, 0.01, 12)])


def _eval_alpha_row(args):
    idx, alpha, eta, do_quad = args
    h, fine_h = DESIGN["e2"]["relative_difference_steps"]
    factors = (1.0, 1.0 - h, 1.0 + h, 1.0 - fine_h, 1.0 + fine_h)
    parts = [kernel(alpha * f * f, order=128, spectral_order=16) for f in factors]
    finer_part = kernel(alpha, order=256, spectral_order=32) if do_quad else None
    rows = []
    quad_errs = []
    anchor_profiles = []
    boundary_rec = None

    b_alphas = DESIGN["e2"]["boundary_alphas"]
    is_boundary = any(abs(alpha - ba) < 1e-12 for ba in b_alphas)
    if is_boundary:
        h1_c, h1_f = DESIGN["e2"]["boundary_first_order_steps"]
        h2 = DESIGN["e2"]["boundary_second_order_step"]
        b_factors = (1.0 - h1_c, 1.0 + h1_c, 1.0 - h1_f, 1.0 + h1_f, 1.0 - 2.0 * h2, 1.0 + 2.0 * h2)
        b_parts = [kernel(alpha * f * f, order=128, spectral_order=16) for f in b_factors]
        b_phase_gap = 0.0
        b_g1_c = 0.0
        b_g1_f = 0.0
        b_g2 = 0.0

    for mass in ALL_MASSES:
        e = mass * math.sqrt(alpha)
        b = radius(e) * eta
        vals = [phases(alpha * f * f, mass, b, integrands=p) for f, p in zip(factors, parts)]
        center, l_v, r_v, fl, fr = vals
        raw = (r_v.real - l_v.real) / (2.0 * h * e)
        measured = (fr.real - fl.real) / (2.0 * fine_h * e)
        delay = margin(measured)
        diff = measured - raw
        err = np.column_stack((
            np.abs(diff[:, : len(CHANNELS)]),
            np.max(np.abs(np.linalg.eigvalsh(coupled(diff))), axis=1),
        ))
        excess, absorp = contraction(center)
        rows.append([
            float(alpha),
            float(mass),
            float(e),
            len(b),
            float(np.min(b / radius(e))),
            float(np.max(b / radius(e))),
            np.min(delay, axis=0).tolist(),
            float(np.min(delay - err)),
            np.max(excess, axis=0).tolist(),
            float(absorp),
        ])
        if is_boundary:
            anchor_profiles.append({
                "alpha": float(alpha),
                "mass": float(mass),
                "delay_min_by_b": np.min(delay, axis=1).tolist(),
                "singular_excess_max_by_b": np.max(excess, axis=1).tolist(),
            })
            bv = [phases(alpha * f * f, mass, b, integrands=p) for f, p in zip(b_factors, b_parts)]
            c_mc, c_pc, c_mf, c_pf, c_m2, c_p2 = bv
            b_phase_gap = max(b_phase_gap, float(np.max(np.abs(fr - fl) / np.maximum(1.0, np.abs(center)))))
            ls_c = (center.real - c_mc.real) / (h1_c * e)
            rs_c = (c_pc.real - center.real) / (h1_c * e)
            sc_c = np.maximum(1.0, np.maximum(np.abs(ls_c), np.abs(rs_c)))
            b_g1_c = max(b_g1_c, float(np.max(np.abs(ls_c - rs_c) / sc_c)))

            ls_f = (center.real - c_mf.real) / (h1_f * e)
            rs_f = (c_pf.real - center.real) / (h1_f * e)
            sc_f = np.maximum(1.0, np.maximum(np.abs(ls_f), np.abs(rs_f)))
            b_g1_f = max(b_g1_f, float(np.max(np.abs(ls_f - rs_f) / sc_f)))

            ls_2 = (3.0 * center.real - 4.0 * fl.real + c_m2.real) / (2.0 * h2 * e)
            rs_2 = (-3.0 * center.real + 4.0 * fr.real - c_p2.real) / (2.0 * h2 * e)
            sc_2 = np.maximum(1.0, np.maximum(np.abs(ls_2), np.abs(rs_2)))
            b_g2 = max(b_g2, float(np.max(np.abs(ls_2 - rs_2) / sc_2)))

        if do_quad:
            finer = phases(alpha, mass, b, integrands=finer_part)
            quad_errs.append(float(np.max(np.abs(finer - center) / np.maximum(1.0, np.abs(finer)))))

    if is_boundary:
        ratio = (b_g1_f / b_g1_c) if b_g1_c > 1e-9 else 0.0
        boundary_rec = {
            "alpha": float(alpha),
            "points": len(eta),
            "phase_gap_scaled": b_phase_gap,
            "one_sided_slope_gap_1st_coarse": b_g1_c,
            "one_sided_slope_gap_1st_fine": b_g1_f,
            "one_sided_slope_gap_2nd": b_g2,
            "slope_halving_ratio": ratio,
        }
    return idx, rows, quad_errs, boundary_rec, anchor_profiles


def run_transplanckian_sub_ceiling(eta):
    """Reach E = 20 M_P strictly below the SM48 species ceiling (M = Lambda_sp, alpha > 1000)."""
    r, theta, _ = momentum_rule(128)
    v_vor = smear_cinf(1000.0, theta, 1.0 - theta, n=24)
    v_reg = smear_regge_cinf(1000.0, theta)
    overlap_1000 = float(np.max(np.abs(v_vor - v_reg) / np.maximum(1.0, np.abs(v_vor))))

    mass = SPECIES
    alpha_target = (20.0 / mass) ** 2
    alphas = np.geomspace(1000.0, alpha_target, 25)
    h, fine_h = DESIGN["e2"]["relative_difference_steps"]
    factors = (1.0, 1.0 - h, 1.0 + h, 1.0 - fine_h, 1.0 + fine_h)

    tp_rows = []
    for alpha in alphas:
        e = mass * math.sqrt(alpha)
        b = radius(e) * eta
        parts = [kernel(alpha * f * f, order=128, use_regge=True) for f in factors]
        vals = [phases(alpha * f * f, mass, b, integrands=p, use_regge=True) for f, p in zip(factors, parts)]
        center, l_v, r_v, fl, fr = vals
        raw = (r_v.real - l_v.real) / (2.0 * h * e)
        measured = (fr.real - fl.real) / (2.0 * fine_h * e)
        delay = margin(measured)
        diff = measured - raw
        err = np.column_stack((
            np.abs(diff[:, : len(CHANNELS)]),
            np.max(np.abs(np.linalg.eigvalsh(coupled(diff))), axis=1),
        ))
        excess, absorp = contraction(center)
        tp_rows.append({
            "alpha": float(alpha),
            "energy": float(e),
            "points": len(b),
            "min_delay_by_mode": np.min(delay, axis=0).tolist(),
            "min_delay_minus_fd_error": float(np.min(delay - err)),
            "max_singular_excess_by_mode": np.max(excess, axis=0).tolist(),
            "min_absorption_scaled": float(absorp),
        })

    return {
        "mass_over_mp": float(mass),
        "alpha_min": float(alphas[0]),
        "alpha_max": float(alphas[-1]),
        "energy_min": float(tp_rows[0]["energy"]),
        "energy_max": float(tp_rows[-1]["energy"]),
        "points": sum(r["points"] for r in tp_rows),
        "voronoi_regge_overlap_alpha1000": overlap_1000,
        "min_delay_by_mode": np.min([r["min_delay_by_mode"] for r in tp_rows], axis=0).tolist(),
        "min_delay_minus_fd_error": min(r["min_delay_minus_fd_error"] for r in tp_rows),
        "max_singular_excess_by_mode": np.max([r["max_singular_excess_by_mode"] for r in tp_rows], axis=0).tolist(),
        "min_absorption_scaled": min(r["min_absorption_scaled"] for r in tp_rows),
        "rows": tp_rows,
    }


def spin_anchor():
    alpha = DESIGN["e2"]["breakdown_alpha"]
    two_j = DESIGN["e2"]["breakdown_two_j"]
    e = M_REF * math.sqrt(alpha)
    b = (two_j + 1) / e
    x = M_REF * M_REF

    def projection(level):
        waves = waves_cinf(alpha, level=level, limit=two_j)
        out = {}
        for name in ("hh_pp", "gg_pp", "psipsi_pp", "hg_pp", "hg_pm", "hpsi_32", "hpsi_52", "gpsi_12", "gpsi_32"):
            if two_j in waves[name]:
                v = waves[name][two_j]
                out[name] = (x * v[0] + x * x * v[1]) * np.ones((1, 1), dtype=complex)
        if two_j in waves["hh_pm"]:
            h = x * waves["hh_pm"][two_j][0] + x * x * waves["hh_pm"][two_j][1]
            g = x * waves["gg_pm"][two_j][0] + x * x * waves["gg_pm"][two_j][1]
            f = x * waves["psipsi_pm"][two_j][0] + x * x * waves["psipsi_pm"][two_j][1]
            hg = x * waves["hh_to_gg_pm"][two_j][0] + x * x * waves["hh_to_gg_pm"][two_j][1]
            hf = x * waves["hh_to_psi_pm"][two_j][0] + x * x * waves["hh_to_psi_pm"][two_j][1]
            gf = x * waves["gg_to_psi_pm"][two_j][0] + x * x * waves["gg_to_psi_pm"][two_j][1]
            out["coupled"] = np.array([[h, hg, hf], [hg, g, gf], [hf, gf, f]], dtype=complex)
        return out

    low, high = projection(1), projection(3)
    minima = {n: float(np.linalg.eigvalsh(W.unitarity(v))[0]) for n, v in high.items()}
    winner = min(minima, key=minima.get)
    discrepancy = abs(minima[winner] - float(np.linalg.eigvalsh(W.unitarity(low[winner]))[0]))
    single = phases(alpha, M_REF, b, order=256, spectral_order=32)
    delta = coupled(single)[0]
    eik_coupled = (expm(2j * delta) - np.eye(3)) / (2j)
    t_eik = eik_coupled if winner == "coupled" else np.expm1(2j * single[0, CHANNELS.index(winner)]) / (2j)
    mismatch = float(np.linalg.norm(np.atleast_2d(t_eik) - high[winner], 2) / np.linalg.norm(high[winner], 2))
    return {
        "alpha": float(alpha),
        "two_j": int(two_j),
        "b_over_rs": float(b / radius(e)),
        "winner": winner,
        "born_min": float(minima[winner]),
        "born_quadrature_error": float(discrepancy),
        "eikonal_max_singular_excess": float(np.max(contraction(single)[0])),
        "phase_matching_error": mismatch,
        "born_coupled_norm": float(np.linalg.norm(high["coupled"], 2)),
        "eikonal_coupled_norm": float(np.linalg.norm(eik_coupled, 2)),
    }


def pm_check():
    """Verify 1PM Shapiro, massless classical 2PM=0, 3PM ACV/DHRV phase & deflection angle 4/3."""
    alpha, b_m = 0.4, 100.0
    xs = np.array([0.04, 0.09, 0.16, 0.25, 0.36, 0.49])
    integ = kernel(alpha, order=256, spectral_order=32)
    vals = [phases(alpha, math.sqrt(x0), b_m / math.sqrt(x0), integrands=integ)[0, 0].real for x0 in xs]
    measured, *_ = np.linalg.lstsq(xs[:, None] ** np.arange(1, 4), vals, rcond=None)
    expected = np.array([GN * alpha * k0(math.sqrt(W.MU2) * b_m), 0.0, 2.0 * (GN ** 3) * (alpha ** 2) / (b_m ** 2)])
    scale = np.abs(expected[[0, 0, 2]])
    scaled_errors = (np.abs(measured - expected) / scale).tolist()

    # Direct numerical extraction of 1PM and 3PM radial force coefficients via 4-point centered FD
    # in b of the unified eikonal phase at (alpha=0.8, M*b=200, order=512), then saddle-point solve
    # for Theta_3PM = (4/3)(R_s/b_J)^3.
    alpha_f, bm_f = 0.8, 200.0
    integ_f = kernel(alpha_f, order=512, spectral_order=32)
    h_b = 5e-3
    d_db_vals = []
    for x0 in xs:
        m0 = math.sqrt(x0)
        b0 = bm_f / m0
        pts = np.array([b0 * (1.0 - 2.0 * h_b), b0 * (1.0 - h_b), b0 * (1.0 + h_b), b0 * (1.0 + 2.0 * h_b)])
        v_b = phases(alpha_f, m0, pts, integrands=integ_f)[:, 0].real
        d_db_vals.append((v_b[0] - 8.0 * v_b[1] + 8.0 * v_b[2] - v_b[3]) / (12.0 * h_b * b0))
    y_scaled = np.array(d_db_vals) / np.sqrt(xs)
    coeff_db, *_ = np.linalg.lstsq(xs[:, None] ** np.arange(1, 4), y_scaled, rcond=None)
    k1_ratio = float(coeff_db[0] / (-GN * alpha_f / bm_f))
    k3_ratio = float(coeff_db[2] / (-4.0 * (GN ** 3) * (alpha_f ** 2) / (bm_f ** 3)))
    x_r = 1e-3
    th_v = 2.0 * x_r
    for _ in range(15):
        c_h = math.cos(0.5 * th_v)
        rhs = 2.0 * k1_ratio * x_r * c_h + 2.0 * k3_ratio * (x_r ** 3) * (c_h ** 3)
        th_v = 2.0 * math.asin(min(max(0.5 * rhs, -0.999999), 0.999999))
    c3_num = (th_v - 2.0 * k1_ratio * x_r) / (x_r ** 3)
    c3_exact = 4.0 / 3.0
    theta_3pm_rel_err = abs(c3_num - c3_exact) / c3_exact

    # Exact 3PM Hankel identity check: int_{mu^2}^{M^2} K_0(m b) dm^2 = (2/b^2)[mu b K_1(mu b) - M b K_1(M b)]
    # Log-change of variables m = mu * exp(y) makes integrand C^infty -> machine precision!
    b_h, mu_h, m_h = 2.3, 1e-3, 1.7
    gx, gw = UV.gl(128)
    y_max = math.log(m_h / mu_h)
    y_nodes = 0.5 * y_max * (gx + 1.0)
    m_nodes = mu_h * np.exp(y_nodes)
    lhs = float((0.5 * y_max * gw) @ (2.0 * (m_nodes * m_nodes) * k0(m_nodes * b_h)))
    rhs = (2.0 / (b_h * b_h)) * (mu_h * b_h * float(k1(mu_h * b_h)) - m_h * b_h * float(k1(m_h * b_h)))
    hankel_err = abs(lhs - rhs) / abs(rhs)

    return {
        "alpha": alpha,
        "b_times_m": b_m,
        "fitted": measured.tolist(),
        "reference": expected.tolist(),
        "scaled_errors": scaled_errors,
        "theta_3pm_b_over_rs": 1000.0,
        "theta_3pm_angle": float(th_v),
        "theta_3pm_coeff": float(c3_num),
        "theta_3pm_exact": c3_exact,
        "theta_3pm_rel_err": float(theta_3pm_rel_err),
        "hankel_3pm_identity_rel_err": float(hankel_err),
    }


def negative_control():
    mass, e = SPECIES, SPECIES * math.sqrt(10.0)
    b = radius(e) * 1.01
    h = 0.0001 * e
    nominal = [phases((ep / mass) ** 2, mass, b).real for ep in (e - h, e + h)]
    helicity_odd = np.zeros(nominal[0].shape[1])
    helicity_odd[CHANNELS.index("hh_pp")] = -1.0
    helicity_odd[CHANNELS.index("hh_pm")] = 1.0
    modified = [row + (ep ** 2) * ((radius(e) / b) ** 2) * 100.0 * helicity_odd for row, ep in zip(nominal, (e - h, e + h))]
    return {
        "frequency_step": float(h),
        "original_delay": float(np.min(margin((nominal[1] - nominal[0]) / (2.0 * h)))),
        "injected_delay": float(np.min(margin((modified[1] - modified[0]) / (2.0 * h)))),
    }


def w48_diagnostic_comparison():
    """Direct side-by-side diagnostic comparing W48 unsubtracted perturbative box vs W49 2PM+3PM."""
    # Evaluate W49 C^inf at the two iconic W48 failure anchors:
    # (alpha=1.0, M=0.63246, b/Rs=10.0) and (alpha=1000.0, M=0.63246, b/Rs=1.0).
    heavy = HEAVY_MASSES[-1]
    out = []
    for alpha, b_ratio in ((1.0, 10.0), (1000.0, 1.0)):
        e = heavy * math.sqrt(alpha)
        b = radius(e) * b_ratio
        h = 1e-4
        c0 = phases(alpha, heavy, b, 128, 16)
        cm = phases(alpha * (1.0 - h) ** 2, heavy, b, 128, 16)
        cp = phases(alpha * (1.0 + h) ** 2, heavy, b, 128, 16)
        delay_128 = float(np.min(margin((cp.real - cm.real) / (2.0 * h * e))))
        c0_256 = phases(alpha, heavy, b, 256, 32)
        cm_256 = phases(alpha * (1.0 - h) ** 2, heavy, b, 256, 32)
        cp_256 = phases(alpha * (1.0 + h) ** 2, heavy, b, 256, 32)
        delay_256 = float(np.min(margin((cp_256.real - cm_256.real) / (2.0 * h * e))))
        q_diff = float(np.max(np.abs(c0_256 - c0) / np.maximum(1.0, np.abs(c0_256))))
        out.append({
            "alpha": alpha,
            "mass": heavy,
            "energy": e,
            "b_over_rs": b_ratio,
            "w49_min_delay_128": delay_128,
            "w49_min_delay_256": delay_256,
            "w49_quad_diff_128_256": q_diff,
        })
    return out


def run(progress, max_workers=3):
    alphas = alpha_ladder()
    eta = impact_ladder()
    b_alphas = DESIGN["e2"]["boundary_alphas"]
    tasks = []
    for idx, alpha in enumerate(alphas, 1):
        is_b = any(abs(alpha - ba) < 1e-12 for ba in b_alphas)
        do_q = is_b or (idx % 16 == 0) or (idx == len(alphas))
        tasks.append((idx, float(alpha), eta, do_q))

    rows, quadrature, boundary, anchor_profiles = [], [], [], []
    with ProcessPoolExecutor(max_workers=max_workers) as pool:
        for idx, r_list, q_list, b_rec, a_profs in pool.map(_eval_alpha_row, tasks):
            rows.extend(r_list)
            quadrature.extend(q_list)
            if b_rec is not None:
                boundary.append(b_rec)
            anchor_profiles.extend(a_profs)
            if idx % 10 == 0 or idx == len(tasks):
                progress(
                    "e2_eikonal",
                    idx,
                    of=len(tasks),
                    unit="energies",
                    m={
                        "min_delay": min(min(row[6]) for row in r_list),
                        "excess": max(max(row[8]) for row in r_list),
                    },
                )

    sub_set = set(round(m, 12) for m in SUB_CEILING_MASSES)
    sub_rows = [r for r in rows if round(r[1], 12) in sub_set]
    heavy_rows = [r for r in rows if round(r[1], 12) not in sub_set]

    summary = {
        "size": sum(row[3] for row in rows),
        "near_horizon": sum(row[4] <= 1.0 + 1e-12 for row in rows),
        "alpha_min": min(row[0] for row in rows),
        "alpha_max": max(row[0] for row in rows),
        "energy_min": min(r[2] for r in rows if r[2] >= 0.01 * (1.0 - 1e-12)),
        "energy_max": max(r[2] for r in rows),
        "min_b_over_rs": min(r[4] for r in rows),
        "max_b_over_rs": max(r[5] for r in rows),
        "channels": list(CHANNELS),
        "block_size": 3,
        "mass_rungs_over_mp": list(ALL_MASSES),
        "max_singular_excess_by_mode": np.max([row[8] for row in rows], axis=0).tolist(),
        "min_absorption_scaled": min(row[9] for row in rows),
        "sub_ceiling_min_delay_by_mode": np.min([row[6] for row in sub_rows], axis=0).tolist(),
        "sub_ceiling_min_delay_minus_fd_error": min(row[7] for row in sub_rows),
        "heavy_rungs_min_delay_by_mode": np.min([row[6] for row in heavy_rows], axis=0).tolist(),
        "heavy_rungs_min_delay_minus_fd_error": min(row[7] for row in heavy_rows),
        "per_mass_min_delay": {
            f"{m:.8f}": float(min(min(r[6]) for r in rows if round(r[1], 12) == round(m, 12)))
            for m in ALL_MASSES
        },
    }

    progress("e2_transplanckian", 0, of=1, unit="sweep")
    tp = run_transplanckian_sub_ceiling(eta)
    progress("e2_transplanckian", 1, of=1, unit="sweep")

    progress("e2_anchors", 0, of=1, unit="checks")
    anch = spin_anchor()
    pm = pm_check()
    ctrl = negative_control()
    w48_diag = w48_diagnostic_comparison()
    progress("e2_anchors", 1, of=1, unit="checks")

    return {
        "grid": summary,
        "transplanckian_sub_ceiling": tp,
        "boundary": sorted(boundary, key=lambda r: r["alpha"]),
        "quadrature_errors": quadrature,
        "impact_ratios": eta.tolist(),
        "anchor_profiles": anchor_profiles,
        "spin_anchor": anch,
        "pm": pm,
        "control": ctrl,
        "w48_diagnostic": w48_diag,
        "row_fields": [
            "alpha",
            "mass",
            "energy",
            "impact_points",
            "min_b_over_rs",
            "max_b_over_rs",
            "min_delay_by_mode",
            "min_delay_minus_fd_error",
            "max_singular_excess_by_mode",
            "min_absorption_scaled",
        ],
        "rows": rows,
    }
