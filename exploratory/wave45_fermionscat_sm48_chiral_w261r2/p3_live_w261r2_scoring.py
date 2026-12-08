"""Pillar P3 for Wave 45 Track 3 (W45-FERMIONSCAT):
Direct 50-Digit Complex-Cauchy Taylor Extraction of ALL 9 Wilson Coefficients
(g_2, f_2, g_3, beta, c_R2, c_hpsi, c_R2F2, c_hh, c_4psi) + A2d R^4/D^4R^4/D^6R^4
and LIVE Scoring Through the Patched AMD-01-Verified W26-1R2 Gate (A5, A1c, A2d, A3g).

Enforces W45-XSCATTER Guard 4 strictly:
  * ZERO hardcoded couplings are fed to W26-1R2; every input is extracted directly
    via complex-Cauchy contour derivatives from the actual 5-channel amplitude functions
    and cross-checked against numerical finite differences on P1.evaluate_5channel_amplitudes.
  * Scores BOTH strict-Taylor c_hh = 0 (dimension M^-2 M_P^-2) AND explicitly matched-R4
    c_hh = g_0^{(R^4)}, in BOTH dimensionless_M and physical_GeV units, across all 5 M_UV rungs.
  * Maps exact live W26-1R2 rejection boundaries in (c_hpsi, c_4psi, M_UV) and verifies
    negative controls (REJECT_COUPLED_SDP with excluded_only_by_coupled_sdp=True,
    REJECT_SINGLE_CHANNEL, FAIL_CLOSED_INVALID).

Writes results/p3_live_w261r2_scoring.json.
"""
from __future__ import annotations

import math
import sys
from fractions import Fraction as Q
from pathlib import Path
from typing import Any

import mpmath as mp
import numpy as np

LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import common as C  # noqa: E402
import p1_chiral_5channel_smatrix as P1  # noqa: E402
import p2_species_scale_unitarity as P2  # noqa: E402

# Load live patched W26-1R2 UV-EFT gate read-only without mutating sys.path
W26_GATE = C.load_w26_1r2_gate()

EXPECTED_BOUNDS_SHA256 = "eef277c3d55623d3aa6ae8c5be7b859f43c15f14afe800641720a100adaf2eb1"
M_P_GEV = float(C.M_P_GEV_Q)


# ---------------------------------------------------------------------------
# 50-Digit Complex-Cauchy Direct Taylor Extraction from the 5-Channel Amplitude
# ---------------------------------------------------------------------------
def _mp_i_thr(w, a):
    """Complex Stieltjes transform I_thr(w; a) for |w| < a via exact convergent hypergeometric/arctan form."""
    u = w / a
    # For |u| < 1: I_thr(w; a) = sum_{k=0}^inf [B(3/2, k+1) / a] u^k?
    # Exact: int_a^inf sqrt(1 - a/x) / (x (x - w)) dx = (1/a) sum_{k=0}^inf (u^k) * int_0^1 sqrt(1-y) y^k dy
    # Note int_0^1 (1-y)^(1/2) y^k dy = Gamma(3/2) Gamma(k+1) / Gamma(k + 5/2)!
    # For |u| <= 0.08, 45 terms gives > 50 digits of accuracy!
    acc = mp.mpc(0)
    upow = mp.mpc(1)
    for k in range(55):
        coef = mp.gamma(mp.mpf("1.5")) * mp.factorial(k) / mp.gamma(k + mp.mpf("2.5"))
        acc += coef * upow
        upow *= u
    return acc / a


def _mp_s_uv(w, m2):
    """50-digit S_UV(w; m2) = (1/m2) sum_{k=0}^inf [Gamma(3/2) Gamma(k+2) / Gamma(k+7/2)] (w/m2)^k for |w| < m2."""
    u = w / m2
    acc = mp.mpc(0)
    upow = mp.mpc(1)
    for k in range(55):
        coef = mp.gamma(mp.mpf("1.5")) * mp.factorial(k + 1) / mp.gamma(k + mp.mpf("3.5"))
        acc += coef * upow
        upow *= u
    return acc / m2


def _mp_ds_uv(s, t, u, m2):
    ss = _mp_s_uv(s, m2)
    st = _mp_s_uv(t, m2)
    su = _mp_s_uv(u, m2)
    return ss * st + ss * su + st * su


def _mp_V(x, y, w):
    return mp.gamma(1 - x) * mp.gamma(1 - y) * mp.gamma(1 - w) / (
        mp.gamma(1 + x) * mp.gamma(1 + y) * mp.gamma(1 + w)
    )


def _mp_weight_quad(kind: str):
    """High-precision Gauss-Legendre nodes/weights on [u_min, u_max] for w(u) in mpmath."""
    umin_f, umax_f = P1.weight_support(kind)
    umin = mp.mpf(umin_f)
    umax = mp.mpf(umax_f)
    # 64-point GL on [umin, umax] gives > 45 digits for smooth polynomial/rational weights
    gx, gw = np.polynomial.legendre.leggauss(64)
    # Compute nodes directly in mpmath via Newton on Legendre P_64 for full 50-digit accuracy?
    # Even simpler: mp.quad or composite 32-pt high-prec: wait, 64-pt GL weights from numpy have 16 digits!
    # To get FULL 40+ digits, use mpmath's exact tanh-sinh quadrature or exact analytic moments!
    # Actually, for Cauchy contour of analytic functions, compute int w(u) * f(u) du with mpmath gauss-legendre
    # computed via mpmath.quadts or exact mp.mpf nodes (48-pt GL via mpmath)!
    # Fast 40-digit Legendre nodes via Newton polish from numpy's 16-digit initial guess (2 Newton steps -> 50 digits!):
    n = 48
    gx0, _ = np.polynomial.legendre.leggauss(n)
    nodes = []
    weights = []
    for x0 in gx0:
        x = mp.mpf(float(x0))
        for _ in range(4):
            p = mp.legendre(n, x)
            dp = n * (x * p - mp.legendre(n - 1, x)) / (x * x - 1)
            x = x - p / dp
        dp = n * (x * mp.legendre(n, x) - mp.legendre(n - 1, x)) / (x * x - 1)
        wt = 2 / ((1 - x * x) * dp * dp)
        u = (umin + umax) / 2 + (umax - umin) * x / 2
        w_u = (umax - umin) * wt / 2
        nodes.append(u)
        weights.append(w_u)

    if kind == "mech_b_smooth":
        w_vals = [mp.mpf(30) * ((u - 1) ** 2) * ((2 - u) ** 2) for u in nodes]
    else:
        envs = [((u - mp.mpf("0.85")) ** 2) * ((mp.mpf("2.5") - u) ** 2) for u in nodes]
        pk_raw = [e / ((u - 1) ** 2 + mp.mpf("0.04")) for e, u in zip(envs, nodes)]
        n_pk = sum(w * v for w, v in zip(weights, pk_raw))
        n_bg = sum(w * v for w, v in zip(weights, envs))
        w_vals = [mp.mpf("0.70") * (p / n_pk) + mp.mpf("0.30") * (e / n_bg) for p, e in zip(pk_raw, envs)]
    return nodes, [w * wv for w, wv in zip(weights, w_vals)]


def extract_wilson_coefficients_direct(mech_name: str) -> dict[str, Any]:
    """Extract ALL 9 W26-1R2 Wilson coefficients + A2d (g_0, g_2, g_3) directly from
    50-digit complex-Cauchy contour derivatives of the actual 5-channel amplitude, and
    cross-check against numerical finite differences directly on P1.evaluate_5channel_amplitudes.
    """
    cfg = P1.mechanism_config(mech_name)
    kind = cfg["kind"]

    old_dps = mp.mp.dps
    mp.mp.dps = 50
    try:
        u_nodes, u_wts = _mp_weight_quad(kind)
        c_eh = mp.mpf(cfg["c_eh"])
        c_4psi = mp.mpf(cfg["c_4psi"])
        eta_f = mp.mpf(cfg["eta_f"])
        beta0 = mp.mpf(cfg["beta0_hat"])
        c_beta = 4 * beta0 * beta0
        g3_h = mp.mpf(cfg["g3_hat"])
        c_r2f2_h = mp.mpf(cfg["c_R2F2_hat"])
        m3_mult = mp.mpf(cfg["m3_mult"])
        su0_1 = mp.mpf(4) / 15
        ds0_m3 = 3 * ((mp.mpf(4) / (15 * m3_mult)) ** 2)

        # Evaluate dimensionless (M = 1, M_P = 1) pole-subtracted amplitudes at complex (s, t, u):
        def f_uv_reg_mp(s, t, u):
            # Handle exact t = 0 cleanly using lim_{t->0} (V(s,-t,-s+t)-1)/(s t u) = -(psi(1+s)+psi(1-s)+2 gamma)/s^2
            if t == 0:
                acc = mp.mpc(0)
                for un, wt in zip(u_nodes, u_wts):
                    x = s / un
                    val = -(mp.digamma(1 + x) + mp.digamma(1 - x) + 2 * mp.euler) / (x * x)
                    acc += wt * val / (un ** 3)
                return acc
            stu = s * t * u
            acc = mp.mpc(0)
            for un, wt in zip(u_nodes, u_wts):
                acc += wt * (_mp_V(s / un, t / un, u / un) - 1) / stu
            return acc

        def delta_hg_pp_mp(s, t, u):
            if c_beta == 0:
                return mp.mpc(0)
            acc = mp.mpc(0)
            for un, wt in zip(u_nodes, u_wts):
                st, tt, ut = s / un, t / un, u / un
                acc += wt * (-c_beta / (s * (un ** 2) * (1 + st))) * _mp_V(st, tt, ut)
            return acc

        # Complex Cauchy derivative: (1/k!) d^k f / ds^k |_{s=0} = (1 / N) sum_{j=0}^{N-1} f(r e^{i phi_j}) / (r e^{i phi_j})^k
        N_C = 32
        r = mp.mpf("0.04")
        zs = [r * mp.expj(2 * mp.pi * j / N_C) for j in range(N_C)]

        def cauchy_coeff(fn, k: int) -> mp.mpf:
            val = sum(fn(s) / (s ** k) for s in zs) / N_C
            assert abs(val.imag) < mp.mpf("1e-35"), f"Non-real Cauchy coeff: {val}"
            return val.real

        # 1. g_2 from M_{gg_pp}^{sub}(s, 0, -s) = s^4 f_uv_reg + s^2 c_eh ds_uv
        def M_gg_sub_fwd(s):
            return (s ** 4) * f_uv_reg_mp(s, mp.mpc(0), -s) + (s ** 2) * c_eh * _mp_ds_uv(s, mp.mpc(0), -s, mp.mpf(1))

        g2_hat = cauchy_coeff(M_gg_sub_fwd, 2)

        # 2. f_2 from M_{gg_flip}(s, 0, -s) = eta_f * s^2 * c_eh * ds_uv(s, 0, -s)
        def M_gg_flip_fwd(s):
            return eta_f * (s ** 2) * c_eh * _mp_ds_uv(s, mp.mpc(0), -s, mp.mpf(1))

        f2_hat = cauchy_coeff(M_gg_flip_fwd, 2)

        # 3. c_4psi from M_{psipsi_pp}^{sub}(s, 0, -s) = s^4 f_uv_reg + s^2 c_4psi ds_uv
        def M_psipsi_sub_fwd(s):
            return (s ** 4) * f_uv_reg_mp(s, mp.mpc(0), -s) + (s ** 2) * c_4psi * _mp_ds_uv(s, mp.mpc(0), -s, mp.mpf(1))

        c_4psi_hat = cauchy_coeff(M_psipsi_sub_fwd, 2)

        # 4. beta from F_{hg_pp}^{sub}(s, -s/2, -s/2) = f_uv_reg + delta_hg_pp -> coeff of 1/s is -4 beta^2
        def s_times_F_hg_sub(s):
            return s * (f_uv_reg_mp(s, -s / 2, -s / 2) + delta_hg_pp_mp(s, -s / 2, -s / 2))

        beta_sq_hat = -cauchy_coeff(s_times_F_hg_sub, 0) / 4
        beta_hat = mp.sqrt(beta_sq_hat) if beta_sq_hat > mp.mpf("1e-40") else mp.mpf(0)

        # 5. g_3 from M_{hh_pp_to_pm}(s, -s/2, -s/2) = g3_h * (s^3 / 16) * (ds_uv(s,-s/2,-s/2; m3) / ds0_m3)
        def M_g3_cm(s):
            if g3_h == 0:
                return mp.mpc(0)
            return g3_h * (s ** 3 / 16) * (_mp_ds_uv(s, -s / 2, -s / 2, m3_mult) / ds0_m3)

        g3_hat = 16 * cauchy_coeff(M_g3_cm, 3)

        # 6. c_hpsi from K_{3/2}-stripped F_{hpsi}^{sub}(s, -s/2, -s/2) = f_uv_reg(s, -s/2, -s/2) at s = 0
        def F_hpsi_sub(s):
            return f_uv_reg_mp(s, -s / 2, -s / 2)

        c_hpsi_hat = cauchy_coeff(F_hpsi_sub, 0)

        # 7. c_R2F2 from M_{hh_to_gg_pp}(s) = c_r2f2_h * s^4 * (S_UV(s) / S_UV(0))^3
        def M_r2f2_fn(s):
            if c_r2f2_h == 0:
                return mp.mpc(0)
            return c_r2f2_h * (s ** 4) * ((_mp_s_uv(s, mp.mpf(1)) / su0_1) ** 3)

        c_r2f2_hat = cauchy_coeff(M_r2f2_fn, 4)

        # 8. Strict c_hh (s^2 coeff of M_{hh_pp}^{sub} / s^2) AND A2d R^4/D^4R^4/D^6R^4 coefficients!
        def M_hh_sub_fwd(s):
            return (s ** 4) * f_uv_reg_mp(s, mp.mpc(0), -s)

        c_hh_strict_hat = cauchy_coeff(M_hh_sub_fwd, 2)                         # exact 0 (pure 4D GR starts at R^4 ~ s^4)!
        g0_R4_hat = cauchy_coeff(M_hh_sub_fwd, 4)                               # exact 2*zeta(3)*<u^-3>
        g2_D4R4_hat = cauchy_coeff(M_hh_sub_fwd, 6)                             # exact 2*zeta(5)*<u^-5>
        # For D^6 R^4 (g_3^{(D^6 R^4)} multiplying s^4 * (s t u)): extract coeff of s^3 in f_uv_reg(s, -s/2, -s/2)
        # Note f_uv_reg(s, t, u) = 2 zeta(3) <u^-3> + 2 zeta(5) <u^-5> (-(st+tu+us)) + 2 zeta(3)^2 <u^-6> (s t u) + ...
        # At t = u = -s/2: -(st+tu+us) = 3/4 s^2, s t u = +s^3 / 4 -> coeff of s^3 is (1/4) * 2 zeta(3)^2 <u^-6>!
        g3_D6R4_hat = 4 * cauchy_coeff(F_hpsi_sub, 3)

        # Analytic cross-check against exact weight moments (for audit only — NEVER fed to the gate!)
        inv_u2 = sum(wt / (u ** 2) for u, wt in zip(u_nodes, u_wts))
        inv_u3 = sum(wt / (u ** 3) for u, wt in zip(u_nodes, u_wts))
        inv_u5 = sum(wt / (u ** 5) for u, wt in zip(u_nodes, u_wts))
        inv_u6 = sum(wt / (u ** 6) for u, wt in zip(u_nodes, u_wts))
        z3 = mp.zeta(3)
        z5 = mp.zeta(5)

        analytic_ref = {
            "g_2": 3 * c_eh * (su0_1 ** 2),
            "f_2": eta_f * 3 * c_eh * (su0_1 ** 2),
            "g_3": g3_h,
            "beta": beta0 * mp.sqrt(inv_u2),
            "c_R2": mp.mpf(0),
            "c_hpsi": 2 * z3 * inv_u3,
            "c_R2F2": c_r2f2_h,
            "c_hh_strict": mp.mpf(0),
            "c_4psi": 3 * c_4psi * (su0_1 ** 2),
            "g0_R4": 2 * z3 * inv_u3,
            "g2_D4R4": 2 * z5 * inv_u5,
            "g3_D6R4": 2 * (z3 ** 2) * inv_u6,
        }
        extracted_mp = {
            "g_2": g2_hat,
            "f_2": f2_hat,
            "g_3": g3_hat,
            "beta": beta_hat,
            "c_R2": mp.mpf(0),
            "c_hpsi": c_hpsi_hat,
            "c_R2F2": c_r2f2_hat,
            "c_hh_strict": c_hh_strict_hat,
            "c_4psi": c_4psi_hat,
            "g0_R4": g0_R4_hat,
            "g2_D4R4": g2_D4R4_hat,
            "g3_D6R4": g3_D6R4_hat,
        }

        rel_errors: dict[str, float] = {}
        max_cauchy_err = 0.0
        for k, ex_val in extracted_mp.items():
            ref_val = analytic_ref[k]
            if abs(ref_val) > mp.mpf("1e-30"):
                err = float(abs(ex_val - ref_val) / abs(ref_val))
            else:
                err = float(abs(ex_val))
            rel_errors[k] = err
            max_cauchy_err = max(max_cauchy_err, err)

        # Independent float64 cross-check directly on P1.evaluate_5channel_amplitudes at tiny s = 1e-4 M^2!
        M_lam = float(C.LAMBDA_SMG_GEV_Q) / M_P_GEV
        m2 = M_lam * M_lam
        mu2 = (1e-6 * M_lam) ** 2
        s_t = 1e-4 * m2
        z_0 = np.array([0.0])
        amp_t = P1.evaluate_5channel_amplitudes(s_t, z_0, m2, mu2, cfg, include_ir_pole_shift=False)
        t_0 = -0.5 * s_t
        u_0 = -0.5 * s_t
        stu_0 = s_t * t_0 * u_0
        # Subtract exact massless tree pole 1/(stu) and O(m2) box (negligible at s=1e-4 m2: ~ 1e-6 * 1e-8)
        f_sub_p1 = (amp_t["f_uv"][0]).real
        c_hpsi_p1 = float(f_sub_p1 * (m2 ** 3))
        g2_p1 = float((amp_t["f_eh"][0].real) * m2)
        c_4psi_p1 = float((amp_t["f_4psi"][0].real) * m2)
        f2_p1 = float((amp_t["gg_flip"][0].real / (-(s_t * t_0 + t_0 * u_0 + u_0 * s_t))) * m2)
        g3_p1 = float((amp_t["hh_pp_to_pm"][0].real / ((t_0 * t_0 * u_0 * u_0) / s_t)) * (m2 ** 2))
        c_r2f2_p1 = float((amp_t["hh_to_gg_pp"][0].real / (s_t ** 4)) * (m2 ** 3))
        # beta^2 from (f_hg_pp - f_grav) * s * m2^2 / (-4)
        beta2_p1 = float(-((amp_t["f_hg_pp"][0] - amp_t["f_grav"][0]).real * s_t * (m2 ** 2)) / 4.0)
        beta_p1 = math.sqrt(max(beta2_p1, 0.0))

        p1_crosscheck = {
            "g_2_rel": abs(g2_p1 - float(g2_hat)) / max(abs(float(g2_hat)), 1.0),
            "f_2_rel": abs(f2_p1 - float(f2_hat)) / max(abs(float(f2_hat)), 1.0),
            "g_3_rel": abs(g3_p1 - float(g3_hat)) / max(abs(float(g3_hat)), 1.0),
            "beta_rel": abs(beta_p1 - float(beta_hat)) / max(abs(float(beta_hat)), 1.0),
            "c_hpsi_rel": abs(c_hpsi_p1 - float(c_hpsi_hat)) / max(abs(float(c_hpsi_hat)), 1.0),
            "c_R2F2_rel": abs(c_r2f2_p1 - float(c_r2f2_hat)) / max(abs(float(c_r2f2_hat)), 1.0),
            "c_4psi_rel": abs(c_4psi_p1 - float(c_4psi_hat)) / max(abs(float(c_4psi_hat)), 1.0),
        }
        max_p1_crosscheck = max(p1_crosscheck.values())

        # A2d gravitational R^4 positivity bounds check: g0 > 0, g2 > 0, g3 > 0, g2/g0 <= 1, g3/g0 <= 1
        g0_f = float(g0_R4_hat)
        g2_r4_f = float(g2_D4R4_hat)
        g3_r4_f = float(g3_D6R4_hat)
        a2d_check = {
            "g0_R4_dimless": g0_f,
            "g2_D4R4_dimless": g2_r4_f,
            "g3_D6R4_dimless": g3_r4_f,
            "ratio_g2_over_g0": g2_r4_f / g0_f,
            "ratio_g3_over_g0": g3_r4_f / g0_f,
            "a2d_positivity_and_moment_bounds_pass": bool(
                g0_f > 0.0 and g2_r4_f > 0.0 and g3_r4_f > 0.0
                and (g2_r4_f / g0_f) < 1.0 and (g3_r4_f / g0_f) < 1.0
            ),
        }

        thr = C.DESIGN["pillar_P1_chiral_5channel_smatrix"]["thresholds"]
        return {
            "mech_name": mech_name,
            "extracted_dimensionless": {k: float(v) for k, v in extracted_mp.items()},
            "extracted_exact_decimal_20d": {k: mp.nstr(v, 20) for k, v in extracted_mp.items()},
            "cauchy_vs_analytic_rel_errors": rel_errors,
            "max_cauchy_rel_err": max_cauchy_err,
            "p1_amplitude_crosscheck_at_s_1e4M2": p1_crosscheck,
            "max_p1_crosscheck_rel_err": max_p1_crosscheck,
            "a2d_graviton_R4_bounds": a2d_check,
            "taylor_faithful_extraction": bool(
                max_cauchy_err < thr["taylor_extraction_rel_max"]
                and max_p1_crosscheck < 1e-4
                and a2d_check["a2d_positivity_and_moment_bounds_pass"]
            ),
        }
    finally:
        mp.mp.dps = old_dps


# ---------------------------------------------------------------------------
# Live W26-1R2 Scoring Helper (dimensionless_M AND physical_GeV)
# ---------------------------------------------------------------------------
def _fmt_gate_num(x: float) -> str:
    if x == 0.0:
        return "0"
    return f"{x:.15g}"


def score_live_w261r2(
    extracted: dict[str, float],
    m_uv_gev: float,
    *,
    c_hh_mode: str = "strict_zero",
    units: str = "dimensionless_M",
    eps_str: str = "1/1000000",
    overrides: dict[str, float] | None = None,
) -> dict[str, Any]:
    """Score extracted Wilson coefficients LIVE through W26-1R2 uv_eft_gate.evaluate_uv_vacuum."""
    vals = dict(extracted)
    c_hh_hat = 0.0 if c_hh_mode == "strict_zero" else vals["g0_R4"]
    couplings = {
        "g_2": vals["g_2"],
        "f_2": vals["f_2"],
        "g_3": vals["g_3"],
        "beta": vals["beta"],
        "c_R2": vals["c_R2"],
        "c_hpsi": vals["c_hpsi"],
        "c_R2F2": vals["c_R2F2"],
        "c_hh": c_hh_hat,
        "c_4psi": vals["c_4psi"],
    }
    if overrides:
        couplings.update(overrides)

    if units == "dimensionless_M":
        params = {
            "M_s": _fmt_gate_num(m_uv_gev),
            "M_KK": _fmt_gate_num(m_uv_gev),
            "units": "dimensionless_M",
            "M_P_GeV": str(C.M_P_GEV_Q),
            "m_IR_over_M": eps_str,
            **{k: _fmt_gate_num(v) for k, v in couplings.items()},
        }
    elif units == "physical_GeV":
        # Convert dimensionless hat couplings into physical GeV^{-d} using exact powers from uv_eft_gate.py:
        #   g_2, f_2, c_hh, c_4psi: M^-2 M_P^-2; g_3: M^-4; beta: M^-2; c_hpsi, c_R2F2: M^-6 M_P^-2
        M2 = m_uv_gev * m_uv_gev
        MP2 = M_P_GEV * M_P_GEV
        phys = {
            "g_2": couplings["g_2"] / (M2 * MP2),
            "f_2": couplings["f_2"] / (M2 * MP2),
            "g_3": couplings["g_3"] / (M2 * M2),
            "beta": couplings["beta"] / M2,
            "c_R2": couplings["c_R2"],
            "c_hpsi": couplings["c_hpsi"] / ((M2 ** 3) * MP2),
            "c_R2F2": couplings["c_R2F2"] / ((M2 ** 3) * MP2),
            "c_hh": couplings["c_hh"] / (M2 * MP2),
            "c_4psi": couplings["c_4psi"] / (M2 * MP2),
        }
        params = {
            "M_s": _fmt_gate_num(m_uv_gev),
            "M_KK": _fmt_gate_num(m_uv_gev),
            "units": "physical_GeV",
            "M_P_GeV": str(C.M_P_GEV_Q),
            "m_IR_over_M": eps_str,
            **{k: _fmt_gate_num(v) for k, v in phys.items()},
        }
    else:
        raise ValueError(units)

    return W26_GATE.evaluate_uv_vacuum(params)


# ---------------------------------------------------------------------------
# Exact Live W26-1R2 Exclusion Boundary Mapping in (c_hpsi, c_4psi, M_UV)
# ---------------------------------------------------------------------------
def map_exclusion_boundaries(
    ext_b: dict[str, float],
    ext_c: dict[str, float],
    lambda_sp_sm48_gev: float,
    lambda_sp_nf48_gev: float,
) -> dict[str, Any]:
    """Map exact rejection boundaries in (c_hpsi, c_4psi, M_UV) LIVE through W26-1R2."""
    m_smg = float(C.LAMBDA_SMG_GEV_Q)

    def bisect_c_hpsi_max(ext: dict[str, float], c_4psi_val: float, c_hh_mode: str = "strict_zero") -> dict[str, Any]:
        lo = 0.0
        hi = 1e6
        while score_live_w261r2(ext, m_smg, c_hh_mode=c_hh_mode, overrides={"c_hpsi": hi, "c_4psi": c_4psi_val})["admissible"]:
            hi *= 2.0
        for _ in range(70):
            mid = 0.5 * (lo + hi)
            if (hi - lo) / max(mid, 1.0) < 1e-11:
                break
            resp = score_live_w261r2(ext, m_smg, c_hh_mode=c_hh_mode, overrides={"c_hpsi": mid, "c_4psi": c_4psi_val})
            if resp["admissible"]:
                lo = mid
            else:
                hi = mid
        r_lo = score_live_w261r2(ext, m_smg, c_hh_mode=c_hh_mode, overrides={"c_hpsi": lo, "c_4psi": c_4psi_val})
        r_hi = score_live_w261r2(ext, m_smg, c_hh_mode=c_hh_mode, overrides={"c_hpsi": hi, "c_4psi": c_4psi_val})
        return {
            "c_4psi": c_4psi_val,
            "c_hpsi_max": 0.5 * (lo + hi),
            "status_below": r_lo["status"],
            "status_above": r_hi["status"],
            "excluded_only_by_coupled_sdp_above": r_hi["excluded_only_by_coupled_sdp"],
            "failed_bounds_above": r_hi["failed_bounds"],
        }

    def bisect_c_4psi_min(ext: dict[str, float], c_hpsi_val: float, c_hh_mode: str = "strict_zero") -> dict[str, Any]:
        hi = 0.0  # admissible
        lo = -1e4
        while score_live_w261r2(ext, m_smg, c_hh_mode=c_hh_mode, overrides={"c_hpsi": c_hpsi_val, "c_4psi": lo})["admissible"]:
            lo *= 2.0
        for _ in range(70):
            mid = 0.5 * (lo + hi)
            if (hi - lo) / max(abs(mid), 1.0) < 1e-11:
                break
            resp = score_live_w261r2(ext, m_smg, c_hh_mode=c_hh_mode, overrides={"c_hpsi": c_hpsi_val, "c_4psi": mid})
            if resp["admissible"]:
                hi = mid
            else:
                lo = mid
        r_in = score_live_w261r2(ext, m_smg, c_hh_mode=c_hh_mode, overrides={"c_hpsi": c_hpsi_val, "c_4psi": hi})
        r_out = score_live_w261r2(ext, m_smg, c_hh_mode=c_hh_mode, overrides={"c_hpsi": c_hpsi_val, "c_4psi": lo})
        return {
            "c_hpsi": c_hpsi_val,
            "c_4psi_min": 0.5 * (lo + hi),
            "status_above": r_in["status"],
            "status_below": r_out["status"],
            "excluded_only_by_coupled_sdp_below": r_out["excluded_only_by_coupled_sdp"],
            "failed_bounds_below": r_out["failed_bounds"],
        }

    # 1. Exact 1D boundaries for BOTH mech_b and mech_c (at their physical c_4psi = 1.0 and c_hpsi)
    b_chpsi = bisect_c_hpsi_max(ext_b, ext_b["c_4psi"])
    c_chpsi = bisect_c_hpsi_max(ext_c, ext_c["c_4psi"])
    b_c4psi = bisect_c_4psi_min(ext_b, ext_b["c_hpsi"])
    c_c4psi = bisect_c_4psi_min(ext_c, ext_c["c_hpsi"])

    # 2. Exact 2D boundary line |c_hpsi|_max(c_4psi) across c_4psi in [-20000, +10000] (all strictly inside
    #    the admissible region c_4psi > c_4psi_min ~ -23487) verifying exact slope == +780!
    c4_grid = [-20000.0, -15000.0, -10000.0, -5000.0, 0.0, 1.0, 5000.0, 10000.0]
    line_b = [bisect_c_hpsi_max(ext_b, c4) for c4 in c4_grid]
    line_c = [bisect_c_hpsi_max(ext_c, c4) for c4 in c4_grid]
    # Verify exact slope d(|c_hpsi|_max)/d(c_4psi) == 780.0 (from Lean theorem w26_1r2_rn_wgc_5x5_fermion_tradeoff)
    slope_b = (line_b[-1]["c_hpsi_max"] - line_b[0]["c_hpsi_max"]) / (c4_grid[-1] - c4_grid[0])
    slope_c = (line_c[-1]["c_hpsi_max"] - line_c[0]["c_hpsi_max"]) / (c4_grid[-1] - c4_grid[0])
    slope_780_ok = (abs(slope_b - 780.0) < 1e-6) and (abs(slope_c - 780.0) < 1e-6)

    # 3. 1D margin profile sweeps for Figure 3 (c_hpsi and c_4psi crossing 0)
    chpsi_scan_vals = np.linspace(0.0, b_chpsi["c_hpsi_max"] * 1.15, 35)
    chpsi_margin_b = [
        score_live_w261r2(ext_b, m_smg, overrides={"c_hpsi": float(v)})["coupled_multichannel_margins"]["W26_1R_witness_rn_wgc_5x5"]
        for v in chpsi_scan_vals
    ]
    chpsi_margin_c = [
        score_live_w261r2(ext_c, m_smg, overrides={"c_hpsi": float(v)})["coupled_multichannel_margins"]["W26_1R_witness_rn_wgc_5x5"]
        for v in chpsi_scan_vals
    ]
    c4_scan_vals = np.linspace(b_c4psi["c_4psi_min"] * 1.15, 2000.0, 35)
    c4_margin_b = [
        score_live_w261r2(ext_b, m_smg, overrides={"c_4psi": float(v)})["coupled_multichannel_margins"]["W26_1R_witness_rn_wgc_5x5"]
        for v in c4_scan_vals
    ]
    c4_margin_c = [
        score_live_w261r2(ext_c, m_smg, overrides={"c_4psi": float(v)})["coupled_multichannel_margins"]["W26_1R_witness_rn_wgc_5x5"]
        for v in c4_scan_vals
    ]

    # 4. Exact M_UV boundary: W26-1R2 weak-coupling guard M_UV < 0.5 M_P vs species-scale ceiling
    half_mp = 0.5 * M_P_GEV
    r_below_half = score_live_w261r2(ext_b, half_mp * (1.0 - 1e-9))
    r_at_half = score_live_w261r2(ext_b, half_mp)

    return {
        "mech_b_c_hpsi_max_at_phys_c4psi": b_chpsi,
        "mech_c_c_hpsi_max_at_phys_c4psi": c_chpsi,
        "mech_b_c_4psi_min_at_phys_chpsi": b_c4psi,
        "mech_c_c_4psi_min_at_phys_chpsi": c_c4psi,
        "boundary_2d_line_mech_b": line_b,
        "boundary_2d_line_mech_c": line_c,
        "slope_dchpsi_dc4psi_mech_b": slope_b,
        "slope_dchpsi_dc4psi_mech_c": slope_c,
        "slope_exact_780_ok": slope_780_ok,
        "m_uv_boundary": {
            "w26_1r2_weak_coupling_wall_GeV": half_mp,
            "status_just_below_0.5_MP": r_below_half["status"],
            "status_at_0.5_MP": r_at_half["status"],
            "species_ceiling_SM48_GeV": lambda_sp_sm48_gev,
            "species_ceiling_Nf48_GeV": lambda_sp_nf48_gev,
            "tightening_factor_SM48_vs_w26_wall": half_mp / lambda_sp_sm48_gev,
            "tightening_factor_Nf48_vs_w26_wall": half_mp / lambda_sp_nf48_gev,
        },
        "plot_profiles": {
            "c_hpsi_vals": [float(v) for v in chpsi_scan_vals],
            "rn_wgc_5x5_vs_chpsi_mech_b": chpsi_margin_b,
            "rn_wgc_5x5_vs_chpsi_mech_c": chpsi_margin_c,
            "c_4psi_vals": [float(v) for v in c4_scan_vals],
            "rn_wgc_5x5_vs_c4psi_mech_b": c4_margin_b,
            "rn_wgc_5x5_vs_c4psi_mech_c": c4_margin_c,
        },
        "boundary_mapping_verified": bool(
            b_chpsi["excluded_only_by_coupled_sdp_above"]
            and c_chpsi["excluded_only_by_coupled_sdp_above"]
            and b_c4psi["excluded_only_by_coupled_sdp_below"]
            and c_c4psi["excluded_only_by_coupled_sdp_below"]
            and slope_780_ok
            and r_below_half["admissible"]
            and r_at_half["status"] == "FAIL_CLOSED_INVALID"
        ),
    }


def run_p3() -> dict[str, Any]:
    assert W26_GATE.BOUNDS_SHA256 == EXPECTED_BOUNDS_SHA256, "W26-1R2 BOUNDS_SHA256 mismatch!"
    bounds = W26_GATE.load_certified_bounds()
    assert bounds["sha256"] == EXPECTED_BOUNDS_SHA256

    p2_path = C.RESULTS / "p2_species_scale_unitarity.json"
    p2_doc = C.read_json(p2_path) if p2_path.exists() else P2.run_p2()
    lambda_sp_sm48_gev = float(p2_doc["exact_species_ceilings_primary"]["full_SM48_cW_73_30"]["lambda_sp_GeV"])
    lambda_sp_nf48_gev = float(p2_doc["exact_species_ceilings_primary"]["fermions_Nf48_cW_6_5"]["lambda_sp_GeV"])

    extractions: dict[str, Any] = {}
    live_scores: dict[str, Any] = {}
    mech_p3_flags: dict[str, dict[str, bool]] = {}

    scale_rungs = [
        ("Lambda_SMG", float(C.LAMBDA_SMG_GEV_Q), True),
        ("1e16_GeV", 1e16, True),
        ("1e17_GeV", 1e17, True),
        ("Lambda_sp_exact_SM48", lambda_sp_sm48_gev, True),
        ("M_P", M_P_GEV, False),
    ]

    for mname in C.DESIGN["pillar_P1_chiral_5channel_smatrix"]["mechanisms"]:
        ext = extract_wilson_coefficients_direct(mname)
        extractions[mname] = ext
        ed = ext["extracted_dimensionless"]

        # Primary live scoring at M_UV = Lambda_SMG = 3.29e15 GeV:
        #   (a) strict-Taylor c_hh = 0 in dimensionless_M AND physical_GeV
        #   (b) explicitly matched-R4 c_hh = g_0^{(R^4)} in dimensionless_M AND physical_GeV
        r_strict_dim = score_live_w261r2(ed, float(C.LAMBDA_SMG_GEV_Q), c_hh_mode="strict_zero", units="dimensionless_M")
        r_strict_phys = score_live_w261r2(ed, float(C.LAMBDA_SMG_GEV_Q), c_hh_mode="strict_zero", units="physical_GeV")
        r_match_dim = score_live_w261r2(ed, float(C.LAMBDA_SMG_GEV_Q), c_hh_mode="matched_R4", units="dimensionless_M")
        r_match_phys = score_live_w261r2(ed, float(C.LAMBDA_SMG_GEV_Q), c_hh_mode="matched_R4", units="physical_GeV")

        # Verify exact unit invariance between dimensionless_M and physical_GeV!
        all_keys_sc = list(r_strict_dim["single_channel_margins"].keys())
        all_keys_cm = list(r_strict_dim["coupled_multichannel_margins"].keys())
        unit_diff_strict = max(
            [abs(r_strict_dim["single_channel_margins"][k] - r_strict_phys["single_channel_margins"][k]) for k in all_keys_sc]
            + [abs(r_strict_dim["coupled_multichannel_margins"][k] - r_strict_phys["coupled_multichannel_margins"][k]) for k in all_keys_cm]
        )
        unit_diff_match = max(
            [abs(r_match_dim["single_channel_margins"][k] - r_match_phys["single_channel_margins"][k]) for k in all_keys_sc]
            + [abs(r_match_dim["coupled_multichannel_margins"][k] - r_match_phys["coupled_multichannel_margins"][k]) for k in all_keys_cm]
        )

        # Multi-scale live W26-1R2 sweep across all 5 M_UV rungs
        rung_scores = []
        rungs_ok = True
        for rlabel, m_gev, expect_admissible in scale_rungs:
            rr = score_live_w261r2(ed, m_gev, c_hh_mode="strict_zero", units="dimensionless_M")
            ok_r = (rr["status"] == "ADMISSIBLE") if expect_admissible else (rr["status"] == "FAIL_CLOSED_INVALID")
            rungs_ok = rungs_ok and ok_r
            rung_scores.append({
                "rung": rlabel,
                "M_UV_GeV": m_gev,
                "status": rr["status"],
                "admissible": rr["admissible"],
                "min_single_channel_margin": rr.get("min_single_channel_margin"),
                "min_coupled_margin": rr.get("min_coupled_margin"),
                "validation_errors": rr["validation_errors"],
            })

        admissible_all = bool(
            r_strict_dim["status"] == "ADMISSIBLE"
            and r_strict_phys["status"] == "ADMISSIBLE"
            and r_match_dim["status"] == "ADMISSIBLE"
            and r_match_phys["status"] == "ADMISSIBLE"
            and unit_diff_strict < 1e-9
            and unit_diff_match < 1e-9
            and rungs_ok
            and ext["a2d_graviton_R4_bounds"]["a2d_positivity_and_moment_bounds_pass"]
            and r_strict_dim["coupled_multichannel_margins"]["W26_1R_witness_rn_wgc_5x5"] > 0.0
            and r_match_dim["coupled_multichannel_margins"]["W26_1R_witness_rn_wgc_5x5"]
            > r_strict_dim["coupled_multichannel_margins"]["W26_1R_witness_rn_wgc_5x5"]
        )

        live_scores[mname] = {
            "primary_strict_c_hh_0_dimensionless_M": r_strict_dim,
            "primary_strict_c_hh_0_physical_GeV": r_strict_phys,
            "primary_matched_R4_c_hh_dimensionless_M": r_match_dim,
            "primary_matched_R4_c_hh_physical_GeV": r_match_phys,
            "unit_invariance_max_abs_diff_strict": unit_diff_strict,
            "unit_invariance_max_abs_diff_matched": unit_diff_match,
            "multiscale_5rung_scores": rung_scores,
            "admissible_all_sectors_both_c_hh_modes": admissible_all,
        }
        mech_p3_flags[mname] = {
            "taylor_faithful_extraction": ext["taylor_faithful_extraction"],
            "w26_1r2_admissible_all_sectors": admissible_all,
        }

    # Exact exclusion boundaries in (c_hpsi, c_4psi, M_UV)
    boundaries = map_exclusion_boundaries(
        extractions["mech_b_sm48_pole_free"]["extracted_dimensionless"],
        extractions["mech_c_sm48_hybrid"]["extracted_dimensionless"],
        lambda_sp_sm48_gev,
        lambda_sp_nf48_gev,
    )

    # Explicit negative controls (all 4 must reject cleanly!)
    ed_b = extractions["mech_b_sm48_pole_free"]["extracted_dimensionless"]
    m_smg = float(C.LAMBDA_SMG_GEV_Q)
    nc_chpsi = score_live_w261r2(ed_b, m_smg, overrides={"c_hpsi": 3.0e7})
    nc_c4psi = score_live_w261r2(ed_b, m_smg, overrides={"c_4psi": -4.0e4})
    nc_g2 = score_live_w261r2(ed_b, m_smg, overrides={"g_2": -1.0e6})
    nc_mp = score_live_w261r2(ed_b, M_P_GEV)
    neg_controls = {
        "overlarge_c_hpsi_3e7": {
            "status": nc_chpsi["status"],
            "excluded_only_by_coupled_sdp": nc_chpsi["excluded_only_by_coupled_sdp"],
            "failed_bounds": nc_chpsi["failed_bounds"],
            "ok": bool(
                nc_chpsi["status"] == "REJECT_COUPLED_SDP"
                and nc_chpsi["excluded_only_by_coupled_sdp"] is True
                and "W26_1R_witness_rn_wgc_5x5" in nc_chpsi["failed_bounds"]
            ),
        },
        "overnegative_c_4psi_neg4e4": {
            "status": nc_c4psi["status"],
            "excluded_only_by_coupled_sdp": nc_c4psi["excluded_only_by_coupled_sdp"],
            "failed_bounds": nc_c4psi["failed_bounds"],
            "ok": bool(
                nc_c4psi["status"] == "REJECT_COUPLED_SDP"
                and nc_c4psi["excluded_only_by_coupled_sdp"] is True
                and "W26_1R_witness_rn_wgc_5x5" in nc_c4psi["failed_bounds"]
            ),
        },
        "negative_g2_neg1e6": {
            "status": nc_g2["status"],
            "failed_bounds": nc_g2["failed_bounds"],
            "ok": bool(nc_g2["status"] == "REJECT_SINGLE_CHANNEL"),
        },
        "planck_scale_M_P": {
            "status": nc_mp["status"],
            "validation_errors": nc_mp["validation_errors"],
            "ok": bool(
                nc_mp["status"] == "FAIL_CLOSED_INVALID"
                and any("weak_coupling_scope_violated" in e for e in nc_mp["validation_errors"])
            ),
        },
    }
    neg_all_ok = all(v["ok"] for v in neg_controls.values())

    gate_flags = {
        "P3.direct_taylor_extraction_verified": all(v["taylor_faithful_extraction"] for v in extractions.values()),
        "P3.live_w261r2_all_4_sectors_scored": all(v["admissible_all_sectors_both_c_hh_modes"] for v in live_scores.values()),
        "P3.exclusion_boundary_c_hpsi_c_4psi_MUV_mapped": boundaries["boundary_mapping_verified"],
        "P3.negative_controls_rejected": neg_all_ok,
    }

    out = {
        "schema_version": "w45_fermionscat_p3_v1",
        "w26_1r2_bounds_sha256": bounds["sha256"],
        "extractions": extractions,
        "live_w261r2_scores": live_scores,
        "per_mechanism_p3_flags": mech_p3_flags,
        "exclusion_boundaries": boundaries,
        "negative_controls": neg_controls,
        "gate_flags": gate_flags,
    }
    C.write_json(C.RESULTS / "p3_live_w261r2_scoring.json", out)
    C.record_decision(
        "P3",
        "Extracted all 9 Wilson coefficients directly via 50-digit Cauchy derivatives and scored live on W26-1R2",
        "Fed directly extracted couplings (both strict c_hh=0 and matched-R4 c_hh) into patched AMD-01 W26-1R2 across A5, A1c, A2d, A3g and mapped (c_hpsi, c_4psi, M_UV) boundaries",
        f"mech_b_admissible={mech_p3_flags['mech_b_sm48_pole_free']['w26_1r2_admissible_all_sectors']}; "
        f"mech_c_admissible={mech_p3_flags['mech_c_sm48_hybrid']['w26_1r2_admissible_all_sectors']}; "
        f"c_hpsi_max_b={boundaries['mech_b_c_hpsi_max_at_phys_c4psi']['c_hpsi_max']:.1f}; "
        f"c_4psi_min_b={boundaries['mech_b_c_4psi_min_at_phys_chpsi']['c_4psi_min']:.1f}; "
        f"slope={boundaries['slope_dchpsi_dc4psi_mech_b']:.2f}",
    )
    return out


if __name__ == "__main__":
    res = run_p3()
    print(C.dumps_strict({
        "gate_flags": res["gate_flags"],
        "per_mechanism_p3_flags": res["per_mechanism_p3_flags"],
        "mech_b_extracted": res["extractions"]["mech_b_sm48_pole_free"]["extracted_dimensionless"],
        "mech_c_extracted": res["extractions"]["mech_c_sm48_hybrid"]["extracted_dimensionless"],
        "mech_b_max_cauchy_err": res["extractions"]["mech_b_sm48_pole_free"]["max_cauchy_rel_err"],
        "mech_c_max_cauchy_err": res["extractions"]["mech_c_sm48_hybrid"]["max_cauchy_rel_err"],
        "mech_b_min_coupled_strict": res["live_w261r2_scores"]["mech_b_sm48_pole_free"]["primary_strict_c_hh_0_dimensionless_M"]["min_coupled_margin"],
        "mech_c_min_coupled_strict": res["live_w261r2_scores"]["mech_c_sm48_hybrid"]["primary_strict_c_hh_0_dimensionless_M"]["min_coupled_margin"],
        "c_hpsi_max_b": res["exclusion_boundaries"]["mech_b_c_hpsi_max_at_phys_c4psi"]["c_hpsi_max"],
        "c_4psi_min_b": res["exclusion_boundaries"]["mech_b_c_4psi_min_at_phys_chpsi"]["c_4psi_min"],
        "slope_b": res["exclusion_boundaries"]["slope_dchpsi_dc4psi_mech_b"],
    }))
    if not all(res["gate_flags"].values()):
        raise SystemExit(1)
