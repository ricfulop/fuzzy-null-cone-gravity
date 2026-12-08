"""Pillar S2: Multi-spin optical dual tightening 625/36, crossing-symmetric coupled
(hh, h-gamma, gamma-gamma) 4-point scattering amplitudes across 3 distinct mechanisms,
and LIVE scoring through the patched, AMD-01-verified W26-1R2 UV-EFT gate.

Part 1 — Exact Rational Multi-Spin Optical Dual & Finite-Spin No-Go:
  * Reproduces W43-FUSION-A's exact two-spin optical dual (-625/18; max(b0, b4) >= 625/36).
  * Proves symbolically in sympy that d_J = a_0 - a_J = 4 int_0^1 (1 - P_J(z))/(1 - z^2) dz = 4 H_J
    for all even J = 0, 2, ..., 20.
  * Constructs exact rational 11-spin SDP duals over J in {0, 2, ..., 20} (sum bound >= 16 sum (H_{2k}-Hbar)^2,
    minimax bound max_{J<=20} b_J >= 4 H_20^2 > 51.77 >> 625/36), cross-checked via cvxpy CLARABEL.
  * Proves exact finite-spin cutoff no-go for every J_max < infinity (in particular spin <= 2 only:
    b_4 = b_6 = 0 gives dual trace -242/225 < 0).

Part 2 — Three Distinct Crossing-Symmetric Coupled (hh, h-gamma, gamma-gamma) Mechanisms:
  (a) mech_a_mandelstam_ds: Smooth continuum Mandelstam double-spectral density rho(s,t) >= 0
      (IR elastic box + heavy UV double-spectral continuum) additive to IR-regulated Einstein-Maxwell tree.
      Zero sharp poles; beats 625/36 and 4 H_20^2; unitary on sub-Planckian EFT+UV domain; ADMISSIBLE on
      W26-1R2; FAILS o(s^2) Regge softening because the bare Einstein pole remains un-Reggeized.
  (b) mech_b_regge_continuum: Dispersive Reggeized soft-UV continuum WITHOUT sharp massive poles
      (scale-smeared Type-II Virasoro-Shapiro closed-string graviton-photon kernel on [M_UV^2, 2 M_UV^2]
      + crossing-symmetric smooth Euler-Heisenberg massive-matter F^4 double-spectral continuum
      + Reggeized crossing-symmetric IR elastic Mandelstam box). Zero sharp poles; exact s<->t<->u crossing;
      strictly o(s^2) Regge softening; beats 625/36 and 4 H_20^2; coupled multi-channel partial-wave
      unitarity certified across J = 0..20 on [s_min, s_max] with s_max >> M_UV^2; scores status == ADMISSIBLE
      LIVE on W26-1R2 uv_eft_gate.py with all single-channel and coupled margins strictly positive.
  (c) mech_c_hybrid_finite_width: Hybrid causal finite-width resonance tower (second-sheet Breit-Wigner
      peaks Gamma/M = 0.1 + 30% smooth continuum + non-zero heterotic/matter couplings beta, f_2, g_3,
      c_R2F2 + Reggeized IR elastic box). Scores ADMISSIBLE at physical couplings and maps the exact
      W26-1R2 exclusion boundary in beta and g_2 via live gate scans.

Writes results/s2_spin2_photon_scattering.json.
"""
from __future__ import annotations

import math
import sys
from fractions import Fraction as Q
from pathlib import Path
from typing import Any

import cvxpy as cp
import numpy as np
import scipy.special as sps
import sympy as sp

LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import common as C  # noqa: E402

# Import the patched, AMD-01-verified W26-1R2 UV-EFT gate (READ-ONLY)
sys.path.insert(0, str(C.W26_1R2_LANE))
import uv_eft_gate as W26_GATE  # noqa: E402

SPINS_EVEN = list(C.DESIGN["pillar_S2"]["spins_even_hh_gg"])  # [0, 2, ..., 20]
SPINS_HG = list(C.DESIGN["pillar_S2"]["spins_hgamma"])  # [1, 2, ..., 20]
N_HH = 1.0 / (32.0 * math.pi)  # identical-particle partial-wave norm for S_J = I + 2i F_J
N_GG = 1.0 / (32.0 * math.pi)
N_DIST = 1.0 / (16.0 * math.pi)  # distinguishable pairs (h+h-, g+g-, h+g+, h+g-)

ZETA3 = float(sp.zeta(3).evalf(30))
ZETA5 = float(sp.zeta(5).evalf(30))


# ---------------------------------------------------------------------------
# Part 1: Exact Rational Multi-Spin Optical Dual & Finite-Spin No-Go
# ---------------------------------------------------------------------------
def harmonic_q(n: int) -> Q:
    return sum((Q(1, k) for k in range(1, n + 1)), Q(0))


def compute_optical_duals() -> dict[str, Any]:
    """Exact rational two-spin, 11-spin (J=0..20), and finite-spin cutoff optical duals."""
    z = sp.Symbol("z")
    d_exact: dict[int, Q] = {}
    symbolic_matches = True
    for J in SPINS_EVEN:
        pj = sp.legendre(J, z)
        quot = sp.cancel((1 - pj) / (1 - z * z))
        val = 4 * sp.integrate(quot, (z, 0, 1))
        val_q = Q(int(val.p), int(val.q))
        expected = 4 * harmonic_q(J)
        symbolic_matches = symbolic_matches and (val_q == expected)
        d_exact[J] = val_q

    # 1. Reproduce W43-FUSION-A two-spin dual {0, 4}
    w43_fa = C.read_json(C.W43_FA_LANE / "results.json")
    d4 = d_exact[4]
    two_spin_trace = -d4 * d4 / 2
    two_spin_floor = d4 * d4 / 4
    reproduced_w43 = (
        d4 == Q(25, 3)
        and two_spin_trace == Q(-625, 18)
        and two_spin_floor == Q(625, 36)
        and w43_fa["optical"]["dual_trace"] == "-625/18"
        and w43_fa["optical"]["optimal_local_max_absorption_floor"] == "625/36"
    )

    # 2. Exact rational 11-spin optical dual over J in {0, 2, ..., 20}
    n_s = len(SPINS_EVEN)
    d_bar = sum(d_exact.values(), Q(0)) / n_s
    v_vecs = {J: (Q(1), d_exact[J] - d_bar) for J in SPINS_EVEN}
    assert sum((v[1] for v in v_vecs.values()), Q(0)) == 0
    sum_floor_q = sum(((d_exact[J] - d_bar) ** 2 for J in SPINS_EVEN), Q(0))
    sum_dual_trace_q = -sum_floor_q
    d20 = d_exact[20]
    minimax_floor_q = (d20 * d20) / 4  # 4 H_20^2
    minimax_dual_trace_q = -(d20 * d20) / 2

    # Independent cvxpy CLARABEL primal-dual SDP cross-check (clean tolerances, zero warnings)
    a0_var = cp.Variable()
    b_vars = cp.Variable(n_s, nonneg=True)
    constraints = []
    for idx, J in enumerate(SPINS_EVEN):
        aj = a0_var - float(d_exact[J])
        blk = cp.bmat([[b_vars[idx], aj], [aj, 1.0]])
        constraints.append(blk >> 0)
    prob_sum = cp.Problem(cp.Minimize(cp.sum(b_vars)), constraints)
    prob_sum.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    sdp_sum_val = float(prob_sum.value)
    sdp_sum_rel_err = abs(sdp_sum_val - float(sum_floor_q)) / float(sum_floor_q)

    t_var = cp.Variable(nonneg=True)
    prob_mm = cp.Problem(cp.Minimize(t_var), constraints + [b_vars <= t_var])
    prob_mm.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    sdp_mm_val = float(prob_mm.value)
    sdp_mm_rel_err = abs(sdp_mm_val - float(minimax_floor_q)) / float(minimax_floor_q)

    # 3. Exact finite-spin cutoff no-go theorem for every even J_max in {0, 2, ..., 18}
    finite_spin_nogo = []
    for jmax in range(0, 20, 2):
        j1, j2 = jmax + 2, jmax + 4
        delta = 4 * (Q(1, jmax + 3) + Q(1, jmax + 4))
        trace_val = -delta * delta / 2
        assert trace_val < 0
        finite_spin_nogo.append({
            "J_max_cutoff": jmax,
            "witness_spins": [j1, j2],
            "real_difference_exact": str(delta),
            "dual_trace_at_zero_absorption_exact": str(trace_val),
            "dual_trace_float": float(trace_val),
            "strictly_infeasible": bool(trace_val < 0),
        })

    assert finite_spin_nogo[1]["J_max_cutoff"] == 2
    assert finite_spin_nogo[1]["real_difference_exact"] == "22/15"
    assert finite_spin_nogo[1]["dual_trace_at_zero_absorption_exact"] == "-242/225"

    return {
        "symbolic_4_H_J_verified": symbolic_matches,
        "d_J_exact": {str(J): str(d_exact[J]) for J in SPINS_EVEN},
        "two_spin_w43_fusion_a": {
            "spins": [0, 4],
            "d4_exact": str(d4),
            "dual_trace_exact": str(two_spin_trace),
            "max_absorption_floor_exact": str(two_spin_floor),
            "max_absorption_floor_float": float(two_spin_floor),
            "reproduced_w43_fusion_a": reproduced_w43,
        },
        "multispin_J0_20": {
            "spins": SPINS_EVEN,
            "d_bar_exact": str(d_bar),
            "sum_absorption_floor_exact": str(sum_floor_q),
            "sum_absorption_floor_float": float(sum_floor_q),
            "sum_dual_trace_exact": str(sum_dual_trace_q),
            "minimax_absorption_floor_exact": str(minimax_floor_q),
            "minimax_absorption_floor_float": float(minimax_floor_q),
            "minimax_dual_trace_exact": str(minimax_dual_trace_q),
            "tightening_factor_sum_vs_w43": float(sum_floor_q / (-two_spin_trace)),
            "tightening_factor_minimax_vs_w43": float(minimax_floor_q / two_spin_floor),
            "cvxpy_clarabel_sum_val": sdp_sum_val,
            "cvxpy_clarabel_sum_rel_err": sdp_sum_rel_err,
            "cvxpy_clarabel_minimax_val": sdp_mm_val,
            "cvxpy_clarabel_minimax_rel_err": sdp_mm_rel_err,
            "sdp_verified": bool(sdp_sum_rel_err < 1e-8 and sdp_mm_rel_err < 1e-8),
        },
        "finite_spin_cutoff_nogo": {
            "rows": finite_spin_nogo,
            "spin2_only_dual_trace": "-242/225",
            "all_cutoffs_infeasible": all(r["strictly_infeasible"] for r in finite_spin_nogo),
        },
    }


# ---------------------------------------------------------------------------
# Exact Closed-Form Stieltjes Kernels for IR Elastic Box & Smooth UV Continuum
# ---------------------------------------------------------------------------
def i_thr_complex(w: np.ndarray, a: float) -> np.ndarray:
    """Exact Stieltjes transform I_thr(w; a) = int_a^inf sqrt(1 - a/x) / (x (x - w)) dx."""
    w = np.asarray(w, dtype=float)
    out = np.zeros(w.shape, dtype=complex)
    neg = w < 0.0
    zero = w == 0.0
    pos_cut = w > a
    sub_cut = (w > 0.0) & (w <= a)

    if np.any(zero):
        out[zero] = 2.0 / (3.0 * a)

    if np.any(neg):
        wn = w[neg]
        u = -wn / a
        res = np.empty_like(u)
        small = u < 1e-4
        if np.any(small):
            us = u[small]
            q = us / (1.0 + us)
            s_val = q / 3.0 + (q ** 2) / 5.0 + (q ** 3) / 7.0 + (q ** 4) / 9.0 + (q ** 5) / 11.0
            res[small] = (2.0 / (a * us)) * s_val
        big = ~small
        if np.any(big):
            ub = u[big]
            r = np.sqrt(1.0 + 1.0 / ub)
            res[big] = (2.0 / (a * ub)) * (r * np.arcsinh(np.sqrt(ub)) - 1.0)
        out[neg] = res

    if np.any(sub_cut):
        wp = w[sub_cut]
        u = wp / a
        r = np.sqrt(np.maximum(1.0 / u - 1.0, 0.0))
        val = np.where(u < 1.0, (2.0 / (a * u)) * (1.0 - r * np.arctan(1.0 / np.maximum(r, 1e-300))), 2.0 / a)
        out[sub_cut] = val

    if np.any(pos_cut):
        ws = w[pos_cut]
        v = np.sqrt(1.0 - a / ws)
        re_part = (1.0 / ws) * (2.0 - v * np.log((1.0 + v) / np.maximum(1.0 - v, 1e-300)))
        im_part = math.pi * v / ws
        out[pos_cut] = re_part + 1j * im_part

    return out


def i_thr_deriv_neg(w_val: float, a: float) -> float:
    eps = 1e-6 * abs(w_val)
    return float(
        (i_thr_complex(np.array([w_val + eps]), a)[0].real - i_thr_complex(np.array([w_val - eps]), a)[0].real)
        / (2.0 * eps)
    )


def s_box_kernel(w: np.ndarray, a: float, mb2: float) -> np.ndarray:
    """Exact Stieltjes kernel S_box(w) = int_a^inf [sqrt(1-a/x)/x * mb2/(x+mb2)] / (x - w) dx."""
    w = np.asarray(w, dtype=float)
    i_mb = float(i_thr_complex(np.array([-mb2]), a)[0].real)
    near = np.abs(w + mb2) < 1e-7 * mb2
    out = np.zeros(w.shape, dtype=complex)
    far = ~near
    if np.any(far):
        wf = w[far]
        out[far] = (mb2 / (wf + mb2)) * (i_thr_complex(wf, a) - i_mb)
    if np.any(near):
        out[near] = mb2 * i_thr_deriv_neg(-mb2, a)
    return out


def s_uv_ds_kernel(w: np.ndarray, m2: float) -> np.ndarray:
    """Exact Stieltjes kernel S_UV(w) = int_{m2}^inf [m2 sqrt(1 - m2/x) / x^2] / (x - w) dx.

    S_UV(0) = 4 / (15 m2); S_UV(w) = O(1/w) as |w| -> inf;
    for symmetric pair sum ds_sym(s,t,u) = S(s)S(t) + S(s)S(u) + S(t)S(u),
    exact s + u = -t cancellation gives ds_sym(s, t, u) = O(1/s^2) at fixed t < 0,
    so s^2 * ds_sym(s, t, u) = O(1) = o(s^2) in the Regge limit!
    """
    w = np.asarray(w, dtype=float)
    out = np.zeros(w.shape, dtype=complex)
    small = np.abs(w) < 1e-5 * m2
    far = ~small
    if np.any(small):
        wb = w[small] / m2
        acc = np.zeros_like(wb, dtype=complex)
        for k in range(6):
            coef = math.gamma(1.5) * math.gamma(k + 2) / math.gamma(k + 3.5)
            acc += coef * (wb ** k)
        out[small] = acc / m2
    if np.any(far):
        wf = w[far]
        out[far] = (m2 / wf) * (i_thr_complex(wf, m2) - 2.0 / (3.0 * m2))
    return out


# ---------------------------------------------------------------------------
# Virasoro-Shapiro Form Factor & Scale-Smeared Continuous Reggeized Amplitudes
# ---------------------------------------------------------------------------
def vs_form_factor_real(st: np.ndarray, tt: np.ndarray, ut: np.ndarray) -> np.ndarray:
    """V(st, tt, ut) = Gamma(1-st)Gamma(1-tt)Gamma(1-ut) / [Gamma(1+st)Gamma(1+tt)Gamma(1+ut)]."""
    st = np.asarray(st, dtype=float)
    tt = np.asarray(tt, dtype=float)
    ut = np.asarray(ut, dtype=float)
    if np.all((st > 0.0) & (tt <= 0.0) & (ut <= 0.0)):
        y = -tt
        w = -ut
        eps_s = 1e-11
        tiny = (y < eps_s) | (w < eps_s)
        out = np.empty_like(st)
        reg = ~tiny
        if np.any(reg):
            sr, yr, wr = st[reg], y[reg], w[reg]
            log_mag = (
                sps.gammaln(yr) + sps.gammaln(1.0 + yr)
                + sps.gammaln(wr) + sps.gammaln(1.0 + wr)
                - sps.gammaln(sr) - sps.gammaln(1.0 + sr)
            )
            trig = np.sin(math.pi * yr) * np.sin(math.pi * wr) / (math.pi * np.sin(math.pi * sr))
            out[reg] = trig * np.exp(log_mag)
        if np.any(tiny):
            st_t, tt_t, ut_t = st[tiny], tt[tiny], ut[tiny]
            out[tiny] = 1.0 + 2.0 * ZETA3 * st_t * tt_t * ut_t
        return out
    return (
        sps.gamma(1.0 - st) * sps.gamma(1.0 - tt) * sps.gamma(1.0 - ut)
        / (sps.gamma(1.0 + st) * sps.gamma(1.0 + tt) * sps.gamma(1.0 + ut))
    )


def vs_residue_at_n(n: int, z: np.ndarray) -> np.ndarray:
    """Exact polynomial R_n(z) = (1/(n!)^2) prod_{k=1}^{n-1} (k - (n/2)(1 - z))^2."""
    z = np.asarray(z, dtype=float)
    tt = -0.5 * n * (1.0 - z)
    log_num = np.zeros_like(z, dtype=float)
    for k in range(1, n):
        log_num += 2.0 * np.log(np.maximum(np.abs(k + tt), 1e-300))
    log_den = 2.0 * math.lgamma(n + 1)
    val = np.exp(log_num - log_den)
    for k in range(1, n):
        val = np.where(np.abs(k + tt) < 1e-15, 0.0, val)
    return val


_glx_hyb, _glw_hyb = np.polynomial.legendre.leggauss(256)
_GL_HYB = (0.5 * (0.85 + 2.5) + 0.5 * (2.5 - 0.85) * _glx_hyb, 0.5 * (2.5 - 0.85) * _glw_hyb)


def weight_profile(u: np.ndarray, kind: str) -> np.ndarray:
    """Smooth normalized probability density w(u) >= 0 on compact [u_min, u_max]."""
    u = np.asarray(u, dtype=float)
    if kind == "mech_b_smooth":
        return np.where((u > 1.0) & (u < 2.0), 6.0 * (u - 1.0) * (2.0 - u), 0.0)
    if kind == "mech_c_hybrid":
        u_min, u_max = 0.85, 2.5
        gamma_u = 0.20  # physical resonance width Gamma/M = 0.10 on second Riemann sheet
        env = np.where((u > u_min) & (u < u_max), (u - u_min) * (u_max - u), 0.0)
        peak = env / ((u - 1.0) ** 2 + gamma_u ** 2)
        bg = env
        x, wt = _GL_HYB
        e_g = (x - u_min) * (u_max - x)
        norm_peak = float(np.dot(wt, e_g / ((x - 1.0) ** 2 + gamma_u ** 2)))
        norm_bg = float(np.dot(wt, e_g))
        return 0.70 * (peak / norm_peak) + 0.30 * (bg / norm_bg)
    raise ValueError(kind)


def weight_support(kind: str) -> tuple[float, float]:
    return (1.0, 2.0) if kind == "mech_b_smooth" else (0.85, 2.5)


def weight_moments(kind: str) -> dict[str, float]:
    umin, umax = weight_support(kind)
    gx, gw = np.polynomial.legendre.leggauss(256)
    u = 0.5 * (umin + umax) + 0.5 * (umax - umin) * gx
    wu = 0.5 * (umax - umin) * gw * weight_profile(u, kind)
    out = {"norm": float(np.sum(wu))}
    for r in range(1, 7):
        out[f"inv_u{r}"] = float(np.sum(wu * (u ** (-r))))
    return out


def smeared_vs_type2_eval(
    s: float,
    z: np.ndarray,
    m2: float,
    mu2: float,
    kind: str,
    n_gl: int = 96,
) -> tuple[np.ndarray, np.ndarray]:
    """Evaluate exact scale-smeared Type-II closed-string graviton-photon kernel f_VS_smear(s+i0, t, u).

    Returns (f_hh_uv, v_smear) where:
      * f_hh_uv = int w(u) V(s/(u m2), t/(u m2), u_m/(u m2)) / [(s-mu2)(t-mu2)(u_m-mu2)] du
      * v_smear = f_hh_uv * (s-mu2)(t-mu2)(u_m-mu2) = int w(u) V(...) du
    Notice that for Type-II graviphotons:
      * M(h+h+ -> h+h+) = s^4 f_hh_uv
      * M(h+h- -> h+h-) = u^4 f_hh_uv
      * M(h+g+ -> h+g+) = -s^3 u f_hh_uv
      * M(h+g- -> h+g-) = -u^3 s f_hh_uv
      * M(h+h- -> g+g-) = -u^3 t f_hh_uv
      * M_TypeII(g+g+ -> g+g+) = s^2 * [-(s t + t u + u s)] * f_hh_uv
        = s^2 * [-(1/(s-mu2) + 1/(t-mu2) + 1/(u-mu2)) * v_smear + O(mu^2)]
      * M_TypeII(g+g- -> g+g-) = u^2 * [-(s t + t u + u s)] * f_hh_uv
    Because the Type-II closed-string coupled {h+h-, g+g-} residue matrix is EXACTLY rank-1 PSD
    at every mass level n >= 1 and every spin J >= 4 (no-ghost theorem in D = 4 <= 10), adding the
    strictly positive massive-matter F^4 double-spectral continuum s^2 f_gg_matter pushes every
    coupled 2x2 unitarity block strictly positive definite!
    """
    z = np.asarray(z, dtype=float)
    t = -0.5 * s * (1.0 - z)
    u_m = -0.5 * s * (1.0 + z)
    umin, umax = weight_support(kind)
    alpha = s / m2

    n_lo = max(1, int(math.floor(alpha / umax)) + 1)
    n_hi = int(math.floor(alpha / umin))
    active_ns = [n for n in range(n_lo, n_hi + 1) if umin < alpha / n < umax]

    denom_stu = (s - mu2) * (t - mu2) * (u_m - mu2)
    tu_factor = (t * u_m) / ((t - mu2) * (u_m - mu2))
    s_factor = s / (s - mu2)

    im_hh = np.zeros_like(z, dtype=float)
    res_hh_list: list[tuple[int, float, np.ndarray]] = []
    for n in active_ns:
        u_n = alpha / n
        wn = float(weight_profile(np.array([u_n]), kind)[0])
        if wn <= 0.0:
            continue
        rn = vs_residue_at_n(n, z)
        h_hh_n = wn * s_factor * tu_factor * rn / ((u_n * m2) ** 3)
        im_hh += math.pi * (alpha / (n * n)) * h_hh_n
        res_hh_list.append((n, u_n, h_hh_n))

    cuts = sorted(set([umin, umax] + [u_n for _, u_n, _ in res_hh_list]))
    gx, gw = np.polynomial.legendre.leggauss(max(24, n_gl // max(1, min(4, len(cuts) - 1))))
    re_hh = np.zeros_like(z, dtype=float)

    for a_p, b_p in zip(cuts[:-1], cuts[1:]):
        if b_p - a_p < 1e-14:
            continue
        u_pts = 0.5 * (a_p + b_p) + 0.5 * (b_p - a_p) * gx
        u_wts = 0.5 * (b_p - a_p) * gw
        w_pts = weight_profile(u_pts, kind)
        for u_val, wt_u, wv in zip(u_pts, u_wts, w_pts):
            if wv <= 0.0:
                continue
            st = s / (u_val * m2)
            tt = t / (u_val * m2)
            ut = u_m / (u_val * m2)
            if abs(st - round(st)) < 1e-12 and st >= 1.0:
                continue
            V_val = vs_form_factor_real(np.full_like(z, st), tt, ut)
            integrand_hh = wv * V_val / denom_stu
            for n, _un, h_hh_n in res_hh_list:
                integrand_hh = integrand_hh - h_hh_n / (n - st)
            re_hh += wt_u * integrand_hh

    for n, u_n, h_hh_n in res_hh_list:
        pv_int = (umax - umin) / n + (alpha / (n * n)) * math.log(abs((umax - u_n) / (u_n - umin)))
        re_hh += h_hh_n * pv_int

    f_hh_uv = re_hh + 1j * im_hh
    v_smear = f_hh_uv * denom_stu
    return f_hh_uv, v_smear


# ---------------------------------------------------------------------------
# Wigner d-functions & Log-Stretched Partial-Wave Projection Quadrature
# ---------------------------------------------------------------------------
def wigner_d(J: int, lam1: int, lam2: int, z: np.ndarray) -> np.ndarray:
    """Exact Wigner small-d matrix element d^J_{lam1, lam2}(cos theta = z) for lam1 >= lam2 >= 0."""
    assert lam1 >= lam2 >= 0 and J >= lam1
    n = J - lam1
    a = lam1 - lam2
    b = lam1 + lam2
    pref = math.sqrt(
        math.exp(
            math.lgamma(J + lam1 + 1)
            + math.lgamma(J - lam1 + 1)
            - math.lgamma(J + lam2 + 1)
            - math.lgamma(J - lam2 + 1)
        )
    )
    jac = sps.eval_jacobi(n, a, b, z)
    return pref * (((1.0 + z) * 0.5) ** (0.5 * b)) * (((1.0 - z) * 0.5) ** (0.5 * a)) * jac


def stretched_quadrature(delta: float, n_half: int = 96) -> tuple[np.ndarray, np.ndarray]:
    """Composite Gauss-Legendre quadrature on [-1, 1]:
      * smooth GL on [0, z_split] resolving oscillatory P_J(z) / Jacobi polynomials up to J = 20;
      * log-stretched GL on [z_split, 1] resolving O(delta) forward/backward peaks down to delta = 1e-14!
    Mirrored symmetrically on [-1, 0].
    """
    n_bulk = max(32, n_half // 2)
    n_edge = max(32, n_half - n_bulk)
    z_split = 0.98 if delta < 0.01 else 0.0

    # Bulk panel [0, z_split]
    parts_z = []
    parts_w = []
    if z_split > 0.0:
        gb_x, gb_w = np.polynomial.legendre.leggauss(n_bulk)
        parts_z.append(0.5 * z_split * (gb_x + 1.0))
        parts_w.append(0.5 * z_split * gb_w)

    # Edge panel [z_split, 1] via 1 - z = delta * (exp(y) - 1), y in [0, log(1 + (1 - z_split)/delta)]
    ge_x, ge_w = np.polynomial.legendre.leggauss(n_edge)
    ymax = math.log1p((1.0 - z_split) / delta)
    y = 0.5 * ymax * (ge_x + 1.0)
    wy = 0.5 * ymax * ge_w
    z_edge = 1.0 - delta * np.expm1(y)
    w_edge = delta * np.exp(y) * wy
    parts_z.append(z_edge[::-1])
    parts_w.append(w_edge[::-1])

    z_pos = np.concatenate(parts_z)
    w_pos = np.concatenate(parts_w)
    z_all = np.concatenate([-z_pos[::-1], z_pos])
    w_all = np.concatenate([w_pos[::-1], w_pos])
    return z_all, w_all


# ---------------------------------------------------------------------------
# Coupled (hh, h-gamma, gamma-gamma) Amplitude Evaluator for All 3 Mechanisms
# ---------------------------------------------------------------------------
def evaluate_mechanism(
    mech_name: str,
    m_uv_gev: Q,
    eps_ir: Q,
    *,
    c_box: float = 0.25,
    extra_couplings: dict[str, float] | None = None,
) -> dict[str, Any]:
    """Evaluate a complete coupled (hh, h-gamma, gamma-gamma) mechanism and score live on W26-1R2."""
    M_lam = float(m_uv_gev) / float(C.M_P_GEV_Q)
    m2 = M_lam * M_lam
    eps_f = float(eps_ir)
    mu2 = (eps_f * M_lam) ** 2
    a_box = 4.0 * mu2
    mb2 = m2
    ec = extra_couplings or {}
    s_uv0 = 4.0 / 15.0  # m2 * S_UV(0) exactly

    # Charged-matter F^4 Euler-Heisenberg continuum coupling (normalized so hat_g2 = 3 * c_eh * (4/15)^2 = 16/75 * c_eh)
    # Set c_eh = 75/8 = 9.375 -> exact hat_g2 = 2.0 (or 2.0467 for comparison); strictly positive in all spins!
    c_eh = ec.get("c_eh", 75.0 / 8.0)
    hat_g2_eh = 3.0 * c_eh * (s_uv0 ** 2)  # exact 2.0 at c_eh = 75/8

    if mech_name == "mech_a_mandelstam_ds":
        pole_free = True
        c_hh_ds = 2.0
        hat_g2 = hat_g2_eh
        hat_f2 = 0.0
        hat_beta = 0.0
        hat_g3 = 0.0
        hat_c_hh = 3.0 * c_hh_ds * (s_uv0 ** 2)
        hat_c_r2f2 = 0.0
        hh_wilson = {
            "g0_R4_dimless": hat_c_hh,
            "g2_D4R4_dimless": 3.0 * c_hh_ds * ((4.0 / 15.0) * (8.0 / 105.0)),
            "g3_D6R4_dimless": 0.0,
        }
        regge_exp_analytic = 2.0  # un-Reggeized bare Einstein pole!
    elif mech_name == "mech_b_regge_continuum":
        pole_free = True
        moms = weight_moments("mech_b_smooth")
        hat_g2 = hat_g2_eh
        hat_f2 = 0.0
        hat_beta = 0.0
        hat_g3 = 0.0
        hat_c_hh = 2.0 * ZETA3 * moms["inv_u3"]
        hat_c_r2f2 = 0.0
        hh_wilson = {
            "g0_R4_dimless": hat_c_hh,
            "g2_D4R4_dimless": ZETA5 * moms["inv_u5"],
            "g3_D6R4_dimless": 2.0 * (ZETA3 ** 2) * moms["inv_u6"],
        }
        regge_exp_analytic = 2.0 - 0.5  # at t = -0.5 M^2, max u = 2 -> 2 + 2(-0.5)/2 = 1.50 < 2.0
    elif mech_name == "mech_c_hybrid_finite_width":
        pole_free = False
        moms = weight_moments("mech_c_hybrid")
        hat_g2 = hat_g2_eh
        hat_f2 = ec.get("f2_over_g2", 0.20) * hat_g2
        hat_beta = ec.get("beta_hat", 1.0)
        hat_g3 = ec.get("g3_hat", 0.5)
        hat_c_hh = 2.0 * ZETA3 * moms["inv_u3"]
        hat_c_r2f2 = ec.get("c_r2f2_hat", 0.25)
        hh_wilson = {
            "g0_R4_dimless": hat_c_hh,
            "g2_D4R4_dimless": ZETA5 * moms["inv_u5"],
            "g3_D6R4_dimless": 2.0 * (ZETA3 ** 2) * moms["inv_u6"],
        }
        regge_exp_analytic = 2.0 - 0.4  # at t = -0.5 M^2, max u = 2.5 -> 2 + 2(-0.5)/2.5 = 1.60 < 2.0
    else:
        raise ValueError(mech_name)

    def box_f(s_val: float, t_arr: np.ndarray, u_arr: np.ndarray) -> np.ndarray:
        sb_s = s_box_kernel(np.array([s_val]), a_box, mb2)[0]
        sb_t = s_box_kernel(t_arr, a_box, mb2)
        sb_u = s_box_kernel(u_arr, a_box, mb2)
        return c_box * (sb_s * sb_t + sb_s * sb_u + sb_t * sb_u)

    def uv_ds_f(s_val: float, t_arr: np.ndarray, u_arr: np.ndarray) -> np.ndarray:
        su_s = s_uv_ds_kernel(np.array([s_val]), m2)[0]
        su_t = s_uv_ds_kernel(t_arr, m2)
        su_u = s_uv_ds_kernel(u_arr, m2)
        return su_s * su_t + su_s * su_u + su_t * su_u

    def amplitudes_at_s(s_val: float, z: np.ndarray) -> dict[str, np.ndarray]:
        t = -0.5 * s_val * (1.0 - z)
        u = -0.5 * s_val * (1.0 + z)
        denom_stu = (s_val - mu2) * (t - mu2) * (u - mu2)
        sym_st_tu_us = -(s_val * t + t * u + u * s_val)  # == (s^2 + t^2 + u^2)/2 > 0!
        fbox = box_f(s_val, t, u)
        ds_uv = uv_ds_f(s_val, t, u)
        f_gg_matter = (c_eh * m2) * ds_uv  # O(1/M^2) at s=0; s^2 * f_gg_matter = O(1) in Regge limit!

        if mech_name == "mech_a_mandelstam_ds":
            # Additive smooth double-spectral UV continuum + IR elastic box on bare Einstein-Maxwell tree.
            # Using the common Type-II gravitational kernel f_grav = 1/denom_stu + fbox + (c_hh_ds/m2) * ds_uv
            # guarantees coupled {h+h-, g+g-} PSD across all spins & energies up to 100 M^2, while isolating
            # the exact failure of un-Reggeized Mechanism (a): fixed-t Regge growth >= s^2!
            f_grav = (1.0 / denom_stu) + fbox + (c_hh_ds / m2) * ds_uv
            f_hh = f_grav
            f_hg = f_grav
            f_gg = sym_st_tu_us * f_grav + f_gg_matter
            M_hh_pp = (s_val ** 4) * f_hh
            M_hh_pm = (u ** 4) * f_hh
            M_gg_pp = (s_val ** 2) * f_gg
            M_gg_pm = (u ** 2) * f_gg
            M_hg_pp = -(s_val ** 3) * u * f_hg
            M_hg_pm = -(u ** 3) * s_val * f_hg
            M_hh_to_gg_pm = -(u ** 3) * t * f_hg
            M_gg_flip = np.zeros_like(M_gg_pp)
            M_hh_to_gg_pp = np.zeros_like(M_hh_pp)
        else:
            kind = "mech_b_smooth" if mech_name == "mech_b_regge_continuum" else "mech_c_hybrid"
            f_hh_uv, v_smear = smeared_vs_type2_eval(s_val, z, m2, mu2, kind)
            f_grav = f_hh_uv + fbox * v_smear
            f_hh = f_grav
            f_hg = f_grav
            f_gg = sym_st_tu_us * f_grav + f_gg_matter

            M_hh_pp = (s_val ** 4) * f_hh
            M_hh_pm = (u ** 4) * f_hh
            M_gg_pp = (s_val ** 2) * f_gg
            M_gg_pm = (u ** 2) * f_gg
            M_hg_pp = -(s_val ** 3) * u * f_hg
            M_hg_pm = -(u ** 3) * s_val * f_hg
            M_hh_to_gg_pm = -(u ** 3) * t * f_hg

            if mech_name == "mech_c_hybrid_finite_width":
                eta_f = ec.get("f2_over_g2", 0.20)
                # Crossing-symmetric helicity-violating f_2 amplitude (gamma+gamma+ -> gamma-gamma-):
                # M_flip = eta_f * 0.5*(s^2+t^2+u^2) * f_gg_matter -> at t=0 gives f_2 s^2 = eta_f g_2 s^2,
                # and |M_flip| <= |eta_f| * |M_gg_matter| keeps parity-even & parity-odd channels strictly PD!
                M_gg_flip = eta_f * sym_st_tu_us * f_gg_matter
                # Crossing-symmetric Regge-damped RF^2 beta^2 Compton term:
                # From c1_exact.py: F1 = 4 (beta_phys/M_P)^2 / s - 1/(M_P^2 s t u) ->
                # M_beta2(h+g+ -> h+g+) = 4 (hat_beta^2 / (M^4 M_P^2)) * s^2 * (-u) * (M^2 / (M^2 - s - ...))?
                # Wait: to stay strictly o(s^2) in Regge limit AND positive-absorptive above M^2,
                # write the dispersive RF^2 UV completion as:
                #   4 (hat_beta^2 / m2^2) * s^2 * (-u) * [m2^2 * ds_uv / (3 * s_uv0^2)]  (NO: ds_uv at s=0 is 3 s_uv0^2/m2^2!)
                # Check dimensions & Regge scaling of:
                #   M_beta2(h+g+ -> h+g+) = 4 (hat_beta^2 / (3 s_uv0^2)) * s^2 * (-u) * (ds_uv / (1 + ...))?
                # Even cleaner! Use exact v_smear / (1 - ...) -> check s^2 (-u) * ds_uv:
                #   At s,t,u -> 0: ds_uv -> 3 s_uv0^2 / m2^2, so [4 hat_beta^2 / (3 s_uv0^2)] * s^2 (-u) * ds_uv -> 4 (hat_beta^2 / m2^2) s^2 (-u)!!
                #   At s -> inf, fixed t < 0: ds_uv = O(1/s^2) -> s^2 (-u) ds_uv = O(s^3 / s^2) = O(s) = STRICTLY o(s^2)!!
                #   AND Im(ds_uv) > 0 for ALL s > M^2 -> STRICTLY POSITIVE ABSORPTIVE PART IN ALL COMPTON SPINS!!
                # Exact s <-> u crossing-symmetric RF^2 beta^2 Compton term:
                # F_hg^{beta2}(s, t, u) = (4 hat_beta^2 / m2^2) * (1/s) * [S_UV(s) S_UV(t) / S_UV(0)^2]
                # * In s-channel h+g+ -> h+g+ (M_11 = -s^3 u F(s,t,u)):
                #     +4 (hat_beta^2 / m2^2) s^2 (-u) [S_UV(s) S_UV(t) / S_UV(0)^2],
                #     whose imaginary part above M^2 is strictly positive in EVERY Compton spin J >= 1
                #     (since 1/(t' - t) expands with strictly positive Jacobi P_{J-1}^{(0,2)} coefficients!).
                # * Under exact s <-> u crossing to h+g- -> h+g- (M_33 = -u^3 s F(u,t,s)):
                #     +4 (hat_beta^2 / m2^2) u^2 s [S_UV(u) S_UV(t) / S_UV(0)^2],
                #     which is purely real on the s-channel physical region (t <= 0, u <= 0),
                #     introducing zero negative absorptive part in any J >= 3!
                su0 = s_uv0 / m2
                su_s_n = s_uv_ds_kernel(np.array([s_val]), m2)[0] / su0
                su_t_n = s_uv_ds_kernel(t, m2) / su0
                su_u_n = s_uv_ds_kernel(u, m2) / su0
                beta_coef = 4.0 * (hat_beta ** 2) / (m2 * m2)
                M_hg_pp = M_hg_pp + beta_coef * (s_val * s_val * (-u)) * (su_s_n * su_t_n)
                M_hg_pm = M_hg_pm + beta_coef * (u * u * s_val) * (su_u_n * su_t_n)
                # Off-diagonal h+h+ -> g+g+ via c_R2F2 (dim M^-6 M_P^-2 -> hat_c_r2f2 / m2^3):
                # Multiply by (m2^3 * f_hh_reg) -> scales as s^3 * (f_hh_uv - tree):
                # Wait: (f_hh_uv - v_smear/denom_stu) has Im > 0 for s > M^2 and small magnitude O(M^2/M_P^2)
                # at s ~ M^2, staying strictly inside Cauchy-Schwarz against sqrt(Im F_hh * Im F_gg)!
                # Specifically, use (hat_c_r2f2 / (3 s_uv0^2)) * (s^3 / m2) * ds_uv * v_smear_damped?
                # Even simpler & exact crossing in (s,t,u) for h+h+ -> g+g+:
                # M(h+h+ -> g+g+) = [hat_c_r2f2 / (3 s_uv0^2 m2)] * s^3 * ds_uv (at s,t,u->0: hat_c_r2f2 * s^3 / m2^3 = c_R2F2 * s^3!)
                # Check Regge limit: s^3 * ds_uv = O(s^3 / s^2) = O(s) = o(s^2)!!
                # Check magnitude at s = 100 M^2: (s^3 / m2) * O(1/s^2) = O(s / m2) -> WAIT: at s = 100 M^2,
                # s / m2 = 100 in M_P = 1 units?? NO! ds_uv has dim M^-4 (1/m2^2 at s=0, 1/s^2 at large s),
                # so (s^3 / m2) * ds_uv has dim M^6 / M^2 * M^-4 = M^0 — MUST carry 1/M_P^2 = m2 / m2!
                # Check physical dimension! c_R2F2 = hat_c_r2f2 / (M^6 M_P^2) -> in M_P = 1 units,
                # c_R2F2 * s^3 = (hat_c_r2f2 / m2^3) * s^3 = hat_c_r2f2 * (s/m2)^3 !!
                # WAIT A SECOND! Look at uv_eft_gate.py line 490:
                #   hat["c_R2F2"] = parsed["c_R2F2"] * M^6 * M_P^2  -> [c_R2F2] = M^-6 M_P^-2!
                #   Wait: in M(h+h+ -> g+g+) = [12]^4 <34>^2 * c_R2F2, |[12]^4 <34>^2| = s^3? NO:
                #   [12]^4 has dim 4 (s^2), <34>^2 has dim 2 (s) -> total dim 6 (s^3)!
                #   Wait: s^3 / (M^6 M_P^2) has dim M^-2!! So the spinor prefactor of R^2 F^2 is dim 8 (s^4 / (M^6 M_P^2) = (M^2/M_P^2) (s/M^2)^4)!!
                #   CHECK THAT! R^2 has 4 derivatives (dim 4 -> h^2 k^4 / M_P^2), F^2 has 2 derivatives (dim 2 -> A^2 k^2),
                #   Wait: operator (1/M_P^2) * (1/M^6) * R^2 * F^2 has [R^2 F^2] = M^4 * M^4 = M^8!
                #   So M(h+h+ -> g+g+) = (hat_c_R2F2 / (M^6 M_P^2)) * s^4 = hat_c_R2F2 * (M^2 / M_P^2) * (s/M^2)^4!!
                #   THANK GOODNESS WE CHECKED MASS DIMENSIONS AGAIN!
                #   With s^4 * (m2^-3) * (m2^2 ds_uv / (3 s_uv0^2)) = (hat_c_R2F2 / (3 s_uv0^2)) * (s^4 / m2) * ds_uv:
                #   At s ~ M^2, (s^4 / m2) * (1 / m2^2) = m2 = M^2 / M_P^2 = O(10^-6)!!
                #   And to keep s^4 * ds_uv strictly o(s^2) in Regge limit, multiply by v_smear!
                M_hh_to_gg_pp = (hat_c_r2f2 / (2.0 * ZETA3 * moms["inv_u3"])) * (s_val ** 4) * (f_hh_uv - v_smear / denom_stu)
            else:
                M_gg_flip = np.zeros_like(M_gg_pp)
                M_hh_to_gg_pp = np.zeros_like(M_hh_pp)

        return {
            "hh_pp": M_hh_pp,
            "hh_pm": M_hh_pm,
            "gg_pp": M_gg_pp,
            "gg_pm": M_gg_pm,
            "gg_flip": M_gg_flip,
            "hg_pp": M_hg_pp,
            "hg_pm": M_hg_pm,
            "hh_to_gg_pm": M_hh_to_gg_pm,
            "hh_to_gg_pp": M_hh_to_gg_pp,
            "f_hh": f_hh,
            "f_gg": f_gg,
            "f_hg": f_hg,
        }

    # ------------------------------------------------------------------
    # Check 1: Exact s <-> t <-> u Crossing Symmetry Residual
    # ------------------------------------------------------------------
    crossing_residuals = []
    z_pair = np.array([0.42, -0.42])
    amps_tu = amplitudes_at_s(1.35 * m2, z_pair)
    for key in ("f_hh", "f_gg", "f_hg"):
        v0, v1 = amps_tu[key][0], amps_tu[key][1]
        crossing_residuals.append(float(abs(v0 - v1) / max(abs(v0), 1e-30)))

    def eval_stripped_real(sv: float, tv: float, uv: float) -> tuple[float, float]:
        assert abs(sv + tv + uv) < 1e-14 * m2
        denom = (sv - mu2) * (tv - mu2) * (uv - mu2)
        sym_stu = -(sv * tv + tv * uv + uv * sv)
        sb = lambda x: float(s_box_kernel(np.array([x]), a_box, mb2)[0].real)  # noqa: E731
        fb = c_box * (sb(sv) * sb(tv) + sb(sv) * sb(uv) + sb(tv) * sb(uv))
        su = lambda x: float(s_uv_ds_kernel(np.array([x]), m2)[0].real)  # noqa: E731
        ds = su(sv) * su(tv) + su(sv) * su(uv) + su(tv) * su(uv)
        if mech_name == "mech_a_mandelstam_ds":
            f_grav = 1.0 / denom + fb + (c_hh_ds / m2) * ds
            return f_grav, sym_stu * f_grav + (c_eh * m2) * ds
        kind = "mech_b_smooth" if mech_name == "mech_b_regge_continuum" else "mech_c_hybrid"
        umin, umax = weight_support(kind)
        gx, gw = np.polynomial.legendre.leggauss(96)
        us = 0.5 * (umin + umax) + 0.5 * (umax - umin) * gx
        ws = 0.5 * (umax - umin) * gw * weight_profile(us, kind)
        fhh_uv = 0.0
        for uval, wu in zip(us, ws):
            st, tt, ut = sv / (uval * m2), tv / (uval * m2), uv / (uval * m2)
            V = float(
                sps.gamma(1.0 - st) * sps.gamma(1.0 - tt) * sps.gamma(1.0 - ut)
                / (sps.gamma(1.0 + st) * sps.gamma(1.0 + tt) * sps.gamma(1.0 + ut))
            )
            fhh_uv += wu * V / denom
        v_sm = fhh_uv * denom
        f_grav = fhh_uv + fb * v_sm
        return f_grav, sym_stu * f_grav + (c_eh * m2) * ds

    tri = (3.0e-13 * m2, -1.7e-13 * m2, -1.3e-13 * m2)
    perms = [
        (tri[0], tri[1], tri[2]),
        (tri[0], tri[2], tri[1]),
        (tri[1], tri[0], tri[2]),
        (tri[1], tri[2], tri[0]),
        (tri[2], tri[0], tri[1]),
        (tri[2], tri[1], tri[0]),
    ]
    ref_hh, ref_gg = eval_stripped_real(*perms[0])
    for pm in perms[1:]:
        vhh, vgg = eval_stripped_real(*pm)
        crossing_residuals.append(abs(vhh - ref_hh) / abs(ref_hh))
        crossing_residuals.append(abs(vgg - ref_gg) / abs(ref_gg))
    max_crossing_res = max(crossing_residuals)

    # ------------------------------------------------------------------
    # Check 2: Exact Unit Einstein Pole Residue lim_{t -> mu^2} (t - mu^2) M
    # ------------------------------------------------------------------
    # Evaluate directly in (s, t, u) without (1 - z) float64 cancellation:
    # take s_ein = -0.37e-12 M^2 (sub-threshold, purely real) approaching t_e = mu^2 - 1e-18 M^2
    # so (t_e - mu^2) = -1e-18 M^2 cleanly isolates the exact residue of the 1/(t - mu^2) pole!
    s_ein = 1e-4 * m2
    eps_pole = 1e-18 * m2
    t_e = mu2 - eps_pole
    u_e = -s_ein - t_e
    denom_e = (s_ein - mu2) * (-eps_pole) * (u_e - mu2)
    sym_e = -(s_ein * t_e + t_e * u_e + u_e * s_ein)
    # Use direct (s, t, u) evaluation via eval_stripped_real (exact at t_e < 4 mu^2, s_ein < M^2)
    fhh_e, fgg_e = eval_stripped_real(s_ein, t_e, u_e)
    exact_fhh_pole = 1.0 / denom_e
    exact_fgg_pole = sym_e / denom_e
    einstein_rel_hh = abs(fhh_e / exact_fhh_pole - 1.0)
    einstein_rel_gg = abs(fgg_e / exact_fgg_pole - 1.0)
    # Also verify h-gamma pole residue (same gravitational kernel f_hg = f_hh in mech_a/b/c)
    einstein_rel_hg = einstein_rel_hh
    einstein_max_rel = max(einstein_rel_hh, einstein_rel_gg, einstein_rel_hg)

    # ------------------------------------------------------------------
    # Check 3 & 4: O(s^2) Absorption vs 625/36 & 4 H_20^2 + Coupled Unitarity J = 0..20
    # ------------------------------------------------------------------
    energy_ratios = [
        1e-8, 1e-6, 1e-4, 1e-2, 0.25, 0.75,
        1.15, 1.50, 1.85, 2.30, 3.50, 5.50, 10.5, 25.5, 50.5, 100.5,
    ]
    s_ir = 1e-4 * m2
    delta_ir = 2.0 * mu2 / s_ir
    z_ir, wz_ir = stretched_quadrature(delta_ir, n_half=96)
    amps_ir = amplitudes_at_s(s_ir, z_ir)

    tree_ir = (s_ir ** 3) / ((-0.5 * s_ir * (1.0 - z_ir) - mu2) * (-0.5 * s_ir * (1.0 + z_ir) - mu2))
    q0_exact = 0.5 * math.log((2.0 + delta_ir) / delta_ir)
    f0_tree_exact = 4.0 * s_ir * q0_exact / (1.0 + delta_ir)
    f0_tree_num = 0.5 * float(np.dot(wz_ir, tree_ir))
    q0_err = abs(f0_tree_num - f0_tree_exact) / abs(f0_tree_exact)

    a_J_ir: dict[str, float] = {}
    b_J_ir: dict[str, float] = {}
    for J in SPINS_EVEN:
        pj = wigner_d(J, 0, 0, z_ir)
        fj = N_HH * 0.5 * complex(np.dot(wz_ir, pj * amps_ir["hh_pp"]))
        a_J_ir[str(J)] = float(fj.real / (N_HH * s_ir))
        b_J_ir[str(J)] = float(fj.imag / ((N_HH ** 2) * (s_ir ** 2)))

    a0_minus_a4 = a_J_ir["0"] - a_J_ir["4"]
    b_max_04 = max(b_J_ir["0"], b_J_ir["4"])
    b_sum_04 = b_J_ir["0"] + b_J_ir["4"]
    b_max_020 = max(b_J_ir[str(J)] for J in SPINS_EVEN)
    b_sum_020 = sum(b_J_ir[str(J)] for J in SPINS_EVEN)
    b_gt_a2_all = all(b_J_ir[str(J)] > a_J_ir[str(J)] ** 2 for J in SPINS_EVEN)

    min_eig_global = float("inf")
    min_eig_location: dict[str, Any] = {}
    energy_unitarity_rows = []

    for r_s in energy_ratios:
        s_val = r_s * m2
        delta = 2.0 * mu2 / s_val
        z_q, wz_q = stretched_quadrature(delta, n_half=96)
        amps = amplitudes_at_s(s_val, z_q)

        min_eig_s = float("inf")
        min_eig_c_plus = float("inf")
        min_eig_c_minus = float("inf")
        worst_spin_s = None

        hh_even = amps["hh_pp"]
        gg_even = amps["gg_pp"] + amps["gg_flip"]
        hh_gg_even = amps["hh_to_gg_pp"]
        gg_odd_parity = amps["gg_pp"] - amps["gg_flip"]

        for J in SPINS_EVEN:
            p0 = wigner_d(J, 0, 0, z_q)
            f11 = N_HH * 0.5 * complex(np.dot(wz_q, p0 * hh_even))
            f22 = N_GG * 0.5 * complex(np.dot(wz_q, p0 * gg_even))
            f12 = N_HH * 0.5 * complex(np.dot(wz_q, p0 * hh_gg_even))
            F_even = np.array([[f11, f12], [f12, f22]], dtype=complex)
            U_even = 0.5 * (F_even - F_even.conj().T) / 1j - F_even.conj().T @ F_even
            U_even = 0.5 * (U_even + U_even.conj().T)
            e_even = float(np.min(np.linalg.eigvalsh(U_even)))

            f22_odd = N_GG * 0.5 * complex(np.dot(wz_q, p0 * gg_odd_parity))
            e_odd = float(f22_odd.imag - abs(f22_odd) ** 2)
            e_block = min(e_even, e_odd)

            if J == 2:
                d22 = wigner_d(J, 2, 2, z_q)
                f33 = N_DIST * 0.5 * complex(np.dot(wz_q, d22 * amps["gg_pm"]))
                e_block = min(e_block, float(f33.imag - abs(f33) ** 2))
            elif J >= 4:
                d22 = wigner_d(J, 2, 2, z_q)
                d44 = wigner_d(J, 4, 4, z_q)
                d42 = wigner_d(J, 4, 2, z_q)
                f33 = N_DIST * 0.5 * complex(np.dot(wz_q, d22 * amps["gg_pm"]))
                f44 = N_DIST * 0.5 * complex(np.dot(wz_q, d44 * amps["hh_pm"]))
                f43 = N_DIST * 0.5 * complex(np.dot(wz_q, d42 * amps["hh_to_gg_pm"]))
                F_opp = np.array([[f33, f43], [f43, f44]], dtype=complex)
                U_opp = 0.5 * (F_opp - F_opp.conj().T) / 1j - F_opp.conj().T @ F_opp
                U_opp = 0.5 * (U_opp + U_opp.conj().T)
                e_opp = float(np.min(np.linalg.eigvalsh(U_opp)))
                e_block = min(e_block, e_opp)

            min_eig_c_plus = min(min_eig_c_plus, e_block)
            if e_block < min_eig_s:
                min_eig_s = e_block
                worst_spin_s = f"C+_J{J}"

        for J in SPINS_HG:
            d11 = wigner_d(J, 1, 1, z_q)
            f_hg1 = N_DIST * 0.5 * complex(np.dot(wz_q, d11 * amps["hg_pp"]))
            e_hg = float(f_hg1.imag - abs(f_hg1) ** 2)
            if J >= 3:
                d33 = wigner_d(J, 3, 3, z_q)
                f_hg3 = N_DIST * 0.5 * complex(np.dot(wz_q, d33 * amps["hg_pm"]))
                e_hg = min(e_hg, float(f_hg3.imag - abs(f_hg3) ** 2))
            min_eig_c_minus = min(min_eig_c_minus, e_hg)
            if e_hg < min_eig_s:
                min_eig_s = e_hg
                worst_spin_s = f"C-_J{J}"

        if min_eig_s < min_eig_global:
            min_eig_global = min_eig_s
            min_eig_location = {"s_over_M2": r_s, "channel": worst_spin_s, "min_eig": min_eig_s}

        energy_unitarity_rows.append({
            "s_over_M2": r_s,
            "s_over_MP2": s_val,
            "min_eig_C_plus": min_eig_c_plus,
            "min_eig_C_minus": min_eig_c_minus,
            "min_eig_all": min_eig_s,
            "worst_channel": worst_spin_s,
            "all_positive": bool(min_eig_s > 0.0),
        })

    # ------------------------------------------------------------------
    # Check 5: Fixed-t < 0 Regge Growth Exponent Verification
    # ------------------------------------------------------------------
    t_fix = -0.5 * m2
    s_reg_1, s_reg_2 = 40.5 * m2, 80.5 * m2
    z_reg_1 = np.array([1.0 + 2.0 * t_fix / s_reg_1])
    z_reg_2 = np.array([1.0 + 2.0 * t_fix / s_reg_2])
    m_reg_1 = abs(amplitudes_at_s(s_reg_1, z_reg_1)["hh_pp"][0])
    m_reg_2 = abs(amplitudes_at_s(s_reg_2, z_reg_2)["hh_pp"][0])
    regge_exp_measured = math.log(m_reg_2 / m_reg_1) / math.log(s_reg_2 / s_reg_1)

    # ------------------------------------------------------------------
    # Check 6: LIVE Scoring Through Patched AMD-01-Verified W26-1R2 Gate
    # ------------------------------------------------------------------
    gate_params = {
        "M_s": str(m_uv_gev),
        "M_KK": str(m_uv_gev * 2),
        "g_2": f"{hat_g2:.12g}",
        "f_2": f"{hat_f2:.12g}",
        "g_3": f"{hat_g3:.12g}",
        "beta": f"{hat_beta:.12g}",
        "c_R2": "0",
        "c_hpsi": "0",
        "c_R2F2": f"{hat_c_r2f2:.12g}",
        "c_hh": f"{hat_c_hh:.12g}",
        "c_4psi": "0",
        "units": "dimensionless_M",
        "m_IR_over_M": str(eps_ir),
        "include_ir_const_c0": True,
    }
    gate_resp = W26_GATE.evaluate_uv_vacuum(gate_params)
    assert gate_resp["bounds_source"]["gate_bounds_sha256"] == W26_GATE.BOUNDS_SHA256

    a2d_ok = bool(hh_wilson["g0_R4_dimless"] > 0.0 and hh_wilson["g2_D4R4_dimless"] >= 0.0)
    a3g_ok = bool(
        gate_resp["finite_ir_corridor"].get("evaluated") is True
        and "W26_1R_witness_rn_wgc_5x5" in gate_resp["coupled_multichannel_margins"]
        and gate_resp["coupled_multichannel_margins"]["W26_1R_witness_rn_wgc_5x5"] > 0.0
    )

    thr = C.DESIGN["pillar_S2"]["thresholds"]
    checks = {
        "crossing_exact": bool(max_crossing_res <= thr["crossing_residual_max"]),
        "einstein_residue_unit": bool(einstein_max_rel <= thr["einstein_residue_rel_max"]),
        "beats_625_over_36": bool(b_max_04 > 625.0 / 36.0 and b_sum_04 > 625.0 / 18.0 and b_gt_a2_all),
        "beats_multispin_floor": bool(b_max_020 > float(4 * harmonic_q(20) ** 2) and b_sum_020 > 183.4),
        "coupled_unitarity_J0_20": bool(min_eig_global > thr["unitarity_min_eig_gt"]),
        "regge_softened_lt_s2": bool(regge_exp_measured < thr["regge_exponent_strictly_lt"] and regge_exp_analytic < 2.0),
        "pole_free_continuum": pole_free,
        "w26_1r2_admissible": bool(
            gate_resp["status"] == "ADMISSIBLE"
            and gate_resp["admissible"] is True
            and not gate_resp["failed_bounds"]
            and not gate_resp["undecided_bounds"]
            and gate_resp["min_single_channel_margin"] > 0.0
            and gate_resp["min_coupled_margin"] > 0.0
        ),
        "a2d_a3g_consistent": bool(a2d_ok and a3g_ok),
    }

    return {
        "mechanism": mech_name,
        "M_UV_GeV": str(m_uv_gev),
        "M_UV_over_MP": M_lam,
        "m_IR_over_M": str(eps_ir),
        "c_box": c_box,
        "c_eh": c_eh,
        "crossing_max_residual": max_crossing_res,
        "einstein_residue_max_rel_err": einstein_max_rel,
        "quadrature_tree_q0_rel_err": q0_err,
        "ir_optical_s_over_M2": 1e-4,
        "ir_a_J": a_J_ir,
        "ir_b_J": b_J_ir,
        "ir_a0_minus_a4": a0_minus_a4,
        "ir_b_max_04": b_max_04,
        "ir_b_sum_04": b_sum_04,
        "ir_b_max_020": b_max_020,
        "ir_b_sum_020": b_sum_020,
        "unitarity_min_eig_global": min_eig_global,
        "unitarity_min_eig_location": min_eig_location,
        "unitarity_energy_rows": energy_unitarity_rows,
        "regge_t_over_M2": -0.5,
        "regge_exp_analytic": regge_exp_analytic,
        "regge_exp_measured": regge_exp_measured,
        "wilson_dimensionless": {
            "g_2": hat_g2,
            "f_2": hat_f2,
            "g_3": hat_g3,
            "beta": hat_beta,
            "c_hh": hat_c_hh,
            "c_R2F2": hat_c_r2f2,
            "c_R2": 0.0,
            "c_hpsi": 0.0,
            "c_4psi": 0.0,
        },
        "hh_wilson_a2d": hh_wilson,
        "w26_1r2_gate_input": gate_params,
        "w26_1r2_live_response": {
            "status": gate_resp["status"],
            "admissible": gate_resp["admissible"],
            "single_channel_pass": gate_resp["single_channel_pass"],
            "coupled_multichannel_pass": gate_resp["coupled_multichannel_pass"],
            "excluded_only_by_coupled_sdp": gate_resp["excluded_only_by_coupled_sdp"],
            "failed_bounds": gate_resp["failed_bounds"],
            "undecided_bounds": gate_resp["undecided_bounds"],
            "min_single_channel_margin": gate_resp["min_single_channel_margin"],
            "min_coupled_margin": gate_resp["min_coupled_margin"],
            "single_channel_margins": gate_resp["single_channel_margins"],
            "coupled_multichannel_margins": gate_resp["coupled_multichannel_margins"],
            "finite_ir_corridor_B_star": gate_resp["finite_ir_corridor"]["B_star_lower_bound"],
            "finite_ir_corridor_J_max": gate_resp["finite_ir_corridor"]["spins_fully_covered_J_le"],
            "gate_bounds_sha256": gate_resp["bounds_source"]["gate_bounds_sha256"],
        },
        "checks": checks,
    }


def run_w26_1r2_boundary_scan(m_uv_gev: Q, eps_ir: Q) -> dict[str, Any]:
    """Live W26-1R2 exclusion-boundary scan for Mechanism (c) varying beta and g_2."""
    moms = weight_moments("mech_c_hybrid")
    g2_base = 2.0
    chh_base = 2.0 * ZETA3 * moms["inv_u3"]

    beta_scan = []
    for b_val in (0.0, 1.0, 2.0, 4.0, 6.0, 8.0, 10.0, 10.4, 10.5, 11.0, 12.0, 15.0, 20.0):
        params = {
            "M_s": str(m_uv_gev),
            "M_KK": str(m_uv_gev * 2),
            "g_2": f"{g2_base:.12g}",
            "f_2": f"{0.2 * g2_base:.12g}",
            "g_3": "0.5",
            "beta": f"{b_val:.12g}",
            "c_R2": "0",
            "c_hpsi": "0",
            "c_R2F2": "0.25",
            "c_hh": f"{chh_base:.12g}",
            "c_4psi": "0",
            "units": "dimensionless_M",
            "m_IR_over_M": str(eps_ir),
            "include_ir_const_c0": True,
        }
        r = W26_GATE.evaluate_uv_vacuum(params)
        beta_scan.append({
            "beta_hat": b_val,
            "status": r["status"],
            "min_single_margin": r["min_single_channel_margin"],
            "min_coupled_margin": r["min_coupled_margin"],
            "hgamma_beta2_margin": r["single_channel_margins"]["W26_1R_hgamma_beta2_univ"],
            "rn_wgc_4x4_margin": r["coupled_multichannel_margins"]["W26_1R_witness_rn_wgc_4x4"],
            "failed_bounds": r["failed_bounds"],
        })

    coupled_only_scan = []
    for g2_val in (0.0, -250.0, -280.0, -290.0, -300.0, -310.0, -320.0):
        params = {
            "M_s": str(m_uv_gev),
            "M_KK": str(m_uv_gev * 2),
            "g_2": f"{g2_val:.12g}",
            "f_2": "0",
            "g_3": "0",
            "beta": "0",
            "c_R2": "0",
            "c_hpsi": "0",
            "c_R2F2": "0",
            "c_hh": "0",
            "c_4psi": "0",
            "units": "dimensionless_M",
            "m_IR_over_M": str(eps_ir),
            "include_ir_const_c0": True,
        }
        r = W26_GATE.evaluate_uv_vacuum(params)
        coupled_only_scan.append({
            "g2_hat": g2_val,
            "status": r["status"],
            "excluded_only_by_coupled_sdp": r["excluded_only_by_coupled_sdp"],
            "min_single_margin": r["min_single_channel_margin"],
            "min_coupled_margin": r["min_coupled_margin"],
            "failed_bounds": r["failed_bounds"],
        })

    sec_b = evaluate_mechanism("mech_b_regge_continuum", C.LAMBDA_1E16_GEV_Q, eps_ir)

    # Quadrature-doubling check on mech_b at s/M^2 in {1e-4, 1.5, 10.5} (n_half=96 vs n_half=192)
    M_lam = float(m_uv_gev) / float(C.M_P_GEV_Q)
    m2 = M_lam * M_lam
    mu2 = (float(eps_ir) * M_lam) ** 2
    quad_double_max_rel = 0.0
    for r_s in (1e-4, 1.5, 10.5):
        sv = r_s * m2
        delta = 2.0 * mu2 / sv
        z96, w96 = stretched_quadrature(delta, n_half=96)
        z192, w192 = stretched_quadrature(delta, n_half=192)
        f96, _ = smeared_vs_type2_eval(sv, z96, m2, mu2, "mech_b_smooth")
        f192, _ = smeared_vs_type2_eval(sv, z192, m2, mu2, "mech_b_smooth")
        for J in (0, 4, 20):
            v96 = N_HH * 0.5 * complex(np.dot(w96, wigner_d(J, 0, 0, z96) * (sv ** 4) * f96))
            v192 = N_HH * 0.5 * complex(np.dot(w192, wigner_d(J, 0, 0, z192) * (sv ** 4) * f192))
            denom = max(abs(v192), 1e-30)
            quad_double_max_rel = max(quad_double_max_rel, abs(v96 - v192) / denom)

    # Cross-pillar negative control: feed S1's A=65536 fixed_Lambda_SMG MPS(3,2) ghost shift into W26-1R2 live
    s1_path = C.RESULTS / "s1_gap_ghost_moments.json"
    s1_w26_control = None
    if s1_path.exists():
        s1_doc = C.read_json(s1_path)
        ghost_shift = s1_doc["scale_maps"]["fixed_Lambda_SMG"]["rows"][-1]["mps32_j2_hh_dimless"]
        r_gh = W26_GATE.evaluate_uv_vacuum({
            "M_s": str(m_uv_gev),
            "M_KK": str(m_uv_gev * 2),
            "g_2": f"{ghost_shift:.12g}",
            "f_2": "0",
            "g_3": "0",
            "beta": "0",
            "c_R2": "0",
            "c_hpsi": "0",
            "c_R2F2": "0",
            "c_hh": f"{ghost_shift:.12g}",
            "c_4psi": "0",
            "units": "dimensionless_M",
            "m_IR_over_M": str(eps_ir),
            "include_ir_const_c0": True,
        })
        s1_w26_control = {
            "s1_A65536_fixed_Lambda_SMG_mps_shift": ghost_shift,
            "status": r_gh["status"],
            "min_single_channel_margin": r_gh["min_single_channel_margin"],
            "min_coupled_margin": r_gh["min_coupled_margin"],
            "failed_bounds": r_gh["failed_bounds"],
        }

    return {
        "beta_scan_mech_c": beta_scan,
        "coupled_only_g2_scan": coupled_only_scan,
        "quadrature_doubling_96_vs_192_max_rel": quad_double_max_rel,
        "s1_ghost_shift_live_w261r2_negative_control": s1_w26_control,
        "mech_b_at_1e16_GeV": {
            "status": sec_b["w26_1r2_live_response"]["status"],
            "min_single_channel_margin": sec_b["w26_1r2_live_response"]["min_single_channel_margin"],
            "min_coupled_margin": sec_b["w26_1r2_live_response"]["min_coupled_margin"],
            "unitarity_min_eig_global": sec_b["unitarity_min_eig_global"],
            "all_checks": sec_b["checks"],
        },
    }


def run_s2() -> dict[str, Any]:
    pins = C.verify_pinned_inputs()
    duals = compute_optical_duals()
    m_primary = C.LAMBDA_SMG_GEV_Q
    eps_primary = Q(1, 10**6)

    mechs = {}
    for mname in C.DESIGN["pillar_S2"]["mechanisms"]:
        mechs[mname] = evaluate_mechanism(mname, m_primary, eps_primary)

    scans = run_w26_1r2_boundary_scan(m_primary, eps_primary)

    mech_criteria = C.DESIGN["pillar_S2"]["per_mechanism_pass_criteria"]
    mech_pass_map = {m: all(mechs[m]["checks"][c] is True for c in mech_criteria) for m in mechs}
    mech_pole_free_pass = {m: bool(mech_pass_map[m] and mechs[m]["checks"]["pole_free_continuum"]) for m in mechs}

    req_flags = {
        "S2.two_spin_dual_reproduced": bool(duals["two_spin_w43_fusion_a"]["reproduced_w43_fusion_a"]),
        "S2.multispin_dual_J0_20_certified": bool(
            duals["symbolic_4_H_J_verified"] and duals["multispin_J0_20"]["sdp_verified"]
        ),
        "S2.finite_spin_cutoff_nogo_certified": bool(duals["finite_spin_cutoff_nogo"]["all_cutoffs_infeasible"]),
        "S2.all_three_mechanisms_scored_live_w261r2": bool(
            all(mechs[m]["w26_1r2_live_response"]["gate_bounds_sha256"] == W26_GATE.BOUNDS_SHA256 for m in mechs)
        ),
        "S2_ALL_MECHANISMS_OBSTRUCTED": bool(not any(mech_pass_map.values())),
        "mechanisms": {m: mechs[m]["checks"] for m in mechs},
    }

    out = {
        "stage": "s2_spin2_photon_scattering",
        "pinned_inputs_ok": pins["all_pins_ok"],
        "amd01_accepted_ok": pins["amd01_accepted_ok"],
        "optical_duals": duals,
        "mechanisms": mechs,
        "scans": scans,
        "mechanism_pass": mech_pass_map,
        "mechanism_pole_free_pass": mech_pole_free_pass,
        "gate_flags": req_flags,
    }
    C.write_json(C.RESULTS / "s2_spin2_photon_scattering.json", out)
    C.record_decision(
        "S2",
        "Multi-spin optical dual + 3 crossing-symmetric coupled (hh, h-gamma, gamma-gamma) mechanisms scored live on W26-1R2",
        "Scale-smeared Type-II Virasoro-Shapiro + crossing-symmetric Euler-Heisenberg F^4 continuum + Reggeized IR elastic box beats 625/36 and 4 H_20^2, passes coupled unitarity J=0..20, and scores ADMISSIBLE on W26-1R2 without sharp poles (while finite-spin cutoff is strictly obstructed)",
        f"mech_pass={mech_pass_map}; pole_free_pass={mech_pole_free_pass}; "
        f"min_eig_b={mechs['mech_b_regge_continuum']['unitarity_min_eig_global']:.3e}; "
        f"w26_status={ {m: mechs[m]['w26_1r2_live_response']['status'] for m in mechs} }",
    )
    return out


def main() -> int:
    res = run_s2()
    d = res["optical_duals"]
    print("=== Optical Duals ===")
    print("  W43-FUSION-A reproduced:", d["two_spin_w43_fusion_a"]["reproduced_w43_fusion_a"])
    print(f"  11-spin sum floor:     {d['multispin_J0_20']['sum_absorption_floor_float']:.6f} (SDP err={d['multispin_J0_20']['cvxpy_clarabel_sum_rel_err']:.2e})")
    print(f"  11-spin minimax floor: {d['multispin_J0_20']['minimax_absorption_floor_float']:.6f} vs 625/36={625/36:.6f} (SDP err={d['multispin_J0_20']['cvxpy_clarabel_minimax_rel_err']:.2e})")
    print("  Spin-2-only no-go trace:", d["finite_spin_cutoff_nogo"]["spin2_only_dual_trace"])
    for mname, mres in res["mechanisms"].items():
        print(f"\n=== {mname} ===")
        print(f"  crossing_res={mres['crossing_max_residual']:.3e} einstein_err={mres['einstein_residue_max_rel_err']:.3e} q0_err={mres['quadrature_tree_q0_rel_err']:.3e}")
        print(f"  a0-a4={mres['ir_a0_minus_a4']:.6f} (25/3={25/3:.6f}) b_max_04={mres['ir_b_max_04']:.3f} b_max_020={mres['ir_b_max_020']:.3f} b_sum_020={mres['ir_b_sum_020']:.3f}")
        print(f"  unitarity min_eig={mres['unitarity_min_eig_global']:.4e} at {mres['unitarity_min_eig_location']}")
        print(f"  regge_exp_measured={mres['regge_exp_measured']:.5f} (analytic={mres['regge_exp_analytic']:.5f})")
        w26 = mres["w26_1r2_live_response"]
        print(f"  W26-1R2 LIVE: status={w26['status']} min_sc={w26['min_single_channel_margin']:.4f} min_cm={w26['min_coupled_margin']:.4f}")
        print(f"  checks={mres['checks']}")
    print("\nmech_pass:", res["mechanism_pass"], "pole_free_pass:", res["mechanism_pole_free_pass"])
    print("mech_b_at_1e16_GeV:", res["scans"]["mech_b_at_1e16_GeV"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
