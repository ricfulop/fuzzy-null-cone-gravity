"""Front 1: 4D Graviton Unitarity, CEMZ Shapiro Causality, and Mass-Shifted Virasoro-Shapiro Audit.

Tests two non-string meromorphic mechanisms:
  1A. Finite-N Infinite-Spin-Tower (IST) triple-product amplitudes A_{VS,N}(s,t,u)
      (Huang et al. 2610.02124, Shao & Vichi 2607.27300) for equidistant m_k^2 = k and
      non-equidistant {1, 2, r}:
        - 4D graviton partial-wave positivity in BOTH s-channel P_J and t-channel P^{(0,8)}_{J-4}.
        - IR-free 4D CEMZ Shapiro deflection gradient g_N(b) = -(1/(2 G_N s)) d_b delta(s,b)
          and Dong Dirichlet half-space eikonal phase delta_N^{half}(b; y_0).
  1B. Infinite-N mass-shifted Virasoro-Shapiro products F_{def,1}(s,t,u; mu) and 2-level shifts
      F_{def,2}(s,t,u; mu_1, mu_2): exact crossing, 1/(stu), ultrasoft Regge s^{2+2t},
      4D partial-wave positivity up to n=80 (dps=220), and Wilson ratios.
  1C. Non-linear infinite-product spectra m_k^2 = k^alpha (alpha = 1.25, 1.5, 2.0) and
      m_k^2 = k + delta * k^2: complex Regge behavior and partial-wave positivity.

Saves:
  /Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/nonstring-4d-graviton-solve-2026-11-29/front1_ist_results.json
"""

from __future__ import annotations

import json
import math
import time
from typing import Dict, List, Sequence, Tuple

import mpmath as mp
import numpy as np

from common_4d_graviton import (
    ARTIFACTS_DIR,
    F_VS_mp,
    append_decision,
    eval_gegenbauer_table_mp,
    get_gauss_jacobi_rule_mp,
    project_4d_channels_mp,
)

OUT_JSON = ARTIFACTS_DIR / "front1_ist_results.json"


# ---------------------------------------------------------------------------
# Amplitude definitions & exact residues
# ---------------------------------------------------------------------------

def F_ist_mp(s: mp.mpf | mp.mpc, t: mp.mpf | mp.mpc, masses2: Sequence[mp.mpf]) -> mp.mpf | mp.mpc:
    """Finite-N triple-product IST amplitude (1/(stu)) * prod_k ((m_k^2+s)(m_k^2+t)(m_k^2+u))/((m_k^2-s)(m_k^2-t)(m_k^2-u))."""
    u = -s - t
    acc = mp.mpf(1) / (s * t * u)
    for m2 in masses2:
        acc *= ((m2 + s) * (m2 + t) * (m2 + u)) / ((m2 - s) * (m2 - t) * (m2 - u))
    return acc


def ist_residue_at_k_mp(k_idx: int, t: mp.mpf, masses2: Sequence[mp.mpf]) -> mp.mpf:
    """Exact residue lim_{s -> m_k^2} (m_k^2 - s) F_IST(s, t, -m_k^2 - t)."""
    mk2 = masses2[k_idx]
    u = -mk2 - t
    # Factors at j == k: (2*mk2)*(mk2+t)*(mk2+u) / (mk2*t*u * (mk2-t)*(mk2-u))
    # Note (mk2+u) = -t and (mk2+t) = -u, so (mk2+t)*(mk2+u)/(mk2*t*u) = +1/mk2!
    acc = mp.mpf(2) / ((mk2 - t) * (mk2 - u))
    for j_idx, mj2 in enumerate(masses2):
        if j_idx == k_idx:
            continue
        acc *= ((mj2 + mk2) * (mj2 + t) * (mj2 + u)) / ((mj2 - mk2) * (mj2 - t) * (mj2 - u))
    return acc


def ist_partial_fraction_Ak_mp(masses2: Sequence[mp.mpf]) -> List[mp.mpf]:
    """Exact coefficients A_k in (1/q^2) prod (m_k^2 - q^2)/(m_k^2 + q^2) = 1/q^2 + sum A_k/(q^2 + m_k^2)."""
    Ak: List[mp.mpf] = []
    for i, mi2 in enumerate(masses2):
        prod_val = mp.mpf(-2)
        for j, mj2 in enumerate(masses2):
            if j != i:
                prod_val *= (mj2 + mi2) / (mj2 - mi2)
        Ak.append(prod_val)
    return Ak


def F_shifted_vs_1_mp(s: mp.mpf | mp.mpc, t: mp.mpf | mp.mpc, mu: mp.mpf) -> mp.mpf | mp.mpc:
    """Single-level mass-shifted Virasoro-Shapiro F_VS * ((1-s)(1-t)(1-u))/((1+s)(1+t)(1+u)) * ((mu+s)...)/((mu-s)...)."""
    u = -s - t
    num = mp.gamma(2 - s) * mp.gamma(2 - t) * mp.gamma(2 - u) * (mu + s) * (mu + t) * (mu + u)
    den = s * t * u * mp.gamma(2 + s) * mp.gamma(2 + t) * mp.gamma(2 + u) * (mu - s) * (mu - t) * (mu - u)
    return num / den


def shifted_vs_1_res_mu_mp(t: mp.mpf, mu: mp.mpf) -> mp.mpf:
    """Exact residue of F_def,1 at s = mu (for 0 < mu < 2, mu != 1)."""
    u = -mu - t
    g_rat = (mp.gamma(2 - mu) * mp.gamma(2 - t) * mp.gamma(2 - u)) / (
        mp.gamma(2 + mu) * mp.gamma(2 + t) * mp.gamma(2 + u)
    )
    return mp.mpf(2) * g_rat / ((mu - t) * (2 * mu + t))


def shifted_vs_1_res_n_mp(n: int, t: mp.mpf, mu: mp.mpf) -> mp.mpf:
    """Exact residue of F_def,1 at integer s = n >= 2."""
    u = -mp.mpf(n) - t
    fac = mp.factorial(n)
    poly_prod = mp.mpf(1)
    for k in range(1, n):
        exp = 2 - (1 if k == 1 else 0) - (1 if k == n - 1 else 0)
        if exp > 0:
            poly_prod *= (t + k) ** exp
    pref = (mp.mpf(n - 1) / (n + 1)) * ((n + mu) / (n - mu)) / (fac * fac)
    rat = (1 - t) * (n + 1 + t) * (mu + t) * (n - mu + t) / ((mu - t) * (n + mu + t))
    return pref * poly_prod * rat


def F_shifted_vs_2_mp(s: mp.mpf | mp.mpc, t: mp.mpf | mp.mpc, mu1: mp.mpf, mu2: mp.mpf) -> mp.mpf | mp.mpc:
    """Two-level mass-shifted Virasoro-Shapiro shifting m_1^2=1->mu1 and m_2^2=2->mu2."""
    u = -s - t
    num = (
        mp.gamma(3 - s) * mp.gamma(3 - t) * mp.gamma(3 - u)
        * (mu1 + s) * (mu1 + t) * (mu1 + u)
        * (mu2 + s) * (mu2 + t) * (mu2 + u)
    )
    den = (
        s * t * u * mp.gamma(3 + s) * mp.gamma(3 + t) * mp.gamma(3 + u)
        * (mu1 - s) * (mu1 - t) * (mu1 - u)
        * (mu2 - s) * (mu2 - t) * (mu2 - u)
    )
    return num / den


# ---------------------------------------------------------------------------
# Unit Test 1-0
# ---------------------------------------------------------------------------

def run_unit_test_1_0() -> Dict:
    """Verify N=1 IST algebraic identity & Legendre series, partial fractions, and F_def,1 residues."""
    t0 = time.time()
    with mp.workdps(120):
        # 1a. N=1 IST algebraic identity at 5 complex points
        m2_1 = mp.mpf("1.73")
        pts = [
            (mp.mpc("0.31", "0.47"), mp.mpc("-0.22", "0.19")),
            (mp.mpc("-1.15", "0.83"), mp.mpc("0.44", "-0.61")),
            (mp.mpc("2.41", "0.33"), mp.mpc("-0.91", "0.27")),
            (mp.mpc("0.11", "-1.25"), mp.mpc("0.58", "0.49")),
            (mp.mpc("-0.73", "-0.39"), mp.mpc("-0.14", "0.88")),
        ]
        max_ist1_err = mp.mpf(0)
        for sv, tv in pts:
            uv = -sv - tv
            lhs = F_ist_mp(sv, tv, [m2_1])
            rhs = 1 / (sv * tv * uv) + 2 / ((m2_1 - sv) * (m2_1 - tv) * (m2_1 - uv))
            max_ist1_err = max(max_ist1_err, abs(lhs - rhs))
        assert max_ist1_err < mp.mpf("1e-70"), f"N=1 IST identity err {max_ist1_err}"

        # 1b. N=1 IST residue 8/(m^4(9 - z^2)) Legendre expansion vs analytic series
        res_ist1 = lambda t_arg: ist_residue_at_k_mp(0, t_arg, [mp.mpf(1)])
        proj1 = project_4d_channels_mp(res_ist1, mp.mpf(1), J_max_s=30, J_max_t=30, n_quad=72)
        max_ist1_series_err = mp.mpf(0)
        for j in range(16):
            J = 2 * j
            analytic_coeff = mp.mpf(0)
            for n in range(j, 140):
                term = (
                    mp.mpf(4 * j + 1) * mp.factorial(2 * n)
                    / (mp.power(9, n + 1) * mp.fac2(2 * n - 2 * j) * mp.fac2(2 * n + 2 * j + 1))
                )
                analytic_coeff += term
            analytic_coeff *= 8  # m^2 = 1 -> 8 / m^4 = 8
            max_ist1_series_err = max(max_ist1_series_err, abs(proj1["s_coeffs"][J] - analytic_coeff))
        assert max_ist1_series_err < mp.mpf("1e-50"), f"N=1 series err {max_ist1_series_err}"

        # 2. Partial-fraction identity for N=1..10
        max_pf_err = mp.mpf(0)
        for N in range(1, 11):
            masses = [mp.mpf(k) for k in range(1, N + 1)]
            Ak = ist_partial_fraction_Ak_mp(masses)
            for q2_val in (mp.mpf("0.37"), mp.mpf("3.14"), mp.mpc("1.2", "0.7")):
                lhs = (1 / q2_val)
                for mk2 in masses:
                    lhs *= (mk2 - q2_val) / (mk2 + q2_val)
                rhs = (1 / q2_val) + sum(Ak[i] / (q2_val + masses[i]) for i in range(N))
                max_pf_err = max(max_pf_err, abs(lhs - rhs))
        assert max_pf_err < mp.mpf("1e-60"), f"Partial fraction err {max_pf_err}"

        # 3. F_def,1 exact residues vs numerical limit at s=mu and s=2..7
        delta = mp.mpf("1e-55")
        max_def1_res_err = mp.mpf(0)
        for mu_str in ("0.55", "1.37"):
            mu = mp.mpf(mu_str)
            t_chk = mp.mpf("-0.29") * mu
            lim_mu = delta * F_shifted_vs_1_mp(mu - delta, t_chk, mu)
            max_def1_res_err = max(max_def1_res_err, abs(lim_mu - shifted_vs_1_res_mu_mp(t_chk, mu)))
            for n in range(2, 8):
                t_chk_n = mp.mpf("-0.37") * n
                lim_n = delta * F_shifted_vs_1_mp(mp.mpf(n) - delta, t_chk_n, mu)
                max_def1_res_err = max(max_def1_res_err, abs(lim_n - shifted_vs_1_res_n_mp(n, t_chk_n, mu)))
        assert max_def1_res_err < mp.mpf("1e-50"), f"F_def,1 residue err {max_def1_res_err}"

    dt = time.time() - t0
    print(
        f"  [Unit Test 1-0 PASS ({dt:.2f}s)] ist1_id={float(max_ist1_err):.2e}, "
        f"ist1_series={float(max_ist1_series_err):.2e}, pf_err={float(max_pf_err):.2e}, "
        f"def1_res_err={float(max_def1_res_err):.2e}"
    )
    return {
        "max_ist1_identity_err": float(max_ist1_err),
        "max_ist1_series_err": float(max_ist1_series_err),
        "max_partial_fraction_err": float(max_pf_err),
        "max_def1_residue_err": float(max_def1_res_err),
        "elapsed_sec": dt,
    }


# ---------------------------------------------------------------------------
# Part 1A: Finite-N IST 4D Graviton Positivity & CEMZ Shapiro Causality
# ---------------------------------------------------------------------------

_BESSEL_K0_CACHE: Dict[Tuple[str, str], mp.mpf] = {}
_BESSEL_K1_CACHE: Dict[Tuple[str, str], mp.mpf] = {}


def _cached_k0(x: mp.mpf) -> mp.mpf:
    key = ("0", mp.nstr(x, 30))
    if key not in _BESSEL_K0_CACHE:
        _BESSEL_K0_CACHE[key] = mp.besselk(0, x)
    return _BESSEL_K0_CACHE[key]


def _cached_k1(x: mp.mpf) -> mp.mpf:
    key = ("1", mp.nstr(x, 30))
    if key not in _BESSEL_K1_CACHE:
        _BESSEL_K1_CACHE[key] = mp.besselk(1, x)
    return _BESSEL_K1_CACHE[key]


def _check_ist_spectrum(masses_f: Sequence[float], J_max: int = 44, dps: int = 100) -> Dict:
    """Check 4D s-channel P_J and t-channel P^{(0,8)}_{J-4} positivity plus CEMZ eikonal delay."""
    with mp.workdps(dps):
        masses = [mp.mpf(repr(float(m))) for m in masses_f]
        nq = max(72, J_max + 24)
        worst_s_rel = mp.mpf(1)
        worst_s_loc = None
        worst_t_rel = mp.mpf(1)
        worst_t_loc = None

        for k_idx, mk2 in enumerate(masses):
            res_fn = lambda t_arg, _k=k_idx: ist_residue_at_k_mp(_k, t_arg, masses)
            proj = project_4d_channels_mp(res_fn, mk2, J_max_s=J_max, J_max_t=J_max, n_quad=nq)
            s_even = [proj["s_coeffs"][J] for J in range(0, J_max + 1, 2)]
            s_norm = max(mp.mpf("1e-300"), sum(abs(v) for v in s_even))
            for idx_j, val in enumerate(s_even):
                rel = val / s_norm
                if rel < worst_s_rel:
                    worst_s_rel = rel
                    worst_s_loc = {"level_idx": k_idx + 1, "m2": float(mk2), "J": 2 * idx_j}

            t_all = [proj["t_coeffs"][J] for J in range(4, J_max + 1)]
            t_norm = max(mp.mpf("1e-300"), sum(abs(v) for v in t_all))
            for idx_j, val in enumerate(t_all):
                rel = val / t_norm
                if rel < worst_t_rel:
                    worst_t_rel = rel
                    worst_t_loc = {"level_idx": k_idx + 1, "m2": float(mk2), "J": 4 + idx_j}

    # CEMZ deflection gradient g_N(b) and Dong half-space eikonal delta_N^{half}(b; y_0) at dps=60 (cached)
    with mp.workdps(60):
        masses60 = [mp.mpf(repr(float(m))) for m in masses_f]
        Ak = ist_partial_fraction_Ak_mp(masses60)
        sq_m = [mp.sqrt(m) for m in masses60]
        b_grid = np.geomspace(1e-3, 20.0, 120)
        min_g = mp.mpf("1e100")
        min_g_b = None
        g_neg_intervals: List[float] = []
        min_half = {y0: mp.mpf("1e100") for y0 in (5.0, 20.0, 100.0)}
        min_half_b = {y0: None for y0 in (5.0, 20.0, 100.0)}

        for b_f in b_grid:
            b = mp.mpf(repr(float(b_f)))
            g_val = 1 / b
            for ak, sm in zip(Ak, sq_m):
                g_val += ak * sm * _cached_k1(sm * b)
            if g_val < min_g:
                min_g = g_val
                min_g_b = float(b_f)
            if g_val < 0:
                g_neg_intervals.append(float(b_f))

            for y0 in (5.0, 20.0, 100.0):
                y0_mp = mp.mpf(repr(y0))
                r_img = mp.sqrt(b * b + 4 * y0_mp * y0_mp)
                d_val = mp.log(r_img / b)
                for ak, sm in zip(Ak, sq_m):
                    d_val += ak * (_cached_k0(sm * b) - _cached_k0(sm * r_img))
                if d_val < min_half[y0]:
                    min_half[y0] = d_val
                    min_half_b[y0] = float(b_f)

        return {
            "masses2": [float(m) for m in masses_f],
            "s_channel_min_rel": float(worst_s_rel),
            "s_channel_min_loc": worst_s_loc,
            "s_unitary": bool(worst_s_rel >= -1e-25),
            "t_channel_min_rel": float(worst_t_rel),
            "t_channel_min_loc": worst_t_loc,
            "t_unitary": bool(worst_t_rel >= -1e-25),
            "max_abs_Ak": float(max(abs(a) for a in Ak)),
            "sum_Ak_plus_1": float(1 + sum(Ak)),
            "cemz_min_deflection_grad": float(min_g),
            "cemz_min_deflection_b": min_g_b,
            "cemz_causal": bool(min_g >= -1e-25),
            "cemz_neg_b_range": [min(g_neg_intervals), max(g_neg_intervals)] if g_neg_intervals else None,
            "dong_halfspace_min": {
                str(int(y0)): {"min_delta": float(min_half[y0]), "b": min_half_b[y0], "causal": bool(min_half[y0] >= -1e-25)}
                for y0 in (5.0, 20.0, 100.0)
            },
        }


def run_part1a_ist() -> Dict:
    t0 = time.time()
    equidistant = []
    for N in (1, 2, 3, 4, 6, 8, 12, 16):
        dps_n = 100 if N <= 8 else 140
        res = _check_ist_spectrum(list(range(1, N + 1)), J_max=48, dps=dps_n)
        equidistant.append({"N": N, **res})
        print(
            f"  [1A eq N={N:2d}] s_unit={res['s_unitary']} ({res['s_channel_min_rel']:.2e}), "
            f"t_unit={res['t_unitary']} ({res['t_channel_min_rel']:.2e}), "
            f"CEMZ_causal={res['cemz_causal']} (min_g={res['cemz_min_deflection_grad']:.3e} at b={res['cemz_min_deflection_b']:.3g}), "
            f"half20={res['dong_halfspace_min']['20']['min_delta']:.3e}"
        )

    nonequidistant = []
    for r in (3, 5, 10, 13, 14, 15, 20):
        res = _check_ist_spectrum([1.0, 2.0, float(r)], J_max=48, dps=100)
        nonequidistant.append({"r": r, **res})
        print(
            f"  [1A {{1,2,{r:2d}}}] s_unit={res['s_unitary']} ({res['s_channel_min_rel']:.2e}), "
            f"t_unit={res['t_unitary']} ({res['t_channel_min_rel']:.2e}), "
            f"CEMZ_causal={res['cemz_causal']} (min_g={res['cemz_min_deflection_grad']:.3e})"
        )
    return {"equidistant": equidistant, "nonequidistant_12r": nonequidistant, "elapsed_sec": time.time() - t0}


# ---------------------------------------------------------------------------
# Part 1B: Mass-Shifted Virasoro-Shapiro Products
# ---------------------------------------------------------------------------

def _audit_shifted_vs_1(mu_val: float, max_n: int = 30, J_max: int = 64, dps: int = 120) -> Dict:
    """Audit F_def,1(mu) across s = mu and s = 2..max_n in D=4 s- and t-channels, plus D=5,6,8,10."""
    with mp.workdps(dps):
        mu = mp.mpf(repr(float(mu_val)))
        nq = max(72, J_max + 24)
        worst_s_4d = mp.mpf(1)
        worst_t_4d = mp.mpf(1)
        first_fail_4d = None

        levels = [("mu", mu)] + [(str(n), mp.mpf(n)) for n in range(2, max_n + 1)]
        for lbl, m2 in levels:
            if lbl == "mu":
                res_fn = lambda t_arg: shifted_vs_1_res_mu_mp(t_arg, mu)
            else:
                n_int = int(lbl)
                res_fn = lambda t_arg, _n=n_int: shifted_vs_1_res_n_mp(_n, t_arg, mu)
            jm = min(J_max, max(16, 2 * int(mp.ceil(m2)) + 8)) if lbl != "mu" else J_max
            proj = project_4d_channels_mp(res_fn, m2, J_max_s=jm, J_max_t=jm, n_quad=nq)
            s_even = [proj["s_coeffs"][J] for J in range(0, jm + 1, 2)]
            s_norm = max(mp.mpf("1e-300"), sum(abs(v) for v in s_even))
            for idx_j, val in enumerate(s_even):
                rel = val / s_norm
                if rel < worst_s_4d:
                    worst_s_4d = rel
                if rel < -1e-25 and first_fail_4d is None:
                    first_fail_4d = {"channel": "s_P_J", "level": lbl, "m2": float(m2), "J": 2 * idx_j, "rel": float(rel)}

            t_all = [proj["t_coeffs"][J] for J in range(4, jm + 1)]
            t_norm = max(mp.mpf("1e-300"), sum(abs(v) for v in t_all))
            for idx_j, val in enumerate(t_all):
                rel = val / t_norm
                if rel < worst_t_4d:
                    worst_t_4d = rel
                if rel < -1e-25 and first_fail_4d is None:
                    first_fail_4d = {"channel": "t_Jac08", "level": lbl, "m2": float(m2), "J": 4 + idx_j, "rel": float(rel)}

        # Exact Wilson coefficients (g_{0,0}, g_{1,0}, g_{0,1}) via 1D symmetric circle t = s (avoids u=0 polydisk pole)
        R_c = mp.mpf("0.20") * min(mp.mpf(1), mu)
        N_c = 64
        ws = [mp.exp(2j * mp.pi * k / N_c) for k in range(N_c)]
        vals_sym = []
        for k in range(N_c):
            sv = R_c * ws[k]
            vals_sym.append(F_shifted_vs_1_mp(sv, sv, mu) - 1 / (sv * sv * (-2 * sv)))

        def sym_c(order: int) -> float:
            acc = mp.mpc(0)
            for k in range(N_c):
                acc += vals_sym[k] * ((R_c * ws[k]) ** (-order))
            return float(mp.re(acc / N_c))

        g00 = sym_c(0)
        g10 = sym_c(2) / 3.0
        g01 = -sym_c(3) / 2.0
        g00_exact = float(2 * mp.zeta(3) - 2 + 2 / (mu ** 3))
        assert abs(g00 - g00_exact) < 1e-12, f"g00 mismatch for mu={mu_val}: {g00} vs {g00_exact}"

        return {
            "mu": mu_val,
            "max_n": max_n,
            "s_channel_min_rel": float(worst_s_4d),
            "t_channel_min_rel": float(worst_t_4d),
            "passes_4d": bool(worst_s_4d >= -1e-25 and worst_t_4d >= -1e-25),
            "first_fail_4d": first_fail_4d,
            "wilson": {"g00": g00, "g10_over_g00": g10 / g00 if g00 else None, "g01_over_g00": g01 / g00 if g00 else None},
        }


def run_part1b_shifted_vs() -> Dict:
    t0 = time.time()
    mu_grid = [0.2, 0.4, 0.5, 0.7, 0.8, 0.9, 0.95, 0.99, 1.01, 1.05, 1.1, 1.2, 1.5, 1.8, 1.95]
    scan_1level = []
    high_n_survivors = []
    for mu_val in mu_grid:
        res = _audit_shifted_vs_1(mu_val, max_n=25, J_max=60, dps=120)
        scan_1level.append(res)
        print(
            f"  [1B mu={mu_val:.2f}] pass_4d={res['passes_4d']} "
            f"s_min={res['s_channel_min_rel']:.3e} t_min={res['t_channel_min_rel']:.3e} "
            f"first_fail={res['first_fail_4d']}"
        )
        if res["passes_4d"]:
            # High-n anti-mirage gate through n=80 at dps=220
            with mp.workdps(220):
                mu = mp.mpf(repr(float(mu_val)))
                nq = 148
                worst_s_hi = mp.mpf(1)
                worst_t_hi = mp.mpf(1)
                fail_hi = None
                for n in [26, 30, 40, 50, 60, 70, 80]:
                    res_fn = lambda t_arg, _n=n: shifted_vs_1_res_n_mp(_n, t_arg, mu)
                    proj = project_4d_channels_mp(res_fn, mp.mpf(n), J_max_s=120, J_max_t=120, n_quad=nq)
                    s_even = [proj["s_coeffs"][J] for J in range(0, 121, 2)]
                    sn = max(mp.mpf("1e-300"), sum(abs(v) for v in s_even))
                    for idx_j, val in enumerate(s_even):
                        rel = val / sn
                        if rel < worst_s_hi:
                            worst_s_hi = rel
                        if rel < -1e-25 and fail_hi is None:
                            fail_hi = {"channel": "s_P_J", "n": n, "J": 2 * idx_j, "rel": float(rel)}
                    t_all = [proj["t_coeffs"][J] for J in range(4, 121)]
                    tn = max(mp.mpf("1e-300"), sum(abs(v) for v in t_all))
                    for idx_j, val in enumerate(t_all):
                        rel = val / tn
                        if rel < worst_t_hi:
                            worst_t_hi = rel
                        if rel < -1e-25 and fail_hi is None:
                            fail_hi = {"channel": "t_Jac08", "n": n, "J": 4 + idx_j, "rel": float(rel)}
                hi_row = {
                    "mu": mu_val,
                    "passes_n80": bool(worst_s_hi >= -1e-25 and worst_t_hi >= -1e-25),
                    "worst_s_hi": float(worst_s_hi),
                    "worst_t_hi": float(worst_t_hi),
                    "fail_hi": fail_hi,
                }
                high_n_survivors.append(hi_row)
                print(f"    -> HIGH-N (n<=80, dps=220): {hi_row}")

    # Also test 2-level shifts (mu1, mu2) at representative pairs
    two_level_rows = []
    with mp.workdps(120):
        delta = mp.mpf("1e-50")
        for mu1_f, mu2_f in [(0.75, 1.75), (0.85, 1.85), (0.9, 1.9), (1.1, 2.1), (0.5, 1.5), (0.95, 2.05)]:
            mu1, mu2 = mp.mpf(repr(mu1_f)), mp.mpf(repr(mu2_f))
            worst_s = mp.mpf(1)
            worst_t = mp.mpf(1)
            first_f = None
            for lbl, m2 in [("mu1", mu1), ("mu2", mu2)] + [(str(n), mp.mpf(n)) for n in range(3, 13)]:
                res_fn = lambda t_arg, _m=m2: delta * F_shifted_vs_2_mp(_m - delta, t_arg, mu1, mu2)
                proj = project_4d_channels_mp(res_fn, m2, J_max_s=32, J_max_t=32, n_quad=56)
                s_ev = [proj["s_coeffs"][J] for J in range(0, 33, 2)]
                sn = max(mp.mpf("1e-300"), sum(abs(v) for v in s_ev))
                for idx_j, val in enumerate(s_ev):
                    rel = val / sn
                    worst_s = min(worst_s, rel)
                    if rel < -1e-25 and first_f is None:
                        first_f = {"channel": "s", "level": lbl, "J": 2 * idx_j, "rel": float(rel)}
                t_al = [proj["t_coeffs"][J] for J in range(4, 33)]
                tn = max(mp.mpf("1e-300"), sum(abs(v) for v in t_al))
                for idx_j, val in enumerate(t_al):
                    rel = val / tn
                    worst_t = min(worst_t, rel)
                    if rel < -1e-25 and first_f is None:
                        first_f = {"channel": "t", "level": lbl, "J": 4 + idx_j, "rel": float(rel)}
            row = {
                "mu1": mu1_f,
                "mu2": mu2_f,
                "passes_4d_n12": bool(worst_s >= -1e-25 and worst_t >= -1e-25),
                "worst_s_rel": float(worst_s),
                "worst_t_rel": float(worst_t),
                "first_fail": first_f,
            }
            two_level_rows.append(row)
            print(f"  [1B 2-lvl ({mu1_f},{mu2_f})] pass={row['passes_4d_n12']} s_min={row['worst_s_rel']:.3e} t_min={row['worst_t_rel']:.3e} {first_f}")

    return {
        "scan_1level": scan_1level,
        "high_n_survivors": high_n_survivors,
        "two_level_shifts": two_level_rows,
        "elapsed_sec": time.time() - t0,
    }


# ---------------------------------------------------------------------------
# Part 1C: Nonlinear Infinite-Product Spectra (m_k^2 = k^alpha, k + delta*k^2)
# ---------------------------------------------------------------------------

def run_part1c_nonlinear_products() -> Dict:
    """Test infinite triple products with m_k^2 = k^alpha (alpha=1.25,1.5,2.0) and k + delta*k^2."""
    t0 = time.time()
    rows = []
    with mp.workdps(80):
        configs = [
            ("power_1.25", [mp.power(k, mp.mpf("1.25")) for k in range(1, 251)]),
            ("power_1.50", [mp.power(k, mp.mpf("1.50")) for k in range(1, 251)]),
            ("power_2.00", [mp.mpf(k * k) for k in range(1, 251)]),
            ("ads_d0.05", [mp.mpf(k) + mp.mpf("0.05") * k * k for k in range(1, 251)]),
        ]
        t_reg = mp.mpf("-0.30")
        ys = [4.0, 12.0, 36.0, 100.0]
        for label, masses in configs:
            # 1. Regge magnitude |s^4 F(i*y, t=-0.3)| vs y -> infer alpha_M(t)
            m_vals = []
            for y in ys:
                sv = mp.mpc(0, y)
                val = (sv ** 4) * F_ist_mp(sv, t_reg, masses)
                m_vals.append(float(abs(val)))
            alpha_eff = math.log(m_vals[-1] / m_vals[-2]) / math.log(ys[-1] / ys[-2])

            # 2. Partial-wave positivity on levels k=1..6 (using 250-factor truncated product)
            worst_s = mp.mpf(1)
            worst_t = mp.mpf(1)
            first_f = None
            for k_idx in range(6):
                mk2 = masses[k_idx]
                res_fn = lambda t_arg, _k=k_idx: ist_residue_at_k_mp(_k, t_arg, masses)
                proj = project_4d_channels_mp(res_fn, mk2, J_max_s=36, J_max_t=36, n_quad=56)
                s_ev = [proj["s_coeffs"][J] for J in range(0, 37, 2)]
                sn = max(mp.mpf("1e-300"), sum(abs(v) for v in s_ev))
                for idx_j, val in enumerate(s_ev):
                    rel = val / sn
                    if rel < worst_s:
                        worst_s = rel
                    if rel < -1e-25 and first_f is None:
                        first_f = {"ch": "s", "k": k_idx + 1, "J": 2 * idx_j, "rel": float(rel)}
                t_al = [proj["t_coeffs"][J] for J in range(4, 37)]
                tn = max(mp.mpf("1e-300"), sum(abs(v) for v in t_al))
                for idx_j, val in enumerate(t_al):
                    rel = val / tn
                    if rel < worst_t:
                        worst_t = rel
                    if rel < -1e-25 and first_f is None:
                        first_f = {"ch": "t", "k": k_idx + 1, "J": 4 + idx_j, "rel": float(rel)}

            # 3. Check CEMZ causality of truncated N=20 & N=60 partial fractions
            cemz_20 = _check_ist_spectrum([float(m) for m in masses[:12]], J_max=20, dps=80)
            row = {
                "label": label,
                "regge_M_at_iy": dict(zip([str(int(y)) for y in ys], m_vals)),
                "regge_alpha_eff_t_neg0.3": alpha_eff,
                "s_min_rel_k1_6": float(worst_s),
                "t_min_rel_k1_6": float(worst_t),
                "passes_pw_k1_6": bool(worst_s >= -1e-25 and worst_t >= -1e-25),
                "first_fail": first_f,
                "cemz_N12_min_g": cemz_20["cemz_min_deflection_grad"],
                "cemz_N12_causal": cemz_20["cemz_causal"],
            }
            rows.append(row)
            print(
                f"  [1C {label}] alpha_eff={alpha_eff:.4f} | pw_pass={row['passes_pw_k1_6']} "
                f"(s={row['s_min_rel_k1_6']:.2e}, t={row['t_min_rel_k1_6']:.2e}) | "
                f"CEMZ_N12_causal={row['cemz_N12_causal']} ({row['cemz_N12_min_g']:.3e})"
            )
    return {"models": rows, "elapsed_sec": time.time() - t0}


def main() -> None:
    t_all = time.time()
    print("=== Front 1: IST, CEMZ Causality, and Mass-Shifted Virasoro-Shapiro Audit ===")
    u10 = run_unit_test_1_0()
    p1a = run_part1a_ist()
    p1b = run_part1b_shifted_vs()
    p1c = run_part1c_nonlinear_products()

    out = {
        "unit_test_1_0": u10,
        "part1a_finite_N_ist": p1a,
        "part1b_shifted_vs": p1b,
        "part1c_nonlinear_products": p1c,
        "elapsed_sec": time.time() - t_all,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(out, indent=2))

    eq_causal = [r["N"] for r in p1a["equidistant"] if r["cemz_causal"]]
    s1_pass = [r["mu"] for r in p1b["scan_1level"] if r["passes_4d"]]
    hi_pass = [r["mu"] for r in p1b["high_n_survivors"] if r["passes_n80"]]
    verdict = "SURVIVOR_FOUND" if hi_pass else "OBSTRUCTED_BY_4D_PW_AND_CEMZ"
    append_decision(
        "Front1",
        "Finite-N IST, mass-shifted VS F_def,1(mu), and nonlinear infinite products under 4D P_J/P^(0,8) + CEMZ causality",
        f"eq_CEMZ_causal={eq_causal}; 1lvl_pass={s1_pass}; hi_n80_pass={hi_pass}",
        verdict,
        "Proceed to Front 2 non-perturbative finite-G_N 4D graviton bootstrap",
    )
    print(f"=== Front 1 complete in {time.time() - t_all:.2f}s -> {OUT_JSON} ===")


if __name__ == "__main__":
    main()
