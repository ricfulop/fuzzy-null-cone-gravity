#!/usr/bin/env python3
"""Exact 110-digit amplitude and residue families for Attack 3.

Covers:
  Controls:
    - TypeII_VS (Virasoro-Shapiro closed superstring, 8*pi*G = 1)
    - Heterotic_String (2201.06602 Eq. 4.2, p = 1, tachyon-free)
    - Bosonic_String (2201.06602 Eq. 4.2, p = 2, tachyon-subtracted benchmark)

  Group (a) -- Non-ultrasoft power-law hard scattering & q-deformed families:
    - M_lambda_rho (2408.03362 Eqs. 6, 7, 9, 10, 12, 23, 24, 29)
    - Rational_stu_pole (2408.03362 Eq. 26) & Scalar_exchange_limit (Eq. 25)
    - H_gamma_pow: F_VS + c * H_gamma^(m) using O(n) exact recurrence res_H_gam_fast
    - Coon_q_double_copy: shifted 0 < q < 1 (coon_sq & coon_klt), dual-resonant q > 1,
      and exact Baker-Coon-Romans 5-pt Eq. (A13) {3 phi 2} kernel

  Group (b) -- D=4-exclusive negative/alternating satellites & 3-scale sandwiches:
    - Subleading_Sat_Skm: individual S_{k, k+m} & LP-optimized alternating shift
    - Sandwich_3scale_VS: (+, -, +) Regge-rescued 3-scale VS combinations
    - NonSUSY_Deformed_Het / NonSUSY_Deformed_Bos: f_{Het/Bos} + c * S_{2,4}

  Group (c) -- Curved, split, fine-structure & accumulation-point spectra:
    - Bespoke_Eq9 (2508.09246 Eq. 9)
    - Curved_PowerLaw (mu(n) = n^gamma)
    - Fine_Structure_SZ (mu(n) = (n + eta n^{1/4})/(1+eta) and n + eta ln n)
    - Accumulation_Point (mu(n) = 1 + Delta*(1 - n^{-p}))
    - Doublet_Split_VS (signed & equal-weight positive split-scale VS + 6-pt defect)
"""

from __future__ import annotations

from typing import Callable, Dict, List, Optional, Sequence, Tuple

import mpmath as mp

from mp_core import (
    F_VS_mp,
    extract_eft_wilsons_mp,
    hurwitz_tail_mp,
    make_5pt_kin_pole_s12,
    res_M5_VS_dp_s12_n_s45_1,
    spinor_mp,
    vs_2x2_residues_closed,
    vs_res_at,
    _s_pair_list,
)


# ---------------------------------------------------------------------------
# Controls: Type II VS, Heterotic (p=1), Bosonic (p=2)
# ---------------------------------------------------------------------------


def res_vs_mp(n: int, t: mp.mpf) -> mp.mpf:
    """Exact s=n residue of (-F_VS) = [prod_{j=1}^{n-1} (t+j) / n!]^2."""
    p = mp.mpf(1)
    for j in range(1, n):
        p *= t + j
    return (p / mp.factorial(n)) ** 2


def res_string_Xp_s_mp(n: int, t: mp.mpf, p_pow: int) -> mp.mpf:
    """s-channel residue of (-F_VS * X^p) with X = 1 - tu/(1+s) = 1 + t(n+t)/(n+1)."""
    x_fac = 1 + t * (n + t) / (n + 1)
    return res_vs_mp(n, t) * (x_fac ** p_pow)


def res_string_Xp_t_mp(n: int, s: mp.mpf, p_pow: int) -> mp.mpf:
    """t-channel residue of (-F_VS * X^p) at t=n (polynomial in s of degree 2n-2 for n>=2, 0 for n=1)."""
    if n == 1:
        return mp.mpf(2 ** p_pow)
    p = mp.mpf(1)
    for j in range(2, n):
        p *= s + j
    base = (p / mp.factorial(n)) ** 2
    lin = 1 + n * n + (n + 1) * s
    if p_pow == 1:
        return base * (s + 1) * lin
    if p_pow == 2:
        return base * (lin * lin)
    raise ValueError(f"Unsupported p_pow={p_pow}")


def eval_het_mp(s: mp.mpf | mp.mpc, t: mp.mpf | mp.mpc) -> mp.mpf | mp.mpc:
    u = -s - t
    return F_VS_mp(s, t) * (1 - t * u / (1 + s))


def eval_bos_mp(s: mp.mpf | mp.mpc, t: mp.mpf | mp.mpc) -> mp.mpf | mp.mpc:
    u = -s - t
    return F_VS_mp(s, t) * ((1 - t * u / (1 + s)) ** 2)


# ---------------------------------------------------------------------------
# Group (a1): Cheung-Hillman-Remmen 2408.03362 M_{lambda, rho} & Limits
# ---------------------------------------------------------------------------


def mu_M_lam(n: int, lam: mp.mpf | str | float) -> mp.mpf:
    lm = mp.mpf(lam)
    return (mp.mpf(n) + lm - 1) / lm


def rho_star_M_lam(lam: mp.mpf | str | float) -> mp.mpf:
    lm = mp.mpf(lam)
    return (3 * lm - 1) / (2 * lm)


def res_M_lam_rho_mp(n: int, t: mp.mpf, lam: mp.mpf | str | float, rho: mp.mpf | str | float = "1") -> mp.mpf:
    """Exact s=mu(n) residue of M_{lambda, rho}/rho^2 (Eq. 7 normalized to 8*pi*G=1)."""
    lm, rh = mp.mpf(lam), mp.mpf(rho)
    if n == 1:
        return mp.mpf(1) / (rh * rh)
    num = mp.mpf(1)
    den = mp.mpf(1)
    a0 = (1 + lm) / 2 + lm * t
    b0 = (1 + 3 * lm) / 2
    for j in range(n - 1):
        num *= a0 + j
        den *= b0 + j
    return ((num / den) ** 2) / (rh * rh)


def eval_M_lam_rho_mp(
    s: mp.mpf | mp.mpc,
    t: mp.mpf | mp.mpc,
    lam: mp.mpf | str | float,
    rho: mp.mpf | str | float = "1",
    dps: int = 110,
    N_cut: Optional[int] = None,
    K_fit: int = 28,
) -> mp.mpc:
    """Evaluate f_{lam, rho}(s, t, u) = M_{lam, rho}/rho^2 via 2408.03362 Eq. 10 + Hurwitz k^-3 tail."""
    with mp.workdps(dps + 35):
        sv, tv = mp.mpc(s), mp.mpc(t)
        uv = -sv - tv
        lm, rh = mp.mpf(lam), mp.mpf(rho)
        m_scale = float(lm * max(abs(sv), abs(tv), abs(uv)))
        n_cut = N_cut if N_cut is not None else max(240, int(6.0 * m_scale) + 120)
        three_lm1 = 3 * lm - 1
        m0 = (
            mp.gamma(lm - lm * sv)
            * mp.gamma(lm - lm * tv)
            * mp.gamma(lm - lm * uv)
            / (mp.gamma(2 * lm + lm * sv) * mp.gamma(2 * lm + lm * tv) * mp.gamma(2 * lm + lm * uv))
        )
        tot = (rh * rh) / (sv * tv * uv) + (mp.gamma(3 * lm + 1) / 3) * m0
        if three_lm1 == 0:
            res = tot / (rh * rh)
        else:
            pref_num = lm * (three_lm1 ** 2) * mp.gamma(3 * lm)
            samples: List[Tuple[int, mp.mpc]] = []
            mk = m0
            for k in range(1, n_cut + K_fit):
                km1 = k - 1
                mk *= (
                    (km1 + lm - lm * sv)
                    * (km1 + lm - lm * tv)
                    * (km1 + lm - lm * uv)
                    / ((km1 + 2 * lm + lm * sv) * (km1 + 2 * lm + lm * tv) * (km1 + 2 * lm + lm * uv))
                )
                if k > 1:
                    pref_num *= (three_lm1 + km1) / k
                term = (pref_num / (three_lm1 + 2 * k)) * mk
                if k < n_cut:
                    tot += term
                else:
                    samples.append((k, term))
            tail = hurwitz_tail_mp(samples, 3, n_cut, dps=dps + 10)
            res = (tot + tail) / (rh * rh)
    with mp.workdps(dps):
        return +res


def g0_M_lam_rho_mp(
    lam: mp.mpf | str | float,
    rho: mp.mpf | str | float = "1",
    dps: int = 110,
    N_cut: int = 260,
    K_fit: int = 32,
) -> mp.mpf:
    """Exact EFT g0(lam, rho) from 2408.03362 Eq. 12: 2/rho^2 * sum_{n>=1} R_lam(n,0)/mu(n)."""
    with mp.workdps(dps + 35):
        lm, rh = mp.mpf(lam), mp.mpf(rho)
        a0 = (1 + lm) / 2
        b0 = (1 + 3 * lm) / 2
        ratio = mp.mpf(1)
        tot = mp.mpf(0)
        samples: List[Tuple[int, mp.mpf]] = []
        for n in range(1, N_cut + K_fit):
            if n > 1:
                ratio *= (a0 + (n - 2)) / (b0 + (n - 2))
            mu_n = (mp.mpf(n) + lm - 1) / lm
            term = 2 * (ratio * ratio) / mu_n
            if n < N_cut:
                tot += term
            else:
                samples.append((n, term))
        tail = hurwitz_tail_mp(samples, 2 * lm + 1, N_cut, dps=dps + 10)
        val = (tot + tail) / (rh * rh)
    with mp.workdps(dps):
        return +val


def g2_g3_M_lam_rho_mp(
    lam: mp.mpf | str | float,
    rho: mp.mpf | str | float = "1",
    dps: int = 110,
    N_cut: int = 260,
    K_fit: int = 28,
) -> Tuple[mp.mpf, mp.mpf]:
    """Exact g2 and g3 from 2408.03362 Eqs. 14 & 18 normalized by rho^2."""
    with mp.workdps(dps + 35):
        lm, rh = mp.mpf(lam), mp.mpf(rho)
        a0 = (1 + lm) / 2
        b0 = (1 + 3 * lm) / 2
        ratio = mp.mpf(1)
        # g2 term ~ n^{-(2*lam + 3)}, g3 term = 3*R(n,0)/mu^4 - 2*R'(n,0)/mu^3 ~ n^{-(2*lam + 4)}
        sum_g2 = mp.mpf(0)
        sum_g3 = mp.mpf(0)
        harm_sum = mp.mpf(0)
        samp_g2: List[Tuple[int, mp.mpf]] = []
        samp_g3: List[Tuple[int, mp.mpf]] = []
        for n in range(1, N_cut + K_fit):
            if n > 1:
                ratio *= (a0 + (n - 2)) / (b0 + (n - 2))
                harm_sum += 1 / (a0 + (n - 2))
            r0 = ratio * ratio
            dr0 = 2 * lm * harm_sum * r0
            mu_n = (mp.mpf(n) + lm - 1) / lm
            t2 = r0 / (mu_n ** 3)
            t3 = 3 * r0 / (mu_n ** 4) - 2 * dr0 / (mu_n ** 3)
            if n < N_cut:
                sum_g2 += t2
                sum_g3 += t3
            else:
                samp_g2.append((n, t2))
                samp_g3.append((n, t3))
        tail2 = hurwitz_tail_mp(samp_g2, 2 * lm + 3, N_cut, dps=dps + 10)
        tail3 = hurwitz_tail_mp(samp_g3, 2 * lm + 4, N_cut, dps=dps + 10)
        inv_rho2 = 1 / (rh * rh)
        g2 = (sum_g2 + tail2) * inv_rho2
        g3 = (sum_g3 + tail3) * inv_rho2
    with mp.workdps(dps):
        return +g2, +g3


def delta_arc_M_lam(lam: mp.mpf | str | float, rho: mp.mpf | str | float, p2: mp.mpf | str | float) -> mp.mpf:
    """Exact s^2 Regge arc deficit at fixed t = -p^2 from 2408.03362 Eq. 23 (normalized by rho^2)."""
    lm, rh, p2m = mp.mpf(lam), mp.mpf(rho), mp.mpf(p2)
    return 1 / p2m - ((3 * lm - 1) ** 2) / (4 * lm * rh * rh * (lm - 1 + lm * p2m))


def eval_A_lam_planar_mp(
    s: mp.mpf | mp.mpc,
    t: mp.mpf | mp.mpc,
    lam: mp.mpf | str | float,
    rho: mp.mpf | str | float = "1",
    dps: int = 110,
    N_cut: int = 240,
    K_fit: int = 32,
) -> mp.mpc:
    """Evaluate planar A_{lambda, rho}(s, t) from 2408.03362 Eq. 29."""
    with mp.workdps(dps + 35):
        sv, tv = mp.mpc(s), mp.mpc(t)
        lm, rh = mp.mpf(lam), mp.mpf(rho)
        pref = lm * mp.gamma(lm - lm * sv) * mp.gamma(lm - lm * tv) / mp.gamma(2 * lm - lm * sv - lm * tv)
        a = lm * (1 - sv)
        b = lm * (1 - tv)
        c = (3 * lm - 1) / 2
        d = lm * (2 - sv - tv)
        e = (3 * lm + 1) / 2
        term = mp.mpc(1)
        tot = term
        samples: List[Tuple[int, mp.mpc]] = []
        for k in range(1, N_cut + K_fit):
            km1 = k - 1
            term *= (a + km1) * (b + km1) * (c + km1) / ((d + km1) * (e + km1) * k)
            if k < N_cut:
                tot += term
            else:
                samples.append((k, term))
        tail = hurwitz_tail_mp(samples, 2, N_cut, dps=dps + 10)
        res = -rh / (sv * tv) + pref * (tot + tail)
    with mp.workdps(dps):
        return +res


def eval_bcj_klt_defect_M_lam(
    lam: mp.mpf | str | float,
    rho: mp.mpf | str | float = "1",
    s_val: str = "-0.37",
    t_val: str = "-0.29",
    dps: int = 110,
) -> Dict[str, float]:
    """Measure 4-pt BCJ crossing defect and KLT mismatch of planar A_{lambda} vs M_{lambda, rho}."""
    with mp.workdps(dps):
        sv, tv = mp.mpf(s_val), mp.mpf(t_val)
        uv = -sv - tv
        lm, rh = mp.mpf(lam), mp.mpf(rho)
        al_s = lm * sv + (1 - lm)
        al_t = lm * tv + (1 - lm)
        asu = eval_A_lam_planar_mp(sv, uv, lm, rh, dps=dps) / rh
        atu = eval_A_lam_planar_mp(tv, uv, lm, rh, dps=dps) / rh
        ast = eval_A_lam_planar_mp(sv, tv, lm, rh, dps=dps) / rh
        bcj_lhs = mp.sin(mp.pi * al_s) * asu
        bcj_rhs = mp.sin(mp.pi * al_t) * atu
        bcj_defect = abs(bcj_lhs / bcj_rhs - 1)
        m4_klt_s = (mp.sin(mp.pi * al_s) / (lm * mp.pi)) * ast * asu
        m4_klt_t = (mp.sin(mp.pi * al_t) / (lm * mp.pi)) * ast * atu
        m4_exact = eval_M_lam_rho_mp(sv, tv, lm, rh, dps=dps)
        return {
            "bcj_rel_defect": float(bcj_defect),
            "klt_crossing_rel_defect": float(abs(m4_klt_s - m4_klt_t) / abs(m4_exact)),
            "klt_vs_m_lam_rel_diff": float(abs(m4_klt_s - m4_exact) / abs(m4_exact)),
        }


# ---------------------------------------------------------------------------
# Group (a2): Subleading Satellites S_{k, k+m} & Hypergeometric H_gamma^(m)
# ---------------------------------------------------------------------------


def res_Skm_fast(n: int, t: mp.mpf, k: int, m: int) -> mp.mpf:
    """Exact -Res_{s=n} S_{k, k+m}(s, t, -n-t) for n >= k >= m >= 1."""
    if n < k:
        return mp.mpf(0)
    if n < m:
        return mp.mpf(0)
    p1 = mp.mpf(1)
    for j in range(k + m, k + n):
        p1 *= t + j
    p2 = mp.mpf(1)
    for j in range(1 - k, n - k - m + 1):
        p2 *= t + j
    denom = mp.factorial(n - k) * mp.factorial(n + k + m - 1)
    sgn = 1 if (k % 2 == 0) else -1
    return sgn * p1 * p2 / denom


def res_H_gam_fast(n: int, t: mp.mpf, gamma: mp.mpf | str | float, m: int = 2) -> mp.mpf:
    """O(n) exact -Res_{s=n} H_gamma^(m)(s, t, -n-t) with H_gamma^(m) = sum_{k>=2} ((gamma)_{k-2}/(k-2)!) S_{k, k+m}."""
    if n < max(2, m):
        return mp.mpf(0)
    gam = mp.mpf(gamma)
    # Safe fallback for exact or near-integer t (e.g. t = 0 in zero-sum identity) where (t + j) vanishes
    if abs(t - mp.nint(t)) < mp.mpf("1e-20"):
        tot = mp.mpf(0)
        rf_g = mp.mpf(1)
        for k in range(2, n + 1):
            if k > 2:
                rf_g *= (gam + k - 3) / (k - 2)
            tot += rf_g * res_Skm_fast(n, t, k, m)
        return tot
    p1 = mp.mpf(1)
    for j in range(2 + m, 2 + n):
        p1 *= t + j
    p2 = mp.mpf(1)
    for j in range(-1, n - 2 - m + 1):
        p2 *= t + j
    inv_denom = mp.mpf(1) / (mp.factorial(n - 2) * mp.factorial(n + m + 1))
    rf_g = mp.mpf(1)
    tot = rf_g * p1 * p2 * inv_denom
    if n == max(2, m):
        return tot
    sgn = 1
    for k in range(3, n + 1):
        sgn = -sgn
        rf_g *= (gam + k - 3) / (k - 2)
        inv_denom *= mp.mpf(n - k + 1) / (n + k + m - 1)
        p1 *= (t + k + n - 1) / (t + k + m - 1)
        p2 *= (t + 1 - k) / (t + n - k - m + 1)
        tot += sgn * rf_g * p1 * p2 * inv_denom
    return tot


def res_m2_bundle_fast(n: int, t: mp.mpf, gammas: Sequence[str] = ("0.5", "1.0", "2.0", "3.0")) -> Dict[str, mp.mpf]:
    """Compute exact m=2 residues for S_{2,4}, S_{3,5}, S_{4,6} and H_gamma^(2) for all gammas in one O(n) pass."""
    res: Dict[str, mp.mpf] = {"S_2_4": mp.mpf(0), "S_3_5": mp.mpf(0), "S_4_6": mp.mpf(0)}
    for g in gammas:
        res[f"H_{g}"] = mp.mpf(0)
    if n < 2:
        return res
    g_mp = [mp.mpf(g) for g in gammas]
    rf_g = [mp.mpf(1) for _ in gammas]
    p1 = mp.mpf(1)
    for j in range(4, 2 + n):
        p1 *= t + j
    p2 = mp.mpf(1)
    for j in range(-1, n - 3):
        p2 *= t + j
    inv_denom = mp.mpf(1) / (mp.factorial(n - 2) * mp.factorial(n + 3))
    term_k = p1 * p2 * inv_denom
    res["S_2_4"] = term_k
    h_acc = [term_k for _ in gammas]
    if n > 2:
        sgn = 1
        for k in range(3, n + 1):
            sgn = -sgn
            inv_denom *= mp.mpf(n - k + 1) / (n + k + 1)
            p1 *= (t + k + n - 1) / (t + k + 1)
            p2 *= (t + 1 - k) / (t + n - k - 1)
            term_k = sgn * p1 * p2 * inv_denom
            if k == 3:
                res["S_3_5"] = term_k
            elif k == 4:
                res["S_4_6"] = term_k
            km2 = k - 2
            km3 = k - 3
            for gi, gm in enumerate(g_mp):
                rf_g[gi] *= (gm + km3) / km2
                h_acc[gi] += rf_g[gi] * term_k
    for g, val in zip(gammas, h_acc):
        res[f"H_{g}"] = val
    return res


def eval_Skm_mp(s: mp.mpf | mp.mpc, t: mp.mpf | mp.mpc, k: int, m: int) -> mp.mpc:
    sv, tv = mp.mpc(s), mp.mpc(t)
    uv = -sv - tv
    return (
        mp.gamma(k - sv)
        * mp.gamma(k - tv)
        * mp.gamma(k - uv)
        / (mp.gamma(k + m + sv) * mp.gamma(k + m + tv) * mp.gamma(k + m + uv))
    )


def eval_H_gam_mp(
    s: mp.mpf | mp.mpc,
    t: mp.mpf | mp.mpc,
    gamma: mp.mpf | str | float,
    m: int = 2,
    dps: int = 110,
    N_cut: Optional[int] = None,
    K_fit: int = 24,
) -> mp.mpc:
    """Evaluate H_gamma^(m)(s, t, u) summing past saddle k ~ |s|^{3/2} + Hurwitz tail k^{gamma - 3m - 2}."""
    with mp.workdps(dps + 40):
        sv, tv = mp.mpc(s), mp.mpc(t)
        uv = -sv - tv
        gam = mp.mpf(gamma)
        n_cut = N_cut if N_cut is not None else max(220, int(2.6 * float(abs(sv) ** 1.5)) + 110)
        term = eval_Skm_mp(sv, tv, 2, m)
        tot = term
        samples: List[Tuple[int, mp.mpc]] = []
        for j in range(1, n_cut + K_fit):
            k = 2 + j - 1
            term *= (
                (gam + j - 1)
                / j
                * ((k - sv) * (k - tv) * (k - uv))
                / ((k + m + sv) * (k + m + tv) * (k + m + uv))
            )
            k_curr = k + 1
            if j < n_cut:
                tot += term
            else:
                samples.append((k_curr, term))
        alpha0 = 3 * m + 1 - gam
        tail = hurwitz_tail_mp(samples, alpha0, 2 + n_cut, dps=dps + 10)
        res = tot + tail
    with mp.workdps(dps):
        return +res


# ---------------------------------------------------------------------------
# Group (a3): Coon q-Deformed Double Copies & Baker-Coon-Romans 5-pt (App. D)
# ---------------------------------------------------------------------------


def q_num_mp(x: mp.mpf | mp.mpc | int, q: mp.mpf | str | float) -> mp.mpf | mp.mpc:
    qm = mp.mpf(q)
    xm = mp.mpc(x) if isinstance(x, (complex, mp.mpc)) else mp.mpf(x)
    if qm == 1:
        return xm
    return (1 - mp.power(qm, xm)) / (1 - qm)


def alpha_q_mp(t: mp.mpf | mp.mpc | int, q: mp.mpf | str | float) -> mp.mpf | mp.mpc:
    qm = mp.mpf(q)
    tm = mp.mpc(t) if isinstance(t, (complex, mp.mpc)) else mp.mpf(t)
    if qm == 1:
        return tm
    return mp.log(1 + (qm - 1) * tm) / mp.log(qm)


def res_coon_sq_mp(
    n: int,
    t: mp.mpf,
    q: mp.mpf | str | float,
    delta: mp.mpf | str | float = "0",
    symmetrize_tu: bool = False,
) -> mp.mpf:
    """Shifted Coon graviton residue at mu(n) = [n]_q normalized at n=1 to 1."""
    qm, dm = mp.mpf(q), mp.mpf(delta)
    if n == 1:
        return mp.mpf(1)
    if not symmetrize_tu:
        num = mp.mpf(1)
        den = mp.mpf(1)
        for r in range(1, n):
            neg_rq = q_num_mp(-r, qm)
            num *= t + dm - neg_rq
            den *= 1 + dm - neg_rq
        return (num / den) ** 2
    # Crossing-symmetrized KLT-like product enforcing t <-> -mu(n) - t:
    mu_n = q_num_mp(n, qm)
    u_t = -mu_n - t
    p_t = mp.mpf(1)
    p_u = mp.mpf(1)
    den = mp.mpf(1)
    for r in range(1, n):
        neg_rq = q_num_mp(-r, qm)
        p_t *= t + dm - neg_rq
        p_u *= u_t + dm - neg_rq
        den *= (1 + dm - neg_rq) * (-mu_n - 1 + dm - neg_rq)
    return abs(p_t * p_u / den)


def res_coon_klt_product_mp(n: int, t: mp.mpf, q: mp.mpf | str | float) -> mp.mpf:
    """Raw asymmetric KLT product prod_{r=1}^{n-1} (t - [-r]_q)(u - [-r]_q) with u = -[n]_q - t."""
    qm = mp.mpf(q)
    if n == 1:
        return mp.mpf(1)
    mu_n = q_num_mp(n, qm)
    u_t = -mu_n - t
    num = mp.mpf(1)
    den = mp.mpf(1)
    for r in range(1, n):
        neg_rq = q_num_mp(-r, qm)
        num *= (t - neg_rq) * (u_t - neg_rq)
        den *= (0 - neg_rq) * (-mu_n - neg_rq)
    sgn = 1 if ((n - 1) % 2 == 0) else -1
    # Note at t=0: normalized to positive value at t=-mu_n/2 to isolate shape zeroes cleanly
    return sgn * num / abs(den)


def phi32_terminating_mp(
    a1: mp.mpf, a2: mp.mpf, a3: mp.mpf, b1: mp.mpf, b2: mp.mpf, q: mp.mpf, n_terms: int
) -> mp.mpf:
    term = mp.mpf(1)
    tot = term
    qk = mp.mpf(1)
    for _ in range(1, n_terms + 1):
        term *= (
            (1 - a1 * qk)
            * (1 - a2 * qk)
            * (1 - a3 * qk)
            * q
            / ((1 - b1 * qk) * (1 - b2 * qk) * (1 - q * qk))
        )
        tot += term
        qk *= q
    return tot


def R_qstr5_mp(
    n1: int, n2: int, t23: mp.mpf, t34: mp.mpf, t51: mp.mpf, q: mp.mpf | str | float
) -> mp.mpf:
    """Exact 2508.09246 Eq. (A13) 5-point q-deformed residue at (s1=[n1]_q, s2=[n2]_q)."""
    qm = mp.mpf(q)
    a23 = alpha_q_mp(t23, qm)
    a34 = alpha_q_mp(t34, qm)
    a51 = alpha_q_mp(t51, qm)
    gf = mp.mpf(1)
    for j in range(1, n1 + 1):
        gf *= q_num_mp(-a23 - j, qm) / q_num_mp(j, qm)
    for j in range(1, n2 + 1):
        gf *= q_num_mp(-a34 - j, qm) / q_num_mp(j, qm)
    qp = mp.mpf(1) if qm == 1 else mp.power(qm, (n1 * (n1 + 3) + n2 * (n2 + 3)) / mp.mpf(2) + n1 * a23 + n2 * a34)
    if qm == 1:
        p32 = mp.hyper([-n1, -n2, a51 - a23 - a34], [-n1 - a23, -n2 - a34], 1)
    else:
        p32 = phi32_terminating_mp(
            mp.power(qm, -n1),
            mp.power(qm, -n2),
            mp.power(qm, a51 - a23 - a34),
            mp.power(qm, -n1 - a23),
            mp.power(qm, -n2 - a34),
            qm,
            min(n1, n2),
        )
    return ((-1) ** (n1 + n2)) * qp * gf * p32


def eval_A4_q_lt1_mp(s: mp.mpf, t: mp.mpf, q: mp.mpf, n_max: int = 320) -> mp.mpf:
    """Superstring-normalized 4-pt Coon amplitude (1/(q-shifted) * A_Coon) for 0 < q < 1."""
    def q_poch_inf(a: mp.mpf) -> mp.mpf:
        p = mp.mpf(1)
        qk = mp.mpf(1)
        for _ in range(n_max):
            val = a * qk
            p *= 1 - val
            qk *= q
            if abs(val) < mp.mp.eps * 16:
                break
        return p

    def gamma_q_lt1(x: mp.mpf) -> mp.mpf:
        return q_poch_inf(q) / q_poch_inf(mp.power(q, x)) * mp.power(1 - q, 1 - x)

    as_v = alpha_q_mp(s, q)
    at_v = alpha_q_mp(t, q)
    au_v = alpha_q_mp(-s - t, q)
    # Superstring denominator shifts Gamma_q(1 - a_s - a_t) -> reduces to -Gamma(-s)Gamma(-t)/Gamma(1-s-t) at q=1
    return -mp.power(q, as_v * at_v) * gamma_q_lt1(-as_v) * gamma_q_lt1(-at_v) / gamma_q_lt1(1 - as_v - at_v)


def coon_gate3_defects_mp(q_str: str, dps: int = 80) -> Dict[str, float]:
    """Compute exact 4-pt & 5-pt KLT/BCJ obstruction witnesses for Coon at q != 1."""
    with mp.workdps(dps):
        qm = mp.mpf(q_str)
        # 1. Algebraic 4-pt t<->u KLT zero asymmetry at level n=2, r=1: |(-[2]_q - [-1]_q) - [-1]_q|
        u_partner = -q_num_mp(2, qm) - q_num_mp(-1, qm)
        zero_asym = abs(u_partner - q_num_mp(-1, qm))

        # 2. 5-pt cyclic verification of 2508.09246 Eq. (A13) open-string scalar residue
        def minus_k_q(k: int, eps: str) -> mp.mpf:
            return q_num_mp(-mp.mpf(k) + mp.mpf(eps), qm)

        def dom_D(ka: int, kb: int, kc: int) -> List[Tuple[int, int]]:
            return [(n1, n2) for n1 in range(kc - kb) for n2 in range(kc - ka) if -kb < n1 - n2 < ka]

        k1, k2, k3, k4, k5 = 7, 2, 3, 2, 7
        lhs = sum(
            R_qstr5_mp(n1, n2, minus_k_q(k2, "1e-29"), minus_k_q(k3, "1.3e-29"), minus_k_q(k5, "1.7e-29"), qm)
            / ((q_num_mp(n1, qm) - q_num_mp(-k1, qm)) * (q_num_mp(n2, qm) - q_num_mp(-k4, qm)))
            for n1, n2 in dom_D(k2, k3, k5)
        )
        rhs = sum(
            R_qstr5_mp(n1, n2, minus_k_q(k3, "1.3e-29"), minus_k_q(k4, "1.1e-29"), minus_k_q(k1, "1.7e-29"), qm)
            / ((q_num_mp(n1, qm) - q_num_mp(-k2, qm)) * (q_num_mp(n2, qm) - q_num_mp(-k5, qm)))
            for n1, n2 in dom_D(k3, k4, k1)
        )
        planar_cyclic_err = abs(lhs - rhs) / abs(lhs)

        # 3. 5-pt nonlinear Regge momentum-conservation breaking & KLT double-residue s34 anomaly
        ps_a = make_5pt_kin_pole_s12(q_num_mp(2, qm), mp.mpf("0.31"), mp.mpf("-0.37"), mp.mpf("1.0"))
        ps_b = make_5pt_kin_pole_s12(q_num_mp(2, qm), mp.mpf("0.31"), mp.mpf("-1.13"), mp.mpf("1.0"))
        s12 = mp.re(_s_pair_list(ps_a, 0, 1, mp.mpf(1)))
        s23 = mp.re(_s_pair_list(ps_a, 1, 2, mp.mpf(1)))
        s13 = mp.re(_s_pair_list(ps_a, 0, 2, mp.mpf(1)))
        s45 = mp.re(_s_pair_list(ps_a, 3, 4, mp.mpf(1)))
        mandelstam_defect = abs(
            alpha_q_mp(s12, qm) + alpha_q_mp(s23, qm) + alpha_q_mp(s13, qm) - alpha_q_mp(s45, qm)
        )

        def q_5pt_klt_proxy(ps: List[List[mp.mpc]]) -> mp.mpf:
            s23p = mp.re(_s_pair_list(ps, 1, 2, mp.mpf(1)))
            s34p = mp.re(_s_pair_list(ps, 2, 3, mp.mpf(1)))
            s51p = mp.re(_s_pair_list(ps, 4, 0, mp.mpf(1)))
            # Evaluate planar double residue at n1=2, n2=1 with superstring kinematics shifts:
            return abs(R_qstr5_mp(2, 1, s23p - 1, s34p, s51p - 1, qm))

        va = q_5pt_klt_proxy(ps_a)
        vb = q_5pt_klt_proxy(ps_b)
        s34_klt_defect = abs(va - vb) / abs(va)

        out = {
            "q": float(qm),
            "klt_4pt_tu_zero_asymmetry": float(zero_asym),
            "eq_a13_5pt_planar_cyclic_rel_err": float(planar_cyclic_err),
            "alpha_q_5pt_mandelstam_defect": float(mandelstam_defect),
            "eq_a13_n2_n1_s34_klt_variation": float(s34_klt_defect),
        }
        if qm < 1:
            s0, t0 = mp.mpf("-0.37"), mp.mpf("-0.29")
            u0 = -s0 - t0
            lhs4 = mp.sin(mp.pi * alpha_q_mp(s0, qm)) * eval_A4_q_lt1_mp(s0, u0, qm)
            rhs4 = mp.sin(mp.pi * alpha_q_mp(t0, qm)) * eval_A4_q_lt1_mp(t0, u0, qm)
            out["bcj_4pt_rel_defect"] = float(abs(lhs4 / rhs4 - 1))
        elif qm > 1:
            out["t_branch_point"] = float(-1 / (qm - 1))
        return out


# ---------------------------------------------------------------------------
# Group (c): Bespoke Eq. 9, Curved Power-Law, Fine-Structure, Accumulation, Doublet
# ---------------------------------------------------------------------------


def mu_bespoke_eq9(n: int, delta: mp.mpf | str | float) -> mp.mpf:
    dm = mp.mpf(delta)
    return ((dm + n) / (dm + 1)) ** 2


def res_bespoke_eq9_mp(n: int, t: mp.mpf, delta: mp.mpf | str | float) -> mp.mpf:
    """Exact squared 2508.09246 Eq. 9 residue scaled so mu(1)=1."""
    dm = mp.mpf(delta)
    t_tilde = ((dm + 1) ** 2) * t
    if t_tilde >= 0:
        sqt = mp.sqrt(t_tilde)
        def rstr(x: mp.mpf) -> mp.mpf:
            p = mp.mpf(1)
            for r in range(1, n + 1):
                p *= x + r
            return p / mp.factorial(n)
        amp = 2 * (n + dm) * (rstr(-dm + sqt) + rstr(-dm - sqt))
        return amp * amp
    isqt = mp.mpc(0, mp.sqrt(-t_tilde))
    p = mp.mpc(1)
    for r in range(1, n + 1):
        p *= -dm + isqt + r
    amp_c = 2 * (n + dm) * 2 * mp.re(p) / mp.factorial(n)
    return amp_c * amp_c


def mu_power_law(n: int, gamma: mp.mpf | str | float) -> mp.mpf:
    return mp.power(mp.mpf(n), mp.mpf(gamma))


def mu_fine_structure_sz(n: int, eta: mp.mpf | str | float, mode: str = "quarter") -> mp.mpf:
    em = mp.mpf(eta)
    nf = mp.mpf(n)
    if mode == "quarter":
        return (nf + em * mp.power(nf, mp.mpf("0.25"))) / (1 + em)
    if mode == "log":
        return nf + em * mp.log(nf)
    raise ValueError(f"Unknown fine-structure mode {mode}")


def mu_accumulation(n: int, delta: mp.mpf | str | float, p_pow: mp.mpf | str | float) -> mp.mpf:
    dm, pm = mp.mpf(delta), mp.mpf(p_pow)
    return 1 + dm * (1 - mp.power(mp.mpf(n), -pm))


def res_generic_spectrum_vs_zeros_mp(n: int, t: mp.mpf, mu_fn: Callable[[int], mp.mpf]) -> mp.mpf:
    """Constructive VS-type squared residue R(n, t) = [prod_{k=1}^{n-1} (t + mu(k))/mu(n-k)? No, normalized at t=0]."""
    if n == 1:
        return mp.mpf(1)
    num = mp.mpf(1)
    den = mp.mpf(1)
    for k in range(1, n):
        mk = mu_fn(k)
        num *= t + mk
        den *= mk
    return (num / den) ** 2


def doublet_6pt_rank2_defect_mp(
    eps: mp.mpf | str | float, s_val: str = "-0.37", t_val: str = "-0.29", dps: int = 110
) -> mp.mpf:
    """Exact 6-pt s123 -> 0 single-graviton factorization defect of equal-weight positive split-scale VS."""
    with mp.workdps(dps):
        em = mp.mpf(eps)
        l1, l2 = 1 + em, 1 - em
        sv, tv = mp.mpf(s_val), mp.mpf(t_val)
        m1 = (sv ** 4) * F_VS_mp(sv / l1, tv / l1) / (l1 ** 3)
        m2 = (sv ** 4) * F_VS_mp(sv / l2, tv / l2) / (l2 ** 3)
        return mp.mpf("0.25") * ((m1 - m2) ** 2)
