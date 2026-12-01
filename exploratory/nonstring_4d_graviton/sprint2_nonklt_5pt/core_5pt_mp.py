#!/usr/bin/env python3
"""110-digit mpmath core engine for Sprint 2 Front 1:
Non-KLT 5-Point Amplitudes & Uniqueness Obstructions in 4D Tree Gravity.

Includes:
  1. Cached 110-digit Gauss-Jacobi quadrature and 5-channel partial-wave projectors
     (D4_s, D4_d22, D4_d44, D6_s, D10_s) plus general Wigner-d projectors.
  2. Exact 4-point amplitudes & residues: F_VS, S_{k, k+m}, H_gamma^(m).
  3. Exact 5-point MHV spinor-helicity & analytic-continuation evaluator for M_5^{VS}
     and M_5^{EH}, plus 10 massless pole checks and Weinberg S^(0)+S^(1) kinematics.
  4. Exact closed-form single-pole (s12 = n) and arbitrary-m double-pole
     (s12 = n, s45 = m) residue engine for M_5^{VS}.
  5. Exact multi-channel Gram matrix eigenvalues (|hh>, |h sigma_1>, ...).
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import mpmath as mp
from scipy.special import roots_jacobi

REPO_ROOT = Path(__file__).resolve().parents[3]
ART_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/sprint2-front1-nonklt-5pt-2026-11-30"
)
ATTACK3_GJ_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/attack3-4d-powerlaw-5pt-klt-2026-11-30"
)
ISLAND_5706406_JSON = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/nonstring-4d-graviton-final-targets-2026-11-30/target1_strong_coupling_nonsusy_results.json"
)
BENCHMARK_STAGE1_JSON = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/stepC-track2-4d-graviton-benchmark-2026-11-29/benchmark_results.json"
)

_NQ_BUCKETS = (36, 64, 96, 136, 184, 246)
_GJ_CACHE: Dict[Tuple[int, int, int, int], Tuple[List[mp.mpf], List[mp.mpf]]] = {}
_JAC_CACHE: Dict[Tuple[int, int, int, int, int, int], List[List[mp.mpf]]] = {}

CHANNEL_SPECS: Dict[str, Tuple[int, int, str, int]] = {
    "D4_s": (0, 0, "s", 0),
    "D4_d22": (0, 4, "t", 2),
    "D4_d44": (0, 8, "t", 4),
    "D6_s": (1, 1, "s", 0),
    "D10_s": (3, 3, "s", 0),
}


def choose_nq_bucket(nq_min: int) -> int:
    for b in _NQ_BUCKETS:
        if b >= nq_min:
            return b
    return nq_min + ((8 - nq_min % 8) % 8)


def load_gj_cache_disk(dps: int = 110) -> int:
    """Load precomputed 110-digit Gauss-Jacobi tables if available on disk."""
    loaded = 0
    for base_dir in (ART_DIR, ATTACK3_GJ_DIR):
        p = base_dir / f"_gj_cache_dps{dps}.json"
        if not p.exists():
            continue
        data = json.loads(p.read_text())
        with mp.workdps(dps + 5):
            for tkey, entry in data.items():
                nq_s, a_s, b_s = tkey.split(":")
                key = (int(nq_s), int(a_s), int(b_s), dps)
                if key not in _GJ_CACHE:
                    _GJ_CACHE[key] = (
                        [mp.mpf(x) for x in entry["xs"]],
                        [mp.mpf(w) for w in entry["ws"]],
                    )
                    loaded += 1
    return loaded


def get_gj_mp(nq: int, alpha: int, beta: int, dps: int = 110) -> Tuple[List[mp.mpf], List[mp.mpf]]:
    """Return high-precision Gauss-Jacobi nodes and weights for (1-x)^alpha (1+x)^beta."""
    key = (nq, alpha, beta, dps)
    if key in _GJ_CACHE:
        return _GJ_CACHE[key]
    if dps == 110 and not _GJ_CACHE:
        load_gj_cache_disk(110)
        if key in _GJ_CACHE:
            return _GJ_CACHE[key]

    xs0, _ = roots_jacobi(nq, alpha, beta)
    xs_mp: List[mp.mpf] = []
    ws_mp: List[mp.mpf] = []
    with mp.workdps(dps + 20):
        a, b = mp.mpf(alpha), mp.mpf(beta)
        pref = (
            mp.power(2, alpha + beta + 1)
            * mp.gamma(nq + alpha + 1)
            * mp.gamma(nq + beta + 1)
            / (mp.factorial(nq) * mp.gamma(nq + alpha + beta + 1))
        )
        for xf in xs0:
            x = mp.mpf(repr(float(xf)))
            for _ in range(8):
                p0, dp0 = mp.mpf(1), mp.mpf(0)
                p1, dp1 = ((a - b) + (a + b + 2) * x) / 2, (a + b + 2) / 2
                for k in range(1, nq):
                    kf = mp.mpf(k)
                    cd = 2 * (kf + 1) * (kf + a + b + 1) * (2 * kf + a + b)
                    cx = (2 * kf + a + b) * (2 * kf + a + b + 1) * (2 * kf + a + b + 2)
                    c0 = (2 * kf + a + b + 1) * (a * a - b * b)
                    cp = 2 * (kf + a) * (kf + b) * (2 * kf + a + b + 2)
                    p2 = ((c0 + cx * x) * p1 - cp * p0) / cd
                    dp2 = ((c0 + cx * x) * dp1 + cx * p1 - cp * dp0) / cd
                    p0, dp0, p1, dp1 = p1, dp1, p2, dp2
                step = p1 / dp1
                x -= step
                if abs(step) < mp.mp.eps * 4:
                    break
            p0, dp0 = mp.mpf(1), mp.mpf(0)
            p1, dp1 = ((a - b) + (a + b + 2) * x) / 2, (a + b + 2) / 2
            for k in range(1, nq):
                kf = mp.mpf(k)
                cd = 2 * (kf + 1) * (kf + a + b + 1) * (2 * kf + a + b)
                cx = (2 * kf + a + b) * (2 * kf + a + b + 1) * (2 * kf + a + b + 2)
                c0 = (2 * kf + a + b + 1) * (a * a - b * b)
                cp = 2 * (kf + a) * (kf + b) * (2 * kf + a + b + 2)
                p2 = ((c0 + cx * x) * p1 - cp * p0) / cd
                dp2 = ((c0 + cx * x) * dp1 + cx * p1 - cp * dp0) / cd
                p0, dp0, p1, dp1 = p1, dp1, p2, dp2
            w = pref / ((1 - x * x) * dp1 * dp1)
            xs_mp.append(+x)
            ws_mp.append(+w)
    with mp.workdps(dps + 5):
        xs_mp = [mp.mpf(x) for x in xs_mp]
        ws_mp = [mp.mpf(w) for w in ws_mp]
    _GJ_CACHE[key] = (xs_mp, ws_mp)
    return xs_mp, ws_mp


def jacobi_table_mp(
    n_max: int, alpha: int, beta: int, xs: Sequence[mp.mpf], dps: Optional[int] = None
) -> List[List[mp.mpf]]:
    nq = len(xs)
    xs_id = id(xs)
    eff_dps = dps if dps is not None else mp.mp.dps
    key = (nq, xs_id, n_max, alpha, beta, eff_dps)
    if key in _JAC_CACHE:
        return _JAC_CACHE[key]
    for (cq, cid, cm, ca, cb, cdps), tab in _JAC_CACHE.items():
        if cq == nq and cid == xs_id and ca == alpha and cb == beta and cdps == eff_dps and cm >= n_max:
            return tab[: n_max + 1]
    one = mp.mpf(1)
    a, b = mp.mpf(alpha), mp.mpf(beta)
    rows: List[List[mp.mpf]] = [[one for _ in xs]]
    if n_max >= 1:
        c0, c1 = (a - b) / 2, (a + b + 2) / 2
        rows.append([c0 + c1 * x for x in xs])
        for n in range(1, n_max):
            nn = mp.mpf(n)
            d = 2 * (nn + 1) * (nn + a + b + 1) * (2 * nn + a + b)
            cA = (2 * nn + a + b + 1) * (a * a - b * b)
            cB = (2 * nn + a + b) * (2 * nn + a + b + 1) * (2 * nn + a + b + 2)
            cC = 2 * (nn + a) * (nn + b) * (2 * nn + a + b + 2)
            p2, p1 = rows[-2], rows[-1]
            rows.append([((cA + cB * x) * p1[i] - cC * p2[i]) / d for i, x in enumerate(xs)])
    _JAC_CACHE[key] = rows
    return rows


def project_channel_mp(
    res_fn: Callable[[mp.mpf], mp.mpf],
    m2_val: mp.mpf,
    deg_max: int,
    channel: str,
    dps: int = 110,
    j_eval_max: Optional[int] = None,
) -> List[Tuple[int, mp.mpf]]:
    """Exact high-precision partial-wave projection of R(t) at s = m2_val."""
    alpha, beta, mode, offset = CHANNEL_SPECS[channel]
    k_top = deg_max if j_eval_max is None else min(deg_max, j_eval_max)
    nq = choose_nq_bucket((deg_max + k_top) // 2 + 2)
    with mp.workdps(dps):
        xs, ws = get_gj_mp(nq, alpha, beta, dps=dps)
        tab = jacobi_table_mp(k_top, alpha, beta, xs, dps=dps)
        if mode == "s":
            vals = [res_fn(-m2_val * (1 - z) / 2) for z in xs]
        else:
            vals = [res_fn(-m2_val * (1 + z) / 2) for z in xs]
        out: List[Tuple[int, mp.mpf]] = []
        step = 2 if mode == "s" else 1
        for k in range(0, k_top + 1, step):
            J = k + offset
            raw = sum(ws[i] * tab[k][i] * vals[i] for i in range(nq))
            if channel == "D4_s":
                coeff = (mp.mpf(2 * J + 1) / 2) * raw
            elif channel == "D4_d22":
                coeff = (mp.mpf(2 * J + 1) / 32) * raw
            elif channel == "D4_d44":
                coeff = (mp.mpf(2 * J + 1) / 512) * raw
            else:
                ab = alpha
                norm = (
                    mp.power(2, 2 * ab + 1)
                    * (mp.gamma(k + ab + 1) ** 2)
                    / ((2 * k + 2 * ab + 1) * mp.factorial(k) * mp.gamma(k + 2 * ab + 1))
                )
                p_at_1 = mp.gamma(k + ab + 1) / (mp.factorial(k) * mp.gamma(ab + 1))
                coeff = raw * p_at_1 / norm
            out.append((J, coeff))
        return out


# ---------------------------------------------------------------------------
# 4-Point Amplitudes and Exact Residues
# ---------------------------------------------------------------------------


def F_VS_mp(s: mp.mpf | mp.mpc, t: mp.mpf | mp.mpc) -> mp.mpf | mp.mpc:
    u = -s - t
    return (mp.gamma(1 - s) * mp.gamma(1 - t) * mp.gamma(1 - u)) / (
        s * t * u * mp.gamma(1 + s) * mp.gamma(1 + t) * mp.gamma(1 + u)
    )


def vs_res_at(n_lv: int, scale_lam: int | mp.mpf, t_arg: mp.mpf) -> mp.mpf:
    """Exact -Res_{s = lam*n_lv} lam^{-3} F_VS(s/lam, t/lam, u/lam)."""
    lam_m = mp.mpf(scale_lam)
    val = mp.mpf(1) / ((mp.factorial(n_lv) * lam_m) ** 2)
    for j in range(1, n_lv):
        val *= (t_arg / lam_m + j) ** 2
    return val


def res_vs_mp(n: int, t: mp.mpf) -> mp.mpf:
    return vs_res_at(n, 1, t)


def res_Skm_fast(n: int, t: mp.mpf, k: int, m: int) -> mp.mpf:
    """Exact -Res_{s=n} S_{k, k+m}(s, t, -n-t) for n >= k >= m >= 1."""
    if n < k or n < m:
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
    """Exact -Res_{s=n} H_gamma^(m)(s, t, -n-t)."""
    if n < max(2, m):
        return mp.mpf(0)
    gam = mp.mpf(gamma)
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


def eval_Skm_mp(s: mp.mpf | mp.mpc, t: mp.mpf | mp.mpc, k: int, m: int) -> mp.mpc:
    sv, tv = mp.mpc(s), mp.mpc(t)
    uv = -sv - tv
    return (
        mp.gamma(k - sv)
        * mp.gamma(k - tv)
        * mp.gamma(k - uv)
        / (mp.gamma(k + m + sv) * mp.gamma(k + m + tv) * mp.gamma(k + m + uv))
    )


def hurwitz_tail_mp(
    vals_and_ns: Sequence[Tuple[int, mp.mpf | mp.mpc]],
    alpha0: mp.mpf | float | str,
    n_start: int,
    dps: int = 110,
) -> mp.mpf | mp.mpc:
    k_fit = len(vals_and_ns)
    with mp.workdps(dps + 35):
        a0 = mp.mpf(alpha0)
        A = mp.matrix(k_fit, k_fit)
        b = mp.matrix(k_fit, 1)
        for i, (n_val, f_val) in enumerate(vals_and_ns):
            inv_n = mp.mpf(1) / mp.mpf(n_val)
            p = inv_n ** a0
            for j in range(k_fit):
                A[i, j] = p
                p *= inv_n
            b[i, 0] = mp.mpc(f_val) if isinstance(f_val, (complex, mp.mpc)) else mp.mpf(f_val)
        coeffs = mp.lu_solve(A, b)
        ns = mp.mpf(n_start)
        tail = mp.mpc(0) if any(isinstance(v, (complex, mp.mpc)) for _, v in vals_and_ns) else mp.mpf(0)
        for j in range(k_fit):
            tail += coeffs[j, 0] * mp.zeta(a0 + j, ns)
    with mp.workdps(dps):
        return +tail


def eval_H_gam_mp(
    s: mp.mpf | mp.mpc,
    t: mp.mpf | mp.mpc,
    gamma: mp.mpf | str | float,
    m: int = 2,
    dps: int = 110,
    N_cut: Optional[int] = None,
    K_fit: int = 24,
) -> mp.mpc:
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
# 5-Point Spinor-Helicity, Analytic Continuation, & Exact Double Residues
# ---------------------------------------------------------------------------


def spinor_mp(p: Sequence[mp.mpf | mp.mpc]) -> Tuple[List[mp.mpc], List[mp.mpc]]:
    E, px, py, pz = p
    p00 = E + pz
    p01 = px - 1j * py
    p10 = px + 1j * py
    p11 = E - pz
    if abs(p00) >= abs(p11):
        s = mp.sqrt(p00)
        return [s, p10 / s], [s, p01 / s]
    s = mp.sqrt(p11)
    return [p01 / s, s], [p10 / s, s]


def ang_mp(a: Sequence[mp.mpc], b: Sequence[mp.mpc]) -> mp.mpc:
    return a[0] * b[1] - a[1] * b[0]


def sq_br(a: Sequence[mp.mpc], b: Sequence[mp.mpc]) -> mp.mpc:
    return a[0] * b[1] - a[1] * b[0]


def s_ij(lams: Sequence[Sequence[mp.mpc]], tlams: Sequence[Sequence[mp.mpc]], i: int, j: int) -> mp.mpc:
    return ang_mp(lams[i], lams[j]) * sq_br(tlams[i], tlams[j])


def _s_pair_list(ps: Sequence[Sequence[mp.mpf | mp.mpc]], i: int, j: int, alpha_scale: mp.mpf = mp.mpf(1)) -> mp.mpc:
    pi, pj = ps[i], ps[j]
    return alpha_scale * 2 * (pi[0] * pj[0] - pi[1] * pj[1] - pi[2] * pj[2] - pi[3] * pj[3])


def momenta_from_spinors(
    lams: Sequence[Sequence[mp.mpc]], tlams: Sequence[Sequence[mp.mpc]]
) -> List[List[mp.mpc]]:
    ps = []
    for l, tl in zip(lams, tlams):
        p00, p01, p10, p11 = l[0] * tl[0], l[0] * tl[1], l[1] * tl[0], l[1] * tl[1]
        ps.append([(p00 + p11) / 2, (p01 + p10) / 2, (p10 - p01) / (2j), (p00 - p11) / 2])
    return ps


def P_12_345(lams: Sequence[Sequence[mp.mpc]], tlams: Sequence[Sequence[mp.mpc]]) -> mp.mpc:
    """S_2(1,2) x S_3(3,4,5) symmetric MHV spinor polynomial <12>^4 [34]^2 [45]^2 [53]^2."""
    return (
        (ang_mp(lams[0], lams[1]) ** 4)
        * (sq_br(tlams[2], tlams[3]) ** 2)
        * (sq_br(tlams[3], tlams[4]) ** 2)
        * (sq_br(tlams[4], tlams[2]) ** 2)
    )


def tr5_mp(lams: Sequence[Sequence[mp.mpc]], tlams: Sequence[Sequence[mp.mpc]]) -> mp.mpc:
    """Total S_5-antisymmetric parity-odd invariant tr_5(1234) = [12]<23>[34]<41> - <12>[23]<34>[41]."""
    return (
        sq_br(tlams[0], tlams[1])
        * ang_mp(lams[1], lams[2])
        * sq_br(tlams[2], tlams[3])
        * ang_mp(lams[3], lams[0])
        - ang_mp(lams[0], lams[1])
        * sq_br(tlams[1], tlams[2])
        * ang_mp(lams[2], lams[3])
        * sq_br(tlams[3], lams[0])
    )


def _A_YM_mp(order: Sequence[int], lams: Sequence[Sequence[mp.mpc]]) -> mp.mpc:
    num = ang_mp(lams[0], lams[1]) ** 4
    den = mp.mpc(1)
    for k in range(5):
        den *= ang_mp(lams[order[k]], lams[order[(k + 1) % 5]])
    return num / den


def _coeffs_prod(al: mp.mpc, a: mp.mpc, b: mp.mpc, d: mp.mpc, max_k: int) -> List[mp.mpc]:
    c_om = [mp.mpc(1)]
    c_2f1 = [mp.mpc(1)]
    for m in range(1, max_k + 1):
        c_om.append(c_om[-1] * (m - 1 - al) / m)
        c_2f1.append(c_2f1[-1] * (a + m - 1) * (b + m - 1) / ((d + m - 1) * m))
    return [sum(c_om[m] * c_2f1[k - m] for m in range(k + 1)) for k in range(max_k + 1)]


def _tail_from_coeffs(coeffs: Sequence[mp.mpc], K: int, u: mp.mpf | mp.mpc, eps: mp.mpf) -> mp.mpc:
    acc = mp.mpc(0)
    up = mp.mpc(1)
    for k in range(K, len(coeffs)):
        term = coeffs[k] * up
        acc += term
        if k > K + 4 and abs(term) < eps * max(mp.mpf(1), abs(acc)):
            return acc
        up *= u
    return acc


def beta_hyp3f2_1_safe(a: mp.mpc, b: mp.mpc, c: mp.mpc, d: mp.mpc, e: mp.mpc, K: int = 8) -> mp.mpc:
    """Cancellation-free analytic continuation of B(b, d-b)*B(c, e-c)*3F2(a,b,c;d,e;1)."""
    eps = mp.mpf(10) ** (-(mp.mp.dps + 8))
    fac_b = mp.beta(b, d - b)
    al = e - c - 1
    be = c - 1
    half = mp.mpf("0.5")
    split = mp.mpf("0.1")

    def eval_poly(coeffs: Sequence[mp.mpc], x: mp.mpf | mp.mpc) -> mp.mpc:
        acc = mp.mpc(0)
        for cf in reversed(coeffs[:K]):
            acc = acc * x + cf
        return acc

    c0 = _coeffs_prod(al, a, b, d, max_k=95)
    I0_an = sum(c0[k] * (half ** (c + k)) / (c + k) for k in range(K))
    I0_a = mp.quad(lambda y: (y ** (c + K - 1)) * _tail_from_coeffs(c0, K, y, eps), [0, split])
    I0_b = mp.quad(
        lambda y: (y ** (c - 1)) * (((1 - y) ** al) * mp.hyp2f1(a, b, d, y) - eval_poly(c0, y)),
        [split, half],
    )

    s_ex = d - a - b
    A_fac = mp.gamma(b) * mp.gamma(d - a - b) / mp.gamma(d - a)
    B_fac = mp.gamma(d - b) * mp.gamma(a + b - d) / mp.gamma(a)
    d1, d2 = 1 + a + b - d, 1 + d - a - b
    cA = _coeffs_prod(be, a, b, d1, max_k=95)
    cB = _coeffs_prod(be, d - a, d - b, d2, max_k=95)
    IA_an = sum(cA[k] * (half ** (e - c + k)) / (e - c + k) for k in range(K))
    IB_an = sum(cB[k] * (half ** (e - c + s_ex + k)) / (e - c + s_ex + k) for k in range(K))

    def rem1_a(u: mp.mpf) -> mp.mpc:
        return (
            A_fac * (u ** (e - c + K - 1)) * _tail_from_coeffs(cA, K, u, eps)
            + B_fac * (u ** (e - c + s_ex + K - 1)) * _tail_from_coeffs(cB, K, u, eps)
        )

    def rem1_b(u: mp.mpf) -> mp.mpc:
        pA = ((1 - u) ** be) * mp.hyp2f1(a, b, d1, u) - eval_poly(cA, u)
        pB = ((1 - u) ** be) * mp.hyp2f1(d - a, d - b, d2, u) - eval_poly(cB, u)
        return A_fac * (u ** (e - c - 1)) * pA + B_fac * (u ** (e - c + s_ex - 1)) * pB

    I1_a = mp.quad(rem1_a, [0, split])
    I1_b = mp.quad(rem1_b, [split, half])
    return fac_b * (I0_an + I0_a + I0_b) + (A_fac * IA_an + B_fac * IB_an + I1_a + I1_b)


def eval_M5_VS_spinors(lams: Sequence[Sequence[mp.mpc]], tlams: Sequence[Sequence[mp.mpc]]) -> mp.mpc:
    """Exact 5-point KLT Virasoro-Shapiro amplitude M_5^{VS}(1^- 2^- 3^+ 4^+ 5^+)."""
    def A5_op(order: Sequence[int]) -> mp.mpc:
        p0, p1, p2, p3, p4 = order
        sv12 = s_ij(lams, tlams, p0, p1)
        sv23 = s_ij(lams, tlams, p1, p2)
        sv34 = s_ij(lams, tlams, p2, p3)
        sv45 = s_ij(lams, tlams, p3, p4)
        sv51 = s_ij(lams, tlams, p4, p0)
        sv13 = sv45 - sv12 - sv23
        sv24 = sv51 - sv23 - sv34
        F1 = sv12 * sv34 * beta_hyp3f2_1_safe(sv24, -sv12, 1 - sv45, 1 - sv12 - sv23, 1 - sv34 - sv45)
        F2 = sv13 * sv24 * beta_hyp3f2_1_safe(sv24 + 1, 1 - sv12, 1 - sv45, 2 - sv12 - sv23, 2 - sv34 - sv45)
        return F1 * _A_YM_mp([p0, p1, p2, p3, p4], lams) + F2 * _A_YM_mp([p0, p2, p1, p3, p4], lams)

    s12, s34 = s_ij(lams, tlams, 0, 1), s_ij(lams, tlams, 2, 3)
    s13, s24 = s_ij(lams, tlams, 0, 2), s_ij(lams, tlams, 1, 3)
    t1 = (mp.sin(mp.pi * s12) * mp.sin(mp.pi * s34) / (mp.pi ** 2)) * A5_op([0, 1, 2, 3, 4]) * A5_op([1, 0, 3, 2, 4])
    t2 = (mp.sin(mp.pi * s13) * mp.sin(mp.pi * s24) / (mp.pi ** 2)) * A5_op([0, 2, 1, 3, 4]) * A5_op([2, 0, 3, 1, 4])
    return t1 + t2


def eval_M5_EH_pos(lams: Sequence[Sequence[mp.mpc]], tlams: Sequence[Sequence[mp.mpc]]) -> mp.mpc:
    """5-point Einstein-Hilbert amplitude matching F_VS -> +1/(stu) sign convention."""
    s12, s34 = s_ij(lams, tlams, 0, 1), s_ij(lams, tlams, 2, 3)
    s13, s24 = s_ij(lams, tlams, 0, 2), s_ij(lams, tlams, 1, 3)
    return (
        s12 * s34 * _A_YM_mp([0, 1, 2, 3, 4], lams) * _A_YM_mp([1, 0, 3, 2, 4], lams)
        + s13 * s24 * _A_YM_mp([0, 2, 1, 3, 4], lams) * _A_YM_mp([2, 0, 3, 1, 4], lams)
    )


def make_5pt_kin_pole_s12(
    s12_val: mp.mpf | mp.mpc,
    cos_th23: mp.mpf,
    s34_val: mp.mpf | mp.mpc,
    s45_val: mp.mpf | mp.mpc,
    phi_34: mp.mpf = mp.mpf("0.41"),
) -> List[List[mp.mpc]]:
    m12 = mp.sqrt(mp.mpc(s12_val))
    s35_val = s12_val - s34_val - s45_val
    E3 = (s12_val - s45_val) / (2 * m12)
    E4 = (s12_val - s35_val) / (2 * m12)
    E5 = (s12_val - s34_val) / (2 * m12)
    cos_34 = 1 - s34_val / (2 * E3 * E4)
    sin_34 = mp.sqrt(1 - cos_34 * cos_34)
    sin_th23 = mp.sqrt(1 - cos_th23 * cos_th23)
    n3 = [sin_th23 * mp.cos(phi_34), sin_th23 * mp.sin(phi_34), cos_th23]
    e_perp = [-mp.cos(phi_34) * cos_th23, -mp.sin(phi_34) * cos_th23, sin_th23]
    if abs(sin_th23) < mp.mpf("1e-30"):
        e_perp = [mp.mpc(1), mp.mpc(0), mp.mpc(0)]
    n4 = [cos_34 * n3[k] + sin_34 * e_perp[k] for k in range(3)]
    p1 = [-m12 / 2, mp.mpc(0), mp.mpc(0), -m12 / 2]
    p2 = [-m12 / 2, mp.mpc(0), mp.mpc(0), +m12 / 2]
    p3 = [E3, E3 * n3[0], E3 * n3[1], E3 * n3[2]]
    p4 = [E4, E4 * n4[0], E4 * n4[1], E4 * n4[2]]
    p5 = [-(p1[k] + p2[k] + p3[k] + p4[k]) for k in range(4)]
    return [p1, p2, p3, p4, p5]


def make_5pt_from_cyclic(
    s12: mp.mpf | mp.mpc,
    s23: mp.mpf | mp.mpc,
    s34: mp.mpf | mp.mpc,
    s45: mp.mpf | mp.mpc,
    s51: mp.mpf | mp.mpc,
) -> List[List[mp.mpc]]:
    """Construct exact 4D 5-point massless momenta from the 5 independent cyclic Mandelstams."""
    s13 = s45 - s12 - s23
    s24 = s51 - s23 - s34
    s35 = s12 - s34 - s45
    s14 = s23 - s45 - s51
    m12 = mp.sqrt(mp.mpc(s12))
    E3 = (s12 - s45) / (2 * m12)
    E4 = (s12 - s35) / (2 * m12)
    z3 = (s13 - s23) / (s12 - s45)
    z4 = (s14 - s24) / (s12 - s35)
    cos_34 = 1 - s34 / (2 * E3 * E4)
    sin_3 = mp.sqrt(1 - z3 * z3)
    sin_4 = mp.sqrt(1 - z4 * z4)
    cos_dphi = (cos_34 - z3 * z4) / (sin_3 * sin_4)
    sin_dphi = mp.sqrt(1 - cos_dphi * cos_dphi)
    n3 = [sin_3, mp.mpc(0), z3]
    n4 = [sin_4 * cos_dphi, sin_4 * sin_dphi, z4]
    p1 = [-m12 / 2, mp.mpc(0), mp.mpc(0), -m12 / 2]
    p2 = [-m12 / 2, mp.mpc(0), mp.mpc(0), +m12 / 2]
    p3 = [E3, E3 * n3[0], E3 * n3[1], E3 * n3[2]]
    p4 = [E4, E4 * n4[0], E4 * n4[1], E4 * n4[2]]
    p5 = [-(p1[k] + p2[k] + p3[k] + p4[k]) for k in range(4)]
    return [p1, p2, p3, p4, p5]


def res_I5_a_neg_n(
    n: int, b: mp.mpf | mp.mpc, c: mp.mpf | mp.mpc, d: mp.mpf | mp.mpc, e: mp.mpf | mp.mpc
) -> mp.mpc:
    if n < 0:
        return mp.mpc(0)
    sgn = (-1) ** n
    fac_n = mp.factorial(n)
    gam_b = mp.gamma(b)
    ce_n = c + e - n
    bce_n = b + c + e - n
    acc = mp.mpc(0)
    for k in range(n + 1):
        rg = mp.rgamma(bce_n + k)
        if rg == 0:
            continue
        c_prod = mp.mpc(1)
        for j in range(1, n - k + 1):
            c_prod *= c - j
        term = c_prod * mp.gamma(ce_n + k) * rg * mp.rf(-d, k) * mp.rf(-n, k) / mp.factorial(k)
        acc += term
    return (sgn / fac_n) * gam_b * acc


def res_I5_dp_s45_m(
    n: int, m: int, b: mp.mpf | mp.mpc, c: mp.mpf | mp.mpc, d: mp.mpf | mp.mpc
) -> mp.mpc:
    """Exact pole-free double residue lim_{s45->m} (s45-m) res_I5_a_neg_n(n, b, c, d, e)."""
    if n < 0 or m < 1:
        return mp.mpc(0)
    acc = mp.mpc(0)
    for k in range(min(n, m - 1) + 1):
        c_prod = mp.mpc(1)
        for j in range(1, n - k + 1):
            c_prod *= c - j
        b_prod = mp.mpc(1)
        for j in range(1, m - k):
            b_prod *= b - j
        res_gam = -((-1) ** (m - 1 - k)) / mp.factorial(m - 1 - k)
        acc += c_prod * res_gam * b_prod * mp.rf(-d, k) * mp.rf(-n, k) / mp.factorial(k)
    return (((-1) ** n) / mp.factorial(n)) * acc


def res_A5_open_s12(
    ps: Sequence[Sequence[mp.mpf | mp.mpc]],
    perm: Sequence[int],
    lams: Sequence[Sequence[mp.mpc]],
    n: int,
    alpha_scale: mp.mpf = mp.mpf(1),
) -> mp.mpc:
    p0, p1, p2, p3, p4 = perm
    sv12 = mp.mpf(n)
    sv23 = _s_pair_list(ps, p1, p2, alpha_scale)
    sv34 = _s_pair_list(ps, p2, p3, alpha_scale)
    sv45 = _s_pair_list(ps, p3, p4, alpha_scale)
    sv51 = _s_pair_list(ps, p4, p0, alpha_scale)
    sv13 = sv45 - sv12 - sv23
    sv24 = sv51 - sv23 - sv34
    rF1 = -sv12 * sv34 * res_I5_a_neg_n(n, -sv34, 1 - sv23, -sv24, -sv13)
    rF2 = -sv13 * sv24 * res_I5_a_neg_n(n - 1, 1 - sv34, 1 - sv23, -sv24 - 1, -sv13 - 1) if n >= 1 else mp.mpc(0)
    return (rF1 * _A_YM_mp([p0, p1, p2, p3, p4], lams) + rF2 * _A_YM_mp([p0, p2, p1, p3, p4], lams)) / alpha_scale


def res_A5_open_dp_s45_m(
    ps: Sequence[Sequence[mp.mpf | mp.mpc]],
    perm: Sequence[int],
    lams: Sequence[Sequence[mp.mpc]],
    n: int,
    m: int,
    alpha_scale: mp.mpf = mp.mpf(1),
) -> mp.mpc:
    p0, p1, p2, p3, p4 = perm
    sv12 = mp.mpf(n)
    sv23 = _s_pair_list(ps, p1, p2, alpha_scale)
    sv34 = _s_pair_list(ps, p2, p3, alpha_scale)
    sv45 = mp.mpf(m)
    sv51 = _s_pair_list(ps, p4, p0, alpha_scale)
    sv13 = sv45 - sv12 - sv23
    sv24 = sv51 - sv23 - sv34
    drF1 = -sv12 * sv34 * res_I5_dp_s45_m(n, m, -sv34, 1 - sv23, -sv24)
    drF2 = -sv13 * sv24 * res_I5_dp_s45_m(n - 1, m, 1 - sv34, 1 - sv23, -sv24 - 1) if n >= 1 else mp.mpc(0)
    return (drF1 * _A_YM_mp([p0, p1, p2, p3, p4], lams) + drF2 * _A_YM_mp([p0, p2, p1, p3, p4], lams)) / (
        alpha_scale ** 2
    )


def res_M5_VS_s12(ps: Sequence[Sequence[mp.mpf | mp.mpc]], n: int, alpha_scale: mp.mpf = mp.mpf(1)) -> mp.mpc:
    """Exact residue lim_{s12 -> n/alpha} (s12 - n/alpha) M_5^{VS}."""
    lams = [spinor_mp(p)[0] for p in ps]
    s34 = _s_pair_list(ps, 2, 3, alpha_scale)
    rL = res_A5_open_s12(ps, [0, 1, 2, 3, 4], lams, n, alpha_scale)
    rR = res_A5_open_s12(ps, [1, 0, 3, 2, 4], lams, n, alpha_scale)
    return (((-1) ** n) * mp.sin(mp.pi * s34) / (mp.pi * alpha_scale)) * rL * rR


def res_M5_VS_dp_s12_n_s45_m(
    ps: Sequence[Sequence[mp.mpf | mp.mpc]], n: int, m: int, alpha_scale: mp.mpf = mp.mpf(1)
) -> mp.mpc:
    """Exact analytic double residue lim_{s45->m/a} lim_{s12->n/a} (s45-m/a)(s12-n/a) M_5^{VS}."""
    lams = [spinor_mp(p)[0] for p in ps]
    s34 = _s_pair_list(ps, 2, 3, alpha_scale)
    drL = res_A5_open_dp_s45_m(ps, [0, 1, 2, 3, 4], lams, n, m, alpha_scale)
    rR = res_A5_open_s12(ps, [1, 0, 3, 2, 4], lams, n, alpha_scale)
    return (((-1) ** n) * mp.sin(mp.pi * s34) / (mp.pi * alpha_scale)) * drL * rR


def vs_2x2_residues_closed(n: int, z: mp.mpf) -> Tuple[mp.mpf, mp.mpf, mp.mpf]:
    """Closed-form (R11, R12, R22) at level n >= 2 for Type II VS (hh, h sigma_1)."""
    nm = mp.mpf(n)
    fac_n2 = mp.factorial(n) ** 2
    t = -nm * (1 - z) / 2
    p11 = mp.mpf(1)
    for k in range(1, n):
        p11 *= (t + k) ** 2
    r11 = (nm ** 4 / fac_n2) * p11

    t13 = -mp.mpf(n - 1) * (1 - z) / 2
    u23 = -mp.mpf(n - 1) * (1 + z) / 2
    p12 = t13 * u23
    for k in range(1, n - 1):
        p12 *= (t13 + k) ** 2
    r12 = (nm ** 5 / fac_n2) * p12

    T = -(mp.mpf(n - 1) ** 2) / (2 * nm) * (1 - z)
    p22 = ((1 + z) / 2) ** 2
    for k in range(1, n - 1):
        p22 *= (T + k) ** 2
    r22 = ((nm ** 4) * (mp.mpf(n - 1) ** 4) / fac_n2) * p22
    return r11, r12, r22


def gram_2x2_eigs_mp(g11: mp.mpf, g12: mp.mpf, g22: mp.mpf) -> Tuple[mp.mpf, mp.mpf, mp.mpf]:
    det = g11 * g22 - g12 * g12
    tr = g11 + g22
    disc = mp.sqrt((g11 - g22) ** 2 + 4 * g12 * g12)
    l_max = (tr + disc) / 2
    l_min = det / l_max if abs(l_max) > mp.mpf("1e-90") else (tr - disc) / 2
    return l_min, l_max, det


def compute_vs_2x2_gram_table_mp(n_max: int = 12, dps: int = 110) -> List[Dict[str, Any]]:
    rows: List[Dict[str, Any]] = []
    with mp.workdps(dps):
        for n in range(2, n_max + 1):
            j_top = 2 * n - 2
            nq = choose_nq_bucket(j_top + 6)
            xs, ws = get_gj_mp(nq, 0, 0, dps=dps)
            t00 = jacobi_table_mp(j_top, 0, 0, xs, dps=dps)
            t22 = jacobi_table_mp(max(0, j_top - 2), 2, 2, xs, dps=dps)
            t04 = jacobi_table_mp(max(0, j_top - 2), 0, 4, xs, dps=dps)
            vals = [vs_2x2_residues_closed(n, z) for z in xs]
            r11_v = [v[0] for v in vals]
            r12_v = [v[1] for v in vals]
            r22_v = [v[2] for v in vals]
            w_20 = [(1 - z * z) / 4 for z in xs]
            w_22 = [((1 + z) / 2) ** 2 for z in xs]

            # J=0 block only exists in |hh> since |h sigma_1> has helicity h=2 => J >= 2
            pref0 = mp.mpf(1) / 2
            g11_0 = pref0 * sum(ws[i] * t00[0][i] * r11_v[i] for i in range(nq))
            rows.append({
                "n": n, "J": 0, "is_leading_regge": False,
                "G11": g11_0, "G12": mp.mpf(0), "G22": mp.mpf(0),
                "lambda_min": g11_0, "lambda_max": g11_0, "det": mp.mpf(0), "det_rel": mp.mpf(0), "lmin_rel": mp.mpf(1),
            })

            for J in range(2, j_top + 1, 2):
                pref = mp.mpf(2 * J + 1) / 2
                c20 = mp.sqrt(mp.factorial(J + 2) * mp.factorial(J - 2)) / mp.factorial(J)
                g11 = pref * sum(ws[i] * t00[J][i] * r11_v[i] for i in range(nq))
                g12 = pref * c20 * sum(ws[i] * w_20[i] * t22[J - 2][i] * r12_v[i] for i in range(nq))
                g22 = pref * sum(ws[i] * w_22[i] * t04[J - 2][i] * r22_v[i] for i in range(nq))
                lmin, lmax, det = gram_2x2_eigs_mp(g11, g12, g22)
                rows.append({
                    "n": n, "J": J, "is_leading_regge": J == j_top,
                    "G11": g11, "G12": g12, "G22": g22,
                    "lambda_min": lmin, "lambda_max": lmax, "det": det,
                    "det_rel": det / (g11 * g22), "lmin_rel": lmin / g11,
                })
    return rows
