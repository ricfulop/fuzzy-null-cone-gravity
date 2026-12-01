#!/usr/bin/env python3
"""110-digit mpmath core engine for Attack 3:
  1. Cached Gauss-Jacobi quadrature and 5-channel partial-wave projection:
     D4_s (P_J), D4_d22 (Wigner d^J_{2,2}), D4_d44 (Wigner d^J_{4,4}), D6_s, D10_s.
  2. Exact 110-digit 5-point KLT Virasoro-Shapiro amplitude M_5^{VS}, pole-free
     single & analytic double residues at (s12=n, s45=1), and exact coupled 2x2
     (|hh>, |h sigma_1>) and rank-1 (|hh>, |hhh(K_3)>) Gram matrix verification.
  3. Commit 5706406 non-SUSY 4D bootstrap island loader, EFT Wilson extractor,
     and B_2 dispersion arc / Shapiro eikonal diagnostics.
"""

from __future__ import annotations

import json
import multiprocessing
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import mpmath as mp
from scipy.special import roots_jacobi

REPO_ROOT = Path(__file__).resolve().parents[3]
ART_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/attack3-4d-powerlaw-5pt-klt-2026-11-30"
)
ISLAND_5706406_JSON = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/nonstring-4d-graviton-final-targets-2026-11-30/target1_strong_coupling_nonsusy_results.json"
)
BENCHMARK_STAGE1_JSON = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/stepC-track2-4d-graviton-benchmark-2026-11-29/benchmark_results.json"
)

# Bucketed quadrature sizes so low-n checks stay instantaneous while n=120 uses nq=246 (exact up to deg 491).
_NQ_BUCKETS = (36, 64, 96, 136, 184, 246)
_GJ_CACHE: Dict[Tuple[int, int, int, int], Tuple[List[mp.mpf], List[mp.mpf]]] = {}
_JAC_CACHE: Dict[Tuple[int, int, int, int, int, int], List[List[mp.mpf]]] = {}


def choose_nq_bucket(nq_min: int) -> int:
    for b in _NQ_BUCKETS:
        if b >= nq_min:
            return b
    return nq_min + ((8 - nq_min % 8) % 8)


def get_gj_mp(nq: int, alpha: int, beta: int, dps: int = 110) -> Tuple[List[mp.mpf], List[mp.mpf]]:
    """Return 110-digit Gauss-Jacobi nodes and weights for weight (1-x)^alpha (1+x)^beta."""
    key = (nq, alpha, beta, dps)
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


def _compute_gj_worker(task: Tuple[int, int, int, int]) -> Tuple[Tuple[int, int, int, int], List[str], List[str]]:
    nq, alpha, beta, dps = task
    with mp.workdps(dps + 20):
        xs, ws = get_gj_mp(nq, alpha, beta, dps=dps)
        prec_str = dps + 18
        return task, [mp.nstr(v, prec_str) for v in xs], [mp.nstr(v, prec_str) for v in ws]


def prewarm_gj_cache_parallel(
    buckets: Sequence[int] = _NQ_BUCKETS,
    channels: Sequence[str] = ("D4_s", "D4_d22", "D4_d44", "D6_s", "D10_s"),
    dps: int = 110,
    n_workers: int = 5,
    cache_dir: Path = ART_DIR,
    precompute_jacobi: bool = True,
) -> int:
    """Load or parallel-compute high-precision Gauss-Jacobi rules and populate Jacobi tables."""
    cache_dir.mkdir(parents=True, exist_ok=True)
    cache_path = cache_dir / f"_gj_cache_dps{dps}.json"
    disk_data: Dict[str, Dict[str, List[str]]] = {}
    if cache_path.exists():
        disk_data = json.loads(cache_path.read_text())

    ab_pairs = sorted({(CHANNEL_SPECS[ch][0], CHANNEL_SPECS[ch][1]) for ch in channels})
    if any(b in buckets for b in (36, 64)) and (2, 2) not in ab_pairs:
        ab_pairs.append((2, 2))

    needed: List[Tuple[int, int, int, int]] = []
    for nq in buckets:
        for alpha, beta in ab_pairs:
            tkey = f"{nq}:{alpha}:{beta}"
            if (nq, alpha, beta, dps) in _GJ_CACHE:
                continue
            if tkey not in disk_data:
                needed.append((nq, alpha, beta, dps))

    if needed:
        workers = min(n_workers, len(needed))
        if workers > 1:
            ctx = multiprocessing.get_context("fork")
            with ProcessPoolExecutor(max_workers=workers, mp_context=ctx) as ex:
                for task, xs_s, ws_s in ex.map(_compute_gj_worker, needed):
                    nq, alpha, beta, _ = task
                    disk_data[f"{nq}:{alpha}:{beta}"] = {"xs": xs_s, "ws": ws_s}
        else:
            for task in needed:
                _, xs_s, ws_s = _compute_gj_worker(task)
                nq, alpha, beta, _ = task
                disk_data[f"{nq}:{alpha}:{beta}"] = {"xs": xs_s, "ws": ws_s}
        cache_path.write_text(json.dumps(disk_data))

    loaded = 0
    with mp.workdps(dps + 15):
        for nq in buckets:
            for alpha, beta in ab_pairs:
                key = (nq, alpha, beta, dps)
                if key not in _GJ_CACHE:
                    entry = disk_data[f"{nq}:{alpha}:{beta}"]
                    xs_mp = [mp.mpf(s) for s in entry["xs"]]
                    ws_mp = [mp.mpf(s) for s in entry["ws"]]
                    _GJ_CACHE[key] = (xs_mp, ws_mp)
                    loaded += 1

    if precompute_jacobi:
        with mp.workdps(dps):
            for nq in buckets:
                for alpha, beta in ab_pairs:
                    xs, _ = _GJ_CACHE[(nq, alpha, beta, dps)]
                    jacobi_table_mp(nq, alpha, beta, xs, dps=dps)
                if nq in (36, 64) and (nq, 0, 0, dps) in _GJ_CACHE:
                    xs_00, _ = _GJ_CACHE[(nq, 0, 0, dps)]
                    jacobi_table_mp(nq, 2, 2, xs_00, dps=dps)
                    jacobi_table_mp(nq, 0, 4, xs_00, dps=dps)
    return loaded


def hurwitz_tail_mp(
    vals_and_ns: Sequence[Tuple[int, mp.mpf | mp.mpc]],
    alpha0: mp.mpf | float | str,
    n_start: int,
    dps: int = 110,
) -> mp.mpf | mp.mpc:
    """Fit asymptotic expansion sum_{j=0}^{K-1} c_j n^{-(alpha0+j)} and evaluate tail sum_{n>=n_start} via Hurwitz zeta."""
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


def jacobi_table_mp(
    n_max: int, alpha: int, beta: int, xs: Sequence[mp.mpf], dps: Optional[int] = None
) -> List[List[mp.mpf]]:
    """Build Jacobi polynomials P_n^(alpha, beta)(xs) for n = 0..n_max with node-safe caching."""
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


# ---------------------------------------------------------------------------
# 1. Exact 5-Channel Partial-Wave Projector (D4_s, D4_d22, D4_d44, D6_s, D10_s)
# ---------------------------------------------------------------------------


CHANNEL_SPECS: Dict[str, Tuple[int, int, str, int]] = {
    "D4_s": (0, 0, "s", 0),
    "D4_d22": (0, 4, "t", 2),
    "D4_d44": (0, 8, "t", 4),
    "D6_s": (1, 1, "s", 0),
    "D10_s": (3, 3, "s", 0),
}


def project_channel_mp(
    res_fn: Callable[[mp.mpf], mp.mpf],
    m2_val: mp.mpf,
    deg_max: int,
    channel: str,
    dps: int = 110,
    j_eval_max: Optional[int] = None,
) -> List[Tuple[int, mp.mpf]]:
    """Exact 110-digit projection of polynomial residue R(t) at s=m2_val onto channel partial waves."""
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


def project_residue_5ch_mp(
    res_fn: Callable[[mp.mpf], mp.mpf],
    m2_val: mp.mpf,
    deg_max: int,
    dps: int = 110,
    channels: Sequence[str] = ("D4_s", "D4_d22", "D4_d44", "D6_s", "D10_s"),
    j_eval_max: Optional[int] = None,
) -> Dict[str, List[Tuple[int, mp.mpf]]]:
    """Project one residue polynomial R(t) across all requested channels."""
    return {
        ch: project_channel_mp(res_fn, m2_val, deg_max, ch, dps=dps, j_eval_max=j_eval_max)
        for ch in channels
    }


def eval_wigner_d_mp(J: int, m1: int, m2: int, z: mp.mpf) -> mp.mpf:
    """Exact orthonormal Wigner d^J_{m1, m2}(z) for (m1,m2) in {(0,0),(2,0),(2,2),(4,4)}."""
    if (m1, m2) == (0, 0):
        return mp.legendre(J, z)
    if (m1, m2) == (2, 0):
        c = mp.sqrt(mp.factorial(J + 2) * mp.factorial(J - 2)) / mp.factorial(J)
        return c * ((1 - z * z) / 4) * mp.jacobi(J - 2, 2, 2, z)
    if (m1, m2) == (2, 2):
        return ((1 + z) / 2) ** 2 * mp.jacobi(J - 2, 0, 4, z)
    if (m1, m2) == (4, 4):
        return ((1 + z) / 2) ** 4 * mp.jacobi(J - 4, 0, 8, z)
    raise ValueError(f"Unsupported Wigner-d indices ({m1}, {m2})")


# ---------------------------------------------------------------------------
# 2. Exact 110-Digit Virasoro-Shapiro, 5-Point KLT & Coupled 2x2 Gram Engine
# ---------------------------------------------------------------------------


def F_VS_mp(s: mp.mpf | mp.mpc, t: mp.mpf | mp.mpc) -> mp.mpf | mp.mpc:
    """Exact reduced Virasoro-Shapiro amplitude f_VS(s, t, u) with +1/(stu) pole."""
    u = -s - t
    return (mp.gamma(1 - s) * mp.gamma(1 - t) * mp.gamma(1 - u)) / (
        s * t * u * mp.gamma(1 + s) * mp.gamma(1 + t) * mp.gamma(1 + u)
    )


def vs_res_at(n_lv: int, scale_lam: int | mp.mpf, t_arg: mp.mpf) -> mp.mpf:
    """Exact residue lim_{s -> lam*n_lv} (lam*n_lv - s) lam^{-3} F_VS(s/lam, t/lam, u/lam)."""
    lam_m = mp.mpf(scale_lam)
    val = mp.mpf(1) / ((mp.factorial(n_lv) * lam_m) ** 2)
    for j in range(1, n_lv):
        val *= (t_arg / lam_m + j) ** 2
    return val


def res_I5_a_neg_n(
    n: int, b: mp.mpf | mp.mpc, c: mp.mpf | mp.mpc, d: mp.mpf | mp.mpc, e: mp.mpf | mp.mpc
) -> mp.mpc:
    """Pole-free exact terminating residue of I5(a, b, c, d, e) at a = -n (handles b+c+e-n <= 0)."""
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


def res_I5_dp_s45_1(n: int, c: mp.mpf | mp.mpc) -> mp.mpc:
    """Exact analytic double residue lim_{s45->1} (s45-1) res_I5_a_neg_n(n, b, c, d, e) with c+e-n=1-s45."""
    if n < 0:
        return mp.mpc(0)
    acc = -mp.mpc(1) / mp.factorial(n)
    for j in range(1, n + 1):
        acc *= j - c
    return acc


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


def _A_YM_mp(order: Sequence[int], lams: Sequence[Sequence[mp.mpc]]) -> mp.mpc:
    num = ang_mp(lams[0], lams[1]) ** 4
    den = mp.mpc(1)
    for k in range(5):
        den *= ang_mp(lams[order[k]], lams[order[(k + 1) % 5]])
    return num / den


def make_5pt_kin_pole_s12(
    s12_val: mp.mpf | mp.mpc,
    cos_th23: mp.mpf,
    s34_val: mp.mpf,
    s45_val: mp.mpf,
    phi_34: mp.mpf = mp.mpf("0.41"),
) -> List[List[mp.mpc]]:
    """Construct exact complexified/real 5-point massless momenta at s12_val with prescribed (s34, s45, cos_th23)."""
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


def _s_pair_list(ps: Sequence[Sequence[mp.mpf | mp.mpc]], i: int, j: int, alpha_scale: mp.mpf) -> mp.mpf | mp.mpc:
    pi, pj = ps[i], ps[j]
    return alpha_scale * 2 * (pi[0] * pj[0] - pi[1] * pj[1] - pi[2] * pj[2] - pi[3] * pj[3])


def res_A5_open_s12(
    ps: List[List[mp.mpf | mp.mpc]],
    perm: Sequence[int],
    lams: List[List[mp.mpc]],
    n: int,
    alpha_scale: mp.mpf = mp.mpf(1),
) -> mp.mpc:
    """Exact closed-form residue of A5_open(perm) at alpha_scale * s_{p0,p1} = n."""
    p0, p1, p2, p3, p4 = perm
    s12 = mp.mpf(n)
    s23 = _s_pair_list(ps, p1, p2, alpha_scale)
    s34 = _s_pair_list(ps, p2, p3, alpha_scale)
    s45 = _s_pair_list(ps, p3, p4, alpha_scale)
    s51 = _s_pair_list(ps, p4, p0, alpha_scale)
    s13 = s45 - s12 - s23
    s24 = s51 - s23 - s34

    rF1 = -s12 * s34 * res_I5_a_neg_n(n, -s34, 1 - s23, -s24, -s13)
    rF2 = -s13 * s24 * res_I5_a_neg_n(n - 1, 1 - s34, 1 - s23, -s24 - 1, -s13 - 1) if n >= 1 else mp.mpc(0)
    return (rF1 * _A_YM_mp([p0, p1, p2, p3, p4], lams) + rF2 * _A_YM_mp([p0, p2, p1, p3, p4], lams)) / alpha_scale


def res_A5_open_dp_s45_1(
    ps: List[List[mp.mpf | mp.mpc]],
    perm: Sequence[int],
    lams: List[List[mp.mpc]],
    n: int,
    alpha_scale: mp.mpf = mp.mpf(1),
) -> mp.mpc:
    """Exact analytic double residue lim_{a*s_{p3,p4}->1} (a*s_{p3,p4}-1) res_A5_open_s12(...)."""
    p0, p1, p2, p3, p4 = perm
    s12 = mp.mpf(n)
    s23 = _s_pair_list(ps, p1, p2, alpha_scale)
    s34 = _s_pair_list(ps, p2, p3, alpha_scale)
    s45 = mp.mpf(1)
    s51 = _s_pair_list(ps, p4, p0, alpha_scale)
    s13 = s45 - s12 - s23
    s24 = s51 - s23 - s34

    drF1 = -s12 * s34 * res_I5_dp_s45_1(n, 1 - s23)
    drF2 = -s13 * s24 * res_I5_dp_s45_1(n - 1, 1 - s23) if n >= 1 else mp.mpc(0)
    return (drF1 * _A_YM_mp([p0, p1, p2, p3, p4], lams) + drF2 * _A_YM_mp([p0, p2, p1, p3, p4], lams)) / (
        alpha_scale ** 2
    )


def res_M5_VS_s12(ps: List[List[mp.mpf | mp.mpc]], n: int, alpha_scale: mp.mpf = mp.mpf(1)) -> mp.mpc:
    """Exact closed-form residue of 5-point KLT M_5^{VS} at physical s_{12} = n / alpha_scale."""
    lams = [spinor_mp(p)[0] for p in ps]
    s34 = _s_pair_list(ps, 2, 3, alpha_scale)
    rL = res_A5_open_s12(ps, [0, 1, 2, 3, 4], lams, n, alpha_scale)
    rR = res_A5_open_s12(ps, [1, 0, 3, 2, 4], lams, n, alpha_scale)
    return (((-1) ** n) * mp.sin(mp.pi * s34) / (mp.pi * alpha_scale)) * rL * rR


def res_M5_VS_dp_s12_n_s45_1(ps: List[List[mp.mpf | mp.mpc]], n: int, alpha_scale: mp.mpf = mp.mpf(1)) -> mp.mpc:
    """Exact analytic double residue of M_5^{VS} at (a*s12 = n, a*s45 = 1)."""
    lams = [spinor_mp(p)[0] for p in ps]
    s34 = _s_pair_list(ps, 2, 3, alpha_scale)
    drL = res_A5_open_dp_s45_1(ps, [0, 1, 2, 3, 4], lams, n, alpha_scale)
    rR = res_A5_open_s12(ps, [1, 0, 3, 2, 4], lams, n, alpha_scale)
    return (((-1) ** n) * mp.sin(mp.pi * s34) / (mp.pi * alpha_scale)) * drL * rR


def vs_2x2_residues_closed(n: int, z: mp.mpf) -> Tuple[mp.mpf, mp.mpf, mp.mpf]:
    """Closed-form (R11, R12, R22) at level n >= 2 for Type II VS (hh, h sigma_1) system."""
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
    """Exact 110-digit eigenvalues (l_min, l_max) and determinant of symmetric 2x2 [[g11,g12],[g12,g22]]."""
    det = g11 * g22 - g12 * g12
    tr = g11 + g22
    disc = mp.sqrt((g11 - g22) ** 2 + 4 * g12 * g12)
    l_max = (tr + disc) / 2
    l_min = det / l_max if abs(l_max) > mp.mpf("1e-90") else (tr - disc) / 2
    return l_min, l_max, det


def compute_vs_2x2_gram_table_mp(n_max: int = 20, dps: int = 110) -> List[Dict[str, Any]]:
    """Compute exact 110-digit coupled 2x2 (hh <-> h sigma_1) Gram matrices for Type II VS across n=2..n_max."""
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

            for J in range(2, j_top + 1, 2):
                pref = mp.mpf(2 * J + 1) / 2
                c20 = mp.sqrt(mp.factorial(J + 2) * mp.factorial(J - 2)) / mp.factorial(J)
                g11 = pref * sum(ws[i] * t00[J][i] * r11_v[i] for i in range(nq))
                g12 = pref * c20 * sum(ws[i] * w_20[i] * t22[J - 2][i] * r12_v[i] for i in range(nq))
                g22 = pref * sum(ws[i] * w_22[i] * t04[J - 2][i] * r22_v[i] for i in range(nq))
                lmin, lmax, det = gram_2x2_eigs_mp(g11, g12, g22)
                det_rel = det / (g11 * g22)
                rows.append({
                    "n": n,
                    "J": J,
                    "is_leading_regge": J == j_top,
                    "G11": g11,
                    "G12": g12,
                    "G22": g22,
                    "lambda_min": lmin,
                    "lambda_max": lmax,
                    "det": det,
                    "det_rel": det_rel,
                    "lmin_rel": lmin / g11,
                })
    return rows


# ---------------------------------------------------------------------------
# 3. EFT Wilson Extractor, B2 Arc Deficit & Commit 5706406 Island Loader
# ---------------------------------------------------------------------------


def extract_eft_wilsons_mp(
    eval_f_fn: Callable[[mp.mpf | mp.mpc, mp.mpf | mp.mpc], mp.mpf | mp.mpc],
    radius: str = "0.02",
    n_circle: int = 96,
    dps: int = 110,
    subtract_massless_pole: bool = True,
    dilaton_pole_coeff: str = "0",
) -> Dict[str, Any]:
    """Extract exact (g_0, g_2, g_3, a_3^2) via 110-digit Cauchy circle DFTs.

    Conventions matching 2201.06602 & commit 5706406 (8*pi*G = 1):
      f(s, t, u) = 1/(stu) + dilaton_pole_coeff/s + a_3^2 * (tu/s) + g_0 + g_2*(s^2+t^2+u^2) + g_3*stu + ...
    Note a_3^2 = (1/4)*|g_hat_3|^2 in 2201.06602 Eq. 2.7a.
    On two distinct rays (s,t)=(z,z) [tu/s=-2z] and (s,t)=(z,2z) [tu/s=-6z], comparing z^1 coefficients
    isolates pure a_3^2 * (tu/s) from any spurious O(z^1) term proportional to s.
    """
    with mp.workdps(dps):
        rc = mp.mpf(radius)
        dil = mp.mpf(dilaton_pole_coeff)

        def circle_coeffs(t_mult: int) -> List[mp.mpf]:
            vals = []
            for m in range(n_circle):
                sv = rc * mp.exp(2j * mp.pi * m / n_circle)
                tv = t_mult * sv
                uv = -sv - tv
                fv = eval_f_fn(sv, tv)
                if subtract_massless_pole:
                    fv = fv - 1 / (sv * tv * uv)
                if dil != 0:
                    fv = fv - dil / sv
                vals.append(fv)
            out_c = []
            for k in range(4):
                acc = sum(vals[m] * mp.exp(-2j * mp.pi * k * m / n_circle) for m in range(n_circle))
                out_c.append(mp.re(acc / (n_circle * (rc ** k))))
            return out_c

        c_sym = circle_coeffs(1)   # (z, z, -2z): tu/s = -2z, s^2+t^2+u^2 = 6z^2, stu = -2z^3
        c_asy = circle_coeffs(2)   # (z, 2z, -3z): tu/s = -6z
        g0 = c_sym[0]
        # c_sym[1] = -2*a3_sq + c_s, c_asy[1] = -6*a3_sq + c_s  =>  a3_sq = (c_sym[1] - c_asy[1]) / 4
        a3_sq = (c_sym[1] - c_asy[1]) / 4
        g2 = c_sym[2] / 6
        g3 = -c_sym[3] / 2
        return {
            "g0": float(g0),
            "g0_mp": g0,
            "a3_sq": float(a3_sq),
            "g3_hat_sq": float(4 * a3_sq),
            "g2": float(g2),
            "g3": float(g3),
            "g2_over_g0": float(g2 / g0) if abs(g0) > mp.mpf("1e-30") else None,
            "g3_over_g0": float(g3 / g0) if abs(g0) > mp.mpf("1e-30") else None,
        }


def load_5706406_island_bounds() -> Dict[str, Any]:
    """Load exact non-SUSY 4D bootstrap island bounds from commit 5706406 (plus Stage 1A SUSY benchmark)."""
    d = json.loads(ISLAND_5706406_JSON.read_text())
    exp1a = d["exp1a_nonsusy_exact_sdpb"]
    exp1c = d["exp1c_nonsusy_bh_sdpb"]

    def _find(rows: List[Dict[str, Any]], **cond: Any) -> float:
        for r in rows:
            if all(r.get(k) == v for k, v in cond.items()):
                return float(r["value"])
        raise KeyError(f"Missing {cond} in commit 5706406 JSON")

    slice_2d = sorted(
        [(float(r["param"]), float(r["value"])) for r in exp1a if r.get("kind") == "slice_2d_g0_at_a3sq"],
        key=lambda x: x[0],
    )
    bm = json.loads(BENCHMARK_STAGE1_JSON.read_text())
    return {
        "std_R12_g0_max": _find(exp1a, group="std", R=12, obj_kind="g0_max"),
        "std_R12_a3sq_max": _find(exp1a, group="std", R=12, obj_kind="a3sq_max"),
        "std_R12_f0_max": _find(exp1a, group="std", R=12, obj_kind="f0_max"),
        "std_R10_g0_max": _find(exp1a, group="std", R=10, obj_kind="g0_max"),
        "std_R10_a3sq_max": _find(exp1a, group="std", R=10, obj_kind="a3sq_max"),
        "pg_gap4_R12_g0_max": _find(exp1a, group="pg_gap4", R=12, obj_kind="g0_max"),
        "pg_gap4_R12_a3sq_max": _find(exp1a, group="pg_gap4", R=12, obj_kind="a3sq_max"),
        "no_j0_R10_g0_max": _find(exp1a, group="no_j0", R=10, obj_kind="g0_max"),
        "no_j0_R10_a3sq_max": _find(exp1a, group="no_j0", R=10, obj_kind="a3sq_max"),
        "slice_2d_R10_a3sq_g0max": slice_2d,
        "bh_matched_eta085_g0_min": _find(exp1c, bh_model="bh_matched", eta_val=0.85, obj_kind="g0_min"),
        "bh_matched_eta085_g0_max": _find(exp1c, bh_model="bh_matched", eta_val=0.85, obj_kind="g0_max"),
        "bh_matched_eta085_a3sq_max": _find(exp1c, bh_model="bh_matched", eta_val=0.85, obj_kind="a3sq_max"),
        "susy_stage1a_R14_p085_g0_max": float(bm["vs_2201_06602_comparison"]["stage1a_r14_susy_pir01"]),
        "susy_stage1a_R10_p0995_g0_max": float(bm["ablation_lp_r10_pir01"]["stage1a_pmax0.995_yukawa"]["g0_max_lp"]),
    }


def check_gate4_island(g0: float, a3_sq: float, island: Dict[str, Any]) -> Dict[str, Any]:
    """Evaluate membership in commit 5706406's non-SUSY 4D islands + Stage 1A SUSY benchmark."""
    a3_nonneg = a3_sq >= -1e-12
    in_nonsusy_std = (g0 >= 0.0) and (g0 <= island["std_R12_g0_max"]) and a3_nonneg and (a3_sq <= island["std_R12_a3sq_max"])
    in_nonsusy_no_j0 = (g0 >= 0.0) and (g0 <= island["no_j0_R10_g0_max"]) and a3_nonneg and (a3_sq <= island["no_j0_R10_a3sq_max"])
    in_bh_eta085 = (
        (island["bh_matched_eta085_g0_min"] <= g0 <= island["bh_matched_eta085_g0_max"])
        and a3_nonneg
        and (a3_sq <= island["bh_matched_eta085_a3sq_max"])
    )
    in_susy_tight = (abs(a3_sq) < 1e-10) and (0.0 <= g0 <= island["susy_stage1a_R10_p0995_g0_max"])
    return {
        "in_nonsusy_std_R12": bool(in_nonsusy_std),
        "in_nonsusy_no_j0_R10": bool(in_nonsusy_no_j0),
        "in_bh_matched_eta085": bool(in_bh_eta085),
        "in_susy_R10_p0995": bool(in_susy_tight),
        "passes_gate4_nonsusy": bool(in_nonsusy_std),
    }
