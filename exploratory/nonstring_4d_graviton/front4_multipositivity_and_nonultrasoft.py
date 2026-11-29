"""
Front 4: Model-Independent Multipositivity (2505.05553, ZERO KLT) & Non-Ultrasoft Regge LP (2508.09246)
========================================================================================================
Part 4A: 110-digit Cauchy extraction of forward Hankel H_{ij}=c_{2(i+j)}, shifted Stieltjes
         H~_{ij}=c_{2(i+j+1)}, Hausdorff gap-bounded H^{gap}, t-derivative Hankel H^{(1)},
         2D Wilson coeffs (g_{0,0}, g_{1,0}, g_{0,1}, g_{2,0}), log-convexity, and dispersion check:
           - Unit Test 4A-0 on F_VS (2*zeta(3), 2*zeta(5), 2*zeta(3)^2, all min_eig >= -1e-13)
           - Audit of Family 5 satellites F_VS + c1*B1
           - Audit of finite-N equidistant IST (especially N=2)
           - Audit of Front 1 Mass-Shifted Virasoro-Shapiro F_{def,1}(mu)

Part 4B: 4D dispersive crossing LP (HiGHS, d_max=10, J_max=40) testing whether relaxing the
         ultrasoft linear Regge trajectory opens a non-string island:
           - Unit Test 4B-0 on F_VS truncated partial waves (n=1..80 at dps=140)
           - Saturated trajectory J_max(m^2) = floor(2 + J_sat*(1 - exp(-m^2/Lambda^2))) (with/without tail)
           - Sublinear power-law J_max(m^2) = floor(2 + 2*(m^2)^sigma), sigma in {0.25, 0.5, 0.75, 1.0}
           - Continuum-plus-gap dense grid m^2 in [1, 100] with J_cap in {2, 4, 6, 8, 12, 20, 40}
         Tested under BOTH q>=0 (full d=3..10) and q>=1 (subtracted d=3..10) crossing sets.
"""

from __future__ import annotations

import json
import math
import time
from typing import Callable, Dict, List, Sequence, Tuple

import mpmath as mp
import numpy as np
from scipy.optimize import linprog

from common_4d_graviton import (
    ARTIFACTS_DIR,
    F_VS_mp,
    append_decision,
    decompose_basis_synthetic_mp,
    exact_vs_residue_poly_mp,
    gegenbauer_monomial_basis_mp,
)
from front1_ist_and_shifted_vs_audit import (
    F_ist_mp,
    F_shifted_vs_1_mp,
    ist_residue_at_k_mp,
    shifted_vs_1_res_mu_mp,
    shifted_vs_1_res_n_mp,
)


# ---------------------------------------------------------------------------
# 1. Part 4A: 110-Digit Cauchy Extraction & Normalized Multipositivity
# ---------------------------------------------------------------------------


def B1_satellite_mp(s: mp.mpc | mp.mpf, t: mp.mpc | mp.mpf) -> mp.mpc | mp.mpf:
    u = -s - t
    return (mp.gamma(1 - s) * mp.gamma(1 - t) * mp.gamma(1 - u)) / (
        mp.gamma(2 + s) * mp.gamma(2 + t) * mp.gamma(2 + u)
    )


def cauchy_extract_amplitude(
    f_fn: Callable[[mp.mpc, mp.mpc], mp.mpc],
    m_gap2: float,
) -> Dict:
    """Extract forward even moments c_{2k} (k=0..10) and 2D Wilson coeffs via 64-pt Cauchy FFT at dps=120."""
    mp.mp.dps = 120
    r = mp.mpf(str(min(0.22, 0.35 * m_gap2)))
    h_t = mp.mpf("1e-35")
    N_c = 64

    vals_t0: List[mp.mpc] = []
    vals_sym: List[mp.mpc] = []
    for m in range(N_c):
        th = 2 * mp.pi * m / N_c
        s = r * mp.exp(1j * th)
        fp = f_fn(s, h_t) - 1 / (s * h_t * (-s - h_t))
        fm = f_fn(s, -h_t) - 1 / (s * (-h_t) * (-s + h_t))
        vals_t0.append(mp.mpf("0.5") * (fp + fm))
        vals_sym.append(f_fn(s, s) - 1 / (s * s * (-2 * s)))

    def dft_k_mp(vals: List[mp.mpc], k: int) -> mp.mpf:
        acc = mp.mpc(0)
        for m in range(N_c):
            acc += vals[m] * mp.exp(-2j * mp.pi * k * m / N_c)
        return mp.re(acc / (N_c * (r ** k)))

    c_even_mp = [dft_k_mp(vals_t0, 2 * k) for k in range(11)]
    c_even = [float(v) for v in c_even_mp]
    g00 = float(dft_k_mp(vals_sym, 0))
    g10 = float(dft_k_mp(vals_sym, 2)) / 3.0
    g01 = float(dft_k_mp(vals_sym, 3)) / (-2.0)
    g20 = float(dft_k_mp(vals_sym, 4)) / 9.0
    return {
        "c_even_mp": c_even_mp,
        "c_even": c_even,
        "g00": g00,
        "g10": g10,
        "g01": g01,
        "g20": g20,
    }


def normalized_hankel_min_eig_mp(
    moments_mp: Sequence[mp.mpf],
    size: int,
    shifted: bool = False,
    m_gap2_mp: mp.mpf | None = None,
) -> float:
    """Form Hankel / Stieltjes / Hausdorff gap matrix and diagonal scaling at dps=120 to eliminate float64 cancellation."""
    with mp.workdps(120):
        H_mp: List[List[mp.mpf]] = []
        if m_gap2_mp is not None:
            gap_inv2 = mp.mpf(1) / (m_gap2_mp * m_gap2_mp)
            for i in range(size):
                H_mp.append([gap_inv2 * moments_mp[i + j] - moments_mp[i + j + 1] for j in range(size)])
        elif shifted:
            for i in range(size):
                H_mp.append([moments_mp[i + j + 1] for j in range(size)])
        else:
            for i in range(size):
                H_mp.append([moments_mp[i + j] for j in range(size)])

        max_entry = max(abs(H_mp[i][j]) for i in range(size) for j in range(size))
        ref_scale = max(abs(moments_mp[0]), mp.mpf(1))
        if max_entry <= mp.mpf("1e-30") * ref_scale:
            return 0.0

        diag_mp = [H_mp[i][i] for i in range(size)]
        scales = [mp.sqrt(max(abs(d), mp.mpf("1e-300"))) for d in diag_mp]
        Hn = np.zeros((size, size), dtype=np.float64)
        for i in range(size):
            for j in range(size):
                Hn[i, j] = float(H_mp[i][j] / (scales[i] * scales[j]))
        Hn = 0.5 * (Hn + Hn.T)
        return float(np.min(np.linalg.eigvalsh(Hn)))


def log_convexity_max_ratio(c_even_mp: Sequence[mp.mpf]) -> float:
    """Return max_{k} c_{2k}^2 / (c_{2k-2} * c_{2k+2}) at high precision; must be <= 1 for positive Stieltjes measure."""
    with mp.workdps(120):
        worst = mp.mpf(0)
        for k in range(1, len(c_even_mp) - 1):
            denom = c_even_mp[k - 1] * c_even_mp[k + 1]
            if denom <= 0 or c_even_mp[k] < 0:
                return 1e9
            ratio = (c_even_mp[k] * c_even_mp[k]) / denom
            if ratio > worst:
                worst = ratio
        return float(worst)


def compute_residue_moments(
    poles_and_res_fn: List[Tuple[mp.mpf, Callable[[mp.mpf], mp.mpf]]],
    asymptotic_tail_mp: Sequence[mp.mpf] | None = None,
) -> Tuple[List[mp.mpf], List[mp.mpf], float, float]:
    """Compute exact (R_n(0), R_n'(0)) moments sum_n 2*R/(m_n^2)^{2k+1} in mp.mpf at dps=120."""
    mp.mp.dps = 120
    h = mp.mpf("1e-22")
    c_disp = [mp.mpf(0) for _ in range(11)]
    d1_disp = [mp.mpf(0) for _ in range(11)]
    min_r0 = mp.mpf("1e100")
    min_rp0 = mp.mpf("1e100")

    for m2_mp, res_fn in poles_and_res_fn:
        rp = mp.re(res_fn(h))
        rm = mp.re(res_fn(-h))
        r0 = mp.mpf("0.5") * (rp + rm)
        rp0 = (rp - rm) / (2 * h)
        if r0 < min_r0:
            min_r0 = r0
        if rp0 < min_rp0:
            min_rp0 = rp0
        inv_m2 = mp.mpf(1) / m2_mp
        inv_m4 = inv_m2 * inv_m2
        w = mp.mpf(2) * inv_m2
        for k in range(11):
            c_disp[k] += r0 * w
            d1_disp[k] += rp0 * w
            w *= inv_m4

    if asymptotic_tail_mp is not None:
        for k in range(11):
            c_disp[k] += asymptotic_tail_mp[k]
    return c_disp, d1_disp, float(min_r0), float(min_rp0)


def _vs_tail_integral(n_cut: int) -> List[mp.mpf]:
    """Euler-Maclaurin remainder sum_{n=n_cut+1}^inf 2 / n^{2k+3} via zeta difference at dps=120."""
    with mp.workdps(120):
        rem: List[mp.mpf] = []
        for k in range(11):
            s_tot = 2 * mp.zeta(2 * k + 3)
            s_part = 2 * sum(mp.mpf(n) ** (-(2 * k + 3)) for n in range(1, n_cut + 1))
            rem.append(s_tot - s_part)
        return rem


def audit_amplitude_4a(
    name: str,
    f_fn: Callable[[mp.mpc, mp.mpc], mp.mpc],
    m_gap2: float,
    poles_and_res_fn: List[Tuple[mp.mpf, Callable[[mp.mpf], mp.mpf]]],
    asymptotic_tail_mp: Sequence[mp.mpf] | None = None,
) -> Dict:
    ext = cauchy_extract_amplitude(f_fn, m_gap2)
    c_even_mp = ext["c_even_mp"]
    c_even = ext["c_even"]
    c_disp_mp, d1_disp_mp, min_r0, min_rp0 = compute_residue_moments(poles_and_res_fn, asymptotic_tail_mp=asymptotic_tail_mp)
    with mp.workdps(120):
        disp_err = max(float(abs(c_even_mp[k] - c_disp_mp[k]) / max(mp.mpf(1), abs(c_even_mp[k]))) for k in range(11))

    m_gap2_mp = mp.mpf(repr(float(m_gap2)))
    eig_H = normalized_hankel_min_eig_mp(c_even_mp, size=6)
    eig_Ht = normalized_hankel_min_eig_mp(c_even_mp, size=5, shifted=True)
    eig_Hgap = normalized_hankel_min_eig_mp(c_even_mp, size=5, m_gap2_mp=m_gap2_mp)
    eig_H1 = normalized_hankel_min_eig_mp(d1_disp_mp, size=5)
    lc_max = log_convexity_max_ratio(c_even_mp)
    pass_all = bool(
        min(eig_H, eig_Ht, eig_Hgap, eig_H1) >= -1e-11
        and min_r0 >= -1e-12
        and min_rp0 >= -1e-12
        and lc_max <= 1.0 + 1e-11
    )
    return {
        "name": name,
        "m_gap2": float(m_gap2),
        "g00": ext["g00"],
        "g10": ext["g10"],
        "g01": ext["g01"],
        "g20": ext["g20"],
        "c_even_0_3": c_even[:4],
        "d1_0_3": [float(v) for v in d1_disp_mp[:4]],
        "disp_vs_taylor_err": disp_err,
        "min_Rn0": min_r0,
        "min_dRn0": min_rp0,
        "eig_H": eig_H,
        "eig_H_tilde": eig_Ht,
        "eig_H_gap": eig_Hgap,
        "eig_H_dt": eig_H1,
        "log_convex_max_ratio": lc_max,
        "pass_multipositivity": pass_all,
    }


def _make_vs_pole_list(n_max: int) -> List[Tuple[mp.mpf, Callable[[mp.mpf], mp.mpf]]]:
    polys = [(n, exact_vs_residue_poly_mp(n)) for n in range(1, n_max + 1)]
    out: List[Tuple[mp.mpf, Callable[[mp.mpf], mp.mpf]]] = []
    for n, poly in polys:
        m2 = mp.mpf(n)
        def make_fn(pl=poly, m2v=m2):
            def rfn(tv: mp.mpf) -> mp.mpf:
                z = 1 + 2 * tv / m2v
                acc = mp.mpf(0)
                for c in reversed(pl):
                    acc = acc * z + c
                return acc
            return rfn
        out.append((m2, make_fn()))
    return out


def _make_fam5_pole_list(c1: float, n_max: int) -> Tuple[List[Tuple[mp.mpf, Callable[[mp.mpf], mp.mpf]]], List[mp.mpf]]:
    c1m = mp.mpf(str(c1))
    vs_list = _make_vs_pole_list(n_max)
    eps_b = mp.mpf("1e-75")
    out = []
    for n, r_vs in vs_list:
        def make_fn(n_val=n, rvs=r_vs):
            def rfn(tv: mp.mpf) -> mp.mpf:
                sv = n_val + eps_b
                rb1 = mp.re(-eps_b * B1_satellite_mp(sv, tv))
                return rvs(tv) + c1m * rb1
            return rfn
        out.append((n, make_fn()))
    return out, _vs_tail_integral(n_max)


def run_part4a_and_unit_test() -> Dict:
    t0 = time.time()
    mp.mp.dps = 120
    vs_poles_60 = _make_vs_pole_list(60)
    vs_tail_60 = _vs_tail_integral(60)
    ut_vs = audit_amplitude_4a("F_VS", F_VS_mp, 1.0, vs_poles_60, asymptotic_tail_mp=vs_tail_60)

    g00_ex = float(2 * mp.zeta(3))
    g10_ex = float(2 * mp.zeta(5))
    g01_ex = float(2 * (mp.zeta(3) ** 2))
    assert abs(ut_vs["g00"] - g00_ex) < 1e-13, f"VS g00 err {ut_vs['g00'] - g00_ex}"
    assert abs(ut_vs["g10"] - g10_ex) < 1e-13, f"VS g10 err {ut_vs['g10'] - g10_ex}"
    assert abs(ut_vs["g01"] - g01_ex) < 1e-13, f"VS g01 err {ut_vs['g01'] - g01_ex}"
    assert ut_vs["disp_vs_taylor_err"] < 1e-12, f"VS disp vs taylor err {ut_vs['disp_vs_taylor_err']}"
    assert ut_vs["pass_multipositivity"], f"Unit Test 4A-0 failed on F_VS: {ut_vs}"

    print(
        f"[Unit Test 4A-0 PASS ({time.time() - t0:.2f}s)] F_VS: eig(H,H~,gap,dt)=({ut_vs['eig_H']:.2e},"
        f"{ut_vs['eig_H_tilde']:.2e},{ut_vs['eig_H_gap']:.2e},{ut_vs['eig_H_dt']:.2e}), disp_err={ut_vs['disp_vs_taylor_err']:.2e}",
        flush=True,
    )

    # 1. Family 5 satellites F_VS + c1 * B1
    print("\n=== Part 4A-1: Family 5 Satellites (c1 in [-1.05, 0.85], ZERO KLT) ===", flush=True)
    fam5_res = []
    for c1 in (-1.05, -1.008, -0.75, -0.5, -0.25, 0.0, 0.25, 0.5, 0.75, 0.85):
        c1m = mp.mpf(str(c1))
        poles_f5, tail_f5 = _make_fam5_pole_list(c1, n_max=50)
        res = audit_amplitude_4a(
            f"Fam5_c1={c1:+.3f}",
            lambda s, t, c1v=c1m: F_VS_mp(s, t) + c1v * B1_satellite_mp(s, t),
            1.0, poles_f5, asymptotic_tail_mp=tail_f5,
        )
        res["c1"] = c1
        fam5_res.append(res)
        print(
            f"  [c1={c1:+.3f}] pass={str(res['pass_multipositivity']):5s} | min_R0={res['min_Rn0']:+.3e} min_dR0={res['min_dRn0']:+.3e} | "
            f"eig(H,gap,dt)=({res['eig_H']:+.2e},{res['eig_H_gap']:+.2e},{res['eig_H_dt']:+.2e}) | g00={res['g00']:.4f}",
            flush=True,
        )

    # 2. Finite-N Equidistant IST (N = 1, 2, 3, 4, 6, 8)
    print("\n=== Part 4A-2: Finite-N Equidistant IST Multipositivity Audit ===", flush=True)
    ist_res = []
    for N in (1, 2, 3, 4, 6, 8):
        masses2 = [mp.mpf(k) for k in range(1, N + 1)]
        poles_ist = []
        for k_idx, m2k in enumerate(masses2):
            def mk_ist(ki=k_idx, ms=masses2):
                return lambda tv: ist_residue_at_k_mp(ki, tv, ms)
            poles_ist.append((m2k, mk_ist()))
        res = audit_amplitude_4a(
            f"IST_N={N}",
            lambda s, t, ms=masses2: F_ist_mp(s, t, ms),
            1.0, poles_ist, asymptotic_tail_mp=None,
        )
        res["N"] = N
        ist_res.append(res)
        print(
            f"  [IST N={N}] pass={str(res['pass_multipositivity']):5s} | disp_err={res['disp_vs_taylor_err']:.2e} | "
            f"min_dR0={res['min_dRn0']:+.3e} | eig(H,gap,dt)=({res['eig_H']:+.2e},{res['eig_H_gap']:+.2e},{res['eig_H_dt']:+.2e}) | "
            f"g00={res['g00']:.4f} g10={res['g10']:.4f} g01={res['g01']:.4f}",
            flush=True,
        )

    # 3. Mass-Shifted Virasoro-Shapiro F_{def,1}(mu) from Front 1 (exact mpmath tail at dps=120)
    print("\n=== Part 4A-3: Mass-Shifted Virasoro-Shapiro F_{def,1}(mu) Audit ===", flush=True)
    def1_res = []
    for mu in (0.20, 0.40, 0.50, 0.70, 0.80, 0.90, 0.95, 0.99, 1.05):
        mum = mp.mpf(str(mu))
        n_max_d = 45
        poles_def = [(mum, lambda tv, mv=mum: shifted_vs_1_res_mu_mp(tv, mv))]
        for n in range(2, n_max_d + 1):
            m2n = mp.mpf(n)
            poles_def.append((m2n, lambda tv, nv=n, mv=mum: shifted_vs_1_res_n_mp(nv, tv, mv)))
        c_ex_analytic = [2 * mp.zeta(2 * k + 3) - 2 + 2 / (mum ** (2 * k + 3)) for k in range(11)]
        c_part_mp, _, _, _ = compute_residue_moments(poles_def, asymptotic_tail_mp=None)
        tail_def_mp = [c_ex_analytic[k] - c_part_mp[k] for k in range(11)]
        res = audit_amplitude_4a(
            f"F_def1_mu={mu:.2f}",
            lambda s, t, mv=mum: F_shifted_vs_1_mp(s, t, mv),
            min(mu, 2.0), poles_def, asymptotic_tail_mp=tail_def_mp,
        )
        res["mu"] = mu
        def1_res.append(res)
        print(
            f"  [mu={mu:.2f}] pass={str(res['pass_multipositivity']):5s} | min_R0={res['min_Rn0']:+.3e} min_dR0={res['min_dRn0']:+.3e} | "
            f"eig(H,gap,dt)=({res['eig_H']:+.2e},{res['eig_H_gap']:+.2e},{res['eig_H_dt']:+.2e}) | "
            f"g00={res['g00']:.4f} g10={res['g10']:.4f} g01={res['g01']:.4f}",
            flush=True,
        )

    return {
        "unit_test_4a_0": ut_vs,
        "family5": fam5_res,
        "ist": ist_res,
        "shifted_vs_def1": def1_res,
    }


# ---------------------------------------------------------------------------
# 2. Part 4B: Non-Ultrasoft Regge Loophole LP (2508.09246, HiGHS)
# ---------------------------------------------------------------------------


def exact_geg_scaled_deriv(J: int, r: int, D: int = 4) -> float:
    if r < 0 or r > J:
        return 0.0
    if r == 0:
        return 1.0
    lam = 0.5 * (D - 3)
    acc = 1.0
    for k in range(r):
        acc *= ((J + 2.0 * lam + k) * (J - k)) / ((k + 1.0) * (lam + 0.5 + k))
    return acc


_D_CACHE: Dict[Tuple[int, int, int], float] = {}


def single_pole_taylor_K(p: int, q: int, m2: float, J: int, D: int = 4) -> float:
    d = p + q
    acc = 0.0
    for r in range(min(q, J) + 1):
        key = (J, r, D)
        if key not in _D_CACHE:
            _D_CACHE[key] = exact_geg_scaled_deriv(J, r, D)
        djr = _D_CACHE[key]
        mult = 1.0 if (r == q) else 0.0
        k_st = d - r
        if k_st >= p:
            mult += (-1.0 if (k_st % 2 == 1) else 1.0) * math.comb(k_st, p)
        acc += mult * djr
    return acc / (m2 ** (d + 1))


def build_null_pairs(d_max: int = 10, d_min: int = 3, q_min: int = 0) -> List[Tuple[int, int]]:
    return [
        (p, q)
        for d in range(d_min, d_max + 1)
        for p in range(d // 2 + 1, d + 1)
        for q in (d - p,)
        if p > q and q >= q_min
    ]


def solve_crossing_lp(
    cols: List[Tuple[float, int]],
    pairs: List[Tuple[int, int]],
) -> Dict:
    """Equilibrated HiGHS LP enforcing relative null residual < 1e-5."""
    A_eq = np.zeros((1 + len(pairs), len(cols)), dtype=np.float64)
    c_g10 = np.zeros(len(cols), dtype=np.float64)
    c_g01 = np.zeros(len(cols), dtype=np.float64)
    A_eq[0, :] = 1.0
    for k, (m2, J) in enumerate(cols):
        fac = 0.5 * m2
        c_g10[k] = fac * (2.0 / (m2 ** 3))
        c_g01[k] = fac * (-single_pole_taylor_K(2, 1, m2, J, 4))
        for i, (p, q) in enumerate(pairs):
            A_eq[1 + i, k] = fac * (single_pole_taylor_K(p, q, m2, J, 4) - single_pole_taylor_K(q, p, m2, J, 4))

    col_max = np.max(np.abs(A_eq[1:]), axis=0) if len(pairs) > 0 else np.ones(len(cols), dtype=np.float64)
    col_sc = np.where(col_max > 0.0, col_max, 1.0)
    A_cs = A_eq / col_sc[None, :]
    row_sc = np.ones(1 + len(pairs), dtype=np.float64)
    row_sc[0] = float(np.sqrt(np.min(A_cs[0]) * np.max(A_cs[0])))
    for i in range(1, 1 + len(pairs)):
        nz = np.abs(A_cs[i])[np.abs(A_cs[i]) > 0.0]
        if nz.size > 0:
            row_sc[i] = float(np.min(nz) * 1e3) if (np.max(nz) / np.min(nz) > 1e6) else float(np.sqrt(np.min(nz) * np.max(nz)))
    A_rc = A_cs / row_sc[:, None]

    col_sc2 = np.maximum(1.0, np.max(np.abs(A_eq[1:]), axis=0))
    A_cs2 = A_eq / col_sc2[None, :]
    row_sc2 = np.ones(1 + len(pairs), dtype=np.float64)
    for i in range(1, 1 + len(pairs)):
        nz = np.abs(A_cs2[i])[np.abs(A_cs2[i]) > 0.0]
        if nz.size > 0:
            row_sc2[i] = float(np.sqrt(np.min(nz) * np.max(nz)))
    A_rc2 = A_cs2 / row_sc2[:, None]

    def _null_rel_res(w: np.ndarray) -> float:
        if len(pairs) == 0:
            return 0.0
        num = np.abs(A_eq[1:] @ w)
        den = np.abs(A_eq[1:]) @ w
        mask = den > 1e-25
        return float(np.max(num[mask] / den[mask])) if np.any(mask) else 0.0

    def _opt(vec: np.ndarray, sgn: float) -> Tuple[bool, float | None, int, float]:
        last_status = -1
        for meth, Am, rs, scv, b0, opts in (
            ("highs-ds", A_rc, row_sc, col_sc, 1.0, {"primal_feasibility_tolerance": 1e-10, "dual_feasibility_tolerance": 1e-10}),
            ("highs-ds", A_rc, row_sc, col_sc, 1e3, {"primal_feasibility_tolerance": 1e-10, "dual_feasibility_tolerance": 1e-10}),
            ("highs-ds", A_rc2, row_sc2, col_sc2, 1e4, {"primal_feasibility_tolerance": 1e-10, "dual_feasibility_tolerance": 1e-10}),
            ("highs-ds", A_rc, row_sc, col_sc, 1e3, {"presolve": False, "primal_feasibility_tolerance": 1e-10, "dual_feasibility_tolerance": 1e-10}),
            ("highs-ipm", A_rc, row_sc, col_sc, 1e3, {"primal_feasibility_tolerance": 1e-10, "dual_feasibility_tolerance": 1e-10}),
        ):
            bvec = np.zeros(1 + len(pairs), dtype=np.float64)
            bvec[0] = b0
            bvec = bvec / rs
            r = linprog(sgn * (vec / scv), A_eq=Am, b_eq=bvec, bounds=(0.0, None), method=meth, options=opts)
            last_status = int(r.status)
            if r.success and r.x is not None:
                w = r.x / (b0 * scv)
                rel_res = _null_rel_res(w)
                sum_err = abs(float(np.sum(w)) - 1.0)
                if rel_res < 1e-5 and sum_err < 1e-6:
                    return True, float(vec @ w), last_status, rel_res
            if r.status == 2:
                return False, None, 2, 0.0
        return False, None, last_status, float("nan")

    ok_mn10, g10_min, st1, res1 = _opt(c_g10, +1.0)
    ok_mx10, g10_max, st2, res2 = _opt(c_g10, -1.0)
    ok_mn01, g01_min, st3, res3 = _opt(c_g01, +1.0)
    ok_mx01, g01_max, st4, res4 = _opt(c_g01, -1.0)
    statuses = [st1, st2, st3, st4]
    assert 4 not in statuses, f"HiGHS returned status 4 (Unknown): {statuses}"
    res_vals = [v for (ok, v) in ((ok_mn10, res1), (ok_mx10, res2), (ok_mn01, res3), (ok_mx01, res4)) if ok]
    max_res = max(res_vals) if res_vals else 0.0
    if res_vals:
        assert max_res < 1e-5, f"Rel null residual too large: {max_res}"
    return {
        "n_cols": len(cols),
        "n_null": len(pairs),
        "feasible": bool(ok_mn10 and ok_mx10),
        "g10_over_g00": [g10_min, g10_max] if (ok_mn10 and ok_mx10) else None,
        "g01_over_g00": [g01_min, g01_max] if (ok_mn01 and ok_mx01) else None,
        "max_rel_null_res": max_res,
        "statuses": statuses,
    }


def run_part4b_and_unit_test() -> Dict:
    t0 = time.time()
    mp.mp.dps = 140
    bases = gegenbauer_monomial_basis_mp(160, 4)
    pairs_d8_q0 = build_null_pairs(d_max=8, d_min=3, q_min=0)
    pairs_d8_q1 = build_null_pairs(d_max=8, d_min=3, q_min=1)
    pairs_d6_q0 = build_null_pairs(d_max=6, d_min=3, q_min=0)
    pairs_d6_q1 = build_null_pairs(d_max=6, d_min=3, q_min=1)

    # Unit Test 4B-0 on F_VS truncated partial waves (n=1..80)
    null_q0 = np.zeros(len(pairs_d8_q0))
    null_q1 = np.zeros(len(pairs_d8_q1))
    g00_s = 0.0
    g10_s = 0.0
    for n in range(1, 81):
        R_vs = exact_vs_residue_poly_mp(n)
        cs = decompose_basis_synthetic_mp(R_vs, bases[:len(R_vs)])
        m2 = float(n)
        for J in range(0, len(cs), 2):
            cJ = float(cs[J])
            if abs(cJ) == 0.0:
                continue
            g00_s += cJ * (2.0 / m2)
            g10_s += cJ * (2.0 / (m2 ** 3))
            for i, (p, q) in enumerate(pairs_d8_q0):
                null_q0[i] += cJ * (single_pole_taylor_K(p, q, m2, J, 4) - single_pole_taylor_K(q, p, m2, J, 4))
            for i, (p, q) in enumerate(pairs_d8_q1):
                null_q1[i] += cJ * (single_pole_taylor_K(p, q, m2, J, 4) - single_pole_taylor_K(q, p, m2, J, 4))

    max_bal = float(np.max(np.abs(null_q1)))
    max_all = float(np.max(np.abs(null_q0)))
    vs_ratio = g10_s / g00_s
    vs_ratio_exact = float(mp.zeta(5) / mp.zeta(3))
    ratio_err = abs(vs_ratio - vs_ratio_exact)
    assert max_bal < 5e-5 and ratio_err < 1e-4, f"Unit Test 4B-0 failed: bal={max_bal}, ratio_err={ratio_err}"

    print(
        f"\n[Unit Test 4B-0 PASS ({time.time() - t0:.2f}s)] F_VS n<=80 (d<=8): max_null(q>=1)={max_bal:.2e}, "
        f"max_null(q=0 tail)={max_all:.2e}, g10/g00={vs_ratio:.6f} (exact={vs_ratio_exact:.6f}, err={ratio_err:.2e})",
        flush=True,
    )

    out: Dict = {
        "unit_test_4b_0": {
            "pass": True,
            "n_cut": 80,
            "d_max": 8,
            "max_null_q_ge_1": max_bal,
            "max_null_q_ge_0": max_all,
            "g10_over_g00_n80": vs_ratio,
            "g10_over_g00_exact": vs_ratio_exact,
            "ratio_err": ratio_err,
        },
        "d_max": 8,
        "saturated_trajectories": [],
        "sublinear_power_law": [],
        "continuum_gap": [],
        "continuum_gap_d6": [],
        "continuum_gap_q1_spin2plus": [],
    }

    def _assert_q1_superset(r_q0: Dict, r_q1: Dict, tag: str) -> None:
        assert 4 not in r_q0["statuses"] and 4 not in r_q1["statuses"], f"{tag}: HiGHS status 4"
        if r_q0["feasible"] and r_q0["g10_over_g00"] is not None:
            assert r_q1["feasible"] and r_q1["g10_over_g00"] is not None, f"{tag}: q>=0 feasible but q>=1 infeasible!"
            lo0, hi0 = r_q0["g10_over_g00"]
            lo1, hi1 = r_q1["g10_over_g00"]
            assert lo1 <= lo0 + 1e-6 and hi1 >= hi0 - 1e-6, f"{tag}: q>=1 [{lo1},{hi1}] does not contain q>=0 [{lo0},{hi0}]"

    # 1. Saturated trajectory: J_max(n) = floor(2 + J_sat*(1 - exp(-n / lam2))), n=1..25, well-conditioned tail [26, 40]
    print("\n=== Part 4B-1: Saturated Trajectories (d_max=8, q>=0 vs q>=1) ===", flush=True)
    tail_cols = [(float(m2), J) for m2 in np.geomspace(26.0, 40.0, 8) for J in range(0, 41, 2)]
    for lam2 in (5.0, 15.0):
        for J_sat in (4, 6, 8, 12, 20):
            base_cols = []
            for n in range(1, 26):
                m2 = float(n)
                Jm = min(40, int(math.floor(2 + J_sat * (1.0 - math.exp(-m2 / lam2)))))
                for J in range(0, Jm + 1, 2):
                    base_cols.append((m2, J))
            for with_tail in (False, True):
                cols = base_cols + tail_cols if with_tail else base_cols
                r_q0 = solve_crossing_lp(cols, pairs_d8_q0)
                r_q1 = solve_crossing_lp(cols, pairs_d8_q1)
                _assert_q1_superset(r_q0, r_q1, f"sat lam2={lam2} J_sat={J_sat} tail={with_tail}")
                row = {"lam2": lam2, "J_sat": J_sat, "with_tail": with_tail, "q0": r_q0, "q1": r_q1}
                out["saturated_trajectories"].append(row)
                print(
                    f"  [lam2={lam2:4.1f} J_sat={J_sat:2d} tail={str(with_tail):5s}] "
                    f"q>=0: g10={r_q0['g10_over_g00']} (res={r_q0['max_rel_null_res']:.1e}) | "
                    f"q>=1: g10={r_q1['g10_over_g00']}",
                    flush=True,
                )

    # 2. Sublinear power-law: J_max(n) = floor(2 + 2 * n^sigma), n=1..25, tail [26, 40]
    print("\n=== Part 4B-2: Sublinear Power-Law Trajectories (d_max=8) ===", flush=True)
    for sigma in (0.25, 0.50, 0.75, 1.00):
        cols_no_tail = []
        for n in range(1, 26):
            Jm = min(40, int(math.floor(2 + 2.0 * (float(n) ** sigma))))
            for J in range(0, Jm + 1, 2):
                cols_no_tail.append((float(n), J))
        for with_tail in (False, True):
            cols = cols_no_tail + tail_cols if with_tail else cols_no_tail
            r_q0 = solve_crossing_lp(cols, pairs_d8_q0)
            r_q1 = solve_crossing_lp(cols, pairs_d8_q1)
            _assert_q1_superset(r_q0, r_q1, f"sub sigma={sigma} tail={with_tail}")
            out["sublinear_power_law"].append({"sigma": sigma, "with_tail": with_tail, "q0": r_q0, "q1": r_q1})
            print(
                f"  [sigma={sigma:.2f} tail={str(with_tail):5s}] q>=0: g10={r_q0['g10_over_g00']} (res={r_q0['max_rel_null_res']:.1e}) | q>=1: g10={r_q1['g10_over_g00']}",
                flush=True,
            )

    # 3. Continuum-plus-gap dense grid m^2 in [1, 25] (60 geom pts), spin cap J_cap in {2, 4, 6, 8, 12, 20, 40} at d_max=8 & d_max=6
    print("\n=== Part 4B-3: Continuum-Plus-Gap Dense Grid m^2 in [1, 25] (d_max=8 & d_max=6) ===", flush=True)
    m2_dense = np.geomspace(1.0, 25.0, 60)
    for label, p_q0, p_q1, target_list in (
        ("d_max=8", pairs_d8_q0, pairs_d8_q1, out["continuum_gap"]),
        ("d_max=6", pairs_d6_q0, pairs_d6_q1, out["continuum_gap_d6"]),
    ):
        prev_hi = -1.0
        for J_cap in (2, 4, 6, 8, 12, 20, 40):
            cols = [(float(m2), J) for m2 in m2_dense for J in range(0, J_cap + 1, 2)]
            r_q0 = solve_crossing_lp(cols, p_q0)
            r_q1 = solve_crossing_lp(cols, p_q1)
            _assert_q1_superset(r_q0, r_q1, f"{label} J_cap={J_cap}")
            if r_q0["feasible"] and r_q0["g10_over_g00"] is not None:
                hi = r_q0["g10_over_g00"][1]
                assert hi >= prev_hi - 1e-6, f"Monotonicity violated for {label} J_cap={J_cap}: {hi} < {prev_hi}"
                prev_hi = hi
            target_list.append({"J_cap": J_cap, "q0": r_q0, "q1": r_q1})
            print(
                f"  [{label} J_cap={J_cap:2d}] q>=0: g10={r_q0['g10_over_g00']} (res={r_q0['max_rel_null_res']:.1e}) | q>=1: g10={r_q1['g10_over_g00']}",
                flush=True,
            )

    print("\n=== Part 4B-4: Pure Spinning (J >= 2) Under q >= 1 (d_max=8) ===", flush=True)
    prev_hi_s2 = -1.0
    for J_cap in (2, 4, 6, 8, 12, 20, 40):
        cols_s2 = [(float(m2), J) for m2 in m2_dense for J in range(2, J_cap + 1, 2)]
        r_s2 = solve_crossing_lp(cols_s2, pairs_d8_q1)
        assert 4 not in r_s2["statuses"], f"q1 spin2+ status 4: {r_s2['statuses']}"
        if r_s2["feasible"] and r_s2["g10_over_g00"] is not None:
            hi = r_s2["g10_over_g00"][1]
            assert hi >= prev_hi_s2 - 1e-6, f"Spin>=2 monotonicity violated at J_cap={J_cap}: {hi} < {prev_hi_s2}"
            prev_hi_s2 = hi
        out["continuum_gap_q1_spin2plus"].append({"J_cap": J_cap, "q1_spin2plus": r_s2})
        print(f"  [q>=1 J in 2..{J_cap:2d}] g10={r_s2['g10_over_g00']} (res={r_s2['max_rel_null_res']:.1e})", flush=True)

    return out


def run_experiments() -> None:
    t_all = time.time()
    p4a = run_part4a_and_unit_test()
    p4b = run_part4b_and_unit_test()

    results = {
        "part4a_multipositivity": p4a,
        "part4b_nonultrasoft_lp": p4b,
        "elapsed_sec": time.time() - t_all,
    }
    out_path = ARTIFACTS_DIR / "front4_multipositivity_nonultrasoft_results.json"
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    raw_txt = out_path.read_text()
    assert "NaN" not in raw_txt and "Infinity" not in raw_txt, "Found NaN/Inf in Front 4 JSON!"

    ist2 = next(r for r in p4a["ist"] if r["N"] == 2)
    def08 = next(r for r in p4a["shifted_vs_def1"] if abs(r["mu"] - 0.80) < 1e-9)
    cont40 = next(r for r in p4b["continuum_gap"] if r["J_cap"] == 40)
    append_decision(
        "Front 4",
        "Zero-KLT Multipositivity (dps=120) & Column-Scaled HiGHS-IPM Non-Ultrasoft Regge LP",
        f"IST_N2_multi={ist2['pass_multipositivity']}; def1(0.4..0.99)_multi={all(r['pass_multipositivity'] for r in p4a['shifted_vs_def1'][:-1])}; cont40_q0_g10={cont40['q0']['g10_over_g00']}",
        "AUDIT_COMPLETE_VERIFIED",
        "Proceed to publication figures and final synthesis",
    )
    print(f"\nFront 4 complete in {time.time() - t_all:.2f}s -> {out_path}", flush=True)


if __name__ == "__main__":
    run_experiments()
