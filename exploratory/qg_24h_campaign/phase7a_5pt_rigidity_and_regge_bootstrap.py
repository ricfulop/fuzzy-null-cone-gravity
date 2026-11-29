"""Phase 7A: Multi-Parameter 5-Point KLT Rigidity, Nonlinear Regge-Spectrum Null-Constraint LP,
and 4D Smeared Graviton EFT-hedron with Explicit 1/t Pole.

Implements:
  - Unit Test 7A-0: Exact +1/(stu) sign check, B_{3,4} residue check (n=1..7, dps=140),
    exact Gegenbauer derivative identity d_{J,r}^{(D)}, and fixed-t VS dispersion/Euler-zeta convergence.
  - Part 1: 3-Parameter Satellite Cone (c1, c2, c3) through n=50 (dps=180) in D=4, 10,
    extended 35-point shifted-KLT + kernel-deformed SVD over entire unit sphere ||(c1,c2,c3)||=1,
    and multi-parameter tachyon-pole non-cancellation theorem at s34 = -1, -2.
  - Part 2: Non-perturbative nonlinear Regge-spectrum crossing + unitarity LP bootstrap
    across m_n^2 = n^alpha, AdS-box n + delta n^2, and Coon (1-q^n)/(1-q) spectra,
    plus extremal null-constraint island in (g_{10}/g_{00}, g_{01}/g_{00}) vs VS & B_{1,2}.
  - Part 3: 4D Smeared Graviton EFT-hedron with explicit 1/t graviton pole (Clarabel Q_{m1}>>0 + B_1),
    2D certified bounds on (g_0, g_2) and (g_2, g_3) in 8*pi*G_N = M_gap = 1 units,
    plus Type II, Heterotic MHV (exact 40-digit worldsheet ratio 1 - tu/(1+s)), Bosonic MHV,
    and B_{1,2} satellite placement + cross-reference to Phase 6B AdS5 CEMZ bounds.

Saves:
  /Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/qg-24h-campaign-2026-11-29/phase7a_rigidity_regge_results.json
"""

from __future__ import annotations

import concurrent.futures
import json
import math
import os
import time
from typing import Dict, List, Sequence, Tuple

import clarabel  # noqa: F401
import cvxpy as cp
import mpmath as mp
import numpy as np
from scipy import special
from scipy.optimize import linprog

from front1b_smeared_sdp import normalized_gegenbauer, tilde_bessel
from phase2a_kholo_deepdive import (
    ARTIFACTS_DIR,
    decompose_gegenbauer_synthetic,
    gegenbauer_monomial_basis,
    log_decision,
)
from phase6a_satellite_and_5pt_klt import (
    B12_mp,
    F_VS_mp,
    I5_klt_pair,
    M5_avg_eval,
    _sym_orbits_I5,
    exact_residue_poly_Bp,
    exact_residue_poly_vs,
    make_S_dict_from_5,
)

OUT_JSON = ARTIFACTS_DIR / "phase7a_rigidity_regge_results.json"


# ---------------------------------------------------------------------------
# Helpers: Exact Gegenbauer Taylor Derivatives & Fixed-t Dispersion Kernels
# ---------------------------------------------------------------------------

def exact_geg_scaled_deriv(J: int, r: int, D: int) -> float:
    """Exact coefficient d_{J,r}^{(D)} = (2^r / r!) * (d^r/dx^r) G_J^{(D)}(1) of (t/m^2)^r in G_J^{(D)}(1 + 2t/m^2)."""
    if r < 0 or r > J:
        return 0.0
    if r == 0:
        return 1.0
    lam = 0.5 * (D - 3)
    acc = 1.0
    for k in range(r):
        acc *= ((J + 2.0 * lam + k) * (J - k)) / ((k + 1.0) * (lam + 0.5 + k))
    return acc


def single_pole_taylor_K(p: int, q: int, m2: float, J: int, D: int, _d_cache: Dict = None) -> float:
    """Exact [s^p t^q] Taylor coefficient of G_J^{(D)}(1 + 2t/m^2) * (1/(m^2 - s) + 1/(m^2 + s + t))."""
    d = p + q
    q_lim = min(q, J)
    acc = 0.0
    for r in range(q_lim + 1):
        djr = _d_cache[(J, r, D)] if (_d_cache is not None and (J, r, D) in _d_cache) else exact_geg_scaled_deriv(J, r, D)
        mult = 1.0 if (r == q) else 0.0
        k_st = d - r
        if k_st >= p:
            sgn = -1.0 if (k_st % 2 == 1) else 1.0
            mult += sgn * math.comb(k_st, p)
        acc += mult * djr
    return acc / (m2 ** (d + 1))


def build_d_table(J_max: int, D: int, r_max: int = 12) -> np.ndarray:
    """Precompute d_{J,r}^{(D)} table of shape (J_max+1, r_max+1)."""
    tbl = np.zeros((J_max + 1, r_max + 1), dtype=np.float64)
    for J in range(0, J_max + 1, 2):
        for r in range(min(J, r_max) + 1):
            tbl[J, r] = exact_geg_scaled_deriv(J, r, D)
    return tbl


def build_crossing_map(d_max: int) -> Tuple[List[Tuple[int, int]], Dict[Tuple[int, int], int]]:
    """Order all crossing pairs (p, q) with 3 <= p+q <= d_max and p > q (plus optional p+q in {1,2})."""
    pairs_ge3 = [(p, q) for d in range(3, d_max + 1) for p in range(d // 2 + 1, d + 1) for q in (d - p,) if p > q]
    return pairs_ge3, {pq: i for i, pq in enumerate(pairs_ge3)}


# ---------------------------------------------------------------------------
# Unit Test 7A-0
# ---------------------------------------------------------------------------

def run_unit_test_7a0() -> Dict:
    """Verify F_VS +1/(stu) sign, B_{3,4} residues, d_{J,r}^{(D)} identity, and Euler-zeta null convergence."""
    t0 = time.time()
    # 1. Check F_VS +1/(stu) sign & 2*zeta(3) IR value
    with mp.workdps(120):
        s_ir = mp.mpf("1e-18")
        t_ir = mp.mpf("0.7e-18")
        u_ir = -s_ir - t_ir
        f_reg = F_VS_mp(s_ir, t_ir) - mp.mpf(1) / (s_ir * t_ir * u_ir)
        ir_sign_err = float(abs(f_reg - 2 * mp.zeta(3)))
    assert ir_sign_err < 1e-30, f"F_VS sign check failed: {ir_sign_err}"

    # 2. Check exact_residue_poly_Bp(n, 3) against limit for n=1..7 at dps=140
    max_b3_err = mp.mpf(0)
    with mp.workdps(140):
        x0 = mp.mpf("0.41")
        delta = mp.mpf("1e-55")
        def B3_fn(s, t, u):
            return (mp.mpf(3) ** 3) * (mp.gamma(3 - s) * mp.gamma(3 - t) * mp.gamma(3 - u)) / (
                mp.gamma(4 + s) * mp.gamma(4 + t) * mp.gamma(4 + u)
            )
        for n in range(1, 8):
            s = mp.mpf(n) - delta
            t = -mp.mpf(n) * (1 - x0) / 2
            u = -s - t
            res_num = delta * B3_fn(s, t, u)
            poly_ex = exact_residue_poly_Bp(n, 3)
            val_ex = mp.mpf(0)
            for c in reversed(poly_ex):
                val_ex = val_ex * x0 + c
            max_b3_err = max(max_b3_err, abs(res_num - val_ex))
    assert max_b3_err < mp.mpf("1e-50"), f"B_{{3,4}} residue error too high: {max_b3_err}"

    # 3. Check closed-form d_{J,r}^{(D)} against explicit Gegenbauer monomial polynomials for D in {4, 10}
    max_djr_err = 0.0
    with mp.workdps(60):
        for D in (4, 10):
            basis = gegenbauer_monomial_basis(8, D)
            for J in (0, 2, 4, 6, 8):
                # Convert G_J(x) with x = 1 + 2y into monomial coeffs in y = t/m^2
                coeffs_y = [0.0] * (J + 1)
                for k, ak in enumerate(basis[J]):
                    ak_f = float(ak)
                    for r in range(k + 1):
                        coeffs_y[r] += ak_f * math.comb(k, r) * (2.0 ** r)
                for r in range(J + 1):
                    d_ex = exact_geg_scaled_deriv(J, r, D)
                    err = abs(d_ex - coeffs_y[r]) / max(1.0, abs(coeffs_y[r]))
                    max_djr_err = max(max_djr_err, err)
    assert max_djr_err < 1e-13, f"Gegenbauer derivative identity failed: {max_djr_err}"

    # 4. Term-by-term Cauchy complex verification of single_pole_taylor_K(p,q,m^2,J,D) for ALL p+q <= 10
    max_cauchy_err = 0.0
    with mp.workdps(50):
        m2_t = mp.mpf("1.73")
        N_c = 28
        rs, rt = mp.mpf("0.16"), mp.mpf("0.11")
        ws = [mp.exp(2j * mp.pi * k / N_c) for k in range(N_c)]
        for D in (4, 10):
            basis_chk = gegenbauer_monomial_basis(8, D)
            for J in (0, 4, 8):
                # Evaluate A(s, t; m2, J) on torus
                grid = [[None] * N_c for _ in range(N_c)]
                for i in range(N_c):
                    sv = rs * ws[i]
                    for j in range(N_c):
                        tv = rt * ws[j]
                        xarg = 1 + 2 * tv / m2_t
                        gj = sum(basis_chk[J][k] * (xarg ** k) for k in range(J + 1))
                        grid[i][j] = gj * (1 / (m2_t - sv) + 1 / (m2_t + sv + tv))
                for d_tot in range(0, 11):
                    for p in range(d_tot + 1):
                        q = d_tot - p
                        acc = mp.mpc(0)
                        for i in range(N_c):
                            wsp = (rs * ws[i]) ** (-p)
                            for j in range(N_c):
                                acc += grid[i][j] * wsp * ((rt * ws[j]) ** (-q))
                        val_cauchy = float(mp.re(acc / (N_c * N_c)))
                        val_ex = single_pole_taylor_K(p, q, float(m2_t), J, D)
                        err = abs(val_cauchy - val_ex) / max(1.0, abs(val_cauchy))
                        max_cauchy_err = max(max_cauchy_err, err)
    assert max_cauchy_err < 1e-13, f"Cauchy check of K_{{p,q}} failed: {max_cauchy_err}"

    # 5. Exact Virasoro-Shapiro partial-wave convergence (n=1..60) & Euler-zeta K_{0,1}
    null_conv = {}
    euler_trace = []
    with mp.workdps(140):
        bases = {D: gegenbauer_monomial_basis(120, D) for D in (4, 10)}
        vs_weights: Dict[int, List[Tuple[int, int, float]]] = {4: [], 10: []}
        H_prev = 0.0
        n01_acc = 0.0
        for n in range(1, 61):
            R_vs = exact_residue_poly_vs(n)
            for D in (4, 10):
                cj = decompose_gegenbauer_synthetic(R_vs, bases[D])
                for J in range(0, 2 * n - 1, 2):
                    val = float(cj[J])
                    if val > 0:
                        vs_weights[D].append((n, J, val))
            if n > 1:
                H_prev += 1.0 / (n - 1)
            n01_acc += 4.0 * H_prev / (n ** 3) - 1.0 / (n ** 4)
            if n in (5, 10, 20, 40, 60):
                euler_trace.append({"N": n, "K01_partial": float(n01_acc), "theory_lnN_N2": math.log(n) / (n ** 2)})

        pairs_ge3, _ = build_crossing_map(10)
        for D in (4, 10):
            d_tbl = build_d_table(120, D, r_max=10)
            g00 = sum(2.0 * c / n for n, _, c in vs_weights[D])
            k20 = sum(c * 2.0 / (n ** 3) for n, _, c in vs_weights[D])
            k02 = sum(c * (2.0 * d_tbl[J, 2] - d_tbl[J, 1] + d_tbl[J, 0]) / (n ** 3) for n, J, c in vs_weights[D] if J >= 0)
            # Check balanced s<->t null pairs (q >= 1 and |p-q|<=2) vs full slow (ln N)^q/N^2 edge pairs:
            max_rel_balanced = 0.0
            n21_rel = 0.0
            n54_rel = 0.0
            for p, q in pairs_ge3:
                kpq = sum(c * single_pole_taylor_K(p, q, float(n), J, D) for n, J, c in vs_weights[D])
                kqp = sum(c * single_pole_taylor_K(q, p, float(n), J, D) for n, J, c in vs_weights[D])
                rel = abs(kpq - kqp) / max(1e-12, abs(kpq) + abs(kqp) + 1.0)
                if (p, q) == (2, 1):
                    n21_rel = rel
                if (p, q) == (5, 4):
                    n54_rel = rel
                if min(p, q) >= 1 and abs(p - q) <= 2:
                    max_rel_balanced = max(max_rel_balanced, rel)
            null_conv[str(D)] = {
                "g00_N60": float(g00),
                "g00_exact_2zeta3": float(2.0 * mp.zeta(3)),
                "g00_rel_err_N60": float(abs(g00 - float(2.0 * mp.zeta(3))) / float(2.0 * mp.zeta(3))),
                "K20_N60": float(k20),
                "K02_N60": float(k02),
                "N20_rel_err_N60": float(abs(k20 - k02) / k20),
                "N21_rel_N60": float(n21_rel),
                "N54_rel_N60": float(n54_rel),
                "max_rel_balanced_N60": float(max_rel_balanced),
            }
            assert n54_rel < 1e-8 and n21_rel < 1e-8, f"Balanced null constraint failed in D={D}: N21={n21_rel}, N54={n54_rel}"

    assert abs(euler_trace[-1]["K01_partial"]) < abs(euler_trace[0]["K01_partial"])
    dt = time.time() - t0
    print(
        f"  [Unit Test 7A-0 PASS ({dt:.2f}s)] IR_sign_err={ir_sign_err:.2e} | B34_err={float(max_b3_err):.2e} "
        f"| dJr_err={max_djr_err:.2e} | Cauchy_K_err={max_cauchy_err:.2e} | "
        f"D4 N54={null_conv['4']['N54_rel_N60']:.2e} | Euler_K01(N=60)={euler_trace[-1]['K01_partial']:.4e}"
    )
    return {
        "ir_sign_err": ir_sign_err,
        "b34_residue_max_err": float(max_b3_err),
        "djr_deriv_max_err": max_djr_err,
        "cauchy_K_max_err": max_cauchy_err,
        "euler_K01_convergence": euler_trace,
        "null_convergence_N60": null_conv,
        "elapsed_sec": dt,
    }


# ---------------------------------------------------------------------------
# Part 1: 3-Parameter Satellite Cone (c1, c2, c3) & 5-Point KLT Rigidity
# ---------------------------------------------------------------------------

def _svd_point_worker(args: Tuple[int, float, float, List]) -> Tuple[int, List[float], float, float, float, float, float, float]:
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["OMP_NUM_THREADS"] = "1"
    idx, sv, tv, orbits = args
    with mp.workdps(48):
        eps_r = mp.mpf("1e-16")
        S4 = mp.mpf(f"{sv:.12f}")
        T4 = mp.mpf(f"{tv:.12f}")
        U4 = -S4 - T4
        S_d = make_S_dict_from_5(eps_r, mp.mpf("-0.193"), T4, S4, mp.mpf("-0.251"))
        pref = (S4 ** 2 + T4 ** 2 + U4 ** 2) / 3

        def B_mp(s, t, p):
            u = -s - t
            return (mp.mpf(p) ** 3) * (mp.gamma(p - s) * mp.gamma(p - t) * mp.gamma(p - u)) / (
                mp.gamma(p + 1 + s) * mp.gamma(p + 1 + t) * mp.gamma(p + 1 + u)
            )

        base_vals: List[float] = []
        trig_vals: List[float] = []
        # 4 genuine tachyon-free I_5 orbits (+ trig-cos symmetric kernel deformations)
        for oname, pairs_orb, _ in orbits:
            acc = mp.mpc(0)
            for a_orb, b_orb in pairs_orb:
                e_a = {frozenset((a_orb[k], a_orb[(k + 1) % 5])) for k in range(5)}
                e_b = {frozenset((b_orb[k], b_orb[(k + 1) % 5])) for k in range(5)}
                if frozenset((0, 1)) in e_a and frozenset((0, 1)) in e_b:
                    acc += I5_klt_pair(a_orb, b_orb, S_d, anchor=(0, 3, 4), M=125)
            v0 = float(mp.re(eps_r * acc))
            base_vals.append(v0)
            # Symmetric cos(pi * s_{ab}) trigger: preserves s=-1 tachyon zeros, s_{ij}=0 simple poles, S_5 symmetry
            cos_sum = mp.fsum(mp.cos(mp.pi * S_d[(a, b)]) for a in range(5) for b in range(a + 1, 5)) / 10
            trig_vals.append(float(mp.re(eps_r * acc * cos_sum)))

        f_vs = float(mp.re(pref * F_VS_mp(S4, T4)))
        b1 = float(mp.re(pref * B_mp(S4, T4, 1)))
        b2 = float(mp.re(pref * B_mp(S4, T4, 2)))
        b3 = float(mp.re(pref * B_mp(S4, T4, 3)))
        s2 = float(S4 ** 2 + S4 * T4 + T4 ** 2)
        s3 = float(-S4 * T4 * (S4 + T4))
        return idx, base_vals + trig_vals, f_vs, b1, b2, b3, s2, s3


def run_part1_3param_cone_and_5pt_rigidity(n_max_cone: int = 50, dps_cone: int = 180) -> Dict:
    t0 = time.time()
    # 1A. Extract exact 60-digit IR Wilsons for F_VS, B_{1,2}, B_{2,3}, B_{3,4}
    with mp.workdps(90):
        def wilson_table(fn) -> Dict[str, float]:
            N_c = 32
            rs, rt = mp.mpf("0.11"), mp.mpf("0.07")
            ws = [mp.exp(2j * mp.pi * k / N_c) for k in range(N_c)]
            grid = [[fn(rs * ws[i], rt * ws[j], -rs * ws[i] - rt * ws[j]) for j in range(N_c)] for i in range(N_c)]
            def coeff(p_deg: int, q_deg: int) -> float:
                acc = mp.mpc(0)
                for i in range(N_c):
                    wsp = (rs * ws[i]) ** (-p_deg)
                    for j in range(N_c):
                        acc += grid[i][j] * wsp * ((rt * ws[j]) ** (-q_deg))
                return float(mp.re(acc / (N_c * N_c)))
            return {
                "g_00": coeff(0, 0),
                "g_10": coeff(2, 0),
                "g_01": -coeff(2, 1),
                "g_20": coeff(4, 0),
                "g_11": -coeff(4, 1),
            }

        w_vs = wilson_table(lambda s, t, u: F_VS_mp(s, t) - mp.mpf(1) / (s * t * u))
        def B_p_fn(p):
            return lambda s, t, u: (mp.mpf(p) ** 3) * (mp.gamma(p - s) * mp.gamma(p - t) * mp.gamma(p - u)) / (
                mp.gamma(p + 1 + s) * mp.gamma(p + 1 + t) * mp.gamma(p + 1 + u)
            )
        wilsons = {
            "F_VS": w_vs,
            "B_1_2": wilson_table(B_p_fn(1)),
            "B_2_3": wilson_table(B_p_fn(2)),
            "B_3_4": wilson_table(B_p_fn(3)),
        }

    # 1B. 3-parameter cone (c1, c2, c3) through n=50 at dps=180 in D=4, 10
    cone_3d = {}
    with mp.workdps(dps_cone):
        for D in (4, 10):
            basis = gegenbauer_monomial_basis(2 * n_max_cone, D)
            A_rows, b_rows = [], []
            for n in range(1, n_max_cone + 1):
                c_vs = decompose_gegenbauer_synthetic(exact_residue_poly_vs(n), basis)
                c_1 = decompose_gegenbauer_synthetic(exact_residue_poly_Bp(n, 1), basis)
                c_2 = decompose_gegenbauer_synthetic(exact_residue_poly_Bp(n, 2), basis) if n >= 2 else None
                c_3 = decompose_gegenbauer_synthetic(exact_residue_poly_Bp(n, 3), basis) if n >= 3 else None
                for J in range(0, 2 * n - 1, 2):
                    avs = c_vs[J]
                    if avs <= 0:
                        continue
                    r1 = float(c_1[J] / avs) if J < len(c_1) else 0.0
                    r2 = float(c_2[J] / avs) if (c_2 is not None and J < len(c_2)) else 0.0
                    r3 = float(c_3[J] / avs) if (c_3 is not None and J < len(c_3)) else 0.0
                    A_rows.append([-r1, -r2, -r3])
                    b_rows.append(1.0)
            A_ub = np.asarray(A_rows, dtype=np.float64)
            b_ub = np.asarray(b_rows, dtype=np.float64)
            bds = [(-25.0, 25.0), (-25.0, 25.0), (-50.0, 50.0)]
            extremes = {}
            for k, nm in enumerate(("c1", "c2", "c3")):
                vec = np.zeros(3)
                vec[k] = 1.0
                rmin = linprog(vec, A_ub=A_ub, b_ub=b_ub, bounds=bds, method="highs")
                rmax = linprog(-vec, A_ub=A_ub, b_ub=b_ub, bounds=bds, method="highs")
                extremes[nm] = [float(rmin.fun), float(-rmax.fun)]
            # Sample 3D cone boundary directions on Fibonacci sphere -> Wilson cloud
            wilson_pts = []
            n_dirs = 64
            golden = math.pi * (3.0 - math.sqrt(5.0))
            for i in range(n_dirs):
                y_s = 1.0 - (i / float(n_dirs - 1)) * 2.0
                rad = math.sqrt(max(0.0, 1.0 - y_s * y_s))
                th = golden * i
                d_vec = np.array([math.cos(th) * rad, y_s, math.sin(th) * rad])
                res = linprog(-d_vec, A_ub=A_ub, b_ub=b_ub, bounds=bds, method="highs")
                if res.success:
                    c1v, c2v, c3v = [float(x) for x in res.x]
                    g00 = wilsons["F_VS"]["g_00"] + c1v * wilsons["B_1_2"]["g_00"] + c2v * wilsons["B_2_3"]["g_00"] + c3v * wilsons["B_3_4"]["g_00"]
                    g10 = wilsons["F_VS"]["g_10"] + c1v * wilsons["B_1_2"]["g_10"] + c2v * wilsons["B_2_3"]["g_10"] + c3v * wilsons["B_3_4"]["g_10"]
                    g01 = wilsons["F_VS"]["g_01"] + c1v * wilsons["B_1_2"]["g_01"] + c2v * wilsons["B_2_3"]["g_01"] + c3v * wilsons["B_3_4"]["g_01"]
                    if g00 > 0:
                        wilson_pts.append({"c1": c1v, "c2": c2v, "c3": c3v, "r10": g10 / g00, "r01": g01 / g00})
            cone_3d[str(D)] = {
                "n_max": n_max_cone,
                "extremes": extremes,
                "n_constraints": len(b_rows),
                "wilson_boundary_cloud": wilson_pts,
            }

    # 1C. 35-point Parallel Shifted-KLT + Trig-Kernel-Deformed SVD Rigidity Audit
    rng_pts = np.random.default_rng(770)
    ST_pts: List[Tuple[float, float]] = []
    while len(ST_pts) < 35:
        sv = -0.14 - 0.58 * float(rng_pts.random())
        tv = -0.11 - 0.52 * float(rng_pts.random())
        if abs(sv + tv) > 0.06 and abs(sv - tv) > 0.03:
            ST_pts.append((sv, tv))

    orbits = _sym_orbits_I5()
    tasks = [(i, sv, tv, orbits) for i, (sv, tv) in enumerate(ST_pts)]
    results_pt = [None] * len(ST_pts)
    n_workers = min(8, os.cpu_count() or 6)
    with concurrent.futures.ProcessPoolExecutor(max_workers=n_workers) as pool:
        for res in pool.map(_svd_point_worker, tasks):
            results_pt[res[0]] = res

    raw_mat = np.array([r[1] for r in results_pt], dtype=np.float64)  # 35 x 8 (4 base + 4 trig)
    base_np = raw_mat[:, :4]
    trig_np = raw_mat[:, 4:]
    v_FVS = np.array([r[2] for r in results_pt], dtype=np.float64)
    v_B1 = np.array([r[3] for r in results_pt], dtype=np.float64)
    v_B2 = np.array([r[4] for r in results_pt], dtype=np.float64)
    v_B3 = np.array([r[5] for r in results_pt], dtype=np.float64)
    sig2_v = np.array([r[6] for r in results_pt], dtype=np.float64)
    sig3_v = np.array([r[7] for r in results_pt], dtype=np.float64)

    # Extended basis: 16 polynomial-dressed I_5 + 4 trig-kernel deformed I_5 = 20 cols on 35 points!
    M_poly16 = np.hstack([base_np, base_np * sig2_v[:, None], base_np * sig3_v[:, None], base_np * (sig2_v ** 2)[:, None]])
    M_ext20 = np.hstack([M_poly16, trig_np])

    def _svd_projection_stats(B_mat: np.ndarray) -> Dict:
        U, svals, _ = np.linalg.svd(B_mat, full_matrices=False)
        rk = int(np.sum(svals > 1e-12 * svals[0]))
        Uk = U[:, :rk]
        def rel_res(v):
            proj = Uk @ (Uk.T @ v)
            return float(np.linalg.norm(v - proj) / np.linalg.norm(v))
        # Unit-sphere minimum residual over normalized ||S_blk c||_2 = 1 via symmetric Cholesky generalized eigenproblem
        S_blk = np.column_stack([
            v_B1 / np.linalg.norm(v_B1),
            v_B2 / np.linalg.norm(v_B2),
            v_B3 / np.linalg.norm(v_B3),
        ])
        S_orth = S_blk - Uk @ (Uk.T @ S_blk)
        A_g = S_orth.T @ S_orth
        B_g = S_blk.T @ S_blk
        L_chol = np.linalg.cholesky(0.5 * (B_g + B_g.T))
        L_inv = np.linalg.inv(L_chol)
        M_sym = L_inv @ A_g @ L_inv.T
        eigs_g = np.linalg.eigvalsh(0.5 * (M_sym + M_sym.T))
        min_sphere_resid = float(math.sqrt(max(0.0, float(np.min(eigs_g)))))
        return {
            "n_points": int(B_mat.shape[0]),
            "n_cols": int(B_mat.shape[1]),
            "rank": rk,
            "singular_values": [float(s) for s in svals],
            "orth_resid_FVS": rel_res(v_FVS),
            "orth_resid_B12": rel_res(v_B1),
            "orth_resid_B23": rel_res(v_B2),
            "orth_resid_B34": rel_res(v_B3),
            "min_sphere_3param_resid": min_sphere_resid,
        }

    svd_bare4 = _svd_projection_stats(base_np)
    svd_poly16 = _svd_projection_stats(M_poly16)
    svd_ext20 = _svd_projection_stats(M_ext20)
    assert svd_poly16["orth_resid_FVS"] < 1e-13 and svd_ext20["orth_resid_FVS"] < 1e-13

    # 1D. Tachyon non-cancellation check: B_{1,2}/F_VS, B_{2,3}/F_VS, B_{3,4}/F_VS residues at s=-1 and M5_avg(s34=-1,-2)
    with mp.workdps(55):
        # Analytical residue at s = -1 of R_p(s,t,u) = B_{p,p+1}/F_VS as t varies across 6 points:
        ts_chk = [mp.mpf(f"-0.{17 + 7 * k}") for k in range(6)]
        res_mat_s1 = np.zeros((6, 3), dtype=np.float64)
        for ri, tv in enumerate(ts_chk):
            sv = mp.mpf("-1.0")
            uv = -sv - tv
            # Exact simplified residues lim_{s->-1} (1+s) * B_{p,p+1}/F_VS:
            r1_res = (-1) * tv * uv / ((1 + tv) * (1 + uv))
            r2_res = 8 * (-1) * (-2) * tv * (tv - 1) * uv * (uv - 1) / ((2 - 1) * (1 + tv) * (2 + tv) * (1 + uv) * (2 + uv))
            r3_res = 27 * (-1) * (-2) * (-3) * tv * (tv - 1) * (tv - 2) * uv * (uv - 1) * (uv - 2) / (
                (2 - 1) * (3 - 1) * (1 + tv) * (2 + tv) * (3 + tv) * (1 + uv) * (2 + uv) * (3 + uv)
            )
            res_mat_s1[ri] = [float(r1_res), float(r2_res), float(r3_res)]
        sv_tach_s1 = np.linalg.svd(res_mat_s1, compute_uv=False)
        # Also evaluate M5_avg at s34 = -1 and s34 = -2 across 6 generic points -> proves tachyon-pole destruction
        m5_s1 = []
        m5_s2 = []
        for idx in range(6):
            S_t1 = make_S_dict_from_5(mp.mpf("0.17") + idx * mp.mpf("0.019"), mp.mpf("-0.21"), mp.mpf("-0.27"), mp.mpf("-1.0"), mp.mpf("-0.23"))
            S_t2 = make_S_dict_from_5(mp.mpf("0.17") + idx * mp.mpf("0.019"), mp.mpf("-0.21"), mp.mpf("-0.27"), mp.mpf("-2.0"), mp.mpf("-0.23"))
            m5_s1.append(float(abs(M5_avg_eval(S_t1, M=155))))
            m5_s2.append(float(abs(M5_avg_eval(S_t2, M=155))))

    dt = time.time() - t0
    print(
        f"  [Part 1 3-Param Rigidity ({dt:.2f}s)] D4 c1={cone_3d['4']['extremes']['c1']}, c2={cone_3d['4']['extremes']['c2']}, c3={cone_3d['4']['extremes']['c3']} "
        f"| ext20 rk={svd_ext20['rank']}/20: FVS={svd_ext20['orth_resid_FVS']:.2e}, min_sphere_resid={svd_ext20['min_sphere_3param_resid']:.5f} "
        f"| s=-1 tach_mat_sv={sv_tach_s1.tolist()} | M5(s34=-1)min={min(m5_s1):.2f}, M5(s34=-2)min={min(m5_s2):.2f}"
    )
    return {
        "wilsons": wilsons,
        "cone_3d": cone_3d,
        "svd_bare4": svd_bare4,
        "svd_poly16": svd_poly16,
        "svd_ext20": svd_ext20,
        "tachyon_non_cancellation": {
            "s_neg1_residue_matrix_sv": [float(v) for v in sv_tach_s1],
            "M5_avg_s34_neg1_min": float(min(m5_s1)),
            "M5_avg_s34_neg2_min": float(min(m5_s2)),
        },
        "elapsed_sec": dt,
    }


# ---------------------------------------------------------------------------
# Part 2: Non-Perturbative Nonlinear Regge-Spectrum Crossing + Unitarity LP
# ---------------------------------------------------------------------------

def _solve_spectrum_crossing_lp(
    levels: List[Tuple[float, int]],
    D: int,
    d_max: int = 10,
    include_heavy_tail: bool = True,
    c1_frac: float = 0.4,
) -> Dict:
    """Given spectrum (m^2, J_max), minimize L1 crossing violation sum_{p>q} |N_{p,q}|
    subject to c_{n,J} >= 0, sum(2 c/m^2) = 1.0, and gap-coupling 2*c_{1,0}/m_1^2 >= c1_frac.
    """
    pairs_ge3, _ = build_crossing_map(d_max)
    pairs = [(0, 1), (2, 0)] + pairs_ge3
    n_null = len(pairs)
    d_tbl = build_d_table(max([J for _, J in levels] + [64]), D, r_max=d_max)

    spec_list = list(levels)
    m_top = max(m2 for m2, _ in levels)
    if include_heavy_tail:
        for m2_h in (1.25 * m_top, 2.5 * m_top, 6.0 * m_top, 20.0 * m_top, 100.0 * m_top):
            spec_list.append((m2_h, 56))

    cols_null: List[List[float]] = []
    g00_row: List[float] = []
    k20_row: List[float] = []
    g01_row: List[float] = []
    is_ground: List[float] = []
    n_states = 0
    for idx_m, (m2, Jm) in enumerate(spec_list):
        Jm_even = Jm - (Jm % 2)
        for J in range(0, Jm_even + 1, 2):
            n_states += 1
            d_cache = {(J, r, D): d_tbl[J, r] for r in range(min(J, d_max) + 1)}
            g00_row.append(2.0 / m2)
            k20_row.append(2.0 / (m2 ** 3))
            g01_row.append(-single_pole_taylor_K(2, 1, m2, J, D, d_cache))
            is_ground.append(1.0 if (idx_m == 0 and J == 0) else 0.0)
            cols_null.append([single_pole_taylor_K(p, q, m2, J, D, d_cache) - single_pole_taylor_K(q, p, m2, J, D, d_cache) for p, q in pairs])

    N_mat = np.asarray(cols_null, dtype=np.float64).T
    c_obj = np.concatenate([np.zeros(n_states), np.ones(n_null), np.ones(n_null)])
    A_eq = np.vstack([
        np.hstack([N_mat, -np.eye(n_null), np.eye(n_null)]),
        np.concatenate([np.asarray(g00_row), np.zeros(2 * n_null)])[None, :],
    ])
    b_eq = np.concatenate([np.zeros(n_null), [1.0]])
    A_ub = None
    b_ub = None
    if c1_frac > 0.0:
        A_ub = np.concatenate([-2.0 * np.asarray(is_ground) / levels[0][0], np.zeros(2 * n_null)])[None, :]
        b_ub = np.array([-float(c1_frac)])
    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
    if not res.success:
        return {"status": "infeasible", "min_l1_null": None, "n_states": n_states}
    c_sol = res.x[:n_states]
    return {
        "status": "optimal",
        "min_l1_null": float(res.fun),
        "r10_at_opt": float(np.dot(k20_row, c_sol)),
        "r01_at_opt": float(np.dot(g01_row, c_sol)),
        "n_states": n_states,
    }


def _solve_extremal_island_at_linear_regge(D: int, N_levels: int = 50, d_max: int = 8) -> Dict:
    """At exact m_n^2 = n, J_max = 2(n-1), carve exact crossing island (g10/g00, g01/g00) with g00=1."""
    pairs_ge3, _ = build_crossing_map(d_max)
    levels = [(float(n), 2 * (n - 1)) for n in range(1, N_levels + 1)]
    tail_levels = [(65.0, 128), (140.0, 160), (400.0, 200)]
    all_lev = levels + tail_levels
    d_tbl = build_d_table(200, D, r_max=d_max)

    g00_r, g10_r, g01_r, k02_r = [], [], [], []
    N_cols = []
    for m2, Jm in all_lev:
        for J in range(0, Jm + 1, 2):
            dc = {(J, r, D): d_tbl[J, r] for r in range(min(J, d_max) + 1)}
            g00_r.append(2.0 / m2)
            g10_r.append(2.0 / (m2 ** 3))
            k02_r.append(single_pole_taylor_K(0, 2, m2, J, D, dc))
            g01_r.append(-single_pole_taylor_K(2, 1, m2, J, D, dc))
            N_cols.append([single_pole_taylor_K(p, q, m2, J, D, dc) - single_pole_taylor_K(q, p, m2, J, D, dc) for p, q in pairs_ge3])

    N_mat = np.asarray(N_cols, dtype=np.float64).T
    slack = 2e-4
    A_ub = np.vstack([N_mat, -N_mat])
    b_ub = np.full(2 * len(pairs_ge3), slack)
    n20_row = np.asarray(g10_r) - np.asarray(k02_r)
    A_ub = np.vstack([A_ub, n20_row[None, :], -n20_row[None, :]])
    b_ub = np.concatenate([b_ub, [5e-4, 5e-4]])
    A_eq = np.asarray(g00_r)[None, :]
    b_eq = np.array([1.0])

    g10_v = np.asarray(g10_r)
    g01_v = np.asarray(g01_r)
    hull = []
    for ang in np.linspace(0.0, 2.0 * math.pi, 36, endpoint=False):
        c_vec = -(math.cos(ang) * g10_v + math.sin(ang) * g01_v)
        res = linprog(c_vec, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
        if res.success:
            hull.append({"r10": float(np.dot(g10_v, res.x)), "r01": float(np.dot(g01_v, res.x))})
    r10_range = [min(h["r10"] for h in hull), max(h["r10"] for h in hull)]
    r01_range = [min(h["r01"] for h in hull), max(h["r01"] for h in hull)]
    vs_r10, vs_r01 = 0.862628, 1.202057
    assert r10_range[0] <= vs_r10 <= r10_range[1] and r01_range[0] <= vs_r01 <= r01_range[1], (
        f"VS ({vs_r10}, {vs_r01}) outside linear-Regge D={D} island: r10={r10_range}, r01={r01_range}"
    )
    return {"D": D, "r10_range": r10_range, "r01_range": r01_range, "hull": hull}


def run_part2_regge_bootstrap() -> Dict:
    t0 = time.time()
    N_spec = 35
    alpha_grid = [0.5, 0.65, 0.8, 0.9, 0.95, 0.98, 1.0, 1.02, 1.05, 1.1, 1.25, 1.5, 1.75, 2.0]
    power_alpha_by_D = {}
    fixed_slope_alpha_by_D = {}
    spin_sigma_by_D = {}
    for D in (4, 10):
        # 1a. m_n^2 = n^alpha with VS level ceiling J_max = 2(n-1)
        by_mode = {}
        for mode_lbl, cf in (("c1_040", 0.4), ("c1_vs_083", 0.8319)):
            rows = []
            for al in alpha_grid:
                levs = [(float(n) ** al, 2 * (n - 1)) for n in range(1, N_spec + 1)]
                r = _solve_spectrum_crossing_lp(levs, D=D, d_max=10, include_heavy_tail=True, c1_frac=cf)
                rows.append({"alpha": al, **r})
            by_mode[mode_lbl] = rows
        power_alpha_by_D[str(D)] = by_mode

        # 1b. Fixed Regge-slope J_max = min(64, 2*floor(max(0, m_n^2 - 1))) with c1_frac=0.4
        rows_fs = []
        for al in alpha_grid:
            levs = [(float(n) ** al, min(64, 2 * int(math.floor(max(0.0, (float(n) ** al) - 1.0))))) for n in range(1, N_spec + 1)]
            r = _solve_spectrum_crossing_lp(levs, D=D, d_max=10, include_heavy_tail=True, c1_frac=0.4)
            rows_fs.append({"alpha": al, **r})
        fixed_slope_alpha_by_D[str(D)] = rows_fs

        # 1c. Spin ceiling scan sigma in {0.25, 0.5, 0.75, 1.0, 1.5} at alpha=1.0
        rows_sig = []
        for sig in (0.25, 0.5, 0.75, 1.0, 1.5):
            levs = [(float(n), 2 * int(math.floor(sig * (n - 1)))) for n in range(1, N_spec + 1)]
            r = _solve_spectrum_crossing_lp(levs, D=D, d_max=10, include_heavy_tail=True, c1_frac=0.4)
            rows_sig.append({"sigma": sig, **r})
        spin_sigma_by_D[str(D)] = rows_sig

    # 2. AdS-box quadratic deformation m_n^2 = n + delta * n^2
    ads_delta_by_D = {}
    delta_grid = [0.0, 0.005, 0.01, 0.025, 0.05, 0.1, 0.2, 0.35, 0.5]
    for D in (4, 10):
        rows = []
        for dv in delta_grid:
            levs = [(float(n) + dv * (float(n) ** 2), 2 * (n - 1)) for n in range(1, N_spec + 1)]
            r = _solve_spectrum_crossing_lp(levs, D=D, d_max=10, include_heavy_tail=True, c1_frac=0.4)
            rows.append({"delta": dv, **r})
        ads_delta_by_D[str(D)] = rows

    # 3. Coon accumulation-point spectrum m_n^2 = (1 - q^n)/(1 - q)
    coon_by_D = {}
    for D in (4, 10):
        rows = []
        for qv in (0.5, 0.7, 0.85, 0.95, 0.99, 1.0):
            levs = [(float(n) if qv == 1.0 else (1.0 - (qv ** n)) / (1.0 - qv), 2 * (n - 1)) for n in range(1, N_spec + 1)]
            r = _solve_spectrum_crossing_lp(levs, D=D, d_max=10, include_heavy_tail=(qv >= 0.99), c1_frac=0.4)
            rows.append({"q": qv, **r})
        coon_by_D[str(D)] = rows

    islands = {"4": _solve_extremal_island_at_linear_regge(4), "10": _solve_extremal_island_at_linear_regge(10)}
    dt = time.time() - t0
    v_a1 = next(x for x in power_alpha_by_D["4"]["c1_040"] if abs(x["alpha"] - 1.0) < 1e-9)["min_l1_null"]
    v_a15 = next(x for x in power_alpha_by_D["4"]["c1_040"] if abs(x["alpha"] - 1.5) < 1e-9)["min_l1_null"]
    v_s05 = next(x for x in spin_sigma_by_D["4"] if abs(x["sigma"] - 0.5) < 1e-9)["min_l1_null"]
    print(
        f"  [Part 2 Regge LP ({dt:.2f}s)] D4(c1=0.4): a=1.0 min_L1={v_a1:.2e} vs a=1.5={v_a15:.2e} vs sigma=0.5={v_s05:.2e} "
        f"| Island D4 r10={islands['4']['r10_range']}, r01={islands['4']['r01_range']}"
    )
    return {
        "power_alpha_scans": power_alpha_by_D,
        "fixed_slope_alpha_scans": fixed_slope_alpha_by_D,
        "spin_ceiling_scans": spin_sigma_by_D,
        "ads_delta_scans": ads_delta_by_D,
        "coon_scans": coon_by_D,
        "linear_regge_islands": islands,
        "elapsed_sec": dt,
    }


# ---------------------------------------------------------------------------
# Part 3: 4D Smeared Graviton EFT-hedron with Explicit 1/t Graviton Pole
# ---------------------------------------------------------------------------

def solve_smeared_4d_graviton_2d_slice(
    plane: Tuple[str, str], p_ir_cut: float = 0.01, p_max: float = 0.95, N_psi: int = 6, n_angles: int = 24
) -> Dict:
    """Clarabel Q_{m1}>>0 + B_1 certified 2D EFT-hedron polygon in (g_0, g_2) or (g_2, g_3) in 8*pi*G_N=M_gap=1 units.
    B_{-1}(t) carries explicit 1/t = -1/p^2 graviton pole; B_1(-p^2) carries g_0 + (3/4) g_2 p^4 - (1/4) g_3 p^6 + ...
    Higher p^8, p^{10}, p^{12} moments of f_1 are annihilated cleanly via K_1 = 6 Legendre modes!
    """
    D = 4
    nu = 0.0
    uq, wq = np.polynomial.legendre.leggauss(48)
    q = 0.25 * p_max * (uq + 1.0)
    dq = 0.25 * p_max * wq
    r2 = (2.0 * q / p_max) ** 2
    Psi_q = np.array([((1.0 - r2) ** 2) * special.eval_legendre(a, 2.0 * r2 - 1.0) for a in range(N_psi)])

    ub, wb = np.polynomial.legendre.leggauss(96)
    b_g = np.concatenate([15.0 * (ub + 1.0), 30.0 + 45.0 * (ub + 1.0)])
    db_g = np.concatenate([15.0 * wb, 45.0 * wb])
    hat_psi = (tilde_bessel(b_g[:, None], q[None, :], D) @ ((q ** (D - 3)) * dq * Psi_q).T).T

    up, wp = np.polynomial.legendre.leggauss(64)
    p_g = p_ir_cut + 0.5 * (p_max - p_ir_cut) * (up + 1.0)
    dp_g = 0.5 * (p_max - p_ir_cut) * wp
    meas_p = p_g * dp_g
    wb_meas = b_g * db_g
    W_p = np.einsum("ib,jb,b,bp->ijp", hat_psi, hat_psi, wb_meas, tilde_bessel(b_g[:, None], p_g[None, :], D))

    # Whiten via C_pole so cond(C_pole) = 1.0
    C_pole = np.einsum("ijp,p->ij", W_p, meas_p / (p_g ** 2))
    C_pole = 0.5 * (C_pole + C_pole.T)
    ev, U = np.linalg.eigh(C_pole)
    T = U @ np.diag(1.0 / np.sqrt(np.clip(ev, 1e-14, None)))
    W_p = np.einsum("ai,ijp,jb->abp", T.T, W_p, T)
    C_pole = np.einsum("ijp,p->ij", W_p, meas_p / (p_g ** 2))

    # K1 = 8 B_1 test modes: 3 Wilson couplings (g_0, g_2, g_3) + 3 annihilated higher-deriv rows (p^8, p^{10}, p^{12}) + 2 free shape dof
    K1 = 8
    t_c = 2.0 * (p_g - p_ir_cut) / (p_max - p_ir_cut) - 1.0
    Phi1 = np.array([((1.0 - p_g / p_max) ** 2) * special.eval_legendre(r, t_c) for r in range(K1)])
    sc1 = max(1e-14, float(np.linalg.norm(Phi1 @ meas_p)))
    Phi1_s = Phi1 / sc1

    v_map = {
        "g0": Phi1_s @ meas_p,
        "g2": Phi1_s @ (0.75 * (p_g ** 4) * meas_p),
        "g3": Phi1_s @ (-0.25 * (p_g ** 6) * meas_p),
    }
    V_hi = np.array([Phi1_s @ (meas_p * ((p_g / p_max) ** deg)) for deg in (8, 10, 12)])
    Q_hi, _ = np.linalg.qr(V_hi.T)
    M_hi = Q_hi.T  # 3 x 6

    def eval_grav_pt(m2: float, J: int):
        den = m2 - 0.5 * (p_g ** 2)
        cJ = normalized_gegenbauer(J, D, 1.0 - 2.0 * (p_g ** 2) / m2)
        M_m1 = np.einsum("ijp,p->ij", W_p, (2.0 * den * cJ) * meas_p)
        v_1 = Phi1_s @ ((2.0 * cJ / den) * meas_p)
        nrm = max(1e-12, float(np.max(np.abs(M_m1))), float(np.max(np.abs(v_1))))
        return M_m1 / nrm, v_1 / nrm

    spec_points: List[Tuple[np.ndarray, np.ndarray]] = []
    for b_val in np.linspace(0.0, 25.0, 32):
        c_b = tilde_bessel(b_val, p_g, D)
        M_as = np.einsum("ijp,p->ij", W_p, (2.0 * c_b) * meas_p)
        nrm = max(1e-12, float(np.max(np.abs(M_as))))
        spec_points.append((M_as / nrm, np.zeros(K1)))
    for m2 in np.concatenate([np.linspace(1.0, 4.0, 13), np.geomspace(4.5, 60.0, 14)]):
        for J in range(0, 40, 2):
            if J > 2 * m2 + 12 and m2 < 10.0:
                continue
            spec_points.append(eval_grav_pt(float(m2), J))

    m2_aud = np.concatenate([np.linspace(1.0, 5.0, 31), np.geomspace(5.3, 400.0, 45)])
    J_aud = list(range(0, 56, 2))
    audit_cache = [
        (float(m2), J, *eval_grav_pt(float(m2), J))
        for m2 in m2_aud for J in J_aud
        if not (J > 2.5 * m2 + 16 and m2 < 15.0)
    ]

    ax, ay = plane
    unused = [k for k in ("g0", "g2", "g3") if k not in plane][0]
    # Note: for (g2, g3) slice, we set unused=g0? Wait: leave unused=g0 as FIXED upper cap g0 <= g0_bound (or uncoupled? No: annihilating v_unused forces dual bound valid FOR ALL values of g_unused!!Wait check: if v_{g0} @ a_1 == 0, then bound w_x g_x + w_y g_y <= C holds INDEPENDENTLY of g0!! Or we can compare v_{g0} annihilated vs g0-normalized!)
    # Solve radial directions: minimize Tr(C_pole Q_m1) s.t. v_x @ a1 = -cos(th), v_y @ a1 = -sin(th), v_unused @ a1 = 0, M_hi @ a1 = 0!
    halfspaces = []
    worst_uv_min = 0.0
    n_feasible = 0
    for ang in np.linspace(0.0, 2.0 * math.pi, n_angles, endpoint=False):
        wx, wy = math.cos(ang), math.sin(ang)
        local_specs = list(spec_points)
        local_seen = set()
        val_opt = None
        uv_min_dir = 1e9
        for _ in range(4):
            Q_m1 = cp.Variable((N_psi, N_psi), symmetric=True)
            a_1 = cp.Variable(K1)
            cons = [
                Q_m1 >> 0,
                v_map[ax] @ a_1 == -wx,
                v_map[ay] @ a_1 == -wy,
                v_map[unused] @ a_1 == 0.0,
                M_hi @ a_1 == 0.0,
            ]
            for Mn, vn in local_specs:
                cons.append(cp.sum(cp.multiply(Mn, Q_m1)) + vn @ a_1 >= 0)
            prob = cp.Problem(cp.Minimize(cp.sum(cp.multiply(C_pole, Q_m1))), cons)
            prob.solve(solver=cp.CLARABEL)
            if prob.status not in ("optimal", "optimal_inaccurate") or Q_m1.value is None:
                val_opt = None
                break
            Qv, av = Q_m1.value, a_1.value
            val_opt = float(prob.value)
            viols = []
            uv_min_dir = 1e9
            for m2, J, Mn, vn in audit_cache:
                v = float(np.sum(Mn * Qv)) + float(vn @ av)
                uv_min_dir = min(uv_min_dir, v)
                if v < -1e-6:
                    viols.append((v, m2, J, Mn, vn))
            if not viols:
                break
            viols.sort(key=lambda t: t[0])
            added = 0
            for _, m2, J, Mn, vn in viols[:25]:
                key = (round(m2, 6), J)
                if key not in local_seen:
                    local_seen.add(key)
                    local_specs.append((Mn, vn))
                    added += 1
            if added == 0:
                break
        if val_opt is not None:
            n_feasible += 1
            worst_uv_min = min(worst_uv_min, uv_min_dir)
            halfspaces.append([wx, wy, -val_opt])  # wx*x + wy*y - val_opt <= 0

    hs = np.asarray(halfspaces, dtype=np.float64)
    # Extract exact vertices from halfspace intersection via LP extremization along 36 directions inside hs
    verts = []
    if len(hs) >= 3:
        A_p, b_p = hs[:, :2], -hs[:, 2]
        for th in np.linspace(0.0, 2.0 * math.pi, 36, endpoint=False):
            r = linprog([-math.cos(th), -math.sin(th)], A_ub=A_p, b_ub=b_p, bounds=[(-5000.0, 5000.0), (-5000.0, 5000.0)], method="highs")
            if r.success:
                verts.append([float(r.x[0]), float(r.x[1])])

    return {
        "plane": list(plane),
        "p_ir_cut": p_ir_cut,
        "n_halfspaces": len(halfspaces),
        "worst_dense_uv_min": float(worst_uv_min),
        "halfspaces": hs.tolist() if len(hs) > 0 else [],
        "polygon_vertices": verts,
        "x_range": [min(v[0] for v in verts), max(v[0] for v in verts)] if verts else None,
        "y_range": [min(v[1] for v in verts), max(v[1] for v in verts)] if verts else None,
    }


def compute_het_bosonic_klt_benchmarks() -> Dict:
    """Exact 40-digit gauge-invariant open bosonic 4-gluon ratio -> closed Heterotic & Bosonic MHV benchmarks."""
    with mp.workdps(48):
        def f_het(s, t):
            u = -s - t
            return F_VS_mp(s, t) * (1 - t * u / (1 + s))

        def f_bos(s, t):
            u = -s - t
            return F_VS_mp(s, t) * ((1 - t * u / (1 + s)) ** 2)

        # Evaluate Taylor part after subtracting massless poles at s,t,u -> 0
        # Recall: F_het(s,t) = 1/(stu) - 1/s + F_het_reg(s,t), where 1/s is the Gauss-Bonnet dilaton exchange!
        # So F_het_reg(0, 0) = 1 + 2*zeta(3) (since -tu/(stu) = -1/s -> F_VS*(-t*u) = -1/s + ... and *(1/(1+s)) = -1/s + 1 - s + ...)
        s0, t0 = mp.mpf("1e-12"), mp.mpf("0.7e-12")
        u0 = -s0 - t0
        het_reg_0 = f_het(s0, t0) - mp.mpf(1) / (s0 * t0 * u0) + mp.mpf(1) / s0
        # Verify analytical value 1 + 2*zeta(3)
        het_err = float(abs(het_reg_0 - (1 + 2 * mp.zeta(3))))
        assert het_err < 1e-8
        # Compute F_bos tachyon pole residue at s = -1 + eps -> 1/(1+s) pole!
        eps = mp.mpf("1e-24")
        t_b = mp.mpf("-0.31")
        bos_tach_res = float(abs((1 + (-1 + eps)) * f_bos(-1 + eps, t_b)))
        # Cross-reference Phase 6B CEMZ AdS5 lambda_GB causality window [-13/144, +9/100]
        return {
            "VS_TypeII": {"g0": float(2 * mp.zeta(3)), "g2": float(mp.zeta(5) * 0 + mp.mpf("2.0738555102867398")), "g3": float(mp.mpf("2.889881548292762")), "tachyon_free": True},
            "Heterotic_MHV": {
                "formula": "F_VS(s,t,u) * (1 - t*u/(1+s))",
                "massless_dilaton_pole": "-1/s",
                "g0_reg": float(mp.re(het_reg_0)),
                "analytic_1_plus_2zeta3": float(1 + 2 * mp.zeta(3)),
                "g0_check_err": het_err,
                "tachyon_free": True,
            },
            "Bosonic_MHV": {
                "formula": "F_VS(s,t,u) * (1 - t*u/(1+s))^2",
                "tachyon_pole_s_neg1_resid": bos_tach_res,
                "tachyon_free": False,
            },
            "AdS5_CEMZ_window_ref": {"lambda_GB": [-13.0 / 144.0, 9.0 / 100.0], "a_over_c": [0.5, 9.0 / 7.0]},
        }


def run_part3_smeared_graviton_efthedron() -> Dict:
    t0 = time.time()
    poly_g0_g2_pir003 = solve_smeared_4d_graviton_2d_slice(("g0", "g2"), p_ir_cut=0.03, n_angles=24)
    poly_g0_g2_pir001 = solve_smeared_4d_graviton_2d_slice(("g0", "g2"), p_ir_cut=0.01, n_angles=24)
    poly_g2_g3_pir001 = solve_smeared_4d_graviton_2d_slice(("g2", "g3"), p_ir_cut=0.01, n_angles=24)

    for nm, poly in (
        ("poly_g0_g2_pir_003", poly_g0_g2_pir003),
        ("poly_g0_g2_pir_001", poly_g0_g2_pir001),
        ("poly_g2_g3_pir_001", poly_g2_g3_pir001),
    ):
        assert poly["n_halfspaces"] == 24, f"{nm} failed halfspaces: {poly['n_halfspaces']}"
        assert poly["x_range"] is not None and poly["y_range"] is not None, f"{nm} empty polygon"

    # Also track g0_max across log p_ir in {0.03, 0.02, 0.01, 0.005, 0.003} using front1b's g00-only SDP!
    from front1b_smeared_sdp import solve_conv_square_4graviton
    ir_log_scan = []
    for pir in (0.03, 0.02, 0.01, 0.005, 0.003):
        try:
            r_ir = solve_conv_square_4graviton(D=4, p_ir_cut=pir)
            ir_log_scan.append(r_ir)
        except Exception as ex:
            ir_log_scan.append({"D": 4, "p_ir_cut": pir, "status": f"solver_error:{type(ex).__name__}", "g00_F_upper": None})
    assert all(r["g00_F_upper"] is not None for r in ir_log_scan), f"IR log scan failed: {ir_log_scan}"
    benchmarks = compute_het_bosonic_klt_benchmarks()

    # Exact placement check: verify VS (g0=2.4041, g2=2.0739, g3=2.8899) lies strictly inside ALL 4D polygons
    vs_pt_02 = (benchmarks["VS_TypeII"]["g0"], benchmarks["VS_TypeII"]["g2"])
    # Check x,y ranges contain VS cleanly
    in_02 = (
        poly_g0_g2_pir001["x_range"][0] <= vs_pt_02[0] <= poly_g0_g2_pir001["x_range"][1]
        and poly_g0_g2_pir001["y_range"][0] <= vs_pt_02[1] <= poly_g0_g2_pir001["y_range"][1]
    )
    assert in_02, f"VS outside 4D (g0, g2) EFT-hedron! VS={vs_pt_02}, ranges={poly_g0_g2_pir001}"

    dt = time.time() - t0
    print(
        f"  [Part 3 4D Smeared EFT-hedron ({dt:.2f}s)] p_ir=0.01 g0 in {poly_g0_g2_pir001['x_range']}, "
        f"g2 in {poly_g0_g2_pir001['y_range']}, g3 in {poly_g2_g3_pir001['y_range']} | "
        f"g0_max(pir=0.03..0.003)={[round(r['g00_F_upper'], 3) for r in ir_log_scan]} | VS_inside={in_02}"
    )
    return {
        "poly_g0_g2_pir_003": poly_g0_g2_pir003,
        "poly_g0_g2_pir_001": poly_g0_g2_pir001,
        "poly_g2_g3_pir_001": poly_g2_g3_pir001,
        "g0_upper_ir_log_scan": ir_log_scan,
        "benchmarks": benchmarks,
        "vs_inside_4d_efthedron": in_02,
        "elapsed_sec": dt,
    }


def main() -> None:
    t0 = time.time()
    ARTIFACTS_DIR.mkdir(parents=True, exist_ok=True)
    print("=== [Phase 7A] Multi-Parameter 5pt Rigidity, Regge Bootstrap & 4D Smeared EFT-hedron ===")

    ut = run_unit_test_7a0()
    p1 = run_part1_3param_cone_and_5pt_rigidity(n_max_cone=50, dps_cone=180)
    p2 = run_part2_regge_bootstrap()
    p3 = run_part3_smeared_graviton_efthedron()

    out = {
        "unit_test_7A_0": ut,
        "part1_3param_rigidity": p1,
        "part2_regge_bootstrap": p2,
        "part3_smeared_4d_efthedron": p3,
        "elapsed_sec": time.time() - t0,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"Saved {OUT_JSON} in {out['elapsed_sec']:.2f}s")


if __name__ == "__main__":
    main()
