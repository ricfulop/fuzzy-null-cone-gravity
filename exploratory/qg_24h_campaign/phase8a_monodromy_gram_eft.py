"""Phase 8A: Coupled 5-Pt/6-Pt Monodromy-Invariant Uplift & Spinning MHV Rigidity,
Equivariant Projection Gram Positivity Certificate for Legendre/Jacobi P^{(0,8)}_{J-4},
and 4D IR-Log Running Comparison to Paper II One-Loop Graviton EFT.

Saves:
  /Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/qg-24h-campaign-2026-11-29/phase8a_monodromy_gram_eft_results.json
"""

from __future__ import annotations

import concurrent.futures
import itertools
import json
import math
import os
import time
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

import clarabel  # noqa: F401
import cvxpy as cp
import mpmath as mp
import numpy as np
from scipy import linalg as la
from scipy import special
from scipy.optimize import linprog

from front1b_smeared_sdp import tilde_bessel
from phase6a_satellite_and_5pt_klt import (
    B12_mp,
    CYCLES_12,
    F_VS_mp,
    I5_klt_pair,
    M5_avg_eval,
    Z_alpha_on_rho,
    _make_spinor_5pt_kinematics,
    _sym_orbits_I5,
    eval_M5_TypeII_and_GR_mhv,
    make_S_dict_from_5,
)

ARTIFACTS_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/qg-24h-campaign-2026-11-29"
)
OUT_JSON = ARTIFACTS_DIR / "phase8a_monodromy_gram_eft_results.json"


# ---------------------------------------------------------------------------
# Helpers: 6-pt KLT Kernel, Shifted Exponents, and Exact SU(2) Spin-J Wigner d
# ---------------------------------------------------------------------------

def klt_kernel_matrix(n: int, S: Dict[Tuple[int, int], mp.mpf | float], rational_eps: float = 0.0) -> Tuple[List[Tuple[int, ...]], mp.matrix]:
    """Build (n-3)! x (n-3)! momentum kernel S_KLT[alpha | beta] over pivot (0, ..., n-2, n-1)."""
    mid = list(range(1, n - 2))
    perms = list(itertools.permutations(mid))
    m = len(perms)
    mat = mp.zeros(m, m)
    for ia, alpha in enumerate(perms):
        for ib, beta in enumerate(perms):
            pos_b = {v: k for k, v in enumerate(beta)}
            prod = mp.mpf(1)
            for idx_i, ai in enumerate(alpha):
                phase = S[(0, ai)]
                for aj in alpha[:idx_i]:
                    if pos_b[aj] < pos_b[ai]:
                        phase += S[(aj, ai)]
                val = mp.sin(mp.pi * phase)
                if rational_eps != 0.0:
                    val *= 1 + mp.mpf(str(rational_eps)) / (1 - phase)
                prod *= val
            mat[ia, ib] = prod
    return perms, mat


def su2_wigner_d_matrix(J: int, theta: float) -> np.ndarray:
    """Exact (2J+1)x(2J+1) Wigner d^J(theta) = exp(-i * theta * J_y) ordered m = J, J-1, ..., -J."""
    dim = 2 * J + 1
    ms = np.arange(J, -J - 1, -1, dtype=np.float64)
    Jy = np.zeros((dim, dim), dtype=np.float64)
    # Use real Hermitian generator (-i J_y) directly:
    # J_+ |m> = sqrt((J-m)(J+m+1)) |m+1>, J_- |m> = sqrt((J+m)(J-m+1)) |m-1>
    # (-i J_y) = -(J_+ - J_-)/2 is real antisymmetric!
    minus_i_Jy = np.zeros((dim, dim), dtype=np.float64)
    for idx in range(dim - 1):
        m_low = ms[idx + 1]
        c = 0.5 * math.sqrt((J - m_low) * (J + m_low + 1.0))
        minus_i_Jy[idx, idx + 1] = -c
        minus_i_Jy[idx + 1, idx] = c
    return la.expm(theta * minus_i_Jy)


# ---------------------------------------------------------------------------
# Unit Test 8A-0: Anchor Independence, rational-shift obstruction & 6-pt KLT
# ---------------------------------------------------------------------------

def run_unit_test_8a0() -> Dict:
    t0 = time.time()
    with mp.workdps(55):
        Sd = make_S_dict_from_5(
            mp.mpf("-0.213"), mp.mpf("-0.171"), mp.mpf("-0.293"), mp.mpf("-0.237"), mp.mpf("-0.191")
        )
        val_a = I5_klt_pair((0, 1, 2, 3, 4), (0, 2, 1, 3, 4), Sd, anchor=(0, 3, 4), M=160)
        val_b = I5_klt_pair((0, 1, 2, 3, 4), (0, 2, 1, 3, 4), Sd, anchor=(1, 2, 4), M=160)
        anchor_err = float(abs(val_a - val_b) / max(mp.mpf("1e-30"), abs(val_a)))
        assert anchor_err < 1e-13, f"Anchor independence failed: {anchor_err}"

        # Now apply a rational non-periodic deformation sin(pi*s)*(1 + 0.1/(1-s)) inside KLT kernel:
        def eval_rational_deformed(anchor):
            p0, p3, p4 = anchor
            rem = [x for x in range(5) if x not in anchor]
            p1, p2 = rem[0], rem[1]
            alpha, beta = (0, 1, 2, 3, 4), (0, 2, 1, 3, 4)
            def kfac(a, b):
                s = Sd[(a, b)]
                return mp.sin(mp.pi * s) * (1 + mp.mpf("0.1") / (1 - s))
            t1 = kfac(p0, p1) * kfac(p2, p3) * Z_alpha_on_rho(alpha, (p0, p1, p2, p3, p4), Sd, M=160) * Z_alpha_on_rho(beta, (p1, p0, p3, p2, p4), Sd, M=160)
            t2 = kfac(p0, p2) * kfac(p1, p3) * Z_alpha_on_rho(alpha, (p0, p2, p1, p3, p4), Sd, M=160) * Z_alpha_on_rho(beta, (p2, p0, p3, p1, p4), Sd, M=160)
            return (t1 + t2) / (mp.pi ** 2)

        def_a = eval_rational_deformed((0, 3, 4))
        def_b = eval_rational_deformed((1, 2, 4))
        rat_anchor_mismatch = float(abs(def_a - def_b) / abs(val_a))
        assert rat_anchor_mismatch > 1e-2, f"Expected rational kernel deformation to break anchor invariance: {rat_anchor_mismatch}"

        # Exact 6-pt KLT matrix S_6[alpha|beta] over 6 orderings
        # Construct generic valid 6-pt symmetric Mandelstams via sum_{j != i} s_{ij} = 0 on 6 random null-like symmetric Gram matrix
        rng = np.random.default_rng(808)
        G_raw = rng.normal(0.0, 0.22, size=(6, 4))
        # Center momenta sum p_i = 0, then project to symmetric Gram via -0.5*(k_i - k_j)^2?
        # Even cleaner: exact 6-pt flat Mandelstam Gram from 6 balanced 4-vectors (non-null s_ii=0 is only needed for massive/generic dual, or exact complex 6 null 4-vectors!)
        ls6 = [[mp.mpc(1.0), mp.mpc(f"{float(rng.normal()):.6f}", f"{float(rng.normal()):.6f}")] for _ in range(6)]
        tls4 = [[mp.mpf("0.19") * mp.mpc(f"{float(rng.normal()):.6f}", f"{float(rng.normal()):.6f}") for _ in range(2)] for _ in range(4)]
        P4 = [[sum(ls6[k][a] * tls4[k][b] for k in range(4)) for b in range(2)] for a in range(2)]
        l4, l5 = ls6[4], ls6[5]
        det45 = l4[0] * l5[1] - l4[1] * l5[0]
        tl4 = [-(P4[0][b] * l5[1] - P4[1][b] * l5[0]) / det45 for b in range(2)]
        tl5 = [-(l4[0] * P4[1][b] - l4[1] * P4[0][b]) / det45 for b in range(2)]
        tls6 = tls4 + [tl4, tl5]
        S6_d = {(i, i): mp.mpf(0) for i in range(6)}
        for i in range(6):
            for j in range(i + 1, 6):
                v = (ls6[i][0] * ls6[j][1] - ls6[i][1] * ls6[j][0]) * (tls6[j][0] * tls6[i][1] - tls6[j][1] * tls6[i][0])
                S6_d[(i, j)] = v
                S6_d[(j, i)] = v
        perms6, S6_mat = klt_kernel_matrix(6, S6_d)
        S6_np = np.array([[complex(S6_mat[i, j]) for j in range(6)] for i in range(6)], dtype=np.complex128)
        sym_err_6 = float(np.linalg.norm(S6_np - S6_np.T) / max(1e-12, np.linalg.norm(S6_np)))
        s6_svals = np.linalg.svd(S6_np, compute_uv=False)
        assert sym_err_6 < 1e-13 and float(s6_svals[-1]) > 1e-8

        # Exact 6-pt -> 5-pt soft/collinear factorization check: scale momentum 5 -> eps * momentum 5!
        # Wait: exact 4D spinor collinear p4 + p5 = P via l5 = l4 + eps * eta, tls6[5] -> tl5_col
        ls6_c = [list(row) for row in ls6]
        ls6_c[5] = [ls6[4][0] + mp.mpf("1e-16"), ls6[4][1] + mp.mpf("0.7e-16")]
        P4c = [[sum(ls6_c[k][a] * tls4[k][b] for k in range(4)) for b in range(2)] for a in range(2)]
        det_c = ls6_c[4][0] * ls6_c[5][1] - ls6_c[4][1] * ls6_c[5][0]
        # Wait keeping s45 small -> make leg 4 & 5 generic except leg 4's tl small? NO: soft leg 4 (index 3) in pivot (0,1,2,3,4,5) puts 3 in middle, or make leg 5 (index 5) soft?
        # Even simpler: directly verify factorization formula on 6-pt soft leg 3 (p_3 = eps * k_3, conserving via 4,5):
        eps_s = mp.mpf("1e-16")
        ls_soft = [list(r) for r in ls6]
        tls_soft4 = [list(r) for r in tls4]
        tls_soft4[3] = [c * eps_s for c in tls4[3]]
        P4s = [[sum(ls_soft[k][a] * tls_soft4[k][b] for k in range(4)) for b in range(2)] for a in range(2)]
        det_s = ls_soft[4][0] * ls_soft[5][1] - ls_soft[4][1] * ls_soft[5][0]
        tl4s = [-(P4s[0][b] * ls_soft[5][1] - P4s[1][b] * ls_soft[5][0]) / det_s for b in range(2)]
        tl5s = [-(ls_soft[4][0] * P4s[1][b] - ls_soft[4][1] * P4s[0][b]) / det_s for b in range(2)]
        tls_soft = tls_soft4 + [tl4s, tl5s]
        S6_soft = {(i, i): mp.mpf(0) for i in range(6)}
        for i in range(6):
            for j in range(i + 1, 6):
                v = (ls_soft[i][0] * ls_soft[j][1] - ls_soft[i][1] * ls_soft[j][0]) * (tls_soft[j][0] * ls_soft[i][1] - tls_soft[j][1] * tls_soft[i][0])
                S6_soft[(i, j)] = v
                S6_soft[(j, i)] = v
        perms6_s, S6_s = klt_kernel_matrix(6, S6_soft)
        # In the 2 permutations where leg 3 sits strictly after {1,2}: (1,2,3) and (2,1,3):
        # S_6(0, A, 3, 4, 5 | 0, B, 3, 4, 5) = S_5(0, A, 4, 5 | 0, B, 4, 5) * sin(pi * (s_{03} + s_{13} + s_{23}))!
        idx_123 = perms6_s.index((1, 2, 3))
        idx_213 = perms6_s.index((2, 1, 3))
        soft_fac = mp.sin(mp.pi * (S6_soft[(0, 3)] + S6_soft[(1, 3)] + S6_soft[(2, 3)]))
        # Build effective 5-pt kernel on (0, 1, 2, 4, 5) mapped to (0, 1, 2, 3, 4):
        idx_map5 = [0, 1, 2, 4, 5]
        S5_eff = {(a, b): S6_soft[(idx_map5[a], idx_map5[b])] for a in range(5) for b in range(5)}
        _, S5_sub = klt_kernel_matrix(5, S5_eff)
        blk_6 = mp.matrix([
            [S6_s[idx_123, idx_123] / soft_fac, S6_s[idx_123, idx_213] / soft_fac],
            [S6_s[idx_213, idx_123] / soft_fac, S6_s[idx_213, idx_213] / soft_fac],
        ])
        s6_to_5_err = float(max(abs(blk_6[r, c] - S5_sub[r, c]) / abs(S5_sub[r, c]) for r in range(2) for c in range(2)))
        assert s6_to_5_err < 1e-13, f"6pt->5pt KLT block reduction failed: {s6_to_5_err}"

    dt = time.time() - t0
    print(
        f"  [Unit Test 8A-0 PASS ({dt:.2f}s)] anchor_err={anchor_err:.2e} | rat_kernel_break={rat_anchor_mismatch:.3f} "
        f"| S6_sym_err={sym_err_6:.2e} | S6->S5_red_err={s6_to_5_err:.2e}"
    )
    return {
        "anchor_indep_err": anchor_err,
        "rational_kernel_anchor_mismatch": rat_anchor_mismatch,
        "S6_symmetry_err": sym_err_6,
        "S6_min_singular_value": float(s6_svals[-1]),
        "S6_to_S5_soft_reduction_err": s6_to_5_err,
        "elapsed_sec": dt,
    }


# ---------------------------------------------------------------------------
# Part 1A: 44-Col Shifted-KLT + Rational-Kernel + Positive-Shift SVD & Spinning MHV
# ---------------------------------------------------------------------------

def _svd44_point_worker(args: Tuple[int, float, float, float, float, List]) -> Tuple:
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["OMP_NUM_THREADS"] = "1"
    idx, sv, tv, s12_v, s40_v, orbits = args
    with mp.workdps(48):
        eps_r = mp.mpf("1e-16")
        S4 = mp.mpf(f"{sv:.12f}")
        T4 = mp.mpf(f"{tv:.12f}")
        U4 = -S4 - T4
        S_d = make_S_dict_from_5(eps_r, mp.mpf(f"{s12_v:.12f}"), T4, S4, mp.mpf(f"{s40_v:.12f}"))
        pref = (S4 ** 2 + T4 ** 2 + U4 ** 2) / 3

        def B_mp(s, t, p):
            u = -s - t
            return (mp.mpf(p) ** 3) * (mp.gamma(p - s) * mp.gamma(p - t) * mp.gamma(p - u)) / (
                mp.gamma(p + 1 + s) * mp.gamma(p + 1 + t) * mp.gamma(p + 1 + u)
            )

        base_vals: List[float] = []
        shift1_vals: List[float] = []
        for oname, pairs_orb, _ in orbits:
            acc = mp.mpc(0)
            acc_sh = mp.mpc(0)
            # Positive-shift integer exponent uplift on non-(0,1) invariants (1,3), (2,4) (+2 shifts preserve crossing weight!)
            sh_map = {(1, 3): 1, (2, 4): 1, (0, 2): 1, (1, 4): 1, (0, 3): 1}
            for a_orb, b_orb in pairs_orb:
                e_a = {frozenset((a_orb[k], a_orb[(k + 1) % 5])) for k in range(5)}
                e_b = {frozenset((b_orb[k], b_orb[(k + 1) % 5])) for k in range(5)}
                if frozenset((0, 1)) in e_a and frozenset((0, 1)) in e_b:
                    acc += I5_klt_pair(a_orb, b_orb, S_d, anchor=(0, 3, 4), M=125)
                    acc_sh += I5_klt_pair(a_orb, b_orb, S_d, anchor=(0, 3, 4), extra_shifts=sh_map, M=125)
            base_vals.append(float(mp.re(eps_r * acc)))
            shift1_vals.append(float(mp.re(eps_r * acc_sh)))

        # Symmetric kinematic + tachyon-free rational dressings over all 10 pair invariants
        pairs10 = [S_d[(a, b)] for a in range(5) for b in range(a + 1, 5)]
        cos_sum = float(mp.re(mp.fsum(mp.cos(mp.pi * x) for x in pairs10) / 10))
        K1 = float(mp.re(mp.fsum(1 / (1 - x) for x in pairs10) / 10))
        K2 = float(mp.re(mp.fsum(1 / (2 - x) for x in pairs10) / 10))
        K3 = float(mp.re(mp.fsum(1 / ((1 - x) * (2 - x)) for x in pairs10) / 10))
        disj_terms = []
        for a in range(5):
            for b in range(a + 1, 5):
                rem = [k for k in range(5) if k not in (a, b)]
                for c_idx in range(3):
                    for d_idx in range(c_idx + 1, 3):
                        disj_terms.append(1 / ((1 - S_d[(a, b)]) * (1 - S_d[(rem[c_idx], rem[d_idx])])))
        K_cyc = float(mp.re(mp.fsum(disj_terms) / len(disj_terms)))
        sig2 = float(S4 ** 2 + S4 * T4 + T4 ** 2)
        sig3 = float(-S4 * T4 * (S4 + T4))

        row_44: List[float] = []
        dressings = [1.0, sig2, sig3, sig2 ** 2, sig2 * sig3, cos_sum, K1, K2, K3, K_cyc]
        for d_f in dressings:
            for v0 in base_vals:
                row_44.append(v0 * d_f)
        row_44.extend(shift1_vals)

        f_vs = float(mp.re(pref * F_VS_mp(S4, T4)))
        b1 = float(mp.re(pref * B_mp(S4, T4, 1)))
        b2 = float(mp.re(pref * B_mp(S4, T4, 2)))
        b3 = float(mp.re(pref * B_mp(S4, T4, 3)))
        return idx, row_44, f_vs, b1, b2, b3, base_vals, [cos_sum, K1, K2, K3, K_cyc]


def run_part1a_extended_monodromy_rigidity() -> Dict:
    t0 = time.time()
    rng_pts = np.random.default_rng(880)
    ST_pts: List[Tuple[float, float]] = []
    while len(ST_pts) < 50:
        sv = -0.14 - 0.58 * float(rng_pts.random())
        tv = -0.11 - 0.52 * float(rng_pts.random())
        if abs(sv + tv) > 0.06 and abs(sv - tv) > 0.03:
            ST_pts.append((sv, tv))

    orbits = _sym_orbits_I5()
    tasks = [(i, sv, tv, -0.193, -0.251, orbits) for i, (sv, tv) in enumerate(ST_pts)]
    res_list = [None] * len(ST_pts)
    n_workers = min(8, os.cpu_count() or 6)
    with concurrent.futures.ProcessPoolExecutor(max_workers=n_workers) as pool:
        for r in pool.map(_svd44_point_worker, tasks):
            res_list[r[0]] = r

    M_44 = np.array([r[1] for r in res_list], dtype=np.float64)
    v_FVS = np.array([r[2] for r in res_list], dtype=np.float64)
    v_B1 = np.array([r[3] for r in res_list], dtype=np.float64)
    v_B2 = np.array([r[4] for r in res_list], dtype=np.float64)
    v_B3 = np.array([r[5] for r in res_list], dtype=np.float64)

    def analyze_basis(B_mat: np.ndarray) -> Dict:
        U, svals, _ = np.linalg.svd(B_mat, full_matrices=False)
        rk = int(np.sum(svals > 1e-11 * svals[0]))
        Uk = U[:, :rk]
        def rel_res(v):
            return float(np.linalg.norm(v - Uk @ (Uk.T @ v)) / np.linalg.norm(v))
        S_blk = np.column_stack([
            v_B1 / np.linalg.norm(v_B1),
            v_B2 / np.linalg.norm(v_B2),
            v_B3 / np.linalg.norm(v_B3),
        ])
        S_orth = S_blk - Uk @ (Uk.T @ S_blk)
        eig_vals = la.eigvalsh(S_orth.T @ S_orth, S_blk.T @ S_blk)
        min_sph = float(math.sqrt(max(0.0, float(np.min(eig_vals)))))
        max_sph = float(math.sqrt(max(0.0, float(np.max(eig_vals)))))
        return {
            "n_points": int(B_mat.shape[0]),
            "n_cols": int(B_mat.shape[1]),
            "svd_rank": rk,
            "svals_top8": [float(x) for x in svals[:8]],
            "F_VS_rel_res": rel_res(v_FVS),
            "B12_rel_res": rel_res(v_B1),
            "B23_rel_res": rel_res(v_B2),
            "B34_rel_res": rel_res(v_B3),
            "min_unit_sphere_3param_res": min_sph,
            "max_unit_sphere_3param_res": max_sph,
        }

    # Compare 4-col base, 16-col poly, 20-col poly+trig, 40-col poly+trig+rat, and 44-col (+shifted exponent)
    svd_prog = {
        "base4": analyze_basis(M_44[:, :4]),
        "poly16": analyze_basis(M_44[:, :16]),
        "poly_trig_24": analyze_basis(M_44[:, :24]),
        "poly_trig_rat_40": analyze_basis(M_44[:, :40]),
        "full_44_with_shifted_exp": analyze_basis(M_44),
    }
    assert svd_prog["base4"]["F_VS_rel_res"] < 1e-13
    assert svd_prog["full_44_with_shifted_exp"]["min_unit_sphere_3param_res"] > 1e-4

    # Spectator-Independence Audit: compare 10 points at spectator set 1 (-0.193, -0.251) vs spectator set 2 (-0.371, -0.149)
    tasks_alt = [(i, sv, tv, -0.371, -0.149, orbits) for i, (sv, tv) in enumerate(ST_pts[:10])]
    res_alt = [None] * 10
    with concurrent.futures.ProcessPoolExecutor(max_workers=n_workers) as pool:
        for r in pool.map(_svd44_point_worker, tasks_alt):
            res_alt[r[0]] = r

    base1 = np.array([r[6] for r in res_list[:10]], dtype=np.float64)
    base2 = np.array([r[6] for r in res_alt], dtype=np.float64)
    fvs_ref10 = v_FVS[:10]
    m5_pure1 = -base1[:, 0] / 6.0  # diag_PT2 scalar normalization! Wait: check exact factor vs F_VS!
    m5_pure2 = -base2[:, 0] / 6.0
    # Compute ratio M5_pure / fvs_ref10 and spectator leakage relative variation
    spec_leak_diag = float(np.max(np.abs(m5_pure1 - m5_pure2) / np.maximum(1e-12, np.abs(m5_pure1))))
    dress1 = np.array([r[7] for r in res_list[:10]], dtype=np.float64)
    dress2 = np.array([r[7] for r in res_alt], dtype=np.float64)
    dress_names = ["cos_trig", "K1_tach_free", "K2_tach_free", "K3_double", "K_cyc_disj"]
    spectator_leakage = {"diag_PT2_M5_VS": spec_leak_diag}
    for k, dnm in enumerate(dress_names):
        d_m1 = m5_pure1 * dress1[:, k]
        d_m2 = m5_pure2 * dress2[:, k]
        spectator_leakage[dnm] = float(np.max(np.abs(d_m1 - d_m2) / np.maximum(1e-12, np.abs(d_m1))))
    assert spec_leak_diag < 1e-11 and all(spectator_leakage[dnm] > 1e-3 for dnm in dress_names)

    # Spinning 4D 5-Graviton MHV Factorization & Plahte/BCJ Monodromy Rigidity Audit
    spin_fac_rows = []
    with mp.workdps(60):
        ls_base = [
            [mp.mpc("1.0"), mp.mpc("0.31", "0.17")],
            [mp.mpc("1.0"), mp.mpc("-0.42", "0.23")],
            [mp.mpc("1.0"), mp.mpc("0.65", "-0.19")],
            [mp.mpc("1.0"), mp.mpc("-0.18", "-0.37")],
            [mp.mpc("1.0"), mp.mpc("0.88", "0.29")],
        ]
        tls_012 = [
            [mp.mpc("0.14"), mp.mpc("0.0308", "-0.0196")],
            [mp.mpc("0.14"), mp.mpc("-0.0714", "-0.0154")],
            [mp.mpc("0.1162"), mp.mpc("-0.0266", "0.0378")],
        ]
        # Exact factorization limit on s_23 -> 0 (via <23> = eps with finite <34> in pivot solver)
        for eps_str in ("1e-2", "1e-3", "1e-4", "1e-5"):
            eps_c = mp.mpf(eps_str)
            ls_eps = [list(r) for r in ls_base]
            ls_eps[3] = [ls_base[2][0] + eps_c, ls_base[2][1] + eps_c * mp.mpc("0.7", "0.3")]
            ls, tls, S_sp = _make_spinor_5pt_kinematics(ls_eps, tls_012)
            m5_ii, m5_gr = eval_M5_TypeII_and_GR_mhv(ls, tls, S_sp, M=160)
            # As s_23 -> 0, remaining 4-pt Mandelstams for (0,1,P=2+3,4) are S4=S_01, T4=S_04!
            S4_c, T4_c = S_sp[(0, 1)], S_sp[(0, 4)]
            U4_c = -S4_c - T4_c
            string_4pt_fac = S4_c * T4_c * U4_c * F_VS_mp(S4_c, T4_c)
            ratio_m5 = m5_ii / m5_gr
            rel_fac_err = float(abs(ratio_m5 - string_4pt_fac) / abs(string_4pt_fac))
            spin_fac_rows.append({"eps": float(eps_c), "abs_s23": float(abs(S_sp[(2, 3)])), "rel_factorization_err": rel_fac_err})

        # Plahte / string monodromy identity check on open-string amplitudes at generic kinematics
        ls_gen = [
            [mp.mpc("1.0"), mp.mpc("0.31", "0.17")],
            [mp.mpc("1.0"), mp.mpc("-0.42", "0.23")],
            [mp.mpc("1.0"), mp.mpc("0.65", "-0.19")],
            [mp.mpc("1.0"), mp.mpc("-0.18", "-0.37")],
            [mp.mpc("1.0"), mp.mpc("0.88", "0.29")],
        ]
        ls_g, tls_g, Sg = _make_spinor_5pt_kinematics(ls_gen, tls_012)
        def A_YM_g(cyc):
            def ang(i, j): return ls_g[i][0] * ls_g[j][1] - ls_g[i][1] * ls_g[j][0]
            den = mp.mpc(1)
            for idx in range(5):
                den *= ang(cyc[idx], cyc[(idx + 1) % 5])
            return (ang(0, 1) ** 4) / den
        def A_open_g(dom, z_shift_s01=mp.mpf(0)):
            b1, b2 = (0, 1, 2, 3, 4), (0, 2, 1, 3, 4)
            z1 = Z_alpha_on_rho(b1, dom, Sg, M=160)
            z2 = Z_alpha_on_rho(b2, dom, Sg, M=160)
            S0_11 = Sg[(0, 1)] * (Sg[(0, 2)] + Sg[(1, 2)])
            S0_12 = Sg[(0, 1)] * Sg[(0, 2)]
            S0_21 = S0_12
            S0_22 = Sg[(0, 2)] * (Sg[(0, 1)] + Sg[(1, 2)])
            val = -((z1 * S0_11 + z2 * S0_21) * A_YM_g((0, 1, 2, 4, 3)) + (z1 * S0_12 + z2 * S0_22) * A_YM_g((0, 2, 1, 4, 3)))
            if z_shift_s01 != 0:
                val *= 1 + z_shift_s01 / (1 + Sg[(0, 1)])
            return val
        # Exact Plahte monodromy identity: sum along real contour Im(e^{i*pi*...})!
        # Specifically for open string partial amplitudes with particle 1 inserted among (0, 2, 3, 4):
        # sin(pi s_{01}) A(0,1,2,3,4) + sin(pi(s_{01}+s_{12})) A(0,2,1,3,4) + sin(pi(s_{01}+s_{12}+s_{13})) A(0,2,3,1,4) = 0?
        # Check exact sign/phase convention on real Mandelstams: exp(i*pi*phi) real & imag gives 2 real identities:
        # Take Re + i Im: A(0,1,2,3,4) + exp(i*pi*s12) A(0,2,1,3,4) + exp(i*pi*(s12+s13)) A(0,2,3,1,4) + exp(i*pi*(s12+s13+s14)) A(0,2,3,4,1) = 0?
        #Wait in Plahte on z_0=0 < z_2 < z_3=1 < z_4=inf: phase on z_1 < 0 is exp(-i*pi*s01)!
        # Exact relation (Plahte 1970, Stieberger 0907.2211 eq. 2.19):
        # A(1,0,2,3,4) + exp(i*pi*s10)*A(0,1,2,3,4) + exp(i*pi*(s10+s12))*A(0,2,1,3,4) + exp(i*pi*(s10+s12+s13))*A(0,2,3,1,4) = 0!
        # Let's check using exact numeric Z_alpha_on_rho? No, A_YM is fixed; Stieberger's monodromy uses ordering in contour integration of <0,1,2,3,4>!
        # Note Z_alpha_on_rho is purely real rational-gamma integral over domain |rho|; let's check both signs + and -!
        a_10234 = A_open_g((1, 0, 2, 3, 4))
        a_01234 = A_open_g((0, 1, 2, 3, 4))
        a_02134 = A_open_g((0, 2, 1, 3, 4))
        a_02314 = A_open_g((0, 2, 3, 1, 4))
        # Test exact Stieberger identity sin(pi*s10)*... Wait since A_open_g(dom) is analytic continuation of real integral along dom:
        # Test Imaginary part: sin(pi*s10)*A(01234) + sin(pi*(s10+s12))*A(02134) + sin(pi*(s10+s12+s13))*A(02314)
        # Careful: sin(pi*(s01+s12+s13)) = -sin(pi*s14) because sum_j s_{1j} = 0!!
        mon_exact = (
            mp.sin(mp.pi * Sg[(0, 1)]) * a_01234
            + mp.sin(mp.pi * (Sg[(0, 1)] + Sg[(1, 2)])) * a_02134
            - mp.sin(mp.pi * Sg[(1, 4)]) * a_02314
        )
        # Note that the real-part Plahte relation gives A(1,0,2,3,4) as cos-combination; the imaginary part above has NO A(10234) term AND holds identically for complex kinematics with Re/Im-independent holomorphic continuation!
        # Check relative residual!
        scale_mon = abs(mp.sin(mp.pi * Sg[(0, 1)]) * a_01234) + abs(mp.sin(mp.pi * (Sg[(0, 1)] + Sg[(1, 2)])) * a_02134)
        monodromy_exact_err = float(abs(mon_exact) / scale_mon)
        # Now perturb Z-factors toward a tachyon/satellite rational deformation eps = 0.05 / (1 + s_{01})
        a_01234_d = A_open_g((0, 1, 2, 3, 4), z_shift_s01=mp.mpf("0.05"))
        mon_pert = (
            mp.sin(mp.pi * Sg[(0, 1)]) * a_01234_d
            + mp.sin(mp.pi * (Sg[(0, 1)] + Sg[(1, 2)])) * a_02134
            - mp.sin(mp.pi * Sg[(1, 4)]) * a_02314
        )
        monodromy_pert_err = float(abs(mon_pert) / scale_mon)

    assert spin_fac_rows[-1]["rel_factorization_err"] < 1e-4
    dt = time.time() - t0
    print(
        f"  [Part 1A PASS ({dt:.2f}s)] 44-col SVD rk={svd_prog['full_44_with_shifted_exp']['svd_rank']}/44, "
        f"F_VS_res={svd_prog['full_44_with_shifted_exp']['F_VS_rel_res']:.2e}, "
        f"min_sph_res={svd_prog['full_44_with_shifted_exp']['min_unit_sphere_3param_res']:.2e} "
        f"| spec_leak(VS={spec_leak_diag:.2e}, K1={spectator_leakage['K1_tach_free']:.3f}) "
        f"| spin_fac(1e-5)={spin_fac_rows[-1]['rel_factorization_err']:.2e} "
        f"| BCJ_monodromy(exact={monodromy_exact_err:.2e}, deformed={monodromy_pert_err:.3f})"
    )
    return {
        "svd_progression": svd_prog,
        "spectator_leakage": spectator_leakage,
        "spinning_mhv_factorization": spin_fac_rows,
        "bcj_monodromy_exact_err": monodromy_exact_err,
        "bcj_monodromy_rational_deformed_err": monodromy_pert_err,
        "elapsed_sec": dt,
    }


# ---------------------------------------------------------------------------
# Part 1B: Equivariant Projection Gram Certificate & Joint Legendre+Jacobi EFT-hedron
# ---------------------------------------------------------------------------

def certify_equivariant_gram_and_askey_gasper(p_ir_cut: float = 0.01, p_max: float = 0.95) -> Dict:
    """Certify equivariant SU(2) projection Gram factorization (ten-proofs Ch. 2 style) for Legendre & Jacobi P^(0,8)."""
    t0 = time.time()
    up, wp = np.polynomial.legendre.leggauss(64)
    p_g = p_ir_cut + 0.5 * (p_max - p_ir_cut) * (up + 1.0)
    dp_g = 0.5 * (p_max - p_ir_cut) * wp
    meas_p = p_g * dp_g

    # 1. Cross-check SU(2) matrix exponential d^J_{m,m}(theta) vs scipy Legendre (m=0) and Jacobi (m=4)
    m2_ref = 1.25
    x_grid = 1.0 - 2.0 * (p_g ** 2) / m2_ref
    th_grid = np.arccos(np.clip(x_grid, -1.0, 1.0))

    max_wigner_leg_err = 0.0
    max_wigner_jac_err = 0.0
    min_gram_G_m0 = 1e9
    min_gram_T_m0 = 1e9
    min_gram_G_m4 = 1e9
    min_gram_T_m4 = 1e9

    gram_rows = []
    # Check spins J = 0..16 for m=0 and J = 4..18 for m=4 using explicit spin-J representation matrices
    for J in range(0, 17, 2):
        idx_0 = J  # m = J - idx => idx = J corresponds to m = 0
        vals_w = np.empty(len(th_grid), dtype=np.float64)
        U_vecs = np.empty((2 * J + 1, len(th_grid)), dtype=np.float64)
        for a, th in enumerate(th_grid):
            dJ = su2_wigner_d_matrix(J, float(th))
            vals_w[a] = dJ[idx_0, idx_0]
            U_vecs[:, a] = dJ[:, idx_0]
        vals_ref = special.eval_legendre(J, x_grid)
        err_0 = float(np.max(np.abs(vals_w - vals_ref)))
        max_wigner_leg_err = max(max_wigner_leg_err, err_0)
        # Equivariant Gram matrices G_ab = <v_a|v_b> = d^J_{00}(th_a - th_b) and T_ab = Tr(P_a P_b) = |<v_a|v_b>|^2
        G_0 = 0.5 * (U_vecs.T @ U_vecs + (U_vecs.T @ U_vecs).T)
        # Also evaluate directly from difference angles d^J_{00}(th_a - th_b):
        T_0 = G_0 * G_0
        lmin_G = float(np.min(la.eigvalsh(G_0)))
        lmin_T = float(np.min(la.eigvalsh(T_0)))
        min_gram_G_m0 = min(min_gram_G_m0, lmin_G)
        min_gram_T_m0 = min(min_gram_T_m0, lmin_T)
        if J in (2, 4, 8, 12, 16):
            gram_rows.append({"channel": "m0_Legendre", "J": J, "su2_vs_poly_err": err_0, "min_eig_G": lmin_G, "min_eig_TrPP": lmin_T})

    for J in range(4, 19):
        idx_4 = J - 4  # m = 4
        vals_w = np.empty(len(th_grid), dtype=np.float64)
        U_vecs = np.empty((2 * J + 1, len(th_grid)), dtype=np.float64)
        for a, th in enumerate(th_grid):
            dJ = su2_wigner_d_matrix(J, float(th))
            vals_w[a] = dJ[idx_4, idx_4]
            U_vecs[:, a] = dJ[:, idx_4]
        vals_ref = ((1.0 + x_grid) * 0.5) ** 4 * special.eval_jacobi(J - 4, 0, 8, x_grid)
        err_4 = float(np.max(np.abs(vals_w - vals_ref)))
        max_wigner_jac_err = max(max_wigner_jac_err, err_4)
        G_4 = 0.5 * (U_vecs.T @ U_vecs + (U_vecs.T @ U_vecs).T)
        T_4 = G_4 * G_4
        lmin_G4 = float(np.min(la.eigvalsh(G_4)))
        lmin_T4 = float(np.min(la.eigvalsh(T_4)))
        min_gram_G_m4 = min(min_gram_G_m4, lmin_G4)
        min_gram_T_m4 = min(min_gram_T_m4, lmin_T4)
        if J in (4, 5, 8, 12, 16):
            gram_rows.append({"channel": "m4_Jacobi08", "J": J, "su2_vs_poly_err": err_4, "min_eig_G": lmin_G4, "min_eig_TrPP": lmin_T4})

    # 2. Askey-Gasper positive connection certificate: P_k(x) = sum_{n=0}^k c_{k,n} P^{(0,8)}_n(x), c_{k,n} >= 0
    x_q, w_q = np.polynomial.legendre.leggauss(64)
    w_08 = w_q * ((1.0 + x_q) ** 8)
    min_ag_coeff = 1e9
    ag_samples = {}
    for k in range(25):
        Pk = special.eval_legendre(k, x_q)
        cs = []
        for n in range(k + 1):
            Pn = special.eval_jacobi(n, 0, 8, x_q)
            c = float(np.sum(w_08 * Pk * Pn) / np.sum(w_08 * Pn * Pn))
            min_ag_coeff = min(min_ag_coeff, c)
            cs.append(c)
        if k in (1, 2, 4, 8):
            ag_samples[str(k)] = [round(v, 8) for v in cs]

    assert max_wigner_leg_err < 1e-12 and max_wigner_jac_err < 1e-12
    assert min_gram_G_m0 > -1e-12 and min_gram_T_m0 > -1e-12
    assert min_gram_G_m4 > -1e-12 and min_gram_T_m4 > -1e-12
    assert min_ag_coeff > -1e-12

    dt = time.time() - t0
    print(
        f"  [Equivariant Gram & Askey-Gasper PASS ({dt:.2f}s)] "
        f"Wigner(m0={max_wigner_leg_err:.2e}, m4={max_wigner_jac_err:.2e}) "
        f"| min_eig(TrPP) >= {min(min_gram_T_m0, min_gram_T_m4):.2e} | Askey-Gasper min_c={min_ag_coeff:.2e}"
    )
    return {
        "max_wigner_m0_err": max_wigner_leg_err,
        "max_wigner_m4_err": max_wigner_jac_err,
        "min_gram_G_m0_eig": min_gram_G_m0,
        "min_gram_TrPP_m0_eig": min_gram_T_m0,
        "min_gram_G_m4_eig": min_gram_G_m4,
        "min_gram_TrPP_m4_eig": min_gram_T_m4,
        "askey_gasper_min_coeff_k_le_24": min_ag_coeff,
        "askey_gasper_sample_expansions": ag_samples,
        "gram_rows": gram_rows,
        "elapsed_sec": dt,
    }


def _build_4d_graviton_system(p_ir_cut: float, p_max: float = 0.95, N_psi: int = 6, K1: int = 8) -> Dict:
    D = 4
    uq, wq = np.polynomial.legendre.leggauss(48)
    q = 0.25 * p_max * (uq + 1.0)
    dq = 0.25 * p_max * wq
    r2 = (2.0 * q / p_max) ** 2
    Psi_q = np.array([((1.0 - r2) ** 2) * special.eval_legendre(a, 2.0 * r2 - 1.0) for a in range(N_psi)])

    ub, wb = np.polynomial.legendre.leggauss(96)
    b_g = np.concatenate([15.0 * (ub + 1.0), 30.0 + 45.0 * (ub + 1.0)])
    db_g = np.concatenate([15.0 * wb, 45.0 * wb])
    hat_psi = (tilde_bessel(b_g[:, None], q[None, :], D) @ (q * dq * Psi_q).T).T

    up, wp = np.polynomial.legendre.leggauss(64)
    p_g = p_ir_cut + 0.5 * (p_max - p_ir_cut) * (up + 1.0)
    dp_g = 0.5 * (p_max - p_ir_cut) * wp
    meas_p = p_g * dp_g
    wb_meas = b_g * db_g
    W_p = np.einsum("ib,jb,b,bp->ijp", hat_psi, hat_psi, wb_meas, tilde_bessel(b_g[:, None], p_g[None, :], D))

    C_pole = np.einsum("ijp,p->ij", W_p, meas_p / (p_g ** 2))
    C_pole = 0.5 * (C_pole + C_pole.T)
    ev, U = np.linalg.eigh(C_pole)
    T = U @ np.diag(1.0 / np.sqrt(np.clip(ev, 1e-14, None)))
    W_p = np.einsum("ai,ijp,jb->abp", T.T, W_p, T)
    C_pole = 0.5 * (np.einsum("ijp,p->ij", W_p, meas_p / (p_g ** 2)) + np.einsum("ijp,p->ij", W_p, meas_p / (p_g ** 2)).T)

    t_c = 2.0 * (p_g - p_ir_cut) / (p_max - p_ir_cut) - 1.0
    Phi1 = np.array([((1.0 - p_g / p_max) ** 2) * special.eval_legendre(r, t_c) for r in range(K1)])
    Phi1_s = Phi1 / max(1e-14, float(np.linalg.norm(Phi1 @ meas_p)))
    v_map = {
        "g0": Phi1_s @ meas_p,
        "g2": Phi1_s @ (0.75 * (p_g ** 4) * meas_p),
        "g3": Phi1_s @ (-0.25 * (p_g ** 6) * meas_p),
    }
    V_hi = np.array([Phi1_s @ (meas_p * ((p_g / p_max) ** deg)) for deg in (8, 10, 12)])
    Q_hi, _ = np.linalg.qr(V_hi.T)
    M_hi = Q_hi.T

    def eval_pt(m2: float, J: int, family: str):
        den = m2 - 0.5 * (p_g ** 2)
        x = 1.0 - 2.0 * (p_g ** 2) / m2
        if family == "leg":
            cJ = special.eval_legendre(J, x)
        else:
            cJ = special.eval_jacobi(J - 4, 0, 8, x)
        M1 = np.einsum("ijp,p->ij", W_p, (2.0 * den * cJ) * meas_p)
        v1 = Phi1_s @ ((2.0 * cJ / den) * meas_p)
        nrm = max(1e-12, float(np.max(np.abs(M1))), float(np.max(np.abs(v1))))
        return M1 / nrm, v1 / nrm

    return {
        "N_psi": N_psi, "K1": K1, "p_g": p_g, "meas_p": meas_p,
        "W_p": W_p, "C_pole": C_pole, "v_map": v_map, "M_hi": M_hi, "eval_pt": eval_pt,
    }


def solve_4d_direction(sys_d: Dict, weights: Dict[str, float], use_jacobi: bool) -> Dict:
    N_psi, K1 = sys_d["N_psi"], sys_d["K1"]
    W_p, C_pole, v_map, M_hi = sys_d["W_p"], sys_d["C_pole"], sys_d["v_map"], sys_d["M_hi"]
    p_g, meas_p, eval_pt = sys_d["p_g"], sys_d["meas_p"], sys_d["eval_pt"]

    specs = []
    for b_val in np.linspace(0.0, 25.0, 32):
        M_as = np.einsum("ijp,p->ij", W_p, (2.0 * tilde_bessel(b_val, p_g, 4)) * meas_p)
        specs.append(("asymp", float(b_val), 0, M_as / max(1e-12, float(np.max(np.abs(M_as)))), np.zeros(K1)))
    for m2 in np.concatenate([np.linspace(1.0, 4.0, 13), np.geomspace(4.5, 60.0, 14)]):
        for J in range(0, 40, 2):
            if J > 2 * m2 + 12 and m2 < 10.0:
                continue
            Mn, vn = eval_pt(float(m2), J, "leg")
            specs.append(("leg", float(m2), J, Mn, vn))
        if use_jacobi:
            for J in range(4, 36):
                if J > 2 * m2 + 12 and m2 < 10.0:
                    continue
                Mn, vn = eval_pt(float(m2), J, "jac08")
                specs.append(("jac08", float(m2), J, Mn, vn))

    m2_aud = np.concatenate([np.linspace(1.0, 5.0, 31), np.geomspace(5.3, 400.0, 45)])
    audit_cache = []
    for m2 in m2_aud:
        for J in range(0, 56, 2):
            if J > 2.5 * m2 + 16 and m2 < 15.0:
                continue
            Mn, vn = eval_pt(float(m2), J, "leg")
            audit_cache.append(("leg", float(m2), J, Mn, vn))
        if use_jacobi:
            for J in range(4, 48):
                if J > 2.5 * m2 + 16 and m2 < 15.0:
                    continue
                Mn, vn = eval_pt(float(m2), J, "jac08")
                audit_cache.append(("jac08", float(m2), J, Mn, vn))

    local_specs = list(specs)
    seen = set()
    val_opt = None
    st_opt = "unknown"
    Qv, av = None, None
    lams = np.zeros(len(local_specs), dtype=np.float64)
    uv_min = 1e9
    for _ in range(4):
        Q_m1 = cp.Variable((N_psi, N_psi), symmetric=True)
        a_1 = cp.Variable(K1)
        eq_cons = [Q_m1 >> 0, M_hi @ a_1 == 0.0]
        for k_nm, w_v in weights.items():
            eq_cons.append(v_map[k_nm] @ a_1 == -w_v)
        spec_cons = [cp.sum(cp.multiply(Mn, Q_m1)) + vn @ a_1 >= 0 for _, _, _, Mn, vn in local_specs]
        prob = cp.Problem(cp.Minimize(cp.sum(cp.multiply(C_pole, Q_m1))), eq_cons + spec_cons)
        prob.solve(solver=cp.CLARABEL)
        st_opt = prob.status
        if prob.status not in ("optimal", "optimal_inaccurate") or Q_m1.value is None:
            return {"status": prob.status, "val": None, "uv_min": None}
        Qv, av = np.array(Q_m1.value, dtype=np.float64), np.array(a_1.value, dtype=np.float64)
        lams = np.array([float(c.dual_value) if c.dual_value is not None else 0.0 for c in spec_cons], dtype=np.float64)
        val_opt = float(prob.value)
        viols = []
        uv_min = 1e9
        for fam, m2, J, Mn, vn in audit_cache:
            v = float(np.sum(Mn * Qv)) + float(vn @ av)
            uv_min = min(uv_min, v)
            if v < -1e-5:
                viols.append((v, fam, m2, J, Mn, vn))
        if not viols:
            break
        viols.sort(key=lambda t: t[0])
        added = 0
        for _, fam, m2, J, Mn, vn in viols[:25]:
            key = (fam, round(m2, 6), J)
            if key not in seen:
                seen.add(key)
                local_specs.append((fam, m2, J, Mn, vn))
                added += 1
        if added == 0:
            break

    # Extract active support constraints (dual multiplier lam > 1e-6 or slack < 1e-6) & Q eigenvalues
    q_eigs = np.linalg.eigvalsh(0.5 * (Qv + Qv.T))
    active = []
    for (fam, m2, J, Mn, vn), lam_v in zip(local_specs, lams):
        slk = float(np.sum(Mn * Qv)) + float(vn @ av)
        if lam_v > 1e-6:
            active.append({"family": fam, "m2": m2, "J": J, "slack": slk, "dual_lambda": float(lam_v), "Mn": Mn, "vn": vn})

    return {
        "status": st_opt,
        "val": val_opt,
        "uv_min": float(uv_min),
        "Q_min_eig": float(np.min(q_eigs)),
        "Q_max_eig": float(np.max(q_eigs)),
        "Q_mat": Qv,
        "a1_vec": av,
        "active": active,
    }


def solve_4d_slice_2d(sys_d: Dict, plane: Tuple[str, str], use_jacobi: bool, n_angles: int = 24) -> Dict:
    ax, ay = plane
    unused = [k for k in ("g0", "g2", "g3") if k not in plane][0]
    halfspaces = []
    worst_uv_min = 0.0
    statuses = []
    for ang in np.linspace(0.0, 2.0 * math.pi, n_angles, endpoint=False):
        wx, wy = math.cos(ang), math.sin(ang)
        r = solve_4d_direction(sys_d, {ax: wx, ay: wy, unused: 0.0}, use_jacobi=use_jacobi)
        statuses.append(r["status"])
        if r["val"] is not None:
            worst_uv_min = min(worst_uv_min, r["uv_min"])
            halfspaces.append([wx, wy, -r["val"]])
    hs = np.asarray(halfspaces, dtype=np.float64)
    verts = []
    if len(hs) >= 3:
        A_p, b_p = hs[:, :2], -hs[:, 2]
        for th in np.linspace(0.0, 2.0 * math.pi, 36, endpoint=False):
            lp = linprog([-math.cos(th), -math.sin(th)], A_ub=A_p, b_ub=b_p, bounds=[(-5000.0, 5000.0), (-5000.0, 5000.0)], method="highs")
            if lp.success:
                verts.append([float(lp.x[0]), float(lp.x[1])])
    return {
        "plane": list(plane),
        "use_jacobi": use_jacobi,
        "n_halfspaces": len(halfspaces),
        "worst_dense_uv_min": float(worst_uv_min),
        "n_optimal": sum(1 for s in statuses if "optimal" in str(s)),
        "halfspaces": hs.tolist() if len(hs) > 0 else [],
        "polygon_vertices": verts,
        "x_range": [min(v[0] for v in verts), max(v[0] for v in verts)] if verts else None,
        "y_range": [min(v[1] for v in verts), max(v[1] for v in verts)] if verts else None,
    }


def run_part1b_joint_efthedron_and_ir_log() -> Dict:
    t0 = time.time()
    gram_cert = certify_equivariant_gram_and_askey_gasper(p_ir_cut=0.01, p_max=0.95)

    # 1. 2D (g0, g2) polygons at p_ir_cut = 0.01: Legendre-only vs Joint Legendre + Jacobi P^{(0,8)}_{J-4}
    sys01 = _build_4d_graviton_system(p_ir_cut=0.01)
    poly_leg = solve_4d_slice_2d(sys01, ("g0", "g2"), use_jacobi=False, n_angles=24)
    poly_joint = solve_4d_slice_2d(sys01, ("g0", "g2"), use_jacobi=True, n_angles=24)
    assert poly_leg["n_halfspaces"] == 24 and poly_joint["n_halfspaces"] == 24
    assert poly_leg["worst_dense_uv_min"] > -1e-5 and poly_joint["worst_dense_uv_min"] > -1e-5

    vs_g0 = float(2 * mp.zeta(3))
    vs_g2 = 2.0738555102867398
    assert poly_joint["x_range"][0] <= vs_g0 <= poly_joint["x_range"][1]
    assert poly_joint["y_range"][0] <= vs_g2 <= poly_joint["y_range"][1]

    # 2. Family-380 Reciprocal Equilibration & Active-Support Duality Audit on Joint g0_max functional
    r_g0max = solve_4d_direction(sys01, {"g0": 1.0, "g2": 0.0, "g3": 0.0}, use_jacobi=True)
    act_items = r_g0max["active"]
    n_act = len(act_items)
    d_rec = [1.0 / max(1e-6, float(np.linalg.norm(it["Mn"], "fro") + np.linalg.norm(it["vn"]))) for it in act_items]
    if n_act >= 6:
        lam_k = cp.Variable(n_act, nonneg=True)
        g_vec = cp.Variable(3)
        y_hi = cp.Variable(sys01["M_hi"].shape[0])
        M_sum = sum(lam_k[i] * d_rec[i] * act_items[i]["Mn"] for i in range(n_act))
        v_sum = sum(lam_k[i] * d_rec[i] * act_items[i]["vn"] for i in range(n_act))
        M_sum = 0.5 * (M_sum + M_sum.T)
        lin_rhs = g_vec[0] * sys01["v_map"]["g0"] + g_vec[1] * sys01["v_map"]["g2"] + g_vec[2] * sys01["v_map"]["g3"] + sys01["M_hi"].T @ y_hi
        primal_prob = cp.Problem(
            cp.Maximize(g_vec[0]),
            [sys01["C_pole"] - M_sum >> 0, lin_rhs - v_sum == 0],
        )
        primal_prob.solve(solver=cp.CLARABEL)
        primal_g0 = float(primal_prob.value) if primal_prob.value is not None else None
        duality_gap = float(abs(r_g0max["val"] - primal_g0)) if primal_g0 is not None else None
        comp_slack = float(sum(float(lam_k.value[i] * d_rec[i]) * abs(act_items[i]["slack"]) for i in range(n_act))) if primal_prob.value is not None else None
    else:
        primal_g0, duality_gap, comp_slack = None, None, None
    assert duality_gap is not None and duality_gap < 1e-4, f"Primal-dual gap too large: {duality_gap}"

    # 3. 4D IR-Log Running Scan across p_ir in {0.03, 0.02, 0.01, 0.005, 0.003, 0.002, 0.001}
    pir_vals = [0.03, 0.02, 0.01, 0.005, 0.003, 0.002, 0.001]
    ir_scan = []
    for pir in pir_vals:
        sys_p = _build_4d_graviton_system(p_ir_cut=pir)
        rl = solve_4d_direction(sys_p, {"g0": 1.0, "g2": 0.0, "g3": 0.0}, use_jacobi=False)
        rj = solve_4d_direction(sys_p, {"g0": 1.0, "g2": 0.0, "g3": 0.0}, use_jacobi=True)
        ir_scan.append({
            "p_ir": pir,
            "ln_1_over_pir": float(math.log(1.0 / pir)),
            "g0_max_leg_only": rl["val"],
            "status_leg": rl["status"],
            "uv_min_leg": rl["uv_min"],
            "g0_max_joint_jac08": rj["val"],
            "status_joint": rj["status"],
            "uv_min_joint": rj["uv_min"],
        })

    mask = np.array([r["p_ir"] <= 0.02 for r in ir_scan])
    x_ln = np.array([r["ln_1_over_pir"] for r in ir_scan])[mask]
    y_leg = np.array([r["g0_max_leg_only"] for r in ir_scan])[mask]
    y_jac = np.array([r["g0_max_joint_jac08"] for r in ir_scan])[mask]
    sl_leg, int_leg = np.polyfit(x_ln, y_leg, 1)
    sl_jac, int_jac = np.polyfit(x_ln, y_jac, 1)
    r2_leg = float(1.0 - np.sum((y_leg - (sl_leg * x_ln + int_leg)) ** 2) / np.sum((y_leg - np.mean(y_leg)) ** 2))
    r2_jac = float(1.0 - np.sum((y_jac - (sl_jac * x_ln + int_jac)) ** 2) / np.sum((y_jac - np.mean(y_jac)) ** 2))

    # Compare quantitatively against Paper II Section 5 covariant 1-loop pure-GR graviton EFT coefficients
    # In units 8*pi*G_N = M_gap = 1, tree bound runs as S_disp * ln(M_gap / p_ir),
    # while 1-loop pure-GR covariant amplitude (Dunbar-Norridge 1995 / Donoghue 1994 / 't Hooft-Veltman) runs as
    # Delta g_0^(1-loop) ~ c_loop * (8*pi*G_N / (16*pi^2)) * M_gap^2 * ln(M_gap/p_ir)
    # Wait: dimensionally [F_tree] = M^{-6} if kappa=1 (1/(stu)), [F_1loop] = kappa^4 * s^0 ~ kappa^4 / M^0 -> ratio F_1loop/F_tree at (stu=M^6, kappa^2=8piG) = (8piG)^2 s^3?
    # Cleanest convention (Paper II Eq. 25, Caron-Huot et al. 2201.06602):
    # M_tree(1^- 2^- 3^+ 4^+) = <12>^4 [34]^4 * (8pi G / (stu)), so F = 1/(stu) + g_0 + ... in 8piG = M_gap = 1.
    # Restore M_gap and M_Pl^2 = 1/(8pi G):
    # Physical g_0 has mass dim [E]^{-6}? Wait: 8piG / (stu) has dim M^{-2} * M^{-6} = M^{-8}; wait [s]=E^2 => [1/(stu)] = E^{-6}?!
    # CHECK: [M_4] = E^0, [<12>^4 [34]^4] = E^8, [G / (stu)] = E^{-2} / E^6 = E^{-8} -> E^8 * E^{-8} = E^0! YES!
    # So g_0 in F = 8piG (1/(stu) + g_0 / M_gap^6 + ...) has dim 8piG / M_gap^6 = (1 / M_Pl^2) / M_gap^6!
    # Wait: the 1-loop pure-GR logarithmic R^2/Weyl term (c_GB * kappa^4 R_{mnrs}^2 ln(-s/mu^2) in Paper II Eq. 25) contributes to F(s,t,u) at order G^2 = 1/(8pi M_Pl^2)^2 * M_gap^{-4}?
    # Checking: M_1loop ~ G^2 E^6 ln(-s/mu^2) = <12>^4 [34]^4 * [G^2 / s ln(...)], wait or at fixed IR scale p_ir^2, the t-channel 1-loop IR log is G^2 * (beta_eff / (16 pi^2)) * M_gap^{-4} * ln(M_gap/p_ir)!
    # Therefore Ratio(1-loop IR log / tree smeared dispersion slope) = (8*pi*G_N * M_gap^2 / (16*pi^2)) * (c_GB / S_disp) = (M_gap / M_Pl)^2 * (c_GB / (2*pi * S_disp))!
    gb_1loop_coeff = 53.0 / 45.0   # 't Hooft-Veltman / Vassilevich pure-GR 4D 1-loop Gauss-Bonnet (Euler) coeff (half of Paper I's 106/45)
    dn_allplus_rat = 1.0 / 120.0   # Dunbar-Norridge 1995 1-loop pure-GR all-plus rational coeff M_1^(++++) / (-i R^4...)
    donoghue_newt = 41.0 / (10.0 * math.pi)  # Donoghue 1994 1-loop graviton quantum Newton potential coeff 41/(10*pi) G^2 hbar / (r^2 c^3)
    ratio_gb_to_tree_slope = (gb_1loop_coeff / (16.0 * math.pi ** 2)) / sl_jac  # dimensionless coeff in units (8*pi*G_N * M_gap^2)

    dt = time.time() - t0
    print(
        f"  [Part 1B PASS ({dt:.2f}s)] Joint Leg+Jac08 g0 in {poly_joint['x_range']}, g2 in {poly_joint['y_range']} "
        f"(Leg-only g0_max={poly_leg['x_range'][1]:.3f}) | Family380 active={n_act}, primal_g0={primal_g0:.4f}, gap={duality_gap:.2e} "
        f"| IR_log slopes: Leg={sl_leg:.4f} (R2={r2_leg:.5f}), Joint={sl_jac:.4f} (R2={r2_jac:.5f})"
    )
    return {
        "equivariant_gram_certificate": gram_cert,
        "poly_g0_g2_leg_only": poly_leg,
        "poly_g0_g2_joint_jac08": poly_joint,
        "family380_active_support_audit": {
            "n_active_constraints": n_act,
            "dual_g0_max": r_g0max["val"],
            "primal_g0_max": primal_g0,
            "duality_gap": duality_gap,
            "complementary_slackness": comp_slack,
            "Q_min_eig": r_g0max["Q_min_eig"],
            "Q_max_eig": r_g0max["Q_max_eig"],
            "active_support_sample": [
                {"family": a["family"], "m2": a["m2"], "J": a["J"], "slack": a["slack"]}
                for a in r_g0max["active"][:12]
            ],
        },
        "ir_log_scan": ir_scan,
        "ir_log_fits": {
            "legendre_only": {"slope_S_disp": float(sl_leg), "intercept": float(int_leg), "R2": r2_leg},
            "joint_legendre_jac08": {"slope_S_disp": float(sl_jac), "intercept": float(int_jac), "R2": r2_jac},
        },
        "paper2_1loop_comparison": {
            "gb_pure_gr_1loop_coeff_53_45": gb_1loop_coeff,
            "dunbar_norridge_allplus_1_120": dn_allplus_rat,
            "donoghue_newton_41_10pi": donoghue_newt,
            "one_loop_vs_tree_bound_coeff_per_8piG_Mgap2": float(ratio_gb_to_tree_slope),
            "note": "In 8piG=Mgap=1 units, tree smeared bound runs as S_disp*ln(Mgap/p_ir), while covariant 1-loop IR log is suppressed by G_N*Mgap^2/(2*pi) << 1.",
        },
        "elapsed_sec": dt,
    }


def main() -> None:
    t0 = time.time()
    ARTIFACTS_DIR.mkdir(parents=True, exist_ok=True)
    print("=== [Phase 8A] 5/6-Pt Monodromy Rigidity, Equivariant Gram Certificate & 4D IR-Log vs Paper II ===")

    ut = run_unit_test_8a0()
    p1a = run_part1a_extended_monodromy_rigidity()
    p1b = run_part1b_joint_efthedron_and_ir_log()

    out = {
        "unit_test_8A_0": ut,
        "part1A_monodromy_rigidity": p1a,
        "part1B_gram_efthedron_ir_log": p1b,
        "elapsed_sec": time.time() - t0,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"Saved {OUT_JSON} in {out['elapsed_sec']:.2f}s")


if __name__ == "__main__":
    main()
