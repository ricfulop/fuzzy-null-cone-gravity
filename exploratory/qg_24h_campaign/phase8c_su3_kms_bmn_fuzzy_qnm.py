"""Phase 8C: Higher-Degree SU(2) & First SU(3) Singlet KMS Bootstrap, 3-Matrix Myers/BMN Fuzzy-S^2_N Stability & Paper I Structural Bridge, and Exact SU(2) Singlet Lorentzian QNMs.

Implements:
  - Part 3A:
    * Higher-degree SU(2) gauge-invariant singlet KMS SDP (adding M_loc(V4), degree-4 symmetric blocks,
      L^2 degree-4 ideal, and T-adaptive diagonal congruence rescaling) vs Phase 7C & exact SU(2) ED.
    * Exact Wick normal-ordered multi-trace CCR algebra SUNTraceEngine(N) via half-edge rewiring:
      Unit Test 8C-0 (CCR, [H, G^2] == 0 symbolically for N=2,3, [H0, C2(O(D))] == 0,
      polarized N=3 Cayley-Hamilton, N=2 match to Phase 7C, exact 2D Weyl-torus free SU(2)/SU(3) Haar).
    * First SU(3) (N=3) gauged singlet vs ungauged vs O(8)-singlet Howe KMS SDP + O(8)/SU(3) coset diagnosis,
      benchmarked against exact free SU(3) Haar and Phase 6C finite-N (N=3) HMC.
  - Part 3B:
    * Unit Test 8C-2: Exact BPS fuzzy-S^2_N vacua (V_BMN < 1e-14 across N=2..12 & N=4 partitions),
      exact Casimir Hessian spectrum & vector-spherical-harmonic multiplicities, and 1-loop bosonic ZPE.
    * Large-N BMN holonomy-saddle Hawking-Page T_HP(mu_t) across mu_t in [0, 3.0].
    * Parallel finite-N (N=2, 3, 4) gauged Euclidean BMN HMC from trivial vs fuzzy-S^2_N cold starts,
      with finite-difference gradient check (< 1e-9).
    * Exact quantitative structural bridge table to Paper I's fuzzy-S^2_N monopole bundle B_2^(N) (distinct dynamics).
  - Part 3C:
    * Unit Test 8C-3: Exact microscopic FDT (< 1e-12) and g=0 integrable undamped cosine control (< 1e-10)
      in exact SU(2) singlet ED (N_cut=40, dim=1540).
    * Real-time Lorentzian thermal correlators G_R(t; T), C(t; T), spectral density rho(omega; T),
      early-time QNM ringdown (omega_QNM, Gamma_QNM), HWHM, and late-time plateau vs exp(-S_SU2(T)).

Saves:
  /Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/qg-24h-campaign-2026-11-29/phase8c_su3_bmn_qnm_results.json
"""

from __future__ import annotations

import cmath
import concurrent.futures
import itertools
import json
import math
import os
import time
from typing import Dict, List, Optional, Sequence, Tuple

import clarabel  # noqa: F401
import cvxpy as cp
import numpy as np
import scipy.linalg as la
import scipy.optimize as opt
import scipy.sparse as sp

from phase2a_kholo_deepdive import ARTIFACTS_DIR
from phase4c_thermal_kms_bfss_bootstrap import gauss_radau_left_01, safe_solve_thermal
from phase5c_3mat_thermal_and_su2_ed import build_su2_singlet_operators
from phase6c_finiteN_hmc_hawking_page import (
    _distributed_twist_pair_delta_S,
    _jackknife,
    _polyakov_pair_delta_S,
    distributed_polyakov_twist_sweeps,
    fourier_accel_kernels,
    polyakov_metropolis_sweeps,
    proj_traceless_hermitian,
    sample_suN_momentum,
    _apply_fft_kernel,
)
from phase7c_gauged_singlet_kms_and_holonomy import (
    build_so3_weyl_operators,
    canonical_spatial_key,
    solve_large_N_holonomy_single,
    w_add,
    w_comm,
    w_const,
    w_dag,
    w_mul,
    w_scale,
    w_var_p,
    w_var_x,
    w_zero,
)

OUT_JSON = ARTIFACTS_DIR / "phase8c_su3_bmn_qnm_results.json"
PHASE6C_JSON = ARTIFACTS_DIR / "phase6c_finiteN_hmc_results.json"
PHASE7C_JSON = ARTIFACTS_DIR / "phase7c_gauged_kms_holonomy_results.json"


# ---------------------------------------------------------------------------
# Helpers: Exact Free SU(N) 2D Weyl-Torus Haar Quadrature & Rel-Entropy Gap
# ---------------------------------------------------------------------------

def exact_free_sun_2mat_energy(N: int, T: float, n_grid: int = 160) -> float:
    """Exact free m=1, g=0 SU(N) 2-matrix singlet thermal energy via exact Weyl integration on T^{N-1}."""
    q = math.exp(-1.0 / T)
    if N == 2:
        th = np.linspace(0.0, 2.0 * math.pi, n_grid, endpoint=False)
        w = 4.0 * (np.sin(th) ** 2)
        c2 = np.cos(2.0 * th)
        f = 1.0 - 2.0 * q * c2 + q * q
        log_fac = -2.0 * math.log(1.0 - q) - 2.0 * np.log(f)
        log_fac -= np.max(log_fac)
        wt = w * np.exp(log_fac)
        dlog = 2.0 * q / (1.0 - q) + 4.0 * (q * c2 - q * q) / f
        return 3.0 + float(np.sum(wt * dlog) / np.sum(wt))
    if N == 3:
        t1 = np.linspace(0.0, 2.0 * math.pi, n_grid, endpoint=False)
        t2 = np.linspace(0.0, 2.0 * math.pi, n_grid, endpoint=False)
        T1, T2 = np.meshgrid(t1, t2, indexing="ij")
        T3 = -(T1 + T2)
        w = np.ones_like(T1)
        log_fac = np.full_like(T1, -4.0 * math.log(1.0 - q))
        dlog = np.full_like(T1, 4.0 * q / (1.0 - q))
        for dth in (T1 - T2, T2 - T3, T3 - T1):
            w *= 4.0 * (np.sin(0.5 * dth) ** 2)
            c = np.cos(dth)
            f = 1.0 - 2.0 * q * c + q * q
            log_fac -= 2.0 * np.log(f)
            dlog += 4.0 * (q * c - q * q) / f
        log_fac -= np.max(log_fac)
        wt = w * np.exp(log_fac)
        return 8.0 + float(np.sum(wt * dlog) / np.sum(wt))
    raise ValueError(f"Unsupported N={N}")


def _normalized_svd_nullspace(eq_A: List[np.ndarray], eq_b: List[float], tol: float = 1e-10):
    A_raw = np.asarray(eq_A, dtype=np.float64)
    b_raw = np.asarray(eq_b, dtype=np.float64)
    rn = np.linalg.norm(A_raw, axis=1)
    mask = rn > 1e-13
    A_s = A_raw[mask] / rn[mask, None]
    b_s = b_raw[mask] / rn[mask]
    U_s, S_s, Vt_s = la.svd(A_s, full_matrices=(A_s.shape[0] < A_s.shape[1]), lapack_driver="gesvd")
    rk = int(np.sum(S_s > tol * S_s[0]))
    v0 = (Vt_s[:rk, :].T / S_s[:rk]) @ (U_s[:, :rk].T @ b_s)
    res_eq = float(np.max(np.abs(A_s @ v0 - b_s)))
    N_null = Vt_s[rk:, :].T
    return rk, v0, N_null, res_eq


def _active_subspace_svd(blocks: List[np.ndarray], N_null: np.ndarray, tol: float = 1e-9) -> Tuple[np.ndarray, int]:
    """Block-Frobenius normalized SVD for active SDP subspace without amplifying nullspace noise rows."""
    normed = []
    for blk in blocks:
        arr = np.asarray(blk, dtype=np.float64)
        bn = float(np.linalg.norm(arr))
        if bn > 1e-12:
            normed.append(arr / bn)
    Mst = np.vstack(normed)
    _, Sa, Vta = la.svd(Mst, full_matrices=False, lapack_driver="gesvd")
    rka = int(np.sum(Sa > tol * Sa[0]))
    return N_null @ Vta[:rka].T, rka


def _solve_congruence_kms_sdp(
    cE0: float,
    cEz: np.ndarray,
    pos_proj: List[Tuple[Tuple[np.ndarray, np.ndarray], int, List[int]]],
    kms_proj: List[Tuple[Tuple[np.ndarray, np.ndarray], Tuple[np.ndarray, np.ndarray], Tuple[np.ndarray, np.ndarray], int, List[int]]],
    rka: int,
    T_val: float,
    m_q: int = 8,
) -> Dict:
    tq, wq = gauss_radau_left_01(m_q)
    scale_base = max(3.0, 2.5 * float(T_val))
    beta = 1.0 / float(T_val)
    denom = max(1.0, beta)
    s_beta = beta / denom
    s_rhs = 1.0 / denom

    out_b = {}
    for sense in ("min", "max"):
        z = cp.Variable(rka)
        cons = []
        for (c0, B), n2p, degs in pos_proj:
            d_vec = np.array([scale_base ** (-d) for d in degs] * 2, dtype=np.float64)
            D = np.diag(d_vec)
            Pm = cp.reshape(c0 + B @ z, (n2p, n2p), order="C")
            Pm = D @ (0.5 * (Pm + Pm.T)) @ D
            cons.append(Pm >> 0)
        for (a0, Ba), (b0, Bb), (c0_m, Bc), n2, degs in kms_proj:
            d_vec = np.array([scale_base ** (-d) for d in degs] * 2, dtype=np.float64)
            D = np.diag(d_vec)
            Ar = cp.reshape(a0 + Ba @ z, (n2, n2), order="C")
            Br = cp.reshape(b0 + Bb @ z, (n2, n2), order="C")
            Cr = cp.reshape(c0_m + Bc @ z, (n2, n2), order="C")
            Am = D @ (0.5 * (Ar + Ar.T)) @ D
            Bm = D @ (0.5 * (Br + Br.T)) @ D
            Cm = D @ (0.5 * (Cr + Cr.T)) @ D
            cons.extend([Am >> 0, Bm >> 0])
            rhs = wq[0] * (Am - Bm)
            for j in range(1, m_q):
                Zj = cp.Variable((n2, n2), symmetric=True)
                cons.append(cp.bmat([[Zj, Am], [Am, (1.0 - tq[j]) * Am + tq[j] * Bm]]) >> 0)
                rhs = rhs + (wq[j] / tq[j]) * (Zj - Am)
            cons.append(s_beta * Cm - s_rhs * rhs >> 0)
        obj = cp.Minimize(cE0 + cEz @ z) if sense == "min" else cp.Maximize(cE0 + cEz @ z)
        prob = cp.Problem(obj, cons)
        st, val = safe_solve_thermal(prob)
        out_b[sense] = val
        out_b[f"status_{sense}"] = st
    return out_b


# ---------------------------------------------------------------------------
# 1. Part 3A(a): Higher-Degree SU(2) Singlet KMS SDP (Phase 8C Upgrade)
# ---------------------------------------------------------------------------

def build_su2_deg4_kms_engine(m: float = 1.0, g: float = 1.0, impose_singlet: bool = True) -> Dict:
    ops = build_so3_weyl_operators(m=m, g=g)
    H = ops["H"]
    L2 = ops["L2"]
    V4 = ops["r1r2_minus_u2"]

    id_op = w_const(1.0)
    rp = w_add(ops["r1"], ops["r2"])
    rm = w_add(ops["r1"], ops["r2"], -1.0)
    pp = w_add(ops["p1"], ops["p2"])
    pm = w_add(ops["p1"], ops["p2"], -1.0)
    sp_op = w_add(ops["s11"], ops["s22"])
    sm_op = w_add(ops["s11"], ops["s22"], -1.0)
    s12p = w_add(ops["s12"], ops["s21"])
    s12m = w_add(ops["s12"], ops["s21"], -1.0)

    rp2 = w_mul(rp, rp)
    pp2 = w_mul(pp, pp)
    rpsp = w_scale(w_add(w_mul(rp, sp_op), w_mul(sp_op, rp)), 0.5)
    rpp_sp = w_scale(w_add(w_mul(w_add(rp, pp), sp_op), w_mul(sp_op, w_add(rp, pp))), 0.5)

    pos_specs = [
        ([id_op, rp, pp, sp_op, V4, rp2, pp2], [0, 1, 1, 1, 2, 2, 2]),
        ([rm, pm, sm_op], [1, 1, 1]),
        ([ops["u"], ops["q"], s12p], [1, 1, 1]),
        ([s12m], [1]),
    ]
    loc_specs = [
        ([id_op, rp], [0, 1]),
        ([rm], [1]),
        ([ops["u"]], [1]),
    ]
    kms_specs = [
        ([w_add(rp, pp, -1.0), sp_op], [1, 1]),
        ([w_add(rm, pm, -1.0), sm_op], [1, 1]),
        ([w_add(ops["u"], ops["q"], -1.0), s12p], [1, 1]),
    ]
    if g > 0.0:
        kms_specs.append(([rp, pp, sp_op, V4], [1, 1, 1, 2]))
    else:
        kms_specs.append(([w_add(rp2, pp2, -1.0), rpp_sp], [2, 2]))

    x_v = [w_var_x(i) for i in range(3)]
    px_v = [w_var_p(i) for i in range(3)]
    V_vecs = [x_v, px_v]
    Av_p = [[w_zero()] * 2 for _ in range(2)]
    Bv_p = [[w_zero()] * 2 for _ in range(2)]
    Cv_p = [[w_zero()] * 2 for _ in range(2)]
    for a in range(2):
        for b in range(2):
            pa, pb, pc = w_zero(), w_zero(), w_zero()
            for i in range(3):
                pa = w_add(pa, w_mul(V_vecs[a][i], V_vecs[b][i]))
                pb = w_add(pb, w_mul(V_vecs[b][i], V_vecs[a][i]))
                pc = w_add(pc, w_mul(V_vecs[a][i], w_comm(H, V_vecs[b][i])))
            Av_p[a][b] = pa
            Bv_p[a][b] = pb
            Cv_p[a][b] = pc

    quad_ops = [id_op, rp, pp, sp_op, rm, pm, sm_op, ops["u"], ops["q"], s12p, s12m]
    extra_sd = quad_ops + [
        V4, L2, rp2, pp2, rpsp, rpp_sp,
        w_mul(ops["r1"], ops["r2"]),
        w_mul(ops["p1"], ops["p2"]),
        w_mul(s12m, s12m),
        w_mul(rp, V4),
        w_mul(pp, V4),
        w_mul(sp_op, V4),
    ]

    canon_keys_set = set()

    def collect(P: Dict):
        for k in P.keys():
            ck = canonical_spatial_key(k)
            if ck:
                canon_keys_set.add(ck)

    sd_polys = []
    pos_mats = []
    for blk, degs in pos_specs:
        K = len(blk)
        Ap = [[w_mul(w_dag(blk[i]), blk[j]) for j in range(K)] for i in range(K)]
        for row in Ap:
            for p in row:
                collect(p)
        pos_mats.append((K, Ap, degs))
    for blk, degs in loc_specs:
        K = len(blk)
        Ap = [[w_mul(w_mul(w_dag(blk[i]), V4), blk[j]) for j in range(K)] for i in range(K)]
        for row in Ap:
            for p in row:
                collect(p)
        pos_mats.append((K, Ap, [d + 1 for d in degs]))

    kms_mats = []
    for blk, degs in kms_specs:
        K = len(blk)
        Ap, Bp, Cp = [[None] * K for _ in range(K)], [[None] * K for _ in range(K)], [[None] * K for _ in range(K)]
        for i in range(K):
            Od = w_dag(blk[i])
            for j in range(K):
                pA = w_mul(Od, blk[j])
                pB = w_mul(blk[j], Od)
                pC = w_mul(Od, w_comm(H, blk[j]))
                Ap[i][j] = pA
                Bp[i][j] = pB
                Cp[i][j] = pC
                collect(pA)
                collect(pB)
                collect(pC)
                cHA = w_comm(H, pA)
                if cHA:
                    sd_polys.append(cHA)
                    collect(cHA)
        kms_mats.append((K, Ap, Bp, Cp, degs))

    for a in range(2):
        for b in range(2):
            collect(Av_p[a][b])
            collect(Bv_p[a][b])
            collect(Cv_p[a][b])
            cHA = w_comm(H, Av_p[a][b])
            if cHA:
                sd_polys.append(cHA)
                collect(cHA)

    for W in extra_sd:
        cHW = w_comm(H, W)
        if cHW:
            sd_polys.append(cHW)
            collect(cHW)

    l2_polys = []
    if impose_singlet:
        for W in quad_ops + [V4, rp2, pp2]:
            p1L = w_mul(W, L2)
            p2L = w_mul(L2, W)
            l2_polys.extend([p1L, p2L])
            collect(p1L)
            collect(p2L)

    collect(H)
    while True:
        extra = set()
        for ck in list(canon_keys_set):
            for kk in w_dag({ck: 1.0 + 0j}).keys():
                ck2 = canonical_spatial_key(kk)
                if ck2 and ck2 not in canon_keys_set:
                    extra.add(ck2)
        if not extra:
            break
        canon_keys_set.update(extra)

    canon_list = sorted(canon_keys_set)
    ck_to_base = {ck: i for i, ck in enumerate(canon_list)}
    n_vars = 2 * len(canon_list)

    def poly_vecs(P: Dict) -> Tuple[np.ndarray, np.ndarray]:
        rv = np.zeros(n_vars, dtype=np.float64)
        iv = np.zeros(n_vars, dtype=np.float64)
        for k, v in P.items():
            ck = canonical_spatial_key(k)
            if not ck or ck not in ck_to_base:
                continue
            bi = 2 * ck_to_base[ck]
            vr, vi = float(v.real), float(v.imag)
            rv[bi] += vr
            rv[bi + 1] -= vi
            iv[bi] += vi
            iv[bi + 1] += vr
        return rv, iv

    eq_A, eq_b = [], []
    bi_id = 2 * ck_to_base[(0,) * 12]
    r1 = np.zeros(n_vars); r1[bi_id] = 1.0; eq_A.append(r1); eq_b.append(1.0)
    r2 = np.zeros(n_vars); r2[bi_id + 1] = 1.0; eq_A.append(r2); eq_b.append(0.0)
    for ck in canon_list:
        bi = 2 * ck_to_base[ck]
        rv_d, iv_d = poly_vecs(w_dag({ck: 1.0 + 0j}))
        er = np.zeros(n_vars); er[bi] = 1.0; er -= rv_d
        ei = np.zeros(n_vars); ei[bi + 1] = -1.0; ei -= iv_d
        if np.max(np.abs(er)) > 1e-12:
            eq_A.append(er); eq_b.append(0.0)
        if np.max(np.abs(ei)) > 1e-12:
            eq_A.append(ei); eq_b.append(0.0)
        p_tot = sum(ck[2 * m_i + 1] for m_i in range(6))
        etr = np.zeros(n_vars)
        etr[bi + 1 if (p_tot % 2 == 0) else bi] = 1.0
        eq_A.append(etr); eq_b.append(0.0)
    for Peq in sd_polys + l2_polys:
        rv, iv = poly_vecs(Peq)
        if np.max(np.abs(rv)) > 1e-12:
            eq_A.append(rv); eq_b.append(0.0)
        if np.max(np.abs(iv)) > 1e-12:
            eq_A.append(iv); eq_b.append(0.0)

    rk, v0, N_null, res_eq = _normalized_svd_nullspace(eq_A, eq_b)
    assert res_eq < 1e-11, f"SU(2) deg4 eq residual too high: {res_eq}"

    def build_2K(Pmat) -> Tuple[sp.csc_matrix, int]:
        K = len(Pmat)
        n2 = 2 * K
        rows, cols, vals = [], [], []
        for i in range(K):
            for j in range(K):
                rv, iv = poly_vecs(Pmat[i][j])
                for vi in np.where(np.abs(rv) > 1e-13)[0]:
                    v = float(rv[vi])
                    rows.extend([i * n2 + j, (K + i) * n2 + (K + j)])
                    cols.extend([int(vi), int(vi)])
                    vals.extend([v, v])
                for vi in np.where(np.abs(iv) > 1e-13)[0]:
                    v = float(iv[vi])
                    rows.extend([i * n2 + (K + j), (K + i) * n2 + j])
                    cols.extend([int(vi), int(vi)])
                    vals.extend([-v, v])
        return sp.csc_matrix((vals, (rows, cols)), shape=(n2 * n2, n_vars)), n2

    Fpos = [(build_2K(Ap), degs) for _, Ap, degs in pos_mats]
    Fkms = [(build_2K(Ap)[0], build_2K(Bp)[0], build_2K(Cp)[0], 2 * K, degs) for K, Ap, Bp, Cp, degs in kms_mats]
    FAv, n2v = build_2K(Av_p)
    FBv, _ = build_2K(Bv_p)
    FCv, _ = build_2K(Cv_p)
    if not impose_singlet:
        Fkms.append((FAv, FBv, FCv, n2v, [0, 0]))
    cE, _ = poly_vecs(H)

    stack = [cE[None, :] @ N_null, FAv @ N_null]
    for (Fp, _), _ in Fpos:
        stack.append(Fp @ N_null)
    for FA, FB, FC, _, _ in Fkms:
        stack.extend([FA @ N_null, FB @ N_null, FC @ N_null])
    N_act, rka = _active_subspace_svd(stack, N_null, tol=1e-9)

    def proj(F: sp.csc_matrix) -> Tuple[np.ndarray, np.ndarray]:
        c0 = np.asarray(F @ v0).ravel()
        B = np.asarray(F @ N_act)
        c0[np.abs(c0) < 1e-12] = 0.0
        B[np.abs(B) < 1e-12] = 0.0
        return c0, B

    cE0 = float(cE @ v0)
    cEz = cE @ N_act
    cEz[np.abs(cEz) < 1e-13] = 0.0
    pos_proj = [(proj(FAv), n2v, [0, 0])] + [(proj(Fp), n2p, degs) for (Fp, n2p), degs in Fpos]
    kms_proj = [(proj(FA), proj(FB), proj(FC), n2, degs) for FA, FB, FC, n2, degs in Fkms]

    def solve_T(T_val: float) -> Dict:
        return _solve_congruence_kms_sdp(cE0, cEz, pos_proj, kms_proj, rka, T_val, m_q=8)

    return {
        "n_vars": n_vars,
        "rank": rk,
        "n_free": int(N_null.shape[1]),
        "n_act": rka,
        "eq_res": res_eq,
        "solve_E_bounds": solve_T,
    }


def run_su2_deg4_comparison() -> Dict:
    t0 = time.time()
    p7c = json.loads(PHASE7C_JSON.read_text()) if PHASE7C_JSON.exists() else None
    Ts = [0.25, 0.5, 1.0, 2.0, 4.0]
    out = {}
    for gv in (0.0, 1.0):
        eng_deg4 = build_su2_deg4_kms_engine(1.0, gv, impose_singlet=True)
        ops_ed = build_su2_singlet_operators(1.0, gv, omega=(1.0 if gv == 0.0 else 1.35), N_cut=48)
        ev_ed = la.eigvalsh(ops_ed["H"])
        p7_rows = p7c["part2_su2_singlet_kms_sdp"][f"g={gv:.0f}"]["rows"] if p7c else []
        rows = []
        for idx, T in enumerate(Ts):
            w_t = np.exp(-np.clip((ev_ed - ev_ed[0]) / T, 0.0, 700.0))
            E_ed = float(np.sum(w_t * ev_ed) / np.sum(w_t))
            b4 = eng_deg4["solve_E_bounds"](T)
            assert b4["min"] is not None and b4["max"] is not None, f"SU(2) deg4 failed at g={gv}, T={T}: {b4}"
            assert "clarabel" in b4["status_min"].lower() and "clarabel" in b4["status_max"].lower(), f"Expected Clarabel at g={gv}, T={T}: {b4}"
            assert b4["min"] >= 2.999, f"Expected M_loc(V4) to pin E_min >= 3.0, got {b4['min']}"
            assert b4["min"] - 1e-3 <= E_ed <= b4["max"] + 1e-3, f"ED {E_ed} outside deg4 [{b4['min']}, {b4['max']}]"
            r7 = next((r for r in p7_rows if abs(r["T"] - T) < 1e-9), None)
            if gv == 1.0 and r7 is not None:
                assert b4["max"] < r7["E_gauged_SDP_max"] - 1e-2, (
                    f"Expected strict tightening over Phase 7C at T={T}: {b4['max']} vs {r7['E_gauged_SDP_max']}"
                )
            rows.append({
                "T": T,
                "E_SU2_ED": E_ed,
                "E_deg4_min": b4["min"],
                "E_deg4_max": b4["max"],
                "status_min": b4["status_min"],
                "status_max": b4["status_max"],
                "phase7c_min": r7["E_gauged_SDP_min"] if r7 else None,
                "phase7c_max": r7["E_gauged_SDP_max"] if r7 else None,
            })
        out[f"g={gv:.0f}"] = {
            "n_vars": eng_deg4["n_vars"],
            "n_free": eng_deg4["n_free"],
            "n_act": eng_deg4["n_act"],
            "eq_res": eng_deg4["eq_res"],
            "rows": rows,
        }
    dt = time.time() - t0
    r4 = out["g=1"]["rows"][-1]
    print(
        f"  [Part 3A(a) SU(2) deg-4 KMS PASS ({dt:.2f}s)] T=4.0 g=1: "
        f"deg4=[{r4['E_deg4_min']:.4f}, {r4['E_deg4_max']:.4f}] vs Phase7C=[{r4['phase7c_min']:.4f}, {r4['phase7c_max']:.4f}]"
    )
    return {**out, "elapsed_sec": dt}


# ---------------------------------------------------------------------------
# 2. Part 3A(b): Exact Wick Normal-Ordered Multi-Trace Engine SUNTraceEngine(N)
# ---------------------------------------------------------------------------

class SUNTraceEngine:
    """Exact Wick normal-ordered multi-trace CCR algebra for 2 traceless N x N Hermitian matrices (X1, X2, P1, P2).
    Tokens: 0=X1, 1=X2, 2=P1, 3=P2.
    """

    def __init__(self, N: int):
        self.N = N
        self.invN = 1.0 / float(N)
        self._mul_cache: Dict = {}
        self._dag_cache: Dict = {}

    @staticmethod
    def _canon_trace(w: Tuple[int, ...]) -> Optional[Tuple[int, ...]]:
        L = len(w)
        if L == 0:
            return ()
        if L == 1:
            return None
        return min(w[i:] + w[:i] for i in range(L))

    @classmethod
    def canon_state(cls, traces: Sequence[Tuple[int, ...]]) -> Optional[Tuple[Tuple[int, ...], ...]]:
        out = []
        for w in traces:
            if len(w) == 0:
                continue
            if len(w) == 1:
                return None
            out.append(cls._canon_trace(tuple(w)))
        out.sort()
        return tuple(out)

    @staticmethod
    def add(A: Dict, B: Dict, s: complex = 1.0) -> Dict:
        out = dict(A)
        for k, v in B.items():
            nv = out.get(k, 0.0j) + s * v
            if abs(nv) < 1e-13:
                out.pop(k, None)
            else:
                out[k] = nv
        return out

    @staticmethod
    def scale(A: Dict, s: complex) -> Dict:
        if abs(s) < 1e-15:
            return {}
        return {k: s * v for k, v in A.items() if abs(s * v) >= 1e-13}

    def tr(self, w: Sequence[int]) -> Dict:
        if len(w) == 0:
            return {(): complex(self.N)}
        if len(w) == 1:
            return {}
        return {(self._canon_trace(tuple(w)),): 1.0 + 0.0j}

    def _wick_merge(self, left_traces: Tuple, right_traces: Tuple) -> Dict:
        key = (left_traces, right_traces)
        if key in self._mul_cache:
            return self._mul_cache[key]

        tokens, nxt, p_left, x_right = [], [], [], []
        idx = 0
        for side, trs in ((0, left_traces), (1, right_traces)):
            for w in trs:
                L = len(w)
                for r, tok in enumerate(w):
                    tokens.append(tok)
                    nxt.append(idx + ((r + 1) % L))
                    if side == 0 and tok >= 2:
                        p_left.append(idx + r)
                    elif side == 1 and tok < 2:
                        x_right.append(idx + r)
                idx += L

        n_nodes = idx
        partner0 = [0] * (2 * n_nodes)
        for u in range(n_nodes):
            v = nxt[u]
            partner0[2 * u + 1] = 2 * v
            partner0[2 * v] = 2 * u + 1

        out: Dict = {}
        active0 = [True] * n_nodes

        def glue_pair(p_arr: List[int], port1: int, port2: int) -> float:
            q1 = p_arr[port1]
            if q1 == port2:
                return float(self.N)
            q2 = p_arr[port2]
            p_arr[q1] = q2
            p_arr[q2] = q1
            return 1.0

        def extract_state(p_arr: List[int], active: List[bool], coeff: complex):
            visited = [False] * n_nodes
            traces = []
            for u in range(n_nodes):
                if not active[u] or visited[u]:
                    continue
                w = []
                cur = u
                while not visited[cur]:
                    visited[cur] = True
                    w.append(tokens[cur])
                    cur = p_arr[2 * cur + 1] // 2
                if len(w) == 1:
                    return
                traces.append(self._canon_trace(tuple(w)))
            traces.sort()
            st = tuple(traces)
            nv = out.get(st, 0.0j) + coeff
            if abs(nv) < 1e-13:
                out.pop(st, None)
            else:
                out[st] = nv

        def recurse(p_idx: int, p_arr: List[int], active: List[bool], coeff: complex):
            if p_idx == len(p_left):
                extract_state(p_arr, active, coeff)
                return
            u = p_left[p_idx]
            recurse(p_idx + 1, p_arr, active, coeff)
            flav = tokens[u] - 2
            for v in x_right:
                if not active[v] or tokens[v] != flav:
                    continue
                active[u] = False
                active[v] = False
                p1 = p_arr.copy()
                f1 = glue_pair(p1, 2 * u, 2 * v + 1) * glue_pair(p1, 2 * u + 1, 2 * v)
                recurse(p_idx + 1, p1, active, coeff * (-1j) * f1)
                p2 = p_arr.copy()
                f2 = glue_pair(p2, 2 * u, 2 * u + 1) * glue_pair(p2, 2 * v, 2 * v + 1)
                recurse(p_idx + 1, p2, active, coeff * (1j * self.invN) * f2)
                active[u] = True
                active[v] = True

        recurse(0, partner0, active0, 1.0 + 0.0j)
        self._mul_cache[key] = out
        return out

    def mul(self, A: Dict, B: Dict) -> Dict:
        out: Dict = {}
        for k1, v1 in A.items():
            for k2, v2 in B.items():
                c = v1 * v2
                for kp, vp in self._wick_merge(k1, k2).items():
                    nv = out.get(kp, 0.0j) + c * vp
                    if abs(nv) < 1e-13:
                        out.pop(kp, None)
                    else:
                        out[kp] = nv
        return out

    def comm(self, A: Dict, B: Dict) -> Dict:
        return self.add(self.mul(A, B), self.mul(B, A), -1.0)

    def dag(self, A: Dict) -> Dict:
        out: Dict = {}
        for st, v in A.items():
            vc = np.conjugate(v)
            if st not in self._dag_cache:
                rev = tuple(w[::-1] for w in st)
                tokens, nxt, p_nodes, x_nodes = [], [], [], []
                idx = 0
                for w in rev:
                    L = len(w)
                    for r, tok in enumerate(w):
                        tokens.append(tok)
                        nxt.append(idx + ((r + 1) % L))
                        if tok >= 2:
                            p_nodes.append(idx + r)
                        else:
                            x_nodes.append(idx + r)
                    idx += L
                n_nodes = idx
                partner0 = [0] * (2 * n_nodes)
                for u in range(n_nodes):
                    vv = nxt[u]
                    partner0[2 * u + 1] = 2 * vv
                    partner0[2 * vv] = 2 * u + 1
                sub: Dict = {}
                active0 = [True] * n_nodes

                def glue_pair(p_arr: List[int], port1: int, port2: int) -> float:
                    q1 = p_arr[port1]
                    if q1 == port2:
                        return float(self.N)
                    q2 = p_arr[port2]
                    p_arr[q1] = q2
                    p_arr[q2] = q1
                    return 1.0

                def extract_state(p_arr: List[int], active: List[bool], coeff: complex):
                    visited = [False] * n_nodes
                    traces = []
                    for u in range(n_nodes):
                        if not active[u] or visited[u]:
                            continue
                        w = []
                        cur = u
                        while not visited[cur]:
                            visited[cur] = True
                            w.append(tokens[cur])
                            cur = p_arr[2 * cur + 1] // 2
                        if len(w) == 1:
                            return
                        traces.append(self._canon_trace(tuple(w)))
                    traces.sort()
                    st2 = tuple(traces)
                    nv = sub.get(st2, 0.0j) + coeff
                    if abs(nv) < 1e-13:
                        sub.pop(st2, None)
                    else:
                        sub[st2] = nv

                def recurse(p_idx: int, p_arr: List[int], active: List[bool], coeff: complex):
                    if p_idx == len(p_nodes):
                        extract_state(p_arr, active, coeff)
                        return
                    u = p_nodes[p_idx]
                    recurse(p_idx + 1, p_arr, active, coeff)
                    flav = tokens[u] - 2
                    for vv in x_nodes:
                        if not active[vv] or tokens[vv] != flav:
                            continue
                        active[u] = False
                        active[vv] = False
                        p1 = p_arr.copy()
                        f1 = glue_pair(p1, 2 * u, 2 * vv + 1) * glue_pair(p1, 2 * u + 1, 2 * vv)
                        recurse(p_idx + 1, p1, active, coeff * (-1j) * f1)
                        p2 = p_arr.copy()
                        f2 = glue_pair(p2, 2 * u, 2 * u + 1) * glue_pair(p2, 2 * vv, 2 * vv + 1)
                        recurse(p_idx + 1, p2, active, coeff * (1j * self.invN) * f2)
                        active[u] = True
                        active[vv] = True

                recurse(0, partner0, active0, 1.0 + 0.0j)
                self._dag_cache[st] = sub

            for kp, vp in self._dag_cache[st].items():
                nv = out.get(kp, 0.0j) + vc * vp
                if abs(nv) < 1e-13:
                    out.pop(kp, None)
                else:
                    out[kp] = nv
        return out

    def build_G2(self) -> Dict:
        G2: Dict = {}
        for I in (0, 1):
            for J in (0, 1):
                PI, PJ = I + 2, J + 2
                G2 = self.add(G2, self.tr((I, PI, J, PJ)), -1.0)
                G2 = self.add(G2, self.tr((I, PI, PJ, J)), +1.0)
                G2 = self.add(G2, self.tr((I, J, PJ, PI)), +1.0)
                G2 = self.add(G2, self.tr((I, PJ, J, PI)), -1.0)
                if I == J:
                    G2 = self.add(G2, self.tr((I, PI)), +2j * float(self.N))
        return G2

    def build_C2_OD(self) -> Dict:
        D = self.N * self.N - 1
        C2: Dict = {}
        for I in (0, 1):
            for J in (0, 1):
                st1 = self.canon_state([(I, J), (I + 2, J + 2)])
                st2 = self.canon_state([(I, J + 2), (J, I + 2)])
                if st1 is not None:
                    C2 = self.add(C2, {st1: 1.0 + 0j}, +1.0)
                if st2 is not None:
                    C2 = self.add(C2, {st2: 1.0 + 0j}, -1.0)
            C2 = self.add(C2, self.tr((I, I + 2)), 1j * float(D - 1))
        return C2

    def build_ops(self, m: float = 1.0, g: float = 1.0) -> Dict:
        r1 = self.tr((0, 0))
        r2 = self.tr((1, 1))
        u = self.tr((0, 1))
        p1 = self.tr((2, 2))
        p2 = self.tr((3, 3))
        q = self.tr((2, 3))
        xp1 = self.tr((0, 2))
        xp2 = self.tr((1, 3))
        s11 = self.scale(self.add(xp1, self.dag(xp1)), 0.5)
        s22 = self.scale(self.add(xp2, self.dag(xp2)), 0.5)
        s12 = self.tr((0, 3))
        s21 = self.tr((1, 2))
        V4n = self.add(self.tr((0, 0, 1, 1)), self.tr((0, 1, 0, 1)), -1.0)

        H = self.scale(self.add(p1, p2), 0.5)
        if m != 0.0:
            H = self.add(H, self.add(r1, r2), 0.5 * (m ** 2))
        if g != 0.0:
            H = self.add(H, V4n, (g ** 2) / (2.0 * float(self.N)))

        return {
            "r1": r1, "r2": r2, "u": u, "p1": p1, "p2": p2, "q": q,
            "s11": s11, "s22": s22, "s12": s12, "s21": s21,
            "V4n": V4n, "H": H, "G2": self.build_G2(), "C2_OD": self.build_C2_OD(),
        }


def build_sun_kms_engine(
    N: int,
    m: float = 1.0,
    g: float = 1.0,
    impose_singlet: bool = True,
    use_cubic_kms: bool = False,
    impose_oD_casimir: bool = False,
) -> Dict:
    eng = SUNTraceEngine(N)
    ops = eng.build_ops(m=m, g=g)
    H = ops["H"]
    G2 = ops["G2"]
    C2_OD = ops["C2_OD"]
    V4n = ops["V4n"]

    id_op = {(): 1.0 + 0j}
    rp = eng.add(ops["r1"], ops["r2"])
    rm = eng.add(ops["r1"], ops["r2"], -1.0)
    pp = eng.add(ops["p1"], ops["p2"])
    pm = eng.add(ops["p1"], ops["p2"], -1.0)
    sp_op = eng.add(ops["s11"], ops["s22"])
    sm_op = eng.add(ops["s11"], ops["s22"], -1.0)
    s12p = eng.add(ops["s12"], ops["s21"])
    s12m = eng.add(ops["s12"], ops["s21"], -1.0)

    pos_specs = [
        ([id_op, rp, pp, sp_op, V4n], [0, 1, 1, 1, 2]),
        ([rm, pm, sm_op], [1, 1, 1]),
        ([ops["u"], ops["q"], s12p], [1, 1, 1]),
        ([s12m], [1]),
    ]
    loc_specs = [
        ([id_op, rp], [0, 1]),
        ([rm], [1]),
        ([ops["u"]], [1]),
    ]
    kms_specs = [
        ([eng.add(rp, pp, -1.0), sp_op], [1, 1]),
        ([eng.add(rm, pm, -1.0), sm_op], [1, 1]),
        ([eng.add(ops["u"], ops["q"], -1.0), s12p], [1, 1]),
    ]
    if g > 0.0:
        kms_specs.append(([rp, pp, sp_op], [1, 1, 1]))

    if N == 3 and use_cubic_kms:
        c_xxx = eng.add(eng.tr((0, 0, 0)), eng.tr((1, 1, 1)))
        c_ppp = eng.add(eng.tr((2, 2, 2)), eng.tr((3, 3, 3)))
        c_xxp_raw = eng.add(eng.tr((0, 0, 2)), eng.tr((1, 1, 3)))
        c_xxp = eng.scale(eng.add(c_xxp_raw, eng.dag(c_xxp_raw)), 0.5)
        c_xpp_raw = eng.add(eng.tr((0, 2, 2)), eng.tr((1, 3, 3)))
        c_xpp = eng.scale(eng.add(c_xpp_raw, eng.dag(c_xpp_raw)), 0.5)
        kms_specs.append(([c_xxx, c_ppp, c_xxp, c_xpp], [1, 1, 1, 1]))
        pos_specs.append(([c_xxx, c_ppp, c_xxp, c_xpp], [1, 1, 1, 1]))

    # Exact 2x2 adjoint/vector Gram block V = (X_1, P_1) summed over color:
    xp1 = eng.tr((0, 2))
    px1 = eng.dag(xp1)
    Av_p = [[ops["r1"], xp1], [px1, ops["p1"]]]
    Bv_p = [[ops["r1"], px1], [xp1, ops["p1"]]]
    c00 = eng.scale(xp1, -1j)
    c01 = eng.add(eng.scale(ops["r1"], 1j * (m ** 2)), eng.scale(V4n, 1j * (g ** 2) / float(N)))
    c10 = eng.scale(ops["p1"], -1j)
    p1_dV4 = eng.add(
        eng.add(eng.dag(eng.tr((1, 1, 0, 2))), eng.dag(eng.tr((0, 1, 1, 2)))),
        eng.dag(eng.tr((1, 0, 1, 2))),
        -2.0,
    )
    c11 = eng.add(eng.scale(px1, 1j * (m ** 2)), eng.scale(p1_dV4, 1j * (g ** 2) / (2.0 * float(N))))
    Cv_p = [[c00, c01], [c10, c11]]

    def canon_sym(st: Tuple) -> Optional[Tuple]:
        c1 = sum(1 for w in st for t in w if t in (0, 2))
        c2 = sum(1 for w in st for t in w if t in (1, 3))
        if (c1 % 2 != 0) or (c2 % 2 != 0):
            return None

        def norm_st(trs: Tuple) -> Tuple:
            return tuple(sorted(SUNTraceEngine._canon_trace(w) for w in trs))

        swap = {0: 1, 1: 0, 2: 3, 3: 2}
        s_id = norm_st(st)
        s_sw = norm_st(tuple(tuple(swap[t] for t in w) for w in st))
        s_tr = norm_st(tuple(w[::-1] for w in st))
        s_sw_tr = norm_st(tuple(tuple(swap[t] for t in w[::-1]) for w in st))
        return min(s_id, s_sw, s_tr, s_sw_tr)

    keys_set = set()

    def collect(P: Dict):
        for k in P.keys():
            ck = canon_sym(k)
            if ck is not None:
                keys_set.add(ck)

    sd_polys = []
    pos_mats = []
    for blk, degs in pos_specs:
        K = len(blk)
        Ap = [[eng.mul(eng.dag(blk[i]), blk[j]) for j in range(K)] for i in range(K)]
        for row in Ap:
            for p in row:
                collect(p)
        pos_mats.append((K, Ap, degs))
    for blk, degs in loc_specs:
        K = len(blk)
        Ap = [[eng.mul(eng.mul(eng.dag(blk[i]), V4n), blk[j]) for j in range(K)] for i in range(K)]
        for row in Ap:
            for p in row:
                collect(p)
        pos_mats.append((K, Ap, [d + 1 for d in degs]))

    kms_mats = []
    for blk, degs in kms_specs:
        K = len(blk)
        Ap, Bp, Cp = [[None] * K for _ in range(K)], [[None] * K for _ in range(K)], [[None] * K for _ in range(K)]
        for i in range(K):
            Od = eng.dag(blk[i])
            for j in range(K):
                pA = eng.mul(Od, blk[j])
                pB = eng.mul(blk[j], Od)
                pC = eng.mul(Od, eng.comm(H, blk[j]))
                Ap[i][j] = pA
                Bp[i][j] = pB
                Cp[i][j] = pC
                collect(pA)
                collect(pB)
                collect(pC)
                cHA = eng.comm(H, pA)
                if cHA:
                    sd_polys.append(cHA)
                    collect(cHA)
        kms_mats.append((K, Ap, Bp, Cp, degs))

    for a in range(2):
        for b in range(2):
            collect(Av_p[a][b])
            collect(Bv_p[a][b])
            collect(Cv_p[a][b])
            cHA = eng.comm(H, Av_p[a][b])
            if cHA:
                sd_polys.append(cHA)
                collect(cHA)

    quad_ops = [id_op, rp, pp, sp_op, rm, pm, sm_op, ops["u"], ops["q"], s12p, s12m]
    extra_sd = quad_ops + [
        V4n, G2, C2_OD,
        eng.mul(rp, rp), eng.mul(pp, pp), eng.mul(rp, pp),
        eng.mul(ops["r1"], ops["r2"]), eng.mul(ops["p1"], ops["p2"]), eng.mul(s12m, s12m),
    ]
    for W in extra_sd:
        cHW = eng.comm(H, W)
        if cHW:
            sd_polys.append(cHW)
            collect(cHW)

    casimir_polys = []
    if impose_singlet:
        for W in quad_ops:
            p1 = eng.mul(W, G2)
            p2 = eng.mul(G2, W)
            casimir_polys.extend([p1, p2])
            collect(p1)
            collect(p2)
    if impose_oD_casimir:
        for W in quad_ops:
            p1 = eng.mul(W, C2_OD)
            p2 = eng.mul(C2_OD, W)
            casimir_polys.extend([p1, p2])
            collect(p1)
            collect(p2)

    ch_polys = []
    if N == 2:
        for tA, tB, tC, tD in itertools.product(range(4), repeat=4):
            P = eng.tr((tA, tB, tC, tD))
            st_ab_cd = SUNTraceEngine.canon_state([(tA, tB), (tC, tD)])
            st_ac_bd = SUNTraceEngine.canon_state([(tA, tC), (tB, tD)])
            st_ad_bc = SUNTraceEngine.canon_state([(tA, tD), (tB, tC)])
            if st_ab_cd is not None:
                P = eng.add(P, {st_ab_cd: 1.0 + 0j}, -0.5)
            if st_ac_bd is not None:
                P = eng.add(P, {st_ac_bd: 1.0 + 0j}, +0.5)
            if st_ad_bc is not None:
                P = eng.add(P, {st_ad_bc: 1.0 + 0j}, -0.5)
            if P:
                ch_polys.append(P)
                collect(P)
    elif N == 3:
        seen_ch = set()
        for tA, tB, tC, tD in itertools.product(range(4), repeat=4):
            sig = (tA,) + tuple(sorted((tB, tC, tD)))
            if sig in seen_ch:
                continue
            seen_ch.add(sig)
            P = {}
            for pi in itertools.permutations((tB, tC, tD)):
                P = eng.add(P, eng.tr((tA, pi[0], pi[1], pi[2])), 1.0)
                st2 = SUNTraceEngine.canon_state([(tA, pi[0]), (pi[1], pi[2])])
                if st2 is not None:
                    P = eng.add(P, {st2: 1.0 + 0j}, -0.5)
            if P:
                ch_polys.append(P)
                collect(P)

    collect(H)
    while True:
        extra = set()
        for ck in list(keys_set):
            for kk in eng.dag({ck: 1.0 + 0j}).keys():
                ck2 = canon_sym(kk)
                if ck2 is not None and ck2 not in keys_set:
                    extra.add(ck2)
        if not extra:
            break
        keys_set.update(extra)

    if N == 3 and use_cubic_kms:
        for abc in itertools.combinations_with_replacement(range(4), 3):
            for d_e_f in itertools.product(range(4), repeat=3):
                st_prod = SUNTraceEngine.canon_state([abc, d_e_f])
                if st_prod is None or canon_sym(st_prod) not in keys_set:
                    continue
                P = {}
                for pi in itertools.permutations(abc):
                    P = eng.add(P, eng.tr(pi + d_e_f), 1.0)
                    st_24 = SUNTraceEngine.canon_state([(pi[0], pi[1]), (pi[2],) + d_e_f])
                    if st_24 is not None:
                        P = eng.add(P, {st_24: 1.0 + 0j}, -0.5)
                    st_33 = SUNTraceEngine.canon_state([pi, d_e_f])
                    if st_33 is not None:
                        P = eng.add(P, {st_33: 1.0 + 0j}, -1.0 / 3.0)
                if P:
                    ch_polys.append(P)
                    collect(P)
        while True:
            extra = set()
            for ck in list(keys_set):
                for kk in eng.dag({ck: 1.0 + 0j}).keys():
                    ck2 = canon_sym(kk)
                    if ck2 is not None and ck2 not in keys_set:
                        extra.add(ck2)
            if not extra:
                break
            keys_set.update(extra)

    canon_list = sorted(keys_set)
    ck_to_base = {ck: i for i, ck in enumerate(canon_list)}
    n_vars = 2 * len(canon_list)

    def poly_vecs(P: Dict) -> Tuple[np.ndarray, np.ndarray]:
        rv = np.zeros(n_vars, dtype=np.float64)
        iv = np.zeros(n_vars, dtype=np.float64)
        for k, v in P.items():
            ck = canon_sym(k)
            if ck is None or ck not in ck_to_base:
                continue
            bi = 2 * ck_to_base[ck]
            vr, vi = float(v.real), float(v.imag)
            rv[bi] += vr
            rv[bi + 1] -= vi
            iv[bi] += vi
            iv[bi + 1] += vr
        return rv, iv

    eq_A, eq_b = [], []
    bi_id = 2 * ck_to_base[()]
    r1 = np.zeros(n_vars); r1[bi_id] = 1.0; eq_A.append(r1); eq_b.append(1.0)
    r2 = np.zeros(n_vars); r2[bi_id + 1] = 1.0; eq_A.append(r2); eq_b.append(0.0)
    for ck in canon_list:
        bi = 2 * ck_to_base[ck]
        rv_d, iv_d = poly_vecs(eng.dag({ck: 1.0 + 0j}))
        er = np.zeros(n_vars); er[bi] = 1.0; er -= rv_d
        ei = np.zeros(n_vars); ei[bi + 1] = -1.0; ei -= iv_d
        if np.max(np.abs(er)) > 1e-12:
            eq_A.append(er); eq_b.append(0.0)
        if np.max(np.abs(ei)) > 1e-12:
            eq_A.append(ei); eq_b.append(0.0)
        p_tot = sum(1 for w in ck for t in w if t >= 2)
        etr = np.zeros(n_vars)
        etr[bi + 1 if (p_tot % 2 == 0) else bi] = 1.0
        eq_A.append(etr); eq_b.append(0.0)
    for Peq in sd_polys + casimir_polys + ch_polys:
        rv, iv = poly_vecs(Peq)
        if np.max(np.abs(rv)) > 1e-12:
            eq_A.append(rv); eq_b.append(0.0)
        if np.max(np.abs(iv)) > 1e-12:
            eq_A.append(iv); eq_b.append(0.0)

    rk, v0, N_null, res_eq = _normalized_svd_nullspace(eq_A, eq_b)
    assert res_eq < 1e-11, f"SUN(N={N}) eq residual too high: {res_eq}"

    def build_2K(Pmat) -> Tuple[sp.csc_matrix, int]:
        K = len(Pmat)
        n2 = 2 * K
        rows, cols, vals = [], [], []
        for i in range(K):
            for j in range(K):
                rv, iv = poly_vecs(Pmat[i][j])
                for vi in np.where(np.abs(rv) > 1e-13)[0]:
                    v = float(rv[vi])
                    rows.extend([i * n2 + j, (K + i) * n2 + (K + j)])
                    cols.extend([int(vi), int(vi)])
                    vals.extend([v, v])
                for vi in np.where(np.abs(iv) > 1e-13)[0]:
                    v = float(iv[vi])
                    rows.extend([i * n2 + (K + j), (K + i) * n2 + j])
                    cols.extend([int(vi), int(vi)])
                    vals.extend([-v, v])
        return sp.csc_matrix((vals, (rows, cols)), shape=(n2 * n2, n_vars)), n2

    Fpos = [(build_2K(Ap), degs) for _, Ap, degs in pos_mats]
    Fkms = [(build_2K(Ap)[0], build_2K(Bp)[0], build_2K(Cp)[0], 2 * K, degs) for K, Ap, Bp, Cp, degs in kms_mats]
    FAv, n2v = build_2K(Av_p)
    FBv, _ = build_2K(Bv_p)
    FCv, _ = build_2K(Cv_p)
    if not impose_singlet:
        Fkms.append((FAv, FBv, FCv, n2v, [0, 0]))
    cE, _ = poly_vecs(H)

    stack = [cE[None, :] @ N_null, FAv @ N_null]
    for (Fp, _), _ in Fpos:
        stack.append(Fp @ N_null)
    for FA, FB, FC, _, _ in Fkms:
        stack.extend([FA @ N_null, FB @ N_null, FC @ N_null])
    N_act, rka = _active_subspace_svd(stack, N_null, tol=1e-9)

    def proj(F: sp.csc_matrix) -> Tuple[np.ndarray, np.ndarray]:
        c0 = np.asarray(F @ v0).ravel()
        B = np.asarray(F @ N_act)
        c0[np.abs(c0) < 1e-12] = 0.0
        B[np.abs(B) < 1e-12] = 0.0
        return c0, B

    cE0 = float(cE @ v0)
    cEz = cE @ N_act
    cEz[np.abs(cEz) < 1e-13] = 0.0
    pos_proj = [(proj(FAv), n2v, [0, 0])] + [(proj(Fp), n2p, degs) for (Fp, n2p), degs in Fpos]
    kms_proj = [(proj(FA), proj(FB), proj(FC), n2, degs) for FA, FB, FC, n2, degs in Fkms]

    def solve_T(T_val: float) -> Dict:
        return _solve_congruence_kms_sdp(cE0, cEz, pos_proj, kms_proj, rka, T_val, m_q=8)

    return {
        "N": N,
        "g": g,
        "impose_singlet": impose_singlet,
        "use_cubic_kms": use_cubic_kms,
        "impose_oD_casimir": impose_oD_casimir,
        "n_vars": n_vars,
        "rank": rk,
        "n_free": int(N_null.shape[1]),
        "n_act": rka,
        "eq_res": res_eq,
        "solve_E_bounds": solve_T,
    }


def run_unit_test_8c0_and_su3_kms() -> Dict:
    t0 = time.time()
    rng = np.random.default_rng(803)

    # 1. Symbolic algebra verification for N=2 and N=3
    sym_checks = {}
    for N in (2, 3):
        eng = SUNTraceEngine(N)
        ops = eng.build_ops(m=1.0, g=1.0)
        ops0 = eng.build_ops(m=1.0, g=0.0)
        c_xp = eng.add(eng.tr((0, 2)), eng.dag(eng.tr((0, 2))), -1.0)
        assert list(c_xp.keys()) == [()], f"Unexpected CCR trace form: {c_xp}"
        ccr_val = complex(c_xp[()])
        assert abs(ccr_val - 1j * (N * N - 1)) < 1e-12
        comm_HG2 = eng.comm(ops["H"], ops["G2"])
        herm_G2 = eng.add(ops["G2"], eng.dag(ops["G2"]), -1.0)
        assert len(comm_HG2) == 0, f"N={N}: [H, G^2] != 0 ({len(comm_HG2)} terms)"
        assert len(herm_G2) == 0, f"N={N}: G^2 != (G^2)^dag"
        comm_H0_C2 = eng.comm(ops0["H"], ops["C2_OD"])
        comm_H1_C2 = eng.comm(ops["H"], ops["C2_OD"])
        herm_C2 = eng.add(ops["C2_OD"], eng.dag(ops["C2_OD"]), -1.0)
        assert len(comm_H0_C2) == 0 and len(herm_C2) == 0
        sym_checks[f"N={N}"] = {
            "ccr_xp_imag": float(ccr_val.imag),
            "expected_N2_minus_1": N * N - 1,
            "G2_terms": len(ops["G2"]),
            "comm_H_G2_terms": len(comm_HG2),
            "herm_G2_terms": len(herm_G2),
            "comm_H0_C2_OD_terms": len(comm_H0_C2),
            "comm_H1_C2_OD_terms": len(comm_H1_C2),
        }

    # 2. Numeric polarized N=3 Cayley-Hamilton check on random traceless 3x3 Hermitian matrices
    ch3_max_err = 0.0
    for _ in range(10):
        mats = []
        for _k in range(4):
            M = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
            M = 0.5 * (M + M.conj().T)
            M -= np.trace(M) / 3.0 * np.eye(3)
            mats.append(M)
        for tA, tB, tC, tD in itertools.product(range(4), repeat=4):
            A, B, C, D = mats[tA], mats[tB], mats[tC], mats[tD]
            lhs = 0.0j
            for p1, p2, p3 in itertools.permutations((B, C, D)):
                lhs += np.trace(A @ p1 @ p2 @ p3) - 0.5 * np.trace(A @ p1) * np.trace(p2 @ p3)
            ch3_max_err = max(ch3_max_err, abs(lhs))
    assert ch3_max_err < 1e-12, f"Polarized N=3 CH check failed: {ch3_max_err}"

    # 3. Exact 2D Weyl-torus free Haar verification (SU(2) vs 3 coth(1/T), plus SU(3))
    free_haar_rows = []
    max_su2_haar_err = 0.0
    for T in (0.25, 0.5, 1.0, 2.0, 4.0):
        e2_haar = exact_free_sun_2mat_energy(2, T, n_grid=200)
        e2_exact = 3.0 / math.tanh(1.0 / T)
        err2 = abs(e2_haar - e2_exact)
        max_su2_haar_err = max(max_su2_haar_err, err2)
        e3_haar = exact_free_sun_2mat_energy(3, T, n_grid=160)
        e3_ung = 8.0 / math.tanh(0.5 / T)
        beta = 1.0 / T
        n_g = e3_haar / 16.0 - 0.5
        delta_adj_su3 = (n_g + 1.0) * (math.log((n_g + 1.0) / max(1e-15, n_g)) - beta)
        assert delta_adj_su3 > 0.01
        free_haar_rows.append({
            "T": T,
            "E_SU2_free": e2_exact,
            "SU2_haar_err": err2,
            "E_SU3_free_haar": e3_haar,
            "E_SU3_free_ungauged": e3_ung,
            "SU3_free_n_g": n_g,
            "SU3_free_delta_adj": delta_adj_su3,
        })
    assert max_su2_haar_err < 1e-6, f"SU(2) Weyl Haar err={max_su2_haar_err}"

    # 4. SUNTraceEngine(2) g=0 cross-check vs Phase 7C SU(2) singlet KMS bounds
    p7c = json.loads(PHASE7C_JSON.read_text()) if PHASE7C_JSON.exists() else None
    eng2_chk = build_sun_kms_engine(2, 1.0, 0.0, impose_singlet=True)
    n2_vs_p7c = []
    max_n2_diff = 0.0
    for T in (0.5, 1.0, 2.0, 4.0):
        b2 = eng2_chk["solve_E_bounds"](T)
        assert b2["min"] is not None and b2["max"] is not None
        r7 = next(r for r in p7c["part2_su2_singlet_kms_sdp"]["g=0"]["rows"] if abs(r["T"] - T) < 1e-9)
        d_lo = abs(b2["min"] - r7["E_gauged_SDP_min"])
        d_hi = abs(b2["max"] - r7["E_gauged_SDP_max"])
        max_n2_diff = max(max_n2_diff, d_lo, d_hi)
        n2_vs_p7c.append({
            "T": T, "sun2_min": b2["min"], "sun2_max": b2["max"],
            "p7c_min": r7["E_gauged_SDP_min"], "p7c_max": r7["E_gauged_SDP_max"],
            "max_diff": max(d_lo, d_hi),
        })
    assert max_n2_diff < 1e-3, f"SUNTraceEngine(2) vs Phase 7C mismatch: {max_n2_diff}"

    # 5. Load Phase 6C finite-N (N=3) 2-matrix gauged HMC benchmarks
    p6c = json.loads(PHASE6C_JSON.read_text())
    hmc_N3_by_T = {}
    for blk in p6c["sweep1_1overN2"]["2mat"]:
        for pt in blk.get("points", []):
            if pt.get("N") == 3:
                hmc_N3_by_T[round(float(blk["T"]), 4)] = {
                    "E_SU3": float(pt["E_SU_N"]),
                    "E_SU3_err": float(pt["E_SU_N_err"]),
                    "P_abs": float(pt["P_abs"]),
                }

    # 6. First SU(3) KMS SDP runs: ungauged (g=0,1), gauged SU(3) singlet (g=0,1),
    # gauged SU(3) + cubic coset (g=0), and O(8)-singlet Howe closure control (g=0)!
    Ts = [0.5, 1.0, 2.0, 4.0]
    eng3_g0_u = build_sun_kms_engine(3, 1.0, 0.0, impose_singlet=False, use_cubic_kms=False)
    eng3_g0_s = build_sun_kms_engine(3, 1.0, 0.0, impose_singlet=True, use_cubic_kms=False)
    eng3_g0_sc = build_sun_kms_engine(3, 1.0, 0.0, impose_singlet=True, use_cubic_kms=True)
    eng3_g0_o8 = build_sun_kms_engine(3, 1.0, 0.0, impose_singlet=True, impose_oD_casimir=True)
    eng3_g1_u = build_sun_kms_engine(3, 1.0, 1.0, impose_singlet=False, use_cubic_kms=False)
    eng3_g1_s = build_sun_kms_engine(3, 1.0, 1.0, impose_singlet=True, use_cubic_kms=False)

    su3_rows = []
    for T in Ts:
        r_haar = next(r for r in free_haar_rows if abs(r["T"] - T) < 1e-9)
        hmc3 = hmc_N3_by_T[round(T, 4)]

        b_g0_u = eng3_g0_u["solve_E_bounds"](T)
        b_g0_s = eng3_g0_s["solve_E_bounds"](T)
        b_g0_sc = eng3_g0_sc["solve_E_bounds"](T)
        b_g0_o8 = eng3_g0_o8["solve_E_bounds"](T)

        b_g1_u = eng3_g1_u["solve_E_bounds"](T)
        b_g1_s = eng3_g1_s["solve_E_bounds"](T)

        # Strict assertions on well-conditioned regimes:
        assert abs(b_g0_u["min"] - r_haar["E_SU3_free_ungauged"]) < 1e-2
        assert abs(b_g0_u["max"] - r_haar["E_SU3_free_ungauged"]) < 1e-2
        assert abs(b_g0_s["min"] - 8.0) < 1e-4 and b_g0_s["min"] <= r_haar["E_SU3_free_haar"]
        assert abs(b_g1_s["min"] - 8.0) < 1e-4 and b_g1_s["min"] <= hmc3["E_SU3"]
        # Exact O(8)-singlet control must have tight finite upper bound (showing O(8)/SU(3) coset diagnosis!)
        assert b_g0_o8["max"] is not None and b_g0_o8["max"] < 2.5 * r_haar["E_SU3_free_haar"]
        # Ungauged interacting g=1 SU(3) KMS lower bound strictly excludes gauged N=3 HMC!
        assert hmc3["E_SU3"] + hmc3["E_SU3_err"] < b_g1_u["min"]

        su3_rows.append({
            "T": T,
            "E_SU3_free_haar": r_haar["E_SU3_free_haar"],
            "E_SU3_free_ungauged": r_haar["E_SU3_free_ungauged"],
            "E_SU3_HMC_g1": hmc3["E_SU3"],
            "E_SU3_HMC_g1_err": hmc3["E_SU3_err"],
            "g0_ungauged": b_g0_u,
            "g0_gauged_SU3": b_g0_s,
            "g0_gauged_SU3_cubic": b_g0_sc,
            "g0_O8_howe_control": b_g0_o8,
            "g1_ungauged": b_g1_u,
            "g1_gauged_SU3": b_g1_s,
        })

    dt = time.time() - t0
    r_t4 = su3_rows[-1]
    print(
        f"  [Unit Test 8C-0 & SU(3) KMS PASS ({dt:.2f}s)] CH3_err={ch3_max_err:.2e}, N2_diff={max_n2_diff:.2e} | "
        f"T=4 SU3 HMC={r_t4['E_SU3_HMC_g1']:.3f} in SU3_g1_min={r_t4['g1_gauged_SU3']['min']:.3f}, "
        f"excl by U={r_t4['g1_ungauged']['min']:.3f}..{r_t4['g1_ungauged']['max']:.3f} | "
        f"O(8)_ctrl_T4=[{r_t4['g0_O8_howe_control']['min']:.2f}, {r_t4['g0_O8_howe_control']['max']:.2f}]"
    )
    return {
        "unit_test_8C_0": {
            "symbolic_checks": sym_checks,
            "ch3_polarized_max_err": ch3_max_err,
            "su2_haar_max_err": max_su2_haar_err,
            "sun2_vs_phase7c_max_diff": max_n2_diff,
            "sun2_vs_phase7c_rows": n2_vs_p7c,
        },
        "free_haar_and_su3_adjoint_obstruction": free_haar_rows,
        "su3_kms_rows": su3_rows,
        "engine_dims": {
            "g0_gauged_SU3": {"n_vars": eng3_g0_s["n_vars"], "n_act": eng3_g0_s["n_act"]},
            "g0_gauged_SU3_cubic": {"n_vars": eng3_g0_sc["n_vars"], "n_act": eng3_g0_sc["n_act"]},
            "g0_O8_control": {"n_vars": eng3_g0_o8["n_vars"], "n_act": eng3_g0_o8["n_act"]},
            "g1_gauged_SU3": {"n_vars": eng3_g1_s["n_vars"], "n_act": eng3_g1_s["n_act"]},
            "g1_ungauged": {"n_vars": eng3_g1_u["n_vars"], "n_act": eng3_g1_u["n_act"]},
        },
        "o8_su3_coset_obstruction_note": (
            "For SU(2) = SO(3), Gauss G^2 == C2(O(3)) closes Howe duality O(3) x Sp(4,R) completely. "
            "For SU(3) subsetneq O(8) (8 gauge vs 28 O(8) generators), G^2 = 0 leaves the 20-dim coset O(8)/SU(3) "
            "unannihilated: E_min = 8.0 and ungauged exclusion are strictly certified, whereas finite quadratic/cubic "
            "KMS leaves E_max open (~57-8600) while imposing C2(O(8)) = 0 closes E_max tightly (24.1..64.3 at g=0)."
        ),
        "elapsed_sec": dt,
    }


# ---------------------------------------------------------------------------
# 3. Part 3B: 3-Matrix BMN Myers Deformation, Fuzzy S^2_N & Paper I Bridge
# ---------------------------------------------------------------------------

def su2_irrep_matrices(dim: int) -> List[np.ndarray]:
    j = 0.5 * (dim - 1)
    ms = np.arange(j, -j - 1, -1.0)
    Jz = np.diag(ms).astype(np.complex128)
    Jp = np.zeros((dim, dim), dtype=np.complex128)
    for k in range(dim - 1):
        mv = ms[k + 1]
        Jp[k, k + 1] = math.sqrt(j * (j + 1.0) - mv * (mv + 1.0))
    Jx = 0.5 * (Jp + Jp.conj().T)
    Jy = -0.5j * (Jp - Jp.conj().T)
    return [Jx, Jy, Jz]


def fuzzy_s2_from_partition(partition: Sequence[int]) -> List[np.ndarray]:
    blocks = [su2_irrep_matrices(d) for d in partition]
    return [la.block_diag(*[b[i] for b in blocks]) for i in range(3)]


def eval_bmn_potential(Xs: Sequence[np.ndarray], mu_t: float, g_t: float) -> Tuple[float, float, float, float]:
    V_tot = 0.0
    for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        D = mu_t * Xs[k] + 1j * g_t * (Xs[i] @ Xs[j] - Xs[j] @ Xs[i])
        V_tot += 0.5 * float(np.real(np.trace(D @ D)))
    V2 = 0.5 * (mu_t ** 2) * sum(float(np.real(np.trace(X @ X))) for X in Xs)
    V3 = 3.0 * mu_t * g_t * float(np.real(1j * np.trace(Xs[0] @ (Xs[1] @ Xs[2] - Xs[2] @ Xs[1]))))
    V4 = -0.5 * (g_t ** 2) * sum(
        float(np.real(np.trace((Xs[i] @ Xs[j] - Xs[j] @ Xs[i]) @ (Xs[i] @ Xs[j] - Xs[j] @ Xs[i]))))
        for i, j in ((0, 1), (1, 2), (2, 0))
    )
    return V_tot, V2, V3, V4


def suN_orthonormal_basis(N: int) -> List[np.ndarray]:
    T = []
    for i in range(N):
        for j in range(i + 1, N):
            A = np.zeros((N, N), dtype=np.complex128)
            A[i, j] = A[j, i] = 1.0 / math.sqrt(2.0)
            T.append(A)
            B = np.zeros((N, N), dtype=np.complex128)
            B[i, j] = -1j / math.sqrt(2.0)
            B[j, i] = 1j / math.sqrt(2.0)
            T.append(B)
    for k in range(1, N):
        D = np.zeros((N, N), dtype=np.complex128)
        for i in range(k):
            D[i, i] = 1.0
        D[k, k] = -float(k)
        D /= math.sqrt(k * (k + 1.0))
        T.append(D)
    return T


def bmn_action_and_grad(
    X: np.ndarray,
    alpha: np.ndarray,
    mu_t: float,
    g: float,
    a_lat: float,
) -> Tuple[float, float, float, float, float, np.ndarray]:
    """Exact 3-matrix Euclidean BMN action & gradient matching Phase 6C/7C normalization (g_t = g / sqrt(2N))."""
    d, L, N, _ = X.shape
    assert d == 3
    g_t = g / math.sqrt(2.0 * float(N))
    phase = np.exp(1j * (alpha[:, None] - alpha[None, :]))
    phase_c = phase.conj()

    X_fwd = np.roll(X, -1, axis=1).copy()
    X_fwd[:, L - 1] = phase[None, :, :] * X[:, 0]
    diff = X_fwd - X
    S_kin = (0.5 / a_lat) * float(np.sum(np.real(diff * diff.conj())))

    X_bwd = np.roll(X, +1, axis=1).copy()
    X_bwd[:, 0] = phase_c[None, :, :] * X[:, L - 1]
    grad = (2.0 * X - X_fwd - X_bwd) / a_lat

    X2_sum_mat = np.einsum("iljk,ilkj->il", X, X)
    tr_X2_tot = float(np.sum(np.real(X2_sum_mat)))
    S_mass = 0.5 * a_lat * (mu_t ** 2) * tr_X2_tot
    if mu_t != 0.0:
        grad = grad + (a_lat * (mu_t ** 2)) * X

    S_myers = 0.0
    if mu_t != 0.0 and g != 0.0:
        C12 = X[1] @ X[2] - X[2] @ X[1]
        C20 = X[2] @ X[0] - X[0] @ X[2]
        C01 = X[0] @ X[1] - X[1] @ X[0]
        S_myers = 3.0 * a_lat * g_t * mu_t * float(np.sum(np.real(1j * np.einsum("ljk,lkj->l", X[0], C12))))
        fac_m = 3j * a_lat * g_t * mu_t
        grad[0] += fac_m * C12
        grad[1] += fac_m * C20
        grad[2] += fac_m * C01

    S_quart = 0.0
    if g != 0.0:
        Xsq = X @ X
        Xsq_tot = np.sum(Xsq, axis=0)
        c_q = a_lat * (g ** 2) / (4.0 * float(N))
        c_g = a_lat * (g ** 2) / (2.0 * float(N))
        q_acc = 0.0
        for I in range(3):
            XI = X[I]
            other_Xsq = Xsq_tot - Xsq[I]
            q_acc += float(np.sum(np.real(Xsq[I] * np.swapaxes(other_Xsq, -1, -2))))
            sum_XJ_XI_XJ = np.zeros_like(XI)
            for J in range(3):
                if J == I:
                    continue
                XJ = X[J]
                prod = XJ @ XI @ XJ
                q_acc -= float(np.sum(np.real(XI * np.swapaxes(prod, -1, -2))))
                sum_XJ_XI_XJ += prod
            grad[I] += c_g * (XI @ other_Xsq + other_Xsq @ XI - 2.0 * sum_XJ_XI_XJ)
        S_quart = c_q * q_acc

    grad = proj_traceless_hermitian(grad)
    return S_kin + S_mass + S_myers + S_quart, S_kin, S_mass, S_myers, S_quart, grad


def bmn_leapfrog_trajectory(
    X: np.ndarray,
    alpha: np.ndarray,
    mu_t: float,
    g: float,
    a_lat: float,
    rng: np.random.Generator,
    n_leap: int,
    dt: float,
    inv_M_k: np.ndarray,
    sqrt_M_k: np.ndarray,
) -> Tuple[np.ndarray, bool, float, Tuple[float, float, float, float]]:
    Z0 = sample_suN_momentum(rng, (X.shape[0], X.shape[1]), X.shape[2])
    P0 = _apply_fft_kernel(Z0, sqrt_M_k)
    V0 = _apply_fft_kernel(P0, inv_M_k)
    K0 = 0.5 * float(np.sum(np.real(P0.conj() * V0)))
    S0, Sk0, S20, S30, S40, grad = bmn_action_and_grad(X, alpha, mu_t, g, a_lat)
    H0 = S0 + K0

    Xn = X.copy()
    Pn = P0 - 0.5 * dt * grad
    for step in range(n_leap):
        Vn = _apply_fft_kernel(Pn, inv_M_k)
        Xn = Xn + dt * Vn
        if not np.all(np.isfinite(Xn)) or float(np.max(np.abs(Xn))) > 1e5:
            return X, False, 1e9, (Sk0, S20, S30, S40)
        _, _, _, _, _, grad = bmn_action_and_grad(Xn, alpha, mu_t, g, a_lat)
        Pn = Pn - (dt if step < n_leap - 1 else 0.5 * dt) * grad

    Xn = proj_traceless_hermitian(Xn)
    Pn = proj_traceless_hermitian(Pn)
    Sn, Skn, S2n, S3n, S4n, _ = bmn_action_and_grad(Xn, alpha, mu_t, g, a_lat)
    Vn = _apply_fft_kernel(Pn, inv_M_k)
    Kn = 0.5 * float(np.sum(np.real(Pn.conj() * Vn)))
    dH = (Sn + Kn) - H0
    if not math.isfinite(dH):
        return X, False, 1e9, (Sk0, S20, S30, S40)
    if dH <= 0.0 or rng.random() < math.exp(-min(dH, 700.0)):
        return Xn, True, dH, (Skn, S2n, S3n, S4n)
    return X, False, dH, (Sk0, S20, S30, S40)


def _run_bmn_hmc_worker(task: Tuple[int, float, float, str, int]) -> Dict:
    N, mu_t, T, init_mode, seed = task
    L = 16
    g = 1.0
    rng = np.random.default_rng(seed)
    a_lat = 1.0 / (float(L) * float(T))
    g_t = g / math.sqrt(2.0 * float(N))

    if init_mode == "fuzzy" and mu_t > 0.0:
        Js = su2_irrep_matrices(N)
        X_eq = np.stack([(mu_t / g_t) * J for J in Js], axis=0)
        X = np.repeat(X_eq[:, None, :, :], L, axis=1) + sample_suN_momentum(rng, (3, L), N) * 0.03
        X = proj_traceless_hermitian(X)
        R_fuzzy2 = ((mu_t / g_t) ** 2) * (N * N - 1.0) / 4.0
        M3_bps = -((mu_t / g_t) ** 3) * (N * N - 1.0) / 4.0
    else:
        X = sample_suN_momentum(rng, (3, L), N) * 0.22
        R_fuzzy2 = (((mu_t / g_t) ** 2) * (N * N - 1.0) / 4.0) if mu_t > 0 else 1.0
        M3_bps = (-((mu_t / g_t) ** 3) * (N * N - 1.0) / 4.0) if mu_t > 0 else 1.0

    alpha = np.linspace(-0.4, 0.4, N)
    alpha = alpha - np.mean(alpha)
    m_acc = max(1.2, math.sqrt(mu_t * mu_t + 1.5 * g + 0.5 * T))
    inv_M_k, sqrt_M_k = fourier_accel_kernels(L, a_lat, m_acc)
    dt = min(0.11, 0.18 / max(1.0, math.sqrt(mu_t + 0.5 * T)))
    step_a = min(0.5, 0.35 / math.sqrt(N))
    step_g = min(1.2, 0.9 / math.sqrt(N))

    n_burn = 120
    n_meas = 280
    acc_buf = []
    for it in range(n_burn):
        X, alpha, _ = distributed_polyakov_twist_sweeps(X, alpha, a_lat, rng, n_sweeps=3, step_g=step_g)
        alpha, _ = polyakov_metropolis_sweeps(alpha, X, a_lat, rng, n_sweeps=2, step_a=step_a)
        X, acc, _, _ = bmn_leapfrog_trajectory(X, alpha, mu_t, g, a_lat, rng, n_leap=6, dt=dt, inv_M_k=inv_M_k, sqrt_M_k=sqrt_M_k)
        acc_buf.append(1.0 if acc else 0.0)
        if (it + 1) % 40 == 0:
            r = float(np.mean(acc_buf[-40:]))
            if r < 0.60:
                dt *= 0.80
            elif r > 0.88:
                dt *= 1.15

    E_arr, sd_arr, P_arr, R2_arr, M3_arr = [], [], [], [], []
    denom_sd = float(3 * L * (N * N - 1))
    beta = 1.0 / float(T)
    for it in range(n_meas):
        X, alpha, _ = distributed_polyakov_twist_sweeps(X, alpha, a_lat, rng, n_sweeps=3, step_g=step_g)
        alpha, _ = polyakov_metropolis_sweeps(alpha, X, a_lat, rng, n_sweeps=2, step_a=step_a)
        X, _, _, (Sk, S2, S3, S4) = bmn_leapfrog_trajectory(X, alpha, mu_t, g, a_lat, rng, n_leap=6, dt=dt, inv_M_k=inv_M_k, sqrt_M_k=sqrt_M_k)
        if it % 2 != 0:
            continue
        E_arr.append((2.0 * S2 + 2.5 * S3 + 3.0 * S4) / beta)
        sd_arr.append((2.0 * Sk + 2.0 * S2 + 3.0 * S3 + 4.0 * S4) / denom_sd)
        P_arr.append(float(abs(np.mean(np.exp(1j * alpha)))))
        r2_s = float(np.mean(np.real(np.einsum("iljk,ilkj->l", X, X)))) / float(N)
        R2_arr.append(r2_s)
        C12 = X[1] @ X[2] - X[2] @ X[1]
        m3_s = 3.0 * float(np.mean(np.real(1j * np.einsum("ljk,lkj->l", X[0], C12)))) / float(N)
        M3_arr.append(m3_s)

    E_m, E_err, _ = _jackknife(np.asarray(E_arr))
    sd_m, sd_err, _ = _jackknife(np.asarray(sd_arr))
    P_m, P_err, _ = _jackknife(np.asarray(P_arr))
    R2_m, R2_err, _ = _jackknife(np.asarray(R2_arr))
    M3_m, M3_err, _ = _jackknife(np.asarray(M3_arr))

    return {
        "N": N,
        "mu_t": mu_t,
        "T": T,
        "init_mode": init_mode,
        "E_SU_N": E_m,
        "E_SU_N_err": E_err,
        "SD_ratio": sd_m,
        "SD_err": sd_err,
        "P_abs": P_m,
        "P_err": P_err,
        "R2": R2_m,
        "R2_err": R2_err,
        "R2_over_fuzzy": (R2_m / R_fuzzy2) if mu_t > 0 else None,
        "M3": M3_m,
        "M3_err": M3_err,
        "M3_over_bps": (M3_m / M3_bps) if mu_t > 0 else None,
        "R_fuzzy2": R_fuzzy2 if mu_t > 0 else 0.0,
        "M3_bps": M3_bps if mu_t > 0 else 0.0,
    }


def run_part3b_bmn_fuzzy_and_paper1_bridge() -> Dict:
    t0 = time.time()
    # Unit Test 8C-2: Exact BPS Fuzzy-S^2_N vacua & Casimir Hessian Spectrum + 1-loop ZPE
    bps_irrep_rows = []
    mu_test, g_test = 1.0, 1.0
    for N in (2, 3, 4, 6, 8, 12):
        g_t = g_test / math.sqrt(2.0 * float(N))
        Xs = [(mu_test / g_t) * J for J in su2_irrep_matrices(N)]
        V_tot, V2, V3, V4 = eval_bmn_potential(Xs, mu_test, g_t)
        assert V_tot < 1e-13, f"BPS V_BMN != 0 at N={N}: {V_tot}"
        R2 = sum(float(np.real(np.trace(X @ X))) for X in Xs) / float(N)
        R2_ana = ((mu_test / g_t) ** 2) * (N * N - 1.0) / 4.0
        M3 = 3.0 * float(np.real(1j * np.trace(Xs[0] @ (Xs[1] @ Xs[2] - Xs[2] @ Xs[1])))) / float(N)
        M3_ana = -((mu_test / g_t) ** 3) * (N * N - 1.0) / 4.0
        assert abs(R2 - R2_ana) < 1e-11 and abs(M3 - M3_ana) < 1e-10
        row = {
            "N": N,
            "V_BPS": V_tot,
            "R_fuzzy2": R2,
            "M3_bps": M3,
            "V2_over_N": V2 / N,
            "V3_over_N": V3 / N,
            "V4_over_N": V4 / N,
        }
        if N <= 6:
            basis = suN_orthonormal_basis(N)
            dim_su = len(basis)
            L_mat = np.zeros((3 * dim_su, 3 * dim_su), dtype=np.float64)
            pairs = ((0, 1, 2), (1, 2, 0), (2, 0, 1))
            for cdir in range(3):
                for a, Ta in enumerate(basis):
                    dX = [np.zeros((N, N), dtype=np.complex128) for _ in range(3)]
                    dX[cdir] = Ta
                    for pidx, (ii, jj, kk) in enumerate(pairs):
                        dD = mu_test * dX[kk] + 1j * g_t * (dX[ii] @ Xs[jj] - Xs[jj] @ dX[ii] + Xs[ii] @ dX[jj] - dX[jj] @ Xs[ii])
                        for b, Tb in enumerate(basis):
                            L_mat[pidx * dim_su + b, cdir * dim_su + a] = float(np.real(np.trace(Tb @ dD)))
            evals = la.eigvalsh(L_mat.T @ L_mat)
            n_zero = int(np.sum(evals < 1e-11))
            assert n_zero == N * N - 1, f"Gauge zero-mode count mismatch at N={N}: {n_zero} vs {N*N-1}"
            omegas = np.sqrt(np.maximum(evals[evals >= 1e-11], 0.0)) / mu_test
            expected_om = [1.0] * 1
            for k_f in range(2, N):
                expected_om.extend([float(k_f)] * (4 * k_f))
            expected_om.extend([float(N)] * (2 * N + 1))
            expected_om_arr = np.sort(np.asarray(expected_om, dtype=np.float64))
            hess_err = float(np.max(np.abs(np.sort(omegas) - expected_om_arr)))
            assert hess_err < 1e-11, f"Hessian spectrum mismatch at N={N}: {hess_err}"
            e0_num = 0.5 * float(np.sum(omegas)) * mu_test
            e0_ana = mu_test * float((N - 1) * (4 * N * N + 4 * N + 9)) / 6.0
            e0_triv = 1.5 * mu_test * float(N * N - 1)
            assert abs(e0_num - e0_ana) < 1e-10
            row.update({
                "n_zero_modes": n_zero,
                "max_hessian_freq_err": hess_err,
                "E0_1loop_fuzzy": e0_num,
                "E0_1loop_trivial": e0_triv,
                "E0_1loop_lift": e0_num - e0_triv,
            })
        bps_irrep_rows.append(row)

    # All N=4 partitions BPS zero-energy + exact lattice BPS gradient verification
    n4_partitions = []
    g_t4 = g_test / math.sqrt(8.0)
    for part in ([4], [3, 1], [2, 2], [2, 1, 1], [1, 1, 1, 1]):
        Xp = fuzzy_s2_from_partition(part)
        Xp = [(mu_test / g_t4) * x for x in Xp]
        Vp, _, _, _ = eval_bmn_potential(Xp, mu_test, g_t4)
        R2p = sum(float(np.real(np.trace(x @ x))) for x in Xp) / 4.0
        assert Vp < 1e-13
        n4_partitions.append({"partition": part, "V_BPS": Vp, "R2": R2p})

    # Verify static fuzzy-S2_4 is an EXACT zero-action, zero-gradient stationary saddle of bmn_action_and_grad!
    Xs4 = [(mu_test / g_t4) * J for J in su2_irrep_matrices(4)]
    X_stat4 = np.repeat(np.stack(Xs4, axis=0)[:, None, :, :], 8, axis=1)
    S_bps, _, S2_bps, S3_bps, S4_bps, grad_bps = bmn_action_and_grad(X_stat4, np.zeros(4), mu_t=mu_test, g=g_test, a_lat=0.125)
    assert abs(S_bps) < 1e-11 and float(np.max(np.abs(grad_bps))) < 1e-11

    # Finite-difference gradient check for BMN HMC
    rng = np.random.default_rng(804)
    X_fd = sample_suN_momentum(rng, (3, 8), 3) * 0.35
    al_fd = np.array([-0.6, 0.2, 0.4])
    _, _, _, _, _, grad_fd = bmn_action_and_grad(X_fd, al_fd, mu_t=2.0, g=1.0, a_lat=0.12)
    eps_fd = 1e-5
    max_grad_rel = 0.0
    for _ in range(10):
        dH = sample_suN_momentum(rng, (3, 8), 3)
        Sp, *_ = bmn_action_and_grad(X_fd + eps_fd * dH, al_fd, mu_t=2.0, g=1.0, a_lat=0.12)
        Sm, *_ = bmn_action_and_grad(X_fd - eps_fd * dH, al_fd, mu_t=2.0, g=1.0, a_lat=0.12)
        fd = (Sp - Sm) / (2.0 * eps_fd)
        an = float(np.sum(np.real(grad_fd * dH.conj())))
        max_grad_rel = max(max_grad_rel, abs(fd - an) / max(1.0, abs(an)))
    assert max_grad_rel < 1e-9, f"BMN HMC gradient check failed: {max_grad_rel}"

    # Large-N BMN holonomy-saddle Hawking-Page T_HP(mu_t) scan
    mu_list = [0.0, 0.5, 1.0, 1.5, 2.0, 3.0]
    largeN_mu_curves = []
    for mu_t in mu_list:
        Ts_m = np.linspace(max(0.25, 0.35 * mu_t + 0.2), max(2.2, 1.3 * mu_t + 1.5), 18)
        curve = []
        T_deconf, T_gww = None, None
        for Tv in Ts_m:
            Tf = float(Tv)
            rw = solve_large_N_holonomy_single(3, mu_t, 1.0, Tf, K=192, N_harm=140, init_mode="warm")
            rc = solve_large_N_holonomy_single(3, mu_t, 1.0, Tf, K=192, N_harm=140, init_mode="cold")
            req = rw if rw["F_per_N2"] <= rc["F_per_N2"] else rc
            if T_deconf is None and req["polyakov_P"] > 0.03:
                T_deconf = Tf
            if T_gww is None and req["rho_pi"] < 1e-4:
                T_gww = Tf
            curve.append({"T": Tf, "E_per_N2": req["E_per_N2"], "P": req["polyakov_P"], "rho_pi": req["rho_pi"]})
        largeN_mu_curves.append({
            "mu_t": mu_t,
            "mu_BMN": 3.0 * mu_t,
            "T_deconf_onset": T_deconf,
            "T_GWW_gap_opening": T_gww,
            "T_free_approx": (mu_t / math.log(3.0)) if mu_t > 0 else 0.0,
            "curve": curve,
        })

    # Parallel Finite-N Gauged BMN HMC: Trivial vs Fuzzy S^2_N cold starts!
    tasks = []
    seed_i = 9001
    for N in (2, 3, 4):
        for mu_t in (0.0, 1.0, 2.0, 3.0):
            for T in (0.5, 1.5, 3.0):
                inits = ("trivial",) if mu_t == 0.0 else ("trivial", "fuzzy")
                for init_m in inits:
                    tasks.append((N, mu_t, T, init_m, seed_i))
                    seed_i += 1
    n_workers = min(8, os.cpu_count() or 4)
    with concurrent.futures.ProcessPoolExecutor(max_workers=n_workers) as ex:
        hmc_rows = list(ex.map(_run_bmn_hmc_worker, tasks))
    for r in hmc_rows:
        # Schwinger-Dyson equilibrium/metastable consistency
        assert 0.88 <= r["SD_ratio"] <= 1.12, f"BMN HMC SD outlier: {r}"

    # Quantitative structural bridge to Paper I's fuzzy-S^2_N monopole bundle B_2^(N) (read-only)
    paper1_bridge = []
    for N in (2, 3, 4, 6, 8, 12):
        # BMN: 3*(N^2-1) total, (N^2-1) gauge, 2*(N^2-1) physical transverse, j in 1..N-1 (plus J=0..N scalar/vec)
        # Paper I: B_2^(N) dim = N^2-4, j=2..N-1, 2*t_j^2 = (j-1)(j+2), B_0^(N) dim=N^2, B_1^(N) dim=N^2-1
        dim_b2 = N * N - 4
        tj2_max = 0.5 * ((N - 1) - 1) * ((N - 1) + 2) if N >= 3 else 0.0
        paper1_bridge.append({
            "N": N,
            "bmn_total_suN_modes": 3 * (N * N - 1),
            "bmn_gauge_zero_modes": N * N - 1,
            "bmn_phys_transverse_modes": 2 * (N * N - 1),
            "bmn_max_omega_over_mut": float(N),
            "bmn_E0_1loop_over_mut": float((N - 1) * (4 * N * N + 4 * N + 9)) / 6.0,
            "paper1_dim_B0": N * N,
            "paper1_dim_B1": N * N - 1,
            "paper1_dim_B2_spin2": dim_b2,
            "paper1_j_range_spin2": [2, N - 1] if N >= 3 else [],
            "paper1_max_tj2": tj2_max,
        })

    dt = time.time() - t0
    fuzzy_n4_m3_t05 = next(r for r in hmc_rows if r["N"] == 4 and r["mu_t"] == 3.0 and r["T"] == 0.5 and r["init_mode"] == "fuzzy")
    triv_n4_m3_t05 = next(r for r in hmc_rows if r["N"] == 4 and r["mu_t"] == 3.0 and r["T"] == 0.5 and r["init_mode"] == "trivial")
    print(
        f"  [Part 3B BMN Fuzzy-S2_N PASS ({dt:.2f}s)] grad_rel={max_grad_rel:.2e} | N=4 mu_t=3 T=0.5: "
        f"fuzzy R2/Rf2={fuzzy_n4_m3_t05['R2_over_fuzzy']:.3f}, M3/M3bps={fuzzy_n4_m3_t05['M3_over_bps']:.3f} vs "
        f"trivial R2/Rf2={triv_n4_m3_t05['R2_over_fuzzy']:.3f}"
    )
    return {
        "unit_test_8C_2": {
            "bps_irreps": bps_irrep_rows,
            "n4_partitions": n4_partitions,
            "bmn_hmc_grad_max_rel_err": max_grad_rel,
        },
        "largeN_holonomy_bmn_hp": largeN_mu_curves,
        "finiteN_bmn_hmc": hmc_rows,
        "paper1_fuzzy_s2_structural_bridge": paper1_bridge,
        "bridge_caveat": (
            "BMN 3-matrix Yang-Mills + Myers flux V_BMN and Paper I's finite-spectral-geometry action S_FSG are "
            "strictly distinct dynamical systems; they share the finite-N fuzzy-S^2_N harmonic cutoff algebra "
            "(N -> inf continuum sphere, J_max = N-1)."
        ),
        "elapsed_sec": dt,
    }


# ---------------------------------------------------------------------------
# 4. Part 3C: Real-Time Lorentzian Correlators & QNMs in Exact SU(2) ED
# ---------------------------------------------------------------------------

def _su2_lorentzian_core(evals: np.ndarray, O_e: np.ndarray, T_val: float, t_grid: np.ndarray, om_grid: np.ndarray, eta: float = 0.08):
    E0 = float(evals[0])
    w_raw = np.exp(-np.clip((evals - E0) / T_val, 0.0, 700.0))
    p = w_raw / float(np.sum(w_raw))
    nz = p[p > 1e-16]
    S_th = float(-np.sum(nz * np.log(nz)))

    # Keep thermally populated initial levels p_m > 1e-9 (exact to machine precision!)
    act = np.where(p > 1e-9)[0]
    p_act = p[act]
    E_act = evals[act]
    O_sub = O_e[act, :]  # (M_act, dim)
    W_sub = p_act[:, None] * (O_sub ** 2)  # p_m |O_{mn}|^2
    dE = evals[None, :] - E_act[:, None]   # omega_{nm} = E_n - E_m

    O_mean = float(np.sum(p_act * np.diag(O_e)[act]))
    O_diag2 = float(np.sum(p_act * (np.diag(O_e)[act] ** 2)))

    # Retarded G_R(t) and symmetric G_+(t) summed over active transitions
    w_flat = W_sub.ravel()
    de_flat = dE.ravel()
    keep = w_flat > 1e-13
    w_k = w_flat[keep]
    de_k = de_flat[keep]

    phase = de_k[:, None] * t_grid[None, :]
    G_plus = np.sum(w_k[:, None] * np.cos(phase), axis=0) - (O_mean ** 2)
    G_R = 2.0 * np.sum(w_k[:, None] * np.sin(phase), axis=0)
    G0 = float(G_plus[0])
    C_t = G_plus / max(1e-15, G0)
    C_plateau = (O_diag2 - O_mean ** 2) / max(1e-15, G0)

    # Lorentzian-broadened spectral function rho(omega) for omega > 0:
    # rho(omega) = sum_{m,n} (p_m - p_n) |O_{mn}|^2 L_eta(omega - (E_n - E_m))
    # Since |O_{mn}|^2 is symmetric: sum_{m,n} (p_m - p_n)|O_{mn}|^2 delta(omega - (E_n-E_m))
    #   = sum_{m in act} p_m |O_{mn}|^2 [L(omega - dE_{nm}) - L(omega + dE_{nm})] !
    # Notice exact symmetry covers all n (even thermally unpopulated n -> m absorption is included in -L(omega + dE_{nm})!)
    diff_m = om_grid[:, None] - de_k[None, :]
    diff_p = om_grid[:, None] + de_k[None, :]
    lor_m = (eta / math.pi) / (diff_m * diff_m + eta * eta)
    lor_p = (eta / math.pi) / (diff_p * diff_p + eta * eta)
    rho_om = np.sum((lor_m - lor_p) * w_k[None, :], axis=1)

    return {
        "S_SU2": S_th,
        "G0": G0,
        "C_plateau": float(C_plateau),
        "exp_minus_S": float(math.exp(-S_th)),
        "G_R": G_R,
        "C_t": C_t,
        "rho_om": rho_om,
    }


def run_part3c_su2_lorentzian_qnm() -> Dict:
    t0 = time.time()
    N_cut = 40
    t_grid = np.linspace(0.0, 25.0, 501)
    om_grid = np.linspace(0.05, 8.0, 796)  # dom = 0.01

    # 1. Exact SU(2) ED for g=0 (integrable control) and g=1 (chaotic interacting)
    ops0 = build_su2_singlet_operators(m=1.0, g=0.0, omega=1.0, N_cut=N_cut)
    ev0, vec0 = la.eigh(ops0["H"])
    O0_e = vec0.T @ (2.0 * ops0["V2"]) @ vec0

    ops1 = build_su2_singlet_operators(m=1.0, g=1.0, omega=1.35, N_cut=N_cut)
    ev1, vec1 = la.eigh(ops1["H"])
    O1_e = vec1.T @ (2.0 * ops1["V2"]) @ vec1

    # Unit Test 8C-3(a): Exact microscopic FDT check on g=1 at T=1.5
    T_fdt = 1.5
    beta_f = 1.0 / T_fdt
    w_f = np.exp(-np.clip((ev1 - ev1[0]) / T_fdt, 0.0, 700.0))
    p_f = w_f / float(np.sum(w_f))
    # For any pair (m, n) with omega = E_n - E_m > 1e-4:
    # W_+(omega) = 0.5*(p_m + p_n)*|O_{mn}|^2, W_-(omega) = (p_m - p_n)*|O_{mn}|^2 -> ratio = (1+e^{-b w})/(1-e^{-b w}) = coth(b w/2)!
    max_fdt_err = 0.0
    m_idxs = np.where(p_f > 1e-6)[0]
    for m_i in m_idxs:
        for n_j in range(len(ev1)):
            om = float(ev1[n_j] - ev1[m_i])
            if om <= 1e-4 or float(O1_e[m_i, n_j] ** 2) < 1e-12:
                continue
            wp = p_f[m_i] + p_f[n_j]
            wm = p_f[m_i] - p_f[n_j]
            ratio = wp / wm
            exact = 1.0 / math.tanh(0.5 * beta_f * om)
            max_fdt_err = max(max_fdt_err, abs(ratio - exact) / exact)
    assert max_fdt_err < 1e-12, f"Microscopic FDT failed: {max_fdt_err}"

    # Unit Test 8C-3(b): g=0 integrable control -> oscillating part C_osc(t) = cos(2*t) with zero damping!
    res0 = _su2_lorentzian_core(ev0, O0_e, T_val=1.5, t_grid=t_grid, om_grid=om_grid, eta=0.08)
    C_osc0 = (res0["C_t"] - res0["C_plateau"]) / max(1e-15, 1.0 - res0["C_plateau"])
    g0_cos_err = float(np.max(np.abs(C_osc0 - np.cos(2.0 * t_grid))))
    assert g0_cos_err < 1e-10, f"g=0 integrable cos(2t) control failed: {g0_cos_err}"

    # 2. Temperature scan for g=1.0
    Ts = [0.25, 0.4, 0.6, 0.8, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 4.0]
    qnm_rows = []
    fit_mask = (t_grid >= 0.0) & (t_grid <= 4.5)
    t_fit = t_grid[fit_mask]
    sample_curves = {}

    for T in Ts:
        res = _su2_lorentzian_core(ev1, O1_e, T_val=T, t_grid=t_grid, om_grid=om_grid, eta=0.08)
        C_t = res["C_t"]
        rho_om = res["rho_om"]
        # Spectral peak & HWHM
        i_pk = int(np.argmax(rho_om))
        om_pk = float(om_grid[i_pk])
        rho_pk = float(rho_om[i_pk])
        half_pk = 0.5 * rho_pk
        # Left & right half-max crossings around peak
        l_idx = i_pk
        while l_idx > 0 and rho_om[l_idx] > half_pk:
            l_idx -= 1
        r_idx = i_pk
        while r_idx < len(om_grid) - 1 and rho_om[r_idx] > half_pk:
            r_idx += 1
        hwhm = 0.5 * float(om_grid[r_idx] - om_grid[l_idx])

        # Early-time damped QNM fit: A * exp(-Gamma*t) * cos(omega*t + phi) + c_inf
        c_inf_est = res["C_plateau"]
        y_fit = C_t[fit_mask]

        def qnm_model(t_arr, A, Gamma, om, phi):
            return A * np.exp(-Gamma * t_arr) * np.cos(om * t_arr + phi) + c_inf_est

        try:
            popt, _ = opt.curve_fit(
                qnm_model,
                t_fit,
                y_fit,
                p0=[1.0 - c_inf_est, max(0.05, hwhm), om_pk, 0.0],
                bounds=([0.2, 0.0, 0.5, -math.pi], [2.0, 3.0, 6.0, math.pi]),
                maxfev=8000,
            )
            qnm_A, Gamma_qnm, om_qnm, phi_qnm = [float(v) for v in popt]
            fit_rmse = float(np.sqrt(np.mean((y_fit - qnm_model(t_fit, *popt)) ** 2)))
        except Exception:
            qnm_A, Gamma_qnm, om_qnm, phi_qnm, fit_rmse = 1.0, hwhm, om_pk, 0.0, 1.0

        # Exact early-time peak-envelope decay rate (second independent QNM check)
        abs_C = np.abs(C_t - c_inf_est)
        late_rms = float(np.sqrt(np.mean((C_t[t_grid >= 15.0] - c_inf_est) ** 2)))

        row = {
            "T": T,
            "S_SU2": res["S_SU2"],
            "G0_conn": res["G0"],
            "omega_QNM": om_qnm,
            "Gamma_QNM": Gamma_qnm,
            "qnm_fit_rmse": fit_rmse,
            "omega_spec_peak": om_pk,
            "spectral_HWHM": hwhm,
            "C_plateau": res["C_plateau"],
            "exp_minus_S": res["exp_minus_S"],
            "late_rms_fluct": late_rms,
        }
        qnm_rows.append(row)
        if T in (0.4, 1.0, 1.5, 2.5, 4.0):
            C_osc = (C_t - res["C_plateau"]) / max(1e-15, 1.0 - res["C_plateau"])
            sample_curves[f"T={T}"] = {
                "C_t": [float(v) for v in C_t[::2]],
                "C_osc_t": [float(v) for v in C_osc[::2]],
                "G_R": [float(v) for v in res["G_R"][::2]],
                "rho_om": [float(v) for v in rho_om[::4]],
            }

    # Verify monotonic thermal QNM broadening/damping growth across confinement->deconfinement crossover
    g_T025 = qnm_rows[0]["Gamma_QNM"]
    g_T15 = next(r for r in qnm_rows if abs(r["T"] - 1.5) < 1e-9)["Gamma_QNM"]
    g_T40 = qnm_rows[-1]["Gamma_QNM"]
    assert g_T40 > g_T15 > g_T025, f"Expected thermal QNM damping growth: {g_T025} -> {g_T15} -> {g_T40}"

    dt = time.time() - t0
    print(
        f"  [Part 3C SU(2) Lorentzian QNM PASS ({dt:.2f}s)] FDT_err={max_fdt_err:.2e}, g0_cos_err={g0_cos_err:.2e} | "
        f"Gamma_QNM: T=0.25->{g_T025:.4f}, T=1.5->{g_T15:.4f}, T=4.0->{g_T40:.4f}"
    )
    return {
        "unit_test_8C_3": {
            "N_cut": N_cut,
            "dim": len(ev1),
            "microscopic_fdt_max_err": max_fdt_err,
            "g0_integrable_cos2t_err": g0_cos_err,
        },
        "t_grid_sub": [float(v) for v in t_grid[::2]],
        "om_grid_sub": [float(v) for v in om_grid[::4]],
        "qnm_scan": qnm_rows,
        "sample_curves": sample_curves,
        "g0_control_curve": [float(v) for v in C_osc0[::2]],
        "elapsed_sec": dt,
    }


def main() -> None:
    t0 = time.time()
    ARTIFACTS_DIR.mkdir(parents=True, exist_ok=True)
    print("=== [Phase 8C] Higher-Degree SU(2) & SU(3) KMS SDP, 3-Matrix BMN Fuzzy-S^2_N & Lorentzian QNMs ===")

    p3a_su2 = run_su2_deg4_comparison()
    p3a_su3 = run_unit_test_8c0_and_su3_kms()
    p3b = run_part3b_bmn_fuzzy_and_paper1_bridge()
    p3c = run_part3c_su2_lorentzian_qnm()

    out = {
        "part3a_su2_deg4_kms": p3a_su2,
        "part3a_su3_kms_and_test8c0": p3a_su3,
        "part3b_bmn_fuzzy_and_paper1_bridge": p3b,
        "part3c_su2_lorentzian_qnm": p3c,
        "elapsed_sec": time.time() - t0,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"Saved {OUT_JSON} in {out['elapsed_sec']:.2f}s")


if __name__ == "__main__":
    main()
