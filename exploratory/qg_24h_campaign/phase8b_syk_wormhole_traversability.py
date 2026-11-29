"""Phase 8B: Finite-N q=4 SYK Two-Sided Gao-Jafferis-Wall Traversable Wormhole,
Sign-Selective Causal Transmission, Throat ANEC Violation, and Dynamic Petz Decoding.

Uses exact D x D operator-state TFD representation (D = 2^{N/2}) across N in {12, 14, 16}:
  - Unit Test 8B-2 (N=12): Exact Clifford anticommutators {L_i, L_j}={R_i, R_j}=delta_ij, {L_i, R_j}=0,
    V_GJW(U_0) = +0.5*U_0, TFD boost invariance, unitarity of exp(igV), zero g=0 leakage,
    zero equal-time t=t_0=0 direct coupling, and linear-response ANEC Ward identity d(dE_R)/dg|_{g=0}.
  - Exp 8B-1: Ensemble causal signal amplitude C_{LR}(t, -t_0; g) and sign-selectivity ratio (+g vs -g)
    across beta in {4.0, 6.0}, t_0 in {2.0, 4.0, 6.0}, and g in [-6, +6].
  - Exp 8B-2: Throat ANEC violation Delta E_R(g) for instantaneous kick and time-smeared pulses.
  - Exp 8B-3: Dynamic parity-even Z_0^L Petz bulk-operator reconstruction fidelity F_Petz, Holevo chi,
    and mutual information I(C : R_sub) vs scrambling time t_0 (documenting parity superselection on odd psi_0^L).

Saves:
  /Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/qg-24h-campaign-2026-11-29/phase8b_pv_syk_wormhole_results.json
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

import numpy as np
import scipy.linalg as la

ARTIFACTS_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/qg-24h-campaign-2026-11-29"
)
OUT_JSON = ARTIFACTS_DIR / "phase8b_pv_syk_wormhole_results.json"


# ---------------------------------------------------------------------------
# Fast Vectorized Jordan-Wigner SYK Builder + Two-Sided D x D Algebra
# ---------------------------------------------------------------------------

def build_syk_fast(N: int) -> Dict:
    M = N // 2
    D = 1 << M
    states = np.arange(D, dtype=np.int64)
    pop = np.zeros(D, dtype=np.int64)
    for q in range(M):
        pop ^= (states >> q) & 1
    F_diag = np.where(pop == 0, 1.0, -1.0)
    even_states = np.where(pop == 0)[0]
    odd_states = np.where(pop == 1)[0]
    inv_even = np.full(D, -1, dtype=np.int64)
    inv_odd = np.full(D, -1, dtype=np.int64)
    inv_even[even_states] = np.arange(len(even_states))
    inv_odd[odd_states] = np.arange(len(odd_states))

    inv_sqrt2 = 1.0 / math.sqrt(2.0)
    psi_flip: List[int] = []
    psi_phase: List[np.ndarray] = []
    for q in range(M):
        z_sgn = np.ones(D, dtype=np.complex128)
        for p in range(q):
            z_sgn *= np.where(((states >> p) & 1) == 1, -1.0, 1.0)
        bm_q = (states >> q) & 1
        psi_flip.append(1 << q)
        psi_phase.append(z_sgn * inv_sqrt2)
        psi_flip.append(1 << q)
        psi_phase.append(z_sgn * (1j * (1.0 - 2.0 * bm_q) * inv_sqrt2))

    # Build sparse source-indexed lookup so left mul (psi_a X)[r, :] = row_phase_a[r] * X[src_a[r], :]!
    # Check: (psi_a)[dst, src] = phase_a[src] where dst = src ^ flip_a => src = dst ^ flip_a!
    row_src = np.array([states ^ psi_flip[a] for a in range(N)], dtype=np.int64)
    row_ph = np.array([psi_phase[a][states ^ psi_flip[a]] for a in range(N)], dtype=np.complex128)
    # Also right mul (X psi_a)[:, c] = sum_k X[:, k] (psi_a)[k, c] => only k = c ^ flip_a contributes with psi_phase[a][c]!
    #WAIT CHECK: (psi_a)[dst=k, src=c] = psi_phase[a][c] where dst = c ^ flip_a! YES!
    col_src = row_src
    col_ph = np.array([psi_phase[a] for a in range(N)], dtype=np.complex128)

    psi_mats = np.zeros((N, D, D), dtype=np.complex128)
    for a in range(N):
        dst = states ^ psi_flip[a]
        psi_mats[a, dst, states] = psi_phase[a]

    quads = list(itertools.combinations(range(N), 4))
    M4 = len(quads)
    D_half = D // 2
    q_ie = np.zeros((M4, D_half), dtype=np.int64)
    q_ve = np.zeros((M4, D_half), dtype=np.complex128)
    q_io = np.zeros((M4, D_half), dtype=np.int64)
    q_vo = np.zeros((M4, D_half), dtype=np.complex128)
    for q_id, (i, j, k, l) in enumerate(quads):
        s1 = states ^ psi_flip[l]
        s2 = s1 ^ psi_flip[k]
        s3 = s2 ^ psi_flip[j]
        s4 = s3 ^ psi_flip[i]
        ph = psi_phase[l] * psi_phase[k][s1] * psi_phase[j][s2] * psi_phase[i][s3]
        q_ie[q_id] = inv_even[s4[even_states]]
        q_ve[q_id] = ph[even_states]
        q_io[q_id] = inv_odd[s4[odd_states]]
        q_vo[q_id] = ph[odd_states]

    return {
        "N": N, "M": M, "D": D, "M4": M4, "D_half": D_half,
        "F_diag": F_diag, "even_states": even_states, "odd_states": odd_states,
        "row_src": row_src, "row_ph": row_ph, "col_src": col_src, "col_ph": col_ph,
        "psi_mats": psi_mats,
        "q_ie": q_ie, "q_ve": q_ve, "q_io": q_io, "q_vo": q_vo,
    }


def draw_syk_H_eig(sys_b: Dict, rng: np.random.Generator) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    N = sys_b["N"]
    D = sys_b["D"]
    M4 = sys_b["M4"]
    D_h = sys_b["D_half"]
    ev_st, od_st = sys_b["even_states"], sys_b["odd_states"]
    q_ie, q_ve, q_io, q_vo = sys_b["q_ie"], sys_b["q_ve"], sys_b["q_io"], sys_b["q_vo"]
    J_vec = rng.normal(0.0, math.sqrt(6.0 / (N ** 3)), size=M4)
    cols = np.arange(D_h, dtype=np.int64)[None, :]

    flat_e = (q_ie * D_h + cols).ravel()
    vals_e = (J_vec[:, None] * q_ve).ravel()
    H_e = (
        np.bincount(flat_e, weights=vals_e.real, minlength=D_h * D_h).reshape(D_h, D_h)
        + 1j * np.bincount(flat_e, weights=vals_e.imag, minlength=D_h * D_h).reshape(D_h, D_h)
    )
    H_e = 0.5 * (H_e + H_e.conj().T)

    flat_o = (q_io * D_h + cols).ravel()
    vals_o = (J_vec[:, None] * q_vo).ravel()
    H_o = (
        np.bincount(flat_o, weights=vals_o.real, minlength=D_h * D_h).reshape(D_h, D_h)
        + 1j * np.bincount(flat_o, weights=vals_o.imag, minlength=D_h * D_h).reshape(D_h, D_h)
    )
    H_o = 0.5 * (H_o + H_o.conj().T)

    ev_e, U_e = la.eigh(H_e)
    ev_o, U_o = la.eigh(H_o)
    ev = np.empty(D, dtype=np.float64)
    U = np.zeros((D, D), dtype=np.complex128)
    ev[even_states := ev_st] = ev_e
    ev[od_st] = ev_o
    U[np.ix_(even_states, even_states)] = U_e
    U[np.ix_(od_st, od_st)] = U_o
    H = np.zeros((D, D), dtype=np.complex128)
    H[np.ix_(ev_st, ev_st)] = H_e
    H[np.ix_(od_st, od_st)] = H_o
    return H, ev, U


def make_V_action(sys_b: Dict, skip_modes: Sequence[int]):
    N = sys_b["N"]
    F_diag = sys_b["F_diag"]
    r_src, r_ph = sys_b["row_src"], sys_b["row_ph"]
    c_src, c_ph = sys_b["col_src"], sys_b["col_ph"]
    carriers = [j for j in range(N) if j not in skip_modes]
    scale = -1j / len(carriers)

    def V_apply(X: np.ndarray) -> np.ndarray:
        FX = F_diag[:, None] * X
        acc = np.zeros_like(X)
        for j in carriers:
            # psi_j (FX) psi_j via 1-sparse row/col gather+scale (O(D^2))
            tmp = r_ph[j][:, None] * FX[r_src[j], :]
            acc += tmp[:, c_src[j]] * c_ph[j][None, :]
        return scale * acc

    def exp_igV(X: np.ndarray, g: float) -> np.ndarray:
        if g == 0.0:
            return X.copy()
        out = X.copy()
        term = X.copy()
        for k in range(1, 55):
            term = (1j * g / k) * V_apply(term)
            out = out + term
            if float(np.max(np.abs(term))) < 1e-15:
                break
        return out

    return V_apply, exp_igV


def evolve_LR(X: np.ndarray, ev: np.ndarray, U: np.ndarray, tL: float, tR: float) -> np.ndarray:
    res = X
    if tL != 0.0:
        EL = (U * np.exp(-1j * ev * tL)[None, :]) @ U.conj().T
        res = EL @ res
    if tR != 0.0:
        ER = (U * np.exp(-1j * ev * tR)[None, :]) @ U.conj().T
        res = res @ ER
    return res


def petz_holevo_from_pair(Y0: np.ndarray, Y1: np.ndarray, D: int, k_R: int) -> Tuple[float, float, float]:
    d_sub = 1 << k_R
    d_env = D // d_sub
    A0 = Y0.reshape(D, d_env, d_sub)
    A1 = Y1.reshape(D, d_env, d_sub)
    s00 = np.einsum("les,let->st", A0, A0.conj())
    s11 = np.einsum("les,let->st", A1, A1.conj())
    s01 = np.einsum("les,let->st", A0, A1.conj())
    s10 = s01.conj().T
    rho_CR = 0.5 * np.block([[s00, s01], [s10, s11]])
    rho_CR = 0.5 * (rho_CR + rho_CR.conj().T)
    rho_R = 0.5 * (s00 + s11)
    rho_R = 0.5 * (rho_R + rho_R.conj().T)

    evR, UR = la.eigh(rho_R)
    inv_sqrt = np.where(evR > 1e-12, 1.0 / np.sqrt(np.maximum(evR, 1e-12)), 0.0)
    Rmh = (UR * inv_sqrt[None, :]) @ UR.conj().T
    S_blks = [[s00, s01], [s10, s11]]
    F_petz = 0.0
    for a in range(2):
        for b in range(2):
            F_petz += 0.25 * float(np.real(np.trace(S_blks[b][a].conj().T @ Rmh @ S_blks[a][b] @ Rmh)))

    def vne(mat: np.ndarray) -> float:
        e = la.eigvalsh(0.5 * (mat + mat.conj().T))
        e = e[e > 1e-15]
        return float(-np.sum(e * np.log(e)))

    chi = vne(rho_R) - 0.5 * (vne(s00) + vne(s11))
    I_CR = math.log(2.0) + vne(rho_R) - vne(rho_CR)
    return float(F_petz), float(chi), float(I_CR)


# ---------------------------------------------------------------------------
# Unit Test 8B-2: Two-Sided Clifford Algebra, Hermiticity, Causality & ANEC Ward
# ---------------------------------------------------------------------------

def run_unit_test_8b2() -> Dict:
    t0 = time.time()
    N = 12
    sys_b = build_syk_fast(N)
    D = sys_b["D"]
    F_diag = sys_b["F_diag"]
    psi = sys_b["psi_mats"]
    r_src, r_ph = sys_b["row_src"], sys_b["row_ph"]
    c_src, c_ph = sys_b["col_src"], sys_b["col_ph"]

    def L_op(j, X):
        return r_ph[j][:, None] * X[r_src[j], :]

    def R_op(j, X):
        return (F_diag[:, None] * X)[:, c_src[j]] * c_ph[j][None, :]

    rng = np.random.default_rng(820)
    X_rnd = rng.normal(size=(D, D)) + 1j * rng.normal(size=(D, D))
    max_ll_err = 0.0
    max_rr_err = 0.0
    max_lr_err = 0.0
    max_sparse_err = 0.0
    for i in range(N):
        max_sparse_err = max(max_sparse_err, float(np.max(np.abs(L_op(i, X_rnd) - psi[i] @ X_rnd))))
        for j in range(N):
            tgt = X_rnd if i == j else np.zeros_like(X_rnd)
            max_ll_err = max(max_ll_err, float(np.max(np.abs(L_op(i, L_op(j, X_rnd)) + L_op(j, L_op(i, X_rnd)) - tgt))))
            max_rr_err = max(max_rr_err, float(np.max(np.abs(R_op(i, R_op(j, X_rnd)) + R_op(j, R_op(i, X_rnd)) - tgt))))
            max_lr_err = max(max_lr_err, float(np.max(np.abs(L_op(i, R_op(j, X_rnd)) + R_op(j, L_op(i, X_rnd))))))
    assert max(max_sparse_err, max_ll_err, max_rr_err, max_lr_err) < 1e-13

    H, ev, U = draw_syk_H_eig(sys_b, rng)
    U0 = (np.eye(D, dtype=np.complex128) + 1j * np.diag(F_diag)) / math.sqrt(2.0)
    beta = 4.0
    w_t = np.exp(-0.5 * beta * (ev - ev[0]))
    Z = float(np.sum(np.exp(-beta * (ev - ev[0]))))
    X_tfd = ((U * w_t[None, :]) @ U.conj().T / math.sqrt(Z)) @ U0

    boost_err = float(la.norm(H @ X_tfd - X_tfd @ H))
    V_apply, exp_igV = make_V_action(sys_b, skip_modes=(0,))
    V_u0_err = float(la.norm(V_apply(U0) - 0.5 * U0))
    unit_err = float(abs(np.real(np.vdot(exp_igV(X_tfd, 3.5), exp_igV(X_tfd, 3.5))) - 1.0))
    assert max(boost_err, V_u0_err, unit_err) < 1e-13

    # Exact causality checks: (a) g=0 identically 0; (b) t=t0=0 identically 0 for any g when 0 not in K
    Xt0_4 = evolve_LR(psi[0] @ evolve_LR(X_tfd, ev, U, -4.0, 0.0), ev, U, 4.0, 0.0)
    c0_err = 0.0
    for t_c in (0.0, 2.0, 5.0):
        R0_t_bra = evolve_LR(R_op(0, evolve_LR(X_tfd, ev, U, 0.0, t_c)), ev, U, 0.0, -t_c)
        c0_err = max(c0_err, abs(float(2.0 * np.real(np.vdot(R0_t_bra, Xt0_4)))))
    X00_g = exp_igV(psi[0] @ X_tfd, 4.0)
    bra_g = exp_igV(X_tfd, 4.0)
    direct_00_err = abs(float(2.0 * np.real(np.vdot(R_op(0, bra_g), X00_g))))
    assert max(c0_err, direct_00_err) < 1e-13

    # Linear-response ANEC Ward identity at t1 = 0.8:
    # d/dg|_{g=0} <TFD| e^{-ig V(t1)} H_R e^{ig V(t1)} |TFD> = +0.5 * d/dt1 <TFD| V(t1) |TFD> < 0!
    t1 = 0.8
    eps_g = 1e-5
    def dER_fn(gv: float, t_val: float) -> float:
        Xt = evolve_LR(exp_igV(evolve_LR(X_tfd, ev, U, t_val, t_val), gv), ev, U, -t_val, -t_val)
        return float(np.real(np.trace(Xt.conj().T @ Xt @ H) - np.trace(X_tfd.conj().T @ X_tfd @ H)))

    num_dER_dg = (dER_fn(eps_g, t1) - dER_fn(-eps_g, t1)) / (2.0 * eps_g)
    eps_t = 1e-5
    def exp_V_t(t_val: float) -> float:
        Vt = evolve_LR(V_apply(evolve_LR(X_tfd, ev, U, t_val, t_val)), ev, U, -t_val, -t_val)
        return float(np.real(np.vdot(X_tfd, Vt)))

    num_dV_dt = 0.5 * (exp_V_t(t1 + eps_t) - exp_V_t(t1 - eps_t)) / (2.0 * eps_t)
    anec_ward_err = abs(num_dER_dg - num_dV_dt)
    assert num_dER_dg < -1e-3 and anec_ward_err < 1e-9

    # Also document fermion-parity superselection on single Majorana psi_0^L vs parity-even Z0^L in Petz k_R=1
    Y0_g4 = evolve_LR(exp_igV(X_tfd, 4.0), ev, U, 0.0, 5.5)
    Y1_odd = math.sqrt(2.0) * evolve_LR(exp_igV(Xt0_4, 4.0), ev, U, 0.0, 5.5)
    F_odd_k1, _, _ = petz_holevo_from_pair(Y0_g4, Y1_odd, D, k_R=1)
    assert abs(F_odd_k1 - 0.5) < 1e-2

    dt = time.time() - t0
    print(
        f"  [Unit Test 8B-2 PASS ({dt:.2f}s)] Clifford_err={max(max_ll_err, max_rr_err, max_lr_err):.2e} "
        f"| V_U0_err={V_u0_err:.2e} | boost_err={boost_err:.2e} | c0_err={c0_err:.2e} "
        f"| ANEC_Ward(slope={num_dER_dg:.5f}, err={anec_ward_err:.2e}) | odd_Maj_F_k1={F_odd_k1:.4f}"
    )
    return {
        "max_sparse_op_err": max_sparse_err,
        "clifford_LL_err": max_ll_err,
        "clifford_RR_err": max_rr_err,
        "clifford_LR_err": max_lr_err,
        "boost_invariance_err": boost_err,
        "V_U0_eigen_err": V_u0_err,
        "unitarity_err": unit_err,
        "causality_g0_err": c0_err,
        "zero_direct_leakage_err": direct_00_err,
        "anec_ward_slope_g0": num_dER_dg,
        "anec_ward_rel_identity_err": anec_ward_err,
        "odd_majorana_superselection_F_k1": F_odd_k1,
        "elapsed_sec": dt,
    }


# ---------------------------------------------------------------------------
# Parallel Disorder Worker Across (N in 12, 14, 16)
# ---------------------------------------------------------------------------

def _syk_wh_worker(args: Tuple) -> List[Dict]:
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["OMP_NUM_THREADS"] = "1"
    (sys_b, seed_base, n_draws, betas, t0_list, g_list, ts_grid, t0_petz_grid, g_petz_list) = args
    N, D = sys_b["N"], sys_b["D"]
    F_diag = sys_b["F_diag"]
    psi0 = sys_b["psi_mats"][0]
    Z0 = -2j * (psi0 @ sys_b["psi_mats"][1])
    P_p = 0.5 * (np.eye(D, dtype=np.complex128) + Z0)
    P_m = 0.5 * (np.eye(D, dtype=np.complex128) - Z0)
    r_src, r_ph = sys_b["row_src"], sys_b["row_ph"]
    c_src, c_ph = sys_b["col_src"], sys_b["col_ph"]
    U0 = (np.eye(D, dtype=np.complex128) + 1j * np.diag(F_diag)) / math.sqrt(2.0)

    def L0(X):
        return r_ph[0][:, None] * X[r_src[0], :]

    def R0(X):
        return (F_diag[:, None] * X)[:, c_src[0]] * c_ph[0][None, :]

    V_1, expV_1 = make_V_action(sys_b, skip_modes=(0,))
    V_2, expV_2 = make_V_action(sys_b, skip_modes=(0, 1))

    rng = np.random.default_rng(seed_base)
    records = []
    t1_smear = (0.5, 1.0, 1.5)
    t1_single = 0.8

    for _ in range(n_draws):
        H, ev, U = draw_syk_H_eig(sys_b, rng)
        rec_b = {}
        for beta in betas:
            w_t = np.exp(-0.5 * beta * (ev - ev[0]))
            Z = float(np.sum(np.exp(-beta * (ev - ev[0]))))
            X_tfd = ((U * w_t[None, :]) @ U.conj().T / math.sqrt(Z)) @ U0
            E0_R = float(np.real(np.trace(X_tfd.conj().T @ X_tfd @ H)))

            # Exp 8B-1: C_LR(t, -t0; g) across t0_list and g_list
            clr_by_t0 = {}
            for t0_v in t0_list:
                Xt0 = evolve_LR(L0(evolve_LR(X_tfd, ev, U, -t0_v, 0.0)), ev, U, t0_v, 0.0)
                clr_g = {}
                for gv in g_list:
                    Xt0_g = expV_1(Xt0, gv)
                    bra_g = expV_1(X_tfd, gv)
                    vals = []
                    for tv in ts_grid:
                        tmp = evolve_LR(bra_g, ev, U, 0.0, float(tv))
                        R0_bra = evolve_LR(R0(tmp), ev, U, 0.0, -float(tv))
                        vals.append(float(2.0 * np.real(np.vdot(R0_bra, Xt0_g))))
                    clr_g[str(gv)] = vals
                clr_by_t0[str(t0_v)] = clr_g

            # Exp 8B-2: ANEC dE_R (single kick + time-smeared 3-slice V_bar) on beta=6.0 primarily (or both!)
            anec_kick = {}
            anec_smear = {}
            X_t1_s = evolve_LR(X_tfd, ev, U, t1_single, t1_single)
            # Smeared Hermitian operator action: V_bar(X) = 1/3 sum_{t_k} e^{+i(HL+HR)t_k} V e^{-i(HL+HR)t_k}(X)
            def expV_smear(X_in: np.ndarray, gv: float) -> np.ndarray:
                if gv == 0.0:
                    return X_in.copy()
                def Vbar(Z_in: np.ndarray) -> np.ndarray:
                    acc = np.zeros_like(Z_in)
                    for tk in t1_smear:
                        acc += evolve_LR(V_1(evolve_LR(Z_in, ev, U, tk, tk)), ev, U, -tk, -tk)
                    return acc / len(t1_smear)
                out = X_in.copy(); term = X_in.copy()
                for k in range(1, 50):
                    term = (1j * gv / k) * Vbar(term)
                    out = out + term
                    if float(np.max(np.abs(term))) < 1e-14:
                        break
                return out

            for gv in g_list:
                Xg_k = evolve_LR(expV_1(X_t1_s, gv), ev, U, -t1_single, -t1_single)
                anec_kick[str(gv)] = float(np.real(np.trace(Xg_k.conj().T @ Xg_k @ H))) - E0_R
                Xg_s = expV_smear(X_tfd, gv)
                anec_smear[str(gv)] = float(np.real(np.trace(Xg_s.conj().T @ Xg_s @ H))) - E0_R

            # Exp 8B-3: Dynamic Petz & Holevo vs t0 (for parity-even Z0^L on carriers K={2..N-1}, readout at t = t0 + 1.5)
            petz_by_g = {}
            if abs(beta - 4.0) < 1e-6:
                for gv in g_petz_list:
                    rows_p = []
                    for t0_p in t0_petz_grid:
                        t_read = t0_p + 1.5
                        Zp = evolve_LR(P_p @ evolve_LR(X_tfd, ev, U, -t0_p, 0.0), ev, U, t0_p, 0.0)
                        Zm = evolve_LR(P_m @ evolve_LR(X_tfd, ev, U, -t0_p, 0.0), ev, U, t0_p, 0.0)
                        Zp /= math.sqrt(max(1e-15, float(np.real(np.vdot(Zp, Zp)))))
                        Zm /= math.sqrt(max(1e-15, float(np.real(np.vdot(Zm, Zm)))))
                        Yp = evolve_LR(expV_2(Zp, gv), ev, U, 0.0, t_read)
                        Ym = evolve_LR(expV_2(Zm, gv), ev, U, 0.0, t_read)
                        F1, chi1, I1 = petz_holevo_from_pair(Yp, Ym, D, k_R=1)
                        F2, chi2, I2 = petz_holevo_from_pair(Yp, Ym, D, k_R=2)
                        rows_p.append({"t0": t0_p, "F1": F1, "chi1": chi1, "I1": I1, "F2": F2, "chi2": chi2, "I2": I2})
                    petz_by_g[str(gv)] = rows_p

            rec_b[str(beta)] = {
                "clr_by_t0": clr_by_t0,
                "anec_kick": anec_kick,
                "anec_smear": anec_smear,
                "petz_by_g": petz_by_g,
            }
        records.append(rec_b)
    return records


def run_wormhole_campaign() -> Dict:
    t0 = time.time()
    configs = [(12, 24), (14, 12), (16, 6)]
    betas = [4.0, 6.0]
    t0_list = [2.0, 4.0, 6.0]
    g_list = [-6.0, -4.0, -3.0, -2.0, -1.0, 0.0, 1.0, 2.0, 3.0, 4.0, 6.0]
    ts_grid = np.linspace(0.0, 12.0, 49)
    t0_petz_grid = [0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0]
    g_petz_list = [-4.0, -2.0, 0.0, 2.0, 4.0]

    n_workers = min(8, os.cpu_count() or 6)
    by_N = {}

    for N, total_draws in configs:
        tN = time.time()
        sys_b = build_syk_fast(N)
        chunk = max(1, (total_draws + n_workers - 1) // n_workers)
        tasks = []
        rem = total_draws
        seed_idx = 0
        while rem > 0:
            nd = min(chunk, rem)
            tasks.append((sys_b, 8500 + 100 * N + seed_idx, nd, betas, t0_list, g_list, ts_grid, t0_petz_grid, g_petz_list))
            rem -= nd
            seed_idx += 1

        all_recs = []
        with concurrent.futures.ProcessPoolExecutor(max_workers=min(n_workers, len(tasks))) as pool:
            for batch in pool.map(_syk_wh_worker, tasks):
                all_recs.extend(batch)
        assert len(all_recs) == total_draws

        # Aggregate disorder averages and standard errors cleanly
        agg_b = {}
        for beta in betas:
            bk = str(beta)
            # Exp 8B-1 aggregation
            clr_agg = {}
            selectivity_summary = {}
            for t0_v in t0_list:
                tk = str(t0_v)
                g_curves = {}
                for gv in g_list:
                    gk = str(gv)
                    arr = np.array([r[bk]["clr_by_t0"][tk][gk] for r in all_recs], dtype=np.float64)
                    mean_c = np.mean(arr, axis=0)
                    se_c = np.std(arr, axis=0, ddof=1) / math.sqrt(total_draws)
                    pk_idx = int(np.argmax(np.abs(mean_c)))
                    g_curves[gk] = {
                        "mean": mean_c.tolist(),
                        "se": se_c.tolist(),
                        "peak_abs": float(abs(mean_c[pk_idx])),
                        "peak_se": float(se_c[pk_idx]),
                        "peak_signed": float(mean_c[pk_idx]),
                        "t_peak": float(ts_grid[pk_idx]),
                    }
                clr_agg[tk] = g_curves
                selectivity_summary[tk] = {
                    f"ratio_g{int(g_p)}": float(g_curves[str(g_p)]["peak_abs"] / max(1e-12, g_curves[str(-g_p)]["peak_abs"]))
                    for g_p in (2.0, 3.0, 4.0, 6.0)
                }

            # Exp 8B-2 aggregation
            anec_k = {}
            anec_s = {}
            for gv in g_list:
                gk = str(gv)
                ak = np.array([r[bk]["anec_kick"][gk] for r in all_recs], dtype=np.float64)
                asm = np.array([r[bk]["anec_smear"][gk] for r in all_recs], dtype=np.float64)
                anec_k[gk] = {"mean": float(np.mean(ak)), "se": float(np.std(ak, ddof=1) / math.sqrt(total_draws))}
                anec_s[gk] = {"mean": float(np.mean(asm)), "se": float(np.std(asm, ddof=1) / math.sqrt(total_draws))}

            # Exp 8B-3 Petz aggregation
            petz_agg = {}
            if abs(beta - 4.0) < 1e-6:
                for gv in g_petz_list:
                    gk = str(gv)
                    rows_out = []
                    for ti, t0_p in enumerate(t0_petz_grid):
                        row_d = {"t0": t0_p}
                        for key_m in ("F1", "chi1", "I1", "F2", "chi2", "I2"):
                            vals = np.array([r[bk]["petz_by_g"][gk][ti][key_m] for r in all_recs], dtype=np.float64)
                            row_d[f"{key_m}_mean"] = float(np.mean(vals))
                            row_d[f"{key_m}_se"] = float(np.std(vals, ddof=1) / math.sqrt(total_draws))
                        rows_out.append(row_d)
                    petz_agg[gk] = rows_out

            agg_b[bk] = {
                "clr_by_t0": clr_agg,
                "sign_selectivity_ratios": selectivity_summary,
                "anec_kick_t1_08": anec_k,
                "anec_smeared_pulse": anec_s,
                "petz_decoding_vs_t0": petz_agg,
            }

        # Verify physical wormhole signatures at N
        b6_t4 = agg_b["6.0"]["clr_by_t0"]["4.0"]
        assert b6_t4["4.0"]["peak_abs"] > b6_t4["-4.0"]["peak_abs"], f"Sign selectivity failed at N={N}: +4={b6_t4['4.0']['peak_abs']} vs -4={b6_t4['-4.0']['peak_abs']}"
        assert b6_t4["0.0"]["peak_abs"] < 1e-13
        assert agg_b["6.0"]["anec_smeared_pulse"]["2.0"]["mean"] < 0.0 and agg_b["6.0"]["anec_smeared_pulse"]["-2.0"]["mean"] > 0.0
        p4_t1 = agg_b["4.0"]["petz_decoding_vs_t0"]["4.0"][1]  # t0 = 1.0
        pm4_t1 = agg_b["4.0"]["petz_decoding_vs_t0"]["-4.0"][1]
        assert p4_t1["F1_mean"] > pm4_t1["F1_mean"], f"Petz wormhole decoding failed at N={N}"

        dtN = time.time() - tN
        print(
            f"  [SYK N={N}, draws={total_draws} PASS ({dtN:.2f}s)] beta=6 t0=4: "
            f"|C_LR(+4)|={b6_t4['4.0']['peak_abs']:.4f} vs |C_LR(-4)|={b6_t4['-4.0']['peak_abs']:.4f} "
            f"(ratio={agg_b['6.0']['sign_selectivity_ratios']['4.0']['ratio_g4']:.2f}x) | "
            f"ANEC_smear(+2={agg_b['6.0']['anec_smeared_pulse']['2.0']['mean']:+.4f}, -2={agg_b['6.0']['anec_smeared_pulse']['-2.0']['mean']:+.4f}) | "
            f"Petz(t0=1: g+4={p4_t1['F1_mean']:.4f}, g-4={pm4_t1['F1_mean']:.4f})"
        )
        by_N[str(N)] = {"N": N, "n_draws": total_draws, "by_beta": agg_b, "elapsed_sec": dtN}

    return {
        "betas": betas,
        "t0_list": t0_list,
        "g_list": g_list,
        "ts_grid": ts_grid.tolist(),
        "t0_petz_grid": t0_petz_grid,
        "by_N": by_N,
        "elapsed_sec": time.time() - t0,
    }


def main() -> None:
    t0 = time.time()
    ARTIFACTS_DIR.mkdir(parents=True, exist_ok=True)
    print("=== [Phase 8B] Two-Sided SYK GJW Traversable Wormhole, ANEC & Dynamic Petz ===")

    ut = run_unit_test_8b2()
    wh = run_wormhole_campaign()

    out = {
        "unit_test_8B_2": ut,
        "traversable_wormhole": wh,
        "elapsed_sec": time.time() - t0,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"Saved {OUT_JSON} in {out['elapsed_sec']:.2f}s")


if __name__ == "__main__":
    main()
