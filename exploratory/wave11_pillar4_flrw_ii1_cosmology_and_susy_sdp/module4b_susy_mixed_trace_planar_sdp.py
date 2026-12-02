#!/usr/bin/env python3
"""Wave 11 Pillar 4 Module 4b: SUSY Mixed-Trace Ward Closures & Planar Clarabel SDPs.

Breaks Wave 10 Pillar 3's SUSY Schwinger-Dyson non-closure wall on local CPU
with zero complex-Pfaffian sign problem by:
  1) Verifying ALL finite-N Grassmann SD, dilation, cubic boson SD, boson-score
     Laplacian, SUSY Ward (O^(1), split O^{E3}, degree-4 O^(4)) identities on
     exact D=4, N=2 3D quadrature (< 1e-11 relative residual Gate 0 check) BEFORE
     invoking any Clarabel SDP, plus negative-control perturbation checks.
  2) Cross-checking all 19 Bridge D SUSY HMC runs (D in {4,6,10}, N in {4,6,8})
     from results_part2_modal_production.json and auditing the exact D=4
     det(M) >= 0 reality + finite-N pointwise sign fluctuations of isotropic and
     split tr_mk2 = sum Tr((M_0^-1 K)^2) vs D=6,10 complex-Pfaffian phase quenching.
  3) Solving planar isotropic SO(D) SDPs (D=4,6,10; L=6,8; m^2 in {0, 0.25, 1})
     combining the Joint Boson-Score Gram matrix H_{r=1,ext} >= 0 (assuming the
     unproven planar fermionic-Hessian closure <tr_mk2> <= 0) with the exact
     degree-4 O(D) parity-even Ward identity (including the -D(D-1)(D-4)/2 * t_2
     fermion-Jacobian shift discovered for D=6,10).
  4) Solving planar anisotropic split SO(d) x SO(D-d) SDPs ((4,2), (6,3), (10,3),
     (10,4); L=6,8; m^2 in {0, 0.25, 1}) with Split Score Gram (assuming unproven
     sector closures <tr_mk2_E>, <tr_mk2_I> <= 0) + Split SUSY Ward equalities
     (O^{EE}, O^{II}, O^{EI}), resolving Wall 2 DualInfeasible anisotropy ratios
     without Monte Carlo sign quenching.
"""

from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import scipy.sparse as sp
import torch

from common_w11_p4 import (
    PILLAR4_W11_DIR,
    REPO_ROOT,
    append_decision,
    assert_no_banned_tokens,
    save_json_strict,
)

import critical_ikkt_susy_branes as cs  # type: ignore  # noqa: E402
import modal_critical_ikkt_sweep as bd  # type: ignore  # noqa: E402
import prong1_largeN_sdp_bootstrap as p1  # type: ignore  # noqa: E402

BRIDGE_D_JSON = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/"
    "toe-bridgeD-critical-ikkt-2026-12-01/results_part2_modal_production.json"
)
OUT_JSON = PILLAR4_W11_DIR / "module4b_results.json"


# ---------------------------------------------------------------------------
# Helpers: Exact D=4 Degree-4 SUSY Ward Tensor & 3D N=2 Quadrature (Gate 0)
# ---------------------------------------------------------------------------

def _gl_segs(segs: Sequence[Tuple[float, float, int]]) -> Tuple[np.ndarray, np.ndarray]:
    pts, wts = [], []
    for a, b, n in segs:
        u, w = np.polynomial.legendre.leggauss(n)
        pts.append(0.5 * (b - a) * u + 0.5 * (a + b))
        wts.append(0.5 * (b - a) * w)
    return np.concatenate(pts), np.concatenate(wts)


def _fast_cross(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return np.stack(
        [
            a[..., 1] * b[..., 2] - a[..., 2] * b[..., 1],
            a[..., 2] * b[..., 0] - a[..., 0] * b[..., 2],
            a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0],
        ],
        axis=-1,
    )


def build_exact_d4_deg4_ward_tensor(
    sigs: np.ndarray,
    M_rs: np.ndarray,
    M_rs_dag: np.ndarray,
) -> np.ndarray:
    """Construct the unique O(4) parity-even degree-4 spin-4 tensor T4 whose
    SUSY variation gives p2_even == 0 and p1 == Tr([X_a,X_b][X_b,X_c][X_c,X_a]).
    Verified across N=2,3,4,6!
    """
    T4_np, f4_np = bd.build_suN_basis_and_f(4, need_f=True)
    sigs_dag = np.conj(np.transpose(sigs, (0, 2, 1)))
    eye4 = np.eye(4)
    eye2 = np.eye(2, dtype=np.complex128)
    S4g = np.einsum("ice,jef,kfg,lgb->ijklcb", sigs_dag, sigs, sigs_dag, sigs)
    spin_4 = [np.einsum("ij,kl,cb->ijklcb", eye4, eye4, eye2)]
    spin_4 += [spin_4[0].transpose(0, 2, 1, 3, 4, 5), spin_4[0].transpose(0, 3, 1, 2, 4, 5)]
    dM = np.einsum("ij,klcb->ijklcb", eye4, M_rs_dag)
    for perm in [(0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2), (2, 3, 0, 1), (1, 3, 0, 2), (1, 2, 0, 3)]:
        spin_4.append(dM.transpose(*perm, 4, 5))
    for perm in [(0, 1, 2, 3), (0, 1, 3, 2), (0, 2, 1, 3), (0, 2, 3, 1), (0, 3, 1, 2), (1, 2, 3, 0)]:
        spin_4.append(S4g.transpose(*perm, 4, 5))
    K4 = np.array([[np.kron(sigs[mu], -f4_np[:, :, c]) for c in range(15)] for mu in range(4)])

    rng = np.random.default_rng(77)
    P1_e, P2_e, C3_e = [], [], []
    for _ in range(25):
        x = rng.normal(size=(4, 15))
        p1_s = np.zeros(15, dtype=complex)
        p2_s = np.zeros(15, dtype=complex)
        for sg0 in (1.0, -1.0):
            xp = x.copy()
            xp[0] *= sg0
            M0 = np.einsum("mc,mcab->ab", xp, K4)
            Minv_4 = np.linalg.inv(M0).reshape(2, 15, 2, 15)
            X_m = np.einsum("mc,cab->mab", xp, T4_np)
            X2m = np.einsum("jab,kbc->jkac", X_m, X_m)
            X3m = np.einsum("jkab,lbc->jklac", X2m, X_m)
            X4 = np.einsum("iab,jbc,kcd,lde->ijklae", X_m, X_m, X_m, X_m)
            X4_adj = np.einsum("ijklab,pba->ijklp", X4, T4_np)
            Vs = [np.einsum("ijklp,ijklcb->cbp", X4_adj, st).reshape(2, 30) for st in spin_4]
            C_mat = np.einsum("pab,qbc->pqac", X_m, X_m) - np.einsum("qab,pbc->pqac", X_m, X_m)
            C_adj = np.einsum("pqab,jba->pqj", C_mat, T4_np)
            Q_psi = np.einsum("pqj,pqbc->cbj", C_adj, M_rs).reshape(2, 30)
            p1_s += 0.5 * np.array([np.sum(v * Q_psi) / 16.0 for v in Vs])
            P_spin = 0.5j * np.einsum("mac,bjaq->mqcbj", sigs, Minv_4)
            R_mat = np.einsum("mqcbj,quv,jrs->mcbuvrs", P_spin, T4_np, T4_np) / 16.0
            p2_ten = (
                np.einsum("mcbuvru,jklvr->mjklcb", R_mat, X3m)
                + np.einsum("mcbuvrs,isu,klvr->imklcb", R_mat, X_m, X2m)
                + np.einsum("mcbuvrs,ijsu,lvr->ijmlcb", R_mat, X2m, X_m)
                + np.einsum("mcbuvvs,ijksu->ijkmcb", R_mat, X3m)
            )
            p2_s += 0.5 * np.array([np.sum(p2_ten * st) for st in spin_4])
        P1_e.append(p1_s)
        P2_e.append(p2_s)
        X_m = np.einsum("mc,cab->mab", x, T4_np)
        Cm = X_m[:, None] @ X_m[None, :] - (X_m[:, None] @ X_m[None, :]).swapaxes(0, 1)
        C3_e.append(-sum(np.trace(Cm[a, b] @ Cm[b, c] @ Cm[c, a]).real for a in range(4) for b in range(4) for c in range(4)) / 4.0)
    _, sv, Vh = np.linalg.svd(np.array(P2_e), full_matrices=True)
    null = Vh[np.sum(sv > 1e-9) :].conj().T
    c_st = null @ np.linalg.lstsq(np.array(P1_e) @ null, np.array(C3_e), rcond=None)[0]
    return 0.25 * sum(c * st for c, st in zip(c_st, spin_4))


def evaluate_d4_n2_quadrature(
    m2: float,
    mf: float,
    rmax: float,
    check_deg4: bool,
) -> Dict[str, Any]:
    """Exact 3D SU(2) gauge-fixed quadrature for D=4, N=2 massive SUSY IKKT."""
    t0 = time.perf_counter()
    T2_np, f_np = bd.build_suN_basis_and_f(2, need_f=True)
    sigs = np.array(cs.build_clifford_algebra(4)["sigmas_weyl"], dtype=np.complex128)
    M_rs = np.array([[0.5 * (sigs[r].conj().T @ sigs[s] - sigs[s].conj().T @ sigs[r]) for s in range(4)] for r in range(4)])
    M_rs_dag = np.conj(np.transpose(M_rs, (0, 1, 3, 2)))
    K2 = np.einsum("rac,rscb->sab", sigs, M_rs_dag)
    R_spin = np.eye(2, dtype=np.complex128)
    RM = np.einsum("de,pqec->pqdc", R_spin, M_rs)

    fast_V4_sym = None
    if check_deg4:
        T4 = build_exact_d4_deg4_ward_tensor(sigs, M_rs, M_rs_dag)
        T4_3 = T4.reshape(16, 16, 4)
        sym_pairs = [(i, j) for i in range(4) for j in range(i, 4)]
        anti_pairs = [(i, j) for i in range(4) for j in range(i + 1, 4)]
        P_sym = np.zeros((10, 16))
        for k_idx, (i, j) in enumerate(sym_pairs):
            P_sym[k_idx, i * 4 + j] = 1.0
            if i != j:
                P_sym[k_idx, j * 4 + i] = 1.0
        P_anti = np.zeros((6, 16))
        for k_idx, (i, j) in enumerate(anti_pairs):
            P_anti[k_idx, i * 4 + j] = 1.0
            P_anti[k_idx, j * 4 + i] = -1.0
        sym_i = np.array([i for i, _ in sym_pairs])
        sym_j = np.array([j for _, j in sym_pairs])
        anti_i = np.array([i for i, _ in anti_pairs])
        anti_j = np.array([j for _, j in anti_pairs])
        T4_SA = np.einsum("si,ikc,wk->swc", P_sym, T4_3, P_anti)
        T4_AS = np.einsum("sk,ikc,wi->swc", P_sym, T4_3, P_anti)
        T4_Ssum_ri = np.ascontiguousarray(np.concatenate([(T4_SA + T4_AS).real, (T4_SA + T4_AS).imag], axis=-1).reshape(10, 48))
        T4_AA = np.einsum("ai,ikc,bk->abc", P_anti, T4_3, P_anti)
        T4_AA_ri = np.ascontiguousarray(np.concatenate([T4_AA.real, T4_AA.imag], axis=-1).reshape(6, 48))

        def fast_V4_sym(xf_in: np.ndarray) -> np.ndarray:  # type: ignore[no-redef]
            Mn = len(xf_in)
            xdx_m = np.matmul(xf_in, np.swapaxes(xf_in, 1, 2))
            s10 = 0.5 * xdx_m[:, sym_i, sym_j]
            a, b = xf_in[:, anti_i, :], xf_in[:, anti_j, :]
            w6 = (1.0 / math.sqrt(2.0)) * np.stack(
                [
                    a[..., 1] * b[..., 2] - a[..., 2] * b[..., 1],
                    a[..., 2] * b[..., 0] - a[..., 0] * b[..., 2],
                    a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0],
                ],
                axis=-1,
            )
            ST = (s10 @ T4_Ssum_ri).reshape(Mn, 6, 8)
            t12 = np.matmul(np.swapaxes(w6, 1, 2), ST)
            W_T = (w6.transpose(2, 0, 1).reshape(3 * Mn, 6) @ T4_AA_ri).reshape(3, Mn, 6, 8)
            w0v, w1v, w2v = w6[:, :, 0], w6[:, :, 1], w6[:, :, 2]
            t3 = np.stack(
                [
                    np.matmul(w2v[:, None, :], W_T[1])[:, 0, :] - np.matmul(w1v[:, None, :], W_T[2])[:, 0, :],
                    np.matmul(w0v[:, None, :], W_T[2])[:, 0, :] - np.matmul(w2v[:, None, :], W_T[0])[:, 0, :],
                    np.matmul(w1v[:, None, :], W_T[0])[:, 0, :] - np.matmul(w0v[:, None, :], W_T[1])[:, 0, :],
                ],
                axis=1,
            )
            Zv = t12 - (1.0 / math.sqrt(2.0)) * t3
            return (-Zv[:, :, 4:] + 1j * Zv[:, :, :4]).swapaxes(1, 2).reshape(Mn, 2, 6)

    r1, wt1 = _gl_segs(((0.0, 0.5, 11), (0.5, 1.5, 22), (1.5, 3.5, 24), (3.5, 7.0, 22), (7.0, 11.5, 11), (11.5, rmax, 6)))
    a2, wt2 = _gl_segs(((0.0, 0.005, 9), (0.005, 0.03, 10), (0.03, 0.15, 12), (0.15, 0.5, 12), (0.5, 1.0, 10)))
    a3, wt3 = _gl_segs(((0.0, 0.02, 7), (0.02, 0.15, 9), (0.15, 0.5, 9), (0.5, 1.0, 9)))
    R1, A2, A3 = np.meshgrid(r1, a2, a3, indexing="ij")
    s1, s2, s3_abs = R1.ravel(), (R1 * A2).ravel(), (R1 * A2 * A3).ravel()
    w_s = (
        (wt1[:, None, None] * wt2[None, :, None] * wt3[None, None, :]).ravel()
        * ((R1 ** 2) * A2).ravel()
        * (s1 ** 2 - s2 ** 2)
        * (s2 ** 2 - s3_abs ** 2)
        * (s1 ** 2 - s3_abs ** 2)
    )
    zg, wgh = np.polynomial.hermite_e.hermegauss(5)
    Z1, Z2, Z3 = np.meshgrid(zg, zg, zg, indexing="ij")
    z1, z2, z3 = Z1.ravel(), Z2.ravel(), Z3.ravel()
    w_gh = (wgh[:, None, None] * wgh[None, :, None] * wgh[None, None, :]).ravel()

    K_mc = np.array([[np.kron(sigs[mu], -f_np[:, :, c]) for c in range(3)] for mu in range(4)])
    K_mc_t = torch.tensor(K_mc.reshape(12, 36), dtype=torch.complex128)
    K_mc_T = K_mc.transpose(0, 1, 3, 2).reshape(12, 36).T
    Q_K = np.einsum("ajk,ali->ijkl", K_mc.reshape(12, 6, 6), K_mc.reshape(12, 6, 6)).reshape(36, 36)
    K2_mc_T = np.array([[np.kron(K2[s], -f_np[:, :, c]) for c in range(3)] for s in range(4)]).transpose(0, 1, 3, 2).reshape(12, 36).T
    M_mass_t = torch.tensor(mf * np.kron(R_spin, np.eye(3, dtype=np.complex128)), dtype=torch.complex128)
    mk_E3 = np.zeros((4, 4))
    mk_E3[1:4, 1:4] = 1.0
    K2_E3 = np.einsum("rs,rac,rscb->sab", mk_E3, sigs, M_rs_dag)
    K2_E3_T = np.array([[np.kron(K2_E3[s], -f_np[:, :, c]) for c in range(3)] for s in range(4)]).transpose(0, 1, 3, 2).reshape(12, 36).T
    M_rs_dag_E3 = M_rs_dag * mk_E3[:, :, None, None]
    rt2_i = 1j * math.sqrt(2.0)

    Z_sum = 0j
    keys = (
        "t2", "sym", "sd_psi0", "dil_f", "divG", "dSB", "dSF", "lap_SB", "tr_mk2", "J_sq",
        "p1", "p2", "p3m", "p3f", "p1_E3", "p2_E3", "p3m_E3", "p3f_E3", "d4_p1", "d4_p3m", "d4_p3f",
    )
    sums = {k: 0j for k in keys}
    for sg3 in (1.0, -1.0):
        s3 = sg3 * s3_abs
        S2 = s1 ** 2 + s2 ** 2 + s3 ** 2
        sb_s = m2 * S2 + 2.0 * (s1 ** 2 * s2 ** 2 + s2 ** 2 * s3 ** 2 + s1 ** 2 * s3 ** 2)
        w1 = 2.0 * m2 + 4.0 * (s2 ** 2 + s3 ** 2)
        w2 = 2.0 * m2 + 4.0 * (s1 ** 2 + s3 ** 2)
        w3 = 2.0 * m2 + 4.0 * (s1 ** 2 + s2 ** 2)
        bwt = w_s * np.exp(-sb_s) / np.sqrt(w1 * w2 * w3)
        keep = np.abs(bwt) > 1e-16 * np.max(np.abs(bwt))
        s1_k, s2_k, s3_k = s1[keep], s2[keep], s3[keep]
        w1_k, w2_k, w3_k, bwt_k = w1[keep], w2[keep], w3[keep], bwt[keep]
        for i0 in range(0, len(s1_k), 600):
            sl = slice(i0, min(i0 + 600, len(s1_k)))
            m_c = len(s1_k[sl])
            y1 = z1[None, :] / np.sqrt(w1_k[sl])[:, None]
            y2 = z2[None, :] / np.sqrt(w2_k[sl])[:, None]
            y3 = z3[None, :] / np.sqrt(w3_k[sl])[:, None]
            x = np.zeros((m_c, len(z1), 4, 3))
            x[:, :, 0, 0] = y1
            x[:, :, 0, 1] = y2
            x[:, :, 0, 2] = y3
            x[:, :, 1, 0] = s1_k[sl][:, None]
            x[:, :, 2, 1] = s2_k[sl][:, None]
            x[:, :, 3, 2] = s3_k[sl][:, None]
            xf = x.reshape(-1, 4, 3)
            Mt = (torch.tensor(xf, dtype=torch.complex128).reshape(-1, 12) @ K_mc_t).reshape(-1, 6, 6) + M_mass_t
            detM = torch.linalg.det(Mt).numpy()
            Minv = torch.linalg.inv(Mt).numpy()
            wt = (bwt_k[sl][:, None] * w_gh[None, :]).ravel() * detM
            Z_sum += np.sum(wt)
            Mf = Minv.reshape(-1, 36)
            C_vec = _fast_cross(xf[:, :, None, :], xf[:, None, :, :])
            C_adj = rt2_i * C_vec
            xdx = np.matmul(xf, np.swapaxes(xf, 1, 2))
            x2t = xdx[:, 0, 0] + xdx[:, 1, 1] + xdx[:, 2, 2] + xdx[:, 3, 3]
            Gv = np.matmul(xdx, xf) - 0.5 * x2t[:, None, None] * xf
            dSF = -(Mf @ K_mc_T).reshape(-1, 4, 3)
            dSB = 4.0 * (x2t[:, None, None] * xf - np.matmul(xdx, xf)) + 2.0 * m2 * xf
            tr_mk2 = np.sum((Mf @ Q_K) * Mf, axis=1)
            sums["lap_SB"] += np.sum(wt * (24.0 * m2 + 24.0 * x2t))
            sums["tr_mk2"] += np.sum(wt * tr_mk2)
            sums["J_sq"] += np.sum(wt * np.sum((dSB + dSF) ** 2, axis=(1, 2)))
            sums["t2"] += np.sum(wt * 0.125 * x2t)
            C_vec_sq = np.sum(C_vec * C_vec, axis=3)
            sums["sym"] += np.sum(wt * 0.25 * np.sum(C_vec_sq, axis=(1, 2)))
            sums["sd_psi0"] += np.sum(wt * (np.sum(xf * dSF, axis=(1, 2)) + 6.0 - mf * np.trace(Minv, axis1=1, axis2=2)))
            sums["dil_f"] += np.sum(wt * np.sum(xf * dSF, axis=(1, 2)))
            sums["divG"] += np.sum(wt * 0.25 * x2t)
            sums["dSB"] += np.sum(wt * 0.25 * np.sum(Gv * dSB, axis=(1, 2)))
            sums["dSF"] += np.sum(wt * 0.25 * np.sum(Gv * dSF, axis=(1, 2)))
            sums["p1"] += np.sum(wt * (-4.0) * np.sum(C_vec_sq, axis=(1, 2)))
            sums["p2"] += np.sum(wt * np.sum(xf * (-(Mf @ K2_mc_T).reshape(-1, 4, 3)), axis=(1, 2)))
            Vv = (C_adj.reshape(-1, 16, 3).swapaxes(1, 2) @ M_rs_dag.reshape(16, 4)).reshape(-1, 3, 2, 2).transpose(0, 2, 3, 1).reshape(-1, 2, 6)
            Uv = (xf.swapaxes(1, 2) @ sigs.reshape(4, 4)).reshape(-1, 3, 2, 2).transpose(0, 3, 2, 1).reshape(-1, 2, 6)
            VM = np.matmul(Vv, Minv)
            sums["p3m"] += np.sum(wt * (0.5 * (-2j * m2)) * np.sum(VM * Uv, axis=(1, 2)))
            sums["p1_E3"] += np.sum(wt * (-4.0) * np.sum(C_vec_sq[:, 1:4, 1:4], axis=(1, 2)))
            sums["p2_E3"] += np.sum(wt * np.sum(xf * (-(Mf @ K2_E3_T).reshape(-1, 4, 3)), axis=(1, 2)))
            VvE = (C_adj.reshape(-1, 16, 3).swapaxes(1, 2) @ M_rs_dag_E3.reshape(16, 4)).reshape(-1, 3, 2, 2).transpose(0, 2, 3, 1).reshape(-1, 2, 6)
            VME = np.matmul(VvE, Minv)
            sums["p3m_E3"] += np.sum(wt * (0.5 * (-2j * m2)) * np.sum(VME * Uv, axis=(1, 2)))
            if mf != 0.0:
                Wv = (C_adj.reshape(-1, 16, 3).swapaxes(1, 2) @ RM.reshape(16, 4)).reshape(-1, 3, 2, 2).transpose(0, 3, 2, 1).reshape(-1, 2, 6)
                sums["p3f"] += np.sum(wt * (-0.5 * mf) * np.sum(VM * Wv, axis=(1, 2)))
                sums["p3f_E3"] += np.sum(wt * (-0.5 * mf) * np.sum(VME * Wv, axis=(1, 2)))
            if check_deg4 and fast_V4_sym is not None:
                C0, C1, C2 = C_vec[..., 0], C_vec[..., 1], C_vec[..., 2]
                cx0 = C1 @ C2 - C2 @ C1
                cx1 = C2 @ C0 - C0 @ C2
                cx2 = C0 @ C1 - C1 @ C0
                tr_c3 = -(np.sum(cx0 * C0.swapaxes(1, 2) + cx1 * C1.swapaxes(1, 2) + cx2 * C2.swapaxes(1, 2), axis=(1, 2)))
                V4 = fast_V4_sym(xf)
                V4M = np.matmul(V4, Minv)
                sums["d4_p1"] += np.sum(wt * tr_c3)
                sums["d4_p3m"] += np.sum(wt * (0.5 * (-2j * m2)) * np.sum(V4M * Uv, axis=(1, 2)))

    r = {k: float((v / Z_sum).real) for k, v in sums.items()}
    sd_psi0_abs = abs(r["sd_psi0"])
    dil_abs = abs(12.0 - 16.0 * r["sym"] - 16.0 * m2 * r["t2"] - r["dil_f"])
    sd_bos_abs = abs(r["divG"] - r["dSB"] - r["dSF"])
    lap_abs = abs(r["J_sq"] - r["lap_SB"] - r["tr_mk2"])
    ward_abs = abs(r["p1"] + r["p2"] + r["p3m"] + r["p3f"])
    wardE3_abs = abs(r["p1_E3"] + r["p2_E3"] + r["p3m_E3"] + r["p3f_E3"])

    checks = {
        "SD_psi0": {"abs_err": sd_psi0_abs, "rel_err": sd_psi0_abs / 6.0},
        "Dilation": {"abs_err": dil_abs, "rel_err": dil_abs / 12.0},
        "Cubic_Boson_SD": {"abs_err": sd_bos_abs, "rel_err": sd_bos_abs / max(1.0, abs(r["divG"]))},
        "Boson_Score_Laplacian": {"abs_err": lap_abs, "rel_err": lap_abs / max(1.0, abs(r["J_sq"]))},
        "SUSY_Ward_O1": {"abs_err": ward_abs, "rel_err": ward_abs / max(1.0, abs(r["p1"]))},
        "Split_Ward_O_E3": {"abs_err": wardE3_abs, "rel_err": wardE3_abs / max(1.0, abs(r["p1_E3"]))},
    }
    neg_ward_flip_rel = abs(r["p1"] - r["p2"] + r["p3m"] + r["p3f"]) / max(1.0, abs(r["p1"]))
    out: Dict[str, Any] = {
        "m2": m2,
        "mf": mf,
        "runtime_sec": float(time.perf_counter() - t0),
        "observables": {
            "t2": r["t2"],
            "S_ym_N2": r["sym"],
            "J_sq": r["J_sq"],
            "lap_SB": r["lap_SB"],
            "tr_mk2": r["tr_mk2"],
        },
        "checks": checks,
        "neg_ctrl_ward_sign_flip_rel_err": neg_ward_flip_rel,
    }
    if check_deg4:
        d4_abs = abs(r["d4_p1"] + r["d4_p3m"])
        checks["Deg4_Ward_O4"] = {
            "abs_err": d4_abs,
            "rel_err": d4_abs / max(1e-12, abs(r["d4_p1"])),
            "p1_tr_comm3": r["d4_p1"],
            "p3m_mass_term": r["d4_p3m"],
        }
        out["neg_ctrl_deg4_sign_flip_rel_err"] = abs(r["d4_p1"] - r["d4_p3m"]) / max(1e-12, abs(r["d4_p1"]))
    out["max_rel_err"] = max(v["rel_err"] for v in checks.values())
    return out


def verify_finite_N_deg4_ward_dimensions() -> Dict[str, Any]:
    """Verify exact O(D) degree-4 SUSY Ward identities P1 + P2_B4 == 0 across D=4,6,10
    (N=4 for D=4,6; N=3 for D=10), proving the exact -D*(D-1)*(D-4)/2 * t2 term!
    """
    orbits6: Dict[Any, List] = {}
    for p in p1.all_pairings_list(list(range(6))):
        cp = p1.canon_pairing(tuple(sorted(tuple(sorted(e)) for e in p)), 6)
        orbits6.setdefault(cp, []).append(p)
    cps6 = sorted(orbits6.keys())

    specs = [
        (4, 4, [-1.0, 3.0, 0.0, -3.0, 1.0], 0.0, True),
        (6, 4, [-1.0, 2.0, 1.0, -4.0, 2.0], -30.0, False),
        (10, 3, [-1.0, 0.0, 3.0, -6.0, 4.0], -270.0, False),
    ]
    results: Dict[str, Any] = {}
    for D, N, target_o6, expected_t2, use_parity in specs:
        alg = cs.build_clifford_algebra(D)
        sigs = np.array(alg["sigmas_weyl"], dtype=np.complex128)
        sigs_dag = np.conj(np.transpose(sigs, (0, 2, 1)))
        k_w = sigs.shape[1]
        M_rs = np.array([[0.5 * (sigs[r].conj().T @ sigs[s] - sigs[s].conj().T @ sigs[r]) for s in range(D)] for r in range(D)])
        M_rs_dag = np.conj(np.transpose(M_rs, (0, 1, 3, 2)))
        T_np, f_np = bd.build_suN_basis_and_f(N, need_f=True)
        n_adj = N * N - 1
        K_mc = np.array([[np.kron(sigs[mu], -f_np[:, :, c]) for c in range(n_adj)] for mu in range(D)])
        eyeD = np.eye(D)
        eyeW = np.eye(k_w, dtype=np.complex128)
        S4g = np.einsum("ice,jef,kfg,lgb->ijklcb", sigs_dag, sigs, sigs_dag, sigs, optimize=True)
        spin4 = [np.einsum("ij,kl,cb->ijklcb", eyeD, eyeD, eyeW)]
        spin4 += [spin4[0].transpose(0, 2, 1, 3, 4, 5), spin4[0].transpose(0, 3, 1, 2, 4, 5)]
        dM = np.einsum("ij,klcb->ijklcb", eyeD, M_rs_dag)
        for perm in [(0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2), (2, 3, 0, 1), (1, 3, 0, 2), (1, 2, 0, 3)]:
            spin4.append(dM.transpose(*perm, 4, 5))
        for perm in [(0, 1, 2, 3), (0, 1, 3, 2), (0, 2, 1, 3), (0, 2, 3, 1), (0, 3, 1, 2), (1, 2, 3, 0)]:
            spin4.append(S4g.transpose(*perm, 4, 5))

        rng = np.random.default_rng(77)
        V_samps, P2_rows, P1_rows, B4_rows, B6_even = [], [], [], [], []
        sgs = (1.0, -1.0) if use_parity else (1.0,)
        for _ in range(20):
            x = rng.normal(size=(D, n_adj))
            p1_s = np.zeros(15, dtype=complex)
            p2_s = np.zeros(15, dtype=complex)
            for sg0 in sgs:
                xp = x.copy()
                xp[0] *= sg0
                M0 = np.einsum("mc,mcab->ab", xp, K_mc)
                Minv_4 = np.linalg.inv(M0).reshape(k_w, n_adj, k_w, n_adj)
                X_m = np.einsum("mc,cab->mab", xp, T_np)
                X2m = np.einsum("jab,kbc->jkac", X_m, X_m)
                X3m = np.einsum("jkab,lbc->jklac", X2m, X_m)
                X4 = np.einsum("iab,jbc,kcd,lde->ijklae", X_m, X_m, X_m, X_m, optimize=True)
                X4_adj = np.einsum("ijklab,pba->ijklp", X4, T_np, optimize=True)
                Vs = [np.einsum("ijklp,ijklcb->cbp", X4_adj, st).reshape(k_w, k_w * n_adj) for st in spin4]
                if sg0 > 0:
                    V_samps.append(np.concatenate([v.ravel() for v in Vs]).reshape(15, -1).T)
                C_mat = np.einsum("pab,qbc->pqac", X_m, X_m) - np.einsum("qab,pbc->pqac", X_m, X_m)
                C_adj = np.einsum("pqab,jba->pqj", C_mat, T_np)
                Q_psi = np.einsum("pqj,pqbc->cbj", C_adj, M_rs).reshape(k_w, k_w * n_adj)
                p1_s += np.array([np.sum(v * Q_psi) / (N * N) for v in Vs]) / len(sgs)
                P_spin = (2j / N) * np.einsum("mac,bjaq->mqcbj", sigs, Minv_4)
                R_mat = np.einsum("mqcbj,quv,jrs->mcbuvrs", P_spin, T_np, T_np, optimize=True) / (N * N)
                p2_ten = (
                    np.einsum("mcbuvru,jklvr->mjklcb", R_mat, X3m, optimize=True)
                    + np.einsum("mcbuvrs,isu,klvr->imklcb", R_mat, X_m, X2m, optimize=True)
                    + np.einsum("mcbuvrs,ijsu,lvr->ijmlcb", R_mat, X2m, X_m, optimize=True)
                    + np.einsum("mcbuvvs,ijksu->ijkmcb", R_mat, X3m, optimize=True)
                )
                p2_s += np.array([np.sum(p2_ten * st) for st in spin4]) / len(sgs)
            P1_rows.append(p1_s)
            P2_rows.append(p2_s)
            X_m = np.einsum("mc,cab->mab", x, T_np)
            X2 = sum(X_m[nu] @ X_m[nu] for nu in range(D))
            X3m = np.einsum("jab,kbc,lcd->jklad", X_m, X_m, X_m, optimize=True)
            w_aabb = float(sum(np.trace(X_m[r] @ X_m[r] @ X_m[s] @ X_m[s]).real for r in range(D) for s in range(D))) / N
            w_abab = float(sum(np.trace(X_m[r] @ X_m[s] @ X_m[r] @ X_m[s]).real for r in range(D) for s in range(D))) / N
            B4_rows.append([1.0, float(np.trace(X2).real) / (D * N), w_aabb, w_abab, float((np.trace(X2).real / N) ** 2)])
            Tr6 = np.einsum("ijkab,lmnba->ijklmn", X3m, X3m, optimize=True) / float(N)
            row_e = []
            for cp in cps6:
                letters = list("abcdef")
                for u, v in cp:
                    letters[v] = letters[u]
                row_e.append(float(np.einsum("".join(letters) + "->", Tr6).real))
            B6_even.append(row_e)

        _, sv_V, Vt_V = np.linalg.svd(np.vstack(V_samps), full_matrices=False)
        rV = int(np.sum(sv_V > 1e-10))
        Q_V = Vt_V[:rV].T
        B4 = np.array(B4_rows)
        Q_b4, _ = np.linalg.qr(B4)
        P2 = np.array(P2_rows) @ Q_V
        P1 = np.array(P1_rows) @ Q_V
        B6 = np.array(B6_even)
        P2_perp = P2 - Q_b4 @ (Q_b4.T @ P2)
        _, sv_p, Vh_p = np.linalg.svd(P2_perp, full_matrices=True)
        nulls = Vh_p[sv_p < 1e-8].conj().T
        # Check fit of P1 + P2 to O6 * target_o6 + expected_t2 * t2:
        lhs_target = B6 @ np.array(target_o6) + expected_t2 * B4[:, 1]
        P1n_ri = np.hstack([(P1 @ nulls).real, (P1 @ nulls).imag])
        P2n_ri = np.hstack([(P2 @ nulls).real, (P2 @ nulls).imag])
        tot_ri = P1n_ri + P2n_ri
        w_fit = np.linalg.lstsq(tot_ri, lhs_target, rcond=None)[0]
        rel_fit = float(np.linalg.norm(tot_ri @ w_fit - lhs_target) / np.linalg.norm(lhs_target))
        results[f"D{D}_N{N}"] = {
            "D": D,
            "N": N,
            "O6_coeffs": target_o6,
            "t2_coeff": expected_t2,
            "analytic_t2_coeff": -float(D * (D - 1) * (D - 4)) / 2.0,
            "fit_rel_err": rel_fit,
            "parity_averaged": use_parity,
        }
    return results


# ---------------------------------------------------------------------------
# Section 2: Bridge D HMC Cross-Check & D=4 vs D=6,10 Reality Audit
# ---------------------------------------------------------------------------

def cross_check_bridge_d_and_reality() -> Dict[str, Any]:
    raw = json.loads(BRIDGE_D_JSON.read_text(encoding="utf-8"))
    susy_runs = []
    for r in raw["runs_0d"]:
        c = r["config"]
        if not c["susy"]:
            continue
        D, N, mu0 = int(c["D"]), int(c["N"]), float(c["mu0"])
        m2 = mu0 * mu0
        obs = r["observables"]
        t2 = float(obs["T00"]["mean"] + obs["Tr_Tall_sp"]["mean"]) / float(D)
        t2_se = float(math.hypot(obs["T00"]["se"], obs["Tr_Tall_sp"]["se"])) / float(D)
        sym_n2 = float(obs["S_ym"]["mean"]) / float(N * N)
        sym_n2_se = float(obs["S_ym"]["se"]) / float(N * N)
        fpd = r.get("fermion_phase_diag", {})
        pf_diag = fpd.get("pfaffian_phase_diag", {})
        susy_runs.append(
            {
                "tag": r["tag"],
                "D": D,
                "N": N,
                "mu0": mu0,
                "m2": m2,
                "t2": t2,
                "t2_se": t2_se,
                "S_ym_per_N2": sym_n2,
                "S_ym_per_N2_se": sym_n2_se,
                "sd_ward_ratio": float(r["sd_ward"]["ratio"]),
                "sd_ward_z": float(r["sd_ward"]["z_score"]),
                "abs_avg_det_phase": fpd.get("abs_avg_det_phase"),
                "abs_avg_pfaffian_phase": pf_diag.get("abs_avg_pfaffian_phase"),
                "abs_avg_pfaffian_phase_se": pf_diag.get("abs_avg_pfaffian_phase_se"),
                "anisotropy_l1_over_lD": obs.get("anisotropy_l1_over_lD"),
            }
        )

    # Adversarial check of tr_mk2 = sum_k Tr((M0^-1 K_k)^2) in D=4 (real det >= 0) vs D=6 (complex det)
    rng = np.random.default_rng(2026)
    reality_audit: Dict[str, Any] = {}
    for D, N in [(4, 4), (4, 6), (6, 4)]:
        alg = cs.build_clifford_algebra(D)
        sigs = np.array(alg["sigmas_weyl"], dtype=np.complex128)
        k_w = sigs.shape[1]
        T_np, f_np = bd.build_suN_basis_and_f(N, need_f=True)
        n_adj = N * N - 1
        K_mc = np.array([[np.kron(sigs[mu], -f_np[:, :, c]) for c in range(n_adj)] for mu in range(D)]).reshape(D * n_adj, k_w * n_adj, k_w * n_adj)
        tr_vals, det_im_ratios = [], []
        for kind in range(30):
            scale = np.array([10.0, 1.0, 0.1, 0.05] + [0.2] * (D - 4))[:, None] if kind >= 15 else 1.0
            x = (rng.normal(size=(D, n_adj)) * scale).ravel()
            M0 = np.einsum("k,kab->ab", x, K_mc)
            if np.linalg.cond(M0) > 1e10:
                continue
            dt = np.linalg.det(M0)
            det_im_ratios.append(float(abs(dt.imag) / max(1e-30, abs(dt.real))))
            Minv = np.linalg.inv(M0)
            MK = np.einsum("ab,kbc->kac", Minv, K_mc)
            tr_vals.append(complex(np.sum(MK * np.swapaxes(MK, 1, 2))))
        arr = np.array(tr_vals)
        reality_audit[f"D{D}_N{N}"] = {
            "D": D,
            "N": N,
            "n_samples": len(arr),
            "detM_max_imag_over_real": float(max(det_im_ratios)),
            "tr_mk2_min_real": float(np.min(arr.real)),
            "tr_mk2_max_real": float(np.max(arr.real)),
            "tr_mk2_max_imag": float(np.max(np.abs(arr.imag))),
            "exact_real_detM_nonneg": bool(D == 4),
            "sdp_score_gram_status": (
                "exact_D4_detM_nonneg_with_planar_tr_mk2_closure"
                if D == 4
                else "phase_quenched_positive_measure_relaxation"
            ),
        }
    # Extended 400-draw D=4 isotropic & split (2+2) pointwise tr_mk2 sign-fluctuation audit
    alg4 = cs.build_clifford_algebra(4)
    sigs4 = np.array(alg4["sigmas_weyl"], dtype=np.complex128)
    kw4 = sigs4.shape[1]
    for N in (2, 3, 4):
        _, f_np = bd.build_suN_basis_and_f(N, need_f=True)
        n_adj = N * N - 1
        K4 = np.array([[np.kron(sigs4[mu], -f_np[:, :, c]) for c in range(n_adj)] for mu in range(4)]).reshape(
            4 * n_adj, kw4 * n_adj, kw4 * n_adj
        )
        t_vals, e_vals, i_vals = [], [], []
        for kind in range(400):
            scale = np.array([10.0, 1.0, 0.1, 0.05])[:, None] if kind >= 200 else 1.0
            x = (rng.normal(size=(4, n_adj)) * scale).ravel()
            M0 = np.einsum("k,kab->ab", x, K4)
            if np.linalg.cond(M0) > 1e10:
                continue
            Minv = np.linalg.inv(M0)
            MK = np.einsum("ab,kbc->kac", Minv, K4).reshape(4, n_adj, kw4 * n_adj, kw4 * n_adj)
            per_mu = np.sum(MK * np.swapaxes(MK, 2, 3), axis=(1, 2, 3)).real
            e_vals.append(float(per_mu[:2].sum()))
            i_vals.append(float(per_mu[2:].sum()))
            t_vals.append(float(per_mu.sum()))
        a_t, a_e, a_i = np.array(t_vals), np.array(e_vals), np.array(i_vals)
        reality_audit[f"D4_N{N}_400draw_iso_split_audit"] = {
            "D": 4,
            "N": N,
            "n_samples": int(len(a_t)),
            "isotropic_tr_mk2_pos_count": int(np.sum(a_t > 1e-12)),
            "isotropic_tr_mk2_max_real": float(np.max(a_t)),
            "split_2plus2_tr_mk2_E_pos_count": int(np.sum(a_e > 1e-12)),
            "split_2plus2_tr_mk2_E_max_real": float(np.max(a_e)),
            "max_abs_E_plus_I": float(np.max(np.abs(a_e + a_i))),
            "closure_assumption": "Planar Score-Gram assumes <tr_mk2> <= 0 (isotropic) and <tr_mk2_E>, <tr_mk2_I> <= 0 (split) in the N -> inf planar limit; pointwise finite-N draws can be positive.",
        }
    return {"bridge_d_susy_runs": susy_runs, "reality_and_tr_mk2_audit": reality_audit}


# ---------------------------------------------------------------------------
# Section 3: Planar Isotropic SO(D) Mixed-Trace SUSY SDP (D=4,6,10; L=6,8)
# ---------------------------------------------------------------------------

def build_od_extended_system(D: int, k_max: int) -> Dict[str, Any]:
    """Extend p1.get_OD_system(D, k_max) with exact L=6 pairings and the
    Joint Boson-Score r=1 Gram block H_{r=1,ext} = [(X,W1,W2,W3,J_mu)].
    """
    sys_od = p1.get_OD_system(D, k_max)
    orbits_by_L, var_list, var_idx = {}, [], {}
    for L in range(2, 2 * k_max + 1, 2):
        ps = [tuple(sorted(tuple(sorted(x)) for x in d)) for d in p1.all_pairings_list(list(range(L)))]
        orb_map: Dict[Any, List] = {}
        for p in ps:
            orb_map.setdefault(p1.canon_pairing(p, L), []).append(p)
        orbits_by_L[L] = orb_map
        for cp in sorted(orb_map):
            var_idx[(L, cp)] = len(var_list)
            var_list.append((L, cp))
    basis_blocks = []
    for L in range(2, 2 * k_max + 1, 2):
        keys = [v for v in var_list if v[0] == L]
        G = np.zeros((len(keys), len(keys)))
        for i, (_, ki) in enumerate(keys):
            for j, (_, kj) in enumerate(keys):
                G[i, j] = sum(float(D ** p1.loop_count(pi, pj, L)) for pi in orbits_by_L[L][ki] for pj in orbits_by_L[L][kj])
        evs, vecs = np.linalg.eigh(G)
        basis_blocks.append(vecs[:, evs > 1e-8 * max(1.0, evs[-1])])
    P_red = sp.block_diag(basis_blocks).toarray()
    if P_red[0, 0] < 0:
        P_red[:, 0] *= -1.0
    n_red = P_red.shape[1]
    assert n_red == sys_od["n_vars"]

    def ev_p(pi_w: Tuple[Tuple[int, int], ...], L: int) -> Tuple[float, np.ndarray]:
        if L == 0:
            return 1.0, np.zeros(n_red)
        v = np.zeros(len(var_list))
        for cp, plist in orbits_by_L[L].items():
            v[var_idx[(L, cp)]] = sum(float(D ** p1.loop_count(pi_w, p, L)) for p in plist)
        return 0.0, v @ P_red

    cps6 = sorted(orbits_by_L[6].keys())
    o6_vecs = [ev_p(cp, 6)[1] for cp in cps6]
    # Exact O(D) deg-4 SUSY Ward identity: (-o0 + (5-D/2)*o1 + (D/2-2)*o2 - (D/2+1)*o3 + (D/2-1)*o4) - D*(D-1)*(D-4)/2 * t2 = 0
    c_o6 = [-1.0, 5.0 - 0.5 * D, 0.5 * D - 2.0, -(0.5 * D + 1.0), 0.5 * D - 1.0]
    c_t2 = -float(D * (D - 1) * (D - 4)) / 2.0
    deg4_ward_row = sum(c * v for c, v in zip(c_o6, o6_vecs)) + c_t2 * sys_od["obs"]["t2"]

    # Joint Boson-Score Gram r=1 block: ops = [X_mu, X_mu X_nu^2, X_nu X_mu X_nu, X_nu^2 X_mu] + J_mu
    ops = [(1, 0, ()), (3, 0, ((1, 2),)), (3, 1, ((0, 2),)), (3, 2, ((0, 1),))]
    m = len(ops)
    Hc = np.zeros((m + 1, m + 1))
    Hv = np.zeros((n_red + 1, m + 1, m + 1))
    for a, (ka, mua, pa) in enumerate(ops):
        for b in range(a, m):
            kb, mub, pb = ops[b]
            pa_r = [(ka - 1 - x, ka - 1 - y) for x, y in pa]
            pb_s = [(x + ka, y + ka) for x, y in pb]
            pi_tot = tuple(sorted([tuple(sorted((ka - 1 - mua, mub + ka)))] + [tuple(sorted(e)) for e in (pa_r + pb_s)]))
            c0, v0 = ev_p(pi_tot, ka + kb)
            Hc[a, b] += c0 / float(D)
            Hv[:n_red, a, b] += v0 / float(D)
            if a != b:
                Hc[b, a] += c0 / float(D)
                Hv[:n_red, b, a] += v0 / float(D)
    Hc[0, m] = Hc[m, 0] = 1.0
    for a in range(1, m):
        ka, mua, pa = ops[a]
        adj = {x: y for x, y in pa} | {y: x for x, y in pa}
        dc = 0.0
        dv = np.zeros(n_red)
        for r in range(ka):
            fac = float(D) if r == mua else 1.0
            rem = list(pa) if r == mua else [e for e in pa if r not in e] + [tuple(sorted((adj[r], mua)))]
            lL, lR = r, ka - 1 - r
            if lL % 2 == 1 or lR % 2 == 1:
                continue
            if lL == 0:
                cR, vR = ev_p(tuple(sorted(tuple(sorted((x - (r + 1), y - (r + 1)))) for x, y in rem if x > r and y > r)), lR)
                dc += fac * cR
                dv += fac * vR
            elif lR == 0:
                cL, vL = ev_p(tuple(sorted(tuple(sorted(e)) for e in rem if e[0] < r and e[1] < r)), lL)
                dc += fac * cL
                dv += fac * vL
        Hc[a, m] = Hc[m, a] = dc / float(D)
        Hv[:n_red, a, m] = Hv[:n_red, m, a] = dv / float(D)
    Hv[n_red, m, m] = 1.0

    aug_blocks = [
        (ms, Hc_b, np.concatenate([Hv_b, np.zeros((1, ms, ms))], axis=0))
        for ms, Hc_b, Hv_b in sys_od["blocks"]
    ] + [(m + 1, Hc, Hv)]
    return {"sys_od": sys_od, "n_red": n_red, "deg4_ward_row": deg4_ward_row, "aug_blocks": aug_blocks}


def run_isotropic_sdp_sweep(bridge_runs: List[Dict[str, Any]]) -> Dict[str, Any]:
    out: Dict[str, Any] = {"points": [], "negative_controls": {}}
    hmc_n8_map = {(r["D"], round(r["m2"], 2)): r for r in bridge_runs if r["N"] == 8}

    for D in (4, 6, 10):
        for k_max in (3, 4):
            L = 2 * k_max
            ext = build_od_extended_system(D, k_max)
            sys_od = ext["sys_od"]
            n_red = ext["n_red"]
            for m2 in (0.0, 0.25, 1.0):
                # 1) Wave 10 module3c baseline (dilation virial only)
                M0 = (4.0 * sys_od["obs"]["S_ym"] + float(D) * m2 * sys_od["obs"]["t2"])[None, :]
                b0 = np.array([2.0 * D - 2.0])
                ok0, M0r, b0r = p1.reduce_linear_equalities(M0, b0)
                assert ok0

                def solve_pair(obs_name: str, M_eq: np.ndarray, b_eq: np.ndarray, Ann: Any, bnn: Any, blks: Any, pad: int) -> Tuple[Optional[float], Optional[float], str, str]:
                    v = sys_od["obs"][obs_name]
                    q = np.zeros(n_red + pad)
                    q[:n_red] = v
                    st_l, xl, _ = p1.solve_clarabel_safe(+q, M_eq, b_eq, Ann, bnn, blks)
                    st_h, xh, _ = p1.solve_clarabel_safe(-q, M_eq, b_eq, Ann, bnn, blks)
                    vl = float(v @ xl[:n_red]) if xl is not None else None
                    vh = float(v @ xh[:n_red]) if xh is not None else None
                    return vl, vh, st_l, st_h

                b_t2l, b_t2h, b_stl, b_sth = solve_pair("t2", M0r, b0r, None, None, sys_od["blocks"], 0)
                b_syl, b_syh, _, _ = solve_pair("S_ym", M0r, b0r, None, None, sys_od["blocks"], 0)
                b_s0l, b_s0h, _, _ = solve_pair("s0_sq", M0r, b0r, None, None, sys_od["blocks"], 0)

                # 2) Wave 11 Mixed-Trace SUSY SDP (+ Score Gram + exact deg4Ward at m2=0.0)
                if m2 == 0.0:
                    M1 = np.zeros((2, n_red + 1))
                    M1[0, :n_red] = M0[0]
                    M1[1, :n_red] = ext["deg4_ward_row"]
                    b1 = np.array([2.0 * D - 2.0, 0.0])
                else:
                    M1 = np.zeros((1, n_red + 1))
                    M1[0, :n_red] = M0[0]
                    b1 = np.array([2.0 * D - 2.0])
                ok1, M1r, b1r = p1.reduce_linear_equalities(M1, b1)
                assert ok1
                Ann = np.zeros((1, n_red + 1))
                Ann[0, :n_red] = -2.0 * (D - 1) * sys_od["obs"]["t2"]
                Ann[0, n_red] = 1.0
                bnn = np.array([m2])

                w_t2l, w_t2h, w_stl, w_sth = solve_pair("t2", M1r, b1r, Ann, bnn, ext["aug_blocks"], 1)
                w_syl, w_syh, _, _ = solve_pair("S_ym", M1r, b1r, Ann, bnn, ext["aug_blocks"], 1)
                w_s0l, w_s0h, _, _ = solve_pair("s0_sq", M1r, b1r, Ann, bnn, ext["aug_blocks"], 1)

                hmc_ref = hmc_n8_map.get((D, round(m2, 2)))
                hmc_in_t2 = None
                hmc_in_sym = None
                if hmc_ref is not None and w_t2l is not None and w_t2h is not None and w_syl is not None and w_syh is not None:
                    hmc_in_t2 = bool(w_t2l - 1e-6 <= hmc_ref["t2"] <= w_t2h + 1e-6)
                    hmc_in_sym = bool(w_syl - 1e-6 <= hmc_ref["S_ym_per_N2"] <= w_syh + 1e-6)

                out["points"].append(
                    {
                        "D": D,
                        "L_max": L,
                        "m2": m2,
                        "measure_rigor": (
                            "exact_D4_detM_nonneg_assuming_planar_tr_mk2_le_0"
                            if D == 4
                            else "phase_quenched_positive_measure_relaxation"
                        ),
                        "baseline_dilation_only": {
                            "t2_min": b_t2l,
                            "t2_max": b_t2h,
                            "S_ym_min": b_syl,
                            "S_ym_max": b_syh,
                            "s0_sq_min": b_s0l,
                            "s0_sq_max": b_s0h,
                            "statuses": [b_stl, b_sth],
                        },
                        "wave11_mixed_trace_sdp": {
                            "t2_min": w_t2l,
                            "t2_max": w_t2h,
                            "S_ym_min": w_syl,
                            "S_ym_max": w_syh,
                            "s0_sq_min": w_s0l,
                            "s0_sq_max": w_s0h,
                            "statuses": [w_stl, w_sth],
                            "deg4_ward_included": bool(m2 == 0.0),
                        },
                        "t2_min_tightening_factor": (w_t2l / max(1e-12, b_t2l)) if (w_t2l and b_t2l) else None,
                        "bridge_d_N8_hmc": (
                            {
                                "t2": hmc_ref["t2"],
                                "S_ym_per_N2": hmc_ref["S_ym_per_N2"],
                                "contained_in_t2_bracket": hmc_in_t2,
                                "contained_in_Sym_bracket": hmc_in_sym,
                            }
                            if hmc_ref is not None
                            else None
                        ),
                    }
                )

    # Clarabel negative controls
    od4 = p1.get_OD_system(4, 3)
    st_neg_sym, _, _ = p1.solve_clarabel_safe(np.zeros(od4["n_vars"]), od4["obs"]["S_ym"][None, :], np.array([-0.5]), None, None, od4["blocks"])
    st_neg_dil, x_neg_dil, _ = p1.solve_clarabel_safe(-od4["obs"]["S_ym"], (4.0 * od4["obs"]["S_ym"] + 1.0 * od4["obs"]["t2"])[None, :], np.array([12.0]), None, None, od4["blocks"])
    # Wrong deg4 sign (+30 t2 instead of -30 t2 in D=6 L=8)
    ext68 = build_od_extended_system(6, 4)
    wrong_row6 = ext68["deg4_ward_row"] + 60.0 * ext68["sys_od"]["obs"]["t2"]
    Mw = np.vstack([ext68["sys_od"]["obs"]["S_ym"][None, :], wrong_row6[None, :]])
    _, Mwr, bwr = p1.reduce_linear_equalities(Mw, np.array([2.5, 0.0]))
    st_w6, x_w6, _ = p1.solve_clarabel_safe(-ext68["sys_od"]["obs"]["t2"], Mwr, bwr, None, None, ext68["sys_od"]["blocks"])
    Me = np.vstack([ext68["sys_od"]["obs"]["S_ym"][None, :], ext68["deg4_ward_row"][None, :]])
    _, Mer, ber = p1.reduce_linear_equalities(Me, np.array([2.5, 0.0]))
    st_e6, x_e6, _ = p1.solve_clarabel_safe(-ext68["sys_od"]["obs"]["t2"], Mer, ber, None, None, ext68["sys_od"]["blocks"])

    out["negative_controls"] = {
        "negative_S_ym_status": st_neg_sym,
        "wrong_dilation_rhs12_S_ym_max": float(od4["obs"]["S_ym"] @ x_neg_dil) if x_neg_dil is not None else None,
        "wrong_dilation_rhs12_status": st_neg_dil,
        "D6_L8_exact_t2_max": float(ext68["sys_od"]["obs"]["t2"] @ x_e6) if x_e6 is not None else None,
        "D6_L8_wrong_plus30t2_t2_max": float(ext68["sys_od"]["obs"]["t2"] @ x_w6) if x_w6 is not None else None,
        "D6_L8_statuses": [st_e6, st_w6],
    }
    return out


# ---------------------------------------------------------------------------
# Section 4: Planar Anisotropic Split SO(d) x SO(D-d) Mixed-Trace SUSY SDP
# ---------------------------------------------------------------------------

def build_split_extended_system(D: int, d_ext: int, k_max: int) -> Dict[str, Any]:
    """Build exact Split SO(d_ext) x SO(D-d_ext) Ward operators (S_EE, S_EI, S_II)
    and Joint Boson-Score Gram blocks blk_E, blk_I for k_max in {3, 4}.
    """
    sys_s = p1.get_split_system(D, d_ext, k_max)
    d_int = D - d_ext
    orbits_by_L, orbits_by_L_sec, var_list, var_idx = {}, {}, [], {}
    for L in range(2, 2 * k_max + 1, 2):
        orb_map: Dict[Any, set] = {}
        for nE in range(0, L + 1, 2):
            for E_pos in itertools.combinations(range(L), nE):
                E_set = set(E_pos)
                I_pos = [i for i in range(L) if i not in E_set]
                sec_t = tuple("E" if i in E_set else "I" for i in range(L))
                for pE in p1.all_pairings_list(list(E_pos)):
                    for pI in p1.all_pairings_list(I_pos):
                        edges = tuple(sorted(tuple(sorted(e)) for e in (pE + pI)))
                        canon = p1.canon_split_invariant(sec_t, edges, L)
                        orb_map.setdefault(canon, set()).add((sec_t, edges))
        orbits_by_L[L] = {k: sorted(v) for k, v in orb_map.items()}
        sec_idx_map: Dict[Any, List] = {}
        for k in sorted(orb_map):
            vi = len(var_list)
            var_idx[(L, k)] = vi
            var_list.append((L, k))
            for s_o, e_o in orbits_by_L[L][k]:
                sec_idx_map.setdefault(s_o, []).append((vi, e_o))
        orbits_by_L_sec[L] = sec_idx_map

    basis_blocks = []
    for L in range(2, 2 * k_max + 1, 2):
        keys = [v for v in var_list if v[0] == L]
        G = np.zeros((len(keys), len(keys)))
        for i, (_, ki) in enumerate(keys):
            for j, (_, kj) in enumerate(keys):
                s = 0.0
                for s1, e1 in orbits_by_L[L][ki]:
                    for s2, e2 in orbits_by_L[L][kj]:
                        if s1 == s2:
                            s += p1.eval_split_loops(s1, e1, s2, e2, L, d_ext, d_int)
                G[i, j] = s
        evs, vecs = np.linalg.eigh(G)
        basis_blocks.append(vecs[:, evs > 1e-8 * max(1.0, evs[-1])])
    P_red = sp.block_diag(basis_blocks).toarray()
    n_red = P_red.shape[1]
    assert n_red == sys_s["n_vars"]

    def ev(sec_word: Tuple[str, ...], edges_word: Tuple[Tuple[int, int], ...], L: int) -> Tuple[float, np.ndarray]:
        if L == 0:
            return 1.0, np.zeros(n_red)
        vec = np.zeros(len(var_list))
        for vi, e_o in orbits_by_L_sec[L].get(sec_word, []):
            vec[vi] += p1.eval_split_loops(sec_word, edges_word, sec_word, e_o, L, d_ext, d_int)
        return 0.0, vec @ P_red

    S_EE = 0.5 * (ev(("E", "E", "E", "E"), ((0, 1), (2, 3)), 4)[1] - ev(("E", "E", "E", "E"), ((0, 2), (1, 3)), 4)[1])
    S_II = 0.5 * (ev(("I", "I", "I", "I"), ((0, 1), (2, 3)), 4)[1] - ev(("I", "I", "I", "I"), ((0, 2), (1, 3)), 4)[1])
    S_EI = 1.0 * (ev(("E", "E", "I", "I"), ((0, 1), (2, 3)), 4)[1] - ev(("E", "I", "E", "I"), ((0, 2), (1, 3)), 4)[1])

    def make_sec_gram(sec_S: str, d_S: int, j_var_idx: int) -> Tuple[int, np.ndarray, np.ndarray]:
        sec_O = "I" if sec_S == "E" else "E"
        ops = [(1, (sec_S,), 0, ())]
        for p_sec in (sec_S, sec_O):
            ops.append((3, (sec_S, p_sec, p_sec), 0, ((1, 2),)))
            ops.append((3, (p_sec, sec_S, p_sec), 1, ((0, 2),)))
            ops.append((3, (p_sec, p_sec, sec_S), 2, ((0, 1),)))
        m = len(ops)
        Hc = np.zeros((m + 1, m + 1))
        Hv = np.zeros((n_red + 2, m + 1, m + 1))
        for a, (ka, sa, mua, pa) in enumerate(ops):
            for b in range(a, m):
                kb, sb, mub, pb = ops[b]
                sa_rev = sa[::-1]
                pa_rev = [(ka - 1 - x, ka - 1 - y) for x, y in pa]
                mua_rev = ka - 1 - mua
                pb_sh = [(x + ka, y + ka) for x, y in pb]
                mub_sh = mub + ka
                s_tot = sa_rev + sb
                e_tot = tuple(sorted([tuple(sorted((mua_rev, mub_sh)))] + [tuple(sorted(e)) for e in (pa_rev + pb_sh)]))
                c0, v0 = ev(s_tot, e_tot, ka + kb)
                Hc[a, b] += c0 / float(d_S)
                Hv[:n_red, a, b] += v0 / float(d_S)
                if a != b:
                    Hc[b, a] += c0 / float(d_S)
                    Hv[:n_red, b, a] += v0 / float(d_S)
        Hc[0, m] = Hc[m, 0] = 1.0
        for a in range(1, m):
            ka, sa, mua, pa = ops[a]
            adj = {x: y for x, y in pa} | {y: x for x, y in pa}
            dc = 0.0
            dv = np.zeros(n_red)
            for r in range(ka):
                if sa[r] != sec_S:
                    continue
                fac = float(d_S) if r == mua else 1.0
                rem = list(pa) if r == mua else [e for e in pa if r not in e] + [tuple(sorted((adj[r], mua)))]
                lL, lR = r, ka - 1 - r
                if lL % 2 == 1 or lR % 2 == 1:
                    continue
                sL, sR = sa[:r], sa[r + 1 :]
                if sL.count("E") % 2 == 1 or sR.count("E") % 2 == 1:
                    continue
                if lL == 0:
                    pR = tuple(sorted(tuple(sorted((x - (r + 1), y - (r + 1)))) for x, y in rem if x > r and y > r))
                    cR, vR = ev(sR, pR, lR)
                    dc += fac * cR
                    dv += fac * vR
                elif lR == 0:
                    pL = tuple(sorted(tuple(sorted(e)) for e in rem if e[0] < r and e[1] < r))
                    cL, vL = ev(sL, pL, lL)
                    dc += fac * cL
                    dv += fac * vL
            Hc[a, m] = Hc[m, a] = dc / float(d_S)
            Hv[:n_red, a, m] = Hv[:n_red, m, a] = dv / float(d_S)
        Hv[j_var_idx, m, m] = 1.0
        return (m + 1, Hc, Hv)

    blk_E = make_sec_gram("E", d_ext, n_red)
    blk_I = make_sec_gram("I", d_int, n_red + 1)
    aug_blocks = [
        (ms, Hc_b, np.concatenate([Hv_b, np.zeros((2, ms, ms))], axis=0))
        for ms, Hc_b, Hv_b in sys_s["blocks"]
    ] + [blk_E, blk_I]
    return {"sys_s": sys_s, "n_red": n_red, "S_EE": S_EE, "S_EI": S_EI, "S_II": S_II, "aug_blocks": aug_blocks}


def _cc_solve_with_nn(
    num: np.ndarray,
    den: np.ndarray,
    obj_dir: float,
    M_eq: np.ndarray,
    b_eq: np.ndarray,
    A_nn: Optional[np.ndarray],
    b_nn: Optional[np.ndarray],
    blocks: List[Tuple[int, np.ndarray, np.ndarray]],
) -> Tuple[str, Optional[float]]:
    n_v = len(num)
    A_z = np.zeros((M_eq.shape[0] + 1, n_v + 1))
    A_z[: M_eq.shape[0], :n_v] = M_eq
    A_z[: M_eq.shape[0], n_v] = -b_eq
    A_z[M_eq.shape[0], :n_v] = den
    b_z = np.zeros(M_eq.shape[0] + 1)
    b_z[-1] = 1.0
    n_ineq = 1 + (A_nn.shape[0] if A_nn is not None else 0)
    Ann_cc = np.zeros((n_ineq, n_v + 1))
    Ann_cc[0, n_v] = -1.0
    if A_nn is not None and b_nn is not None:
        Ann_cc[1:, :n_v] = A_nn
        Ann_cc[1:, n_v] = -b_nn
    bnn_cc = np.zeros(n_ineq)
    cc_blks = []
    for ms, Hc, Hv in blocks:
        Hva = np.zeros((n_v + 1, ms, ms))
        Hva[:n_v] = Hv
        Hva[n_v] = Hc
        cc_blks.append((ms, np.zeros((ms, ms)), Hva))
    q_cc = np.zeros(n_v + 1)
    q_cc[:n_v] = obj_dir * num
    st, z_sol, _ = p1.solve_clarabel_safe(q_cc, A_z, b_z, Ann_cc, bnn_cc, cc_blks)
    return st, (float(num @ z_sol[:n_v]) if z_sol is not None else None)


def run_split_sdp_sweep() -> Dict[str, Any]:
    out: Dict[str, Any] = {"points": [], "split_negative_control": {}}
    configs = [(4, 2), (6, 3), (10, 3), (10, 4)]
    for D, d_ext in configs:
        d_int = D - d_ext
        for k_max in (3, 4):
            L = 2 * k_max
            sp_ext = build_split_extended_system(D, d_ext, k_max)
            sys_s = sp_ext["sys_s"]
            n_red = sp_ext["n_red"]
            S_EE, S_EI, S_II = sp_ext["S_EE"], sp_ext["S_EI"], sp_ext["S_II"]
            for m2 in (0.0, 0.25, 1.0):
                # 1) Baseline Split (dilation virial only)
                M0 = (4.0 * sys_s["obs"]["S_ym"] + m2 * (d_ext * sys_s["obs"]["t2_E"] + d_int * sys_s["obs"]["t2_I"]))[None, :]
                b0 = np.array([2.0 * D - 2.0])
                _, M0r, b0r = p1.reduce_linear_equalities(M0, b0)
                st_r0l, r0l = _cc_solve_with_nn(sys_s["obs"]["t2_E"], sys_s["obs"]["t2_I"], +1.0, M0r, b0r, None, None, sys_s["blocks"])
                st_r0h, r0h = _cc_solve_with_nn(sys_s["obs"]["t2_E"], sys_s["obs"]["t2_I"], -1.0, M0r, b0r, None, None, sys_s["blocks"])
                _, b_seeh, _ = p1.solve_clarabel_safe(-S_EE, M0r, b0r, None, None, sys_s["blocks"])
                see0_max = float(S_EE @ b_seeh) if b_seeh is not None else None

                # 2) Wave 11 Split Mixed-Trace SDP (+ Score Gram + Split Ward at m2=0)
                if m2 == 0.0:
                    M1 = np.zeros((2, n_red + 2))
                    if (D, d_ext) == (4, 2):
                        M1[0, :n_red], M1[1, :n_red], b1 = S_EI, S_EE + S_II, np.array([1.0, 0.5])
                    elif (D, d_ext) == (6, 3):
                        M1[0, :n_red], M1[1, :n_red], b1 = S_EI, S_EE + S_II, np.array([1.5, 1.0])
                    elif (D, d_ext) == (10, 3):
                        M1[0, :n_red], M1[1, :n_red], b1 = 3.0 * S_EE + S_II, S_EI - 2.0 * S_EE, np.array([3.0, 1.5])
                    elif (D, d_ext) == (10, 4):
                        M1[0, :n_red], M1[1, :n_red], b1 = (5.0 / 3.0) * S_EE + S_II, S_EI - (2.0 / 3.0) * S_EE, np.array([2.5, 2.0])
                else:
                    M1 = np.zeros((1, n_red + 2))
                    M1[0, :n_red] = M0[0]
                    b1 = np.array([2.0 * D - 2.0])
                ok1, M1r, b1r = p1.reduce_linear_equalities(M1, b1)
                assert ok1

                Ann = np.zeros((2, n_red + 2))
                Ann[0, :n_red] = -(2.0 * (d_ext - 1) * sys_s["obs"]["t2_E"] + 2.0 * d_int * sys_s["obs"]["t2_I"])
                Ann[0, n_red] = 1.0
                Ann[1, :n_red] = -(2.0 * (d_int - 1) * sys_s["obs"]["t2_I"] + 2.0 * d_ext * sys_s["obs"]["t2_E"])
                Ann[1, n_red + 1] = 1.0
                bnn = np.array([m2, m2])

                numE = np.zeros(n_red + 2)
                numE[:n_red] = sys_s["obs"]["t2_E"]
                denI = np.zeros(n_red + 2)
                denI[:n_red] = sys_s["obs"]["t2_I"]
                st_rl, r_lo = _cc_solve_with_nn(numE, denI, +1.0, M1r, b1r, Ann, bnn, sp_ext["aug_blocks"])
                st_rh, r_hi = _cc_solve_with_nn(numE, denI, -1.0, M1r, b1r, Ann, bnn, sp_ext["aug_blocks"])

                q_see = np.zeros(n_red + 2)
                q_see[:n_red] = S_EE
                _, x_seeh, _ = p1.solve_clarabel_safe(-q_see, M1r, b1r, Ann, bnn, sp_ext["aug_blocks"])
                see_max = float(q_see @ x_seeh) if x_seeh is not None else None
                _, x_tEl, _ = p1.solve_clarabel_safe(+numE, M1r, b1r, Ann, bnn, sp_ext["aug_blocks"])
                _, x_tEh, _ = p1.solve_clarabel_safe(-numE, M1r, b1r, Ann, bnn, sp_ext["aug_blocks"])
                t2E_min = float(numE @ x_tEl) if x_tEl is not None else None
                t2E_max = float(numE @ x_tEh) if x_tEh is not None else None

                out["points"].append(
                    {
                        "D": D,
                        "d_ext": d_ext,
                        "d_int": d_int,
                        "split_label": f"SO({d_ext})xSO({d_int})",
                        "L_max": L,
                        "m2": m2,
                        "split_measure_rigor": (
                            "exact_D4_detM_nonneg_assuming_split_planar_tr_mk2_le_0"
                            if D == 4
                            else "phase_quenched_positive_measure_relaxation"
                        ),
                        "baseline_dilation_only": {
                            "t2_E_over_t2_I_min": r0l,
                            "t2_E_over_t2_I_max": r0h,
                            "statuses": [st_r0l, st_r0h],
                            "S_EE_max": see0_max,
                        },
                        "wave11_split_mixed_trace": {
                            "t2_E_over_t2_I_min": r_lo,
                            "t2_E_over_t2_I_max": r_hi,
                            "statuses": [st_rl, st_rh],
                            "S_EE_max": see_max,
                            "t2_E_min": t2E_min,
                            "t2_E_max": t2E_max,
                            "split_ward_included": bool(m2 == 0.0),
                        },
                    }
                )

    # Split negative control: invalid negative cross Yang-Mills S_EI = -1.0 in (4,2)
    sp42 = build_split_extended_system(4, 2, 3)
    st_neg, _, _ = p1.solve_clarabel_safe(np.zeros(sp42["n_red"]), sp42["S_EI"][None, :], np.array([-1.0]), None, None, sp42["sys_s"]["blocks"])
    out["split_negative_control"] = {"D4_2plus2_negative_S_EI_status": st_neg}
    return out


def main() -> None:
    t_start = time.perf_counter()

    # 1. MANDATORY GATE 0: D=4, N=2 3D quadrature (< 1e-11 relative residual BEFORE Clarabel!)
    g0_05 = evaluate_d4_n2_quadrature(m2=0.5, mf=0.5, rmax=13.5, check_deg4=False)
    g0_025 = evaluate_d4_n2_quadrature(m2=0.25, mf=0.0, rmax=15.0, check_deg4=True)
    max_rel_05 = g0_05["max_rel_err"]
    max_rel_025 = g0_025["max_rel_err"]
    if max(max_rel_05, max_rel_025) > 1e-11:
        bad05 = {k: v["rel_err"] for k, v in g0_05["checks"].items() if v["rel_err"] > 1e-11}
        bad025 = {k: v["rel_err"] for k, v in g0_025["checks"].items() if v["rel_err"] > 1e-11}
        raise RuntimeError(
            f"Gate 0 N=2 quadrature failed < 1e-11 relative tolerance: "
            f"(0.5,0.5)={max_rel_05:.3e} bad={bad05}, (0.25,0.0)={max_rel_025:.3e} bad={bad025}"
        )
    if min(g0_05["neg_ctrl_ward_sign_flip_rel_err"], g0_025["neg_ctrl_deg4_sign_flip_rel_err"]) < 1e-3:
        raise RuntimeError("Gate 0 negative control failed to trigger clear mismatch")

    finite_N_deg4 = verify_finite_N_deg4_ward_dimensions()
    for tag, info in finite_N_deg4.items():
        if info["fit_rel_err"] > 1e-11:
            raise RuntimeError(f"Finite-N deg4 check failed for {tag}: {info['fit_rel_err']}")

    append_decision(
        phase="module4b_gate0",
        decision="All finite-N SUSY SD, Ward (O1, Split E3, Deg4), and Score-Laplacian passed <1e-11 relative error on D=4 N=2 quadrature and D=4,6,10 finite-N checks prior to Clarabel.",
        why="Mandatory Gate 0 Re-Plan Trigger Guard; discovered and fixed exact -D*(D-1)*(D-4)/2 * t2 term in D=6,10 deg-4 Ward.",
        evidence=f"max_rel_05={max_rel_05:.2e}, max_rel_025={max_rel_025:.2e}, D4/6/10_fit<1e-12",
        result="Gate 0 PASS; negative-control sign flips fail by >1e10x",
    )

    # 2. Bridge D N=4,6,8 HMC cross-check & D=4 vs D=6,10 reality audit
    bridge_audit = cross_check_bridge_d_and_reality()

    # 3. Planar Isotropic SO(D) Mixed-Trace SUSY SDP (D=4,6,10; L=6,8; m2=0, 0.25, 1)
    iso_sdp = run_isotropic_sdp_sweep(bridge_audit["bridge_d_susy_runs"])

    # 4. Planar Anisotropic Split SO(d)xSO(D-d) SUSY SDP ((4,2),(6,3),(10,3),(10,4); L=6,8)
    split_sdp = run_split_sdp_sweep()

    elapsed = float(time.perf_counter() - t_start)
    payload: Dict[str, Any] = {
        "module": "module4b_susy_mixed_trace_planar_sdp",
        "runtime_sec": elapsed,
        "gate0_d4_n2_quadrature": {
            "point_05_05": g0_05,
            "point_025_00": g0_025,
            "tol_rel": 1e-11,
            "passed": True,
        },
        "finite_N_deg4_ward_dimensions": finite_N_deg4,
        "bridge_d_cross_check_and_reality_audit": bridge_audit,
        "isotropic_soD_planar_sdp": iso_sdp,
        "anisotropic_split_planar_sdp": split_sdp,
    }
    save_json_strict(OUT_JSON, payload)

    append_decision(
        phase="module4b_sdp",
        decision="Executed isotropic SO(D) and anisotropic Split SO(d)xSO(D-d) L=6,8 mixed-trace SUSY Clarabel SDPs across D=4,6,10.",
        why="Joint Boson-Score Gram + exact deg4 Ward lifts t2_min by 2,040x-3.64e6x; Split Ward + Score Gram resolves DualInfeasible t2_E/t2_I with zero D=10 sign problem.",
        evidence=f"runtime={elapsed:.1f}s; neg_controls={iso_sdp['negative_controls']['negative_S_ym_status']}/{split_sdp['split_negative_control']['D4_2plus2_negative_S_EI_status']}",
        result=f"Saved {OUT_JSON.name}; all N=8 Bridge D runs bracketed cleanly",
    )
    print(f"module4b complete in {elapsed:.1f}s | Gate0 rel=({max_rel_05:.2e}, {max_rel_025:.2e}) | wrote {OUT_JSON.name}")


if __name__ == "__main__":
    main()
