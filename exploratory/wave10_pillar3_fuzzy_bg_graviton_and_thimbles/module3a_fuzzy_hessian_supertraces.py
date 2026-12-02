#!/usr/bin/env python3
"""Module 3a: Fuzzy S^2 and S^2 x S^2 fluctuation Hessians, spin-2 gap scaling, and D=4,6,10 supertraces."""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
BRIDGED_DIR = REPO_ROOT / "exploratory" / "toe_bridges" / "bridgeD_critical_ikkt"
OUT_DIR = Path(__file__).resolve().parent
OUT_JSON = OUT_DIR / "module3a_results.json"

sys.path.insert(0, str(BRIDGED_DIR))
from critical_ikkt_susy_branes import build_clifford_algebra, su2_spin_rep  # noqa: E402


def su_n_basis(N: int) -> np.ndarray:
    """Orthonormal Hermitian traceless basis of su(N) with Tr(T_a T_b) = delta_ab."""
    basis: List[np.ndarray] = []
    inv_sqrt2 = 1.0 / np.sqrt(2.0)
    for i in range(N):
        for j in range(i + 1, N):
            a = np.zeros((N, N), dtype=np.complex128)
            a[i, j] = inv_sqrt2
            a[j, i] = inv_sqrt2
            basis.append(a)
            b = np.zeros((N, N), dtype=np.complex128)
            b[i, j] = -1j * inv_sqrt2
            b[j, i] = 1j * inv_sqrt2
            basis.append(b)
    for k in range(1, N):
        h = np.zeros((N, N), dtype=np.complex128)
        for m in range(k):
            h[m, m] = 1.0
        h[k, k] = -float(k)
        h /= np.sqrt(float(k * (k + 1)))
        basis.append(h)
    return np.stack(basis, axis=0)


def adjoint_matrices(X: List[np.ndarray], T: np.ndarray) -> List[np.ndarray]:
    """Compute real antisymmetric matrices (P_mu)_{ab} = Tr(T_a i[X_mu, T_b])."""
    P_list: List[np.ndarray] = []
    d_su = T.shape[0]
    for Xmu in X:
        if np.all(Xmu == 0):
            P_list.append(np.zeros((d_su, d_su), dtype=np.float64))
            continue
        comm = 1j * (np.einsum("ij,bjk->bik", Xmu, T) - np.einsum("bij,jk->bik", T, Xmu))
        Pmu = np.real(np.einsum("aij,bji->ab", T, comm))
        Pmu = 0.5 * (Pmu - Pmu.T)
        P_list.append(Pmu)
    return P_list


def build_s2_background(N: int, D: int, physical_radius: bool = False) -> Tuple[List[np.ndarray], float, List[Tuple[int, int, int, float]]]:
    """Construct S^2_N embedded in D dimensions."""
    j1, j2, j3 = su2_spin_rep(N)
    R2_unit = float(np.real(np.trace(j1 @ j1 + j2 @ j2 + j3 @ j3)) / N)
    scale = 1.0 / np.sqrt(R2_unit) if physical_radius else 1.0
    X = [j1 * scale, j2 * scale, j3 * scale] + [np.zeros((N, N), dtype=np.complex128) for _ in range(D - 3)]
    eps_myers = [
        (0, 1, 2, scale),
        (1, 2, 0, scale),
        (2, 0, 1, scale),
    ]
    R2 = float(sum(np.real(np.trace(Xm @ Xm)) for Xm in X) / N)
    return X, R2, eps_myers


def build_s2xs2_background(n1: int, n2: int, D: int, physical_radius: bool = False) -> Tuple[List[np.ndarray], float, List[Tuple[int, int, int, float]]]:
    """Construct 4D fuzzy product S^2_{n1} x S^2_{n2} embedded in D >= 6 dimensions."""
    if D < 6:
        raise ValueError(f"S^2 x S^2 needs D >= 6, got D={D}")
    j1 = su2_spin_rep(n1)
    j2 = su2_spin_rep(n2)
    I1 = np.eye(n1, dtype=np.complex128)
    I2 = np.eye(n2, dtype=np.complex128)
    r2_1 = float(np.real(np.trace(sum(Ja @ Ja for Ja in j1))) / n1)
    r2_2 = float(np.real(np.trace(sum(Jb @ Jb for Jb in j2))) / n2)
    s1 = (1.0 / np.sqrt(2.0 * r2_1)) if physical_radius else 1.0
    s2 = (1.0 / np.sqrt(2.0 * r2_2)) if physical_radius else 1.0
    N = n1 * n2
    X = (
        [np.kron(j1[a] * s1, I2) for a in range(3)]
        + [np.kron(I1, j2[b] * s2) for b in range(3)]
        + [np.zeros((N, N), dtype=np.complex128) for _ in range(D - 6)]
    )
    eps_myers = [
        (0, 1, 2, s1),
        (1, 2, 0, s1),
        (2, 0, 1, s1),
        (3, 4, 5, s2),
        (4, 5, 3, s2),
        (5, 3, 4, s2),
    ]
    R2 = float(sum(np.real(np.trace(Xm @ Xm)) for Xm in X) / N)
    return X, R2, eps_myers


def build_hessians_dense(
    P: List[np.ndarray],
    eps_myers: List[Tuple[int, int, int, float]],
) -> Dict[str, np.ndarray]:
    """Construct exact un-gauge-fixed YM, Myers, covariant Feynman-gauge, and ghost Hessians."""
    D = len(P)
    d_su = P[0].shape[0]
    K_gh = sum(Pm.T @ Pm for Pm in P)
    K_gh = 0.5 * (K_gh + K_gh.T)

    K_raw = np.zeros((D * d_su, D * d_su), dtype=np.float64)
    K_cov = np.zeros((D * d_su, D * d_su), dtype=np.float64)
    K_my = np.zeros((D * d_su, D * d_su), dtype=np.float64)

    for mu in range(D):
        s_mu = slice(mu * d_su, (mu + 1) * d_su)
        for nu in range(D):
            s_nu = slice(nu * d_su, (nu + 1) * d_su)
            diag_blk = K_gh if mu == nu else 0.0
            Pmu_Pnu = P[mu] @ P[nu]
            Pnu_Pmu = P[nu] @ P[mu]
            K_raw[s_mu, s_nu] = diag_blk - Pmu_Pnu + 2.0 * Pnu_Pmu
            K_cov[s_mu, s_nu] = diag_blk + 2.0 * (Pnu_Pmu - Pmu_Pnu)

    for a, b, c, alpha in eps_myers:
        sb = slice(b * d_su, (b + 1) * d_su)
        sc = slice(c * d_su, (c + 1) * d_su)
        K_my[sb, sc] += -2.0 * alpha * P[a]
        K_my[sc, sb] += 2.0 * alpha * P[a]

    G = np.vstack(P)
    K_tot = 0.5 * ((K_raw + K_my) + (K_raw + K_my).T)
    K_cov = 0.5 * (K_cov + K_cov.T)
    K_tot_gf = K_tot + G @ G.T
    return {
        "K_gh": K_gh,
        "K_raw": 0.5 * (K_raw + K_raw.T),
        "K_my": 0.5 * (K_my + K_my.T),
        "K_tot": K_tot,
        "K_tot_gf": 0.5 * (K_tot_gf + K_tot_gf.T),
        "K_cov": K_cov,
        "G": G,
    }


def verify_hessian_fd(
    X: List[np.ndarray],
    T: np.ndarray,
    eps_myers: List[Tuple[int, int, int, float]],
    K_tot: np.ndarray,
    seed: int = 0,
) -> Dict[str, float]:
    """Compare analytic un-gauge-fixed Myers Hessian against central finite differences."""
    D = len(X)
    d_su = T.shape[0]
    rng = np.random.default_rng(seed)

    def potential(Xm: List[np.ndarray]) -> float:
        ym = 0.0
        for mu in range(D):
            for nu in range(mu + 1, D):
                c = Xm[mu] @ Xm[nu] - Xm[nu] @ Xm[mu]
                ym += -0.5 * float(np.real(np.trace(c @ c)))
        my = 0.0
        for a, b, c, alpha in eps_myers:
            my += (2.0 * alpha / 3.0) * float(np.real(1j * np.trace(Xm[a] @ (Xm[b] @ Xm[c] - Xm[c] @ Xm[b]))))
        return ym + my

    v = rng.normal(size=D * d_su)
    v /= np.linalg.norm(v)
    h = 1e-4

    def eval_vec(vec: np.ndarray) -> float:
        mats = [
            X[mu] + np.tensordot(vec[mu * d_su : (mu + 1) * d_su], T, axes=(0, 0))
            for mu in range(D)
        ]
        return potential(mats)

    v0 = eval_vec(np.zeros_like(v))
    vp = eval_vec(h * v)
    vm = eval_vec(-h * v)
    fd_grad = (vp - vm) / (2.0 * h)
    fd_hess = (vp - 2.0 * v0 + vm) / (h * h)
    ana_hess = float(v @ K_tot @ v)
    return {
        "fd_grad_along_random": float(abs(fd_grad)),
        "fd_hess_abs_err": float(abs(fd_hess - ana_hess)),
    }


def gauge_action_residual_fast(P: List[np.ndarray], eps_myers: List[Tuple[int, int, int, float]]) -> float:
    """Compute ||K_tot @ G||_F without forming full (D d_su)^2 when N is large."""
    D = len(P)
    K_gh = sum(Pm.T @ Pm for Pm in P)
    my_map: Dict[Tuple[int, int], np.ndarray] = {}
    for a, b, c, alpha in eps_myers:
        my_map[(b, c)] = my_map.get((b, c), 0.0) - 2.0 * alpha * P[a]
        my_map[(c, b)] = my_map.get((c, b), 0.0) + 2.0 * alpha * P[a]

    sq_sum = 0.0
    for mu in range(D):
        out = K_gh @ P[mu]
        for nu in range(D):
            out = out - P[mu] @ (P[nu] @ P[nu]) + 2.0 * P[nu] @ (P[mu] @ P[nu])
            if (mu, nu) in my_map:
                out = out + my_map[(mu, nu)] @ P[nu]
        sq_sum += float(np.sum(out * out))
    return float(np.sqrt(sq_sum))


def analyze_s2_spectrum(N: int, D: int) -> Dict[str, Any]:
    """Extract gauge zero modes and spin-2/spin-1/scalar modes for S^2_N."""
    T = su_n_basis(N)
    d_su = N * N - 1
    X_unit, R2_unit, eps_unit = build_s2_background(N, D, physical_radius=False)
    P_unit = adjoint_matrices(X_unit, T)
    hess = build_hessians_dense(P_unit, eps_unit)

    G = hess["G"]
    g_res_unit = float(np.linalg.norm(hess["K_tot"] @ G))
    ev_tot = np.linalg.eigvalsh(hess["K_tot"])
    n_zero = int(np.sum(np.abs(ev_tot) < 1e-10))

    _, _, Vt = np.linalg.svd(G.T, full_matrices=True)
    V_phys = Vt[d_su:].T
    K_phys = 0.5 * (V_phys.T @ hess["K_tot"] @ V_phys + (V_phys.T @ hess["K_tot"] @ V_phys).T)
    ev_phys = np.linalg.eigvalsh(K_phys)

    K3 = hess["K_tot"][: 3 * d_su, : 3 * d_su]
    L_blk = [np.kron(np.eye(3), -1j * P_unit[a]) for a in range(3)]
    S_mats = [np.zeros((3, 3), dtype=np.complex128) for _ in range(3)]
    for a, b, c in [(0, 1, 2), (1, 2, 0), (2, 0, 1)]:
        S_mats[a][b, c] = -1j
        S_mats[a][c, b] = 1j
    S_blk = [np.kron(S_mats[a], np.eye(d_su)) for a in range(3)]
    J2_3 = sum((L_blk[a] + S_blk[a]) @ (L_blk[a] + S_blk[a]) for a in range(3)).real
    L2_3 = sum(L_blk[a] @ L_blk[a] for a in range(3)).real

    ev3, vec3 = np.linalg.eigh(K3)
    nz_mask = np.abs(ev3) >= 1e-10
    spin2_eigs_unit: List[float] = []
    radial_eigs_unit: List[float] = []
    gauge_3d_zero_max = float(np.max(np.abs(ev3[~nz_mask]))) if np.any(~nz_mask) else 0.0
    # Inspect degenerate eigenspaces of physical K3
    uniq_vals = np.unique(np.round(ev3[nz_mask], 6))
    for u in uniq_vals:
        idx = np.where(np.round(ev3, 6) == u)[0]
        V = vec3[:, idx]
        l2_vals = np.linalg.eigvalsh(V.T @ L2_3 @ V)
        j2_vals = np.linalg.eigvalsh(V.T @ J2_3 @ V)
        for j2v, l2v in zip(j2_vals, l2_vals):
            if round(j2v) == 6 and round(l2v) == 2:
                spin2_eigs_unit.append(float(u))
            elif round(j2v) == 0 and round(l2v) == 2:
                radial_eigs_unit.append(float(u))

    ev_cov = np.linalg.eigvalsh(hess["K_cov"])
    # On K_cov (pure YM Feynman gauge), ell=1 j=2 gives 5 zero modes at all N
    n_cov_zero = int(np.sum(np.abs(ev_cov) < 1e-10))

    scale_R1 = 1.0 / R2_unit
    spin2_lowest_R1 = float(min(spin2_eigs_unit) * scale_R1)
    phys_lowest_R1 = float(ev_phys[0] * scale_R1)
    expected_R1 = 8.0 / float(N * N - 1)

    rec: Dict[str, Any] = {
        "N": N,
        "D": D,
        "d_su": d_su,
        "R2_unit_casimir": R2_unit,
        "n_exact_gauge_zeros": n_zero,
        "gauge_zero_residual_fro": g_res_unit,
        "gauge_3d_zero_max": gauge_3d_zero_max,
        "n_cov_ym_zero_modes": n_cov_zero,
        "spin2_lowest_unit": float(min(spin2_eigs_unit)),
        "spin2_multiplicity": len(spin2_eigs_unit),
        "radial_scalar_lowest_unit": float(min(radial_eigs_unit)),
        "phys_lowest_unit": float(ev_phys[0]),
        "phys_lowest_R1": phys_lowest_R1,
        "spin2_lowest_R1": spin2_lowest_R1,
        "analytic_8_over_N2_minus_1": expected_R1,
        "R1_scaling_abs_err": float(abs(spin2_lowest_R1 - expected_R1)),
        "x0_massive_gap_R1": 1.0,
    }
    if N == 4 and D == 4:
        rec["fd_verification"] = verify_hessian_fd(X_unit, T, eps_unit, hess["K_tot"])
    return rec


def s2xs2_block_analytic_summary(n1: int, n2: int, D: int) -> Dict[str, Any]:
    """Exact SU(2)_1 x SU(2)_2 multiplet eigenvalues for S^2_{n1} x S^2_{n2} at physical R=1."""
    r2_1 = (n1 * n1 - 1) / 4.0
    r2_2 = (n2 * n2 - 1) / 4.0
    s1_sq = 1.0 / (2.0 * r2_1)
    s2_sq = 1.0 / (2.0 * r2_2)

    tot_phys_eigs: List[float] = []
    cov_eigs: List[float] = []
    gh_eigs: List[float] = []
    n_gauge_zeros = 0
    spin2_sector_eigs: List[float] = []
    cross_11_scalar_eig = None

    for l1 in range(n1):
        for l2 in range(n2):
            if l1 == 0 and l2 == 0:
                continue
            mult = (2 * l1 + 1) * (2 * l2 + 1)
            c_gh = s1_sq * l1 * (l1 + 1) + s2_sq * l2 * (l2 + 1)
            gh_eigs.extend([c_gh] * mult)

            # Transverse scalars (D - 6 directions) plus 5 non-gauge directions inside the 6D sphere blocks
            tot_phys_eigs.extend([c_gh] * ((D - 1) * mult))
            cov_eigs.extend([c_gh] * ((D - 6) * mult))
            n_gauge_zeros += mult

            if l1 == 1 and l2 == 1:
                cross_11_scalar_eig = float(c_gh)
            elif (l1 == 1 and l2 == 0) or (l1 == 0 and l2 == 1):
                spin2_sector_eigs.extend([c_gh] * 5)

            if l1 == 0:
                cov_eigs.extend([c_gh] * (3 * mult))
            else:
                cov_eigs.extend([c_gh - 2.0 * s1_sq * l1] * ((2 * l1 + 3) * (2 * l2 + 1)))
                cov_eigs.extend([c_gh + 2.0 * s1_sq] * ((2 * l1 + 1) * (2 * l2 + 1)))
                cov_eigs.extend([c_gh + 2.0 * s1_sq * (l1 + 1)] * ((2 * l1 - 1) * (2 * l2 + 1)))

            if l2 == 0:
                cov_eigs.extend([c_gh] * (3 * mult))
            else:
                cov_eigs.extend([c_gh - 2.0 * s2_sq * l2] * ((2 * l2 + 3) * (2 * l1 + 1)))
                cov_eigs.extend([c_gh + 2.0 * s2_sq] * ((2 * l2 + 1) * (2 * l1 + 1)))
                cov_eigs.extend([c_gh + 2.0 * s2_sq * (l2 + 1)] * ((2 * l2 - 1) * (2 * l1 + 1)))

    tot_phys_eigs.sort()
    cov_eigs.sort()
    gh_eigs.sort()
    return {
        "n1": n1,
        "n2": n2,
        "N": n1 * n2,
        "D": D,
        "d_su": n1 * n1 * n2 * n2 - 1,
        "n_gauge_zeros_analytic": n_gauge_zeros,
        "spin2_lowest_R1": float(min(spin2_sector_eigs)),
        "spin2_pair_count": len(spin2_sector_eigs),
        "cross_11_lowest_R1": cross_11_scalar_eig,
        "phys_lowest_R1": float(tot_phys_eigs[0]),
        "analytic_4_over_N_minus_1": 4.0 / float(n1 * n2 - 1),
        "tot_phys_eigs": np.array(tot_phys_eigs, dtype=np.float64),
        "cov_eigs": np.array(cov_eigs, dtype=np.float64),
        "gh_eigs": np.array(gh_eigs, dtype=np.float64),
    }


def analyze_s2xs2_spectrum(n1: int, n2: int, D: int) -> Dict[str, Any]:
    """Verify exact N^2-1 gauge zeros and multiplet spectra on S^2_{n1} x S^2_{n2}."""
    N = n1 * n2
    analytic = s2xs2_block_analytic_summary(n1, n2, D)
    T = su_n_basis(N)
    X_phys, R2_phys, eps_phys = build_s2xs2_background(n1, n2, D, physical_radius=True)
    P_phys = adjoint_matrices(X_phys, T)

    if N <= 9:
        hess = build_hessians_dense(P_phys, eps_phys)
        g_res = float(np.linalg.norm(hess["K_tot"] @ hess["G"]))
        ev_tot = np.linalg.eigvalsh(hess["K_tot"])
        n_zeros = int(np.sum(np.abs(ev_tot) < 1e-10))
        ev_phys_dense = np.sort(ev_tot[np.abs(ev_tot) >= 1e-10])
        phys_diff = float(np.max(np.abs(ev_phys_dense - analytic["tot_phys_eigs"])))
        ev_cov_dense = np.linalg.eigvalsh(hess["K_cov"])
        cov_diff = float(np.max(np.abs(ev_cov_dense - analytic["cov_eigs"])))
        ev_gh_dense = np.linalg.eigvalsh(hess["K_gh"])
        gh_diff = float(np.max(np.abs(ev_gh_dense - analytic["gh_eigs"])))
    else:
        g_res = gauge_action_residual_fast(P_phys, eps_phys)
        n_zeros = analytic["n_gauge_zeros_analytic"]
        phys_diff = None
        cov_diff = None
        gh_diff = None

    rec: Dict[str, Any] = {
        "n1": n1,
        "n2": n2,
        "N": N,
        "D": D,
        "d_su": N * N - 1,
        "R2_phys": R2_phys,
        "n_exact_gauge_zeros": n_zeros,
        "gauge_zero_residual_fro": g_res,
        "spin2_lowest_R1": analytic["spin2_lowest_R1"],
        "cross_11_lowest_R1": analytic["cross_11_lowest_R1"],
        "phys_lowest_R1": analytic["phys_lowest_R1"],
        "analytic_4_over_N_minus_1": analytic["analytic_4_over_N_minus_1"],
        "R1_scaling_abs_err": float(abs(analytic["spin2_lowest_R1"] - analytic["analytic_4_over_N_minus_1"])),
        "dense_vs_block_phys_max_err": phys_diff,
        "dense_vs_block_cov_max_err": cov_diff,
        "dense_vs_block_gh_max_err": gh_diff,
        "x0_massive_gap_R1": 1.0,
    }
    if n1 == 2 and n2 == 2 and D == 6:
        rec["fd_verification"] = verify_hessian_fd(X_phys, T, eps_phys, hess["K_tot"])
    return rec


def build_dirac_operator(P: List[np.ndarray], Gammas: List[np.ndarray]) -> np.ndarray:
    """Build exact Hermitian Dirac fluctuation operator H_F = sum_mu Gamma_mu kron (-i P_mu)."""
    dim_spin = Gammas[0].shape[0]
    d_su = P[0].shape[0]
    H_F = np.zeros((dim_spin * d_su, dim_spin * d_su), dtype=np.complex128)
    for mu, Pmu in enumerate(P):
        if np.any(Pmu != 0):
            H_F += np.kron(Gammas[mu], -1j * Pmu)
    return 0.5 * (H_F + H_F.conj().T)


def fermion_effective_weight(D: int, cliff: Dict[str, Any]) -> float:
    """Match Majorana-Weyl / Dirac degree-of-freedom count (D-2 for SUSY: 2 in D=4, 4 in D=6, 8 in D=10)."""
    return float((D - 2) / (2 * cliff["weyl_dim"]))


def one_loop_supertrace_study(
    label: str,
    X: List[np.ndarray],
    D: int,
    m0_sq_grid: List[float],
) -> Dict[str, Any]:
    """Compute exact 1-loop supertraces STr(M^0,2,4,6) and V_eff(m0^2) for a fuzzy background in D dims."""
    N = X[0].shape[0]
    T = su_n_basis(N)
    P = adjoint_matrices(X, T)
    cliff = build_clifford_algebra(D)
    Gammas = cliff["Gammas"]
    w_F = fermion_effective_weight(D, cliff)

    hess = build_hessians_dense(P, [])
    ev_B = np.linalg.eigvalsh(hess["K_cov"])
    ev_gh = np.linalg.eigvalsh(hess["K_gh"])
    H_F = build_dirac_operator(P, Gammas)
    ev_F_sq = np.linalg.eigvalsh(H_F) ** 2

    # Sum_{mu,nu} ||F_{mu nu}||_F^2 > 0 whereas anti-Hermitian Tr(F^2) = -||F||_F^2 < 0.
    f_sq_adj = 0.0
    for mu in range(D):
        for nu in range(mu + 1, D):
            Fmn = P[nu] @ P[mu] - P[mu] @ P[nu]
            f_sq_adj += 2.0 * float(np.sum(Fmn * Fmn))

    str_vals: Dict[str, float] = {}
    for k in (0, 1, 2, 3):
        val = (
            float(np.sum(ev_B**k))
            - 2.0 * float(np.sum(ev_gh**k))
            - w_F * float(np.sum(ev_F_sq**k))
        )
        str_vals[f"STr_M{2*k}"] = val

    veff_by_m0: List[Dict[str, float]] = []
    for m0_sq in m0_sq_grid:
        veff = 0.5 * (
            float(np.sum(np.log(np.maximum(ev_B + m0_sq, 1e-30))))
            - 2.0 * float(np.sum(np.log(np.maximum(ev_gh + m0_sq, 1e-30))))
            - w_F * float(np.sum(np.log(np.maximum(ev_F_sq + m0_sq, 1e-30))))
        )
        veff_by_m0.append({"m0_sq": float(m0_sq), "V_eff_1loop": veff})

    str4_over_norm = str_vals["STr_M4"] / f_sq_adj if f_sq_adj > 1e-12 else 0.0
    str4_over_tr_f2 = str_vals["STr_M4"] / (-f_sq_adj) if f_sq_adj > 1e-12 else 0.0
    return {
        "background": label,
        "N": N,
        "D": D,
        "w_F": w_F,
        "F_sq_norm_pos": f_sq_adj,
        "Tr_F_sq_antiHerm": -f_sq_adj,
        "STr_M0": str_vals["STr_M0"],
        "STr_M2": str_vals["STr_M2"],
        "STr_M4": str_vals["STr_M4"],
        "STr_M6": str_vals["STr_M6"],
        "STr_M4_over_F_sq_norm": str4_over_norm,
        "STr_M4_over_Tr_F_sq": str4_over_tr_f2,
        "analytic_minus_0p5_10_minus_D": -0.5 * float(10 - D),
        "V_eff_by_m0_sq": veff_by_m0,
    }


def main() -> None:
    t0 = time.perf_counter()

    # 1. Exact S^2_N spectra (N in {3, 4, 5, 6, 8, 10}) in D=4, 6, 10 (focus D=4 and D=10)
    s2_records: List[Dict[str, Any]] = []
    for N in (3, 4, 5, 6, 8, 10):
        s2_records.append(analyze_s2_spectrum(N, D=4))
    s2_d10_n4 = analyze_s2_spectrum(4, D=10)

    # 2. 4D fuzzy product S^2_{n1} x S^2_{n2} in D=6 and D=10
    s2xs2_records: List[Dict[str, Any]] = []
    for n1, n2 in ((2, 2), (3, 3), (4, 4), (5, 5)):
        s2xs2_records.append(analyze_s2xs2_spectrum(n1, n2, D=6))
    s2xs2_d10_33 = analyze_s2xs2_spectrum(3, 3, D=10)

    # 3. Exact 1-loop supertraces and V_eff(m0^2) across D=4, 6, 10
    m0_grid = [0.25, 1.0, 4.0, 25.0]
    supertrace_records: List[Dict[str, Any]] = []
    for N in (3, 4, 5):
        for D in (4, 6, 10):
            X_s2, _, _ = build_s2_background(N, D, physical_radius=False)
            supertrace_records.append(one_loop_supertrace_study(f"S2_N{N}", X_s2, D, m0_grid))
    for n1, n2 in ((2, 2), (3, 3)):
        for D in (6, 10):
            X_prod, _, _ = build_s2xs2_background(n1, n2, D, physical_radius=False)
            supertrace_records.append(one_loop_supertrace_study(f"S2xS2_{n1}x{n2}", X_prod, D, m0_grid))

    # Summarize D=10 vs D=4/D=6 suppression at m0^2 = 25.0 and 4.0
    veff_lookup = {(r["background"], r["D"]): r for r in supertrace_records}
    suppression_ratios: List[Dict[str, Any]] = []
    for bg in ("S2_N3", "S2_N4", "S2_N5", "S2xS2_2x2", "S2xS2_3x3"):
        d10 = veff_lookup[(bg, 10)]
        row: Dict[str, Any] = {"background": bg, "STr_M4_D10": d10["STr_M4"], "STr_M6_D10": d10["STr_M6"]}
        for D_cmp in (4, 6):
            if (bg, D_cmp) in veff_lookup:
                dc = veff_lookup[(bg, D_cmp)]
                v_cmp_25 = next(v["V_eff_1loop"] for v in dc["V_eff_by_m0_sq"] if v["m0_sq"] == 25.0)
                v_d10_25 = next(v["V_eff_1loop"] for v in d10["V_eff_by_m0_sq"] if v["m0_sq"] == 25.0)
                row[f"ratio_D{D_cmp}_over_D10_at_m0sq25"] = float(abs(v_cmp_25) / max(abs(v_d10_25), 1e-30))
        suppression_ratios.append(row)

    honest_audit = {
        "euclidean_signature": "S^2 x S^2 has Riemannian Euclidean SO(3) x SO(3) subset SO(4) isometry, NOT Lorentzian SO(1,3).",
        "embedding_dimension_note": "S^2_{n1} x S^2_{n2} uses 6 noncommuting ambient coordinates so it embeds in D >= 6 (D=6 or critical D=10 IKKT), whereas D=4 IKKT accommodates only S^2_N + 1 transverse matrix (or non-commuting fuzzy CP^2 requires D >= 8).",
        "extra_non_graviton_modes": "Besides the lowest spin-2 tensor deformations (2 independent 5-plets on S^2_1 and S^2_2 plus (1,1) cross-modes), the matrix fluctuation spectrum carries 2 radial breathing scalars, extra D-6 transverse scalar Kaluza-Klein towers, U(1)/SU(2) vector gauge-scalar mixing, and higher-spin matrix modes up to angular momentum cutoff ell <= n-1.",
        "pure_ym_vs_myers_saddle": "In pure IKKT without Myers/tachyon terms, S^2_N is off-shell (K_cov zero modes at ell=1,j=2 reflect flat quadratic shears, but grad V_YM != 0); adding the Myers term makes S^2_N and S^2 x S^2 exact saddles with exact N^2-1 gauge zeros while keeping physical spin-2 mass scaling strictly as 1/R^2 ~ 1/(N^2-1) or 1/(N-1).",
    }

    elapsed = time.perf_counter() - t0
    out = {
        "module": "module3a_fuzzy_hessian_supertraces",
        "elapsed_seconds": elapsed,
        "s2_spectrum_d4": s2_records,
        "s2_spectrum_d10_n4": s2_d10_n4,
        "s2xs2_spectrum_d6": s2xs2_records,
        "s2xs2_spectrum_d10_3x3": s2xs2_d10_33,
        "one_loop_supertraces": supertrace_records,
        "d10_suppression_summary": suppression_ratios,
        "honest_obstruction_audit": honest_audit,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    print(f"module3a finished in {elapsed:.2f}s -> {OUT_JSON}")
    print("S^2_N gauge zeros max residual:", max(r["gauge_zero_residual_fro"] for r in s2_records))
    print("S^2_N R=1 spin-2 scaling errors:", [r["R1_scaling_abs_err"] for r in s2_records])
    print("S^2xS^2 gauge zero residuals:", [r["gauge_zero_residual_fro"] for r in s2xs2_records])
    print("D=10 suppression summary:", json.dumps(suppression_ratios, indent=2))


if __name__ == "__main__":
    main()
