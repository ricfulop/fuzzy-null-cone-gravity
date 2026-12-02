"""Module 3B: SU(N<=12) 4th-Order Symplectic Yoshida Integrator & Benettin Lyapunov Spectrum
for Classical Real-Time Gauged 3-Matrix BMN and 4-Matrix BFSS/IKKT Bosonic Quantum Mechanics.

Hamiltonian:
    H = (1/2) sum_{i=1}^d Tr(P_i^2) + (mu^2 / 2) sum_{i=1}^d Tr(X_i^2)
      - (g^2 / 4) sum_{i,j=1}^d Tr([X_i, X_j]^2) + i * alpha * sum_{i,j,k=1}^3 eps_{ijk} Tr(X_i X_j X_k)
subject to exact Gauss-law constraint:
    G = sum_{i=1}^d [X_i, P_i] = 0.
"""

from __future__ import annotations

import math
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import scipy.linalg as la
import torch

PILLAR3_DIR = Path(__file__).resolve().parent
if str(PILLAR3_DIR) not in sys.path:
    sys.path.insert(0, str(PILLAR3_DIR))

from common_pillar3 import append_decision, save_json_strict


_YOSHIDA_W1 = 1.0 / (2.0 - 2.0 ** (1.0 / 3.0))
_YOSHIDA_W0 = -(2.0 ** (1.0 / 3.0)) / (2.0 - 2.0 ** (1.0 / 3.0))
_YOSHIDA_C = (0.5 * _YOSHIDA_W1, 0.5 * (_YOSHIDA_W0 + _YOSHIDA_W1), 0.5 * (_YOSHIDA_W0 + _YOSHIDA_W1), 0.5 * _YOSHIDA_W1)
_YOSHIDA_D = (_YOSHIDA_W1, _YOSHIDA_W0, _YOSHIDA_W1)


def su_n_basis(N: int) -> np.ndarray:
    """Orthonormal basis T_a of traceless Hermitian N x N matrices: Tr(T_a T_b) = delta_{ab}."""
    basis: List[np.ndarray] = []
    inv_rt2 = 1.0 / math.sqrt(2.0)
    for i in range(N):
        for j in range(i + 1, N):
            A = np.zeros((N, N), dtype=np.complex128)
            A[i, j] = inv_rt2
            A[j, i] = inv_rt2
            basis.append(A)
            B = np.zeros((N, N), dtype=np.complex128)
            B[i, j] = -1j * inv_rt2
            B[j, i] = 1j * inv_rt2
            basis.append(B)
    for m in range(1, N):
        D = np.zeros((N, N), dtype=np.complex128)
        for k in range(m):
            D[k, k] = 1.0
        D[m, m] = -float(m)
        D /= math.sqrt(float(m) * (m + 1.0))
        basis.append(D)
    return np.stack(basis, axis=0)


def su2_irrep_generators(N: int) -> np.ndarray:
    """Spin s = (N-1)/2 SU(2) generators (J_1, J_2, J_3) of shape (3, N, N)."""
    s = 0.5 * (N - 1)
    m = np.arange(s, -s - 1, -1, dtype=np.float64)
    Jp = np.zeros((N, N), dtype=np.complex128)
    for idx in range(N - 1):
        Jp[idx, idx + 1] = math.sqrt((s - m[idx + 1]) * (s + m[idx + 1] + 1.0))
    Jm = Jp.conj().T
    J1 = 0.5 * (Jp + Jm)
    J2 = -0.5j * (Jp - Jm)
    J3 = np.diag(m).astype(np.complex128)
    return np.stack([J1, J2, J3], axis=0)


def project_gauss_momentum(X: np.ndarray, P_raw: np.ndarray, basis: np.ndarray) -> np.ndarray:
    """Orthogonally project P_raw onto exact Gauss kernel sum_i [X_i, P_i] = 0."""
    N = X.shape[1]
    rhs_H = 1j * np.sum(X @ P_raw - P_raw @ X, axis=0)
    rhs_H = 0.5 * (rhs_H + rhs_H.conj().T)
    rhs_vec = np.real(np.einsum("aij,ji->a", basis, rhs_H))
    C1 = X[:, None, :, :] @ basis[None, :, :, :] - basis[None, :, :, :] @ X[:, None, :, :]
    M = -np.real(np.einsum("ibjk,iakj->ba", C1, C1))
    coeff = la.lstsq(M, rhs_vec)[0]
    Lam = np.einsum("a,aij->ij", coeff, 1j * basis)
    P = P_raw + (X @ Lam - Lam @ X)
    P = 0.5 * (P + P.conj().transpose(0, 2, 1))
    P -= np.trace(P, axis1=1, axis2=2)[:, None, None] / float(N)
    return P


def compute_energy_observables(X: np.ndarray, P: np.ndarray, mu: float, g: float, alpha: float) -> Dict[str, float]:
    """Evaluate K, R^2, Y_4, M_3, E_tot, and Gauss norm ||G||_F."""
    d = X.shape[0]
    K = 0.5 * float(np.sum(np.real(np.einsum("dij,dji->d", P, P))))
    R2 = float(np.sum(np.real(np.einsum("dij,dji->d", X, X))))
    C = X[:, None, :, :] @ X[None, :, :, :] - X[None, :, :, :] @ X[:, None, :, :]
    Y4 = -float(np.sum(np.real(np.einsum("abij,abji->ab", C, C))))
    M3 = 3.0 * float(np.real(1j * np.trace(X[0] @ C[1, 2]))) if d == 3 else 0.0
    V = 0.5 * (mu ** 2) * R2 + 0.25 * (g ** 2) * Y4 + alpha * M3
    G = np.sum(X @ P - P @ X, axis=0)
    return {
        "E": K + V,
        "K": K,
        "V": V,
        "R2": R2,
        "Y4": Y4,
        "M3": M3,
        "G_norm": float(la.norm(G)),
    }


def _force_and_tangent(
    X: np.ndarray,
    dX: np.ndarray,
    mu: float,
    g: float,
    alpha: float,
) -> Tuple[np.ndarray, np.ndarray]:
    """Exact Hamiltonian force F_i = -dV/dX_i and linearized tangent variational force."""
    d = X.shape[0]
    C = X[:, None, :, :] @ X[None, :, :, :] - X[None, :, :, :] @ X[:, None, :, :]
    F = -(mu ** 2) * X - (g ** 2) * np.sum(X[:, None, :, :] @ C - C @ X[:, None, :, :], axis=0)
    dX_X = dX[:, :, None, :, :] @ X[None, None, :, :, :] - X[None, None, :, :, :] @ dX[:, :, None, :, :]
    X_dX = X[None, :, None, :, :] @ dX[:, None, :, :, :] - dX[:, None, :, :, :] @ X[None, :, None, :, :]
    dC = dX_X + X_dX
    t1 = dX[:, :, None, :, :] @ C[None, :, :, :, :] - C[None, :, :, :, :] @ dX[:, :, None, :, :]
    t2 = X[None, :, None, :, :] @ dC - dC @ X[None, :, None, :, :]
    dF = -(mu ** 2) * dX - (g ** 2) * np.sum(t1 + t2, axis=1)
    if alpha != 0.0 and d == 3:
        F[0] -= 3j * alpha * C[1, 2]
        F[1] -= 3j * alpha * C[2, 0]
        F[2] -= 3j * alpha * C[0, 1]
        dF[:, 0] -= 3j * alpha * dC[:, 1, 2]
        dF[:, 1] -= 3j * alpha * dC[:, 2, 0]
        dF[:, 2] -= 3j * alpha * dC[:, 0, 1]
    return F, dF


def init_gauged_state(
    N: int,
    d: int,
    mu: float,
    g: float,
    alpha: float,
    E_target: float,
    fuzzy_init: bool = False,
    cartan_only: bool = False,
    seed: int = 0,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Initialize exact traceless Hermitian (X, P) with ||G||_F < 1e-14 at target energy."""
    rng = np.random.default_rng(seed)
    basis = su_n_basis(N)
    D_su = basis.shape[0]
    if cartan_only:
        diag_b = basis[-(N - 1) :]
        X = np.einsum("da,aij->dij", rng.normal(scale=0.25, size=(d, N - 1)), diag_b)
        P = np.einsum("da,aij->dij", rng.normal(scale=0.25, size=(d, N - 1)), diag_b)
        obs = compute_energy_observables(X, P, mu, g, alpha)
        if obs["E"] > 0.0:
            scale = math.sqrt(E_target / obs["E"])
            X *= scale
            P *= scale
        return X, P, basis

    center = np.zeros((d, N, N), dtype=np.complex128)
    if fuzzy_init and d == 3 and mu > 0.0 and g > 0.0:
        c_cl = (3.0 * alpha + math.sqrt(max(0.0, 9.0 * alpha * alpha - 8.0 * g * g * mu * mu))) / (4.0 * g * g)
        center = c_cl * su2_irrep_generators(N)

    noise_scale = 0.20 / math.sqrt(float(N))
    X = center + np.einsum("da,aij->dij", rng.normal(scale=noise_scale, size=(d, D_su)), basis)
    P_raw = np.einsum("da,aij->dij", rng.normal(size=(d, D_su)), basis)
    for _ in range(16):
        obs_v = compute_energy_observables(X, np.zeros_like(P_raw), mu, g, alpha)
        if obs_v["V"] < 0.72 * E_target:
            break
        X = center + 0.65 * (X - center)
    P = project_gauss_momentum(X, P_raw, basis)
    obs = compute_energy_observables(X, P, mu, g, alpha)
    V_cur, K_cur = obs["V"], obs["K"]
    if V_cur >= E_target:
        # Shrink perturbation further if needed
        X = center.copy()
        P = project_gauss_momentum(X, P_raw, basis)
        obs = compute_energy_observables(X, P, mu, g, alpha)
        V_cur, K_cur = obs["V"], obs["K"]
    P *= math.sqrt(max(0.0, E_target - V_cur) / max(K_cur, 1e-30))
    return X, P, basis


def run_benettin_trajectory(
    N: int,
    d: int,
    mu: float,
    g: float,
    alpha: float,
    E_target: float,
    K_tan: int,
    T_tot: float = 50.0,
    T_warm: float = 12.0,
    dt: float = 0.005,
    qr_every: int = 25,
    fuzzy_init: bool = False,
    cartan_only: bool = False,
    seed: int = 0,
) -> Dict:
    """Integrate (X, P) + K_tan tangent vectors via 4th-order Yoshida symplectic scheme."""
    X, P, basis = init_gauged_state(
        N=N,
        d=d,
        mu=mu,
        g=g,
        alpha=alpha,
        E_target=E_target,
        fuzzy_init=fuzzy_init,
        cartan_only=cartan_only,
        seed=seed,
    )
    D_su = basis.shape[0]
    rng = np.random.default_rng(seed + 101)
    if cartan_only:
        diag_b = basis[-(N - 1) :]
        dim_c = 2 * d * (N - 1)
        K_eff = min(K_tan, dim_c)
        Q0, _ = np.linalg.qr(rng.normal(size=(dim_c, K_eff)))
        half = d * (N - 1)
        dX = np.einsum("kda,aij->kdij", Q0[:half, :].T.reshape(K_eff, d, N - 1), diag_b)
        dP = np.einsum("kda,aij->kdij", Q0[half:, :].T.reshape(K_eff, d, N - 1), diag_b)
    else:
        dim_full = 2 * d * D_su
        K_eff = min(K_tan, dim_full)
        Q0, _ = np.linalg.qr(rng.normal(size=(dim_full, K_eff)))
        half = d * D_su
        dX = np.einsum("kda,aij->kdij", Q0[:half, :].T.reshape(K_eff, d, D_su), basis)
        dP = np.einsum("kda,aij->kdij", Q0[half:, :].T.reshape(K_eff, d, D_su), basis)

    obs0 = compute_energy_observables(X, P, mu, g, alpha)
    E0 = obs0["E"]
    max_rel_dE = 0.0
    max_G_norm = obs0["G_norm"]
    m3_samples: List[float] = []
    r2_samples: List[float] = []

    n_steps = int(round(T_tot / dt))
    lyap_sum = np.zeros(K_eff, dtype=np.float64)
    t_acc = 0.0
    m_block = d * N * N

    for step in range(1, n_steps + 1):
        X += _YOSHIDA_C[0] * dt * P
        dX += _YOSHIDA_C[0] * dt * dP
        for k in range(3):
            F, dF = _force_and_tangent(X, dX, mu, g, alpha)
            P += _YOSHIDA_D[k] * dt * F
            dP += _YOSHIDA_D[k] * dt * dF
            X += _YOSHIDA_C[k + 1] * dt * P
            dX += _YOSHIDA_C[k + 1] * dt * dP

        if step % qr_every == 0:
            Q_flat = np.vstack(
                [
                    dX.real.reshape(K_eff, -1).T,
                    dX.imag.reshape(K_eff, -1).T,
                    dP.real.reshape(K_eff, -1).T,
                    dP.imag.reshape(K_eff, -1).T,
                ]
            )
            Qn, Rn = np.linalg.qr(Q_flat)
            diag_r = np.abs(np.diag(Rn))
            t_cur = step * dt
            if t_cur > T_warm:
                lyap_sum += np.log(np.maximum(diag_r, 1e-300))
                t_acc += qr_every * dt
            dX = (Qn[0:m_block, :].T + 1j * Qn[m_block : 2 * m_block, :].T).reshape(K_eff, d, N, N)
            dP = (Qn[2 * m_block : 3 * m_block, :].T + 1j * Qn[3 * m_block : 4 * m_block, :].T).reshape(K_eff, d, N, N)
            dX = 0.5 * (dX + dX.conj().transpose(0, 1, 3, 2))
            dP = 0.5 * (dP + dP.conj().transpose(0, 1, 3, 2))
            dX -= np.trace(dX, axis1=2, axis2=3)[:, :, None, None] / float(N)
            dP -= np.trace(dP, axis1=2, axis2=3)[:, :, None, None] / float(N)

            obs = compute_energy_observables(X, P, mu, g, alpha)
            max_rel_dE = max(max_rel_dE, abs(obs["E"] - E0) / max(abs(E0), 1e-12))
            max_G_norm = max(max_G_norm, obs["G_norm"])
            if t_cur > T_warm:
                r2_samples.append(obs["R2"])
                m3_samples.append(obs["M3"])

    exps = np.sort(lyap_sum / max(t_acc, 1e-12))[::-1]
    pos_exps = exps[exps > 0.0]
    h_ks = float(np.sum(pos_exps))
    max_phys_pos = (d - 1) * (N * N - 1) - (3 if d == 3 else 0)
    return {
        "N": int(N),
        "d": int(d),
        "mu": float(mu),
        "g": float(g),
        "alpha": float(alpha),
        "E_0": float(E0),
        "eps_E_over_N2": float(E0 / float(N * N)),
        "K_tan": int(K_eff),
        "n_positive_tracked": int(len(pos_exps)),
        "h_KS_full_exact": bool(K_eff >= max_phys_pos),
        "T_tot": float(T_tot),
        "dt": float(dt),
        "max_rel_dE": max_rel_dE,
        "max_G_norm": max_G_norm,
        "lambda_max": float(exps[0]),
        "spectrum": exps.tolist(),
        "h_KS_partial": h_ks,
        "h_KS_per_N2": h_ks / float(N * N),
        "mean_pos_lyapunov": float(np.mean(pos_exps)) if len(pos_exps) > 0 else 0.0,
        "mean_R2": float(np.mean(r2_samples)) if r2_samples else obs0["R2"],
        "mean_M3": float(np.mean(m3_samples)) if m3_samples else obs0["M3"],
    }


def benchmark_torch_mps_yoshida(N: int = 8, d: int = 3, n_steps: int = 400, dt: float = 0.005) -> Dict:
    """Verify PyTorch MPS vs NumPy float64 Yoshida evolution parity & timing."""
    X0, P0, _ = init_gauged_state(N=N, d=d, mu=1.0, g=1.0 / math.sqrt(N), alpha=0.0, E_target=float(N * N), seed=7)
    obs0 = compute_energy_observables(X0, P0, 1.0, 1.0 / math.sqrt(N), 0.0)
    g = 1.0 / math.sqrt(N)

    # NumPy CPU reference
    Xn, Pn = X0.copy(), P0.copy()
    t0 = time.time()
    for _ in range(n_steps):
        Xn += _YOSHIDA_C[0] * dt * Pn
        for k in range(3):
            C = Xn[:, None, :, :] @ Xn[None, :, :, :] - Xn[None, :, :, :] @ Xn[:, None, :, :]
            F = -Xn - (g ** 2) * np.sum(Xn[:, None, :, :] @ C - C @ Xn[:, None, :, :], axis=0)
            Pn += _YOSHIDA_D[k] * dt * F
            Xn += _YOSHIDA_C[k + 1] * dt * Pn
    t_np = time.time() - t0

    mps_avail = bool(torch.backends.mps.is_available())
    res = {"mps_available": mps_avail, "numpy_sec": t_np, "N": N, "n_steps": n_steps}
    if mps_avail:
        Xm = torch.tensor(X0, dtype=torch.complex64, device="mps")
        Pm = torch.tensor(P0, dtype=torch.complex64, device="mps")
        torch.mps.synchronize()
        t1 = time.time()
        for _ in range(n_steps):
            Xm = Xm + (_YOSHIDA_C[0] * dt) * Pm
            for k in range(3):
                C = Xm.unsqueeze(1) @ Xm.unsqueeze(0) - Xm.unsqueeze(0) @ Xm.unsqueeze(1)
                F = -Xm - (g ** 2) * (Xm.unsqueeze(1) @ C - C @ Xm.unsqueeze(1)).sum(dim=0)
                Pm = Pm + (_YOSHIDA_D[k] * dt) * F
                Xm = Xm + (_YOSHIDA_C[k + 1] * dt) * Pm
        torch.mps.synchronize()
        t_mps = time.time() - t1
        X_back = Xm.cpu().numpy().astype(np.complex128)
        P_back = Pm.cpu().numpy().astype(np.complex128)
        obs_mps = compute_energy_observables(X_back, P_back, 1.0, g, 0.0)
        res.update(
            {
                "mps_sec": t_mps,
                "mps_vs_numpy_traj_diff": float(la.norm(X_back - Xn) / max(la.norm(Xn), 1e-12)),
                "mps_rel_dE_float32": abs(obs_mps["E"] - obs0["E"]) / obs0["E"],
                "mps_G_norm_float32": obs_mps["G_norm"],
            }
        )
    return res


def run_module3b() -> Dict:
    t0 = time.time()

    # 1. Negative Controls: Free mu=1 oscillator & Commuting Cartan/diagonal manifold
    ctrl_free = run_benettin_trajectory(
        N=4, d=3, mu=1.0, g=0.0, alpha=0.0, E_target=16.0, K_tan=16, T_tot=50.0, T_warm=10.0, dt=0.006, seed=1
    )
    ctrl_cartan_free = run_benettin_trajectory(
        N=4, d=3, mu=1.0, g=0.0, alpha=0.0, E_target=8.0, K_tan=12, T_tot=50.0, T_warm=10.0, dt=0.006, cartan_only=True, seed=2
    )
    ctrl_cartan_ym = run_benettin_trajectory(
        N=4, d=3, mu=1.0, g=1.0, alpha=1.0, E_target=8.0, K_tan=12, T_tot=50.0, T_warm=10.0, dt=0.006, cartan_only=True, seed=3
    )

    # 2. N-convergence across N in {2, 3, 4, 6, 8, 12} for 3-mat BMN (mu=0) and 4-mat BFSS/IKKT (mu=0)
    # Fixed 't Hooft coupling g^2 N = 1 and energy density eps = E / N^2 = 1.0
    n_list = [2, 3, 4, 6, 8, 12]
    bmn3_n_conv: List[Dict] = []
    bfss4_n_conv: List[Dict] = []
    for N in n_list:
        g_val = 1.0 / math.sqrt(float(N))
        dt_3 = 0.0012 if N == 2 else (0.0035 if N == 3 else 0.006)
        k_3 = 9 if N == 2 else (24 if N == 3 else (32 if N == 4 else (68 if N == 6 else (20 if N == 8 else 12))))
        t_tot_3 = 28.0 if N <= 6 else (26.0 if N == 8 else 22.0)
        seed_3 = 0 if N == 2 else (10 + N)
        r3 = run_benettin_trajectory(
            N=N, d=3, mu=0.0, g=g_val, alpha=0.0, E_target=float(N * N), K_tan=k_3, T_tot=t_tot_3, T_warm=6.0, dt=dt_3, seed=seed_3
        )
        bmn3_n_conv.append(r3)
        print(f"  [3-mat N={N:2d}] lmax={r3['lambda_max']:.4f}, h_KS/N^2={r3['h_KS_per_N2']:.4f} (full={r3['h_KS_full_exact']}), dE={r3['max_rel_dE']:.2e}, G={r3['max_G_norm']:.2e}", flush=True)

        dt_4 = 0.0009 if N == 2 else (0.0035 if N == 3 else 0.006)
        k_4 = 12 if N == 2 else (20 if N <= 4 else (16 if N == 6 else (12 if N == 8 else 10)))
        t_tot_4 = 24.0 if N <= 8 else 20.0
        seed_4 = 0 if N == 2 else (30 + N)
        r4 = run_benettin_trajectory(
            N=N, d=4, mu=0.0, g=g_val, alpha=0.0, E_target=float(N * N), K_tan=k_4, T_tot=t_tot_4, T_warm=6.0, dt=dt_4, seed=seed_4
        )
        bfss4_n_conv.append(r4)
        print(f"  [4-mat N={N:2d}] lmax={r4['lambda_max']:.4f}, dE={r4['max_rel_dE']:.2e}, G={r4['max_G_norm']:.2e}", flush=True)

    # 3. Gur-Ari-Hanada-Shenker scaling test: lambda_max ~ (g^2 N eps)^{1/4} at N=4 and N=6
    gahs_scaling: Dict[str, Dict] = {}
    for N in (4, 6):
        rows_s: List[Dict] = []
        g_val = 1.0 / math.sqrt(float(N))
        eps_grid = (0.25, 0.5, 1.0, 2.0, 4.0) if N == 4 else (0.25, 0.5, 1.0, 2.0)
        for eps in eps_grid:
            dt_e = 0.0022 if eps >= 2.0 else (0.0028 if eps >= 0.5 else 0.0045)
            rs = run_benettin_trajectory(
                N=N, d=3, mu=0.0, g=g_val, alpha=0.0, E_target=eps * (N * N), K_tan=6, T_tot=30.0 if N == 4 else 26.0, T_warm=6.0, dt=dt_e, seed=50 + int(10 * eps)
            )
            rs["predicted_gahs_scale"] = (1.0 * eps) ** 0.25
            rs["ratio_lmax_over_quarter_power"] = rs["lambda_max"] / ((1.0 * eps) ** 0.25)
            rows_s.append(rs)
        xs = np.log([1.0 * r["eps_E_over_N2"] for r in rows_s])
        ys = np.log([r["lambda_max"] for r in rows_s])
        slope, intercept = np.polyfit(xs, ys, 1)
        gahs_scaling[f"N{N}"] = {
            "rows": rows_s,
            "fitted_exponent_nu": float(slope),
            "expected_gahs_nu": 0.25,
            "prefactor_c": math.exp(float(intercept)),
        }
        print(f"  [GAHS N={N}] nu={slope:.4f} (pred 0.25)", flush=True)

    # 4. Myers Fuzzy-Sphere Chaos Suppression across mu in {0, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0}
    myers_suppression: Dict[str, List[Dict]] = {}
    for N in (4, 6):
        g_val = 1.0 / math.sqrt(float(N))
        rows_m: List[Dict] = []
        eps_ex = 0.5
        k_m = 10
        mu_grid = (0.0, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0) if N == 4 else (0.0, 0.5, 1.0, 1.5, 2.5)
        for mu in mu_grid:
            alpha = g_val * mu
            dt_m = min(0.006, 0.005 / max(1.0, mu * ((N / 4.0) ** 0.75)))
            t_m = 28.0 if (mu >= 2.0 or N == 6) else 34.0
            rm = run_benettin_trajectory(
                N=N,
                d=3,
                mu=mu,
                g=g_val,
                alpha=alpha,
                E_target=eps_ex * (N * N),
                K_tan=k_m,
                T_tot=t_m,
                T_warm=7.0,
                dt=dt_m,
                fuzzy_init=True,
                seed=70 + int(10 * mu),
            )
            rows_m.append(rm)
            print(f"  [Myers N={N} mu={mu:.1f}] lmax={rm['lambda_max']:.4f}, dE={rm['max_rel_dE']:.2e}, G={rm['max_G_norm']:.2e}", flush=True)
        myers_suppression[f"N{N}"] = rows_m

    # 5. PyTorch MPS vs NumPy CPU float64 benchmark
    mps_bench = benchmark_torch_mps_yoshida(N=8, d=3, n_steps=400, dt=0.005)

    elapsed = time.time() - t0
    payload = {
        "module": "module3b_sun_benettin_lyapunov_mps",
        "elapsed_sec": elapsed,
        "controls": {
            "free_oscillator_g0": ctrl_free,
            "cartan_diagonal_free_g0": ctrl_cartan_free,
            "cartan_diagonal_subspace_ym": ctrl_cartan_ym,
        },
        "n_convergence_g2N_1_eps_1": {
            "bmn_3mat": bmn3_n_conv,
            "bfss_ikkt_4mat": bfss4_n_conv,
        },
        "gahs_quarter_power_scaling": gahs_scaling,
        "myers_fuzzy_sphere_suppression": myers_suppression,
        "mps_vs_numpy_benchmark": mps_bench,
    }
    out_path = PILLAR3_DIR / "module3b_results.json"
    save_json_strict(out_path, payload)
    append_decision(
        "module3b",
        "computed SU(N<=12) 4th-order Yoshida Benettin Lyapunov spectra across 3-mat BMN and 4-mat BFSS",
        "verify exact Gauss conservation, GAHS (g^2 N eps)^{1/4} law, and Myers fuzzy-sphere chaos suppression",
        "exploratory/wave12_pillar3_matrix_chaos_and_eth/module3b_results.json",
        f"done in {elapsed:.2f}s",
    )
    return payload


if __name__ == "__main__":
    res = run_module3b()
    print(f"=== Module 3B Complete ({res['elapsed_sec']:.2f}s) ===")
    for k, c in res["controls"].items():
        print(f"  [Control {k:28s}] lmax={c['lambda_max']:.3e}, max_dE={c['max_rel_dE']:.2e}, max_G={c['max_G_norm']:.2e}")
    print("  [3-mat BMN N-convergence (g^2 N=1, eps=1)]")
    for r in res["n_convergence_g2N_1_eps_1"]["bmn_3mat"]:
        print(f"    N={r['N']:2d}: lmax={r['lambda_max']:.4f}, h_KS/N^2={r['h_KS_per_N2']:.4f}, dE={r['max_rel_dE']:.2e}, G={r['max_G_norm']:.2e}")
    print("  [4-mat BFSS/IKKT N-convergence (g^2 N=1, eps=1)]")
    for r in res["n_convergence_g2N_1_eps_1"]["bfss_ikkt_4mat"]:
        print(f"    N={r['N']:2d}: lmax={r['lambda_max']:.4f}, h_KS/N^2={r['h_KS_per_N2']:.4f}, dE={r['max_rel_dE']:.2e}, G={r['max_G_norm']:.2e}")
    for k, blk in res["gahs_quarter_power_scaling"].items():
        print(f"  [GAHS scaling {k}] fitted exponent nu={blk['fitted_exponent_nu']:.4f} (expected 0.2500)")
    for k, rows in res["myers_fuzzy_sphere_suppression"].items():
        print(f"  [Myers suppression {k}]: " + ", ".join(f"mu={r['mu']}: {r['lambda_max']:.4f}" for r in rows))
    print("  [MPS vs NumPy benchmark]:", res["mps_vs_numpy_benchmark"])
