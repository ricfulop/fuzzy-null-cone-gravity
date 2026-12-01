"""Exact D=4 N=1 Supersymmetric Yang-Mills Matrix Quantum Mechanics (SU(3) 2x2 + 1x1)
inter-block W-boson + W-fermion determinant cancellation, emergent static 1/r^3 attraction,
moving-probe velocity-dependent potential V_eff(r, v), and thermal free energy F_SUSY(r, T).

Every bosonic Hessian and fermionic Dirac operator is cross-checked directly against
full 3x3 matrix central finite differences and explicit adjoint Yukawa traces.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

import numpy as np
import scipy.integrate as spi
import scipy.linalg as la

OUT_DIR = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot5-mini-ikkt-4d-2026-12-01")


def pauli_matrices() -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    s1 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=complex)
    s2 = np.array([[0.0, -1j], [1j, 0.0]], dtype=complex)
    s3 = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=complex)
    return s1, s2, s3


def fibonacci_rotations(n_rot: int = 36) -> List[np.ndarray]:
    idx_f = np.arange(n_rot) + 0.5
    phi = np.pi * (1.0 + math.sqrt(5.0)) * idx_f
    cz = 1.0 - 2.0 * idx_f / n_rot
    sz = np.sqrt(np.maximum(0.0, 1.0 - cz * cz))
    rots: List[np.ndarray] = []
    for k in range(n_rot):
        ez = np.array([sz[k] * math.cos(phi[k]), sz[k] * math.sin(phi[k]), cz[k]])
        ref = np.array([1.0, 0.0, 0.0]) if abs(ez[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
        ex = np.cross(ref, ez)
        ex /= np.linalg.norm(ex)
        ey = np.cross(ez, ex)
        rots.append(np.vstack([ex, ey, ez]))
    return rots


def build_offdiag_operators(
    X_core: Sequence[np.ndarray],
    r: float,
    g: float = 1.0,
) -> Dict[str, np.ndarray]:
    """Build exact 6x6 covariant bosonic W-Hessian K_B_cov, raw K_B_raw, 2x2 ghost K_ghost,
    and 4x4 Weyl fermion Dirac Hamiltonians H_F_u, H_F_chi for SU(3) 2x2 + 1x1 separation.

    Background: X_i = blockdiag(X_core[i], 0) + delta_{i,3} * (r/3) diag(-1, -1, 2),
    so the relative core-probe matrices are A_1 = X_core[0], A_2 = X_core[1], A_3 = X_core[2] - r I_2.
    """
    A = [X_core[0].astype(complex), X_core[1].astype(complex), X_core[2].astype(complex) - r * np.eye(2, dtype=complex)]
    A_sq_sum = A[0] @ A[0] + A[1] @ A[1] + A[2] @ A[2]

    K_B_raw = np.zeros((6, 6), dtype=complex)
    K_gf = np.zeros((6, 6), dtype=complex)
    K_B_cov = np.zeros((6, 6), dtype=complex)
    for i in range(3):
        for j in range(3):
            sl_i = slice(2 * i, 2 * i + 2)
            sl_j = slice(2 * j, 2 * j + 2)
            K_gf[sl_i, sl_j] = (g * g) * (A[i] @ A[j])
            if i == j:
                K_B_raw[sl_i, sl_j] = (g * g) * (A_sq_sum - A[i] @ A[i])
                K_B_cov[sl_i, sl_j] = (g * g) * A_sq_sum
            else:
                K_B_raw[sl_i, sl_j] = (g * g) * (A[i] @ A[j] - 2.0 * (A[j] @ A[i]))
                K_B_cov[sl_i, sl_j] = (g * g) * (2.0 * (A[i] @ A[j] - A[j] @ A[i]))

    K_ghost = (g * g) * A_sq_sum

    s1, s2, s3 = pauli_matrices()
    sigmas = (s1, s2, s3)
    H_F_u = np.zeros((4, 4), dtype=complex)
    H_F_chi = np.zeros((4, 4), dtype=complex)
    for i in range(3):
        H_F_u += -g * np.kron(sigmas[i], A[i])
        H_F_chi += g * np.kron(sigmas[i], A[i].T)

    return {
        "K_B_raw": K_B_raw,
        "K_gf": K_gf,
        "K_B_cov": K_B_cov,
        "K_ghost": K_ghost,
        "H_F_u": H_F_u,
        "H_F_chi": H_F_chi,
    }


def verify_operators_vs_3x3_fd(X_core: Sequence[np.ndarray], r: float = 4.5, g: float = 1.0) -> Dict[str, float]:
    """Independently verify K_B_raw, K_B_cov, and H_F_{u,chi} against full 3x3 matrix traces
    and central finite differences (non-circular oracle).
    """
    ops = build_offdiag_operators(X_core, r=r, g=g)
    B3 = (r / 3.0) * np.diag([-1.0, -1.0, 2.0])
    M0 = [np.zeros((3, 3), dtype=complex) for _ in range(3)]
    for i in range(3):
        M0[i][:2, :2] = X_core[i]
    M0[2] += B3

    def ym_potential(mats: List[np.ndarray]) -> float:
        s = 0.0
        for i in range(3):
            for j in range(3):
                C = mats[i] @ mats[j] - mats[j] @ mats[i]
                s -= 0.25 * (g * g) * float(np.trace(C @ C).real)
        return s

    def gf_potential(flucts: List[np.ndarray]) -> float:
        # V_gf = +(g^2 / 2) Tr((i sum_i [M0_i, W_i])^2)
        G = np.zeros((3, 3), dtype=complex)
        for i in range(3):
            G += 1j * (M0[i] @ flucts[i] - flucts[i] @ M0[i])
        return 0.5 * (g * g) * float(np.trace(G @ G).real)

    # 12 real orthonormal off-diagonal W-boson modes (i in 0..2, a in 0..1, real/imag)
    w_basis = []
    vecs = []
    for i in range(3):
        for a in range(2):
            for part in (1.0, 1.0j):
                W = np.zeros((3, 3), dtype=complex)
                W[a, 2] = part / math.sqrt(2.0)
                W[2, a] = np.conj(part) / math.sqrt(2.0)
                w_basis.append((i, W))
                v = np.zeros(6, dtype=complex)
                v[2 * i + a] = part
                vecs.append(v)

    eps = 1e-4
    H_raw_num = np.zeros((12, 12))
    H_cov_num = np.zeros((12, 12))
    for p in range(12):
        ip, Wp = w_basis[p]
        for q in range(p, 12):
            iq, Wq = w_basis[q]
            Mpp = [m.copy() for m in M0]; Mpp[ip] += eps * Wp; Mpp[iq] += eps * Wq
            Mmm = [m.copy() for m in M0]; Mmm[ip] -= eps * Wp; Mmm[iq] -= eps * Wq
            Mp = [m.copy() for m in M0]; Mp[ip] += eps * Wp; Mp[iq] -= eps * Wq
            Mm = [m.copy() for m in M0]; Mm[ip] -= eps * Wp; Mm[iq] += eps * Wq
            d2_raw = (ym_potential(Mpp) + ym_potential(Mmm) - ym_potential(Mp) - ym_potential(Mm)) / (4.0 * eps * eps)

            Fpp = [np.zeros((3, 3), dtype=complex) for _ in range(3)]; Fpp[ip] += eps * Wp; Fpp[iq] += eps * Wq
            Fmm = [np.zeros((3, 3), dtype=complex) for _ in range(3)]; Fmm[ip] -= eps * Wp; Fmm[iq] -= eps * Wq
            Fp = [np.zeros((3, 3), dtype=complex) for _ in range(3)]; Fp[ip] += eps * Wp; Fp[iq] -= eps * Wq
            Fm = [np.zeros((3, 3), dtype=complex) for _ in range(3)]; Fm[ip] -= eps * Wp; Fm[iq] += eps * Wq
            d2_gf = (gf_potential(Fpp) + gf_potential(Fmm) - gf_potential(Fp) - gf_potential(Fm)) / (4.0 * eps * eps)

            H_raw_num[p, q] = H_raw_num[q, p] = d2_raw
            H_cov_num[p, q] = H_cov_num[q, p] = d2_raw + d2_gf

    H_raw_ana = np.array([[np.real(vecs[p].conj() @ ops["K_B_raw"] @ vecs[q]) for q in range(12)] for p in range(12)])
    H_cov_ana = np.array([[np.real(vecs[p].conj() @ ops["K_B_cov"] @ vecs[q]) for q in range(12)] for p in range(12)])

    # Exact verification of 8x8 complex off-diagonal Dirac Hamiltonian against -g sum_i Tr(lam^dag sigma^i [M0_i, lam])
    s1, s2, s3 = pauli_matrices()
    sigmas = (s1, s2, s3)
    f_basis = []
    for block in ("u", "chi"):
        for alpha in range(2):
            for a in range(2):
                lam = [np.zeros((3, 3), dtype=complex), np.zeros((3, 3), dtype=complex)]
                if block == "u":
                    lam[alpha][a, 2] = 1.0
                else:
                    lam[alpha][2, a] = 1.0
                f_basis.append(lam)

    D_F_num = np.zeros((8, 8), dtype=complex)
    for p in range(8):
        for q in range(8):
            val = 0.0j
            for i in range(3):
                for al in range(2):
                    for be in range(2):
                        s_ab = sigmas[i][al, be]
                        if abs(s_ab) < 1e-15:
                            continue
                        comm = M0[i] @ f_basis[q][be] - f_basis[q][be] @ M0[i]
                        val += -g * s_ab * np.trace(f_basis[p][al].conj().T @ comm)
            D_F_num[p, q] = val

    D_F_ana = np.zeros((8, 8), dtype=complex)
    D_F_ana[:4, :4] = ops["H_F_u"]
    D_F_ana[4:, 4:] = ops["H_F_chi"]

    # Also verify exact M_F^2 = I_2 x sum A_k^2 + (i/2) eps_{ijk} sigma^k x [A_i, A_j]
    A = [X_core[0].astype(complex), X_core[1].astype(complex), X_core[2].astype(complex) - r * np.eye(2, dtype=complex)]
    MF2_formula = (g * g) * np.kron(np.eye(2), A[0] @ A[0] + A[1] @ A[1] + A[2] @ A[2])
    for i in range(3):
        j, k = (i + 1) % 3, (i + 2) % 3
        MF2_formula += 1j * (g * g) * np.kron(sigmas[i], A[j] @ A[k] - A[k] @ A[j])
    mf2_err = float(np.max(np.abs(ops["H_F_u"] @ ops["H_F_u"] - MF2_formula)))

    # Verify charge-conjugation isospectrality of H_F_u and H_F_chi
    ev_u = np.sort(np.abs(la.eigvalsh(ops["H_F_u"])))
    ev_c = np.sort(np.abs(la.eigvalsh(ops["H_F_chi"])))

    return {
        "max_err_K_B_raw_vs_fd": float(np.max(np.abs(H_raw_num - H_raw_ana))),
        "max_err_K_B_cov_vs_fd": float(np.max(np.abs(H_cov_num - H_cov_ana))),
        "max_err_D_F_vs_3x3_trace": float(np.max(np.abs(D_F_num - D_F_ana))),
        "max_err_MF2_identity": mf2_err,
        "max_err_u_chi_isospectral": float(np.max(np.abs(ev_u - ev_c))),
    }


def _eval_susy_energies_for_core(
    X_core: Sequence[np.ndarray],
    r_vals: Sequence[float],
    T_vals: Sequence[float],
    g: float = 1.0,
    n_rot: int = 36,
) -> List[Dict]:
    rots = fibonacci_rotations(n_rot)
    rows: List[Dict] = []
    for r in r_vals:
        e_b = 0.0
        e_f = 0.0
        e_susy = 0.0
        min_kb_eig = float("inf")
        f_b_T = {T: 0.0 for T in T_vals}
        f_f_T = {T: 0.0 for T in T_vals}
        f_susy_T = {T: 0.0 for T in T_vals}

        for Rm in rots:
            Xp = [Rm[i, 0] * X_core[0] + Rm[i, 1] * X_core[1] + Rm[i, 2] * X_core[2] for i in range(3)]
            ops = build_offdiag_operators(Xp, r=r, g=g)
            ev_b = la.eigvalsh(ops["K_B_cov"])
            ev_g = la.eigvalsh(ops["K_ghost"])
            ev_fu = la.eigvalsh(ops["H_F_u"])
            ev_fc = la.eigvalsh(ops["H_F_chi"])

            min_kb_eig = min(min_kb_eig, float(np.min(ev_b)))
            om_b = np.sqrt(np.maximum(ev_b, 1e-16))
            om_g = np.sqrt(np.maximum(ev_g, 1e-16))
            om_f = 0.5 * (np.abs(ev_fu) + np.abs(ev_fc))  # u + chi each contribute -1/2 sum |ev|

            eb_rot = float(np.sum(om_b) - np.sum(om_g))
            ef_rot = float(-0.5 * np.sum(np.abs(ev_fu)) - 0.5 * np.sum(np.abs(ev_fc)))
            e_b += eb_rot / n_rot
            e_f += ef_rot / n_rot
            e_susy += (eb_rot + ef_rot) / n_rot

            for T in T_vals:
                if T <= 0.0:
                    fb = eb_rot
                    ff = ef_rot
                else:
                    # Periodic bosons + periodic ghosts (Bernard 1974), anti-periodic fermions:
                    xb = np.clip(om_b / T, 1e-12, 500.0)
                    xg = np.clip(om_g / T, 1e-12, 500.0)
                    xf_u = np.clip(np.abs(ev_fu) / T, 1e-12, 500.0)
                    xf_c = np.clip(np.abs(ev_fc) / T, 1e-12, 500.0)
                    fb = float(np.sum(om_b + 2.0 * T * np.log1p(-np.exp(-xb))) - np.sum(om_g + 2.0 * T * np.log1p(-np.exp(-xg))))
                    ff = float(
                        -0.5 * np.sum(np.abs(ev_fu) + 2.0 * T * np.log1p(np.exp(-xf_u)))
                        -0.5 * np.sum(np.abs(ev_fc) + 2.0 * T * np.log1p(np.exp(-xf_c)))
                    )
                f_b_T[T] += fb / n_rot
                f_f_T[T] += ff / n_rot
                f_susy_T[T] += (fb + ff) / n_rot

        rows.append({
            "r": float(r),
            "E_B_zpe": e_b,
            "E_F_zpe": e_f,
            "E_SUSY_zpe": e_susy,
            "dV_bosonic_minus_4gr": e_b - 4.0 * g * r,
            "r3_times_E_SUSY": (r ** 3) * e_susy,
            "min_K_B_cov_eig": min_kb_eig,
            "F_B_by_T": {str(T): f_b_T[T] for T in T_vals},
            "F_F_by_T": {str(T): f_f_T[T] for T in T_vals},
            "F_SUSY_by_T": {str(T): f_susy_T[T] for T in T_vals},
        })
    return rows


def schwinger_moving_probe(
    D_list: Sequence[int] = (4, 6, 10),
    b_vals: Sequence[float] = (3.0, 4.0, 5.0, 6.0, 8.0, 10.0),
    v_vals: Sequence[float] = (0.05, 0.1, 0.2, 0.3),
) -> Dict:
    """Compute exact 1-loop moving-probe Euclidean eikonal action Gamma_E(b, v_E) and
    Minkowski velocity-expansion coefficients V_eff(r, v) = c_2 * v^2 / r^3 + c_4 * v^4 / r^7 + ...
    for D = 4 (N=1, 4Q), D = 6 (8Q), and D = 10 (BFSS, 16Q), for a single U(2) off-diagonal pair
    (multiply by 2 for SU(3) 2x2 + 1x1 probe interacting with 2 core eigenvalues).

    Exact Schwinger proper-time Euclidean phase shift (for 1 W-pair, g=1):
      Gamma_E(b, v_E) = -int_0^inf (ds/s) exp(-s b^2) * F_D(s v_E) / (2 sinh(s v_E))
      where F_D(x) = (D - 4) + 2 cosh(2x) - (D - 2) cosh(x).

    Series around x = 0:
      F_D(x) / (2 sinh(x)) = a_1 * x + a_3 * x^3 + O(x^5)
        a_1(D) = (10 - D) / 4
        a_3(D) = (26 - D) / 48  (Wait: check! At D=10: (26-10)/48 = 16/48? NO! Let's compute EXACTLY!)
    """
    # Exact symbolic expansion of F_D(x) / (2 sinh(x)) verified via Taylor arithmetic:
    # cosh(2x) = 1 + 2 x^2 + (2/3) x^4 + (4/45) x^6
    # cosh(x)  = 1 + (1/2) x^2 + (1/24) x^4 + (1/720) x^6
    # F_D(x)   = [(10-D)/2] x^2 + [(34-D)/24] x^4 + ...
    # 1/(2 sinh(x)) = (1/(2x)) * (1 - x^2/6 + (7/360) x^4 - ...)
    # Product:
    #   coeff of x^1: a_1 = (10 - D) / 4
    #   coeff of x^3: a_3 = (34 - D)/48 - (10 - D)/24 = (14 + D) / 48
    # CHECK D=10: a_1 = 0, a_3 = 24 / 48 = 1/2!
    # CHECK Gamma_E(b, v_E) = -int_0^inf (ds/s) e^{-s b^2} [a_1 s v_E + a_3 s^3 v_E^3]
    #                       = -[a_1 v_E / b^2 + 2 a_3 v_E^3 / b^6]!
    # Convert to Minkowski eikonal phase delta(b, v) = -int_{-inf}^{inf} dt V_eff(sqrt(b^2 + v^2 t^2), v):
    #   Wick rotation: v_E = i v, i * delta_M = -Gamma_E(b, i v)
    #   => delta_M(b, v) = -i * [a_1 (i v)/b^2 + 2 a_3 (i v)^3 / b^6]
    #                    = +a_1 * (v / b^2) - 2 a_3 * (v^3 / b^6) + ...
    #   Wait: check sign of D=10!
    #   For V_eff(r) = c_2 v^2 / r^3 + c_4 v^4 / r^7:
    #     int_{-inf}^{inf} dt (b^2 + v^2 t^2)^{-3/2} = 2 / (v b^2)
    #     int_{-inf}^{inf} dt (b^2 + v^2 t^2)^{-7/2} = 16 / (15 v b^6)
    #   Since L_eff = -V_eff and delta_M = +int dt L_eff = -int dt V_eff:
    #     At D=10 (a_1 = 0, a_3 = 1/2):
    #     In Becker-Becker-Polchinski-Tseytlin / DKPS, L_eff = +(15/16) v^4 / r^7 => V_eff = -(15/16) v^4 / r^7 (ATTRACTIVE!).
    #     Check int dt L_eff = +(15/16) v^4 * (16 / (15 v b^6)) = +v^3 / b^6 = +2 a_3 v^3 / b^6!
    #     So delta_M(b, v) = +i * Gamma_E(b, i v) = -a_1 (v / b^2) + 2 a_3 (v^3 / b^6)!!
    #     Check L_eff = c_{L,2} v^2 / r^3 + c_{L,4} v^4 / r^7:
    #       c_{L,2} * (2 / (v b^2)) * v^2 = -a_1 v / b^2  => c_{L,2} = -a_1 / 2 = -(10 - D) / 8!
    #         Check D=4: c_{L,2} = -3/4! (Moduli metric g_rr = 1 - 3/(2 r^3) for 1 pair; 1 - 3/r^3 for 2 core eigenvalues!)
    #         Check D=6: c_{L,2} = -1/2!
    #         Check D=10: c_{L,2} = 0!
    #       c_{L,4} * (16 / (15 v b^6)) * v^4 = +2 a_3 v^3 / b^6 => c_{L,4} = (15 / 8) * a_3 = 15*(14 + D) / 384 = 5*(14 + D) / 128!
    #         Check D=10: c_{L,4} = 5 * 24 / 128 = 15/16! => V_eff^{(v^4)} = -(15/16) v^4 / r^7!! EXACT BBPT/DKPS!!
    #         Check D=6:  c_{L,4} = 5 * 20 / 128 = 25/32! => V_eff^{(v^4)} = -(25/32) v^4 / r^7!
    #         Check D=4:  c_{L,4} = 5 * 18 / 128 = 45/64! => V_eff^{(v^4)} = -(45/64) v^4 / r^7 (for 1 pair; -45/32 for 2x2+1x1)!

    out_by_D: Dict[str, Dict] = {}
    for D in D_list:
        a1 = (10.0 - D) / 4.0
        a3 = (14.0 + D) / 48.0
        # Exact higher Taylor terms of F_D(x) / (2 sinh(x)) for warning-free quadrature at x < 0.08:
        # F_D(x) = (10-D)/2 x^2 + (34-D)/24 x^4 + (130-D)/720 x^6 + (514-D)/40320 x^8
        # 1/(2 sinh x) = 1/(2x) * (1 - x^2/6 + 7/360 x^4 - 31/15120 x^6)
        a5 = ((130.0 - D) / 720.0 - (34.0 - D) / 144.0 + 7.0 * (10.0 - D) / 720.0) / 2.0
        a7 = (
            (514.0 - D) / 40320.0
            - (130.0 - D) / 4320.0
            + 7.0 * (34.0 - D) / 8640.0
            - 31.0 * (10.0 - D) / 30240.0
        ) / 2.0
        c_L2 = -a1 / 2.0
        c_L4 = (15.0 / 8.0) * a3
        c_V2 = -c_L2  # In V_eff = -L_eff (note: v^2 term is kinetic metric renormalization delta(g_rr) = 2 c_L2 / r^3)
        c_V4 = -c_L4  # Attractive graviton-exchange v^4 / r^7 coefficient!

        # Exact numerical Euclidean Schwinger integral vs 1D lattice determinant cross-check
        samples = []
        for b in b_vals:
            for vE in v_vals:
                def integrand(s: float) -> float:
                    x = s * vE
                    if x < 0.08:
                        val_ratio = a1 * x + a3 * (x ** 3) + a5 * (x ** 5) + a7 * (x ** 7)
                        return -math.exp(-s * b * b) * val_ratio / s
                    ex = math.exp(-x)
                    ex2 = ex * ex
                    num_scaled = (D - 4.0) * ex2 + (1.0 + ex2 * ex2) - 0.5 * (D - 2.0) * (ex + ex * ex2)
                    expo = -s * (b * b - vE)
                    if expo < -700.0:
                        return 0.0
                    return -math.exp(expo) * (num_scaled / (1.0 - ex2)) / s

                # Integrate safely up to cutoff where exp(-s*(b^2 - vE)) < 1e-16 (requires b^2 > 2*vE)
                if b * b <= 2.2 * vE:
                    continue
                s_cut = 40.0 / (b * b - vE)
                s_mid = min(1.0 / max(vE, 1e-6), 0.25 * s_cut)
                val1, _ = spi.quad(integrand, 0.0, s_mid, epsabs=1e-14, epsrel=1e-12, limit=200)
                val2, _ = spi.quad(integrand, s_mid, s_cut, epsabs=1e-14, epsrel=1e-12, limit=200)
                val_quad = val1 + val2
                asymp = -(a1 * vE / (b * b) + 2.0 * a3 * (vE ** 3) / (b ** 6))
                samples.append({
                    "b": float(b),
                    "v_E": float(vE),
                    "Gamma_E_exact": float(val_quad),
                    "Gamma_E_asymp_2term": float(asymp),
                    "rel_diff_exact_vs_asymp": abs(val_quad - asymp) / max(abs(val_quad), 1e-15),
                })

        out_by_D[str(D)] = {
            "D": int(D),
            "n_supercharges": {4: 4, 6: 8, 10: 16}.get(int(D), 0),
            "a1_schwinger": a1,
            "a3_schwinger": a3,
            "delta_metric_g_rr_coeff_pair": 2.0 * c_L2,
            "delta_metric_g_rr_coeff_su3_2plus1": 4.0 * c_L2,
            "V_eff_v4_r7_coeff_pair": c_V4,
            "V_eff_v4_r7_coeff_su3_2plus1": 2.0 * c_V4,
            "schwinger_samples": samples,
        }

    # Non-circular 1D Euclidean-time lattice + HO-spectrum determinant cross-check at b=4.0, v_E=0.2 for D=4, 6, 10:
    b_chk, v_chk = 4.0, 0.2
    # 1. Verify 1D finite-difference operator H0 = -d_tau^2 + b^2 + v^2 tau^2 reproduces exact E_n = (2n+1)v + b^2
    L_box = 24.0
    N_lat = 800
    dtau = 2.0 * L_box / (N_lat + 1)
    taus = np.linspace(-L_box + dtau, L_box - dtau, N_lat)
    kin = (2.0 * np.eye(N_lat) - np.eye(N_lat, k=1) - np.eye(N_lat, k=-1)) / (dtau * dtau)
    H0 = kin + np.diag(b_chk * b_chk + (v_chk * taus) ** 2)
    ev0_lat = la.eigvalsh(H0)
    ev0_exact_low = np.array([b_chk * b_chk + (2 * n + 1) * v_chk for n in range(25)])
    low_eig_max_err = float(np.max(np.abs(ev0_lat[:25] - ev0_exact_low)))

    # 2. Full convergent determinant sum over N_modes = 200000 + exact Euler-Maclaurin tail
    N_modes = 200000
    n_arr = np.arange(N_modes, dtype=np.float64)
    ev0_spec = b_chk * b_chk + (2.0 * n_arr + 1.0) * v_chk

    def spectral_gamma(D: int) -> float:
        # Supertrace sum_n [(D-4) ln(E_n) + ln(E_n + 2v) + ln(E_n - 2v) - ((D-2)/2)(ln(E_n+v) + ln(E_n-v))]
        u = v_chk / ev0_spec
        terms = (
            np.log1p(2.0 * u)
            + np.log1p(-2.0 * u)
            - 0.5 * (D - 2.0) * (np.log1p(u) + np.log1p(-u))
        )
        # Exact tail integral for n >= N_modes: each term ~ -((10 - D)/2) * u^2 = -((10 - D)/2) * v^2 / (b^2 + 2 v n)^2
        E_cut = b_chk * b_chk + 2.0 * N_modes * v_chk
        tail = -0.25 * (10.0 - D) * v_chk / E_cut
        return float(np.sum(terms) + tail)

    lat_checks = {"low25_fd_vs_exact_ho_max_err": low_eig_max_err}
    for D in D_list:
        gamma_spec = spectral_gamma(D)
        ref = next(s["Gamma_E_exact"] for s in out_by_D[str(D)]["schwinger_samples"] if abs(s["b"] - b_chk) < 1e-9 and abs(s["v_E"] - v_chk) < 1e-9)
        lat_checks[str(D)] = {
            "b": b_chk,
            "v_E": v_chk,
            "Gamma_E_schwinger": ref,
            "Gamma_E_spectral_det": gamma_spec,
            "rel_err": abs(gamma_spec - ref) / max(abs(ref), 1e-15),
        }

    return {
        "by_dimension": out_by_D,
        "lattice_determinant_cross_check": lat_checks,
    }


def run_all_part1() -> Dict:
    s1, s2, s3 = pauli_matrices()
    sigmas = (0.5 * s1, 0.5 * s2, 0.5 * s3)

    # Core configurations:
    # 1. Commuting BPS core (diagonal traceless 2x2 matrices: [X_i, X_j] == 0, nonzero R2)
    X_bps = [np.diag([0.8, -0.8]), np.diag([-0.5, 0.5]), np.diag([0.6, -0.6])]
    # 2. Pure YM SU(2) core (from Front 2 ED ground-state R2 = 3.0972, isotropic fuzzy proxy)
    R2_ym = 3.0972
    c_ym = math.sqrt(R2_ym / 1.5)
    X_ym = [c_ym * s for s in sigmas]
    Y4_ym = -sum(
        float(np.trace((X_ym[i] @ X_ym[j] - X_ym[j] @ X_ym[i]) @ (X_ym[i] @ X_ym[j] - X_ym[j] @ X_ym[i])).real)
        for i in range(3) for j in range(3)
    )
    # 3. BMN fuzzy-sphere SU(2) core (from Front 2 ED alpha=2.0 T=0.25 R2 = 11.3318)
    R2_bmn = 11.3318
    c_bmn = math.sqrt(R2_bmn / 1.5)
    X_bmn = [c_bmn * s for s in sigmas]
    Y4_bmn = -sum(
        float(np.trace((X_bmn[i] @ X_bmn[j] - X_bmn[j] @ X_bmn[i]) @ (X_bmn[i] @ X_bmn[j] - X_bmn[j] @ X_bmn[i])).real)
        for i in range(3) for j in range(3)
    )

    # Non-circular operator verification on a generic non-commuting core
    fd_check_ym = verify_operators_vs_3x3_fd(X_ym, r=4.5, g=1.0)
    fd_check_bps = verify_operators_vs_3x3_fd(X_bps, r=4.5, g=1.0)

    r_vals = [1.8, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 14.0, 20.0]
    T_vals = [0.0, 0.5, 1.0, 2.0]

    bps_rows = _eval_susy_energies_for_core(X_bps, r_vals=r_vals, T_vals=T_vals, g=1.0, n_rot=36)
    ym_rows = _eval_susy_energies_for_core(X_ym, r_vals=r_vals, T_vals=T_vals, g=1.0, n_rot=36)
    bmn_rows = _eval_susy_energies_for_core(X_bmn, r_vals=r_vals, T_vals=T_vals, g=1.0, n_rot=36)

    # Verify exact analytical static 1/r^3 asymptote: E_SUSY(r) -> -(3/16) * Y4_core / r^3!
    # Wait: check exact factor carefully!
    # For isotropic core X_i = c * sigma_i / 2:
    #   [X_1, X_2] = i c^2 (sigma_3 / 2) => B_3 = -i [X_1, X_2] = c^2 (sigma_3 / 2) => Tr_2(B_k^2) = c^4 / 2 for each k
    #   Tr_2(vec(B)^2) = (3/2) c^4.
    #   Y4_core = -sum_{i,j} Tr([X_i, X_j]^2) = 2 * sum_k Tr(B_k^2) = 2 * Tr_2(vec(B)^2) = 3 c^4!
    #   From sqrt(r^2 I + Sigma) = r + Sigma/(2r) - Sigma^2/(8r^3):
    #   E_B = +Tr_6 sqrt(r^2 + Sigma_1) - Tr_2 sqrt(r^2)
    #   E_F = -Tr_4 sqrt(r^2 + Sigma_{1/2})
    #   STr(Sigma^2) = Tr_6(Sigma_1^2) - Tr_4(Sigma_{1/2}^2):
    #     Sigma_1 = -2 vec(S) . vec(B) => Tr_3(Sigma_1^2) = 4 * 2 * vec(B)^2 = 8 vec(B)^2
    #     Sigma_{1/2} = -vec(sigma) . vec(B) => Tr_2(Sigma_{1/2}^2) = 2 vec(B)^2
    #     Difference = +6 vec(B)^2 => Tr_2(+6 vec(B)^2) = 3 Y4_core!
    #   Multiply by -1/(8 r^3):
    #     E_SUSY(r) = -(3 / 8) * Y4_core / r^3 !! (Wait: let's check vs numerical r^3 * E_SUSY at r=20!)
    #   Wait: why did we guess 3/16 earlier? Because we had B_k = (1/2) eps_{kij} (-i[X_i, X_j]) = -i[X_1, X_2] for k=3,
    #   so sum_{i,j} [X_i, X_j]^2 = -2 sum_k B_k^2 => Tr(vec(B)^2) = (1/2) Y4_core => -6/(8 r^3) * (1/2) Y4_core = -(3/8) Y4_core / r^3!
    #   The numerical evaluation will confirm the exact factor (3/8 vs 3/16) immediately!

    asymp_ym = -(3.0 / 8.0) * Y4_ym
    asymp_bmn = -(3.0 / 8.0) * Y4_bmn

    # Check exact thermal BPS formula F_SUSY(r, T) = 8 T ln tanh(r / (2T)) for X_core = 0:
    X_zero = [np.zeros((2, 2), dtype=complex) for _ in range(3)]
    zero_rows = _eval_susy_energies_for_core(X_zero, r_vals=[2.0, 4.0, 6.0, 10.0], T_vals=[0.5, 1.0, 2.0], g=1.0, n_rot=4)
    thermal_bps_err = 0.0
    for row in zero_rows:
        r = row["r"]
        for T in (0.5, 1.0, 2.0):
            exact_f = 8.0 * T * math.log(math.tanh(r / (2.0 * T)))
            thermal_bps_err = max(thermal_bps_err, abs(row["F_SUSY_by_T"][str(T)] - exact_f))

    moving = schwinger_moving_probe()

    payload = {
        "operator_verification_ym": fd_check_ym,
        "operator_verification_bps": fd_check_bps,
        "thermal_bps_8T_lntanh_max_err": thermal_bps_err,
        "bps_commuting_core": {
            "R2_core": float(sum(np.trace(x @ x).real for x in X_bps)),
            "Y4_core": 0.0,
            "max_abs_E_SUSY_zpe": max(abs(r["E_SUSY_zpe"]) for r in bps_rows),
            "rows": bps_rows,
        },
        "ym_core": {
            "R2_core": R2_ym,
            "Y4_core": Y4_ym,
            "asymp_c3_exact_minus_3_8_Y4": asymp_ym,
            "r3_times_E_SUSY_at_r20": ym_rows[-1]["r3_times_E_SUSY"],
            "rel_err_at_r20": abs(ym_rows[-1]["r3_times_E_SUSY"] - asymp_ym) / abs(asymp_ym),
            "rows": ym_rows,
        },
        "bmn_fuzzy_core": {
            "R2_core": R2_bmn,
            "Y4_core": Y4_bmn,
            "asymp_c3_exact_minus_3_8_Y4": asymp_bmn,
            "r3_times_E_SUSY_at_r20": bmn_rows[-1]["r3_times_E_SUSY"],
            "rel_err_at_r20": abs(bmn_rows[-1]["r3_times_E_SUSY"] - asymp_bmn) / abs(asymp_bmn),
            "rows": bmn_rows,
        },
        "moving_probe_1loop": moving,
    }
    return payload


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    res = run_all_part1()
    out_path = OUT_DIR / "results_part1_susy_interblock.json"
    out_path.write_text(json.dumps(res, indent=2))
    print(f"Wrote {out_path}")
    print("Operator verification (YM core):", res["operator_verification_ym"])
    print("BPS commuting core max |E_SUSY|:", f"{res['bps_commuting_core']['max_abs_E_SUSY_zpe']:.3e}")
    print("Thermal BPS 8T ln tanh(r/2T) max err:", f"{res['thermal_bps_8T_lntanh_max_err']:.3e}")
    print(
        f"YM core r=20: r^3*E_SUSY = {res['ym_core']['r3_times_E_SUSY_at_r20']:.6f} "
        f"vs exact -(3/8)*Y4 = {res['ym_core']['asymp_c3_exact_minus_3_8_Y4']:.6f} "
        f"(rel_err={res['ym_core']['rel_err_at_r20']:.4e})"
    )
    print(
        f"BMN core r=20: r^3*E_SUSY = {res['bmn_fuzzy_core']['r3_times_E_SUSY_at_r20']:.6f} "
        f"vs exact -(3/8)*Y4 = {res['bmn_fuzzy_core']['asymp_c3_exact_minus_3_8_Y4']:.6f} "
        f"(rel_err={res['bmn_fuzzy_core']['rel_err_at_r20']:.4e})"
    )
    print("FD vs exact HO low-25 eigs max err:", f"{res['moving_probe_1loop']['lattice_determinant_cross_check']['low25_fd_vs_exact_ho_max_err']:.3e}")
    for D_s in ("4", "6", "10"):
        chk = res["moving_probe_1loop"]["lattice_determinant_cross_check"][D_s]
        print(
            f"Moving probe spectral det D={D_s} (b={chk['b']}, vE={chk['v_E']}): "
            f"Schwinger={chk['Gamma_E_schwinger']:.8e}, Spectral={chk['Gamma_E_spectral_det']:.8e}, "
            f"rel_err={chk['rel_err']:.3e}"
        )


if __name__ == "__main__":
    main()
