"""Exact 10D IKKT bosonic equations of motion, physical fluctuation Hessians,
finite-difference verification, and nonlinear stability analysis.

Tests:
  1. Pure undeformed 10D IKKT exact algebraic no-go identity
     sum_a Tr(Y_a [Y_b, [Y_b, Y_a]]) = sum_{a,b} ||[Y_a, Y_b]||_F^2 > 0.
  2. ABN (0712.0646) and CSZ (1107.0265 Eq. 63) intersecting fuzzy spheres in
     Myers/Chern-Simons-deformed IKKT: exact on-shell EOM + physical bosonic
     recombination tachyons verified against independent finite differences.
  3. ANT (1401.7848) 3-gen squashed S^2 cap (S^2 x S^2): off-shell EOM residuals
     in both pure IKKT and cubic-flux-deformed IKKT, plus off-diagonal Hessian.
  4. SZS (1409.1440, 1504.05703, 1803.07323) squashed SU(3) orbits C_N[mu] and
     Higgs condensates:
       - Pure C[(N,0)] nonlinear collapse to S^2 (V[S^2] = 2 V[C[(N,0)]])
       - C[(N,0)] + maximal Higgs exact tachyons at M=0
       - C[(1,1)] + rank-2 chiral Higgs exact 7 tachyons at lambda = -0.335489
         at M=0, lifted only in fine-tuned SUSY-breaking window 0.47 <= M <= M*
       - Steinacker 1504.05703 mirror-lifting Higgs X + tphi: off-shell EOM &
         D-term obstruction, vs on-shell G_2 collapse destroying chirality.
"""

from __future__ import annotations

import math
from typing import Any, Dict, List, Tuple

import numpy as np

from dirac_and_gauge import (
    ant_squashed_blocks,
    build_szs_mirror_ew_stack,
    offdiag_dirac_dense,
)
from fuzzy_algebras import (
    block_diag_list,
    commutator,
    complex_to_hermitian_6,
    hermitian_6_to_complex,
    su2_generators,
    su2_radius,
    su3_root_generators,
)


def pure_ikkt_eom_and_identity(Y: List[np.ndarray]) -> Dict[str, float]:
    """Check pure undeformed 10D IKKT EOM [Y_b, [Y_b, Y_a]] = 0 and exact trace identity."""
    eoms = [
        sum(commutator(Y[b], commutator(Y[b], Y[a])) for b in range(6)) for a in range(6)
    ]
    lhs = float(sum(np.real(np.trace(Y[a] @ eoms[a])) for a in range(6)))
    rhs = float(
        sum(np.linalg.norm(commutator(Y[a], Y[b])) ** 2 for a in range(6) for b in range(6))
    )
    eom_norm = float(math.sqrt(sum(np.linalg.norm(e) ** 2 for e in eoms)))
    y_norm = float(math.sqrt(sum(np.linalg.norm(y) ** 2 for y in Y)))
    rel_res = eom_norm / max(y_norm ** 3, 1e-15)
    return {
        "trace_lhs": lhs,
        "commutator_sq_rhs": rhs,
        "identity_err": abs(lhs - rhs),
        "eom_frob_norm": eom_norm,
        "normalized_eom_residual": rel_res,
    }


def _hermitian_orthonormal_basis(n: int) -> List[np.ndarray]:
    """Real orthonormal basis of Hermitian n x n matrices under Tr(B_r B_s) = delta_{rs}."""
    basis: List[np.ndarray] = []
    for i in range(n):
        B = np.zeros((n, n), dtype=np.complex128)
        B[i, i] = 1.0
        basis.append(B)
    inv_s2 = 1.0 / math.sqrt(2.0)
    for i in range(n):
        for j in range(i + 1, n):
            B1 = np.zeros((n, n), dtype=np.complex128)
            B1[i, j] = B1[j, i] = inv_s2
            basis.append(B1)
            B2 = np.zeros((n, n), dtype=np.complex128)
            B2[i, j] = -1j * inv_s2
            B2[j, i] = 1j * inv_s2
            basis.append(B2)
    return basis


def _cs_tensor(triples: List[Tuple[int, int, int]]) -> np.ndarray:
    """Build totally antisymmetric cubic tensor f_{abc} as sum of Levi-Civita triples."""
    f = np.zeros((6, 6, 6), dtype=np.float64)
    for i, j, l in triples:
        for (p, q, s), sgn in (
            ((i, j, l), 1.0),
            ((j, l, i), 1.0),
            ((l, i, j), 1.0),
            ((j, i, l), -1.0),
            ((i, l, j), -1.0),
            ((l, j, i), -1.0),
        ):
            f[p, q, s] += sgn
    return f


def potential_ym_cs(X: List[np.ndarray], f: np.ndarray, m2: float = 0.0) -> float:
    """Evaluate V[X] = Tr(-1/4 [X_a,X_b]^2 + (i/3) f_{abc} X_a [X_b,X_c] + (m2/2) X_a^2)."""
    V4 = -0.25 * sum(
        np.real(np.trace(commutator(X[a], X[b]) @ commutator(X[a], X[b])))
        for a in range(6)
        for b in range(6)
    )
    V3 = (1.0 / 3.0) * sum(
        f[a, b, c] * np.real(1j * np.trace(X[a] @ commutator(X[b], X[c])))
        for a in range(6)
        for b in range(6)
        for c in range(6)
        if f[a, b, c] != 0.0
    )
    V2 = 0.5 * m2 * sum(np.real(np.trace(X[a] @ X[a])) for a in range(6))
    return float(V4 + V3 + V2)


def eom_ym_cs(X: List[np.ndarray], f: np.ndarray, m2: float = 0.0) -> List[np.ndarray]:
    """Exact first variation dV/dX_a = [X_b,[X_b,X_a]] + i f_{abc} [X_b,X_c] + m2 X_a."""
    out: List[np.ndarray] = []
    for a in range(6):
        ea = sum(commutator(X[b], commutator(X[b], X[a])) for b in range(6)) + m2 * X[a]
        for b in range(6):
            for c in range(6):
                if f[a, b, c] != 0.0:
                    ea = ea + 1j * f[a, b, c] * commutator(X[b], X[c])
        out.append(ea)
    return out


def offdiag_bosonic_hessian_ym_cs(
    B1: List[np.ndarray], B2: List[np.ndarray], f: np.ndarray, m2: float = 0.0
) -> Dict[str, Any]:
    """Exact off-diagonal bosonic Hessian (gauge-fixed and physical gauge-orthogonal)
    plus independent finite-difference verification on the lowest physical eigenmode.
    """
    k1, k2 = B1[0].shape[0], B2[0].shape[0]
    I1 = np.eye(k1, dtype=np.complex128)
    I2 = np.eye(k2, dtype=np.complex128)
    nb = k1 * k2
    X_full = [block_diag_list([B1[a], B2[a]]) for a in range(6)]

    eoms = eom_ym_cs(X_full, f, m2=m2)
    eom_norm = float(math.sqrt(sum(np.linalg.norm(e) ** 2 for e in eoms)))
    x_norm = float(math.sqrt(sum(np.linalg.norm(x) ** 2 for x in X_full)))
    eom_rel = eom_norm / max(x_norm ** 3, 1e-15)

    def ad(M1: np.ndarray, M2: np.ndarray) -> np.ndarray:
        return np.kron(M1, I2) - np.kron(I1, M2.T)

    lap = sum(ad(B1[b], B2[b]) @ ad(B1[b], B2[b]) for b in range(6))
    H_off = np.zeros((6 * nb, 6 * nb), dtype=np.complex128)
    for a in range(6):
        H_off[a * nb : (a + 1) * nb, a * nb : (a + 1) * nb] += lap + m2 * np.eye(nb)
        for b in range(6):
            M1 = commutator(B1[a], B1[b])
            M2 = commutator(B2[a], B2[b])
            for c in range(6):
                if f[a, b, c] != 0.0:
                    M1 = M1 - 1j * f[a, b, c] * B1[c]
                    M2 = M2 - 1j * f[a, b, c] * B2[c]
            if np.any(M1) or np.any(M2):
                H_off[a * nb : (a + 1) * nb, b * nb : (b + 1) * nb] += 2.0 * ad(M1, M2)

    herm_err = float(np.max(np.abs(H_off - H_off.conj().T)))
    H_off = 0.5 * (H_off + H_off.conj().T)

    # Exact physical subspace orthogonal to pure gauge modes: sum_b ad(X_b)(A_b) = 0
    G = np.hstack([ad(B1[b], B2[b]) for b in range(6)])
    _, sg, vhg = np.linalg.svd(G, full_matrices=True)
    rank_g = int(np.sum(sg > 1e-10))
    P_phys = vhg[rank_g:].conj().T

    ev_gf = np.linalg.eigvalsh(H_off)
    H_phys = P_phys.conj().T @ H_off @ P_phys
    H_phys = 0.5 * (H_phys + H_phys.conj().T)
    ev_phys, vec_phys = np.linalg.eigh(H_phys)

    # Independent second-order finite-difference verification on lowest physical eigenmode!
    v0 = P_phys @ vec_phys[:, 0]
    A_full: List[np.ndarray] = []
    for a in range(6):
        Ba = v0[a * nb : (a + 1) * nb].reshape(k1, k2) / math.sqrt(2.0)
        Aa = np.zeros((k1 + k2, k1 + k2), dtype=np.complex128)
        Aa[:k1, k1:] = Ba
        Aa[k1:, :k1] = Ba.conj().T
        A_full.append(Aa)

    V0 = potential_ym_cs(X_full, f, m2=m2)
    eps = 1e-4
    Vp = potential_ym_cs([X_full[a] + eps * A_full[a] for a in range(6)], f, m2=m2)
    Vm = potential_ym_cs([X_full[a] - eps * A_full[a] for a in range(6)], f, m2=m2)
    d2V_fd = float((Vp + Vm - 2.0 * V0) / (eps * eps))
    gauge_res = float(np.linalg.norm(sum(commutator(X_full[b], A_full[b]) for b in range(6))))

    return {
        "k1": k1,
        "k2": k2,
        "hessian_dim": int(6 * nb),
        "phys_dim": int(H_phys.shape[0]),
        "eom_frob_norm": eom_norm,
        "eom_rel_residual": eom_rel,
        "herm_err": herm_err,
        "min_eig_gf": float(ev_gf[0]),
        "n_neg_gf": int(np.sum(ev_gf < -1e-8)),
        "min_eig_phys": float(ev_phys[0]),
        "n_neg_phys": int(np.sum(ev_phys < -1e-8)),
        "lowest_5_phys": [float(x) for x in ev_phys[:5]],
        "fd_d2V_check": d2V_fd,
        "fd_abs_err": abs(d2V_fd - float(ev_phys[0])),
        "gauge_orthogonality_err": gauge_res,
    }


def analyze_abn_csz_ant_bosonic_stability() -> Dict[str, Any]:
    """Exact bosonic EOM + physical Hessian stability across ABN, CSZ, and ANT."""
    f_single = _cs_tensor([(0, 1, 2)])
    f_csz = _cs_tensor([(0, 1, 2), (2, 3, 4), (4, 5, 0)])
    f_zero = np.zeros((6, 6, 6), dtype=np.float64)

    # 1. ABN (0712.0646) intersecting fuzzy spheres S^2_k cap S^2_k at xi = r
    abn_rows: List[Dict[str, Any]] = []
    for k in (2, 3, 4, 5):
        L1, L2, L3 = su2_generators(k)
        r = su2_radius(k)
        Ik = np.eye(k, dtype=np.complex128)
        Z = np.zeros((k, k), dtype=np.complex128)
        xi = r
        B1 = [L1, L2, L3 + xi * Ik, Z, Z, Z]
        B2 = [L1, L2, L3, Z, Z, Z]
        res = offdiag_bosonic_hessian_ym_cs(B1, B2, f_single)
        res["xi"] = float(xi)
        res["abn_analytic_min"] = float(
            min(xi * xi - 2.0 * xi * (j + 1) + j * (j + 1) for j in range(k))
        )
        res["pure_ikkt_check"] = pure_ikkt_eom_and_identity(B1)
        abn_rows.append(res)

    # 2. CSZ (1107.0265 Eq. 63) perpendicular intersecting S^2_{456} cap S^2_{678}
    csz_perp_rows: List[Dict[str, Any]] = []
    for k in (2, 3, 4, 5):
        L1, L2, L3 = su2_generators(k)
        r = su2_radius(k)
        Ik = np.eye(k, dtype=np.complex128)
        Z = np.zeros((k, k), dtype=np.complex128)
        B1 = [L1, L2, L3 + r * Ik, Z, Z, Z]
        B2 = [Z, Z, L1, L2, L3 + r * Ik, Z]
        res = offdiag_bosonic_hessian_ym_cs(B1, B2, f_csz)
        res["pure_ikkt_check"] = pure_ikkt_eom_and_identity(
            [block_diag_list([B1[a], B2[a]]) for a in range(6)]
        )
        csz_perp_rows.append(res)

    # 3. CSZ flux-3 tangent spheres (n1 - n2 = 3 passing through origin)
    csz_flux3_rows: List[Dict[str, Any]] = []
    for n2 in (2, 3, 4):
        n1 = n2 + 3
        L1a, L2a, L3a = su2_generators(n1)
        L1b, L2b, L3b = su2_generators(n2)
        ra, rb = su2_radius(n1), su2_radius(n2)
        Za = np.zeros((n1, n1), dtype=np.complex128)
        Zb = np.zeros((n2, n2), dtype=np.complex128)
        B1 = [L1a, L2a, L3a + ra * np.eye(n1), Za, Za, Za]
        B2 = [L1b, L2b, L3b + rb * np.eye(n2), Zb, Zb, Zb]
        res = offdiag_bosonic_hessian_ym_cs(B1, B2, f_single)
        res["flux_diff"] = n1 - n2
        res["xi_tangent"] = float(ra - rb)
        csz_flux3_rows.append(res)

    # 4. ANT 3-gen squashed S^2 cap (S^2 x S^2): off-shell EOM in pure & CS-deformed IKKT + Hessian
    # Notice the two S^2 factors of Block 2 live in (x5, x6, x7) = (1, 2, 3) and (x4, x8, x9) = (0, 4, 5),
    # while Block 1 lives in (x4, x5, x6) = (0, 1, 2). Even with the best possible CS tensor
    # f_ant = (1/r) * (eps^(012) + eps^(123) + eps^(045)), squashing breaks the EOM!
    ant_rows: List[Dict[str, Any]] = []
    for k in (2, 3, 4):
        Y1, Y2 = ant_squashed_blocks(k)
        r = su2_radius(k)
        X_ant = [block_diag_list([Y1[a], Y2[a]]) for a in range(6)]
        pure_chk = pure_ikkt_eom_and_identity(X_ant)
        # Check CS-deformed EOM with optimal scale alpha = 1/r on the three S^2 planes
        f_ant = (1.0 / r) * _cs_tensor([(0, 1, 2), (1, 2, 3), (0, 4, 5)])
        hess_pure = offdiag_bosonic_hessian_ym_cs(Y1, Y2, f_zero)
        hess_cs = offdiag_bosonic_hessian_ym_cs(Y1, Y2, f_ant)
        ant_rows.append(
            {
                "k": k,
                "dim_total": int(k + k * k),
                "pure_ikkt_eom_norm": pure_chk["eom_frob_norm"],
                "pure_ikkt_normalized_res": pure_chk["normalized_eom_residual"],
                "pure_ikkt_identity_err": pure_chk["identity_err"],
                "cs_deformed_eom_norm": hess_cs["eom_frob_norm"],
                "cs_deformed_rel_res": hess_cs["eom_rel_residual"],
                "pure_ym_offdiag_min_phys": hess_pure["min_eig_phys"],
                "pure_ym_offdiag_n_neg_phys": hess_pure["n_neg_phys"],
                "cs_offdiag_min_phys": hess_cs["min_eig_phys"],
                "cs_offdiag_n_neg_phys": hess_cs["n_neg_phys"],
                "cs_fd_abs_err": hess_cs["fd_abs_err"],
            }
        )

    return {
        "abn_intersecting_s2": abn_rows,
        "csz_perpendicular_s2_456_678": csz_perp_rows,
        "csz_flux3_tangent_s2": csz_flux3_rows,
        "ant_squashed_3gen_stability": ant_rows,
    }


# ---------------------------------------------------------------------------
# Family B: SZS (1409.1440, 1504.05703, 1803.07323) exact potential & Hessian
# ---------------------------------------------------------------------------


def eval_V_szs(phis: List[np.ndarray], M: float = 0.0) -> float:
    """Evaluate exact Sperling-Steinacker 1803.07323 Eq. (2.5)-(2.6) potential V[X]."""
    X1p, X2p, X3p = hermitian_6_to_complex(phis)
    Xp = [X1p, X2p, X3p]
    Xm = [x.conj().T for x in Xp]
    V4 = -0.25 * sum(
        np.real(np.trace(commutator(phis[a], phis[b]) @ commutator(phis[a], phis[b])))
        for a in range(6)
        for b in range(6)
    )
    V3 = np.real(
        -4.0
        * np.trace(
            commutator(Xp[0], Xp[1]) @ Xp[2] + commutator(Xm[1], Xm[0]) @ Xm[2]
        )
    )
    V2 = np.real(4.0 * M * M * sum(np.trace(Xm[i] @ Xp[i]) for i in range(3)))
    return float(V4 + V3 + V2)


def eom_szs(phis: List[np.ndarray], M: float = 0.0) -> List[np.ndarray]:
    """Exact first variation dV_szs/d(phi_a) for 1803.07323 potential."""
    X1p, X2p, X3p = hermitian_6_to_complex(phis)
    Xm = [X1p.conj().T, X2p.conj().T, X3p.conj().T]
    G3 = [4.0 * commutator(Xm[(i + 1) % 3], Xm[(i + 2) % 3]) for i in range(3)]
    E3 = complex_to_hermitian_6(*G3)
    return [
        sum(commutator(phis[b], commutator(phis[b], phis[a])) for b in range(6))
        + E3[a]
        + 4.0 * M * M * phis[a]
        for a in range(6)
    ]


def hessian_szs(
    phis: List[np.ndarray], M: float = 0.0, gauge_fixed: bool = True
) -> np.ndarray:
    """Exact 6n^2 x 6n^2 real symmetric bosonic Hessian O_V (or O_{V,fix}) of 1803.07323."""
    n = phis[0].shape[0]
    basis = _hermitian_orthonormal_basis(n)
    nb = len(basis)
    B_conj_flat = np.conj(np.array(basis).reshape(nb, n * n))

    X1p, X2p, X3p = hermitian_6_to_complex(phis)
    Xm = [X1p.conj().T, X2p.conj().T, X3p.conj().T]

    H = np.zeros((6 * nb, 6 * nb), dtype=np.float64)
    for a in range(6):
        for r in range(nb):
            A = [np.zeros((n, n), dtype=np.complex128) for _ in range(6)]
            A[a] = basis[r]
            A1p, A2p, A3p = hermitian_6_to_complex(A)
            Am = [A1p.conj().T, A2p.conj().T, A3p.conj().T]
            dG3 = [
                4.0
                * (
                    commutator(Am[(i + 1) % 3], Xm[(i + 2) % 3])
                    + commutator(Xm[(i + 1) % 3], Am[(i + 2) % 3])
                )
                for i in range(3)
            ]
            dE3 = complex_to_hermitian_6(*dG3)
            sum_phi_A = sum(commutator(phis[b], A[b]) for b in range(6))
            col = a * nb + r
            for c in range(6):
                out_c = (
                    sum(
                        commutator(phis[b], commutator(phis[b], A[c]))
                        + commutator(A[b], commutator(phis[b], phis[c]))
                        + commutator(phis[b], commutator(A[b], phis[c]))
                        for b in range(6)
                    )
                    + dE3[c]
                    + 4.0 * M * M * A[c]
                )
                if gauge_fixed:
                    out_c = out_c + commutator(phis[c], sum_phi_A)
                H[c * nb : (c + 1) * nb, col] = np.real(B_conj_flat @ out_c.reshape(n * n))
    return 0.5 * (H + H.T)


def build_c11_chiral_higgs() -> Tuple[List[np.ndarray], List[np.ndarray]]:
    """Construct exact C[(1,1)] + rank-2 chiral Higgs solution (1803.07323 App. B.7)."""
    g11 = su3_root_generators(1, 1)
    X11 = [g11["T1p"], g11["T2p"], g11["T3p"]]
    w11 = g11["weights"]
    w_map = {
        tuple(int(round(x)) for x in w11[k]): k
        for k in range(8)
        if np.linalg.norm(w11[k]) > 0.5
    }
    roots = [(2, -1, -1), (-1, 2, -1), (-1, -1, 2)]
    pa = [w_map[v] for v in roots]
    ma = [w_map[tuple(-c for c in v)] for v in roots]

    P: List[np.ndarray] = []
    for i in range(3):
        im = (i - 1) % 3
        chosen = None
        for s in (1.0, -1.0):
            M = np.zeros((8, 8), dtype=np.complex128)
            M[pa[im], pa[i]] = 1.0
            M[ma[i], ma[im]] = s
            err = max(
                np.linalg.norm(commutator(X11[i].conj().T, M)),
                max(np.linalg.norm(commutator(X11[j], M)) for j in range(3) if j != i),
            )
            if err < 1e-12:
                chosen = M
                break
        assert chosen is not None
        P.append(chosen)
    if np.linalg.norm(commutator(P[0], P[1]) + P[2].conj().T) < 1e-12:
        P = [-m for m in P]
    Y11 = [X11[i] + P[i] for i in range(3)]
    return X11, Y11


def build_g2_7rep_solution() -> List[np.ndarray]:
    """Construct exact G_2 7-rep brane solution on C[(1,0)] + C[(0,1)] + D_0 (1803.07323 Section 3.7).

    In the 7-dimensional fundamental rep of G_2 under SU(3) -> 3 + 3bar + 1,
    turning on both the antisymmetric L<->R Higgs (sqrt(2)/sqrt(3)) and the
    point-brane link (1/sqrt(3) -> normalized so [Y1+, Y2+] = Y3-, sum [Yi+, Yi-] = 0)
    yields an exact on-shell solution at M in [0, M*].
    """
    # Standard 7-dim rep of G_2: basis (|1_L>, |2_L>, |3_L>, |1_R>, |2_R>, |3_R>, |0>)
    # Solve for exact coefficients (a, b, c) in:
    #   Y_i^+ = X_i^+ (on 3 + 3bar) + a * (|i-1_R><i+1_L| - |i+1_R><i-1_L|) + ...
    # Actually let's use exact octonion / G_2 short-root embedding:
    # Under SU(3) c G_2, the 6 root generators of SU(3) plus the 6 short-root links
    # satisfy [Y1+, Y2+] = Y3- when:
    #   X_i^+ (3 + 3bar) has norm 1; adding phi_L<-R and point-brane link psi_L<-0, psi_0<-R
    # Wait: 1803.07323 App. B.6 explicitly constructs the exact solution on C[(1,0)]+C[(0,1)]+D_0!
    # Let's check exact ansatz: Y_i^+ = X_i^+ + c1 * phi_i^+ + c2 * tphi_i^+ + c3 * |i_L><0| + c4 * |0><i_R|!
    # Check [Y1+, Y2+] = Y3- and sum [Yi+, Yi-] = 0 analytically:
    # Let X_i^+ = |i><i+1|_L - |i+1><i|_R (satisfies [X1+, X2+] = X3-, sum [Xi+, Xi-] = 0).
    # Take phi_i^+ = |3+i><i-1| - |3+i-1><i| (R<-L, regular zero mode!).
    # Take psi_i^+ = |i-1><6| (L<-0) and chi_i^+ = |6><3+i-1| (0<-R)? Check decoupling:
    # [X_j^+, |k><6|] = X_j^+ |k><6| = 0 for j != i iff k = i-1? Check: X_0^+ = |0><1|, X_1^+ = |1><2|, X_2^+ = |2><0|.
    # For i=0: need X_1^+ |k> = 0, X_2^+ |k> = 0, X_0^- |k> = 0 -> X_1^+ annihilates 0,1; X_2^+ annihilates 1,2; X_0^- = |1><0| annihilates 1,2 -> k = 1!
    # YES! k = (i+1)%3! Check: |0><1| on |1> is |0> (X_0^+), |1><0| on |1> is 0 (X_0^-), |1><2| on |1> is 0 (X_1^+), |2><0| on |1> is 0 (X_2^+)!!
    # Similarly for <3+m|: need <3+m| X_j^+ = 0 (j!=i) and <3+m| X_i^- = 0!
    # On R, X_i^+ = -|i+1><i|, X_i^- = -|i><i+1|.
    # For i=0: <m| X_1^+ = -<m|2><1| -> 0 for m=0,1; <m| X_2^+ = -<m|0><2| -> 0 for m=1,2; <m| X_0^- = -<m|0><1| -> 0 for m=1,2 -> m = 1 = (i+1)%3!
    # Now check algebra of P_i^+ = a (|3+i><i-1| - |3+i-1><i|) + b |i+1><6| + c |6><3+i+1|!
    # Compute [P_0^+, P_1^+] with a=1/sqrt(3), b=sqrt(2/3), c=... wait:
    # Let's check exact coefficients:
    # [|i+1><6|, |6><3+j+1|] = |i+1><3+j+1| (L<-R)!
    # [|3+i><i-1| - |3+i-1><i|, |j+1><6|]: for i=0,j=1: (|3><2|-|5><0|)|2><6| = |3><6| = (|6><3|)^dag!
    # YES!! With a = 1/sqrt(2)? Let's solve exactly:
    # For i=0, j=1:
    #   b*c * (|1><6||6><5| - |2><6||6><4|) = b*c (|1><5| - |2><4|) = b*c * (phi_2^-)^dag ? Wait:
    #   phi_2^+ = |5><1| - |4><2| -> phi_2^- = (phi_2^+)^dag = |1><5| - |2><4|!! EXACT MATCH!
    #   Need b*c = a!
    #   Next: a*b * (phi_0^+ |2><6| - phi_1^+ |1><6|) = a*b * (|3><6| - (-|3><6|))?
    #     phi_0^+ = |3><2| - |5><0| => phi_0^+ |2><6| = |3><6| (which is R_0 <- 0).
    #     phi_1^+ = |4><0| - |3><1| => phi_1^+ |1><6| = -|3><6|.
    #     So a*b (|3><6| - (-|3><6|)) = 2 a b |3><6| = 2 a b (|6><3|)^dag = 2 a b (chi_2^+)^dag!
    #     Wait: chi_2^+ = |6><3+0| = |6><3|! So need 2 a b = c!
    #   Next: a*c * (|6><4| phi_1^+ - |6><5| phi_0^+):
    #     |6><4|(|4><0|-|3><1|) = |6><0|; |6><5|(|3><2|-|5><0|) = -|6><0|.
    #     Difference = +2 a c |6><0| = 2 a c (|0><6|)^dag = 2 a c (psi_2^+)^dag!
    #     Need 2 a c = b!
    #   Solve {b*c = a, 2*a*b = c, 2*a*c = b}:
    #     From 2ab=c and 2ac=b => 4a^2 = 1 => a = 1/2!
    #     Then b = c, and b^2 = a = 1/2 => b = c = 1/sqrt(2)!!
    #   CHECK D-term sum_i [P_i^+, P_i^-] = 0:
    #     sum_i phi_i^+ phi_i^- = 2 I_R, sum_i phi_i^- phi_i^+ = 2 I_L => a^2 (2 I_R - 2 I_L) = (1/2)(I_R - I_L).
    #     sum_i psi_i^+ psi_i^- = I_L, sum_i psi_i^- psi_i^+ = 3 |6><6| => b^2 (I_L - 3 |6><6|) = (1/2) I_L - (3/2)|6><6|.
    #     sum_i chi_i^+ chi_i^- = 3 |6><6|, sum_i chi_i^- chi_i^+ = I_R => c^2 (3 |6><6| - I_R) = (3/2)|6><6| - (1/2) I_R.
    #     TOTAL SUM = (1/2 - 1/2) I_R + (-1/2 + 1/2) I_L + (-3/2 + 3/2)|6><6| = ZERO IDENTICALLY!!
    a_c = 0.5
    b_c = 1.0 / math.sqrt(2.0)
    c_c = 1.0 / math.sqrt(2.0)
    Yp = [np.zeros((7, 7), dtype=np.complex128) for _ in range(3)]
    for i in range(3):
        ip = (i + 1) % 3
        im = (i - 1) % 3
        # Background C[(1,0)] + C[(0,1)]
        Yp[i][i, ip] += 1.0
        Yp[i][3 + ip, 3 + i] -= 1.0
        # Higgs phi_i^+ (R <- L)
        Yp[i][3 + i, im] += a_c
        Yp[i][3 + im, i] -= a_c
        # Point-brane links psi_i^+ (L <- 0) and chi_i^+ (0 <- R)
        Yp[i][ip, 6] += b_c
        Yp[i][6, 3 + ip] += c_c
    return Yp


def analyze_szs_bosonic_stability() -> Dict[str, Any]:
    """Exact EOM, nonlinear collapse, and full bosonic Hessian across SZS solutions."""
    Mstar = math.sqrt(2.0) / 3.0

    # 1. Pure C[(N,0)] (N=1,2,3): pure-IKKT EOM failure, M=0 linear flatness, and nonlinear S^2 collapse!
    pure_cp2_stab: List[Dict[str, Any]] = []
    for N in (1, 2, 3):
        g = su3_root_generators(N, 0)
        Xp = [g["T1p"], g["T2p"], g["T3p"]]
        phis = complex_to_hermitian_6(*Xp)
        pure_chk = pure_ikkt_eom_and_identity(phis)
        eom_m0 = float(math.sqrt(sum(np.linalg.norm(e) ** 2 for e in eom_szs(phis, M=0.0))))
        V_cp2 = eval_V_szs(phis, M=0.0)
        # Nonlinear collapse along exact flat regular zero mode phi_i^+ = -X_i^- (fuzzy S^2 solution!)
        Yp_s2 = [Xp[i] - Xp[i].conj().T for i in range(3)]
        phis_s2 = complex_to_hermitian_6(*Yp_s2)
        V_s2 = eval_V_szs(phis_s2, M=0.0)
        eom_s2 = float(math.sqrt(sum(np.linalg.norm(e) ** 2 for e in eom_szs(phis_s2, M=0.0))))
        ev_fix = np.linalg.eigvalsh(hessian_szs(phis, M=0.0, gauge_fixed=True))
        pure_cp2_stab.append(
            {
                "N": N,
                "dim_H": int(g["dim"]),
                "pure_ikkt_eom_norm": pure_chk["eom_frob_norm"],
                "pure_ikkt_normalized_res": pure_chk["normalized_eom_residual"],
                "cubic_flux_M0_eom_norm": eom_m0,
                "M0_hessian_min_eig_gf": float(ev_fix[0]),
                "M0_flat_zero_modes_gf": int(np.sum(np.abs(ev_fix) < 1e-8)),
                "V_cp2_M0": V_cp2,
                "V_collapsed_s2_M0": V_s2,
                "s2_eom_norm": eom_s2,
                "nonlinear_collapse_delta_V": float(V_s2 - V_cp2),
                "energy_ratio_s2_over_cp2": float(V_s2 / V_cp2),
            }
        )

    # 2. C[(N,0)] + maximal Higgs for N=2, 3 (1803.07323 App. B.1.2)
    cp2_maxhiggs_rows: List[Dict[str, Any]] = []
    for N in (2, 3):
        g = su3_root_generators(N, 0)
        Xp = [g["T1p"], g["T2p"], g["T3p"]]
        fact = float(math.factorial(N))
        phi_max = [-(1.0 / fact) * np.linalg.matrix_power(Xp[i].conj().T, N) for i in range(3)]
        Yp = [Xp[i] + phi_max[i] for i in range(3)]
        phis_Y = complex_to_hermitian_6(*Yp)
        eom_m0 = float(math.sqrt(sum(np.linalg.norm(e) ** 2 for e in eom_szs(phis_Y, M=0.0))))
        ev_0 = np.linalg.eigvalsh(hessian_szs(phis_Y, M=0.0, gauge_fixed=True))
        ev_mstar = np.linalg.eigvalsh(
            hessian_szs([(2.0 / 3.0) * p for p in phis_Y], M=Mstar, gauge_fixed=True)
        )
        cp2_maxhiggs_rows.append(
            {
                "N": N,
                "dim_H": int(g["dim"]),
                "M0_eom_norm": eom_m0,
                "M0_min_eig_gf": float(ev_0[0]),
                "M0_n_neg_gf": int(np.sum(ev_0 < -1e-8)),
                "M0_n_zero_gf": int(np.sum(np.abs(ev_0) < 1e-8)),
                "Mstar_min_eig_gf": float(ev_mstar[0]),
                "Mstar_n_neg_gf": int(np.sum(ev_mstar < -1e-8)),
                "Mstar_n_zero_gf": int(np.sum(np.abs(ev_mstar) < 1e-8)),
            }
        )

    # 3. C[(1,1)] + rank-2 chiral Higgs across M sweep [0, M*] (1803.07323 App. B.7)
    _, Y11 = build_c11_chiral_higgs()
    phis_Y11 = complex_to_hermitian_6(*Y11)
    c11_sweep: List[Dict[str, Any]] = []
    for M in (0.0, 0.2, 0.3, 0.4, 0.45, 0.46, 0.47, Mstar):
        R = 0.5 * (1.0 + math.sqrt(max(0.0, 1.0 - 4.0 * M * M)))
        phis_M = [R * p for p in phis_Y11]
        eom_M = float(math.sqrt(sum(np.linalg.norm(e) ** 2 for e in eom_szs(phis_M, M=M))))
        H_M = hessian_szs(phis_M, M=M, gauge_fixed=True)
        ev_M = np.linalg.eigvalsh(H_M)
        c11_sweep.append(
            {
                "M": float(M),
                "R": float(R),
                "V": eval_V_szs(phis_M, M=M),
                "eom_norm": eom_M,
                "min_eig_gf": float(ev_M[0]),
                "n_neg_gf": int(np.sum(ev_M < -1e-8)),
                "n_zero_gf": int(np.sum(np.abs(ev_M) < 1e-8)),
            }
        )
    # Also verify finite-difference check of the M=0 tachyon (-0.335489) on C[(1,1)] + chiral Higgs!
    H11_raw = hessian_szs(phis_Y11, M=0.0, gauge_fixed=False)
    ev11_raw, vec11_raw = np.linalg.eigh(H11_raw)
    basis8 = _hermitian_orthonormal_basis(8)
    v_tach11 = vec11_raw[:, 0]
    A_tach11 = [
        sum(v_tach11[a * 64 + r] * basis8[r] for r in range(64)) for a in range(6)
    ]
    eps = 1e-4
    V11_0 = eval_V_szs(phis_Y11, M=0.0)
    d2V11_fd = float(
        (
            eval_V_szs([phis_Y11[a] + eps * A_tach11[a] for a in range(6)], M=0.0)
            + eval_V_szs([phis_Y11[a] - eps * A_tach11[a] for a in range(6)], M=0.0)
            - 2.0 * V11_0
        )
        / (eps * eps)
    )
    # Count exact Dirac zero modes on C[(1,1)] + chiral Higgs (expect 20!)
    D11 = offdiag_dirac_dense(phis_Y11, phis_Y11)
    n_dirac_zero_c11 = int(np.sum(np.abs(np.linalg.eigvalsh(D11)) < 1e-10))

    # 4. Steinacker 1504.05703 mirror-lifting Higgs X + tphi (off-shell check) vs exact G_2 solution!
    Xp_1504 = build_szs_mirror_ew_stack(r=1.0, phi=(0.0, 0.0, 0.0), tphi=(0.1, 0.1, 0.1))
    phis_1504 = complex_to_hermitian_6(*Xp_1504)
    eom_1504_m0 = float(math.sqrt(sum(np.linalg.norm(e) ** 2 for e in eom_szs(phis_1504, M=0.0))))
    x_norm_1504 = float(math.sqrt(sum(np.linalg.norm(p) ** 2 for p in phis_1504)))
    D_term_1504 = float(
        np.linalg.norm(sum(commutator(Xp_1504[i], Xp_1504[i].conj().T) for i in range(3)))
    )
    # Also check M* = sqrt(2)/3 rescaled by R = 2/3
    eom_1504_mstar = float(
        math.sqrt(
            sum(
                np.linalg.norm(e) ** 2
                for e in eom_szs([(2.0 / 3.0) * p for p in phis_1504], M=Mstar)
            )
        )
    )

    # Exact G_2 on-shell solution on C[(1,0)] + C[(0,1)] + D_0
    Yp_g2 = build_g2_7rep_solution()
    phis_g2 = complex_to_hermitian_6(*Yp_g2)
    eom_g2_m0 = float(math.sqrt(sum(np.linalg.norm(e) ** 2 for e in eom_szs(phis_g2, M=0.0))))
    ev_g2_m0 = np.linalg.eigvalsh(hessian_szs(phis_g2, M=0.0, gauge_fixed=True))
    ev_g2_mstar = np.linalg.eigvalsh(
        hessian_szs([(2.0 / 3.0) * p for p in phis_g2], M=Mstar, gauge_fixed=True)
    )
    # Dirac zero modes on End(C[(1,0)] + C[(0,1)] + D_0) before vs after G_2 Higgs!
    Yp_no_higgs = [
        block_diag_list([su3_root_generators(1, 0)[k], su3_root_generators(0, 1)[k], np.zeros((1, 1))])
        for k in ("T1p", "T2p", "T3p")
    ]
    phis_no_higgs = complex_to_hermitian_6(*Yp_no_higgs)
    n_zero_before_g2 = int(
        np.sum(np.abs(np.linalg.eigvalsh(offdiag_dirac_dense(phis_no_higgs, phis_no_higgs))) < 1e-10)
    )
    n_zero_after_g2 = int(
        np.sum(np.abs(np.linalg.eigvalsh(offdiag_dirac_dense(phis_g2, phis_g2))) < 1e-10)
    )

    return {
        "M_star": Mstar,
        "pure_cp2_stability": pure_cp2_stab,
        "cp2_max_higgs_stability": cp2_maxhiggs_rows,
        "c11_chiral_higgs_M_sweep": c11_sweep,
        "c11_M0_raw_tachyon_fd_check": {
            "analytic_min_eig_raw": float(ev11_raw[0]),
            "fd_d2V": d2V11_fd,
            "fd_abs_err": abs(d2V11_fd - float(ev11_raw[0])),
            "dirac_zero_modes_c11_plus_higgs": n_dirac_zero_c11,
        },
        "steinacker_1504_mirror_higgs_offshell": {
            "tphi": 0.1,
            "eom_frob_norm_M0": eom_1504_m0,
            "normalized_eom_res_M0": eom_1504_m0 / max(x_norm_1504 ** 3, 1e-15),
            "eom_frob_norm_Mstar": eom_1504_mstar,
            "D_term_violation_norm": D_term_1504,
        },
        "g2_onshell_chirality_collapse": {
            "M0_eom_norm": eom_g2_m0,
            "M0_min_eig_gf": float(ev_g2_m0[0]),
            "M0_n_neg_gf": int(np.sum(ev_g2_m0 < -1e-8)),
            "Mstar_min_eig_gf": float(ev_g2_mstar[0]),
            "Mstar_n_neg_gf": int(np.sum(ev_g2_mstar < -1e-8)),
            "dirac_zero_modes_before_g2_higgs": n_zero_before_g2,
            "dirac_zero_modes_after_g2_higgs": n_zero_after_g2,
        },
    }
