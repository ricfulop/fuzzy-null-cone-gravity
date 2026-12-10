"""General 2-loop Luo-Wang-Xiao (hep-ph/0211440v3) tensor RGE oracle and compiler.

Implements the complete 1-loop and 2-loop beta functions for a semi-simple
gauge theory G_1 x G_2 x G_3 with real scalars phi_a, two-component Weyl
fermions psi_j, symmetric Yukawa matrices Y^a_{jk}, symmetric quartic tensor
lambda_{abcd}, and (via the Luo-Wang-Xiao Eq. 21 dummy-scalar embedding)
complete 2-loop beta functions for trilinear scalar couplings h_{abc},
scalar mass-squared matrices m^2_{ab}, and scalar tadpoles t_a.

References:
  - M. E. Machacek and M. T. Vaughn, Nucl. Phys. B222 (1983) 83; B236 (1984) 221; B249 (1985) 70.
  - M.-x. Luo, H.-w. Wang and Y. Xiao, Phys. Rev. D67 (2003) 065019 [hep-ph/0211440v3].
  - M.-x. Luo and Y. Xiao, Phys. Rev. Lett. 90 (2003) 011601 [hep-ph/0207271].
"""
from __future__ import annotations

from itertools import permutations
import math
import numpy as np

KAPPA = 0.5  # Two-component Weyl fermions
PERMS_4 = tuple(permutations(range(4)))


def _symmetrize_4(t: np.ndarray) -> np.ndarray:
    """Sum tensor t[a,b,c,d] over all 24 permutations of (a,b,c,d)."""
    out = np.zeros_like(t)
    for p in PERMS_4:
        out += np.transpose(t, p)
    return out


class GaugeGroupSpec:
    """Representation matrices for U(1)_Y (GUT-normalized) x SU(2)_L x SU(3)_C."""

    def __init__(
        self,
        n_phys_scalars: int,
        n_yuk_fermions: int,
        theta_list: list[list[np.ndarray]],
        t_ferm_list: list[list[np.ndarray]],
        s2_ferm_total: tuple[float, float, float],
        s2_scal_total: tuple[float, float, float],
        c2_adj: tuple[float, float, float] = (0.0, 2.0, 3.0),
        dim_adj: tuple[int, int, int] = (1, 3, 8),
        f_abc_list: list[np.ndarray] | None = None,
    ):
        self.ns = n_phys_scalars
        self.ns_ext = n_phys_scalars + 1  # Last index is non-propagating dummy field
        self.nf = n_yuk_fermions
        self.theta = theta_list  # [k][A] shape (ns, ns), pure imag antisymmetric
        self.tf = t_ferm_list    # [k][A] shape (nf, nf), Hermitian
        self.s2f = tuple(float(x) for x in s2_ferm_total)
        self.s2s = tuple(float(x) for x in s2_scal_total)
        self.c2g = tuple(float(x) for x in c2_adj)
        self.dg = tuple(int(x) for x in dim_adj)

        # Precompute Casimirs and extended (ns+1) scalar matrices
        self.c2s = []       # [k] shape (ns, ns) real diagonal
        self.c2s_ext = []   # [k] shape (ns+1, ns+1) real diagonal (0 on dummy)
        self.c2f = []       # [k] shape (nf, nf) real diagonal
        self.lam_g = []     # [k] Lambda^k_{ab,cd} = sum_A theta^A_{ac} theta^A_{bd} on (ns+1)^4
        self.theta_ext = [] # [k] shape (nA, ns+1, ns+1) complex
        self.tf_arr = []    # [k] shape (nA, nf, nf) complex
        self.f_abc = f_abc_list if f_abc_list is not None else self._default_structure_constants()

        for k in range(3):
            nA = len(theta_list[k])
            th_k = np.zeros((nA, self.ns_ext, self.ns_ext), dtype=np.complex128)
            for A, M in enumerate(theta_list[k]):
                th_k[A, :self.ns, :self.ns] = M
            self.theta_ext.append(th_k)

            tf_k = np.zeros((nA, self.nf, self.nf), dtype=np.complex128)
            for A, M in enumerate(t_ferm_list[k]):
                tf_k[A] = M
            self.tf_arr.append(tf_k)

            c2s_k = np.einsum("Aac,Acb->ab", th_k, th_k).real
            self.c2s_ext.append(c2s_k)
            self.c2s.append(c2s_k[:self.ns, :self.ns].copy())

            c2f_k = np.einsum("Aij,Ajl->il", tf_k, tf_k).real
            self.c2f.append(c2f_k)

            # Lambda^k_{a,b,c,d} = sum_A theta^A_{a,c} theta^A_{b,d} (real because theta is pure imag)
            lam_k = np.einsum("Aac,Abd->abcd", th_k, th_k).real
            self.lam_g.append(lam_k)

        # Precompute A_{abcd}^{kl}, A_g^{k}_{abcd}, and {theta^A_k, theta^B_l}
        self._precompute_gauge_quartic_tensors()

    @staticmethod
    def _default_structure_constants() -> list[np.ndarray]:
        f1 = np.zeros((1, 1, 1), dtype=float)
        f2 = np.zeros((3, 3, 3), dtype=float)
        for a, b, c, sgn in ((0, 1, 2, 1), (1, 2, 0, 1), (2, 0, 1, 1),
                             (0, 2, 1, -1), (2, 1, 0, -1), (1, 0, 2, -1)):
            f2[a, b, c] = float(sgn)
        # SU(3) f^{ABC} is only needed if scalars carry color; our scalars are all color singlets.
        f3 = np.zeros((8, 8, 8), dtype=float)
        return [f1, f2, f3]

    def _precompute_gauge_quartic_tensors(self) -> None:
        ne = self.ns_ext
        # A_kl[k][l][a,b,c,d] = (1/4) sum_perms (Lambda^k_{ac,ef} Lambda^l_{ef,bd} + Lambda^k_{ae,fd} Lambda^l_{eb,cf})
        # Note internal e,f run over physical scalars 0..ns-1 (theta_ext is already 0 on dummy!).
        self.A_kl = [[None] * 3 for _ in range(3)]
        self.anticomm_kl = [[None] * 3 for _ in range(3)]
        for k in range(3):
            th_k = self.theta_ext[k]
            for l in range(3):
                th_l = self.theta_ext[l]
                # {theta^A_k, theta^B_l}_{ab} is REAL symmetric (product of two pure imag antisym matrices)
                ac = (np.einsum("Aae,Beb->ABab", th_k, th_l) + np.einsum("Bae,Aeb->ABab", th_l, th_k)).real
                self.anticomm_kl[k][l] = ac
                # Eq. (120) / (43): A_kl = (1/8) sum_perms {theta^A_k, theta^B_l}_{ab} {theta^A_k, theta^B_l}_{cd}
                raw = np.einsum("ABab,ABcd->abcd", ac, ac)
                self.A_kl[k][l] = 0.125 * _symmetrize_4(raw)

        # Eq. (61) & (124): A_g(k)_{abcd} = (1/8) f^{ACE} f^{BDE} sum_perms {theta^A_k, theta^B_k}_{ab} {theta^C_k, theta^D_k}_{cd}
        self.A_g = []
        for k in range(3):
            f = self.f_abc[k]
            ac = self.anticomm_kl[k][k]
            if not np.any(f) or not np.any(ac):
                self.A_g.append(np.zeros((ne, ne, ne, ne), dtype=float))
            else:
                ff = np.einsum("ACE,BDE->ABCD", f, f)
                raw = np.einsum("ABCD,ABab,CDcd->abcd", ff, ac, ac)
                self.A_g.append(0.125 * _symmetrize_4(raw))


def compute_betas_lwx(
    spec: GaugeGroupSpec,
    g: tuple[float, float, float],
    Y_ext: np.ndarray,
    lam_ext: np.ndarray,
    b1_gauge: tuple[float, float, float],
    b2_gauge: list[list[float]],
    eval_indices: list[tuple[int, int, int, int]] | None = None,
) -> dict[str, np.ndarray]:
    """Evaluate COMPLETE 1-loop and 2-loop beta functions from Luo-Wang-Xiao (hep-ph/0211440v3).

    Parameters
    ----------
    spec : GaugeGroupSpec
    g : (g1, g2, g3)
    Y_ext : complex array (ns+1, nf, nf), where Y_ext[:ns] are physical Yukawas
            and Y_ext[ns] is the Weyl fermion mass matrix m_f.
    lam_ext : real symmetric array (ns+1, ns+1, ns+1, ns+1), embedding:
              lam_ext[a,b,c,d] = lambda_{abcd}
              lam_ext[a,b,c,ns] = h_{abc}
              lam_ext[a,b,ns,ns] = 2 m^2_{ab}
              lam_ext[a,ns,ns,ns] = 6 t_a
    b1_gauge, b2_gauge : exact pure gauge+matter 1-loop and 2-loop beta coefficients
                         (with full fermion/scalar content including Yukawa-inert spectators).
    """
    ns = spec.ns
    ne = spec.ns_ext
    nf = spec.nf
    g2 = [g[0] ** 2, g[1] ** 2, g[2] ** 2]

    # Physical Yukawa slices (for internal scalar sums 0..ns-1)
    Y = Y_ext[:ns]  # (ns, nf, nf)
    Yc = np.conj(Y)  # Y^+ = Y^dagger = conj(Y) because Y^a_{jk} is symmetric in (j,k)!
    Y_ext_c = np.conj(Y_ext)
    # Verify symmetry assumption: Y^a_{jk} = Y^a_{kj}
    # For Hermitian conjugate: (Y^a)^\dagger = Y^{a*} because Y^a is symmetric.

    # ---------------- 1. Gauge beta functions (Eq. 30-31) ----------------
    # Y^a Y^{+a} summed over physical scalars a = 0..ns-1
    Y2F_mat = np.sum(np.matmul(Yc, Y), axis=0)   # Y^{+a} Y^a = Y_2(F) (Eq. 34)
    Y2F_dag = np.sum(np.matmul(Y, Yc), axis=0)   # Y^a Y^{+a} = Y_2^+(F)

    dg1l = np.zeros(3, dtype=float)
    dg2l = np.zeros(3, dtype=float)
    for k in range(3):
        y4k = float(np.sum(spec.c2f[k] * Y2F_dag.T).real) / spec.dg[k]
        dg1l[k] = (g[k] ** 3) * b1_gauge[k]
        dg2l[k] = (g[k] ** 3) * (
            sum(b2_gauge[k][l] * g2[l] for l in range(3)) - 2.0 * KAPPA * y4k
        )

    # ---------------- Scalar & Fermion building blocks (Eqs. 19, 24-27) ----------------
    # Y2S[a, b] = (1/2) Tr(Y^{+a} Y^b + Y^{+b} Y^a), extended (0 on dummy)
    Y_flat = Y.reshape(ns, nf * nf)
    Yc_T_flat = np.swapaxes(Yc, 1, 2).reshape(ns, nf * nf)
    tr_YcY = (Yc_T_flat @ Y_flat.T).real  # Wait: sum_{i,j} Yc[a,j,i] Y[b,i,j] = Tr(Yc[a] @ Y[b])!
    # Check: (Yc_T_flat[a] . Y_flat[b]) = sum_{i,j} Yc[a, j, i] * Y[b, i, j] = sum_{i,j} Yc[a, j, i] * Y[b, i, j] = Tr(Yc[a] @ Y[b])!
    Y2S_phys = 0.5 * (tr_YcY + tr_YcY.T)
    Y2S_ext = np.zeros((ne, ne), dtype=float)
    Y2S_ext[:ns, :ns] = Y2S_phys

    # C2S_sum[a, b] = sum_k g_k^2 C_2^k(S)_{ab} (0 on dummy)
    C2S_ext = sum(g2[k] * spec.c2s_ext[k] for k in range(3))
    C2S_phys = C2S_ext[:ns, :ns]
    # C2F_sum[i, j] = sum_k g_k^2 C_2^k(F)_{ij}
    C2F_mat = sum(g2[k] * spec.c2f[k] for k in range(3))

    # Lambda2S[a, b] = (1/6) sum_{c,d,e < ns} lam_{a,c,d,e} lam_{b,c,d,e} (Eq. 24, 0 on dummy)
    lam_phys = lam_ext[:ns, :ns, :ns, :ns]
    L_p1 = lam_phys.reshape(ns, ns * ns * ns)
    Lam2S_phys = (1.0 / 6.0) * (L_p1 @ L_p1.T)
    Lam2S_ext = np.zeros((ne, ne), dtype=float)
    Lam2S_ext[:ns, :ns] = Lam2S_phys

    # H2S[a, b] = (1/2) Tr(Y^a Y^{+b} Y^c Y^{+c} + Y^{+a} Y^b Y^{+c} Y^c) (Eq. 25, 0 on dummy)
    Yc_Y2Fd = np.matmul(Yc, Y2F_dag[None, :, :])
    Y_Y2Fm = np.matmul(Y, Y2F_mat[None, :, :])
    H2S_phys = 0.5 * (
        (Y_flat @ np.swapaxes(Yc_Y2Fd, 1, 2).reshape(ns, nf * nf).T)
        + (Yc.reshape(ns, nf * nf) @ np.swapaxes(Y_Y2Fm, 1, 2).reshape(ns, nf * nf).T)
    ).real
    H2S_ext = np.zeros((ne, ne), dtype=float)
    H2S_ext[:ns, :ns] = H2S_phys

    # Hbar2S[a, b] = (1/2) Tr(Y^a Y^{+c} Y^b Y^{+c} + Y^{+a} Y^c Y^{+b} Y^c) (Eq. 26, 0 on dummy)
    Yc_Y_Yc = np.sum(np.matmul(np.matmul(Yc[:, None, :, :], Y[None, :, :, :]), Yc[:, None, :, :]), axis=0)
    Hbar2S_phys = 0.5 * (
        (Y_flat @ np.swapaxes(Yc_Y_Yc, 1, 2).reshape(ns, nf * nf).T)
        + (Yc.reshape(ns, nf * nf) @ np.swapaxes(np.conj(Yc_Y_Yc), 1, 2).reshape(ns, nf * nf).T)
    ).real
    Hbar2S_ext = np.zeros((ne, ne), dtype=float)
    Hbar2S_ext[:ns, :ns] = Hbar2S_phys

    # Y2FS[a, b] = (1/2) sum_k g_k^2 Tr[C_2^k(F) (Y^a Y^{+b} + Y^b Y^{+a})] (Eq. 27, 0 on dummy)
    C2F_Y = np.matmul(C2F_mat[None, :, :], Y)
    tr_C2F = (C2F_Y.reshape(ns, nf * nf) @ Yc_T_flat.T).real
    Y2FS_phys = 0.5 * (tr_C2F + tr_C2F.T)
    Y2FS_ext = np.zeros((ne, ne), dtype=float)
    Y2FS_ext[:ns, :ns] = Y2FS_phys

    # ---------------- 2. Yukawa beta functions (Eqs. 33, 35, 36, 111-115) ----------------
    # Helper: batch matmul A @ B over leading broadcast dims
    def _mm(A: np.ndarray, B: np.ndarray) -> np.ndarray:
        return np.matmul(A, B)

    def _tr_pair(A: np.ndarray, B: np.ndarray) -> np.ndarray:
        """Compute Tr(A[..., i, k] @ B[..., k, i]) via BLAS matmul on flattened leading axes."""
        sa, sb = A.shape[:-2], B.shape[:-2]
        n = A.shape[-1]
        M1 = A.reshape(-1, n * n)
        M2 = np.swapaxes(B, -2, -1).reshape(-1, n * n).T
        return (M1 @ M2).reshape(sa + sb)

    # 1-loop (Eq. 33):
    #   (1/2)(Y2F^+ Y^a + Y^a Y2F) + 2 Y^b Y^{+a} Y^b + 2 kappa Y^b Y2S_{ab} - 3 {C2F, Y^a}
    # bYcb[a] = sum_b Y^b Y^{+a} Y^b: compute via W_bc[i,j,k,l] = sum_b Y[b,i,j] Y[b,k,l]
    # Wait: sum_b (Y^b)_{ij} (Y^{+a})_{jk} (Y^b)_{kl} = sum_b (Y[b] @ Yc[a] @ Y[b])
    # Compute Y_Yc[b, a] = Y[b] @ Yc[a], then sum_b Y_Yc[b, a] @ Y[b]:
    YYc = _mm(Y[:, None, :, :], Yc[None, :, :, :])       # (ns, ns, nf, nf): Y^b Y^{+c}
    YcY = _mm(Yc[:, None, :, :], Y[None, :, :, :])       # (ns, ns, nf, nf): Y^{+b} Y^c
    bYcb = np.sum(_mm(YYc, Y[:, None, :, :]), axis=0)    # (ns, nf, nf): sum_b Y^b Y^{+a} Y^b

    dY1l = (
        0.5 * (_mm(Y2F_dag[None, :, :], Y) + _mm(Y, Y2F_mat[None, :, :]))
        + 2.0 * bYcb
        + 2.0 * KAPPA * np.tensordot(Y2S_phys, Y, axes=([1], [0]))
        - 3.0 * (_mm(C2F_mat[None, :, :], Y) + _mm(Y, C2F_mat[None, :, :]))
    )

    # 2-loop (Eq. 35):
    # Term 1: 2 sum_{b,c} (Y^c Y^{+b}) Y^a (Y^{+c} Y^b - Y^{+b} Y^c)
    # Use BLAS: W[i,j,k,l] = sum_{b,c} YYc[c,b,i,j] * Y_diff[b,c,k,l]
    Y_diff = np.swapaxes(YcY, 0, 1) - YcY  # [b,c,k,l] = (Y^{+c} Y^b - Y^{+b} Y^c)_{kl}
    W1 = (
        np.swapaxes(YYc, 0, 1).reshape(ns * ns, nf * nf).T
        @ Y_diff.reshape(ns * ns, nf * nf)
    ).reshape(nf, nf, nf, nf)
    term1 = 2.0 * np.tensordot(Y, W1, axes=([1, 2], [1, 2]))  # (ns, i, l)

    # Term 2: - sum_b Y^b [Y2F Y^{+a} + Y^{+a} Y2F^+] Y^b
    mid2 = _mm(Y2F_mat[None, :, :], Yc) + _mm(Yc, Y2F_dag[None, :, :])
    term2 = -np.sum(_mm(_mm(Y[:, None, :, :], mid2[None, :, :, :]), Y[:, None, :, :]), axis=0)

    # Term 3: -(1/8) [Y^b Y2F Y^{+b} Y^a + Y^a Y^{+b} Y2F^+ Y^b]
    bY2Fb = np.sum(_mm(_mm(Y, Y2F_mat[None, :, :]), Yc), axis=0)
    bcY2Fb = np.sum(_mm(_mm(Yc, Y2F_dag[None, :, :]), Y), axis=0)
    term3 = -0.125 * (_mm(bY2Fb[None, :, :], Y) + _mm(Y, bcY2Fb[None, :, :]))

    # Term 4: -4 kappa Y2S_{ac} Y^b Y^{+c} Y^b
    term4 = -4.0 * KAPPA * np.tensordot(Y2S_phys, bYcb, axes=([1], [0]))

    # Term 5: -2 kappa Y^b Hbar2S_{ab} - 3 kappa Y^b H2S_{ab}
    term5 = (
        -2.0 * KAPPA * np.tensordot(Hbar2S_phys, Y, axes=([1], [0]))
        - 3.0 * KAPPA * np.tensordot(H2S_phys, Y, axes=([1], [0]))
    )

    # Term 6: -(3/2) kappa Y2S_{bc} (Y^b Y^{+c} Y^a + Y^a Y^{+c} Y^b)
    M6L = np.tensordot(Y2S_phys, YYc, axes=([0, 1], [0, 1]))
    M6R = np.tensordot(Y2S_phys, YcY, axes=([0, 1], [1, 0]))
    term6 = -1.5 * KAPPA * (_mm(M6L[None, :, :], Y) + _mm(Y, M6R[None, :, :]))

    # Term 7: -2 lam_{abcd} Y^b Y^{+c} Y^d + (1/2) Lam2S_{ab} Y^b
    # Compute M_ad[a, d, i, k] = sum_{b,c} lam_phys[a, d, b, c] YYc[b, c, i, k] via BLAS!
    M_ad = (
        lam_phys.transpose(0, 3, 1, 2).reshape(ns * ns, ns * ns)
        @ YYc.reshape(ns * ns, nf * nf)
    ).reshape(ns, ns, nf, nf)
    term7 = -2.0 * np.sum(_mm(M_ad, Y[None, :, :, :]), axis=1) + 0.5 * np.tensordot(Lam2S_phys, Y, axes=([1], [0]))

    # Term 8 (g^2 Y^3 terms):
    term8a = 3.0 * (_mm(C2F_mat[None, :, :], bYcb) + _mm(bYcb, C2F_mat[None, :, :]))
    ac_C2F = _mm(C2F_mat[None, :, :], Yc) + _mm(Yc, C2F_mat[None, :, :])
    term8b = 5.0 * np.sum(_mm(_mm(Y[:, None, :, :], ac_C2F[None, :, :, :]), Y[:, None, :, :]), axis=0)

    term8c = -1.75 * (
        _mm((C2F_mat @ Y2F_dag)[None, :, :], Y)
        + _mm(Y, (Y2F_mat @ C2F_mat)[None, :, :])
    )

    bC2Fb = np.sum(_mm(_mm(Y, C2F_mat[None, :, :]), Yc), axis=0)
    bcC2Fb = np.sum(_mm(_mm(Yc, C2F_mat[None, :, :]), Y), axis=0)
    term8d = -0.25 * (_mm(bC2Fb[None, :, :], Y) + _mm(Y, bcC2Fb[None, :, :]))

    term8e = np.zeros_like(Y)
    for k in range(3):
        tf_k = spec.tf_arr[k]       # (nA, nf, nf)
        tf_k_c = np.conj(tf_k)      # t^{A*}
        M_p1 = np.sum(_mm(_mm(Yc[:, None, :, :], tf_k_c[None, :, :, :]), Y[:, None, :, :]), axis=0)  # (nA, nf, nf)
        p1 = np.sum(_mm(_mm(tf_k_c[:, None, :, :], Y[None, :, :, :]), M_p1[:, None, :, :]), axis=0)
        M_p2 = np.sum(_mm(_mm(Y[:, None, :, :], tf_k[None, :, :, :]), Yc[:, None, :, :]), axis=0)    # (nA, nf, nf)
        p2 = np.sum(_mm(_mm(M_p2[:, None, :, :], Y[None, :, :, :]), tf_k[:, None, :, :]), axis=0)
        term8e += 6.0 * g2[k] * (p1 + p2)

    term8f = 10.0 * KAPPA * np.tensordot(Y2FS_phys, Y, axes=([1], [0]))

    # +6 [C2S_{bc} Y^b Y^{+a} Y^c - 2 C2S_{ac} Y^b Y^{+c} Y^b]
    CY = np.tensordot(C2S_phys, Y, axes=([1], [0]))  # sum_c C2S_{bc} Y^c
    term8g = 6.0 * (
        np.sum(_mm(YYc, CY[:, None, :, :]), axis=0)
        - 2.0 * np.tensordot(C2S_phys, bYcb, axes=([1], [0]))
    )

    M8hL = np.tensordot(C2S_phys, YYc, axes=([0, 1], [0, 1]))
    M8hR = np.tensordot(C2S_phys, YcY, axes=([0, 1], [1, 0]))
    term8h = 4.5 * (_mm(M8hL[None, :, :], Y) + _mm(Y, M8hR[None, :, :]))

    # Term 9 (g^4 Y terms, semi-simple rules Eqs. 112-114):
    C2F_sq = C2F_mat @ C2F_mat
    term9a = -1.5 * (_mm(C2F_sq[None, :, :], Y) + _mm(Y, C2F_sq[None, :, :]))
    C2F_ac_Y = _mm(C2F_mat[None, :, :], Y) + _mm(Y, C2F_mat[None, :, :])
    term9b = 6.0 * np.tensordot(C2S_phys, C2F_ac_Y, axes=([1], [0]))

    F_vp_mat = np.zeros((nf, nf), dtype=float)
    S_vp_mat = np.zeros((ns, ns), dtype=float)
    for k in range(3):
        fk = (-97.0 / 6.0) * spec.c2g[k] + (10.0 / 3.0) * KAPPA * spec.s2f[k] + (11.0 / 12.0) * spec.s2s[k]
        F_vp_mat += (g2[k] ** 2) * fk * spec.c2f[k]
        sk = (49.0 / 4.0) * spec.c2g[k] - 2.0 * KAPPA * spec.s2f[k] - 0.25 * spec.s2s[k]
        S_vp_mat += (g2[k] ** 2) * sk * spec.c2s[k]
    term9c = _mm(F_vp_mat[None, :, :], Y) + _mm(Y, F_vp_mat[None, :, :])

    C2S_sq = C2S_phys @ C2S_phys
    term9d = -10.5 * np.tensordot(C2S_sq, Y, axes=([1], [0])) + np.tensordot(S_vp_mat, Y, axes=([1], [0]))

    dY2l = (
        term1 + term2 + term3 + term4 + term5 + term6 + term7
        + term8a + term8b + term8c + term8d + term8e + term8f + term8g + term8h
        + term9a + term9b + term9c + term9d
    )

    # ---------------- 3. Extended quartic tensor (quartics + h_abc + 2 m^2_ab + 6 t_a) ----------------
    def _ext_leg_action(M: np.ndarray, T: np.ndarray) -> np.ndarray:
        """Apply matrix M[ne, ne] to each of the 4 external legs of symmetric T[ne,ne,ne,ne]."""
        return (
            np.tensordot(M, T, axes=([1], [0]))
            + np.tensordot(M, T, axes=([1], [1])).transpose(1, 0, 2, 3)
            + np.tensordot(M, T, axes=([1], [2])).transpose(1, 2, 0, 3)
            + np.tensordot(M, T, axes=([1], [3])).transpose(1, 2, 3, 0)
        )

    # 1-loop (Eqs. 38-43):
    L_p2 = lam_ext[:, :, :ns, :ns]  # (ne, ne, ns, ns)
    L_p2_mat = L_p2.reshape(ne * ne, ns * ns)
    raw_L2 = (L_p2_mat @ L_p2_mat.T).reshape(ne, ne, ne, ne)
    Lam2_4 = 0.125 * _symmetrize_4(raw_L2)

    YYc_ext = _mm(Y_ext[:, None, :, :], Y_ext_c[None, :, :, :])  # (ne, ne, nf, nf)
    raw_H4 = _tr_pair(YYc_ext, YYc_ext).real
    H_4 = 0.25 * _symmetrize_4(raw_H4)

    A_4 = np.zeros((ne, ne, ne, ne), dtype=float)
    for k in range(3):
        for l in range(3):
            A_4 += g2[k] * g2[l] * spec.A_kl[k][l]

    dlam1l = (
        Lam2_4
        - 8.0 * KAPPA * H_4
        + 2.0 * KAPPA * _ext_leg_action(Y2S_ext, lam_ext)
        - 3.0 * _ext_leg_action(C2S_ext, lam_ext)
        + 3.0 * A_4
    )

    # 2-loop (Eqs. 44-61, 111-124):
    t_L2 = 0.5 * _ext_leg_action(Lam2S_ext, lam_ext)

    L_p3_mat = lam_ext[:, :ns, :ns, :ns].reshape(ne * ns, ns * ns)
    T_cd_ef = (L_p3_mat @ L_p3_mat.T).reshape(ne, ns, ne, ns).transpose(0, 2, 1, 3)
    Lbar3 = 0.25 * _symmetrize_4((L_p2_mat @ T_cd_ef.reshape(ne * ne, ns * ns).T).reshape(ne, ne, ne, ne))

    LY_cd_ef = np.tensordot(L_p2, Y2S_phys, axes=([3], [1]))  # (ne, ne, ns, ns)
    Lbar2Y = 0.125 * _symmetrize_4((L_p2_mat @ LY_cd_ef.reshape(ne * ne, ns * ns).T).reshape(ne, ne, ne, ne))

    Yce = _mm(Y_ext[:, None, :, :], Yc[None, :, :, :])  # (ne, ns, nf, nf)
    Ycedf = 2.0 * _tr_pair(Yce, Yce).real.transpose(0, 2, 1, 3)  # (ne, ne, ns, ns)
    Hbar_lam = 0.125 * _symmetrize_4((L_p2_mat @ Ycedf.reshape(ne * ne, ns * ns).T).reshape(ne, ne, ne, ne))
    t_H2_leg = _ext_leg_action(3.0 * H2S_ext + 2.0 * Hbar2S_ext, lam_ext)

    YcY_ext = _mm(Y_ext_c[:, None, :, :], Y_ext[None, :, :, :])
    Y2F_YcY = _mm(Y2F_mat[None, None, :, :], YcY_ext)
    H_Y = _symmetrize_4(_tr_pair(Y2F_YcY, YcY_ext).real)

    Y_ea = _mm(Y[:, None, :, :], Y_ext_c[None, :, :, :])  # (ns, ne, nf, nf)
    # Q_ab[a, b] = sum_e Y_ea[e, a] @ Y_ea[e, b]; R_cd[c, d] = sum_e Y_ea[e, c] @ Yce[d, e]
    Q_ab = np.zeros((ne, ne, nf, nf), dtype=np.complex128)
    R_cd = np.zeros((ne, ne, nf, nf), dtype=np.complex128)
    for e in range(ns):
        Ye = Y_ea[e]          # (ne, nf, nf)
        Yce_e = Yce[:, e]     # (ne, nf, nf)
        Q_ab += _mm(Ye[:, None, :, :], Ye[None, :, :, :])
        R_cd += _mm(Ye[:, None, :, :], Yce_e[None, :, :, :])
    Hbar_Y = _symmetrize_4(_tr_pair(Q_ab, YYc_ext).real)
    H_3 = 0.5 * _symmetrize_4(_tr_pair(YYc_ext, R_cd).real)

    LS_cd_ef = np.tensordot(L_p2, C2S_phys, axes=([3], [1]))
    Lbar2S = 0.125 * _symmetrize_4((L_p2_mat @ LS_cd_ef.reshape(ne * ne, ns * ns).T).reshape(ne, ne, ne, ne))

    raw_L2g = np.zeros((ne, ne, ne, ne), dtype=float)
    for k in range(3):
        th_k_phys = spec.theta_ext[k][:, :ns, :ns]
        if np.any(th_k_phys):
            # L_th[A, a, b, g, h] = sum_{e,f} lam[a,b,e,f] th[A,e,g] th[A,f,h]
            # For each A: th^T @ lam[a,b] @ th
            nA = th_k_phys.shape[0]
            for A in range(nA):
                thA = th_k_phys[A]
                # tmp[a,b,g,f] = sum_e lam[a,b,e,f] thA[e,g] -> tensordot
                M_ab = np.matmul(np.matmul(thA.T[None, None, :, :], L_p2), thA[None, None, :, :])
                raw_L2g += g2[k] * (M_ab.reshape(ne * ne, ns * ns) @ L_p2_mat.T).real.reshape(ne, ne, ne, ne)
    Lam2g = 0.125 * _symmetrize_4(raw_L2g)

    H_S = _ext_leg_action(C2S_ext, H_4)

    ac_C2F_ext = _mm(C2F_mat[None, :, :], Y_ext) + _mm(Y_ext, C2F_mat[None, :, :])
    acY_Yc = _mm(ac_C2F_ext[:, None, :, :], Y_ext_c[None, :, :, :])
    H_F = _symmetrize_4(_tr_pair(acY_Yc, YYc_ext).real)

    t_Y2FS_leg = 10.0 * KAPPA * _ext_leg_action(Y2FS_ext, lam_ext)

    Q_vp_ext = np.zeros((ne, ne), dtype=float)
    for k in range(3):
        qk = (35.0 / 3.0) * spec.c2g[k] - (10.0 / 3.0) * KAPPA * spec.s2f[k] - (11.0 / 12.0) * spec.s2s[k]
        Q_vp_ext += (g2[k] ** 2) * qk * spec.c2s_ext[k]
    t_g4_vp = _ext_leg_action(Q_vp_ext, lam_ext)
    t_g4_SS = _ext_leg_action(C2S_ext @ C2S_ext, lam_ext)

    raw_Alam = np.zeros((ne, ne, ne, ne), dtype=float)
    raw_Abar_lam = np.zeros((ne, ne, ne, ne), dtype=float)
    raw_BY = np.zeros((ne, ne, ne, ne), dtype=float)
    raw_BbarY = np.zeros((ne, ne, ne, ne), dtype=float)
    for k in range(3):
        tf_k = spec.tf_arr[k]
        tf_k_c = np.conj(tf_k)
        for l in range(3):
            g2kl = g2[k] * g2[l]
            ac = spec.anticomm_kl[k][l]  # (nAk, nAl, ne, ne)
            if not np.any(ac):
                continue
            nAB = ac.shape[0] * ac.shape[1]
            ac_flat = ac.reshape(nAB, ne * ne)
            ac_phys_flat = ac[:, :, :ns, :ns].reshape(nAB, ns * ns)
            # Eq. (56): (L_p2 @ ac_phys^T) @ ac
            L_ac = L_p2_mat @ ac_phys_flat.T  # (ne*ne, nAB)
            raw_Alam += g2kl * (L_ac @ ac_flat).reshape(ne, ne, ne, ne)
            # Eq. (57): sum_{AB,e,f} lam[a,b,e,f] ac[AB,c,e] ac[AB,d,f]
            ac_ce = ac[:, :, :, :ns].reshape(nAB, ne, ns)
            for idx_ab in range(nAB):
                Amat = ac_ce[idx_ab]  # (ne, ns)
                # M[a,b,c,d] = sum_{e,f} Amat[c,e] lam[a,b,e,f] Amat[d,f]
                M_ab = np.matmul(np.matmul(Amat[None, None, :, :], L_p2), Amat.T[None, None, :, :])
                raw_Abar_lam += g2kl * M_ab

            # Eq. (58) & (116):
            tf_l = spec.tf_arr[l]
            tf_l_c = np.conj(tf_l)
            tkl_c = _mm(tf_k_c[:, None, :, :], tf_l_c[None, :, :, :]).reshape(nAB, nf, nf)
            tkl = _mm(tf_k[:, None, :, :], tf_l[None, :, :, :]).reshape(nAB, nf, nf)
            tr1 = _tr_pair(tkl_c, YYc_ext).real  # (nAB, ne, ne)
            tkl_Yc = _mm(tkl[:, None, :, :], Y_ext_c[None, :, :, :])  # (nAB, ne, nf, nf)
            # tr2[AB, c, d] = Tr(Y_ext[c] @ tkl_Yc[AB, d]) = Tr(tkl_Yc[AB, d] @ Y_ext[c])
            tr2 = _tr_pair(tkl_Yc, Y_ext).real.transpose(0, 2, 1)
            tr_BY = (tr1.reshape(nAB, ne * ne) + tr2.reshape(nAB, ne * ne))
            raw_BY += g2kl * (ac_flat.T @ tr_BY).reshape(ne, ne, ne, ne)

            # Eq. (59): Bbar^Y
            tA_Yc = _mm(tf_k_c[:, None, :, :], Y_ext[None, :, :, :])    # (nAk, ne, nf, nf)
            tB_Ydc = _mm(tf_l[:, None, :, :], Y_ext_c[None, :, :, :])   # (nAl, ne, nf, nf)
            # tr_BbarY[A, B, c, d] = Tr(tA_Yc[A, c] @ tB_Ydc[B, d])
            tr_Bbar = _tr_pair(tA_Yc, tB_Ydc).real  # (nAk, ne, nAl, ne)
            tr_Bbar = tr_Bbar.transpose(0, 2, 1, 3).reshape(nAB, ne * ne)
            raw_BbarY += g2kl * (ac_flat.T @ tr_Bbar).reshape(ne, ne, ne, ne)

    A_lam = 0.25 * _symmetrize_4(raw_Alam)
    Abar_lam = 0.25 * _symmetrize_4(raw_Abar_lam)
    B_Y = 0.25 * _symmetrize_4(raw_BY)
    Bbar_Y = 0.25 * _symmetrize_4(raw_BbarY)

    # (f) +g^6 terms (Eqs. 44, 121-124):
    t_g6_vp = np.zeros((ne, ne, ne, ne), dtype=float)
    for k in range(3):
        ck = (161.0 / 6.0) * spec.c2g[k] - (32.0 / 3.0) * KAPPA * spec.s2f[k] - (7.0 / 3.0) * spec.s2s[k]
        for l in range(3):
            t_g6_vp += (g2[k] ** 2) * g2[l] * ck * spec.A_kl[k][l]
    A_S = _ext_leg_action(C2S_ext, A_4)
    A_g_tot = sum((g2[k] ** 3) * spec.A_g[k] for k in range(3))

    dlam2l = (
        t_L2
        - Lbar3
        - 4.0 * KAPPA * Lbar2Y
        + KAPPA * (8.0 * Hbar_lam - t_H2_leg)
        + 4.0 * KAPPA * (H_Y + 2.0 * Hbar_Y + 2.0 * H_3)
        + (2.0 * Lbar2S - 6.0 * Lam2g + 4.0 * KAPPA * (H_S - H_F) + t_Y2FS_leg)
        - (t_g4_vp - 1.5 * t_g4_SS - 2.5 * A_lam - 0.5 * Abar_lam + 4.0 * KAPPA * (B_Y - 10.0 * Bbar_Y))
        + (t_g6_vp - 7.5 * A_S + 27.0 * A_g_tot)
    )

    return {
        "dg1l": dg1l, "dg2l": dg2l,
        "dY1l": dY1l, "dY2l": dY2l,
        "dlam1l": dlam1l, "dlam2l": dlam2l,
    }


# ---------------------------------------------------------------------------
# Builders for U(1)_Y x SU(2)_L x SU(3)_C representation blocks
# ---------------------------------------------------------------------------
def _complex_to_real_generators(T_list: list[np.ndarray]) -> list[np.ndarray]:
    """Convert complex Hermitian generators T^A on C^d to pure-imag antisym theta^A on R^{2d}.

    Real ordering: [Re z_0, ..., Re z_{d-1}, Im z_0, ..., Im z_{d-1}].
    If D z = (d - i g T^A V^A) z, then D phi = (d - i g theta^A V^A) phi with
    theta^A = i * [[Im T^A, Re T^A], [-Re T^A, Im T^A]].
    """
    out = []
    for T in T_list:
        R = T.real
        I = T.imag
        M = np.block([[I, R], [-R, I]])
        out.append(1j * M)
    return out


def su2_doublet_generators() -> list[np.ndarray]:
    s1 = np.array([[0, 1], [1, 0]], dtype=np.complex128) / 2.0
    s2 = np.array([[0, -1j], [1j, 0]], dtype=np.complex128) / 2.0
    s3 = np.array([[1, 0], [0, -1]], dtype=np.complex128) / 2.0
    return [s1, s2, s3]


def su3_triplet_generators() -> list[np.ndarray]:
    lam = [
        np.array([[0, 1, 0], [1, 0, 0], [0, 0, 0]], dtype=np.complex128),
        np.array([[0, -1j, 0], [1j, 0, 0], [0, 0, 0]], dtype=np.complex128),
        np.array([[1, 0, 0], [0, -1, 0], [0, 0, 0]], dtype=np.complex128),
        np.array([[0, 0, 1], [0, 0, 0], [1, 0, 0]], dtype=np.complex128),
        np.array([[0, 0, -1j], [0, 0, 0], [1j, 0, 0]], dtype=np.complex128),
        np.array([[0, 0, 0], [0, 0, 1], [0, 1, 0]], dtype=np.complex128),
        np.array([[0, 0, 0], [0, 0, -1j], [0, 1j, 0]], dtype=np.complex128),
        np.array([[1, 0, 0], [0, 1, 0], [0, 0, -2]], dtype=np.complex128) / math.sqrt(3.0),
    ]
    return [0.5 * m for m in lam]


def su3_antitriplet_generators() -> list[np.ndarray]:
    return [-np.conj(m) for m in su3_triplet_generators()]


def block_diag(mats: list[np.ndarray]) -> np.ndarray:
    tot = sum(m.shape[0] for m in mats)
    out = np.zeros((tot, tot), dtype=np.complex128)
    off = 0
    for m in mats:
        d = m.shape[0]
        out[off:off + d, off:off + d] = m
        off += d
    return out
