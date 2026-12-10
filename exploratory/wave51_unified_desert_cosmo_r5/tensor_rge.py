"""Complete consistent 2-loop coupled tensor RGE engine for C1a-N1 (Wave 51 Track 11, R5).

Implements ALL 8 sectors at complete 2-loop order (Machacek-Vaughn / Luo-Wang-Xiao
hep-ph/0211440v3) with ZERO mixed-order shortcuts and explicit rank-2 VL quark texture:
  1. gauge               (g1, g2, g3)
  2. SM_Yukawas          (yt, yb=d11, ytau)
  3. PQ_Yukawa           (yPQ, yPQd)
  4. rank2_VL_Yukawas    (yQ1 -> t_R, yQ2 -> c_R, d12=yD1 -> q_L3, yD2 -> q_L1, d21, d22)
  5. Phi_Yukawas         (yu1, yu2, yn1, yn2; complex-capable for CP phase delta)
  6. H_S_PQ_quartics     (lH, lHS, lS, lPQ, lHPQ, lSPQ; incl. -12 |yPQ yD1|^2/(16 pi^2))
  7. Phi_quartics        (lP1, lP2, H/S/PQ-Phi portals, and full Phi1-Phi2 mixing)
  8. odd_relevant        (mu3, muHS, muSPQ, muSP1, muSP2, muSP12, mH2..m12, tS)

Symmetry protection: U(1)_flav charges q(Phi1)=q(Phi2)=+10, q(qL2)=+3, q(uc2)=-13, q(lL2)=+3,
q(nuc2)=-13, q(Q2L)=+13, q(qL1)=+7, q(D2Rc)=-7, all 3rd-gen/Q1/D1/H/S/P neutral -> exact
rank-2 Q/D decay (zero Q_perp, zero D_perp), exact Phi_{1,2} -> t_R = 0, and exact 32-quartic
RG closure to all loop orders.
"""
from __future__ import annotations

from functools import lru_cache
import hashlib
from itertools import permutations
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import qr

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
if str(HERE / "reference") not in sys.path:
    sys.path.insert(0, str(HERE / "reference"))

import group_theory as gt
import mv_oracle as mvo

PI = math.pi
L16 = 16.0 * PI * PI
L16_2 = L16 * L16
FOURPI = 4.0 * PI
KAPPA = 0.5
G1_NORM = math.sqrt(3.0 / 5.0)

MZ = 91.1876
MP = 2.43536e18
TOP, TOP_SIG = 172.57, 0.29
HIGGS, HIGGS_SIG = 125.20, 0.11
ALPHAS, ALPHAS_SIG = 0.1180, 0.0009
AE_INV = 127.95
SIN2 = 0.23122
BASE_W = 292

# Complete 69-component symmetry-closed state vector (explicit rank-2 VL quark texture)
GAUGE_NAMES = ("g1", "g2", "g3")
YUK_NAMES = (
    "yt", "yQ1", "yQ2",
    "d11", "d12", "d21", "d22", "yD2",
    "ytau",
    "yPQ", "yPQd",
    "yu1_r", "yu1_i", "yu2_r", "yu2_i",
    "yn1_r", "yn1_i", "yn2_r", "yn2_i",
)
QUART_NAMES = (
    "lH", "lHS", "lS", "lPQ", "lHPQ", "lSPQ",
    "lP1", "lHP1_3", "lHP1_4", "lSP1", "lPQP1",
    "lP2", "lHP2_3", "lHP2_4", "lSP2", "lPQP2",
    "lP12_3", "lP12_4", "lP12_5r", "lP12_5i",
    "lP12_6r", "lP12_6i", "lP12_7r", "lP12_7i",
    "lHP12_3r", "lHP12_3i", "lHP12_4r", "lHP12_4i",
    "lSP12_r", "lSP12_i", "lPQP12_r", "lPQP12_i",
)
TRIL_NAMES = ("mu3", "muHS", "muSPQ", "muSP1", "muSP2", "muSP12_r", "muSP12_i")
MASS_NAMES = ("mH2", "mS2", "mP2", "mP12", "mP22", "m12_r", "m12_i")
TAD_NAMES = ("tS",)

SCALAR_OP_NAMES = QUART_NAMES + TRIL_NAMES + MASS_NAMES + TAD_NAMES
NAMES = GAUGE_NAMES + YUK_NAMES + SCALAR_OP_NAMES
IX = {name: i for i, name in enumerate(NAMES)}
NSTATE = len(NAMES)
N_DIM4 = len(GAUGE_NAMES) + len(YUK_NAMES) + len(QUART_NAMES)  # 54

REQUIRED_BETA_ORDERS = {
    "gauge": 2,
    "SM_Yukawas": 2,
    "PQ_Yukawa": 2,
    "rank2_VL_Yukawas": 2,
    "Phi_Yukawas": 2,
    "H_S_PQ_quartics": 2,
    "Phi_quartics": 2,
    "odd_relevant": 2,
}

# Scalar layout in the full UV model:
#   H: 0..3, S: 4, P: 5..6, Phi1: 7..10, Phi2: 11..14, dummy: 15
_SCALAR_BLOCKS = (
    ("H", 4),
    ("S", 1),
    ("P", 2),
    ("Phi1", 4),
    ("Phi2", 4),
)


def _qprod(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    """Fourth partial derivative of (1/2 x^T A x)(1/2 x^T B x)."""
    return (
        np.einsum("ab,cd->abcd", A, B) + np.einsum("cd,ab->abcd", A, B)
        + np.einsum("ac,bd->abcd", A, B) + np.einsum("bd,ac->abcd", A, B)
        + np.einsum("ad,bc->abcd", A, B) + np.einsum("bc,ad->abcd", A, B)
    )


def _mat_norm2(ne: int, sl: slice) -> np.ndarray:
    M = np.zeros((ne, ne), dtype=float)
    M[sl, sl] = np.eye(sl.stop - sl.start)
    return M


def _mat_re_dot(ne: int, s1: slice, s2: slice) -> np.ndarray:
    M = np.zeros((ne, ne), dtype=float)
    a0, b0 = s1.start, s2.start
    for k in range(4):
        M[a0 + k, b0 + k] = M[b0 + k, a0 + k] = 0.5
    return M


def _mat_im_dot(ne: int, s1: slice, s2: slice) -> np.ndarray:
    M = np.zeros((ne, ne), dtype=float)
    a0, b0 = s1.start, s2.start
    for i, j, s in ((0, 2, 1), (2, 0, -1), (1, 3, 1), (3, 1, -1)):
        M[a0 + i, b0 + j] = M[b0 + j, a0 + i] = 0.5 * s
    return M


# ---------------------------------------------------------------------------
# Color-factored exact fermion block helper (exact identity with nf=42)
# ---------------------------------------------------------------------------
class _FermionBlock:
    """One color-identical fermion block with color multiplicity nc and SU(3) Casimir c2_3."""

    def __init__(
        self,
        name: str,
        nc: int,
        c2_3: float,
        nf_b: int,
        y_diag: list[float],
        su2_doublet_starts: list[int],
        active_scalars: list[int],
        yuk_specs: list[tuple[str, str, int, int, int, bool]],
    ):
        self.name = name
        self.nc = int(nc)
        self.c2_3 = float(c2_3)
        self.nf = int(nf_b)
        self.active_scalars = list(active_scalars)
        self.ns_b = len(active_scalars)
        self.sc_to_local = {a: idx for idx, a in enumerate(active_scalars)}

        # Build U(1)_Y (k=0) and SU(2)_L (k=1) generators on this block
        t1 = G1_NORM * np.diag(y_diag).astype(np.complex128)
        T2 = mvo.su2_doublet_generators()
        t2_list = []
        for A in range(3):
            M = np.zeros((nf_b, nf_b), dtype=np.complex128)
            for st in su2_doublet_starts:
                M[st:st + 2, st:st + 2] = T2[A]
            t2_list.append(M)
        self.tf = [
            np.array([t1], dtype=np.complex128),          # (1, nf_b, nf_b)
            np.array(t2_list, dtype=np.complex128),       # (3, nf_b, nf_b)
        ]
        self.tf_c = [np.conj(arr) for arr in self.tf]
        # Diagonal Casimir matrices for k = 0, 1, 2
        self.c2f = [
            np.einsum("Aij,Ajk->ik", self.tf[0], self.tf[0]).real,
            np.einsum("Aij,Ajk->ik", self.tf[1], self.tf[1]).real,
            self.c2_3 * np.eye(nf_b, dtype=float),
        ]

        # Precompute Yukawa basis tensors on local scalar indices (ns_b, nf_b, nf_b)
        s2 = 1.0 / math.sqrt(2.0)
        self.yuk_names: list[str] = []
        self.yuk_ix: list[int] = []
        self.yuk_basis: list[np.ndarray] = []
        self.yuk_probes: list[tuple[int, int, int, complex]] = []  # (loc_a, j, k, scale)

        for yname, kind, f1, f2, sc_global, is_imag in yuk_specs:
            Yb = np.zeros((self.ns_b, nf_b, nf_b), dtype=np.complex128)
            fac = 1j if is_imag else 1.0
            if kind == "up":
                # (uL H^0 - dL H^+) u^c
                a0, a1, a2, a3 = (self.sc_to_local[sc_global + m] for m in range(4))
                uL, dL = f1, f1 + 1
                for a, v in ((a1, fac * s2), (a3, fac * 1j * s2)):
                    Yb[a, uL, f2] += v
                    Yb[a, f2, uL] += v
                for a, v in ((a0, -fac * s2), (a2, -fac * 1j * s2)):
                    Yb[a, dL, f2] += v
                    Yb[a, f2, dL] += v
                probe = (a1, uL, f2, math.sqrt(2.0) * (-1j if is_imag else 1.0))
            elif kind == "dn":
                # (uL H^{+*} + dL H^{0*}) d^c
                a0, a1, a2, a3 = (self.sc_to_local[sc_global + m] for m in range(4))
                uL, dL = f1, f1 + 1
                for a, v in ((a0, fac * s2), (a2, -fac * 1j * s2)):
                    Yb[a, uL, f2] += v
                    Yb[a, f2, uL] += v
                for a, v in ((a1, fac * s2), (a3, -fac * 1j * s2)):
                    Yb[a, dL, f2] += v
                    Yb[a, f2, dL] += v
                probe = (a1, dL, f2, math.sqrt(2.0) * (-1j if is_imag else 1.0))
            elif kind == "pq":
                # P^* D1L D_Rc with P^* = (p_re - i p_im)/sqrt(2)
                ap0, ap1 = self.sc_to_local[sc_global], self.sc_to_local[sc_global + 1]
                for a, v in ((ap0, fac * s2), (ap1, -fac * 1j * s2)):
                    Yb[a, f1, f2] += v
                    Yb[a, f2, f1] += v
                probe = (ap0, f1, f2, math.sqrt(2.0) * (-1j if is_imag else 1.0))
            else:
                raise ValueError(kind)
            self.yuk_names.append(yname)
            self.yuk_ix.append(IX[yname])
            self.yuk_basis.append(Yb)
            self.yuk_probes.append(probe)

        if self.yuk_basis:
            self.yuk_basis_arr = np.stack(self.yuk_basis, axis=0)  # (ny, ns_b, nf_b, nf_b)
        else:
            self.yuk_basis_arr = np.zeros((0, self.ns_b, nf_b, nf_b), dtype=np.complex128)


# ---------------------------------------------------------------------------
# Phase-specific fast exact 2-loop Luo-Wang-Xiao engine
# ---------------------------------------------------------------------------
class PhaseEngine:
    """Exact 2-loop Luo-Wang-Xiao engine compiled for one active threshold phase."""

    def __init__(self, key: tuple[bool, int, int, bool, bool, bool], include_relevant: bool = True):
        """key = (has_S, nD, nQ, has_PQ, has_Phi1, has_Phi2)."""
        self.key = key
        self.has_S, self.nD, self.nQ, self.has_PQ, self.has_Phi1, self.has_Phi2 = key
        self.include_relevant = include_relevant

        # 1. Exact group-theory invariants from reference/group_theory.py
        content = gt.sm_content()
        if self.nQ:
            content["weyl"].append(("VLQ", 2 * self.nQ))
        if self.nD:
            content["weyl"].append(("VLD", 2 * self.nD))
        nphi = int(self.has_Phi1) + int(self.has_Phi2)
        if nphi:
            content["cscalar"].append(("Phi", nphi))
        nrs = int(self.has_S) + (2 if self.has_PQ else 0)
        if nrs:
            content["rscalar"].append(("singlet", nrs))
        b1_fr, b2_fr = gt.beta_coefficients(content)
        sf_fr, ss_fr = gt.extra_dynkin_sums(content)
        self.b1 = tuple(float(v) for v in b1_fr)
        self.b2 = [[float(v) for v in row] for row in b2_fr]
        self.s2f = tuple(float(v) for v in sf_fr)
        self.s2s = tuple(float(v) for v in ss_fr)
        self.c2g = (0.0, 2.0, 3.0)
        self.dg = (1, 3, 8)

        # 2. Active physical scalars and compact local indexing
        self.sc_slices: dict[str, slice] = {}
        off = 0
        for name, dim in _SCALAR_BLOCKS:
            active = (
                name == "H"
                or (name == "S" and self.has_S)
                or (name == "P" and self.has_PQ)
                or (name == "Phi1" and self.has_Phi1)
                or (name == "Phi2" and self.has_Phi2)
            )
            if active:
                self.sc_slices[name] = slice(off, off + dim)
                off += dim
        self.ns = off
        self.ne = off + (1 if include_relevant else 0)
        if include_relevant:
            self.sc_slices["dummy"] = slice(off, off + 1)

        # 3. Scalar gauge generators theta^A (k=0 U1, k=1 SU2; k=2 SU3 is 0 on all scalars)
        th1_D = mvo._complex_to_real_generators([G1_NORM * 0.5 * np.eye(2, dtype=np.complex128)])
        th2_D = mvo._complex_to_real_generators(mvo.su2_doublet_generators())
        self.theta_ext = []
        for k, th_D in ((0, th1_D), (1, th2_D)):
            nA = len(th_D)
            arr = np.zeros((nA, self.ne, self.ne), dtype=np.complex128)
            for A in range(nA):
                for sname in ("H", "Phi1", "Phi2"):
                    if sname in self.sc_slices:
                        sl = self.sc_slices[sname]
                        arr[A, sl, sl] = th_D[A]
            self.theta_ext.append(arr)
        self.theta_ext.append(np.zeros((8, self.ne, self.ne), dtype=np.complex128))

        self.c2s_ext = [np.einsum("Aac,Acb->ab", self.theta_ext[k], self.theta_ext[k]).real for k in range(3)]
        self.c2s_phys = [m[:self.ns, :self.ns].copy() for m in self.c2s_ext]
        # {theta^A_k, theta^B_l} on extended scalars (only k, l in {0, 1} nonzero!)
        self.anticomm_kl = [[None] * 2 for _ in range(2)]
        for k in range(2):
            th_k = self.theta_ext[k]
            for l in range(2):
                th_l = self.theta_ext[l]
                ac = (np.einsum("Aae,Beb->ABab", th_k, th_l) + np.einsum("Bae,Aeb->ABab", th_l, th_k)).real
                self.anticomm_kl[k][l] = ac

        # 4. Build active scalar operator basis (quartics + optionally relevant operators)
        self._build_scalar_basis()

        # 5. Precompute exact gauge-only 4-tensors projected onto active scalar basis!
        self._precompute_gauge_scalar_projections()

        # 6. Build active color-factored fermion blocks
        self._build_fermion_blocks()

        # 7. Active coupling masks for diagnostics
        self.active_yuk_ix = [ix for blk in self.blocks for ix in blk.yuk_ix]
        self.active_quart_ix = [ix for name, ix in zip(self.sc_op_names, self.sc_op_ix) if name in QUART_NAMES]

    def _build_scalar_basis(self) -> None:
        ne = self.ne
        sl = self.sc_slices
        AH = _mat_norm2(ne, sl["H"])
        AS = _mat_norm2(ne, sl["S"]) if self.has_S else None
        AP = _mat_norm2(ne, sl["P"]) if self.has_PQ else None
        A1 = _mat_norm2(ne, sl["Phi1"]) if self.has_Phi1 else None
        A2 = _mat_norm2(ne, sl["Phi2"]) if self.has_Phi2 else None
        AD = _mat_norm2(ne, sl["dummy"]) if self.include_relevant else None
        R_H1 = _mat_re_dot(ne, sl["H"], sl["Phi1"]) if self.has_Phi1 else None
        I_H1 = _mat_im_dot(ne, sl["H"], sl["Phi1"]) if self.has_Phi1 else None
        R_H2 = _mat_re_dot(ne, sl["H"], sl["Phi2"]) if self.has_Phi2 else None
        I_H2 = _mat_im_dot(ne, sl["H"], sl["Phi2"]) if self.has_Phi2 else None
        R_12 = _mat_re_dot(ne, sl["Phi1"], sl["Phi2"]) if (self.has_Phi1 and self.has_Phi2) else None
        I_12 = _mat_im_dot(ne, sl["Phi1"], sl["Phi2"]) if (self.has_Phi1 and self.has_Phi2) else None
        A_SD = None
        if self.has_S and self.include_relevant:
            A_SD = np.zeros((ne, ne), dtype=float)
            s_idx = sl["S"].start
            d_idx = sl["dummy"].start
            A_SD[s_idx, d_idx] = A_SD[d_idx, s_idx] = 1.0

        # IMPORTANT CONVENTION MATCH WITH W50 / inflation2f.py:
        #   V = lH |H|^4 + (1/2) lHS |H|^2 S^2 + (1/4) lS S^4
        #       + lPQ |P|^4 + lHPQ |H|^2 |P|^2 + (1/2) lSPQ S^2 |P|^2
        #       + lP1 |Phi1|^4 + lHP1_3 |H|^2 |Phi1|^2 + lHP1_4 |H^dag Phi1|^2
        #       + (1/2) lSP1 S^2 |Phi1|^2 + lPQP1 |P|^2 |Phi1|^2 + ...
        #       + (1/6) mu3 S^3 + muHS S |H|^2 + muSPQ S |P|^2 + muSP1 S |Phi1|^2 + ...
        #       + mH2 |H|^2 + (1/2) mS2 S^2 + mP2 |P|^2 + mP12 |Phi1|^2 + ... + tS S
        ops: dict[str, np.ndarray] = {"lH": _qprod(AH, AH)}
        if self.has_S:
            ops["lHS"] = _qprod(AH, AS)
            ops["lS"] = _qprod(AS, AS)
        if self.has_PQ:
            ops["lPQ"] = _qprod(AP, AP)
            ops["lHPQ"] = _qprod(AH, AP)
            if self.has_S:
                ops["lSPQ"] = _qprod(AS, AP)
        if self.has_Phi1:
            ops["lP1"] = _qprod(A1, A1)
            ops["lHP1_3"] = _qprod(AH, A1)
            ops["lHP1_4"] = _qprod(R_H1, R_H1) + _qprod(I_H1, I_H1)
            if self.has_S:
                ops["lSP1"] = _qprod(AS, A1)
            if self.has_PQ:
                ops["lPQP1"] = _qprod(AP, A1)
        if self.has_Phi2:
            ops["lP2"] = _qprod(A2, A2)
            ops["lHP2_3"] = _qprod(AH, A2)
            ops["lHP2_4"] = _qprod(R_H2, R_H2) + _qprod(I_H2, I_H2)
            if self.has_S:
                ops["lSP2"] = _qprod(AS, A2)
            if self.has_PQ:
                ops["lPQP2"] = _qprod(AP, A2)
        if self.has_Phi1 and self.has_Phi2:
            ops["lP12_3"] = _qprod(A1, A2)
            ops["lP12_4"] = _qprod(R_12, R_12) + _qprod(I_12, I_12)
            ops["lP12_5r"] = _qprod(R_12, R_12) - _qprod(I_12, I_12)
            ops["lP12_5i"] = 2.0 * _qprod(R_12, I_12)
            ops["lP12_6r"] = 2.0 * _qprod(A1, R_12)
            ops["lP12_6i"] = 2.0 * _qprod(A1, I_12)
            ops["lP12_7r"] = 2.0 * _qprod(A2, R_12)
            ops["lP12_7i"] = 2.0 * _qprod(A2, I_12)
            ops["lHP12_3r"] = 2.0 * _qprod(AH, R_12)
            ops["lHP12_3i"] = 2.0 * _qprod(AH, I_12)
            ops["lHP12_4r"] = 2.0 * (_qprod(R_H1, R_H2) + _qprod(I_H1, I_H2))
            ops["lHP12_4i"] = 2.0 * (_qprod(R_H1, I_H2) - _qprod(I_H1, R_H2))
            if self.has_S:
                ops["lSP12_r"] = 2.0 * _qprod(AS, R_12)
                ops["lSP12_i"] = 2.0 * _qprod(AS, I_12)
            if self.has_PQ:
                ops["lPQP12_r"] = 2.0 * _qprod(AP, R_12)
                ops["lPQP12_i"] = 2.0 * _qprod(AP, I_12)

        if self.include_relevant:
            if self.has_S:
                ops["mu3"] = (1.0 / 3.0) * _qprod(AS, A_SD)
                ops["muHS"] = _qprod(AH, A_SD)
                if self.has_PQ:
                    ops["muSPQ"] = _qprod(AP, A_SD)
                if self.has_Phi1:
                    ops["muSP1"] = _qprod(A1, A_SD)
                if self.has_Phi2:
                    ops["muSP2"] = _qprod(A2, A_SD)
                if self.has_Phi1 and self.has_Phi2:
                    ops["muSP12_r"] = 2.0 * _qprod(R_12, A_SD)
                    ops["muSP12_i"] = 2.0 * _qprod(I_12, A_SD)
            ops["mH2"] = 2.0 * _qprod(AH, AD)
            if self.has_S:
                ops["mS2"] = 2.0 * _qprod(AS, AD)
            if self.has_PQ:
                ops["mP2"] = 2.0 * _qprod(AP, AD)
            if self.has_Phi1:
                ops["mP12"] = 2.0 * _qprod(A1, AD)
            if self.has_Phi2:
                ops["mP22"] = 2.0 * _qprod(A2, AD)
            if self.has_Phi1 and self.has_Phi2:
                ops["m12_r"] = 4.0 * _qprod(R_12, AD)
                ops["m12_i"] = 4.0 * _qprod(I_12, AD)
            if self.has_S:
                ops["tS"] = 2.0 * _qprod(A_SD, AD)

        self.sc_op_names = list(ops.keys())
        self.sc_op_ix = [IX[k] for k in self.sc_op_names]
        self.n_sc_ops = len(self.sc_op_names)
        self.basis_S_arr = np.stack([ops[k] for k in self.sc_op_names], axis=0)  # (n_ops, ne, ne, ne, ne)
        self.basis_S_flat = self.basis_S_arr.reshape(self.n_sc_ops, ne ** 4)

        # Pivoted QR over sorted 4-tuples (a <= b <= c <= d) -> minimal probe tuples + orbit projection
        nz_tuples = []
        for a in range(ne):
            for b in range(a, ne):
                for c in range(b, ne):
                    for d in range(c, ne):
                        if np.any(np.abs(self.basis_S_arr[:, a, b, c, d]) > 1e-12):
                            nz_tuples.append((a, b, c, d))
        M_nz = np.array([[ops[k][t] for k in self.sc_op_names] for t in nz_tuples], dtype=float)
        _, _, piv = qr(M_nz.T, pivoting=True)
        sel_idx = piv[:self.n_sc_ops]
        self.probe_tuples = [nz_tuples[i] for i in sel_idx]
        M_sel = M_nz[sel_idx]
        M_inv = np.linalg.inv(M_sel)  # (n_ops, n_ops)
        self.probe_inv = M_inv

        # Unique unsorted 4-tuples in the 24-permutation orbits of probe_tuples
        orbit_list = []
        orbit_map: dict[tuple[int, int, int, int], int] = {}
        # S_mat[p_idx, o_idx] = multiplicity of orbit_list[o_idx] in 24 perms of probe_tuples[p_idx]
        S_mat = np.zeros((self.n_sc_ops, 24 * self.n_sc_ops), dtype=float)
        for p_idx, tup in enumerate(self.probe_tuples):
            for perm in permutations(tup):
                o_idx = orbit_map.get(perm)
                if o_idx is None:
                    o_idx = len(orbit_list)
                    orbit_map[perm] = o_idx
                    orbit_list.append(perm)
                S_mat[p_idx, o_idx] += 1.0
        n_orb = len(orbit_list)
        S_mat = S_mat[:, :n_orb]
        self.n_orb = n_orb
        # P_sym maps a raw (unsymmetrized) 4-tensor evaluated at orbit_list to exact coupling betas
        # corresponding to _symmetrize_4(raw) = sum_{24 perms} raw!
        self.P_sym = M_inv @ S_mat  # (n_ops, n_orb)
        # P_direct maps an ALREADY-symmetric 4-tensor evaluated at probe_tuples directly to couplings
        self.ia_p = np.array([t[0] for t in self.probe_tuples], dtype=np.intp)
        self.ib_p = np.array([t[1] for t in self.probe_tuples], dtype=np.intp)
        self.ic_p = np.array([t[2] for t in self.probe_tuples], dtype=np.intp)
        self.id_p = np.array([t[3] for t in self.probe_tuples], dtype=np.intp)

        self.ia_o = np.array([t[0] for t in orbit_list], dtype=np.intp)
        self.ib_o = np.array([t[1] for t in orbit_list], dtype=np.intp)
        self.ic_o = np.array([t[2] for t in orbit_list], dtype=np.intp)
        self.id_o = np.array([t[3] for t in orbit_list], dtype=np.intp)
        # Pair-flattened indices (a*ne + b) and (c*ne + d) on orbit_list for instant BLAS contractions
        self.pab_o = self.ia_o * ne + self.ib_o
        self.pcd_o = self.ic_o * ne + self.id_o

        # Precompute unique (a,b) pairs appearing in orbit_list to avoid redundant pair rows!
        self.uniq_ab = np.unique(np.concatenate([self.pab_o, self.pcd_o]))
        ab_to_u = {int(v): i for i, v in enumerate(self.uniq_ab)}
        self.u_ab_o = np.array([ab_to_u[int(v)] for v in self.pab_o], dtype=np.intp)
        self.u_cd_o = np.array([ab_to_u[int(v)] for v in self.pcd_o], dtype=np.intp)
        self.u_a = self.uniq_ab // ne
        self.u_b = self.uniq_ab % ne

        # External-leg action map: for any symmetric (ne, ne) matrix M and symmetric lam,
        # _ext_leg_action(M, lam) evaluated at probe_tuples is just 4 small inner products!
        # Even better: precompute sparse nonzeros of lam_ext = sum_p c_p B_p for fast reconstruction.
        self.nz_flat_idx = np.flatnonzero(np.any(np.abs(self.basis_S_flat) > 1e-15, axis=0))
        self.basis_S_nz = self.basis_S_flat[:, self.nz_flat_idx].T.copy()  # (n_nz, n_ops)

    def _precompute_gauge_scalar_projections(self) -> None:
        # Project A_kl, A_g, and A_S_kl onto the n_ops scalar basis ONCE at init!
        f2 = np.zeros((3, 3, 3), dtype=float)
        for a, b, c, sgn in ((0, 1, 2, 1), (1, 2, 0, 1), (2, 0, 1, 1),
                             (0, 2, 1, -1), (2, 1, 0, -1), (1, 0, 2, -1)):
            f2[a, b, c] = float(sgn)
        ff2 = np.einsum("ACE,BDE->ABCD", f2, f2)

        self.A_kl_vec = [[None] * 2 for _ in range(2)]
        self.A_S_klm_vec = [[[None] * 2 for _ in range(2)] for _ in range(2)]
        for k in range(2):
            for l in range(2):
                ac = self.anticomm_kl[k][l]  # (nAk, nAl, ne, ne)
                nAB = ac.shape[0] * ac.shape[1]
                ac_f = ac.reshape(nAB, self.ne * self.ne)
                raw_o = np.sum(ac_f[:, self.pab_o] * ac_f[:, self.pcd_o], axis=0)
                self.A_kl_vec[k][l] = 0.125 * (self.P_sym @ raw_o)

                # For A_S: need full A_kl on probe_tuples and neighbors (since C2S_ext is diagonal!)
                # Because C2S_ext[m] is DIAGONAL on all real scalars in our model,
                # _ext_leg_action(C2S_ext[m], A_kl)[a,b,c,d] = (c2_m[a]+c2_m[b]+c2_m[c]+c2_m[d]) * A_kl[a,b,c,d]!
                # Verify diagonality of C2S_ext!
                for m in range(2):
                    c2m = np.diag(self.c2s_ext[m])
                    assert np.max(np.abs(self.c2s_ext[m] - np.diag(c2m))) < 1e-14
                    w_o = c2m[self.ia_o] + c2m[self.ib_o] + c2m[self.ic_o] + c2m[self.id_o]
                    self.A_S_klm_vec[m][k][l] = 0.125 * (self.P_sym @ (w_o * raw_o))

        # A_g for SU(2) (k=1; U(1) has f=0, SU(3) has theta=0)
        ac11 = self.anticomm_kl[1][1]  # (3, 3, ne, ne)
        raw_ag_o = np.einsum(
            "ABCD,ABo,CDo->o",
            ff2,
            ac11[:, :, self.ia_o, self.ib_o],
            ac11[:, :, self.ic_o, self.id_o],
            optimize=True,
        )
        self.A_g_su2_vec = 0.125 * (self.P_sym @ raw_ag_o)

        # Precompute orbit slices of anticomm_kl for B^Y, Bbar^Y, plus exact linear matrices M_Alam / M_Abar_lam!
        self.ac_orb_ab = [[self.anticomm_kl[k][l][:, :, self.ia_o, self.ib_o].reshape(-1, self.n_orb) for l in range(2)] for k in range(2)]
        self.ac_phys_flat = [[self.anticomm_kl[k][l][:, :, :self.ns, :self.ns].reshape(-1, self.ns * self.ns) for l in range(2)] for k in range(2)]
        self.ac_ce = [[self.anticomm_kl[k][l][:, :, :, :self.ns].reshape(-1, self.ne, self.ns) for l in range(2)] for k in range(2)]

        # Precompute exact (n_sc_ops, n_sc_ops) linear matrices for Alam and Abar_lam (zero approximation!)
        self.M_Alam_kl = [[np.zeros((self.n_sc_ops, self.n_sc_ops), dtype=float) for _ in range(2)] for _ in range(2)]
        self.M_Abar_lam_kl = [[np.zeros((self.n_sc_ops, self.n_sc_ops), dtype=float) for _ in range(2)] for _ in range(2)]
        ns, ne = self.ns, self.ne
        B_u_all = self.basis_S_flat.reshape(self.n_sc_ops, ne, ne, ne, ne)[:, self.u_a, self.u_b, :ns, :ns]  # (n_ops, n_u, ns, ns)
        B_u_flat = B_u_all.reshape(self.n_sc_ops, len(self.uniq_ab), ns * ns)
        for k in range(2):
            for l in range(2):
                ac_pf = self.ac_phys_flat[k][l]  # (nAB, ns^2)
                ac_cd = self.anticomm_kl[k][l][:, :, self.ic_o, self.id_o].reshape(-1, self.n_orb).T  # (n_orb, nAB)
                # For each basis op m: L_ac_u = B_u_flat[m] @ ac_pf.T -> (n_ops, n_u, nAB)
                L_ac_all = np.matmul(B_u_flat, ac_pf.T[None, :, :])  # (n_ops, n_u, nAB)
                raw_alam = np.sum(L_ac_all[:, self.u_ab_o, :] * ac_cd[None, :, :], axis=2)  # (n_ops, n_orb)
                self.M_Alam_kl[k][l] = 0.25 * (self.P_sym @ raw_alam.T)  # (n_ops, n_ops)

                ac_ce = self.ac_ce[k][l]  # (nAB, ne, ns)
                raw_abar = np.zeros((self.n_sc_ops, self.n_orb), dtype=float)
                for idx_ab in range(ac_ce.shape[0]):
                    Amat = ac_ce[idx_ab]  # (ne, ns)
                    AL_all = np.matmul(B_u_all, Amat.T[None, None, :, :])  # (n_ops, n_u, ns, ne)
                    raw_abar += np.sum(Amat[self.ic_o][:, None, :] * AL_all[:, self.u_ab_o, :, self.id_o], axis=2).T
                self.M_Abar_lam_kl[k][l] = 0.25 * (self.P_sym @ raw_abar.T)

    def _build_fermion_blocks(self) -> None:
        sl = self.sc_slices
        h0 = sl["H"].start
        self.blocks: list[_FermionBlock] = []

        # Block 0: 3rd-gen quarks + active VL quarks (nc = 3, c2_3 = 4/3)
        # Always: q_L3 (0,1; Y=+1/6), u^c_R3 (2; Y=-2/3), d^c_rot (3; Y=+1/3)
        q3_y = [1.0 / 6.0, 1.0 / 6.0, -2.0 / 3.0, 1.0 / 3.0]
        q3_su2 = [0]
        q3_sc = list(range(h0, h0 + 4))
        q3_yuks = [
            ("yt", "up", 0, 2, h0, False),
            ("d11", "dn", 0, 3, h0, False),
        ]
        idx_d1rc = None
        if self.nD > 0:
            idx_d1rc = len(q3_y)
            q3_y.append(1.0 / 3.0)  # D^c_1R
            q3_yuks.append(("d12", "dn", 0, idx_d1rc, h0, False))
        idx_q1 = None
        if self.nQ > 0:
            idx_q1 = len(q3_y)
            q3_su2.append(idx_q1)
            q3_y.extend([1.0 / 6.0, 1.0 / 6.0])  # Q_1L (couples to t_R = u^c_3)
            q3_yuks.append(("yQ1", "up", idx_q1, 2, h0, False))
            q3_yuks.append(("d21", "dn", idx_q1, 3, h0, False))
            if idx_d1rc is not None:
                q3_yuks.append(("d22", "dn", idx_q1, idx_d1rc, h0, False))
        if self.has_PQ and idx_d1rc is not None:
            idx_d1l = len(q3_y)
            q3_y.append(-1.0 / 3.0)  # D_1L
            p0 = sl["P"].start
            q3_sc.extend([p0, p0 + 1])
            q3_yuks.append(("yPQ", "pq", idx_d1l, idx_d1rc, p0, False))
            q3_yuks.append(("yPQd", "pq", idx_d1l, 3, p0, False))
        self.blocks.append(_FermionBlock("q3_vl", 3, 4.0 / 3.0, len(q3_y), q3_y, q3_su2, q3_sc, q3_yuks))

        # Block 1: 3rd-gen leptons (nc = 1, c2_3 = 0): l_L3 (0,1; Y=-1/2), e^c_R3 (2; Y=+1)
        self.blocks.append(_FermionBlock(
            "l3", 1, 0.0, 3, [-0.5, -0.5, 1.0], [0], list(range(h0, h0 + 4)),
            [("ytau", "dn", 0, 2, h0, False)],
        ))

        # Block 2: 2nd-gen quarks (q_L2, u^c_R2) coupled to Phi1, Phi2 + rank-2 Q_2L coupled to u^c_R2 via H
        if self.has_Phi1 or self.has_Phi2 or self.nQ >= 2:
            q2_y = [1.0 / 6.0, 1.0 / 6.0, -2.0 / 3.0]
            q2_su2 = [0]
            q2_sc: list[int] = []
            q2_yuks = []
            if self.nQ >= 2:
                idx_q2 = len(q2_y)
                q2_su2.append(idx_q2)
                q2_y.extend([1.0 / 6.0, 1.0 / 6.0])  # Q_2L (couples to c_R = u^c_2)
                q2_sc.extend(range(h0, h0 + 4))
                q2_yuks.append(("yQ2", "up", idx_q2, 2, h0, False))
            if self.has_Phi1:
                p10 = sl["Phi1"].start
                q2_sc.extend(range(p10, p10 + 4))
                q2_yuks.extend([("yu1_r", "up", 0, 2, p10, False), ("yu1_i", "up", 0, 2, p10, True)])
            if self.has_Phi2:
                p20 = sl["Phi2"].start
                q2_sc.extend(range(p20, p20 + 4))
                q2_yuks.extend([("yu2_r", "up", 0, 2, p20, False), ("yu2_i", "up", 0, 2, p20, True)])
            self.blocks.append(_FermionBlock("q2_phi_Q2", 3, 4.0 / 3.0, len(q2_y), q2_y, q2_su2, q2_sc, q2_yuks))

        # Block 3: 2nd-gen leptons (l_L2, nu^c_R2) coupled to Phi1, Phi2
        if self.has_Phi1 or self.has_Phi2:
            l2_sc: list[int] = []
            l2_yuks = []
            if self.has_Phi1:
                p10 = sl["Phi1"].start
                l2_sc.extend(range(p10, p10 + 4))
                l2_yuks.extend([("yn1_r", "up", 0, 2, p10, False), ("yn1_i", "up", 0, 2, p10, True)])
            if self.has_Phi2:
                p20 = sl["Phi2"].start
                l2_sc.extend(range(p20, p20 + 4))
                l2_yuks.extend([("yn2_r", "up", 0, 2, p20, False), ("yn2_i", "up", 0, 2, p20, True)])
            self.blocks.append(_FermionBlock("l2_phi", 1, 0.0, 3, [-0.5, -0.5, 0.0], [0], l2_sc, l2_yuks))

        # Block 4: 1st-gen quark doublet + rank-2 D_2R^c coupled via H^* (yD2 -> q_L1, zero D_perp)
        if self.nD >= 2:
            self.blocks.append(_FermionBlock(
                "q1_D2", 3, 4.0 / 3.0, 3, [1.0 / 6.0, 1.0 / 6.0, 1.0 / 3.0], [0], list(range(h0, h0 + 4)),
                [("yD2", "dn", 0, 2, h0, False)],
            ))

        # Precompute orbit mapping for each fermion block!
        # For each block, build map from global scalar index a -> local index (or -1 if absent),
        # and filter orbit indices where all 4 or required indices lie inside block's active_scalars.
        self._blk_orb = []
        for blk in self.blocks:
            g2l = np.full(self.ne, -1, dtype=np.intp)
            for loc, glob in enumerate(blk.active_scalars):
                g2l[glob] = loc
            la, lb, lc, ld = g2l[self.ia_o], g2l[self.ib_o], g2l[self.ic_o], g2l[self.id_o]
            m4 = (la >= 0) & (lb >= 0) & (lc >= 0) & (ld >= 0)
            m_cd = (lc >= 0) & (ld >= 0)
            self._blk_orb.append({
                "g2l": g2l,
                "m4": np.flatnonzero(m4),
                "la4": la[m4], "lb4": lb[m4], "lc4": lc[m4], "ld4": ld[m4],
                "m_cd": np.flatnonzero(m_cd),
                "lc2": lc[m_cd], "ld2": ld[m_cd],
                "sc_idx": np.array(blk.active_scalars, dtype=np.intp),
            })

    def eval_betas(self, x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Return (beta_1loop, beta_2loop) vectors of length NSTATE (without 1/(16 pi^2) factors)."""
        ns = self.ns
        ne = self.ne
        g = (float(x[0]), float(x[1]), float(x[2]))
        g2 = (g[0] * g[0], g[1] * g[1], g[2] * g[2])

        b1_out = np.zeros(NSTATE, dtype=float)
        b2_out = np.zeros(NSTATE, dtype=float)

        # Reconstruct extended symmetric scalar tensor lam_ext (ne, ne, ne, ne) sparsely
        c_sc = x[self.sc_op_ix]
        lam_flat = np.zeros(ne ** 4, dtype=float)
        lam_flat[self.nz_flat_idx] = self.basis_S_nz @ c_sc
        lam_ext = lam_flat.reshape(ne, ne, ne, ne)
        lam_phys = lam_ext[:ns, :ns, :ns, :ns]

        # Scalar Casimir & Lam2S building blocks
        C2S_ext = g2[0] * self.c2s_ext[0] + g2[1] * self.c2s_ext[1]
        C2S_phys = C2S_ext[:ns, :ns]
        L_p1 = lam_phys.reshape(ns, ns * ns * ns)
        Lam2S_phys = (1.0 / 6.0) * (L_p1 @ L_p1.T)
        Lam2S_ext = np.zeros((ne, ne), dtype=float)
        Lam2S_ext[:ns, :ns] = Lam2S_phys

        # ---------------- 1. Fermion block traces -> Gauge, Y2S, H2S, Hbar2S, Y2FS ----------------
        Y2S_phys = np.zeros((ns, ns), dtype=float)
        H2S_phys = np.zeros((ns, ns), dtype=float)
        Hbar2S_phys = np.zeros((ns, ns), dtype=float)
        Y2FS_phys = np.zeros((ns, ns), dtype=float)
        y4k_tot = [0.0, 0.0, 0.0]

        blk_cache = []
        for blk, bmap in zip(self.blocks, self._blk_orb):
            y_vals = x[blk.yuk_ix]
            Yb = np.tensordot(y_vals, blk.yuk_basis_arr, axes=([0], [0]))  # (ns_b, nf_b, nf_b)
            Ybc = np.conj(Yb)
            ns_b, nf_b = blk.ns_b, blk.nf
            nc = float(blk.nc)

            Y2F = np.sum(np.matmul(Ybc, Yb), axis=0)   # (nf_b, nf_b)
            Y2Fd = np.sum(np.matmul(Yb, Ybc), axis=0)
            for k in range(3):
                y4k_tot[k] += nc * float(np.sum(blk.c2f[k] * Y2Fd.T).real) / self.dg[k]

            Yb_f = Yb.reshape(ns_b, nf_b * nf_b)
            Ybc_T_f = np.swapaxes(Ybc, 1, 2).reshape(ns_b, nf_b * nf_b)
            tr_YcY = (Ybc_T_f @ Yb_f.T).real
            y2s_b = nc * 0.5 * (tr_YcY + tr_YcY.T)

            Yc_Y2Fd = np.matmul(Ybc, Y2Fd[None, :, :])
            Y_Y2Fm = np.matmul(Yb, Y2F[None, :, :])
            h2s_b = nc * 0.5 * (
                (Yb_f @ np.swapaxes(Yc_Y2Fd, 1, 2).reshape(ns_b, nf_b * nf_b).T)
                + (Ybc.reshape(ns_b, nf_b * nf_b) @ np.swapaxes(Y_Y2Fm, 1, 2).reshape(ns_b, nf_b * nf_b).T)
            ).real

            Yc_Y_Yc = np.sum(np.matmul(np.matmul(Ybc[:, None, :, :], Yb[None, :, :, :]), Ybc[:, None, :, :]), axis=0)
            hbar2s_b = nc * 0.5 * (
                (Yb_f @ np.swapaxes(Yc_Y_Yc, 1, 2).reshape(ns_b, nf_b * nf_b).T)
                + (Ybc.reshape(ns_b, nf_b * nf_b) @ np.swapaxes(np.conj(Yc_Y_Yc), 1, 2).reshape(ns_b, nf_b * nf_b).T)
            ).real

            C2F_b = g2[0] * blk.c2f[0] + g2[1] * blk.c2f[1] + g2[2] * blk.c2f[2]
            C2F_Yb = np.matmul(C2F_b[None, :, :], Yb)
            tr_c2f = (C2F_Yb.reshape(ns_b, nf_b * nf_b) @ Ybc_T_f.T).real
            y2fs_b = nc * 0.5 * (tr_c2f + tr_c2f.T)

            sc = bmap["sc_idx"]
            Y2S_phys[np.ix_(sc, sc)] += y2s_b
            H2S_phys[np.ix_(sc, sc)] += h2s_b
            Hbar2S_phys[np.ix_(sc, sc)] += hbar2s_b
            Y2FS_phys[np.ix_(sc, sc)] += y2fs_b

            blk_cache.append((blk, bmap, Yb, Ybc, Y2F, Y2Fd, C2F_b))

        # Gauge betas (Eqs. 30-31)
        for k in range(3):
            b1_out[k] = (g[k] ** 3) * self.b1[k]
            b2_out[k] = (g[k] ** 3) * (
                self.b2[k][0] * g2[0] + self.b2[k][1] * g2[1] + self.b2[k][2] * g2[2]
                - 2.0 * KAPPA * y4k_tot[k]
            )

        Y2S_ext = np.zeros((ne, ne), dtype=float)
        Y2S_ext[:ns, :ns] = Y2S_phys
        H2S_ext = np.zeros((ne, ne), dtype=float)
        H2S_ext[:ns, :ns] = H2S_phys
        Hbar2S_ext = np.zeros((ne, ne), dtype=float)
        Hbar2S_ext[:ns, :ns] = Hbar2S_phys
        Y2FS_ext = np.zeros((ne, ne), dtype=float)
        Y2FS_ext[:ns, :ns] = Y2FS_phys

        # ---------------- 2. Yukawa 1-loop & 2-loop betas per block (Eqs. 33, 35, 36) ----------------
        S_vp_mat = np.zeros((ns, ns), dtype=float)
        for k in range(2):
            sk = (49.0 / 4.0) * self.c2g[k] - 2.0 * KAPPA * self.s2f[k] - 0.25 * self.s2s[k]
            S_vp_mat += (g2[k] ** 2) * sk * self.c2s_phys[k]
        C2S_sq_phys = C2S_phys @ C2S_phys

        # Also accumulate fermion contributions to scalar orbit vectors (length n_orb)
        raw_H4_o = np.zeros(self.n_orb, dtype=float)
        raw_HY_o = np.zeros(self.n_orb, dtype=float)
        raw_HbarY_o = np.zeros(self.n_orb, dtype=float)
        raw_H3_o = np.zeros(self.n_orb, dtype=float)
        raw_HF_o = np.zeros(self.n_orb, dtype=float)
        raw_Hbar_lam_o = np.zeros(self.n_orb, dtype=float)
        raw_BY_o = np.zeros(self.n_orb, dtype=float)
        raw_BbarY_o = np.zeros(self.n_orb, dtype=float)

        for blk, bmap, Yb, Ybc, Y2F, Y2Fd, C2F_b in blk_cache:
            ns_b, nf_b = blk.ns_b, blk.nf
            nc = float(blk.nc)
            sc = bmap["sc_idx"]

            # Slice scalar matrices onto this block's scalars
            y2s_s = Y2S_phys[np.ix_(sc, sc)]
            h2s_s = H2S_phys[np.ix_(sc, sc)]
            hbar2s_s = Hbar2S_phys[np.ix_(sc, sc)]
            y2fs_s = Y2FS_phys[np.ix_(sc, sc)]
            lam2s_s = Lam2S_phys[np.ix_(sc, sc)]
            c2s_s = C2S_phys[np.ix_(sc, sc)]
            c2s_sq_s = C2S_sq_phys[np.ix_(sc, sc)]
            svp_s = S_vp_mat[np.ix_(sc, sc)]
            lam_s = lam_phys[np.ix_(sc, sc, sc, sc)]

            YYc = np.matmul(Yb[:, None, :, :], Ybc[None, :, :, :])  # (ns_b, ns_b, nf_b, nf_b)
            YcY = np.matmul(Ybc[:, None, :, :], Yb[None, :, :, :])
            bYcb = np.sum(np.matmul(YYc, Yb[:, None, :, :]), axis=0)

            dY1 = (
                0.5 * (np.matmul(Y2Fd[None, :, :], Yb) + np.matmul(Yb, Y2F[None, :, :]))
                + 2.0 * bYcb
                + 2.0 * KAPPA * np.tensordot(y2s_s, Yb, axes=([1], [0]))
                - 3.0 * (np.matmul(C2F_b[None, :, :], Yb) + np.matmul(Yb, C2F_b[None, :, :]))
            )

            # Term 1
            Y_diff = np.swapaxes(YcY, 0, 1) - YcY
            W1 = (
                np.swapaxes(YYc, 0, 1).reshape(ns_b * ns_b, nf_b * nf_b).T
                @ Y_diff.reshape(ns_b * ns_b, nf_b * nf_b)
            ).reshape(nf_b, nf_b, nf_b, nf_b)
            term1 = 2.0 * np.tensordot(Yb, W1, axes=([1, 2], [1, 2]))

            # Term 2 & 3
            mid2 = np.matmul(Y2F[None, :, :], Ybc) + np.matmul(Ybc, Y2Fd[None, :, :])
            term2 = -np.sum(np.matmul(np.matmul(Yb[:, None, :, :], mid2[None, :, :, :]), Yb[:, None, :, :]), axis=0)
            bY2Fb = np.sum(np.matmul(np.matmul(Yb, Y2F[None, :, :]), Ybc), axis=0)
            bcY2Fb = np.sum(np.matmul(np.matmul(Ybc, Y2Fd[None, :, :]), Yb), axis=0)
            term3 = -0.125 * (np.matmul(bY2Fb[None, :, :], Yb) + np.matmul(Yb, bcY2Fb[None, :, :]))

            # Term 4, 5, 6
            term4 = -4.0 * KAPPA * np.tensordot(y2s_s, bYcb, axes=([1], [0]))
            term5 = (
                -2.0 * KAPPA * np.tensordot(hbar2s_s, Yb, axes=([1], [0]))
                - 3.0 * KAPPA * np.tensordot(h2s_s, Yb, axes=([1], [0]))
            )
            M6L = np.tensordot(y2s_s, YYc, axes=([0, 1], [0, 1]))
            M6R = np.tensordot(y2s_s, YcY, axes=([0, 1], [1, 0]))
            term6 = -1.5 * KAPPA * (np.matmul(M6L[None, :, :], Yb) + np.matmul(Yb, M6R[None, :, :]))

            # Term 7 (Note: lam_{a b c d} Y^b Y^{+c} Y^d has external a in sc; b,c,d in sc because Y^b=0 outside sc!)
            M_ad = (
                lam_s.transpose(0, 3, 1, 2).reshape(ns_b * ns_b, ns_b * ns_b)
                @ YYc.reshape(ns_b * ns_b, nf_b * nf_b)
            ).reshape(ns_b, ns_b, nf_b, nf_b)
            term7 = -2.0 * np.sum(np.matmul(M_ad, Yb[None, :, :, :]), axis=1) + 0.5 * np.tensordot(lam2s_s, Yb, axes=([1], [0]))

            # Term 8 (g^2 Y^3)
            term8a = 3.0 * (np.matmul(C2F_b[None, :, :], bYcb) + np.matmul(bYcb, C2F_b[None, :, :]))
            ac_C2F = np.matmul(C2F_b[None, :, :], Ybc) + np.matmul(Ybc, C2F_b[None, :, :])
            term8b = 5.0 * np.sum(np.matmul(np.matmul(Yb[:, None, :, :], ac_C2F[None, :, :, :]), Yb[:, None, :, :]), axis=0)
            term8c = -1.75 * (np.matmul((C2F_b @ Y2Fd)[None, :, :], Yb) + np.matmul(Yb, (Y2F @ C2F_b)[None, :, :]))
            bC2Fb = np.sum(np.matmul(np.matmul(Yb, C2F_b[None, :, :]), Ybc), axis=0)
            bcC2Fb = np.sum(np.matmul(np.matmul(Ybc, C2F_b[None, :, :]), Yb), axis=0)
            term8d = -0.25 * (np.matmul(bC2Fb[None, :, :], Yb) + np.matmul(Yb, bcC2Fb[None, :, :]))

            # Term 8e: k=0 (U1), k=1 (SU2) explicit; k=2 (SU3) exact color-singlet identity +c2_3*(Y^a Y2F + Y2Fd Y^a)!
            term8e = np.zeros_like(Yb)
            for k in range(2):
                tf_k, tf_kc = blk.tf[k], blk.tf_c[k]
                M_p1 = np.sum(np.matmul(np.matmul(Ybc[:, None, :, :], tf_kc[None, :, :, :]), Yb[:, None, :, :]), axis=0)
                p1 = np.sum(np.matmul(np.matmul(tf_kc[:, None, :, :], Yb[None, :, :, :]), M_p1[:, None, :, :]), axis=0)
                M_p2 = np.sum(np.matmul(np.matmul(Yb[:, None, :, :], tf_k[None, :, :, :]), Ybc[:, None, :, :]), axis=0)
                p2 = np.sum(np.matmul(np.matmul(M_p2[:, None, :, :], Yb[None, :, :, :]), tf_k[:, None, :, :]), axis=0)
                term8e += 6.0 * g2[k] * (p1 + p2)
            if blk.c2_3 != 0.0:
                term8e += 6.0 * g2[2] * blk.c2_3 * (np.matmul(Yb, Y2F[None, :, :]) + np.matmul(Y2Fd[None, :, :], Yb))

            term8f = 10.0 * KAPPA * np.tensordot(y2fs_s, Yb, axes=([1], [0]))
            CY = np.tensordot(c2s_s, Yb, axes=([1], [0]))
            term8g = 6.0 * (np.sum(np.matmul(YYc, CY[:, None, :, :]), axis=0) - 2.0 * np.tensordot(c2s_s, bYcb, axes=([1], [0])))
            M8hL = np.tensordot(c2s_s, YYc, axes=([0, 1], [0, 1]))
            M8hR = np.tensordot(c2s_s, YcY, axes=([0, 1], [1, 0]))
            term8h = 4.5 * (np.matmul(M8hL[None, :, :], Yb) + np.matmul(Yb, M8hR[None, :, :]))

            # Term 9 (g^4 Y)
            C2F_sq = C2F_b @ C2F_b
            term9a = -1.5 * (np.matmul(C2F_sq[None, :, :], Yb) + np.matmul(Yb, C2F_sq[None, :, :]))
            C2F_ac_Y = np.matmul(C2F_b[None, :, :], Yb) + np.matmul(Yb, C2F_b[None, :, :])
            term9b = 6.0 * np.tensordot(c2s_s, C2F_ac_Y, axes=([1], [0]))
            F_vp_b = np.zeros((nf_b, nf_b), dtype=float)
            for k in range(3):
                fk = (-97.0 / 6.0) * self.c2g[k] + (10.0 / 3.0) * KAPPA * self.s2f[k] + (11.0 / 12.0) * self.s2s[k]
                F_vp_b += (g2[k] ** 2) * fk * blk.c2f[k]
            term9c = np.matmul(F_vp_b[None, :, :], Yb) + np.matmul(Yb, F_vp_b[None, :, :])
            term9d = -10.5 * np.tensordot(c2s_sq_s, Yb, axes=([1], [0])) + np.tensordot(svp_s, Yb, axes=([1], [0]))

            dY2 = (
                term1 + term2 + term3 + term4 + term5 + term6 + term7
                + term8a + term8b + term8c + term8d + term8e + term8f + term8g + term8h
                + term9a + term9b + term9c + term9d
            )

            # Extract exact Yukawa coupling betas via canonical probes
            for yix, (loc_a, j, k, scale) in zip(blk.yuk_ix, blk.yuk_probes):
                b1_out[yix] = float((dY1[loc_a, j, k] * scale).real)
                b2_out[yix] = float((dY2[loc_a, j, k] * scale).real)

            # ---- Scalar fermion-loop contributions from this block on orbit_list ----
            m4 = bmap["m4"]
            if m4.size > 0:
                la4, lb4, lc4, ld4 = bmap["la4"], bmap["lb4"], bmap["lc4"], bmap["ld4"]
                YYc_T = np.swapaxes(YYc, 2, 3)
                YcY_T = np.swapaxes(YcY, 2, 3)
                # H_4: Tr(YYc[a,b] @ YYc[c,d])
                raw_H4_o[m4] += nc * np.sum(YYc[la4, lb4] * YYc_T[lc4, ld4], axis=(1, 2)).real
                # H_Y: Tr(Y2F YcY[a,b] YcY[c,d])
                Y2F_YcY = np.matmul(Y2F[None, None, :, :], YcY)
                raw_HY_o[m4] += nc * np.sum(Y2F_YcY[la4, lb4] * YcY_T[lc4, ld4], axis=(1, 2)).real
                # Hbar_Y: Tr(Q[a,b] YYc[c,d]) where Q[a,b] = sum_e (Yb[e] Ybc[a]) (Yb[e] Ybc[b])
                Q_b = np.zeros((ns_b, ns_b, nf_b, nf_b), dtype=np.complex128)
                R_b = np.zeros((ns_b, ns_b, nf_b, nf_b), dtype=np.complex128)
                for e in range(ns_b):
                    Ye = YYc[e]          # Yb[e] Ybc[a]
                    Yde = YYc[:, e]      # Yb[d] Ybc[e]
                    Q_b += np.matmul(Ye[:, None, :, :], Ye[None, :, :, :])
                    R_b += np.matmul(Ye[:, None, :, :], Yde[None, :, :, :])
                raw_HbarY_o[m4] += nc * np.sum(Q_b[la4, lb4] * YYc_T[lc4, ld4], axis=(1, 2)).real
                raw_H3_o[m4] += nc * np.sum(YYc[la4, lb4] * np.swapaxes(R_b, 2, 3)[lc4, ld4], axis=(1, 2)).real
                # H_F: Tr({C2F, Yb[a]} Ybc[b] YYc[c,d])
                ac_Yb = np.matmul(C2F_b[None, :, :], Yb) + np.matmul(Yb, C2F_b[None, :, :])
                acY_Yc = np.matmul(ac_Yb[:, None, :, :], Ybc[None, :, :, :])
                raw_HF_o[m4] += nc * np.sum(acY_Yc[la4, lb4] * YYc_T[lc4, ld4], axis=(1, 2)).real

            m_cd = bmap["m_cd"]
            if m_cd.size > 0:
                lc2, ld2 = bmap["lc2"], bmap["ld2"]
                # Hbar_lam: sum_{e,f in sc} lam[a,b,e,f] * 2 Re Tr(YYc[c,e] YYc[d,f])
                M_ce = YYc.reshape(ns_b * ns_b, nf_b * nf_b)
                M_ce_T = np.swapaxes(YYc, 2, 3).reshape(ns_b * ns_b, nf_b * nf_b).T
                Ycedf = (2.0 * nc * (M_ce @ M_ce_T).real).reshape(ns_b, ns_b, ns_b, ns_b).transpose(0, 2, 1, 3)  # (c, d, e, f)
                lam_ab_ef = lam_ext[self.ia_o[m_cd], self.ib_o[m_cd]][:, sc][:, :, sc]  # (n_m, ns_b, ns_b)
                raw_Hbar_lam_o[m_cd] += np.sum(lam_ab_ef * Ycedf[lc2, ld2], axis=(1, 2))

                # B_Y and Bbar_Y (only k, l in {0, 1}!)
                for k in range(2):
                    tf_k, tf_kc = blk.tf[k], blk.tf_c[k]
                    tA_Yc = np.matmul(tf_kc[:, None, :, :], Yb[None, :, :, :])  # (nAk, ns_b, nf_b, nf_b)
                    for l in range(2):
                        g2kl = g2[k] * g2[l]
                        tf_l, tf_lc = blk.tf[l], blk.tf_c[l]
                        nAk, nAl = tf_k.shape[0], tf_l.shape[0]
                        nAB = nAk * nAl
                        ac_ab = self.ac_orb_ab[k][l][:, m_cd]  # (nAB, n_m)
                        if not np.any(ac_ab):
                            continue
                        tkl_c = np.matmul(tf_kc[:, None, :, :], tf_lc[None, :, :, :]).reshape(nAB, nf_b, nf_b)
                        tkl = np.matmul(tf_k[:, None, :, :], tf_l[None, :, :, :]).reshape(nAB, nf_b, nf_b)
                        # Tr(tkl_c @ YYc[c,d]) + Tr(Yb[c] @ tkl @ Ybc[d])
                        tkl_Ybc = np.matmul(tkl[:, None, :, :], Ybc[None, :, :, :])  # (nAB, ns_b, nf_b, nf_b)
                        tr1 = (tkl_c.reshape(nAB, nf_b * nf_b) @ np.swapaxes(YYc, 2, 3).reshape(ns_b * ns_b, nf_b * nf_b).T).real.reshape(nAB, ns_b, ns_b)
                        tr2 = (tkl_Ybc.reshape(nAB * ns_b, nf_b * nf_b) @ np.swapaxes(Yb, 1, 2).reshape(ns_b, nf_b * nf_b).T).real.reshape(nAB, ns_b, ns_b).transpose(0, 2, 1)
                        tr_BY = nc * (tr1 + tr2)[:, lc2, ld2]
                        raw_BY_o[m_cd] += g2kl * np.sum(ac_ab * tr_BY, axis=0)

                        # Bbar_Y: Tr(tA_Yc[A, c] @ tB_Ydc[B, d])
                        tB_Ydc = np.matmul(tf_l[:, None, :, :], Ybc[None, :, :, :])
                        tr_Bb = nc * (
                            tA_Yc.reshape(nAk * ns_b, nf_b * nf_b)
                            @ np.swapaxes(tB_Ydc, 2, 3).reshape(nAl * ns_b, nf_b * nf_b).T
                        ).real.reshape(nAk, ns_b, nAl, ns_b).transpose(0, 2, 1, 3).reshape(nAB, ns_b, ns_b)[:, lc2, ld2]
                        raw_BbarY_o[m_cd] += g2kl * np.sum(ac_ab * tr_Bb, axis=0)

        # ---------------- 3. Scalar quartic + trilinear + mass + tadpole betas ----------------
        def _leg_proj(M_ext: np.ndarray, lam_arr: np.ndarray) -> np.ndarray:
            """Project _ext_leg_action(M_ext, lam_arr) directly onto active scalar couplings."""
            ia, ib, ic, id_ = self.ia_p, self.ib_p, self.ic_p, self.id_p
            v = (
                np.einsum("pi,pi->p", M_ext[ia], lam_arr[:, ib, ic, id_].T)
                + np.einsum("pi,pi->p", M_ext[ib], lam_arr[ia, :, ic, id_])
                + np.einsum("pi,pi->p", M_ext[ic], lam_arr[ia, ib, :, id_])
                + np.einsum("pi,pi->p", M_ext[id_], lam_arr[ia, ib, ic, :])
            )
            return self.probe_inv @ v

        # Pure scalar contractions evaluated ONLY on unique (a,b) pairs of orbit_list!
        L_u = lam_ext[self.u_a, self.u_b, :ns, :ns].reshape(len(self.uniq_ab), ns * ns)  # (n_u, ns^2)
        u_ab, u_cd = self.u_ab_o, self.u_cd_o

        raw_L2_o = np.sum(L_u[u_ab] * L_u[u_cd], axis=1)
        Lam2_vec = 0.125 * (self.P_sym @ raw_L2_o)

        H4_vec = 0.25 * (self.P_sym @ raw_H4_o)
        A4_vec = (
            g2[0] * g2[0] * self.A_kl_vec[0][0]
            + g2[0] * g2[1] * (self.A_kl_vec[0][1] + self.A_kl_vec[1][0])
            + g2[1] * g2[1] * self.A_kl_vec[1][1]
        )

        dlam1_vec = (
            Lam2_vec
            - 8.0 * KAPPA * H4_vec
            + 2.0 * KAPPA * _leg_proj(Y2S_ext, lam_ext)
            - 3.0 * _leg_proj(C2S_ext, lam_ext)
            + 3.0 * A4_vec
        )

        # 2-loop scalar terms:
        t_L2_vec = 0.5 * _leg_proj(Lam2S_ext, lam_ext)

        # Lbar3: T_cd_ef = sum_{g,h} lam[c,e,g,h] lam[d,f,g,h]
        L_p3_mat = lam_ext[:, :ns, :ns, :ns].reshape(ne * ns, ns * ns)
        T_ce_df = (L_p3_mat @ L_p3_mat.T).reshape(ne, ns, ne, ns)
        T_u = T_ce_df[self.u_a, :, self.u_b, :].reshape(len(self.uniq_ab), ns * ns)
        Lbar3_vec = 0.25 * (self.P_sym @ np.sum(L_u[u_ab] * T_u[u_cd], axis=1))

        # Lbar2Y & Lbar2S:
        LY_u = np.matmul(L_u.reshape(-1, ns, ns), Y2S_phys[None, :, :]).reshape(-1, ns * ns)
        Lbar2Y_vec = 0.125 * (self.P_sym @ np.sum(L_u[u_ab] * LY_u[u_cd], axis=1))
        LS_u = np.matmul(L_u.reshape(-1, ns, ns), C2S_phys[None, :, :]).reshape(-1, ns * ns)
        Lbar2S_vec = 0.125 * (self.P_sym @ np.sum(L_u[u_ab] * LS_u[u_cd], axis=1))

        Hbar_lam_vec = 0.125 * (self.P_sym @ raw_Hbar_lam_o)
        t_H2_leg_vec = _leg_proj(3.0 * H2S_ext + 2.0 * Hbar2S_ext, lam_ext)
        HY_vec = self.P_sym @ raw_HY_o
        HbarY_vec = self.P_sym @ raw_HbarY_o
        H3_vec = 0.5 * (self.P_sym @ raw_H3_o)

        # Lam2g (k=0, 1)
        L_u_sq = L_u.reshape(-1, ns, ns)
        raw_L2g_o = np.zeros(self.n_orb, dtype=float)
        for k in range(2):
            th_k_p = self.theta_ext[k][:, :ns, :ns]
            for A in range(th_k_p.shape[0]):
                thA = th_k_p[A]
                M_u = np.matmul(np.matmul(thA.T[None, :, :], L_u_sq), thA[None, :, :]).reshape(-1, ns * ns)
                raw_L2g_o += g2[k] * np.sum(M_u[u_ab] * L_u[u_cd], axis=1).real
        Lam2g_vec = 0.125 * (self.P_sym @ raw_L2g_o)

        # H_S: C2S_ext is diagonal -> multiply raw_H4_o by sum of 4 C2S eigenvalues!
        c2s_diag = np.diag(C2S_ext)
        w_c2s_o = c2s_diag[self.ia_o] + c2s_diag[self.ib_o] + c2s_diag[self.ic_o] + c2s_diag[self.id_o]
        HS_vec = 0.25 * (self.P_sym @ (w_c2s_o * raw_H4_o))
        HF_vec = self.P_sym @ raw_HF_o
        t_Y2FS_vec = 10.0 * KAPPA * _leg_proj(Y2FS_ext, lam_ext)

        # -g^4 terms
        Q_vp_ext = np.zeros((ne, ne), dtype=float)
        for k in range(2):
            qk = (35.0 / 3.0) * self.c2g[k] - (10.0 / 3.0) * KAPPA * self.s2f[k] - (11.0 / 12.0) * self.s2s[k]
            Q_vp_ext += (g2[k] ** 2) * qk * self.c2s_ext[k]
        t_g4_vp_vec = _leg_proj(Q_vp_ext, lam_ext)
        t_g4_SS_vec = _leg_proj(C2S_ext @ C2S_ext, lam_ext)

        Alam_vec = (
            g2[0] * g2[0] * (self.M_Alam_kl[0][0] @ c_sc)
            + g2[0] * g2[1] * ((self.M_Alam_kl[0][1] + self.M_Alam_kl[1][0]) @ c_sc)
            + g2[1] * g2[1] * (self.M_Alam_kl[1][1] @ c_sc)
        )
        Abar_lam_vec = (
            g2[0] * g2[0] * (self.M_Abar_lam_kl[0][0] @ c_sc)
            + g2[0] * g2[1] * ((self.M_Abar_lam_kl[0][1] + self.M_Abar_lam_kl[1][0]) @ c_sc)
            + g2[1] * g2[1] * (self.M_Abar_lam_kl[1][1] @ c_sc)
        )
        BY_vec = 0.25 * (self.P_sym @ raw_BY_o)
        BbarY_vec = 0.25 * (self.P_sym @ raw_BbarY_o)

        # +g^6 terms (precomputed exact projections!)
        t_g6_vp_vec = np.zeros(self.n_sc_ops, dtype=float)
        AS_vec = np.zeros(self.n_sc_ops, dtype=float)
        for k in range(2):
            ck = (161.0 / 6.0) * self.c2g[k] - (32.0 / 3.0) * KAPPA * self.s2f[k] - (7.0 / 3.0) * self.s2s[k]
            for l in range(2):
                t_g6_vp_vec += (g2[k] ** 2) * g2[l] * ck * self.A_kl_vec[k][l]
                for m in range(2):
                    AS_vec += g2[m] * g2[k] * g2[l] * self.A_S_klm_vec[m][k][l]
        Ag_vec = (g2[1] ** 3) * self.A_g_su2_vec

        dlam2_vec = (
            t_L2_vec
            - Lbar3_vec
            - 4.0 * KAPPA * Lbar2Y_vec
            + KAPPA * (8.0 * Hbar_lam_vec - t_H2_leg_vec)
            + 4.0 * KAPPA * (HY_vec + 2.0 * HbarY_vec + 2.0 * H3_vec)
            + (2.0 * Lbar2S_vec - 6.0 * Lam2g_vec + 4.0 * KAPPA * (HS_vec - HF_vec) + t_Y2FS_vec)
            - (t_g4_vp_vec - 1.5 * t_g4_SS_vec - 2.5 * Alam_vec - 0.5 * Abar_lam_vec + 4.0 * KAPPA * (BY_vec - 10.0 * BbarY_vec))
            + (t_g6_vp_vec - 7.5 * AS_vec + 27.0 * Ag_vec)
        )

        b1_out[self.sc_op_ix] = dlam1_vec
        b2_out[self.sc_op_ix] = dlam2_vec
        return b1_out, b2_out

    def rhs(self, _t: float, x: np.ndarray) -> np.ndarray:
        b1, b2 = self.eval_betas(x)
        return b1 / L16 + b2 / L16_2


@lru_cache(maxsize=32)
def get_engine(key: tuple[bool, int, int, bool, bool, bool], include_relevant: bool = True) -> PhaseEngine:
    return PhaseEngine(key, include_relevant=include_relevant)


# ---------------------------------------------------------------------------
# Exact dense mv_oracle cross-check across any threshold phase
# ---------------------------------------------------------------------------
def verify_engine_against_mv_oracle(
    key: tuple[bool, int, int, bool, bool, bool],
    seed: int = 123,
    include_relevant: bool = True,
    *,
    return_vectors: bool = False,
) -> dict:
    """Compare PhaseEngine against the full dense color-explicit mv_oracle.py."""
    eng = get_engine(key, include_relevant=include_relevant)
    has_S, nD, nQ, has_PQ, has_Phi1, has_Phi2 = key

    # Build full dense color-explicit GaugeGroupSpec on the SAME physical scalars
    ns = eng.ns
    ne = eng.ne
    theta_list = [[eng.theta_ext[k][A, :ns, :ns].copy() for A in range(eng.theta_ext[k].shape[0])] for k in range(3)]

    # Expand color-factored fermion blocks to full explicit color copies (nf_full <= 42)
    T3 = mvo.su3_triplet_generators()
    T3b = mvo.su3_antitriplet_generators()
    T2 = mvo.su2_doublet_generators()
    sl = eng.sc_slices
    h0 = sl["H"].start

    # Explicit fermion ordering matching eng.blocks expanded by color
    y_diag_full: list[float] = []
    tf2_blocks: list[list[np.ndarray]] = [[] for _ in range(3)]
    tf3_blocks: list[list[np.ndarray]] = [[] for _ in range(8)]
    # Track start indices of each multiplet in full nf
    f_pos: dict[str, int] = {}

    def _add_f(label: str, nc: int, n2: int, y_val: float, anti3: bool = False):
        f_pos[label] = len(y_diag_full)
        dim = nc * n2
        y_diag_full.extend([y_val] * dim)
        for A in range(3):
            if n2 == 2:
                tf2_blocks[A].append(np.kron(np.eye(nc, dtype=np.complex128), T2[A]))
            else:
                tf2_blocks[A].append(np.zeros((dim, dim), dtype=np.complex128))
        for A in range(8):
            if nc == 3:
                g3 = T3b[A] if anti3 else T3[A]
                tf3_blocks[A].append(np.kron(g3, np.eye(n2, dtype=np.complex128)))
            else:
                tf3_blocks[A].append(np.zeros((dim, dim), dtype=np.complex128))

    _add_f("qL3", 3, 2, 1.0 / 6.0, False)
    _add_f("uc3", 3, 1, -2.0 / 3.0, True)
    _add_f("dc3", 3, 1, 1.0 / 3.0, True)
    _add_f("lL3", 1, 2, -0.5, False)
    _add_f("ec3", 1, 1, 1.0, False)
    if nD > 0:
        _add_f("D1Rc", 3, 1, 1.0 / 3.0, True)
    if nD >= 2:
        _add_f("qL1", 3, 2, 1.0 / 6.0, False)
        _add_f("D2Rc", 3, 1, 1.0 / 3.0, True)
    if nQ > 0:
        _add_f("Q1L", 3, 2, 1.0 / 6.0, False)
    if has_PQ and nD > 0:
        _add_f("D1L", 3, 1, -1.0 / 3.0, False)
    if has_Phi1 or has_Phi2 or nQ >= 2:
        _add_f("qL2", 3, 2, 1.0 / 6.0, False)
        _add_f("uc2", 3, 1, -2.0 / 3.0, True)
    if nQ >= 2:
        _add_f("Q2L", 3, 2, 1.0 / 6.0, False)
    if has_Phi1 or has_Phi2:
        _add_f("lL2", 1, 2, -0.5, False)
        _add_f("nuc2", 1, 1, 0.0, False)

    nf_full = len(y_diag_full)
    tf_full = [
        [G1_NORM * np.diag(y_diag_full).astype(np.complex128)],
        [mvo.block_diag(tf2_blocks[A]) for A in range(3)],
        [mvo.block_diag(tf3_blocks[A]) for A in range(8)],
    ]
    spec = mvo.GaugeGroupSpec(ns, nf_full, theta_list, tf_full, eng.s2f, eng.s2s)

    # Random generic state vector (ensure nontrivial gauge & ytau magnitudes for frozen verification)
    rng = np.random.default_rng(seed)
    x = np.zeros(NSTATE, dtype=float)
    x[0], x[1], x[2] = rng.uniform(0.35, 0.9, size=3)
    for ix in eng.active_yuk_ix:
        val = float(rng.uniform(0.05, 0.35))
        x[ix] = val if rng.random() > 0.5 else -val
    if abs(x[IX["ytau"]]) < 0.05:
        x[IX["ytau"]] = 0.12
    for ix in eng.sc_op_ix:
        x[ix] = float(rng.uniform(-0.25, 0.25))

    # Build full dense Y_ext (ns+1, nf_full, nf_full) and lam_ext (ns+1, ns+1, ns+1, ns+1)
    Y_ext = np.zeros((ns + 1, nf_full, nf_full), dtype=np.complex128)
    s2 = 1.0 / math.sqrt(2.0)

    def _add_up(d_lbl, r_lbl, sc0, val, nc=3):
        ds, rs = f_pos[d_lbl], f_pos[r_lbl]
        for c in range(nc):
            uL, dL, rc = ds + 2 * c, ds + 2 * c + 1, rs + c
            for a, v in ((sc0 + 1, val * s2), (sc0 + 3, val * 1j * s2)):
                Y_ext[a, uL, rc] += v
                Y_ext[a, rc, uL] += v
            for a, v in ((sc0 + 0, -val * s2), (sc0 + 2, -val * 1j * s2)):
                Y_ext[a, dL, rc] += v
                Y_ext[a, rc, dL] += v

    def _add_dn(d_lbl, r_lbl, sc0, val, nc=3):
        ds, rs = f_pos[d_lbl], f_pos[r_lbl]
        for c in range(nc):
            uL, dL, rc = ds + 2 * c, ds + 2 * c + 1, rs + c
            for a, v in ((sc0 + 0, val * s2), (sc0 + 2, -val * 1j * s2)):
                Y_ext[a, uL, rc] += v
                Y_ext[a, rc, uL] += v
            for a, v in ((sc0 + 1, val * s2), (sc0 + 3, -val * 1j * s2)):
                Y_ext[a, dL, rc] += v
                Y_ext[a, rc, dL] += v

    def _add_pq(l_lbl, r_lbl, sc0, val):
        ls, rs = f_pos[l_lbl], f_pos[r_lbl]
        for c in range(3):
            L, R = ls + c, rs + c
            for a, v in ((sc0, val * s2), (sc0 + 1, -val * 1j * s2)):
                Y_ext[a, L, R] += v
                Y_ext[a, R, L] += v

    _add_up("qL3", "uc3", h0, x[IX["yt"]], 3)
    _add_dn("qL3", "dc3", h0, x[IX["d11"]], 3)
    _add_dn("lL3", "ec3", h0, x[IX["ytau"]], 1)
    if nD > 0:
        _add_dn("qL3", "D1Rc", h0, x[IX["d12"]], 3)
    if nD >= 2:
        _add_dn("qL1", "D2Rc", h0, x[IX["yD2"]], 3)
    if nQ > 0:
        _add_up("Q1L", "uc3", h0, x[IX["yQ1"]], 3)
        _add_dn("Q1L", "dc3", h0, x[IX["d21"]], 3)
        if nD > 0:
            _add_dn("Q1L", "D1Rc", h0, x[IX["d22"]], 3)
    if nQ >= 2:
        _add_up("Q2L", "uc2", h0, x[IX["yQ2"]], 3)
    if has_PQ and nD > 0:
        p0 = sl["P"].start
        _add_pq("D1L", "D1Rc", p0, x[IX["yPQ"]])
        _add_pq("D1L", "dc3", p0, x[IX["yPQd"]])
    if has_Phi1:
        p10 = sl["Phi1"].start
        _add_up("qL2", "uc2", p10, x[IX["yu1_r"]] + 1j * x[IX["yu1_i"]], 3)
        _add_up("lL2", "nuc2", p10, x[IX["yn1_r"]] + 1j * x[IX["yn1_i"]], 1)
    if has_Phi2:
        p20 = sl["Phi2"].start
        _add_up("qL2", "uc2", p20, x[IX["yu2_r"]] + 1j * x[IX["yu2_i"]], 3)
        _add_up("lL2", "nuc2", p20, x[IX["yn2_r"]] + 1j * x[IX["yn2_i"]], 1)

    lam_full = np.zeros((ns + 1, ns + 1, ns + 1, ns + 1), dtype=float)
    c_sc = x[eng.sc_op_ix]
    lam_small = (eng.basis_S_flat.T @ c_sc).reshape(ne, ne, ne, ne)
    lam_full[:ne, :ne, :ne, :ne] = lam_small

    ref = mvo.compute_betas_lwx(spec, (x[0], x[1], x[2]), Y_ext, lam_full, eng.b1, eng.b2)
    b1_eng, b2_eng = eng.eval_betas(x)

    # Compare gauge
    err_g1 = float(np.max(np.abs(b1_eng[:3] - ref["dg1l"])))
    err_g2 = float(np.max(np.abs(b2_eng[:3] - ref["dg2l"])))

    # Compare scalar couplings via probe_inv AND check full RG-closure residual on lam_full!
    orc_s1 = eng.probe_inv @ ref["dlam1l"][eng.ia_p, eng.ib_p, eng.ic_p, eng.id_p]
    orc_s2 = eng.probe_inv @ ref["dlam2l"][eng.ia_p, eng.ib_p, eng.ic_p, eng.id_p]
    err_s1 = float(np.max(np.abs(b1_eng[eng.sc_op_ix] - orc_s1)))
    err_s2 = float(np.max(np.abs(b2_eng[eng.sc_op_ix] - orc_s2)))

    # Compare Yukawas on exact probes
    y_probes_full = [
        ("yt", h0 + 1, f_pos["qL3"], f_pos["uc3"], math.sqrt(2.0)),
        ("d11", h0 + 1, f_pos["qL3"] + 1, f_pos["dc3"], math.sqrt(2.0)),
        ("ytau", h0 + 1, f_pos["lL3"] + 1, f_pos["ec3"], math.sqrt(2.0)),
    ]
    if nD > 0:
        y_probes_full.append(("d12", h0 + 1, f_pos["qL3"] + 1, f_pos["D1Rc"], math.sqrt(2.0)))
    if nD >= 2:
        y_probes_full.append(("yD2", h0 + 1, f_pos["qL1"] + 1, f_pos["D2Rc"], math.sqrt(2.0)))
    if nQ > 0:
        y_probes_full.extend([
            ("yQ1", h0 + 1, f_pos["Q1L"], f_pos["uc3"], math.sqrt(2.0)),
            ("d21", h0 + 1, f_pos["Q1L"] + 1, f_pos["dc3"], math.sqrt(2.0)),
        ])
        if nD > 0:
            y_probes_full.append(("d22", h0 + 1, f_pos["Q1L"] + 1, f_pos["D1Rc"], math.sqrt(2.0)))
    if nQ >= 2:
        y_probes_full.append(("yQ2", h0 + 1, f_pos["Q2L"], f_pos["uc2"], math.sqrt(2.0)))
    if has_PQ and nD > 0:
        p0 = sl["P"].start
        y_probes_full.extend([
            ("yPQ", p0, f_pos["D1L"], f_pos["D1Rc"], math.sqrt(2.0)),
            ("yPQd", p0, f_pos["D1L"], f_pos["dc3"], math.sqrt(2.0)),
        ])
    if has_Phi1:
        p10 = sl["Phi1"].start
        y_probes_full.extend([
            ("yu1_r", p10 + 1, f_pos["qL2"], f_pos["uc2"], math.sqrt(2.0)),
            ("yu1_i", p10 + 1, f_pos["qL2"], f_pos["uc2"], -1j * math.sqrt(2.0)),
            ("yn1_r", p10 + 1, f_pos["lL2"], f_pos["nuc2"], math.sqrt(2.0)),
            ("yn1_i", p10 + 1, f_pos["lL2"], f_pos["nuc2"], -1j * math.sqrt(2.0)),
        ])
    if has_Phi2:
        p20 = sl["Phi2"].start
        y_probes_full.extend([
            ("yu2_r", p20 + 1, f_pos["qL2"], f_pos["uc2"], math.sqrt(2.0)),
            ("yu2_i", p20 + 1, f_pos["qL2"], f_pos["uc2"], -1j * math.sqrt(2.0)),
            ("yn2_r", p20 + 1, f_pos["lL2"], f_pos["nuc2"], math.sqrt(2.0)),
            ("yn2_i", p20 + 1, f_pos["lL2"], f_pos["nuc2"], -1j * math.sqrt(2.0)),
        ])
    err_y1 = max(abs(b1_eng[IX[nm]] - (ref["dY1l"][a, j, k] * sc).real) for nm, a, j, k, sc in y_probes_full)
    err_y2 = max(abs(b2_eng[IX[nm]] - (ref["dY2l"][a, j, k] * sc).real) for nm, a, j, k, sc in y_probes_full)

    # Full scalar RG closure residual (excluding cosmological constant [ns,ns,ns,ns])
    mask = np.ones((ne, ne, ne, ne), dtype=bool)
    if include_relevant:
        mask[ns, ns, ns, ns] = False
    rec1 = (eng.basis_S_flat.T @ b1_eng[eng.sc_op_ix]).reshape(ne, ne, ne, ne)
    rec2 = (eng.basis_S_flat.T @ b2_eng[eng.sc_op_ix]).reshape(ne, ne, ne, ne)
    clos1 = float(np.max(np.abs(rec1[mask] - ref["dlam1l"][:ne, :ne, :ne, :ne][mask])))
    clos2 = float(np.max(np.abs(rec2[mask] - ref["dlam2l"][:ne, :ne, :ne, :ne][mask])))

    max_err = max(err_g1, err_g2, err_y1, err_y2, err_s1, err_s2, clos1, clos2)
    out = {
        "err_g1": err_g1, "err_g2": err_g2,
        "err_y1": err_y1, "err_y2": err_y2,
        "err_s1": err_s1, "err_s2": err_s2,
        "closure_s1": clos1, "closure_s2": clos2,
        "max_err": max_err,
    }
    if return_vectors:
        active_names = (
            ["g1", "g2", "g3"]
            + [nm for nm, *_ in y_probes_full]
            + [NAMES[int(i)] for i in eng.sc_op_ix]
        )
        eng1_vec = (
            [float(v) for v in b1_eng[:3]]
            + [float(b1_eng[IX[nm]]) for nm, *_ in y_probes_full]
            + [float(v) for v in b1_eng[eng.sc_op_ix]]
        )
        orc1_vec = (
            [float(v) for v in ref["dg1l"]]
            + [float((ref["dY1l"][a, j, k] * sc).real) for nm, a, j, k, sc in y_probes_full]
            + [float(v) for v in orc_s1]
        )
        eng2_vec = (
            [float(v) for v in b2_eng[:3]]
            + [float(b2_eng[IX[nm]]) for nm, *_ in y_probes_full]
            + [float(v) for v in b2_eng[eng.sc_op_ix]]
        )
        orc2_vec = (
            [float(v) for v in ref["dg2l"]]
            + [float((ref["dY2l"][a, j, k] * sc).real) for nm, a, j, k, sc in y_probes_full]
            + [float(v) for v in orc_s2]
        )
        out["raw_vectors"] = {
            "active_coupling_names": active_names,
            "test_state": {nm: float(x[IX[nm]]) for nm in active_names},
            "engine_beta_1loop": eng1_vec,
            "oracle_beta_1loop": orc1_vec,
            "engine_beta_2loop": eng2_vec,
            "oracle_beta_2loop": orc2_vec,
            "closure_s1": clos1,
            "closure_s2": clos2,
            "reported_max_err": max_err,
        }
    return out


def coverage_digest() -> str:
    """Deterministic SHA-256 fingerprint of the complete 2-loop C1a-N1 engine coverage."""
    phases = [
        (False, 0, 0, False, False, False),
        (True, 0, 0, False, False, False),
        (True, 2, 0, False, False, False),
        (True, 2, 2, False, False, False),
        (True, 2, 2, False, True, False),
        (True, 2, 2, True, True, False),
        (True, 2, 2, True, True, True),
    ]
    payload = {
        "reference": "Luo-Wang-Xiao hep-ph/0211440v3 + Machacek-Vaughn (full 2-loop tensor RGE)",
        "beta_orders": REQUIRED_BETA_ORDERS,
        "state_names": list(NAMES),
        "phases": [
            {
                "key": list(k),
                "b1": [round(v, 12) for v in get_engine(k, True).b1],
                "b2": [[round(v, 12) for v in row] for row in get_engine(k, True).b2],
                "n_sc_ops": get_engine(k, True).n_sc_ops,
                "n_orb": get_engine(k, True).n_orb,
            }
            for k in phases
        ],
    }
    return hashlib.sha256(
        json.dumps(payload, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()
    ).hexdigest()


# ---------------------------------------------------------------------------
# Exact 1-loop MS-bar finite threshold matching at mu = M_S (UOLEA-verified)
# ---------------------------------------------------------------------------
def singlet_threshold_matching(
    lH_eft: float,
    lHS: float,
    lS: float,
    M_S: float,
    mu_3: float,
    mu_HS: float,
) -> dict[str, float]:
    """Exact tree + 1-loop MS-bar threshold matching at mu = M_S (Ellis et al. 1706.07765).

    Potential in the broken singlet vacuum S = v_S + sigma:
      V = -m0^2 S^2/2 + lS S^4/4 + mu_3 S^3/6 + t_S S + (lHS S^2/2 + mu_HS S)|H|^2 + lH |H|^4
    with v_S = (-mu_3/2 - sqrt((mu_3/2)^2 + 8 lS M_S^2)) / (4 lS),
    m0^2 = lS v_S^2 + mu_3 v_S / 2, kappa_H = lHS v_S + mu_HS, kappa_3 = 6 lS v_S + mu_3.

    Returns exact tree and 1-loop finite shifts at mu = M_S (ln(M_S^2/mu^2) = 0),
    RG-verified against beta^{UV,1-loop} - beta^{EFT,1-loop} from mv_oracle.
    """
    v_true = (-mu_3 / 2.0 - math.sqrt((mu_3 / 2.0) ** 2 + 8.0 * lS * M_S ** 2)) / (4.0 * lS)
    m0_sq = lS * v_true ** 2 + 0.5 * mu_3 * v_true
    kH = lHS * v_true + mu_HS
    k3 = 6.0 * lS * v_true + mu_3
    ms2 = M_S * M_S

    delta_lH_tree = (kH * kH) / (2.0 * ms2)
    lH_uv_tree = lH_eft + delta_lH_tree

    # Exact UOLEA 1-loop hard-region matching at mu = M_S:
    # lH_UV(M_S) = lH_EFT(M_S) + delta_lH_tree + delta_lH_1loop
    rH = (kH * kH) / ms2
    r3H = (k3 * kH) / ms2
    delta_lH_1loop = (
        7.0 * lH_uv_tree * rH
        - 3.0 * lHS * rH
        + 1.5 * lS * rH
        + 0.5 * lHS * r3H
        - 0.25 * r3H * r3H
        + r3H * rH
        - 3.5 * rH * rH
    ) / L16

    # mH2_UV(M_S) - mH2_EFT(M_S) at mu = M_S
    delta_mH2_1loop = (0.5 * lHS * ms2 - 0.5 * k3 * kH + kH * kH) / L16

    # Singlet pole-to-MSbar self-energy shift M_{S,pole}^2 - m_S^2(M_S) at mu = M_S
    delta_mS2_1loop = -(
        3.0 * lS * ms2
        + 0.5 * (k3 * k3) * (2.0 - PI / math.sqrt(3.0))
        + 4.0 * (kH * kH)
    ) / L16

    # 1-loop singlet tadpole shift delta_tS_1loop = +k3 M_S^2 / (32 pi^2)
    delta_tS_1loop = (k3 * ms2) / (2.0 * L16)

    return {
        "v_true_GeV": v_true,
        "m0_sq_GeV2": m0_sq,
        "kappa_H_GeV": kH,
        "kappa_3_GeV": k3,
        "delta_lambda_H_tree": delta_lH_tree,
        "delta_lambda_H_1loop": delta_lH_1loop,
        "delta_mH2_1loop": delta_mH2_1loop,
        "delta_mS2_1loop": delta_mS2_1loop,
        "delta_tS_1loop": delta_tS_1loop,
    }


def measure_fermion_det_portal(y_pq: float, y_d1: float) -> dict[str, float]:
    """Measure the pure 1-loop fermion-determinant portal beta_{lHPQ} directly from the tensor engine."""
    eng = get_engine((True, 2, 2, True, False, False), include_relevant=False)
    x = np.zeros(NSTATE, dtype=float)
    x[IX["yPQ"]] = float(y_pq)
    x[IX["d12"]] = float(y_d1)
    b1, b2 = eng.eval_betas(x)
    val = float(b1[IX["lHPQ"]] / L16)
    expected = -12.0 * (y_pq ** 2) * (y_d1 ** 2) / L16
    return {
        "beta_lambda_HPQ_fermion_det": val,
        "expected_minus_12_ypq2_yd12_over_16pi2": expected,
        "two_loop_pure_yukawa_shift": float(b2[IX["lHPQ"]] / L16_2),
    }


# ---------------------------------------------------------------------------
# SM initial state matching at m_t (Buttazzo et al. 1307.3536 + MZ g1/g2 match)
# ---------------------------------------------------------------------------
@lru_cache(maxsize=64)
def sm_initial_state(kt: float = 0.0, ks: float = 0.0, kh: float = 0.0, rtol: float = 1e-11) -> tuple[float, np.ndarray]:
    """Exact SM 2-loop initial state at mu = m_t with g1, g2 matched at MZ."""
    mt = TOP + TOP_SIG * kt
    mh = HIGGS + HIGGS_SIG * kh
    alphas = ALPHAS + ALPHAS_SIG * ks
    das = (alphas - 0.1184) / 0.0007
    yt = 0.93690 + 0.00556 * (mt - 173.34) - 0.00042 * das
    lam = 0.12604 + 0.00206 * (mh - 125.15) - 0.00004 * (mt - 173.34)
    g3 = 1.1666 + 0.00314 * das - 0.00046 * (mt - 173.34)

    target = np.array([
        math.sqrt(4.0 * PI / AE_INV * 5.0 / (3.0 * (1.0 - SIN2))),
        math.sqrt(4.0 * PI / AE_INV / SIN2),
    ])
    sm_eng = get_engine((False, 0, 0, False, False, False), include_relevant=False)
    base = np.zeros(NSTATE, dtype=float)
    base[IX["g3"]] = g3
    base[IX["yt"]] = yt
    base[IX["d11"]] = 0.0156
    base[IX["ytau"]] = 0.0100
    base[IX["lH"]] = lam
    base[IX["mH2"]] = -0.5 * mh * mh

    def down(g12: np.ndarray) -> np.ndarray:
        x0 = base.copy()
        x0[0], x0[1] = g12
        sol = solve_ivp(sm_eng.rhs, (math.log(mt), math.log(MZ)), x0, method="DOP853", rtol=rtol, atol=rtol * 1e-3)
        return sol.y[:2, -1]

    g = target.copy()
    for _ in range(30):
        r = down(g) - target
        if np.max(np.abs(r)) < 1e-13:
            break
        jac = np.zeros((2, 2))
        for k in range(2):
            dg = np.zeros(2)
            dg[k] = 1e-7
            jac[:, k] = (down(g + dg) - down(g - dg)) / 2e-7
        g = g - np.linalg.solve(jac, r)
    else:
        raise RuntimeError("g1/g2 matching at MZ did not converge")
    x0 = base.copy()
    x0[0], x0[1] = g
    return mt, x0
