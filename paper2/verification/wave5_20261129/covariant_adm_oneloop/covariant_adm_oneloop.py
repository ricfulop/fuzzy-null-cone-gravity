#!/usr/bin/env python3
"""Covariant D = 4 - 2*eps (d = 3 + d_perp) ADM One-Loop Quantum Gravity Engine (W4-1-FIX).

Implements genuinely covariant 4D/d-dim regularization inside Paper II's reduced-TT
bar_gamma = exp(Q) ADM Hamiltonian (eliminating Wave 2's naive 3D spatial/Yukawa
cutoffs), with CPU smoke tests and CUDA GPU acceleration via Modal (--modal).

Key fixes over baseline W4-1:
  1. ADMJetND(d_dim=4, d_h4=3.0) subspace projection & curved_L trace consistency:
     when dh < d, apply_flat_TT projects strictly on [:dh, :dh] with 3D momentum
     (tr_{dh} P_{dh} = dh - 1 = 2, zero off-block projection) and curved_L uses
     I_{dh} and div_{dh}(W) on the physical [:dh, :dh] spatial block. Also adds
     genuine hv_5pol_4d (d_dim=4, d_h4=4.0) H5+H6 evaluation across boost_1.
  2. Test 1 tamper baseline fixed to mpv_scan[idx_use] (M_pv=2.5), matching the
     exact M_pv at which drop_mu, no_lichnerowicz, no_york, and no_R4 execute.
  3. Test 2 Pi^(1)(0) Panel 1 split at the r = |k_p| derivative cusp plus
     advanced asymptotic Richardson radii (R1, R2) = (1000.0, 2000.0) with
     pointwise PV summation (plus legacy unsplit (300, 500) comparison).
  4. Darboux metric Jacobian aligned everywhere:
     ln det G_Q = +(d/12) tr(Q^2), ln det M^{-1/2} = +(d/24) tr(Q^2),
     ln det M = -(d/12) tr(Q^2), with direct numerical metric verification d=3,4,5.
  5. Test 3 tightened collinear s_cut grid (12x24, sigma2=0.06), direct local
     0.15-ball CM pinch verification (+0.00668/m_IR), and clear nonuniform-constraint
     IR Coulomb-pole tamper diagnostics; Test 4 keeps i_eps=0.0 Route C baseline
     and adds i_eps=0.10 s-pole regularized diagnostics.
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import math
import os
import sys
import time
from typing import Any

import numpy as np
import torch

_HERE = os.path.dirname(os.path.abspath(__file__))
_REF_VERIF = os.path.abspath(os.path.join(_HERE, "..", ".."))
_REF_UNIFIED = os.path.join(_REF_VERIF, "unified_20261129")
_REF_BRIDGE = os.path.join(_REF_VERIF, "quantum_bridge")
for _p in (_REF_VERIF, _REF_UNIFIED, _REF_BRIDGE):
    if os.path.isdir(_p) and _p not in sys.path:
        sys.path.insert(0, _p)

_mask_modal = (
    "modal" not in sys.modules
    and "--modal" not in sys.argv
    and not any(k.startswith("MODAL_") for k in os.environ)
)
if _mask_modal:
    sys.modules["modal"] = None  # type: ignore[assignment]
try:
    import oneloop_4pt_amplitude as ref_amp  # noqa: E402
    import redteam_oneloop as rt  # noqa: E402
finally:
    if _mask_modal and sys.modules.get("modal") is None:
        sys.modules.pop("modal", None)


# =============================================================================
# 1. Exact D = 4 - 2*eps (d = 3 + d_perp) Tensor Algebra & TT Mode Bases
# =============================================================================

def build_d_dim_tt_modes(
    q3: torch.Tensor,
    mu: float,
    d_dim: float,
    scheme: str,
) -> torch.Tensor:
    """Build internal TT polarization tensors in R^4 for loop momentum q4 = (q3, mu).

    Schemes:
      - 'fdh_2pol': D_s = 4 spacetime dims (2 TT modes perp to q3, embedded in 4x4)
      - 'hv_5pol_4d': d = 4 spatial dims (5 TT modes perp to q4 = (q3, mu))
    """
    B = q3.shape[0]
    dev = q3.device
    q3_r = q3.real
    qn = torch.linalg.norm(q3_r, dim=-1, keepdim=True).clamp(min=1e-30)
    qh = q3_r / qn
    ref_x = torch.zeros_like(qh)
    ref_x[..., 0] = 1.0
    ref_y = torch.zeros_like(qh)
    ref_y[..., 1] = 1.0
    ref = torch.where((qh[..., 0].abs() < 0.9).unsqueeze(-1), ref_x, ref_y)
    e1_3 = torch.linalg.cross(qh, ref, dim=-1)
    e1_3 = e1_3 / torch.linalg.norm(e1_3, dim=-1, keepdim=True).clamp(min=1e-30)
    e2_3 = torch.linalg.cross(qh, e1_3, dim=-1)

    z1 = torch.zeros((B, 1), dtype=torch.float64, device=dev)
    e1 = torch.cat([e1_3, z1], dim=-1)
    e2 = torch.cat([e2_3, z1], dim=-1)

    inv_s2 = 1.0 / math.sqrt(2.0)

    def sym(a: torch.Tensor, b: torch.Tensor) -> torch.Tensor:
        return (a.unsqueeze(-1) * b.unsqueeze(-2) + b.unsqueeze(-1) * a.unsqueeze(-2)) * inv_s2

    def sq(a: torch.Tensor) -> torch.Tensor:
        return a.unsqueeze(-1) * a.unsqueeze(-2)

    m1 = (sq(e1) - sq(e2)) * inv_s2
    m2 = sym(e1, e2)
    if scheme == "fdh_2pol":
        return torch.stack([m1, m2], dim=1).to(torch.complex128)
    if scheme == "hv_5pol_4d":
        w = torch.sqrt((q3_r * q3_r).sum(dim=-1, keepdim=True) + mu * mu)
        e3 = torch.cat([(float(mu) / w) * qh, -qn / w], dim=-1)
        m3 = sym(e1, e3)
        m4 = sym(e2, e3)
        m5 = (sq(e1) + sq(e2) - 2.0 * sq(e3)) / math.sqrt(6.0)
        return torch.stack([m1, m2, m3, m4, m5], dim=1).to(torch.complex128)
    raise ValueError(f"Unknown scheme: {scheme}")


def build_full_ddim_tt_basis(q_d: torch.Tensor) -> torch.Tensor:
    """Exact orthonormal TT tensor basis of size (d+1)*(d-2)//2 for integer d >= 3."""
    B, d = q_d.shape
    dev = q_d.device
    n_pol = (d + 1) * (d - 2) // 2
    q_r = q_d.real
    qn = torch.linalg.norm(q_r, dim=-1, keepdim=True).clamp(min=1e-30)
    qh = q_r / qn
    sign = torch.where(qh[:, -1] >= 0.0, 1.0, -1.0)
    u = qh.clone()
    u[:, -1] = u[:, -1] + sign
    u_n2 = (u * u).sum(dim=-1, keepdim=True).clamp(min=1e-30)
    H = (
        torch.eye(d, dtype=torch.float64, device=dev).unsqueeze(0).expand(B, d, d)
        - (2.0 / u_n2.unsqueeze(-1)) * (u.unsqueeze(-1) * u.unsqueeze(-2))
    )
    E_perp = H[:, :, : d - 1]
    modes = []
    inv_s2 = 1.0 / math.sqrt(2.0)
    for i in range(d - 1):
        for j in range(i + 1, d - 1):
            ei, ej = E_perp[:, :, i], E_perp[:, :, j]
            modes.append((ei.unsqueeze(-1) * ej.unsqueeze(-2) + ej.unsqueeze(-1) * ei.unsqueeze(-2)) * inv_s2)
    for m in range(1, d - 1):
        norm = 1.0 / math.sqrt(m * (m + 1))
        mat = torch.zeros((B, d, d), dtype=torch.float64, device=dev)
        for a in range(m):
            ea = E_perp[:, :, a]
            mat = mat + ea.unsqueeze(-1) * ea.unsqueeze(-2)
        em = E_perp[:, :, m]
        mat = mat - m * (em.unsqueeze(-1) * em.unsqueeze(-2))
        modes.append(mat * norm)
    out = torch.stack(modes, dim=1).to(torch.complex128)
    assert out.shape == (B, n_pol, d, d)
    return out


def build_sector_modes_in_d(q3: torch.Tensor, mu: float, d_dim: int, sec: str) -> torch.Tensor:
    """Exact orthogonal O(d-4) sectors S (5 or 6 modes), V (3 modes), A (1 mode) in R^d."""
    B = q3.shape[0]
    dev = q3.device
    q3_r = q3.real
    qn = torch.linalg.norm(q3_r, dim=-1, keepdim=True).clamp(min=1e-30)
    qh = q3_r / qn
    ref_x = torch.zeros_like(qh)
    ref_x[..., 0] = 1.0
    ref_y = torch.zeros_like(qh)
    ref_y[..., 1] = 1.0
    ref = torch.where((qh[..., 0].abs() < 0.9).unsqueeze(-1), ref_x, ref_y)
    e1_3 = torch.linalg.cross(qh, ref, dim=-1)
    e1_3 = e1_3 / torch.linalg.norm(e1_3, dim=-1, keepdim=True).clamp(min=1e-30)
    e2_3 = torch.linalg.cross(qh, e1_3, dim=-1)
    w = torch.sqrt((q3_r * q3_r).sum(dim=-1, keepdim=True) + mu * mu)
    z_rest = torch.zeros((B, d_dim - 4), dtype=torch.float64, device=dev)
    e1 = torch.cat([e1_3, torch.zeros((B, 1), dtype=torch.float64, device=dev), z_rest], dim=-1)
    e2 = torch.cat([e2_3, torch.zeros((B, 1), dtype=torch.float64, device=dev), z_rest], dim=-1)
    e3 = torch.cat([(float(mu) / w) * qh, -qn / w, z_rest], dim=-1)

    inv_s2 = 1.0 / math.sqrt(2.0)
    inv_s6 = 1.0 / math.sqrt(6.0)

    def sym(a: torch.Tensor, b: torch.Tensor) -> torch.Tensor:
        return (a.unsqueeze(-1) * b.unsqueeze(-2) + b.unsqueeze(-1) * a.unsqueeze(-2)) * inv_s2

    def sq(a: torch.Tensor) -> torch.Tensor:
        return a.unsqueeze(-1) * a.unsqueeze(-2)

    if sec == "S":
        modes = [
            (sq(e1) - sq(e2)) * inv_s2,
            sym(e1, e2),
            sym(e1, e3),
            sym(e2, e3),
            (sq(e1) + sq(e2) - 2.0 * sq(e3)) * inv_s6,
        ]
        delta = d_dim - 4
        if delta > 0:
            P4 = sq(e1) + sq(e2) + sq(e3)
            Pperp = torch.zeros((B, d_dim, d_dim), dtype=torch.float64, device=dev)
            for idx_p in range(4, d_dim):
                Pperp[:, idx_p, idx_p] = 1.0
            alpha = math.sqrt(delta / (3.0 * (d_dim - 1.0)))
            beta = -math.sqrt(3.0 / (delta * (d_dim - 1.0)))
            modes.append(alpha * P4 + beta * Pperp)
        return torch.stack(modes, dim=1).to(torch.complex128)
    if sec == "V":
        e4 = torch.zeros((B, d_dim), dtype=torch.float64, device=dev)
        e4[:, 4] = 1.0
        return torch.stack([sym(e1, e4), sym(e2, e4), sym(e3, e4)], dim=1).to(torch.complex128)
    if sec == "A":
        e4 = torch.zeros((B, d_dim), dtype=torch.float64, device=dev)
        e4[:, 4] = 1.0
        e5 = torch.zeros((B, d_dim), dtype=torch.float64, device=dev)
        e5[:, 5] = 1.0
        return ((sq(e4) - sq(e5)) * inv_s2).unsqueeze(1).to(torch.complex128)
    raise ValueError(f"Unknown sector: {sec}")


def _C_d(k: torch.Tensor, M: torch.Tensor) -> torch.Tensor:
    return 1j * (
        k[..., None, :, None] * M[..., :, None, :]
        + k[..., None, None, :] * M.transpose(-1, -2)[..., :, :, None]
        - k[..., :, None, None] * M[..., None, :, :]
    )


def _mul_MG_d(M: torch.Tensor, G: torch.Tensor) -> torch.Tensor:
    d = M.shape[-1]
    sh = G.shape
    return torch.matmul(M, G.reshape(*sh[:-3], d, d * d)).reshape(
        *torch.broadcast_shapes(M.shape[:-2], sh[:-3]), d, d, d
    )


def _con_MGG_d(M: torch.Tensor, A: torch.Tensor, B: torch.Tensor) -> torch.Tensor:
    d = M.shape[-1]
    Bt = B.transpose(-3, -2)
    bsh = Bt.shape
    MB = torch.matmul(M, Bt.reshape(*bsh[:-3], d, d * d)).reshape(
        *torch.broadcast_shapes(M.shape[:-2], bsh[:-3]), d, d, d
    )
    return (MB * A.transpose(-3, -2).transpose(-2, -1)).sum(dim=(-3, -2, -1))


def eval_H3_d(Qs: list[torch.Tensor], ks: list[torch.Tensor]) -> torch.Tensor:
    """Exact d-dimensional cubic ADM vertex D^3 H_3[Q0, Q1, Q2]."""
    G1 = [0.5 * _C_d(ks[i], Qs[i]) for i in range(3)]
    G2 = {}
    for b in range(3):
        for c in range(3):
            if b != c:
                G2[(b, c)] = -_mul_MG_d(Qs[b], G1[c]) + 0.25 * _C_d(
                    ks[b] + ks[c], torch.matmul(Qs[b], Qs[c])
                )
    tot = None
    for a, b, c in itertools.permutations(range(3)):
        L3 = (
            2.0 * (G1[a] * G2[(b, c)].transpose(-3, -1)).sum(dim=(-3, -2, -1))
            - _con_MGG_d(Qs[a], G1[b], G1[c])
        )
        tot = (-2.0 * L3) if tot is None else (tot - 2.0 * L3)
    return tot


def eval_H4_d_sym(
    Qs: list[torch.Tensor],
    Ps: list[torch.Tensor],
    ks: list[torch.Tensor],
    d_h4: float,
    include_R4: bool = True,
    include_comm: bool = True,
    include_lichnerowicz: bool = True,
    include_york: bool = True,
    mu_constraint_sq: float = 0.0,
    nonuniform_constraints_mu0: bool = False,
) -> torch.Tensor:
    """Exact d-dimensional quartic ADM vertex D^4 H_4[(Q,P)_0..3] with tamper toggles.

    When ks carries internal momentum q_d = (q_3, mu), loop-dependent channels
    K = k_ext +/- q_d satisfy K^2 = |K_3|^2 + mu^2 automatically.
    If nonuniform_constraints_mu0=True, the extra-dim component is stripped from
    constraint denominators K^2 -> |K_{0:3}|^2 to test noncovariant IR failure.
    """
    dev = Qs[0].device
    G1 = [0.5 * _C_d(ks[i], Qs[i]) for i in range(4)]
    out_shape = torch.broadcast_shapes(
        *(Q.shape[:-2] for Q in Qs), *(P.shape[:-2] for P in Ps), *(k.shape[:-1] for k in ks)
    )
    total = torch.zeros(out_shape, dtype=torch.complex128, device=dev)
    pairs_6 = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
    Q_sym, C_pair, G2_sym = {}, {}, {}
    for i, j in pairs_6:
        Qs_ij = torch.matmul(Qs[i], Qs[j]) + torch.matmul(Qs[j], Qs[i])
        Cij = _C_d(ks[i] + ks[j], Qs_ij)
        G2ij = -_mul_MG_d(Qs[i], G1[j]) - _mul_MG_d(Qs[j], G1[i]) + 0.25 * Cij
        Q_sym[(i, j)] = Q_sym[(j, i)] = Qs_ij
        C_pair[(i, j)] = C_pair[(j, i)] = Cij
        G2_sym[(i, j)] = G2_sym[(j, i)] = G2ij

    if include_R4:
        h4_R4 = torch.zeros(out_shape, dtype=torch.complex128, device=dev)
        for a in range(4):
            b, c, d_i = [x for x in range(4) if x != a]
            Q3_sym = (
                torch.matmul(Q_sym[(b, c)], Qs[d_i])
                + torch.matmul(Q_sym[(c, d_i)], Qs[b])
                + torch.matmul(Q_sym[(d_i, b)], Qs[c])
            )
            G3_sym = (
                0.5 * (_mul_MG_d(Q_sym[(b, c)], G1[d_i]) + _mul_MG_d(Q_sym[(c, d_i)], G1[b]) + _mul_MG_d(Q_sym[(d_i, b)], G1[c]))
                - 0.25 * (_mul_MG_d(Qs[b], C_pair[(c, d_i)]) + _mul_MG_d(Qs[c], C_pair[(d_i, b)]) + _mul_MG_d(Qs[d_i], C_pair[(b, c)]))
                + (1.0 / 12.0) * _C_d(ks[b] + ks[c] + ks[d_i], Q3_sym)
            )
            h4_R4 = h4_R4 - 4.0 * (G1[a] * G3_sym.transpose(-3, -1)).sum(dim=(-3, -2, -1))
        for (i, j), (m, n) in (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))):
            h4_R4 = h4_R4 - 4.0 * (G2_sym[(i, j)] * G2_sym[(m, n)].transpose(-3, -1)).sum(dim=(-3, -2, -1))
            h4_R4 = h4_R4 - 2.0 * (_con_MGG_d(Q_sym[(i, j)], G1[m], G1[n]) + _con_MGG_d(Q_sym[(m, n)], G1[i], G1[j]))
        for c_i, d_i in pairs_6:
            a_i, b_i = [x for x in range(4) if x not in (c_i, d_i)]
            h4_R4 = h4_R4 + 4.0 * (
                _con_MGG_d(Qs[a_i], G1[b_i], G2_sym[(c_i, d_i)]) + _con_MGG_d(Qs[b_i], G1[a_i], G2_sym[(c_i, d_i)])
            )
        total = total + h4_R4

    if include_comm:
        comm_ab = {(a, b): torch.matmul(Qs[a], Ps[b]) - torch.matmul(Ps[b], Qs[a]) for a in range(4) for b in range(4) if a != b}
        for a in range(4):
            for b in range(4):
                if b == a:
                    continue
                for c in range(a + 1, 4):
                    if c == b:
                        continue
                    d_i = 6 - a - b - c
                    total = total + (1.0 / 12.0) * (comm_ab[(a, b)] * comm_ab[(c, d_i)].transpose(-1, -2)).sum(dim=(-2, -1))

    if not (include_lichnerowicz or include_york):
        return total

    c_RR = (d_h4 - 2.0) / (d_h4 - 1.0)
    c_PR = d_h4 / (4.0 * (d_h4 - 1.0))
    c_PP = -(3.0 * d_h4 - 2.0) / (16.0 * (d_h4 - 1.0))
    c_york_long = (d_h4 - 2.0) / (2.0 * (d_h4 - 1.0))

    def R2_sym(i: int, j: int) -> torch.Tensor:
        kab = ks[i] + ks[j]
        t1 = 1j * (kab * G2_sym[(i, j)].diagonal(dim1=-2, dim2=-1).sum(dim=-1)).sum(dim=-1)
        kGj = (ks[j].unsqueeze(-1).unsqueeze(-1) * G1[j]).sum(dim=-3)
        kGi = (ks[i].unsqueeze(-1).unsqueeze(-1) * G1[i]).sum(dim=-3)
        t2 = -1j * ((Qs[i] * kGj).sum(dim=(-2, -1)) + (Qs[j] * kGi).sum(dim=(-2, -1)))
        t3 = -2.0 * (G1[i] * G1[j].transpose(-3, -1)).sum(dim=(-3, -2, -1))
        return t1 + t2 + t3

    def v_sym(i: int, j: int) -> torch.Tensor:
        def v1(Q1, k1, P2, k2):
            k1P2 = (k1.unsqueeze(-1) * P2).sum(dim=-2)
            t1 = (k1P2.unsqueeze(-1) * Q1).sum(dim=-2)
            t2 = -(P2 * Q1).sum(dim=(-2, -1)).unsqueeze(-1) * k1
            Q1k2 = (Q1 * k2.unsqueeze(-2)).sum(dim=-1)
            t3 = -(P2 * Q1k2.unsqueeze(-2)).sum(dim=-1)
            return 0.5j * (t1 + t2 + t3)

        return v1(Qs[i], ks[i], Ps[j], ks[j]) + v1(Qs[j], ks[j], Ps[i], ks[i])

    for (i, j), (m, n) in (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))):
        K = ks[i] + ks[j]
        if nonuniform_constraints_mu0:
            K2 = (K[..., :3] * K[..., :3]).sum(dim=-1)
        else:
            K2 = (K * K).sum(dim=-1) + mu_constraint_sq
        nz = K2.abs() > 1e-20
        inv_K2 = torch.where(nz, 1.0 / torch.where(nz, K2, torch.ones_like(K2)), torch.zeros_like(K2))
        if include_lichnerowicz:
            R2_ij, R2_mn = R2_sym(i, j), R2_sym(m, n)
            P2_ij = 2.0 * (Ps[i] * Ps[j]).sum(dim=(-2, -1))
            P2_mn = 2.0 * (Ps[m] * Ps[n]).sum(dim=(-2, -1))
            total = total + (c_RR * R2_ij * R2_mn + c_PR * (P2_ij * R2_mn + P2_mn * R2_ij) + c_PP * P2_ij * P2_mn) * inv_K2
        if include_york:
            v_ij, v_mn = v_sym(i, j), v_sym(m, n)
            vv = (v_ij * v_mn).sum(dim=-1)
            Kv_ij, Kv_mn = (K * v_ij).sum(dim=-1), (K * v_mn).sum(dim=-1)
            total = total + 2.0 * (vv - c_york_long * Kv_ij * Kv_mn * inv_K2) * inv_K2
    return total


# =============================================================================
# 2. Covariant d-Dim 1-Loop Propagator Traces & Full H3+H4 Evaluator
# =============================================================================

def _prop_residues(w: torch.Tensor, n_pol: int) -> tuple[torch.Tensor, torch.Tensor]:
    B = w.shape[0]
    dev = w.device
    inv_2w = 0.5 / w
    AU = torch.zeros((B, 2 * n_pol, 2 * n_pol), dtype=torch.complex128, device=dev)
    AL = torch.zeros((B, 2 * n_pol, 2 * n_pol), dtype=torch.complex128, device=dev)
    hi = torch.tensor(0.5j, dtype=torch.complex128, device=dev)
    hw = 0.5 * w.to(torch.complex128)
    idx = torch.arange(n_pol, device=dev)
    AU[:, idx, idx] = inv_2w.unsqueeze(-1)
    AU[:, idx, n_pol + idx] = hi
    AU[:, n_pol + idx, idx] = -hi
    AU[:, n_pol + idx, n_pol + idx] = hw.unsqueeze(-1)
    AL[:, idx, idx] = -inv_2w.unsqueeze(-1)
    AL[:, idx, n_pol + idx] = hi
    AL[:, n_pol + idx, idx] = -hi
    AL[:, n_pol + idx, n_pol + idx] = -hw.unsqueeze(-1)
    return AU, AL


def _topt_scalar_k4_dev(Es: list[torch.Tensor], ws: list[torch.Tensor]) -> torch.Tensor:
    """Device-aware exact 4-propagator time-ordered perturbation scalar integral."""
    return ref_amp.topt_scalar_k4(Es, ws)


def _trace_k2(
    E1: torch.Tensor, w1: torch.Tensor, B1: torch.Tensor,
    E2: torch.Tensor, w2: torch.Tensor, B2: torch.Tensor,
    n_pol: int,
) -> torch.Tensor:
    u1, l1 = -E1 - w1, -E1 + w1
    u2, l2 = -E2 - w2, -E2 + w2
    AU1, AL1 = _prop_residues(w1, n_pol)
    AU2, AL2 = _prop_residues(w2, n_pol)
    return (
        torch.einsum("bij,bjk,bkl,bli->b", AU1, B1, AL2, B2) * (1j / (u1 - l2))
        + torch.einsum("bij,bjk,bkl,bli->b", AL1, B1, AU2, B2) * (1j / (u2 - l1))
    )


def _trace_k3(
    Es_l: list[torch.Tensor], ws_l: list[torch.Tensor], Bs_l: list[torch.Tensor], n_pol: int
) -> torch.Tensor:
    us = [-E - w for E, w in zip(Es_l, ws_l)]
    ls = [-E + w for E, w in zip(Es_l, ws_l)]
    AUs, ALs = zip(*(_prop_residues(w, n_pol) for w in ws_l))
    MU = [torch.matmul(AUs[a], Bs_l[a]) for a in range(3)]
    ML = [torch.matmul(ALs[a], Bs_l[a]) for a in range(3)]
    B = ws_l[0].shape[0]
    tot = torch.zeros(B, dtype=torch.complex128, device=ws_l[0].device)
    for bits in range(1, 7):
        u_idx = [a for a in range(3) if (bits >> a) & 1]
        l_idx = [a for a in range(3) if not ((bits >> a) & 1)]
        M = [MU[a] if ((bits >> a) & 1) else ML[a] for a in range(3)]
        tr = torch.einsum("bij,bjk,bki->b", M[0], M[1], M[2])
        if len(u_idx) == 1:
            u = us[u_idx[0]]
            fac = 1j / ((u - ls[l_idx[0]]) * (u - ls[l_idx[1]]))
        else:
            l = ls[l_idx[0]]
            fac = -1j / ((us[u_idx[0]] - l) * (us[u_idx[1]] - l))
        tot = tot + tr * fac
    return tot


def _ext_4pt_tensors_4d(
    p4: list[np.ndarray], hels: tuple[int, ...], device: torch.device
) -> tuple[list[torch.Tensor], list[torch.Tensor], list[torch.Tensor], list[torch.Tensor], Any]:
    ev_tmp = ref_amp.ADMOneLoop4PtEvaluator(p4, hels, m_ir=0.0)
    Es = [torch.tensor(complex(p[0]), dtype=torch.complex128, device=device) for p in p4]
    Qs, Ps, ks = [], [], []
    for p, h in zip(p4, hels):
        Q3 = ref_amp.spatial_tt_pol(p, h)[0]
        Q4 = np.zeros((4, 4), dtype=np.complex128)
        Q4[:3, :3] = Q3
        Q4_t = torch.tensor(Q4, dtype=torch.complex128, device=device)
        Qs.append(Q4_t)
        Ps.append(-1j * complex(p[0]) * Q4_t)
        k4 = np.zeros(4, dtype=np.complex128)
        k4[:3] = p[1:]
        ks.append(torch.tensor(k4, dtype=torch.complex128, device=device))
    return Es, Qs, Ps, ks, ev_tmp


def eval_adm_4d(
    p4: list[np.ndarray],
    hels: tuple[int, ...],
    l_vec: torch.Tensor,
    mu: float,
    scheme: str = "fdh_2pol",
    d_h4: float | None = None,
    include_R4: bool = True,
    include_comm: bool = True,
    include_lichnerowicz: bool = True,
    include_york: bool = True,
    nonuniform_constraints_mu0: bool = False,
    i_eps: float = 0.0,
) -> dict[str, torch.Tensor]:
    """Evaluate Paper II's covariant d-dim (q3, mu) H3+H4 1-loop integrand on CPU or CUDA GPU."""
    dev = l_vec.device
    B = l_vec.shape[0]
    n_pol = 2 if scheme == "fdh_2pol" else 5
    d_h4_val = (3.0 if scheme == "fdh_2pol" else 4.0) if d_h4 is None else float(d_h4)
    Es, Qs, Ps, ks, ev_tmp = _ext_4pt_tensors_4d(p4, hels, dev)

    l_c = l_vec.to(dtype=torch.complex128, device=dev)
    line_cache: dict[int, tuple[torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor]] = {}

    def get_line(mask: int):
        if mask not in line_cache:
            E_sh = torch.zeros((), dtype=torch.complex128, device=dev)
            k_sh3 = torch.zeros(3, dtype=torch.complex128, device=dev)
            for r in range(4):
                if mask & (1 << r):
                    E_sh = E_sh + Es[r]
                    k_sh3 = k_sh3 + ks[r][:3]
            q3 = l_c + k_sh3.view(1, 3)
            q4 = torch.cat([q3, torch.full((B, 1), float(mu), dtype=torch.complex128, device=dev)], dim=-1)
            w = torch.sqrt((q3 * q3).sum(dim=-1) + mu * mu)
            if i_eps != 0.0:
                w = w - 1j * i_eps
            Bq = build_d_dim_tt_modes(q3, mu, d_h4_val, scheme)
            line_cache[mask] = (E_sh.expand(B), q4, w, Bq)
        return line_cache[mask]

    def H3_block(Qe, ke, Ba, qa, Bb, qb):
        return eval_H3_d(
            [Qe.view(1, 1, 1, 4, 4), Ba.unsqueeze(2), Bb.unsqueeze(1)],
            [ke.view(1, 1, 1, 4), qa.view(B, 1, 1, 4), qb.view(B, 1, 1, 4)],
        )

    def H4_block(Q1, P1, k1, Q2, P2, k2, Ba, qa, Bb, qb):
        Z = torch.zeros_like(Ba)
        return eval_H4_d_sym(
            [
                Q1.view(1, 1, 1, 4, 4),
                Q2.view(1, 1, 1, 4, 4),
                torch.cat([Ba, Z], dim=1).unsqueeze(2),
                torch.cat([Bb, Z], dim=1).unsqueeze(1),
            ],
            [
                P1.view(1, 1, 1, 4, 4),
                P2.view(1, 1, 1, 4, 4),
                torch.cat([Z, Ba], dim=1).unsqueeze(2),
                torch.cat([Z, Bb], dim=1).unsqueeze(1),
            ],
            [k1.view(1, 1, 1, 4), k2.view(1, 1, 1, 4), qa.view(B, 1, 1, 4), qb.view(B, 1, 1, 4)],
            d_h4=d_h4_val,
            include_R4=include_R4,
            include_comm=include_comm,
            include_lichnerowicz=include_lichnerowicz,
            include_york=include_york,
            nonuniform_constraints_mu0=nonuniform_constraints_mu0,
        )

    h3_c, h4_c = {}, {}

    def get_H3_small(r: int, mi: int, mo: int):
        key = (r, mi, mo)
        if key not in h3_c:
            _, qi, _, Bi = get_line(mi)
            _, qo, _, Bo = get_line(mo)
            h3_c[key] = H3_block(Qs[r], ks[r], Bi, qi, Bo, -qo)
        return h3_c[key]

    def get_H3_big(r: int, mi: int, mo: int):
        M = torch.zeros((B, 2 * n_pol, 2 * n_pol), dtype=torch.complex128, device=dev)
        M[:, :n_pol, :n_pol] = get_H3_small(r, mi, mo)
        return M

    def get_H4_big(pair: tuple[int, ...], mi: int, mo: int):
        r1, r2 = min(pair), max(pair)
        key = ((r1, r2), mi, mo)
        if key not in h4_c:
            _, qi, _, Bi = get_line(mi)
            _, qo, _, Bo = get_line(mo)
            h4_c[key] = H4_block(Qs[r1], Ps[r1], ks[r1], Qs[r2], Ps[r2], ks[r2], Bi, qi, Bo, -qo)
        return h4_c[key]

    box_val = torch.zeros(B, dtype=torch.complex128, device=dev)
    for (o0, o1, o2, o3), w_cls in ev_tmp.box_orders:
        m0 = 0
        m1 = 1 << o0
        m2 = m1 | (1 << o1)
        m3 = m2 | (1 << o2)
        E0, _, w0, _ = get_line(m0)
        E1, _, w1, _ = get_line(m1)
        E2, _, w2, _ = get_line(m2)
        E3, _, w3, _ = get_line(m3)
        C0 = get_H3_small(o0, m0, m1)
        C1 = get_H3_small(o1, m1, m2)
        C2 = get_H3_small(o2, m2, m3)
        C3 = get_H3_small(o3, m3, m0)
        tr = torch.einsum("bij,bjk,bkl,bli->b", C0, C1, C2, C3)
        J4 = _topt_scalar_k4_dev([E0, E1, E2, E3], [w0, w1, w2, w3])
        box_val = box_val + w_cls * tr * J4

    tri_val = torch.zeros(B, dtype=torch.complex128, device=dev)
    for S0, S1, S2 in ev_tmp.tri_classes:
        m0 = 0
        m1 = sum(1 << r for r in S0)
        m2 = m1 | sum(1 << r for r in S1)
        E0, _, w0, _ = get_line(m0)
        E1, _, w1, _ = get_line(m1)
        E2, _, w2, _ = get_line(m2)
        B0 = get_H3_big(S0[0], m0, m1) if len(S0) == 1 else get_H4_big(S0, m0, m1)
        B1 = get_H3_big(S1[0], m1, m2) if len(S1) == 1 else get_H4_big(S1, m1, m2)
        B2 = get_H3_big(S2[0], m2, m0) if len(S2) == 1 else get_H4_big(S2, m2, m0)
        tri_val = tri_val - 0.5 * _trace_k3([E0, E1, E2], [w0, w1, w2], [B0, B1, B2], n_pol)

    bub_val = torch.zeros(B, dtype=torch.complex128, device=dev)
    for (S0, S1), w_cls in ev_tmp.bub_classes:
        m0 = 0
        m1 = (1 << S0[0]) | (1 << S0[1])
        E0, _, w0, _ = get_line(m0)
        E1, _, w1, _ = get_line(m1)
        B0 = get_H4_big(S0, m0, m1)
        B1 = get_H4_big(S1, m1, m0)
        bub_val = bub_val + w_cls * _trace_k2(E0, w0, B0, E1, w1, B1, n_pol)

    vert_1pr = torch.zeros(B, dtype=torch.complex128, device=dev)
    self_1pr = torch.zeros(B, dtype=torch.complex128, device=dev)
    E0, q0, w0, B0_tt = get_line(0)
    Z44 = torch.zeros((4, 4), dtype=torch.complex128, device=dev)
    for ch in ev_tmp.ch_data:
        (i, j), (m_leg, n_leg) = ch["pair"]
        m_ij = (1 << i) | (1 << j)
        m_mn = (1 << m_leg) | (1 << n_leg)
        P_vec3 = ch["P_vec"].to(dev)
        P_sq = ch["P_sq"].to(dev)
        B_P3 = ch["B_P"].to(dev)
        JL_pol = ch["JL_pol"].to(dev)
        JR_pol = ch["JR_pol"].to(dev)
        Q_eff_R = torch.zeros((4, 4), dtype=torch.complex128, device=dev)
        Q_eff_L = torch.zeros((4, 4), dtype=torch.complex128, device=dev)
        Q_eff_R[:3, :3] = JL_pol[0] * B_P3[0] + JL_pol[1] * B_P3[1]
        Q_eff_L[:3, :3] = JR_pol[0] * B_P3[0] + JR_pol[1] * B_P3[1]
        P_vec4 = torch.zeros(4, dtype=torch.complex128, device=dev)
        P_vec4[:3] = P_vec3
        is_s_ch = (m_ij == 3)
        left_pair = (Q_eff_L, -P_vec4, m_ij, 0, i, j) if is_s_ch else (Q_eff_L, -P_vec4, 0, m_mn, i, j)
        for Q_off, k_off, m_start, m_after, la, lb in ((Q_eff_R, +P_vec4, 0, m_ij, m_leg, n_leg), left_pair):
            E_st, q_st, w_st, B_st_tt = get_line(m_start)
            E_af, q_af, w_af, B_af_tt = get_line(m_after)
            C_off = H3_block(Q_off, k_off, B_st_tt, q_st, B_af_tt, -q_af)
            B_off = torch.zeros((B, 2 * n_pol, 2 * n_pol), dtype=torch.complex128, device=dev)
            B_off[:, :n_pol, :n_pol] = C_off
            for x_leg, y_leg in ((la, lb), (lb, la)):
                m_mid = m_after | (1 << x_leg)
                E_mid, _, w_mid, _ = get_line(m_mid)
                Bx = get_H3_big(x_leg, m_after, m_mid)
                By = get_H3_big(y_leg, m_mid, m_start)
                vert_1pr = vert_1pr + (0.5 / P_sq) * _trace_k3([E_st, E_af, E_mid], [w_st, w_af, w_mid], [B_off, Bx, By], n_pol)
            Bab = get_H4_big((la, lb), m_after, m_start)
            vert_1pr = vert_1pr - (0.5 / P_sq) * _trace_k2(E_st, w_st, B_off, E_af, w_af, Bab, n_pol)
            for x_leg, y_leg in ((la, lb), (lb, la)):
                m_ox = m_after | (1 << x_leg)
                E_ox, q_ox, w_ox, B_ox_tt = get_line(m_ox)
                B_ox = H4_block(Q_off, Z44, k_off, Qs[x_leg], Ps[x_leg], ks[x_leg], B_st_tt, q_st, B_ox_tt, -q_ox)
                By = get_H3_big(y_leg, m_ox, m_start)
                vert_1pr = vert_1pr - (0.5 / P_sq) * _trace_k2(E_st, w_st, B_ox, E_ox, w_ox, By, n_pol)

        sb_specs = (
            ((Q_eff_R, +P_vec4, Q_eff_L, -P_vec4, m_ij, 0.5),)
            if is_s_ch
            else ((Q_eff_R, +P_vec4, Q_eff_L, -P_vec4, m_ij, 0.25), (Q_eff_L, -P_vec4, Q_eff_R, +P_vec4, m_mn, 0.25))
        )
        for Qa_s, ka_s, Qb_s, kb_s, m_other, w_sb in sb_specs:
            E_ot, q_ot, w_ot, B_ot_tt = get_line(m_other)
            CL_s = H3_block(Qa_s, ka_s, B0_tt, q0, B_ot_tt, -q_ot)
            CR_s = H3_block(Qb_s, kb_s, B_ot_tt, q_ot, B0_tt, -q0)
            BL_s = torch.zeros((B, 2 * n_pol, 2 * n_pol), dtype=torch.complex128, device=dev)
            BR_s = torch.zeros((B, 2 * n_pol, 2 * n_pol), dtype=torch.complex128, device=dev)
            BL_s[:, :n_pol, :n_pol] = CL_s
            BR_s[:, :n_pol, :n_pol] = CR_s
            self_1pr = self_1pr + (w_sb / (P_sq * P_sq)) * _trace_k2(E0, w0, BL_s, E_ot, w_ot, BR_s, n_pol)
        B_tad = H4_block(Q_eff_R, Z44, +P_vec4, Q_eff_L, Z44, -P_vec4, B0_tt, q0, B0_tt, -q0)
        qq = B_tad[:, :n_pol, :n_pol].diagonal(dim1=-2, dim2=-1).sum(dim=-1)
        pp = B_tad[:, n_pol:, n_pol:].diagonal(dim1=-2, dim2=-1).sum(dim=-1)
        tad_k1 = (0.5j / w0) * (qq + (w0 * w0) * pp)
        self_1pr = self_1pr - (0.5 / (P_sq * P_sq)) * tad_k1

    return {
        "box": box_val,
        "triangle": tri_val,
        "bubble": bub_val,
        "1pr_vertex": vert_1pr,
        "1pr_self": self_1pr,
        "total": box_val + tri_val + bub_val + vert_1pr + self_1pr,
    }


def eval_adm_sector_d(
    p4: list[np.ndarray],
    hels: tuple[int, ...],
    l_t: torch.Tensor,
    mu: float,
    d_dim: int,
    d_h4: float,
    sec: str,
) -> dict[str, torch.Tensor]:
    """Exact orthogonal O(d-4) sector evaluator in integer dimension d_dim >= 4."""
    dev = l_t.device
    B = l_t.shape[0]
    ev_tmp = ref_amp.ADMOneLoop4PtEvaluator(p4, hels, m_ir=0.0)
    Es = [torch.tensor(complex(p[0]), dtype=torch.complex128, device=dev) for p in p4]
    Qs, Ps, ks = [], [], []
    for p, h in zip(p4, hels):
        Q3 = ref_amp.spatial_tt_pol(p, h)[0]
        Qd = np.zeros((d_dim, d_dim), dtype=np.complex128)
        Qd[:3, :3] = Q3
        Qt = torch.tensor(Qd, dtype=torch.complex128, device=dev)
        Qs.append(Qt)
        Ps.append(-1j * complex(p[0]) * Qt)
        kd = np.zeros(d_dim, dtype=np.complex128)
        kd[:3] = p[1:]
        ks.append(torch.tensor(kd, dtype=torch.complex128, device=dev))
    n_m = {"S": (5 if d_dim == 4 else 6), "V": 3, "A": 1}[sec]

    l_c = l_t.to(dtype=torch.complex128, device=dev)
    line_cache: dict[int, tuple[torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor]] = {}

    def get_line(mask: int):
        if mask not in line_cache:
            E_sh = torch.zeros((), dtype=torch.complex128, device=dev)
            k_sh3 = torch.zeros(3, dtype=torch.complex128, device=dev)
            for r in range(4):
                if mask & (1 << r):
                    E_sh = E_sh + Es[r]
                    k_sh3 = k_sh3 + ks[r][:3]
            q3 = l_c + k_sh3.view(1, 3)
            qd = torch.zeros((B, d_dim), dtype=torch.complex128, device=dev)
            qd[:, :3] = q3
            qd[:, 3] = float(mu)
            w = torch.sqrt((q3 * q3).sum(dim=-1) + mu * mu)
            Bq = build_sector_modes_in_d(q3, mu, d_dim, sec)
            line_cache[mask] = (E_sh.expand(B), qd, w, Bq)
        return line_cache[mask]

    def H3_block(Qe, ke, Ba, qa, Bb, qb):
        return eval_H3_d(
            [Qe.view(1, 1, 1, d_dim, d_dim), Ba.unsqueeze(2), Bb.unsqueeze(1)],
            [ke.view(1, 1, 1, d_dim), qa.view(B, 1, 1, d_dim), qb.view(B, 1, 1, d_dim)],
        )

    def H4_block(Q1, P1, k1, Q2, P2, k2, Ba, qa, Bb, qb):
        Z = torch.zeros_like(Ba)
        return eval_H4_d_sym(
            [Q1.view(1, 1, 1, d_dim, d_dim), Q2.view(1, 1, 1, d_dim, d_dim), torch.cat([Ba, Z], dim=1).unsqueeze(2), torch.cat([Bb, Z], dim=1).unsqueeze(1)],
            [P1.view(1, 1, 1, d_dim, d_dim), P2.view(1, 1, 1, d_dim, d_dim), torch.cat([Z, Ba], dim=1).unsqueeze(2), torch.cat([Z, Bb], dim=1).unsqueeze(1)],
            [k1.view(1, 1, 1, d_dim), k2.view(1, 1, 1, d_dim), qa.view(B, 1, 1, d_dim), qb.view(B, 1, 1, d_dim)],
            d_h4=d_h4,
        )

    h3_c, h4_c = {}, {}

    def get_H3_small(r, mi, mo):
        k = (r, mi, mo)
        if k not in h3_c:
            _, qi, _, Bi = get_line(mi)
            _, qo, _, Bo = get_line(mo)
            h3_c[k] = H3_block(Qs[r], ks[r], Bi, qi, Bo, -qo)
        return h3_c[k]

    def get_H3_big(r, mi, mo):
        M = torch.zeros((B, 2 * n_m, 2 * n_m), dtype=torch.complex128, device=dev)
        M[:, :n_m, :n_m] = get_H3_small(r, mi, mo)
        return M

    def get_H4_big(pair, mi, mo):
        r1, r2 = min(pair), max(pair)
        k = ((r1, r2), mi, mo)
        if k not in h4_c:
            _, qi, _, Bi = get_line(mi)
            _, qo, _, Bo = get_line(mo)
            h4_c[k] = H4_block(Qs[r1], Ps[r1], ks[r1], Qs[r2], Ps[r2], ks[r2], Bi, qi, Bo, -qo)
        return h4_c[k]

    box_val = torch.zeros(B, dtype=torch.complex128, device=dev)
    for (o0, o1, o2, o3), w_cls in ev_tmp.box_orders:
        m0 = 0
        m1 = 1 << o0
        m2 = m1 | (1 << o1)
        m3 = m2 | (1 << o2)
        E0, _, w0, _ = get_line(m0)
        E1, _, w1, _ = get_line(m1)
        E2, _, w2, _ = get_line(m2)
        E3, _, w3, _ = get_line(m3)
        C0 = get_H3_small(o0, m0, m1)
        C1 = get_H3_small(o1, m1, m2)
        C2 = get_H3_small(o2, m2, m3)
        C3 = get_H3_small(o3, m3, m0)
        tr = torch.einsum("bij,bjk,bkl,bli->b", C0, C1, C2, C3)
        box_val = box_val + w_cls * tr * _topt_scalar_k4_dev([E0, E1, E2, E3], [w0, w1, w2, w3])

    tri_val = torch.zeros(B, dtype=torch.complex128, device=dev)
    for S0, S1, S2 in ev_tmp.tri_classes:
        m0 = 0
        m1 = sum(1 << r for r in S0)
        m2 = m1 | sum(1 << r for r in S1)
        E0, _, w0, _ = get_line(m0)
        E1, _, w1, _ = get_line(m1)
        E2, _, w2, _ = get_line(m2)
        B0 = get_H3_big(S0[0], m0, m1) if len(S0) == 1 else get_H4_big(S0, m0, m1)
        B1 = get_H3_big(S1[0], m1, m2) if len(S1) == 1 else get_H4_big(S1, m1, m2)
        B2 = get_H3_big(S2[0], m2, m0) if len(S2) == 1 else get_H4_big(S2, m2, m0)
        tri_val = tri_val - 0.5 * _trace_k3([E0, E1, E2], [w0, w1, w2], [B0, B1, B2], n_m)

    bub_val = torch.zeros(B, dtype=torch.complex128, device=dev)
    for (S0, S1), w_cls in ev_tmp.bub_classes:
        m0 = 0
        m1 = (1 << S0[0]) | (1 << S0[1])
        E0, _, w0, _ = get_line(m0)
        E1, _, w1, _ = get_line(m1)
        bub_val = bub_val + w_cls * _trace_k2(E0, w0, get_H4_big(S0, m0, m1), E1, w1, get_H4_big(S1, m1, m0), n_m)

    vert_1pr = torch.zeros(B, dtype=torch.complex128, device=dev)
    self_1pr = torch.zeros(B, dtype=torch.complex128, device=dev)
    E0, q0, w0, B0_tt = get_line(0)
    Zdd = torch.zeros((d_dim, d_dim), dtype=torch.complex128, device=dev)
    for ch in ev_tmp.ch_data:
        (i, j), (m_leg, n_leg) = ch["pair"]
        m_ij = (1 << i) | (1 << j)
        m_mn = (1 << m_leg) | (1 << n_leg)
        P_vec3 = ch["P_vec"].to(dev)
        P_sq = ch["P_sq"].to(dev)
        B_P3 = ch["B_P"].to(dev)
        JL_pol = ch["JL_pol"].to(dev)
        JR_pol = ch["JR_pol"].to(dev)
        Q_eff_R = torch.zeros((d_dim, d_dim), dtype=torch.complex128, device=dev)
        Q_eff_L = torch.zeros((d_dim, d_dim), dtype=torch.complex128, device=dev)
        Q_eff_R[:3, :3] = JL_pol[0] * B_P3[0] + JL_pol[1] * B_P3[1]
        Q_eff_L[:3, :3] = JR_pol[0] * B_P3[0] + JR_pol[1] * B_P3[1]
        P_vecd = torch.zeros(d_dim, dtype=torch.complex128, device=dev)
        P_vecd[:3] = P_vec3
        is_s_ch = (m_ij == 3)
        left_pair = (Q_eff_L, -P_vecd, m_ij, 0, i, j) if is_s_ch else (Q_eff_L, -P_vecd, 0, m_mn, i, j)
        for Q_off, k_off, m_start, m_after, la, lb in ((Q_eff_R, +P_vecd, 0, m_ij, m_leg, n_leg), left_pair):
            E_st, q_st, w_st, B_st_tt = get_line(m_start)
            E_af, q_af, w_af, B_af_tt = get_line(m_after)
            C_off = H3_block(Q_off, k_off, B_st_tt, q_st, B_af_tt, -q_af)
            B_off = torch.zeros((B, 2 * n_m, 2 * n_m), dtype=torch.complex128, device=dev)
            B_off[:, :n_m, :n_m] = C_off
            for x_leg, y_leg in ((la, lb), (lb, la)):
                m_mid = m_after | (1 << x_leg)
                E_mid, _, w_mid, _ = get_line(m_mid)
                Bx = get_H3_big(x_leg, m_after, m_mid)
                By = get_H3_big(y_leg, m_mid, m_start)
                vert_1pr = vert_1pr + (0.5 / P_sq) * _trace_k3([E_st, E_af, E_mid], [w_st, w_af, w_mid], [B_off, Bx, By], n_m)
            Bab = get_H4_big((la, lb), m_after, m_start)
            vert_1pr = vert_1pr - (0.5 / P_sq) * _trace_k2(E_st, w_st, B_off, E_af, w_af, Bab, n_m)
            for x_leg, y_leg in ((la, lb), (lb, la)):
                m_ox = m_after | (1 << x_leg)
                E_ox, q_ox, w_ox, B_ox_tt = get_line(m_ox)
                B_ox = H4_block(Q_off, Zdd, k_off, Qs[x_leg], Ps[x_leg], ks[x_leg], B_st_tt, q_st, B_ox_tt, -q_ox)
                By = get_H3_big(y_leg, m_ox, m_start)
                vert_1pr = vert_1pr - (0.5 / P_sq) * _trace_k2(E_st, w_st, B_ox, E_ox, w_ox, By, n_m)

        sb_specs = (
            ((Q_eff_R, +P_vecd, Q_eff_L, -P_vecd, m_ij, 0.5),)
            if is_s_ch
            else ((Q_eff_R, +P_vecd, Q_eff_L, -P_vecd, m_ij, 0.25), (Q_eff_L, -P_vecd, Q_eff_R, +P_vecd, m_mn, 0.25))
        )
        for Qa_s, ka_s, Qb_s, kb_s, m_other, w_sb in sb_specs:
            E_ot, q_ot, w_ot, B_ot_tt = get_line(m_other)
            CL_s = H3_block(Qa_s, ka_s, B0_tt, q0, B_ot_tt, -q_ot)
            CR_s = H3_block(Qb_s, kb_s, B_ot_tt, q_ot, B0_tt, -q0)
            BL_s = torch.zeros((B, 2 * n_m, 2 * n_m), dtype=torch.complex128, device=dev)
            BR_s = torch.zeros((B, 2 * n_m, 2 * n_m), dtype=torch.complex128, device=dev)
            BL_s[:, :n_m, :n_m] = CL_s
            BR_s[:, :n_m, :n_m] = CR_s
            self_1pr = self_1pr + (w_sb / (P_sq * P_sq)) * _trace_k2(E0, w0, BL_s, E_ot, w_ot, BR_s, n_m)
        B_tad = H4_block(Q_eff_R, Zdd, +P_vecd, Q_eff_L, Zdd, -P_vecd, B0_tt, q0, B0_tt, -q0)
        qq = B_tad[:, :n_m, :n_m].diagonal(dim1=-2, dim2=-1).sum(dim=-1)
        pp = B_tad[:, n_m:, n_m:].diagonal(dim1=-2, dim2=-1).sum(dim=-1)
        self_1pr = self_1pr - (0.5 / (P_sq * P_sq)) * (0.5j / w0) * (qq + (w0 * w0) * pp)

    return {
        "box": box_val,
        "triangle": tri_val,
        "bubble": bub_val,
        "1pr_vertex": vert_1pr,
        "1pr_self": self_1pr,
        "total": box_val + tri_val + bub_val + vert_1pr + self_1pr,
    }


def eval_adm_exact_d(
    p4: list[np.ndarray], hels: tuple[int, ...], l_t: torch.Tensor, mu: float, d_eval: float
) -> dict[str, torch.Tensor]:
    """Exact analytic continuation in spatial dim d = 3 - 2*eps via O(d-4) S+V+A rational reconstruction."""
    dev = l_t.device
    S_dps = [5, 6, 7, 8, 9]
    pow_map = {"box": 4, "triangle": 3, "bubble": 2, "1pr_vertex": 3, "1pr_self": 2}
    S_by = {dp: eval_adm_sector_d(p4, hels, l_t, mu, dp, d_eval, "S") for dp in S_dps}
    r_V = eval_adm_sector_d(p4, hels, l_t, mu, 5, d_eval, "V")
    r_A = eval_adm_sector_d(p4, hels, l_t, mu, 6, d_eval, "A")
    delta = d_eval - 4.0
    mA = 0.5 * delta * (delta + 1.0) - 1.0

    w_lag = np.ones(len(S_dps), dtype=np.float64)
    for i, xi in enumerate(S_dps):
        for j, xj in enumerate(S_dps):
            if i != j:
                w_lag[i] *= (d_eval - xj) / (xi - xj)
    wt = torch.tensor(w_lag, dtype=torch.complex128, device=dev).view(len(S_dps), 1)
    out = {}
    for k, p in pow_map.items():
        ys = torch.stack([((dp - 1.0) ** p) * S_by[dp][k] for dp in S_dps], dim=0)
        S_val = (wt * ys).sum(dim=0) / ((d_eval - 1.0) ** p)
        out[k] = S_val + delta * r_V[k] + mA * r_A[k]
    out["total"] = out["box"] + out["triangle"] + out["bubble"] + out["1pr_vertex"] + out["1pr_self"]
    return out


# =============================================================================
# 3. Generalized d-Dim H5+H6 Jet Evaluator (with Subspace dh < d Fix)
# =============================================================================

class ADMJetND:
    """Exact nilpotent polynomial jet for H_n^{can}[(Q_0,P_0)...(Q_{n-1},P_{n-1})] in R^d."""

    def __init__(self, n: int, d_dim: int = 3, d_h4: float = 3.0, device: torch.device | str = "cpu"):
        self.n = int(n)
        self.N = 1 << self.n
        self.d_dim = int(d_dim)
        self.d_h4 = float(d_h4)
        self.device = torch.device(device)
        dh_int = int(round(self.d_h4))
        self.use_subspace = (self.d_h4 < self.d_dim) and (abs(self.d_h4 - dh_int) < 1e-12) and (dh_int >= 3)
        self.dh_sub = dh_int if self.use_subspace else self.d_dim
        self.by_deg: list[list[int]] = [[] for _ in range(self.n + 1)]
        for m in range(self.N):
            self.by_deg[m.bit_count()].append(m)
        self.splits: list[list[tuple[int, int]]] = [[] for _ in range(self.N)]
        for m in range(1, self.N):
            s = (m - 1) & m
            while s > 0:
                self.splits[m].append((s, m ^ s))
                s = (s - 1) & m

    def _build_ops(self, ks: list[torch.Tensor]) -> dict[str, Any]:
        """Build shared nilpotent algebra operators for eval_H_n_batch and trace checks."""
        n, N, d, dh = self.n, self.N, self.d_dim, self.d_h4
        dh_sub = self.dh_sub
        use_sub = self.use_subspace
        B = ks[0].shape[0]
        dev = self.device

        K = torch.zeros((B, N, d), dtype=torch.complex128, device=dev)
        for m in range(1, N):
            lsb = m & -m
            r = lsb.bit_length() - 1
            K[:, m, :] = K[:, m ^ lsb, :] + ks[r]
        K2 = (K * K).sum(dim=-1)
        nz_K = K2.abs() > 1e-20
        inv_K2 = torch.where(nz_K, 1.0 / torch.where(nz_K, K2, torch.ones_like(K2)), torch.zeros_like(K2))

        K_sub = K[..., :dh_sub]
        K2_sub = (K_sub * K_sub).sum(dim=-1)
        nz_K_sub = K2_sub.abs() > 1e-20
        inv_K2_sub = torch.where(
            nz_K_sub, 1.0 / torch.where(nz_K_sub, K2_sub, torch.ones_like(K2_sub)), torch.zeros_like(K2_sub)
        )

        def zeros(sh=()):
            return torch.zeros((B, N) + sh, dtype=torch.complex128, device=dev)

        def mul(A, Bt, einsum_str, max_deg, min_a=0, min_b=0):
            out_sh = (
                torch.broadcast_shapes(A.shape[2:], Bt.shape[2:])
                if einsum_str is None
                else torch.einsum(einsum_str, A[:, 0], Bt[:, 0]).shape[1:]
            )
            C = zeros(out_sh)
            for deg in range(min_a + min_b, max_deg + 1):
                for m in self.by_deg[deg]:
                    acc = None
                    if min_a == 0 and deg >= min_b:
                        t = (A[:, 0] * Bt[:, m]) if einsum_str is None else torch.einsum(einsum_str, A[:, 0], Bt[:, m])
                        acc = t
                    if min_b == 0 and deg >= min_a and m != 0:
                        t = (A[:, m] * Bt[:, 0]) if einsum_str is None else torch.einsum(einsum_str, A[:, m], Bt[:, 0])
                        acc = t if acc is None else (acc + t)
                    for a, b in self.splits[m]:
                        da, db = a.bit_count(), b.bit_count()
                        if da >= min_a and db >= min_b:
                            t = (A[:, a] * Bt[:, b]) if einsum_str is None else torch.einsum(einsum_str, A[:, a], Bt[:, b])
                            acc = t if acc is None else (acc + t)
                    if acc is not None:
                        C[:, m] = acc
            return C

        def grad(A, max_deg):
            out = zeros((d,) + A.shape[2:])
            vs = (B, d) + (1,) * (A.ndim - 2)
            for deg in range(1, max_deg + 1):
                for m in self.by_deg[deg]:
                    out[:, m] = (1j * K[:, m, :]).view(vs) * A[:, m].unsqueeze(1)
            return out

        c_lich = (dh - 2.0) / (4.0 * (dh - 1.0))
        c_york = (dh - 2.0) / (2.0 * (dh - 1.0))

        def apply_C(f, max_deg):
            out = zeros()
            for deg in range(1, max_deg + 1):
                for m in self.by_deg[deg]:
                    out[:, m] = f[:, m] * (c_lich * inv_K2[:, m])
            return out

        def apply_A0_inv(bv, max_deg):
            out = zeros((d,))
            for deg in range(1, max_deg + 1):
                for m in self.by_deg[deg]:
                    km = K[:, m, :]
                    ik2 = inv_K2[:, m].unsqueeze(-1)
                    kb = (km * bv[:, m, :]).sum(dim=-1, keepdim=True)
                    out[:, m, :] = -(bv[:, m, :] - c_york * km * kb * ik2) * ik2
            return out

        def apply_flat_TT(T, max_deg):
            out = zeros((d, d))
            if use_sub:
                eye_s = torch.eye(dh_sub, dtype=torch.complex128, device=dev).view(1, dh_sub, dh_sub)
                for deg in range(1, max_deg + 1):
                    for m in self.by_deg[deg]:
                        km = K_sub[:, m, :]
                        ik2 = inv_K2_sub[:, m]
                        Tm = T[:, m, :dh_sub, :dh_sub]
                        trT = Tm.diagonal(dim1=-2, dim2=-1).sum(dim=-1)
                        kT = torch.einsum("bi,bij->bj", km, Tm)
                        kTk = (km * kT).sum(dim=-1)
                        P_proj = eye_s - (km.unsqueeze(-1) * km.unsqueeze(-2)) * ik2.view(B, 1, 1)
                        kT_outer = km.unsqueeze(-1) * kT.unsqueeze(-2) + kT.unsqueeze(-1) * km.unsqueeze(-2)
                        kk = km.unsqueeze(-1) * km.unsqueeze(-2)
                        T_clean = Tm - (kT_outer - kk * (kTk * ik2).view(B, 1, 1)) * ik2.view(B, 1, 1)
                        proj = T_clean - ((trT - kTk * ik2) / (dh - 1.0)).view(B, 1, 1) * P_proj
                        out[:, m, :dh_sub, :dh_sub] = torch.where(
                            nz_K_sub[:, m].view(B, 1, 1), proj, torch.zeros_like(proj)
                        )
            else:
                eyed = torch.eye(d, dtype=torch.complex128, device=dev).view(1, d, d)
                for deg in range(1, max_deg + 1):
                    for m in self.by_deg[deg]:
                        km = K[:, m, :]
                        ik2 = inv_K2[:, m]
                        Tm = T[:, m]
                        trT = Tm.diagonal(dim1=-2, dim2=-1).sum(dim=-1)
                        kT = torch.einsum("bi,bij->bj", km, Tm)
                        kTk = (km * kT).sum(dim=-1)
                        P_proj = eyed - (km.unsqueeze(-1) * km.unsqueeze(-2)) * ik2.view(B, 1, 1)
                        kT_outer = km.unsqueeze(-1) * kT.unsqueeze(-2) + kT.unsqueeze(-1) * km.unsqueeze(-2)
                        kk = km.unsqueeze(-1) * km.unsqueeze(-2)
                        T_clean = Tm - (kT_outer - kk * (kTk * ik2).view(B, 1, 1)) * ik2.view(B, 1, 1)
                        proj = T_clean - ((trT - kTk * ik2) / (dh - 1.0)).view(B, 1, 1) * P_proj
                        out[:, m] = torch.where(
                            nz_K[:, m].view(B, 1, 1), proj, torch.zeros_like(proj)
                        )
            return out

        def curved_cov_div(ginv_t, Gam_t, T, max_deg: int) -> torch.Tensor:
            dT = grad(T, max_deg)
            t1 = mul(ginv_t, dT, "bjk,bkij->bi", max_deg, min_a=0, min_b=1)
            GT1 = mul(Gam_t, T, "blki,blj->bkji", max_deg, min_a=1, min_b=1)
            GT2 = mul(Gam_t, T, "blkj,bil->bkji", max_deg, min_a=1, min_b=1)
            t2 = mul(ginv_t, GT1 + GT2, "bjk,bkji->bi", max_deg, min_a=0, min_b=2)
            return t1 - t2

        if use_sub:
            I_sub = torch.zeros((d, d), dtype=torch.complex128, device=dev)
            I_sub[:dh_sub, :dh_sub] = torch.eye(dh_sub, dtype=torch.complex128, device=dev)
            I_sub_b = I_sub.unsqueeze(0).expand(B, d, d)

        def curved_L(gam_t, W, max_deg: int) -> torch.Tensor:
            dgam = grad(gam_t, max_deg)
            dW = grad(W, max_deg)
            t1 = mul(W, dgam, "bk,bkij->bij", max_deg, min_a=1, min_b=1)
            t2 = mul(gam_t, dW, "bik,bjk->bij", max_deg, min_a=0, min_b=1)
            t3 = mul(gam_t, dW, "bjk,bik->bij", max_deg, min_a=0, min_b=1)
            if use_sub:
                # Physical [:dh_sub, :dh_sub] subspace divergence and flat metric I_{dh}
                divW = torch.einsum("bmkk->bm", dW[:, :, :dh_sub, :dh_sub])
                gam_sub = gam_t.clone()
                gam_sub[:, 0] = I_sub_b
                t4 = (-2.0 / dh) * mul(gam_sub, divW, "bij,b->bij", max_deg, min_a=0, min_b=1)
            else:
                divW = torch.einsum("bmkk->bm", dW)
                t4 = (-2.0 / dh) * mul(gam_t, divW, "bij,b->bij", max_deg, min_a=0, min_b=1)
            return t1 + t2 + t3 + t4

        return {
            "zeros": zeros,
            "mul": mul,
            "grad": grad,
            "apply_C": apply_C,
            "apply_A0_inv": apply_A0_inv,
            "apply_flat_TT": apply_flat_TT,
            "curved_cov_div": curved_cov_div,
            "curved_L": curved_L,
        }

    def check_q0_trace_identities(
        self, ks: list[torch.Tensor], T_sym: torch.Tensor, W_vec: torch.Tensor
    ) -> dict[str, float]:
        """Verify Q->0 trace identities for apply_flat_TT and curved_L on the live operators."""
        ops = self._build_ops(ks)
        zeros = ops["zeros"]
        d, dh_sub = self.d_dim, self.dh_sub
        B = ks[0].shape[0]
        dev = self.device

        T_jet = zeros((d, d))
        T_jet[:, 1] = T_sym
        TT = ops["apply_flat_TT"](T_jet, 1)[:, 1]
        tr_tt = float(torch.max(torch.abs(TT.diagonal(dim1=-2, dim2=-1).sum(dim=-1))).item())
        if self.use_subspace:
            off_b = float(
                max(
                    torch.max(torch.abs(TT[:, dh_sub:, :])).item(),
                    torch.max(torch.abs(TT[:, :, dh_sub:])).item(),
                )
            )
        else:
            off_b = 0.0

        gam0 = zeros((d, d))
        gam0[:, 0] = torch.eye(d, dtype=torch.complex128, device=dev).expand(B, d, d)
        W_jet = zeros((d,))
        W_jet[:, 1] = W_vec
        LW = ops["curved_L"](gam0, W_jet, 1)[:, 1]
        tr_L_sub = float(torch.max(torch.abs(LW[:, :dh_sub, :dh_sub].diagonal(dim1=-2, dim2=-1).sum(dim=-1))).item())
        diag_extra = float(torch.max(torch.abs(LW[:, dh_sub:, dh_sub:])).item()) if self.use_subspace else 0.0
        return {
            "tr_apply_flat_TT_err": tr_tt,
            "off_block_apply_flat_TT_err": off_b,
            "tr_curved_L_sub_err": tr_L_sub,
            "extra_diag_curved_L_err": diag_extra,
        }

    def eval_H_n_batch(
        self, Qs: list[torch.Tensor], Ps: list[torch.Tensor], ks: list[torch.Tensor]
    ) -> dict[str, torch.Tensor]:
        n, N, d, dh = self.n, self.N, self.d_dim, self.d_h4
        B = ks[0].shape[0]
        dev = self.device
        ops = self._build_ops(ks)
        zeros = ops["zeros"]
        mul = ops["mul"]
        grad = ops["grad"]
        apply_C = ops["apply_C"]
        apply_A0_inv = ops["apply_A0_inv"]
        apply_flat_TT = ops["apply_flat_TT"]
        curved_cov_div = ops["curved_cov_div"]
        curved_L = ops["curved_L"]

        Q = zeros((d, d))
        S = zeros((d, d))
        for r in range(n):
            Q[:, 1 << r] = Qs[r]
            S[:, 1 << r] = 0.5 * Ps[r]

        Id = torch.eye(d, dtype=torch.complex128, device=dev).expand(B, d, d)
        gam = zeros((d, d))
        ginv = zeros((d, d))
        gam[:, 0] = Id
        ginv[:, 0] = Id
        Qp = zeros((d, d))
        Qp[:, 0] = Id
        Q_pows = [Qp]
        for k_ord in range(1, n + 1):
            Qp = mul(Qp, Q, "bij,bjk->bik", n, min_a=k_ord - 1, min_b=1)
            Q_pows.append(Qp)
            c = 1.0 / math.factorial(k_ord)
            gam = gam + c * Qp
            ginv = ginv + (((-1) ** k_ord) * c) * Qp

        dgam = grad(gam, n)
        C_chr = dgam.permute(0, 1, 3, 2, 4) + dgam.permute(0, 1, 3, 4, 2) - dgam
        Gam = 0.5 * mul(ginv, C_chr, "blk,bkij->blij", n - 1, min_a=0, min_b=1)

        dGam = grad(Gam, max(0, n - 2))
        divGam = torch.einsum("bmkkij->bmij", dGam)
        GG_mat = mul(Gam, Gam, "bkjl,blik->bij", n, min_a=1, min_b=1)
        int_R_n = mul(ginv, GG_mat, "bij,bij->b", n, min_a=0, min_b=2)[:, N - 1]
        R_pw = mul(ginv, divGam - GG_mat, "bij,bij->b", max(0, n - 2), min_a=0, min_b=1)

        def Dexp_apply(X: torch.Tensor, max_deg: int) -> torch.Tensor:
            out = X.clone()
            for m_ord in range(1, max_deg):
                c = 1.0 / math.factorial(m_ord + 1)
                term = zeros((d, d))
                for a_p in range(m_ord + 1):
                    left = mul(Q_pows[a_p], X, "bij,bjk->bik", max_deg, min_a=a_p, min_b=1)
                    term = term + mul(left, Q_pows[m_ord - a_p], "bij,bjk->bik", max_deg, min_a=a_p + 1, min_b=m_ord - a_p)
                out = out + c * term
            return out

        def york_project(X: torch.Tensor, max_deg: int) -> torch.Tensor:
            E_X = Dexp_apply(X, max_deg)
            b_full = curved_cov_div(ginv, Gam, E_X, max_deg)
            W = zeros((d,))
            for deg_w in range(1, max_deg + 1):
                if deg_w == 1:
                    r_cur = b_full
                else:
                    LW = curved_L(gam, W, deg_w)
                    AW = curved_cov_div(ginv, Gam, LW, deg_w)
                    r_cur = b_full - AW
                r_d = zeros((d,))
                for m in self.by_deg[deg_w]:
                    r_d[:, m] = r_cur[:, m]
                W = W + apply_A0_inv(r_d, deg_w)
            return E_X - curved_L(gam, W, max_deg)

        def apply_G_minus_I(X: torch.Tensor, max_deg: int) -> torch.Tensor:
            T_X = york_project(X, max_deg)
            T_up = mul(mul(ginv, T_X, "bik,bkj->bij", max_deg, min_a=0, min_b=1), ginv, "bik,bkj->bij", max_deg, min_a=1, min_b=0)
            DT = Dexp_apply(T_up, max_deg)
            return apply_flat_TT(DT, max_deg) - X

        max_sig_deg = n - 1
        a_vec = S.clone()
        if max_sig_deg >= 3:
            for deg_s in range(2, max_sig_deg + 1):
                Ga = apply_G_minus_I(a_vec, deg_s)
                for m in self.by_deg[deg_s]:
                    a_vec[:, m] = a_vec[:, m] - Ga[:, m]

        sigma = york_project(a_vec, max_sig_deg)
        U = mul(ginv, sigma, "bik,bkj->bij", max_sig_deg, min_a=0, min_b=1)
        s_pw = mul(U, U, "bij,bji->b", n, min_a=1, min_b=1)
        int_s_n = s_pw[:, N - 1]

        c_lap = 4.0 * (dh - 1.0) / (dh - 2.0)
        p_exp = -(3.0 * dh - 2.0) / (dh - 2.0)
        c1 = p_exp
        c2 = 0.5 * p_exp * (p_exp - 1.0)
        c3 = (1.0 / 6.0) * p_exp * (p_exp - 1.0) * (p_exp - 2.0)

        u = zeros()
        ginv_m_I = ginv.clone()
        ginv_m_I[:, 0] = 0.0
        for deg_u in range(2, max(2, n - 2) + 1):
            if deg_u > n - 2:
                break
            du = grad(u, deg_u - 1)
            flux = mul(ginv_m_I, du, "bij,bj->bi", deg_u, min_a=1, min_b=2)
            D_u = torch.einsum("bmii->bm", grad(flux, deg_u))
            u2 = mul(u, u, None, deg_u, min_a=2, min_b=2)
            u3 = mul(u2, u, None, deg_u, min_a=4, min_b=2)
            inv_m1 = c1 * u + c2 * u2 + c3 * u3
            rhs = (
                (s_pw - R_pw)
                + c_lap * D_u
                - mul(R_pw, u, None, deg_u, min_a=2, min_b=2)
                + mul(s_pw, inv_m1, None, deg_u, min_a=2, min_b=2)
            )
            rhs_d = zeros()
            for m in self.by_deg[deg_u]:
                rhs_d[:, m] = rhs[:, m]
            u = u + apply_C(rhs_d, deg_u)

        u2_all = mul(u, u, None, n, min_a=2, min_b=2)
        u3_all = mul(u2_all, u, None, n, min_a=4, min_b=2)
        inv_m1_all = c1 * u + c2 * u2_all + c3 * u3_all
        lich_energy_n = (
            mul(s_pw, inv_m1_all, None, n, min_a=2, min_b=2)[:, N - 1]
            - mul(R_pw, u, None, n, min_a=2, min_b=2)[:, N - 1]
        )
        return {"total": 2.0 * (int_s_n - int_R_n + lich_energy_n)}


# =============================================================================
# 4. Covariant Pauli-Villars Solvers & Analytical Reference Utilities
# =============================================================================

def pv_5ghost_params(M_scale: float, ratios=(1.0, 2.0, 3.0, 4.0, 5.0)) -> tuple[np.ndarray, np.ndarray]:
    """5-ghost Pauli-Villars parameters canceling mu^{0,2,4} and mu^{2,4} ln(mu^2) at m_ir=0."""
    r = np.array(ratios, dtype=np.float64)
    r2 = r * r
    lnr2 = np.log(r2)
    A = np.vstack([np.ones_like(r), r2, r2 * r2, r2 * lnr2, r2 * r2 * lnr2])
    cs = np.linalg.solve(A, np.array([-1.0, 0.0, 0.0, 0.0, 0.0], dtype=np.float64))
    return M_scale * r, cs


def pv_5ghost_shifted(
    m_ir: float, M_scale: float, ratios=(1.0, 2.0, 3.0, 4.0, 5.0)
) -> tuple[np.ndarray, np.ndarray]:
    """Covariant shifted 5-ghost PV: mu_r = sqrt(m_ir^2 + (r M_scale)^2),
    canceling sum_{r=0}^5 c_r mu_r^{0,2,4} = 0 and sum_{r=0}^5 c_r mu_r^{2,4} ln(mu_r^2) = 0 (c_0 = 1)."""
    m2 = float(m_ir) ** 2
    mu2 = np.array([m2 + (M_scale * r) ** 2 for r in ratios], dtype=np.float64)
    ln2 = np.log(mu2)
    A = np.vstack([np.ones_like(mu2), mu2, mu2 * mu2, mu2 * ln2, mu2 * mu2 * ln2])
    ln0 = math.log(m2) if m2 > 0.0 else 0.0
    rhs = -np.array([1.0, m2, m2 * m2, m2 * ln0, m2 * m2 * ln0], dtype=np.float64)
    cs = np.linalg.solve(A, rhs)
    return np.sqrt(mu2), cs


def make_s2_grid(n_theta: int, n_phi: int) -> tuple[np.ndarray, np.ndarray]:
    """Gauss-Legendre x equispaced azimuthal quadrature on S^2 (weights sum to 4 pi)."""
    zg, wz = np.polynomial.legendre.leggauss(n_theta)
    phis = (np.arange(n_phi, dtype=np.float64) + 0.5) * (2.0 * math.pi / n_phi)
    Z, PH = np.meshgrid(zg, phis, indexing="ij")
    W_ang = np.broadcast_to(wz[:, None] * (2.0 * math.pi / n_phi), Z.shape).reshape(-1)
    ST = np.sqrt(np.maximum(0.0, 1.0 - Z * Z))
    n_hat = np.stack(
        [(ST * np.cos(PH)).reshape(-1), (ST * np.sin(PH)).reshape(-1), Z.reshape(-1)], axis=-1
    )
    return n_hat, W_ang


def eval_adm_h5_h6_mu(
    p4: list[np.ndarray],
    hels: tuple[int, ...],
    l_vec: torch.Tensor,
    mu: float,
    scheme: str = "fdh_2pol",
    jet5: ADMJetND | None = None,
    jet6: ADMJetND | None = None,
    batch_size: int = 128,
) -> dict[str, torch.Tensor]:
    """Evaluate covariant (q3, mu)-lifted H5+H6 (tad6 + bub53 + tad5_1pr) on CPU or CUDA GPU."""
    dev = l_vec.device
    B = l_vec.shape[0]
    n_pol = 2 if scheme == "fdh_2pol" else 5
    d_dim = 4
    d_h4 = 3.0 if scheme == "fdh_2pol" else 4.0
    j5 = ADMJetND(5, d_dim=d_dim, d_h4=d_h4, device=dev) if jet5 is None else jet5
    j6 = ADMJetND(6, d_dim=d_dim, d_h4=d_h4, device=dev) if jet6 is None else jet6
    assert abs(j5.d_h4 - d_h4) < 1e-12 and abs(j6.d_h4 - d_h4) < 1e-12

    Es, Qs, Ps, ks, ev_tmp = _ext_4pt_tensors_4d(p4, hels, dev)
    l_c = l_vec.to(dtype=torch.complex128, device=dev)

    tad6 = torch.zeros(B, dtype=torch.complex128, device=dev)
    tad5 = torch.zeros(B, dtype=torch.complex128, device=dev)
    bub53 = torch.zeros(B, dtype=torch.complex128, device=dev)

    for s_i in range(0, B, batch_size):
        e_i = min(B, s_i + batch_size)
        b = e_i - s_i
        q0_3 = l_c[s_i:e_i]
        q0_4 = torch.cat([q0_3, torch.full((b, 1), float(mu), dtype=torch.complex128, device=dev)], dim=-1)
        w0 = torch.sqrt((q0_3 * q0_3).sum(dim=-1) + mu * mu)
        B0 = build_d_dim_tt_modes(q0_3, mu, d_h4, scheme)  # (b, n_pol, 4, 4)
        Z0 = torch.zeros((b, 4, 4), dtype=torch.complex128, device=dev)

        # 1. tad6: sum over n_pol modes for Q-Q and P-P tadpole contractions
        n2 = 2 * n_pol
        Qe4 = [Qs[r].unsqueeze(0).expand(n2 * b, 4, 4) for r in range(4)]
        Pe4 = [Ps[r].unsqueeze(0).expand(n2 * b, 4, 4) for r in range(4)]
        ke4 = [ks[r].unsqueeze(0).expand(n2 * b, 4) for r in range(4)]
        Ql = torch.cat([B0[:, p] for p in range(n_pol)] + [Z0] * n_pol, dim=0)
        Pl = torch.cat([Z0] * n_pol + [B0[:, p] for p in range(n_pol)], dim=0)
        q0_rep = q0_4.repeat(n2, 1)
        v6 = j6.eval_H_n_batch(Qe4 + [Ql, Ql], Pe4 + [Pl, Pl], ke4 + [q0_rep, -q0_rep])["total"].view(n2, b)
        tad6[s_i:e_i] = (-0.25j / w0) * v6[:n_pol].sum(dim=0) + (-0.25j * w0) * v6[n_pol:].sum(dim=0)

        # 2. tad5_1pr
        Qs0, Qs1, Qs2, Ps1, Ps2, ks0, ks1, ks2, Psqs = [], [], [], [], [], [], [], [], []
        for ch in ev_tmp.ch_data:
            (i, j), (ml, nl) = ch["pair"]
            Pv = ch["P_vec"].to(dev)
            Psq = ch["P_sq"].to(dev)
            BP = ch["B_P"].to(dev)
            QR = torch.zeros((4, 4), dtype=torch.complex128, device=dev)
            QL = torch.zeros((4, 4), dtype=torch.complex128, device=dev)
            QR[:3, :3] = ch["JL_pol"].to(dev)[0] * BP[0] + ch["JL_pol"].to(dev)[1] * BP[1]
            QL[:3, :3] = ch["JR_pol"].to(dev)[0] * BP[0] + ch["JR_pol"].to(dev)[1] * BP[1]
            Pv4 = torch.zeros(4, dtype=torch.complex128, device=dev)
            Pv4[:3] = Pv
            for Qo, ko, la, lb in (
                (QR, (+Pv4).unsqueeze(0).expand(n2 * b, 4), ml, nl),
                (QL, (-Pv4).unsqueeze(0).expand(n2 * b, 4), i, j),
            ):
                Qs0.append(Qo.unsqueeze(0).expand(n2 * b, 4, 4))
                Qs1.append(Qs[la].unsqueeze(0).expand(n2 * b, 4, 4))
                Qs2.append(Qs[lb].unsqueeze(0).expand(n2 * b, 4, 4))
                Ps1.append(Ps[la].unsqueeze(0).expand(n2 * b, 4, 4))
                Ps2.append(Ps[lb].unsqueeze(0).expand(n2 * b, 4, 4))
                ks0.append(ko)
                ks1.append(ks[la].unsqueeze(0).expand(n2 * b, 4))
                ks2.append(ks[lb].unsqueeze(0).expand(n2 * b, 4))
                Psqs.append(Psq)
        n_ch = len(Psqs)
        Z_ch = torch.zeros((n_ch * n2 * b, 4, 4), dtype=torch.complex128, device=dev)
        Qlp = Ql.repeat(n_ch, 1, 1)
        Plp = Pl.repeat(n_ch, 1, 1)
        q0_ch = q0_4.repeat(n_ch * n2, 1)
        v5 = j5.eval_H_n_batch(
            [torch.cat(Qs0), torch.cat(Qs1), torch.cat(Qs2), Qlp, Qlp],
            [Z_ch, torch.cat(Ps1), torch.cat(Ps2), Plp, Plp],
            [torch.cat(ks0), torch.cat(ks1), torch.cat(ks2), q0_ch, -q0_ch],
        )["total"].view(n_ch, n2, b)
        for idx_s, Psq in enumerate(Psqs):
            vt = v5[idx_s]
            tad5[s_i:e_i] = tad5[s_i:e_i] + (0.25j / Psq) * (vt[:n_pol].sum(dim=0) / w0 + w0 * vt[n_pol:].sum(dim=0))

        # 3. bub53 per r=0..3
        E0 = torch.zeros(b, dtype=torch.complex128, device=dev)
        Q0_l = [B0[:, p] for p in range(n_pol)] + [Z0] * n_pol
        P0_l = [Z0] * n_pol + [B0[:, p] for p in range(n_pol)]
        Q0_st = torch.stack(Q0_l, dim=0)
        P0_st = torch.stack(P0_l, dim=0)
        for r in range(4):
            rest = [x for x in range(4) if x != r]
            q1_3 = q0_3 + ks[r][:3].view(1, 3)
            q1_4 = torch.cat([q1_3, torch.full((b, 1), float(mu), dtype=torch.complex128, device=dev)], dim=-1)
            w1 = torch.sqrt((q1_3 * q1_3).sum(dim=-1) + mu * mu)
            B1 = build_d_dim_tt_modes(q1_3, mu, d_h4, scheme)
            E1 = Es[r].expand(b)
            C3_2 = eval_H3_d(
                [Qs[r].view(1, 1, 1, 4, 4), B0.unsqueeze(2), B1.unsqueeze(1)],
                [ks[r].view(1, 1, 1, 4), q0_4.view(b, 1, 1, 4), (-q1_4).view(b, 1, 1, 4)],
            )
            B3_4 = torch.zeros((b, n2, n2), dtype=torch.complex128, device=dev)
            B3_4[:, :n_pol, :n_pol] = C3_2
            n2sq = n2 * n2
            Qr = [Qs[x].unsqueeze(0).expand(n2sq * b, 4, 4) for x in rest]
            Pr = [Ps[x].unsqueeze(0).expand(n2sq * b, 4, 4) for x in rest]
            kr = [ks[x].unsqueeze(0).expand(n2sq * b, 4) for x in rest]
            Q1_st = torch.stack([B1[:, p] for p in range(n_pol)] + [Z0] * n_pol, dim=0)
            P1_st = torch.stack([Z0] * n_pol + [B1[:, p] for p in range(n_pol)], dim=0)
            Qa = Q1_st.unsqueeze(1).expand(n2, n2, b, 4, 4).reshape(n2sq * b, 4, 4)
            Pa = P1_st.unsqueeze(1).expand(n2, n2, b, 4, 4).reshape(n2sq * b, 4, 4)
            Qc = Q0_st.unsqueeze(0).expand(n2, n2, b, 4, 4).reshape(n2sq * b, 4, 4)
            Pc = P0_st.unsqueeze(0).expand(n2, n2, b, 4, 4).reshape(n2sq * b, 4, 4)
            B5_4 = (
                j5.eval_H_n_batch(Qr + [Qa, Qc], Pr + [Pa, Pc], kr + [q1_4.repeat(n2sq, 1), (-q0_4).repeat(n2sq, 1)])["total"]
                .view(n2, n2, b)
                .permute(2, 0, 1)
                .contiguous()
            )
            bub53[s_i:e_i] = bub53[s_i:e_i] + 0.5 * _trace_k2(E0, w0, B3_4, E1, w1, B5_4, n_pol)

    return {"tad6": tad6, "bub53": bub53, "tad5_1pr": tad5, "total_h5_h6": tad6 + bub53 + tad5}


# =============================================================================
# 5. Test 1: Direct ADM ++++ Rational Term (H3+H4 vs H3..H6 + Tampers)
# =============================================================================

def _make_radial_panels_pv(
    M_pv: float, R_max: float, n_p: int, cusp_split_r: float | None = None
) -> tuple[np.ndarray, np.ndarray]:
    x, w = np.polynomial.legendre.leggauss(n_p)
    u = 0.5 * (x + 1.0)
    wu = 0.5 * w
    b1 = 3.0
    b2 = max(12.0, 5.0 * M_pv)
    if cusp_split_r is not None and 0.0 < cusp_split_r < b1:
        r1a = cusp_split_r * u
        dr1a = cusp_split_r * wu
        r1b = cusp_split_r + (b1 - cusp_split_r) * u
        dr1b = (b1 - cusp_split_r) * wu
        rs_1 = [r1a, r1b]
        drs_1 = [dr1a, dr1b]
    else:
        rs_1 = [b1 * u]
        drs_1 = [b1 * wu]
    l2 = math.log(b2 / b1)
    r2 = b1 * np.exp(l2 * u)
    dr2 = r2 * l2 * wu
    l3 = math.log(R_max / b2)
    r3 = b2 * np.exp(l3 * u)
    dr3 = r3 * l3 * wu
    return np.concatenate(rs_1 + [r2, r3]), np.concatenate(drs_1 + [dr2, dr3])


def eval_covariant_4d_box_mu4_adm(
    p4: list[np.ndarray],
    hels: tuple[int, ...],
    n_theta: int,
    n_phi: int,
    n_rad: int,
    M_mu_scale: float = 2.0,
    device: torch.device = torch.device("cpu"),
    scheme: str = "fdh_2pol",
    **tamper_kw,
) -> dict[str, Any]:
    """Direct 5-ghost PV on H3+H4 across fixed R1, R2 with 1/R^2 Richardson extrapolation."""
    ref = ref_amp.continuum_all_plus_reference(p4)
    n_hat, W_ang = make_s2_grid(n_theta, n_phi)
    inv_2pi3 = 1.0 / ((2.0 * math.pi) ** 3)

    Ms, cs = pv_5ghost_params(M_mu_scale)
    R1 = max(250.0, 40.0 * M_mu_scale)
    R2 = max(400.0, 65.0 * M_mu_scale)
    vals_full, vals_m0, vals_ghost = [], [], []
    topo_ghost = {k: 0j for k in ("box", "triangle", "bubble", "1pr_vertex", "1pr_self", "total")}
    with torch.no_grad():
        for idx_R, R_m in enumerate((R1, R2)):
            rn, drn = _make_radial_panels_pv(M_mu_scale, R_m, n_rad)
            lt = torch.tensor((rn[None, :, None] * n_hat[:, None, :]).reshape(-1, 3), dtype=torch.float64, device=device)
            wt = torch.tensor((drn[None, :] * (rn[None, :] ** 2) * W_ang[:, None] * inv_2pi3).reshape(-1), dtype=torch.complex128, device=device)
            r0 = eval_adm_4d(p4, hels, lt, mu=0.0, scheme=scheme, **tamper_kw)
            v_m0 = complex((wt * r0["total"]).sum().item())
            v_gh = 0j
            for Mr, cr in zip(Ms, cs):
                rm = eval_adm_4d(p4, hels, lt, mu=float(Mr), scheme=scheme, **tamper_kw)
                v_gh += cr * complex((wt * rm["total"]).sum().item())
                if idx_R == 1:
                    for tk in topo_ghost:
                        topo_ghost[tk] += cr * complex((wt * rm[tk]).sum().item())
            vals_m0.append(v_m0)
            vals_ghost.append(v_gh)
            vals_full.append(v_m0 + v_gh)

    def richardson(v1, v2):
        return (R2 * R2 * v2 - R1 * R1 * v1) / (R2 * R2 - R1 * R1)

    m0_r = richardson(vals_m0[0], vals_m0[1])
    gh_r = richardson(vals_ghost[0], vals_ghost[1])
    full_r = richardson(vals_full[0], vals_full[1])
    return {
        "continuum_ref": [ref.real, ref.imag],
        "full_pv_h34": [full_r.real, full_r.imag],
        "m0_piece_h34": [m0_r.real, m0_r.imag],
        "ghost_piece_h34": [gh_r.real, gh_r.imag],
        "rel_err_full_h34": float(abs(full_r - ref) / abs(ref)),
        "topo_ghost_R2": {k: [v.real, v.imag] for k, v in topo_ghost.items()},
    }


def run_test1_all_plus(
    device: torch.device,
    n_theta: int = 6,
    n_phi: int = 12,
    n_rad: int = 8,
    M_pv_list: tuple[float, ...] = (1.5, 2.5, 4.0),
    include_h56: bool = True,
    angles_and_boosts: list[tuple[float, tuple[float, float, float], str]] | None = None,
    run_exact_d_spot: bool = True,
    schemes: tuple[str, ...] = ("fdh_2pol", "hv_5pol_4d"),
    run_tampers: bool = True,
) -> dict[str, Any]:
    """Complete Test 1 suite:
    1) Benchmark ++++ in H3+H4 vs H3+H4+H5+H6 under covariant 5-ghost PV (fdh_2pol & hv_5pol_4d);
    2) Exact d = 3 - 2*eps Sector S+V+A check on mu^4/r and eps-slope;
    3) Multiple scattering angles & Lorentz boosts invariance check;
    4) Negative tampers (drop_mu, no_lichnerowicz, no_york, no_R4) at M_use = mpv_scan[idx_use].
    """
    t0 = time.monotonic()
    if angles_and_boosts is None:
        angles_and_boosts = [
            (math.pi / 3.0, (0.18, -0.12, 0.21), "boost_1_pi3"),
            (math.pi / 3.0, (0.0, 0.0, 0.0), "cm_pi3"),
            (math.pi / 4.0, (-0.22, 0.14, -0.09), "boost_2_pi4"),
        ]

    jets_by_scheme: dict[str, tuple[ADMJetND, ADMJetND]] = {}
    if include_h56:
        for sch in schemes:
            dh = 3.0 if sch == "fdh_2pol" else 4.0
            jets_by_scheme[sch] = (
                ADMJetND(5, d_dim=4, d_h4=dh, device=device),
                ADMJetND(6, d_dim=4, d_h4=dh, device=device),
            )

    def eval_pv_point(
        p4_k: list[np.ndarray], M_pv: float, scheme: str, with_h56: bool, **tamper_kw
    ) -> dict[str, Any]:
        n_hat, W_ang = make_s2_grid(n_theta, n_phi)
        inv_2pi3 = 1.0 / ((2.0 * math.pi) ** 3)
        Ms, cs = pv_5ghost_params(M_pv)
        R1, R2 = 120.0 * M_pv / 2.0, 200.0 * M_pv / 2.0
        R1, R2 = max(R1, 150.0), max(R2, 250.0)
        vals_34, vals_56 = [], []
        topos_R2 = {}
        j5_s, j6_s = jets_by_scheme.get(scheme, (None, None))
        with torch.no_grad():
            for idx_R, Rm in enumerate((R1, R2)):
                rn, drn = _make_radial_panels_pv(M_pv, Rm, n_rad)
                lt = torch.tensor((rn[None, :, None] * n_hat[:, None, :]).reshape(-1, 3), dtype=torch.float64, device=device)
                wt = torch.tensor((drn[None, :] * (rn[None, :] ** 2) * W_ang[:, None] * inv_2pi3).reshape(-1), dtype=torch.complex128, device=device)
                acc34 = {k: 0j for k in ("box", "triangle", "bubble", "1pr_vertex", "1pr_self", "total")}
                acc56 = 0j
                for Mr, cr in zip([0.0] + list(Ms), [1.0] + list(cs)):
                    mu_use = 0.0 if tamper_kw.get("drop_mu", False) else float(Mr)
                    tk_clean = {kk: vv for kk, vv in tamper_kw.items() if kk != "drop_mu"}
                    res = eval_adm_4d(p4_k, (+2, +2, +2, +2), lt, mu=mu_use, scheme=scheme, **tk_clean)
                    for k in acc34:
                        acc34[k] += cr * complex((wt * res[k]).sum().item())
                    if with_h56:
                        bs = (384 if scheme == "hv_5pol_4d" else 1280) if device.type == "cuda" else 32
                        r56 = eval_adm_h5_h6_mu(
                            p4_k, (+2, +2, +2, +2), lt, mu=mu_use, scheme=scheme, jet5=j5_s, jet6=j6_s, batch_size=bs
                        )
                        acc56 += cr * complex((wt * r56["total_h5_h6"]).sum().item())
                vals_34.append(acc34["total"])
                vals_56.append(acc56)
                if idx_R == 1:
                    topos_R2 = {k: [v.real, v.imag] for k, v in acc34.items()}

        def rich(v1, v2):
            return (R2 * R2 * v2 - R1 * R1 * v1) / (R2 * R2 - R1 * R1)

        r34 = rich(vals_34[0], vals_34[1])
        r56 = rich(vals_56[0], vals_56[1])
        rtot = r34 + r56
        return {
            "h34": [r34.real, r34.imag],
            "h56": [r56.real, r56.imag],
            "total": [rtot.real, rtot.imag],
            "R1": R1,
            "R2": R2,
            "topos_R2": topos_R2,
        }

    p4_bench = ref_amp.make_4pt_kinematics(1.2, math.pi / 3.0, 0.4, (0.31, -0.47, 0.22), (0.18, -0.12, 0.21))
    ref_bench = ref_amp.continuum_all_plus_reference(p4_bench)
    mpv_scan = []
    for idx_m, M_pv in enumerate(M_pv_list):
        row = {"M_pv": float(M_pv), "ref": [ref_bench.real, ref_bench.imag]}
        for sch in schemes:
            do_56 = include_h56 and (idx_m < 2 or M_pv <= 2.5)
            row[sch] = eval_pv_point(p4_bench, M_pv, sch, with_h56=do_56)
        mpv_scan.append(row)
        print(f"    [test1] mpv M_pv={M_pv} done ({time.monotonic() - t0:.1f}s)", flush=True)

    # Boost & angle comparison at M_pv_list[min(1, len-1)] (e.g. 2.5) for fdh_2pol
    idx_use = min(1, len(M_pv_list) - 1)
    M_use = M_pv_list[idx_use]
    kin_scan = []
    for th, beta, lbl in angles_and_boosts:
        p4_k = ref_amp.make_4pt_kinematics(1.2, th, 0.4, (0.31, -0.47, 0.22), beta)
        ref_k = ref_amp.continuum_all_plus_reference(p4_k)
        if lbl == "boost_1_pi3" and abs(th - math.pi / 3.0) < 1e-6 and "fdh_2pol" in mpv_scan[idx_use]:
            pk = mpv_scan[idx_use]["fdh_2pol"]
        else:
            do_56_k = include_h56 and (lbl in ("boost_1_pi3", "cm_pi3"))
            pk = eval_pv_point(p4_k, M_use, "fdh_2pol", with_h56=do_56_k)
        tot_c = complex(*pk["total"])
        h34_c = complex(*pk["h34"])
        kin_scan.append({
            "label": lbl,
            "theta": float(th),
            "boost": list(beta),
            "ref": [ref_k.real, ref_k.imag],
            "h34": pk["h34"],
            "h56": pk["h56"],
            "total": pk["total"],
            "abs_ratio_total_over_ref": float(abs(tot_c) / max(abs(ref_k), 1e-30)),
            "abs_ratio_h34_over_ref": float(abs(h34_c) / max(abs(ref_k), 1e-30)),
        })

    b_rows = [r for r in kin_scan if abs(r["theta"] - math.pi / 3.0) < 1e-6]
    boost_diff = {}
    if len(b_rows) >= 2:
        r0 = complex(*b_rows[0]["total"]) / complex(*b_rows[0]["ref"])
        r1 = complex(*b_rows[1]["total"]) / complex(*b_rows[1]["ref"])
        boost_diff = {
            "ratio_boost1": [r0.real, r0.imag],
            "ratio_cm": [r1.real, r1.imag],
            "rel_diff_boost_vs_cm": float(abs(r0 - r1) / max(abs(r0), abs(r1), 1e-30)),
        }

    exact_ddim_spot: dict[str, Any] = {}
    if run_exact_d_spot:
        l_spot = torch.tensor([[2.3, -1.7, 3.1]], dtype=torch.float64, device=device)
        with torch.no_grad():
            v_d3 = eval_adm_exact_d(p4_bench, (+2, +2, +2, +2), l_spot, mu=1.7, d_eval=3.0)["total"][0].item()
            v_d3e = eval_adm_exact_d(p4_bench, (+2, +2, +2, +2), l_spot, mu=1.7, d_eval=3.0 - 1e-5)["total"][0].item()
        ceps_spot = (v_d3e - v_d3) / 0.5e-5
        exact_ddim_spot = {
            "val_d3": [v_d3.real, v_d3.imag],
            "eps_slope_d_3_minus_2eps": [ceps_spot.real, ceps_spot.imag],
        }

    # Negative tampers evaluated at M_use -> compared strictly against mpv_scan[idx_use] (M_pv = M_use)!
    tampers = {}
    tamper_meta: dict[str, Any] = {}
    if run_tampers:
        if "fdh_2pol" in mpv_scan[idx_use]:
            base_h34 = complex(*mpv_scan[idx_use]["fdh_2pol"]["h34"])
        else:
            base_h34 = complex(*eval_pv_point(p4_bench, M_use, "fdh_2pol", with_h56=False)["h34"])
        tamper_meta = {
            "baseline_idx": int(idx_use),
            "baseline_M_pv": float(M_use),
            "baseline_h34": [base_h34.real, base_h34.imag],
        }
        for t_lbl, t_kw in (
            ("drop_mu", dict(drop_mu=True)),
            ("no_lichnerowicz", dict(include_lichnerowicz=False)),
            ("no_york", dict(include_york=False)),
            ("no_R4", dict(include_R4=False)),
        ):
            tr_d = eval_pv_point(p4_bench, M_use, "fdh_2pol", with_h56=False, **t_kw)
            tv = complex(*tr_d["h34"])
            tampers[t_lbl] = {
                "h34": tr_d["h34"],
                "rel_shift_vs_base": float(abs(tv - base_h34) / max(abs(base_h34), 1e-30)),
            }

    return {
        "continuum_ref": [ref_bench.real, ref_bench.imag],
        "mpv_scan": mpv_scan,
        "kinematic_scan": kin_scan,
        "boost_invariance": boost_diff,
        "exact_ddim_d3_spot": exact_ddim_spot,
        "tampers": tampers,
        "tamper_baseline_meta": tamper_meta,
        "wall_time_s": float(time.monotonic() - t0),
    }


def eval_test1_h56_slice(
    device: torch.device,
    target: str,
    n_theta: int,
    n_phi: int,
    n_rad: int,
    M_pv: float,
    theta: float,
    boost: tuple[float, float, float],
    r_idx: int,
    mr_start: int,
    mr_end: int,
    scheme: str = "fdh_2pol",
) -> dict[str, Any]:
    """Evaluate one additive (scheme, radius, mass-range) slice of H5+H6 for Test 1 parallelization."""
    t0 = time.monotonic()
    p4_k = ref_amp.make_4pt_kinematics(1.2, theta, 0.4, (0.31, -0.47, 0.22), boost)
    d_h4 = 3.0 if scheme == "fdh_2pol" else 4.0
    j5 = ADMJetND(5, d_dim=4, d_h4=d_h4, device=device)
    j6 = ADMJetND(6, d_dim=4, d_h4=d_h4, device=device)
    n_hat, W_ang = make_s2_grid(n_theta, n_phi)
    inv_2pi3 = 1.0 / ((2.0 * math.pi) ** 3)
    Ms, cs = pv_5ghost_params(M_pv)
    masses = [0.0] + list(Ms)
    coeffs = [1.0] + list(cs)
    R1 = max(120.0 * M_pv / 2.0, 150.0)
    R2 = max(200.0 * M_pv / 2.0, 250.0)
    Rm = (R1, R2)[r_idx]
    bs = (384 if scheme == "hv_5pol_4d" else 1280) if device.type == "cuda" else 32
    rn, drn = _make_radial_panels_pv(M_pv, Rm, n_rad)
    lt = torch.tensor((rn[None, :, None] * n_hat[:, None, :]).reshape(-1, 3), dtype=torch.float64, device=device)
    wt = torch.tensor((drn[None, :] * (rn[None, :] ** 2) * W_ang[:, None] * inv_2pi3).reshape(-1), dtype=torch.complex128, device=device)
    acc = 0j
    with torch.no_grad():
        for Mr, cr in zip(masses[mr_start:mr_end], coeffs[mr_start:mr_end]):
            r56 = eval_adm_h5_h6_mu(p4_k, (+2, +2, +2, +2), lt, mu=float(Mr), scheme=scheme, jet5=j5, jet6=j6, batch_size=bs)
            acc += cr * complex((wt * r56["total_h5_h6"]).sum().item())
    return {
        "target": target,
        "scheme": scheme,
        "r_idx": int(r_idx),
        "R1": float(R1),
        "R2": float(R2),
        "acc56": [acc.real, acc.imag],
        "wall_time_s": float(time.monotonic() - t0),
    }


def merge_test1_h56_slices(t1_data: dict[str, Any], h56_slices: list[dict[str, Any]]) -> dict[str, Any]:
    """Merge distributed H5+H6 slices into Test 1 (both fdh_2pol and hv_5pol_4d)."""
    grouped: dict[str, dict[int, complex]] = {}
    radii: dict[str, tuple[float, float]] = {}
    for sl in h56_slices:
        tgt = sl["target"]
        grouped.setdefault(tgt, {0: 0j, 1: 0j})
        grouped[tgt][sl["r_idx"]] += complex(*sl["acc56"])
        radii[tgt] = (float(sl["R1"]), float(sl["R2"]))

    def rich_r56(tgt: str) -> complex:
        R1, R2 = radii[tgt]
        v1, v2 = grouped[tgt][0], grouped[tgt][1]
        return (R2 * R2 * v2 - R1 * R1 * v1) / (R2 * R2 - R1 * R1)

    for tgt, idx_m, sch in (
        ("mpv_0", 0, "fdh_2pol"),
        ("mpv_1", 1, "fdh_2pol"),
        ("hv_mpv_0", 0, "hv_5pol_4d"),
        ("hv_mpv_1", 1, "hv_5pol_4d"),
    ):
        if tgt in grouped and sch in t1_data["mpv_scan"][idx_m]:
            r56 = rich_r56(tgt)
            entry = t1_data["mpv_scan"][idx_m][sch]
            h34 = complex(*entry["h34"])
            tot = h34 + r56
            entry["h56"] = [r56.real, r56.imag]
            entry["total"] = [tot.real, tot.imag]
            if sch == "fdh_2pol" and idx_m == 1:
                k0 = t1_data["kinematic_scan"][0]
                ref0 = complex(*k0["ref"])
                k0["h56"] = list(entry["h56"])
                k0["total"] = list(entry["total"])
                k0["abs_ratio_total_over_ref"] = float(abs(tot) / max(abs(ref0), 1e-30))

    if "kin_cm" in grouped:
        r56 = rich_r56("kin_cm")
        k1 = t1_data["kinematic_scan"][1]
        ref1 = complex(*k1["ref"])
        h34 = complex(*k1["h34"])
        tot = h34 + r56
        k1["h56"] = [r56.real, r56.imag]
        k1["total"] = [tot.real, tot.imag]
        k1["abs_ratio_total_over_ref"] = float(abs(tot) / max(abs(ref1), 1e-30))

    b_rows = [r for r in t1_data["kinematic_scan"] if abs(r["theta"] - math.pi / 3.0) < 1e-6]
    if len(b_rows) >= 2:
        r0 = complex(*b_rows[0]["total"]) / complex(*b_rows[0]["ref"])
        r1 = complex(*b_rows[1]["total"]) / complex(*b_rows[1]["ref"])
        t1_data["boost_invariance"] = {
            "ratio_boost1": [r0.real, r0.imag],
            "ratio_cm": [r1.real, r1.imag],
            "rel_diff_boost_vs_cm": float(abs(r0 - r1) / max(abs(r0), abs(r1), 1e-30)),
        }
    return t1_data


# =============================================================================
# 6. Test 2: Covariant ADM Massless Self-Energy Pi^(1)(p^2=0) + Darboux Measure
# =============================================================================

def verify_darboux_metric_jacobian(
    dims: tuple[int, ...] = (3, 4, 5), eps_q: float = 1e-3, eps_fd: float = 1e-7
) -> dict[str, Any]:
    """Direct numerical metric Jacobian verification for gamma_bar = exp(Q) on
    orthonormal symmetric traceless bases in d in {3, 4, 5} (5, 9, 14 dof):
      ln det G_Q = +(d/12) tr(Q^2) + O(Q^4),
      ln det M^{-1/2} = +1/2 ln det G_Q = +(d/24) tr(Q^2),
      ln det M = -ln det G_Q = -(d/12) tr(Q^2).
    """
    out: dict[str, Any] = {}
    for d_dim in dims:
        basis: list[np.ndarray] = []
        for i in range(d_dim):
            for j in range(i + 1, d_dim):
                E = np.zeros((d_dim, d_dim), dtype=np.float64)
                E[i, j] = E[j, i] = 1.0 / math.sqrt(2.0)
                basis.append(E)
        for m_k in range(1, d_dim):
            D = np.zeros((d_dim, d_dim), dtype=np.float64)
            for idx_d in range(m_k):
                D[idx_d, idx_d] = 1.0
            D[m_k, m_k] = -float(m_k)
            D /= math.sqrt(float(m_k * (m_k + 1)))
            basis.append(D)

        rng = np.random.default_rng(100 + d_dim)
        Q_raw = rng.standard_normal((d_dim, d_dim))
        Q0 = 0.5 * (Q_raw + Q_raw.T)
        Q0 -= (np.trace(Q0) / d_dim) * np.eye(d_dim)
        Q_mat = eps_q * Q0
        tr_Q2 = float(np.sum(Q_mat * Q_mat))

        def _mat_exp_sym(M: np.ndarray) -> np.ndarray:
            vals, vecs = np.linalg.eigh(M)
            return (vecs * np.exp(vals)[None, :]) @ vecs.T

        g0_inv = _mat_exp_sym(-Q_mat)
        n_bas = len(basis)
        G_metric = np.zeros((n_bas, n_bas), dtype=np.float64)
        V_list = []
        for Ea in basis:
            gp = _mat_exp_sym(Q_mat + eps_fd * Ea)
            gm = _mat_exp_sym(Q_mat - eps_fd * Ea)
            dg = (gp - gm) / (2.0 * eps_fd)
            V_list.append(g0_inv @ dg)
        for a in range(n_bas):
            for b in range(a, n_bas):
                val = float(np.sum(V_list[a] * V_list[b].T))
                G_metric[a, b] = G_metric[b, a] = val

        sign, ln_det_G = np.linalg.slogdet(G_metric)
        assert sign > 0
        ln_det_M_inv_half = 0.5 * float(ln_det_G)
        ln_det_M = -float(ln_det_G)
        ratio_G = float(ln_det_G / tr_Q2)
        ratio_half = float(ln_det_M_inv_half / tr_Q2)
        ratio_M = float(ln_det_M / tr_Q2)
        out[f"d_{d_dim}"] = {
            "n_traceless_sym_dof": int(n_bas),
            "ln_det_G_over_trQ2_measured": ratio_G,
            "exact_d_over_12": d_dim / 12.0,
            "rel_err_G_vs_d_over_12": float(abs(ratio_G - d_dim / 12.0) / (d_dim / 12.0)),
            "ln_det_M_inv_half_over_trQ2_measured": ratio_half,
            "exact_d_over_24": d_dim / 24.0,
            "rel_err_M_inv_half_vs_d_over_24": float(abs(ratio_half - d_dim / 24.0) / (d_dim / 24.0)),
            "ln_det_M_over_trQ2_measured": ratio_M,
            "exact_minus_d_over_12": -d_dim / 12.0,
            "rel_err_M_vs_minus_d_over_12": float(abs(ratio_M + d_dim / 12.0) / (d_dim / 12.0)),
        }
    return out


def eval_pi1_self_energy_integrand(
    p_ext: np.ndarray,
    hel: int,
    l_t: torch.Tensor,
    mu: float,
    scheme: str = "fdh_2pol",
    d_h4: float | None = None,
    mode_P: str = "full",
    include_lichnerowicz: bool = True,
    include_york: bool = True,
    nonuniform_constraints_mu0: bool = False,
) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor]:
    """Compute complete ADM 2-pt self-energy integrand:
      Pi^(1)(p^2=0) = Sigma_QQ + E_p^2 Sigma_PP + 2i E_p Sigma_QP
    Returns (pi_bub, pi_tad, pi_total, qp_cross_diag_check).
    """
    dev = l_t.device
    B = l_t.shape[0]
    n_pol = 2 if scheme == "fdh_2pol" else 5
    d_h4_val = (3.0 if scheme == "fdh_2pol" else 4.0) if d_h4 is None else float(d_h4)

    Q3 = ref_amp.spatial_tt_pol(p_ext, hel)[0]
    Q4 = np.zeros((4, 4), dtype=np.complex128)
    Q4[:3, :3] = Q3
    Q_p = torch.tensor(Q4, dtype=torch.complex128, device=dev)
    Q_pm = Q_p.conj()
    Ep = complex(p_ext[0])
    P_p = -1j * Ep * Q_p
    P_pm = +1j * Ep * Q_pm
    kp4 = np.zeros(4, dtype=np.complex128)
    kp4[:3] = p_ext[1:]
    kp = torch.tensor(kp4, dtype=torch.complex128, device=dev)
    Z44 = torch.zeros((4, 4), dtype=torch.complex128, device=dev)

    q0_3 = l_t.to(dtype=torch.complex128, device=dev)
    q1_3 = q0_3 + kp[:3].view(1, 3)
    mu_col = torch.full((B, 1), float(mu), dtype=torch.complex128, device=dev)
    q0 = torch.cat([q0_3, mu_col], dim=-1)
    q1 = torch.cat([q1_3, mu_col], dim=-1)
    w0 = torch.sqrt((q0_3 * q0_3).sum(dim=-1) + mu * mu)
    w1 = torch.sqrt((q1_3 * q1_3).sum(dim=-1) + mu * mu)
    B0 = build_d_dim_tt_modes(q0_3, mu, d_h4_val, scheme)
    B1 = build_d_dim_tt_modes(q1_3, mu, d_h4_val, scheme)

    # Bubble H3 * H3
    C1 = eval_H3_d([Q_p.view(1, 1, 1, 4, 4), B0.unsqueeze(2), B1.unsqueeze(1)], [kp.view(1, 1, 1, 4), q0.view(B, 1, 1, 4), (-q1).view(B, 1, 1, 4)])
    C2 = eval_H3_d([Q_pm.view(1, 1, 1, 4, 4), B1.unsqueeze(2), B0.unsqueeze(1)], [(-kp).view(1, 1, 1, 4), q1.view(B, 1, 1, 4), (-q0).view(B, 1, 1, 4)])
    BL = torch.zeros((B, 2 * n_pol, 2 * n_pol), dtype=torch.complex128, device=dev)
    BR = torch.zeros((B, 2 * n_pol, 2 * n_pol), dtype=torch.complex128, device=dev)
    BL[:, :n_pol, :n_pol] = C1
    BR[:, :n_pol, :n_pol] = C2

    E0 = torch.zeros(B, dtype=torch.complex128, device=dev)
    E1 = torch.full((B,), Ep, dtype=torch.complex128, device=dev)
    tr_bub = _trace_k2(E0, w0, BL, E1, w1, BR, n_pol)
    pi_bub = 0.5j * tr_bub

    # Tadpole H4
    def h4_b(Qa, Pa, Qb, Pb):
        Z = torch.zeros_like(B0)
        return eval_H4_d_sym(
            [Qa.view(1, 1, 1, 4, 4), Qb.view(1, 1, 1, 4, 4), torch.cat([B0, Z], dim=1).unsqueeze(2), torch.cat([B0, Z], dim=1).unsqueeze(1)],
            [Pa.view(1, 1, 1, 4, 4), Pb.view(1, 1, 1, 4, 4), torch.cat([Z, B0], dim=1).unsqueeze(2), torch.cat([Z, B0], dim=1).unsqueeze(1)],
            [kp.view(1, 1, 1, 4), (-kp).view(1, 1, 1, 4), q0.view(B, 1, 1, 4), (-q0).view(B, 1, 1, 4)],
            d_h4=d_h4_val,
            include_lichnerowicz=include_lichnerowicz,
            include_york=include_york,
            nonuniform_constraints_mu0=nonuniform_constraints_mu0,
        )

    if mode_P == "QQ_only":
        B_t = h4_b(Q_p, Z44, Q_pm, Z44)
        pi_bub_use = pi_bub
    elif mode_P == "PP_only":
        B_t = h4_b(Z44, P_p, Z44, P_pm)
        pi_bub_use = torch.zeros_like(pi_bub)
    elif mode_P == "QP_only":
        B_t = h4_b(Q_p, P_p, Q_pm, P_pm) - h4_b(Q_p, Z44, Q_pm, Z44) - h4_b(Z44, P_p, Z44, P_pm)
        pi_bub_use = torch.zeros_like(pi_bub)
    elif mode_P == "QQ_plus_PP":
        B_t = h4_b(Q_p, Z44, Q_pm, Z44) + h4_b(Z44, P_p, Z44, P_pm)
        pi_bub_use = pi_bub
    elif mode_P == "full":
        B_t = h4_b(Q_p, P_p, Q_pm, P_pm)
        pi_bub_use = pi_bub
    else:
        raise ValueError(mode_P)

    qq = B_t[:, :n_pol, :n_pol].diagonal(dim1=-2, dim2=-1).sum(dim=-1)
    pp = B_t[:, n_pol:, n_pol:].diagonal(dim1=-2, dim2=-1).sum(dim=-1)
    qp_off = B_t[:, :n_pol, n_pol:].diagonal(dim1=-2, dim2=-1).sum(dim=-1)
    pi_tad = (-0.5j) * (0.5j / w0) * (qq + (w0 * w0) * pp)
    return pi_bub_use, pi_tad, pi_bub_use + pi_tad, qp_off


def _eval_pi1_pv_richardson(
    p_ext: np.ndarray,
    n_hat: np.ndarray,
    W_ang: np.ndarray,
    scheme: str,
    M_pv: float,
    R1: float,
    R2: float,
    n_rad: int,
    device: torch.device,
    cusp_split_r: float | None = None,
) -> dict[str, float]:
    """Evaluate 5-ghost PV Pi^(1)(0) with pointwise ghost summation and (R1, R2) 1/R^2 Richardson."""
    inv_2pi3 = 1.0 / ((2.0 * math.pi) ** 3)
    Ms, cs = pv_5ghost_params(M_pv)
    outs = []
    with torch.no_grad():
        for Rm in (R1, R2):
            rn, drn = _make_radial_panels_pv(M_pv, Rm, n_rad, cusp_split_r=cusp_split_r)
            lt = torch.tensor((rn[None, :, None] * n_hat[:, None, :]).reshape(-1, 3), dtype=torch.float64, device=device)
            wt = (drn[None, :] * (rn[None, :] ** 2) * W_ang[:, None] * inv_2pi3).reshape(-1)
            n_pts = len(wt)
            # Sum PV coefficients POINTWISE before multiplying by radial weight to prevent O(R^4 eps_mach) cancellation loss!
            acc_pt = {k: np.zeros(n_pts, dtype=np.complex128) for k in ("bub", "tad", "tot", "qq", "pp", "qp")}
            for Mr, cr in zip([0.0] + list(Ms), [1.0] + list(cs)):
                pb, pt, ptot, _ = eval_pi1_self_energy_integrand(p_ext, -2, lt, float(Mr), scheme, mode_P="full")
                _, _, p_qq, _ = eval_pi1_self_energy_integrand(p_ext, -2, lt, float(Mr), scheme, mode_P="QQ_only")
                _, _, p_pp, _ = eval_pi1_self_energy_integrand(p_ext, -2, lt, float(Mr), scheme, mode_P="PP_only")
                _, _, p_qp, _ = eval_pi1_self_energy_integrand(p_ext, -2, lt, float(Mr), scheme, mode_P="QP_only")
                acc_pt["bub"] += cr * pb.cpu().numpy()
                acc_pt["tad"] += cr * pt.cpu().numpy()
                acc_pt["tot"] += cr * ptot.cpu().numpy()
                acc_pt["qq"] += cr * p_qq.cpu().numpy()
                acc_pt["pp"] += cr * p_pp.cpu().numpy()
                acc_pt["qp"] += cr * p_qp.cpu().numpy()
            outs.append({k: complex(np.sum(wt * acc_pt[k])) for k in acc_pt})
    rich = {k: float(((R2**2 * outs[1][k] - R1**2 * outs[0][k]) / (R2**2 - R1**2)).real) for k in outs[0]}
    pv_sum_c = float(1.0 + np.sum(cs))
    return {
        "scheme": scheme,
        "M_pv": float(M_pv),
        "R1": float(R1),
        "R2": float(R2),
        "cusp_split": bool(cusp_split_r is not None),
        **rich,
        "cancel_ratio_tot_over_bub": float(abs(rich["tot"]) / max(abs(rich["bub"]), 1e-30)),
        "cancel_frac_1_minus_abs_tot_over_bub": float(1.0 - abs(rich["tot"]) / max(abs(rich["bub"]), 1e-30)),
        "darboux_pv_weight_sum": pv_sum_c,
        "darboux_dimreg_d_3_minus_2eps": 0.0,
    }


def run_test2_self_energy(
    device: torch.device,
    n_theta: int = 6,
    n_phi: int = 12,
    n_rad: int = 10,
    M_pv_list: tuple[float, ...] = (1.5, 2.5, 4.0, 6.0),
    schemes: tuple[str, ...] = ("fdh_2pol", "hv_5pol_4d"),
    include_legacy_300_500: bool = True,
) -> dict[str, Any]:
    """Complete Test 2:
    1) Wave 2.5 naive 3D cutoff comparison (Lambda = 4, 8, 12) showing Lambda^4 and E_p^2 Sigma_PP Lambda^2 failure;
    2) Covariant 5-ghost PV with Panel-1 |k_p| cusp split + (R1, R2) = (1000, 2000) pointwise PV;
    3) Explicit comparison to unsplit (300, 500) demonstrating removal of M_pv=6.0 tail/cusp flip;
    4) Darboux metric Jacobian verification in d = 3, 4, 5: ln det G_Q = +(d/12) tr(Q^2),
       ln det M^{-1/2} = +(d/24) tr(Q^2), ln det M = -(d/12) tr(Q^2), PV sum ~ 1e-16, dim-reg = 0.0.
    """
    t0 = time.monotonic()
    p4 = ref_amp.make_4pt_kinematics(1.2, math.pi / 3.0, 0.4, (0.31, -0.47, 0.22), (0.18, -0.12, 0.21))
    p_ext = p4[0]
    kp_norm = float(np.linalg.norm(np.real(p_ext[1:])))
    n_hat, W_ang = make_s2_grid(n_theta, n_phi)
    inv_2pi3 = 1.0 / ((2.0 * math.pi) ** 3)

    # 1. Naive 3D ball cutoff comparison
    x_u, w_u = np.polynomial.legendre.leggauss(n_rad)
    naive_3d = []
    with torch.no_grad():
        for lam in (4.0, 8.0, 12.0):
            rn = 0.5 * lam * (x_u + 1.0)
            drn = 0.5 * lam * w_u
            lt = torch.tensor((rn[None, :, None] * n_hat[:, None, :]).reshape(-1, 3), dtype=torch.float64, device=device)
            wt = torch.tensor((drn[None, :] * (rn[None, :] ** 2) * W_ang[:, None] * inv_2pi3).reshape(-1), dtype=torch.complex128, device=device)
            comps = {}
            for mp in ("QQ_only", "PP_only", "QP_only", "full"):
                _, _, ptot, _ = eval_pi1_self_energy_integrand(p_ext, -2, lt, 0.0, "fdh_2pol", mode_P=mp)
                comps[mp] = complex((wt * ptot).sum().item()).real
            # Darboux metric on bar_gamma = exp(Q):
            # ln det G_Q = +(d/12) tr(Q^2), M = G_Q^{-1} => ln det M = -(d/12) tr(Q^2),
            # and ln det M^{-1/2} = +(1/2) ln det G_Q = +(d/24) tr(Q^2) in Z = int dQ det(G_Q)^{1/2} exp(-S_E).
            # In the effective Hamiltonian/self-energy shift (-1/2 ln det G_Q delta^{(d)}(0)),
            # for tr(Q_p Q_pm) = 1.0 and 3D ball delta^{(3)}(0)_Lambda = Lambda^3 / (6 pi^2):
            darboux_3d = -(3.0 / 24.0) * (lam ** 3) / (6.0 * math.pi**2)
            naive_3d.append({"Lambda": float(lam), **comps, "darboux_tadpole_3d": float(darboux_3d)})

    # 2. Fixed covariant 5-ghost PV: cusp-split Panel 1 [0, |k_p|, 3.0] + (R1, R2) = (1000, 2000)
    pv_results = []
    for sch in schemes:
        for M_pv in M_pv_list:
            pv_results.append(
                _eval_pi1_pv_richardson(
                    p_ext, n_hat, W_ang, sch, M_pv, 1000.0, 2000.0, n_rad, device, cusp_split_r=kp_norm
                )
            )

    legacy_unsplit = []
    if include_legacy_300_500:
        for sch in schemes:
            for M_pv in M_pv_list:
                legacy_unsplit.append(
                    _eval_pi1_pv_richardson(
                        p_ext, n_hat, W_ang, sch, M_pv, 300.0, 500.0, n_rad, device, cusp_split_r=None
                    )
                )

    # 3. Exact d = 3 - 2*eps slope verification on r=30 shell
    l_r = torch.tensor(30.0 * n_hat, dtype=torch.float64, device=device)
    w_r = torch.tensor((30.0**2) * W_ang * inv_2pi3, dtype=torch.complex128, device=device)
    with torch.no_grad():
        s_fdh = complex((w_r * eval_pi1_self_energy_integrand(p_ext, -2, l_r, 0.0, "fdh_2pol")[2]).sum().item()).real
        s_hv4 = complex((w_r * eval_pi1_self_energy_integrand(p_ext, -2, l_r, 0.0, "hv_5pol_4d")[2]).sum().item()).real

    darboux_num = verify_darboux_metric_jacobian()

    return {
        "naive_3d_cutoff": naive_3d,
        "panel1_cusp_split_kp_norm": kp_norm,
        "richardson_radii": [1000.0, 2000.0],
        "covariant_pv": pv_results,
        "legacy_unsplit_300_500_comparison": legacy_unsplit,
        "shell_r30_comparison": {
            "S_fdh_2pol": float(s_fdh),
            "S_hv_5pol_4d": float(s_hv4),
            "ratio_hv4_over_fdh": float(s_hv4 / s_fdh),
        },
        "darboux_analytic": {
            "ln_det_G_Q": "+(d/12) * tr(Q^2)",
            "ln_det_M_inv_half": "+(d/24) * tr(Q^2)",
            "ln_det_M": "-(d/12) * tr(Q^2)",
            "effective_potential_tadpole_coeff": "-(d/24) * tr(Q^2) * delta^(d)(0)",
            "dimreg_tadpole_integral": 0.0,
            "pv_weight_sum_1_plus_sum_cr": float(1.0 + np.sum(pv_5ghost_params(2.5)[1])),
            "numerical_metric_jacobian": darboux_num,
        },
        "wall_time_s": float(time.monotonic() - t0),
    }


# =============================================================================
# 7. Test 3: Covariant --++ Weinberg IR, CM Pinch, Boost Invariance & DN EFT
# =============================================================================

def eval_mmpp_covariant_amplitude(
    p4: list[np.ndarray],
    m_ir: float,
    M_pv: float = 3.0,
    R_split: float = 6.0,
    R_max: float = 180.0,
    scheme: str = "fdh_2pol",
    device: torch.device = torch.device("cpu"),
    n_bg_th: int = 12,
    n_bg_ph: int = 24,
    n_cap_lo: int = 10,
    n_cap_hi: int = 8,
    n_cap_ph: int = 10,
    sigma2: float = 0.06,
    n_rad_ir: int = 6,
    n_rad_uv: int = 8,
    include_lichnerowicz: bool = True,
    include_york: bool = True,
    nonuniform_constraints_mu0: bool = False,
) -> dict[str, Any]:
    """Evaluate covariant uniform-mu^2 + 5-ghost PV --++ amplitude M_4^{(1)} / M_4^{tree}.

    Default collinear bump quadrature uses (12x24, 10, 8, 10, sigma2=0.06), reducing
    s_cut overlap bias at m_ir=0.08 from -3.28% (W4-1 sigma2=0.14) down to -1.18%.
    """
    tree = ref_amp.klt_einstein_m4_mhv(p4, (0, 1))
    ks = [np.real(p[1:]) for p in p4]
    inv_2pi3 = 1.0 / ((2.0 * math.pi) ** 3)
    P_s4 = p4[0] + p4[1]

    poles = [
        -ks[0] / np.linalg.norm(ks[0]),
        -ks[1] / np.linalg.norm(ks[1]),
        +ks[2] / np.linalg.norm(ks[2]),
        +ks[3] / np.linalg.norm(ks[3]),
    ]
    n_sc, W_sc = rt.build_bump_collinear_s2(
        poles,
        n_bg_th=n_bg_th,
        n_bg_ph=n_bg_ph,
        n_cap_lo=n_cap_lo,
        n_cap_hi=n_cap_hi,
        n_cap_ph=n_cap_ph,
        sigma2=sigma2,
        s_mid=0.06,
        s_max=1.8,
        eps_s=max(1e-6, 0.02 * m_ir * m_ir),
    )
    r_star = ref_amp.exact_threshold_radius(n_sc, P_s4, m_ir)
    delta = 0.25 * r_star
    xl, wl = np.polynomial.legendre.leggauss(n_rad_ir)
    xp, wp = np.polynomial.legendre.leggauss(max(4, n_rad_ir - 1))
    xu, wu = np.polynomial.legendre.leggauss(n_rad_ir)
    eps_r = max(2e-4, 0.3 * m_ir)

    t_lo = 0.5 * (xl[None, :] + 1.0)
    wt_lo = 0.5 * wl[None, :]
    a_lo = np.maximum(0.0, (r_star - delta))[:, None]
    lf_lo = np.log(1.0 + a_lo / eps_r)
    r_lo = eps_r * (np.exp(lf_lo * t_lo) - 1.0)
    w_lo = lf_lo * (r_lo + eps_r) * wt_lo

    t_pv = 0.5 * (xp[None, :] + 1.0)
    wt_pv = 0.5 * wp[None, :]
    lf_pv = np.log(1.0 + delta[:, None] / eps_r)
    u_pv = eps_r * (np.exp(lf_pv * t_pv) - 1.0)
    w_pv = lf_pv * (u_pv + eps_r) * wt_pv

    a_uv = (r_star + delta)[:, None]
    t_uv = 0.5 * (xu[None, :] + 1.0)
    wt_uv = 0.5 * wu[None, :]
    lr_uv = np.log(np.maximum(1.00001, R_split / a_uv))
    r_uv = a_uv * np.exp(lr_uv * t_uv)
    w_uv = r_uv * lr_uv * wt_uv

    r_all = np.concatenate([r_lo, r_star[:, None] - u_pv, r_star[:, None] + u_pv, r_uv], axis=1)
    w_all = np.concatenate([w_lo, w_pv, w_pv, w_uv], axis=1)
    w3d_ir = (w_all * (r_all ** 2) * W_sc[:, None] * inv_2pi3).reshape(-1)
    l_ir = (r_all[:, :, None] * n_sc[:, None, :]).reshape(-1, 3)

    Es = abs(float(np.real(P_s4[0])))
    P_vec = np.real(P_s4[1:])
    E_s_rest = math.sqrt(max(0.0, Es * Es - float(np.dot(P_vec, P_vec))))

    Ms, cs = pv_5ghost_shifted(m_ir, M_pv)

    with torch.no_grad():
        ir_m0 = 0j
        bs = 4096 if device.type == "cuda" else 512
        for s_i in range(0, len(w3d_ir), bs):
            e_i = min(len(w3d_ir), s_i + bs)
            lt_b = torch.tensor(l_ir[s_i:e_i], dtype=torch.float64, device=device)
            wt_b = torch.tensor(w3d_ir[s_i:e_i], dtype=torch.complex128, device=device)
            res = eval_adm_4d(
                p4, (-2, -2, +2, +2), lt_b, mu=m_ir, scheme=scheme,
                include_lichnerowicz=include_lichnerowicz,
                include_york=include_york,
                nonuniform_constraints_mu0=nonuniform_constraints_mu0,
            )
            ir_m0 += complex((wt_b * res["total"]).sum().item()) / tree

        s_cut_res = 0j
        if E_s_rest > 2.0 * m_ir + 1e-8:
            p_par = n_sc @ P_vec
            P2 = float(np.dot(P_vec, P_vec))
            m2 = float(m_ir * m_ir)
            w0_s = np.sqrt(r_star**2 + m2)
            ws_s = np.sqrt(r_star**2 + 2.0 * r_star * p_par + P2 + m2)
            gp = (r_star / w0_s) + ((r_star + p_par) / ws_s)
            d_cut = np.maximum(1e-6 * r_star, 1e-8)
            r_p = r_star + d_cut
            r_m = r_star - d_cut
            res_p = np.zeros(len(n_sc), dtype=np.complex128)
            res_m = np.zeros(len(n_sc), dtype=np.complex128)
            for s_i in range(0, len(n_sc), bs):
                e_i = min(len(n_sc), s_i + bs)
                res_p[s_i:e_i] = eval_adm_4d(
                    p4, (-2, -2, +2, +2),
                    torch.tensor(r_p[s_i:e_i, None] * n_sc[s_i:e_i], dtype=torch.float64, device=device),
                    mu=m_ir, scheme=scheme,
                    include_lichnerowicz=include_lichnerowicz, include_york=include_york,
                    nonuniform_constraints_mu0=nonuniform_constraints_mu0,
                )["total"].cpu().numpy()
                res_m[s_i:e_i] = eval_adm_4d(
                    p4, (-2, -2, +2, +2),
                    torch.tensor(r_m[s_i:e_i, None] * n_sc[s_i:e_i], dtype=torch.float64, device=device),
                    mu=m_ir, scheme=scheme,
                    include_lichnerowicz=include_lichnerowicz, include_york=include_york,
                    nonuniform_constraints_mu0=nonuniform_constraints_mu0,
                )["total"].cpu().numpy()

            def d_pinch(rv):
                return Es - np.sqrt(rv**2 + m2) - np.sqrt(rv**2 + 2.0 * rv * p_par + P2 + m2)

            R_pole = 0.5 * (d_pinch(r_p) * res_p + d_pinch(r_m) * res_m)
            s_cut_res = complex(np.sum(W_sc * inv_2pi3 * (r_star**2 / np.abs(gp)) * (-1j * math.pi) * R_pole)) / tree

        n_g, W_g = make_s2_grid(max(4, n_bg_th), max(8, n_bg_ph))
        xg, wg = np.polynomial.legendre.leggauss(n_rad_uv)
        r_g = 0.5 * R_split * (xg + 1.0)
        dr_g = 0.5 * R_split * wg
        lt_g = torch.tensor((r_g[None, :, None] * n_g[:, None, :]).reshape(-1, 3), dtype=torch.float64, device=device)
        wt_g = torch.tensor((dr_g[None, :] * (r_g[None, :] ** 2) * W_g[:, None] * inv_2pi3).reshape(-1), dtype=torch.complex128, device=device)
        ir_ghosts = 0j
        for Mr, cr in zip(Ms, cs):
            rg = eval_adm_4d(
                p4, (-2, -2, +2, +2), lt_g, mu=float(Mr), scheme=scheme,
                include_lichnerowicz=include_lichnerowicz, include_york=include_york,
                nonuniform_constraints_mu0=nonuniform_constraints_mu0,
            )["total"]
            ir_ghosts += cr * complex((wt_g * rg).sum().item()) / tree

        xuv, wuv = np.polynomial.legendre.leggauss(n_rad_uv)
        tu = 0.5 * (xuv + 1.0)
        wtu = 0.5 * wuv
        b_mid = max(20.0, 5.0 * M_pv)
        l_u1 = math.log(b_mid / R_split)
        r_u1 = R_split * np.exp(l_u1 * tu)
        dr_u1 = r_u1 * l_u1 * wtu
        l_u2 = math.log(R_max / b_mid)
        r_u2 = b_mid * np.exp(l_u2 * tu)
        dr_u2 = r_u2 * l_u2 * wtu
        r_uv_c = np.concatenate([r_u1, r_u2])
        dr_uv_c = np.concatenate([dr_u1, dr_u2])
        lt_uv = torch.tensor((r_uv_c[None, :, None] * n_g[:, None, :]).reshape(-1, 3), dtype=torch.float64, device=device)
        wt_uv_c = torch.tensor((dr_uv_c[None, :] * (r_uv_c[None, :] ** 2) * W_g[:, None] * inv_2pi3).reshape(-1), dtype=torch.complex128, device=device)

        uv_pv = 0j
        uv_m0 = 0j
        for idx_m, (Mr, cr) in enumerate(zip([m_ir] + list(Ms), [1.0] + list(cs))):
            ruv = eval_adm_4d(
                p4, (-2, -2, +2, +2), lt_uv, mu=float(Mr), scheme=scheme,
                include_lichnerowicz=include_lichnerowicz, include_york=include_york,
                nonuniform_constraints_mu0=nonuniform_constraints_mu0,
            )["total"]
            val_m = complex((wt_uv_c * ruv).sum().item()) / tree
            uv_pv += cr * val_m
            if idx_m == 0:
                uv_m0 = val_m

    tot_pv = ir_m0 + s_cut_res + ir_ghosts + uv_pv
    return {
        "m_ir": float(m_ir),
        "total_pv_ratio": [tot_pv.real, tot_pv.imag],
        "ir_m0": [ir_m0.real, ir_m0.imag],
        "s_cut_res": [s_cut_res.real, s_cut_res.imag],
        "ir_ghosts": [ir_ghosts.real, ir_ghosts.imag],
        "uv_pv": [uv_pv.real, uv_pv.imag],
        "uv_m0_unreg": [uv_m0.real, uv_m0.imag],
    }


def eval_cm_local_ball_0p15_pinch(device: torch.device) -> dict[str, Any]:
    """Direct local 0.15-ball evaluation around CM pinch corners at m_ir in {0.020, 0.008}.
    Recovers c_{-1} ~ +0.00668 / m_IR (4-corner sum) and ~ +0.00671 / m_IR (4 * (-k0)),
    reconciling Wave 4's global s_cut-grid fit (~+0.0038) with Wave 2.5's +0.00668.
    """
    p4_cm = ref_amp.make_4pt_kinematics(1.2, math.pi / 3.0, 0.4, (0.31, -0.47, 0.22), (0.0, 0.0, 0.0))
    tr_cm = ref_amp.klt_einstein_m4_mhv(p4_cm, (0, 1))
    ks_cm = [np.real(p[1:]) for p in p4_cm]
    corners = [-ks_cm[0], -ks_cm[1], +ks_cm[2], +ks_cm[3]]
    inv_2pi3 = 1.0 / ((2.0 * math.pi) ** 3)
    n_s, W_s = make_s2_grid(4, 8)
    xb, wb = np.polynomial.legendre.leggauss(10)
    ub, wub = 0.5 * (xb + 1.0), 0.5 * wb

    balls: dict[str, Any] = {}
    with torch.no_grad():
        for mir in (0.020, 0.008):
            lf = math.log(1.0 + 0.15 / (0.5 * mir))
            rb = (0.5 * mir) * (np.exp(lf * ub) - 1.0)
            drb = lf * (rb + 0.5 * mir) * wub
            ws = torch.tensor((drb[None, :] * (rb[None, :] ** 2) * W_s[:, None] * inv_2pi3).reshape(-1), dtype=torch.complex128, device=device)
            sum_tot = 0.0
            sum_bub = 0.0
            sum_nolich = 0.0
            c0_tot = 0.0
            c0_bub = 0.0
            for idx_c, c_pt in enumerate(corners):
                pts = torch.tensor((c_pt[None, None, :] + rb[None, :, None] * n_s[:, None, :]).reshape(-1, 3), dtype=torch.float64, device=device)
                rf = eval_adm_4d(p4_cm, (-2, -2, +2, +2), pts, mu=mir, scheme="fdh_2pol")
                rnl = eval_adm_4d(p4_cm, (-2, -2, +2, +2), pts, mu=mir, scheme="fdh_2pol", include_lichnerowicz=False)
                vt = float(complex((ws * rf["total"]).sum().item() / tr_cm).real)
                vb = float(complex((ws * rf["bubble"]).sum().item() / tr_cm).real)
                vn = float(complex((ws * rnl["total"]).sum().item() / tr_cm).real)
                sum_tot += vt
                sum_bub += vb
                sum_nolich += vn
                if idx_c == 0:
                    c0_tot, c0_bub = vt, vb
            balls[f"{mir:.3f}"] = {
                "4corners_tot": sum_tot,
                "4corners_bub": sum_bub,
                "4corners_no_lich": sum_nolich,
                "4x_k0_tot": 4.0 * c0_tot,
                "4x_k0_bub": 4.0 * c0_bub,
            }

    d_inv_m = (1.0 / 0.008) - (1.0 / 0.020)
    return {
        "radius": 0.15,
        "balls": balls,
        "c_inv_m_4corners_sum": float((balls["0.008"]["4corners_tot"] - balls["0.020"]["4corners_tot"]) / d_inv_m),
        "c_inv_m_4x_k0": float((balls["0.008"]["4x_k0_tot"] - balls["0.020"]["4x_k0_tot"]) / d_inv_m),
        "c_inv_m_no_lich": float((balls["0.008"]["4corners_no_lich"] - balls["0.020"]["4corners_no_lich"]) / d_inv_m),
        "wave25_cm_pinch_coeff": 0.00668,
    }


def _finalize_test3_from_parts(
    uv_ir_shells: list[dict[str, Any]],
    ir_coulomb_pole_tamper: dict[str, Any],
    local_ball_0p15_pinch: dict[str, Any],
    boosted_scan: list[dict[str, Any]],
    cm_scan: list[dict[str, Any]],
    cm_nolich_scan: list[dict[str, Any]],
    res_bi_b2: complex,
    dn_angle_scan: list[dict[str, Any]],
    m_ir_scan: tuple[float, ...],
    wall_time_s: float,
) -> dict[str, Any]:
    ms = np.array([r["m_ir"] for r in boosted_scan], dtype=np.float64)
    L_ir = np.log(1.0 / (ms * ms))
    re_b = np.array([r["fdh_2pol"][0] for r in boosted_scan])
    im_b = np.array([r["fdh_2pol"][1] for r in boosted_scan])
    re_dn = np.array([r["dn_ratio"][0] for r in boosted_scan])
    im_dn = np.array([r["dn_ratio"][1] for r in boosted_scan])
    im_dn_ex = np.array([r["dn_im_exact_m"] for r in boosted_scan])

    A_re = np.column_stack([L_ir, np.ones_like(L_ir)])
    c_re_b = np.linalg.lstsq(A_re, re_b, rcond=None)[0]
    c_re_dn = np.linalg.lstsq(A_re, re_dn, rcond=None)[0]
    A_im = np.column_stack([L_ir**2, L_ir, np.ones_like(L_ir)])
    c_im_b = np.linalg.lstsq(A_im, im_b, rcond=None)[0]
    c_im_dn = np.linalg.lstsq(A_im, im_dn_ex, rcond=None)[0]
    c_im_lin_b = np.linalg.lstsq(A_re, im_b, rcond=None)[0]
    c_im_lin_dn = np.linalg.lstsq(A_re, im_dn, rcond=None)[0]

    re_cm = np.array([r["fdh_2pol"][0] for r in cm_scan])
    re_cm_nl = np.array([r["fdh_2pol_no_lich"][0] for r in cm_nolich_scan])
    A_cm = np.column_stack([1.0 / ms, L_ir, np.ones_like(ms)])
    c_cm = np.linalg.lstsq(A_cm, re_cm, rcond=None)[0]
    c_cm_nl = np.linalg.lstsq(A_cm, re_cm_nl, rcond=None)[0]

    idx_bi = min(2, len(m_ir_scan) - 1)
    m_bi = m_ir_scan[idx_bi]
    res_bi_b1 = complex(*boosted_scan[idx_bi]["fdh_2pol"])
    res_bi_cm = complex(*cm_scan[idx_bi]["fdh_2pol"])

    return {
        "uv_ir_shells": uv_ir_shells,
        "uv_ir_nonuniform_constraints_note": (
            "On UV shells [20,40]..[80,160], PV still cancels mu^{2k} up to k=4 in omega and B_q even when "
            "mu^2 is stripped from 1/K^2, so tamper_nonuniform_constraints_dRe stays ~2.7x smaller than uniform PV "
            "and is NOT a monotonic UV-shell inflation test; instead, stripping mu^2 from 1/K^2 breaks IR Coulomb "
            "regulation (see ir_coulomb_pole_tamper: >10,000x singular blowup at r=1e-3 around -k0)."
        ),
        "ir_coulomb_pole_tamper": ir_coulomb_pole_tamper,
        "boosted_ir_scan": boosted_scan,
        "cm_ir_scan": cm_scan,
        "cm_nolich_ir_scan": cm_nolich_scan,
        "weinberg_fits": {
            "re_slope_adm": float(c_re_b[0]),
            "re_slope_dn_exact": float(c_re_dn[0]),
            "re_slope_rel_err": float(abs(c_re_b[0] - c_re_dn[0]) / max(abs(c_re_dn[0]), 1e-30)),
            "im_lin_slope_adm": float(c_im_lin_b[0]),
            "im_lin_slope_dn_exact": float(c_im_lin_dn[0]),
            "im_lin_slope_rel_err": float(abs(c_im_lin_b[0] - c_im_lin_dn[0]) / max(abs(c_im_lin_dn[0]), 1e-30)),
            "im_quad_ln2_adm": float(c_im_b[0]),
            "im_quad_ln2_dn": float(c_im_dn[0]),
            "im_quad_ln_adm": float(c_im_b[1]),
            "im_quad_ln_dn": float(c_im_dn[1]),
        },
        "cm_coulomb_pinch_fit": {
            "c_inv_m_cm_full_global_grid": float(c_cm[0]),
            "c_ln_cm_full_global_grid": float(c_cm[1]),
            "c_inv_m_cm_no_lich_global_grid": float(c_cm_nl[0]),
            "c_ln_cm_no_lich_global_grid": float(c_cm_nl[1]),
            "local_ball_0p15_pinch": local_ball_0p15_pinch,
            "wave25_cm_pinch_coeff": 0.00668,
        },
        "boost_invariance": {
            "m_ir": float(m_bi),
            "boost_1": [res_bi_b1.real, res_bi_b1.imag],
            "boost_2": [res_bi_b2.real, res_bi_b2.imag],
            "cm": [res_bi_cm.real, res_bi_cm.imag],
            "rel_diff_boost1_vs_boost2": float(abs(res_bi_b1 - res_bi_b2) / max(abs(res_bi_b1), 1e-30)),
            "rel_diff_boost1_vs_cm": float(abs(res_bi_b1 - res_bi_cm) / max(abs(res_bi_b1), 1e-30)),
        },
        "dunbar_norridge_angle_scan": dn_angle_scan,
        "wall_time_s": float(wall_time_s),
    }


def _run_test3_part_a(
    device: torch.device,
    m_ir_scan: tuple[float, ...],
    M_pv: float,
    n_bg_th: int,
    n_bg_ph: int,
    n_rad_ir: int,
    n_rad_uv: int,
    theta_scan: tuple[float, ...],
    run_hv: bool,
    shells: tuple[tuple[float, float], ...],
    n_cap_lo: int,
    n_cap_hi: int,
    n_cap_ph: int,
    sigma2: float,
) -> dict[str, Any]:
    t0 = time.monotonic()
    p4_b = ref_amp.make_4pt_kinematics(1.2, math.pi / 3.0, 0.4, (0.31, -0.47, 0.22), (0.18, -0.12, 0.21))
    p4_cm = ref_amp.make_4pt_kinematics(1.2, math.pi / 3.0, 0.4, (0.31, -0.47, 0.22), (0.0, 0.0, 0.0))
    s_0, t_0, u_0 = ref_amp.mandelstam_stu(p4_b)

    # 1. UV-IR mixing shells
    n_u, W_u = make_s2_grid(max(4, n_bg_th // 2), max(8, n_bg_ph // 2))
    inv_2pi3 = 1.0 / ((2.0 * math.pi) ** 3)
    xr, wr = np.polynomial.legendre.leggauss(5)
    tr_r = 0.5 * (xr + 1.0)
    wt_r = 0.5 * wr
    tr_b = ref_amp.klt_einstein_m4_mhv(p4_b, (0, 1))
    uv_ir_shells = []
    for rlo, rhi in shells:
        lr = math.log(rhi / rlo)
        rn = rlo * np.exp(lr * tr_r)
        drn = rn * lr * wt_r
        lt = torch.tensor((rn[None, :, None] * n_u[:, None, :]).reshape(-1, 3), dtype=torch.float64, device=device)
        wt = torch.tensor((drn[None, :] * (rn[None, :] ** 2) * W_u[:, None] * inv_2pi3).reshape(-1), dtype=torch.complex128, device=device)
        raw, pv_uni, pv_tamper = {}, {}, {}
        for mv in (0.10, 0.015):
            Ms, cs = pv_5ghost_shifted(mv, 1.5)
            with torch.no_grad():
                v0 = complex((wt * eval_adm_4d(p4_b, (-2, -2, +2, +2), lt, mu=mv, scheme="fdh_2pol")["total"]).sum().item()) / tr_b
                v_u = v0
                v_t = complex((wt * eval_adm_4d(p4_b, (-2, -2, +2, +2), lt, mu=mv, scheme="fdh_2pol", nonuniform_constraints_mu0=True)["total"]).sum().item()) / tr_b
                for Mr, cr in zip(Ms, cs):
                    v_u += cr * complex((wt * eval_adm_4d(p4_b, (-2, -2, +2, +2), lt, mu=float(Mr), scheme="fdh_2pol")["total"]).sum().item()) / tr_b
                    v_t += cr * complex((wt * eval_adm_4d(p4_b, (-2, -2, +2, +2), lt, mu=float(Mr), scheme="fdh_2pol", nonuniform_constraints_mu0=True)["total"]).sum().item()) / tr_b
            raw[mv], pv_uni[mv], pv_tamper[mv] = v0.real, v_u.real, v_t.real
        uv_ir_shells.append({
            "shell": [rlo, rhi],
            "wave2_no_pv_dRe": float(raw[0.10] - raw[0.015]),
            "wave4_uniform_pv_dRe": float(pv_uni[0.10] - pv_uni[0.015]),
            "tamper_nonuniform_constraints_dRe": float(pv_tamper[0.10] - pv_tamper[0.015]),
        })

    # IR Coulomb pole tamper at r=1e-3 around -k0 in CM (mu=0.05)
    tr_cm = ref_amp.klt_einstein_m4_mhv(p4_cm, (0, 1))
    vk0 = -np.real(p4_cm[0][1:])
    n_c, W_c = make_s2_grid(4, 8)
    pts_ir = torch.tensor(vk0[None, :] + 1e-3 * n_c, dtype=torch.float64, device=device)
    w_ir = torch.tensor(0.5 * ((1e-3) ** 3) * W_c * inv_2pi3, dtype=torch.complex128, device=device)
    with torch.no_grad():
        b_uni = float(abs(complex((w_ir * eval_adm_4d(p4_cm, (-2, -2, +2, +2), pts_ir, mu=0.05)["bubble"]).sum().item()) / tr_cm))
        b_nonuni = float(abs(complex((w_ir * eval_adm_4d(p4_cm, (-2, -2, +2, +2), pts_ir, mu=0.05, nonuniform_constraints_mu0=True)["bubble"]).sum().item()) / tr_cm))
    ir_coulomb_pole_tamper = {
        "r_shell": 1e-3,
        "mu": 0.05,
        "uniform_bubble_abs": b_uni,
        "nonuniform_constraints_mu0_bubble_abs": b_nonuni,
        "blowup_ratio": float(b_nonuni / max(b_uni, 1e-30)),
    }

    local_ball_0p15 = eval_cm_local_ball_0p15_pinch(device)

    common_kw = dict(
        M_pv=M_pv, device=device, n_bg_th=n_bg_th, n_bg_ph=n_bg_ph,
        n_cap_lo=n_cap_lo, n_cap_hi=n_cap_hi, n_cap_ph=n_cap_ph,
        sigma2=sigma2, n_rad_ir=n_rad_ir, n_rad_uv=n_rad_uv,
    )
    boosted_scan = []
    for mv in m_ir_scan:
        dn = ref_amp.continuum_mhv_dunbar_norridge_nonanalytic(s_0, t_0, u_0, mv)
        rb = eval_mmpp_covariant_amplitude(p4_b, mv, scheme="fdh_2pol", **common_kw)
        rb_hv = eval_mmpp_covariant_amplitude(p4_b, mv, scheme="hv_5pol_4d", **common_kw) if run_hv else None
        boosted_scan.append({
            "m_ir": float(mv),
            "fdh_2pol": rb["total_pv_ratio"],
            "hv_5pol_4d": (rb_hv["total_pv_ratio"] if rb_hv is not None else None),
            "dn_ratio": [dn["ratio_nonanalytic_total"].real, dn["ratio_nonanalytic_total"].imag],
            "dn_im_exact_m": dn["im_ratio_exact_finite_m"],
            "s_cut_fdh": rb["s_cut_res"],
        })

    idx_bi = min(2, len(m_ir_scan) - 1)
    m_bi = m_ir_scan[idx_bi]
    res_bi_b1 = complex(*boosted_scan[idx_bi]["fdh_2pol"])
    dn_angle_scan = []
    for th in theta_scan:
        p4_th = ref_amp.make_4pt_kinematics(1.2, th, 0.4, (0.31, -0.47, 0.22), (0.18, -0.12, 0.21))
        sth, tth, uth = ref_amp.mandelstam_stu(p4_th)
        dnth = ref_amp.continuum_mhv_dunbar_norridge_nonanalytic(sth, tth, uth, m_bi)
        if abs(th - math.pi / 3.0) < 1e-12:
            adm_th = res_bi_b1
        else:
            adm_th = complex(*eval_mmpp_covariant_amplitude(p4_th, m_bi, scheme="fdh_2pol", **common_kw)["total_pv_ratio"])
        ref_th = dnth["ratio_nonanalytic_total"]
        diff_th = adm_th - ref_th
        dn_angle_scan.append({
            "theta": float(th),
            "t_over_s": float(tth / sth),
            "adm_pv": [adm_th.real, adm_th.imag],
            "dn_nonanalytic": [ref_th.real, ref_th.imag],
            "diff_local_residual": [diff_th.real, diff_th.imag],
            "im_rel_err": float(abs(adm_th.imag - dnth["im_ratio_exact_finite_m"]) / max(abs(dnth["im_ratio_exact_finite_m"]), 1e-30)),
        })

    return {
        "uv_ir_shells": uv_ir_shells,
        "ir_coulomb_pole_tamper": ir_coulomb_pole_tamper,
        "local_ball_0p15_pinch": local_ball_0p15,
        "boosted_ir_scan": boosted_scan,
        "dn_angle_scan": dn_angle_scan,
        "m_ir_scan": list(m_ir_scan),
        "wall_time_s": float(time.monotonic() - t0),
    }


def _run_test3_part_b(
    device: torch.device,
    m_ir_scan: tuple[float, ...],
    M_pv: float,
    n_bg_th: int,
    n_bg_ph: int,
    n_rad_ir: int,
    n_rad_uv: int,
    n_cap_lo: int,
    n_cap_hi: int,
    n_cap_ph: int,
    sigma2: float,
) -> dict[str, Any]:
    t0 = time.monotonic()
    p4_cm = ref_amp.make_4pt_kinematics(1.2, math.pi / 3.0, 0.4, (0.31, -0.47, 0.22), (0.0, 0.0, 0.0))
    p4_b2 = ref_amp.make_4pt_kinematics(1.2, math.pi / 3.0, 0.4, (0.31, -0.47, 0.22), (-0.22, 0.15, -0.10))
    common_kw = dict(
        M_pv=M_pv, device=device, n_bg_th=n_bg_th, n_bg_ph=n_bg_ph,
        n_cap_lo=n_cap_lo, n_cap_hi=n_cap_hi, n_cap_ph=n_cap_ph,
        sigma2=sigma2, n_rad_ir=n_rad_ir, n_rad_uv=n_rad_uv,
    )
    cm_scan = []
    cm_nolich_scan = []
    for mv in m_ir_scan:
        rcm = eval_mmpp_covariant_amplitude(p4_cm, mv, scheme="fdh_2pol", **common_kw)
        rcm_nl = eval_mmpp_covariant_amplitude(p4_cm, mv, scheme="fdh_2pol", include_lichnerowicz=False, **common_kw)
        cm_scan.append({"m_ir": float(mv), "fdh_2pol": rcm["total_pv_ratio"]})
        cm_nolich_scan.append({"m_ir": float(mv), "fdh_2pol_no_lich": rcm_nl["total_pv_ratio"]})

    idx_bi = min(2, len(m_ir_scan) - 1)
    m_bi = m_ir_scan[idx_bi]
    res_bi_b2 = eval_mmpp_covariant_amplitude(p4_b2, m_bi, scheme="fdh_2pol", **common_kw)["total_pv_ratio"]
    return {
        "cm_ir_scan": cm_scan,
        "cm_nolich_ir_scan": cm_nolich_scan,
        "res_bi_b2": res_bi_b2,
        "wall_time_s": float(time.monotonic() - t0),
    }


def merge_test3_parts(part_a: dict[str, Any], part_b: dict[str, Any]) -> dict[str, Any]:
    return _finalize_test3_from_parts(
        uv_ir_shells=part_a["uv_ir_shells"],
        ir_coulomb_pole_tamper=part_a["ir_coulomb_pole_tamper"],
        local_ball_0p15_pinch=part_a["local_ball_0p15_pinch"],
        boosted_scan=part_a["boosted_ir_scan"],
        cm_scan=part_b["cm_ir_scan"],
        cm_nolich_scan=part_b["cm_nolich_ir_scan"],
        res_bi_b2=complex(*part_b["res_bi_b2"]),
        dn_angle_scan=part_a["dn_angle_scan"],
        m_ir_scan=tuple(part_a["m_ir_scan"]),
        wall_time_s=float(part_a["wall_time_s"] + part_b["wall_time_s"]),
    )


def run_test3_mhv_ir_and_dn(
    device: torch.device,
    m_ir_scan: tuple[float, ...] = (0.06, 0.04, 0.025, 0.015, 0.010),
    M_pv: float = 2.0,
    n_bg_th: int = 12,
    n_bg_ph: int = 24,
    n_rad_ir: int = 6,
    n_rad_uv: int = 8,
    theta_scan: tuple[float, ...] = (math.pi / 4.0, math.pi / 3.0, math.pi / 2.0),
    run_hv: bool = True,
    shells: tuple[tuple[float, float], ...] = ((20.0, 40.0), (40.0, 80.0), (80.0, 160.0)),
    n_cap_lo: int = 10,
    n_cap_hi: int = 8,
    n_cap_ph: int = 10,
    sigma2: float = 0.06,
) -> dict[str, Any]:
    """Complete Test 3 suite."""
    t0 = time.monotonic()
    pa = _run_test3_part_a(
        device, m_ir_scan, M_pv, n_bg_th, n_bg_ph, n_rad_ir, n_rad_uv,
        theta_scan, run_hv, shells, n_cap_lo, n_cap_hi, n_cap_ph, sigma2,
    )
    pb = _run_test3_part_b(
        device, m_ir_scan, M_pv, n_bg_th, n_bg_ph, n_rad_ir, n_rad_uv,
        n_cap_lo, n_cap_hi, n_cap_ph, sigma2,
    )
    res = merge_test3_parts(pa, pb)
    res["wall_time_s"] = float(time.monotonic() - t0)
    return res


# =============================================================================
# 8. Test 4: Finite-N Route C Band-Limited Gaunt P_N 1-Loop Convergence
# =============================================================================

def build_s2_ylm_projector_matrix(n_theta: int, n_phi: int, l_max: int) -> dict[str, Any]:
    """Exact orthonormal scalar spherical harmonic Y_{lm} transform matrices on S^2."""
    n_hat, W_ang = make_s2_grid(n_theta, n_phi)
    zg, _ = np.polynomial.legendre.leggauss(n_theta)
    phis = (np.arange(n_phi, dtype=np.float64) + 0.5) * (2.0 * math.pi / n_phi)

    P_lm = {}
    for m in range(l_max + 1):
        log_c = 0.5 * (math.log((2 * m + 1) / (4.0 * math.pi)) + math.lgamma(2 * m + 1) - 2.0 * math.lgamma(m + 1) - 2 * m * math.log(2.0))
        pmm = ((-1) ** m) * math.exp(log_c) * ((1.0 - zg * zg) ** (0.5 * m))
        P_lm[(m, m)] = pmm
        if m + 1 <= l_max:
            P_lm[(m + 1, m)] = zg * math.sqrt(2 * m + 3) * pmm
        for l in range(m + 2, l_max + 1):
            a = math.sqrt((4.0 * l * l - 1.0) / (l * l - m * m))
            b = math.sqrt(((l - 1) ** 2 - m * m) / (4.0 * (l - 1) ** 2 - 1.0))
            P_lm[(l, m)] = a * (zg * P_lm[(l - 1, m)] - b * P_lm[(l - 2, m)])

    rows = []
    ls = []
    for l in range(l_max + 1):
        for m in range(-l, l + 1):
            ma = abs(m)
            plm = P_lm[(l, ma)]
            phase = np.exp(1j * m * phis)
            if m < 0:
                plm = ((-1) ** ma) * plm
            Y = (plm[:, None] * phase[None, :]).reshape(-1)
            rows.append(Y)
            ls.append(l)

    U = np.stack(rows, axis=0)
    return {
        "n_hat": n_hat,
        "W_ang": W_ang,
        "U": U,
        "ls": np.array(ls, dtype=np.int64),
    }


def eval_adm_4d_with_gaunt_split(
    p4: list[np.ndarray],
    hels: tuple[int, ...],
    r_nodes: np.ndarray,
    dr_nodes: np.ndarray,
    s2_proj: dict[str, Any],
    N_list: list[int],
    mu: float,
    device: torch.device,
    scheme: str = "fdh_2pol",
    compute_full_integrand: bool = True,
    i_eps: float = 0.0,
) -> dict[str, Any]:
    """Compute BOTH:
    (1) Pointwise L^2(S^2) integrand truncation error ||I - P_N(I)|| / ||I|| at N in N_list;
    (2) Route C bilinear Gaunt-projected bubble amplitude sum_{l<=N} <A_L|Y_lm><Y_lm|A_R>
        vs N -> inf continuum on the SAME radial grid (with optional i_eps s-pole regularization).
    """
    n_hat = s2_proj["n_hat"]
    W_ang = s2_proj["W_ang"]
    U = s2_proj["U"]
    ls = s2_proj["ls"]
    n_ang = n_hat.shape[0]
    n_rad = len(r_nodes)
    inv_2pi3 = 1.0 / ((2.0 * math.pi) ** 3)
    n_pol = 2 if scheme == "fdh_2pol" else 5
    d_h4_val = 3.0 if scheme == "fdh_2pol" else 4.0

    Es, Qs, Ps, ks, ev_tmp = _ext_4pt_tensors_4d(p4, hels, device)
    lt = torch.tensor((r_nodes[None, :, None] * n_hat[:, None, :]).reshape(-1, 3), dtype=torch.float64, device=device)
    B = lt.shape[0]

    with torch.no_grad():
        res_full = (
            eval_adm_4d(p4, hels, lt, mu=mu, scheme=scheme, i_eps=i_eps)["total"].cpu().numpy().reshape(n_ang, n_rad)
            if compute_full_integrand
            else None
        )

        l_c = lt.to(torch.complex128)
        line_c = {}

        def get_l(mask):
            if mask not in line_c:
                E_sh = torch.zeros((), dtype=torch.complex128, device=device)
                k_sh3 = torch.zeros(3, dtype=torch.complex128, device=device)
                for r in range(4):
                    if mask & (1 << r):
                        E_sh = E_sh + Es[r]
                        k_sh3 = k_sh3 + ks[r][:3]
                q3 = l_c + k_sh3.view(1, 3)
                q4 = torch.cat([q3, torch.full((B, 1), float(mu), dtype=torch.complex128, device=device)], dim=-1)
                w = torch.sqrt((q3 * q3).sum(dim=-1) + mu * mu)
                if i_eps != 0.0:
                    w = w - 1j * i_eps
                Bq = build_d_dim_tt_modes(q3, mu, d_h4_val, scheme)
                line_c[mask] = (E_sh.expand(B), q4, w, Bq)
            return line_c[mask]

        def get_H4_pair(pair, mi, mo):
            r1, r2 = min(pair), max(pair)
            _, qi, _, Bi = get_l(mi)
            _, qo, _, Bo = get_l(mo)
            Z = torch.zeros_like(Bi)
            return eval_H4_d_sym(
                [Qs[r1].view(1, 1, 1, 4, 4), Qs[r2].view(1, 1, 1, 4, 4), torch.cat([Bi, Z], dim=1).unsqueeze(2), torch.cat([Bo, Z], dim=1).unsqueeze(1)],
                [Ps[r1].view(1, 1, 1, 4, 4), Ps[r2].view(1, 1, 1, 4, 4), torch.cat([Z, Bi], dim=1).unsqueeze(2), torch.cat([Z, Bo], dim=1).unsqueeze(1)],
                [ks[r1].view(1, 1, 1, 4), ks[r2].view(1, 1, 1, 4), qi.view(B, 1, 1, 4), (-qo).view(B, 1, 1, 4)],
                d_h4=d_h4_val,
            )

        bub_L_list, bub_R_list = [], []
        for (S0, S1), w_cls in ev_tmp.bub_classes:
            m0 = 0
            m1 = (1 << S0[0]) | (1 << S0[1])
            E0, _, w0, _ = get_l(m0)
            E1, _, w1, _ = get_l(m1)
            u1, l1 = -E0 - w0, -E0 + w0
            u2, l2 = -E1 - w1, -E1 + w1
            AU1, AL1 = _prop_residues(w0, n_pol)
            AU2, AL2 = _prop_residues(w1, n_pol)
            B0 = get_H4_pair(S0, m0, m1)
            B1 = get_H4_pair(S1, m1, m0)
            M1_L = torch.matmul(AU1, B0) * (w_cls * 1j / (u1 - l2)).view(B, 1, 1)
            M1_R = torch.matmul(AL2, B1).transpose(-1, -2)
            M2_L = torch.matmul(AL1, B0) * (w_cls * 1j / (u2 - l1)).view(B, 1, 1)
            M2_R = torch.matmul(AU2, B1).transpose(-1, -2)
            bub_L_list.append(M1_L.reshape(B, -1).cpu().numpy().reshape(n_ang, n_rad, -1))
            bub_R_list.append(M1_R.reshape(B, -1).cpu().numpy().reshape(n_ang, n_rad, -1))
            bub_L_list.append(M2_L.reshape(B, -1).cpu().numpy().reshape(n_ang, n_rad, -1))
            bub_R_list.append(M2_R.reshape(B, -1).cpu().numpy().reshape(n_ang, n_rad, -1))

    w_r3 = dr_nodes * (r_nodes ** 2) * inv_2pi3
    if res_full is not None:
        UW = U.conj() * W_ang[None, :]
        coeffs_full = UW @ res_full
        full_norm2 = float(np.sum(W_ang[:, None] * (np.abs(res_full) ** 2) * w_r3[None, :]))
        max_abs_integrand = float(np.max(np.abs(res_full)))
    else:
        coeffs_full = None
        full_norm2 = 1.0
        max_abs_integrand = None

    bub_cont = 0j
    for L_arr, R_arr in zip(bub_L_list, bub_R_list):
        dot_ang = np.sum(L_arr * R_arr, axis=-1)
        bub_cont += complex(np.sum(W_ang[:, None] * dot_ang * w_r3[None, :]))

    cL_list = [np.einsum("ma,ark->mrk", U.conj() * W_ang[None, :], L_arr) for L_arr in bub_L_list]
    cR_list = [np.einsum("ma,ark->mrk", U * W_ang[None, :], R_arr) for R_arr in bub_R_list]

    conv = []
    for N_cut in N_list:
        mask_N = ls <= N_cut
        if res_full is not None and coeffs_full is not None:
            proj_I = U[mask_N].T @ coeffs_full[mask_N]
            err_I2 = float(np.sum(W_ang[:, None] * (np.abs(res_full - proj_I) ** 2) * w_r3[None, :]))
            rel_I = math.sqrt(max(0.0, err_I2) / max(full_norm2, 1e-30))
        else:
            rel_I = None
        bub_N = 0j
        for cL, cR in zip(cL_list, cR_list):
            rad_val = np.sum(cL[mask_N] * cR[mask_N], axis=(0, 2))
            bub_N += complex(np.sum(rad_val * w_r3))
        rel_bub = float(abs(bub_N - bub_cont) / max(abs(bub_cont), 1e-30))
        conv.append({
            "N": int(N_cut),
            "integrand_L2_rel_err": (float(rel_I) if rel_I is not None else None),
            "gaunt_bilinear_bub_N": [bub_N.real, bub_N.imag],
            "gaunt_bilinear_bub_rel_err": float(rel_bub),
        })

    return {
        "i_eps": float(i_eps),
        "max_abs_integrand": max_abs_integrand,
        "continuum_bub": [bub_cont.real, bub_cont.imag],
        "N_convergence": conv,
    }


def _make_r_t4(n_rad: int, R_hi: float = 12.0) -> tuple[np.ndarray, np.ndarray]:
    x, w = np.polynomial.legendre.leggauss(n_rad)
    u = 0.5 * (x + 1.0)
    wu = 0.5 * w
    r1 = 0.1 + 2.4 * u
    dr1 = 2.4 * wu
    l2 = math.log(R_hi / 2.5)
    r2 = 2.5 * np.exp(l2 * u)
    dr2 = r2 * l2 * wu
    return np.concatenate([r1, r2]), np.concatenate([dr1, dr2])


def _run_test4_sub(
    device: torch.device,
    sub_kind: str,
    N_list: list[int],
    n_theta: int,
    n_phi: int,
    rad_orders: list[int],
    uv_ir_N_list: list[int],
    n_rad_uv_shell: int,
) -> dict[str, Any]:
    t0 = time.monotonic()
    p4_b = ref_amp.make_4pt_kinematics(1.2, math.pi / 3.0, 0.4, (0.31, -0.47, 0.22), (0.18, -0.12, 0.21))
    s2_proj = build_s2_ylm_projector_matrix(n_theta, n_phi, max(max(N_list), max(uv_ir_N_list)))

    if sub_kind == "pppp":
        U = s2_proj["U"]
        W_ang = s2_proj["W_ang"]
        G_orth = (U * W_ang[None, :]) @ U.conj().T
        ortho_err = float(np.max(np.abs(G_orth - np.eye(U.shape[0]))))
        pppp = {}
        for n_rad in rad_orders:
            rn, drn = _make_r_t4(n_rad)
            pppp[f"n_rad_{n_rad}"] = eval_adm_4d_with_gaunt_split(
                p4_b, (+2, +2, +2, +2), rn, drn, s2_proj, N_list, mu=1.5, device=device, i_eps=0.0
            )

        uv_ir_route_c = []
        tr_b = ref_amp.klt_einstein_m4_mhv(p4_b, (0, 1))
        xu, wu = np.polynomial.legendre.leggauss(n_rad_uv_shell)
        t_u = 0.5 * (xu + 1.0)
        wt_u = 0.5 * wu
        lr = math.log(80.0 / 40.0)
        rn_sh = 40.0 * np.exp(lr * t_u)
        drn_sh = rn_sh * lr * wt_u
        r10 = eval_adm_4d_with_gaunt_split(p4_b, (-2, -2, +2, +2), rn_sh, drn_sh, s2_proj, uv_ir_N_list, mu=0.10, device=device, compute_full_integrand=False)
        r015 = eval_adm_4d_with_gaunt_split(p4_b, (-2, -2, +2, +2), rn_sh, drn_sh, s2_proj, uv_ir_N_list, mu=0.015, device=device, compute_full_integrand=False)
        Ms10, cs10 = pv_5ghost_shifted(0.10, 1.5)
        Ms015, cs015 = pv_5ghost_shifted(0.015, 1.5)
        b10_pv = [complex(*r10["N_convergence"][idx]["gaunt_bilinear_bub_N"]) for idx in range(len(uv_ir_N_list))]
        for Mr, cr in zip(Ms10, cs10):
            rr = eval_adm_4d_with_gaunt_split(p4_b, (-2, -2, +2, +2), rn_sh, drn_sh, s2_proj, uv_ir_N_list, mu=float(Mr), device=device, compute_full_integrand=False)
            for idx in range(len(uv_ir_N_list)):
                b10_pv[idx] += cr * complex(*rr["N_convergence"][idx]["gaunt_bilinear_bub_N"])
        b015_pv = [complex(*r015["N_convergence"][idx]["gaunt_bilinear_bub_N"]) for idx in range(len(uv_ir_N_list))]
        for Mr, cr in zip(Ms015, cs015):
            rr = eval_adm_4d_with_gaunt_split(p4_b, (-2, -2, +2, +2), rn_sh, drn_sh, s2_proj, uv_ir_N_list, mu=float(Mr), device=device, compute_full_integrand=False)
            for idx in range(len(uv_ir_N_list)):
                b015_pv[idx] += cr * complex(*rr["N_convergence"][idx]["gaunt_bilinear_bub_N"])
        for idx, N_chk in enumerate(uv_ir_N_list):
            d_raw = (complex(*r10["N_convergence"][idx]["gaunt_bilinear_bub_N"]) - complex(*r015["N_convergence"][idx]["gaunt_bilinear_bub_N"])) / tr_b
            d_pv = (b10_pv[idx] - b015_pv[idx]) / tr_b
            uv_ir_route_c.append({
                "N_cut": N_chk,
                "shell_40_80_raw_dRe": float(d_raw.real),
                "shell_40_80_pv_dRe": float(d_pv.real),
            })
        return {
            "ortho_err": ortho_err,
            "pppp": pppp,
            "uv_ir_route_c_shell_40_80": uv_ir_route_c,
            "wall_time_s": float(time.monotonic() - t0),
        }

    ie_val = 0.0 if sub_kind == "mmpp_0" else 0.10
    mmpp_out = {}
    for n_rad in rad_orders:
        rn, drn = _make_r_t4(n_rad)
        mmpp_out[f"n_rad_{n_rad}"] = eval_adm_4d_with_gaunt_split(
            p4_b, (-2, -2, +2, +2), rn, drn, s2_proj, N_list, mu=0.05, device=device, i_eps=ie_val
        )
    return {"data": mmpp_out, "wall_time_s": float(time.monotonic() - t0)}


def merge_test4_parts(
    part_pppp: dict[str, Any],
    part_mmpp_0: dict[str, Any],
    part_mmpp_ieps: dict[str, Any],
    n_theta: int,
    n_phi: int,
    rad_orders: list[int],
) -> dict[str, Any]:
    p4_b = ref_amp.make_4pt_kinematics(1.2, math.pi / 3.0, 0.4, (0.31, -0.47, 0.22), (0.18, -0.12, 0.21))
    n_hat, _ = make_s2_grid(n_theta, n_phi)
    P_s4 = p4_b[0] + p4_b[1]
    Es = abs(float(np.real(P_s4[0])))
    Pv = np.real(P_s4[1:])
    P2 = float(np.dot(Pv, Pv))
    mv4 = 0.05
    m2_4 = mv4 * mv4
    r_star = ref_amp.exact_threshold_radius(n_hat, P_s4, mv4)
    p_par = n_hat @ Pv

    pole_hits: dict[str, Any] = {}
    peak_ratios: dict[str, Any] = {}
    for n_rad in rad_orders:
        rk = f"n_rad_{n_rad}"
        rn, _ = _make_r_t4(n_rad)
        w0_g = np.sqrt(rn[None, :] ** 2 + m2_4)
        w1_g = np.sqrt(rn[None, :] ** 2 + 2.0 * rn[None, :] * p_par[:, None] + P2 + m2_4)
        den_g = np.abs(Es - w0_g - w1_g)
        idx_min = np.unravel_index(int(np.argmin(den_g)), den_g.shape)
        pole_hits[rk] = {
            "min_abs_Es_minus_w0_minus_w1": float(den_g[idx_min]),
            "at_r": float(rn[idx_min[1]]),
        }
        m0 = part_mmpp_0["data"][rk]["max_abs_integrand"]
        m1 = part_mmpp_ieps["data"][rk]["max_abs_integrand"]
        l2_0 = part_mmpp_0["data"][rk]["N_convergence"][-1]["integrand_L2_rel_err"]
        l2_1 = part_mmpp_ieps["data"][rk]["N_convergence"][-1]["integrand_L2_rel_err"]
        peak_ratios[rk] = {
            "max_abs_i_eps_0": float(m0),
            "max_abs_i_eps_0p10": float(m1),
            "peak_suppression_ratio": float(m0 / max(m1, 1e-30)),
            "l2_rel_err_Nmax_i_eps_0": float(l2_0),
            "l2_rel_err_Nmax_i_eps_0p10": float(l2_1),
        }

    return {
        "ortho_err": part_pppp["ortho_err"],
        "pppp": part_pppp["pppp"],
        "mmpp": part_mmpp_0["data"],
        "mmpp_ieps_0p10": part_mmpp_ieps["data"],
        "mmpp_pole_diagnostics": {
            "r_star_range": [float(r_star.min()), float(r_star.max())],
            "unsplit_pole_hits": pole_hits,
            "ieps_peak_and_l2_comparison": peak_ratios,
        },
        "uv_ir_route_c_shell_40_80": part_pppp["uv_ir_route_c_shell_40_80"],
        "wall_time_s": float(part_pppp["wall_time_s"] + part_mmpp_0["wall_time_s"] + part_mmpp_ieps["wall_time_s"]),
    }


def run_test4_route_c_gaunt(
    device: torch.device,
    N_list: list[int] = [8, 12, 16, 24, 32],
    n_theta: int = 36,
    n_phi: int = 72,
    rad_orders: list[int] = [10, 14, 18],
    uv_ir_N_list: list[int] = [12, 24, 32],
    n_rad_uv_shell: int = 5,
) -> dict[str, Any]:
    """Test 4: Finite-N Route C band-limited Gaunt P_N convergence (i_eps=0.0 baseline & i_eps=0.10)."""
    t0 = time.monotonic()
    p_pppp = _run_test4_sub(device, "pppp", N_list, n_theta, n_phi, rad_orders, uv_ir_N_list, n_rad_uv_shell)
    p_mmpp_0 = _run_test4_sub(device, "mmpp_0", N_list, n_theta, n_phi, rad_orders, uv_ir_N_list, n_rad_uv_shell)
    p_mmpp_ieps = _run_test4_sub(device, "mmpp_ieps", N_list, n_theta, n_phi, rad_orders, uv_ir_N_list, n_rad_uv_shell)
    merged = merge_test4_parts(p_pppp, p_mmpp_0, p_mmpp_ieps, n_theta, n_phi, rad_orders)
    merged["wall_time_s"] = float(time.monotonic() - t0)
    return merged


# =============================================================================
# 9. Campaign Runner (CPU Smoke Test & CUDA Modal GPU Production Sweep)
# =============================================================================

def verify_local_identities(device: torch.device) -> dict[str, float]:
    """Quick (< 2s) exact algebraic cross-checks against reference 3D, ADMJetND(4/5/6, d=4, dh=3), and Q->0 traces."""
    p4 = ref_amp.make_4pt_kinematics(1.2, math.pi / 3.0, 0.4, (0.31, -0.47, 0.22), (0.18, -0.12, 0.21))
    lt = torch.tensor([[1.7, -0.9, 2.3], [-2.1, 1.4, -0.8]], dtype=torch.float64, device=device)

    ev_ref = ref_amp.ADMOneLoop4PtEvaluator(p4, (+2, +2, +2, +2), m_ir=0.0)
    r_ref = ev_ref.eval_integrand_batch(lt.cpu(), "single_ball", 1e9)
    r_4d = eval_adm_4d(p4, (+2, +2, +2, +2), lt, mu=0.0, scheme="fdh_2pol")
    err_3d = float(torch.max((r_4d["total"].cpu() - r_ref["total_h3_h4"]).abs() / r_ref["total_h3_h4"].abs()).item())

    B = 2
    ks_np5 = [np.array([0.7, -0.4, 0.5]), np.array([-0.5, 0.8, -0.2]), np.array([0.2, 0.3, -0.6]), np.array([-0.1, -0.9, 0.4])]
    ks_np5.append(-sum(ks_np5))
    rng = np.random.default_rng(1234)
    Qs3, Ps3, ks3 = [], [], []
    Qs4_d4, Ps4_d4, ks4_d4 = [], [], []
    for r in range(5):
        A = rng.normal(size=(B, 3, 3)) + 1j * rng.normal(size=(B, 3, 3))
        A = 0.5 * (A + A.transpose(0, 2, 1))
        A = A - (np.trace(A, axis1=1, axis2=2)[:, None, None] / 3.0) * np.eye(3)[None, :, :]
        P = rng.normal(size=(B, 3, 3)) + 1j * rng.normal(size=(B, 3, 3))
        P = 0.5 * (P + P.transpose(0, 2, 1))
        P = P - (np.trace(P, axis1=1, axis2=2)[:, None, None] / 3.0) * np.eye(3)[None, :, :]
        Qs3.append(torch.tensor(A, dtype=torch.complex128, device=device))
        Ps3.append(torch.tensor(P, dtype=torch.complex128, device=device))
        ks3.append(torch.tensor(np.broadcast_to(ks_np5[r], (B, 3)), dtype=torch.complex128, device=device))
        A4 = np.zeros((B, 4, 4), dtype=np.complex128)
        P4 = np.zeros((B, 4, 4), dtype=np.complex128)
        k4 = np.zeros((B, 4), dtype=np.complex128)
        A4[:, :3, :3] = A
        P4[:, :3, :3] = P
        k4[:, :3] = ks_np5[r]
        Qs4_d4.append(torch.tensor(A4, dtype=torch.complex128, device=device))
        Ps4_d4.append(torch.tensor(P4, dtype=torch.complex128, device=device))
        ks4_d4.append(torch.tensor(k4, dtype=torch.complex128, device=device))

    j5_ref = ref_amp.BatchedADMJet(5, device=device)
    j5_d3 = ADMJetND(5, d_dim=3, d_h4=3.0, device=device)
    j5_d4_dh3 = ADMJetND(5, d_dim=4, d_h4=3.0, device=device)
    v5_ref = j5_ref.eval_H_n_batch(Qs3, Ps3, ks3)["total"]
    v5_d3 = j5_d3.eval_H_n_batch(Qs3, Ps3, ks3)["total"]
    v5_d4_dh3 = j5_d4_dh3.eval_H_n_batch(Qs4_d4, Ps4_d4, ks4_d4)["total"]
    err_jet5 = float(torch.max((v5_ref - v5_d3).abs() / v5_ref.abs().clamp(min=1e-30)).item())
    err_jet5_d4_dh3 = float(torch.max((v5_ref - v5_d4_dh3).abs() / v5_ref.abs().clamp(min=1e-30)).item())

    j6_ref = ref_amp.BatchedADMJet(6, device=device)
    j6_d3 = ADMJetND(6, d_dim=3, d_h4=3.0, device=device)
    j6_d4_dh3 = ADMJetND(6, d_dim=4, d_h4=3.0, device=device)
    Qs6 = [q[:1] for q in Qs3] + [Qs3[0][:1].conj()]
    Ps6 = [p[:1] for p in Ps3] + [Ps3[0][:1].conj()]
    k6_np = [np.array([0.7, -0.4, 0.5]), np.array([-0.5, 0.8, -0.2]), np.array([0.2, 0.3, -0.6]), np.array([-0.1, -0.9, 0.4]), np.array([0.3, -0.2, -0.4])]
    k6_np.append(-sum(k6_np))
    ks6 = [torch.tensor(kv[None, :], dtype=torch.complex128, device=device) for kv in k6_np]
    Qs6_d4 = [q[:1] for q in Qs4_d4] + [Qs4_d4[0][:1].conj()]
    Ps6_d4 = [p[:1] for p in Ps4_d4] + [Ps4_d4[0][:1].conj()]
    ks6_d4 = [torch.tensor(np.array([[kv[0], kv[1], kv[2], 0.0]]), dtype=torch.complex128, device=device) for kv in k6_np]
    v6_ref = j6_ref.eval_H_n_batch(Qs6, Ps6, ks6)["total"]
    v6_d3 = j6_d3.eval_H_n_batch(Qs6, Ps6, ks6)["total"]
    v6_d4_dh3 = j6_d4_dh3.eval_H_n_batch(Qs6_d4, Ps6_d4, ks6_d4)["total"]
    err_jet6 = float(torch.max((v6_ref - v6_d3).abs() / v6_ref.abs().clamp(min=1e-30)).item())
    err_jet6_d4_dh3 = float(torch.max((v6_ref - v6_d4_dh3).abs() / v6_ref.abs().clamp(min=1e-30)).item())

    # 4-pt ADMJetND(4, d=4, dh=3.0) vs BatchedADMJet(4) (arbitrary traceless Q, P) AND eval_H4_d_sym (TT Q, P) at mu=0
    ks4_np = [np.array([0.7, -0.4, 0.5]), np.array([-0.5, 0.8, -0.2]), np.array([0.2, 0.3, -0.6])]
    ks4_np.append(-sum(ks4_np))
    ks4_d3 = [torch.tensor(np.array([[kv[0], kv[1], kv[2]]]), dtype=torch.complex128, device=device) for kv in ks4_np]
    ks4_d4 = [torch.tensor(np.array([[kv[0], kv[1], kv[2], 0.0]]), dtype=torch.complex128, device=device) for kv in ks4_np]
    v4_ref3d = ref_amp.BatchedADMJet(4, device=device).eval_H_n_batch(
        [q[:1] for q in Qs3[:4]], [p[:1] for p in Ps3[:4]], ks4_d3
    )["total"]
    v4_d4_dh3_arb = ADMJetND(4, d_dim=4, d_h4=3.0, device=device).eval_H_n_batch(
        [q[:1] for q in Qs4_d4[:4]], [p[:1] for p in Ps4_d4[:4]], ks4_d4
    )["total"]
    err_jet4_d4_dh3_ref3d = float(torch.max((v4_ref3d - v4_d4_dh3_arb).abs() / v4_ref3d.abs().clamp(min=1e-30)).item())

    Q4_tt, P4_tt = [], []
    for kv in ks4_np:
        p_t = np.array([np.linalg.norm(kv), kv[0], kv[1], kv[2]], dtype=complex)
        Q3_t = ref_amp.spatial_tt_pol(p_t, +2)[0]
        Q4_m = np.zeros((4, 4), dtype=np.complex128)
        Q4_m[:3, :3] = Q3_t
        Qt = torch.tensor(Q4_m[None, :, :], dtype=torch.complex128, device=device)
        Q4_tt.append(Qt)
        P4_tt.append(-1j * float(np.linalg.norm(kv)) * Qt)
    v4_sym = eval_H4_d_sym(Q4_tt, P4_tt, ks4_d4, d_h4=3.0)
    v4_d4_dh3 = ADMJetND(4, d_dim=4, d_h4=3.0, device=device).eval_H_n_batch(Q4_tt, P4_tt, ks4_d4)["total"]
    err_jet4_d4_dh3 = float(torch.max((v4_sym - v4_d4_dh3).abs() / v4_sym.abs().clamp(min=1e-30)).item())

    # Q->0 trace identity check:
    # (a) tr(apply_flat_TT) == 0, off-block == 0, tr(curved_L[:dh,:dh]) == 0 even for mu != 0 & 4D W_rand
    # (b) extra-diag curved_L[3,3] == 0 at mu == 0 (where d_3 W_3 == 0 and t4 uses I_{dh})
    j4_d4_dh3 = ADMJetND(4, d_dim=4, d_h4=3.0, device=device)
    T_rand = torch.tensor(rng.normal(size=(1, 4, 4)) + 1j * rng.normal(size=(1, 4, 4)), dtype=torch.complex128, device=device)
    T_rand = 0.5 * (T_rand + T_rand.transpose(-1, -2))
    W_rand = torch.tensor(rng.normal(size=(1, 4)) + 1j * rng.normal(size=(1, 4)), dtype=torch.complex128, device=device)
    ks_mu = [torch.tensor(np.array([[kv[0], kv[1], kv[2], 1.7 if idx == 0 else (-1.7 if idx == 1 else 0.0)]]), dtype=torch.complex128, device=device) for idx, kv in enumerate(ks4_np)]
    q0_tr = j4_d4_dh3.check_q0_trace_identities(ks_mu, T_rand, W_rand)
    q0_tr_mu0 = j4_d4_dh3.check_q0_trace_identities(ks4_d4, T_rand, W_rand)

    # Full eval_adm_h5_h6_mu(mu=0, fdh_2pol) vs Paper II 3D H5+H6 across all sub-channels
    r_h56_4d = eval_adm_h5_h6_mu(p4, (+2, +2, +2, +2), lt, mu=0.0, scheme="fdh_2pol", batch_size=2)
    r_h56_3d = ev_ref.eval_h5_h6_integrand_batch(lt.cpu())
    err_h56_mu0 = max(
        float(((r_h56_4d[k].cpu() - r_h56_3d[k]).abs() / r_h56_3d[k].abs().clamp(min=1e-30)).max().item())
        for k in ("tad6", "bub53", "tad5_1pr", "total_h5_h6")
    )

    r_ex3 = eval_adm_exact_d(p4, (+2, +2, +2, +2), lt[:1], mu=0.0, d_eval=3.0)
    err_exact_d3 = float((r_ex3["total"][0].cpu() - r_ref["total_h3_h4"][0]).abs().item() / abs(r_ref["total_h3_h4"][0]).item())

    return {
        "rel_err_adm_4d_vs_ref3d": err_3d,
        "rel_err_adm_jet5_vs_ref": err_jet5,
        "rel_err_adm_jet6_vs_ref": err_jet6,
        "rel_err_adm_jet4_d4_dh3_vs_sym": err_jet4_d4_dh3,
        "rel_err_adm_jet4_d4_dh3_vs_ref3d": err_jet4_d4_dh3_ref3d,
        "rel_err_adm_jet5_d4_dh3_vs_ref3d": err_jet5_d4_dh3,
        "rel_err_adm_jet6_d4_dh3_vs_ref3d": err_jet6_d4_dh3,
        "rel_err_h56_mu0_fdh_vs_ref3d": err_h56_mu0,
        "q0_trace_flat_tt_err": q0_tr["tr_apply_flat_TT_err"],
        "q0_off_block_flat_tt_err": q0_tr["off_block_apply_flat_TT_err"],
        "q0_trace_curved_L_sub_err": q0_tr["tr_curved_L_sub_err"],
        "q0_extra_diag_curved_L_err": q0_tr_mu0["extra_diag_curved_L_err"],
        "rel_err_exact_ddim_d3_vs_ref": err_exact_d3,
    }


def _count_executed_configs(res: dict[str, Any]) -> int:
    """Count executed quadrature/scan configurations directly from the result payload."""
    t1 = res["test1_all_plus"]
    t2 = res["test2_self_energy"]
    t3 = res["test3_mhv_ir_and_dn"]
    t4 = res["test4_route_c_gaunt"]
    c1 = sum(2 * 6 * (2 if "h56" in r.get(sch, {}) and r[sch]["h56"] != [0.0, 0.0] else 1) for r in t1["mpv_scan"] for sch in ("fdh_2pol", "hv_5pol_4d") if sch in r)
    c1 += len(t1["kinematic_scan"]) * 6 + len(t1["tampers"]) * 6 + (2 if t1["exact_ddim_d3_spot"] else 0)
    c2 = len(t2["naive_3d_cutoff"]) * 4 + len(t2["covariant_pv"]) * 12 + len(t2.get("legacy_unsplit_300_500_comparison", [])) * 12 + 5
    c3 = len(t3["uv_ir_shells"]) * 12 + len(t3["boosted_ir_scan"]) * 2 + len(t3["cm_ir_scan"]) * 2 + len(t3["dunbar_norridge_angle_scan"]) + 6
    c4 = sum(len(v["N_convergence"]) for v in t4["pppp"].values()) + sum(len(v["N_convergence"]) for v in t4["mmpp"].values()) + sum(len(v["N_convergence"]) for v in t4.get("mmpp_ieps_0p10", {}).values()) + len(t4["uv_ir_route_c_shell_40_80"]) * 2
    return int(c1 + c2 + c3 + c4)


def run_campaign_section(section: Any, mode: str = "smoke", device_str: str = "cpu") -> dict[str, Any]:
    """Execute one independent section on CPU or Modal GPU."""
    device = torch.device(device_str)
    gpu_name = torch.cuda.get_device_name(0) if (device.type == "cuda" and torch.cuda.is_available()) else "cpu"

    if section in ("test1", "test1_h34"):
        identities = verify_local_identities(device)
        print(f"[{mode} @ {gpu_name}] Identities OK: {identities}", flush=True)
        with_h56 = (section == "test1")
        if mode == "smoke":
            data = run_test1_all_plus(
                device=device, n_theta=2, n_phi=4, n_rad=2, M_pv_list=(1.5,),
                include_h56=False,
                angles_and_boosts=[(math.pi / 3.0, (0.18, -0.12, 0.21), "boost_1_pi3")],
                run_exact_d_spot=False, schemes=("fdh_2pol",), run_tampers=False,
            )
        else:
            data = run_test1_all_plus(
                device=device, n_theta=8, n_phi=16, n_rad=10, M_pv_list=(1.5, 2.5, 4.0),
                include_h56=with_h56,
                angles_and_boosts=[
                    (math.pi / 3.0, (0.18, -0.12, 0.21), "boost_1_pi3"),
                    (math.pi / 3.0, (0.0, 0.0, 0.0), "cm_pi3"),
                    (math.pi / 4.0, (0.18, -0.12, 0.21), "boost_1_pi4"),
                    (math.pi / 2.0, (-0.22, 0.14, -0.09), "boost_2_pi2"),
                ],
            )
        print(f"  {section} done in {data['wall_time_s']:.2f}s @ {gpu_name}", flush=True)
        return {"section": section, "gpu_sku": gpu_name, "identities": identities, "data": data}

    if isinstance(section, (tuple, list)) and len(section) == 9 and section[0] == "test1_h56":
        _, tgt, sch, M_pv, th, beta, r_idx, mr_s, mr_e = section
        sl = eval_test1_h56_slice(
            device=device, target=str(tgt), n_theta=8, n_phi=16, n_rad=10,
            M_pv=float(M_pv), theta=float(th), boost=tuple(beta),
            r_idx=int(r_idx), mr_start=int(mr_s), mr_end=int(mr_e), scheme=str(sch),
        )
        print(f"  H56 slice {tgt} ({sch}) R{r_idx} m[{mr_s}:{mr_e}] done in {sl['wall_time_s']:.2f}s @ {gpu_name}", flush=True)
        return {"section": "test1_h56", "gpu_sku": gpu_name, "data": sl}

    if section == "test2":
        if mode == "smoke":
            data = run_test2_self_energy(
                device=device, n_theta=2, n_phi=4, n_rad=3, M_pv_list=(2.5,),
                schemes=("fdh_2pol",), include_legacy_300_500=False,
            )
        else:
            data = run_test2_self_energy(
                device=device, n_theta=8, n_phi=16, n_rad=12, M_pv_list=(1.5, 2.5, 4.0, 6.0),
                include_legacy_300_500=True,
            )
        print(f"  Test 2 done in {data['wall_time_s']:.2f}s @ {gpu_name}", flush=True)
        return {"section": section, "gpu_sku": gpu_name, "data": data}

    if section == "test3":
        if mode == "smoke":
            data = run_test3_mhv_ir_and_dn(
                device=device, m_ir_scan=(0.06, 0.025), M_pv=2.0,
                n_bg_th=2, n_bg_ph=4, n_rad_ir=1, n_rad_uv=2,
                theta_scan=(math.pi / 3.0,), run_hv=False, shells=((80.0, 160.0),),
                n_cap_lo=1, n_cap_hi=1, n_cap_ph=2, sigma2=0.06,
            )
        else:
            data = run_test3_mhv_ir_and_dn(
                device=device, m_ir_scan=(0.08, 0.05, 0.03, 0.02, 0.012, 0.008), M_pv=2.5,
                n_bg_th=12, n_bg_ph=24, n_rad_ir=7, n_rad_uv=10,
                theta_scan=(math.pi / 4.0, math.pi / 3.0, math.pi / 2.0),
                n_cap_lo=10, n_cap_hi=8, n_cap_ph=10, sigma2=0.06,
            )
        print(f"  Test 3 done in {data['wall_time_s']:.2f}s @ {gpu_name}", flush=True)
        return {"section": section, "gpu_sku": gpu_name, "data": data}

    if section == "test3_a":
        data = _run_test3_part_a(
            device=device, m_ir_scan=(0.08, 0.05, 0.03, 0.02, 0.012, 0.008), M_pv=2.5,
            n_bg_th=12, n_bg_ph=24, n_rad_ir=7, n_rad_uv=10,
            theta_scan=(math.pi / 4.0, math.pi / 3.0, math.pi / 2.0), run_hv=True,
            shells=((20.0, 40.0), (40.0, 80.0), (80.0, 160.0)),
            n_cap_lo=10, n_cap_hi=8, n_cap_ph=10, sigma2=0.06,
        )
        print(f"  Test 3 part A done in {data['wall_time_s']:.2f}s @ {gpu_name}", flush=True)
        return {"section": section, "gpu_sku": gpu_name, "data": data}

    if section == "test3_b":
        data = _run_test3_part_b(
            device=device, m_ir_scan=(0.08, 0.05, 0.03, 0.02, 0.012, 0.008), M_pv=2.5,
            n_bg_th=12, n_bg_ph=24, n_rad_ir=7, n_rad_uv=10,
            n_cap_lo=10, n_cap_hi=8, n_cap_ph=10, sigma2=0.06,
        )
        print(f"  Test 3 part B done in {data['wall_time_s']:.2f}s @ {gpu_name}", flush=True)
        return {"section": section, "gpu_sku": gpu_name, "data": data}

    if section == "test4":
        if mode == "smoke":
            data = run_test4_route_c_gaunt(
                device=device, N_list=[4, 8], n_theta=10, n_phi=20, rad_orders=[1],
                uv_ir_N_list=[8], n_rad_uv_shell=1,
            )
        else:
            data = run_test4_route_c_gaunt(
                device=device, N_list=[8, 12, 16, 24, 32], n_theta=40, n_phi=80, rad_orders=[10, 14, 18],
                uv_ir_N_list=[12, 24, 32], n_rad_uv_shell=5,
            )
        print(f"  Test 4 done in {data['wall_time_s']:.2f}s @ {gpu_name}", flush=True)
        return {"section": section, "gpu_sku": gpu_name, "data": data}

    if section in ("test4_pppp", "test4_mmpp_0", "test4_mmpp_ieps"):
        sub_k = "pppp" if section == "test4_pppp" else ("mmpp_0" if section == "test4_mmpp_0" else "mmpp_ieps")
        data = _run_test4_sub(
            device=device, sub_kind=sub_k, N_list=[8, 12, 16, 24, 32],
            n_theta=40, n_phi=80, rad_orders=[10, 14, 18], uv_ir_N_list=[12, 24, 32], n_rad_uv_shell=5,
        )
        print(f"  {section} done in {data['wall_time_s']:.2f}s @ {gpu_name}", flush=True)
        return {"section": section, "gpu_sku": gpu_name, "data": data}

    raise ValueError(f"Unknown section: {section}")


def run_production_campaign(mode: str = "smoke", device_str: str = "cpu") -> dict[str, Any]:
    """Execute smoke or full production campaign sequentially across Tests 1-4."""
    t_start = time.monotonic()
    parts = {s: run_campaign_section(s, mode=mode, device_str=device_str) for s in ("test1", "test2", "test3", "test4")}
    out = {
        "mode": mode,
        "device": device_str,
        "gpu_sku": parts["test1"]["gpu_sku"],
        "total_wall_time_s": float(time.monotonic() - t_start),
        "identities": parts["test1"]["identities"],
        "test1_all_plus": parts["test1"]["data"],
        "test2_self_energy": parts["test2"]["data"],
        "test3_mhv_ir_and_dn": parts["test3"]["data"],
        "test4_route_c_gaunt": parts["test4"]["data"],
    }
    out["config_count"] = _count_executed_configs(out)
    return out


def _launch_modal_campaign(gpu_type: str = "H100") -> dict[str, Any]:
    """Lazily import Modal SDK ONLY when --modal is explicitly requested (parallel multi-GPU)."""
    import modal  # noqa: E402

    app = modal.App("fncg-wave46-covariant-adm-oneloop-v2")
    image = (
        modal.Image.debian_slim(python_version="3.13")
        .pip_install("torch", "numpy", "scipy", "sympy")
        .add_local_dir(
            _REF_VERIF,
            remote_path="/root/verification",
            ignore=["*.json", "*.png", "*.pdf", "*.npz", "__pycache__", ".DS_Store"],
        )
        .add_local_file(os.path.abspath(__file__), remote_path="/root/covariant_adm_oneloop.py")
    )

    @app.function(image=image, gpu=gpu_type, timeout=1800, serialized=True)
    def run_gpu_section(sec: Any) -> dict[str, Any]:
        import sys
        import torch as th
        for p in (
            "/root/verification",
            "/root/verification/unified_20261129",
            "/root/verification/quantum_bridge",
            "/root",
        ):
            if p not in sys.path:
                sys.path.insert(0, p)
        import covariant_adm_oneloop as mod
        dev_str = "cuda" if th.cuda.is_available() else "cpu"
        return mod.run_campaign_section(sec, mode="full", device_str=dev_str)

    # Sharded H5+H6 slices:
    # - fdh_2pol (d_dim=4, d_h4=3.0): 3 targets x 2 radii x 2 mass chunks (3 masses each) = 12 slices
    # - hv_5pol_4d (d_dim=4, d_h4=4.0): 2 boost_1 targets x 2 radii x 6 single-mass slices = 24 slices
    h56_specs = []
    for tgt, M_pv, beta in (
        ("mpv_0", 1.5, (0.18, -0.12, 0.21)),
        ("mpv_1", 2.5, (0.18, -0.12, 0.21)),
        ("kin_cm", 2.5, (0.0, 0.0, 0.0)),
    ):
        for r_idx in (0, 1):
            for mr_s, mr_e in ((0, 3), (3, 6)):
                h56_specs.append(("test1_h56", tgt, "fdh_2pol", M_pv, math.pi / 3.0, beta, r_idx, mr_s, mr_e))

    for tgt, M_pv in (("hv_mpv_0", 1.5), ("hv_mpv_1", 2.5)):
        for r_idx in (0, 1):
            for m_idx in range(6):
                h56_specs.append(("test1_h56", tgt, "hv_5pol_4d", M_pv, math.pi / 3.0, (0.18, -0.12, 0.21), r_idx, m_idx, m_idx + 1))

    jobs: list[Any] = [
        "test3_a", "test3_b", "test4_pppp", "test4_mmpp_0", "test4_mmpp_ieps", "test1_h34", "test2"
    ] + h56_specs
    t0 = time.monotonic()
    parts: dict[str, Any] = {}
    h56_slices: list[dict[str, Any]] = []
    with modal.enable_output():
        with app.run():
            app_id = str(getattr(app, "app_id", "unknown"))
            for res in run_gpu_section.map(jobs, order_outputs=False):
                sec_name = res["section"]
                if sec_name == "test1_h56":
                    sl = res["data"]
                    h56_slices.append(sl)
                    print(
                        f"[modal] collected H56 {sl['target']} ({sl['scheme']}) R{sl['r_idx']} "
                        f"({len(h56_slices)}/{len(h56_specs)}, {sl['wall_time_s']:.1f}s)",
                        flush=True,
                    )
                else:
                    parts[sec_name] = res
                    print(f"[modal] collected {sec_name} ({res['data']['wall_time_s']:.1f}s)", flush=True)

    t1_merged = merge_test1_h56_slices(parts["test1_h34"]["data"], h56_slices)
    t3_merged = merge_test3_parts(parts["test3_a"]["data"], parts["test3_b"]["data"])
    t4_merged = merge_test4_parts(
        parts["test4_pppp"]["data"],
        parts["test4_mmpp_0"]["data"],
        parts["test4_mmpp_ieps"]["data"],
        40, 80, [10, 14, 18],
    )
    h56_sum_gpu = float(sum(sl["wall_time_s"] for sl in h56_slices))
    h56_max_gpu = float(max(sl["wall_time_s"] for sl in h56_slices))
    wall_e2e = float(time.monotonic() - t0)
    out = {
        "mode": "full",
        "device": "cuda",
        "gpu_sku": parts["test1_h34"]["gpu_sku"],
        "modal_num_gpus": len(jobs),
        "total_wall_time_s": wall_e2e,
        "modal_end_to_end_wall_s": wall_e2e,
        "modal_app_id": app_id,
        "modal_requested_gpu": gpu_type,
        "section_wall_times_s": {
            "test1": float(parts["test1_h34"]["data"]["wall_time_s"] + h56_max_gpu),
            "test1_h34": float(parts["test1_h34"]["data"]["wall_time_s"]),
            "test1_h56_sum_gpu": h56_sum_gpu,
            "test1_h56_max_slice": h56_max_gpu,
            "test2": float(parts["test2"]["data"]["wall_time_s"]),
            "test3": float(t3_merged["wall_time_s"]),
            "test3_a": float(parts["test3_a"]["data"]["wall_time_s"]),
            "test3_b": float(parts["test3_b"]["data"]["wall_time_s"]),
            "test4": float(t4_merged["wall_time_s"]),
            "test4_pppp": float(parts["test4_pppp"]["data"]["wall_time_s"]),
            "test4_mmpp_0": float(parts["test4_mmpp_0"]["data"]["wall_time_s"]),
            "test4_mmpp_ieps": float(parts["test4_mmpp_ieps"]["data"]["wall_time_s"]),
        },
        "identities": parts["test1_h34"]["identities"],
        "test1_all_plus": t1_merged,
        "test2_self_energy": parts["test2"]["data"],
        "test3_mhv_ir_and_dn": t3_merged,
        "test4_route_c_gaunt": t4_merged,
    }
    out["config_count"] = _count_executed_configs(out)
    return out


def compute_sha256_manifest(out_dir: str, filenames: list[str]) -> dict[str, str]:
    hashes = {}
    for fn in filenames:
        fp = os.path.join(out_dir, fn)
        if os.path.isfile(fp):
            h = hashlib.sha256()
            with open(fp, "rb") as f:
                while chunk := f.read(65536):
                    h.update(chunk)
            hashes[fn] = h.hexdigest()
    return hashes


def restamp_json_manifest(json_path: str) -> dict[str, str]:
    """Recompute SHA-256 hashes of code/test/report and update json_path in-place cleanly."""
    with open(json_path, "r", encoding="utf-8") as f:
        data = json.load(f)
    out_dir = os.path.dirname(os.path.abspath(json_path))
    hashes = compute_sha256_manifest(
        out_dir, ["covariant_adm_oneloop.py", "test_covariant_adm_oneloop.py", "report.md"]
    )
    data["sha256_hashes"] = hashes
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(data, f, indent=2, allow_nan=False)
    return hashes


def main() -> None:
    parser = argparse.ArgumentParser(description="Covariant 4D ADM One-Loop Runner (W4-1-FIX)")
    parser.add_argument("--mode", choices=("smoke", "full"), default="smoke")
    parser.add_argument("--modal", action="store_true", help="Dispatch full sweep on Modal H100/A100 GPU")
    parser.add_argument("--gpu", default="H100", help="Modal GPU SKU (H100 or A100)")
    parser.add_argument("--restamp-hashes", action="store_true", help="Update sha256_hashes in existing --out JSON")
    parser.add_argument("--out", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "results_covariant_adm_oneloop.json"))
    args = parser.parse_args()

    if args.restamp_hashes:
        hashes = restamp_json_manifest(args.out)
        print("Updated sha256_hashes:", json.dumps(hashes), flush=True)
        return

    if args.modal:
        res = _launch_modal_campaign(gpu_type=args.gpu)
    else:
        res = run_production_campaign(mode=args.mode, device_str="cpu")
        res["modal_app_id"] = None

    out_dir = os.path.dirname(os.path.abspath(args.out))
    res["sha256_hashes"] = compute_sha256_manifest(
        out_dir, ["covariant_adm_oneloop.py", "test_covariant_adm_oneloop.py", "report.md"]
    )
    with open(args.out, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=2, allow_nan=False)
    print(f"Wrote {args.out} (mode={res['mode']}, gpu={res['gpu_sku']}, app_id={res.get('modal_app_id')}, time={res['total_wall_time_s']:.2f}s)", flush=True)
    print("Identities:", json.dumps(res["identities"]), flush=True)


if __name__ == "__main__":
    main()
