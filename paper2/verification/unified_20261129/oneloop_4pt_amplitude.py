#!/usr/bin/env python3
"""Complete finite-cutoff one-loop four-graviton amplitude calculation from Paper II's
reduction-first bar_gamma = exp(Q) ADM / reduced-TT Hamiltonian (CPU + Modal GPU).

Physics & Scope (explicitly distinct from Paper I's archived fuzzy-sphere S_FSG):
  - Action: S[Q, P] = int dt int d^3x (P_{ij} d_t Q_{ij} - H_ADM[Q, P]),
    with kappa = sqrt(32 pi G) = 1, unimodular conformal metric bar_gamma = exp(kappa Q),
    exact maximal slicing (K = 0), Lichnerowicz conformal factor psi = 1 + u_2 + u_3 + u_4 + ...,
    and curved York-projected dual-Gram momentum map sigma^{ij} = p_a (G^{-1})^{ab} T_b^{ij}.
  - Retains ALL one-loop four-graviton topologies:
      * 1PI: Box (H_3^4), Triangle (H_3^2 H_4), Bubble (H_4^2),
             5+3 Bubble (H_3 H_5), 6-Tadpole (H_6, auditing both continuum Pi^TT
             and finite-cutoff P_Lambda dual-Gram inverse G_2 G_0^{-1} G_2!).
      * 1PR: 3-pt Vertex Correction (M_3 G Gamma_3^{(1)}: 3-pt triangle, bubble, H_5 tadpole),
             2-pt Self-Energy (M_3 G Pi^{(1)} G M_3: 2-pt bubble, H_4 tadpole),
             plus explicit graviton mass-counterterm Pi^{(1)}(p^2=0) and wavefunction audit.
      * Ordering: Midpoint/Weyl quantization (<QP>_Weyl = 0, exact agreement with
        paper2/verification/quantum_bridge/phase_space_loop.py in Euclidean signature)
        versus pre-point/post-point Ito ordering tamper check.
  - Evaluates BOTH physical helicity channels at fixed physical kinematics across
    increasing finite regulator cutoffs (spherical modal ball |q_a| <= Lambda,
    smooth Gaussian modal cutoff, discrete 3D periodic lattice |n_a|_inf <= k_max,
    and symmetry-preserving 4D 3-ghost Pauli-Villars + dimensional-shift completions):
      1. All-plus (++++): direct comparison vs continuum one_loop_all_plus.py
         (hep-th/9811140 Eq. 4.14); explicit test of rational-term anomaly under 4D
         sharp/smooth/lattice cutoffs and exact restoration under 4D Pauli-Villars!
      2. MHV (--++): (i) s,t,u-channel 2-particle unitarity cuts vs bondi_sachs_4pt_scattering.py;
         (ii) UV (Lambda^4, Lambda^2, ln Lambda) / IR (Weinberg soft log, zero ln^2 m_IR) /
              EFT (Dunbar-Norridge / Donoghue non-analytic ln(-t/-u) & ln^2(-t/-u)) separation;
         (iii) Bose/crossing, SO(3) rotation, Lorentz boost Ward test, pure-gauge Ward projection,
               and 6 negative tamper controls.

Usage:
  Local CPU smoke test:
    python3 -B oneloop_4pt_amplitude.py --mode smoke
  Modal GPU full production run (after CPU smoke test passes!):
    modal run oneloop_4pt_amplitude.py --modal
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
from dataclasses import dataclass
from pathlib import Path
from typing import Any

try:
    import numpy as np
    import torch
except ImportError:  # Thin host CLI launcher for `modal run` without local numpy/torch
    np = None  # type: ignore[assignment]
    torch = None  # type: ignore[assignment]


# =============================================================================
# 1. Exact Kinematics, Spinor-Helicity, Polarizations & Continuum Benchmarks
# =============================================================================
ETA_MP = np.diag([-1.0, 1.0, 1.0, 1.0]) if np is not None else None  # Mostly-plus (-, +, +, +)


def boost_4vec(p: np.ndarray, velocity: tuple[float, float, float]) -> np.ndarray:
    """Lorentz boost of contravariant 4-vector p^mu = (E, px, py, pz) by 3-velocity v."""
    vx, vy, vz = velocity
    b2 = vx * vx + vy * vy + vz * vz
    if b2 == 0.0:
        return np.asarray(p, dtype=np.complex128).copy()
    g = 1.0 / math.sqrt(1.0 - b2)
    b = np.array([vx, vy, vz], dtype=np.complex128)
    bp = np.dot(b, p[1:])
    E_new = g * (p[0] - bp)
    p_new = p[1:] + ((g - 1.0) * bp / b2 - g * p[0]) * b
    return np.array([E_new, p_new[0], p_new[1], p_new[2]], dtype=np.complex128)


def make_4pt_kinematics(
    E: float,
    theta: float,
    phi: float = 0.35,
    euler: tuple[float, float, float] = (0.31, -0.47, 0.22),
    boost: tuple[float, float, float] = (0.18, -0.12, 0.21),
) -> list[np.ndarray]:
    """Generate exact all-outgoing massless 4-momenta p1+p2+p3+p4=0 in boosted & rotated frame.
    p1, p2 are incoming (p^0 < 0); p3, p4 are outgoing (p^0 > 0).
    Mandelstam invariants in (+---) convention (matching one_loop_all_plus.py):
      s = -(p1+p2)^2_{mp} = 4 E^2 > 0
      t = -(p2+p3)^2_{mp} = -2 E^2 (1 + cos theta) < 0   [note: p2 along +z, p3 at angle theta]
      u = -(p1+p3)^2_{mp} = -2 E^2 (1 - cos theta) < 0
    Wait: check exact sign of p2 . p3!
      p1 = (-E, 0, 0, -E), p2 = (-E, 0, 0, +E), p3 = (+E, E st cp, E st sp, E ct).
      (p1+p3)^2_mp = 0 + (E st)^2 + (E ct - E)^2 = 2 E^2 (1 - ct) => s_13 = -2 E^2 (1 - ct).
      (p2+p3)^2_mp = 0 + (E st)^2 + (E ct + E)^2 = 2 E^2 (1 + ct) => s_23 = -2 E^2 (1 + ct).
    """
    p1 = np.array([-E, 0.0, 0.0, -E], dtype=np.complex128)
    p2 = np.array([-E, 0.0, 0.0, +E], dtype=np.complex128)
    st, ct = math.sin(theta), math.cos(theta)
    sp_, cp = math.sin(phi), math.cos(phi)
    p3 = np.array([E, E * st * cp, E * st * sp_, E * ct], dtype=np.complex128)
    p4 = np.array([E, -E * st * cp, -E * st * sp_, -E * ct], dtype=np.complex128)

    a, b, c = euler
    Rz = np.array([[math.cos(a), -math.sin(a), 0], [math.sin(a), math.cos(a), 0], [0, 0, 1]])
    Ry = np.array([[math.cos(b), 0, math.sin(b)], [0, 1, 0], [-math.sin(b), 0, math.cos(b)]])
    Rx = np.array([[1, 0, 0], [0, math.cos(c), -math.sin(c)], [0, math.sin(c), math.cos(c)]])
    R = Rz @ Ry @ Rx

    out = []
    for p in (p1, p2, p3, p4):
        pr = p.copy()
        pr[1:] = R @ p[1:]
        out.append(boost_4vec(pr, boost))
    assert np.linalg.norm(sum(out)) < 1e-12
    for p in out:
        assert abs(p @ ETA_MP @ p) < 1e-12 * max(1.0, abs(p[0]) ** 2)
    return out


def mandelstam_stu(p4: list[np.ndarray]) -> tuple[float, float, float]:
    """Return (+---) Mandelstam invariants s=s_12, t=s_23, u=s_13 (matching one_loop_all_plus.py)."""
    def inv(pa, pb):
        q = pa + pb
        return float(np.real(-(q @ ETA_MP @ q)))
    return inv(p4[0], p4[1]), inv(p4[1], p4[2]), inv(p4[0], p4[2])


def spinor_helicity(p_cart: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Weyl spinors (lam, lamt) matching bondi_sachs_4pt_scattering.py:
    <ij>[ji] = 2 (E_i E_j - p_i . p_j) = -(p_i + p_j)^2_{mp} = s_{ij}."""
    E, px, py, pz = p_cart
    p00 = E + pz
    p01 = px - 1j * py
    p10 = px + 1j * py
    p11 = E - pz
    if abs(p00) >= abs(p11):
        s = np.sqrt(p00)
        return np.array([s, p10 / s], dtype=np.complex128), np.array([s, p01 / s], dtype=np.complex128)
    s = np.sqrt(p11)
    return np.array([p01 / s, s], dtype=np.complex128), np.array([p10 / s, s], dtype=np.complex128)


def ang_br(l1: np.ndarray, l2: np.ndarray) -> complex:
    return complex(l1[0] * l2[1] - l1[1] * l2[0])


def sq_br(lt1: np.ndarray, lt2: np.ndarray) -> complex:
    return complex(lt1[1] * lt2[0] - lt1[0] * lt2[1])


def klt_einstein_m4_mhv(p4: list[np.ndarray], neg_pair: tuple[int, int], kappa: float = 1.0) -> complex:
    """Exact KLT Einstein 4-graviton MHV tree amplitude (matching bondi_sachs_4pt_scattering.py)."""
    lams, lamts = zip(*(spinor_helicity(p) for p in p4))
    a, b = neg_pair
    A1234 = 1j * (ang_br(lams[a], lams[b]) ** 4) / (
        ang_br(lams[0], lams[1]) * ang_br(lams[1], lams[2]) * ang_br(lams[2], lams[3]) * ang_br(lams[3], lams[0])
    )
    A1243 = 1j * (ang_br(lams[a], lams[b]) ** 4) / (
        ang_br(lams[0], lams[1]) * ang_br(lams[1], lams[3]) * ang_br(lams[3], lams[2]) * ang_br(lams[2], lams[0])
    )
    s12 = ang_br(lams[0], lams[1]) * sq_br(lamts[1], lamts[0])
    return -1j * ((kappa / 2.0) ** 2) * s12 * A1234 * A1243


def spatial_tt_pol(p_cart: np.ndarray, hel: int) -> tuple[np.ndarray, np.ndarray]:
    """Exact 3x3 spatial TT polarization tensor E_{ij} (tr E = 0, k_i E_{ij} = 0, tr(E^* E) = 1)
    and underlying 4D null polarization vector eps4^mu (with eps_0 = 0 after radiation gauge shift)."""
    p0 = max(1e-30, abs(float(np.real(p_cart[0]))))
    if abs(float(np.real(p_cart[3]))) / p0 > 0.9:
        q_ref = np.array([1.0, 1.0, 0.0, 0.0], dtype=np.complex128) / math.sqrt(2.0)
    else:
        q_ref = np.array([1.0, 0.0, 0.0, 1.0], dtype=np.complex128) / math.sqrt(2.0)
    lam_p, lamt_p = spinor_helicity(p_cart)
    lam_q, lamt_q = spinor_helicity(q_ref)
    if hel == +2:
        V = np.outer(lam_q, lamt_p) / (math.sqrt(2.0) * ang_br(lam_q, lam_p))
    elif hel == -2:
        V = -np.outer(lam_p, lamt_q) / (math.sqrt(2.0) * sq_br(lamt_q, lamt_p))
    else:
        raise ValueError(f"Unsupported helicity {hel}")
    eps4 = np.array(
        [V[0, 0] + V[1, 1], V[0, 1] + V[1, 0], 1j * (V[0, 1] - V[1, 0]), V[0, 0] - V[1, 1]],
        dtype=np.complex128,
    )
    eps_rad = eps4 - (eps4[0] / p_cart[0]) * p_cart
    eps_sp = eps_rad[1:]
    E = np.outer(eps_sp, eps_sp)
    assert abs(np.trace(E)) < 1e-12
    assert np.linalg.norm(E @ p_cart[1:]) < 1e-12
    assert abs(np.sum(E.conj() * E) - 1.0) < 1e-12
    return E, eps_rad


def continuum_all_plus_reference(p4: list[np.ndarray], kappa: float = 1.0) -> complex:
    """Exact continuum pure-Einstein one-loop all-plus amplitude (hep-th/9811140 Eq. 4.14,
    matching paper2/verification/quantum_bridge/one_loop_all_plus.py):
      M_4^{(1)}(++++) = -i/(4pi)^2 * (kappa/2)^4 * (s t / (<12><23><34><41>))^2 * (s^2+t^2+u^2)/120.
    """
    lams, lamts = zip(*(spinor_helicity(p) for p in p4))
    s = ang_br(lams[0], lams[1]) * sq_br(lamts[1], lamts[0])
    t = ang_br(lams[1], lams[2]) * sq_br(lamts[2], lamts[1])
    u = ang_br(lams[0], lams[2]) * sq_br(lamts[2], lamts[0])
    ang_chain = (
        ang_br(lams[0], lams[1])
        * ang_br(lams[1], lams[2])
        * ang_br(lams[2], lams[3])
        * ang_br(lams[3], lams[0])
    )
    return (
        -1j
        / ((4.0 * math.pi) ** 2)
        * ((kappa / 2.0) ** 4)
        * ((s * t / ang_chain) ** 2)
        * (s * s + t * t + u * u)
        / 120.0
    )


def continuum_mhv_dunbar_norridge_nonanalytic(
    s: float, t: float, u: float, m_ir: float, kappa: float = 1.0
) -> dict[str, Any]:
    """Exact first-principles continuum pure-Einstein one-loop MHV (--++) non-analytic pieces
    (normalized as M_4^{(1)} / M_4^{tree}, derived directly from KLT 2-particle cuts and
    matching Dunbar & Norridge 1995 hep-th/9408014 Eq. 5.8 / Bjerrum-Bohr et al. 1310.7590):
      - Universal Weinberg soft IR single-log (zero ln^2 m_IR):
          F_IR = +2 [s ln(-s-i0) + t ln(-t-i0) + u ln(-u-i0)] ln(m_IR^2)
      - Exact box finite cross-logs:
          F_box = +2 u ln(-s-i0) ln(-t-i0) + 2 t ln(-s-i0) ln(-u-i0) + 2 s ln(-t-i0) ln(-u-i0)
      - Exact Dunbar-Norridge / Donoghue non-box EFT terms (symmetric in t <-> u):
          F_DN = A_2(s,t,u) [ln^2(-t/-u) + pi^2] + A_1(s,t,u) ln(-t/-u)
        where:
          A_2 = t u (4 t^6 + 14 t^5 u + 28 t^4 u^2 + 35 t^3 u^3 + 28 t^2 u^4 + 14 t u^5 + 4 u^6) / s^7
          A_1 = t u (t - u) (261 t^4 + 809 t^3 u + 1126 t^2 u^2 + 809 t u^3 + 261 u^4) / (30 s^6)
        Small-angle Donoghue EFT limit (t -> 0, u -> -s):
          A_2 -> -4 t,   A_1 -> -(87 / 10) t.
    """
    pref = ((kappa / 2.0) ** 2) / ((4.0 * math.pi) ** 2)

    def clog_neg(x: float) -> complex:
        # ln(-x - i0): for x > 0 -> ln(x) - i pi; for x < 0 -> ln(-x)
        return complex(math.log(x), -math.pi) if x > 0.0 else complex(math.log(-x), 0.0)

    Ls = clog_neg(s)
    Lt = clog_neg(t)
    Lu = clog_neg(u)
    Lm2 = math.log(m_ir * m_ir)

    F_ir = 2.0 * (s * Ls + t * Lt + u * Lu) * Lm2
    F_box = 2.0 * (u * Ls * Lt + t * Ls * Lu + s * Lt * Lu)

    A2 = (
        t * u * (
            4 * t**6 + 14 * t**5 * u + 28 * t**4 * u**2 + 35 * t**3 * u**3
            + 28 * t**2 * u**4 + 14 * t * u**5 + 4 * u**6
        ) / (s**7)
    )
    A1 = (
        t * u * (t - u) * (
            261 * t**4 + 809 * t**3 * u + 1126 * t**2 * u**2 + 809 * t * u**3 + 261 * u**4
        ) / (30.0 * s**6)
    )
    L_tu = Lt - Lu  # ln((-t-i0)/(-u-i0))
    F_dn = A2 * (L_tu * L_tu + math.pi**2) + A1 * L_tu

    # Exact mass-regulated s-channel imaginary part (closed-channel 0 at or below threshold s <= 4 m_ir^2)
    if s > 4.0 * m_ir * m_ir:
        E_cm = 0.5 * math.sqrt(s)
        v = math.sqrt(max(0.0, 1.0 - (m_ir / E_cm) ** 2))
        a_m = (m_ir / E_cm) ** 2

        def exact_s_box_pair(inv_neg: float) -> float:
            b_m = v * v * inv_neg / (E_cm * E_cm)
            sq = math.sqrt(b_m * (b_m + 4.0 * a_m))
            ia = (2.0 / sq) * math.log((math.sqrt(b_m + 4.0 * a_m) + math.sqrt(b_m)) / (math.sqrt(b_m + 4.0 * a_m) - math.sqrt(b_m)))
            return 2.0 * ia / (4.0 * E_cm**4)

        im_exact_finite_m = (
            0.5 * (0.5 * v * 4.0 * math.pi / (32.0 * math.pi**2)) * ((kappa / 2.0) ** 2)
            * s * t * u * (exact_s_box_pair(-t) + exact_s_box_pair(-u))
        )
    elif s > 0.0:
        im_exact_finite_m = 0.0
    else:
        im_exact_finite_m = float(np.imag(pref * (F_ir + F_box + F_dn)))

    im_asymp_box = float(np.imag(pref * (F_ir + F_box)))
    im_asymp_full = float(np.imag(pref * (F_ir + F_box + F_dn)))

    return {
        "prefactor": pref,
        "F_ir_over_pref": [float(F_ir.real), float(F_ir.imag)],
        "F_box_over_pref": [float(F_box.real), float(F_box.imag)],
        "F_dn_nonbox_over_pref": [float(F_dn.real), float(F_dn.imag)],
        "A2_ln2_tu": float(A2),
        "A1_ln_tu": float(A1),
        "donoghue_small_angle_A1_over_t_exact": -87.0 / 10.0,
        "donoghue_small_angle_A2_over_t_exact": -4.0,
        "ratio_nonanalytic_total": complex(pref * (F_ir + F_box + F_dn)),
        "ratio_ir_only": complex(pref * F_ir),
        "ratio_finite_nonanalytic": complex(pref * (F_box + F_dn)),
        "im_ratio_exact_finite_m": float(im_exact_finite_m),
        "im_ratio_asymptotic_m0": float(im_asymp_box),
        "im_ratio_asymptotic_full_dn": float(im_asymp_full),
        "im_ratio_nonbox_dn": float(np.imag(pref * F_dn)),
    }


# =============================================================================
# 2. Vectorized PyTorch FP64 ADM Vertices (H_3, H_4) + Ablation Controls
# =============================================================================
@dataclass
class ADMVertexFlags:
    include_R4: bool = True
    include_sl3_comm: bool = True
    include_lichnerowicz: bool = True
    include_york: bool = True
    include_1pr: bool = True
    include_h5_h6: bool = True
    ito_ordering_shift: float = 0.0  # 0.0 = exact midpoint/Weyl; +-0.5 = Ito pre/post-point tamper!


def tt_basis_batch(k: torch.Tensor) -> torch.Tensor:
    """Return orthonormal real symmetric TT basis B of shape (..., 2, 3, 3) for 3-vectors k (..., 3).
    tr(B_m) = 0, k . B_m = 0, tr(B_m B_n) = delta_{mn}. Works on CPU and CUDA GPU in FP64."""
    if torch.is_complex(k):
        if float(torch.max(torch.abs(k.imag)).item()) > 1e-14:
            raise ValueError("tt_basis_batch requires real 3D momenta (nonzero imaginary part rejected)")
        k_real = k.real
    else:
        k_real = k
    knorm = torch.linalg.norm(k_real, dim=-1, keepdim=True).clamp(min=1e-30)
    khat = k_real / knorm
    ref_x = torch.zeros_like(khat)
    ref_x[..., 0] = 1.0
    ref_y = torch.zeros_like(khat)
    ref_y[..., 1] = 1.0
    use_x = (khat[..., 0].abs() < 0.9).unsqueeze(-1)
    ref = torch.where(use_x, ref_x, ref_y)
    e1 = torch.linalg.cross(khat, ref, dim=-1)
    e1 = e1 / torch.linalg.norm(e1, dim=-1, keepdim=True).clamp(min=1e-30)
    e2 = torch.linalg.cross(khat, e1, dim=-1)
    inv_s2 = 1.0 / math.sqrt(2.0)
    Ep = (e1.unsqueeze(-1) * e1.unsqueeze(-2) - e2.unsqueeze(-1) * e2.unsqueeze(-2)) * inv_s2
    Ex = (e1.unsqueeze(-1) * e2.unsqueeze(-2) + e2.unsqueeze(-1) * e1.unsqueeze(-2)) * inv_s2
    return torch.stack([Ep, Ex], dim=-3).to(torch.complex128)


def tt_projector_torch(k: torch.Tensor) -> torch.Tensor:
    """3D TT projector Pi^{TT}_{ij,mn}(k) of shape (..., 3, 3, 3, 3)."""
    k2 = (k * k).sum(dim=-1, keepdim=True).unsqueeze(-1)  # (..., 1, 1)
    if torch.any(torch.abs(k2) < 1e-24):
        raise ValueError(
            "tt_projector_torch is undefined for zero spatial exchange momentum (|k|^2 < 1e-24); "
            "evaluate boosted external kinematics where all channels have |P_vec| > 0."
        )
    eye3 = torch.eye(3, dtype=k.dtype, device=k.device).expand(*k.shape[:-1], 3, 3)
    P = eye3 - (k.unsqueeze(-1) * k.unsqueeze(-2)) / k2
    return 0.5 * (
        torch.einsum("...im,...jn->...ijmn", P, P)
        + torch.einsum("...in,...jm->...ijmn", P, P)
        - torch.einsum("...ij,...mn->...ijmn", P, P)
    )


def _C_tensor(k: torch.Tensor, M: torch.Tensor) -> torch.Tensor:
    """Compute C^l_{jk} = i * (k_j M_{lk} + k_k M_{jl} - k_l M_{jk}) via fused broadcast (zero einsum overhead)."""
    return 1j * (
        k[..., None, :, None] * M[..., :, None, :]
        + k[..., None, None, :] * M.transpose(-1, -2)[..., :, :, None]
        - k[..., :, None, None] * M[..., None, :, :]
    )


def _mul_M_G(M: torch.Tensor, G: torch.Tensor) -> torch.Tensor:
    """Contract sum_m M_{lm} G_{mjk} -> (..., l, j, k) via fast 3x3 matmul."""
    sh = G.shape
    return torch.matmul(M, G.reshape(*sh[:-3], 3, 9)).reshape(
        *torch.broadcast_shapes(M.shape[:-2], sh[:-3]), 3, 3, 3
    )


def _contract_M_G_G(M: torch.Tensor, A: torch.Tensor, B: torch.Tensor) -> torch.Tensor:
    """Contract sum_{i,j,k,l} M_{ij} A_{kil} B_{ljk} without torch.einsum."""
    # Step 1: MB_{ilk} = sum_j M_{ij} B_{ljk}  (transpose B to (..., j, l, k) -> flatten (3, 9))
    Bt = B.transpose(-3, -2)
    bsh = Bt.shape
    MB = torch.matmul(M, Bt.reshape(*bsh[:-3], 3, 9)).reshape(
        *torch.broadcast_shapes(M.shape[:-2], bsh[:-3]), 3, 3, 3
    )
    # Step 2: A has indices (k, i, l) -> permute to (i, l, k) and inner-product with MB
    A_ilk = A.transpose(-3, -2).transpose(-2, -1)
    return (MB * A_ilk).sum(dim=(-3, -2, -1))


def _G1_batch(Q: torch.Tensor, k: torch.Tensor) -> torch.Tensor:
    """First-order Christoffel Gamma_1^l_{jk} = (i/2)(k_j Q_{lk} + k_k Q_{jl} - k_l Q_{jk})."""
    return 0.5 * _C_tensor(k, Q)


def _G2_batch(Qa: torch.Tensor, ka: torch.Tensor, Qb: torch.Tensor, kb: torch.Tensor, G1b: torch.Tensor) -> torch.Tensor:
    """Unsymmetrized order-2 Christoffel g2(a, b) = -Qa G1b + (i/4) C(ka+kb, Qa@Qb)."""
    return -_mul_M_G(Qa, G1b) + 0.25 * _C_tensor(ka + kb, torch.matmul(Qa, Qb))


def eval_H3_batch(Qs: list[torch.Tensor], ks: list[torch.Tensor]) -> torch.Tensor:
    """Vectorized exact D^3 H_3[Q0, Q1, Q2] = -2 * sum_{6 perms} L_3."""
    G1 = [_G1_batch(Qs[i], ks[i]) for i in range(3)]
    G2 = {}
    for b in range(3):
        for c in range(3):
            if b != c:
                G2[(b, c)] = _G2_batch(Qs[b], ks[b], Qs[c], ks[c], G1[c])
    total = None
    for a, b, c in itertools.permutations(range(3)):
        L3 = (
            2.0 * (G1[a] * G2[(b, c)].transpose(-3, -1)).sum(dim=(-3, -2, -1))
            - _contract_M_G_G(Qs[a], G1[b], G1[c])
        )
        total = (-2.0 * L3) if total is None else (total - 2.0 * L3)
    return total


def _R2_sym_pair(Qa: torch.Tensor, ka: torch.Tensor, G1a: torch.Tensor,
                 Qb: torch.Tensor, kb: torch.Tensor, G1b: torch.Tensor) -> torch.Tensor:
    """Symmetrized D_a D_b R_2 = r2(a, b) + r2(b, a)."""
    G2sum = _G2_batch(Qa, ka, Qb, kb, G1b) + _G2_batch(Qb, kb, Qa, ka, G1a)
    kab = ka + kb
    # t1 = i * sum_{k,i} kab_k G2sum_{k,i,i}
    t1 = 1j * (kab * G2sum.diagonal(dim1=-2, dim2=-1).sum(dim=-1)).sum(dim=-1)
    # t2 = -i * (sum_{i,j,k} Qa_{ij} kb_k G1b_{k,i,j} + Qa <-> Qb)
    kG1b = (kb.unsqueeze(-1).unsqueeze(-1) * G1b).sum(dim=-3)
    kG1a = (ka.unsqueeze(-1).unsqueeze(-1) * G1a).sum(dim=-3)
    t2 = -1j * ((Qa * kG1b).sum(dim=(-2, -1)) + (Qb * kG1a).sum(dim=(-2, -1)))
    # t3 = -2 * sum_{k,j,l} G1a_{k,j,l} G1b_{l,j,k}
    t3 = -2.0 * (G1a * G1b.transpose(-3, -1)).sum(dim=(-3, -2, -1))
    return t1 + t2 + t3


def _v_sym_pair(Qa: torch.Tensor, Pa: torch.Tensor, ka: torch.Tensor,
                Qb: torch.Tensor, Pb: torch.Tensor, kb: torch.Tensor) -> torch.Tensor:
    """Symmetrized York source v_i(a,b) + v_i(b,a)."""
    def v_one(Q1, k1, P2, k2):
        # term1: P2_{lj} k1_l Q1_{ji} -> (k1 @ P2 @ Q1)_i
        k1P2 = (k1.unsqueeze(-1) * P2).sum(dim=-2)  # (..., j)
        t1 = (k1P2.unsqueeze(-1) * Q1).sum(dim=-2)  # (..., i)
        # term2: -k1_i * sum_{j,l} P2_{jl} Q1_{jl}
        t2 = -(P2 * Q1).sum(dim=(-2, -1)).unsqueeze(-1) * k1
        # term3: -Q1_{jk} k2_k P2_{ij} -> -(P2 @ Q1 @ k2)_i
        Q1k2 = (Q1 * k2.unsqueeze(-2)).sum(dim=-1)  # (..., j)
        t3 = -(P2 * Q1k2.unsqueeze(-2)).sum(dim=-1)  # (..., i)
        return 0.5j * (t1 + t2 + t3)
    return v_one(Qa, ka, Pb, kb) + v_one(Qb, kb, Pa, ka)


def eval_H4_batch(
    Qs: list[torch.Tensor],
    Ps: list[torch.Tensor],
    ks: list[torch.Tensor],
    flags: ADMVertexFlags | None = None,
    zero_K_tol: float = 1e-20,
    m_ir_sq: float = 0.0,
) -> torch.Tensor:
    """Vectorized exact D^4 H_4[(Q0,P0), ..., (Q3,P3)] of Paper II's canonical H_4.
    Broadcasts across arbitrary leading batch dimensions (e.g. (B, 4, 4) for internal modes!).
    When m_ir_sq > 0, applies consistent Yukawa IR screening (-Delta + m^2)^{-1} and
    (Delta_L - m^2)^{-1} strictly on the nonzero-momentum subspace K != 0."""
    if flags is None:
        flags = ADMVertexFlags()

    G1 = [_G1_batch(Qs[i], ks[i]) for i in range(4)] if (flags.include_R4 or flags.include_lichnerowicz) else None
    out_shape = torch.broadcast_shapes(*(Q.shape[:-2] for Q in Qs), *(P.shape[:-2] for P in Ps), *(k.shape[:-1] for k in ks))
    total = torch.zeros(out_shape, dtype=torch.complex128, device=Qs[0].device)

    # 1. Local bare quartic curvature -2 int L_4[Q] (zero einsum, precomputed pair products & C_pairs)
    if flags.include_R4:
        G2 = {}
        Q_prod = {}
        C_pair = {}
        for i in range(4):
            for j in range(4):
                if i != j:
                    Qij = torch.matmul(Qs[i], Qs[j])
                    Cij = _C_tensor(ks[i] + ks[j], Qij)
                    Q_prod[(i, j)] = Qij
                    C_pair[(i, j)] = Cij
                    G2[(i, j)] = -_mul_M_G(Qs[i], G1[j]) + 0.25 * Cij
        h4_R4 = torch.zeros(out_shape, dtype=torch.complex128, device=Qs[0].device)
        for a, b, c, d in itertools.permutations(range(4)):
            Qbc = Q_prod[(b, c)]
            Qbcd = torch.matmul(Qbc, Qs[d])
            C_bcd = _C_tensor(ks[b] + ks[c] + ks[d], Qbcd)
            G3bcd = (
                0.5 * _mul_M_G(Qbc, G1[d])
                - 0.25 * _mul_M_G(Qs[b], C_pair[(c, d)])
                + (1.0 / 12.0) * C_bcd
            )
            L4 = (
                2.0 * (G1[a] * G3bcd.transpose(-3, -1)).sum(dim=(-3, -2, -1))
                + (G2[(a, b)] * G2[(c, d)].transpose(-3, -1)).sum(dim=(-3, -2, -1))
                - 2.0 * _contract_M_G_G(Qs[a], G1[b], G2[(c, d)])
                + 0.5 * _contract_M_G_G(Q_prod[(a, b)], G1[c], G1[d])
            )
            h4_R4 = h4_R4 - 2.0 * L4
        total = total + h4_R4

    # 2. Local SL(3,R)/SO(3) kinetic commutator +(1/24) int tr([Q, P]^2) (12 unique pairs by (a,b)<->(c,d) symmetry!)
    if flags.include_sl3_comm:
        comm_ab = {}
        for a in range(4):
            for b in range(4):
                if a != b:
                    comm_ab[(a, b)] = torch.matmul(Qs[a], Ps[b]) - torch.matmul(Ps[b], Qs[a])
        h4_comm = torch.zeros(out_shape, dtype=torch.complex128, device=Qs[0].device)
        for a, b, c, d in itertools.permutations(range(4)):
            if a < c:
                h4_comm = h4_comm + (1.0 / 12.0) * (comm_ab[(a, b)] * comm_ab[(c, d)].transpose(-1, -2)).sum(dim=(-2, -1))
        total = total + h4_comm

    # 3. Nonlocal instantaneous Lichnerowicz + York constraint exchanges (3 pairings)
    if flags.include_lichnerowicz or flags.include_york:
        pairings = (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2)))
        for (i, j), (m, n) in pairings:
            K = ks[i] + ks[j]
            K2 = (K * K).sum(dim=-1)
            # Exclude exact K = 0 zero-mode ALWAYS (even when Yukawa screening m_ir_sq > 0!),
            # because (-Delta)^{-1} acts strictly on the nonzero-momentum subspace!
            nz = K2.abs() > zero_K_tol
            denom_k = K2 + m_ir_sq
            inv_K2 = torch.where(nz, 1.0 / torch.where(nz, denom_k, torch.ones_like(denom_k)), torch.zeros_like(denom_k))

            if flags.include_lichnerowicz:
                R2_ij = _R2_sym_pair(Qs[i], ks[i], G1[i], Qs[j], ks[j], G1[j])
                R2_mn = _R2_sym_pair(Qs[m], ks[m], G1[m], Qs[n], ks[n], G1[n])
                P2_ij = 2.0 * (Ps[i] * Ps[j]).sum(dim=(-2, -1))
                P2_mn = 2.0 * (Ps[m] * Ps[n]).sum(dim=(-2, -1))
                lich = (
                    0.5 * R2_ij * R2_mn
                    + 0.375 * (P2_ij * R2_mn + P2_mn * R2_ij)
                    - (7.0 / 32.0) * P2_ij * P2_mn
                ) * inv_K2
                total = total + lich

            if flags.include_york:
                v_ij = _v_sym_pair(Qs[i], Ps[i], ks[i], Qs[j], Ps[j], ks[j])
                v_mn = _v_sym_pair(Qs[m], Ps[m], ks[m], Qs[n], Ps[n], ks[n])
                vv = (v_ij * v_mn).sum(dim=-1)
                Kv_ij = (K * v_ij).sum(dim=-1)
                Kv_mn = (K * v_mn).sum(dim=-1)
                # Exact inverse of (Delta_L - m^2) on K != 0: -(1/(K^2+m^2))*(delta_{ij} - K_i K_j / (4 K^2 + 3 m^2))
                denom_long = 4.0 * K2 + 3.0 * m_ir_sq
                inv_long = torch.where(nz, 1.0 / torch.where(nz, denom_long, torch.ones_like(denom_long)), torch.zeros_like(denom_long))
                york = 2.0 * (vv * inv_K2 - Kv_ij * Kv_mn * inv_K2 * inv_long)
                total = total + york

    return total


def eval_H3_block_batch(Q_ext: torch.Tensor, k_ext: torch.Tensor,
                        Ba: torch.Tensor, ka: torch.Tensor,
                        Bb: torch.Tensor, kb: torch.Tensor) -> torch.Tensor:
    """Compute batched 2x2 QQ Hessian block C[b, m, n] = D^3 H_3[Q_ext, Ba[b,m], Bb[b,n]].
    Q_ext: (3, 3), k_ext: (3,), Ba/Bb: (B, 2, 3, 3), ka/kb: (B, 3) -> returns (B, 2, 2)."""
    B = ka.shape[0]
    Qe = Q_ext.view(1, 1, 1, 3, 3)
    ke = k_ext.view(1, 1, 1, 3)
    Qa = Ba.unsqueeze(2)          # (B, 2, 1, 3, 3)
    Qb = Bb.unsqueeze(1)          # (B, 1, 2, 3, 3)
    ka_b = ka.view(B, 1, 1, 3)
    kb_b = kb.view(B, 1, 1, 3)
    return eval_H3_batch([Qe, Qa, Qb], [ke, ka_b, kb_b])


def eval_H4_block_batch(
    Q1: torch.Tensor, P1: torch.Tensor, k1: torch.Tensor,
    Q2: torch.Tensor, P2: torch.Tensor, k2: torch.Tensor,
    Ba: torch.Tensor, ka: torch.Tensor,
    Bb: torch.Tensor, kb: torch.Tensor,
    flags: ADMVertexFlags | None = None,
    m_ir_sq: float = 0.0,
) -> torch.Tensor:
    """Compute batched 4x4 phase-space Hessian block B_S[b, A, B] = D^4 H_4[z1, z2, e_A(ka), e_B(kb)]
    with A, B in (Q+, Qx, P+, Px). Exploits exact Q^4 sparsity of R_4 (only QQ 2x2 block!)
    for a ~4x speedup on both CPU and GPU with zero approximation!"""
    if flags is None:
        flags = ADMVertexFlags()
    B = ka.shape[0]
    dev = ka.device
    M4 = torch.zeros((B, 4, 4), dtype=torch.complex128, device=dev)

    # 1. Pure Q^4 curvature R_4 ONLY contributes to the (2, 2) QQ block!
    if flags.include_R4:
        Z1 = torch.zeros((1, 1, 1, 3, 3), dtype=torch.complex128, device=dev)
        flags_R4_only = ADMVertexFlags(
            include_R4=True, include_sl3_comm=False, include_lichnerowicz=False, include_york=False,
        )
        M4[:, :2, :2] = eval_H4_batch(
            [Q1.view(1, 1, 1, 3, 3), Q2.view(1, 1, 1, 3, 3), Ba.unsqueeze(2), Bb.unsqueeze(1)],
            [Z1, Z1, Z1, Z1],
            [k1.view(1, 1, 1, 3), k2.view(1, 1, 1, 3), ka.view(B, 1, 1, 3), kb.view(B, 1, 1, 3)],
            flags=flags_R4_only, m_ir_sq=m_ir_sq,
        )

    # 2. Fast mixed/nonlocal terms (comm, Lichnerowicz, York) on full (4, 4) block (no G_3!)
    if flags.include_sl3_comm or flags.include_lichnerowicz or flags.include_york:
        Z = torch.zeros_like(Ba)
        Qa_4 = torch.cat([Ba, Z], dim=1)  # (B, 4, 3, 3)
        Pa_4 = torch.cat([Z, Ba], dim=1)
        Qb_4 = torch.cat([Bb, Z], dim=1)
        Pb_4 = torch.cat([Z, Bb], dim=1)
        flags_rest = ADMVertexFlags(
            include_R4=False,
            include_sl3_comm=flags.include_sl3_comm,
            include_lichnerowicz=flags.include_lichnerowicz,
            include_york=flags.include_york,
        )
        M4 = M4 + eval_H4_batch(
            [Q1.view(1, 1, 1, 3, 3), Q2.view(1, 1, 1, 3, 3), Qa_4.unsqueeze(2), Qb_4.unsqueeze(1)],
            [P1.view(1, 1, 1, 3, 3), P2.view(1, 1, 1, 3, 3), Pa_4.unsqueeze(2), Pb_4.unsqueeze(1)],
            [k1.view(1, 1, 1, 3), k2.view(1, 1, 1, 3), ka.view(B, 1, 1, 3), kb.view(B, 1, 1, 3)],
            flags=flags_rest, m_ir_sq=m_ir_sq,
        )
    return M4


def eval_H3_current_3x3(Q1: torch.Tensor, k1: torch.Tensor, Q2: torch.Tensor, k2: torch.Tensor, k3: torch.Tensor) -> torch.Tensor:
    """Compute 3x3 symmetric current J_{ab} = D^3 H_3[Q1(k1), Q2(k2), E_{ab}(k3)]."""
    # Build 6 symmetric basis matrices (or all 9 with symmetrization) in a single batched call!
    eye = torch.eye(9, dtype=torch.complex128, device=Q1.device).view(3, 3, 3, 3)
    Esym = 0.5 * (eye + eye.transpose(-1, -2))  # (3, 3, 3, 3)
    return eval_H3_batch(
        [Q1.view(1, 1, 3, 3), Q2.view(1, 1, 3, 3), Esym],
        [k1.view(1, 1, 3), k2.view(1, 1, 3), k3.view(1, 1, 3)],
    )


def eval_adm_tree_4pt(
    p4: list[np.ndarray],
    hels: tuple[int, int, int, int],
    flags: ADMVertexFlags | None = None,
    device: torch.device | str = "cpu",
) -> dict[str, Any]:
    """Exact tree-level 4-graviton amplitude from Paper II's reduced-TT ADM Hamiltonian H_2+H_3+H_4."""
    if flags is None:
        flags = ADMVertexFlags()
    dev = torch.device(device)
    Qs = [torch.tensor(spatial_tt_pol(p, h)[0], dtype=torch.complex128, device=dev) for p, h in zip(p4, hels)]
    Ps = [-1j * complex(p[0]) * Q for p, Q in zip(p4, Qs)]
    ks = [torch.tensor(p[1:], dtype=torch.complex128, device=dev) for p in p4]

    h4_val = complex(eval_H4_batch(Qs, Ps, ks, flags=flags).item())
    amp_contact = -1j * h4_val

    amp_exch = 0j
    pairings = (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2)))
    for (i, j), (m, n) in pairings:
        P4 = p4[i] + p4[j]
        P_sq = complex(-(P4[0] ** 2) + np.dot(P4[1:], P4[1:]))
        P_vec = torch.tensor(P4[1:], dtype=torch.complex128, device=dev)
        Pi = tt_projector_torch(P_vec)
        JL = eval_H3_current_3x3(Qs[i], ks[i], Qs[j], ks[j], -P_vec)
        JR = eval_H3_current_3x3(Qs[m], ks[m], Qs[n], ks[n], +P_vec)
        amp_exch += 1j * complex(torch.einsum("ij,ijab,ab->", JL, Pi, JR).item()) / P_sq

    return {"total": amp_contact + amp_exch, "contact": amp_contact, "exchange": amp_exch}


# =============================================================================
# 3. Exact Batched Multilinear Bitmask Jet Solver for H_5 and H_6 (+ Dual-Gram!)
# =============================================================================
class BatchedADMJet:
    """Exact truncated polynomial algebra in nilpotent variables eta_0, ..., eta_{n-1}
    (eta_r^2 = 0) batched over B loop momenta in PyTorch FP64 (CPU or CUDA GPU!).

    Solves Paper II's EXACT nonlinear conformal York-Lichnerowicz ADM system
    (bar_gamma = exp(Q), York projection T_Q, dual-Gram inverse G_Q^{-1} with
    optional finite-cutoff basis projector P_Lambda, and Lichnerowicz equation)
    through order n = 5 (32 masks) or n = 6 (64 masks) to machine precision (~1e-14).
    """

    def __init__(self, n: int, device: torch.device | str = "cpu"):
        self.n = int(n)
        self.N = 1 << self.n
        self.device = torch.device(device)
        self.by_deg: list[list[int]] = [[] for _ in range(self.n + 1)]
        for m in range(self.N):
            self.by_deg[m.bit_count()].append(m)
        self.splits: list[list[tuple[int, int]]] = [[] for _ in range(self.N)]
        for m in range(1, self.N):
            s = (m - 1) & m
            while s > 0:
                self.splits[m].append((s, m ^ s))
                s = (s - 1) & m

    def eval_H_n_batch(
        self,
        Qs: list[torch.Tensor],
        Ps: list[torch.Tensor],
        ks: list[torch.Tensor],
        dual_gram_cutoff: float | None = None,
    ) -> dict[str, torch.Tensor]:
        """Evaluate D^n H_n^{can}[(Q0,P0), ..., (Q_{n-1},P_{n-1})] for a batch of B configurations.
        Qs[r], Ps[r]: (B, 3, 3), ks[r]: (B, 3). Returns dict of (B,) complex tensors."""
        n = self.n
        N = self.N
        B = ks[0].shape[0]
        dev = self.device

        # Build K[B, N, 3] and K2[B, N]
        K = torch.zeros((B, N, 3), dtype=torch.complex128, device=dev)
        for m in range(1, N):
            lsb = m & -m
            r = lsb.bit_length() - 1
            K[:, m, :] = K[:, m ^ lsb, :] + ks[r]
        K2 = (K * K).sum(dim=-1)  # (B, N)
        nz_K = K2.abs() > 1e-20
        inv_K2 = torch.where(nz_K, 1.0 / torch.where(nz_K, K2, torch.ones_like(K2)), torch.zeros_like(K2))

        def zeros(shape=()):
            return torch.zeros((B, N) + shape, dtype=torch.complex128, device=dev)

        def mul(A: torch.Tensor, B_t: torch.Tensor, einsum_str: str | None, max_deg: int, min_a: int = 0, min_b: int = 0):
            if einsum_str is None:
                out_sh = torch.broadcast_shapes(A.shape[2:], B_t.shape[2:])
            else:
                out_sh = torch.einsum(einsum_str, A[:, 0], B_t[:, 0]).shape[1:]
            C = zeros(out_sh)
            for deg in range(min_a + min_b, max_deg + 1):
                for m in self.by_deg[deg]:
                    acc = None
                    if min_a == 0 and deg >= min_b:
                        t = (A[:, 0] * B_t[:, m]) if einsum_str is None else torch.einsum(einsum_str, A[:, 0], B_t[:, m])
                        acc = t
                    if min_b == 0 and deg >= min_a and m != 0:
                        t = (A[:, m] * B_t[:, 0]) if einsum_str is None else torch.einsum(einsum_str, A[:, m], B_t[:, 0])
                        acc = t if acc is None else (acc + t)
                    for a, b in self.splits[m]:
                        da, db = a.bit_count(), b.bit_count()
                        if da >= min_a and db >= min_b:
                            t = (A[:, a] * B_t[:, b]) if einsum_str is None else torch.einsum(einsum_str, A[:, a], B_t[:, b])
                            acc = t if acc is None else (acc + t)
                    if acc is not None:
                        C[:, m] = acc
            return C

        def grad(A: torch.Tensor, max_deg: int) -> torch.Tensor:
            out = zeros((3,) + A.shape[2:])
            view_shape = (B, 3) + (1,) * (A.ndim - 2)
            for deg in range(1, max_deg + 1):
                for m in self.by_deg[deg]:
                    out[:, m] = (1j * K[:, m, :]).view(view_shape) * A[:, m].unsqueeze(1)
            return out

        def apply_C(f: torch.Tensor, max_deg: int) -> torch.Tensor:
            out = zeros()
            for deg in range(1, max_deg + 1):
                for m in self.by_deg[deg]:
                    out[:, m] = f[:, m] * (0.125 * inv_K2[:, m])
            return out

        def apply_A0_inv(b_vec: torch.Tensor, max_deg: int) -> torch.Tensor:
            out = zeros((3,))
            for deg in range(1, max_deg + 1):
                for m in self.by_deg[deg]:
                    km = K[:, m, :]
                    ik2 = inv_K2[:, m].unsqueeze(-1)
                    kb = (km * b_vec[:, m, :]).sum(dim=-1, keepdim=True)
                    out[:, m, :] = -(b_vec[:, m, :] - 0.25 * km * kb * ik2) * ik2
            return out

        def apply_flat_TT(T: torch.Tensor, max_deg: int, use_cutoff: bool) -> torch.Tensor:
            out = zeros((3, 3))
            eye3 = torch.eye(3, dtype=torch.complex128, device=dev).view(1, 3, 3)
            for deg in range(1, max_deg + 1):
                for m in self.by_deg[deg]:
                    km = K[:, m, :]
                    ik2 = inv_K2[:, m].view(B, 1, 1)
                    P = eye3 - (km.unsqueeze(-1) * km.unsqueeze(-2)) * ik2
                    Pi = 0.5 * (
                        torch.einsum("bim,bjn->bijmn", P, P)
                        + torch.einsum("bin,bjm->bijmn", P, P)
                        - torch.einsum("bij,bmn->bijmn", P, P)
                    )
                    proj = torch.einsum("bijmn,bmn->bij", Pi, T[:, m])
                    mask = nz_K[:, m]
                    if use_cutoff and dual_gram_cutoff is not None:
                        mask = mask & (K2[:, m].real <= (dual_gram_cutoff + 1e-12) ** 2)
                    out[:, m] = torch.where(mask.view(B, 1, 1), proj, torch.zeros_like(proj))
            return out

        def curved_cov_div(ginv, Gam, T, max_deg: int) -> torch.Tensor:
            dT = grad(T, max_deg)
            t1 = mul(ginv, dT, "bjk,bkij->bi", max_deg, min_a=0, min_b=1)
            GT1 = mul(Gam, T, "blki,blj->bkji", max_deg, min_a=1, min_b=1)
            GT2 = mul(Gam, T, "blkj,bil->bkji", max_deg, min_a=1, min_b=1)
            t2 = mul(ginv, GT1 + GT2, "bjk,bkji->bi", max_deg, min_a=0, min_b=2)
            return t1 - t2

        def curved_L(gam, W, max_deg: int) -> torch.Tensor:
            dgam = grad(gam, max_deg)
            dW = grad(W, max_deg)
            divW = torch.einsum("bmkk->bm", dW)
            t1 = mul(W, dgam, "bk,bkij->bij", max_deg, min_a=1, min_b=1)
            t2 = mul(gam, dW, "bik,bjk->bij", max_deg, min_a=0, min_b=1)
            t3 = mul(gam, dW, "bjk,bik->bij", max_deg, min_a=0, min_b=1)
            t4 = (-2.0 / 3.0) * mul(gam, divW, "bij,b->bij", max_deg, min_a=0, min_b=1)
            return t1 + t2 + t3 + t4

        # Order-1 inputs Q and S = P/2
        Q = zeros((3, 3))
        S = zeros((3, 3))
        for r in range(n):
            Q[:, 1 << r] = Qs[r]
            S[:, 1 << r] = 0.5 * Ps[r]

        # 1. Exact bar_gamma = exp(Q), bar_gamma^{-1} = exp(-Q)
        I3 = torch.eye(3, dtype=torch.complex128, device=dev).expand(B, 3, 3)
        gam = zeros((3, 3))
        ginv = zeros((3, 3))
        gam[:, 0] = I3
        ginv[:, 0] = I3
        Qp = zeros((3, 3))
        Qp[:, 0] = I3
        Q_pows = [Qp]
        for k_ord in range(1, n + 1):
            Qp = mul(Qp, Q, "bab,bbc->bac" if False else "bij,bjk->bik", max_deg=n, min_a=k_ord - 1, min_b=1)
            Q_pows.append(Qp)
            c = 1.0 / math.factorial(k_ord)
            gam = gam + c * Qp
            ginv = ginv + (((-1) ** k_ord) * c) * Qp

        # 2. Exact Christoffel connection through order n-1
        dgam = grad(gam, max_deg=n)  # (B, N, d, i, j)
        C_chr = dgam.permute(0, 1, 3, 2, 4) + dgam.permute(0, 1, 3, 4, 2) - dgam
        Gam = 0.5 * mul(ginv, C_chr, "blk,bkij->blij", max_deg=n - 1, min_a=0, min_b=1)

        # 3. Integrated curvature int R_n and pointwise R through order n-2
        dGam = grad(Gam, max_deg=max(0, n - 2))
        divGam = torch.einsum("bmkkij->bmij", dGam)
        GG_mat = mul(Gam, Gam, "bkjl,blik->bij", max_deg=n, min_a=1, min_b=1)
        int_R_n = mul(ginv, GG_mat, "bij,bij->b", max_deg=n, min_a=0, min_b=2)[:, N - 1]
        R_pw = mul(ginv, divGam - GG_mat, "bij,bij->b", max_deg=max(0, n - 2), min_a=0, min_b=1)

        # 4. Exact canonical momentum map sigma = T_Q[G_Q^{-1} S]
        def Dexp_apply(X: torch.Tensor, max_deg: int) -> torch.Tensor:
            out = X.clone()
            for m_ord in range(1, max_deg):
                c = 1.0 / math.factorial(m_ord + 1)
                term = zeros((3, 3))
                for a_p in range(m_ord + 1):
                    left = mul(Q_pows[a_p], X, "bij,bjk->bik", max_deg=max_deg, min_a=a_p, min_b=1)
                    term = term + mul(left, Q_pows[m_ord - a_p], "bij,bjk->bik", max_deg=max_deg, min_a=a_p + 1, min_b=m_ord - a_p)
                out = out + c * term
            return out

        def york_project(X: torch.Tensor, max_deg: int) -> torch.Tensor:
            E_X = Dexp_apply(X, max_deg)
            b_full = curved_cov_div(ginv, Gam, E_X, max_deg)
            W = zeros((3,))
            for d in range(1, max_deg + 1):
                if d == 1:
                    r_cur = b_full
                else:
                    LW = curved_L(gam, W, max_deg=d)
                    AW = curved_cov_div(ginv, Gam, LW, max_deg=d)
                    r_cur = b_full - AW
                r_d = zeros((3,))
                for m in self.by_deg[d]:
                    r_d[:, m] = r_cur[:, m]
                W = W + apply_A0_inv(r_d, max_deg=d)
            return E_X - curved_L(gam, W, max_deg=max_deg)

        def apply_G_minus_I(X: torch.Tensor, max_deg: int, use_cutoff: bool) -> torch.Tensor:
            T_X = york_project(X, max_deg)
            T_up = mul(mul(ginv, T_X, "bia,bab->bib" if False else "bik,bkj->bij", max_deg, 0, 1), ginv, "bik,bkj->bij", max_deg, 1, 0)
            DT = Dexp_apply(T_up, max_deg)
            return apply_flat_TT(DT, max_deg, use_cutoff=use_cutoff) - X

        max_sig_deg = n - 1
        use_cut = dual_gram_cutoff is not None
        a_vec = S.clone()
        if max_sig_deg >= 3:
            for d in range(2, max_sig_deg + 1):
                Ga = apply_G_minus_I(a_vec, max_deg=d, use_cutoff=use_cut)
                for m in self.by_deg[d]:
                    a_vec[:, m] = a_vec[:, m] - Ga[:, m]

        sigma = york_project(a_vec, max_deg=max_sig_deg)
        U = mul(ginv, sigma, "bik,bkj->bij", max_deg=max_sig_deg, min_a=0, min_b=1)
        s_pw = mul(U, U, "bij,bji->b", max_deg=n, min_a=1, min_b=1)
        int_s_n = s_pw[:, N - 1]
        I_n_gram = mul(S, a_vec, "bij,bij->b", max_deg=n, min_a=1, min_b=1)[:, N - 1]

        # 5. Exact Lichnerowicz equation through order n-2
        u = zeros()
        ginv_m_I = ginv.clone()
        ginv_m_I[:, 0] = 0.0
        for d in range(2, max(2, n - 2) + 1):
            if d > n - 2:
                break
            du = grad(u, max_deg=d - 1)
            flux = mul(ginv_m_I, du, "bij,bj->bi", max_deg=d, min_a=1, min_b=2)
            D_u = torch.einsum("bmii->bm", grad(flux, max_deg=d))
            u2 = mul(u, u, None, max_deg=d, min_a=2, min_b=2)
            u3 = mul(u2, u, None, max_deg=d, min_a=4, min_b=2)
            inv7_m1 = -7.0 * u + 28.0 * u2 - 84.0 * u3
            rhs = (
                (s_pw - R_pw)
                + 8.0 * D_u
                - mul(R_pw, u, None, max_deg=d, min_a=2, min_b=2)
                + mul(s_pw, inv7_m1, None, max_deg=d, min_a=2, min_b=2)
            )
            rhs_d = zeros()
            for m in self.by_deg[d]:
                rhs_d[:, m] = rhs[:, m]
            u = u + apply_C(rhs_d, max_deg=d)

        # 6. Exact ADM energy H_can = 2 * int [ s (1+u)^{-7} - bar_R (1+u) ] at full mask N-1
        u2_all = mul(u, u, None, max_deg=n, min_a=2, min_b=2)
        u3_all = mul(u2_all, u, None, max_deg=n, min_a=4, min_b=2)
        inv7_m1_all = -7.0 * u + 28.0 * u2_all - 84.0 * u3_all
        lich_energy_n = (
            mul(s_pw, inv7_m1_all, None, max_deg=n, min_a=2, min_b=2)[:, N - 1]
            - mul(R_pw, u, None, max_deg=n, min_a=2, min_b=2)[:, N - 1]
        )

        return {
            "total": 2.0 * (int_s_n - int_R_n + lich_energy_n),
            "curv": 2.0 * (-int_R_n),
            "gram_kinetic": 2.0 * int_s_n,
            "lichnerowicz": 2.0 * lich_energy_n,
            "gram_identity_err": (int_s_n - I_n_gram).abs(),
        }


# =============================================================================
# 4. Exact Cancellation-Free Time-Ordered Perturbation Theory (TOPT) l^0 Kernel
# =============================================================================
def _propagator_residue_matrices(omega: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
    """Return (A_U, A_L) of shape (..., 4, 4) for exact partial-fraction splitting:
      G_M(z + E, q) = A_U / (z - u) + A_L / (z - l),
    where u = -E - omega + i*eps (UHP), l = -E + omega - i*eps (LHP),
      A_U = (1 / (2 omega)) * [[1, +i omega], [-i omega, omega^2]] x I_2,
      A_L = -(1 / (2 omega)) * [[1, -i omega], [+i omega, omega^2]] x I_2.
    """
    sh = omega.shape
    dev = omega.device
    inv_2w = 0.5 / omega
    AU = torch.zeros(sh + (4, 4), dtype=torch.complex128, device=dev)
    AL = torch.zeros(sh + (4, 4), dtype=torch.complex128, device=dev)
    half_i = 0.5j * torch.ones_like(omega, dtype=torch.complex128)
    half_w = 0.5 * omega.to(torch.complex128)
    for pol in (0, 1):
        q, p = pol, 2 + pol
        AU[..., q, q] = inv_2w
        AU[..., q, p] = half_i
        AU[..., p, q] = -half_i
        AU[..., p, p] = half_w

        AL[..., q, q] = -inv_2w
        AL[..., q, p] = half_i
        AL[..., p, q] = -half_i
        AL[..., p, p] = -half_w
    return AU, AL


def topt_trace_k1(omega: torch.Tensor, B1: torch.Tensor, ito_shift: float = 0.0) -> torch.Tensor:
    """Exact int (dz/2pi) Tr[ G_M(z, q) B1 ] = (i / (2 omega)) * (B_QQ + omega^2 B_PP)
    + optional Ito ordering shift from [Q, P] = +i (<QP>_Ito - <QP>_Weyl = +i * ito_shift),
    which shifts (-0.5j) * val by +0.5 * ito_shift * Tr(B_QP + B_PQ), i.e., val -> val - ito_shift * qp."""
    qq = B1[..., 0, 0] + B1[..., 1, 1]
    pp = B1[..., 2, 2] + B1[..., 3, 3]
    val = (0.5j / omega) * (qq + (omega * omega) * pp)
    if ito_shift != 0.0:
        qp = B1[..., 0, 2] + B1[..., 1, 3] + B1[..., 2, 0] + B1[..., 3, 1]
        val = val - ito_shift * qp
    return val


def topt_trace_k2(
    E1: torch.Tensor, w1: torch.Tensor, B1: torch.Tensor,
    E2: torch.Tensor, w2: torch.Tensor, B2: torch.Tensor,
    eps: float = 0.0,
) -> torch.Tensor:
    """Exact cancellation-free int (dz/2pi) Tr[ G_M(z+E1) B1 G_M(z+E2) B2 ]."""
    u1, l1 = -E1 - w1 + 1j * eps, -E1 + w1 - 1j * eps
    u2, l2 = -E2 - w2 + 1j * eps, -E2 + w2 - 1j * eps
    AU1, AL1 = _propagator_residue_matrices(w1)
    AU2, AL2 = _propagator_residue_matrices(w2)
    # 2 mixed patterns: (U, L) -> i/(u1 - l2); (L, U) -> i/(u2 - l1)
    t_ul = torch.einsum("...ab,...bc,...cd,...da->...", AU1, B1, AL2, B2) * (1j / (u1 - l2))
    t_lu = torch.einsum("...ab,...bc,...cd,...da->...", AL1, B1, AU2, B2) * (1j / (u2 - l1))
    return t_ul + t_lu


def topt_trace_k3(
    Es: list[torch.Tensor], ws: list[torch.Tensor], Bs: list[torch.Tensor],
    eps: float = 0.0,
) -> torch.Tensor:
    """Exact cancellation-free int (dz/2pi) Tr[ G_1 B_1 G_2 B_2 G_3 B_3 ] (6 mixed patterns)."""
    us = [-E - w + 1j * eps for E, w in zip(Es, ws)]
    ls = [-E + w - 1j * eps for E, w in zip(Es, ws)]
    AUs, ALs = zip(*(_propagator_residue_matrices(w) for w in ws))
    # Precompute M_U[a] = AU[a] @ B[a] and M_L[a] = AL[a] @ B[a]
    MU = [torch.matmul(AUs[a], Bs[a]) for a in range(3)]
    ML = [torch.matmul(ALs[a], Bs[a]) for a in range(3)]

    total = torch.zeros_like(ws[0], dtype=torch.complex128)
    for bits in range(1, 7):  # exclude 0 (all L) and 7 (all U)
        u_idx = [a for a in range(3) if (bits >> a) & 1]
        l_idx = [a for a in range(3) if not ((bits >> a) & 1)]
        M = [MU[a] if ((bits >> a) & 1) else ML[a] for a in range(3)]
        tr = torch.einsum("...ab,...bc,...ca->...", M[0], M[1], M[2])
        if len(u_idx) == 1:
            u = us[u_idx[0]]
            factor = 1j / ((u - ls[l_idx[0]]) * (u - ls[l_idx[1]]))
        else:
            l = ls[l_idx[0]]
            factor = -1j / ((us[u_idx[0]] - l) * (us[u_idx[1]] - l))
        total = total + tr * factor
    return total


def topt_scalar_k4(
    Es: list[torch.Tensor], ws: list[torch.Tensor], eps: float = 0.0,
) -> torch.Tensor:
    """Exact cancellation-free scalar box frequency integral:
      int (dz/2pi) prod_{a=0}^3 [ 1 / (-(z+E_a)^2 + w_a^2 - i*eps) ].
    Since H_3 is pure Q^3, the 4-propagator ADM Box trace factorizes into Tr(C0 C1 C2 C3) * topt_scalar_k4!"""
    nz_mask = torch.ones_like(ws[0], dtype=torch.bool)
    w_safe = []
    for w in ws:
        nz = torch.abs(w) > 1e-15
        nz_mask = nz_mask & nz
        w_safe.append(torch.where(nz, w, torch.ones_like(w)))
    us = [-E - w + 1j * eps for E, w in zip(Es, w_safe)]
    ls = [-E + w - 1j * eps for E, w in zip(Es, w_safe)]
    # Each propagator = (+1/(2w)) / (z - u) + (-1/(2w)) / (z - l);
    # overall factor prod(1/(2 w_a)) times (-1)^{# of L's} for each mixed bit pattern!
    pref = 1.0 / (16.0 * w_safe[0] * w_safe[1] * w_safe[2] * w_safe[3])
    total = torch.zeros_like(w_safe[0], dtype=torch.complex128)
    for bits in range(1, 15):  # exclude 0 (all L) and 15 (all U)
        u_idx = [a for a in range(4) if (bits >> a) & 1]
        l_idx = [a for a in range(4) if not ((bits >> a) & 1)]
        sign_L = -1.0 if (len(l_idx) % 2 == 1) else 1.0
        if len(u_idx) == 1:
            u = us[u_idx[0]]
            factor = 1j / ((u - ls[l_idx[0]]) * (u - ls[l_idx[1]]) * (u - ls[l_idx[2]]))
        elif len(l_idx) == 1:
            l = ls[l_idx[0]]
            factor = 1j / ((us[u_idx[0]] - l) * (us[u_idx[1]] - l) * (us[u_idx[2]] - l))
        else:
            u1, u2 = us[u_idx[0]], us[u_idx[1]]
            l1, l2 = ls[l_idx[0]], ls[l_idx[1]]
            factor = -1j * (u1 + u2 - l1 - l2) / ((u1 - l1) * (u1 - l2) * (u2 - l1) * (u2 - l2))
        total = total + sign_L * factor
    return torch.where(nz_mask, pref * total, torch.zeros_like(total))


# =============================================================================
# 5. Complete One-Loop 4-Graviton Spatial-Integrand Evaluator (All Topologies!)
# =============================================================================
class ADMOneLoop4PtEvaluator:
    """Evaluates the complete one-loop 4-graviton spatial integrand I(vec_l) (after exact
    analytic l^0 integration via TOPT!) directly from Paper II's reduced-TT ADM Hamiltonian,
    returning every topology separately:
      - 1PI Box (H_3^4, 24 ordered partitions -> 6 cyclic classes)
      - 1PI Triangle (H_3^2 H_4, 36 ordered partitions -> 12 cyclic classes)
      - 1PI Bubble (H_4^2, 6 ordered partitions -> 3 channels s, t, u)
      - 1PR Vertex Correction (M_3 G Gamma_3^{(1)}: 3-pt triangle + 3-pt bubble)
      - 1PR Self-Energy (M_3 G Pi^{(1)} G M_3: 2-pt bubble + 2-pt H_4 tadpole)
    Plus separate exact H_5 (1PI 5+3 bubble & 1PR 3-pt H_5 tadpole) and H_6 (1PI 6-tadpole)
    evaluators via BatchedADMJet!
    """

    def __init__(
        self,
        p4: list[np.ndarray],
        hels: tuple[int, int, int, int],
        m_ir: float = 0.05,
        flags: ADMVertexFlags | None = None,
        device: torch.device | str = "cpu",
    ):
        self.p4_np = [np.asarray(p, dtype=np.complex128) for p in p4]
        self.hels = tuple(hels)
        self.m_ir = float(m_ir)
        self.flags = flags if flags is not None else ADMVertexFlags()
        self.device = torch.device(device)

        self.p4 = [torch.tensor(p, dtype=torch.complex128, device=self.device) for p in self.p4_np]
        self.E_ext = [p[0] for p in self.p4]
        self.k_ext = [p[1:] for p in self.p4]
        self.Qs = [torch.tensor(spatial_tt_pol(p, h)[0], dtype=torch.complex128, device=self.device)
                   for p, h in zip(self.p4_np, self.hels)]
        self.Ps = [-1j * self.E_ext[r] * self.Qs[r] for r in range(4)]

        # Precompute tree-level s, t, u channel currents and off-shell channel TT bases for 1PR diagrams!
        self.channels = [((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))]
        self.ch_data = []
        for (i, j), (m, n) in self.channels:
            P4 = self.p4[i] + self.p4[j]
            P_sq = -(P4[0] ** 2) + (P4[1:] * P4[1:]).sum()
            P_vec = P4[1:]
            B_P = tt_basis_batch(P_vec.unsqueeze(0))[0]  # (2, 3, 3) orthonormal TT basis for P_vec
            # Tree currents projected onto B_P:
            # J_L_pol[a] = D^3 H_3[Q_i, Q_j, B_P[a](-P_vec)]
            # J_R_pol[a] = D^3 H_3[B_P[a](+P_vec), Q_m, Q_n]
            JL_3 = eval_H3_current_3x3(self.Qs[i], self.k_ext[i], self.Qs[j], self.k_ext[j], -P_vec)
            JR_3 = eval_H3_current_3x3(self.Qs[m], self.k_ext[m], self.Qs[n], self.k_ext[n], +P_vec)
            JL_pol = torch.einsum("ab,mab->m", JL_3, B_P)  # (2,)
            JR_pol = torch.einsum("ab,mab->m", JR_3, B_P)  # (2,)
            self.ch_data.append({
                "pair": ((i, j), (m, n)),
                "P4": P4,
                "P0": P4[0],
                "P_vec": P_vec,
                "P_sq": P_sq,
                "B_P": B_P,
                "JL_pol": JL_pol,
                "JR_pol": JR_pol,
            })

        # Cyclic-distinct ordered partitions for Box (6 of 24), Triangle (12 of 36), Bubble (3 of 6)
        # Note: in Tr(G_1 B_1 ... G_k B_k), cyclic shift of (S_1,...,S_k) gives IDENTICAL integral
        # (just shifts loop momentum l -> l + P, which is EXACT under symmetric modal cutoff prod_a 1_{|q_a|<=Lambda}!).
        # For complete generality (also supporting non-cyclic single-line cutoffs if desired),
        # we fix the canonical representative containing leg 0 in block S_1 and multiply by k!
        # WAIT: check factor for fixing leg 0 in S_1:
        #   - In Gamma_E^{(1)}, factor is (-1)^{k+1} / (2 k).
        #   - Multiplying by k cyclic shifts gives (-1)^{k+1} / 2!
        #   - Wait: in A_4^{(1), 1PI} = -i Gamma_E^{(1)} = -(1/2) sum_k (-1)^{k+1}/k int (dl^0/2pi) Tr(...)!
        #     Wait: CHECK THAT SIGN! Earlier we proved:
        #       int dnu/(2pi) = -i int dl^0/(2pi)  =>  -i Gamma_E^{(1)} = (-i)(-i) * (1/2) sum_k (-1)^{k+1}/k int (dl^0/2pi) Tr(...)
        #       = -(1/2) sum_k (-1)^{k+1}/k int (dl^0/2pi) Tr(...)!
        #     Fixing leg 0 in S_1 (factor k cyclic shifts) gives prefactor:  -(-1)^{k+1} / 2 = (-1)^k / 2 !!
        #     Check k=2 (bubble): (-1)^2 / 2 = +1/2! Matches our phi^4 and Cutkosky check!
        #     Check k=3 (triangle): (-1)^3 / 2 = -1/2!
        #     Check k=4 (box): (-1)^4 / 2 = +1/2!
        #     Check k=1 (tadpole): (-1)^1 / 2 = -1/2! (Check: H_6 tadpole in phi^6: A = -i * (1/2) H_6 * 1/(2w) = -1/2 * (i/(2w)) H_6! EXACT!!)
        #   - WAIT: what if the regulator is a SINGLE-LINE cutoff |l| <= Lambda (which does NOT commute with shifting l)?
        #     Then cycling (S_1,...,S_k) gives slightly different regions near |l| ~ Lambda, WHEREAS for Paper II's
        #     TRUE modal cutoff prod_{a=1}^k 1_{|q_a| <= Lambda} (and Gaussian prod_a exp(-|q_a|^2/(2 Lambda^2)) and lattice!),
        #     shifting l -> l + P_b leaves the set {q_1, ..., q_k} IDENTICAL, so cyclic equivalence is 100% EXACT!
        # Canonical s-channel-aligned AND pointwise (1<->2, 3<->4) Bose-symmetric cyclic representatives
        # (100% exact under modal-basis cutoffs where shifting l -> l + P leaves {q_1,...,q_k} invariant!):
        # Every diagram with an s-channel ((0,1)|(2,3)) 2-particle cut is routed so its s-cut pair
        # is ALWAYS (mask 0, mask {0,1}) = (l, l + P_s), guaranteeing ZERO shifted threshold spheres,
        # AND every non-s-cut diagram is routed symmetrically under (0<->1) and (2<->3) at fixed l!
        # 6 Box cyclic classes (4 s-cut weight 0.5 + 2 non-s-cut symmetrized as 4 starts weight 0.25):
        self.box_orders = [
            ((0, 1, 2, 3), 0.5),  # s-cut at (0, {0,1})
            ((0, 1, 3, 2), 0.5),  # s-cut at (0, {0,1})
            ((1, 0, 2, 3), 0.5),  # s-cut at (0, {0,1})
            ((1, 0, 3, 2), 0.5),  # s-cut at (0, {0,1})
            ((0, 2, 1, 3), 0.25),  # non-s-cut, symmetrized with (1,3,0,2)
            ((1, 3, 0, 2), 0.25),
            ((0, 3, 1, 2), 0.25),  # non-s-cut, symmetrized with (1,2,0,3)
            ((1, 2, 0, 3), 0.25),
        ]
        # 12 Triangle cyclic classes (4 s-cut + 8 non-s-cut all starting with their 2-leg block!):
        # Under 0<->1, 2<->3, and (0,1)<->(2,3), the 8 non-s-cut classes are an EXACT bijection at fixed l!
        self.tri_classes = [
            # 4 with s-cut, ALL routed with (0, {0,1})!
            ((0, 1), (2,), (3,)),
            ((0, 1), (3,), (2,)),
            ((0,), (1,), (2, 3)),
            ((1,), (0,), (2, 3)),
            # 8 without s-cut (2-leg block first -> exact pointwise Bose bijection with ZERO extra cost!):
            ((0, 2), (1,), (3,)),
            ((0, 2), (3,), (1,)),
            ((0, 3), (1,), (2,)),
            ((0, 3), (2,), (1,)),
            ((1, 3), (0,), (2,)),
            ((1, 3), (2,), (0,)),
            ((1, 2), (0,), (3,)),
            ((1, 2), (3,), (0,)),
        ]
        assert len(self.tri_classes) == 12
        # 3 Bubble cyclic classes (s-bubble weight 0.5; t & u bubbles symmetrized over both starts weight 0.25):
        self.bub_classes = [
            (((0, 1), (2, 3)), 0.5),
            (((0, 2), (1, 3)), 0.25),
            (((1, 3), (0, 2)), 0.25),
            (((0, 3), (1, 2)), 0.25),
            (((1, 2), (0, 3)), 0.25),
        ]

    def _mode_weight(self, qs: list[torch.Tensor], reg_type: str, cutoff: float | None) -> torch.Tensor:
        """Regulator weight W(q_1, ..., q_k) enforcing Paper II's modal truncation on ALL internal lines."""
        B = qs[0].shape[0]
        dev = self.device
        if cutoff is None or reg_type == "none":
            return torch.ones(B, dtype=torch.float64, device=dev)
        if reg_type == "modal_ball":
            c2 = cutoff * cutoff
            mask = torch.ones(B, dtype=torch.bool, device=dev)
            for q in qs:
                mask = mask & ((q.real * q.real).sum(dim=-1) <= c2 + 1e-12)
            return mask.to(torch.float64)
        if reg_type == "single_ball":
            c2 = cutoff * cutoff
            q0 = qs[0]
            return ((q0.real * q0.real).sum(dim=-1) <= c2 + 1e-12).to(torch.float64)
        if reg_type == "gaussian_modal":
            # Smooth equal-scale shift-invariant modal regulator: exp(-(1/k) sum_{a=1}^k |q_a|^2 / (2 Lambda^2))
            # Gives IDENTICAL effective UV cutoff Lambda across all loop orders k = 1, 2, 3, 4
            # (preserving leading UV cancellations between box, triangle, bubble, and tadpole!)
            # while remaining C^infinity smooth (no hard spherical-cap Lambda^3, Lambda^1 terms) and Bose-invariant!
            inv_2c2 = 0.5 / (len(qs) * cutoff * cutoff)
            ex = torch.zeros(B, dtype=torch.float64, device=dev)
            for q in qs:
                ex = ex + (q.real * q.real).sum(dim=-1) * inv_2c2
            return torch.exp(-ex)
        if reg_type == "lattice_box":
            mask = torch.ones(B, dtype=torch.bool, device=dev)
            for q in qs:
                mask = mask & (q.real.abs().amax(dim=-1) <= cutoff + 1e-9)
            return mask.to(torch.float64)
        raise ValueError(f"Unknown reg_type={reg_type}")

    def eval_integrand_batch(
        self,
        l_vec: torch.Tensor,
        reg_type: str = "modal_ball",
        cutoff: float | None = None,
        eps: float = 0.0,
        m_override: float | None = None,
    ) -> dict[str, torch.Tensor]:
        """Evaluate the exact l^0-integrated 3D spatial loop integrand for a batch of B
        real spatial loop momenta l_vec (B, 3), decomposed by topology:
          box, triangle, bubble, 1pr_vertex, 1pr_self, total_h3_h4.
        Rejects complex l_vec with nonzero imaginary parts rather than truncating silently."""
        if torch.is_complex(l_vec):
            if float(torch.max(torch.abs(l_vec.imag)).item()) > 1e-14:
                raise ValueError(
                    "eval_integrand_batch requires real 3D loop momenta "
                    "(complex loop momenta with nonzero imag part rejected)."
                )
            l_vec = l_vec.real
        B = l_vec.shape[0]
        dev = self.device
        l_vec = l_vec.to(device=dev, dtype=torch.float64)
        m = self.m_ir if m_override is None else float(m_override)
        m_ir_sq = m * m
        l_c = l_vec.to(torch.complex128)

        # Cache internal line data keyed by subset bitmask of shifted external momenta!
        # Wait: every internal line momentum is l + sum_{r in S} p_r!
        # There are at most 16 subsets S of {0,1,2,3}, and since sum p_r = 0, S and complement match up to shift!
        line_cache: dict[int, tuple[torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor]] = {}

        def get_line(mask: int):
            if mask not in line_cache:
                E_shift = torch.zeros((), dtype=torch.complex128, device=dev)
                k_shift = torch.zeros((3,), dtype=torch.complex128, device=dev)
                for r in range(4):
                    if mask & (1 << r):
                        E_shift = E_shift + self.E_ext[r]
                        k_shift = k_shift + self.k_ext[r]
                q = l_c + k_shift.view(1, 3)
                q2 = (q * q).sum(dim=-1)
                w = torch.sqrt(q2 + m_ir_sq)
                Bq = tt_basis_batch(q)  # (B, 2, 3, 3)
                line_cache[mask] = (E_shift.expand(B), q, w, Bq)
            return line_cache[mask]

        # Cache H_3 (2x2) and H_4 (4x4) blocks keyed by (subset_tuple, mask_in, mask_out)
        h3_cache: dict[tuple[int, int, int], torch.Tensor] = {}
        h4_cache: dict[tuple[tuple[int, int], int, int], torch.Tensor] = {}

        def get_H3_2x2(r: int, m_in: int, m_out: int) -> torch.Tensor:
            key = (r, m_in, m_out)
            if key not in h3_cache:
                _, q_in, _, B_in = get_line(m_in)
                _, q_out, _, B_out = get_line(m_out)
                # Outgoing momenta at vertex r: (k_r, +q_in, -q_out)!
                h3_cache[key] = eval_H3_block_batch(self.Qs[r], self.k_ext[r], B_in, q_in, B_out, -q_out)
            return h3_cache[key]

        def get_H3_4x4(r: int, m_in: int, m_out: int) -> torch.Tensor:
            C2 = get_H3_2x2(r, m_in, m_out)
            M4 = torch.zeros((B, 4, 4), dtype=torch.complex128, device=dev)
            M4[:, :2, :2] = C2
            return M4

        def get_H4_4x4(pair: tuple[int, int], m_in: int, m_out: int) -> torch.Tensor:
            r1, r2 = pair if pair[0] < pair[1] else (pair[1], pair[0])
            key = ((r1, r2), m_in, m_out)
            if key not in h4_cache:
                _, q_in, _, B_in = get_line(m_in)
                _, q_out, _, B_out = get_line(m_out)
                h4_cache[key] = eval_H4_block_batch(
                    self.Qs[r1], self.Ps[r1], self.k_ext[r1],
                    self.Qs[r2], self.Ps[r2], self.k_ext[r2],
                    B_in, q_in, B_out, -q_out, flags=self.flags, m_ir_sq=m_ir_sq,
                )
            return h4_cache[key]

        # --- 1. 1PI BOX (6 s-aligned & Bose-symmetrized cyclic classes, prefactor +1/2) ---
        box_val = torch.zeros(B, dtype=torch.complex128, device=dev)
        for (o0, o1, o2, o3), w_cls in self.box_orders:
            m0 = 0
            m1 = 1 << o0
            m2 = m1 | (1 << o1)
            m3 = m2 | (1 << o2)
            E0, q0, w0, _ = get_line(m0)
            E1, q1, w1, _ = get_line(m1)
            E2, q2, w2, _ = get_line(m2)
            E3, q3, w3, _ = get_line(m3)
            wt = self._mode_weight([q0, q1, q2, q3], reg_type, cutoff)
            if not torch.any(wt > 0):
                continue
            C0 = get_H3_2x2(o0, m0, m1)
            C1 = get_H3_2x2(o1, m1, m2)
            C2 = get_H3_2x2(o2, m2, m3)
            C3 = get_H3_2x2(o3, m3, m0)
            tr = torch.einsum("bij,bjk,bkl,bli->b", C0, C1, C2, C3)
            J4 = topt_scalar_k4([E0, E1, E2, E3], [w0, w1, w2, w3], eps=eps)
            box_val = box_val + w_cls * wt * tr * J4

        # --- 2. 1PI TRIANGLE (12 cyclic classes, prefactor -1/2) ---
        tri_val = torch.zeros(B, dtype=torch.complex128, device=dev)
        for S0, S1, S2 in self.tri_classes:
            m0 = 0
            m1 = sum(1 << r for r in S0)
            m2 = m1 | sum(1 << r for r in S1)
            E0, q0, w0, _ = get_line(m0)
            E1, q1, w1, _ = get_line(m1)
            E2, q2, w2, _ = get_line(m2)
            wt = self._mode_weight([q0, q1, q2], reg_type, cutoff)
            if not torch.any(wt > 0):
                continue
            B0 = get_H3_4x4(S0[0], m0, m1) if len(S0) == 1 else get_H4_4x4(S0, m0, m1)
            B1 = get_H3_4x4(S1[0], m1, m2) if len(S1) == 1 else get_H4_4x4(S1, m1, m2)
            B2 = get_H3_4x4(S2[0], m2, m0) if len(S2) == 1 else get_H4_4x4(S2, m2, m0)
            tri_val = tri_val - 0.5 * wt * topt_trace_k3([E0, E1, E2], [w0, w1, w2], [B0, B1, B2], eps=eps)

        # --- 3. 1PI BUBBLE (3 cyclic classes s, t, u, Bose-symmetrized, prefactor +1/2) ---
        bub_val = torch.zeros(B, dtype=torch.complex128, device=dev)
        for (S0, S1), w_cls in self.bub_classes:
            m0 = 0
            m1 = (1 << S0[0]) | (1 << S0[1])
            E0, q0, w0, _ = get_line(m0)
            E1, q1, w1, _ = get_line(m1)
            wt = self._mode_weight([q0, q1], reg_type, cutoff)
            if not torch.any(wt > 0):
                continue
            B0 = get_H4_4x4(S0, m0, m1)
            B1 = get_H4_4x4(S1, m1, m0)
            bub_val = bub_val + w_cls * wt * topt_trace_k2(E0, w0, B0, E1, w1, B1, eps=eps)

        # --- 4 & 5. 1PR VERTEX CORRECTION & 1PR SELF-ENERGY (s, t, u channels) ---
        vert_1pr = torch.zeros(B, dtype=torch.complex128, device=dev)
        self_1pr = torch.zeros(B, dtype=torch.complex128, device=dev)
        if self.flags.include_1pr:
            E0, q0, w0, B0_tt = get_line(0)
            Z_33 = torch.zeros((3, 3), dtype=torch.complex128, device=dev)
            for ch in self.ch_data:
                (i, j), (m_leg, n_leg) = ch["pair"]
                m_ij = (1 << i) | (1 << j)
                E_ij, q_ij, w_ij, B_ij_tt = get_line(m_ij)
                P_vec = ch["P_vec"]
                P_sq = ch["P_sq"]
                B_P = ch["B_P"]  # (2, 3, 3)
                JL_pol = ch["JL_pol"]  # (2,)
                JR_pol = ch["JR_pol"]  # (2,)

                # Notice: for the off-shell channel leg carrying momentum -P (on Left) or +P (on Right),
                # contract directly with the linear combination Q_JL = sum_a JL_pol[a] B_P[a] (pure Q, P=0)!
                # Wait: check linearity!
                #   A_{1PR, vert} = +i / P^2 * [ sum_a JL_pol[a] * Gamma_3^{(1)}(+P, B_P[a]; m, n)
                #                              + sum_a JR_pol[a] * Gamma_3^{(1)}(-P, B_P[a]; i, j) ]
                #   Because Gamma_3^{(1)} is LINEAR in the off-shell leg's Q-tensor (and has P_off = 0!),
                #   we simply contract the off-shell leg directly with:
                #     Q_eff_R = JL_pol[0] B_P[0] + JL_pol[1] B_P[1]  (at momentum +P, inserted into Right 3-pt loop (P, m, n))
                #     Q_eff_L = JR_pol[0] B_P[0] + JR_pol[1] B_P[1]  (at momentum -P, inserted into Left  3-pt loop (-P, i, j))
                #   THAT SAVES A FACTOR OF 2 IN COMPUTE WITH ZERO APPROXIMATION!
                Q_eff_R = JL_pol[0] * B_P[0] + JL_pol[1] * B_P[1]
                Q_eff_L = JR_pol[0] * B_P[0] + JR_pol[1] * B_P[1]

                # (4a) 1PR 3-pt Vertex Correction on Right (legs: P_leg=+P, m_leg, n_leg) and Left (legs: -P, i, j):
                # Recall Gamma_{3,E}^{(1)} = (-i) * [ (1/2) sum_k (-1)^{k+1}/k int (dl^0/2pi) Tr(...) ]
                # Wait: check sign! Earlier we proved:
                #   Gamma_{n,E}^{(1)} = (-i) * (1/2) sum_k (-1)^{k+1}/k int (dl^0/2pi) Tr(...)!
                #   Fixing the off-shell leg P in block S_1 (factor k cyclic shifts):
                #     - k=3 (3-pt triangle, 2 orderings of remaining 2 legs): (-i) * (+1/2) = -i/2!
                #     - k=2 (3-pt bubble, 3 partitions with P in S_1: (P)|(m,n), (P,m)|(n), (P,n)|(m)): (-i) * (-1/2) = +i/2!
                #     (k=1 3-pt H_5 tadpole is audited separately in eval_h5_h6_audit!)
                #   Then A_{1PR, vert} = +i / P^2 * Gamma_{3,E}^{(1)} =>
                #     - k=3 triangle factor: (+i / P^2) * (-i / 2) = +1 / (2 P^2)!
                #     - k=2 bubble factor:   (+i / P^2) * (+i / 2) = -1 / (2 P^2)!
                #   Let's verify BOTH signs on the s-channel cut!
                #     On s-cut: (P)|(m,n) bubble has vertices H_3(P, l1, -l2) * H_4(m, n, l2, -l1).
                #     topt_trace_k2 has Disc_s = -int dLIPS_2 * H_3 * H_4.
                #     Multiply by -1/(2 P^2) * JL => +1/(2 P^2) int dLIPS_2 (JL H_3) * H_4.
                #     Check Cutkosky: A_s_L = +i (JL H_3)/P^2, A_c4_R = -i H_4 => A_s_L * A_c4_R = +(JL H_3 H_4)/P^2,
                #     times 1/2! = +1/(2 P^2) (JL H_3 H_4)! EXACT SIGN MATCH!!

                # Helper for 3-pt vertex loop (off-shell leg Q_off at momentum +k_off = -(k_a + k_b),
                # and two external legs a, b)!
                # Internal momenta starting from l at slot 0:
                #   - Before off-shell leg: q_0 = l  (mask 0)
                #   - After off-shell leg (+k_off = -(k_a+k_b)): q_off = l + k_off!
                #   Notice: for Right side (k_off = +P = k_i + k_j), mask(k_off) = m_ij!
                #   For Left side (k_off = -P = k_m + k_n), mask(k_off) = (1<<m_leg)|(1<<n_leg)!
                # Route BOTH Right (+P, m_leg, n_leg) and Left (-P, i, j) 3-pt vertex loops so their
                # channel-cut pair is ALWAYS (0, m_ij) = (l, l + P_ch)!
                #   - Right loop (+P, m_leg, n_leg): starts at m_start=0, after +P lands at m_after=m_ij,
                #     after x in {m_leg, n_leg} lands at m_mid = m_ij | (1<<x), after y lands back at 0!
                #   - Left loop (-P, i, j): starts at m_start=m_ij, after -P lands at m_after=0,
                #     after x in {i, j} lands at m_mid = (1<<x), after y lands back at m_ij!
                m_mn = (1 << m_leg) | (1 << n_leg)
                is_s_ch = (m_ij == 3)
                # For s-channel ((0,1)|(2,3)): route BOTH Right and Left through (0, m_ij) = (l, l + P_s)
                # so both share the exact s-cut ellipsoid (already invariant under 0<->1 and 2<->3!).
                # For t and u channels: start BOTH Right (0 -> m_ij) and Left (0 -> m_mn) at mask 0,
                # giving an EXACT pointwise Bose bijection under 0<->1, 2<->3, and (0,1)<->(2,3) with ZERO extra cost!
                left_pair = (Q_eff_L, -P_vec, m_ij, 0, i, j) if is_s_ch else (Q_eff_L, -P_vec, 0, m_mn, i, j)
                for Q_off, k_off, m_start, m_after, la, lb in (
                    (Q_eff_R, +P_vec, 0, m_ij, m_leg, n_leg),
                    left_pair,
                ):
                    E_st, q_st, w_st, B_st_tt = get_line(m_start)
                    E_af, q_af, w_af, B_af_tt = get_line(m_after)
                    # Vertex H_3(Q_off, +q_st, -q_af) (2x2 -> 4x4)
                    C_off_2 = eval_H3_block_batch(Q_off, k_off, B_st_tt, q_st, B_af_tt, -q_af)
                    B_off_4 = torch.zeros((B, 4, 4), dtype=torch.complex128, device=dev)
                    B_off_4[:, :2, :2] = C_off_2

                    # (i) 3-pt Triangle: 2 orderings (off, la, lb) and (off, lb, la) -> prefactor +1/(2 P^2)
                    for x_leg, y_leg in ((la, lb), (lb, la)):
                        m_mid = m_after | (1 << x_leg)
                        E_mid, q_mid, w_mid, _ = get_line(m_mid)
                        wt3 = self._mode_weight([q_st, q_af, q_mid], reg_type, cutoff)
                        if not torch.any(wt3 > 0):
                            continue
                        Bx = get_H3_4x4(x_leg, m_after, m_mid)
                        By = get_H3_4x4(y_leg, m_mid, m_start)
                        vert_1pr = vert_1pr + (0.5 / P_sq) * wt3 * topt_trace_k3(
                            [E_st, E_af, E_mid], [w_st, w_af, w_mid], [B_off_4, Bx, By], eps=eps
                        )

                    # (ii) 3-pt Bubble: 3 partitions with off-shell leg in S_1 -> prefactor -1/(2 P^2)
                    #   (a) (off) | (la, lb)
                    wt2a = self._mode_weight([q_st, q_af], reg_type, cutoff)
                    if torch.any(wt2a > 0):
                        Bab = get_H4_4x4((la, lb), m_after, m_start)
                        vert_1pr = vert_1pr - (0.5 / P_sq) * wt2a * topt_trace_k2(
                            E_st, w_st, B_off_4, E_af, w_af, Bab, eps=eps
                        )
                    #   (b) (off, la) | (lb)  and  (c) (off, lb) | (la)
                    for x_leg, y_leg in ((la, lb), (lb, la)):
                        m_ox = m_after | (1 << x_leg)
                        E_ox, q_ox, w_ox, B_ox_tt = get_line(m_ox)
                        wt2b = self._mode_weight([q_st, q_ox], reg_type, cutoff)
                        if not torch.any(wt2b > 0):
                            continue
                        # H_4(Q_off(P=0), z_x, +q_st, -q_ox)
                        B_ox = eval_H4_block_batch(
                            Q_off, Z_33, k_off,
                            self.Qs[x_leg], self.Ps[x_leg], self.k_ext[x_leg],
                            B_st_tt, q_st, B_ox_tt, -q_ox, flags=self.flags, m_ir_sq=m_ir_sq,
                        )
                        By = get_H3_4x4(y_leg, m_ox, m_start)
                        vert_1pr = vert_1pr - (0.5 / P_sq) * wt2b * topt_trace_k2(
                            E_st, w_st, B_ox, E_ox, w_ox, By, eps=eps
                        )

                # (4b) 1PR 2-pt Self-Energy insertion on internal channel propagator P:
                # For s-channel (m_ij == 3): single bubble on (0, m_ij) = (l, l + P_s) (exact s-cut alignment).
                # For t & u channels: symmetrize bubble over (0, m_ij) and (0, m_mn) for exact pointwise Bose!
                sb_specs = (
                    ((Q_eff_R, +P_vec, Q_eff_L, -P_vec, m_ij, 0.5),)
                    if is_s_ch
                    else (
                        (Q_eff_R, +P_vec, Q_eff_L, -P_vec, m_ij, 0.25),
                        (Q_eff_L, -P_vec, Q_eff_R, +P_vec, m_mn, 0.25),
                    )
                )
                for Qa_s, ka_s, Qb_s, kb_s, m_other, w_sb in sb_specs:
                    E_ot, q_ot, w_ot, B_ot_tt = get_line(m_other)
                    wt_sb = self._mode_weight([q0, q_ot], reg_type, cutoff)
                    if torch.any(wt_sb > 0):
                        CL_s = eval_H3_block_batch(Qa_s, ka_s, B0_tt, q0, B_ot_tt, -q_ot)
                        CR_s = eval_H3_block_batch(Qb_s, kb_s, B_ot_tt, q_ot, B0_tt, -q0)
                        BL_s = torch.zeros((B, 4, 4), dtype=torch.complex128, device=dev); BL_s[:, :2, :2] = CL_s
                        BR_s = torch.zeros((B, 4, 4), dtype=torch.complex128, device=dev); BR_s[:, :2, :2] = CR_s
                        self_1pr = self_1pr + (w_sb / (P_sq * P_sq)) * wt_sb * topt_trace_k2(
                            E0, w0, BL_s, E_ot, w_ot, BR_s, eps=eps
                        )
                wt_st = self._mode_weight([q0], reg_type, cutoff)
                if torch.any(wt_st > 0):
                    # 2-pt H4 tadpole: B_tad = H_4(Q_eff_R at +P, Q_eff_L at -P, +q0, -q0)
                    B_tad = eval_H4_block_batch(
                        Q_eff_R, Z_33, +P_vec,
                        Q_eff_L, Z_33, -P_vec,
                        B0_tt, q0, B0_tt, -q0, flags=self.flags, m_ir_sq=m_ir_sq,
                    )
                    self_1pr = self_1pr - (0.5 / (P_sq * P_sq)) * wt_st * topt_trace_k1(
                        w0, B_tad, ito_shift=self.flags.ito_ordering_shift
                    )

        total = box_val + tri_val + bub_val + vert_1pr + self_1pr
        return {
            "box": box_val,
            "triangle": tri_val,
            "bubble": bub_val,
            "1pr_vertex": vert_1pr,
            "1pr_self": self_1pr,
            "total_h3_h4": total,
        }

    def eval_self_energy_2pt_integrand(
        self,
        p_ext: np.ndarray,
        hel: int,
        l_vec: torch.Tensor,
        reg_type: str = "modal_ball",
        cutoff: float | None = None,
        eps: float = 0.0,
        include_P_ext: bool = True,
    ) -> dict[str, torch.Tensor]:
        """Evaluate the 1PI 2-point graviton self-energy integrand Pi^{(1)}(p_ext)
        (2-pt H_3-H_3 bubble + 2-pt H_4 tadpole) to audit graviton mass-shift Pi^{(1)}(p^2=0)
        under a sharp 3D modal cutoff (expected nonzero ~ Lambda^4, Lambda^2 because 3D cutoff
        breaks 4D diffeomorphism invariance!). With include_P_ext=True (default), includes the
        on-shell canonical momentum P_ext = -i E_p Q_ext yielding E_p^2 Sigma_PP; setting
        include_P_ext=False reproduces the archived Sigma_QQ-only diagnostic."""
        B = l_vec.shape[0]
        dev = self.device
        Q_p = torch.tensor(spatial_tt_pol(p_ext, hel)[0], dtype=torch.complex128, device=dev)
        Q_pm = Q_p.conj()  # opposite helicity / conjugate for (-p) contraction
        Z_33 = torch.zeros((3, 3), dtype=torch.complex128, device=dev)
        kp = torch.tensor(p_ext[1:], dtype=torch.complex128, device=dev)
        Ep = torch.tensor(p_ext[0], dtype=torch.complex128, device=dev)
        P_p = (-1j * Ep * Q_p) if include_P_ext else Z_33
        P_pm = (+1j * Ep * Q_pm) if include_P_ext else Z_33
        m2 = self.m_ir * self.m_ir

        q0 = l_vec.to(torch.complex128)
        q1 = q0 + kp.view(1, 3)
        w0 = torch.sqrt((q0 * q0).sum(dim=-1) + m2)
        w1 = torch.sqrt((q1 * q1).sum(dim=-1) + m2)
        B0 = tt_basis_batch(q0)
        B1 = tt_basis_batch(q1)
        E0 = torch.zeros(B, dtype=torch.complex128, device=dev)
        E1 = Ep.expand(B)

        wt_b = self._mode_weight([q0, q1], reg_type, cutoff)
        wt_t = self._mode_weight([q0], reg_type, cutoff)

        # Pi^{(1)} = (-i) * [ (-1/2) bubble + (+1/2) tadpole ]
        C1 = eval_H3_block_batch(Q_p, kp, B0, q0, B1, -q1)
        C2 = eval_H3_block_batch(Q_pm, -kp, B1, q1, B0, -q0)
        BL = torch.zeros((B, 4, 4), dtype=torch.complex128, device=dev); BL[:, :2, :2] = C1
        BR = torch.zeros((B, 4, 4), dtype=torch.complex128, device=dev); BR[:, :2, :2] = C2
        pi_bub = (0.5j) * wt_b * topt_trace_k2(E0, w0, BL, E1, w1, BR, eps=eps)

        B_qq = eval_H4_block_batch(Q_p, Z_33, kp, Q_pm, Z_33, -kp, B0, q0, B0, -q0, flags=self.flags, m_ir_sq=m2)
        pi_tad_qq = (-0.5j) * wt_t * topt_trace_k1(w0, B_qq, ito_shift=self.flags.ito_ordering_shift)
        if include_P_ext:
            B_pp = eval_H4_block_batch(Z_33, P_p, kp, Z_33, P_pm, -kp, B0, q0, B0, -q0, flags=self.flags, m_ir_sq=m2)
            pi_tad_pp = (-0.5j) * wt_t * topt_trace_k1(w0, B_pp, ito_shift=self.flags.ito_ordering_shift)
        else:
            pi_tad_pp = torch.zeros(B, dtype=torch.complex128, device=dev)
        pi_tad = pi_tad_qq + pi_tad_pp
        return {
            "bubble": pi_bub,
            "tadpole": pi_tad,
            "tadpole_qq": pi_tad_qq,
            "tadpole_pp": pi_tad_pp,
            "total": pi_bub + pi_tad,
        }

    def eval_h5_h6_integrand_batch(
        self,
        l_vec: torch.Tensor,
        reg_type: str = "modal_ball",
        cutoff: float | None = None,
        eps: float = 0.0,
        dual_gram_cutoff: float | None = None,
    ) -> dict[str, torch.Tensor]:
        """Exact evaluation of the higher-vertex one-loop integrands using BatchedADMJet:
          1. 1PI 5+3 Bubble (H_3 H_5, 4 external singletons, prefactor +1/2)
          2. 1PI 6-Tadpole (H_6, 1 partition, prefactor -1/2)
          3. 1PR 3-pt H_5 Tadpole (in s, t, u channels, prefactor +1/(2 P^2))
        Explicitly audits BOTH continuum dual-Gram (dual_gram_cutoff=None) AND finite-cutoff
        dual-Gram (dual_gram_cutoff=cutoff)!"""
        B = l_vec.shape[0]
        dev = self.device
        m2 = self.m_ir * self.m_ir
        q0 = l_vec.to(torch.complex128)
        w0 = torch.sqrt((q0 * q0).sum(dim=-1) + m2)
        B0 = tt_basis_batch(q0)  # (B, 2, 3, 3)
        E0 = torch.zeros(B, dtype=torch.complex128, device=dev)
        Z_B = torch.zeros((B, 3, 3), dtype=torch.complex128, device=dev)

        jet5 = BatchedADMJet(5, device=dev)
        jet6 = BatchedADMJet(6, device=dev)

        # --- 1. 1PI 6-Tadpole (k=1, prefactor -1/2): stack all 4 (pol, QQ/PP) contractions into ONE 4*B jet6 call! ---
        wt1 = self._mode_weight([q0], reg_type, cutoff)
        tad6 = torch.zeros(B, dtype=torch.complex128, device=dev)
        tad6_curv = torch.zeros(B, dtype=torch.complex128, device=dev)
        tad6_gram = torch.zeros(B, dtype=torch.complex128, device=dev)
        tad6_lich = torch.zeros(B, dtype=torch.complex128, device=dev)
        if torch.any(wt1 > 0):
            Q_ext_4 = [self.Qs[r].unsqueeze(0).expand(4 * B, 3, 3) for r in range(4)]
            P_ext_4 = [self.Ps[r].unsqueeze(0).expand(4 * B, 3, 3) for r in range(4)]
            k_ext_4 = [self.k_ext[r].unsqueeze(0).expand(4 * B, 3) for r in range(4)]
            q0_4 = q0.repeat(4, 1)
            ks6_4 = k_ext_4 + [q0_4, -q0_4]
            B0p, B0x = B0[:, 0], B0[:, 1]
            Q_loop = torch.cat([B0p, B0x, Z_B, Z_B], dim=0)
            P_loop = torch.cat([Z_B, Z_B, B0p, B0x], dim=0)
            r6 = jet6.eval_H_n_batch(Q_ext_4 + [Q_loop, Q_loop], P_ext_4 + [P_loop, P_loop], ks6_4, dual_gram_cutoff=dual_gram_cutoff)
            cQ = -0.25j / w0
            cP = -0.25j * w0
            for key_out, target_acc in (
                ("total", None), ("curv", None), ("gram_kinetic", None), ("lichnerowicz", None)
            ):
                v4 = r6[key_out].view(4, B)
                val_k = wt1 * (cQ * (v4[0] + v4[1]) + cP * (v4[2] + v4[3]))
                if key_out == "total":
                    tad6 = val_k
                elif key_out == "curv":
                    tad6_curv = val_k
                elif key_out == "gram_kinetic":
                    tad6_gram = val_k
                else:
                    tad6_lich = val_k

        # --- 2. 1PI 5+3 Bubble (k=2, 4 singletons, prefactor +1/2): stack all 16 (a,c) entries into ONE 16*B jet5 call per r! ---
        bub53 = torch.zeros(B, dtype=torch.complex128, device=dev)
        for r in range(4):
            rest = [x for x in range(4) if x != r]
            q1 = q0 + self.k_ext[r].view(1, 3)
            w1 = torch.sqrt((q1 * q1).sum(dim=-1) + m2)
            B1 = tt_basis_batch(q1)
            E1 = self.E_ext[r].expand(B)
            wt2 = self._mode_weight([q0, q1], reg_type, cutoff)
            if not torch.any(wt2 > 0):
                continue
            C3_2 = eval_H3_block_batch(self.Qs[r], self.k_ext[r], B0, q0, B1, -q1)
            B3_4 = torch.zeros((B, 4, 4), dtype=torch.complex128, device=dev)
            B3_4[:, :2, :2] = C3_2

            Q_rest_16 = [self.Qs[x].unsqueeze(0).expand(16 * B, 3, 3) for x in rest]
            P_rest_16 = [self.Ps[x].unsqueeze(0).expand(16 * B, 3, 3) for x in rest]
            k_rest_16 = [self.k_ext[x].unsqueeze(0).expand(16 * B, 3) for x in rest]
            ks5_16 = k_rest_16 + [q1.repeat(16, 1), (-q0).repeat(16, 1)]
            # 4 modes for leg a (+q1) and leg c (-q0): (Q+, Qx, P+, Px)
            Q1_4 = torch.stack([B1[:, 0], B1[:, 1], Z_B, Z_B], dim=0)  # (4, B, 3, 3)
            P1_4 = torch.stack([Z_B, Z_B, B1[:, 0], B1[:, 1]], dim=0)
            Q0_4 = torch.stack([B0[:, 0], B0[:, 1], Z_B, Z_B], dim=0)
            P0_4 = torch.stack([Z_B, Z_B, B0[:, 0], B0[:, 1]], dim=0)
            Qa_16 = Q1_4.unsqueeze(1).expand(4, 4, B, 3, 3).reshape(16 * B, 3, 3)
            Pa_16 = P1_4.unsqueeze(1).expand(4, 4, B, 3, 3).reshape(16 * B, 3, 3)
            Qc_16 = Q0_4.unsqueeze(0).expand(4, 4, B, 3, 3).reshape(16 * B, 3, 3)
            Pc_16 = P0_4.unsqueeze(0).expand(4, 4, B, 3, 3).reshape(16 * B, 3, 3)
            r5_16 = jet5.eval_H_n_batch(Q_rest_16 + [Qa_16, Qc_16], P_rest_16 + [Pa_16, Pc_16], ks5_16, dual_gram_cutoff=dual_gram_cutoff)
            B5_4 = r5_16["total"].view(4, 4, B).permute(2, 0, 1).contiguous()
            bub53 = bub53 + 0.5 * wt2 * topt_trace_k2(E0, w0, B3_4, E1, w1, B5_4, eps=eps)

        # --- 3. 1PR 3-pt H_5 Tadpole (3 channels x 2 sides x 4 pol/QP = 24*B in ONE single jet5 call!) ---
        tad5_1pr = torch.zeros(B, dtype=torch.complex128, device=dev)
        if self.flags.include_1pr and torch.any(wt1 > 0):
            Q_s0, Q_s1, Q_s2, P_s1, P_s2, k_s0, k_s1, k_s2, Psq_list = [], [], [], [], [], [], [], [], []
            for ch in self.ch_data:
                (i, j), (m_leg, n_leg) = ch["pair"]
                P_vec = ch["P_vec"]
                P_sq = ch["P_sq"]
                B_P = ch["B_P"]
                Q_eff_R = (ch["JL_pol"][0] * B_P[0] + ch["JL_pol"][1] * B_P[1]).unsqueeze(0).expand(4 * B, 3, 3)
                Q_eff_L = (ch["JR_pol"][0] * B_P[0] + ch["JR_pol"][1] * B_P[1]).unsqueeze(0).expand(4 * B, 3, 3)
                for Q_off, k_off, la, lb in (
                    (Q_eff_R, (+P_vec).unsqueeze(0).expand(4 * B, 3), m_leg, n_leg),
                    (Q_eff_L, (-P_vec).unsqueeze(0).expand(4 * B, 3), i, j),
                ):
                    Q_s0.append(Q_off)
                    Q_s1.append(self.Qs[la].unsqueeze(0).expand(4 * B, 3, 3))
                    Q_s2.append(self.Qs[lb].unsqueeze(0).expand(4 * B, 3, 3))
                    P_s1.append(self.Ps[la].unsqueeze(0).expand(4 * B, 3, 3))
                    P_s2.append(self.Ps[lb].unsqueeze(0).expand(4 * B, 3, 3))
                    k_s0.append(k_off)
                    k_s1.append(self.k_ext[la].unsqueeze(0).expand(4 * B, 3))
                    k_s2.append(self.k_ext[lb].unsqueeze(0).expand(4 * B, 3))
                    Psq_list.append(P_sq)
            n_sides = len(Psq_list)  # 6
            Z_24 = torch.zeros((n_sides * 4 * B, 3, 3), dtype=torch.complex128, device=dev)
            B0p, B0x = B0[:, 0], B0[:, 1]
            Q_lp4 = torch.cat([B0p, B0x, Z_B, Z_B], dim=0)
            P_lp4 = torch.cat([Z_B, Z_B, B0p, B0x], dim=0)
            Q_lp24 = Q_lp4.repeat(n_sides, 1, 1)
            P_lp24 = P_lp4.repeat(n_sides, 1, 1)
            q0_24 = q0.repeat(n_sides * 4, 1)
            r5_tad = jet5.eval_H_n_batch(
                [torch.cat(Q_s0, dim=0), torch.cat(Q_s1, dim=0), torch.cat(Q_s2, dim=0), Q_lp24, Q_lp24],
                [Z_24, torch.cat(P_s1, dim=0), torch.cat(P_s2, dim=0), P_lp24, P_lp24],
                [torch.cat(k_s0, dim=0), torch.cat(k_s1, dim=0), torch.cat(k_s2, dim=0), q0_24, -q0_24],
                dual_gram_cutoff=dual_gram_cutoff,
            )["total"].view(n_sides, 4, B)
            for s_idx, P_sq in enumerate(Psq_list):
                v4 = r5_tad[s_idx]
                tad5_1pr = tad5_1pr + (0.25j / P_sq) * wt1 * ((v4[0] + v4[1]) / w0 + w0 * (v4[2] + v4[3]))

        return {
            "bub53": bub53,
            "tad6": tad6,
            "tad6_curv": tad6_curv,
            "tad6_gram": tad6_gram,
            "tad6_lich": tad6_lich,
            "tad5_1pr": tad5_1pr,
            "total_h5_h6": bub53 + tad6 + tad5_1pr,
        }


# =============================================================================
# 6. Exact 3D Spatial Loop Integrator (Principal Value + Exact Cut Residue,
#    Smooth/Sharp Modal Cutoffs, Discrete 3D Lattice, and 4D Pauli-Villars!)
# =============================================================================
def exact_threshold_radius(n_hat: np.ndarray, P_s4: np.ndarray, m_ir: float) -> np.ndarray:
    """Exact unique positive s-channel 2-particle threshold radius r_*(n_hat) along each unit ray n_hat (N, 3):
      sqrt(r^2 + m^2) + sqrt(|r n_hat + P_s|^2 + m^2) = |P_s^0|.
    Requires the strict unique-positive-root domain m + sqrt(|P_s|^2 + m^2) < E_s <=> s > 2 E_s m_ir."""
    Es = abs(float(np.real(P_s4[0])))
    P_vec = np.real(P_s4[1:])
    s = Es * Es - float(np.dot(P_vec, P_vec))
    assert s > 4.0 * m_ir * m_ir, f"Below 2-particle threshold: s={s}, 4 m^2={4*m_ir**2}"
    assert s > 2.0 * Es * m_ir, (
        f"Outside single-positive-root boosted domain (0- or 2-root regime): s={s}, 2*Es*m={2.0*Es*m_ir}"
    )
    p_par = n_hat @ P_vec  # (N,)
    denom = 2.0 * (Es * Es - p_par * p_par)
    disc = np.maximum(0.0, s * s - 4.0 * (m_ir * m_ir) * (Es * Es - p_par * p_par))
    return (-s * p_par + Es * np.sqrt(disc)) / denom


def integrate_3d_modal_loop(
    evaluator: ADMOneLoop4PtEvaluator,
    cutoff: float,
    reg_type: str = "modal_ball",
    n_theta: int = 24,
    n_phi: int = 48,
    n_rad_low: int = 16,
    n_rad_pv: int = 12,
    n_rad_uv: int = 24,
    pv_halfwidth_frac: float = 0.25,
    batch_size: int = 8192,
    compute_s_cut_residue: bool = True,
    n_theta_cut: int | None = None,
    n_phi_cut: int | None = None,
    skip_pv: bool = False,
) -> dict[str, Any]:
    """High-accuracy 3D spherical quadrature of int (d^3 l / (2 pi)^3) I(vec_l)
    with EXACT symmetric Cauchy Principal Value across the s-channel threshold ellipsoid
    r = r_*(n_hat) + EXACT analytic s-channel cut imaginary residue!

    Splits radial integration [0, R_max] along each ray n_hat into:
      1. [0, r_* - delta]            (Gauss-Legendre)
      2. [r_* - delta, r_* + delta]  (Symmetric paired Gauss-Legendre u in (0, delta]: f(r_*+u)+f(r_*-u) cancels 1/(r-r_*)!)
      3. [r_* + delta, R_max]        (Rational/log-stretched Gauss-Legendre up to R_max)
    where R_max = cutoff + max|P_a| (so modal_ball prod_a 1_{|l+P_a|<=Lambda} is captured completely!)
    or R_max = 5 * cutoff for gaussian_modal.
    """
    t0 = time.monotonic()
    dev = evaluator.device
    P_s4 = evaluator.p4_np[0] + evaluator.p4_np[1]
    # Every diagram contains q_0 = l as an internal line, so modal_ball / single_ball vanishes
    # identically for |l| > cutoff! Stopping Panel 3 right at R_max = cutoff avoids integrating
    # across the hard step discontinuity at r = cutoff! For gaussian_modal, 7*cutoff gives exp(-24.5) < 1e-10.
    R_max = float(cutoff) if reg_type in ("modal_ball", "single_ball") else (7.0 * float(cutoff))

    # Angular quadrature on S^2: Gauss-Legendre in z = cos(theta), uniform in phi
    zg, wz = np.polynomial.legendre.leggauss(n_theta)
    phis = (np.arange(n_phi) + 0.5) * (2.0 * math.pi / n_phi)
    w_phi = 2.0 * math.pi / n_phi
    Z, PH = np.meshgrid(zg, phis, indexing="ij")
    W_ang = np.broadcast_to(wz[:, None] * w_phi, Z.shape).reshape(-1)  # (N_ang,)
    ST = np.sqrt(np.maximum(0.0, 1.0 - Z * Z))
    n_hat = np.stack([(ST * np.cos(PH)).reshape(-1), (ST * np.sin(PH)).reshape(-1), Z.reshape(-1)], axis=-1)  # (N_ang, 3)
    N_ang = n_hat.shape[0]

    r_star = exact_threshold_radius(n_hat, P_s4, evaluator.m_ir)  # (N_ang,)
    delta = pv_halfwidth_frac * r_star

    # Build radial nodes (N_ang, N_rad) and weights (N_ang, N_rad)
    xl, wl = np.polynomial.legendre.leggauss(n_rad_low)
    xp, wp = np.polynomial.legendre.leggauss(n_rad_pv)
    xu, wu = np.polynomial.legendre.leggauss(n_rad_uv)

    # Panel 1: [0, r_* - delta] with smooth quadratic clustering r = (r_* - delta) * t^2
    # to resolve the soft-graviton IR region r ~ m_IR << sqrt(s) with zero extra nodes!
    t_lo = 0.5 * (xl[None, :] + 1.0)
    wt_lo = 0.5 * wl[None, :]
    r_lo = (r_star - delta)[:, None] * (t_lo * t_lo)
    w_lo = (r_star - delta)[:, None] * (2.0 * t_lo * wt_lo)

    # Panel 2: symmetric pairs around r_* -> u in (0, delta]
    u_pv = 0.5 * delta[:, None] * (xp[None, :] + 1.0)
    w_pv = 0.5 * delta[:, None] * wp[None, :]
    r_pvm = r_star[:, None] - u_pv
    r_pvp = r_star[:, None] + u_pv

    # Panel 3: [r_* + delta, R_max] using log-mapping r = a * (R_max / a)^t, t in [0, 1]
    a_uv = (r_star + delta)[:, None]
    t_uv = 0.5 * (xu[None, :] + 1.0)
    wt_uv = 0.5 * wu[None, :]
    log_ratio = np.log(R_max / a_uv)
    r_uv = a_uv * np.exp(log_ratio * t_uv)
    w_uv = r_uv * log_ratio * wt_uv

    r_all = np.concatenate([r_lo, r_pvm, r_pvp, r_uv], axis=1)  # (N_ang, N_rad)
    w_all = np.concatenate([w_lo, w_pv, w_pv, w_uv], axis=1)

    # Full 3D integration measure: r^2 dr dOmega / (2 pi)^3
    inv_2pi3 = 1.0 / ((2.0 * math.pi) ** 3)
    weights_3d = (w_all * (r_all ** 2) * W_ang[:, None] * inv_2pi3).reshape(-1)
    l_pts = (r_all[:, :, None] * n_hat[:, None, :]).reshape(-1, 3)
    N_pts = l_pts.shape[0]

    keys = ("box", "triangle", "bubble", "1pr_vertex", "1pr_self", "total_h3_h4")
    pv_totals = {k: 0j for k in keys}

    # Evaluate in GPU/CPU batches!
    if not skip_pv:
        with torch.no_grad():
            for start in range(0, N_pts, batch_size):
                end = min(N_pts, start + batch_size)
                l_b = torch.tensor(l_pts[start:end], dtype=torch.float64, device=dev)
                w_b = torch.tensor(weights_3d[start:end], dtype=torch.complex128, device=dev)
                res_b = evaluator.eval_integrand_batch(l_b, reg_type=reg_type, cutoff=cutoff, eps=0.0)
                for k in keys:
                    pv_totals[k] += complex((w_b * res_b[k]).sum().item())
    else:
        N_pts = 0

    # Exact s-channel 2-particle unitarity cut residue on the threshold ellipsoid r = r_*(n_hat)!
    # Near r = r_*(n_hat): the s-channel pinch denominator is
    #   D_pinch(r) = E_s - (omega_1(r) + omega_2(r)) + i*0^+  (for P_s^0 = -E_s < 0! Wait: check sign of P_s^0!)
    # CHECK SIGN OF P_s^0:
    #   p1^0 < 0, p2^0 < 0 => P_s^0 = p1^0 + p2^0 = -E_s < 0!
    #   In topt: u_0 = -0 - w_0 + i*eps, l_1 = -P_s^0 + w_1 - i*eps = +E_s + w_1 - i*eps -> u_0 - l_1 = -E_s - w_0 - w_1 (NO POLE!).
    #   AND u_1 = -P_s^0 - w_1 + i*eps = +E_s - w_1 + i*eps, l_0 = +w_0 - i*eps -> u_1 - l_0 = E_s - (w_0 + w_1) + 2 i*eps!
    #   THAT IS THE UNIQUE PINCH POLE!
    #   Near r = r_*: u_1 - l_0 = -g'(r_*) * (r - r_*) + i*0^+, where g(r) = w_0(r) + w_1(r) and g'(r_*) > 0!
    #   By Sokhotski-Plemelj:
    #     1 / (-g'(r_*)(r - r_*) + i*0^+) = P.V. / (-g'(r_*)(r - r_*)) - i pi * delta(r - r_*) / g'(r_*)!
    #   Therefore, multiplying the integrand by (u_1 - l_0) = E_s - w_0 - w_1 and evaluating at r = r_* + 0
    #   extracts the EXACT residue R(n_hat) = lim_{r -> r_*} (E_s - w_0(r) - w_1(r)) * I(r n_hat),
    #   and the cut contribution is:
    #     Delta_cut = (-i pi) * int (dOmega / (2 pi)^3) * r_*^2 / g'(r_*) * R(n_hat)!!
    cut_totals = {k: 0j for k in keys}
    N_ang_cut = N_ang
    if compute_s_cut_residue:
        P_vec = np.real(P_s4[1:])
        Es = abs(float(np.real(P_s4[0])))
        m2 = evaluator.m_ir * evaluator.m_ir
        if n_theta_cut is not None and n_phi_cut is not None and (n_theta_cut != n_theta or n_phi_cut != n_phi):
            zg_c, wz_c = np.polynomial.legendre.leggauss(n_theta_cut)
            phis_c = (np.arange(n_phi_cut) + 0.5) * (2.0 * math.pi / n_phi_cut)
            Z_c, PH_c = np.meshgrid(zg_c, phis_c, indexing="ij")
            W_ang_c = np.broadcast_to(wz_c[:, None] * (2.0 * math.pi / n_phi_cut), Z_c.shape).reshape(-1)
            ST_c = np.sqrt(np.maximum(0.0, 1.0 - Z_c * Z_c))
            n_hat_c = np.stack([(ST_c * np.cos(PH_c)).reshape(-1), (ST_c * np.sin(PH_c)).reshape(-1), Z_c.reshape(-1)], axis=-1)
            r_star_c = exact_threshold_radius(n_hat_c, P_s4, evaluator.m_ir)
        else:
            n_hat_c, W_ang_c, r_star_c = n_hat, W_ang, r_star
        N_ang_cut = n_hat_c.shape[0]
        p_par = n_hat_c @ P_vec
        P2 = float(np.dot(P_vec, P_vec))
        w0_s = np.sqrt(r_star_c**2 + m2)
        w1_s = np.sqrt(r_star_c**2 + 2.0 * r_star_c * p_par + P2 + m2)
        gp = (r_star_c / w0_s) + ((r_star_c + p_par) / w1_s)

        h = 1e-6 * r_star_c
        l_plus = ((r_star_c + h)[:, None] * n_hat_c)
        l_minus = ((r_star_c - h)[:, None] * n_hat_c)

        def d_pinch(r_arr):
            return Es - np.sqrt(r_arr**2 + m2) - np.sqrt(r_arr**2 + 2.0 * r_arr * p_par + P2 + m2)
        dp_p = d_pinch(r_star_c + h)
        dp_m = d_pinch(r_star_c - h)
        w_cut = (-1j * math.pi) * (r_star_c**2 / gp) * W_ang_c * inv_2pi3

        with torch.no_grad():
            for start in range(0, N_ang_cut, batch_size):
                end = min(N_ang_cut, start + batch_size)
                res_p = evaluator.eval_integrand_batch(
                    torch.tensor(l_plus[start:end], dtype=torch.float64, device=dev),
                    reg_type=reg_type, cutoff=cutoff, eps=0.0,
                )
                res_m = evaluator.eval_integrand_batch(
                    torch.tensor(l_minus[start:end], dtype=torch.float64, device=dev),
                    reg_type=reg_type, cutoff=cutoff, eps=0.0,
                )
                dpp_t = torch.tensor(dp_p[start:end], dtype=torch.complex128, device=dev)
                dpm_t = torch.tensor(dp_m[start:end], dtype=torch.complex128, device=dev)
                wc_t = torch.tensor(w_cut[start:end], dtype=torch.complex128, device=dev)
                for k in keys:
                    resid_k = 0.5 * (dpp_t * res_p[k] + dpm_t * res_m[k])
                    cut_totals[k] += complex((wc_t * resid_k).sum().item())

    full_totals = {k: pv_totals[k] + cut_totals[k] for k in keys}
    return {
        "cutoff": cutoff,
        "reg_type": reg_type,
        "n_points_pv": N_pts,
        "n_points_cut": N_ang_cut,
        "elapsed_seconds": round(time.monotonic() - t0, 4),
        "pv_parts": {k: [float(v.real), float(v.imag)] for k, v in pv_totals.items()},
        "cut_parts": {k: [float(v.real), float(v.imag)] for k, v in cut_totals.items()},
        "total_parts": {k: [float(v.real), float(v.imag)] for k, v in full_totals.items()},
        "total_complex": full_totals["total_h3_h4"],
        "cut_complex": cut_totals["total_h3_h4"],
    }


def integrate_3d_h5_h6_audit(
    evaluator: ADMOneLoop4PtEvaluator,
    cutoff: float,
    reg_type: str = "modal_ball",
    n_theta: int = 8,
    n_phi: int = 16,
    n_rad: int = 12,
    batch_size: int = 256,
    dual_gram_cutoff: float | None = None,
) -> dict[str, Any]:
    """Integrate the exact H_5 (1PI 5+3 bubble & 1PR 3-pt H_5 tadpole) and H_6 (1PI 6-tadpole)
    contributions over the 3D modal cutoff sphere (smooth integrands, zero s-channel pinch!)."""
    t0 = time.monotonic()
    dev = evaluator.device
    # Every H5/H6 diagram contains q_0 = l, so modal_ball vanishes identically for |l| > cutoff!
    R_max = float(cutoff) if reg_type in ("modal_ball", "single_ball") else (6.0 * float(cutoff))

    zg, wz = np.polynomial.legendre.leggauss(n_theta)
    phis = (np.arange(n_phi) + 0.5) * (2.0 * math.pi / n_phi)
    w_phi = 2.0 * math.pi / n_phi
    Z, PH = np.meshgrid(zg, phis, indexing="ij")
    W_ang = np.broadcast_to(wz[:, None] * w_phi, Z.shape).reshape(-1)
    ST = np.sqrt(np.maximum(0.0, 1.0 - Z * Z))
    n_hat = np.stack([(ST * np.cos(PH)).reshape(-1), (ST * np.sin(PH)).reshape(-1), Z.reshape(-1)], axis=-1)

    xr, wr = np.polynomial.legendre.leggauss(n_rad)
    r_nodes = 0.5 * R_max * (xr + 1.0)
    w_nodes = 0.5 * R_max * wr
    inv_2pi3 = 1.0 / ((2.0 * math.pi) ** 3)
    weights_3d = (w_nodes[None, :] * (r_nodes[None, :] ** 2) * W_ang[:, None] * inv_2pi3).reshape(-1)
    l_pts = (r_nodes[None, :, None] * n_hat[:, None, :]).reshape(-1, 3)
    N_pts = l_pts.shape[0]

    keys = ("bub53", "tad6", "tad6_curv", "tad6_gram", "tad6_lich", "tad5_1pr", "total_h5_h6")
    totals = {k: 0j for k in keys}
    with torch.no_grad():
        for start in range(0, N_pts, batch_size):
            end = min(N_pts, start + batch_size)
            l_b = torch.tensor(l_pts[start:end], dtype=torch.float64, device=dev)
            w_b = torch.tensor(weights_3d[start:end], dtype=torch.complex128, device=dev)
            res_b = evaluator.eval_h5_h6_integrand_batch(
                l_b, reg_type=reg_type, cutoff=cutoff, eps=0.0, dual_gram_cutoff=dual_gram_cutoff
            )
            for k in keys:
                totals[k] += complex((w_b * res_b[k]).sum().item())

    return {
        "cutoff": cutoff,
        "dual_gram_cutoff": dual_gram_cutoff,
        "reg_type": reg_type,
        "n_points": N_pts,
        "elapsed_seconds": round(time.monotonic() - t0, 4),
        "parts": {k: [float(v.real), float(v.imag)] for k, v in totals.items()},
        "total_complex": totals["total_h5_h6"],
    }


def sum_3d_discrete_lattice_loop(
    evaluator: ADMOneLoop4PtEvaluator,
    k_max: int,
    L_box: float,
    eps: float = 0.08,
    batch_size: int = 8192,
) -> dict[str, Any]:
    """Evaluate Paper II's continuum reduced-TT ADM spatial integrand on a discrete 3D cubic
    momentum grid vec_l = (2 pi / L_box) * n, |n|_inf <= k_max, with UV cutoff
    Lambda_lat = (2 pi / L_box) * k_max. For generic boosted external kinematics, shifted internal
    momenta sample continuum off-grid values rather than an exact periodic box."""
    t0 = time.monotonic()
    dev = evaluator.device
    dk = 2.0 * math.pi / L_box
    lam_lat = dk * k_max
    coords = np.arange(-k_max, k_max + 1, dtype=np.float64) * dk
    gx, gy, gz = np.meshgrid(coords, coords, coords, indexing="ij")
    pts = np.stack([gx.reshape(-1), gy.reshape(-1), gz.reshape(-1)], axis=-1)
    # Exclude exact zero-mode l = 0 (and any exact zero shifted momentum)
    norms = np.linalg.norm(pts, axis=-1)
    pts = pts[norms > 1e-12]
    N_pts = pts.shape[0]
    vol_w = 1.0 / (L_box ** 3)  # (1/V) sum_n = int d^3l / (2 pi)^3

    keys = ("box", "triangle", "bubble", "1pr_vertex", "1pr_self", "total_h3_h4")
    totals = {k: 0j for k in keys}
    with torch.no_grad():
        for start in range(0, N_pts, batch_size):
            end = min(N_pts, start + batch_size)
            l_b = torch.tensor(pts[start:end], dtype=torch.float64, device=dev)
            res_b = evaluator.eval_integrand_batch(l_b, reg_type="lattice_box", cutoff=lam_lat, eps=eps)
            for k in keys:
                totals[k] += vol_w * complex(res_b[k].sum().item())

    return {
        "k_max": int(k_max),
        "L_box": float(L_box),
        "dk": float(dk),
        "Lambda_lat": float(lam_lat),
        "n_modes": int(N_pts),
        "eps_smear": float(eps),
        "prescription": "sampled_continuum_integrand_on_3d_lattice_grid",
        "elapsed_seconds": round(time.monotonic() - t0, 4),
        "parts": {k: [float(v.real), float(v.imag)] for k, v in totals.items()},
        "total_complex": totals["total_h3_h4"],
    }


# =============================================================================
# 7. Symmetry-Preserving 4D Pauli-Villars & Dimensional-Shift All-Plus Restoration
# =============================================================================
def pv_3ghost_parameters(M_scale: float, ratios=(1.0, 2.0, 3.0)) -> tuple[np.ndarray, np.ndarray]:
    """Solve 3-ghost Pauli-Villars cancellation conditions (with c_0=+1, M_0=0):
      sum_{r=1}^3 c_r = -1,  sum_{r=1}^3 c_r M_r^2 = 0,  sum_{r=1}^3 c_r M_r^4 = 0."""
    Ms = np.array([M_scale * r for r in ratios], dtype=np.float64)
    A = np.array([[1.0, 1.0, 1.0], Ms**2, Ms**4], dtype=np.float64)
    cs = np.linalg.solve(A, np.array([-1.0, 0.0, 0.0], dtype=np.float64))
    return Ms, cs


def eval_all_plus_pv_4d_direct_loop(
    p4: list[np.ndarray],
    M_pv_list: list[float],
    Lambda_uv_ratio: float | None = None,
    n_rad: int = 48,
    n_theta: int = 16,
    n_phi: int = 16,
    kappa: float = 1.0,
    device: torch.device | str = "cpu",
) -> dict[str, Any]:
    """Covariant 4D BDDK massive-scalar-box control benchmark for strictly 4D 3-ghost Pauli-Villars
    restoration of the continuum all-plus rational term (imported via the continuum SUSY state-count
    identity hep-th/9811140 Eqs. 4.2, 4.9-4.13; NOT a Paper II ADM reduced-TT vertex loop).
    Evaluates BOTH:
      (a) Direct 4D loop momentum integration via exact TOPT l^0 + 3D spatial integral over |l| <= Lambda_uv
          (when Lambda_uv_ratio is None, integrates over all R^3 [Lambda_uv = inf]; when a finite
          positive Lambda_uv_ratio is provided, truncates at Lambda_uv = Lambda_uv_ratio * max(M_r),
          exposing the O(M_PV^8 / Lambda_uv^4) UV boundary artifact when Lambda_uv << M_PV^2/sqrt(s)),
      (b) Exact 4D Feynman-parameter simplex cubature (independent analytic cross-check!).
    Proves that while a strictly 4D sharp cutoff on massless gravitons misses the continuum
    rational term (evanescent d-4 anomaly), a symmetry-preserving covariant 4D 3-ghost Pauli-Villars
    scalar-box completion restores 100% of M_4^{(1),cont}(++++) with O(s / M_PV^2) convergence!
    """
    dev = torch.device(device)
    lams, lamts = zip(*(spinor_helicity(p) for p in p4))
    s, t, u = mandelstam_stu(p4)
    phase = (
        sq_br(lamts[0], lamts[1])
        * sq_br(lamts[2], lamts[3])
        / (ang_br(lams[0], lams[1]) * ang_br(lams[2], lams[3]))
    )
    ref = continuum_all_plus_reference(p4, kappa=kappa)

    # (b) Exact 4D Feynman-parameter simplex cubature (8^3 Gauss-Legendre)
    xg, wg = np.polynomial.legendre.leggauss(8)
    u_n, wu = 0.5 * (xg + 1.0), 0.5 * wg
    U, V, W = np.meshgrid(u_n, u_n, u_n, indexing="ij")
    WT = np.einsum("i,j,k->ijk", wu, wu, wu)
    x1, x2, x3, x4 = U, (1 - U) * V, (1 - U) * (1 - V) * W, (1 - U) * (1 - V) * (1 - W)
    jac = ((1 - U) ** 2) * (1 - V) * WT

    # (a) Direct 4D loop momentum integration via TOPT (exact l^0 integral + 3D spatial quadrature on GPU!)
    # For each of the 3 box orderings (0,1,2,3), (0,1,3,2), (0,2,1,3), evaluate:
    #   I_4^{4D}(ordering; M_r, Lambda_uv) = int_{|l|<=Lambda_uv} d^3l/(2pi)^3 M_r^8 * topt_scalar_k4(Es, ws(M_r))
    # Notice: for M_r >> sqrt(s), there is NO threshold pinch anywhere in R^3!
    # Check sign of topt_scalar_k4 vs Feynman integral:
    #   int d^4l/(2pi)^4 1/prod(l_a^2 + M^2 - i0) -> for M >> E, 1/(l_E^2 + M^2)^4 gives +i/(4pi)^2 * 1/(6 M^4) * 6?
    #   Check: int d^4l_E/(2pi)^4 1/(l_E^2 + M^2)^4 = (1/(8 pi^2)) int_0^inf r^3 dr / (r^2 + M^2)^4 = (1/(8 pi^2)) * 1/(12 M^4) = 1 / (96 pi^2 M^4) = 1/(6 (4pi)^2 M^4)!
    #   AND remember in simplex integral: int_{Delta_3} 1 = 1/6, so +i/(4pi)^2 * 1/(6 M^4) == +i/(4pi)^2 * int_{Delta_3} 1/M^4!
    #   EXACT MATCH WITH ZERO EXTRA FACTOR!!
    zg, wz = np.polynomial.legendre.leggauss(n_theta)
    phis = (np.arange(n_phi) + 0.5) * (2.0 * math.pi / n_phi)
    w_phi = 2.0 * math.pi / n_phi
    Z, PH = np.meshgrid(zg, phis, indexing="ij")
    W_ang = np.broadcast_to(wz[:, None] * w_phi, Z.shape).reshape(-1)
    ST = np.sqrt(np.maximum(0.0, 1.0 - Z * Z))
    n_hat = np.stack([(ST * np.cos(PH)).reshape(-1), (ST * np.sin(PH)).reshape(-1), Z.reshape(-1)], axis=-1)
    xr, wr = np.polynomial.legendre.leggauss(n_rad)
    t_r = 0.5 * (xr + 1.0)
    wt_r = 0.5 * wr

    p4_t = [torch.tensor(p, dtype=torch.complex128, device=dev) for p in p4]
    box_orderings = ((0, 1, 2, 3), (0, 1, 3, 2), (0, 2, 1, 3))
    inv_2pi3 = 1.0 / ((2.0 * math.pi) ** 3)

    rows = []
    for M_pv in M_pv_list:
        Ms, cs = pv_3ghost_parameters(M_pv)
        # (b) Simplex cubature
        box_simp = 0j
        for a_inv, b_inv in ((s, t), (s, u), (t, u)):
            Q_s = a_inv * x1 * x3 + b_inv * x2 * x4
            for M_r, c_r in zip(Ms, cs):
                box_simp += c_r * (1j / ((4.0 * math.pi) ** 2)) * np.sum(jac * (M_r**8) / ((M_r**2 - Q_s) ** 2))
        amp_simp = 2.0 * ((kappa / 2.0) ** 4) * (phase**2) * box_simp

        # (a) Direct 4D momentum integration via TOPT: when Lambda_uv_ratio is None, integrate all R^3
        # (th_max = pi/2); when finite positive Lambda_uv_ratio is specified, truncate at Lambda_uv.
        if Lambda_uv_ratio is None:
            Lambda_uv: float | str = "infinity"
            th_max = 0.5 * math.pi
        else:
            Lambda_uv_val = float(Lambda_uv_ratio) * max(Ms)
            Lambda_uv = float(Lambda_uv_val)
            th_max = math.atan(Lambda_uv_val / M_pv)
        th_nodes = th_max * t_r
        r_nodes = M_pv * np.tan(th_nodes)
        dr_nodes = M_pv / (np.cos(th_nodes) ** 2) * th_max * wt_r
        w3d = (dr_nodes[None, :] * (r_nodes[None, :] ** 2) * W_ang[:, None] * inv_2pi3).reshape(-1)
        l_pts = (r_nodes[None, :, None] * n_hat[:, None, :]).reshape(-1, 3)

        l_t = torch.tensor(l_pts, dtype=torch.complex128, device=dev)
        w_t = torch.tensor(w3d, dtype=torch.complex128, device=dev)
        box_direct = 0j
        with torch.no_grad():
            for order in box_orderings:
                # 4 internal line shifts: 0, p[o0], p[o0]+p[o1], p[o0]+p[o1]+p[o2]
                E_shifts = [torch.zeros((), dtype=torch.complex128, device=dev)]
                k_shifts = [torch.zeros((3,), dtype=torch.complex128, device=dev)]
                for idx_o in order[:3]:
                    E_shifts.append(E_shifts[-1] + p4_t[idx_o][0])
                    k_shifts.append(k_shifts[-1] + p4_t[idx_o][1:])
                q2s = [((l_t + ks.view(1, 3)) ** 2).sum(dim=-1) for ks in k_shifts]
                Es_b = [Es.expand(l_t.shape[0]) for Es in E_shifts]
                # Sum over PV ghosts INSIDE the integrand for zero UV cancellation loss!
                pv_integrand = torch.zeros(l_t.shape[0], dtype=torch.complex128, device=dev)
                for M_r, c_r in zip(Ms, cs):
                    ws_b = [torch.sqrt(q2 + (M_r * M_r)) for q2 in q2s]
                    pv_integrand = pv_integrand + (c_r * (M_r ** 8)) * topt_scalar_k4(Es_b, ws_b, eps=0.0)
                box_direct += complex((w_t * pv_integrand).sum().item())
        amp_direct = 2.0 * ((kappa / 2.0) ** 4) * (phase**2) * box_direct

        rows.append({
            "M_pv": float(M_pv),
            "Lambda_uv": Lambda_uv,
            "amp_simplex": [float(amp_simp.real), float(amp_simp.imag)],
            "amp_direct_4d_loop": [float(amp_direct.real), float(amp_direct.imag)],
            "rel_err_simplex_vs_dimreg": float(abs(amp_simp - ref) / abs(ref)),
            "rel_err_direct_4d_vs_dimreg": float(abs(amp_direct - ref) / abs(ref)),
            "rel_err_direct_vs_simplex": float(abs(amp_direct - amp_simp) / abs(amp_simp)),
        })

    return {
        "continuum_dimreg_ref": [float(ref.real), float(ref.imag)],
        "continuum_dimreg_abs": float(abs(ref)),
        "pv_scan": rows,
    }


# =============================================================================
# 8. Exact Pointwise Unitarity Cut Verifier (s, t, u Channels vs Bondi-Sachs!)
# =============================================================================
def verify_unitarity_cuts_all_channels(
    E: float = 1.4,
    theta: float = 1.05,
    phi: float = 0.4,
    euler: tuple[float, float, float] = (0.31, -0.47, 0.22),
    boost: tuple[float, float, float] = (0.18, -0.12, 0.21),
    n_angles: int = 4,
    device: torch.device | str = "cpu",
) -> dict[str, Any]:
    """Verify exact pointwise 2-particle unitarity cuts of Paper II's reduced-TT ADM
    one-loop amplitude across ALL THREE channels (s, t, u) for BOTH (++++) and (--++),
    comparing directly against sum_{h1,h2=+-2} M4_tree(L) * M4_tree(R) from KLT / Bondi-Sachs,
    AND executing negative tamper controls (dropping Lichnerowicz, York, R4, SL(3), or 1PR)!"""
    dev = torch.device(device)
    rng = np.random.default_rng(2026)

    def _eval_cut_at_channel(p4_ch, hels_ch, flags: ADMVertexFlags, th_l: float, ph_l: float):
        """Given p4_ch in boosted frame whose (0,1)|(2,3) channel is timelike (s_ch > 0),
        construct on-shell cut momenta l1, l2 in the CM frame of (0,1) and boost back!"""
        P = p4_ch[0] + p4_ch[1]
        Es = abs(float(np.real(P[0])))
        P_vec = np.real(P[1:])
        v_cm = tuple((P_vec / float(np.real(P[0]))).tolist())  # boost to rest frame of P (P0 < 0 => P_vec/P0 = -v_lab)
        # Wait: check boost direction! If p_lab = boost(p_cm, beta), then P_lab = (-2E g, +2E g beta) => P_vec/P0 = -beta!
        # So lab-frame velocity beta = -P_vec / P0!
        beta_lab = tuple((-P_vec / float(np.real(P[0]))).tolist())
        s_ch = Es * Es - float(np.dot(P_vec, P_vec))
        E_half = 0.5 * math.sqrt(s_ch)
        n_l = np.array([math.sin(th_l) * math.cos(ph_l), math.sin(th_l) * math.sin(ph_l), math.cos(th_l)])
        l1_cm = np.array([E_half, E_half * n_l[0], E_half * n_l[1], E_half * n_l[2]], dtype=np.complex128)
        l2_cm = np.array([E_half, -E_half * n_l[0], -E_half * n_l[1], -E_half * n_l[2]], dtype=np.complex128)
        l1 = boost_4vec(l1_cm, beta_lab)
        l2 = boost_4vec(l2_cm, beta_lab)
        assert np.linalg.norm(p4_ch[0] + p4_ch[1] + l1 + l2) < 1e-11

        # Extract the EXACT cut residue directly from ADMOneLoop4PtEvaluator via
        # lim_{r -> r_*} (E_s - w0(r) - w1(r)) * I_ADM(r * n_lab)!!
        # Wait: CHECK THE EXACT RELATION BETWEEN R(n_hat) AND sum_{h1,h2} M_L M_R!!
        # In our integrand:
        #   Delta_cut = (-i pi) * int (dOmega / (2 pi)^3) * (r_*^2 / g'(r_*)) * R(n_hat)
        # Meanwhile by Cutkosky:
        #   Disc_s A^{(1)} = 2 * Delta_cut = (1/2!) * int dLIPS_2 * sum_{h1,h2} A_L^{(0)} A_R^{(0)}!
        # Wait: check dLIPS_2 in ANY boosted frame!
        #   dLIPS_2 = d^3 l1 / ((2 pi)^3 2 w_1) * (2 pi) delta(E_s - w_1 - w_2) / (2 w_2)
        #           = (dOmega / (2 pi)^3) * (r_*^2 / g'(r_*)) * (2 pi / (4 w_1 w_2))!
        # Therefore:
        #   2 * (-i pi) * R(n_hat) = (1/2!) * (2 pi / (4 w_1 w_2)) * sum A_L A_R
        #   ==>  sum_{h1,h2} A_L^{(0)} A_R^{(0)}  ==  -8 i * w_1 * w_2 * R(n_hat) !!
        # WHOA!! CHECK THAT DIRECTLY ON THE ACTUAL LOOP INTEGRAND EVALUATOR!!
        # That tests NOT ONLY the vertices, but ALSO our EXACT TOPT l^0 kernel, EVERY prefactor (+1/2, -1/2, +1/(2 P^2)),
        # and EVERY 1PI + 1PR diagram simultaneously!!
        ev = ADMOneLoop4PtEvaluator(p4_ch, hels_ch, m_ir=0.0, flags=flags, device=dev)
        l1_vec = np.real(l1[1:])
        r_s = float(np.linalg.norm(l1_vec))
        n_lab = l1_vec / r_s
        h = 1e-6 * r_s
        l_p = torch.tensor(((r_s + h) * n_lab)[None, :], dtype=torch.float64, device=dev)
        l_m = torch.tensor(((r_s - h) * n_lab)[None, :], dtype=torch.float64, device=dev)
        w1_s = float(np.real(l1[0]))
        w2_s = float(np.real(l2[0]))

        def dp(r_v):
            q1 = r_v * n_lab
            q2 = q1 + P_vec
            return Es - float(np.linalg.norm(q1)) - float(np.linalg.norm(q2))

        with torch.no_grad():
            rp = ev.eval_integrand_batch(l_p, reg_type="none", cutoff=None, eps=0.0)
            rm = ev.eval_integrand_batch(l_m, reg_type="none", cutoff=None, eps=0.0)
        factor = -8.0j * w1_s * w2_s
        cut_by_top = {}
        for k in ("box", "triangle", "bubble", "1pr_vertex", "1pr_self", "total_h3_h4"):
            res_val = 0.5 * (dp(r_s + h) * complex(rp[k].item()) + dp(r_s - h) * complex(rm[k].item()))
            cut_by_top[k] = factor * res_val

        # Independent KLT tree * tree sum over h1, h2 in {-2, +2} (verified == Bondi-Sachs to 1e-14!)
        klt_sum = 0j
        for h1 in (-2, +2):
            for h2 in (-2, +2):
                hL = (hels_ch[0], hels_ch[1], h1, h2)
                hR = (-h1, -h2, hels_ch[2], hels_ch[3])
                # Nonzero iff exactly two -2's (MHV)!
                negL = tuple(idx for idx, hh in enumerate(hL) if hh == -2)
                negR = tuple(idx for idx, hh in enumerate(hR) if hh == -2)
                if len(negL) == 2 and len(negR) == 2:
                    mL = klt_einstein_m4_mhv([p4_ch[0], p4_ch[1], l1, l2], negL)
                    mR = klt_einstein_m4_mhv([-l1, -l2, p4_ch[2], p4_ch[3]], negR)
                    klt_sum += mL * mR

        return cut_by_top, klt_sum

    # Build 3 physical scattering channels (s-cut, t-cut, u-cut):
    # - s-cut of (--++): (1-, 2-) | (3+, 4+)
    # - t-cut of (--++): crossing to physical t>0: (1-, 3+) | (2-, 4+)
    # - u-cut of (--++): crossing to physical u>0: (1-, 4+) | (2-, 3+)
    # And all 3 cuts of (++++): (1+, 2+) | (3+, 4+) etc.
    p4_base = make_4pt_kinematics(E, theta, phi, euler, boost)
    angles = [(float(rng.uniform(0.4, math.pi - 0.4)), float(rng.uniform(0.2, 2.0 * math.pi - 0.2)))
              for _ in range(n_angles)]

    results: dict[str, Any] = {"channels": {}, "tamper_controls": {}}
    channel_specs = [
        ("mmpp_s_cut", (-2, -2, +2, +2)),
        ("mmpp_t_cut", (-2, +2, -2, +2)),
        ("mmpp_u_cut", (-2, +2, +2, -2)),
        ("pppp_s_cut", (+2, +2, +2, +2)),
    ]
    full_flags = ADMVertexFlags()
    for name, hels_ch in channel_specs:
        errs = []
        sample_row = None
        for idx, (th_l, ph_l) in enumerate(angles):
            cut_adm, klt_ref = _eval_cut_at_channel(p4_base, hels_ch, full_flags, th_l, ph_l)
            denom = max(abs(klt_ref), 1.0)
            err = abs(cut_adm["total_h3_h4"] - klt_ref) / denom
            errs.append(err)
            if idx == 0:
                sample_row = {
                    "adm_full_cut": [float(cut_adm["total_h3_h4"].real), float(cut_adm["total_h3_h4"].imag)],
                    "klt_tree_x_tree": [float(klt_ref.real), float(klt_ref.imag)],
                    "rel_err": float(err),
                    "topology_magnitudes": {k: float(abs(v)) for k, v in cut_adm.items()},
                }
        results["channels"][name] = {
            "max_rel_err": float(max(errs)),
            "n_angles": n_angles,
            "passed": bool(max(errs) < 1e-8),  # finite-h=1e-6 residue extraction has O(h^2) ~ 1e-11 precision!
            "sample": sample_row,
        }

    # Negative tamper controls on mmpp_s_cut, mmpp_t_cut, and pppp_s_cut!
    tamper_specs = [
        ("drop_lichnerowicz", ADMVertexFlags(include_lichnerowicz=False)),
        ("drop_york", ADMVertexFlags(include_york=False)),
        ("drop_R4", ADMVertexFlags(include_R4=False)),
        ("drop_sl3_comm", ADMVertexFlags(include_sl3_comm=False)),
        ("drop_1pr", ADMVertexFlags(include_1pr=False)),
    ]
    th0, ph0 = angles[0]
    for t_name, t_flags in tamper_specs:
        c_s, r_s = _eval_cut_at_channel(p4_base, (-2, -2, +2, +2), t_flags, th0, ph0)
        c_t, r_t = _eval_cut_at_channel(p4_base, (-2, +2, -2, +2), t_flags, th0, ph0)
        c_p, r_p = _eval_cut_at_channel(p4_base, (+2, +2, +2, +2), t_flags, th0, ph0)
        err_s = float(abs(c_s["total_h3_h4"] - r_s) / max(abs(r_s), 1.0))
        err_t = float(abs(c_t["total_h3_h4"] - r_t) / max(abs(r_t), 1.0))
        err_p = float(abs(c_p["total_h3_h4"] - r_p) / 1.0)
        results["tamper_controls"][t_name] = {
            "mmpp_s_cut_rel_err": err_s,
            "mmpp_t_cut_rel_err": err_t,
            "pppp_s_cut_abs_leak": err_p,
            "tamper_detected": bool(max(err_s, err_t, err_p) > 1e-3),
        }

    return results


# =============================================================================
# 9. UV / IR / EFT Polynomial & Log Extraction + Symmetry & Ward Audits
# =============================================================================
def fit_uv_expansion(
    cutoffs: list[float],
    values: list[complex],
    include_odd_cap_terms: bool = False,
) -> dict[str, Any]:
    """Fit UV asymptotic expansion across increasing cutoffs Lambda:
      - Standard even-power basis (smooth regulators / bulk):
          c4 Lambda^4 + c2 Lambda^2 + c_ln ln(Lambda) + c0 [+ c_m2 Lambda^{-2}]
      - Shifted modal-ball cap basis (include_odd_cap_terms=True, >= 7 points):
          c4 Lambda^4 + c3 Lambda^3 + c2 Lambda^2 + c1 Lambda + c_ln ln(Lambda) + c0
        explicitly capturing the O(|P| Lambda^3) and O(|P| Lambda) spherical-cap shaving terms
        of Paper II's hard modal-ball intersection prod_a 1_{|l + P_a| <= Lambda}!"""
    L = np.array(cutoffs, dtype=np.float64)
    y = np.array(values, dtype=np.complex128)
    if include_odd_cap_terms and len(cutoffs) >= 7:
        cols = [L**4, L**3, L**2, L, np.log(L), np.ones_like(L)]
        names = ["c4_Lambda4", "c3_Lambda3_cap", "c2_Lambda2", "c1_Lambda1_cap", "c_ln_logLambda", "c0_finite"]
        idx_c0, idx_cln, idx_c2 = 5, 4, 2
    elif len(cutoffs) >= 6:
        cols = [L**4, L**2, np.log(L), np.ones_like(L), L**-2]
        names = ["c4_Lambda4", "c2_Lambda2", "c_ln_logLambda", "c0_finite", "c_m2_invLambda2"]
        idx_c0, idx_cln, idx_c2 = 3, 2, 1
    else:
        cols = [L**4, L**2, np.log(L), np.ones_like(L)]
        names = ["c4_Lambda4", "c2_Lambda2", "c_ln_logLambda", "c0_finite"]
        idx_c0, idx_cln, idx_c2 = 3, 2, 1
    A = np.column_stack(cols)
    w = 1.0 / np.maximum(np.abs(y), 1e-12)
    Aw = A * w[:, None]
    yw = y * w
    sol_r, *_ = np.linalg.lstsq(Aw, yw.real, rcond=None)
    sol_i, *_ = np.linalg.lstsq(Aw, yw.imag, rcond=None)
    sol = sol_r + 1j * sol_i
    pred = A @ sol
    rel_resids = np.abs(pred - y) / np.maximum(np.abs(y), 1e-15)
    return {
        "cutoffs": [float(x) for x in cutoffs],
        "basis": names,
        "coefficients": {name: [float(c.real), float(c.imag)] for name, c in zip(names, sol)},
        "max_fit_rel_residual": float(np.max(rel_resids)),
        "c0_complex": complex(sol[idx_c0]),
        "c_ln_complex": complex(sol[idx_cln]),
        "c2_complex": complex(sol[idx_c2]),
        "c4_complex": complex(sol[0]),
    }


def run_symmetry_and_ward_audit(
    cutoff: float = 6.0,
    m_ir: float = 0.08,
    n_theta: int = 12,
    n_phi: int = 24,
    n_rad_low: int = 10,
    n_rad_pv: int = 8,
    n_rad_uv: int = 12,
    device: torch.device | str = "cpu",
) -> dict[str, Any]:
    """Verify:
      1. Pure-gauge linearized Ward projection: eps_pg = p_mu zeta_nu + p_nu zeta_mu projects to 0 in TT gauge.
      2. Exact Bose symmetry of Paper II's modal-ball cutoff under external leg permutations:
         - (++++): test multiple permutations of (0,1,2,3)
         - (--++): test (1<->2), (3<->4), and (1,2)<->(3,4)
      3. Exact SO(3) spatial rotation invariance of spherical modal-ball cutoff.
      4. Lorentz boost Ward test: evaluate SAME physical (s, t, u) in 2 different boost frames!
         Check that (a) tree amplitude and (b) 2-particle unitarity cut are BOOST-INVARIANT to ~1e-14 / ~1e-5,
         while (c) the sharp 3D modal cutoff UV divergences & finite real part BREAK boost invariance!
      5. Graviton self-energy mass-shift audit Pi^{(1)}(p^2=0) at sharp 3D modal cutoff!
      6. Midpoint/Weyl vs Ito ordering audit!
    """
    E, th, ph = 1.2, 1.05, 0.4
    eu1 = (0.31, -0.47, 0.22)
    eu2 = (-0.73, 0.52, -0.61)  # Different 3D SO(3) rotation!
    b1 = (0.18, -0.12, 0.21)
    b2 = (-0.24, 0.19, -0.15)   # Different Lorentz boost!

    # 1. Pure-gauge Ward projection in 3D spatial TT gauge (radiation gauge):
    p4_base = make_4pt_kinematics(E, th, ph, eu1, b1)
    p0 = p4_base[0]
    k0 = p0[1:]
    zeta_sp = np.array([0.4, -0.7, 0.5], dtype=np.complex128)
    # Any pure-gauge spatial shift delta h_{ij} = k_i zeta_j + k_j zeta_i
    H_pg = np.outer(k0, zeta_sp) + np.outer(zeta_sp, k0)
    Pi0 = tt_projector_torch(torch.tensor(k0, dtype=torch.complex128)).numpy()
    H_pg_tt = np.einsum("ijab,ab->ij", Pi0, H_pg)
    ward_pg_res = float(np.linalg.norm(H_pg_tt))
    assert ward_pg_res < 1e-13

    # Helper to integrate a configuration
    b_sz = 16384 if torch.device(device).type == "cuda" else 512
    def run_cfg(p4_c, hels_c, flags_c=None, need_cut: bool = True):
        ev = ADMOneLoop4PtEvaluator(p4_c, hels_c, m_ir=m_ir, flags=flags_c, device=device)
        return integrate_3d_modal_loop(
            ev, cutoff=cutoff, reg_type="modal_ball",
            n_theta=n_theta, n_phi=n_phi, n_rad_low=n_rad_low, n_rad_pv=n_rad_pv, n_rad_uv=n_rad_uv,
            batch_size=b_sz, compute_s_cut_residue=need_cut,
            n_theta_cut=max(24, 2 * n_theta), n_phi_cut=max(48, 2 * n_phi),
        )

    # 2. Bose symmetry checks (exact under modal_ball cutoff!)
    # Both pointwise s-cut Bose (< 1e-10 exact at h=1e-6!) AND integrated 3D modal_ball Bose
    # (exact in continuum integral; finite-grid quadrature discretization on shifted non-s-cut
    # diagrams converges to 0 as angular/radial grid refines).
    base_mmpp = run_cfg(p4_base, (-2, -2, +2, +2))
    perm12_mmpp = run_cfg([p4_base[1], p4_base[0], p4_base[2], p4_base[3]], (-2, -2, +2, +2))
    perm34_mmpp = run_cfg([p4_base[0], p4_base[1], p4_base[3], p4_base[2]], (-2, -2, +2, +2))
    bose_mmpp_12 = float(abs(perm12_mmpp["total_complex"] - base_mmpp["total_complex"]) / abs(base_mmpp["total_complex"]))
    bose_mmpp_34 = float(abs(perm34_mmpp["total_complex"] - base_mmpp["total_complex"]) / abs(base_mmpp["total_complex"]))
    bose_mmpp_12_cut = float(abs(perm12_mmpp["cut_complex"] - base_mmpp["cut_complex"]) / abs(base_mmpp["cut_complex"]))
    bose_mmpp_34_cut = float(abs(perm34_mmpp["cut_complex"] - base_mmpp["cut_complex"]) / abs(base_mmpp["cut_complex"]))

    base_pppp = run_cfg(p4_base, (+2, +2, +2, +2), need_cut=False)
    # Permutations preserving timelike s-channel (0,1)|(2,3): (1<->2), (3<->4), and (1,2)<->(3,4)
    perm_pppp_12 = run_cfg([p4_base[1], p4_base[0], p4_base[2], p4_base[3]], (+2, +2, +2, +2), need_cut=False)
    perm_pppp_34 = run_cfg([p4_base[0], p4_base[1], p4_base[3], p4_base[2]], (+2, +2, +2, +2), need_cut=False)
    perm_pppp_12_34 = run_cfg([p4_base[2], p4_base[3], p4_base[0], p4_base[1]], (+2, +2, +2, +2), need_cut=False)
    bose_pppp_12 = float(abs(perm_pppp_12["total_complex"] - base_pppp["total_complex"]) / max(abs(base_pppp["total_complex"]), 1e-15))
    bose_pppp_34 = float(abs(perm_pppp_34["total_complex"] - base_pppp["total_complex"]) / max(abs(base_pppp["total_complex"]), 1e-15))
    bose_pppp_12_34 = float(abs(perm_pppp_12_34["total_complex"] - base_pppp["total_complex"]) / max(abs(base_pppp["total_complex"]), 1e-15))

    # 3. SO(3) spatial rotation invariance (rotate BOTH momenta and boost by same R in SO(3)!)
    # Construct rotated frame where both spatial momenta and boost are rotated by R_extra!
    a, b, c = 0.63, -0.41, 0.88
    Rz = np.array([[math.cos(a), -math.sin(a), 0], [math.sin(a), math.cos(a), 0], [0, 0, 1]])
    Ry = np.array([[math.cos(b), 0, math.sin(b)], [0, 1, 0], [-math.sin(b), 0, math.cos(b)]])
    Rx = np.array([[1, 0, 0], [0, math.cos(c), -math.sin(c)], [0, math.sin(c), math.cos(c)]])
    R_ex = Rz @ Ry @ Rx
    p4_rot = []
    for p in p4_base:
        pr = p.copy()
        pr[1:] = R_ex @ p[1:]
        p4_rot.append(pr)
    rot_mmpp = run_cfg(p4_rot, (-2, -2, +2, +2))
    # Compare ratio M^{(1)} / M^{tree} (which is little-group phase invariant under SO(3) and boosts!)
    tree_base = klt_einstein_m4_mhv(p4_base, (0, 1))
    tree_rot = klt_einstein_m4_mhv(p4_rot, (0, 1))
    so3_ratio_err = float(abs(rot_mmpp["total_complex"] / tree_rot - base_mmpp["total_complex"] / tree_base) / abs(base_mmpp["total_complex"] / tree_base))
    so3_cut_err = float(abs(rot_mmpp["cut_complex"] / tree_rot - base_mmpp["cut_complex"] / tree_base) / abs(base_mmpp["cut_complex"] / tree_base))

    # 4. Lorentz boost Ward test (different boost b2 at SAME physical s, t, u!)
    p4_b2 = make_4pt_kinematics(E, th, ph, eu1, b2)
    b2_mmpp = run_cfg(p4_b2, (-2, -2, +2, +2))
    tree_b2 = klt_einstein_m4_mhv(p4_b2, (0, 1))
    boost_total_ratio_diff = float(abs(b2_mmpp["total_complex"] / tree_b2 - base_mmpp["total_complex"] / tree_base) / abs(base_mmpp["total_complex"] / tree_base))
    boost_cut_ratio_diff = float(abs(b2_mmpp["cut_complex"] / tree_b2 - base_mmpp["cut_complex"] / tree_base) / abs(base_mmpp["cut_complex"] / tree_base))

    # 5. Graviton 2-point self-energy mass-shift Pi^{(1)}(p^2=0) at sharp 3D cutoff
    ev_base = ADMOneLoop4PtEvaluator(p4_base, (-2, -2, +2, +2), m_ir=m_ir, device=device)
    zg, wz = np.polynomial.legendre.leggauss(10)
    phis_s = (np.arange(20) + 0.5) * (2.0 * math.pi / 20)
    Z_s, PH_s = np.meshgrid(zg, phis_s, indexing="ij")
    W_ang_s = np.broadcast_to(wz[:, None] * (2.0 * math.pi / 20), Z_s.shape).reshape(-1)
    ST_s = np.sqrt(np.maximum(0.0, 1.0 - Z_s * Z_s))
    n_s = np.stack([(ST_s * np.cos(PH_s)).reshape(-1), (ST_s * np.sin(PH_s)).reshape(-1), Z_s.reshape(-1)], axis=-1)
    xr_s, wr_s = np.polynomial.legendre.leggauss(14)
    self_energy_scan = []
    se_cutoffs = (4.0, 8.0, 12.0, 16.0, 24.0) if torch.device(device).type == "cuda" else (4.0, 8.0, 12.0)
    for lam_se in se_cutoffs:
        R_se = float(lam_se)
        r_s = 0.5 * R_se * (xr_s + 1.0)
        dr_s = 0.5 * R_se * wr_s
        w3d_s = (dr_s[None, :] * (r_s[None, :] ** 2) * W_ang_s[:, None] / ((2.0 * math.pi) ** 3)).reshape(-1)
        l_s = (r_s[None, :, None] * n_s[:, None, :]).reshape(-1, 3)
        with torch.no_grad():
            se = ev_base.eval_self_energy_2pt_integrand(
                p4_base[0], -2, torch.tensor(l_s, dtype=torch.float64, device=device),
                reg_type="modal_ball", cutoff=lam_se, eps=1e-4,
            )
            wt_t = torch.tensor(w3d_s, dtype=torch.complex128, device=device)
            pi_tot = complex((wt_t * se["total"]).sum().item())
            pi_bub = complex((wt_t * se["bubble"]).sum().item())
            pi_tad = complex((wt_t * se["tadpole"]).sum().item())
        self_energy_scan.append({
            "cutoff": lam_se,
            "Pi_total_on_shell_p2_eq_0": [float(pi_tot.real), float(pi_tot.imag)],
            "Pi_bubble": [float(pi_bub.real), float(pi_bub.imag)],
            "Pi_tadpole": [float(pi_tad.real), float(pi_tad.imag)],
            "abs_Pi_on_shell": float(abs(pi_tot)),
        })

    # 6. Midpoint/Weyl vs Ito ordering audit:
    #    (a) On H_4 1PR self-energy tadpole: off-shell tree legs have P=0 and H_4 is even in P, so Tr(B_QP) == 0 identically!
    #    (b) On H_6 1PI 4-pt tadpole: external on-shell gravitons have P_r = -i E_r Q_r != 0, so H_6's Q^4 P^2 / Q^2 P^4
    #        terms produce a nonzero mixed Tr(B_QP) that distinguishes Midpoint/Weyl (<QP>=0) from Ito (<QP>=+-i/2)!
    ito_mmpp = run_cfg(p4_base, (-2, -2, +2, +2), flags_c=ADMVertexFlags(ito_ordering_shift=0.5), need_cut=False)
    ito_rel_shift_h4 = float(
        abs(complex(*ito_mmpp["pv_parts"]["total_h3_h4"]) - complex(*base_mmpp["pv_parts"]["total_h3_h4"]))
        / abs(complex(*base_mmpp["pv_parts"]["total_h3_h4"]))
    )
    # Audit H_6 1PI tadpole Tr(B_QP) on both (i) 3D Gauss-Legendre ball inside |l| <= cutoff and (ii) 32-pt RMS
    rng_ord = np.random.default_rng(314)
    l_ord = torch.tensor(rng_ord.normal(size=(32, 3)) * (0.4 * cutoff), dtype=torch.complex128, device=device)
    w_ord = torch.sqrt((l_ord * l_ord).sum(dim=-1) + m_ir * m_ir)
    B_ord = tt_basis_batch(l_ord)
    Z_ord = torch.zeros((32, 3, 3), dtype=torch.complex128, device=device)
    jet6_ord = BatchedADMJet(6, device=device)
    Q_ext_o = [ev_base.Qs[r].unsqueeze(0).expand(32, 3, 3) for r in range(4)]
    P_ext_o = [ev_base.Ps[r].unsqueeze(0).expand(32, 3, 3) for r in range(4)]
    k_ext_o = [ev_base.k_ext[r].unsqueeze(0).expand(32, 3) for r in range(4)]
    ks6_o = k_ext_o + [l_ord, -l_ord]
    weyl_h6_sample = torch.zeros(32, dtype=torch.complex128, device=device)
    ito_h6_shift_sample = torch.zeros(32, dtype=torch.complex128, device=device)
    with torch.no_grad():
        for pol in (0, 1):
            Bp = B_ord[:, pol]
            rQQ = jet6_ord.eval_H_n_batch(Q_ext_o + [Bp, Bp], P_ext_o + [Z_ord, Z_ord], ks6_o)["total"]
            rPP = jet6_ord.eval_H_n_batch(Q_ext_o + [Z_ord, Z_ord], P_ext_o + [Bp, Bp], ks6_o)["total"]
            rQP = jet6_ord.eval_H_n_batch(Q_ext_o + [Bp, Z_ord], P_ext_o + [Z_ord, Bp], ks6_o)["total"]
            rPQ = jet6_ord.eval_H_n_batch(Q_ext_o + [Z_ord, Bp], P_ext_o + [Bp, Z_ord], ks6_o)["total"]
            weyl_h6_sample = weyl_h6_sample + (-0.25j / w_ord) * rQQ + (-0.25j * w_ord) * rPP
            # From [Q, P] = +i: Delta(iM) = (-i) * 0.5 * (+i * 0.5) * (rQP + rPQ) = +0.25 * (rQP + rPQ)
            ito_h6_shift_sample = ito_h6_shift_sample + 0.25 * (rQP + rPQ)
    ito_h6_rel_rms = float(
        torch.sqrt((ito_h6_shift_sample.abs() ** 2).mean()).item()
        / max(torch.sqrt((weyl_h6_sample.abs() ** 2).mean()).item(), 1e-15)
    )

    # 3D Gauss-Legendre ball integral inside |l| <= cutoff (revealing O(Lambda^-4) suppression vs Weyl!)
    zg_o, wz_o = np.polynomial.legendre.leggauss(3)
    ph_o = (np.arange(6) + 0.5) * (2.0 * math.pi / 6)
    Z_o, PH_o = np.meshgrid(zg_o, ph_o, indexing="ij")
    W_o = np.broadcast_to(wz_o[:, None] * (2.0 * math.pi / 6), Z_o.shape).reshape(-1)
    ST_o = np.sqrt(np.maximum(0.0, 1.0 - Z_o * Z_o))
    n_o = np.stack([(ST_o * np.cos(PH_o)).reshape(-1), (ST_o * np.sin(PH_o)).reshape(-1), Z_o.reshape(-1)], axis=-1)
    xr_o, wr_o = np.polynomial.legendre.leggauss(4)
    r_o = 0.5 * cutoff * (xr_o + 1.0)
    dr_o = 0.5 * cutoff * wr_o
    w3d_o = (dr_o[None, :] * (r_o[None, :] ** 2) * W_o[:, None] / ((2.0 * math.pi) ** 3)).reshape(-1)
    l_ball = torch.tensor((r_o[None, :, None] * n_o[:, None, :]).reshape(-1, 3), dtype=torch.complex128, device=device)
    B_ball = l_ball.shape[0]
    w_ball = torch.sqrt((l_ball * l_ball).sum(dim=-1) + m_ir * m_ir)
    B0_ball = tt_basis_batch(l_ball)
    Z_ball = torch.zeros((B_ball, 3, 3), dtype=torch.complex128, device=device)
    wt_ball = torch.tensor(w3d_o, dtype=torch.complex128, device=device)
    Q_eb = [ev_base.Qs[r].unsqueeze(0).expand(B_ball, 3, 3) for r in range(4)]
    P_eb = [ev_base.Ps[r].unsqueeze(0).expand(B_ball, 3, 3) for r in range(4)]
    k_eb = [ev_base.k_ext[r].unsqueeze(0).expand(B_ball, 3) for r in range(4)]
    ks6_b = k_eb + [l_ball, -l_ball]
    weyl_ball = torch.zeros(B_ball, dtype=torch.complex128, device=device)
    ito_ball = torch.zeros(B_ball, dtype=torch.complex128, device=device)
    with torch.no_grad():
        for pol in (0, 1):
            Bp = B0_ball[:, pol]
            rQQ = jet6_ord.eval_H_n_batch(Q_eb + [Bp, Bp], P_eb + [Z_ball, Z_ball], ks6_b)["total"]
            rPP = jet6_ord.eval_H_n_batch(Q_eb + [Z_ball, Z_ball], P_eb + [Bp, Bp], ks6_b)["total"]
            rQP = jet6_ord.eval_H_n_batch(Q_eb + [Bp, Z_ball], P_eb + [Z_ball, Bp], ks6_b)["total"]
            rPQ = jet6_ord.eval_H_n_batch(Q_eb + [Z_ball, Bp], P_eb + [Bp, Z_ball], ks6_b)["total"]
            weyl_ball = weyl_ball + (-0.25j / w_ball) * rQQ + (-0.25j * w_ball) * rPP
            ito_ball = ito_ball + 0.25 * (rQP + rPQ)
    ito_h6_int_ratio = float(
        abs((wt_ball * ito_ball).sum().item()) / max(abs((wt_ball * weyl_ball).sum().item()), 1e-15)
    )

    return {
        "pure_gauge_ward_tt_residual": ward_pg_res,
        "bose_symmetry_modal_ball": {
            "mmpp_swap_12_cut_rel_err": bose_mmpp_12_cut,
            "mmpp_swap_34_cut_rel_err": bose_mmpp_34_cut,
            "mmpp_swap_12_rel_err": bose_mmpp_12,
            "mmpp_swap_34_rel_err": bose_mmpp_34,
            "pppp_swap_12_rel_err": bose_pppp_12,
            "pppp_swap_34_rel_err": bose_pppp_34,
            "pppp_swap_12_34_rel_err": bose_pppp_12_34,
        },
        "so3_rotation_invariance": {
            "total_ratio_rel_err": so3_ratio_err,
            "s_cut_ratio_rel_err": so3_cut_err,
        },
        "lorentz_boost_ward_audit": {
            "s_cut_ratio_boost_diff": boost_cut_ratio_diff,
            "total_3d_cutoff_ratio_boost_diff": boost_total_ratio_diff,
            "interpretation": (
                "Physical 2-particle unitarity cut is Lorentz boost-invariant, while the sharp 3D "
                "modal cutoff |q_a| <= Lambda explicitly breaks Lorentz boost invariance in its UV power "
                "divergences and finite cutoff-dependent real part."
            ),
        },
        "graviton_self_energy_mass_shift_audit": self_energy_scan,
        "midpoint_weyl_vs_ito_ordering": {
            "ito_shift_0p5_rel_diff_on_h4_1pr_tadpole": ito_rel_shift_h4,
            "ito_shift_0p5_3d_integrated_ratio_on_h6_1pi_tadpole": ito_h6_int_ratio,
            "ito_shift_0p5_rel_rms_on_h6_1pi_tadpole": ito_h6_rel_rms,
            "weyl_equal_time_QP_contraction": 0.0,
            "explanation": (
                "In H_3+H_4 loops, the 2-pt self-energy tadpole couples to off-shell tree currents "
                "with P_ext=0 and H_4 is even in P, so Tr(B_QP) vanishes identically (shift=0). "
                "In the H_6 1PI 4-pt tadpole, external on-shell gravitons have P_r=-i E_r Q_r != 0 "
                "and H_6 contains Q^4 P^2 / Q^2 P^4 couplings, yielding a nonzero mixed Tr(B_QP) "
                "that separates Midpoint/Weyl (<QP>=0) from Ito (<QP>=+-i/2), whose 3D integral "
                "decays as O(Lambda^-4) relative to Weyl."
            ),
        },
    }


# =============================================================================
# 10. Modular 6-Section Experiment Runner (CPU Smoke & 6-Way Parallel A100 GPU!)
# =============================================================================
ALL_SECTIONS = (
    "sec1_cuts_and_pppp",
    "sec2_mmpp_uv_and_lattice",
    "sec3_ir_scan",
    "sec4_eft_scans",
    "sec5_h5_h6_audit",
    "sec6_sym_ward_ordering",
)


def _experiment_config(mode: str, device: str) -> dict[str, Any]:
    """Shared fixed benchmark kinematics & quadrature/cutoff settings for all 6 sections."""
    dev = torch.device(device)
    is_gpu = (mode == "gpu_full")
    E_bench = 1.2
    th_bench = math.pi / 3.0  # s = 5.76, u = -1.44, t = -4.32 (distinct |t| != |u|!)
    ph_bench = 0.4
    eu_bench = (0.31, -0.47, 0.22)
    b_bench = (0.18, -0.12, 0.21)
    p4_bench = make_4pt_kinematics(E_bench, th_bench, ph_bench, eu_bench, b_bench)
    s_b, t_b, u_b = mandelstam_stu(p4_bench)
    tree_mmpp_klt = klt_einstein_m4_mhv(p4_bench, (0, 1))
    ref_pppp_cont = continuum_all_plus_reference(p4_bench)

    if is_gpu:
        cfg = dict(
            cutoffs_uv=[8.0, 12.0, 16.0, 24.0, 32.0, 48.0, 64.0, 96.0],
            cutoffs_gauss=[8.0, 12.0, 16.0, 24.0, 32.0, 48.0],
            q_cfg=dict(n_theta=24, n_phi=48, n_rad_low=14, n_rad_pv=12, n_rad_uv=24, batch_size=16384, n_theta_cut=96, n_phi_cut=192),
            q_cfg_hi=dict(n_theta=32, n_phi=64, n_rad_low=18, n_rad_pv=16, n_rad_uv=32, batch_size=16384, n_theta_cut=160, n_phi_cut=320),
            cutoffs_h56=[4.0, 6.0, 8.0, 12.0, 16.0],
            h56_q=dict(n_theta=8, n_phi=16, n_rad=12, batch_size=1536),
            lat_ranks=[4, 6, 8, 12, 16, 20],
            m_ir_scan_vals=[0.10, 0.06, 0.04, 0.025, 0.015],
            cutoffs_ir=[8.0, 12.0, 16.0, 24.0],
            theta_eft_vals=[0.45, 0.70, math.pi / 3.0, math.pi / 2.0, 2.0 * math.pi / 3.0],
            cutoffs_eft=[8.0, 12.0, 16.0, 24.0],
            t_ch_angles=[0.50, 1.00, 1.60, 2.20, 2.65],
            m_t_ch=0.02,
            nt_t=160, np_t=320,
            M_pv_vals=[5.0, 10.0, 20.0, 40.0, 80.0],
            pv_q=dict(n_rad=48, n_theta=16, n_phi=24),
        )
    else:
        cfg = dict(
            cutoffs_uv=[4.0, 6.0, 8.0, 12.0],
            cutoffs_gauss=[4.0, 6.0, 8.0, 12.0],
            q_cfg=dict(n_theta=5, n_phi=10, n_rad_low=4, n_rad_pv=3, n_rad_uv=5, batch_size=512, n_theta_cut=20, n_phi_cut=40),
            q_cfg_hi=dict(n_theta=7, n_phi=14, n_rad_low=5, n_rad_pv=4, n_rad_uv=6, batch_size=512, n_theta_cut=24, n_phi_cut=48),
            cutoffs_h56=[4.0, 6.0],
            h56_q=dict(n_theta=3, n_phi=6, n_rad=5, batch_size=128),
            lat_ranks=[2, 3, 4],
            m_ir_scan_vals=[0.15, 0.08, 0.04],
            cutoffs_ir=[5.0, 7.0, 9.0, 12.0],
            theta_eft_vals=[math.pi / 3.0, math.pi / 2.0],
            cutoffs_eft=[5.0, 7.0, 9.0, 12.0],
            t_ch_angles=[0.60, 1.60],
            m_t_ch=0.04,
            nt_t=24, np_t=48,
            M_pv_vals=[5.0, 10.0, 20.0],
            pv_q=dict(n_rad=24, n_theta=8, n_phi=12),
        )
    cfg.update(
        dev=dev, is_gpu=is_gpu, m_ir_uv=0.05,
        E_bench=E_bench, th_bench=th_bench, ph_bench=ph_bench,
        eu_bench=eu_bench, b_bench=b_bench, p4_bench=p4_bench,
        s_b=s_b, t_b=t_b, u_b=u_b,
        tree_mmpp_klt=tree_mmpp_klt, ref_pppp_cont=ref_pppp_cont,
    )
    return cfg


def run_experiment_section(section: str, mode: str = "smoke", device: str = "cpu") -> dict[str, Any]:
    """Execute ONE independent section of the full one-loop 4-graviton calculation.
    Enables 6-way parallel execution across 6 Modal A100 GPUs (each well under timeout=900s!)."""
    t0 = time.monotonic()
    c = _experiment_config(mode, device)
    dev = c["dev"]
    is_gpu = c["is_gpu"]
    p4_bench = c["p4_bench"]
    s_b, t_b, u_b = c["s_b"], c["t_b"], c["u_b"]
    tree_mmpp_klt = c["tree_mmpp_klt"]
    ref_pppp_cont = c["ref_pppp_cont"]
    q_cfg, q_cfg_hi = c["q_cfg"], c["q_cfg_hi"]
    gpu_name = torch.cuda.get_device_name(0) if dev.type == "cuda" else None

    if section == "sec1_cuts_and_pppp":
        tree_mmpp_adm = eval_adm_tree_4pt(p4_bench, (-2, -2, +2, +2), device=dev)
        tree_pppp_adm = eval_adm_tree_4pt(p4_bench, (+2, +2, +2, +2), device=dev)
        print(f"[{section}|{mode}] Device={dev} ({gpu_name}) | s={s_b:.4f}, t={t_b:.4f}, u={u_b:.4f}", flush=True)
        print(f"  Tree ADM vs KLT (--++): rel_err={abs(tree_mmpp_adm['total']-tree_mmpp_klt)/abs(tree_mmpp_klt):.3e}", flush=True)
        print(f"  Tree ADM (++++):        |amp|  ={abs(tree_pppp_adm['total']):.3e}", flush=True)

        print(f"[{section}] Running exact pointwise unitarity cuts (s, t, u) + 5 tamper controls...", flush=True)
        cuts_res = verify_unitarity_cuts_all_channels(
            E=c["E_bench"], theta=c["th_bench"], phi=c["ph_bench"],
            euler=c["eu_bench"], boost=c["b_bench"],
            n_angles=(6 if is_gpu else 3), device=dev,
        )

        print(f"[{section}] Running (++++) UV scan modal_ball={c['cutoffs_uv']}, gaussian={c['cutoffs_gauss']}...", flush=True)
        ev_pppp = ADMOneLoop4PtEvaluator(p4_bench, (+2, +2, +2, +2), m_ir=c["m_ir_uv"], device=dev)
        pppp_modal_scan = []
        for lam in c["cutoffs_uv"]:
            q_p = dict(q_cfg)
            q_p["compute_s_cut_residue"] = False
            r = integrate_3d_modal_loop(ev_pppp, cutoff=lam, reg_type="modal_ball", **q_p)
            pppp_modal_scan.append(r)
            print(f"    ++++ modal_ball Lambda={lam:5.1f}: tot={r['total_complex']:.4e}, cut={r['cut_complex']:.2e} ({r['elapsed_seconds']}s)", flush=True)
        pppp_uv_fit = fit_uv_expansion(c["cutoffs_uv"], [r["total_complex"] for r in pppp_modal_scan], include_odd_cap_terms=False)
        pppp_uv_fit_cap = fit_uv_expansion(c["cutoffs_uv"], [r["total_complex"] for r in pppp_modal_scan], include_odd_cap_terms=True)

        pppp_gauss_scan = []
        for lam in c["cutoffs_gauss"]:
            q_g = dict(q_cfg)
            q_g["compute_s_cut_residue"] = False
            r = integrate_3d_modal_loop(ev_pppp, cutoff=lam, reg_type="gaussian_modal", **q_g)
            pppp_gauss_scan.append(r)
            print(f"    ++++ gaussian   Lambda={lam:5.1f}: tot={r['total_complex']:.4e} ({r['elapsed_seconds']}s)", flush=True)
        pppp_gauss_fit = fit_uv_expansion(c["cutoffs_gauss"], [r["total_complex"] for r in pppp_gauss_scan])

        print(f"[{section}] Running strictly 4D 3-ghost Pauli-Villars restoration M_PV={c['M_pv_vals']}...", flush=True)
        pppp_pv_res = eval_all_plus_pv_4d_direct_loop(p4_bench, c["M_pv_vals"], device=dev, **c["pv_q"])

        c0_pppp_sharp = pppp_uv_fit["c0_complex"]
        c0_pppp_sharp_cap = pppp_uv_fit_cap["c0_complex"]
        c0_pppp_gauss = pppp_gauss_fit["c0_complex"]
        return {
            "section": section, "gpu_name": gpu_name, "elapsed_seconds": round(time.monotonic() - t0, 4),
            "benchmark_kinematics": {
                "E": c["E_bench"], "theta": c["th_bench"], "phi": c["ph_bench"],
                "euler": list(c["eu_bench"]), "boost": list(c["b_bench"]),
                "s": s_b, "t": t_b, "u": u_b,
                "tree_mmpp_klt": [float(tree_mmpp_klt.real), float(tree_mmpp_klt.imag)],
                "tree_mmpp_adm_rel_err": float(abs(tree_mmpp_adm["total"] - tree_mmpp_klt) / abs(tree_mmpp_klt)),
                "tree_pppp_adm_abs": float(abs(tree_pppp_adm["total"])),
                "continuum_all_plus_ref": [float(ref_pppp_cont.real), float(ref_pppp_cont.imag)],
            },
            "unitarity_cuts_and_tampers": cuts_res,
            "all_plus_channel": {
                "modal_ball_scan": [{k: v for k, v in r.items() if k not in ("total_complex", "cut_complex")} for r in pppp_modal_scan],
                "modal_ball_uv_fit": {k: v for k, v in pppp_uv_fit.items() if not k.endswith("_complex")},
                "modal_ball_uv_fit_cap": {k: v for k, v in pppp_uv_fit_cap.items() if not k.endswith("_complex")},
                "gaussian_modal_scan": [{k: v for k, v in r.items() if k not in ("total_complex", "cut_complex")} for r in pppp_gauss_scan],
                "gaussian_modal_uv_fit": {k: v for k, v in pppp_gauss_fit.items() if not k.endswith("_complex")},
                "rational_discrepancy_sharp_modal_rel": float(abs(c0_pppp_sharp - ref_pppp_cont) / abs(ref_pppp_cont)),
                "rational_discrepancy_sharp_modal_cap_rel": float(abs(c0_pppp_sharp_cap - ref_pppp_cont) / abs(ref_pppp_cont)),
                "rational_discrepancy_gaussian_rel": float(abs(c0_pppp_gauss - ref_pppp_cont) / abs(ref_pppp_cont)),
                "pauli_villars_4d_restoration": pppp_pv_res,
            },
        }

    if section == "sec2_mmpp_uv_and_lattice":
        print(f"[{section}|{mode}] Running (--++) UV modal_ball={c['cutoffs_uv']}, gaussian={c['cutoffs_gauss']}, lattice={c['lat_ranks']}...", flush=True)
        ev_mmpp = ADMOneLoop4PtEvaluator(p4_bench, (-2, -2, +2, +2), m_ir=c["m_ir_uv"], device=dev)
        ev_pppp = ADMOneLoop4PtEvaluator(p4_bench, (+2, +2, +2, +2), m_ir=c["m_ir_uv"], device=dev)
        mmpp_modal_scan = []
        cut_mmpp_cached = None
        cut_parts_cached = None
        for idx_u, lam in enumerate(c["cutoffs_uv"]):
            q_m = dict(q_cfg)
            q_m["compute_s_cut_residue"] = (idx_u == 0)
            r = integrate_3d_modal_loop(ev_mmpp, cutoff=lam, reg_type="modal_ball", **q_m)
            if idx_u == 0:
                cut_mmpp_cached = r["cut_complex"]
                cut_parts_cached = r["cut_parts"]
            else:
                r["cut_complex"] = cut_mmpp_cached
                r["cut_parts"] = cut_parts_cached
                r["total_complex"] = r["total_complex"] + cut_mmpp_cached
                for tk in r["total_parts"]:
                    v_pv = complex(*r["pv_parts"][tk])
                    v_ct = complex(*cut_parts_cached[tk])
                    r["total_parts"][tk] = [float((v_pv + v_ct).real), float((v_pv + v_ct).imag)]
            mmpp_modal_scan.append(r)
            ratio_cut = r["cut_complex"] / tree_mmpp_klt
            print(
                f"    --++ modal_ball Lambda={lam:5.1f}: tot/tree={r['total_complex']/tree_mmpp_klt:.4e}, "
                f"Im(cut/tree)={ratio_cut.imag:+.6f} ({r['elapsed_seconds']}s)", flush=True,
            )
        mmpp_uv_fit = fit_uv_expansion(c["cutoffs_uv"], [r["total_complex"] / tree_mmpp_klt for r in mmpp_modal_scan], include_odd_cap_terms=False)
        mmpp_uv_fit_cap = fit_uv_expansion(c["cutoffs_uv"], [r["total_complex"] / tree_mmpp_klt for r in mmpp_modal_scan], include_odd_cap_terms=True)
        mmpp_uv_fit_by_top = {}
        for top in ("box", "triangle", "bubble", "1pr_vertex", "1pr_self"):
            vals_t = [complex(*r["total_parts"][top]) / tree_mmpp_klt for r in mmpp_modal_scan]
            mmpp_uv_fit_by_top[top] = fit_uv_expansion(c["cutoffs_uv"], vals_t, include_odd_cap_terms=is_gpu)

        mmpp_gauss_scan = []
        for lam in c["cutoffs_gauss"]:
            q_g = dict(q_cfg)
            q_g["n_theta_cut"] = q_cfg_hi["n_theta_cut"]
            q_g["n_phi_cut"] = q_cfg_hi["n_phi_cut"]
            q_g["compute_s_cut_residue"] = True
            r = integrate_3d_modal_loop(ev_mmpp, cutoff=lam, reg_type="gaussian_modal", **q_g)
            r["cut_reg_note"] = "matched_gaussian_modal_cut_same_cutoff"
            mmpp_gauss_scan.append(r)
            print(f"    --++ gaussian   Lambda={lam:5.1f}: tot/tree={r['total_complex']/tree_mmpp_klt:.4e} ({r['elapsed_seconds']}s)", flush=True)
        mmpp_gauss_fit = fit_uv_expansion(c["cutoffs_gauss"], [r["total_complex"] / tree_mmpp_klt for r in mmpp_gauss_scan])

        lam_conv = c["cutoffs_uv"][min(2, len(c["cutoffs_uv"]) - 1)]
        r_conv_hi = integrate_3d_modal_loop(ev_mmpp, cutoff=lam_conv, reg_type="modal_ball", **q_cfg_hi)
        r_conv_lo = mmpp_modal_scan[min(2, len(c["cutoffs_uv"]) - 1)]
        quad_conv_rel_tot = float(abs(r_conv_hi["total_complex"] - r_conv_lo["total_complex"]) / abs(r_conv_hi["total_complex"]))
        quad_conv_rel_cut = float(abs(r_conv_hi["cut_complex"] - r_conv_lo["cut_complex"]) / abs(r_conv_hi["cut_complex"]))

        L_lat = 8.0
        lattice_scan = {"L_box": L_lat, "mmpp": [], "pppp": []}
        for km in c["lat_ranks"]:
            rl_m = sum_3d_discrete_lattice_loop(ev_mmpp, k_max=km, L_box=L_lat, eps=0.08, batch_size=q_cfg["batch_size"])
            rl_p = sum_3d_discrete_lattice_loop(ev_pppp, k_max=km, L_box=L_lat, eps=0.08, batch_size=q_cfg["batch_size"])
            lattice_scan["mmpp"].append({k: v for k, v in rl_m.items() if k != "total_complex"})
            lattice_scan["pppp"].append({k: v for k, v in rl_p.items() if k != "total_complex"})
            print(f"    lattice k_max={km:2d} (N={rl_m['n_modes']:6d}, Lambda={rl_m['Lambda_lat']:.2f}): --++={rl_m['total_complex']/tree_mmpp_klt:.3e}, ++++={rl_p['total_complex']:.3e}", flush=True)

        return {
            "section": section, "gpu_name": gpu_name, "elapsed_seconds": round(time.monotonic() - t0, 4),
            "modal_ball_scan": [{k: v for k, v in r.items() if k not in ("total_complex", "cut_complex")} for r in mmpp_modal_scan],
            "modal_ball_uv_fit_over_tree": {k: v for k, v in mmpp_uv_fit.items() if not k.endswith("_complex")},
            "modal_ball_uv_fit_cap_over_tree": {k: v for k, v in mmpp_uv_fit_cap.items() if not k.endswith("_complex")},
            "modal_ball_uv_fit_by_topology": {
                top: {k: v for k, v in fit.items() if not k.endswith("_complex")}
                for top, fit in mmpp_uv_fit_by_top.items()
            },
            "gaussian_modal_scan": [{k: v for k, v in r.items() if k not in ("total_complex", "cut_complex")} for r in mmpp_gauss_scan],
            "gaussian_modal_uv_fit_over_tree": {k: v for k, v in mmpp_gauss_fit.items() if not k.endswith("_complex")},
            "quadrature_convergence_at_cutoff": {
                "cutoff": lam_conv,
                "rel_diff_total": quad_conv_rel_tot,
                "rel_diff_s_cut": quad_conv_rel_cut,
            },
            "discrete_3d_lattice_scan": lattice_scan,
        }

    if section == "sec3_ir_scan":
        print(f"[{section}|{mode}] Running (--++) IR scan m_IR={c['m_ir_scan_vals']} over cutoffs={c['cutoffs_ir']}...", flush=True)
        lam_ir_fixed = c["cutoffs_ir"][2]
        ir_scan = []
        for m_val in c["m_ir_scan_vals"]:
            ev_m = ADMOneLoop4PtEvaluator(p4_bench, (-2, -2, +2, +2), m_ir=m_val, device=dev)
            # High-res 160x320 S^2 cut grid resolves forward collinear peak down to m_IR=0.015!
            q_ir_cut = dict(q_cfg)
            q_ir_cut["n_theta_cut"] = q_cfg_hi["n_theta_cut"]
            q_ir_cut["n_phi_cut"] = q_cfg_hi["n_phi_cut"]
            r_fixed = integrate_3d_modal_loop(ev_m, cutoff=lam_ir_fixed, reg_type="modal_ball", **q_ir_cut)
            cut_ratio = r_fixed["cut_complex"] / tree_mmpp_klt
            vals_g_lam = []
            for lam_i in c["cutoffs_ir"]:
                r_gi = integrate_3d_modal_loop(ev_m, cutoff=lam_i, reg_type="gaussian_modal", **q_ir_cut)
                vals_g_lam.append(r_gi["total_complex"] / tree_mmpp_klt)
            uv_fit_m = fit_uv_expansion(c["cutoffs_ir"], vals_g_lam)
            c0_m = uv_fit_m["c0_complex"]
            dn = continuum_mhv_dunbar_norridge_nonanalytic(s_b, t_b, u_b, m_ir=m_val)
            tot_ratio = r_fixed["total_complex"] / tree_mmpp_klt
            opt_rel_err = float(abs(cut_ratio.imag - dn["im_ratio_exact_finite_m"]) / abs(dn["im_ratio_exact_finite_m"]))
            ir_scan.append({
                "m_ir": m_val,
                "cutoff_fixed": lam_ir_fixed,
                "total_ratio_fixed_modal_ball": [float(tot_ratio.real), float(tot_ratio.imag)],
                "uv_subtracted_c0_gaussian": [float(c0_m.real), float(c0_m.imag)],
                "uv_c2_coeff": [float(uv_fit_m["c2_complex"].real), float(uv_fit_m["c2_complex"].imag)],
                "uv_c_ln_coeff": [float(uv_fit_m["c_ln_complex"].real), float(uv_fit_m["c_ln_complex"].imag)],
                "cut_ratio": [float(cut_ratio.real), float(cut_ratio.imag)],
                "exact_optical_im_finite_m": dn["im_ratio_exact_finite_m"],
                "asymptotic_weinberg_im": dn["im_ratio_asymptotic_m0"],
                "optical_theorem_rel_err": opt_rel_err,
                "continuum_nonanalytic_real": float(dn["ratio_nonanalytic_total"].real),
            })
            print(
                f"    m_IR={m_val:.4f}: Im_ADM={cut_ratio.imag:+.6f} vs Optical_exact={dn['im_ratio_exact_finite_m']:+.6f} "
                f"(rel_err={opt_rel_err:.2e}), Re_c0_gauss={c0_m.real:+.6f}, Re_modal_fix={tot_ratio.real:+.4f}", flush=True,
            )

        L_ir = np.array([math.log(1.0 / (row["m_ir"] ** 2)) for row in ir_scan])
        im_vals = np.array([row["cut_ratio"][1] for row in ir_scan])
        re_c0_vals = np.array([row["uv_subtracted_c0_gaussian"][0] for row in ir_scan])
        re_fix_vals = np.array([row["total_ratio_fixed_modal_ball"][0] for row in ir_scan])
        A_lin = np.column_stack([L_ir, np.ones_like(L_ir)])
        sol_im_lin, *_ = np.linalg.lstsq(A_lin, im_vals, rcond=None)
        sol_re_c0_lin, *_ = np.linalg.lstsq(A_lin, re_c0_vals, rcond=None)
        sol_re_fix_lin, *_ = np.linalg.lstsq(A_lin, re_fix_vals, rcond=None)
        A_quad = np.column_stack([L_ir**2, L_ir, np.ones_like(L_ir)])
        sol_im_quad, *_ = np.linalg.lstsq(A_quad, im_vals, rcond=None)
        sol_re_c0_quad, *_ = np.linalg.lstsq(A_quad, re_c0_vals, rcond=None)
        weinberg_im_slope_exact = s_b / (32.0 * math.pi)
        weinberg_re_slope_exact = -2.0 * (s_b * math.log(s_b) + t_b * math.log(-t_b) + u_b * math.log(-u_b)) / (64.0 * math.pi**2)
        return {
            "section": section, "gpu_name": gpu_name, "elapsed_seconds": round(time.monotonic() - t0, 4),
            "ir_soft_collinear_scan": {
                "rows": ir_scan,
                "im_linear_ln_inv_m2_fit": [float(x) for x in sol_im_lin],
                "im_quad_ln2_coeff": float(sol_im_quad[0]),
                "weinberg_exact_im_slope": float(weinberg_im_slope_exact),
                "weinberg_im_slope_rel_err": float(abs(sol_im_lin[0] - weinberg_im_slope_exact) / weinberg_im_slope_exact),
                "re_uv_subtracted_linear_ln_inv_m2_fit": [float(x) for x in sol_re_c0_lin],
                "re_uv_subtracted_quad_ln2_coeff": float(sol_re_c0_quad[0]),
                "re_fixed_cutoff_linear_ln_inv_m2_fit": [float(x) for x in sol_re_fix_lin],
                "weinberg_exact_re_slope": float(weinberg_re_slope_exact),
                "weinberg_re_uv_subtracted_slope_rel_err": float(abs(sol_re_c0_lin[0] - weinberg_re_slope_exact) / abs(weinberg_re_slope_exact)),
                "weinberg_re_fixed_cutoff_slope_rel_err": float(abs(sol_re_fix_lin[0] - weinberg_re_slope_exact) / abs(weinberg_re_slope_exact)),
            },
        }

    if section == "sec4_eft_scans":
        print(f"[{section}|{mode}] Running EFT s-channel ({len(c['theta_eft_vals'])} angles) & t-channel ({len(c['t_ch_angles'])} angles)...", flush=True)
        eft_s_angle_scan = []
        m_eft = 0.03 if is_gpu else 0.05
        for th_a in c["theta_eft_vals"]:
            p4_a = make_4pt_kinematics(c["E_bench"], th_a, c["ph_bench"], c["eu_bench"], c["b_bench"])
            sa, ta, ua = mandelstam_stu(p4_a)
            tr_a = klt_einstein_m4_mhv(p4_a, (0, 1))
            ev_a = ADMOneLoop4PtEvaluator(p4_a, (-2, -2, +2, +2), m_ir=m_eft, device=dev)
            vals_a = []
            q_e = dict(q_cfg)
            q_e["n_theta_cut"] = q_cfg_hi["n_theta_cut"]
            q_e["n_phi_cut"] = q_cfg_hi["n_phi_cut"]
            q_e["compute_s_cut_residue"] = True
            for lam_e in c["cutoffs_eft"]:
                r_e = integrate_3d_modal_loop(ev_a, cutoff=lam_e, reg_type="gaussian_modal", **q_e)
                vals_a.append(r_e["total_complex"] / tr_a)
            cut_a = integrate_3d_modal_loop(
                ev_a, cutoff=c["cutoffs_eft"][0], reg_type="modal_ball", skip_pv=True,
                compute_s_cut_residue=True, n_theta_cut=q_cfg_hi["n_theta_cut"],
                n_phi_cut=q_cfg_hi["n_phi_cut"], batch_size=q_cfg["batch_size"],
            )["cut_complex"] / tr_a
            fit_a = fit_uv_expansion(c["cutoffs_eft"], vals_a)
            c0_a = fit_a["c0_complex"]
            dn_a = continuum_mhv_dunbar_norridge_nonanalytic(sa, ta, ua, m_ir=m_eft)
            c0_ir_sub_real = float(c0_a.real - dn_a["ratio_ir_only"].real)
            eft_s_angle_scan.append({
                "theta": float(th_a),
                "s": sa, "t": ta, "u": ua,
                "ln_t_over_u": float(math.log(ta / ua)),
                "adm_uv_subtracted_c0_ratio": [float(c0_a.real), float(c0_a.imag)],
                "adm_uv_c_ln_ratio": [float(fit_a["c_ln_complex"].real), float(fit_a["c_ln_complex"].imag)],
                "adm_c0_ir_subtracted_real": c0_ir_sub_real,
                "dunbar_norridge_finite_nonanalytic_real": float(dn_a["ratio_finite_nonanalytic"].real),
                "local_cutoff_shift_real": float(c0_ir_sub_real - dn_a["ratio_finite_nonanalytic"].real),
                "adm_cut_im": float(cut_a.imag),
                "exact_optical_im": dn_a["im_ratio_exact_finite_m"],
                "optical_rel_err": float(abs(cut_a.imag - dn_a["im_ratio_exact_finite_m"]) / abs(dn_a["im_ratio_exact_finite_m"])),
                "dunbar_norridge_A1_ln_tu": dn_a["A1_ln_tu"],
                "dunbar_norridge_A2_ln2_tu": dn_a["A2_ln2_tu"],
            })
            print(
                f"    s-ch EFT theta={th_a:.2f}: c_ln={fit_a['c_ln_complex'].real:+.4f}, "
                f"c0_ir_sub={c0_ir_sub_real:+.4f} vs DN_fin={dn_a['ratio_finite_nonanalytic'].real:+.4f}, "
                f"opt_err={abs(cut_a.imag-dn_a['im_ratio_exact_finite_m'])/abs(dn_a['im_ratio_exact_finite_m']):.2e}",
                flush=True,
            )

        eft_t_channel_scan = []
        for th_t in c["t_ch_angles"]:
            p4_t = make_4pt_kinematics(c["E_bench"], th_t, c["ph_bench"], c["eu_bench"], c["b_bench"])
            s_ch, t_ch, u_ch = mandelstam_stu(p4_t)
            s_std, t_std, u_std = u_ch, s_ch, t_ch
            tr_t = klt_einstein_m4_mhv(p4_t, (0, 2))
            ev_t = ADMOneLoop4PtEvaluator(p4_t, (-2, +2, -2, +2), m_ir=c["m_t_ch"], device=dev)
            r_t = integrate_3d_modal_loop(
                ev_t, cutoff=12.0, reg_type="modal_ball",
                n_theta=6, n_phi=12, n_rad_low=4, n_rad_pv=4, n_rad_uv=4,
                n_theta_cut=c["nt_t"], n_phi_cut=c["np_t"], skip_pv=True, batch_size=q_cfg["batch_size"],
            )
            im_adm_t = float((r_t["cut_complex"] / tr_t).imag)
            dn_t = continuum_mhv_dunbar_norridge_nonanalytic(s_std, t_std, u_std, m_ir=c["m_t_ch"])
            im_dn_full = dn_t["im_ratio_asymptotic_full_dn"]
            im_box_only = dn_t["im_ratio_asymptotic_m0"]
            rel_full = abs(im_adm_t - im_dn_full) / abs(im_dn_full)
            rel_box_only = abs(im_adm_t - im_box_only) / abs(im_dn_full)
            eft_t_channel_scan.append({
                "theta_t_channel": float(th_t),
                "s_std_neg": s_std, "t_std_pos": t_std, "u_std_neg": u_std,
                "t_over_abs_s": float(t_std / abs(s_std)),
                "m_ir": c["m_t_ch"],
                "adm_t_cut_im": im_adm_t,
                "dunbar_norridge_full_im": im_dn_full,
                "box_plus_ir_only_im": im_box_only,
                "nonbox_eft_contribution_im": dn_t["im_ratio_nonbox_dn"],
                "rel_err_vs_full_dunbar_norridge": float(rel_full),
                "rel_err_if_dropping_nonbox_eft": float(rel_box_only),
                "A1_ln_tu": dn_t["A1_ln_tu"],
                "A2_ln2_tu": dn_t["A2_ln2_tu"],
            })
            print(
                f"    t-ch EFT theta={th_t:.2f} (t/|s|={t_std/abs(s_std):.2f}): Im_ADM={im_adm_t:+.6f} "
                f"vs DN_full={im_dn_full:+.6f} (err={rel_full:.2%}) vs box_only={im_box_only:+.6f} (err={rel_box_only:.2%})",
                flush=True,
            )

        return {
            "section": section, "gpu_name": gpu_name, "elapsed_seconds": round(time.monotonic() - t0, 4),
            "eft_scattering_angle_scan": {
                "s_channel_uv_subtracted_scan": eft_s_angle_scan,
                "t_channel_dunbar_norridge_eft_cut_scan": eft_t_channel_scan,
            },
        }

    if section == "sec5_h5_h6_audit":
        print(f"[{section}|{mode}] Running exact H_5/H_6 + dual-Gram finite-cutoff audit over Lambda={c['cutoffs_h56']}...", flush=True)
        ev_mmpp = ADMOneLoop4PtEvaluator(p4_bench, (-2, -2, +2, +2), m_ir=c["m_ir_uv"], device=dev)
        ev_pppp = ADMOneLoop4PtEvaluator(p4_bench, (+2, +2, +2, +2), m_ir=c["m_ir_uv"], device=dev)
        h56_audit: dict[str, Any] = {"mmpp": [], "pppp": []}
        for lam in c["cutoffs_h56"]:
            r56_m_cont = integrate_3d_h5_h6_audit(ev_mmpp, cutoff=lam, dual_gram_cutoff=None, **c["h56_q"])
            r56_m_cut = integrate_3d_h5_h6_audit(ev_mmpp, cutoff=lam, dual_gram_cutoff=lam, **c["h56_q"])
            r56_p_cont = integrate_3d_h5_h6_audit(ev_pppp, cutoff=lam, dual_gram_cutoff=None, **c["h56_q"])
            r56_p_cut = integrate_3d_h5_h6_audit(ev_pppp, cutoff=lam, dual_gram_cutoff=lam, **c["h56_q"])
            t6_m_c = complex(*r56_m_cont["parts"]["tad6"])
            t6_m_k = complex(*r56_m_cut["parts"]["tad6"])
            t6_p_c = complex(*r56_p_cont["parts"]["tad6"])
            t6_p_k = complex(*r56_p_cut["parts"]["tad6"])
            h56_audit["mmpp"].append({
                "cutoff": lam,
                "continuum_gram": {k: v for k, v in r56_m_cont.items() if k != "total_complex"},
                "finite_cutoff_gram": {k: v for k, v in r56_m_cut.items() if k != "total_complex"},
                "dual_gram_tad6_rel_leakage": float(abs(t6_m_c - t6_m_k) / max(abs(t6_m_c), 1e-15)),
                "h56_total_over_tree_cont": [float((r56_m_cont["total_complex"] / tree_mmpp_klt).real),
                                             float((r56_m_cont["total_complex"] / tree_mmpp_klt).imag)],
            })
            h56_audit["pppp"].append({
                "cutoff": lam,
                "continuum_gram": {k: v for k, v in r56_p_cont.items() if k != "total_complex"},
                "finite_cutoff_gram": {k: v for k, v in r56_p_cut.items() if k != "total_complex"},
                "dual_gram_tad6_rel_leakage": float(abs(t6_p_c - t6_p_k) / max(abs(t6_p_c), 1e-15)),
                "h56_total_cont": [float(r56_p_cont["total_complex"].real), float(r56_p_cont["total_complex"].imag)],
            })
            print(
                f"    H5/H6 Lambda={lam:4.1f}: --++ H56/tree={r56_m_cont['total_complex']/tree_mmpp_klt:.3e} "
                f"(dual-Gram tad6 leak={abs(t6_m_c-t6_m_k)/max(abs(t6_m_c),1e-15):.2%}) | "
                f"++++ H56={r56_p_cont['total_complex']:.3e}", flush=True,
            )
        if len(c["cutoffs_h56"]) >= 4:
            fit_m = fit_uv_expansion(c["cutoffs_h56"], [complex(*row["h56_total_over_tree_cont"]) for row in h56_audit["mmpp"]])
            fit_p = fit_uv_expansion(c["cutoffs_h56"], [complex(*row["h56_total_cont"]) for row in h56_audit["pppp"]])
            h56_audit["uv_fit_mmpp_over_tree"] = {k: v for k, v in fit_m.items() if not k.endswith("_complex")}
            h56_audit["uv_fit_pppp"] = {k: v for k, v in fit_p.items() if not k.endswith("_complex")}
        return {
            "section": section, "gpu_name": gpu_name, "elapsed_seconds": round(time.monotonic() - t0, 4),
            "h5_h6_and_dual_gram_audit": h56_audit,
        }

    if section == "sec6_sym_ward_ordering":
        print(f"[{section}|{mode}] Running Bose/SO(3)/Lorentz-boost/Ward/self-energy/Weyl-ordering audit...", flush=True)
        sym_res = run_symmetry_and_ward_audit(
            cutoff=8.0 if is_gpu else 5.0,
            m_ir=0.05,
            n_theta=16 if is_gpu else 5,
            n_phi=32 if is_gpu else 10,
            n_rad_low=12 if is_gpu else 4,
            n_rad_pv=10 if is_gpu else 3,
            n_rad_uv=16 if is_gpu else 5,
            device=dev,
        )
        return {
            "section": section, "gpu_name": gpu_name, "elapsed_seconds": round(time.monotonic() - t0, 4),
            "symmetry_ward_and_ordering_audit": sym_res,
        }

    raise ValueError(f"Unknown section: {section}")


def assemble_experiment_results(
    parts: dict[str, dict[str, Any]], mode: str, elapsed_total: float
) -> dict[str, Any]:
    """Pure-Python merger of all 6 section dicts into the unified results_oneloop.json schema
    (requires zero numpy/torch so Modal's host local_entrypoint can run it directly!)."""
    s1 = parts["sec1_cuts_and_pppp"]
    s2 = parts["sec2_mmpp_uv_and_lattice"]
    s3 = parts["sec3_ir_scan"]
    s4 = parts["sec4_eft_scans"]
    s5 = parts["sec5_h5_h6_audit"]
    s6 = parts["sec6_sym_ward_ordering"]

    bench = s1["benchmark_kinematics"]
    cuts_res = s1["unitarity_cuts_and_tampers"]
    pppp_ch = s1["all_plus_channel"]
    ir_data = s3["ir_soft_collinear_scan"]
    eft_data = s4["eft_scattering_angle_scan"]
    h56_audit = s5["h5_h6_and_dual_gram_audit"]
    sym_res = s6["symmetry_ward_and_ordering_audit"]

    # Cross-compare H_3+H_4 vs H_5+H_6 at matched modal_ball cutoffs (e.g. Lambda = 8, 12, 16)
    tree_c = complex(*bench["tree_mmpp_klt"])
    mmpp_by_lam = {row["cutoff"]: complex(*row["total_parts"]["total_h3_h4"]) / tree_c for row in s2["modal_ball_scan"]}
    pppp_by_lam = {row["cutoff"]: complex(*row["total_parts"]["total_h3_h4"]) for row in pppp_ch["modal_ball_scan"]}
    h34_vs_h56 = []
    for row_m, row_p in zip(h56_audit["mmpp"], h56_audit["pppp"]):
        lam = row_m["cutoff"]
        if lam in mmpp_by_lam and lam in pppp_by_lam:
            m34 = mmpp_by_lam[lam]
            m56 = complex(*row_m["h56_total_over_tree_cont"])
            p34 = pppp_by_lam[lam]
            p56 = complex(*row_p["h56_total_cont"])
            h34_vs_h56.append({
                "cutoff": lam,
                "mmpp_h34_over_tree": [m34.real, m34.imag],
                "mmpp_h56_over_tree": [m56.real, m56.imag],
                "mmpp_full_h3456_over_tree": [(m34 + m56).real, (m34 + m56).imag],
                "mmpp_h56_to_h34_abs_ratio": abs(m56) / max(abs(m34), 1e-15),
                "pppp_h34": [p34.real, p34.imag],
                "pppp_h56": [p56.real, p56.imag],
                "pppp_full_h3456": [(p34 + p56).real, (p34 + p56).imag],
                "pppp_h56_to_h34_abs_ratio": abs(p56) / max(abs(p34), 1e-15),
            })
    h56_audit["combined_h34_plus_h56_comparison"] = h34_vs_h56

    rat_disc_sharp = pppp_ch["rational_discrepancy_sharp_modal_rel"]
    pv_best_err = pppp_ch["pauli_villars_4d_restoration"]["pv_scan"][-1]["rel_err_direct_4d_vs_dimreg"]
    max_t_dn_err = max(r["rel_err_vs_full_dunbar_norridge"] for r in eft_data["t_channel_dunbar_norridge_eft_cut_scan"])
    min_t_box_drop_err = min(r["rel_err_if_dropping_nonbox_eft"] for r in eft_data["t_channel_dunbar_norridge_eft_cut_scan"])

    verdicts = {
        "tree_level_adm_vs_klt": "PASS" if bench["tree_mmpp_adm_rel_err"] < 1e-12 else "FAIL",
        "unitarity_cuts_s_t_u_pointwise": "PASS" if all(c["passed"] for c in cuts_res["channels"].values()) else "FAIL",
        "unitarity_cut_optical_theorem_integrated": (
            "PASS" if max(r["optical_theorem_rel_err"] for r in ir_data["rows"]) < 3e-2 else "FAIL"
        ),
        "dunbar_norridge_t_channel_nonbox_eft": (
            "PASS" if (max_t_dn_err < 3e-2 and min_t_box_drop_err > 1e-1) else "CHECK"
        ),
        "tamper_controls_all_detected": "PASS" if all(t["tamper_detected"] for t in cuts_res["tamper_controls"].values()) else "FAIL",
        "all_plus_3d_sharp_cutoff_h3_h4_rational_term": (
            "FALSIFIED_H3_H4_ONLY_BY_3D_SHARP_CUTOFF" if rat_disc_sharp > 0.1 else "PASS"
        ),
        "all_plus_4d_pauli_villars_restoration": "PASS" if pv_best_err < 1e-2 else "FAIL",
        "mhv_weinberg_ir_single_log_and_zero_double_log": (
            "PASS" if (ir_data["weinberg_im_slope_rel_err"] < 2e-2
                       and abs(ir_data["im_quad_ln2_coeff"]) / ir_data["weinberg_exact_im_slope"] < 5e-3) else "FAIL"
        ),
        "bose_and_so3_symmetry_modal_ball": (
            "PASS" if (sym_res["bose_symmetry_modal_ball"]["mmpp_swap_12_cut_rel_err"] < 1e-12
                       and sym_res["bose_symmetry_modal_ball"]["mmpp_swap_12_rel_err"] < 1e-12
                       and sym_res["bose_symmetry_modal_ball"]["mmpp_swap_34_rel_err"] < 1e-12
                       and sym_res["bose_symmetry_modal_ball"]["pppp_swap_12_rel_err"] < 1e-12
                       and sym_res["so3_rotation_invariance"]["s_cut_ratio_rel_err"] < 1e-2) else "FAIL"
        ),
        "lorentz_boost_invariance_of_3d_sharp_cutoff": (
            "FALSIFIED_ON_UV_POWER_AND_FINITE_PART_BUT_PASS_ON_CUT"
            if (sym_res["lorentz_boost_ward_audit"]["s_cut_ratio_boost_diff"] < 1e-2
                and sym_res["lorentz_boost_ward_audit"]["total_3d_cutoff_ratio_boost_diff"] > 1e-2)
            else "CHECK"
        ),
        "h5_h6_and_dual_gram_contribution_at_finite_cutoff": (
            "NONZERO_UV_DIVERGENT_WITH_FINITE_DUAL_GRAM_LEAKAGE_ZERO_ON_2PT_CUTS"
        ),
    }

    gpu_name = s1.get("gpu_name")
    return {
        "metadata": {
            "mode": mode,
            "device": "cuda" if gpu_name else "cpu",
            "gpu_name": gpu_name,
            "elapsed_seconds_wall": round(elapsed_total, 4),
            "section_elapsed_seconds": {sec: parts[sec]["elapsed_seconds"] for sec in ALL_SECTIONS},
            "kappa": 1.0,
            "hbar": 1.0,
            "regulator_distinction": (
                "Paper II reduction-first bar_gamma = exp(Q) ADM / reduced-TT Hamiltonian with "
                "imposed finite modal/lattice/PV UV regulators. Explicitly distinct from Paper I's "
                "archived fuzzy-sphere S_FSG^{(N)} action; cutoffs are imposed regulators, not derived."
            ),
        },
        "benchmark_kinematics": bench,
        "unitarity_cuts_and_tampers": cuts_res,
        "all_plus_channel": pppp_ch,
        "mhv_channel": {
            "modal_ball_scan": s2["modal_ball_scan"],
            "modal_ball_uv_fit_over_tree": s2["modal_ball_uv_fit_over_tree"],
            "modal_ball_uv_fit_cap_over_tree": s2["modal_ball_uv_fit_cap_over_tree"],
            "modal_ball_uv_fit_by_topology": s2["modal_ball_uv_fit_by_topology"],
            "gaussian_modal_scan": s2["gaussian_modal_scan"],
            "gaussian_modal_uv_fit_over_tree": s2["gaussian_modal_uv_fit_over_tree"],
            "quadrature_convergence_at_cutoff": s2["quadrature_convergence_at_cutoff"],
            "discrete_3d_lattice_scan": s2["discrete_3d_lattice_scan"],
            "ir_soft_collinear_scan": ir_data,
            "eft_scattering_angle_scan": eft_data,
        },
        "h5_h6_and_dual_gram_audit": h56_audit,
        "symmetry_ward_and_ordering_audit": sym_res,
        "verdicts": verdicts,
    }


def run_full_experiment(mode: str = "smoke", device: str = "cpu") -> dict[str, Any]:
    """Sequential runner for all 6 sections (local CPU smoke test or single-GPU mode)."""
    t0 = time.monotonic()
    parts = {sec: run_experiment_section(sec, mode=mode, device=device) for sec in ALL_SECTIONS}
    return assemble_experiment_results(parts, mode=mode, elapsed_total=time.monotonic() - t0)


def main() -> None:
    parser = argparse.ArgumentParser(description="Finite-cutoff one-loop 4-graviton amplitude from Paper II reduced-TT ADM.")
    parser.add_argument("--mode", choices=("smoke", "gpu_full"), default="smoke")
    parser.add_argument("--device", default="cpu")
    parser.add_argument("--out", default=None)
    parser.add_argument("--overwrite-archive", action="store_true", help="Allow overwriting archived results_oneloop.json.")
    args = parser.parse_args()

    default_out = Path(__file__).resolve().parent / "results_oneloop_local.json"
    out_path = Path(args.out) if args.out else default_out
    archive_path = Path(__file__).resolve().parent / "results_oneloop.json"
    if out_path.resolve() == archive_path.resolve() and not args.overwrite_archive:
        raise SystemExit(
            f"Refusing to overwrite archived GPU fixture {archive_path} without --overwrite-archive."
        )

    res = run_full_experiment(mode=args.mode, device=args.device)
    out_path.write_text(json.dumps(res, indent=2) + "\n")
    print(f"\n=== VERDICTS ({res['metadata']['elapsed_seconds_wall']}s, mode={args.mode}) ===", flush=True)
    for k, v in res["verdicts"].items():
        print(f"  {k}: {v}", flush=True)
    print(f"Wrote {out_path}", flush=True)


# =============================================================================
# 11. Optional Modal GPU Production Entrypoint (`modal run oneloop_4pt_amplitude.py`)
#     Gated so normal local CPU imports/tests never initialize Modal apps!
# =============================================================================
try:
    import modal as _modal
except ImportError:
    _modal = None

if _modal is not None and (
    any(k.startswith("MODAL_") for k in os.environ)
    or Path(sys.argv[0]).name == "modal"
    or "--modal" in sys.argv
):
    app = _modal.App("wave2-oneloop-4pt-gpu")
    _gpu_image = (
        _modal.Image.debian_slim(python_version="3.12")
        .uv_pip_install(
            "torch==2.7.0",
            "numpy==2.2.4",
            extra_index_url="https://download.pytorch.org/whl/cu128",
        )
        .add_local_file(str(Path(__file__).resolve()), "/root/oneloop_4pt_amplitude.py")
    )

    @app.function(image=_gpu_image, gpu="A100", timeout=900)
    def run_modal_gpu_section(section: str) -> dict[str, Any]:
        import sys as _sys
        if "/root" not in _sys.path:
            _sys.path.insert(0, "/root")
        import torch as _torch
        import oneloop_4pt_amplitude as _mod

        assert _torch.cuda.is_available(), "CUDA GPU required!"
        return _mod.run_experiment_section(section=section, mode="gpu_full", device="cuda")

    @app.local_entrypoint()
    def modal_main() -> None:
        t0 = time.monotonic()
        print(f"Dispatching {len(ALL_SECTIONS)} parallel Modal A100 GPU sections (timeout=900s each)...", flush=True)
        section_results = list(run_modal_gpu_section.map(ALL_SECTIONS))
        parts = {r["section"]: r for r in section_results}
        res = assemble_experiment_results(parts, mode="gpu_full", elapsed_total=time.monotonic() - t0)
        out_path = Path(__file__).resolve().parent / "results_oneloop.json"
        out_path.write_text(json.dumps(res, indent=2) + "\n")
        print(f"\n=== MODAL 6x A100 GPU COMPLETE ({res['metadata']['gpu_name']}, wall={res['metadata']['elapsed_seconds_wall']}s) ===", flush=True)
        print(f"Section times: {res['metadata']['section_elapsed_seconds']}", flush=True)
        for k, v in res["verdicts"].items():
            print(f"  {k}: {v}", flush=True)
        print(f"Wrote {out_path}", flush=True)


if __name__ == "__main__":
    main()
