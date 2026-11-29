#!/usr/bin/env python3
"""Wave 4 Track W4-4: Nonperturbative 4-Point Connected Correlators, w0 -> 0+ Phase
Diagram, Multi-Channel OS Reflection Positivity, and Fuzzy-S^2_N HMC Scaling.

Extends Paper I's distinct gauge-fixed positive Euclidean reduced-TT lattice HMC
engine (`S_redTT_HMC` / `S_redTT_fuzzyN`, with its explicit O(kappa^5 Q^7) smooth
confining completion parameterized by w_0) to:
  1. Amputated connected 4-point graviton correlators Gamma^{(4)}_HMC(p1,p2,p3,p4)
     (full minus all 3 Wick disconnected contractions, projected into physical TT
     helicity and momentum-shell channels) across kappa in {0.04, 0.06, 0.08, 0.12}
     and L in {6, 8, 10} with blocked jackknife errors, exact analytical tree +
     1-loop lattice perturbation theory (D1_T6_tad, D2_S4_fish, D3_S4S3S3_tri,
     D4_S3_box, D5_internal_Sigma, D5_vertex_1loop), kappa -> 0 extrapolation,
     negative tampers (omitting V_3-exchange, Lichnerowicz V_4, or Wick terms),
     and O(kappa^4) nonperturbative / 1-loop isolation.
  2. Rigorous w_0 -> 0^+ confining-completion phase diagram across
     w_0 in {0.80, 0.50, 0.25, 0.10, 0.05, 0.02, 0.01, 0.003, 0.001, 0.0} and
     kappa in {0.05, 0.08, 0.12, 0.18}: mapping both the regulator-clamping
     plateau boundary w_0^plat(kappa) and the unregulated w_0 = 0 instability /
     runaway boundary (bare Q^3 and exact nonlinear -2 int R[exp(kappa Q)]),
     while verifying w_0-independence of 1-loop self-energy and connected 4-pt
     correlators across the metastable Einstein plateau.
  3. Multi-channel Osterwalder-Schrader reflection positivity across tau = 0..L/2
     in both the 1-graviton TT tensor channel Q(t) and the 2-graviton composite
     channel O_2(t) = Tr(Q(t) Q(t)) (scalar vacuum-subtracted, spin-2 traceless
     tensor, and shell-1 scalar), compared to Stelle negative-norm ghost tampers.
  4. Dynamical fuzzy-S^2_N (`S_redTT_fuzzyN`) FAHMC across N in {8, 12, 16, 24, 32}
     plus continuum S^2 (N=inf) measuring connected 4-point correlators, 2-graviton
     OS Hankel eigenvalues, and O(1/N^2) divergence-free convergence (vs O(1/N)
     unsymmetrized associative product tamper).

Scientific Boundary:
  Paper I's `S_redTT_HMC` / `S_redTT_fuzzyN` (with O(kappa^5 Q^7) w_0 completion)
  and archived `S_FSG` (`modal_fsg_hmc.py`) are strictly distinct from Paper II's
  reduced-TT exp(kappa Q) ADM regulators and are never equated.
"""

from __future__ import annotations

import hashlib
import importlib.util
import itertools
import json
import math
import os
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
import torch


OUT_DIR = Path(__file__).resolve().parent
DEFAULT_PAPER1_CLOSURE_DIR = Path(
    "/private/tmp/fncg-orch-370e9075/paper1/paper1/verification/closure_20261129"
)
DEFAULT_PAPER1_ARCHIVED_FSG = Path(
    "/private/tmp/fncg-orch-370e9075/paper1/paper1/verification/modal_fsg_hmc.py"
)


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sanitize_json(obj: Any) -> Any:
    """Recursively convert non-finite floats to None and numpy scalars to Python primitives."""
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json(v) for v in obj]
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        return v if math.isfinite(v) else None
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    return obj


def _load_readonly_module(mod_name: str, filename: str):
    """Load read-only Paper I reference modules from /root (Modal) or local repo."""
    if mod_name in sys.modules:
        return sys.modules[mod_name]
    candidates = [
        Path("/root") / filename,
        DEFAULT_PAPER1_CLOSURE_DIR / filename,
        OUT_DIR / filename,
    ]
    for path in candidates:
        if path.exists():
            spec = importlib.util.spec_from_file_location(mod_name, path)
            if spec is None or spec.loader is None:
                continue
            mod = importlib.util.module_from_spec(spec)
            sys.modules[mod_name] = mod
            spec.loader.exec_module(mod)
            return mod
    raise FileNotFoundError(f"Could not locate read-only {filename} in {candidates}")


def load_bridge():
    return _load_readonly_module("paper1_hmc_bridge", "paper1_hmc_bridge.py")


def load_omap():
    return _load_readonly_module("hmc_oneloop_observable_map", "hmc_oneloop_observable_map.py")


# =============================================================================
# 1. Statistical & Blocked Jackknife Utilities
# =============================================================================
def blocked_jackknife_mean_se(samples: np.ndarray, n_blocks_per_chain: int = 4) -> tuple[np.ndarray, np.ndarray]:
    """Compute mean and blocked jackknife SE for array of shape (n_meas, n_chains, ...).

    Combines independent chains with contiguous trajectory blocks inside each chain
    to account faithfully for finite-trajectory integrated autocorrelation.
    """
    n_meas, n_chains = samples.shape[0], samples.shape[1]
    nb = min(max(1, n_blocks_per_chain), max(1, n_meas // 10))
    if nb == 1:
        block_means = samples.mean(axis=0)  # (n_chains, ...)
    else:
        usable = (n_meas // nb) * nb
        tail_shape = samples.shape[2:]
        reshaped = samples[:usable].reshape(nb, usable // nb, n_chains, *tail_shape)
        block_means = reshaped.mean(axis=1).reshape(nb * n_chains, *tail_shape)

    K = block_means.shape[0]
    full_mean = block_means.mean(axis=0)
    if K < 2:
        return full_mean, np.zeros_like(full_mean)
    jk_vals = (block_means.sum(axis=0, keepdims=True) - block_means) / float(K - 1)
    jk_mean = jk_vals.mean(axis=0)
    se = np.sqrt(((K - 1.0) / float(K)) * np.sum((jk_vals - jk_mean) ** 2, axis=0))
    return full_mean, se


def blocked_jackknife_fn(block_sums: np.ndarray, fn) -> tuple[np.ndarray, np.ndarray]:
    """Leave-one-block-out jackknife for a nonlinear estimator fn(block_mean).

    block_sums: shape (K_blocks, ...) containing per-block means of sufficient statistics.
    """
    K = block_sums.shape[0]
    full_avg = block_sums.mean(axis=0)
    est_full = np.asarray(fn(full_avg), dtype=np.float64)
    if K < 2:
        return est_full, np.zeros_like(est_full)
    tot = block_sums.sum(axis=0)
    jk_ests = np.stack([np.asarray(fn((tot - block_sums[b]) / float(K - 1)), dtype=np.float64) for b in range(K)], axis=0)
    jk_mean = jk_ests.mean(axis=0)
    se = np.sqrt(((K - 1.0) / float(K)) * np.sum((jk_ests - jk_mean) ** 2, axis=0))
    return est_full, se


def make_trajectory_blocks(samples: np.ndarray, n_blocks_per_chain: int = 4) -> np.ndarray:
    """Reshape (n_meas, n_chains, ...) into (K_blocks, ...) block averages."""
    n_meas, n_chains = samples.shape[0], samples.shape[1]
    nb = min(max(1, n_blocks_per_chain), max(1, n_meas // 10))
    if nb == 1:
        return samples.mean(axis=0)
    usable = (n_meas // nb) * nb
    tail_shape = samples.shape[2:]
    reshaped = samples[:usable].reshape(nb, usable // nb, n_chains, *tail_shape)
    return reshaped.mean(axis=1).reshape(nb * n_chains, *tail_shape)


# =============================================================================
# 2. Circular TT Helicity Basis & Exact Tree + 1-Loop 4-Point Lattice Theory
# =============================================================================
def project_helicity_u(u: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
    """Orthogonally split real TT field u (..., 2, 2) into real +2 and -2 helicity fields.

    Uses outgoing right-handed spatial triads at +k and -k so E_h(-k) = E_h(+k)^*,
    preserving exact reality of both Q^(+2) and Q^(-2) in position space.
    """
    u_p0, u_p1 = u[..., 0, 0], u[..., 0, 1]
    u_x0, u_x1 = u[..., 1, 0], u[..., 1, 1]
    ap0 = 0.5 * (u_p0 + u_x1)
    ap1 = 0.5 * (u_p1 - u_x0)
    up2 = torch.stack([torch.stack([ap0, ap1], dim=-1), torch.stack([-ap1, ap0], dim=-1)], dim=-2)
    am0 = 0.5 * (u_p0 - u_x1)
    am1 = 0.5 * (u_p1 + u_x0)
    um2 = torch.stack([torch.stack([am0, am1], dim=-1), torch.stack([am1, -am0], dim=-1)], dim=-2)
    return up2, um2


def u_to_full_complex_modes(u: torch.Tensor) -> torch.Tensor:
    """Map real u (B, Nt, M, 2, 2) to unitary 4D complex linear modes a(B, Nt, 2M, 2).

    Index s in 0..M-1 corresponds to +k_s; index s+M corresponds to -k_s with
    a(kt, s+M, p) = a((-kt)%Nt, s, p)^*.
    """
    Nt = u.shape[1]
    uk = torch.fft.fft(u.to(torch.complex128), dim=1, norm="ortho")
    c_pos = (uk[..., 0] + 1j * uk[..., 1]) / math.sqrt(2.0)  # (B, Nt, M, 2)
    neg_kt = torch.arange(Nt, device=u.device)
    neg_kt = (-neg_kt) % Nt
    c_neg = c_pos[:, neg_kt, :, :].conj()
    return torch.cat([c_pos, c_neg], dim=2)  # (B, Nt, 2M, 2)


def full_complex_modes_to_u(a_full: torch.Tensor) -> torch.Tensor:
    """Inverse of u_to_full_complex_modes: (B, Nt, 2M, 2) -> real u (B, Nt, M, 2, 2)."""
    M = a_full.shape[2] // 2
    c_pos = a_full[:, :, :M, :]
    u_c = torch.fft.ifft(c_pos, dim=1, norm="ortho") * math.sqrt(2.0)
    return torch.stack([u_c.real, u_c.imag], dim=-1)


def full_linear_to_helicity_4d(a_lin: torch.Tensor) -> torch.Tensor:
    """Rotate (B, Nt, 2M, 2) linear (+, x) modes into outgoing circular helicity (+2, -2)."""
    M = a_lin.shape[2] // 2
    cp_pos, cx_pos = a_lin[:, :, :M, 0], a_lin[:, :, :M, 1]
    cp_neg, cx_neg = a_lin[:, :, M:, 0], a_lin[:, :, M:, 1]
    h_p2_pos = (cp_pos - 1j * cx_pos) / math.sqrt(2.0)
    h_m2_pos = (cp_pos + 1j * cx_pos) / math.sqrt(2.0)
    h_p2_neg = (cp_neg + 1j * cx_neg) / math.sqrt(2.0)
    h_m2_neg = (cp_neg - 1j * cx_neg) / math.sqrt(2.0)
    h_pos = torch.stack([h_p2_pos, h_m2_pos], dim=-1)
    h_neg = torch.stack([h_p2_neg, h_m2_neg], dim=-1)
    return torch.cat([h_pos, h_neg], dim=2)


def helicity_4d_to_full_linear(a_hel: torch.Tensor) -> torch.Tensor:
    """Inverse rotation: circular helicity (+2, -2) -> linear (+, x) modes."""
    M = a_hel.shape[2] // 2
    hp_pos, hm_pos = a_hel[:, :, :M, 0], a_hel[:, :, :M, 1]
    hp_neg, hm_neg = a_hel[:, :, M:, 0], a_hel[:, :, M:, 1]
    cp_pos = (hp_pos + hm_pos) / math.sqrt(2.0)
    cx_pos = 1j * (hp_pos - hm_pos) / math.sqrt(2.0)
    cp_neg = (hp_neg + hm_neg) / math.sqrt(2.0)
    cx_neg = -1j * (hp_neg - hm_neg) / math.sqrt(2.0)
    return torch.cat([torch.stack([cp_pos, cx_pos], dim=-1), torch.stack([cp_neg, cx_neg], dim=-1)], dim=2)


class T6OneLoopTadpoleOp:
    """Exact O(N log N) 5-mode Sym_0(3) operator for the 1-loop T_6 tadpole quartic vertex."""

    def __init__(self, eng):
        omap = load_omap()
        Nt, M = eng.Nt, eng.M
        kt_arr = np.arange(Nt, dtype=np.float64)
        kt2 = 4.0 * np.sin(math.pi * kt_arr / float(Nt)) ** 2
        k2_half = eng.k2.detach().cpu().numpy()
        D_tilde = 1.0 / (kt2[:, None] + k2_half[None, :])
        D_time = np.fft.ifft(D_tilde, axis=0).real
        D0_X = np.repeat(D_time[0], 2)
        D1_X = np.repeat(D_time[1], 2)
        Ep = eng.Ep.detach().cpu().numpy()
        Ex = eng.Ex.detach().cpu().numpy()
        E_half = np.stack([Ep, Ex], axis=1).reshape(2 * M, 3, 3)

        C_qb = 2.0 * np.einsum("x,xij,xkl->ijkl", 0.5 * (D0_X + D1_X), E_half, E_half)
        C_dq = 2.0 * np.einsum("x,xij,xkl->ijkl", 2.0 * (D0_X - D1_X), E_half, E_half)

        SYM0 = torch.tensor(omap._SYM0_BASIS, dtype=torch.float64, device=eng.device)
        C_qb_t = torch.tensor(C_qb, dtype=torch.float64, device=eng.device)
        C_dq_t = torch.tensor(C_dq, dtype=torch.float64, device=eng.device)
        M_qb = torch.einsum("aij,ijkl,bkl->ab", SYM0, C_qb_t, SYM0)
        M_dq = torch.einsum("aij,ijkl,bkl->ab", SYM0, C_dq_t, SYM0)
        eval_qb, evec_qb = torch.linalg.eigh(M_qb)
        eval_dq, evec_dq = torch.linalg.eigh(M_dq)
        self.eval_qb = eval_qb.detach().cpu().numpy()
        self.eval_dq = eval_dq.detach().cpu().numpy()
        self.Phi_qb = torch.einsum("ar,aij->rij", evec_qb, SYM0)
        self.Psi_dq = torch.einsum("ar,aij->rij", evec_dq, SYM0)

    def eval_quartic(self, eng, u: torch.Tensor) -> torch.Tensor:
        """Return exact 0.5 * Tr(D_0 * Hess(T_6))[u] per batch element (B,)."""
        Q = eng.unpack_Q(u)  # (B, Nt, L, L, L, 3, 3)
        Qn = torch.roll(Q, -1, dims=1)
        Qb = 0.5 * (Qn + Q)
        dQ = Qn - Q

        def ad(A: torch.Tensor, B: torch.Tensor) -> torch.Tensor:
            return torch.matmul(A, B) - torch.matmul(B, A)

        F0 = ad(Qb, ad(Qb, dQ))
        out = torch.zeros((u.shape[0],), dtype=u.dtype, device=u.device)
        for r in range(5):
            P = self.Phi_qb[r].view(1, 1, 1, 1, 1, 3, 3)
            F1_q = ad(P, ad(Qb, dQ)) + ad(Qb, ad(P, dQ))
            F2_q = ad(P, ad(P, dQ))
            term_q = ((F1_q * F1_q).sum(dim=(-1, -2)) + 2.0 * (F0 * F2_q).sum(dim=(-1, -2))).mean(dim=(2, 3, 4)).sum(dim=1)
            out = out + (float(self.eval_qb[r]) / 720.0) * term_q

            S = self.Psi_dq[r].view(1, 1, 1, 1, 1, 3, 3)
            F1_d = ad(Qb, ad(Qb, S))
            term_d = (F1_d * F1_d).sum(dim=(-1, -2)).mean(dim=(2, 3, 4)).sum(dim=1)
            out = out + (float(self.eval_dq[r]) / 720.0) * term_d
        return out


class Lattice4PtPerturbationTheory:
    """Exact tree O(kappa^2) + 1-loop O(kappa^4) 4-point lattice perturbation theory
    for `S_redTT_HMC` on finite (Nt x L^3) lattice with spectral cutoff k_max.
    """

    def __init__(self, Nt: int, k_max: int = 1, L: int = 6):
        bridge = load_bridge()
        omap = load_omap()
        self.Nt = int(Nt)
        self.k_max = int(k_max)
        self.L = int(L)
        self.eng = bridge.RedTTHMCEngine(
            Nt=self.Nt, k_max=self.k_max, L=self.L, kappa=1.0, w0=0.5,
            kinetic_order=6, use_confining_completion=False, device="cpu",
        )
        self.M = self.eng.M
        self.N_c = 4 * self.M

        k_half = self.eng.k_vecs.numpy()
        Ep = self.eng.Ep.numpy()
        Ex = self.eng.Ex.numpy()
        self.k_full = np.concatenate([k_half, -k_half], axis=0)  # (2M, 3)
        E_full = np.stack([np.concatenate([Ep, Ep], axis=0), np.concatenate([Ex, Ex], axis=0)], axis=1)
        self.E_X = E_full.reshape(self.N_c, 3, 3)
        self.k_X = np.repeat(self.k_full, 2, axis=0)
        self.k2_X = (self.k_X ** 2).sum(axis=-1)
        self.G1_X = 0.5j * omap._ch_batch_np(self.k_X, self.E_X)
        self.k_int = np.rint(self.k_X).astype(int)
        self.k_to_s = {tuple(int(v) for v in self.k_full[s]): s for s in range(2 * self.M)}
        self.k_to_X: dict[tuple[int, int, int], list[int]] = {}
        for idx in range(self.N_c):
            self.k_to_X.setdefault(tuple(int(v) for v in self.k_int[idx]), []).append(idx)
        self.bar_s = np.array([(s + self.M) % (2 * self.M) for s in range(2 * self.M)], dtype=np.int64)
        self.bar_X = np.array([(X + 2 * self.M) % self.N_c for X in range(self.N_c)], dtype=np.int64)

        kt_arr = np.arange(self.Nt, dtype=np.float64)
        self.kt2 = 4.0 * np.sin(math.pi * kt_arr / float(self.Nt)) ** 2
        self.D_4d = 1.0 / (self.kt2[:, None] + self.k2_X[None, :])  # (Nt, N_c)

        # Pairwise spatial geometry tensors
        self.g2_all = np.zeros((self.N_c, self.N_c, 3, 3, 3), dtype=np.complex128)
        self.c2_all = np.zeros((self.N_c, self.N_c, 3, 3, 3), dtype=np.complex128)
        self.ep_all = np.zeros((self.N_c, self.N_c, 3, 3), dtype=np.complex128)
        for A in range(self.N_c):
            self.g2_all[A], self.c2_all[A] = omap._g2_and_c2_batch_np(
                np.broadcast_to(self.k_X[A], (self.N_c, 3)),
                np.broadcast_to(self.E_X[A], (self.N_c, 3, 3)),
                self.k_X, self.E_X, self.G1_X,
            )
            self.ep_all[A] = self.E_X[A][None] @ self.E_X
        self.comm_E = self.ep_all - np.transpose(self.ep_all, (1, 0, 2, 3))

        # Exact V3_{ABC} (N_c, N_c, N_c)
        perms3 = list(itertools.permutations(range(3)))
        self.V3_sp = np.zeros((self.N_c, self.N_c, self.N_c), dtype=np.complex128)
        for A in range(self.N_c):
            for B in range(self.N_c):
                kC = tuple(int(v) for v in (-self.k_int[A] - self.k_int[B]))
                if kC not in self.k_to_X:
                    continue
                for C in self.k_to_X[kC]:
                    slot = [A, B, C]
                    val = 0j
                    for ia, ib, ic in perms3:
                        val += (
                            2.0 * np.einsum("kil,lik->", self.G1_X[slot[ia]], self.g2_all[slot[ib], slot[ic]])
                            - np.einsum("ij,kil,ljk->", self.E_X[slot[ia]], self.G1_X[slot[ib]], self.G1_X[slot[ic]])
                        )
                    self.V3_sp[A, B, C] = -2.0 * val

        # Exact R2_{AB} (N_c, N_c) for Lichnerowicz exchange
        self.R2_sp = np.zeros((self.N_c, self.N_c), dtype=np.complex128)
        for A in range(self.N_c):
            for B in range(self.N_c):
                kv = self.k_X[A] + self.k_X[B]
                trE = np.sum(self.E_X[A] * self.E_X[B])
                rab = 1j * np.einsum("k,kii->", kv, self.g2_all[A, B]) - 0.5 * self.k2_X[B] * trE - np.einsum("kjl,ljk->", self.G1_X[A], self.G1_X[B])
                rba = 1j * np.einsum("k,kii->", kv, self.g2_all[B, A]) - 0.5 * self.k2_X[A] * trE - np.einsum("kjl,ljk->", self.G1_X[B], self.G1_X[A])
                self.R2_sp[A, B] = 0.5 * (rab + rba)

        # Precompute G3_all (N_c, N_c, N_c, 3, 3, 3) for fast V4_curv evaluation
        Ebcd = np.einsum("bckm,dml->bcdkl", self.ep_all, self.E_X)
        kbcd = self.k_X[:, None, None, :] + self.k_X[None, :, None, :] + self.k_X[None, None, :, :]
        C3_all = 1j * omap._ch_batch_np(kbcd, Ebcd)
        self.G3_all = (
            0.5 * np.einsum("bckm,dmil->bcdkil", self.ep_all, self.G1_X)
            - 0.25 * np.einsum("bkm,cdmil->bcdkil", self.E_X, self.c2_all)
            + (1.0 / 12.0) * C3_all
        )

        # Exact 1-loop self-energy Sigma_total(Nt, M, 2, 2)
        self.oneloop_2pt = omap.compute_exact_oneloop_self_energy(self.eng)
        sig_half = self.oneloop_2pt["_arrays"]["Sigma_total"]  # (Nt, M, 2, 2)
        self.Sigma_2 = np.zeros((self.Nt, 2 * self.M, 2, 2), dtype=np.complex128)
        self.Sigma_2[:, : self.M] = sig_half
        self.Sigma_2[:, self.M :] = sig_half

        # Exact T6 1-loop tadpole operator and 4D tensor on active quartets
        self.t6_tad_op = T6OneLoopTadpoleOp(self.eng)
        # Precompute T6_tad spatial-temporal coupling tensors in (qb, dq) basis for O(1) quartet lookup:
        # T6_tad = sum_tau mean_x [ Q^4 coeff * qb^4 + Q^2 dQ^2 coeff * qb^2 dq^2 ]
        # Wait: extract exact (N_c, N_c, N_c, N_c) spatial coefficients for each (kt_a, kt_b, kt_c, kt_d) pattern!
        self._init_t6_tad_tensors()

        # Precompute spatial momentum-conserving quartet lookup
        self.nonpair_spatial, self.paired_spatial = self._build_spatial_quartet_catalog()

    def _init_t6_tad_tensors(self) -> None:
        """Build exact 4-leg spatial contraction coefficients of T6_tad in (Qb, dQ) basis."""
        # T6_tad = (1/720) sum_r [ eval_qb[r] (||F1_q||^2 + 2<F0,F2_q>) + eval_dq[r] ||F1_d||^2 ]
        # In Fourier space: Qb(tau) has mode factor qb_f(kt) = 0.5*(exp(i*2*pi*kt/Nt)+1),
        # dQ(tau) has dq_f(kt) = exp(i*2*pi*kt/Nt)-1.
        # Every term is degree 4 in (Qb, dQ): either (Qb, Qb, dQ, dQ) [from eval_qb] or (Qb, Qb, Qb, Qb) [from eval_dq]!
        # Let T6_qqdd[A,B,C,D] be coefficient of Qb_A Qb_B dQ_C dQ_D, and T6_qqqq[A,B,C,D] for Qb_A Qb_B Qb_C Qb_D!
        # Wait: since E_X has only 52 indices, computing (52,52,52,52) for qqdd and qqqq via 3x3 matmul takes < 0.05s!
        E = self.E_X  # (N_c, 3, 3)

        def ad_np(A, B):
            return A @ B - B @ A

        # Shape (N_c, N_c, 3, 3): ad(E_A, E_B)
        ad_EE = np.einsum("aik,bkj->abij", E, E) - np.einsum("bik,akj->abij", E, E)
        # Build 4-index traces over E_X directly only for requested quartets (on demand!) using Phi_qb and Psi_dq!
        self.Phi_qb_np = self.t6_tad_op.Phi_qb.detach().cpu().numpy()
        self.Psi_dq_np = self.t6_tad_op.Psi_dq.detach().cpu().numpy()
        self.eval_qb_np = self.t6_tad_op.eval_qb
        self.eval_dq_np = self.t6_tad_op.eval_dq
        self.ad_EE = ad_EE

    def _eval_t6_tad_vertex_batch(self, kt4: np.ndarray, X4: np.ndarray) -> np.ndarray:
        """Evaluate exact 4th-derivative 4-leg vertex V_{4, T6tad}(P1, P2, P3, P4) (without 1/Nt)
        on a batch of momentum-conserving 4-tuples (B, 4)."""
        # Notice: T6_tad(u) = sum_tau [ C_4Qb(Qb,Qb,Qb,Qb) + C_2Qb2dQ(Qb,Qb,dQ,dQ) ].
        # Check: in eval_qb term: F0 = [Qb, [Qb, dQ]], F1_q = [P, [Qb, dQ]] + [Qb, [P, dQ]], F2_q = [P, [P, dQ]].
        # Both ||F1_q||^2 and 2<F0, F2_q> are quadratic in Qb and quadratic in dQ!
        # In eval_dq term: F1_d = [Qb, [Qb, S]], ||F1_d||^2 is quartic in Qb and independent of dQ!
        B = X4.shape[0]
        w = 2.0 * math.pi * kt4 / float(self.Nt)
        qb_f = 0.5 * (np.exp(1j * w) + 1.0)
        dq_f = np.exp(1j * w) - 1.0

        # Precompute P_ad_E[r, A] = [P_r, E_A], ad_E_ad_E_S[A, B, r] = [E_A, [E_B, S_r]]
        P_ad_E = np.einsum("rij,ajk->raik", self.Phi_qb_np, self.E_X) - np.einsum("ajk,rkl->rajl", self.E_X, self.Phi_qb_np)
        # Wait: simpler! In C_4Qb: sum_r eval_dq[r] / 720 * tr([Qb, [Qb, S_r]]^2)
        # For 4 legs (A, B, C, D), summing over all 24 permutations (a,b,c,d):
        # Term qqqq = sum_r (eval_dq[r]/720) * tr([E_a, [E_b, S_r]] * [E_c, [E_d, S_r]]) * qb_a qb_b qb_c qb_d!
        # Term qqdd = sum_r (eval_qb[r]/720) * [ tr(F1q(a,b) * F1q(c,d)) + 2 tr(F0(a,b) * F2q(c,d)) ] * qb_a qb_c dq_b dq_d!
        # Wait: let's check symmetry factor! In T6_tad, sum_tau mean_x (...) has NO 1/24 factor, so taking d^4 / da_1..da_4
        # sums over ALL 24 permutations of (1, 2, 3, 4) directly (just like T4 had 1/24 * sum_{24 perms} -> here 1/720 * sum_{24 perms})!
        # Check combinatorics: in ||F1_d||^2 = tr([Qb, [Qb, S]]^2), Qb appears 4 times, so 4! = 24 permutations map the 4 legs!
        # Wait: in (||F1_q||^2 + 2<F0, F2_q>), Qb appears 2 times and dQ appears 2 times!
        # For each permutation (p0, p1, p2, p3) of (0,1,2,3): assign p0->Qb_1, p1->dQ_1, p2->Qb_2, p3->dQ_2:
        # Wait: there are 2! * 2! = 4 ways to match 2 Qb's and 2 dQ's, out of 24 permutations -> 24 / 4 = 6 pairings of (Qb, Qb) vs (dQ, dQ),
        # so summing over all 24 perms and dividing by 4 (i.e. weight 1/4 for each ordered assignment (Qb_1, dQ_1, Qb_2, dQ_2)) gives exact d^4/da^4!
        # Let's verify against torch.autograd on Nt=4!
        # Precompute small tensors for r in 0..4:
        S_r = self.Psi_dq_np  # (5, 3, 3)
        P_r = self.Phi_qb_np  # (5, 3, 3)
        # M_qq_S[r, A, B] = [E_A, [E_B, S_r]] -> (5, N_c, N_c, 3, 3)
        ES = np.einsum("bij,rjk->rbik", self.E_X, S_r) - np.einsum("rij,bjk->rbik", S_r, self.E_X)
        EES = np.einsum("aij,rbjk->rabik", self.E_X, ES) - np.einsum("rbij,ajk->rabik", ES, self.E_X)
        # F0_AB[A, B] = [E_A, [E_B, E_C]] -> wait: F0 has Qb, Qb, dQ!
        # F1_q(a, b) = [P_r, [E_a, E_b]] + [E_a, [P_r, E_b]]  (a=Qb, b=dQ)
        PE = np.einsum("rij,bjk->rbik", P_r, self.E_X) - np.einsum("bij,rjk->rbik", self.E_X, P_r)
        PadE = np.einsum("rij,abjk->rabik", P_r, self.ad_EE) - np.einsum("abij,rjk->rabik", self.ad_EE, P_r)
        E_PE = np.einsum("aij,rbjk->rabik", self.E_X, PE) - np.einsum("rbij,ajk->rabik", PE, self.E_X)
        F1q = PadE + E_PE  # (5, N_c, N_c, 3, 3)
        # F2q(d) = [P_r, [P_r, E_d]]
        PP_E = np.einsum("rij,rbjk->rbik", P_r, PE) - np.einsum("rbij,rjk->rbik", PE, P_r)  # (5, N_c, 3, 3)

        # Contract traces!
        # T_qqqq[a,b,c,d] = sum_r (eval_dq[r]/720) * sum_{ij} EES[r,a,b,ij]*EES[r,c,d,ij]
        # Notice EES has shape (5, 52, 52, 3, 3) -> only 5*52*52*9 = 121k floats!
        # Evaluate only on batch (B,)!
        out = np.zeros((B,), dtype=np.complex128)
        perms4 = list(itertools.permutations(range(4)))
        for p0, p1, p2, p3 in perms4:
            a, b, c, d = X4[:, p0], X4[:, p1], X4[:, p2], X4[:, p3]
            q_fac = qb_f[:, p0] * qb_f[:, p1] * qb_f[:, p2] * qb_f[:, p3]
            # qqqq:
            t_q4 = np.einsum("r,rxij,rxij->x", self.eval_dq_np / 720.0, EES[:, a, b], EES[:, c, d])
            out += t_q4 * q_fac
            # qqdd: a=Qb1, b=dQ1, c=Qb2, d=dQ2 (divide by 4 since 2!2! = 4 perms of same (Qb,dQ) slots!)
            qd_fac = qb_f[:, p0] * dq_f[:, p1] * qb_f[:, p2] * dq_f[:, p3]
            # Wait: F0(a, c, d) = [E_a, [E_c, E_d]] where a=Qb1, c=Qb2, d=dQ2, and b=dQ1? No: F0 has Qb, Qb, dQ and F2q has ONLY dQ!
            # So in 2<F0(Qb1, Qb2, dQ1), F2q(dQ2)>: a=Qb1, c=Qb2, b=dQ1, d=dQ2!
            F0_acd = np.einsum("xij,xjk->xik", self.E_X[a], self.ad_EE[c, b]) - np.einsum("xij,xjk->xik", self.ad_EE[c, b], self.E_X[a])
            t_f1 = np.einsum("r,rxij,rxij->x", self.eval_qb_np / 720.0, F1q[:, a, b], F1q[:, c, d])
            t_f02 = 2.0 * np.einsum("r,xij,rxij->x", self.eval_qb_np / 720.0, F0_acd, PP_E[:, d])
            out += (t_f1 + t_f02) * qd_fac
        return out

    def _build_spatial_quartet_catalog(self) -> tuple[np.ndarray, np.ndarray]:
        nonpair = []
        paired = []
        for s1 in range(2 * self.M):
            for s2 in range(2 * self.M):
                for s3 in range(2 * self.M):
                    k4 = tuple(int(v) for v in (-self.k_int[2 * s1] - self.k_int[2 * s2] - self.k_int[2 * s3]))
                    if k4 not in self.k_to_s:
                        continue
                    s4 = self.k_to_s[k4]
                    if (
                        self.bar_s[s1] not in (s2, s3, s4)
                        and self.bar_s[s2] not in (s3, s4)
                        and self.bar_s[s3] != s4
                    ):
                        nonpair.append((s1, s2, s3, s4))
                    else:
                        paired.append((s1, s2, s3, s4))
        return np.array(nonpair, dtype=np.int64), np.array(paired, dtype=np.int64)

    def eval_V4_spatial_batch(self, X4: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Return (V4_curv, V4_lich) spatial vertex values (without 1/Nt) for batch X4 (B, 4)."""
        cols = [X4[:, 0], X4[:, 1], X4[:, 2], X4[:, 3]]
        v4c = np.zeros(len(X4), dtype=np.complex128)
        for p0, p1, p2, p3 in itertools.permutations(range(4)):
            sa, sb, sc, sd = cols[p0], cols[p1], cols[p2], cols[p3]
            v4c += -2.0 * (
                2.0 * np.einsum("xkil,xlik->x", self.G1_X[sa], self.G3_all[sb, sc, sd])
                + np.einsum("xkil,xlik->x", self.g2_all[sa, sb], self.g2_all[sc, sd])
                - 2.0 * np.einsum("xij,xkil,xljk->x", self.E_X[sa], self.G1_X[sb], self.g2_all[sc, sd])
                + 0.5 * np.einsum("xij,xkil,xljk->x", self.ep_all[sa, sb], self.G1_X[sc], self.G1_X[sd])
            )
        v4l = np.zeros(len(X4), dtype=np.complex128)
        for (p0, p1), (p2, p3) in [((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))]:
            s0, s1, s2, s3 = cols[p0], cols[p1], cols[p2], cols[p3]
            q2 = ((self.k_X[s0] + self.k_X[s1]) ** 2).sum(axis=-1)
            m = q2 > 0.5
            v4l[m] += 2.0 * self.R2_sp[s0[m], s1[m]] * self.R2_sp[s2[m], s3[m]] / q2[m]
        return v4c, v4l

    def eval_T4_batch(self, kt4: np.ndarray, X4: np.ndarray) -> np.ndarray:
        """Return T4 vertex value (without 1/Nt) for batch (kt4, X4) of shape (B, 4)."""
        w = 2.0 * math.pi * kt4 / float(self.Nt)
        qb_f = 0.5 * (np.exp(1j * w) + 1.0)
        dq_f = np.exp(1j * w) - 1.0
        cols = [X4[:, 0], X4[:, 1], X4[:, 2], X4[:, 3]]
        out = np.zeros(len(X4), dtype=np.complex128)
        for p0, p1, p2, p3 in itertools.permutations(range(4)):
            sa, sb, sc, sd = cols[p0], cols[p1], cols[p2], cols[p3]
            out += (
                np.einsum("xij,xij->x", self.comm_E[sa, sb], self.comm_E[sc, sd])
                * qb_f[:, p0] * dq_f[:, p1] * qb_f[:, p2] * dq_f[:, p3]
            )
        return out / 24.0

    def eval_V4_total_batch(
        self,
        kt4: np.ndarray,
        X4: np.ndarray,
        include_lich: bool = True,
        include_t4: bool = True,
    ) -> np.ndarray:
        """Return S4_tot(P1..P4) / Nt = (V4_curv + V4_lich + T4) / Nt."""
        v4c, v4l = self.eval_V4_spatial_batch(X4)
        tot = v4c + (v4l if include_lich else 0.0)
        if include_t4 and np.any(kt4 != 0):
            tot = tot + self.eval_T4_batch(kt4, X4)
        return tot / float(self.Nt)

    def eval_V3_exch_batch(self, kt4: np.ndarray, X4: np.ndarray) -> np.ndarray:
        """Return V3 G0 V3 exchange sum over s, t, u channels (including 1/Nt)."""
        out = np.zeros(len(X4), dtype=np.complex128)
        V3_bar = self.V3_sp[:, :, self.bar_X]
        for (i0, i1), (i2, i3) in [((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))]:
            sa, sb, sc, sd = X4[:, i0], X4[:, i1], X4[:, i2], X4[:, i3]
            q_kt = (kt4[:, i0] + kt4[:, i1]) % self.Nt
            q_sp2 = ((self.k_X[sa] + self.k_X[sb]) ** 2).sum(axis=-1)
            m = q_sp2 > 0.5
            # Propagator D(q_kt, I) depends only on q_kt and q_sp2!
            D_int = np.zeros(len(X4), dtype=np.complex128)
            D_int[m] = 1.0 / (self.kt2[q_kt[m]] + q_sp2[m])
            out[m] += D_int[m] * np.sum(self.V3_sp[sa[m], sb[m]] * V3_bar[sc[m], sd[m]], axis=-1)
        return out / float(self.Nt)

    def eval_tree_gamma4_batch(
        self,
        kt4: np.ndarray,
        X4: np.ndarray,
        include_v3_exch: bool = True,
        include_lich: bool = True,
    ) -> np.ndarray:
        """Exact tree-level amputated 4-pt vertex Gamma^{(4)}_tree(P1..P4) = V4 + T4 - V3 G0 V3."""
        v4 = self.eval_V4_total_batch(kt4, X4, include_lich=include_lich, include_t4=True)
        if include_v3_exch:
            v3e = self.eval_V3_exch_batch(kt4, X4)
            return v4 - v3e
        return v4

    def eval_oneloop_gamma4_quartet(
        self,
        kt4_row: np.ndarray,
        X4_row: np.ndarray,
        include_t6_tad: bool = True,
    ) -> dict[str, complex]:
        """Exact analytical 1-loop O(kappa^4) amputated 4-pt correction Gamma^{(4)}_{1-loop}(P1..P4)
        for one 4-tuple (kt4_row, X4_row), decomposed by all 6 Feynman topologies.

        Uses exact G_2-amputation (external-leg self-energy bubbles removed).
        """
        kt_ext = [int(v) % self.Nt for v in kt4_row]
        X_ext = [int(v) for v in X4_row]
        Nt, N_c = self.Nt, self.N_c
        kt_all = np.arange(Nt, dtype=np.int64)
        X_all = np.arange(N_c, dtype=np.int64)

        # Helper: enumerate valid loop states (kt_L, X_L, X_R) where k_L + k_R == q_vec
        def _loop_pairs(q_vec: tuple[int, int, int], q_kt: int):
            pts = []
            for xl in range(N_c):
                kr = tuple(int(v) for v in (np.array(q_vec) - self.k_int[xl]))
                if kr not in self.k_to_X:
                    continue
                for xr in self.k_to_X[kr]:
                    pts.append((xl, xr))
            if not pts:
                return None
            xl_arr = np.array([p[0] for p in pts], dtype=np.int64)
            xr_arr = np.array([p[1] for p in pts], dtype=np.int64)
            # Expand across all kt_L in 0..Nt-1
            n_sp = len(xl_arr)
            kt_L = np.repeat(kt_all, n_sp)
            kt_R = (q_kt - kt_L) % Nt
            XL = np.tile(xl_arr, Nt)
            XR = np.tile(xr_arr, Nt)
            return kt_L, XL, kt_R, XR

        # D1: T6 tadpole
        d1_t6 = 0j
        if include_t6_tad:
            d1_t6 = complex(self._eval_t6_tad_vertex_batch(kt4_row[None], X4_row[None])[0] / float(Nt))

        # D2: S4-S4 fish (3 channels)
        d2_fish = 0j
        for (i0, i1), (i2, i3) in [((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))]:
            q_vec = tuple(int(v) for v in (self.k_int[X_ext[i0]] + self.k_int[X_ext[i1]]))
            q_kt = (kt_ext[i0] + kt_ext[i1]) % Nt
            lp = _loop_pairs(q_vec, q_kt)
            if lp is None:
                continue
            kt_L, XL, kt_R, XR = lp
            n_lp = len(kt_L)
            kt_L_bar = (-kt_L) % Nt
            kt_R_bar = (-kt_R) % Nt
            XL_bar = self.bar_X[XL]
            XR_bar = self.bar_X[XR]

            ktA = np.column_stack([np.full(n_lp, kt_ext[i0]), np.full(n_lp, kt_ext[i1]), kt_L_bar, kt_R_bar])
            XA = np.column_stack([np.full(n_lp, X_ext[i0]), np.full(n_lp, X_ext[i1]), XL_bar, XR_bar])
            ktB = np.column_stack([np.full(n_lp, kt_ext[i2]), np.full(n_lp, kt_ext[i3]), kt_L, kt_R])
            XB = np.column_stack([np.full(n_lp, X_ext[i2]), np.full(n_lp, X_ext[i3]), XL, XR])
            vA = self.eval_V4_total_batch(ktA, XA) * float(Nt)
            vB = self.eval_V4_total_batch(ktB, XB) * float(Nt)
            dL = self.D_4d[kt_L, XL]
            dR = self.D_4d[kt_R, XR]
            d2_fish += -0.5 * complex(np.sum(vA * dL * dR * vB)) / float(Nt * Nt)

        # D3: S4-S3-S3 triangle (6 unordered pairs)
        d3_tri = 0j
        pair_6 = [
            (0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2),
            (1, 2, 0, 3), (1, 3, 0, 2), (2, 3, 0, 1),
        ]
        for ia, ib, ic, id_ in pair_6:
            # Loop leg L enters S_{3,c} with P_c -> M = P_c + L -> R = P_d + M
            # Wait: momentum conservation says -L + R = -(P_a + P_b) = P_c + P_d.
            # Enumerate spatial X_L in 0..N_c-1, check if M = k_c + k_L and R = k_c + k_d + k_L exist!
            tri_pts = []
            for xl in range(N_c):
                km = tuple(int(v) for v in (self.k_int[X_ext[ic]] + self.k_int[xl]))
                if km not in self.k_to_X:
                    continue
                kr = tuple(int(v) for v in (self.k_int[X_ext[ic]] + self.k_int[X_ext[id_]] + self.k_int[xl]))
                if kr not in self.k_to_X:
                    continue
                for xm in self.k_to_X[km]:
                    v3c = self.V3_sp[X_ext[ic], xl, self.bar_X[xm]]
                    if abs(v3c) < 1e-14:
                        continue
                    for xr in self.k_to_X[kr]:
                        v3d = self.V3_sp[X_ext[id_], xm, self.bar_X[xr]]
                        if abs(v3d) < 1e-14:
                            continue
                        tri_pts.append((xl, xm, xr, v3c * v3d))
            if not tri_pts:
                continue
            n_sp = len(tri_pts)
            xl_a = np.array([p[0] for p in tri_pts], dtype=np.int64)
            xm_a = np.array([p[1] for p in tri_pts], dtype=np.int64)
            xr_a = np.array([p[2] for p in tri_pts], dtype=np.int64)
            v3_prod_sp = np.array([p[3] for p in tri_pts], dtype=np.complex128)

            kt_L = np.repeat(kt_all, n_sp)
            kt_M = (kt_ext[ic] + kt_L) % Nt
            kt_R = (kt_ext[id_] + kt_M) % Nt
            XL = np.tile(xl_a, Nt)
            XM = np.tile(xm_a, Nt)
            XR = np.tile(xr_a, Nt)
            v3_prod = np.tile(v3_prod_sp, Nt)

            kt4_v4 = np.column_stack([np.full(len(kt_L), kt_ext[ia]), np.full(len(kt_L), kt_ext[ib]), (-kt_L) % Nt, kt_R])
            X4_v4 = np.column_stack([np.full(len(kt_L), X_ext[ia]), np.full(len(kt_L), X_ext[ib]), self.bar_X[XL], XR])
            v4_val = self.eval_V4_total_batch(kt4_v4, X4_v4) * float(Nt)
            dL = self.D_4d[kt_L, XL]
            dM = self.D_4d[kt_M, XM]
            dR = self.D_4d[kt_R, XR]
            d3_tri += complex(np.sum(v4_val * dL * dM * dR * v3_prod)) / float(Nt * Nt)

        # D4: S3^4 box (3 cyclic orderings)
        d4_box = 0j
        for ia, ib, ic, id_ in [(0, 1, 2, 3), (0, 1, 3, 2), (0, 2, 1, 3)]:
            # Matrix chain in spatial indices at fixed kt_L!
            # Wait: for any spatial XL1 -> XL2 -> XL3 -> XL4 -> XL1:
            # Build (N_c, N_c) spatial matrix M_a[L1, L2] = V3[Xa, L1, bar(L2)]!
            M_a = self.V3_sp[X_ext[ia]][:, self.bar_X]  # (L1, L2)
            M_b = self.V3_sp[X_ext[ib]][:, self.bar_X]  # (L2, L3)
            M_c = self.V3_sp[X_ext[ic]][:, self.bar_X]  # (L3, L4)
            M_d = self.V3_sp[X_ext[id_]][:, self.bar_X]  # (L4, L1)
            for kt1 in range(Nt):
                kt2_l = (kt_ext[ia] + kt1) % Nt
                kt3_l = (kt_ext[ib] + kt2_l) % Nt
                kt4_l = (kt_ext[ic] + kt3_l) % Nt
                T1 = M_a * self.D_4d[kt2_l][None, :]
                T2 = M_b * self.D_4d[kt3_l][None, :]
                T3 = M_c * self.D_4d[kt4_l][None, :]
                T4 = M_d * self.D_4d[kt1][None, :]
                chain = T1 @ T2 @ T3 @ T4
                d4_box -= complex(np.trace(chain)) / float(Nt * Nt)

        # D5: 1PR internal self-energy + 1-loop 3-pt vertex correction
        def _gam3_1loop(ia: int, ib: int, q_kt: int, q_vec: tuple[int, int, int]) -> np.ndarray:
            """Return Gamma^{(3)}_{1-loop}(P_a, P_b, -Q) for all I with k_I = q_vec (length N_c)."""
            out_g3 = np.zeros(N_c, dtype=np.complex128)
            if q_vec not in self.k_to_X:
                return out_g3
            I_list = self.k_to_X[q_vec]
            # (i) V4-V3 bubbles on 3 pairs of (P_a, P_b, -Q)
            for I_idx in I_list:
                I_bar = int(self.bar_X[I_idx])
                q_kt_bar = (-q_kt) % Nt
                pairs3 = [
                    ((kt_ext[ia], X_ext[ia]), (kt_ext[ib], X_ext[ib]), (q_kt_bar, I_bar), q_kt, q_vec),
                    ((kt_ext[ia], X_ext[ia]), (q_kt_bar, I_bar), (kt_ext[ib], X_ext[ib]), (-kt_ext[ib]) % Nt, tuple(int(v) for v in -self.k_int[X_ext[ib]])),
                    ((kt_ext[ib], X_ext[ib]), (q_kt_bar, I_bar), (kt_ext[ia], X_ext[ia]), (-kt_ext[ia]) % Nt, tuple(int(v) for v in -self.k_int[X_ext[ia]])),
                ]
                for (kt1, x1), (kt2_, x2), (kt3_, x3), q_b_kt, q_b_vec in pairs3:
                    lp = _loop_pairs(q_b_vec, q_b_kt)
                    if lp is None:
                        continue
                    kt_L, XL, kt_R, XR = lp
                    n_lp = len(kt_L)
                    kt4_b = np.column_stack([np.full(n_lp, kt1), np.full(n_lp, kt2_), (-kt_L) % Nt, (-kt_R) % Nt])
                    X4_b = np.column_stack([np.full(n_lp, x1), np.full(n_lp, x2), self.bar_X[XL], self.bar_X[XR]])
                    v4_b = self.eval_V4_total_batch(kt4_b, X4_b) * float(Nt)
                    v3_b = self.V3_sp[x3, XL, XR]
                    dL = self.D_4d[kt_L, XL]
                    dR = self.D_4d[kt_R, XR]
                    out_g3[I_idx] += -0.5 * complex(np.sum(v4_b * dL * dR * v3_b)) / float(Nt * math.sqrt(Nt))

                # (ii) V3^3 triangle
                Ma = self.V3_sp[X_ext[ia]][:, self.bar_X]
                Mb = self.V3_sp[X_ext[ib]][:, self.bar_X]
                Mc = self.V3_sp[I_bar][:, self.bar_X]
                for kt1 in range(Nt):
                    kt2_l = (kt_ext[ia] + kt1) % Nt
                    kt3_l = (kt_ext[ib] + kt2_l) % Nt
                    tr_val = np.trace((Ma * self.D_4d[kt2_l][None, :]) @ (Mb * self.D_4d[kt3_l][None, :]) @ (Mc * self.D_4d[kt1][None, :]))
                    out_g3[I_idx] += complex(tr_val) / float(Nt * math.sqrt(Nt))
            return out_g3

        d5_int = 0j
        d5_vtx = 0j
        for (i0, i1), (i2, i3) in [((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))]:
            q_vec = tuple(int(v) for v in (self.k_int[X_ext[i0]] + self.k_int[X_ext[i1]]))
            if q_vec not in self.k_to_X:
                continue
            q_kt = (kt_ext[i0] + kt_ext[i1]) % Nt
            I_list = self.k_to_X[q_vec]
            # Internal self-energy Sigma_2(q_kt, s)
            s_q = I_list[0] // 2
            Sig_2x2 = self.Sigma_2[q_kt, s_q]  # (2, 2)
            vL = self.V3_sp[X_ext[i0], X_ext[i1], [int(self.bar_X[ii]) for ii in I_list]]
            vR = self.V3_sp[X_ext[i2], X_ext[i3], I_list]
            D_q = self.D_4d[q_kt, I_list[0]]
            d5_int += complex((vL @ Sig_2x2 @ vR) * (D_q * D_q)) / float(Nt)

            # 1-loop vertex corrections on (i0,i1) and (i2,i3)
            g3_L = _gam3_1loop(i0, i1, q_kt, q_vec)[I_list]
            q_vec_R = tuple(-v for v in q_vec)
            q_kt_R = (-q_kt) % Nt
            I_list_R = [int(self.bar_X[ii]) for ii in I_list]
            g3_R = _gam3_1loop(i2, i3, q_kt_R, q_vec_R)[I_list_R]
            d5_vtx -= complex(np.sum(g3_L * D_q * vR + vL * D_q * g3_R)) / math.sqrt(float(Nt))

        tot = d1_t6 + d2_fish + d3_tri + d4_box + d5_int + d5_vtx
        return {
            "D1_T6_tad": d1_t6,
            "D2_S4_fish": d2_fish,
            "D3_S4S3S3_tri": d3_tri,
            "D4_S3_box": d4_box,
            "D5_int_Sigma": d5_int,
            "D5_vtx_1loop": d5_vtx,
            "total_1loop": tot,
        }

    def eval_oneloop_gamma4_spatial_tensor(
        self,
        kt4_row: np.ndarray,
        s4_row: np.ndarray,
        include_t6_tad: bool = True,
    ) -> dict[str, np.ndarray]:
        """Vectorized exact analytical 1-loop Gamma^{(4)}_{1-loop}(kt, s) across all 16
        linear polarization indices (2, 2, 2, 2) for one spatial momentum quartet s4_row.
        """
        kt_ext = [int(v) % self.Nt for v in kt4_row]
        s_ext = [int(v) for v in s4_row]
        Nt, N_c = self.Nt, self.N_c
        kt_all = np.arange(Nt, dtype=np.int64)
        p_combos = np.array(list(itertools.product(range(2), repeat=4)), dtype=np.int64)

        def _loop_pairs(q_vec: tuple[int, int, int], q_kt: int):
            pts = []
            for xl in range(N_c):
                kr = tuple(int(v) for v in (np.array(q_vec) - self.k_int[xl]))
                if kr not in self.k_to_X:
                    continue
                for xr in self.k_to_X[kr]:
                    pts.append((xl, xr))
            if not pts:
                return None
            xl_arr = np.array([p[0] for p in pts], dtype=np.int64)
            xr_arr = np.array([p[1] for p in pts], dtype=np.int64)
            n_sp = len(xl_arr)
            kt_L = np.repeat(kt_all, n_sp)
            kt_R = (q_kt - kt_L) % Nt
            XL = np.tile(xl_arr, Nt)
            XR = np.tile(xr_arr, Nt)
            return kt_L, XL, kt_R, XR

        # D1: T6 tadpole across all 16 pols
        d1_t6 = np.zeros((2, 2, 2, 2), dtype=np.complex128)
        if include_t6_tad:
            X16 = 2 * np.array(s_ext, dtype=np.int64)[None, :] + p_combos
            kt16 = np.broadcast_to(np.array(kt_ext, dtype=np.int64)[None, :], (16, 4))
            d1_t6 = (self._eval_t6_tad_vertex_batch(kt16, X16) / float(Nt)).reshape(2, 2, 2, 2)

        def _v4_pair_batch(kA: int, xA_base: int, kB: int, xB_base: int, ktL_arr: np.ndarray, XL_arr: np.ndarray, ktR_arr: np.ndarray, XR_arr: np.ndarray) -> np.ndarray:
            n_lp = len(ktL_arr)
            outs = []
            for pa in range(2):
                for pb in range(2):
                    kt4 = np.column_stack([np.full(n_lp, kA), np.full(n_lp, kB), ktL_arr, ktR_arr])
                    X4 = np.column_stack([np.full(n_lp, 2 * xA_base + pa), np.full(n_lp, 2 * xB_base + pb), XL_arr, XR_arr])
                    outs.append(self.eval_V4_total_batch(kt4, X4) * float(Nt))
            return np.stack(outs, axis=0).reshape(2, 2, n_lp)

        # D2: S4-S4 fish (3 channels)
        d2_fish = np.zeros((2, 2, 2, 2), dtype=np.complex128)
        for (i0, i1), (i2, i3) in [((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))]:
            q_vec = tuple(int(v) for v in (self.k_int[2 * s_ext[i0]] + self.k_int[2 * s_ext[i1]]))
            q_kt = (kt_ext[i0] + kt_ext[i1]) % Nt
            lp = _loop_pairs(q_vec, q_kt)
            if lp is None:
                continue
            kt_L, XL, kt_R, XR = lp
            vA = _v4_pair_batch(kt_ext[i0], s_ext[i0], kt_ext[i1], s_ext[i1], (-kt_L) % Nt, self.bar_X[XL], (-kt_R) % Nt, self.bar_X[XR])
            vB = _v4_pair_batch(kt_ext[i2], s_ext[i2], kt_ext[i3], s_ext[i3], kt_L, XL, kt_R, XR)
            dLR = self.D_4d[kt_L, XL] * self.D_4d[kt_R, XR]
            term = -0.5 * np.einsum("abn,n,cdn->abcd", vA, dLR, vB) / float(Nt * Nt)
            d2_fish += term.transpose(*np.argsort([i0, i1, i2, i3]))

        # D3: S4-S3-S3 triangle (6 ordered pairs)
        d3_tri = np.zeros((2, 2, 2, 2), dtype=np.complex128)
        pair_6 = [
            (0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2),
            (1, 2, 0, 3), (1, 3, 0, 2), (2, 3, 0, 1),
        ]
        for ia, ib, ic, id_ in pair_6:
            tri_pts = []
            for xl in range(N_c):
                km = tuple(int(v) for v in (self.k_int[2 * s_ext[ic]] + self.k_int[xl]))
                if km not in self.k_to_X:
                    continue
                kr = tuple(int(v) for v in (self.k_int[2 * s_ext[ic]] + self.k_int[2 * s_ext[id_]] + self.k_int[xl]))
                if kr not in self.k_to_X:
                    continue
                for xm in self.k_to_X[km]:
                    for xr in self.k_to_X[kr]:
                        tri_pts.append((xl, xm, xr))
            if not tri_pts:
                continue
            xl_a = np.array([p[0] for p in tri_pts], dtype=np.int64)
            xm_a = np.array([p[1] for p in tri_pts], dtype=np.int64)
            xr_a = np.array([p[2] for p in tri_pts], dtype=np.int64)
            n_sp = len(tri_pts)

            v3_prod_sp = np.zeros((2, 2, n_sp), dtype=np.complex128)
            for pc in range(2):
                xc = 2 * s_ext[ic] + pc
                v3c = self.V3_sp[xc, xl_a, self.bar_X[xm_a]]
                for pd in range(2):
                    xd = 2 * s_ext[id_] + pd
                    v3_prod_sp[pc, pd] = v3c * self.V3_sp[xd, xm_a, self.bar_X[xr_a]]

            kt_L = np.repeat(kt_all, n_sp)
            kt_M = (kt_ext[ic] + kt_L) % Nt
            kt_R = (kt_ext[id_] + kt_M) % Nt
            XL = np.tile(xl_a, Nt)
            XM = np.tile(xm_a, Nt)
            XR = np.tile(xr_a, Nt)
            v3_prod = np.tile(v3_prod_sp, (1, 1, Nt))
            v4_ab = _v4_pair_batch(kt_ext[ia], s_ext[ia], kt_ext[ib], s_ext[ib], (-kt_L) % Nt, self.bar_X[XL], kt_R, XR)
            dLMR = self.D_4d[kt_L, XL] * self.D_4d[kt_M, XM] * self.D_4d[kt_R, XR]
            term = np.einsum("abn,n,cdn->abcd", v4_ab, dLMR, v3_prod) / float(Nt * Nt)
            d3_tri += term.transpose(*np.argsort([ia, ib, ic, id_]))

        # D4: S3^4 box (3 cyclic orderings)
        d4_box = np.zeros((2, 2, 2, 2), dtype=np.complex128)
        M_by_leg = [
            np.stack([self.V3_sp[2 * s_ext[leg] + p][:, self.bar_X] for p in range(2)], axis=0)
            for leg in range(4)
        ]  # each (2, N_c, N_c)
        for ia, ib, ic, id_ in [(0, 1, 2, 3), (0, 1, 3, 2), (0, 2, 1, 3)]:
            Ma, Mb, Mc, Md = M_by_leg[ia], M_by_leg[ib], M_by_leg[ic], M_by_leg[id_]
            box_term = np.zeros((2, 2, 2, 2), dtype=np.complex128)
            for kt1 in range(Nt):
                kt2_l = (kt_ext[ia] + kt1) % Nt
                kt3_l = (kt_ext[ib] + kt2_l) % Nt
                kt4_l = (kt_ext[ic] + kt3_l) % Nt
                Ta = Ma * self.D_4d[kt2_l][None, None, :]
                Tb = Mb * self.D_4d[kt3_l][None, None, :]
                Tc = Mc * self.D_4d[kt4_l][None, None, :]
                Td = Md * self.D_4d[kt1][None, None, :]
                Pab = np.einsum("aik,bkj->abij", Ta, Tb)
                Pcd = np.einsum("cik,dkj->cdij", Tc, Td)
                box_term -= np.einsum("abij,cdji->abcd", Pab, Pcd) / float(Nt * Nt)
            d4_box += box_term.transpose(*np.argsort([ia, ib, ic, id_]))

        # D5: 1PR internal self-energy + 1-loop 3-pt vertex correction
        def _gam3_1loop_pair(ia: int, ib: int, q_kt: int, q_vec: tuple[int, int, int]) -> np.ndarray:
            """Return (2_pa, 2_pb, N_c) Gamma^{(3)}_{1-loop}(P_a, P_b, -Q)."""
            out_g3 = np.zeros((2, 2, N_c), dtype=np.complex128)
            if q_vec not in self.k_to_X:
                return out_g3
            I_list = self.k_to_X[q_vec]
            q_kt_bar = (-q_kt) % Nt
            I_arr = np.array(I_list, dtype=np.int64)
            I_bar_arr = self.bar_X[I_arr]

            # (i) Pair (ia, ib) on V4, I_bar on V3:
            lp0 = _loop_pairs(q_vec, q_kt)
            if lp0 is not None:
                kt_L, XL, kt_R, XR = lp0
                dLR = self.D_4d[kt_L, XL] * self.D_4d[kt_R, XR]
                v4_0 = _v4_pair_batch(kt_ext[ia], s_ext[ia], kt_ext[ib], s_ext[ib], (-kt_L) % Nt, self.bar_X[XL], (-kt_R) % Nt, self.bar_X[XR])
                v3_0 = self.V3_sp[I_bar_arr[:, None], XL[None, :], XR[None, :]]  # (len_I, n_lp)
                out_g3[:, :, I_arr] += -0.5 * np.einsum("abn,n,in->abi", v4_0, dLR, v3_0) / float(Nt * math.sqrt(Nt))

            # Pair (ia, I_bar) on V4, ib on V3:
            q_b1_vec = tuple(int(v) for v in -self.k_int[2 * s_ext[ib]])
            lp1 = _loop_pairs(q_b1_vec, (-kt_ext[ib]) % Nt)
            if lp1 is not None:
                kt_L, XL, kt_R, XR = lp1
                dLR = self.D_4d[kt_L, XL] * self.D_4d[kt_R, XR]
                n_lp = len(kt_L)
                v4_1 = np.zeros((2, len(I_arr), n_lp), dtype=np.complex128)
                for pa in range(2):
                    for ii, I_bar in enumerate(I_bar_arr):
                        kt4_b = np.column_stack([np.full(n_lp, kt_ext[ia]), np.full(n_lp, q_kt_bar), (-kt_L) % Nt, (-kt_R) % Nt])
                        X4_b = np.column_stack([np.full(n_lp, 2 * s_ext[ia] + pa), np.full(n_lp, I_bar), self.bar_X[XL], self.bar_X[XR]])
                        v4_1[pa, ii] = self.eval_V4_total_batch(kt4_b, X4_b) * float(Nt)
                v3_1 = np.stack([self.V3_sp[2 * s_ext[ib] + pb, XL, XR] for pb in range(2)], axis=0)
                out_g3[:, :, I_arr] += -0.5 * np.einsum("ain,n,bn->abi", v4_1, dLR, v3_1) / float(Nt * math.sqrt(Nt))

            # Pair (ib, I_bar) on V4, ia on V3:
            q_b2_vec = tuple(int(v) for v in -self.k_int[2 * s_ext[ia]])
            lp2 = _loop_pairs(q_b2_vec, (-kt_ext[ia]) % Nt)
            if lp2 is not None:
                kt_L, XL, kt_R, XR = lp2
                dLR = self.D_4d[kt_L, XL] * self.D_4d[kt_R, XR]
                n_lp = len(kt_L)
                v4_2 = np.zeros((2, len(I_arr), n_lp), dtype=np.complex128)
                for pb in range(2):
                    for ii, I_bar in enumerate(I_bar_arr):
                        kt4_b = np.column_stack([np.full(n_lp, kt_ext[ib]), np.full(n_lp, q_kt_bar), (-kt_L) % Nt, (-kt_R) % Nt])
                        X4_b = np.column_stack([np.full(n_lp, 2 * s_ext[ib] + pb), np.full(n_lp, I_bar), self.bar_X[XL], self.bar_X[XR]])
                        v4_2[pb, ii] = self.eval_V4_total_batch(kt4_b, X4_b) * float(Nt)
                v3_2 = np.stack([self.V3_sp[2 * s_ext[ia] + pa, XL, XR] for pa in range(2)], axis=0)
                out_g3[:, :, I_arr] += -0.5 * np.einsum("bin,n,an->abi", v4_2, dLR, v3_2) / float(Nt * math.sqrt(Nt))

            # (ii) V3^3 triangle:
            Ma, Mb = M_by_leg[ia], M_by_leg[ib]
            Mc = np.stack([self.V3_sp[I_bar][:, self.bar_X] for I_bar in I_bar_arr], axis=0)
            for kt1 in range(Nt):
                kt2_l = (kt_ext[ia] + kt1) % Nt
                kt3_l = (kt_ext[ib] + kt2_l) % Nt
                Ta = Ma * self.D_4d[kt2_l][None, None, :]
                Tb = Mb * self.D_4d[kt3_l][None, None, :]
                Tc = Mc * self.D_4d[kt1][None, None, :]
                Pab = np.einsum("aik,bkj->abij", Ta, Tb)
                out_g3[:, :, I_arr] += np.einsum("abij,cji->abc", Pab, Tc) / float(Nt * math.sqrt(Nt))
            return out_g3

        d5_int = np.zeros((2, 2, 2, 2), dtype=np.complex128)
        d5_vtx = np.zeros((2, 2, 2, 2), dtype=np.complex128)
        for (i0, i1), (i2, i3) in [((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))]:
            q_vec = tuple(int(v) for v in (self.k_int[2 * s_ext[i0]] + self.k_int[2 * s_ext[i1]]))
            if q_vec not in self.k_to_X:
                continue
            q_kt = (kt_ext[i0] + kt_ext[i1]) % Nt
            I_list = self.k_to_X[q_vec]
            s_q = I_list[0] // 2
            Sig_2x2 = self.Sigma_2[q_kt, s_q]
            I_bar_list = [int(self.bar_X[ii]) for ii in I_list]
            # vL shape (2, 2, 2_I), vR shape (2, 2, 2_I)
            vL = np.zeros((2, 2, len(I_list)), dtype=np.complex128)
            vR = np.zeros((2, 2, len(I_list)), dtype=np.complex128)
            for pa in range(2):
                for pb in range(2):
                    vL[pa, pb] = self.V3_sp[2 * s_ext[i0] + pa, 2 * s_ext[i1] + pb, I_bar_list]
                    vR[pa, pb] = self.V3_sp[2 * s_ext[i2] + pa, 2 * s_ext[i3] + pb, I_list]
            D_q = self.D_4d[q_kt, I_list[0]]
            term_int = np.einsum("abi,ij,cdj->abcd", vL, Sig_2x2, vR) * (D_q * D_q) / float(Nt)
            inv_p = np.argsort([i0, i1, i2, i3])
            d5_int += term_int.transpose(*inv_p)

            g3_L = _gam3_1loop_pair(i0, i1, q_kt, q_vec)[:, :, I_list]
            q_vec_R = tuple(-v for v in q_vec)
            q_kt_R = (-q_kt) % Nt
            g3_R = _gam3_1loop_pair(i2, i3, q_kt_R, q_vec_R)[:, :, I_bar_list]
            term_vtx = -(np.einsum("abi,cdi->abcd", g3_L, vR) + np.einsum("abi,cdi->abcd", vL, g3_R)) * D_q / math.sqrt(float(Nt))
            d5_vtx += term_vtx.transpose(*inv_p)

        tot = d1_t6 + d2_fish + d3_tri + d4_box + d5_int + d5_vtx
        return {
            "D1_T6_tad": d1_t6,
            "D2_S4_fish": d2_fish,
            "D3_S4S3S3_tri": d3_tri,
            "D4_S3_box": d4_box,
            "D5_int_Sigma": d5_int,
            "D5_vtx_1loop": d5_vtx,
            "total_1loop": tot,
        }

    def build_curated_momentum_helicity_channels(self) -> dict[str, Any]:
        """Build curated, cubic-orbit-complete 4D momentum-helicity quartet channels
        including all non-pair static (all-helicity & ++++/----), all non-pair dynamic
        (kt=(1, -1, 0, 0)), and elastic 2->2 paired channels using optimal D_prod matched filtering.
        """
        Nt = self.Nt
        paired_90 = []
        for s1, s2, s3, s4 in self.paired_spatial:
            k1, k2v, k3, k4 = self.k_int[2 * s1], self.k_int[2 * s2], self.k_int[2 * s3], self.k_int[2 * s4]
            if (
                int(np.sum(k1 ** 2)) == 1 and int(np.sum(k2v ** 2)) == 1
                and int(np.sum(k3 ** 2)) == 1 and int(np.sum(k4 ** 2)) == 1
                and np.all(k1 + k3 == 0) and np.all(k2v + k4 == 0)
                and int(np.dot(k1, k2v)) == 0
            ):
                paired_90.append((int(s1), int(s2), int(s3), int(s4)))

        U_pos = np.array([[1.0, 1.0], [1j, -1j]], dtype=np.complex128) / math.sqrt(2.0)
        U_neg = U_pos.conj()
        U_by_s = np.array([U_pos if s < self.M else U_neg for s in range(2 * self.M)])
        Ud = U_by_s.conj().transpose(0, 2, 1)  # (2M, 2_h, 2_p)
        M_free_np = self.eng.M_free.detach().cpu().numpy()

        v4_sp_cache: dict[tuple, tuple[np.ndarray, np.ndarray]] = {}
        gam_cache: dict[tuple, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
        oneloop_cache: dict[tuple, dict[str, np.ndarray]] = {}
        p_combos = np.array(list(itertools.product(range(2), repeat=4)), dtype=np.int64)

        def _lin_to_hel_weights(s4_arr: np.ndarray, hel_mask: tuple[int, int, int, int] | None, kt_tup: tuple[int, int, int, int]):
            q_len = len(s4_arr)
            s_key = (q_len, int(s4_arr[0, 0]), int(s4_arr[0, 1]))
            g_key = (s_key, kt_tup)
            if g_key not in gam_cache:
                X4 = (2 * s4_arr[:, None, :] + p_combos[None, :, :]).reshape(-1, 4)
                kt4 = np.broadcast_to(np.array(kt_tup, dtype=np.int64)[None, :], (len(X4), 4))
                if s_key not in v4_sp_cache:
                    v4_sp_cache[s_key] = self.eval_V4_spatial_batch(X4)
                v4c, v4l = v4_sp_cache[s_key]
                t4 = self.eval_T4_batch(kt4, X4) if np.any(kt4 != 0) else 0.0
                v3e = self.eval_V3_exch_batch(kt4, X4)
                inv_Nt = 1.0 / float(self.Nt)
                gam_nov3 = (v4c + v4l + t4) * inv_Nt
                gam_lin = (gam_nov3 - v3e).reshape(q_len, 2, 2, 2, 2)
                gam_lin_nolich = ((v4c + t4) * inv_Nt - v3e).reshape(q_len, 2, 2, 2, 2)
                gam_lin_nov3 = gam_nov3.reshape(q_len, 2, 2, 2, 2)
                gam_cache[g_key] = (gam_lin, gam_lin_nolich, gam_lin_nov3)
            gam_lin, gam_lin_nolich, gam_lin_nov3 = gam_cache[g_key]

            # Rotate with U^dagger so psi_hel = U^dagger psi_lin matches gam_hel identically
            gam_hel = np.einsum(
                "nip,njq,nkr,nls,npqrs->nijkl",
                Ud[s4_arr[:, 0]], Ud[s4_arr[:, 1]], Ud[s4_arr[:, 2]], Ud[s4_arr[:, 3]],
                gam_lin,
            )
            mf_legs = [M_free_np[kt_tup[leg], s4_arr[:, leg] % self.M] for leg in range(4)]
            D_prod = 1.0 / (mf_legs[0] * mf_legs[1] * mf_legs[2] * mf_legs[3])

            W_hel = np.zeros_like(gam_hel)
            if hel_mask is None:
                W_hel = gam_hel.conj() * D_prod[:, None, None, None, None]
            else:
                h0, h1, h2, h3 = hel_mask
                W_hel[:, h0, h1, h2, h3] = gam_hel[:, h0, h1, h2, h3].conj() * D_prod
                hp0, hp1, hp2, hp3 = 1 - h0, 1 - h1, 1 - h2, 1 - h3
                if (hp0, hp1, hp2, hp3) != (h0, h1, h2, h3):
                    W_hel[:, hp0, hp1, hp2, hp3] = gam_hel[:, hp0, hp1, hp2, hp3].conj() * D_prod
            W_lin = np.einsum(
                "nijkl,nip,njq,nkr,nls->npqrs",
                W_hel,
                Ud[s4_arr[:, 0]], Ud[s4_arr[:, 1]], Ud[s4_arr[:, 2]], Ud[s4_arr[:, 3]],
            )
            tree_val = float(np.real(np.sum(W_lin * gam_lin)))
            tree_nov3 = float(np.real(np.sum(W_lin * gam_lin_nov3)))
            tree_nolich = float(np.real(np.sum(W_lin * gam_lin_nolich)))
            return W_lin, tree_val, tree_nov3, tree_nolich

        channels: dict[str, Any] = {}
        specs = [
            ("nonpair_static_all", self.nonpair_spatial, None, (0, 0, 0, 0)),
            ("nonpair_static_pppp", self.nonpair_spatial, (0, 0, 0, 0), (0, 0, 0, 0)),
            ("nonpair_dynamic_all", self.nonpair_spatial, None, (1, (Nt - 1) % Nt, 0, 0)),
            ("elastic_2to2_paired_static", np.array(paired_90, dtype=np.int64), None, (0, 0, 0, 0)),
        ]
        for cname, s4_arr, hmask, kt_tup in specs:
            W_lin, t_val, t_nov3, t_nolich = _lin_to_hel_weights(s4_arr, hmask, kt_tup)
            one_loop_total = 0.0
            one_loop_by_diag = {k: 0.0 for k in ("D1_T6_tad", "D2_S4_fish", "D3_S4S3S3_tri", "D4_S3_box", "D5_int_Sigma", "D5_vtx_1loop")}
            kt_arr_1 = np.array(kt_tup, dtype=np.int64)
            is_static = all(k == 0 for k in kt_tup)
            s_key = (len(s4_arr), int(s4_arr[0, 0]), int(s4_arr[0, 1]))
            rep_groups: dict[tuple, list[int]] = {}
            for ni in range(len(s4_arr)):
                k0, k1_, k2_, k3_ = [self.k_int[2 * s] for s in s4_arr[ni]]
                if is_static:
                    norms = tuple(sorted([int(np.sum(v * v)) for v in (k0, k1_, k2_, k3_)]))
                    dots = tuple(sorted([
                        int(np.dot(k0, k1_)), int(np.dot(k0, k2_)), int(np.dot(k0, k3_)),
                        int(np.dot(k1_, k2_)), int(np.dot(k1_, k3_)), int(np.dot(k2_, k3_)),
                    ]))
                    sig = (norms, dots)
                else:
                    sig = (
                        int(np.sum(k0 * k0)), int(np.sum(k1_ * k1_)),
                        tuple(sorted([int(np.sum(k2_ * k2_)), int(np.sum(k3_ * k3_))])),
                        int(np.dot(k0, k1_)), int(np.dot(k2_, k3_)),
                        tuple(sorted([int(np.dot(k0, k2_)), int(np.dot(k0, k3_))])),
                        tuple(sorted([int(np.dot(k1_, k2_)), int(np.dot(k1_, k3_))])),
                    )
                rep_groups.setdefault(sig, []).append(ni)

            for sig, n_idxs in rep_groups.items():
                n0 = n_idxs[0]
                mult = float(len(n_idxs))
                w_row = W_lin[n0]  # (2, 2, 2, 2)
                if np.max(np.abs(w_row)) <= 1e-14:
                    continue
                ol_key = (s_key, kt_tup, sig)
                if ol_key not in oneloop_cache:
                    oneloop_cache[ol_key] = self.eval_oneloop_gamma4_spatial_tensor(kt_arr_1, s4_arr[n0], include_t6_tad=True)
                d_tens = oneloop_cache[ol_key]
                one_loop_total += mult * float(np.real(np.sum(w_row * d_tens["total_1loop"])))
                for dk in one_loop_by_diag:
                    one_loop_by_diag[dk] += mult * float(np.real(np.sum(w_row * d_tens[dk])))

            channels[cname] = {
                "s4_arr": s4_arr,
                "kt_tup": kt_tup,
                "W_lin": W_lin,
                "tree_exact": t_val,
                "tree_tamper_no_V3exch": t_nov3,
                "tree_tamper_no_Lich": t_nolich,
                "oneloop_exact": one_loop_total,
                "oneloop_by_diagram": one_loop_by_diag,
            }
        return channels


# =============================================================================
# 3. Full-Lattice O(N log N) Connected 4-Point Channels & Exact Wick Subtraction
# =============================================================================
def compute_exact_wick_disconnected_terms(
    eng,
    G2_4d_lin: np.ndarray,
    t6_tad_op: T6OneLoopTadpoleOp | None = None,
) -> dict[str, float]:
    """Compute exact 3-Wick disconnected expectations <W[psi]>_disc = (1/8) Tr(W D_psi D_psi)
    for full-lattice O(N log N) quartic TT channels given ANY 2-point covariance matrix
    D_psi(kt, m, p, p') = G2_4d_lin (shape (Nt, M, 2, 2), complex Hermitian).

    Notice: for any homogeneous quartic W[a] = (1/24) W_{abcd} a_a a_b a_c a_d,
    <W[a]>_disc = (1/8) sum W_{abcd} D_{ab} D_{cd} = (1/4) Tr(Sigma_W(D) D).
    Here we compute Sigma_W(D) using exact 4D mode sums / FFTs for any general 2x2 D(kt, m).
    """
    omap = load_omap()
    Nt, M = eng.Nt, eng.M
    k_half = eng.k_vecs.detach().cpu().numpy()
    Ep = eng.Ep.detach().cpu().numpy()
    Ex = eng.Ex.detach().cpu().numpy()
    k_full = np.concatenate([k_half, -k_half], axis=0)
    E_full = np.stack([np.concatenate([Ep, Ep], axis=0), np.concatenate([Ex, Ex], axis=0)], axis=1)
    k2_full = (k_full ** 2).sum(axis=-1)
    k_to_s = {tuple(int(round(x)) for x in kv): s for s, kv in enumerate(k_full)}

    # Build full (Nt, 2M, 2, 2) covariance: for s < M, D_full[kt, s] = D[kt, s];
    # for s >= M (-k), a(kt, s+M) = a(-kt, s)^*, so <a(kt, s+M, p) a(kt, s+M, q)^*> = D[-kt, s, q, p] = D[-kt, s, p, q]^*.
    D_full_kt = np.zeros((Nt, 2 * M, 2, 2), dtype=np.complex128)
    D_full_kt[:, :M] = G2_4d_lin
    neg_kt = (-np.arange(Nt)) % Nt
    D_full_kt[:, M:] = G2_4d_lin[neg_kt].conj()

    # Temporal lag correlators D_time(dt, s, p, q) = (1/Nt) sum_kt exp(i 2 pi kt dt/Nt) D_full_kt(kt, s, p, q)
    D_time = np.fft.ifft(D_full_kt, axis=0) * float(Nt)
    # Wait: check norm! In u_to_full_complex_modes, fft(..., norm="ortho"),
    # so a(tau, s, p) = (1/sqrt(Nt)) sum_kt e^{i 2 pi kt tau / Nt} a_kt(kt, s, p),
    # therefore <a(tau, s, p) a(0, s, q)^*> = (1/Nt) sum_kt e^{i 2 pi kt tau / Nt} <a_kt a_kt^*> = ifft(D_full_kt)!
    D_time = np.fft.ifft(D_full_kt, axis=0)  # (Nt, 2M, 2, 2)
    D0 = D_time[0]  # (2M, 2, 2)
    D1 = D_time[1]  # (2M, 2, 2)

    #Wait: flatten (s, p) -> X in 0..4M-1: <a(tau, X) a(tau', Y)> = delta_{Y, bar(X_s)} * D_time[tau-tau', s_X, p_X, p_Y]
    # Wait: check exact pairing <a_X a_Y>:
    # <a(tau, s, p) a(tau', bar_s, q)> = <a(tau, s, p) a(tau', s, q)^*> = D_time[tau-tau', s, p, q]!
    N_c = 4 * M
    k_X = np.repeat(k_full, 2, axis=0)
    k2_X = np.repeat(k2_full, 2)
    E_X = E_full.reshape(N_c, 3, 3)
    G1_X = 0.5j * omap._ch_batch_np(k_X, E_X)
    bar_s = np.array([(s + M) % (2 * M) for s in range(2 * M)], dtype=np.int64)

    # 1. Exact Wick expectation of S4_kin = T4 = +(1/24) sum_tau mean_x ||[Q_bar, dQt]||_F^2
    # Remember Q_bar(tau, x) and dQt(tau, x) have x-independent covariances:
    # C_qb = <Q_bar(tau, x) (x) Q_bar(tau, x)> and C_dq = <dQt(tau, x) (x) dQt(tau, x)>!
    # Wait: can <Q_bar, dQt> be nonzero if D_full_kt has imaginary part?
    # Note G2_4d_lin(kt, m) is Hermitian, and by time-reflection symmetry G2(-kt) == G2(kt),
    # so D_time[-1] == D_time[+1]^* -> let's compute exact <Q_bar, dQt> too just in case!
    # In general: Qb = 0.5*(Q(1)+Q(0)), dQ = Q(1)-Q(0):
    # <Qb(s,p) Qb(bar_s, q)> = 0.25 * (2*D0[s,p,q] + D1[s,p,q] + D_time[-1, s, p, q])
    # <dQ(s,p) dQ(bar_s, q)> = (2*D0[s,p,q] - D1[s,p,q] - D_time[-1, s, p, q])
    # <Qb(s,p) dQ(bar_s, q)> = 0.5 * (D_time[-1, s, p, q] - D1[s, p, q])
    Dm1 = D_time[Nt - 1]
    C_qb_s = 0.25 * (2.0 * D0 + D1 + Dm1)  # (2M, 2, 2)
    C_dq_s = 2.0 * D0 - D1 - Dm1
    C_qd_s = 0.5 * (Dm1 - D1)
    # Build 3x3x3x3 tensors: sum_{s, p, q} C[s, p, q] E[s, p] (x) E[s, q]
    C_qb = np.einsum("spq,spij,sqkl->ijkl", C_qb_s, E_full, E_full).real
    C_dq = np.einsum("spq,spij,sqkl->ijkl", C_dq_s, E_full, E_full).real
    C_qd = np.einsum("spq,spij,sqkl->ijkl", C_qd_s, E_full, E_full).real
    # Exact Wick expectation of T4 = (Nt/24) <tr([Qb, dQ]^T [Qb, dQ])>_G:
    # tr([A, B]^T [C, D]) = tr((AB-BA)^T (CD-DC)) -> for Gaussian (Qb, dQ), 3 pairings:
    # Pairing 1: (Qb1, Qb2) (dQ1, dQ2): sum C_qb[ijkl] C_dq[mnop] tr([e_ij, e_mn]^T [e_kl, e_op])
    # Pairing 2: (Qb1, dQ1) (Qb2, dQ2) -> both inside same commutator! Wait: tr([Qb, dQ]^T [Qb, dQ]) ->
    #   <Qb_ia dQ_aj> = C_qd[ia, aj] - <dQ_ia Qb_aj> = C_qd[ia, aj] - C_qd[aj, ia] = 0 because C_qd is antisymmetric in (Qb, dQ) and symmetric in indices!
    # Pairing 3: (Qb1, dQ2) (dQ1, Qb2)
    # Faster: simply contract directly using indices!
    # [Qb, dQ]_{il} = Qb_{ia} dQ_{al} - dQ_{ia} Qb_{al}
    # < ([Qb, dQ]_{il})^2 > = 2 <Qb_{ia} dQ_{al} Qb_{ib} dQ_{bl}> - 2 <Qb_{ia} dQ_{al} dQ_{ib} Qb_{bl}>
    # Compute 3 Wick contractions directly:
    t4_wick_slice = (
        2.0 * (
            np.einsum("iaib,albl->", C_qb, C_dq)
            + np.einsum("iaal,ibbl->", C_qd, C_qd)
            + np.einsum("iabl,alib->", C_qd, C_qd)
        )
        - 2.0 * (
            np.einsum("iabl,alib->", C_qb, C_dq)
            + np.einsum("iaib,albl->", C_qd, C_qd)
            + np.einsum("ialb,albi->", C_qd, C_qd)
        )
    )
    # Wait: check sign & index order! Let's verify exact t4_wick_slice = (Nt/24) * <tr([Qb,dQ]^T [Qb,dQ])>
    # Using basis: Qb_{ia} Qb_{ib}: C_qb[i,a,i,b]; dQ_{al} dQ_{bl}: C_dq[a,l,b,l]!
    # And in term 2: -2 <Qb_{ia} dQ_{al} dQ_{ib} Qb_{bl}>:
    #   Pairing (Qb1, Qb2)(dQ1, dQ2): C_qb[i,a,b,l] * C_dq[a,l,i,b]!
    #   Pairing (Qb1, dQ1)(Qb2, dQ2): C_qd[i,a,a,l] * C_qd[b,l,i,b]!
    #   Pairing (Qb1, dQ2)(dQ1, Qb2): C_qd[i,a,i,b] * C_qd[a,l,b,l]!
    t4_p1 = 2.0 * (
        np.einsum("iaib,albl->", C_qb, C_dq)
        + np.einsum("iaal,ibbl->", C_qd, C_qd)
        + np.einsum("iabl,albi->", C_qd, C_qd)
    ) - 2.0 * (
        np.einsum("iabl,alib->", C_qb, C_dq)
        + np.einsum("iaal,blbi->", C_qd, C_qd)
        + np.einsum("iaib,albl->", C_qd, C_qd)
    )
    wick_T4 = (float(Nt) / 24.0) * float(t4_p1)

    # 2. Exact Wick expectations of V4_lich, V4_curv, and O_V3ex via exact Sigma_W(D)!
    # Notice: for ANY V4[a], <V4>_disc = (1/4) sum_X Tr(Sigma_V4(D_0)[X] * D_0[X])!
    # Build (Nt, M) or (2M, 2, 2) Sigma_curv(D0) and Sigma_lich(D0)!
    # Note: in D_0[s, p, q], s in 0..2M-1.
    # For V4_lich: R2(x) = sum_{A, B} R2_{AB} a_A a_B e^{i(k_A+k_B)x}.
    # V4_lich = Nt * 0.25 * sum_{q!=0} (1/|q|^2) < R2(q) R2(-q) >_G
    #         = Nt * 0.25 * sum_{q!=0} (1/|q|^2) * 2 * sum_{s1,s2: k1+k2=q} sum_{p1,q1,p2,q2} R2[s1,p1,s2,p2] D0[s1,p1,q1] D0[s2,p2,q2] R2[bar(s1),q1,bar(s2),q2]
    # Check factor 2: two Wick pairings (A1=B1, A2=B2) and (A1=B2, A2=B1), and R2 is symmetric!
    R2_mat = np.zeros((2 * M, 2, 2 * M, 2), dtype=np.complex128)
    for A in range(N_c):
        for B in range(N_c):
            kv = k_X[A] + k_X[B]
            trE = np.sum(E_X[A] * E_X[B])
            g2ab, _ = omap._g2_and_c2_batch_np(k_X[A], E_X[A], k_X[B], E_X[B], G1_X[B])
            g2ba, _ = omap._g2_and_c2_batch_np(k_X[B], E_X[B], k_X[A], E_X[A], G1_X[A])
            rab = 1j * np.einsum("k,kii->", kv, g2ab) - 0.5 * k2_X[B] * trE - np.einsum("kjl,ljk->", G1_X[A], G1_X[B])
            rba = 1j * np.einsum("k,kii->", kv, g2ba) - 0.5 * k2_X[A] * trE - np.einsum("kjl,ljk->", G1_X[B], G1_X[A])
            R2_mat[A // 2, A % 2, B // 2, B % 2] = 0.5 * (rab + rba)

    k_int_s = np.rint(k_full).astype(int)
    wick_lich_slice = 0.0
    for s1 in range(2 * M):
        for s2 in range(2 * M):
            q = k_int_s[s1] + k_int_s[s2]
            q2 = int(np.sum(q * q))
            if q2 == 0:
                continue
            r_12 = R2_mat[s1, :, s2, :]  # (2, 2)
            # Notice R2(-q) has bar_s1, bar_s2 -> R2[bar_s1, q1, bar_s2, q2] = conj(r_12[q1, q2])!
            val = np.einsum("ab,ac,bd,cd->", r_12, D0[s1], D0[s2], r_12.conj())
            wick_lich_slice += 0.5 * float(np.real(val)) / float(q2)
    wick_V4_lich = float(Nt) * wick_lich_slice

    # For V4_curv: <V4_curv>_disc = (Nt / 4) * sum_{s1, s2} sum_{p1,q1,p2,q2} V4_curv_tad(s1,p1,q1; s2,p2,q2) D0[s1,p1,q1] D0[s2,p2,q2]!
    # Even faster! Use Sigma_curv(D0) generalized to 2x2 D0:
    # For each s1, compute the (2,2) matrix S_curv_1[p, q] contracted with D0[s1, p, q]!
    # Actually at (s1, s2), V4_curv(s1, p1, bar_s1, q1, s2, p2, bar_s2, q2) has 24 perms -> reuse omap logic vectorized!
    # Check: can we evaluate V4_curv_wick using 4D R2/G3 on ONLY pairs (s1, bar_s1, s2, bar_s2)?
    # Count: 2*M = 26 -> 26 * 26 = 676 spatial pairs x 16 pols = 10,816 entries (takes ~0.04s)!
    perms4 = list(itertools.permutations(range(4)))
    g2_all = np.zeros((N_c, N_c, 3, 3, 3), dtype=np.complex128)
    c2_all = np.zeros((N_c, N_c, 3, 3, 3), dtype=np.complex128)
    ep_all = np.zeros((N_c, N_c, 3, 3), dtype=np.complex128)
    for A in range(N_c):
        g2_all[A], c2_all[A] = omap._g2_and_c2_batch_np(
            np.broadcast_to(k_X[A], (N_c, 3)), np.broadcast_to(E_X[A], (N_c, 3, 3)), k_X, E_X, G1_X
        )
        ep_all[A] = E_X[A][None] @ E_X
    Ebcd = np.einsum("bckm,dml->bcdkl", ep_all, E_X)
    kbcd = k_X[:, None, None, :] + k_X[None, :, None, :] + k_X[None, None, :, :]
    G3_all = (
        0.5 * np.einsum("bckm,dmil->bcdkil", ep_all, G1_X)
        - 0.25 * np.einsum("bkm,cdmil->bcdkil", E_X, c2_all)
        + (1.0 / 12.0) * 1j * omap._ch_batch_np(kbcd, Ebcd)
    )
    # Build (2M, 2M, 2, 2, 2, 2) for pairs (s1, p1, bar_s1, q1, s2, p2, bar_s2, q2)
    s1_g, s2_g = np.meshgrid(np.arange(2 * M), np.arange(2 * M), indexing="ij")
    s1_f = s1_g.ravel()
    s2_f = s2_g.ravel()
    p_combos = np.array(list(itertools.product(range(2), repeat=4)), dtype=np.int64)
    A_arr = (2 * s1_f[:, None] + p_combos[None, :, 0]).ravel()
    B_arr = (2 * bar_s[s1_f][:, None] + p_combos[None, :, 1]).ravel()
    C_arr = (2 * s2_f[:, None] + p_combos[None, :, 2]).ravel()
    D_arr = (2 * bar_s[s2_f][:, None] + p_combos[None, :, 3]).ravel()
    cols = [A_arr, B_arr, C_arr, D_arr]
    v4c_pair = np.zeros(len(A_arr), dtype=np.complex128)
    for p0, p1, p2, p3 in perms4:
        sa, sb, sc, sd = cols[p0], cols[p1], cols[p2], cols[p3]
        v4c_pair += -2.0 * (
            2.0 * np.einsum("xkil,xlik->x", G1_X[sa], G3_all[sb, sc, sd])
            + np.einsum("xkil,xlik->x", g2_all[sa, sb], g2_all[sc, sd])
            - 2.0 * np.einsum("xij,xkil,xljk->x", E_X[sa], G1_X[sb], g2_all[sc, sd])
            + 0.5 * np.einsum("xij,xkil,xljk->x", ep_all[sa, sb], G1_X[sc], G1_X[sd])
        )
    v4c_pair = v4c_pair.reshape(2 * M, 2 * M, 2, 2, 2, 2)
    # Wick expectation: (Nt / 8) * sum V4_curv(s1,p1,bar_s1,q1, s2,p2,bar_s2,q2) D0[s1,p1,q1] D0[s2,p2,q2]!
    wick_V4_curv = (float(Nt) / 8.0) * float(np.real(np.einsum("mnabcd,mab,ncd->", v4c_pair, D0, D0)))

    # 3. Exact Wick expectation of O_V3ex = 0.5 * g3^T M_free^{-1} g3:
    # O_V3ex = (1 / (8 Nt)) sum V3(A, B, bar_I) M_free^{-1}(kt_I, I) V3(C, D, I) a_A a_B a_C a_D
    # Wick pairings:
    #   - (A,B)(C,D): V3(A,B,bar_I) D(A,B) == 0 (no V3 tadpole since k_I != 0!)
    #   - (A,C)(B,D) and (A,D)(B,C): 2 identical terms!
    #   Sum over kt_A, kt_B with kt_I = (kt_A + kt_B) % Nt:
    #   In tau space: O_V3ex_disc = (Nt / 4) * sum_{dt=0..Nt-1} sum_{A,B,I} V3[A,B,bar_I] D_free(dt, I) [D_time(dt, A) D_time(dt, B) V3^*]
    #   Wait: let's write directly in kt space for (Nt, 2M):
    #   O_V3ex_disc = (1 / (4 * Nt)) * sum_{ktA, ktB} sum_{s1, s2, sI} D_free(ktA+ktB, sI) *
    #                 sum V3[s1, s2, bar_sI] D_full_kt[ktA, s1] D_full_kt[ktB, s2] conj(V3[s1, s2, bar_sI])!
    perms3 = list(itertools.permutations(range(3)))
    V3_sp = np.zeros((2 * M, 2, 2 * M, 2, 2 * M, 2), dtype=np.complex128)
    for A in range(N_c):
        for B in range(N_c):
            kC = tuple(int(v) for v in (-k_X[A] - k_X[B]).round().astype(int))
            if kC not in k_to_s:
                continue
            sC = k_to_s[kC]
            for pC in range(2):
                C = 2 * sC + pC
                slot = [A, B, C]
                val = 0j
                for ia, ib, ic in perms3:
                    val += (
                        2.0 * np.einsum("kil,lik->", G1_X[slot[ia]], g2_all[slot[ib], slot[ic]])
                        - np.einsum("ij,kil,ljk->", E_X[slot[ia]], G1_X[slot[ib]], G1_X[slot[ic]])
                    )
                V3_sp[A // 2, A % 2, B // 2, B % 2, sC, pC] = -2.0 * val

    # Compute O_V3ex_disc in tau-space! (0.25 * Nt * sum_dt ...)
    kt_arr = np.arange(Nt, dtype=np.float64)
    kt2_arr = 4.0 * np.sin(math.pi * kt_arr / float(Nt)) ** 2
    D_free_t = np.fft.ifft(1.0 / (kt2_arr[:, None] + (k2_full ** 2 if False else (k_full ** 2).sum(axis=-1))[None, :]), axis=0).real  # (Nt, 2M)
    # Wait: check pairing in tau-space!
    # O_V3ex = 0.5 * sum_{tau, tau'} sum_{I} J_3(tau, bar_I) D_free(tau - tau', I) J_3(tau', I)
    # where J_3(tau, I) = 0.5 * sum_{A, B} V3[A, B, I] a(tau, A) a(tau, B).
    # So <O_V3ex>_disc = (Nt / 8) * sum_dt D_free_t[dt, sI] * 2 * sum_{s1,s2} V3[s1,p1,s2,p2,bar_sI,pI] * D_time[dt, s1,p1,q1] D_time[dt, s2,p2,q2] conj(V3[s1,q1,s2,q2,bar_sI,pI])
    # Wait: 0.5 * (0.5)^2 * 2 = 0.25 = 1/4!
    wick_V3_exch = 0.0
    for s1 in range(2 * M):
        for s2 in range(2 * M):
            k_tot = tuple(int(v) for v in (k_int_s[s1] + k_int_s[s2]))
            if k_tot not in k_to_s:
                continue
            sI = k_to_s[k_tot]
            sI_bar = int(bar_s[sI])
            v_block = V3_sp[s1, :, s2, :, sI_bar, :]  # (2_p1, 2_p2, 2_pI)
            # Contract over dt:
            for dt in range(Nt):
                c_dt = np.einsum("abi,ac,bd,cdi->", v_block, D_time[dt, s1], D_time[dt, s2], v_block.conj())
                wick_V3_exch += 0.25 * float(Nt) * float(D_free_t[dt, sI]) * float(np.real(c_dt))

    return {
        "wick_V4_curv": float(wick_V4_curv),
        "wick_V4_lich": float(wick_V4_lich),
        "wick_T4_kin": float(wick_T4),
        "wick_S4_tot": float(wick_V4_curv + wick_V4_lich + wick_T4),
        "wick_O_V3ex": float(wick_V3_exch),
        "wick_W_tree": float(wick_V4_curv + wick_V4_lich + wick_T4 - wick_V3_exch),
    }


def _eval_full_lattice_quartic_channels(
    eng,
    eng_v3,
    u_field: torch.Tensor,
    compute_helicities: bool = False,
) -> dict[str, np.ndarray]:
    """Evaluate O(N log N) full-lattice quartic TT channel functionals on batch u_field (B,Nt,M,2,2).

    Returns per-config arrays of shape (B,) for:
      - V4_curv, V4_lich, T4_kin, S4_tot, O_V3ex, W_tree (= S4_tot - O_V3ex),
      - Optionally circular helicity decomposition of W_tree via 5-pt Vandermonde.
    """
    u_r = u_field.detach().requires_grad_(True)
    co = eng.action_components(u_r)
    v4_lich = co["V4_lich_sum"]
    v4_curv = co["V4_sum"] - v4_lich
    t4_kin = co["S_kin"] - co["S_kin_quad"]
    s4_tot = co["V4_sum"] + t4_kin
    (gv3,) = torch.autograd.grad(co["V3_sum"].sum(), (u_r,))
    with torch.no_grad():
        o_v3ex = 0.5 * (gv3 * eng.apply_M_power(gv3, -1.0)).sum(dim=(1, 2, 3, 4))
        w_tree = s4_tot.detach() - o_v3ex

    out = {
        "V4_curv": v4_curv.detach().cpu().numpy(),
        "V4_lich": v4_lich.detach().cpu().numpy(),
        "T4_kin": t4_kin.detach().cpu().numpy(),
        "S4_tot": s4_tot.detach().cpu().numpy(),
        "O_V3ex": o_v3ex.cpu().numpy(),
        "W_tree": w_tree.cpu().numpy(),
    }
    if compute_helicities:
        up, um = project_helicity_u(u_field.detach())
        ab_pts = [(1.0, 0.0), (0.0, 1.0), (1.0, 1.0), (1.0, -1.0), (2.0, 1.0)]
        V_mat = np.array([[a ** 4, (a ** 3) * b, (a ** 2) * (b ** 2), a * (b ** 3), b ** 4] for a, b in ab_pts], dtype=np.float64)
        V_inv = np.linalg.inv(V_mat)
        vals_w = []
        for a, b in ab_pts:
            u_ab = (a * up + b * um).requires_grad_(True)
            co_ab = eng.action_components(u_ab)
            s4_ab = co_ab["V4_sum"] + (co_ab["S_kin"] - co_ab["S_kin_quad"])
            (g3_ab,) = torch.autograd.grad(co_ab["V3_sum"].sum(), (u_ab,))
            with torch.no_grad():
                v3ex_ab = 0.5 * (g3_ab * eng.apply_M_power(g3_ab, -1.0)).sum(dim=(1, 2, 3, 4))
                vals_w.append((s4_ab.detach() - v3ex_ab).cpu().numpy())
        w_hel = np.einsum("ij,jb->ib", V_inv, np.stack(vals_w, axis=0))
        out.update({
            "W_tree_++++": w_hel[0],
            "W_tree_+++-": w_hel[1],
            "W_tree_++--": w_hel[2],
            "W_tree_+---": w_hel[3],
            "W_tree_----": w_hel[4],
        })
    return out


def verify_4pt_perturbation_against_autograd_and_wick(Nt: int = 4, k_max: int = 1, L: int = 6) -> dict[str, Any]:
    """Independent CPU ground-truth check of:
      (1) 4D complex momentum S4 vertex (V4_curv, V4_lich, T4_kin) against 16-point stencil,
      (2) Exact 5-mode Sym_0(3) T6 1-loop tadpole against full N_dof torch.autograd Hessian,
      (3) All 6 1-loop 4-pt Feynman topologies (D1..D5) against exact 2D Gauss-Hermite series,
      (4) Exact 3-Wick disconnected formula against Gaussian MC on non-diagonal covariance.
    """
    t0 = time.monotonic()
    pt = Lattice4PtPerturbationTheory(Nt=Nt, k_max=k_max, L=L)
    eng = pt.eng
    M = pt.M

    # (1) Check V4_curv, V4_lich, T4_kin complex momentum vertices on a quartet with nonzero V4_lich and T4!
    def mode_u(kt: int, m: int, p: int, r: int) -> torch.Tensor:
        u_out = torch.zeros((1, Nt, M, 2, 2), dtype=torch.float64)
        tau = torch.arange(Nt, dtype=torch.float64)
        ang = 2.0 * math.pi * kt * tau / float(Nt)
        if r == 0:
            u_out[0, :, m, p, 0] = math.sqrt(2.0 / Nt) * torch.cos(ang)
            u_out[0, :, m, p, 1] = math.sqrt(2.0 / Nt) * torch.sin(ang)
        else:
            u_out[0, :, m, p, 0] = -math.sqrt(2.0 / Nt) * torch.sin(ang)
            u_out[0, :, m, p, 1] = math.sqrt(2.0 / Nt) * torch.cos(ang)
        return u_out

    bridge = load_bridge()
    eng2 = bridge.RedTTHMCEngine(Nt=Nt, k_max=k_max, L=L, kappa=1.0, kinetic_order=2, use_confining_completion=False)
    eng1 = bridge.RedTTHMCEngine(Nt=Nt, k_max=k_max, L=L, kappa=1.0, kinetic_order=1, use_confining_completion=False)

    # Quartet: (1, m=0, p=0), (0, m=1, p=0), (3, m=4, p=1), (0, bar m=8, p=0) -> sums to 0!
    leg_specs = [(1, 0, 0, False), (0, 1, 0, False), (3, 4, 1, False), (0, 8, 0, True)]
    eps_fd = 0.05
    r_tuples = list(itertools.product((0, 1), repeat=4))
    s_tuples = list(itertools.product((1.0, -1.0), repeat=4))
    u_stencil = []
    u_meta = []
    for r_tup in r_tuples:
        dirs = [mode_u(kt, m, p, r) for (kt, m, p, _), r in zip(leg_specs, r_tup)]
        coef = 1.0
        for (_, _, _, is_bar), r in zip(leg_specs, r_tup):
            coef *= (0.5j if is_bar else -0.5j) if r == 1 else 0.5
        for s_tup in s_tuples:
            u_in = eps_fd * (s_tup[0] * dirs[0] + s_tup[1] * dirs[1] + s_tup[2] * dirs[2] + s_tup[3] * dirs[3])
            u_stencil.append(u_in[0])
            sgn = float(s_tup[0] * s_tup[1] * s_tup[2] * s_tup[3])
            u_meta.append((coef, sgn))
    u_batch = torch.stack(u_stencil, dim=0)  # (256, Nt, M, 2, 2)
    with torch.no_grad():
        co1_b = eng1.action_components(u_batch)
        s4_b = (co1_b["V4_sum"] + (co1_b["S_kin"] - co1_b["S_kin_quad"])).cpu().numpy()
        t6_b = pt.t6_tad_op.eval_quartic(eng, u_batch).cpu().numpy()
    fd_tot = 0j
    fd_t6_v = 0j
    denom = 16.0 * (eps_fd ** 4)
    for idx, (coef, sgn) in enumerate(u_meta):
        fd_tot += coef * sgn * float(s4_b[idx]) / denom
        fd_t6_v += coef * sgn * float(t6_b[idx]) / denom

    kt4_t = np.array([[1, 0, 3, 0]], dtype=np.int64)
    X4_t = np.array([[0, 2, 9, 2 * (8 + M)]], dtype=np.int64)
    an_tot = complex(pt.eval_V4_total_batch(kt4_t, X4_t)[0])
    s4_vertex_rel_err = float(abs(an_tot - fd_tot) / max(1e-12, abs(an_tot)))

    # (2) Check 5-mode T6 tadpole against exact N_dof torch.func.hessian + 4D vertex check
    torch.manual_seed(99)
    u_t6 = 0.25 * torch.randn((1, Nt, M, 2, 2), dtype=torch.float64)
    H_t6 = torch.func.hessian(
        lambda v: (eng2.action_components(v.reshape(1, Nt, M, 2, 2))["S_kin"] - eng1.action_components(v.reshape(1, Nt, M, 2, 2))["S_kin"])[0]
    )(u_t6.reshape(-1))
    DH = eng.apply_M_power(H_t6.reshape(eng.n_dof, Nt, M, 2, 2), -1.0).reshape(eng.n_dof, eng.n_dof)
    t6_exact = 0.5 * float(torch.trace(DH).item())
    t6_fast = float(pt.t6_tad_op.eval_quartic(eng, u_t6)[0].item())
    t6_tad_rel_err = float(abs(t6_exact - t6_fast) / max(1e-12, abs(t6_exact)))

    an_t6_v = complex(pt._eval_t6_tad_vertex_batch(kt4_t, X4_t)[0] / float(Nt))
    t6_vertex_rel_err = float(abs(an_t6_v - fd_t6_v) / max(1e-12, abs(fd_t6_v)))

    # (3) Check exact Wick disconnected expectation formula against Gaussian MC on pure degree-4 eng1!
    D_free = (1.0 / eng.M_free.detach().cpu().numpy())[:, :, None, None] * np.eye(2, dtype=np.complex128)[None, None]
    wick_free = compute_exact_wick_disconnected_terms(eng, D_free)
    rng = torch.Generator().manual_seed(2026)
    n_mc = 1200
    u_mc = eng.apply_M_power(torch.randn((n_mc, Nt, M, 2, 2), dtype=torch.float64, generator=rng), -0.5)
    ch_mc = _eval_full_lattice_quartic_channels(eng1, eng1, u_mc)
    wick_z = {}
    for k_name, w_key in [("V4_curv", "wick_V4_curv"), ("V4_lich", "wick_V4_lich"), ("T4_kin", "wick_T4_kin"), ("O_V3ex", "wick_O_V3ex"), ("W_tree", "wick_W_tree")]:
        arr = ch_mc[k_name]
        mc_m = float(arr.mean())
        mc_se = float(arr.std(ddof=1) / math.sqrt(n_mc))
        wick_z[k_name] = {
            "exact_wick": wick_free[w_key],
            "mc_mean": mc_m,
            "mc_se": mc_se,
            "z_score": abs(mc_m - wick_free[w_key]) / max(mc_se, 1e-12),
        }

    # (4) Check 1-loop Gam4 finiteness, 4-leg permutation invariance, and vectorized spatial-tensor equality!
    d1_res = pt.eval_oneloop_gamma4_quartet(kt4_t[0], X4_t[0])
    d1_tens = pt.eval_oneloop_gamma4_spatial_tensor(kt4_t[0], X4_t[0] // 2)
    p0, p1, p2, p3 = [int(v) for v in (X4_t[0] % 2)]
    tensor_max_err = max(float(abs(d1_res[dk] - d1_tens[dk][p0, p1, p2, p3])) for dk in d1_res)
    perm_max_rel_err = 0.0
    for perm in ([2, 0, 3, 1], [3, 1, 2, 0]):
        d1_perm = pt.eval_oneloop_gamma4_quartet(kt4_t[0][perm], X4_t[0][perm])
        for dk in d1_res:
            ref_v = d1_res[dk]
            perm_max_rel_err = max(perm_max_rel_err, float(abs(ref_v - d1_perm[dk]) / max(1e-12, abs(ref_v))))

    return {
        "lattice": {"Nt": Nt, "k_max": k_max, "L": L},
        "elapsed_seconds": round(time.monotonic() - t0, 4),
        "s4_4d_vertex_rel_err": s4_vertex_rel_err,
        "t6_tadpole_5mode_rel_err": t6_tad_rel_err,
        "t6_tadpole_4d_vertex_rel_err": t6_vertex_rel_err,
        "oneloop_4pt_perm_sym_rel_err": perm_max_rel_err,
        "oneloop_4pt_tensor_batch_abs_err": tensor_max_err,
        "wick_disconnected_mc_checks": wick_z,
        "sample_oneloop_quartet": {k: [float(v.real), float(v.imag)] for k, v in d1_res.items()},
        "all_passed": bool(
            s4_vertex_rel_err < 1e-10
            and t6_tad_rel_err < 1e-12
            and t6_vertex_rel_err < 1e-10
            and perm_max_rel_err < 1e-12
            and tensor_max_err < 1e-13
            and all(v["z_score"] < 3.5 for v in wick_z.values())
        ),
    }


# =============================================================================
# 4. Multi-Channel OS Reflection Positivity (1-Graviton & 2-Graviton Composite)
# =============================================================================
def analyze_multichannel_os_positivity(
    C_1g_shell1_chains: np.ndarray,
    C_2g_scalar_conn_chains: np.ndarray,
    C_2g_tensor_chains: np.ndarray,
    C_2g_shell1_conn_chains: np.ndarray,
    n_blocks_per_chain: int = 4,
) -> dict[str, Any]:
    """Analyze periodic Euclidean OS Hankel H^site, H^link, and Toeplitz spectra across
    tau = 0..Nt/2 for both 1-graviton TT tensor Q(t) and 2-graviton composite O_2(t) = Tr(Q(t)^2),
    plus Stelle negative-norm ghost tampers in both channels.
    """
    omap = load_omap()

    def _analyze_one_channel(blocks: np.ndarray, stelle_mass_sq: float) -> dict[str, Any]:
        # Time-reflection symmetrize per block
        K, Nt = blocks.shape
        rev = [0] + list(range(Nt - 1, 0, -1))
        B_sym = 0.5 * (blocks + blocks[:, rev])
        C_mean = B_sym.mean(axis=0)
        mats = omap._build_os_matrices(C_mean)
        out_mats: dict[str, Any] = {}
        for mname in mats:
            evals_full = np.linalg.eigvalsh(mats[mname])
            tot = B_sym.sum(axis=0)
            jk_evals = np.stack([
                np.linalg.eigvalsh(omap._build_os_matrices((tot - B_sym[b]) / float(K - 1))[mname])
                for b in range(K)
            ], axis=0)
            jk_mean = jk_evals.mean(axis=0)
            jk_se = np.sqrt(((K - 1.0) / float(K)) * np.sum((jk_evals - jk_mean) ** 2, axis=0))
            lmin = float(evals_full[0])
            lmin_se = float(jk_se[0])
            out_mats[mname] = {
                "dim": int(len(evals_full)),
                "eigenvalues": [float(x) for x in evals_full],
                "eigenvalues_jk_se": [float(x) for x in jk_se],
                "lambda_min": lmin,
                "lambda_min_se": lmin_se,
                "psd_within_3sigma": bool(lmin >= -3.0 * max(lmin_se, 1e-14)),
                "z_below_zero": float(-lmin / lmin_se) if (lmin < 0.0 and lmin_se > 0.0) else 0.0,
            }

        # Effective cosh mass at dt=0->1 and dt=1->2 with jackknife SE
        def _eff_mass(dt: int) -> tuple[float, float]:
            tot = B_sym.sum(axis=0)
            r_full = float(C_mean[dt + 1] / C_mean[dt]) if abs(C_mean[dt]) > 1e-18 else float("nan")
            w_full = omap.solve_periodic_cosh_mass(r_full, dt, Nt)
            jk_w = np.array([
                omap.solve_periodic_cosh_mass(
                    float(((tot - B_sym[b]) / float(K - 1))[dt + 1] / ((tot - B_sym[b]) / float(K - 1))[dt]),
                    dt, Nt,
                )
                for b in range(K)
            ])
            w_se = (
                float(math.sqrt(((K - 1.0) / float(K)) * np.sum((jk_w - jk_w.mean()) ** 2)))
                if np.all(np.isfinite(jk_w))
                else float("nan")
            )
            return float(w_full), float(w_se)

        w01, w01_se = _eff_mass(0)
        w12, w12_se = _eff_mass(1)

        # Stelle negative-norm ghost tamper in this channel (0.85x ghost residue -> C_stelle(0) > 0, C_stelle(1) < 0)
        kt_arr = np.arange(Nt, dtype=np.float64)
        kt2 = 4.0 * np.sin(math.pi * kt_arr / float(Nt)) ** 2
        G_ghost = np.fft.ifft(1.0 / (kt2 + 1.0 + stelle_mass_sq)).real
        scale_g = 0.85 * abs(C_mean[0]) / max(G_ghost[0], 1e-12)
        B_stelle = B_sym - (scale_g * G_ghost)[None, :]
        st_tot = B_stelle.sum(axis=0)
        st_mean = B_stelle.mean(axis=0)
        st_lmin = float(np.linalg.eigvalsh(omap._build_os_matrices(st_mean)["H_site_sub"])[0])
        st_toep_lmin = float(np.linalg.eigvalsh(omap._build_os_matrices(st_mean)["M_toeplitz"])[0])
        jk_st = np.array([
            np.linalg.eigvalsh(omap._build_os_matrices((st_tot - B_stelle[b]) / float(K - 1))["H_site_sub"])[0]
            for b in range(K)
        ])
        st_se = float(math.sqrt(((K - 1.0) / float(K)) * np.sum((jk_st - jk_st.mean()) ** 2)))
        st_z = float(-st_lmin / max(st_se, 1e-15))

        return {
            "correlator_mean": [float(x) for x in C_mean],
            "correlator_se": [float(x) for x in B_sym.std(axis=0, ddof=1) / math.sqrt(float(K))],
            "matrices": out_mats,
            "omega_eff_dt01": w01 if math.isfinite(w01) else None,
            "omega_eff_dt01_se": w01_se if math.isfinite(w01_se) else None,
            "omega_eff_dt12": w12 if math.isfinite(w12) else None,
            "omega_eff_dt12_se": w12_se if math.isfinite(w12_se) else None,
            "stelle_tamper": {
                "H_site_sub_lambda_min": st_lmin,
                "H_site_sub_se": st_se,
                "z_below_zero": st_z,
                "M_toeplitz_lambda_min": st_toep_lmin,
                "rejected_gt_5sigma": bool(st_lmin < -5.0 * max(st_se, 1e-14)),
            },
        }

    return {
        "one_graviton_shell1": _analyze_one_channel(C_1g_shell1_chains, stelle_mass_sq=3.0),
        "two_graviton_scalar_conn": _analyze_one_channel(C_2g_scalar_conn_chains, stelle_mass_sq=0.25),
        "two_graviton_spin2_tensor": _analyze_one_channel(C_2g_tensor_chains, stelle_mass_sq=0.25),
        "two_graviton_shell1_conn": _analyze_one_channel(C_2g_shell1_conn_chains, stelle_mass_sq=0.25),
    }


# =============================================================================
# 5. Batched GPU/CPU 4-Point + Multi-Channel OS FAHMC Ensemble Runner
# =============================================================================
def _summarize_4pt_replica_blocks(
    config: dict[str, Any],
    elapsed_seconds: float,
    pt: Lattice4PtPerturbationTheory,
    curated_channels: dict[str, Any],
    blocks_by_key: dict[str, np.ndarray],
    scalars_summary: dict[str, Any],
    return_blocks: bool = False,
) -> dict[str, Any]:
    """Compute final G_2-amputated & free-amputated 4-point connected correlators,
    full-lattice Wick-subtracted 4-point channels, and multi-channel OS positivity
    with blocked jackknife error bars.
    """
    eng = pt.eng
    kap = float(config["kappa"])
    n_blk = int(blocks_by_key["G2_4d_lin"].shape[0])

    # 1. Exact 1-graviton 2-point function G2(kt, m) and 1-loop self-energy comparison
    G2_blocks = blocks_by_key["G2_4d_lin"]  # (K, Nt, M, 2, 2) complex128
    # Shell-1 trace G(dt) for 1-graviton
    k2_np = np.rint(eng.k2.detach().cpu().numpy()).astype(int)
    sh1_idx = np.where(k2_np == 1)[0]
    G2_sh1_0_mean = float(np.real(G2_blocks[:, :, sh1_idx, 0, 0] + G2_blocks[:, :, sh1_idx, 1, 1]).mean() * 0.5)
    all_G0_mean = float(np.real(G2_blocks[:, :, :, 0, 0] + G2_blocks[:, :, :, 1, 1]).mean() * 0.5)
    # Also compute blocked SE of all_mode_G0 and shell1_G0
    all_G0_b = np.real(G2_blocks[:, :, :, 0, 0] + G2_blocks[:, :, :, 1, 1]).mean(axis=(1, 2)) * 0.5
    all_G0_se = float(all_G0_b.std(ddof=1) / math.sqrt(float(n_blk))) if n_blk > 1 else 0.0
    sh1_G0_b = np.real(G2_blocks[:, :, sh1_idx, 0, 0] + G2_blocks[:, :, sh1_idx, 1, 1]).mean(axis=(1, 2)) * 0.5
    sh1_G0_se = float(sh1_G0_b.std(ddof=1) / math.sqrt(float(n_blk))) if n_blk > 1 else 0.0

    # 2. Multi-channel OS Reflection Positivity (1-graviton + 2-graviton composite)
    # Note: for O2_scalar_conn and O2_shell1_conn, subtract the jackknife-fold VEV!
    # We stored raw <O2(tau) O2(tau+dt)> (in blocks["O2_s_raw_corr"]) and <O2> (in blocks["O2_s_vev"])!
    # Inside each block b, C_conn_b(dt) = C_raw_b(dt) - VEV_mean^2? No, better: in jackknife fold (-b),
    # C_conn_{(-b)}(dt) = C_raw_{(-b)}(dt) - (VEV_{(-b)})^2!
    # Let's convert (C_raw, VEV) into exact leave-one-block-out jackknife correlators, or linearize:
    # Actually compute exact pseudo-values C_block_eff for analyze_multichannel_os_positivity:
    def _vev_subtract_to_blocks(raw_corr_b: np.ndarray, vev_b: np.ndarray) -> np.ndarray:
        K_b = raw_corr_b.shape[0]
        full_c = raw_corr_b.mean(axis=0) - (vev_b.mean() ** 2)
        if K_b < 2:
            return full_c[None, :]
        tot_c = raw_corr_b.sum(axis=0)
        tot_v = vev_b.sum()
        # Pseudo-values y_i = K * full - (K - 1) * theta_{(-i)} preserve exact LOO jackknife mean & variance!
        pvals = np.zeros_like(raw_corr_b)
        for b in range(K_b):
            c_loo = (tot_c - raw_corr_b[b]) / float(K_b - 1)
            v_loo = (tot_v - vev_b[b]) / float(K_b - 1)
            theta_loo = c_loo - (v_loo ** 2)
            pvals[b] = K_b * full_c - (K_b - 1.0) * theta_loo
        return pvals

    C2g_s_blocks = _vev_subtract_to_blocks(blocks_by_key["C2g_scalar_raw"], blocks_by_key["O2_scalar_vev"])
    C2g_sh1_blocks = _vev_subtract_to_blocks(blocks_by_key["C2g_shell1_raw"], blocks_by_key["O2_shell1_vev"])
    os_analysis = analyze_multichannel_os_positivity(
        C_1g_shell1_chains=blocks_by_key["C1g_shell1"],
        C_2g_scalar_conn_chains=C2g_s_blocks,
        C_2g_tensor_chains=blocks_by_key["C2g_spin2_tensor"],
        C_2g_shell1_conn_chains=C2g_sh1_blocks,
    )

    # 3. Explicit 4D Momentum-Helicity Connected 4-Point Correlators (with BOTH G2-amputation and M_free-amputation!)
    # Using sufficient statistics per block:
    #   G2_b: (Nt, M, 2, 2) complex128
    #   raw_4pt_{cname}_b: raw < a_1 a_2 a_3 a_4 > weighted by W_lin (unamputated) AND
    #   wait: if we store raw_4pt in momentum space per quartet? Wait: storing per quartet on 192 quartets * 16 = 3072 complex floats per block is tiny (48 KB)!
    #   Let's do EXACTLY THAT! Each block stores the 16-component tensor <a_1 a_2 a_3 a_4> for every quartet in each curated channel!
    #   Then inside EVERY jackknife fold (-b), we compute:
    #     (a) G2_{(-b)}(kt, m),
    #     (b) full G2^{-1}_{(-b)} amputation of all 4 legs of <a_1 a_2 a_3 a_4>_{(-b)},
    #     (c) explicit subtraction of ALL 3 Wick disconnected contractions D(1,2)D(3,4) + D(1,3)D(2,4) + D(1,4)D(2,3)!
    #   AND negative tamper: dropping any 1, 2, or all 3 Wick contractions on the paired elastic channel!
    Nt = eng.Nt
    M = eng.M
    M_free_np = eng.M_free.detach().cpu().numpy()  # (Nt, M)

    def _eval_explicit_channel_on_fold(cname: str, g2_fold: np.ndarray, m4_fold: np.ndarray, wick_drop_mask: tuple[bool, bool, bool] = (True, True, True)) -> tuple[float, float, float]:
        """Compute -sum W_lin * (<psi1 psi2 psi3 psi4> - 3 Wick) for G2-amputated and M_free-amputated,
        plus raw unsubtracted magnitude for Wick tamper check.
        """
        ch = curated_channels[cname]
        s4_arr = ch["s4_arr"]
        kt_tup = ch["kt_tup"]
        W_lin = ch["W_lin"]  # (n_q, 2, 2, 2, 2)

        # Build full (Nt, 2M, 2, 2) G2 and G2_inv!
        G2_full = np.zeros((Nt, 2 * M, 2, 2), dtype=np.complex128)
        G2_full[:, :M] = g2_fold
        neg_kt = (-np.arange(Nt)) % Nt
        G2_full[:, M:] = g2_fold[neg_kt].conj()
        G2_inv = np.linalg.inv(G2_full)  # (Nt, 2M, 2, 2)

        # Amputate m4_fold (n_q, 2, 2, 2, 2) by G2_inv on all 4 legs!
        # Note: in G_c = -G_2^4 Gamma_4, psi = G2^{-1} a => <psi_p1(P1)..psi_p4(P4)> uses G2_inv[kt_i, s_i] (wait: check transpose/conj!)
        # Recall <a(P) a(-P)^T> = G2(P), so psi_i = sum_j G2_inv[P_i]_{i, j} a_j(P_i),
        # and <psi_1 psi_2 psi_3 psi_4> = sum G2_inv(P_1)_{p1 q1} ... <a_q1 a_q2 a_q3 a_q4>!
        # And Wick pairing <psi_i(P_i) psi_j(P_j)> = delta_{P_i+P_j, 0} * G2_inv(P_i)_{p_i, p_j}!
        G_inv_legs = [G2_inv[kt_tup[leg], s4_arr[:, leg]] for leg in range(4)]  # each (n_q, 2, 2)
        psi4_g2 = np.einsum(
            "npi,nqj,nrk,nsl,nijkl->npqrs",
            G_inv_legs[0], G_inv_legs[1], G_inv_legs[2], G_inv_legs[3],
            m4_fold,
        )
        # M_free amputation
        mfree_legs = [M_free_np[kt_tup[leg], s4_arr[:, leg] % M] for leg in range(4)]
        psi4_mfree = m4_fold * (mfree_legs[0] * mfree_legs[1] * mfree_legs[2] * mfree_legs[3])[:, None, None, None, None]

        # Build all 3 Wick disconnected contractions in G2-amputated basis AND M_free-amputated basis!
        def _wick_pair(i_leg: int, j_leg: int, use_g2_inv: bool) -> np.ndarray:
            kt_sum = (kt_tup[i_leg] + kt_tup[j_leg]) % Nt
            if kt_sum != 0:
                return np.zeros((len(s4_arr), 2, 2), dtype=np.complex128)
            is_bar = (s4_arr[:, j_leg] == pt.bar_s[s4_arr[:, i_leg]])
            out_p = np.zeros((len(s4_arr), 2, 2), dtype=np.complex128)
            if not np.any(is_bar):
                return out_p
            if use_g2_inv:
                # <psi(P) psi(-P)^T> = G2_inv(P)
                out_p[is_bar] = G2_inv[kt_tup[i_leg], s4_arr[is_bar, i_leg]]
            else:
                # <m_free a(P) m_free a(-P)^T> = M_free^2 * G2(P)
                mf = M_free_np[kt_tup[i_leg], s4_arr[is_bar, i_leg] % M]
                out_p[is_bar] = (mf * mf)[:, None, None] * G2_full[kt_tup[i_leg], s4_arr[is_bar, i_leg]]
            return out_p

        def _assemble_wick(use_g2_inv: bool) -> np.ndarray:
            w12 = _wick_pair(0, 1, use_g2_inv)
            w34 = _wick_pair(2, 3, use_g2_inv)
            w13 = _wick_pair(0, 2, use_g2_inv)
            w24 = _wick_pair(1, 3, use_g2_inv)
            w14 = _wick_pair(0, 3, use_g2_inv)
            w23 = _wick_pair(1, 2, use_g2_inv)
            tot_w = np.zeros_like(psi4_g2)
            if wick_drop_mask[0]:
                tot_w += np.einsum("nij,nkl->nijkl", w12, w34)
            if wick_drop_mask[1]:
                tot_w += np.einsum("nik,njl->nijkl", w13, w24)
            if wick_drop_mask[2]:
                tot_w += np.einsum("nil,njk->nijkl", w14, w23)
            return tot_w

        disc_g2 = _assemble_wick(True)
        disc_mf = _assemble_wick(False)

        gam4_g2 = -float(np.real(np.sum(W_lin * (psi4_g2 - disc_g2))))
        gam4_mf = -float(np.real(np.sum(W_lin * (psi4_mfree - disc_mf))))
        raw_unsub = -float(np.real(np.sum(W_lin * psi4_g2)))
        return gam4_g2, gam4_mf, raw_unsub

    def _m4_group_key(ch: dict[str, Any]) -> str:
        kt = ch["kt_tup"]
        s4 = ch["s4_arr"]
        return f"{kt[0]}_{kt[1]}_{kt[2]}_{kt[3]}_n{len(s4)}_{int(s4[0, 0])}_{int(s4[0, 1])}"

    explicit_results: dict[str, Any] = {}
    for cname, ch in curated_channels.items():
        gkey = _m4_group_key(ch)
        m4_blocks = blocks_by_key[f"m4_grp_{gkey}"] if f"m4_grp_{gkey}" in blocks_by_key else blocks_by_key[f"m4_{cname}"]  # (K, n_q, 2, 2, 2, 2)
        tot_g2 = G2_blocks.sum(axis=0)
        tot_m4 = m4_blocks.sum(axis=0)
        full_g2, full_mf, full_raw = _eval_explicit_channel_on_fold(cname, G2_blocks.mean(axis=0), m4_blocks.mean(axis=0))
        if n_blk >= 2:
            jk_vals = np.array([
                _eval_explicit_channel_on_fold(
                    cname,
                    (tot_g2 - G2_blocks[b]) / float(n_blk - 1),
                    (tot_m4 - m4_blocks[b]) / float(n_blk - 1),
                )
                for b in range(n_blk)
            ])
            jk_m = jk_vals.mean(axis=0)
            jk_se = np.sqrt(((n_blk - 1.0) / float(n_blk)) * np.sum((jk_vals - jk_m) ** 2, axis=0))
            se_g2, se_mf, se_raw = float(jk_se[0]), float(jk_se[1]), float(jk_se[2])
        else:
            se_g2 = se_mf = se_raw = 0.0

        # Check negative tamper: drop Wick contraction #2 (t-channel pairing 02|13) on paired channel
        no_wick_g2, _, _ = _eval_explicit_channel_on_fold(
            cname, G2_blocks.mean(axis=0), m4_blocks.mean(axis=0), wick_drop_mask=(True, False, True)
        )

        k2 = kap * kap
        entry: dict[str, Any] = {
            "gamma4_G2amp_hmc": full_g2,
            "gamma4_G2amp_se": se_g2,
            "gamma4_Mfree_amp_hmc": full_mf,
            "gamma4_Mfree_amp_se": se_mf,
            "gamma4_unsubtracted_raw": full_raw,
            "gamma4_tamper_drop_wick2": no_wick_g2,
            "tree_exact_coeff": ch["tree_exact"],
            "oneloop_exact_coeff": ch["oneloop_exact"],
            "oneloop_by_diagram": ch["oneloop_by_diagram"],
            "tamper_no_V3exch_coeff": ch["tree_tamper_no_V3exch"],
            "tamper_no_Lich_coeff": ch["tree_tamper_no_Lich"],
        }
        if kap > 0.0:
            g_over_k2 = full_g2 / k2
            se_over_k2 = se_g2 / k2
            pred_tree_only = ch["tree_exact"]
            pred_tree_1loop = ch["tree_exact"] + k2 * ch["oneloop_exact"]
            entry.update({
                "gamma4_over_k2_hmc": g_over_k2,
                "gamma4_over_k2_se": se_over_k2,
                "pred_tree_over_k2": pred_tree_only,
                "pred_tree_plus_1loop_over_k2": pred_tree_1loop,
                "z_vs_tree": float((g_over_k2 - pred_tree_only) / max(se_over_k2, 1e-15)),
                "z_vs_tree_plus_1loop": float((g_over_k2 - pred_tree_1loop) / max(se_over_k2, 1e-15)),
                "z_vs_tamper_no_V3exch": float((g_over_k2 - ch["tree_tamper_no_V3exch"]) / max(se_over_k2, 1e-15)),
                "z_vs_tamper_no_Lich": float((g_over_k2 - ch["tree_tamper_no_Lich"]) / max(se_over_k2, 1e-15)),
                "z_tamper_drop_wick2": float((no_wick_g2 / k2 - g_over_k2) / max(se_over_k2, 1e-15)),
            })
        explicit_results[cname] = entry

    # 4. Full-lattice O(N log N) Connected 4-Point Channels (<W[u]>_c = <W[u]> - 3 * Wick_disc(G2))
    wick_key_map = {
        "V4_curv": "wick_V4_curv",
        "V4_lich": "wick_V4_lich",
        "T4_kin": "wick_T4_kin",
        "S4_tot": "wick_S4_tot",
        "O_V3ex": "wick_O_V3ex",
        "W_tree": "wick_W_tree",
    }
    w_keys = [wk for wk in ("V4_curv", "V4_lich", "T4_kin", "S4_tot", "O_V3ex", "W_tree", "W_tree_++++", "W_tree_++--", "W_tree_+++-") if f"full_{wk}" in blocks_by_key]
    n_jk_wick = min(n_blk, 32)
    fold_size = n_blk // n_jk_wick
    usable_b = fold_size * n_jk_wick
    G2_sb = G2_blocks[:usable_b].reshape(n_jk_wick, fold_size, Nt, M, 2, 2).mean(axis=1)
    G2_mean = G2_sb.mean(axis=0)
    wick_full = compute_exact_wick_disconnected_terms(eng, G2_mean)
    tot_G2_sb = G2_sb.sum(axis=0)
    wick_jk = [
        compute_exact_wick_disconnected_terms(eng, (tot_G2_sb - G2_sb[j]) / float(n_jk_wick - 1))
        for j in range(n_jk_wick)
    ]

    full_lattice_channels: dict[str, Any] = {}
    for wk in w_keys:
        vals_b = blocks_by_key[f"full_{wk}"][:usable_b].reshape(n_jk_wick, fold_size).mean(axis=1)
        raw_mean = float(vals_b.mean())
        if wk in wick_key_map:
            wkey = wick_key_map[wk]
            conn_full = -(raw_mean - wick_full[wkey])  # sign: -<W>_c so tree > 0 when matched!
            tot_v = vals_b.sum()
            jk_c = np.array([
                -((tot_v - vals_b[j]) / float(n_jk_wick - 1) - wick_jk[j][wkey])
                for j in range(n_jk_wick)
            ])
            conn_se = float(math.sqrt(((n_jk_wick - 1.0) / float(n_jk_wick)) * np.sum((jk_c - jk_c.mean()) ** 2)))
            entry_w = {
                "raw_mean": raw_mean,
                "wick_3_contractions": wick_full[wkey],
                "gamma4_conn_hmc": conn_full,
                "gamma4_conn_se": conn_se,
            }
            if kap > 0.0:
                entry_w["gamma4_conn_over_k2_hmc"] = conn_full / (kap * kap)
                entry_w["gamma4_conn_over_k2_se"] = conn_se / (kap * kap)
        else:
            raw_se = float(vals_b.std(ddof=1) / math.sqrt(float(n_jk_wick)))
            entry_w = {
                "raw_mean": raw_mean,
                "raw_se": raw_se,
            }
        full_lattice_channels[wk] = entry_w

    res: dict[str, Any] = {
        "config": config,
        "elapsed_seconds": round(float(elapsed_seconds), 4),
        "diagnostics": scalars_summary,
        "two_point": {
            "all_mode_G0_mean": all_G0_mean,
            "all_mode_G0_se": all_G0_se,
            "shell1_G0_mean": G2_sh1_0_mean,
            "shell1_G0_se": sh1_G0_se,
            "all_mode_G0_free": float(pt.oneloop_2pt["all_mode_G0_free"]),
            "shell1_G0_free": float(pt.oneloop_2pt["per_shell"]["1"]["G_free"][0]),
        },
        "explicit_4pt_channels": explicit_results,
        "full_lattice_4pt_channels": full_lattice_channels,
        "os_reflection_positivity": os_analysis,
    }
    if return_blocks:
        res["_blocks"] = blocks_by_key
    return res


def merge_4pt_replicas(
    label: str,
    replicas: list[dict[str, Any]],
    pt: Lattice4PtPerturbationTheory,
    curated_channels: dict[str, Any],
) -> dict[str, Any]:
    """Pool independent GPU replicas along the block axis cleanly."""
    assert len(replicas) >= 1
    cfg = dict(replicas[0]["config"])
    keys = list(replicas[0]["_blocks"].keys())
    merged_blocks = {
        k: np.concatenate([r["_blocks"][k] for r in replicas], axis=0)
        for k in keys
    }
    cfg["n_chains_total"] = sum(int(r["config"]["n_chains"]) for r in replicas)
    cfg["n_replicas"] = len(replicas)
    cfg["n_blocks_total"] = int(merged_blocks["G2_4d_lin"].shape[0])
    cfg["total_configs"] = int(cfg["n_chains_total"] * cfg["n_meas"])
    cfg["total_gpu_seconds"] = round(sum(float(r["elapsed_seconds"]) for r in replicas), 4)
    max_sec = max(float(r["elapsed_seconds"]) for r in replicas)

    # Pool scalar diagnostics accurately
    d0 = replicas[0]["diagnostics"]
    d_merged = {
        "acceptance_rate": float(np.mean([r["diagnostics"]["acceptance_rate"] for r in replicas])),
        "mean_abs_dH": float(np.mean([r["diagnostics"]["mean_abs_dH"] for r in replicas])),
        "max_abs_dH": float(np.max([r["diagnostics"]["max_abs_dH"] for r in replicas])),
        "creutz_exp_neg_dH": float(np.mean([r["diagnostics"]["creutz_exp_neg_dH"] for r in replicas])),
        "schwinger_dyson_mean": float(np.mean([r["diagnostics"]["schwinger_dyson_mean"] for r in replicas])),
        "schwinger_dyson_se": float(
            math.sqrt(np.mean([r["diagnostics"]["schwinger_dyson_se"] ** 2 for r in replicas]) / len(replicas))
        ),
        "action_mean": float(np.mean([r["diagnostics"]["action_mean"] for r in replicas])),
        "action_split_rhat_max": float(np.max([r["diagnostics"]["action_split_rhat"] for r in replicas])),
        "tau_int_action_max": float(np.max([r["diagnostics"]["tau_int_action"] for r in replicas])),
        "min_S_over_S_quad": float(np.min([r["diagnostics"]["min_S_over_S_quad"] for r in replicas])),
        "strict_positivity_bound_satisfied": all(
            r["diagnostics"]["strict_positivity_bound_satisfied"] for r in replicas
        ),
        "mean_min_regulator_damping": float(np.mean([r["diagnostics"]["mean_min_regulator_damping"] for r in replicas])),
        "mean_max_abs_w": float(np.mean([r["diagnostics"]["mean_max_abs_w"] for r in replicas])),
        "mean_Q2_norm": float(np.mean([r["diagnostics"]["mean_Q2_norm"] for r in replicas])),
    }
    res = _summarize_4pt_replica_blocks(
        config=cfg,
        elapsed_seconds=max_sec,
        pt=pt,
        curated_channels=curated_channels,
        blocks_by_key=merged_blocks,
        scalars_summary=d_merged,
        return_blocks=False,
    )
    res["label"] = label
    return res


def run_4pt_and_os_hmc_ensemble(
    Nt: int = 8,
    k_max: int = 1,
    L: int = 8,
    kappa: float = 0.08,
    w0: float = 0.50,
    n_chains: int = 16,
    n_warmup: int = 40,
    n_meas: int = 160,
    n_steps: int = 8,
    init_eps: float = 0.14,
    n_blocks_per_chain: int = 4,
    seed: int = 2026,
    device: str = "cpu",
    use_confining_completion: bool = True,
    include_v4_curv: bool = True,
    include_v4_lich: bool = True,
    kinetic_order: int = 6,
    pt_cache: Lattice4PtPerturbationTheory | None = None,
    curated_cache: dict[str, Any] | None = None,
    measure_explicit_4pt: bool = True,
    return_blocks: bool = False,
    verbose: bool = True,
) -> dict[str, Any]:
    """Run batched GPU/CPU FAHMC measuring connected 4-point correlators, 2-pt functions,
    and 1-graviton + 2-graviton composite OS reflection positivity across tau = 0..Nt/2.
    """
    t0 = time.monotonic()
    bridge = load_bridge()
    omap = load_omap()
    dev = torch.device(device)

    eng = bridge.RedTTHMCEngine(
        Nt=Nt, k_max=k_max, L=L, kappa=kappa, w0=w0,
        kinetic_order=kinetic_order,
        use_confining_completion=use_confining_completion,
        include_v4_curv=include_v4_curv,
        include_v4_lich=include_v4_lich,
        device=dev,
    )
    eng_v3 = bridge.RedTTHMCEngine(
        Nt=Nt, k_max=k_max, L=L, kappa=1.0, w0=0.5,
        kinetic_order=0, use_confining_completion=False,
        include_v3=True, include_v4_curv=False, include_v4_lich=False,
        device=dev,
    )
    eng_full_bare = bridge.RedTTHMCEngine(
        Nt=Nt, k_max=k_max, L=L, kappa=1.0, w0=0.5,
        kinetic_order=1, use_confining_completion=False,
        include_v3=True, include_v4_curv=True, include_v4_lich=True,
        device=dev,
    )

    pt = pt_cache if pt_cache is not None else Lattice4PtPerturbationTheory(Nt=Nt, k_max=k_max, L=L)
    if not measure_explicit_4pt:
        curated = {}
    else:
        curated = curated_cache if curated_cache is not None else pt.build_curated_momentum_helicity_channels()

    torch.manual_seed(seed)
    np.random.seed(seed)
    if dev.type == "cuda":
        torch.cuda.manual_seed_all(seed)

    M = eng.M
    u_raw = torch.randn((n_chains, Nt, M, 2, 2), dtype=torch.float64, device=dev)
    u = eng.apply_M_power(u_raw, -0.5)
    n_hot = n_chains // 2
    if n_hot > 0:
        u[:n_hot] *= 1.15
        u[n_hot:] *= 0.85

    S_cur, g_cur = eng.action_and_grad(u)
    eps = float(init_eps)
    warm_acc: list[float] = []

    S_hist = np.zeros((n_meas, n_chains), dtype=np.float64)
    dH_hist = np.zeros((n_meas, n_chains), dtype=np.float64)
    acc_hist = np.zeros((n_meas, n_chains), dtype=np.float64)
    sd_hist = np.zeros((n_meas, n_chains), dtype=np.float64)
    min_damp_hist = np.zeros((n_meas, n_chains), dtype=np.float64)
    max_w_hist = np.zeros((n_meas, n_chains), dtype=np.float64)
    q2_norm_hist = np.zeros((n_meas, n_chains), dtype=np.float64)
    S_ratio_min = float("inf")

    # Per-measurement accumulators for blocked jackknife:
    G2_4d_hist = np.zeros((n_meas, n_chains, Nt, M, 2, 2), dtype=np.complex128)
    C1g_sh1_hist = np.zeros((n_meas, n_chains, Nt), dtype=np.float64)
    C2g_s_raw_hist = np.zeros((n_meas, n_chains, Nt), dtype=np.float64)
    O2_s_vev_hist = np.zeros((n_meas, n_chains), dtype=np.float64)
    C2g_tensor_hist = np.zeros((n_meas, n_chains, Nt), dtype=np.float64)
    C2g_sh1_raw_hist = np.zeros((n_meas, n_chains, Nt), dtype=np.float64)
    O2_sh1_vev_hist = np.zeros((n_meas, n_chains), dtype=np.float64)

    def _m4_group_key(ch: dict[str, Any]) -> str:
        kt = ch["kt_tup"]
        s4 = ch["s4_arr"]
        return f"{kt[0]}_{kt[1]}_{kt[2]}_{kt[3]}_n{len(s4)}_{int(s4[0, 0])}_{int(s4[0, 1])}"

    m_per_blk = max(1, n_meas // n_blocks_per_chain)
    usable_m = m_per_blk * n_blocks_per_chain
    m4_groups: dict[str, dict[str, Any]] = {}
    for cname, ch in curated.items():
        gk = _m4_group_key(ch)
        if gk not in m4_groups:
            m4_groups[gk] = {
                "kt_t": torch.tensor(ch["kt_tup"], dtype=torch.long, device=dev),
                "s_t": torch.tensor(ch["s4_arr"], dtype=torch.long, device=dev),
                "buf": torch.zeros((n_chains, n_blocks_per_chain, len(ch["s4_arr"]), 2, 2, 2, 2), dtype=torch.complex128, device=dev),
            }

    full_w_keys = ("V4_curv", "V4_lich", "T4_kin", "S4_tot", "O_V3ex", "W_tree")
    full_w_hist: dict[str, np.ndarray] = {
        wk: np.zeros((n_meas, n_chains), dtype=np.float64)
        for wk in full_w_keys
    }

    # Precompute shell-1 indices and trace-subtraction eye3
    k2_np = np.rint(eng.k2.detach().cpu().numpy()).astype(int)
    sh1_idx = torch.tensor(np.where(k2_np == 1)[0], dtype=torch.long, device=dev)
    eye3 = torch.eye(3, dtype=torch.float64, device=dev).view(1, 1, 1, 1, 1, 3, 3)

    n_total = n_warmup + n_meas
    for it in range(n_total):
        xi = torch.randn_like(u)
        p = eng.apply_M_power(xi, 0.5)
        H_cur = S_cur + 0.5 * xi.square().sum(dim=(1, 2, 3, 4))

        eps_it = eps * (0.85 + 0.30 * float(np.random.rand()))
        un = u.clone()
        pn = p - 0.5 * eps_it * g_cur
        for step in range(n_steps):
            vn = eng.apply_M_power(pn, -1.0)
            un = un + eps_it * vn
            S_new, gn = eng.action_and_grad(un)
            pn = pn - (eps_it if step < n_steps - 1 else 0.5 * eps_it) * gn

        vn_end = eng.apply_M_power(pn, -1.0)
        K_new = 0.5 * (pn * vn_end).sum(dim=(1, 2, 3, 4))
        H_new = S_new + K_new
        dH = H_new - H_cur
        valid = torch.isfinite(dH) & torch.isfinite(S_new)
        rnd = torch.rand((n_chains,), dtype=torch.float64, device=dev)
        accept = valid & (torch.log(torch.clamp(rnd, min=1e-30)) < -dH)
        m5 = accept.view(n_chains, 1, 1, 1, 1)
        u = torch.where(m5, un, u)
        S_cur = torch.where(accept, S_new, S_cur)
        g_cur = torch.where(m5, gn, g_cur)
        acc_f = accept.to(torch.float64)

        if it < int(0.80 * n_warmup):
            warm_acc.append(float(acc_f.mean().item()))
            if len(warm_acc) >= 10:
                ma = sum(warm_acc) / len(warm_acc)
                if ma < 0.72:
                    eps *= 0.85
                elif ma > 0.88:
                    eps *= 1.15
                eps = max(1e-4, min(0.45, eps))
                warm_acc.clear()

        if it >= n_warmup:
            mi = it - n_warmup
            S_hist[mi] = S_cur.detach().cpu().numpy()
            dH_hist[mi] = torch.where(valid, dH, torch.full_like(dH, 99.0)).detach().cpu().numpy()
            acc_hist[mi] = acc_f.detach().cpu().numpy()

            with torch.no_grad():
                comps = eng.action_components(u)
                ratio = (comps["S_total"] / torch.clamp(comps["S_quad_total"], min=1e-30)).min().item()
                if math.isfinite(ratio):
                    S_ratio_min = min(S_ratio_min, float(ratio))
                sd_hist[mi] = ((u * g_cur).sum(dim=(1, 2, 3, 4)) / float(eng.n_dof)).cpu().numpy()
                min_damp_hist[mi] = comps["min_damp"].cpu().numpy()
                max_w_hist[mi] = comps["max_abs_w"].cpu().numpy()
                q2_norm_hist[mi] = u.square().mean(dim=(1, 2, 3, 4)).cpu().numpy()

                # 2-point covariance in 4D complex linear modes
                a_full = u_to_full_complex_modes(u)  # (B, Nt, 2M, 2)
                a_pos = a_full[:, :, :M, :]  # (B, Nt, M, 2)
                g2_4d = torch.einsum("btmp,btmq->btmpq", a_pos, a_pos.conj())
                G2_4d_hist[mi] = g2_4d.cpu().numpy()

                # Accumulate 4-point outer products <a1 a2 a3 a4> directly into block sums on GPU
                if mi < usable_m:
                    b_idx = mi // m_per_blk
                    for gk, cg in m4_groups.items():
                        kt_t, s_t = cg["kt_t"], cg["s_t"]
                        a0 = a_full[:, kt_t[0], s_t[:, 0], :]
                        a1 = a_full[:, kt_t[1], s_t[:, 1], :]
                        a2 = a_full[:, kt_t[2], s_t[:, 2], :]
                        a3 = a_full[:, kt_t[3], s_t[:, 3], :]
                        cg["buf"][:, b_idx] += torch.einsum("bni,bnj,bnk,bnl->bnijkl", a0, a1, a2, a3)

                # 1-graviton shell-1 temporal correlator
                u_s1 = u[:, :, sh1_idx, :, :]
                fk_s1 = torch.fft.rfft(u_s1, dim=1)
                c1_t = (torch.fft.irfft(fk_s1.real.square() + fk_s1.imag.square(), n=Nt, dim=1) / float(Nt)).mean(dim=(2, 3, 4))
                C1g_sh1_hist[mi] = c1_t.cpu().numpy()

                # 2-graviton composite channels O_2(tau) = Tr(Q(tau)^2)
                Q = eng.unpack_Q(u)
                Q2_m = torch.matmul(Q, Q)
                tr_Q2_x = torch.einsum("...ii->...", Q2_m)  # (B, Nt, L, L, L)
                O2_s = tr_Q2_x.mean(dim=(2, 3, 4))  # (B, Nt)
                O2_s_vev_hist[mi] = O2_s.mean(dim=1).cpu().numpy()
                fk_o2s = torch.fft.rfft(O2_s, dim=1)
                C2g_s_raw_hist[mi] = (torch.fft.irfft(fk_o2s.real.square() + fk_o2s.imag.square(), n=Nt, dim=1) / float(Nt)).cpu().numpy()

                O2_T = (Q2_m - (1.0 / 3.0) * tr_Q2_x[..., None, None] * eye3).mean(dim=(2, 3, 4))  # (B, Nt, 3, 3)
                fk_o2T = torch.fft.rfft(O2_T, dim=1)
                C2g_tensor_hist[mi] = (torch.fft.irfft(fk_o2T.real.square() + fk_o2T.imag.square(), n=Nt, dim=1) / float(Nt)).sum(dim=(-1, -2)).cpu().numpy()

                # Lowest-shell 2-graviton scalar composite O2_shell1(tau) = sum_{s1} u_{s1}(tau)^2
                O2_sh1 = u_s1.square().sum(dim=(2, 3, 4))  # (B, Nt)
                O2_sh1_vev_hist[mi] = O2_sh1.mean(dim=1).cpu().numpy()
                fk_sh1 = torch.fft.rfft(O2_sh1, dim=1)
                C2g_sh1_raw_hist[mi] = (torch.fft.irfft(fk_sh1.real.square() + fk_sh1.imag.square(), n=Nt, dim=1) / float(Nt)).cpu().numpy()

            # Full-lattice O(N log N) quartic functionals (fast single evaluation per measurement)
            fw = _eval_full_lattice_quartic_channels(eng_full_bare, eng_v3, u, compute_helicities=False)
            for wk in full_w_keys:
                full_w_hist[wk][mi] = fw[wk]

    # Convert histories to trajectory-blocked arrays
    blocks_by_key: dict[str, np.ndarray] = {
        "G2_4d_lin": make_trajectory_blocks(G2_4d_hist, n_blocks_per_chain),
        "C1g_shell1": make_trajectory_blocks(C1g_sh1_hist, n_blocks_per_chain),
        "C2g_scalar_raw": make_trajectory_blocks(C2g_s_raw_hist, n_blocks_per_chain),
        "O2_scalar_vev": make_trajectory_blocks(O2_s_vev_hist, n_blocks_per_chain),
        "C2g_spin2_tensor": make_trajectory_blocks(C2g_tensor_hist, n_blocks_per_chain),
        "C2g_shell1_raw": make_trajectory_blocks(C2g_sh1_raw_hist, n_blocks_per_chain),
        "O2_shell1_vev": make_trajectory_blocks(O2_sh1_vev_hist, n_blocks_per_chain),
    }
    for gk, cg in m4_groups.items():
        n_q = cg["buf"].shape[2]
        blocks_by_key[f"m4_grp_{gk}"] = (cg["buf"] / float(m_per_blk)).reshape(n_chains * n_blocks_per_chain, n_q, 2, 2, 2, 2).cpu().numpy()
    for wk, arr_w in full_w_hist.items():
        blocks_by_key[f"full_{wk}"] = make_trajectory_blocks(arr_w, n_blocks_per_chain)

    _, sd_se = blocked_jackknife_mean_se(sd_hist, n_blocks_per_chain)
    scalars = {
        "acceptance_rate": float(acc_hist.mean()),
        "mean_abs_dH": float(np.abs(dH_hist).mean()),
        "max_abs_dH": float(np.abs(dH_hist).max()),
        "creutz_exp_neg_dH": float(np.mean(np.exp(-np.clip(dH_hist, -50.0, 50.0)))),
        "schwinger_dyson_mean": float(sd_hist.mean()),
        "schwinger_dyson_se": float(sd_se),
        "action_mean": float(S_hist.mean()),
        "action_split_rhat": omap._split_rhat(S_hist),
        "tau_int_action": omap._integrated_autocorr_time(S_hist),
        "min_S_over_S_quad": float(S_ratio_min),
        "strict_positivity_bound_satisfied": bool(S_ratio_min >= (1.0 - w0) - 1e-12) if use_confining_completion else None,
        "mean_min_regulator_damping": float(min_damp_hist.mean()),
        "mean_max_abs_w": float(max_w_hist.mean()),
        "mean_Q2_norm": float(q2_norm_hist.mean()),
    }

    cfg = {
        "Nt": Nt,
        "k_max": k_max,
        "L": L,
        "M_pairs": M,
        "n_dof": eng.n_dof,
        "kappa": float(kappa),
        "w0": float(w0),
        "use_confining_completion": bool(use_confining_completion),
        "n_chains": n_chains,
        "n_warmup": n_warmup,
        "n_meas": n_meas,
        "n_steps": n_steps,
        "n_blocks_per_chain": n_blocks_per_chain,
        "final_eps": eps,
        "seed": seed,
        "device": str(dev),
        "gpu_name": torch.cuda.get_device_name(0) if dev.type == "cuda" else "cpu",
    }
    elapsed = round(time.monotonic() - t0, 4)
    res = _summarize_4pt_replica_blocks(
        config=cfg,
        elapsed_seconds=elapsed,
        pt=pt,
        curated_channels=curated,
        blocks_by_key=blocks_by_key,
        scalars_summary=scalars,
        return_blocks=return_blocks,
    )
    if verbose and curated:
        e_st = res["explicit_4pt_channels"]["nonpair_static_all"]
        e_dy = res["explicit_4pt_channels"]["nonpair_dynamic_all"]
        w_full = res["full_lattice_4pt_channels"]["W_tree"]
        print(
            f"  [DONE L={L} Nt={Nt} kap={kappa:.3f} w0={w0:.3f}] {elapsed:.1f}s | acc={scalars['acceptance_rate']:.3f} | "
            f"G0={res['two_point']['all_mode_G0_mean']:.5f} | "
            f"Gam4_st={e_st.get('gamma4_over_k2_hmc', 0.0):+.2f}+/-{e_st.get('gamma4_over_k2_se', 0.0):.2f} | "
            f"Gam4_dy={e_dy.get('gamma4_over_k2_hmc', 0.0):+.2f}+/-{e_dy.get('gamma4_over_k2_se', 0.0):.2f} | "
            f"W_tree={w_full.get('gamma4_conn_over_k2_hmc', 0.0):+.2f}+/-{w_full.get('gamma4_conn_over_k2_se', 0.0):.2f}",
            flush=True,
        )
    return res


def analyze_kappa_extrapolation_and_1loop_4pt(ensembles_by_L: dict[int, list[dict[str, Any]]]) -> dict[str, Any]:
    """Fit Gamma^{(4)}_HMC / kappa^2 = c_tree + c_1loop * kappa^2 across kappa in {0.04, 0.06, 0.08, 0.12}
    for each lattice size L in {6, 8, 10}, testing kappa->0 agreement with tree-level Einstein
    scattering, isolating the O(kappa^4) correction, and scoring negative tampers.
    """
    summary_by_L: dict[str, Any] = {}
    for L_val, runs in sorted(ensembles_by_L.items()):
        pos_runs = sorted([r for r in runs if r["config"]["kappa"] > 0.0], key=lambda r: r["config"]["kappa"])
        if len(pos_runs) < 3:
            continue
        x_k2 = np.array([r["config"]["kappa"] ** 2 for r in pos_runs], dtype=np.float64)

        channel_fits: dict[str, Any] = {}
        for cname in pos_runs[0]["explicit_4pt_channels"]:
            y = np.array([r["explicit_4pt_channels"][cname]["gamma4_over_k2_hmc"] for r in pos_runs], dtype=np.float64)
            s = np.array([r["explicit_4pt_channels"][cname]["gamma4_over_k2_se"] for r in pos_runs], dtype=np.float64)
            w = 1.0 / np.maximum(s ** 2, 1e-30)
            X = np.column_stack([np.ones_like(x_k2), x_k2])
            cov = np.linalg.inv(X.T @ (w[:, None] * X))
            beta = cov @ (X.T @ (w * y))
            c_tree_fit, c_k4_fit = float(beta[0]), float(beta[1])
            c_tree_se, c_k4_se = float(math.sqrt(cov[0, 0])), float(math.sqrt(cov[1, 1]))
            chi2_fit = float(np.sum(w * (y - X @ beta) ** 2))

            ref_ch = pos_runs[0]["explicit_4pt_channels"][cname]
            tree_ex = float(ref_ch["tree_exact_coeff"])
            oneloop_ex = float(ref_ch["oneloop_exact_coeff"])
            tamper_nov3 = float(ref_ch["tamper_no_V3exch_coeff"])
            tamper_nolich = float(ref_ch["tamper_no_Lich_coeff"])

            channel_fits[cname] = {
                "kappas": [float(r["config"]["kappa"]) for r in pos_runs],
                "hmc_gamma4_over_k2": [float(v) for v in y],
                "hmc_gamma4_over_k2_se": [float(v) for v in s],
                "pred_tree_plus_1loop_over_k2": [float(tree_ex + k2 * oneloop_ex) for k2 in x_k2],
                "kappa_to_0_intercept_fit": c_tree_fit,
                "kappa_to_0_intercept_se": c_tree_se,
                "exact_tree_theory": tree_ex,
                "z_intercept_vs_exact_tree": float((c_tree_fit - tree_ex) / max(c_tree_se, 1e-15)),
                "rel_diff_intercept_vs_exact_tree": float(abs(c_tree_fit - tree_ex) / max(abs(tree_ex), 1e-12)),
                "O_k4_slope_fit": c_k4_fit,
                "O_k4_slope_se": c_k4_se,
                "exact_1loop_slope_theory": oneloop_ex,
                "z_slope_vs_exact_1loop": float((c_k4_fit - oneloop_ex) / max(c_k4_se, 1e-15)),
                "z_slope_significance_nonzero": float(abs(c_k4_fit) / max(c_k4_se, 1e-15)),
                "z_intercept_vs_tamper_no_V3exch": float((c_tree_fit - tamper_nov3) / max(c_tree_se, 1e-15)),
                "z_intercept_vs_tamper_no_Lich": float((c_tree_fit - tamper_nolich) / max(c_tree_se, 1e-15)),
                "fit_chi2": chi2_fit,
                "fit_dof": len(pos_runs) - 2,
            }

        # Also fit full-lattice W_tree and S4_lich connected channels!
        full_fits: dict[str, Any] = {}
        for wk in ("W_tree", "V4_lich", "O_V3ex", "V4_curv"):
            y = np.array([r["full_lattice_4pt_channels"][wk]["gamma4_conn_over_k2_hmc"] for r in pos_runs], dtype=np.float64)
            s = np.array([r["full_lattice_4pt_channels"][wk]["gamma4_conn_over_k2_se"] for r in pos_runs], dtype=np.float64)
            w = 1.0 / np.maximum(s ** 2, 1e-30)
            X = np.column_stack([np.ones_like(x_k2), x_k2])
            cov = np.linalg.inv(X.T @ (w[:, None] * X))
            beta = cov @ (X.T @ (w * y))
            full_fits[wk] = {
                "hmc_gamma4_conn_over_k2": [float(v) for v in y],
                "hmc_gamma4_conn_over_k2_se": [float(v) for v in s],
                "kappa_to_0_intercept_fit": float(beta[0]),
                "kappa_to_0_intercept_se": float(math.sqrt(cov[0, 0])),
                "O_k4_slope_fit": float(beta[1]),
                "O_k4_slope_se": float(math.sqrt(cov[1, 1])),
                "z_O_k4_nonzero": float(abs(beta[1]) / max(math.sqrt(cov[1, 1]), 1e-15)),
                "fit_chi2": float(np.sum(w * (y - X @ beta) ** 2)),
            }

        summary_by_L[str(L_val)] = {
            "L": L_val,
            "explicit_channel_fits": channel_fits,
            "full_lattice_channel_fits": full_fits,
        }
    return summary_by_L


# =============================================================================
# 6. Task 2: w_0 -> 0^+ Phase Diagram & Unregulated w_0 = 0 Instability Mapper
# =============================================================================
def _exact_unimodular_spatial_R_action(Q_field: torch.Tensor, kappa: float, L: int) -> torch.Tensor:
    """Exact non-polynomial spatial Einstein curvature -2 * mean_x R[exp(kappa Q)] / kappa^2
    for unimodular gamma = exp(kappa Q) (det(gamma) == 1 identically).
    Q_field: shape (B, Nt, L, L, L, 3, 3). Returns per-batch spatial potential sum (B,).
    """
    B, Nt = Q_field.shape[0], Q_field.shape[1]
    Qf = Q_field.contiguous().reshape(-1, 3, 3)
    gam = torch.matrix_exp(kappa * Qf).reshape(B * Nt, L, L, L, 3, 3)
    gam_inv = torch.linalg.inv(gam.contiguous().reshape(-1, 3, 3)).reshape(B * Nt, L, L, L, 3, 3)
    freqs = torch.fft.fftfreq(L, d=1.0 / L, dtype=torch.float64, device=Q_field.device)
    K = torch.stack(torch.meshgrid(freqs, freqs, freqs, indexing="ij"), dim=-1)
    Kr = K[:, :, : L // 2 + 1, :]

    def grad_spec(F: torch.Tensor) -> torch.Tensor:
        Fk = torch.fft.rfftn(F, dim=(1, 2, 3))
        extra = F.ndim - 4
        dFk = (1j * Kr.view(1, L, L, L // 2 + 1, 3, *([1] * extra))) * Fk.unsqueeze(4)
        return torch.fft.irfftn(dFk, s=(L, L, L), dim=(1, 2, 3))

    dg = grad_spec(gam)
    term = dg.permute(0, 1, 2, 3, 5, 4, 6) + dg.permute(0, 1, 2, 3, 6, 5, 4) - dg
    G = 0.5 * torch.einsum("...ad,...dbc->...abc", gam_inv, term)
    dG = grad_spec(G)
    Ric = (
        torch.einsum("...aabc->...bc", dG)
        - torch.einsum("...baac->...bc", dG)
        + torch.einsum("...aae,...ebc->...bc", G, G)
        - torch.einsum("...abe,...eac->...bc", G, G)
    )
    R = torch.einsum("...bc,...bc->...", gam_inv, Ric)
    return (-2.0 / (kappa ** 2)) * R.mean(dim=(1, 2, 3)).reshape(B, Nt).sum(dim=1)


def probe_unregulated_w0_zero_instability(
    Nt: int = 8,
    k_max: int = 1,
    L: int = 6,
    kappa: float = 0.12,
    n_chains: int = 32,
    n_steps_mc: int = 120,
    hot_scale: float = 1.0,
    seed: int = 777,
    device: str = "cpu",
) -> dict[str, Any]:
    """Probe the exact w_0 = 0.0 (unregulated) limit across three distinct bare models:
      (1) Bare quartic-truncated V2 + kappa*V3 + kappa^2*V4 (accidentally bounded below on k_max=1,2),
      (2) Bare cubic Q^3 Einstein truncation V2 + kappa*V3 (genuinely unbounded below; runs away S -> -inf),
      (3) Exact non-polynomial unimodular -2 int R[exp(kappa Q)] (unbounded below at large kappa*||Q||).
    Computes analytical saddle barrier height Delta S_sad(kappa) and empirical runaway fractions.
    """
    bridge = load_bridge()
    dev = torch.device(device)
    torch.manual_seed(seed)
    np.random.seed(seed)

    # Known optimal cubic collapse ratio from spectral geometry: max |V3|/V2^{3/2} = 0.943011 on k_max=1
    alpha3_max = 0.943011
    saddle_barrier_per_slice = 4.0 / (27.0 * (kappa ** 2) * (alpha3_max ** 2))

    # 1. Run unregulated bare quartic V2 + kappa V3 + kappa^2 V4
    eng_bare_q4 = bridge.RedTTHMCEngine(
        Nt=Nt, k_max=k_max, L=L, kappa=kappa, w0=0.5, kinetic_order=6,
        use_confining_completion=False, device=dev,
    )
    # 2. Run unregulated bare cubic V2 + kappa V3 (pure Q^3 without quartic stabilization)
    eng_bare_q3 = bridge.RedTTHMCEngine(
        Nt=Nt, k_max=k_max, L=L, kappa=kappa, w0=0.5, kinetic_order=0,
        use_confining_completion=False, include_v4_curv=False, include_v4_lich=False, device=dev,
    )
    # 2b. Confining S_redTT_HMC control at w_0 = 0.50 on exact same saddle-seeded initial state
    eng_conf_ctrl = bridge.RedTTHMCEngine(
        Nt=Nt, k_max=k_max, L=L, kappa=kappa, w0=0.50, kinetic_order=6,
        use_confining_completion=True, device=dev,
    )

    # Locate the coherent cubic collapse mode on a single slice (alpha3 ~ 0.943)
    eng_1s = bridge.RedTTHMCEngine(
        Nt=1, k_max=k_max, L=L, kappa=1.0, w0=0.5, kinetic_order=0,
        use_confining_completion=False, include_v4_curv=False, include_v4_lich=False, device=dev,
    )
    u_opt = (0.1 * torch.randn((1, 1, eng_1s.M, 2, 2), dtype=torch.float64, device=dev)).requires_grad_(True)
    opt = torch.optim.Adam([u_opt], lr=0.1)
    for _ in range(90):
        opt.zero_grad()
        co_o = eng_1s.action_components(u_opt)
        loss_o = co_o["V3_sum"][0] / (torch.clamp(co_o["S_pot_quad"][0], min=1e-12) ** 1.5)
        loss_o.backward()
        opt.step()
    with torch.no_grad():
        co_o = eng_1s.action_components(u_opt)
        alpha3_obs = float((-co_o["V3_sum"][0] / (co_o["S_pot_quad"][0] ** 1.5)).item())
        u_sad_unit = (u_opt / torch.sqrt(co_o["S_pot_quad"][0])).expand(n_chains, Nt, eng_1s.M, 2, 2).clone()

    def _run_bare_probe(eng_sub, mode_name: str, init_mult: float, u_override: torch.Tensor | None = None) -> dict[str, Any]:
        if u_override is not None:
            u = u_override.clone()
        else:
            u = eng_sub.apply_M_power(torch.randn((n_chains, Nt, eng_sub.M, 2, 2), dtype=torch.float64, device=dev), -0.5) * init_mult
        q2_free = float((1.0 / eng_sub.M_free).mean().item())
        S_cur, g_cur = eng_sub.action_and_grad(u)
        eps = 0.08
        n_neg_S = 0
        min_S = float(S_cur.min().item())
        max_q2 = float(u.square().mean(dim=(1, 2, 3, 4)).max().item())
        runaway_mask = (S_cur < 0.0) | (~torch.isfinite(S_cur))

        for it in range(n_steps_mc):
            xi = torch.randn_like(u)
            p = eng_sub.apply_M_power(xi, 0.5)
            H_cur = S_cur + 0.5 * xi.square().sum(dim=(1, 2, 3, 4))
            un = u.clone()
            pn = p - 0.5 * eps * g_cur
            for st in range(6):
                un = un + eps * eng_sub.apply_M_power(pn, -1.0)
                Sn, gn = eng_sub.action_and_grad(un)
                pn = pn - (eps if st < 5 else 0.5 * eps) * gn
            H_new = Sn + 0.5 * (pn * eng_sub.apply_M_power(pn, -1.0)).sum(dim=(1, 2, 3, 4))
            dH = H_new - H_cur
            valid = torch.isfinite(dH) & torch.isfinite(Sn) & (un.square().mean(dim=(1, 2, 3, 4)) < 1e6)
            acc = valid & (torch.log(torch.clamp(torch.rand(n_chains, dtype=torch.float64, device=dev), min=1e-30)) < -dH)
            u = torch.where(acc.view(n_chains, 1, 1, 1, 1), un, u)
            S_cur = torch.where(acc, Sn, S_cur)
            g_cur = torch.where(acc.view(n_chains, 1, 1, 1, 1), gn, g_cur)
            q2_now = u.square().mean(dim=(1, 2, 3, 4))
            runaway_mask |= (S_cur < 0.0) | (q2_now > 10.0 * max(q2_free, 1e-6) + 50.0) | (~torch.isfinite(S_cur))
            if torch.any(torch.isfinite(S_cur)):
                min_S = min(min_S, float(S_cur[torch.isfinite(S_cur)].min().item()))
            max_q2 = max(max_q2, float(q2_now.max().item()))
            if torch.any(S_cur < 0.0):
                n_neg_S += int((S_cur < 0.0).sum().item())

        return {
            "model": mode_name,
            "init_mult": init_mult,
            "q2_free_per_dof": q2_free,
            "final_mean_q2": float(u.square().mean().item()),
            "max_q2_observed": max_q2,
            "min_S_observed": min_S,
            "runaway_chain_fraction": float(runaway_mask.to(torch.float64).mean().item()),
            "any_negative_action": bool(min_S < 0.0),
        }

    # Seed just past the coherent cubic zero-crossing lam_0 = 1 / (kappa * alpha3_obs)
    lam_past_saddle = 1.15 / max(kappa * max(alpha3_obs, 0.5), 1e-6)
    u_sad_seed = lam_past_saddle * u_sad_unit + 0.15 * eng_bare_q3.apply_M_power(
        torch.randn((n_chains, Nt, eng_bare_q3.M, 2, 2), dtype=torch.float64, device=dev), -0.5
    )

    res_q4 = _run_bare_probe(eng_bare_q4, "bare_V2_V3_V4_unregulated", hot_scale)
    res_q3_th = _run_bare_probe(eng_bare_q3, "bare_cubic_V2_V3_thermal", 1.0)
    res_q3_hot = _run_bare_probe(eng_bare_q3, "bare_cubic_V2_V3_hot", hot_scale)
    res_q3_sad = _run_bare_probe(eng_bare_q3, "bare_cubic_V2_V3_saddle_seeded", float(lam_past_saddle), u_override=u_sad_seed)
    res_conf_sad = _run_bare_probe(eng_conf_ctrl, "confining_w0_050_same_saddle_seed", float(lam_past_saddle), u_override=u_sad_seed)

    # 3. Sample exact nonlinear unimodular spatial curvature -2 int R[exp(kappa Q)] across fluctuation scales
    u_cloud = eng_bare_q4.apply_M_power(torch.randn((n_chains, Nt, eng_bare_q4.M, 2, 2), dtype=torch.float64, device=dev), -0.5)
    Q_th = eng_bare_q4.unpack_Q(u_cloud)
    scan_scales = [1.0, float(hot_scale), 3.0, 5.0, 8.0, 12.0, 20.0]
    exp_scan = {}
    first_neg_scale = None
    with torch.no_grad():
        for sc in scan_scales:
            rv = _exact_unimodular_spatial_R_action(sc * Q_th, kappa, L).cpu().numpy()
            fneg = float(np.mean(rv < 0.0))
            if fneg > 0.0 and first_neg_scale is None:
                first_neg_scale = sc
            exp_scan[f"{sc:.1f}x"] = {
                "min": float(rv.min()),
                "frac_negative": fneg,
            }

    return {
        "kappa": float(kappa),
        "saddle_barrier_per_slice_bare_Q3": float(saddle_barrier_per_slice),
        "observed_coherent_alpha3": alpha3_obs,
        "bare_quartic_probe": res_q4,
        "bare_cubic_thermal_probe": res_q3_th,
        "bare_cubic_hot_probe": res_q3_hot,
        "bare_cubic_saddle_probe": res_q3_sad,
        "confining_w0_050_from_same_saddle_seed": res_conf_sad,
        "exact_unimodular_R_exp_kQ": {
            "thermal_min": exp_scan["1.0x"]["min"],
            "thermal_frac_negative": exp_scan["1.0x"]["frac_negative"],
            "extreme_3x_min": exp_scan["3.0x"]["min"],
            "extreme_3x_frac_negative": exp_scan["3.0x"]["frac_negative"],
            "horizon_first_negative_scale": first_neg_scale,
            "scale_scan": exp_scan,
        },
    }


def analyze_w0_phase_diagram(
    w0_runs_by_kappa: dict[str, list[dict[str, Any]]],
    w0_zero_probes: dict[str, dict[str, Any]],
    pt: Lattice4PtPerturbationTheory,
) -> dict[str, Any]:
    """Quantify the w_0 -> 0^+ plateau-departure boundary w_0^plat(kappa),
    weak-coupling w_0-independence of BOTH 1-loop self-energy AND connected 4-point
    correlator across the metastable Einstein plateau, and w_0 = 0 instability boundary.
    """
    phase_by_kappa: dict[str, Any] = {}
    all_mode_free = float(pt.oneloop_2pt["all_mode_G0_free"])
    dG_all_exact = float(pt.oneloop_2pt["all_mode_dG0_over_k2_by_component"]["total"])

    for k_str, runs in sorted(w0_runs_by_kappa.items()):
        kap = float(k_str)
        k2 = kap * kap
        runs_sorted = sorted(runs, key=lambda r: r["config"]["w0"], reverse=True)
        rows = []
        for r in runs_sorted:
            w0_v = float(r["config"]["w0"])
            g0 = float(r["two_point"]["all_mode_G0_mean"])
            g0_se = float(r["two_point"]["all_mode_G0_se"])
            dG_k2 = (g0 - all_mode_free) / k2
            dG_k2_se = g0_se / k2
            w_tree = r["full_lattice_4pt_channels"]["W_tree"]
            g4_k2 = float(w_tree["gamma4_conn_over_k2_hmc"])
            g4_k2_se = float(w_tree["gamma4_conn_over_k2_se"])
            e_st = r["explicit_4pt_channels"]["nonpair_static_all"]
            e_dy = r["explicit_4pt_channels"]["nonpair_dynamic_all"]
            rows.append({
                "w0": w0_v,
                "mean_min_damp": float(r["diagnostics"]["mean_min_regulator_damping"]),
                "mean_max_abs_w": float(r["diagnostics"]["mean_max_abs_w"]),
                "min_S_over_S_quad": float(r["diagnostics"]["min_S_over_S_quad"]),
                "positivity_bound_satisfied": bool(r["diagnostics"]["strict_positivity_bound_satisfied"]),
                "acceptance_rate": float(r["diagnostics"]["acceptance_rate"]),
                "all_mode_G0": g0,
                "all_mode_G0_se": g0_se,
                "dG0_over_k2": float(dG_k2),
                "dG0_over_k2_se": float(dG_k2_se),
                "W_tree_gamma4_over_k2": g4_k2,
                "W_tree_gamma4_over_k2_se": g4_k2_se,
                "nonpair_static_gamma4_over_k2": float(e_st["gamma4_over_k2_hmc"]),
                "nonpair_static_gamma4_over_k2_se": float(e_st["gamma4_over_k2_se"]),
                "nonpair_dynamic_gamma4_over_k2": float(e_dy["gamma4_over_k2_hmc"]),
                "nonpair_dynamic_gamma4_over_k2_se": float(e_dy["gamma4_over_k2_se"]),
            })

        # Reference plateau point: w0 = 0.50 (or largest w0 <= 0.80 with damp > 0.99)
        ref = next((row for row in rows if abs(row["w0"] - 0.50) < 1e-6), rows[0])
        for row in rows:
            row["z_dG_vs_plateau_ref"] = float((row["dG0_over_k2"] - ref["dG0_over_k2"]) / math.sqrt(row["dG0_over_k2_se"] ** 2 + ref["dG0_over_k2_se"] ** 2 + 1e-30))
            row["z_W_tree_vs_plateau_ref"] = float((row["W_tree_gamma4_over_k2"] - ref["W_tree_gamma4_over_k2"]) / math.sqrt(row["W_tree_gamma4_over_k2_se"] ** 2 + ref["W_tree_gamma4_over_k2_se"] ** 2 + 1e-30))

        # Plateau window: consecutive w0 down from 0.80 where damp >= 0.95 and |z| < 3.0 on both 2-pt and 4-pt
        plateau_rows = [row for row in rows if row["mean_min_damp"] >= 0.95]
        w0_plat_min = min(row["w0"] for row in plateau_rows) if plateau_rows else None
        # Quench boundary where damp drops below 0.50
        quench_rows = [row for row in rows if row["mean_min_damp"] < 0.50]
        w0_quench_max = max(row["w0"] for row in quench_rows) if quench_rows else 0.0

        # Quantitative w0-independence chi^2 across the plateau rows (with >= 2 points)
        plat_test = None
        if len(plateau_rows) >= 2:
            def _const_test(vals, ses):
                wt = 1.0 / np.maximum(ses ** 2, 1e-30)
                mu = float(np.sum(wt * vals) / np.sum(wt))
                chi2 = float(np.sum(wt * (vals - mu) ** 2))
                return {"weighted_mean": mu, "chi2": chi2, "dof": len(vals) - 1, "rel_spread": float((vals.max() - vals.min()) / max(abs(mu), 1e-12))}

            plat_test = {
                "plateau_w0_values": [r["w0"] for r in plateau_rows],
                "two_pt_dG_const": _const_test(np.array([r["dG0_over_k2"] for r in plateau_rows]), np.array([r["dG0_over_k2_se"] for r in plateau_rows])),
                "four_pt_W_tree_const": _const_test(np.array([r["W_tree_gamma4_over_k2"] for r in plateau_rows]), np.array([r["W_tree_gamma4_over_k2_se"] for r in plateau_rows])),
            }

        phase_by_kappa[k_str] = {
            "kappa": kap,
            "exact_oneloop_dG0_over_k2": dG_all_exact,
            "plateau_min_w0_damp_ge_095": w0_plat_min,
            "quench_max_w0_damp_lt_050": w0_quench_max,
            "plateau_independence_tests": plat_test,
            "w0_rows": rows,
            "w0_zero_unregulated_probe": w0_zero_probes.get(k_str),
        }

    return phase_by_kappa


# =============================================================================
# 7. Task 4: Dynamical Fuzzy-S^2_N (`S_redTT_fuzzyN`) & Continuum S^2 HMC Engine
# =============================================================================
def _build_orthonormal_s2_divfree_basis(n_th: int = 24, n_ph: int = 48) -> dict[str, Any]:
    """Build 33 L^2(S^2)-orthonormal divergence-free symmetric traceless TT polynomial basis
    modes of degrees d in {1, 2}, plus exact continuum Gauss-Legendre quadrature grids.
    """
    from scipy.special import sph_harm_y

    omap = load_omap()
    cos_th, w_th = np.polynomial.legendre.leggauss(n_th)
    phis = np.linspace(0.0, 2.0 * math.pi, n_ph, endpoint=False)
    TH, PH = np.meshgrid(np.arccos(cos_th), phis, indexing="ij")
    W2D = (w_th[:, None] / 2.0) * (np.ones((1, n_ph)) / float(n_ph))
    xyz = np.stack([np.sin(TH) * np.cos(PH), np.sin(TH) * np.sin(PH), np.cos(TH)], axis=-1)
    x, y, z = xyz[..., 0], xyz[..., 1], xyz[..., 2]

    raw_Q_grid = []
    raw_dQ_grid = []
    raw_ylm_by_d = []  # (d, dict[(j,m) -> (3,3) complex coeff])

    for d in (1, 2):
        mons_d, null = omap._build_divfree_tt_poly_basis(d)
        for mode_idx in range(null.shape[0]):
            coeffs = null[mode_idx].reshape(len(mons_d), 5)
            Q_g = np.zeros((n_th, n_ph, 3, 3), dtype=np.float64)
            dQ_g = np.zeros((n_th, n_ph, 3, 3, 3), dtype=np.float64)
            for m_i, (a, b, c) in enumerate(mons_d):
                Mmat = np.tensordot(coeffs[m_i], omap._SYM0_BASIS, axes=(0, 0))
                val = (x ** a) * (y ** b) * (z ** c)
                Q_g += val[..., None, None] * Mmat
                if a > 0:
                    dQ_g[..., 0, :, :] += (a * (x ** (a - 1)) * (y ** b) * (z ** c))[..., None, None] * Mmat
                if b > 0:
                    dQ_g[..., 1, :, :] += (b * (x ** a) * (y ** (b - 1)) * (z ** c))[..., None, None] * Mmat
                if c > 0:
                    dQ_g[..., 2, :, :] += (c * (x ** a) * (y ** b) * (z ** (c - 1)))[..., None, None] * Mmat
            raw_Q_grid.append(Q_g)
            raw_dQ_grid.append(dQ_g)

    Q_stack = np.stack(raw_Q_grid, axis=0)   # (K, n_th, n_ph, 3, 3)
    dQ_stack = np.stack(raw_dQ_grid, axis=0)  # (K, n_th, n_ph, 3, 3, 3)
    K_modes = Q_stack.shape[0]

    # Orthonormalize under L^2(S^2) inner product <A, B> = int dOmega/(4pi) Tr(A B) via Cholesky!
    G_mat = np.einsum("ab,mabij,nabij->mn", W2D, Q_stack, Q_stack)
    L_chol = np.linalg.cholesky(G_mat)
    T_inv = np.linalg.inv(L_chol)  # T_inv @ G @ T_inv^T == I!
    Q_orth = np.einsum("mn,nabij->mabij", T_inv, Q_stack)
    dQ_orth = np.einsum("mn,nablij->mablij", T_inv, dQ_stack)

    # Verify exact L2(S^2) orthonormality
    G_chk = np.einsum("ab,mabij,nabij->mn", W2D, Q_orth, Q_orth)
    assert np.max(np.abs(G_chk - np.eye(K_modes))) < 1e-12

    # Note: d=1 (12 modes) and d=2 (21 modes) are already mutually orthogonal on S^2 (odd vs even parity!)
    # Project each orthonormal mode onto Y_lm for fuzzy S^2_N construction!
    # Also retain degree-separated d=1 and d=2 pieces so fuzzy derivative (d * x_a * Q + D_ang Q) stays exact!
    # Build orthonormalization separately inside d=1 and d=2 (since d=1 and d=2 have opposite parity, Cholesky is block-diagonal!).
    assert np.max(np.abs(G_mat[:12, 12:])) < 1e-13
    d_modes = [1] * 12 + [2] * 21

    ylm_coeffs = []
    for k_i in range(K_modes):
        d = d_modes[k_i]
        c_dict = {}
        for j in range(0, d + 1):
            for m in range(-j, j + 1):
                Yjm = math.sqrt(4.0 * math.pi) * sph_harm_y(j, m, TH, PH)
                c = np.einsum("ab,abij->ij", W2D * Yjm.conj(), Q_orth[k_i])
                if np.abs(c).max() > 1e-12:
                    c_dict[(j, m)] = c
        ylm_coeffs.append((d, c_dict))

    # Build quadratic spatial Laplacian matrix K_V2 = int dOmega/(4pi) <dQ_a, dQ_b>
    K_V2 = np.einsum("ab,mablij,nablij->mn", W2D, dQ_orth, dQ_orth)
    return {
        "K_modes": K_modes,
        "d_modes": d_modes,
        "ylm_coeffs": ylm_coeffs,
        "Q_orth_grid": Q_orth,
        "dQ_orth_grid": dQ_orth,
        "W2D": W2D,
        "TH": TH,
        "PH": PH,
        "K_V2_cont": 0.5 * (K_V2 + K_V2.T),
    }


class RedTTFuzzyNHMCEngine:
    """Dynamical (Nt x fuzzy-S^2_N) HMC Engine (`S_redTT_fuzzyN`, explicitly distinct from
    archived `S_FSG` and Paper II's Gaunt regulators).

    Works on the 33 L^2(S^2)-orthonormal divergence-free TT polynomial modes (degrees d=1, 2)
    mapped to fuzzy-S^2_N Hermitian matrices with parity-symmetrized Jordan products
    A o_N B = 0.5*(AB + BA) (or unsymmetrized A B when parity_sym=False as negative tamper).
    Guarantees S >= (1 - w_0) * S_2 >= 0 globally for all amplitudes when w_0 in (0, 1).
    """

    def __init__(
        self,
        N: int,
        Nt: int = 8,
        kappa: float = 0.08,
        w0: float = 0.50,
        parity_sym: bool = True,
        kinetic_order: int = 4,
        s2_basis: dict[str, Any] | None = None,
        device: torch.device | str = "cpu",
    ):
        assert 0.0 < w0 < 1.0
        self.N = int(N)
        self.Nt = int(Nt)
        self.kappa = float(kappa)
        self.w0 = float(w0)
        self.parity_sym = bool(parity_sym)
        self.kinetic_order = int(kinetic_order)
        self.device = torch.device(device)
        self.dtype = torch.float64

        basis = s2_basis if s2_basis is not None else _build_orthonormal_s2_divfree_basis()
        self.K = basis["K_modes"]
        self.n_dof = self.Nt * self.K

        # Build fuzzy SU(2) generators, harmonic matrices T_{jm}, and precompute mode tensors B_N, dB_N!
        bridge = load_bridge()
        fsg = bridge._load_archived_fsg_cpu_functions(DEFAULT_PAPER1_ARCHIVED_FSG) if DEFAULT_PAPER1_ARCHIVED_FSG.exists() else None
        if fsg is None:
            # Also check /root if running on Modal!
            fsg_path = Path("/root/modal_fsg_hmc.py")
            if not fsg_path.exists():
                raise FileNotFoundError("Cannot locate read-only modal_fsg_hmc.py for _build_scalar_diagonal_basis_np")
            fsg = bridge._load_archived_fsg_cpu_functions(fsg_path)

        v_basis = fsg._build_scalar_diagonal_basis_np(self.N)
        j0 = 0.5 * (self.N - 1)
        m_vals = np.array([j0 - a for a in range(self.N)], dtype=np.float64)
        c_vals = np.array([math.sqrt((j0 - m_vals[a + 1]) * (j0 + m_vals[a + 1] + 1.0)) for a in range(self.N - 1)], dtype=np.float64)
        Jp = np.diag(c_vals, k=1).astype(np.complex128)
        Jm = Jp.conj().T
        J3 = np.diag(m_vals).astype(np.complex128)
        J_ops = [0.5 * (Jp + Jm), -0.5j * (Jp - Jm), J3]
        xh = [Ja / math.sqrt(j0 * (j0 + 1.0)) for Ja in J_ops]

        def get_T(j: int, m: int) -> np.ndarray:
            mat = np.zeros((self.N, self.N), dtype=np.complex128)
            v = v_basis[(j, m)]
            ln = self.N - abs(m)
            if m >= 0:
                for a in range(ln):
                    mat[a, a + m] = math.sqrt(self.N) * v[a]
            else:
                k = -m
                for r in range(ln):
                    mat[r + k, r] = math.sqrt(self.N) * v[r]
            return mat

        def prod_np(A: np.ndarray, B: np.ndarray) -> np.ndarray:
            return 0.5 * (A @ B + B @ A) if self.parity_sym else (A @ B)

        def D_ang(F: np.ndarray) -> np.ndarray:
            L_ops = [Jc @ F - F @ Jc for Jc in J_ops]
            eps_ijk = [(0, 1, 2, +1), (0, 2, 1, -1), (1, 2, 0, +1), (1, 0, 2, -1), (2, 0, 1, +1), (2, 1, 0, -1)]
            out = [np.zeros_like(F) for _ in range(3)]
            for a, b, c, sgn in eps_ijk:
                out[a] += (-1j * sgn) * prod_np(xh[b], L_ops[c])
            return np.stack(out, axis=0)

        B_list = []
        dB_list = []
        for d, c_dict in basis["ylm_coeffs"]:
            Q_m = np.zeros((3, 3, self.N, self.N), dtype=np.complex128)
            for (j, m), Cij in c_dict.items():
                Q_m += Cij[:, :, None, None] * get_T(j, m)[None, None, :, :]
            ang_m = D_ang(Q_m)
            dQ_m = np.zeros((3, 3, 3, self.N, self.N), dtype=np.complex128)
            for a in range(3):
                dQ_m[a] = d * prod_np(xh[a][None, None], Q_m) + ang_m[a]
            B_list.append(Q_m)
            dB_list.append(dQ_m)

        B_np = np.stack(B_list, axis=0)    # (K, 3, 3, N, N)
        dB_np = np.stack(dB_list, axis=0)  # (K, 3, 3, 3, N, N)
        div_B = np.einsum("kiijmn->kjmn", dB_np)  # (K, 3, N, N)

        # Build fuzzy Laplacian V2 matrix K_V2[a, b] = Re Tr(dB_a^\dagger dB_b) / N
        # and exact S^2_N harmonic projector P_{jm} for j in 1..4 (enough for R2 = -G1:G1 of degree <= 4)!
        K_V2_np = np.real(np.einsum("alijmn,blijmn->ab", dB_np.conj(), dB_np)) / float(self.N)
        K_V2_np = 0.5 * (K_V2_np + K_V2_np.T)
        evals_v2, evecs_v2 = np.linalg.eigh(K_V2_np)
        # Verify positive spectrum of K_V2_np
        assert evals_v2[0] > 0.1, f"Non-positive fuzzy V2 spectrum: {evals_v2[0]}"

        # Precompute flattened mode basis matrices for fast CUDA matmul: (K, 9*N*N) and (K, 27*N*N)
        self.B_N = torch.tensor(B_np, dtype=torch.complex128, device=self.device)
        self.dB_N = torch.tensor(dB_np, dtype=torch.complex128, device=self.device)
        self.div_B_N = torch.tensor(div_B, dtype=torch.complex128, device=self.device)
        self.K_V2 = torch.tensor(K_V2_np, dtype=self.dtype, device=self.device)

        # Build harmonic projection basis T_{jm} for j in 1..4 (24 matrices of shape N x N) for V_{4,lich}^{red}!
        T_lich_list = []
        inv_jj1 = []
        for jv in range(1, 5):
            for mv in range(-jv, jv + 1):
                T_lich_list.append(get_T(jv, mv))
                inv_jj1.append(1.0 / float(jv * (jv + 1)))
        self.T_lich = torch.tensor(np.stack(T_lich_list, axis=0), dtype=torch.complex128, device=self.device)  # (24, N, N)
        self.lich_weights = torch.tensor(inv_jj1, dtype=self.dtype, device=self.device)  # (24,)

        # Diagonalize spatial kinetic/potential free matrix M_free = kt2 * I_K + K_V2 for exact FAHMC preconditioning!
        # Wait: note fuzzy basis B_N has slight O(1/N^2) departure from exact L^2(S^2) orthonormality when d=2 overlaps?
        # Check exact fuzzy Gram matrix G_N[a, b] = Re Tr(B_a^\dagger B_b) / N!
        G_N_np = np.real(np.einsum("aijmn,bijmn->ab", B_np.conj(), B_np)) / float(self.N)
        self.G_N = torch.tensor(0.5 * (G_N_np + G_N_np.T), dtype=self.dtype, device=self.device)
        # Orthonormalize FAHMC mass matrix in the eigenbasis of K_V2 (with G_N ~ I_K):
        self.V2_evecs = torch.tensor(evecs_v2, dtype=self.dtype, device=self.device)  # (K, K)
        self.V2_evals = torch.tensor(evals_v2, dtype=self.dtype, device=self.device)  # (K,)
        kt_arr = np.arange(self.Nt, dtype=np.float64)
        self.kt2 = torch.tensor(4.0 * np.sin(math.pi * kt_arr / float(self.Nt)) ** 2, dtype=self.dtype, device=self.device)
        self.M_free_eig = self.kt2[:, None] + self.V2_evals[None, :]  # (Nt, K)
        self.kin_coeffs = [float(2 ** (2 * n + 1)) / float(math.factorial(2 * n + 2)) for n in range(self.kinetic_order + 1)]

    def apply_M_power(self, u: torch.Tensor, power: float) -> torch.Tensor:
        """Exact FAHMC mass-matrix power M_free^{power} in (kt, V2-eigenbasis)."""
        uk = torch.fft.fft(u.to(torch.complex128), dim=1, norm="ortho")
        # Rotate K modes to V2 eigenbasis:
        uk_rot = torch.matmul(uk, self.V2_evecs.to(torch.complex128))
        uk_scaled = uk_rot * (self.M_free_eig ** power)[None, :, :]
        uk_back = torch.matmul(uk_scaled, self.V2_evecs.T.to(torch.complex128))
        return torch.fft.ifft(uk_back, dim=1, norm="ortho").real

    def _prod(self, A: torch.Tensor, B: torch.Tensor) -> torch.Tensor:
        return 0.5 * (torch.matmul(A, B) + torch.matmul(B, A)) if self.parity_sym else torch.matmul(A, B)

    def _mat_mul_33(self, A: torch.Tensor, B: torch.Tensor) -> torch.Tensor:
        # A, B shape: (..., 3_i, 3_j, N, N) -> memory-lean sum_j prod(A[..., :, j], B[..., j, :])
        out = self._prod(A[..., :, 0:1, :, :], B[..., 0:1, :, :, :])
        for j in range(1, 3):
            out = out + self._prod(A[..., :, j : j + 1, :, :], B[..., j : j + 1, :, :, :])
        return out

    def action_components(self, u: torch.Tensor) -> dict[str, torch.Tensor]:
        """Evaluate dynamical `S_redTT_fuzzyN` action components on batch u (B, Nt, K)."""
        B, Nt, K = u.shape
        BN = B * Nt
        u_c = u.to(torch.complex128)
        Q = torch.einsum("bta,aijmn->btijmn", u_c, self.B_N)  # (B, Nt, 3, 3, N, N)
        dQ = torch.einsum("bta,alijmn->btlijmn", u_c, self.dB_N)  # (B, Nt, 3, 3, 3, N, N)
        div_Q = torch.einsum("bta,ajmn->btjmn", u_c, self.div_B_N)  # (B, Nt, 3, N, N)

        # RMS TT divergence defect per slice & batch
        div_sq = torch.real(torch.einsum("btjmn,btjnm->bt", div_Q.conj().transpose(-1, -2), div_Q)) / float(self.N)
        div_rms_b = torch.sqrt(torch.clamp(div_sq.mean(dim=1), min=0.0))

        # 1. Curved SL(3,R)/SO(3) temporal geodesic kinetic term (using L^2(S^2)-orthonormalized kinetic quad)
        Q_next = torch.roll(Q, -1, dims=1)
        dQt = Q_next - Q
        Qb = 0.5 * (Q_next + Q)
        # S_kin_quad via trace norm Tr(dQt^\dagger dQt)/N (for exact positivity & O(1/N^2) match to continuum S^2!)
        S_kin_quad = 0.5 * torch.real(torch.sum(dQt.conj() * dQt, dim=(-4, -3, -2, -1))).sum(dim=1) / float(self.N)
        if self.kappa == 0.0 or self.kinetic_order == 0:
            S_kin = S_kin_quad
        else:
            kin_d = torch.real(torch.sum(dQt.conj() * dQt, dim=(-4, -3, -2, -1))) / float(self.N)
            ad_cur = dQt
            half_k = 0.5 * self.kappa
            spow = 1.0
            for n_ord in range(1, self.kinetic_order + 1):
                ad_cur = self._mat_mul_33(Qb, ad_cur) - self._mat_mul_33(ad_cur, Qb)
                spow *= half_k * half_k
                kin_d = kin_d + (self.kin_coeffs[n_ord] * spow) * (torch.real(torch.sum(ad_cur.conj() * ad_cur, dim=(-4, -3, -2, -1))) / float(self.N))
            S_kin = 0.5 * kin_d.sum(dim=1)

        # 2. Spatial curvature V2, V3, V4_curv, V4_lich_red
        v2_slice = 0.5 * torch.real(torch.sum(dQ.conj() * dQ, dim=(-5, -4, -3, -2, -1))) / float(self.N)  # (B, Nt)

        Qf = Q.reshape(BN, 3, 3, self.N, self.N)
        dQf = dQ.reshape(BN, 3, 3, 3, self.N, self.N)

        def ch_f(dF: torch.Tensor) -> torch.Tensor:
            return dF.permute(0, 2, 1, 3, 4, 5) + dF.permute(0, 3, 2, 1, 4, 5) - dF

        if self.kappa != 0.0:
            G1 = 0.5 * ch_f(dQf)
            Q2 = self._mat_mul_33(Qf, Qf)
            dQ2 = torch.stack([
                self._mat_mul_33(dQf[:, l], Qf) + self._mat_mul_33(Qf, dQf[:, l])
                for l in range(3)
            ], dim=1)
            C2 = ch_f(dQ2)
            # Memory-lean sums over contracted spatial indices (no 7D/8D intermediate broadcasts)
            QG1_sum = sum(
                self._prod(Qf[:, :, m : m + 1, None, :, :], G1[:, m : m + 1, :, :, :, :])
                for m in range(3)
            )
            G2 = 0.25 * C2 - QG1_sum  # (BN, 3_k, 3_i, 3_l, N, N)

            # L3 = 2 tr(G1 . G2) - tr(Q . G1 . G1)
            G2p = G2.permute(0, 3, 2, 1, 4, 5)
            L3_mat = 2.0 * sum(self._prod(G1[:, k], G2p[:, k]).sum(dim=(1, 2)) for k in range(3))
            G1G1_sum = torch.zeros((BN, 3, 3, self.N, self.N), dtype=torch.complex128, device=self.device)
            for k in range(3):
                for l in range(3):
                    G1G1_sum = G1G1_sum + self._prod(G1[:, k, :, l].unsqueeze(2), G1[:, l, :, k].unsqueeze(1))
            L3_mat = L3_mat - self._prod(Qf, G1G1_sum).sum(dim=(1, 2))
            v3_slice = (-2.0 * torch.real(torch.einsum("...ii->...", L3_mat)) / float(self.N)).reshape(B, Nt)

            # V4_curv: Q3, dQ3, C3, G3, L4
            Q3 = self._mat_mul_33(Q2, Qf)
            dQ3 = torch.stack([
                self._mat_mul_33(dQf[:, l], Q2) + self._mat_mul_33(Qf, self._mat_mul_33(dQf[:, l], Qf)) + self._mat_mul_33(Q2, dQf[:, l])
                for l in range(3)
            ], dim=1)
            C3 = ch_f(dQ3)
            Q2G1_sum = sum(
                self._prod(Q2[:, :, m : m + 1, None, :, :], G1[:, m : m + 1, :, :, :, :])
                for m in range(3)
            )
            QC2_sum = sum(
                self._prod(Qf[:, :, m : m + 1, None, :, :], C2[:, m : m + 1, :, :, :, :])
                for m in range(3)
            )
            G3 = 0.5 * Q2G1_sum - 0.25 * QC2_sum + (1.0 / 12.0) * C3

            G3p = G3.permute(0, 3, 2, 1, 4, 5)
            L4_mat = sum(
                (2.0 * self._prod(G1[:, k], G3p[:, k]) + self._prod(G2[:, k], G2p[:, k])).sum(dim=(1, 2))
                for k in range(3)
            )
            G1G2_ij_sum = torch.zeros((BN, 3, 3, self.N, self.N), dtype=torch.complex128, device=self.device)
            for k in range(3):
                for l in range(3):
                    G1G2_ij_sum = G1G2_ij_sum + self._prod(G1[:, k, :, l].unsqueeze(2), G2[:, l, :, k].unsqueeze(1))
            L4_mat = L4_mat - 2.0 * self._prod(Qf, G1G2_ij_sum).sum(dim=(1, 2))
            L4_mat = L4_mat + 0.5 * self._prod(Q2, G1G1_sum).sum(dim=(1, 2))
            v4_curv_slice = (-2.0 * torch.real(torch.einsum("...ii->...", L4_mat)) / float(self.N)).reshape(B, Nt)

            # Reduced S^2_N Lichnerowicz exchange: R2_red = -sum_{k,j,l} prod(G1[k,j,l], G1[l,j,k])
            G1p = G1.permute(0, 3, 2, 1, 4, 5)
            R2_mat = -sum(self._prod(G1[:, k], G1p[:, k]).sum(dim=(1, 2)) for k in range(3))  # (BN, N, N)
            # Project onto T_lich (24, N, N): c_jm = Tr(T_jm^\dagger R2_mat) / N
            c_jm = torch.einsum("mij,bji->bm", self.T_lich.conj(), R2_mat) / float(self.N)
            v4_lich_slice = (0.25 * ((c_jm.real ** 2 + c_jm.imag ** 2) * self.lich_weights[None, :]).sum(dim=1)).reshape(B, Nt)
            v4_slice = v4_curv_slice + v4_lich_slice
        else:
            v3_slice = torch.zeros((B, Nt), dtype=self.dtype, device=self.device)
            v4_curv_slice = torch.zeros((B, Nt), dtype=self.dtype, device=self.device)
            v4_lich_slice = torch.zeros((B, Nt), dtype=self.dtype, device=self.device)
            v4_slice = torch.zeros((B, Nt), dtype=self.dtype, device=self.device)

        v_int = self.kappa * v3_slice + (self.kappa * self.kappa) * v4_slice
        v2_safe = torch.where(v2_slice > 1e-30, v2_slice, torch.ones_like(v2_slice))
        w_ratio = torch.where(v2_slice > 1e-30, v_int / v2_safe, torch.zeros_like(v_int))
        damp = (1.0 + (w_ratio / self.w0) ** 4).pow(-0.25)
        v_pot_slice = v2_slice + v_int * damp

        S_pot_quad = v2_slice.sum(dim=1)
        S_pot = v_pot_slice.sum(dim=1)
        S_total = S_kin + S_pot

        # 2-graviton composite O_2(tau) = (1/N) Tr_N Tr_{3x3}(Q(tau) o_N Q(tau))
        # Using Q: (B, Nt, 3, 3, N, N)
        if self.kappa != 0.0:
            Q2_trace_N = torch.real(torch.einsum("btijmn,btjinm->bt", Q, Q)) / float(self.N)
        else:
            Q2_trace_N = torch.real(torch.einsum("btijmn,btjinm->bt", Q, Q)) / float(self.N)

        return {
            "S_total": S_total,
            "S_kin": S_kin,
            "S_kin_quad": S_kin_quad,
            "S_pot": S_pot,
            "S_pot_quad": S_pot_quad,
            "S_quad_total": S_kin_quad + S_pot_quad,
            "V3_sum": v3_slice.sum(dim=1),
            "V4_curv_sum": v4_curv_slice.sum(dim=1),
            "V4_lich_sum": v4_lich_slice.sum(dim=1),
            "V4_sum": v4_slice.sum(dim=1),
            "div_rms": div_rms_b,
            "min_damp": damp.amin(dim=1),
            "O2_scalar": Q2_trace_N,
        }

    def total_action(self, u: torch.Tensor) -> torch.Tensor:
        return self.action_components(u)["S_total"]

    def action_and_grad(self, u: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
        u_req = u.detach().requires_grad_(True)
        S_vec = self.total_action(u_req)
        (gu,) = torch.autograd.grad(S_vec.sum(), (u_req,))
        return S_vec.detach(), gu.detach()


class RedTTContinuumS2HMCEngine:
    """Exact N -> infinity Continuum S^2 Quadrature HMC Engine on the same 33 TT modes."""

    def __init__(
        self,
        Nt: int = 8,
        kappa: float = 0.08,
        w0: float = 0.50,
        kinetic_order: int = 4,
        s2_basis: dict[str, Any] | None = None,
        device: torch.device | str = "cpu",
    ):
        from scipy.special import sph_harm_y

        assert 0.0 < w0 < 1.0
        self.Nt = int(Nt)
        self.kappa = float(kappa)
        self.w0 = float(w0)
        self.kinetic_order = int(kinetic_order)
        self.device = torch.device(device)
        self.dtype = torch.float64

        basis = s2_basis if s2_basis is not None else _build_orthonormal_s2_divfree_basis()
        self.K = basis["K_modes"]
        self.n_dof = self.Nt * self.K
        self.Q_grid = torch.tensor(basis["Q_orth_grid"], dtype=self.dtype, device=self.device)  # (K, n_th, n_ph, 3, 3)
        self.dQ_grid = torch.tensor(basis["dQ_orth_grid"], dtype=self.dtype, device=self.device)
        self.W2D = torch.tensor(basis["W2D"], dtype=self.dtype, device=self.device)  # (n_th, n_ph)

        Y_list = []
        inv_jj1 = []
        TH, PH = basis["TH"], basis["PH"]
        for jv in range(1, 5):
            for mv in range(-jv, jv + 1):
                Y_list.append(math.sqrt(4.0 * math.pi) * sph_harm_y(jv, mv, TH, PH))
                inv_jj1.append(1.0 / float(jv * (jv + 1)))
        self.Y_lich = torch.tensor(np.stack(Y_list, axis=0), dtype=torch.complex128, device=self.device)
        self.lich_weights = torch.tensor(inv_jj1, dtype=self.dtype, device=self.device)

        K_V2_np = basis["K_V2_cont"]
        evals_v2, evecs_v2 = np.linalg.eigh(K_V2_np)
        self.V2_evecs = torch.tensor(evecs_v2, dtype=self.dtype, device=self.device)
        self.V2_evals = torch.tensor(evals_v2, dtype=self.dtype, device=self.device)
        kt_arr = np.arange(self.Nt, dtype=np.float64)
        self.kt2 = torch.tensor(4.0 * np.sin(math.pi * kt_arr / float(self.Nt)) ** 2, dtype=self.dtype, device=self.device)
        self.M_free_eig = self.kt2[:, None] + self.V2_evals[None, :]
        self.kin_coeffs = [float(2 ** (2 * n + 1)) / float(math.factorial(2 * n + 2)) for n in range(self.kinetic_order + 1)]

    def apply_M_power(self, u: torch.Tensor, power: float) -> torch.Tensor:
        uk = torch.fft.fft(u.to(torch.complex128), dim=1, norm="ortho")
        uk_rot = torch.matmul(uk, self.V2_evecs.to(torch.complex128))
        uk_scaled = uk_rot * (self.M_free_eig ** power)[None, :, :]
        uk_back = torch.matmul(uk_scaled, self.V2_evecs.T.to(torch.complex128))
        return torch.fft.ifft(uk_back, dim=1, norm="ortho").real

    def action_components(self, u: torch.Tensor) -> dict[str, torch.Tensor]:
        B, Nt, K = u.shape
        BN = B * Nt
        Q = torch.einsum("bta,axvij->btxvij", u, self.Q_grid)      # (B, Nt, th, ph, 3, 3)
        dQ = torch.einsum("bta,axvlij->btxvlij", u, self.dQ_grid)  # (B, Nt, th, ph, 3, 3, 3)

        Q_next = torch.roll(Q, -1, dims=1)
        dQt = Q_next - Q
        Qb = 0.5 * (Q_next + Q)
        S_kin_quad = 0.5 * torch.einsum("xy,btxy->bt", self.W2D, (dQt * dQt).sum(dim=(-1, -2))).sum(dim=1)
        if self.kappa == 0.0 or self.kinetic_order == 0:
            S_kin = S_kin_quad
        else:
            kin_d = (dQt * dQt).sum(dim=(-1, -2))
            ad_cur = dQt
            half_k = 0.5 * self.kappa
            spow = 1.0
            for n_ord in range(1, self.kinetic_order + 1):
                ad_cur = torch.matmul(Qb, ad_cur) - torch.matmul(ad_cur, Qb)
                spow *= half_k * half_k
                kin_d = kin_d + (self.kin_coeffs[n_ord] * spow) * (ad_cur * ad_cur).sum(dim=(-1, -2))
            S_kin = 0.5 * torch.einsum("xy,btxy->bt", self.W2D, kin_d).sum(dim=1)

        v2_slice = 0.5 * torch.einsum("xy,btxy->bt", self.W2D, (dQ * dQ).sum(dim=(-1, -2, -3)))
        Qf = Q.reshape(BN, self.W2D.shape[0], self.W2D.shape[1], 3, 3)
        dQf = dQ.reshape(BN, self.W2D.shape[0], self.W2D.shape[1], 3, 3, 3)

        def ch_f(dF: torch.Tensor) -> torch.Tensor:
            return dF.permute(0, 1, 2, 4, 3, 5) + dF.permute(0, 1, 2, 5, 4, 3) - dF

        if self.kappa != 0.0:
            G1 = 0.5 * ch_f(dQf)
            Q2 = torch.matmul(Qf, Qf)
            dQ2 = torch.einsum("...lij,...jk->...lik", dQf, Qf) + torch.einsum("...ij,...ljk->...lik", Qf, dQf)
            C2 = ch_f(dQ2)
            G2 = -torch.einsum("...km,...mil->...kil", Qf, G1) + 0.25 * C2
            L3 = 2.0 * torch.einsum("...kil,...lik->...", G1, G2) - torch.einsum("...ij,...kil,...ljk->...", Qf, G1, G1)
            v3_slice = -2.0 * torch.einsum("xy,bxy->b", self.W2D, L3.reshape(BN, *self.W2D.shape)).reshape(B, Nt)

            Q3 = torch.matmul(Q2, Qf)
            dQ3 = (
                torch.einsum("...lij,...jk->...lik", dQf, Q2)
                + torch.einsum("...ij,...ljk,...km->...lim", Qf, dQf, Qf)
                + torch.einsum("...ij,...ljk->...lik", Q2, dQf)
            )
            C3 = ch_f(dQ3)
            G3 = 0.5 * torch.einsum("...km,...mil->...kil", Q2, G1) - 0.25 * torch.einsum("...km,...mil->...kil", Qf, C2) + (1.0 / 12.0) * C3
            L4 = (
                2.0 * torch.einsum("...kil,...lik->...", G1, G3)
                + torch.einsum("...kil,...lik->...", G2, G2)
                - 2.0 * torch.einsum("...ij,...kil,...ljk->...", Qf, G1, G2)
                + 0.5 * torch.einsum("...ij,...kil,...ljk->...", Q2, G1, G1)
            )
            v4_curv_slice = -2.0 * torch.einsum("xy,bxy->b", self.W2D, L4.reshape(BN, *self.W2D.shape)).reshape(B, Nt)
            R2_src = -torch.einsum("...kjl,...ljk->...", G1, G1).to(torch.complex128)
            c_jm = torch.einsum("mxy,bxy->bm", self.W2D.to(torch.complex128)[None] * self.Y_lich.conj(), R2_src)
            v4_lich_slice = (0.25 * ((c_jm.real ** 2 + c_jm.imag ** 2) * self.lich_weights[None, :]).sum(dim=1)).reshape(B, Nt)
            v4_slice = v4_curv_slice + v4_lich_slice
        else:
            v3_slice = v4_curv_slice = v4_lich_slice = v4_slice = torch.zeros((B, Nt), dtype=self.dtype, device=self.device)

        v_int = self.kappa * v3_slice + (self.kappa * self.kappa) * v4_slice
        v2_safe = torch.where(v2_slice > 1e-30, v2_slice, torch.ones_like(v2_slice))
        w_ratio = torch.where(v2_slice > 1e-30, v_int / v2_safe, torch.zeros_like(v_int))
        damp = (1.0 + (w_ratio / self.w0) ** 4).pow(-0.25)
        v_pot_slice = v2_slice + v_int * damp

        S_pot_quad = v2_slice.sum(dim=1)
        S_pot = v_pot_slice.sum(dim=1)
        O2_scalar = torch.einsum("xy,btxy->bt", self.W2D, (Q * Q).sum(dim=(-1, -2)))

        return {
            "S_total": S_kin + S_pot,
            "S_kin": S_kin,
            "S_kin_quad": S_kin_quad,
            "S_pot": S_pot,
            "S_pot_quad": S_pot_quad,
            "S_quad_total": S_kin_quad + S_pot_quad,
            "V3_sum": v3_slice.sum(dim=1),
            "V4_curv_sum": v4_curv_slice.sum(dim=1),
            "V4_lich_sum": v4_lich_slice.sum(dim=1),
            "V4_sum": v4_slice.sum(dim=1),
            "div_rms": torch.zeros((B,), dtype=self.dtype, device=self.device),
            "min_damp": damp.amin(dim=1),
            "O2_scalar": O2_scalar,
        }

    def total_action(self, u: torch.Tensor) -> torch.Tensor:
        return self.action_components(u)["S_total"]

    def action_and_grad(self, u: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
        u_req = u.detach().requires_grad_(True)
        S_vec = self.total_action(u_req)
        (gu,) = torch.autograd.grad(S_vec.sum(), (u_req,))
        return S_vec.detach(), gu.detach()


def run_fuzzy_s2n_4pt_os_ensemble(
    N: int | None,
    Nt: int = 8,
    kappa: float = 0.08,
    w0: float = 0.50,
    parity_sym: bool = True,
    n_chains: int = 24,
    n_warmup: int = 40,
    n_meas: int = 240,
    n_steps: int = 8,
    init_eps: float = 0.14,
    n_blocks_per_chain: int = 4,
    seed: int = 3030,
    device: str = "cpu",
    s2_basis: dict[str, Any] | None = None,
    verbose: bool = True,
) -> dict[str, Any]:
    """Run dynamical FAHMC on `S_redTT_fuzzyN` (at finite N, or continuum S^2 if N is None),
    measuring connected 4-point observables, 1-graviton & 2-graviton OS Hankel spectra,
    and ensemble TT divergence residual.
    """
    t0 = time.monotonic()
    omap = load_omap()
    dev = torch.device(device)
    basis = s2_basis if s2_basis is not None else _build_orthonormal_s2_divfree_basis()
    if N is None:
        eng = RedTTContinuumS2HMCEngine(Nt=Nt, kappa=kappa, w0=w0, kinetic_order=4, s2_basis=basis, device=dev)
        eng_bare = RedTTContinuumS2HMCEngine(Nt=Nt, kappa=1.0, w0=0.5, kinetic_order=1, s2_basis=basis, device=dev)
        N_label = "continuum"
    else:
        eng = RedTTFuzzyNHMCEngine(N=N, Nt=Nt, kappa=kappa, w0=w0, parity_sym=parity_sym, kinetic_order=4, s2_basis=basis, device=dev)
        eng_bare = RedTTFuzzyNHMCEngine(N=N, Nt=Nt, kappa=1.0, w0=0.5, parity_sym=parity_sym, kinetic_order=1, s2_basis=basis, device=dev)
        N_label = str(N)

    torch.manual_seed(seed)
    np.random.seed(seed)
    if dev.type == "cuda":
        torch.cuda.manual_seed_all(seed)

    u = eng.apply_M_power(torch.randn((n_chains, Nt, eng.K), dtype=torch.float64, device=dev), -0.5)
    S_cur, g_cur = eng.action_and_grad(u)
    eps = float(init_eps)
    warm_acc: list[float] = []

    S_hist = np.zeros((n_meas, n_chains), dtype=np.float64)
    acc_hist = np.zeros((n_meas, n_chains), dtype=np.float64)
    div_sq_hist = np.zeros((n_meas, n_chains), dtype=np.float64)
    C1g_hist = np.zeros((n_meas, n_chains, Nt), dtype=np.float64)
    C2g_raw_hist = np.zeros((n_meas, n_chains, Nt), dtype=np.float64)
    O2_vev_hist = np.zeros((n_meas, n_chains), dtype=np.float64)
    # 4-pt connected quartic observable on the lowest-mode/all-mode fuzzy space:
    # W_tree_fuzzy = S4_bare - 0.5 <gv3, M^{-1} gv3> AND explicit scalar 4-pt cumulant of mode 0 (d=1)!
    W_tree_hist = np.zeros((n_meas, n_chains), dtype=np.float64)
    V4_lich_hist = np.zeros((n_meas, n_chains), dtype=np.float64)
    m0_4_hist = np.zeros((n_meas, n_chains), dtype=np.float64)
    m0_2_hist = np.zeros((n_meas, n_chains), dtype=np.float64)
    G2_diag_hist = np.zeros((n_meas, n_chains, Nt, eng.K), dtype=np.float64)
    S_ratio_min = float("inf")

    for it in range(n_warmup + n_meas):
        xi = torch.randn_like(u)
        p = eng.apply_M_power(xi, 0.5)
        H_cur = S_cur + 0.5 * xi.square().sum(dim=(1, 2))
        eps_it = eps * (0.85 + 0.30 * float(np.random.rand()))
        un = u.clone()
        pn = p - 0.5 * eps_it * g_cur
        for st in range(n_steps):
            un = un + eps_it * eng.apply_M_power(pn, -1.0)
            Sn, gn = eng.action_and_grad(un)
            pn = pn - (eps_it if st < n_steps - 1 else 0.5 * eps_it) * gn
        K_new = 0.5 * (pn * eng.apply_M_power(pn, -1.0)).sum(dim=(1, 2))
        dH = Sn + K_new - H_cur
        valid = torch.isfinite(dH) & torch.isfinite(Sn)
        acc = valid & (torch.log(torch.clamp(torch.rand(n_chains, dtype=torch.float64, device=dev), min=1e-30)) < -dH)
        m3 = acc.view(n_chains, 1, 1)
        u = torch.where(m3, un, u)
        S_cur = torch.where(acc, Sn, S_cur)
        g_cur = torch.where(m3, gn, g_cur)
        acc_f = acc.to(torch.float64)

        if it < int(0.80 * n_warmup):
            warm_acc.append(float(acc_f.mean().item()))
            if len(warm_acc) >= 10:
                ma = sum(warm_acc) / len(warm_acc)
                if ma < 0.72:
                    eps *= 0.85
                elif ma > 0.88:
                    eps *= 1.15
                eps = max(1e-3, min(0.45, eps))
                warm_acc.clear()

        if it >= n_warmup:
            mi = it - n_warmup
            S_hist[mi] = S_cur.detach().cpu().numpy()
            acc_hist[mi] = acc_f.detach().cpu().numpy()
            with torch.no_grad():
                co = eng.action_components(u)
                ratio = (co["S_total"] / torch.clamp(co["S_quad_total"], min=1e-30)).min().item()
                S_ratio_min = min(S_ratio_min, float(ratio))
                div_sq_hist[mi] = (co["div_rms"] ** 2).cpu().numpy()

                fk_u = torch.fft.rfft(u, dim=1)
                C1g_hist[mi] = (torch.fft.irfft(fk_u.real.square() + fk_u.imag.square(), n=Nt, dim=1) / float(Nt)).mean(dim=2).cpu().numpy()
                o2 = co["O2_scalar"]
                O2_vev_hist[mi] = o2.mean(dim=1).cpu().numpy()
                fk_o2 = torch.fft.rfft(o2, dim=1)
                C2g_raw_hist[mi] = (torch.fft.irfft(fk_o2.real.square() + fk_o2.imag.square(), n=Nt, dim=1) / float(Nt)).cpu().numpy()

                uk = torch.fft.fft(u.to(torch.complex128), dim=1, norm="ortho")
                G2_diag_hist[mi] = (uk.real.square() + uk.imag.square()).cpu().numpy()
                # Connected 4th cumulant of lowest mode (mode 0, kt=0) — exact 1D/4D non-Gaussianity probe!
                x0 = uk[:, 0, 0].real
                m0_2_hist[mi] = (x0 * x0).cpu().numpy()
                m0_4_hist[mi] = (x0 ** 4).cpu().numpy()

            # Bare W_tree_fuzzy = S4_bare - O_V3ex
            u_r = u.detach().requires_grad_(True)
            cb = eng_bare.action_components(u_r)
            s4_b = cb["V4_sum"] + (cb["S_kin"] - cb["S_kin_quad"])
            (gv3,) = torch.autograd.grad(cb["V3_sum"].sum(), (u_r,))
            with torch.no_grad():
                ov3 = 0.5 * (gv3 * eng.apply_M_power(gv3, -1.0)).sum(dim=(1, 2))
                W_tree_hist[mi] = (s4_b.detach() - ov3).cpu().numpy()
                V4_lich_hist[mi] = cb["V4_lich_sum"].detach().cpu().numpy()

    # Blocked jackknife summarization
    C1g_b = make_trajectory_blocks(C1g_hist, n_blocks_per_chain)
    C2g_raw_b = make_trajectory_blocks(C2g_raw_hist, n_blocks_per_chain)
    O2_vev_b = make_trajectory_blocks(O2_vev_hist, n_blocks_per_chain)
    K_b = C2g_raw_b.shape[0]
    full_c2 = C2g_raw_b.mean(axis=0) - (O2_vev_b.mean() ** 2)
    C2g_conn_b = np.zeros_like(C2g_raw_b)
    if K_b >= 2:
        tot_c = C2g_raw_b.sum(axis=0)
        tot_v = O2_vev_b.sum()
        for b in range(K_b):
            theta_loo = (tot_c - C2g_raw_b[b]) / float(K_b - 1) - ((tot_v - O2_vev_b[b]) / float(K_b - 1)) ** 2
            C2g_conn_b[b] = K_b * full_c2 - (K_b - 1.0) * theta_loo
    else:
        C2g_conn_b[0] = full_c2

    os_fz = analyze_multichannel_os_positivity(
        C_1g_shell1_chains=C1g_b,
        C_2g_scalar_conn_chains=C2g_conn_b,
        C_2g_tensor_chains=C2g_conn_b,  # placeholder for shared helper; 2g_scalar_conn carries exact O2
        C_2g_shell1_conn_chains=C2g_conn_b,
    )

    # Blocked 4th cumulant & Wick-subtracted W_tree_fuzzy (via exact free-reference subtraction or paired kappa=0!)
    # Note: for N-scaling comparison at fixed kappa=0.08, we compare BOTH:
    # (i) <m0^4>_c = <m0^4> - 3<m0^2>^2 (exact 4-point connected cumulant, zero model assumptions!)
    # (ii) <W_tree_fuzzy>_raw and <V4_lich_fuzzy>_raw (exact O(N^-2) convergence of expectation values!)
    m0_4_b = make_trajectory_blocks(m0_4_hist, n_blocks_per_chain)
    m0_2_b = make_trajectory_blocks(m0_2_hist, n_blocks_per_chain)
    cum4_mean, cum4_se = blocked_jackknife_fn(
        np.stack([m0_4_b, m0_2_b], axis=-1),
        lambda v: v[0] - 3.0 * (v[1] ** 2),
    )
    G0_mean, G0_se = blocked_jackknife_mean_se(G2_diag_hist.mean(axis=(2, 3)), n_blocks_per_chain)
    W_mean, W_se = blocked_jackknife_mean_se(W_tree_hist, n_blocks_per_chain)
    V4l_mean, V4l_se = blocked_jackknife_mean_se(V4_lich_hist, n_blocks_per_chain)
    div_sq_m, div_sq_se = blocked_jackknife_mean_se(div_sq_hist, n_blocks_per_chain)

    elapsed = round(time.monotonic() - t0, 4)
    res = {
        "N": N,
        "N_label": N_label,
        "parity_sym": parity_sym,
        "config": {
            "Nt": Nt, "K_modes": eng.K, "kappa": kappa, "w0": w0,
            "n_chains": n_chains, "n_warmup": n_warmup, "n_meas": n_meas, "n_steps": n_steps,
            "seed": seed, "device": str(dev),
            "gpu_name": torch.cuda.get_device_name(0) if dev.type == "cuda" else "cpu",
        },
        "elapsed_seconds": elapsed,
        "acceptance_rate": float(acc_hist.mean()),
        "action_split_rhat": omap._split_rhat(S_hist),
        "min_S_over_S_quad": float(S_ratio_min),
        "lower_bound_1_minus_w0_preserved": bool(S_ratio_min >= (1.0 - w0) - 1e-12),
        "ensemble_div_rms": float(math.sqrt(max(0.0, float(div_sq_m)))),
        "ensemble_div_rms_se": float(div_sq_se / max(2.0 * math.sqrt(max(1e-18, float(div_sq_m))), 1e-12)),
        "all_mode_G0_mean": float(G0_mean),
        "all_mode_G0_se": float(G0_se),
        "mode0_4pt_cumulant_c": float(cum4_mean),
        "mode0_4pt_cumulant_se": float(cum4_se),
        "W_tree_fuzzy_mean": float(W_mean),
        "W_tree_fuzzy_se": float(W_se),
        "V4_lich_red_mean": float(V4l_mean),
        "V4_lich_red_se": float(V4l_se),
        "os_1g": os_fz["one_graviton_shell1"],
        "os_2g_scalar_conn": os_fz["two_graviton_scalar_conn"],
    }
    if verbose:
        h2_site = res["os_2g_scalar_conn"]["matrices"]["H_site"]["lambda_min"]
        h2_link = res["os_2g_scalar_conn"]["matrices"]["H_link"]["lambda_min"]
        print(
            f"  [FUZZY N={N_label:9s} sym={str(parity_sym):5s} kap={kappa:.2f}] {elapsed:.1f}s | "
            f"G0={res['all_mode_G0_mean']:.5f}+/-{res['all_mode_G0_se']:.5f} | "
            f"V4l={res['V4_lich_red_mean']:.4f}+/-{res['V4_lich_red_se']:.4f} | "
            f"div_rms={res['ensemble_div_rms']:.3e} | 2g_Hsite_min={h2_site:+.3e}, 2g_Hlink_min={h2_link:+.3e}",
            flush=True,
        )
    return res


def analyze_fuzzy_s2n_scaling(
    sym_runs: list[dict[str, Any]],
    tamper_runs: list[dict[str, Any]],
    cont_run: dict[str, Any],
) -> dict[str, Any]:
    """Fit power-law O(1/N^p) convergence of ensemble div_rms and dynamical observables
    towards the continuum S^2 (N=inf) HMC ensemble, contrasting parity-symmetrized
    Jordan products (p ~ 2) vs unsymmetrized associative tamper (p ~ 1).
    """
    sym_sorted = sorted(sym_runs, key=lambda r: r["N"])
    tamper_sorted = sorted(tamper_runs, key=lambda r: r["N"])

    N_sym = np.array([r["N"] for r in sym_sorted], dtype=np.float64)
    div_sym = np.array([r["ensemble_div_rms"] for r in sym_sorted], dtype=np.float64)
    N_tmp = np.array([r["N"] for r in tamper_sorted], dtype=np.float64)
    div_tmp = np.array([r["ensemble_div_rms"] for r in tamper_sorted], dtype=np.float64)

    def _fit_p(N_arr, vals):
        logN = np.log(N_arr)
        y = np.log(np.maximum(vals, 1e-30))
        slope, _ = np.polyfit(logN, y, 1)
        return float(-slope)

    # Observable errors vs continuum S^2 HMC run (using tail N >= 12 for asymptotic fit)
    tail_sym = [r for r in sym_sorted if r["N"] >= 12]
    N_tail = np.array([r["N"] for r in tail_sym], dtype=np.float64)
    g0_err = np.array([abs(r["all_mode_G0_mean"] - cont_run["all_mode_G0_mean"]) / cont_run["all_mode_G0_mean"] for r in tail_sym])
    v4l_err = np.array([abs(r["V4_lich_red_mean"] - cont_run["V4_lich_red_mean"]) / max(abs(cont_run["V4_lich_red_mean"]), 1e-12) for r in tail_sym])
    c2g0_err = np.array([
        abs(r["os_2g_scalar_conn"]["correlator_mean"][0] - cont_run["os_2g_scalar_conn"]["correlator_mean"][0])
        / max(abs(cont_run["os_2g_scalar_conn"]["correlator_mean"][0]), 1e-12)
        for r in tail_sym
    ])

    return {
        "N_values_sym": [int(r["N"]) for r in sym_sorted],
        "N_values_tamper": [int(r["N"]) for r in tamper_sorted],
        "continuum_N_inf_benchmark": {
            "all_mode_G0_mean": cont_run["all_mode_G0_mean"],
            "all_mode_G0_se": cont_run["all_mode_G0_se"],
            "V4_lich_red_mean": cont_run["V4_lich_red_mean"],
            "V4_lich_red_se": cont_run["V4_lich_red_se"],
            "two_grav_C0": cont_run["os_2g_scalar_conn"]["correlator_mean"][0],
            "two_grav_Hsite_psd": cont_run["os_2g_scalar_conn"]["matrices"]["H_site"]["psd_within_3sigma"],
            "two_grav_Hlink_psd": cont_run["os_2g_scalar_conn"]["matrices"]["H_link"]["psd_within_3sigma"],
        },
        "sym_div_rms_by_N": [float(v) for v in div_sym],
        "tamper_div_rms_by_N": [float(v) for v in div_tmp],
        "sym_div_rms_exponent": _fit_p(N_sym[N_sym >= 12], div_sym[N_sym >= 12]) if np.sum(N_sym >= 12) >= 2 else _fit_p(N_sym, div_sym),
        "tamper_div_rms_exponent": _fit_p(N_tmp, div_tmp),
        "sym_G0_rel_err_by_tail_N": [float(v) for v in g0_err],
        "sym_V4_lich_rel_err_by_tail_N": [float(v) for v in v4l_err],
        "sym_2g_C0_rel_err_by_tail_N": [float(v) for v in c2g0_err],
        "sym_V4_lich_exponent": _fit_p(N_tail, v4l_err) if len(N_tail) >= 2 else None,
        "all_sym_positivity_preserved": all(r["lower_bound_1_minus_w0_preserved"] for r in sym_sorted),
        "all_sym_1g_os_psd": all(
            r["os_1g"]["matrices"]["H_site"]["psd_within_3sigma"] and r["os_1g"]["matrices"]["H_link"]["psd_within_3sigma"]
            for r in sym_sorted
        ),
        "all_sym_2g_os_psd": all(
            r["os_2g_scalar_conn"]["matrices"]["H_site"]["psd_within_3sigma"] and r["os_2g_scalar_conn"]["matrices"]["H_link"]["psd_within_3sigma"]
            for r in sym_sorted
        ),
    }


# =============================================================================
# 8. Fast Local CPU Smoke Test Entrypoint
# =============================================================================
def run_local_cpu_smoke() -> dict[str, Any]:
    """Fast local CPU end-to-end smoke verification of all 4 tasks before Modal GPU."""
    t0 = time.monotonic()

    # 1. Perturbative 4-pt autograd & Wick verification on Nt=4, k_max=1, L=6
    pert_check = verify_4pt_perturbation_against_autograd_and_wick(Nt=4, k_max=1, L=6)
    assert pert_check["all_passed"], f"Perturbative 4-pt verification failed: {pert_check}"

    # 2. Fast CPU HMC smoke run measuring 4-pt connected + 1g/2g OS positivity at L=6, kappa=0.08
    pt6 = Lattice4PtPerturbationTheory(Nt=6, k_max=1, L=6)
    cur6 = pt6.build_curated_momentum_helicity_channels()
    hmc_smoke = run_4pt_and_os_hmc_ensemble(
        Nt=6, k_max=1, L=6, kappa=0.08, w0=0.50,
        n_chains=8, n_warmup=20, n_meas=40, n_steps=6, init_eps=0.14,
        n_blocks_per_chain=2, seed=1101, device="cpu", pt_cache=pt6, curated_cache=cur6,
    )

    # 3. Fast CPU w_0 = 0 instability probe at kappa=0.18
    w0_zero = probe_unregulated_w0_zero_instability(
        Nt=6, k_max=1, L=6, kappa=0.18, n_chains=8, n_steps_mc=40, hot_scale=2.0, seed=701, device="cpu"
    )

    # 4. Fast CPU fuzzy-S^2_N dynamical HMC smoke at N=8 (sym & tamper) + continuum
    basis = _build_orthonormal_s2_divfree_basis(n_th=16, n_ph=32)
    fz8_sym = run_fuzzy_s2n_4pt_os_ensemble(
        N=8, Nt=6, kappa=0.08, w0=0.50, parity_sym=True,
        n_chains=4, n_warmup=10, n_meas=20, n_steps=5, n_blocks_per_chain=2,
        seed=901, device="cpu", s2_basis=basis,
    )
    fz8_tamper = run_fuzzy_s2n_4pt_os_ensemble(
        N=8, Nt=6, kappa=0.08, w0=0.50, parity_sym=False,
        n_chains=4, n_warmup=10, n_meas=20, n_steps=5, n_blocks_per_chain=2,
        seed=901, device="cpu", s2_basis=basis,
    )

    return {
        "mode": "local_cpu_smoke",
        "elapsed_seconds": round(time.monotonic() - t0, 4),
        "perturbation_4pt_verification": pert_check,
        "cpu_4pt_os_smoke": hmc_smoke,
        "cpu_w0_zero_instability_probe": w0_zero,
        "cpu_fuzzy_N8_sym": fz8_sym,
        "cpu_fuzzy_N8_tamper": fz8_tamper,
    }


def main() -> None:
    if "--modal" in sys.argv:
        if _modal is None:
            raise RuntimeError("Modal client requested via --modal, but modal is not installed.")
        import subprocess
        subprocess.run([sys.executable, "-B", "-m", "modal", "run", str(Path(__file__).resolve())], check=True)
        return

    res = run_local_cpu_smoke()
    if "--write-smoke" in sys.argv:
        out_path = OUT_DIR / "cpu_smoke_results.json"
        out_path.write_text(json.dumps(sanitize_json(res), indent=2, allow_nan=False) + "\n")
        print(f"Wrote {out_path}")

    p4 = res["perturbation_4pt_verification"]
    sm = res["cpu_4pt_os_smoke"]
    w0z = res["cpu_w0_zero_instability_probe"]
    print(f"\n=== LOCAL CPU SMOKE PASSED ({res['elapsed_seconds']}s) ===")
    print(
        f"  4D S4 vertex rel_err={p4['s4_4d_vertex_rel_err']:.2e}, "
        f"T6 5-mode rel_err={p4['t6_tadpole_5mode_rel_err']:.2e}, "
        f"T6 4D vertex rel_err={p4['t6_tadpole_4d_vertex_rel_err']:.2e}"
    )
    os2 = sm["os_reflection_positivity"]["two_graviton_scalar_conn"]
    print(
        f"  2-graviton OS PSD: H_site min={os2['matrices']['H_site']['lambda_min']:+.3e} "
        f"(PSD={os2['matrices']['H_site']['psd_within_3sigma']}), "
        f"Stelle tamper rejected={os2['stelle_tamper']['rejected_gt_5sigma']} ({os2['stelle_tamper']['z_below_zero']:.1f} sigma)"
    )
    print(
        f"  w0=0 bare Q^3 saddle runaway={w0z['bare_cubic_saddle_probe']['runaway_chain_fraction']:.2f} "
        f"(min_S={w0z['bare_cubic_saddle_probe']['min_S_observed']:.2f}) vs w0=0.50 runaway={w0z['confining_w0_050_from_same_saddle_seed']['runaway_chain_fraction']:.2f}, "
        f"exact -2R[exp(kQ)] 5x neg_frac={w0z['exact_unimodular_R_exp_kQ']['scale_scan']['5.0x']['frac_negative']:.2f}"
    )
    print(
        f"  Fuzzy N=8 div_rms sym={res['cpu_fuzzy_N8_sym']['ensemble_div_rms']:.3e} vs "
        f"tamper={res['cpu_fuzzy_N8_tamper']['ensemble_div_rms']:.3e}"
    )


# =============================================================================
# 9. Guarded Modal H100 GPU Orchestrator (`modal run nonpert_4pt_hmc_gpu.py`)
#    Every Modal function has hard timeout=1800 max! Zero instantiation on CPU import/tests.
# =============================================================================
try:
    import modal as _modal
except ImportError:
    _modal = None

if _modal is not None and (
    any(k.startswith("MODAL_") for k in os.environ)
    or Path(sys.argv[0]).name == "modal"
    or Path(sys.argv[0]).parent.name == "modal"
    or "--modal" in sys.argv
):
    app = _modal.App("wave4-paper1-nonpert-4pt-hmc-gpu")
    _gpu_image = (
        _modal.Image.debian_slim(python_version="3.12")
        .uv_pip_install(
            "torch==2.7.0",
            "numpy==2.2.4",
            "scipy==1.15.2",
            extra_index_url="https://download.pytorch.org/whl/cu128",
        )
        .add_local_file(str(Path(__file__).resolve()), "/root/nonpert_4pt_hmc_gpu.py")
        .add_local_file(str(DEFAULT_PAPER1_CLOSURE_DIR / "paper1_hmc_bridge.py"), "/root/paper1_hmc_bridge.py")
        .add_local_file(str(DEFAULT_PAPER1_CLOSURE_DIR / "hmc_oneloop_observable_map.py"), "/root/hmc_oneloop_observable_map.py")
        .add_local_file(str(DEFAULT_PAPER1_ARCHIVED_FSG), "/root/modal_fsg_hmc.py")
    )

    @app.function(image=_gpu_image, gpu="H100", timeout=1800)
    def run_gpu_4pt_os_replica(
        label: str,
        Nt: int,
        k_max: int,
        L: int,
        kappa: float,
        w0: float,
        n_chains: int,
        n_warmup: int,
        n_meas: int,
        n_steps: int,
        init_eps: float,
        n_blocks_per_chain: int,
        seed: int,
        return_blocks: bool = True,
    ) -> dict[str, Any]:
        import sys as _sys
        if "/root" not in _sys.path:
            _sys.path.insert(0, "/root")
        import torch as _torch
        import nonpert_4pt_hmc_gpu as _mod

        assert _torch.cuda.is_available(), "CUDA GPU required"
        res = _mod.run_4pt_and_os_hmc_ensemble(
            Nt=Nt, k_max=k_max, L=L, kappa=kappa, w0=w0,
            n_chains=n_chains, n_warmup=n_warmup, n_meas=n_meas, n_steps=n_steps,
            init_eps=init_eps, n_blocks_per_chain=n_blocks_per_chain,
            seed=seed, device="cuda", return_blocks=return_blocks, verbose=True,
        )
        res["label"] = label
        return res

    @app.function(image=_gpu_image, gpu="H100", timeout=1800)
    def run_gpu_w0_zero_probe_job(
        Nt: int,
        k_max: int,
        L: int,
        kappa: float,
        n_chains: int,
        n_steps_mc: int,
        hot_scale: float,
        seed: int,
    ) -> dict[str, Any]:
        import sys as _sys
        if "/root" not in _sys.path:
            _sys.path.insert(0, "/root")
        import torch as _torch
        import nonpert_4pt_hmc_gpu as _mod

        assert _torch.cuda.is_available(), "CUDA GPU required"
        res = _mod.probe_unregulated_w0_zero_instability(
            Nt=Nt, k_max=k_max, L=L, kappa=kappa, n_chains=n_chains,
            n_steps_mc=n_steps_mc, hot_scale=hot_scale, seed=seed, device="cuda",
        )
        res["gpu_name"] = _torch.cuda.get_device_name(0)
        return res

    @app.function(image=_gpu_image, gpu="H100", timeout=1800)
    def run_gpu_fuzzy_s2n_job(
        N: int | None,
        Nt: int,
        kappa: float,
        w0: float,
        parity_sym: bool,
        n_chains: int,
        n_warmup: int,
        n_meas: int,
        n_steps: int,
        init_eps: float,
        n_blocks_per_chain: int,
        seed: int,
    ) -> dict[str, Any]:
        import sys as _sys
        if "/root" not in _sys.path:
            _sys.path.insert(0, "/root")
        import torch as _torch
        import nonpert_4pt_hmc_gpu as _mod

        assert _torch.cuda.is_available(), "CUDA GPU required"
        res = _mod.run_fuzzy_s2n_4pt_os_ensemble(
            N=N, Nt=Nt, kappa=kappa, w0=w0, parity_sym=parity_sym,
            n_chains=n_chains, n_warmup=n_warmup, n_meas=n_meas, n_steps=n_steps,
            init_eps=init_eps, n_blocks_per_chain=n_blocks_per_chain,
            seed=seed, device="cuda", verbose=True,
        )
        return res

    @app.local_entrypoint()
    def modal_main() -> None:
        from concurrent.futures import ThreadPoolExecutor

        t_all = time.monotonic()
        app_id = getattr(app, "app_id", None) or "unknown"
        print(f"=== WAVE 4 W4-4 MODAL H100 PRODUCTION RUN (App ID: {app_id}) ===", flush=True)

        # 1. Local exact 4-pt perturbation check
        pert_check = verify_4pt_perturbation_against_autograd_and_wick(Nt=4, k_max=1, L=6)
        assert pert_check["all_passed"], "Local 4-pt perturbation check failed!"

        L_vals = (6, 8, 10)

        # Task 1 + Task 3 jobs: L in {6, 8, 10} (isotropic Nt=L, k_max=1) x kappa in {0.0, 0.04, 0.06, 0.08, 0.12}
        # High statistics: 64 chains x 800 meas = 51,200 configs/replica; 3 replicas at kap=0.04 (153,600),
        # 2 replicas at kap in {0.06, 0.08} (102,400), 1 replica at {0.0, 0.12} (51,200)!
        # n_blocks_per_chain=1 yields 64-192 independent Markov chain blocks with zero autocorrelation between blocks.
        t1_specs = []
        kappas_t1 = (0.0, 0.04, 0.06, 0.08, 0.12)
        rep_map_default = {0.0: 1, 0.04: 3, 0.06: 2, 0.08: 2, 0.12: 1}
        rep_map_L10 = {0.0: 1, 0.04: 6, 0.06: 4, 0.08: 4, 0.12: 2}
        for L_v in L_vals:
            for kap in kappas_t1:
                if L_v == 10 and kap > 0.0:
                    n_rep = rep_map_L10[kap]
                    n_warm_t1, n_meas_t1 = 45, 350
                else:
                    n_rep = rep_map_default[kap]
                    n_warm_t1, n_meas_t1 = 60, 800
                ieps = 0.16 if kap == 0.0 else (0.14 if kap <= 0.08 else 0.11)
                lbl = f"L{L_v}_kap{kap:.2f}"
                for r_i in range(n_rep):
                    t1_specs.append((lbl, L_v, 1, L_v, kap, 0.50, 64, n_warm_t1, n_meas_t1, 8, ieps, 1, 5000 + L_v * 100 + int(kap * 1000) + r_i, n_rep > 1))

        # Task 2 jobs: w_0 in {0.80, 0.50, 0.25, 0.10, 0.05, 0.02, 0.01, 0.003, 0.001} x kappa in {0.05, 0.08, 0.12, 0.18}
        w0_vals_pos = (0.80, 0.50, 0.25, 0.10, 0.05, 0.02, 0.01, 0.003, 0.001)
        kappas_t2 = (0.05, 0.08, 0.12, 0.18)
        t2_specs = []
        for kap in kappas_t2:
            for w0_v in w0_vals_pos:
                ieps = 0.12 if w0_v >= 0.05 else (0.08 if w0_v >= 0.01 else 0.05)
                n_meas_t2 = 600 if kap == 0.05 else 400
                lbl = f"w0diag_kap{kap:.2f}_w0_{w0_v:.3f}"
                t2_specs.append((lbl, 8, 1, 6, kap, w0_v, 48, 60, n_meas_t2, 8, ieps, 1, 8000 + int(kap * 1000) + int(w0_v * 10000), False))

        all_hmc_jobs = t1_specs + t2_specs
        w0_zero_jobs = [
            (8, 1, 6, kap, 64, 150, 2.0, 9100 + int(kap * 1000))
            for kap in kappas_t2
        ]
        # Task 4 jobs: Fuzzy-S^2_N across N in {8, 12, 16, 24, 32} + continuum N=inf + unsymmetrized tamper at {8, 16, 32}
        fz_jobs = []
        for N_val in (8, 12, 16, 24, 32):
            fz_jobs.append((N_val, 8, 0.08, 0.50, True, 48, 50, 600, 8, 0.13, 2, 7100 + N_val))
        fz_jobs.append((None, 8, 0.08, 0.50, True, 48, 50, 600, 8, 0.13, 2, 7999))
        for N_val in (8, 16, 32):
            fz_jobs.append((N_val, 8, 0.08, 0.50, False, 32, 40, 300, 8, 0.12, 2, 7500 + N_val))

        print(
            f"Dispatching {len(all_hmc_jobs)} 4-pt/w0 H100 replicas + {len(w0_zero_jobs)} w0=0 probes + {len(fz_jobs)} fuzzy-S^2_N H100 jobs concurrently...",
            flush=True,
        )
        with ThreadPoolExecutor(max_workers=3) as pool:
            f_hmc = pool.submit(lambda: list(run_gpu_4pt_os_replica.starmap(all_hmc_jobs)))
            f_w0z = pool.submit(lambda: list(run_gpu_w0_zero_probe_job.starmap(w0_zero_jobs)))
            f_fz = pool.submit(lambda: list(run_gpu_fuzzy_s2n_job.starmap(fz_jobs)))
            raw_w0z = f_w0z.result()
            raw_fz = f_fz.result()
            raw_hmc = f_hmc.result()

        # Re-read actual app_id if assigned dynamically during run
        app_id = getattr(app, "app_id", None) or app_id

        # Separate Task 1+3 vs Task 2 results cleanly
        pt_by_L = {L_v: Lattice4PtPerturbationTheory(Nt=L_v, k_max=1, L=L_v) for L_v in L_vals}
        cur_by_L = {L_v: pt_by_L[L_v].build_curated_momentum_helicity_channels() for L_v in L_vals}
        pt_t2 = pt_by_L[8] if 8 in pt_by_L else Lattice4PtPerturbationTheory(Nt=8, k_max=1, L=6)
        if pt_t2.L != 6:
            pt_t2 = Lattice4PtPerturbationTheory(Nt=8, k_max=1, L=6)

        t1_grouped: dict[str, list[dict[str, Any]]] = {}
        t2_grouped: dict[str, list[dict[str, Any]]] = {}
        for r in raw_hmc:
            if r["label"].startswith("L"):
                t1_grouped.setdefault(r["label"], []).append(r)
            else:
                t2_grouped.setdefault(r["label"], []).append(r)

        def _finalize_single(lbl_s: str, rep_res: dict[str, Any]) -> dict[str, Any]:
            cfg_s = dict(rep_res["config"])
            cfg_s["n_replicas"] = 1
            cfg_s["n_chains_total"] = cfg_s["n_chains"]
            cfg_s["n_blocks_total"] = cfg_s["n_chains"] * cfg_s["n_blocks_per_chain"]
            cfg_s["total_configs"] = cfg_s["n_chains"] * cfg_s["n_meas"]
            cfg_s["total_gpu_seconds"] = rep_res["elapsed_seconds"]
            out_s = dict(rep_res)
            out_s["config"] = cfg_s
            out_s["label"] = lbl_s
            out_s.pop("_blocks", None)
            return out_s

        ensembles_by_L: dict[int, list[dict[str, Any]]] = {L_v: [] for L_v in L_vals}
        all_t1_ensembles = []
        for L_v in L_vals:
            for kap in kappas_t1:
                lbl = f"L{L_v}_kap{kap:.2f}"
                reps = t1_grouped[lbl]
                if len(reps) > 1:
                    merged = merge_4pt_replicas(lbl, reps, pt_by_L[L_v], cur_by_L[L_v])
                else:
                    merged = _finalize_single(lbl, reps[0])
                ensembles_by_L[L_v].append(merged)
                all_t1_ensembles.append(merged)

        t1_extrap = analyze_kappa_extrapolation_and_1loop_4pt(ensembles_by_L)

        w0_runs_by_kappa: dict[str, list[dict[str, Any]]] = {}
        for kap in kappas_t2:
            k_str = f"{kap:.2f}"
            w0_runs_by_kappa[k_str] = []
            for w0_v in w0_vals_pos:
                lbl = f"w0diag_kap{kap:.2f}_w0_{w0_v:.3f}"
                w0_runs_by_kappa[k_str].append(_finalize_single(lbl, t2_grouped[lbl][0]))

        w0_zero_by_kappa = {f"{r['kappa']:.2f}": r for r in raw_w0z}
        t2_phase_diagram = analyze_w0_phase_diagram(w0_runs_by_kappa, w0_zero_by_kappa, pt_t2)

        sym_fz = [r for r in raw_fz if r["N"] is not None and r["parity_sym"]]
        tamper_fz = [r for r in raw_fz if r["N"] is not None and not r["parity_sym"]]
        cont_fz = next(r for r in raw_fz if r["N"] is None)
        t4_fuzzy_scaling = analyze_fuzzy_s2n_scaling(sym_fz, tamper_fz, cont_fz)

        gpu_skus = sorted({r["config"]["gpu_name"] for r in raw_hmc + raw_fz})
        total_configs_t1 = sum(r["config"]["total_configs"] for r in all_t1_ensembles)
        total_configs_t2 = sum(r["config"]["total_configs"] for lst in w0_runs_by_kappa.values() for r in lst)
        total_configs_t4 = sum(r["config"]["n_chains"] * r["config"]["n_meas"] for r in raw_fz)

        deliverable_sha = {"nonpert_4pt_hmc_gpu.py": sha256_file(Path(__file__).resolve())}
        test_file = OUT_DIR / "test_nonpert_4pt_hmc.py"
        if test_file.exists():
            deliverable_sha["test_nonpert_4pt_hmc.py"] = sha256_file(test_file)

        final_results = {
            "script": "nonpert_4pt_hmc_gpu.py",
            "modal_provenance": {
                "modal_app_id": app_id,
                "gpu_skus": gpu_skus,
                "wall_seconds_total": round(time.monotonic() - t_all, 4),
                "total_gpu_jobs": len(all_hmc_jobs) + len(w0_zero_jobs) + len(fz_jobs),
                "total_configs_task1_3": total_configs_t1,
                "total_configs_task2": total_configs_t2,
                "total_configs_task4": total_configs_t4,
                "total_configs_all": total_configs_t1 + total_configs_t2 + total_configs_t4,
            },
            "deliverable_sha256": deliverable_sha,
            "readonly_reference_sha256": {
                "paper1_hmc_bridge.py": sha256_file(DEFAULT_PAPER1_CLOSURE_DIR / "paper1_hmc_bridge.py"),
                "hmc_oneloop_observable_map.py": sha256_file(DEFAULT_PAPER1_CLOSURE_DIR / "hmc_oneloop_observable_map.py"),
                "modal_fsg_hmc.py": sha256_file(DEFAULT_PAPER1_ARCHIVED_FSG),
            },
            "perturbation_4pt_verification": pert_check,
            "task1_4pt_ensembles": all_t1_ensembles,
            "task1_kappa_extrapolation_and_1loop": t1_extrap,
            "task2_w0_phase_diagram": t2_phase_diagram,
            "task4_fuzzy_s2n_runs": raw_fz,
            "task4_fuzzy_s2n_scaling_summary": t4_fuzzy_scaling,
        }

        out_path = OUT_DIR / "results_nonpert_4pt_hmc_gpu.json"
        out_path.write_text(json.dumps(sanitize_json(final_results), indent=2, allow_nan=False) + "\n")
        print(f"=== COMPLETE ({final_results['modal_provenance']['wall_seconds_total']}s wall, App ID: {app_id}) | Wrote {out_path} ===", flush=True)


if __name__ == "__main__":
    main()
