"""Sampler C: an independently implemented exact HMC kernel for ladder 2 (Wave 23 Track 23H).

It is written for this track and shares no code with sampler A (ikkt_a.py). It builds on the model
representation of 18D's sampler B (ikkt_b.py, copied verbatim from 18D commit 6d56f12): B's su(N)
basis, B's sign-table transcription of the gamma matrices of 2411.18678 v2 Eq. (A.1), B's Kronecker
assembly of the fermion matrix and B's Parlett-Reid Pfaffian. On top of that this file adds

* the bosonic gradient in matrix form (commutators of N x N matrices, no structure constants);
* the fermionic force 1/2 Re Tr(M^-1 dM) through the commutator tensor [T^A, T^C] (matrix route:
  K_I[A,C] = sum gbar^I_{ba} W_{(a,A),(b,C)}, Z_I = sum_AC K_I[A,C] [T^A, T^C],
  d log Pf / dc^a_I = -1/2 Tr(T^a Z_I)), with M^-1 from numpy.linalg.inv;
* a Stormer-Verlet (leapfrog) integrator with a fixed number of steps and a per-trajectory step-size
  jitter eps * U(0.9, 1.1), followed by an exact Metropolis test whose |Pf M| comes from the
  Parlett-Reid elimination (not from an LU factorization).

Target: exp(-S_B) |Pf M| (phase-quenched), the same as sampler A. The Pfaffian phase is measured
with Parlett-Reid and reweighted.
"""
from __future__ import annotations

import math

import numpy as np

import ikkt_b as B


class ModelC:
    """Polarized IKKT SU(N) at coupling Omega in 18D sampler B's representation, with forces."""

    def __init__(self, N: int, Omega: float):
        self.mb = B.ModelB(N, Omega)
        self.N = N
        self.Om = float(Omega)
        self.D = self.mb.D
        self.nf = self.mb.nf
        self.T = self.mb.B                                           # (D, N, N), B's basis
        T = self.T
        # commutator tensor CC[A, C] = [T^A, T^C]
        self.CC = np.einsum('aij,cjk->acik', T, T) - np.einsum('cij,ajk->acik', T, T)
        # gbar^I transposed in its spinor indices, for the K_I contraction
        self.gbT = np.ascontiguousarray(np.transpose(self.mb.gb, (0, 2, 1)))
        self.mass = self.mb.mass_coef                                # (10,)
        self.Mmass = self.mb.Mm

    # -- coordinates ---------------------------------------------------------------------------
    def mats(self, c):
        return self.mb.mats(c)

    def coords(self, Xm):
        return self.mb.coords(Xm)

    # -- action ----------------------------------------------------------------------------------
    def SB_parts(self, c):
        return self.mb.bosonic_action(self.mats(c))

    def SB(self, c):
        return float(sum(self.SB_parts(c)))

    def fermion_matrix(self, c):
        return self.mb.fermion_matrix(self.mats(c))

    def logabs_pf(self, M):
        _, lg = B.pfaffian_parlett_reid(M)
        return float(lg)

    def S_eff(self, c):
        return self.SB(c) - self.logabs_pf(self.fermion_matrix(c))

    # -- forces ------------------------------------------------------------------------------------
    def grad_SB(self, c):
        """dS_B/dc^a_I from the matrix-form gradient G_I with dS_B = sum_I Tr(dX_I G_I)."""
        X = self.mats(c)
        G = np.empty_like(X)
        for i in range(10):
            acc = 2.0 * self.mass[i] * X[i]
            for j in range(10):
                if j == i:
                    continue
                cij = X[i] @ X[j] - X[j] @ X[i]
                acc = acc - (X[j] @ cij - cij @ X[j])               # -[X_j, [X_i, X_j]]
            G[i] = acc
        w = 1.0j * self.Om
        G[0] = G[0] + w * (X[1] @ X[2] - X[2] @ X[1])
        G[1] = G[1] + w * (X[2] @ X[0] - X[0] @ X[2])
        G[2] = G[2] + w * (X[0] @ X[1] - X[1] @ X[0])
        return np.real(np.einsum('aji,Iij->Ia', self.T, G))

    def grad_logpf(self, W):
        """Complex d log Pf M / dc^a_I from W = M^-1 through the commutator tensor."""
        D = self.D
        W4 = W.reshape(16, D, 16, D).transpose(0, 2, 1, 3)           # [a, b, A, C]
        K = np.tensordot(self.gbT, W4, axes=([1, 2], [0, 1]))        # [I, A, C] = sum_ab gbar^I_ba W[aA, bC]
        Z = np.tensordot(K, self.CC, axes=([1, 2], [0, 1]))           # [I, i, j]
        return -0.5 * np.einsum('aji,Iij->Ia', self.T, Z)

    def force_parts(self, c):
        M = self.fermion_matrix(c)
        W = np.linalg.inv(M)
        return self.grad_SB(c) - np.real(self.grad_logpf(W)), M, W


class HMCC:
    """Leapfrog HMC with an exact Metropolis test (Parlett-Reid modulus)."""

    def __init__(self, model: ModelC, c0, eps: float, nsteps: int, rng):
        self.m = model
        self.rng = rng
        self.eps = float(eps)
        self.nsteps = int(nsteps)
        self.set_config(c0)
        self.n_acc = 0
        self.n_traj = 0
        self.last_dH = 0.0

    def set_config(self, c, S=None):
        self.X = np.array(c, float, copy=True)
        self.g, M, _ = self.m.force_parts(self.X)
        if S is None:
            S = self.m.SB(self.X) - self.m.logabs_pf(M)
        self.S = float(S)

    def trajectory(self):
        m = self.m
        h = self.eps * (0.9 + 0.2 * self.rng.random())
        P = self.rng.standard_normal(self.X.shape)
        H0 = 0.5 * float(np.sum(P * P)) + self.S
        X = self.X.copy()
        g = self.g
        P = P - 0.5 * h * g
        for k in range(self.nsteps):
            X = X + h * P
            g, M, _ = m.force_parts(X)
            if k < self.nsteps - 1:
                P = P - h * g
        P = P - 0.5 * h * g
        S1 = m.SB(X) - m.logabs_pf(M)
        dH = 0.5 * float(np.sum(P * P)) + S1 - H0
        self.last_dH = dH
        self.n_traj += 1
        if not math.isfinite(dH):
            return False
        if dH <= 0 or self.rng.random() < math.exp(-dH):
            self.X, self.S, self.g = X, S1, g
            self.n_acc += 1
            return True
        return False
