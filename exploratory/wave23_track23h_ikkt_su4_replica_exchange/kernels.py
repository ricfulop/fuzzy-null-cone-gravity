"""Uniform slot kernels for the replica-exchange ladders of Track 23H.

KernelA wraps 18D's sampler A verbatim (ikkt_a.Model, ikkt_a.HMC: Omelyan 2MN, random trajectory length,
|Pf| from scipy LU, phase from the Householder Pfaffian). KernelC wraps sampler C (sampler_c.py: leapfrog,
|Pf| and phase from Parlett-Reid, 18D sampler B's representation). Both expose

    set_config(X), X, S (phase-quenched action at the slot's Omega), trajectory() -> accepted,
    S_eff(X) (the slot's action for an arbitrary configuration), measure(X) -> dict, mats(X)

so that the ladder code (pt.py) never touches a representation directly. A ladder uses one kernel type
for all of its slots, and its configurations stay in that kernel's own coordinates.
"""
from __future__ import annotations

import math

import numpy as np

import ikkt_a as A
import ikkt_b as Bm
import sampler_c as C

PARTITIONS = {
    2: [(2,), (1, 1)],
    3: [(3,), (1, 2), (1, 1, 1)],
    4: [(4,), (1, 3), (2, 2), (1, 1, 2), (1, 1, 1, 1)],
}


def canon(part):
    """Canonical (sorted ascending) partition tuple, e.g. (3,1) -> (1,3)."""
    return tuple(sorted(int(p) for p in part))


def part_name(part):
    return '(' + ','.join(str(p) for p in canon(part)) + ')'


def irreducible(N):
    return part_name((N,))


def casimir_template(part):
    """Sorted eigenvalues of sum_i X_i^2 / (3 Omega/8)^2 at the classical saddle of a partition."""
    vals = []
    for n in canon(part):
        vals += [(n * n - 1) / 4.0] * n
    return np.sort(np.array(vals, float))


class KernelA:
    kind = 'A'

    def __init__(self, N, Omega, eps, traj_len, rng):
        self.m = A.Model(N, Omega)
        self.N, self.Om, self.D = N, float(Omega), self.m.D
        self.eps, self.tl = float(eps), float(traj_len)
        self.rng = rng
        self.h = None

    def set_config(self, X):
        if self.h is None:
            self.h = A.HMC(self.m, X, self.eps, self.tl, 0)
            self.h.rng = self.rng                                   # one ladder-wide generator
        else:
            self.h.X = np.array(X, float, copy=True)
            self.h.S, self.h.g = self.m.S_eff_and_grad(self.h.X)

    @property
    def X(self):
        return self.h.X

    @property
    def S(self):
        return float(self.h.S)

    @property
    def last_dH(self):
        return float(self.h.last_dH)

    def trajectory(self):
        return bool(self.h.trajectory())

    def set_eps(self, eps):
        self.eps = float(eps)
        if self.h is not None:
            self.h.eps = float(eps)

    def S_eff(self, X):
        return float(self.m.S_eff(X))

    def mats(self, X):
        return self.m.to_mats(X)

    def saddle(self, part):
        return self.m.saddle(canon(part)[::-1])

    def measure(self, X):
        m = self.m
        Mf = m.fermion_matrix(X)
        ph, lg = A.pfaffian_householder(Mf)
        _, W = m.logabs_pf_and_inv(Mf)
        tm = 0.5 * np.trace(W @ m.Mmass)
        S4, S2, S3 = m.action_parts(X)
        Xm = m.to_mats(X)
        cas = np.linalg.eigvalsh(np.einsum('iab,ibc->ac', Xm[:3], Xm[:3]))
        return finish_measure(np.sum(X * X, axis=1), float(X[2] @ X[9]), S4, S2, S3, lg, ph, tm, cas, self.Om)


class KernelC:
    kind = 'C'

    def __init__(self, N, Omega, eps, traj_len, rng):
        self.m = C.ModelC(N, Omega)
        self.N, self.Om, self.D = N, float(Omega), self.m.D
        self.eps, self.tl = float(eps), float(traj_len)
        self.rng = rng
        self.h = None

    def _nsteps(self):
        return max(1, int(round(self.tl / self.eps)))

    def set_config(self, X):
        if self.h is None:
            self.h = C.HMCC(self.m, X, self.eps, self._nsteps(), self.rng)
        else:
            self.h.set_config(X)

    @property
    def X(self):
        return self.h.X

    @property
    def S(self):
        return float(self.h.S)

    @property
    def last_dH(self):
        return float(self.h.last_dH)

    def trajectory(self):
        return bool(self.h.trajectory())

    def set_eps(self, eps):
        self.eps = float(eps)
        if self.h is not None:
            self.h.eps = float(eps)
            self.h.nsteps = self._nsteps()

    def S_eff(self, X):
        return float(self.m.S_eff(X))

    def mats(self, X):
        return self.m.mats(X)

    def saddle(self, part):
        """Classical fuzzy-sphere saddle of a partition, built in B's basis (independent of A)."""
        sizes = canon(part)[::-1]
        Nn = sum(sizes)
        L = np.zeros((3, Nn, Nn), complex)
        o = 0
        for s in sizes:
            j = (s - 1) / 2.0
            mm = j - np.arange(s)
            Lp = np.zeros((s, s), complex)
            for a in range(1, s):
                Lp[a - 1, a] = math.sqrt(j * (j + 1) - mm[a] * (mm[a] + 1))
            Lm = Lp.conj().T
            L[0, o:o + s, o:o + s] = (Lp + Lm) / 2
            L[1, o:o + s, o:o + s] = (Lp - Lm) / 2.0j
            L[2, o:o + s, o:o + s] = np.diag(mm)
            o += s
        Xm = np.zeros((10, Nn, Nn), complex)
        Xm[:3] = (3.0 * self.Om / 8.0) * L
        return self.m.coords(Xm)

    def measure(self, X):
        m = self.m
        Mf = m.fermion_matrix(X)
        ph, lg = Bm.pfaffian_parlett_reid(Mf)
        W = np.linalg.inv(Mf)
        tm = 0.5 * np.trace(W @ m.Mmass)
        S4, S2, S3 = m.SB_parts(X)
        Xm = m.mats(X)
        cas = np.linalg.eigvalsh(np.einsum('iab,ibc->ac', Xm[:3], Xm[:3]))
        x3x10 = float(np.real(np.trace(Xm[2] @ Xm[9])))
        return finish_measure(np.sum(X * X, axis=1), x3x10, S4, S2, S3, lg, ph, tm, cas, self.Om)


def finish_measure(tr2, x3x10, S4, S2, S3, logpf, phase, tm, cas, Om):
    tm = complex(tm)
    g = (2.0 * S2 + S3 - tm.real) / Om                               # d S_eff / d Omega at fixed X
    return {'tr2': np.asarray(tr2, float), 'x3x10': float(x3x10), 'S4': float(S4), 'S2': float(S2),
            'S3': float(S3), 'logpf': float(logpf), 'phase': complex(phase), 'tm': tm,
            'cas': np.sort(np.asarray(cas, float)), 'g': float(g)}


KERNELS = {'A': KernelA, 'C': KernelC}
