"""X24P independent massless (Omega = 0) SU(N) IKKT kernel, claude-opus lineage.

Provenance (copied byte-for-byte into inputs/, never modified):
  inputs/ikkt_a.py  309b2bb485d7ed4c1a0c0b34bf52ac31015986d7:exploratory/
                    wave24_audit_x24i_ikkt_unpolarized_reweighting_preflight/inputs/ikkt_a.py
                    (identical to eaab11948e7e03d846b5ee33844f7fa5599fabf9:exploratory/
                    wave23_track23h_ikkt_su4_replica_exchange/ikkt_a.py), sha256
                    8344571ad240e11b2c00af835c93ab9fa4a6704531c69d64570cde5a7d4bab3b
  inputs/ikkt_b.py  same two commits, sha256
                    4c704de99e88850acaedb6d1a9baa8883410ce8e7bf234ae33ed576f50d7ee9f
The adaptation to Omega = 0 is by parameter only (Model(N, 0.0), ModelB(N, 0.0)).
No file of the audited track 24P is imported, copied or executed here.

Kernel A (ikkt_a): structure-constant fermion matrix M = -sum_I gbar^I (x) G(X_I),
LU modulus and inverse, analytic force, Householder skew-tridiagonal Pfaffian.
Kernel B (ikkt_b): different su(N) basis, Kronecker adjoint construction and
Parlett-Reid Pfaffian.  Phase convention: Pf(M(X)) / Pf(M(anchor)) normalized to unit
modulus, with the anchor the irreducible spin-(N-1)/2 triple in X1..X3 (rest zero).
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import scipy.linalg as sla

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "inputs"))
import ikkt_a  # noqa: E402
import ikkt_b  # noqa: E402

OBS_NAMES = ["S_B", "radius", "r2", "lambda1_over_lambda10", "gap3", "gap4",
             "commutator_ratio"] + [f"lambda{k}" for k in range(1, 11)]


class Kernel:
    """Omega = 0 evaluator on real coordinates x[I, A] in kernel A's orthonormal basis."""

    def __init__(self, N: int = 5):
        self.N = N
        self.m = ikkt_a.Model(N, 0.0)
        self.d = self.m.D
        self.nf = 16 * self.d
        self.anchor = np.zeros((10, self.d))
        self.anchor[:3] = self.m.from_mats(ikkt_a.block_diag_rep([N]))
        Ma = self.m.fermion_matrix(self.anchor)
        self.anchor_hh = ikkt_a.pfaffian_householder(Ma)
        self.anchor_pr = ikkt_b.pfaffian_parlett_reid(Ma)
        self.mb = ikkt_b.ModelB(N, 0.0)
        Mb = self.mb.fermion_matrix(self.m.to_mats(self.anchor))
        self.anchor_b = ikkt_b.pfaffian_parlett_reid(Mb)

    # -- bosonic part ------------------------------------------------------
    def sb(self, x):
        return self.m.action_parts(x)[0]

    def grad_sb(self, x):
        return self.m.grad_SB(x)

    # -- full evaluation ---------------------------------------------------
    def evaluate(self, x):
        """Return dict with S_B, log|Pf|, S_eff = S_B - log|Pf|, force pieces and M."""
        M = self.m.fermion_matrix(x)
        lu, piv = sla.lu_factor(M, check_finite=False)
        diag = np.diag(lu)
        logabs = 0.5 * float(np.sum(np.log(np.abs(diag))))
        W = sla.lu_solve((lu, piv), np.eye(self.nf), check_finite=False)
        gF = -self.m.grad_logpf(W).real
        sb = self.sb(x)
        gB = self.grad_sb(x)
        swaps = int(np.count_nonzero(piv != np.arange(len(piv))))
        det_phase = complex((-1) ** swaps * np.prod(diag / np.abs(diag)))
        return {"sb": sb, "logpf": logabs, "S": sb - logabs, "gB": gB, "gF": gF,
                "g": gB + gF, "M": M, "det_phase": det_phase,
                "min_pivot": float(np.min(np.abs(diag)))}

    def phase_pr(self, M):
        ph, lg = ikkt_b.pfaffian_parlett_reid(M)
        return complex(ph / self.anchor_pr[0]), lg

    def phase_hh(self, M):
        ph, lg = ikkt_a.pfaffian_householder(M)
        return complex(ph / self.anchor_hh[0]), lg

    def phase_b(self, x):
        """Kernel B: different basis and assembly, Parlett-Reid Pfaffian."""
        Mb = self.mb.fermion_matrix(self.m.to_mats(x))
        ph, lg = ikkt_b.pfaffian_parlett_reid(Mb)
        return complex(ph / self.anchor_b[0]), lg, Mb

    def sb_b(self, x):
        return self.mb.bosonic_action(self.m.to_mats(x))[0]

    # -- shape observables in 24P's archived column order -------------------
    def observables(self, x, sb=None):
        if sb is None:
            sb = self.sb(x)
        T = x @ x.T / self.N
        lam = np.linalg.eigvalsh(T)[::-1]
        r2 = float(np.trace(T))
        return np.r_[sb, math.sqrt(r2), r2, lam[0] / lam[-1], (lam[2] - lam[3]) / r2,
                     (lam[3] - lam[4]) / r2, sb / (self.N * r2) ** 2, lam]


def reflect(x):
    """Parity X10 -> -X10.  With gbar^10 = i 1 this maps M to -conj(M), so Pf -> conj(Pf)."""
    y = np.array(x, float, copy=True)
    y[9] *= -1.0
    return y


def directional_fd(kernel, x, direction, h=1e-3):
    """Richardson-extrapolated directional derivative of S_eff (O(h^4))."""
    def S(t):
        return kernel.evaluate(x + t * direction)["S"]
    d1 = (S(h) - S(-h)) / (2 * h)
    d2 = (S(h / 2) - S(-h / 2)) / h
    return (4 * d2 - d1) / 3
