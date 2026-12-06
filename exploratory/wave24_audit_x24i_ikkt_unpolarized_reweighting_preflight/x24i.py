"""X24I independent massless (Omega = 0) IKKT kernel and samplers.

Provenance (claude family code, copied byte-for-byte into inputs/, never modified):
  inputs/ikkt_a.py  commit eaab11948e7e03d846b5ee33844f7fa5599fabf9 (23H kernel A; identical
                    at 18D 6d56f1291719e46f6a39fdf8567534863c80eb33), sha256
                    8344571ad240e11b2c00af835c93ab9fa4a6704531c69d64570cde5a7d4bab3b
  inputs/ikkt_b.py  same commits (sampler B), sha256
                    4c704de99e88850acaedb6d1a9baa8883410ce8e7bf234ae33ed576f50d7ee9f
Adaptation to Omega = 0 is by parameter only: Model(N, 0.0) and ModelB(N, 0.0) drop the
mass, Myers and fermion-mass terms exactly. Everything in this file is new audit code:
  * a finite Pfaffian anchor (irreducible spin-(N-1)/2 in X1..X3, rest zero), phase = Pf/Pf(anchor)
    up to a positive factor; this is the anchor *definition* 24I froze, implemented independently;
  * an isotropic Metropolis dilatation (exact Jacobian 10d, Pf degree 8d), replacing 24I's Gibbs
    radial refresh, so that the Ward test is not enforced mechanically;
  * sampler B with LU modulus for acceptance (one Parlett-Reid phase per sweep);
  * checkpointed chunks with RNG state and a load guard.
No code from the audited track (24I) is imported here.
"""
from __future__ import annotations

import json
import math
import os
import sys
import time
from pathlib import Path

import numpy as np
import scipy.linalg as sla

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "inputs"))
import ikkt_a  # noqa: E402
import ikkt_b  # noqa: E402

LOAD_MAX = 16.0


def wait_for_load(log=print, pause=30.0):
    """Check the 1-minute load inside this process and back off while it is above 16."""
    load = os.getloadavg()[0]
    waited = 0.0
    while load > LOAD_MAX:
        log(f"load {load:.2f} > {LOAD_MAX}; backing off {pause:.0f} s")
        time.sleep(pause)
        waited += pause
        load = os.getloadavg()[0]
    return load, waited


# ---------------------------------------------------------------------------
# kernel A at Omega = 0
# ---------------------------------------------------------------------------
class KernelA:
    def __init__(self, N: int):
        self.N = N
        self.m = ikkt_a.Model(N, 0.0)
        self.d = self.m.D
        self.anchor = np.zeros((10, self.d))
        self.anchor[:3] = self.m.from_mats(ikkt_a.block_diag_rep([N]))
        Ma = self.m.fermion_matrix(self.anchor)
        self.anchor_hh = ikkt_a.pfaffian_householder(Ma)
        self.anchor_pr = ikkt_b.pfaffian_parlett_reid(Ma)

    # bosonic action S_B = -1/4 sum Tr [X_I, X_J]^2
    def SB(self, X):
        return self.m.action_parts(X)[0]

    def logabs_pf(self, X):
        return self.m.logabs_pf(self.m.fermion_matrix(X))

    def seff_grad(self, X):
        return self.m.S_eff_and_grad(X)

    def phase(self, X, method="pr"):
        M = self.m.fermion_matrix(X)
        if method == "pr":
            ph, lg = ikkt_b.pfaffian_parlett_reid(M)
            return complex(ph / self.anchor_pr[0]), lg
        ph, lg = ikkt_a.pfaffian_householder(M)
        return complex(ph / self.anchor_hh[0]), lg


def observables(X, N, sb):
    """SO(10)-invariant shape numbers: T_IJ = Tr(X_I X_J)/N in an orthonormal basis."""
    T = X @ X.T / N
    lam = np.maximum(np.linalg.eigvalsh(T)[::-1], 0.0)
    r2 = float(np.trace(T))
    return np.r_[sb, math.sqrt(r2), r2, sb / (N * r2) ** 2,
                 (lam[2] - lam[3]) / r2, (lam[3] - lam[4]) / r2, lam]


OBS_NAMES = ["SB", "radius", "radius2", "commutator_ratio", "gap3", "gap4"] + [
    f"lambda{k}" for k in range(1, 11)]
ROW_NAMES = ["phase_re", "phase_im", "accepted", "dH", "dil_accepted", "nsteps",
             "max_node_step"] + OBS_NAMES


# ---------------------------------------------------------------------------
# HMC (23H Omelyan integrator, randomized length) + isotropic dilatation
# ---------------------------------------------------------------------------
class HMC0(ikkt_a.HMC):
    """ikkt_a.HMC at Omega = 0 with an added exact Metropolis dilatation move."""

    def __init__(self, kernel: KernelA, X0, eps, traj_len, seed, delta):
        self.k = kernel
        super().__init__(kernel.m, X0, eps, traj_len, seed)
        self.delta = float(delta)
        self.n_dil = 0
        self.n_dil_acc = 0

    def dilatation(self):
        """x -> e^s x, s ~ U(-delta, delta); log ratio = -dS_B + 8d s (|Pf|) + 10d s (Jacobian)."""
        if self.delta <= 0:
            return False
        d = self.k.d
        s = self.rng.uniform(-self.delta, self.delta)
        sb = self.k.SB(self.X)
        log_ratio = -(math.exp(4 * s) - 1.0) * sb + 18.0 * d * s
        self.n_dil += 1
        if log_ratio >= 0 or self.rng.random() < math.exp(log_ratio):
            self.X = self.X * math.exp(s)
            self.S, self.g = self.m.S_eff_and_grad(self.X)
            self.n_dil_acc += 1
            return True
        return False


def random_start(kernel: KernelA, rng, kind):
    d, N = kernel.d, kernel.N
    if kind == "spread":
        return rng.normal(0, 0.5, (10, d))
    if kind == "commuting":
        X = rng.normal(0, 0.15, (10, d))
        X[:, -(N - 1):] += rng.normal(0, 0.9, (10, N - 1))
        return X
    raise ValueError(kind)


def signed_start(kernel: KernelA, rng, sign, kind="spread", tries=400):
    """Draw starts until Re(phase) has the requested sign (SU(3) sign-domain starts)."""
    for _ in range(tries):
        X = random_start(kernel, rng, kind)
        ph, _ = kernel.phase(X)
        if np.sign(ph.real) == sign:
            return X
    raise RuntimeError("no start with requested Pfaffian sign")


# ---------------------------------------------------------------------------
# sampler B at Omega = 0: LU modulus for the accept step, phase once per sweep
# ---------------------------------------------------------------------------
def _logabs_lu(M):
    lu, _ = sla.lu_factor(M, check_finite=False)
    return 0.5 * float(np.sum(np.log(np.abs(np.diag(lu)))))


class GibbsB(ikkt_b.GibbsSampler):
    def __init__(self, N, c0, delta, seed):
        self.mb = ikkt_b.ModelB(N, 0.0)
        super().__init__(self.mb, c0, delta, seed)
        self.pf_log = _logabs_lu(self.M)
        anchor = np.zeros((10, self.mb.D))
        anchor[:3] = self.mb.coords(ikkt_a.block_diag_rep([N]))
        self.anchor_pr = ikkt_b.pfaffian_parlett_reid(self.mb.fermion_matrix(self.mb.mats(anchor)))

    def update(self, I):
        m = self.m
        Q, b = m.conditional(self.Xm, I)
        Lc = np.linalg.cholesky(Q)
        mu = -np.linalg.solve(Q, b)
        xi = self.rng.standard_normal(m.D)
        z = np.linalg.solve(Lc.T, xi)
        x = self.c[I]
        kr = int(self.rng.integers(len(ikkt_b.RHO_SET)))
        r = ikkt_b.RHO_SET[kr]
        xn = mu + r * (x - mu) + math.sqrt(1.0 - r * r) * z
        Xn = self.Xm.copy()
        Xn[I] = np.tensordot(xn, m.B, axes=(0, 0))
        _, dG = m.ad(Xn[I] - self.Xm[I])
        Mn = self.M - np.kron(m.gb[I], dG)
        lg = _logabs_lu(Mn)
        self.tries[I, kr] += 1
        dl = lg - self.pf_log
        if dl >= 0 or self.rng.random() < math.exp(dl):
            self.c[I] = xn
            self.Xm = Xn
            self.M = Mn
            self.pf_log = lg
            self.acc[I, kr] += 1
            return True
        return False

    def dilatation(self):
        m = self.m
        s3, s7 = self.rng.uniform(-self.delta, self.delta, size=2)
        scale = np.array([math.exp(s3)] * 3 + [math.exp(s7)] * 7)
        Xn = self.Xm * scale[:, None, None]
        Mn = m.fermion_matrix(Xn)
        lg = _logabs_lu(Mn)
        SBn = sum(m.bosonic_action(Xn))
        dl = -(SBn - self.SB) + (lg - self.pf_log) + 3.0 * m.D * s3 + 7.0 * m.D * s7
        self.dil_tries += 1
        if dl >= 0 or self.rng.random() < math.exp(dl):
            self.Xm = Xn
            self.c = self.c * scale[:, None]
            self.M = Mn
            self.SB = SBn
            self.pf_log = lg
            self.dil_acc += 1

    def phase(self):
        ph, lg = ikkt_b.pfaffian_parlett_reid(self.M)
        return complex(ph / self.anchor_pr[0]), lg


# ---------------------------------------------------------------------------
# strict JSON helpers
# ---------------------------------------------------------------------------
def dump_json(path, obj):
    path = Path(path)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(obj, indent=1, allow_nan=False, sort_keys=True) + "\n")
    tmp.replace(path)


def rng_state_json(rng):
    st = rng.bit_generator.state
    return json.loads(json.dumps(st, default=int))
