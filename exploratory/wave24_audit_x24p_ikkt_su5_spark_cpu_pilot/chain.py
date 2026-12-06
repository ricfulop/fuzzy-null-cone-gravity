"""X24P independent SU(5) phase-quenched sampler for Probe D (claude-opus lineage).

Design (frozen in audit_design.json["probe_d"]), derived from the X24I sampler HMC0
(309b2bb485d7ed4c1a0c0b34bf52ac31015986d7:exploratory/wave24_audit_x24i_ikkt_unpolarized_
reweighting_preflight/x24i.py, sha256 in provenance.json), itself built on the 23H Omelyan HMC:
  * Omelyan 2MN (velocity form, lambda = 0.1931833275037836) HMC on S_B - log|Pf|, with a
    trajectory length drawn uniformly in [0.5, 1.5] x traj_len and nsteps = round(tl / eps);
  * one isotropic Metropolis dilatation x -> e^s x, s ~ U(-delta, delta), per sweep, with the
    exact log ratio -(e^{4s} - 1) S_B + 18 d s (Jacobian 10 d, |Pf| degree 8 d).  It is not a
    Gibbs draw, so the radial Ward identity 4 <S_B> = 18 d is a test, not an identity;
  * the force pieces are rescaled analytically after an accepted dilatation;
  * the Pfaffian phase is measured with a Parlett-Reid Pfaffian; on monitored sweeps the
    phase is also evaluated at every position node of accepted trajectories.
This differs from 24P's sampler in integrator, trajectory-length law, radial move and
Pfaffian algorithm.  No 24P code is imported or copied.
"""
from __future__ import annotations

import math

import numpy as np

LAMBDA = 0.1931833275037836


class Chain:
    def __init__(self, kernel, x0, cfg, rng):
        self.k = kernel
        self.cfg = cfg
        self.rng = rng
        self.x = np.array(x0, float, copy=True)
        self.ev = kernel.evaluate(self.x)
        self.phase, _ = kernel.phase_pr(self.ev["M"])
        self.eps = float(cfg["eps0"])
        self.d = kernel.d

    def _rescaled(self, s):
        """Exact evaluation at e^s x from the current one (homogeneity)."""
        lam = math.exp(s)
        ev = self.ev
        sb = ev["sb"] * lam ** 4
        logpf = ev["logpf"] + 8 * self.d * s
        return {"sb": sb, "logpf": logpf, "S": sb - logpf, "gB": ev["gB"] * lam ** 3,
                "gF": ev["gF"] / lam, "g": ev["gB"] * lam ** 3 + ev["gF"] / lam,
                "M": ev["M"] * lam, "det_phase": ev["det_phase"], "min_pivot": ev["min_pivot"] * lam}

    def trajectory(self, monitor):
        k, rng = self.k, self.rng
        tl = self.cfg["traj_len"] * (0.5 + rng.random())
        nsteps = max(1, int(round(tl / self.eps)))
        eps = tl / nsteps
        p = rng.standard_normal(self.x.shape)
        H0 = 0.5 * float(np.sum(p * p)) + self.ev["S"]
        x, ev = self.x.copy(), self.ev
        P = p.copy()
        nodes = []
        for _ in range(nsteps):
            P -= LAMBDA * eps * ev["g"]
            x = x + 0.5 * eps * P
            ev = k.evaluate(x)
            if monitor:
                nodes.append(ev["M"])
            P -= (1.0 - 2.0 * LAMBDA) * eps * ev["g"]
            x = x + 0.5 * eps * P
            ev = k.evaluate(x)
            if monitor:
                nodes.append(ev["M"])
            P -= LAMBDA * eps * ev["g"]
        H1 = 0.5 * float(np.sum(P * P)) + ev["S"]
        dH = H1 - H0
        accepted = bool(math.isfinite(dH) and (dH <= 0 or rng.random() < math.exp(-dH)))
        max_inc, winding = 0.0, 0.0
        if accepted:
            if monitor:
                pts = [self.phase] + [k.phase_pr(M)[0] for M in nodes]
                pts = np.array(pts)
                inc = np.angle(pts[1:] * pts[:-1].conj())
                max_inc = float(np.max(np.abs(inc)))
                winding = float(np.rint((inc.sum() - np.angle(pts[-1] / pts[0])) / (2 * np.pi)))
                self.phase = complex(pts[-1])
            else:
                self.phase = k.phase_pr(ev["M"])[0]
            self.x, self.ev = x, ev
        return accepted, float(dH) if math.isfinite(dH) else 1e300, nsteps, eps, max_inc, winding

    def dilatation(self):
        delta = self.cfg["delta"]
        s = self.rng.uniform(-delta, delta)
        sb = self.ev["sb"]
        log_ratio = -(math.exp(4 * s) - 1.0) * sb + 18.0 * self.d * s
        if log_ratio >= 0 or self.rng.random() < math.exp(log_ratio):
            self.x = self.x * math.exp(s)
            self.ev = self._rescaled(s)
            return True
        return False

    def sweep(self, index):
        monitor = index % self.cfg["node_monitor_every"] == 0
        acc, dH, nsteps, eps, max_inc, winding = self.trajectory(monitor)
        dil = self.dilatation()
        obs = self.k.observables(self.x, self.ev["sb"])
        diag = [float(acc), dH, nsteps, eps, float(monitor), max_inc, winding, float(dil),
                float(self.ev["logpf"])]
        return self.phase, obs, diag


DIAG_NAMES = ["accepted", "dH", "nsteps", "eps", "monitored", "max_node_increment",
              "winding", "dilatation_accepted", "logpf"]
