"""4D N=1 SUGRA effective theory of the Z2 x Z2 untwisted moduli and the dilaton.

K = -ln(S + Sbar) - sum_m ln(-i(tau_m - taubar_m))
W = Omega(S) * prod_m H(tau_m) / eta(tau_m)^2,   H = (E4/eta^8)^n (E6/eta^12)^p

Each factor H/eta^2 has modular weight -1 under its own SL(2,Z)_m, so G = K + ln|W|^2
is invariant under every SL(2,Z)_m (design_gate.json, effective_theory).

Real coordinates: x = (s, b, a_1, t_1, ..., a_N, t_N) with S = s + i b, tau_m = a_m + i t_m.
All arithmetic is mpmath at the working precision set by `workdps`.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable, List, Sequence, Tuple

import mpmath as mp

DPS = 50
FD_GRAD_H = mp.mpf("1e-15")
FD_HESS_H = mp.mpf("1e-11")


# ---------------------------------------------------------------- modular forms
def _qseries(tau):
    """Return (eta, E2, E4, E6) at tau (upper half plane) from q-expansions."""
    q = mp.exp(2j * mp.pi * tau)
    eps = mp.mpf(10) ** (-(mp.mp.dps + 10))
    prod = mp.mpf(1)
    s1 = s3 = s5 = mp.mpc(0)
    qn = mp.mpc(1)
    n = 0
    while True:
        n += 1
        qn *= q
        prod *= (1 - qn)
        r = qn / (1 - qn)
        s1 += n * r
        s3 += n ** 3 * r
        s5 += n ** 5 * r
        if abs(n ** 5 * qn) < eps:
            break
        if n > 4000:
            raise RuntimeError("q-series did not converge")
    eta = mp.exp(2j * mp.pi * tau / 24) * prod
    e2 = 1 - 24 * s1
    e4 = 1 + 240 * s3
    e6 = 1 - 504 * s5
    return eta, e2, e4, e6


@dataclass
class ModulusFactor:
    """Factor F(tau) = H(tau)/eta(tau)^2 and the covariant derivative piece."""

    n: int = 0
    p: int = 0

    def values(self, tau):
        """Return (F, DF) with DF = dF/dtau + K_tau F, K_tau = -1/(tau - taubar)."""
        eta, e2, e4, e6 = _qseries(tau)
        twopii = 2j * mp.pi
        de4 = twopii * (e2 * e4 - e6) / 3
        de6 = twopii * (e2 * e6 - e4 ** 2) / 2
        w = 8 * self.n + 12 * self.p + 2  # total eta power in the denominator
        num = (e4 ** self.n) * (e6 ** self.p)
        dnum = mp.mpc(0)
        if self.n:
            dnum += self.n * e4 ** (self.n - 1) * de4 * e6 ** self.p
        if self.p:
            dnum += self.p * e4 ** self.n * e6 ** (self.p - 1) * de6
        etaw = eta ** w
        F = num / etaw
        dF = dnum / etaw - w * (1j * mp.pi / 12) * e2 * F
        Ktau = -1 / (tau - mp.conj(tau))
        return F, dF + Ktau * F


@dataclass
class Omega:
    """Omega(S) = h + sum_a d_a exp(-alpha_a S)."""

    terms: List[Tuple[mp.mpf, mp.mpf]] = field(default_factory=list)  # (d_a, alpha_a)
    h: mp.mpf = mp.mpf(0)

    def values(self, S):
        val = mp.mpc(self.h)
        der = mp.mpc(0)
        for d, a in self.terms:
            e = d * mp.exp(-a * S)
            val += e
            der += -a * e
        return val, der


@dataclass
class Model:
    n_mod: int
    omega: Omega
    factors: Sequence[ModulusFactor]

    def split(self, x):
        s, b = x[0], x[1]
        taus = [mp.mpc(x[2 + 2 * m], x[3 + 2 * m]) for m in range(self.n_mod)]
        return mp.mpc(s, b), taus

    def pieces(self, x):
        """Return eK, W, list of (K^{i ibar}, D_i W) over (S, tau_1..tau_N)."""
        S, taus = self.split(x)
        s = mp.re(S)
        om, dom = self.omega.values(S)
        Fs, DFs = [], []
        for f, tau in zip(self.factors, taus):
            F, DF = f.values(tau)
            Fs.append(F)
            DFs.append(DF)
        prodF = mp.mpc(1)
        for F in Fs:
            prodF *= F
        W = om * prodF
        eK = 1 / (2 * s)
        for tau in taus:
            eK /= 2 * mp.im(tau)
        out = [(4 * s ** 2, (dom - om / (2 * s)) * prodF)]
        for m, tau in enumerate(taus):
            rest = om
            for k, F in enumerate(Fs):
                if k != m:
                    rest *= F
            out.append((4 * mp.im(tau) ** 2, DFs[m] * rest))
        return eK, W, out

    def V(self, x):
        eK, W, out = self.pieces(x)
        tot = -3 * abs(W) ** 2
        for kinv, D in out:
            tot += kinv * abs(D) ** 2
        return eK * tot

    def scale(self, x):
        """Natural scale m_{3/2}^2 = e^K |W|^2 (used to normalise residuals)."""
        eK, W, _ = self.pieces(x)
        return eK * abs(W) ** 2

    def fterm_ratios(self, x):
        """Return (A_S, A_T) = K^{i ibar}|D_i W|^2 / |W|^2 for S and summed over moduli."""
        _, W, out = self.pieces(x)
        w2 = abs(W) ** 2
        aS = out[0][0] * abs(out[0][1]) ** 2 / w2
        aT = sum(k * abs(D) ** 2 for k, D in out[1:]) / w2
        return aS, aT

    def kinetic_diag(self, x):
        """Real kinetic metric G (diagonal): 2 K_{i ibar} for each real component."""
        S, taus = self.split(x)
        s = mp.re(S)
        g = [2 / (4 * s ** 2)] * 2
        for tau in taus:
            g += [2 / (4 * mp.im(tau) ** 2)] * 2
        return g


# ------------------------------------------------------------ finite differences
def gradient(fun: Callable, x: Sequence, h=None) -> List:
    h = FD_GRAD_H if h is None else h
    g = []
    for i in range(len(x)):
        xp = list(x)
        xm = list(x)
        xp[i] += h
        xm[i] -= h
        g.append((fun(xp) - fun(xm)) / (2 * h))
    return g


def hessian(fun: Callable, x: Sequence, h=None) -> mp.matrix:
    h = FD_HESS_H if h is None else h
    n = len(x)
    H = mp.matrix(n, n)
    f0 = fun(list(x))
    for i in range(n):
        xp = list(x)
        xm = list(x)
        xp[i] += h
        xm[i] -= h
        H[i, i] = (fun(xp) - 2 * f0 + fun(xm)) / h ** 2
    for i in range(n):
        for j in range(i + 1, n):
            vals = []
            for si, sj in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
                xx = list(x)
                xx[i] += si * h
                xx[j] += sj * h
                vals.append(fun(xx))
            H[i, j] = H[j, i] = (vals[0] - vals[1] - vals[2] + vals[3]) / (4 * h * h)
    return H


def mass_spectrum(model: Model, x: Sequence):
    """Eigenvalues of M^2 = G^{-1/2} Hess(V) G^{-1/2} (ascending) and the Hessian."""
    Hs = hessian(model.V, x)
    g = model.kinetic_diag(x)
    n = len(x)
    M = mp.matrix(n, n)
    for i in range(n):
        for j in range(n):
            M[i, j] = Hs[i, j] / mp.sqrt(g[i] * g[j])
    ev = mp.eigsy(M, eigvals_only=True)
    vals = sorted([ev[i] for i in range(n)])
    return vals, Hs


def reduced_point(model: Model, s, b, a, t):
    x = [s, b]
    for _ in range(model.n_mod):
        x += [a, t]
    return x


def newton_symmetric(model: Model, s0, t0, a=0, b=0, iters=60, tol=None):
    """Newton search for a stationary point on the symmetric slice (s, t) with
    fixed axions b and a_m = a; returns (s, t, converged)."""
    tol = mp.mpf(10) ** (-(mp.mp.dps - 12)) if tol is None else tol

    def f2(z):
        return model.V(reduced_point(model, z[0], b, a, z[1]))

    z = [mp.mpf(s0), mp.mpf(t0)]
    for _ in range(iters):
        g = gradient(f2, z, h=mp.mpf("1e-18"))
        Hm = hessian(f2, z, h=mp.mpf("1e-12"))
        try:
            step = mp.lu_solve(Hm, mp.matrix([-g[0], -g[1]]))
        except ZeroDivisionError:
            return z[0], z[1], False
        lam = mp.mpf(1)
        znew = [z[0] + step[0], z[1] + step[1]]
        while (znew[0] <= 0 or znew[1] <= mp.mpf("0.5")) and lam > mp.mpf("1e-6"):
            lam /= 2
            znew = [z[0] + lam * step[0], z[1] + lam * step[1]]
        z = znew
        if abs(step[0]) + abs(step[1]) < tol:
            return z[0], z[1], True
    return z[0], z[1], False
