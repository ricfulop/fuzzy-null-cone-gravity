"""Audit X19E probe 2b: auditor's own retained Gibbs/Lehmann response, from the frozen text.

Built from the words of prereg_19e.json at 2baf373 ("surrogate", "rotating_time",
"renormalization") without reading or importing 19E's bath.py, window.py or reproduce.py.
Angular numbers come from wigner_own.py (benchmark_own.angular).

Model (frozen): D = sum of Paper II costs; V = A + A^dag with
A = sum_ab v_ab a^dag_{F,a} a^dag_{Z,b} a_{Z,p}, p = Z(ell, 1);
F/g = sqrt(e_p/2) [ sum_ab v_ab (a^dag_{F,a} a^dag_{Z,b} + delta_{bp} a^dag_{F,a} a_{Z,p}) + h.c. ].
Retained sectors: n_Z = 0 with n_F <= 3, or n_Z = 1 with n_F <= 2; total cost <= B;
j >= 2, j <= N-1; one copy per (j, k) (no magnetic degeneracy).
Gibbs exponent beta_c D_g with beta_c = 1/(lambda T_H). Paired measure: weights
w = (p_n - p_m)|F_nm|^2 at +-Delta, impedance measure w/Delta, Z = i Lambda (chi(z)-chi(0))/z
with Lambda = 1 and Z0 = 0 (frozen diagnostic normalization).
"""

from fractions import Fraction
from itertools import combinations_with_replacement
from math import pi, sqrt

import numpy as np

from benchmark_own import angular, scalar_cost, shear_cost


def mode_list(rank, budget, scalar):
    out = []
    for j in range(2, rank):
        for k in range(1, budget + 1):
            c = scalar_cost(j, k) if scalar else shear_cost(j, k)
            if c <= budget:
                out.append((j, k, c))
    return out


class Retained:
    def __init__(self, rank, budget, ell):
        self.rank, self.budget, self.ell = rank, budget, ell
        fm = mode_list(rank, budget, True)
        zm = mode_list(rank, budget, False)
        self.fm, self.zm = fm, zm
        p_cost = shear_cost(ell, 1)
        self.p = zm.index((ell, 1, p_cost))
        self.e_p = float(p_cost)
        # basis: (sorted tuple of F indices, Z index or None)
        states = []
        for nf in range(0, 4):
            for combo in combinations_with_replacement(range(len(fm)), nf):
                ef = sum((fm[i][2] for i in combo), Fraction(0))
                if ef > budget:
                    continue
                states.append((combo, None, ef))
                if nf <= 2:
                    for zi, (_, _, ez) in enumerate(zm):
                        if ef + ez <= budget:
                            states.append((combo, zi, ef + ez))
        self.states = states
        self.index = {(s[0], s[1]): i for i, s in enumerate(states)}
        self.energy = np.array([float(s[2]) for s in states])
        self.exact_energy = [s[2] for s in states]
        n = len(states)
        verts = []
        for a, (jf, kf, ef) in enumerate(fm):
            for b, (jz, kz, ez) in enumerate(zm):
                c = angular(rank, ell, jf, jz)
                if c > 1e-12:
                    verts.append((a, b, c * sqrt(kf * kz / float(ef * ez))))
        self.vertices = verts
        V = np.zeros((n, n))
        Fo = np.zeros((n, n))
        scale = sqrt(self.e_p / 2)
        for i, (combo, zi, _) in enumerate(states):
            occ = {}
            for x in combo:
                occ[x] = occ.get(x, 0) + 1
            for a, b, v in verts:
                new = tuple(sorted(combo + (a,)))
                boson = sqrt(occ.get(a, 0) + 1)
                if zi == self.p:
                    # A: a_{Z,p} removes the probe, creates F_a and Z_b
                    j = self.index.get((new, b))
                    if j is not None:
                        V[i, j] += v * boson
                        V[j, i] += v * boson
                    # force term 2: delta_bp a^dag_{F,a} a_{Z,p}
                    if b == self.p:
                        j = self.index.get((new, None))
                        if j is not None:
                            Fo[i, j] += scale * v * boson
                            Fo[j, i] += scale * v * boson
                if zi is None:
                    # force term 1: a^dag_{F,a} a^dag_{Z,b} on n_Z = 0
                    j = self.index.get((new, b))
                    if j is not None:
                        Fo[i, j] += scale * v * boson
                        Fo[j, i] += scale * v * boson
        self.V, self.F = V, Fo
        self.dim = n
        self.force_frob2 = float(np.sum(Fo * Fo))
        self._eig = {}

    def spectrum(self, g):
        if g not in self._eig:
            if g == 0:
                order = np.argsort(self.energy, kind="stable")
                e = self.energy[order]
                f = self.F[np.ix_(order, order)]
            else:
                e, vec = np.linalg.eigh(np.diag(self.energy) + g * self.V)
                f = vec.T @ self.F @ vec
            self._eig[g] = (e, f)
        return self._eig[g]

    def measure(self, g, beta, gap_floor=1e-12, strength_floor=1e-26):
        """Resolved atoms (Delta > gap_floor) with paired weights w per g^2, plus the
        coalescing (Delta <= gap_floor) weight bound sum beta p_n |F|^2."""
        e, f = self.spectrum(g)
        boltz = np.exp(-beta * (e - e[0]))
        zsum = boltz.sum()
        p = boltz / zsum
        n = len(e)
        iu, ju = np.triu_indices(n, k=1)
        s2 = f[iu, ju] ** 2
        keep = s2 > strength_floor
        iu, ju, s2 = iu[keep], ju[keep], s2[keep]
        gap = e[ju] - e[iu]
        res = gap > gap_floor
        delta = gap[res]
        # p_n - p_m = p_n (1 - exp(-beta Delta)), stable at small beta Delta
        w = p[iu[res]] * (-np.expm1(-beta * delta)) * s2[res]
        pos = w > 0
        coal = float(np.sum(beta * p[iu[~res]] * s2[~res]))
        return delta[pos], w[pos], coal, float(p[0])


# ---------- compact triangular window (own derivation) ----------

def tri(x, h):
    return np.maximum(1.0 - np.abs(x) / h, 0.0) / h


def tri_hilbert(x, h):
    """PV int T_h(t)/(x-t) dt = [(x+h)ln|x+h| - 2x ln|x| + (x-h)ln|x-h|]/h^2,
    derived by direct integration; far field uses 1/x (1 + h^2/(6x^2) + h^4/(15x^4) + h^6/(28x^6))."""
    x = np.asarray(x, dtype=float)
    out = np.empty_like(x)
    far = np.abs(x) > 64 * h
    xf = x[far]
    r = (h / xf) ** 2
    out[far] = (1 + r * (1 / 6 + r * (1 / 15 + r / 28))) / xf

    def xlog(y):
        ay = np.abs(y)
        return np.where(ay > 0, y * np.log(np.where(ay > 0, ay, 1.0)), 0.0)

    xn = x[~far]
    out[~far] = (xlog(xn + h) - 2 * xlog(xn) + xlog(xn - h)) / h ** 2
    return out


def impedance_per_g2(nu, delta, w, h):
    """Z(nu)/g^2 for the even paired measure (masses w/Delta at +-Delta), Lambda = 1."""
    nu = np.atleast_1d(np.asarray(nu, dtype=float))
    m = w / delta
    out = np.zeros(len(nu), dtype=complex)
    for s in range(0, len(nu), 64):
        x = nu[s:s + 64, None]
        re = pi * (tri(x - delta, h) + tri(x + delta, h)) @ m
        im = (tri_hilbert(x - delta, h) + tri_hilbert(x + delta, h)) @ m
        out[s:s + 64] = re + 1j * im
    return out


def _real_part_class(x, c, mu, h):
    """pi sum_i mu_i T_h(x - c_i) by prefix sums over sorted centres of ONE magnitude class."""
    s0 = np.concatenate([[0.0], np.cumsum(mu)])
    s1 = np.concatenate([[0.0], np.cumsum(mu * c)])
    lo = np.searchsorted(c, x - h, side="right")
    mid = np.searchsorted(c, x, side="right")
    hi = np.searchsorted(c, x + h, side="left")
    left_mass, left_moment = s0[mid] - s0[lo], s1[mid] - s1[lo]
    right_mass, right_moment = s0[hi] - s0[mid], s1[hi] - s1[mid]
    # sum mu (h - |x - c|)/h^2 over |x - c| < h
    val = (h * (left_mass + right_mass) - (x * left_mass - left_moment)
           - (right_moment - x * right_mass)) / h ** 2
    return pi * np.maximum(val, 0.0)


def _real_part_sorted(x, centres, masses, h):
    """pi sum_i mu_i T_h(x - c_i), stratified by decade of mu.

    A single prefix sum over masses spanning 10^-120..1 cancels catastrophically: a window
    holding only a 1e-23 atom is the difference of two O(1) cumulative sums and returns 0.
    Each decade class has its own prefix sums, so the relative error of a class's window
    sum is ~ n eps 10 (|x|+h)/h, and the classes are added as nonnegative contributions."""
    keep = masses > 0
    centres, masses = centres[keep], masses[keep]
    if len(masses) == 0:
        return np.zeros(len(x))
    decade = np.floor(np.log10(masses)).astype(int)
    total = np.zeros(len(x))
    for d in np.unique(decade):
        sel = decade == d
        order = np.argsort(centres[sel], kind="stable")
        total += _real_part_class(x, centres[sel][order], masses[sel][order], h)
    return total


def band_peak_real(edge, delta, w, h):
    """Exact max of Re Z/g^2 on [-edge, 0]: Re Z is piecewise linear, so it suffices to
    evaluate at the endpoints and at the kernel breakpoints inside the band."""
    centres = np.concatenate([delta, -delta])
    masses = np.concatenate([w / delta, w / delta])
    br = np.concatenate([centres - h, centres, centres + h])
    br = br[(br > -edge) & (br < 0)]
    cands = np.unique(np.concatenate([[-edge, 0.0], br]))
    if len(centres) == 0:
        return 0.0
    vals = _real_part_sorted(cands, centres, masses, h)
    return float(max(vals.max(initial=0.0), 0.0))


def band_sampled_imag(edge, delta, w, h, witness):
    """Max |Im Z/g^2| on the frozen sampling: 129 equally spaced band points, in-band compact
    breakpoints and the witness (prereg 'response_resolution')."""
    pts = [np.linspace(-edge, 0, 129)]
    br = np.concatenate([delta - h, delta, delta + h, -delta - h, -delta, -delta + h])
    pts.append(br[(br > -edge) & (br < 0)])
    pts.append(np.array([witness]))
    nodes = np.unique(np.concatenate(pts))
    return float(np.abs(impedance_per_g2(nodes, delta, w, h).imag).max(initial=0.0))


def all_line_upper(beta, h, frob2, g):
    """Re Z <= (2 pi/h) beta sum_{n<m} p_n |F_nm|^2 <= pi beta ||F||_F^2 g^2 / h (Lambda = 1)."""
    return pi * beta * frob2 * g * g / h
