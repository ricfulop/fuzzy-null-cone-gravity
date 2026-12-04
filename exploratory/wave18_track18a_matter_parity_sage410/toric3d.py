"""Exact intersection theory of smooth complete toric threefolds.

Input: rays v_1..v_n in Z^3 and the maximal cones (index triples).  The fan
must be complete and unimodular (every FRST of a 3D reflexive polytope is).

Computed exactly (Fractions / Python ints):
  * triple intersection numbers by Bott fixed-point localization
    (pattern of the Wave 16 X16A audit flux.py, commit 6a4e603, rewritten here
    for an arbitrary fan; no code from any excluded commit),
  * wall curves C_tau for every 2-cone tau (the torus-invariant curves), from
    the wall relation v_k + v_l + a v_i + b v_j = 0,
  * a Z-basis of Pic(B) (the rays outside one reference cone),
  * the quadratic form Q_ab = Kbar.D_a.D_b on that basis, Kbar^3, c1.c2.
"""
from __future__ import annotations

from fractions import Fraction as Fr
from itertools import combinations


def det3(a, b, c):
    return (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0]))


def inv3_int(cols):
    """Inverse of the integer matrix with the given columns (det +-1): rows m_i
    with <m_i, v_j> = delta_ij."""
    a, b, c = cols
    d = det3(a, b, c)
    assert abs(d) == 1, "cone is not unimodular"
    # rows of the inverse = cross products / det
    def cr(u, v):
        return (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0])
    return [tuple(x * d for x in cr(b, c)), tuple(x * d for x in cr(c, a)), tuple(x * d for x in cr(a, b))]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


class SmoothFan:
    def __init__(self, rays, cones, weight=(13, 37, 101)):
        self.rays = [tuple(int(x) for x in r) for r in rays]
        self.n = len(self.rays)
        self.cones = [tuple(sorted(c)) for c in cones]
        self.weight = weight
        self._check()
        self._localize()

    # ------------------------------------------------------------------
    def _check(self):
        faces = {}
        for c in self.cones:
            assert abs(det3(*[self.rays[i] for i in c])) == 1, ("non-unimodular cone", c)
            for f in combinations(c, 2):
                faces.setdefault(f, []).append(c)
        self.faces = faces
        for f, cl in faces.items():
            assert len(cl) == 2, ("2-face not shared by two cones", f)
            a, b = self.rays[f[0]], self.rays[f[1]]
            o = [[x for x in c if x not in f][0] for c in cl]
            s = [det3(a, b, self.rays[t]) for t in o]
            assert s[0] * s[1] < 0, ("cones on the same side of a wall", f)
        # Euler characteristic of the sphere triangulation
        assert self.n - len(faces) + len(self.cones) == 2

    def _localize(self):
        w = self.weight
        self.fixed = []
        for c in self.cones:
            ms = inv3_int([self.rays[i] for i in c])
            coords = {i: dot(m, w) for i, m in zip(c, ms)}
            assert all(coords.values()), "weight not generic"
            e = coords[c[0]] * coords[c[1]] * coords[c[2]]
            self.fixed.append((coords, e))

    def triple(self, a, b, c):
        s = Fr(0)
        for coords, e in self.fixed:
            if a in coords and b in coords and c in coords:
                s += Fr(coords[a] * coords[b] * coords[c], e)
        assert s.denominator == 1
        return int(s)

    def integrate_cubic(self, vecs):
        """int of prod of three divisors given as length-n coefficient vectors."""
        s = Fr(0)
        for coords, e in self.fixed:
            vals = []
            for v in vecs:
                vals.append(sum(v[i] * x for i, x in coords.items()))
            s += Fr(vals[0] * vals[1] * vals[2], e)
        assert s.denominator == 1
        return int(s)

    # ------------------------------------------------------------------
    def walls(self):
        """List of (tau, C) with C the length-n vector C.D_t (integers)."""
        out = []
        for f, cl in sorted(self.faces.items()):
            i, j = f
            k, l = [[x for x in c if x not in f][0] for c in cl]
            vi, vj, vk, vl = (self.rays[t] for t in (i, j, k, l))
            s = [vk[t] + vl[t] for t in range(3)]
            # solve s + a vi + b vj = 0 exactly: use two independent coordinates
            sol = None
            for (p, q) in ((0, 1), (0, 2), (1, 2)):
                d = vi[p] * vj[q] - vi[q] * vj[p]
                if d:
                    a = Fr(-(s[p] * vj[q] - s[q] * vj[p]), d)
                    b = Fr(-(vi[p] * s[q] - vi[q] * s[p]), d)
                    sol = (a, b)
                    break
            a, b = sol
            assert a.denominator == 1 and b.denominator == 1
            a, b = int(a), int(b)
            assert all(s[t] + a * vi[t] + b * vj[t] == 0 for t in range(3))
            C = [0] * self.n
            C[k] += 1
            C[l] += 1
            C[i] += a
            C[j] += b
            out.append((f, C))
        return out

    # ------------------------------------------------------------------
    def picard_basis(self, ref=None):
        """Rays outside a reference cone form a Z-basis of Pic.  Returns
        (basis indices, T) with T an n x len(basis) integer matrix expressing
        each D_t in the basis."""
        c0 = self.cones[0] if ref is None else ref
        basis = [t for t in range(self.n) if t not in c0]
        ms = inv3_int([self.rays[i] for i in c0])
        T = []
        for t in range(self.n):
            if t in basis:
                T.append([int(b == t) for b in basis])
            else:
                m = ms[c0.index(t)]
                T.append([-dot(m, self.rays[b]) for b in basis])
        return basis, T

    def to_basis(self, divvec, T):
        nb = len(T[0])
        return [sum(divvec[t] * T[t][b] for t in range(self.n)) for b in range(nb)]

    def kbar_vec(self):
        return [1] * self.n

    def quadratic_form(self, basis):
        """Q_ab = Kbar . D_a . D_b for a, b in the Pic basis (exact ints)."""
        nb = len(basis)
        Q = [[Fr(0)] * nb for _ in range(nb)]
        for coords, e in self.fixed:
            k = sum(coords.values())
            # basis divisor D_b restricted to this fixed point
            r = [coords.get(b, 0) for b in basis]
            for a in range(nb):
                if r[a] == 0:
                    continue
                for b in range(nb):
                    if r[b]:
                        Q[a][b] += Fr(k * r[a] * r[b], e)
        assert all(x.denominator == 1 for row in Q for x in row)
        return [[int(x) for x in row] for row in Q]

    def kbar3(self):
        K = self.kbar_vec()
        return self.integrate_cubic([K, K, K])

    def c1c2(self):
        # c2 = e2(D_i); c1.c2 = sum_{i<j} Kbar.D_i.D_j
        s = Fr(0)
        for coords, e in self.fixed:
            k = sum(coords.values())
            vals = list(coords.values())
            e2 = vals[0] * vals[1] + vals[0] * vals[2] + vals[1] * vals[2]
            s += Fr(k * e2, e)
        assert s.denominator == 1
        return int(s)

    def kbar2_D(self):
        K = self.kbar_vec()
        out = []
        for t in range(self.n):
            e = [0] * self.n
            e[t] = 1
            out.append(self.integrate_cubic([K, K, e]))
        return out
