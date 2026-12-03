"""Audit X19E probe 4: the probe-visible excluded edge of the pair-triple lift, own code.

Lift (X18E/19E declaration): N = 32, B = 6, g = 0.08, probe Z_p = Z(2,1) at cost 3;
pairs (F_a, Z_b) with nonzero vertex and cost <= B_ext; the interaction
A = sum v_ab a^dag_{F,a} a^dag_{Z,b} a_{Z,p} lifts each pair F_i Z_p to triples
{F_i, F_a, Z_b} (bosonic factor sqrt 2 when a = i). At B = 6 every pair and triple is in Q.

Algorithm (different from X18E's brentq on the condensed Schur minimum): the edge is the
largest z below every triple energy at which the Schur complement S(z) on the lifted
pairs stops being positive definite (Sylvester inertia). Bisection uses Cholesky success.
The pair table and angular factors come from the auditor's own Wigner code.
"""

from math import sqrt

import numpy as np

from benchmark_own import angular, scalar_cost, shear_cost

RANK, G, PROBE_COST = 32, 0.08, 3.0


def mode_arrays(rank, cutoff, scalar):
    js, ks, es = [], [], []
    for j in range(2, rank):
        for k in range(1, int(cutoff) + 1):
            e = float(scalar_cost(j, k) if scalar else shear_cost(j, k))
            if e <= cutoff + 1e-12:
                js.append(j)
                ks.append(k)
                es.append(e)
    return np.array(js), np.array(ks), np.array(es)


class Lift:
    def __init__(self, cutoff, rank=RANK, include_dark=False):
        self.cutoff = cutoff
        fj, fk, fe = mode_arrays(rank, cutoff, True)
        zj, zk, ze = mode_arrays(rank, cutoff, False)
        self.fe, self.ze = fe, ze
        jmax = rank - 1
        ang = np.zeros((jmax + 1, jmax + 1))
        for a in range(2, jmax + 1):
            for b in range(max(2, a - 2), min(jmax, a + 2) + 1):
                ang[a, b] = angular(rank, 2, a, b)
        self.ang = ang
        # all pairs with nonzero vertex and cost <= cutoff
        pf, pz, pe, pv = [], [], [], []
        for ia in range(len(fe)):
            room = cutoff - fe[ia]
            sel = np.flatnonzero((ze <= room + 1e-12) & (ang[fj[ia], zj] > 1e-12))
            if len(sel):
                pf.append(np.full(len(sel), ia))
                pz.append(sel)
                pe.append(fe[ia] + ze[sel])
                pv.append(ang[fj[ia], zj[sel]] * np.sqrt(fk[ia] * zk[sel] / (fe[ia] * ze[sel])))
        self.pf = np.concatenate(pf)
        self.pz = np.concatenate(pz)
        self.pe = np.concatenate(pe)
        self.pv = np.concatenate(pv)
        p = int(np.flatnonzero((zj == 2) & (zk == 1))[0])
        self.p = p
        # vertex lookup v(a, b) for pairs that exist
        self.vdict = {(int(a), int(b)): float(v) for a, b, v in zip(self.pf, self.pz, self.pv)}
        # lifted pairs F_i Z_p (bright: v_ip != 0; dark ones optional)
        if include_dark:
            cand = np.flatnonzero(fe + ze[p] <= cutoff + 1e-12)
        else:
            cand = np.array(sorted(a for (a, b) in self.vdict if b == p))
        self.active = cand
        self.bright = np.array([self.vdict.get((int(i), p), 0.0) for i in cand])
        self.diag = fe[cand] + ze[p]
        # per-active-pair triple lists: created pair (a, b) with fe[i] + pe <= cutoff
        self.rows = []
        for i in cand:
            sel = np.flatnonzero(self.pe + fe[i] <= cutoff + 1e-12)
            boson = np.where(self.pf[sel] == i, 2.0, 1.0)
            self.rows.append((self.pe[sel] + fe[i], self.pv[sel] ** 2 * boson))
        # shared triples {F_i, F_j, Z_b}, i != j both lifted: couplings v_jb (from i), v_ib (from j)
        pos = {int(i): n for n, i in enumerate(cand)}
        by_b = {}
        for (a, b), v in self.vdict.items():
            if a in pos:
                by_b.setdefault(b, []).append((a, v))
        si, sj, se, sw = [], [], [], []
        for b, lst in by_b.items():
            for x in range(len(lst)):
                for y in range(x + 1, len(lst)):
                    (ai, vi), (aj, vj) = lst[x], lst[y]
                    e = fe[ai] + fe[aj] + ze[b]
                    if e <= cutoff + 1e-12:
                        si.append(pos[ai])
                        sj.append(pos[aj])
                        se.append(e)
                        sw.append(vi * vj)
        self.si, self.sj = np.array(si, dtype=int), np.array(sj, dtype=int)
        self.se, self.sw = np.array(se), np.array(sw)
        self.min_triple = min([r[0].min() for r in self.rows if len(r[0])] + ([self.se.min()] if len(self.se) else []))

    def schur(self, z, power=1, g=G):
        n = len(self.active)
        d = np.array([np.sum(w / (e - z) ** power) for e, w in self.rows])
        c = np.zeros((n, n))
        np.add.at(c, (self.si, self.sj), self.sw / (self.se - z) ** power)
        m = np.diag(d) + c + c.T
        if power == 1:
            return np.diag(self.diag - z) - g * g * m
        return m

    def positive(self, z):
        try:
            np.linalg.cholesky(self.schur(z))
            return True
        except np.linalg.LinAlgError:
            return False

    def edge(self, g=G):
        hi = min(self.min_triple, self.diag.min()) - 1e-9
        lo = -10.0
        while not self.positive(lo):
            lo *= 2
        if self.positive(hi):
            return float(hi), None
        for _ in range(80):
            mid = (lo + hi) / 2
            if self.positive(mid):
                lo = mid
            else:
                hi = mid
            if hi - lo < 1e-13:
                break
        z0 = (lo + hi) / 2
        w, vec = np.linalg.eigh(self.schur(z0))
        x = vec[:, 0]
        norm2 = 1 + g * g * x @ self.schur(z0, power=2) @ x
        residue = float((g * (self.bright @ x)) ** 2 / norm2)
        return float(z0), residue

    def direct(self, g=G):
        """Full matrix of the lifted block (small cutoffs only)."""
        n = len(self.active)
        keys, cols = {}, []
        ent = []
        for r, i in enumerate(self.active):
            sel = np.flatnonzero(self.pe + self.fe[i] <= self.cutoff + 1e-12)
            for t in sel:
                a, b = int(self.pf[t]), int(self.pz[t])
                key = (min(a, int(i)), max(a, int(i)), b)
                if key not in keys:
                    keys[key] = len(keys)
                    cols.append(self.fe[a] + self.fe[i] + self.ze[b])
                amp = self.pv[t] * (sqrt(2) if a == i else 1.0)
                ent.append((r, n + keys[key], amp))
        dim = n + len(keys)
        h = np.zeros((dim, dim))
        h[np.arange(n), np.arange(n)] = self.diag
        h[np.arange(n, dim), np.arange(n, dim)] = cols
        for r, c, amp in ent:
            h[r, c] += g * amp
            h[c, r] += g * amp
        e, v = np.linalg.eigh(h)
        residue = float((g * (self.bright @ v[:n, 0])) ** 2)
        return dim, float(e[0]), residue


def vacuum_pair_uv(cutoff, rank=RANK, nu=-1.0, g=G, e_p=3.0):
    """Bare vacuum-pair source control: chi(0) = -2 sum w/E and the once-subtracted
    reactive term sum 2 w nu / (E (nu^2 - E^2)), w = (e_p/2) (g v)^2 over pairs E > 6."""
    lift = Lift.__new__(Lift)
    fj, fk, fe = mode_arrays(rank, cutoff, True)
    zj, zk, ze = mode_arrays(rank, cutoff, False)
    chi0, sub = 0.0, 0.0
    cache = {}
    for ia in range(len(fe)):
        room = cutoff - fe[ia]
        for b in np.flatnonzero(ze <= room + 1e-12):
            key = (int(fj[ia]), int(zj[b]))
            if key not in cache:
                cache[key] = angular(rank, 2, *key) if abs(key[0] - key[1]) <= 2 else 0.0
            c = cache[key]
            if c <= 1e-12:
                continue
            e = fe[ia] + ze[b]
            if e <= 6:
                continue
            w = e_p / 2 * (g * c) ** 2 * fk[ia] * zk[b] / (fe[ia] * ze[b])
            chi0 += -2 * w / e
            sub += 2 * w * nu / (e * (nu * nu - e * e))
    del lift
    return chi0, sub


def star_shift(K, rank=RANK, g=G, fi=(2, 1)):
    """M1 star: Schur shift on the pair F_i Z_p from its triples with created radial
    indices k_a, k_b in [K, 2K] in the j = 2, 2 channel, evaluated at z = pair energy.
    M1 predicts |shift| >= C g^2 K."""
    from benchmark_own import scalar_cost as sc, shear_cost as zc
    c = angular(rank, 2, 2, 2)
    ei = float(sc(*fi)) + float(zc(2, 1))
    total = 0.0
    for ka in range(K, 2 * K + 1):
        ea = float(sc(2, ka))
        for kb in range(K, 2 * K + 1):
            eb = float(zc(2, kb))
            v2 = c * c * ka * kb / (ea * eb)
            total += v2 / (float(sc(*fi)) + ea + eb - ei)
    return g * g * total, c
