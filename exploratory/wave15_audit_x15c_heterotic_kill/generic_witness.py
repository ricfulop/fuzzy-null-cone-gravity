"""Finite-field generic-point witnesses for the monad (independent of Track 15C).

For a branch (n1, n2) this builds, over GF(p) with p = 1 mod 12:
  * the Z12-invariant anticanonical polynomial f = sum_l a_l f_l (random a_l);
  * the 35-parameter space of equivariant maps Phi (Phi_{pi(i)} = sigma(Phi_i));
  * the sub-family annihilating exactly the six Euler vectors of characters A;
and checks
  (W1) the annihilating family has dimension 11 (paper Sec. 3.3);
  (W2) h^0(X, F) = 6, i.e. Phi kills exactly the chosen Euler span (stability input);
  (W3) the map H^0(X, E(sum D)) -> H^0(X, O(2 sum D)) is onto (rank 312 mod f),
       so H^1(X, V_raw (x) L) = 0 and hence H^2(X, K_1) = 0 with
       K_1 = (V_raw (x) L)*;  together with H^1(K_1) = 0 (proved for every
       smooth member) this gives H^1(wedge^2 V_raw*) = H^1(Z, wedge^2 G*) exactly.

Lifting argument.  All matrices are reductions modulo a prime ideal over p of
matrices with entries in Z[zeta_12][a, x].  A rank r over GF(p) at one point
gives a nonzero r x r minor modulo that prime, hence a nonzero polynomial
minor over Z[zeta_12], hence rank >= r at a Zariski-generic complex point.
When the GF(p) rank already equals the maximal possible rank (W3), or the
characteristic-zero value is bounded above by the same number (W1: the paper's
count; W2: six Euler vectors always lie in the kernel), the equality holds
generically in characteristic zero.  The constraint matrix in W1 has the same
rank mod p as at generic characteristic-zero parameters (checked against the
expected 24), so the chosen GF(p) solution lifts to a characteristic-zero one.
"""

from __future__ import annotations

import random

import numpy as np

import x15c_core as core

P_DEFAULT = 2147483497  # prime, = 1 mod 12, below 2^31


def is_prime(n):
    if n < 2:
        return False
    i = 2
    while i * i <= n:
        if n % i == 0:
            return False
        i += 1
    return True


def zeta_mod(p):
    if (p - 1) % 12:
        raise ValueError("need p = 1 mod 12")
    for g in range(2, 200):
        z = pow(g, (p - 1) // 12, p)
        if all(pow(z, d, p) != 1 for d in (1, 2, 3, 4, 6)):
            return z
    raise AssertionError("no primitive 12th root found")


def rank_mod(mat, p):
    """Rank of an integer matrix modulo p (numpy int64, entries < 2^31)."""
    m = np.array(mat, dtype=np.int64) % p
    nr, nc = m.shape
    rk = 0
    for c in range(nc):
        if rk == nr:
            break
        nz = np.nonzero(m[rk:, c])[0]
        if nz.size == 0:
            continue
        piv = rk + int(nz[0])
        if piv != rk:
            m[[rk, piv]] = m[[piv, rk]]
        inv = pow(int(m[rk, c]), p - 2, p)
        m[rk] = (m[rk] * inv) % p
        col = m[:, c].copy()
        col[rk] = 0
        rows = np.nonzero(col)[0]
        if rows.size:
            m[rows] = (m[rows] - (col[rows, None] * m[rk][None, :]) % p) % p
        rk += 1
    return rk


def nullspace_mod(mat, p, ncols):
    m = np.array(mat, dtype=np.int64) % p
    nr = m.shape[0]
    pivots = []
    rk = 0
    for c in range(ncols):
        if rk == nr:
            break
        nz = np.nonzero(m[rk:, c])[0]
        if nz.size == 0:
            continue
        piv = rk + int(nz[0])
        if piv != rk:
            m[[rk, piv]] = m[[piv, rk]]
        inv = pow(int(m[rk, c]), p - 2, p)
        m[rk] = (m[rk] * inv) % p
        col = m[:, c].copy()
        col[rk] = 0
        rows = np.nonzero(col)[0]
        if rows.size:
            m[rows] = (m[rows] - (col[rows, None] * m[rk][None, :]) % p) % p
        pivots.append(c)
        rk += 1
    free = [c for c in range(ncols) if c not in pivots]
    basis = []
    for fc in free:
        v = [0] * ncols
        v[fc] = 1
        for r, pc in enumerate(pivots):
            v[pc] = int((-m[r, fc]) % p)
        basis.append(v)
    return basis


# ---------------------------------------------------------------------------
# Monomials of line bundles on Z
# ---------------------------------------------------------------------------

VS = core.rays4()


def monomials(cvec, box=5):
    """Exponent vectors of H^0(Z, O(sum c_i D_i)) via u in M with <u, v_i> + c_i >= 0."""
    out = []
    rng = range(-box, box + 1)
    for u0 in rng:
        for u1 in rng:
            for u2 in rng:
                for u3 in rng:
                    u = (u0, u1, u2, u3)
                    ex = tuple(sum(u[j] * VS[i][j] for j in range(4)) + cvec[i] for i in range(12))
                    if min(ex) >= 0:
                        out.append(ex)
    return sorted(out)


def sigma_exp(ex, pi):
    """g_*(prod z_i^{m_i}) = prod z_{pi(i)}^{m_i}."""
    out = [0] * 12
    for i, m in enumerate(ex):
        out[pi[i]] = m
    return tuple(out)


def add_exp(a, b):
    return tuple(x + y for x, y in zip(a, b))


class Witness:
    def __init__(self, n1, n2, p=P_DEFAULT, seed=12345):
        if not is_prime(p):
            raise ValueError("p must be prime")
        self.p = p
        self.z = zeta_mod(p)
        self.rng = random.Random(seed)
        self.pi = core.permutation_from_AN()
        self.cyc, self.pos = core.cycle_positions(self.pi)
        self.A = sorted(set(core.S8_EXPECTED) - {n1, n2})
        self.n1, self.n2 = n1, n2
        one = [1] * 12
        self.mon_L = monomials(one)
        self.mon_2L = monomials([2] * 12)
        self.idx_L = {m: k for k, m in enumerate(self.mon_L)}
        self.idx_2L = {m: k for k, m in enumerate(self.mon_2L)}
        self.mon_phi = {}
        self.mon_DL = {}
        for i in range(12):
            c = [1] * 12
            c[i] = 0
            self.mon_phi[i] = monomials(c)
            c2 = [1] * 12
            c2[i] = 2
            self.mon_DL[i] = monomials(c2)

    # -- invariant polynomial ------------------------------------------------
    def orbits_L(self):
        seen, orbits = set(), []
        for m in self.mon_L:
            if m in seen:
                continue
            orb = [m]
            cur = sigma_exp(m, self.pi)
            while cur != m:
                orb.append(cur)
                cur = sigma_exp(cur, self.pi)
            seen.update(orb)
            orbits.append(orb)
        return orbits

    def build_f(self):
        f = {}
        orbits = self.orbits_L()
        for orb in orbits:
            a = self.rng.randrange(1, self.p)
            for m in orb:
                f[m] = a
        return f, [len(o) for o in orbits]

    # -- equivariant Phi -------------------------------------------------------
    def phi_components(self, coeffs):
        """Phi_{c_k} = sigma^k(Phi_{c_0}) with Phi_{c_0} = sum coeffs[j] * mon_phi[c_0][j]."""
        c0 = self.cyc[0]
        comps = {c0: {m: coeffs[j] % self.p for j, m in enumerate(self.mon_phi[c0])}}
        cur = comps[c0]
        for k in range(1, 12):
            nxt = {sigma_exp(m, self.pi): v for m, v in cur.items()}
            comps[self.cyc[k]] = nxt
            cur = nxt
        # consistency: sigma^12 = identity and each component lives in the right bundle
        back = {sigma_exp(m, self.pi): v for m, v in cur.items()}
        if back != comps[c0]:
            raise AssertionError("sigma^12 != id on Phi")
        for i in range(12):
            allowed = set(self.mon_phi[i])
            if not set(comps[i]).issubset(allowed):
                raise AssertionError("Phi component in wrong bundle")
        return comps

    def euler_image_vector(self, comps, n):
        """Coefficient vector in H^0(Z, L) of sum_i (u_n)_i z_i Phi_i."""
        vec = [0] * len(self.mon_L)
        for i in range(12):
            coef = pow(self.z, (-n * self.pos[i]) % 12, self.p)
            for m, v in comps[i].items():
                mm = list(m)
                mm[i] += 1
                key = tuple(mm)
                vec[self.idx_L[key]] = (vec[self.idx_L[key]] + coef * v) % self.p
        return vec

    def modf(self, vec, f):
        """Project out the line spanned by f using the f_0 = prod z_i coordinate."""
        k0 = self.idx_L[tuple([1] * 12)]
        a0inv = pow(f[tuple([1] * 12)], self.p - 2, self.p)
        lam = vec[k0] * a0inv % self.p
        out = list(vec)
        for m, a in f.items():
            out[self.idx_L[m]] = (out[self.idx_L[m]] - lam * a) % self.p
        return out

    def annihilation_constraints(self, f, chars):
        nparam = len(self.mon_phi[self.cyc[0]])
        cols = []
        for j in range(nparam):
            e = [0] * nparam
            e[j] = 1
            comps = self.phi_components(e)
            col = []
            for n in chars:
                col.extend(self.modf(self.euler_image_vector(comps, n), f))
            cols.append(col)
        return [list(r) for r in zip(*cols)], nparam

    def run(self):
        f, orbit_lengths = self.build_f()
        cons, nparam = self.annihilation_constraints(f, self.A)
        cons_rank = rank_mod(cons, self.p)
        sol = nullspace_mod(cons, self.p, nparam)
        family_dim = len(sol)
        # random member of the annihilating family
        coeffs = [0] * nparam
        for v in sol:
            r = self.rng.randrange(1, self.p)
            coeffs = [(x + r * y) % self.p for x, y in zip(coeffs, v)]
        comps = self.phi_components(coeffs)
        # W2: kernel of H^0(X, E) = <z_i e_i> -> H^0(X, L)
        vecs = []
        for i in range(12):
            vec = [0] * len(self.mon_L)
            for m, v in comps[i].items():
                mm = list(m)
                mm[i] += 1
                vec[self.idx_L[tuple(mm)]] = (vec[self.idx_L[tuple(mm)]] + v) % self.p
            vecs.append(self.modf(vec, f))
        h0F = 12 - rank_mod(vecs, self.p)
        other = [self.modf(self.euler_image_vector(comps, n), f) for n in (self.n1, self.n2)]
        other_nonzero = [any(x % self.p for x in v) for v in other]
        # W3: H^0(Z, E(sum D)) -> H^0(Z, 2 sum D) / f H^0(Z, sum D)
        cols = []
        for i in range(12):
            for s in self.mon_DL[i]:
                col = [0] * len(self.mon_2L)
                for m, v in comps[i].items():
                    key = add_exp(m, s)
                    col[self.idx_2L[key]] = (col[self.idx_2L[key]] + v) % self.p
                cols.append(col)
        for s in self.mon_L:
            col = [0] * len(self.mon_2L)
            for m, a in f.items():
                key = add_exp(m, s)
                col[self.idx_2L[key]] = (col[self.idx_2L[key]] + a) % self.p
            cols.append(col)
        surj_rank = rank_mod(cols, self.p)
        return {
            "n1": self.n1,
            "n2": self.n2,
            "p": self.p,
            "h0_L_Z": len(self.mon_L),
            "h0_2L_Z": len(self.mon_2L),
            "h0_O(sumD - D_i)": len(self.mon_phi[0]),
            "h0_O(D_i + sumD)": len(self.mon_DL[0]),
            "invariant_orbit_lengths": sorted(orbit_lengths),
            "annihilation_constraint_rank": cons_rank,
            "equivariant_Phi_dim": nparam,
            "annihilating_family_dim": family_dim,
            "h0_X_F": h0F,
            "other_two_euler_vectors_not_killed": other_nonzero,
            "rank_onto_H0_2L_mod_f": surj_rank,
            "target_dim_Z": len(self.mon_2L),
            "h1_X_Vraw_tensor_L": len(self.mon_2L) - surj_rank,
        }


if __name__ == "__main__":
    import json
    import sys

    n1 = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    n2 = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    print(json.dumps(Witness(n1, n2).run(), indent=1))
