"""Task 3: global checks on the smooth compact lift (exact, pure Python on top of ring.py).

1. Cartan components. Restricted to Y4 the toric divisors over Sigma split as
       D_zA|Y = C0, e1|Y = A, e2|Y = A + Bc, e3|Y = Cc, e4|Y = Cc + C4, e5|Y = Bc + Dc,
       e6|Y = Dc + C6, e7|Y = C7
   (factorization of W^ on each e_k = 0, local_fibre.py), so every fibral component is the
   restriction of an ambient class. The Fig. 1 labels are read off from the computed
   intersection matrix int_Y C_i C_j D_a D_b = -A_ij (Sigma . D_a . D_b), A the affine E7 Cartan
   matrix, with C0 the affine node.
2. Euler number (route E1, ring.py) and the vertical half-squares of P0, B45, C45 by ambient
   integration; remainder half-square from the Sigma lattice; N_D3.
3. Shifted quantization: the exact pairings of x_vert = G_vert + c2(Y4)/2 with the integral
   ambient lattice L_amb = i^* H^4(V, Z) (all products of two Pic(V) basis divisors), plus
   the remainder, point-fibre and Cartan-over-curve surfaces. A non-integral pairing with an
   integral cycle certifies FAIL.
4. Verticality and transversality.
"""
from __future__ import annotations

import itertools
from fractions import Fraction as Fr

import fluxdata as FD
import ring

COMPONENTS = {
    "C0": {"zA": 1}, "A": {"e1": 1}, "Bc": {"e2": 1, "e1": -1}, "Cc": {"e3": 1},
    "C4": {"e4": 1, "e3": -1}, "Dc": {"e5": 1, "e2": -1, "e1": 1},
    "C6": {"e6": 1, "e5": -1, "e2": 1, "e1": -1}, "C7": {"e7": 1},
}
PULLBACK_ZA = {"zA": 1, "e1": 1, "e2": 1, "e3": 1, "e4": 1, "e5": 2, "e6": 2, "e7": 3}


class Lift:
    def __init__(self, lift="L1+", seed=22041):
        self.R = ring.YRing(lift, seed)
        self.lift = lift
        R = self.R
        self.base_names = [n for n in R.names if n not in ("x", "y", "z") and not (n.startswith("e") and n[1:].isdigit())]
        self.comp = {k: R.cls(v) for k, v in COMPONENTS.items()}
        self.chern = R.chern_y(4)
        self.c2 = ring.pdeg(self.chern, 2)
        self._labels = None

    # ------------------------------------------------------------------ helpers
    def lin(self, cls):
        return ring.linear(cls)

    def base_div(self, name):
        if name == "zA":
            return self.R.cls(PULLBACK_ZA)
        return self.R.D(name)

    def y4(self, *factors):
        """int_Y of a product of classes/polynomials (total degree 4)."""
        p = {(): 1}
        for f in factors:
            p = ring.pmul(p, f if isinstance(next(iter(f.keys()), ()), tuple) else self.lin(f), 6)
        return self.R.int_y(p)

    def sigma_gram(self):
        """M_ab = Sigma . D_a . D_b on B~ = int_Y Z . pi^*S . D_a . D_b (computed in V)."""
        R = self.R
        xz = ring.pmul(self.lin(R.D("x")), self.lin(R.D("z")), 2)
        out = []
        for a in FD.BASE_A:
            row = []
            for b in FD.BASE_A:
                p = ring.pmul(ring.pmul(xz, self.lin(self.base_div("zA")), 3), self.lin(self.base_div(a)), 4)
                p = ring.pmul(p, self.lin(self.base_div(b)), 5)
                row.append(R.int_v(ring.pmul(p, self.lin(R.B), 6)))
            out.append(row)
        return out

    # ------------------------------------------------------------------ Cartan labels
    def cartan_tensor(self):
        names = list(COMPONENTS)
        T = {}
        for i, j in itertools.combinations_with_replacement(names, 2):
            for a, b in itertools.combinations_with_replacement(FD.BASE_A, 2):
                val = self.y4(self.comp[i], self.comp[j], self.base_div(a), self.base_div(b))
                T[(i, j, a, b)] = T[(j, i, a, b)] = T[(i, j, b, a)] = T[(j, i, b, a)] = val
        return T

    def labels(self):
        """Fig. 1 labels from the intersection graph (computed, not assumed)."""
        if self._labels:
            return self._labels
        M = self.sigma_gram()
        T = self.cartan_tensor()
        names = list(COMPONENTS)
        # find (a, b) with M_ab != 0 and read the matrix
        a, b = next((a, b) for a in FD.BASE_A for b in FD.BASE_A if M[FD.BASE_A.index(a)][FD.BASE_A.index(b)])
        mab = M[FD.BASE_A.index(a)][FD.BASE_A.index(b)]
        K = {(i, j): Fr(-T[(i, j, a, b)], mab) for i in names for j in names}
        adj = {i: [j for j in names if j != i and K[(i, j)] == -1] for i in names}
        assert all(K[(i, i)] == 2 for i in names)
        assert all(K[(i, j)] in (0, -1) for i in names for j in names if i != j)
        # affine node C0 -> node 0; walk the length-3 arm 0-1-2 to the trivalent node 3
        lab = {"C0": 0}
        prev, cur = "C0", adj["C0"][0]
        k = 1
        while len(adj[cur]) == 2:
            lab[cur] = k
            nxt = [j for j in adj[cur] if j != prev][0]
            prev, cur = cur, nxt
            k += 1
        assert k == 3 and len(adj[cur]) == 3
        lab[cur] = 3
        tri = cur
        arms = []
        for j in adj[tri]:
            if j == prev:
                continue
            arm, p, c = [j], tri, j
            while len(adj[c]) == 2:
                nxt = [x for x in adj[c] if x != p][0]
                arm.append(nxt)
                p, c = c, nxt
            arms.append(arm)
        long_arm = max(arms, key=len)
        short_arm = min(arms, key=len)
        assert len(long_arm) == 3 and len(short_arm) == 1
        for k, j in enumerate(long_arm):
            lab[j] = 4 + k
        lab[short_arm[0]] = 7
        # full check against the affine Cartan matrix and all (a, b)
        inv = {v: k for k, v in lab.items()}
        aff = [[0] * 8 for _ in range(8)]
        for i in range(8):
            aff[i][i] = 2
        for p, q in FD.AFF_EDGES:
            aff[p][q] = aff[q][p] = -1
        ok = all(T[(inv[p], inv[q], x, y)] == -aff[p][q] * M[FD.BASE_A.index(x)][FD.BASE_A.index(y)]
                 for p in range(8) for q in range(8) for x in FD.BASE_A for y in FD.BASE_A)
        self._labels = {"labels": lab, "affine_check_all_ab": ok, "sigma_gram": M}
        return self._labels

    def cartan(self, i):
        inv = {v: k for k, v in self.labels()["labels"].items()}
        return self.comp[inv[i]]

    # ------------------------------------------------------------------ flux
    def g_vert(self, coset):
        phi = FD.flux_matrix(**FD.COSETS[coset])
        G = {}
        for i in range(7):
            ci = self.lin(self.cartan(i + 1))
            for a, name in enumerate(FD.BASE_A):
                if phi[i][a]:
                    G = ring.padd(G, {k: v * phi[i][a] for k, v in ring.pmul(ci, self.lin(self.base_div(name)), 2).items()})
        return G

    def half_square(self, coset):
        G = self.g_vert(coset)
        return Fr(self.R.int_y(ring.pmul(G, G, 4)), 2)

    def transversality(self, coset):
        G = self.g_vert(coset)
        R = self.R
        bad = []
        for a, b in itertools.combinations_with_replacement(self.base_names, 2):
            v = R.int_y(ring.pmul(ring.pmul(G, self.lin(self.base_div(a)), 3), self.lin(self.base_div(b)), 4))
            if v:
                bad.append(("DaDb", a, b, v))
        xz = ring.pmul(self.lin(R.D("x")), self.lin(R.D("z")), 2)
        for a in self.base_names:
            p = ring.pmul(ring.pmul(ring.pmul(G, self.lin(self.base_div(a)), 3), xz, 5), self.lin(R.B), 6)
            v = R.int_v(p)
            if v:
                bad.append(("ZDa", a, v))
        return bad

    # ------------------------------------------------------------------ quantization
    def lattice_products(self):
        b = self.R.basis
        return [(i, j) for i, j in itertools.combinations_with_replacement(b, 2)]

    def gram(self):
        prods = self.lattice_products()
        keys = [tuple(sorted(p)) for p in prods]
        n = len(keys)
        M = [[0] * n for _ in range(n)]
        for x in range(n):
            for y in range(x, n):
                M[x][y] = M[y][x] = self.R.quartic(tuple(sorted(keys[x] + keys[y])))
        return keys, M

    def pairings(self, poly):
        """int_Y poly . g for every lattice product g (exact Fractions)."""
        keys = [tuple(sorted(p)) for p in self.lattice_products()]
        return [self.R.int_y(ring.pmul(poly, {k: 1}, 4)) for k in keys]

    def x_vert(self, coset):
        return ring.padd(self.g_vert(coset), {k: Fr(v, 2) for k, v in self.c2.items()})


def coeff_vector(L, poly):
    """Coefficients of a degree-2 polynomial on the lattice products (exact Fractions)."""
    keys = [tuple(sorted(k)) for k in L.lattice_products()]
    pos = {k: i for i, k in enumerate(keys)}
    vec = [Fr(0)] * len(keys)
    for k, v in poly.items():
        if len(k) == 2:
            vec[pos[tuple(sorted(k))]] += Fr(v)
    return vec


def lattice_member(hnf_rows, w):
    """w in the Z-row span of a row Hermite normal form (exact reduction)."""
    w = list(w)
    for r in hnf_rows:
        p = next(j for j, x in enumerate(r) if x)
        if w[p] % r[p]:
            return False
        q = w[p] // r[p]
        if q:
            w = [a - q * b for a, b in zip(w, r)]
    return not any(w)


def membership(L, cosets=("P0", "B45", "C45"), extra=None):
    """Frozen rule C008: with Gram M of the lattice products g_k and x_vert = sum c_k g_k
    (c in Z/2), PASS iff M n = M c has an integer solution n, i.e. M c lies in the integer row
    lattice of M (row Hermite normal form, python-flint). extra: {label: x polynomial} for
    mutation controls."""
    import flint
    keys, M = L.gram()
    n = len(keys)
    Mf = flint.fmpz_mat(M)
    rank = int(Mf.rank())
    H = Mf.hnf()
    rows = [[int(H[i, j]) for j in range(n)] for i in range(H.nrows())]
    rows = [r for r in rows if any(r)]
    assert len(rows) == rank
    pivots = [next(j for j, x in enumerate(r) if x) for r in rows]
    assert pivots == sorted(pivots) and len(set(pivots)) == len(pivots)
    out = {"n_products": n, "gram_rank": rank, "hnf_pivot_values": sorted({abs(r[p]) for r, p in zip(rows, pivots)}),
           "distinct_quartic_integrals": len(L.R._quartic)}
    targets = {c: L.x_vert(c) for c in cosets}
    targets.update(extra or {})
    for c, xpoly in targets.items():
        vec = coeff_vector(L, xpoly)
        w = [sum(M[i][j] * vec[j] for j in range(n)) for i in range(n)]
        integral = all(Fr(x).denominator == 1 for x in w)
        member = integral and lattice_member(rows, [int(x) for x in w])
        out[c] = {"half_integral_coefficients": sum(1 for x in vec if Fr(x).denominator != 1),
                  "pairings_integral": integral, "member": bool(member)}
    return out


def fr(x):
    x = Fr(x)
    return str(x.numerator) if x.denominator == 1 else f"{x.numerator}/{x.denominator}"


if __name__ == "__main__":
    import sys
    import time
    t0 = time.process_time()
    Lf = Lift(sys.argv[1] if len(sys.argv) > 1 else "L1+")
    lab = Lf.labels()
    print("labels", lab["labels"], "affine check", lab["affine_check_all_ab"], "M", lab["sigma_gram"])
    chi, _ = Lf.R.euler()
    print("chi", chi)
    for c in FD.COSETS:
        hs = Lf.half_square(c)
        print(c, "half-square", hs, "transversality violations", Lf.transversality(c)[:3])
        xv = Lf.x_vert(c)
        pv = Lf.pairings(xv)
        nonint = [(k, fr(v)) for k, v in zip(Lf.lattice_products(), pv) if Fr(v).denominator != 1]
        print("   x_vert pairings non-integral:", len(nonint), nonint[:6])
    print("cpu", round(time.process_time() - t0, 1))
