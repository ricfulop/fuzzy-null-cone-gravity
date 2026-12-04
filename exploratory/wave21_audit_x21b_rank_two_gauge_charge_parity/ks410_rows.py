"""I x A rows at the IA, Y = (0, -1/2) tree-equality face on the tau_* hit base KS410_T2.

A row is (W2, W3, alpha, beta) with W2 = W3 = W nef; the eight residual coefficient classes
  b0 = Kbar + a - b - 2W, b1 = Kbar, b2 = Kbar - a + b, c1 = Kbar - a, c2 = Kbar - b - W,
  d0 = Kbar + a - 2W,    d1 = Kbar + b, d2 = Kbar + a + b - 2W
must have sections (exact lattice-point test).  Tree equality v(W2) = v(W3), v(b_YY) = 5/6 v(W)
with b_YY = Kbar - a/2 - W3/6 reduces to (Kbar + c1 - 2W) . J^2 = 0 for some ample J; existence is
certified by two exact ample J with opposite signs (intermediate value theorem on the segment,
which stays ample).  Safety screen: a toric divisor in the fixed part of two coefficients whose
joint vanishing makes the discriminant vanish (nonminimal.orders_at: exactly the singlet pairs
(b0,c2), (b2,c1), (c1,c2)) would put an I2 fibre over a divisor, so such rows are rejected.
"""
import itertools
import json
from fractions import Fraction as Fr
from functools import lru_cache

import numpy as np

from nonminimal import SYM, model_fg, orders_at, weierstrass
from toric import ks410

NAMES = ("b0", "b1", "b2", "c1", "c2", "d0", "d1", "d2")


def residuals(K, W, a, b):
    return {"b0": K + a - b - 2 * W, "b1": K, "b2": K - a + b, "c1": K - a, "c2": K - b - W,
            "d0": K + a - 2 * W, "d1": K + b, "d2": K + a + b - 2 * W}


class Searcher:
    def __init__(self, n_ample=3000, seed=3):
        self.t = t = ks410()
        self.K = np.array(t.kbar_vec)
        self.walls = np.array([[int(x) for x in c] for c in t.wall_curves().values()])
        nb = 6
        kap = np.zeros((nb, nb, nb))
        for i, j, k in itertools.product(range(nb), repeat=3):
            kap[i, j, k] = float(t.kappa_all[tuple(sorted((t.basis[i], t.basis[j], t.basis[k])))])
        self.kap = kap
        rng = np.random.default_rng(seed)
        amp = []
        while len(amp) < n_ample:
            v = rng.integers(-4, 12, size=6)
            if (self.walls @ v > 0).all():
                amp.append(v)
        self.amp = np.array(amp)
        self.Q = np.einsum("ijk,nj,nk->ni", kap, self.amp.astype(float), self.amp.astype(float))
        g = np.arange(-14, 15)
        M = np.stack(np.meshgrid(g, g, g, indexing="ij"), axis=-1).reshape(-1, 3)
        self.MV = M @ np.array(t.points).T
        f, gg = weierstrass()
        self.fm, self.gm = model_fg("IA", f, gg)
        self.sym = {str(s): s for s in SYM}

    def nef(self, v):
        return bool((self.walls @ v >= 0).all())

    @lru_cache(None)
    def fixed(self, cls):
        """(fixed multiplicities per ray, h0) or None if no sections."""
        a = np.zeros(self.t.n, dtype=int)
        for j, b in enumerate(self.t.basis):
            a[b] = cls[j]
        vals = self.MV + a[None, :]
        ok = (vals >= 0).all(axis=1)
        if not ok.any():
            return None
        pts = vals[ok]
        assert (np.abs(pts) < 40).all()
        return tuple(int(x) for x in pts.min(axis=0)), int(ok.sum())

    @lru_cache(None)
    def disc_vanishes(self, names):
        return orders_at(self.fm, self.gm, tuple(self.sym[n] for n in names))[2] > 0

    def effective_classes(self, weight=9):
        rays = [np.array(self.t.ray_in_basis[r]) for r in range(self.t.n)]
        eff = {tuple([0] * 6)}
        front = set(eff)
        for _ in range(weight):
            new = set()
            for v in front:
                for r in rays:
                    w = tuple(int(x) for x in np.array(v) + r)
                    if w not in eff:
                        new.add(w)
            eff |= new
            front = new
        return eff

    def safe(self, res):
        fx = {k: self.fixed(tuple(int(x) for x in v)) for k, v in res.items()}
        if any(v is None for v in fx.values()):
            return None
        for rho in range(self.t.n):
            sh = tuple(sorted(k for k, v in fx.items() if v[0][rho] > 0))
            if len(sh) >= 2 and self.disc_vanishes(sh):
                return None
        return fx

    def search(self, beta_box=2, max_rows=400):
        K, Q = self.K, self.Q
        vK = Q @ K
        eff = self.effective_classes()
        E = np.array(sorted(eff))
        QE = Q @ E.T                                    # (n_ample, n_eff)
        rows = []
        nefW = [np.array(v) for v in itertools.product(range(-2, 4), repeat=6)
                if any(v) and self.nef(np.array(v))]
        betas = [np.zeros(6, dtype=int)] + [np.array(v) for v in itertools.product(range(-beta_box, beta_box + 1), repeat=6) if any(v)]
        for W in nefW:
            r = (Q @ W) / vK
            if r.max() < 0.5 or r.min() > 0.75:
                continue
            base = (Q @ (K - 2 * W))[:, None] + QE        # (Kbar + c1 - 2W).J^2 for c1 = E
            change = (base.min(axis=0) <= 0) & (base.max(axis=0) >= 0)
            for idx in np.where(change)[0]:
                C = E[idx]
                a = K - C
                if tuple(int(x) for x in K + a - 2 * W) not in eff:
                    continue
                for b in betas:
                    res = residuals(K, W, a, b)
                    if any(tuple(int(x) for x in v) not in eff for v in res.values()):
                        continue
                    fx = self.safe(res)
                    if fx is None:
                        continue
                    col = base[:, idx]
                    ineg, ipos = int(col.argmin()), int(col.argmax())
                    rows.append({"W2": W.tolist(), "W3": W.tolist(), "alpha": a.tolist(), "beta": b.tolist(),
                                 "fixed": {k: [rho for rho in range(self.t.n) if v[0][rho] > 0]
                                           for k, v in fx.items() if any(v[0])},
                                 "nonnef": [k for k, v in res.items() if not self.nef(v)],
                                 "h0": {k: v[1] for k, v in fx.items()},
                                 "J_neg": self.amp[ineg].tolist(), "J_pos": self.amp[ipos].tolist()})
                    break
                if len(rows) >= max_rows:
                    return rows
        return rows

    # -------------------------------------------------------------- exact certificate for a row
    def certify(self, row):
        t = self.t
        K = list(t.kbar_vec)
        W, a = row["W3"], row["alpha"]
        c1 = [k - x for k, x in zip(K, a)]
        f = [k + c - 2 * w for k, c, w in zip(K, c1, W)]
        Jn, Jp = row["J_neg"], row["J_pos"]
        vn, vp = t.triple(f, Jn, Jn), t.triple(f, Jp, Jp)
        return {"f_class": f, "f_at_J_neg": str(vn), "f_at_J_pos": str(vp),
                "J_neg_ample": t.is_ample(Jn), "J_pos_ample": t.is_ample(Jp),
                "sign_change": (vn <= 0 <= vp) or (vp <= 0 <= vn)}


def physical(s, row):
    """Loci the IA survivor needs: T2 = {c1 = 0} on W3 (u^c), D1 = {c2 = 0} on W2 (L),
    S5 = {c1 = c2 = 0} (e^c); each must be a nonempty curve (degree against an ample J > 0)."""
    t = s.t
    K = list(t.kbar_vec)
    W2, W3, a, b = row["W2"], row["W3"], row["alpha"], row["beta"]
    c1 = [k - x for k, x in zip(K, a)]
    c2 = [k - y - w for k, y, w in zip(K, b, W3)]
    J = row["J_pos"]
    deg = {"T2": t.triple(c1, W3, J), "D1": t.triple(c2, W2, J), "S5": t.triple(c1, c2, J),
           "Q": t.triple(W2, W3, J)}
    return {k: str(v) for k, v in deg.items()}, all(v > 0 for v in deg.values())


if __name__ == "__main__":
    import sys
    s = Searcher()
    rows = s.search()
    out = []
    for r in rows:
        deg, ok = physical(s, r)
        out.append({**r, "certificate": {k: (str(v) if not isinstance(v, (bool, list)) else v)
                                          for k, v in s.certify(r).items()},
                    "curve_degrees_at_J_pos": deg, "survivor_loci_nonempty": ok})
    print(len(out), "safe rows;", sum(r["survivor_loci_nonempty"] for r in out), "with T2, D1, S5, Q nonempty")
    if len(sys.argv) > 1:
        with open(sys.argv[1], "w") as fh:
            json.dump(out, fh, indent=1, allow_nan=False)
