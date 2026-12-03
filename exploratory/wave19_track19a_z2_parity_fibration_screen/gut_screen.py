"""Wave 19 Track 19A: screen of the GUT-derived SU(5) x Z2 (tau_{4,1}) entry on the
tau_* hit bases and on P3 (own code; base data read from 17B via x18a_ring.load_base).

tau_{4,1} (Mayrhofer-Palti-Till-Weigand 1408.6831 sec. 4; Garcia-Etxebarria-Grimm-Keitel
1408.6448): P112 quartic w^2 + b0 u^2 w + b1 uvw + b2 v^2 w + c0 u^4 + ... + c4 v^4 with
vanishing orders over S: b0:1, c0:3, c1..c4:2, b1, b2:0.  With a free class L:
  [b_j] = Kbar + (1-j) L, [c_k] = 2 Kbar + (2-k) L, [d] = [coefficient] - ord S.
Checks performed here:
  (1) hypercharge-flux lemma for every toric GUT divisor S = D_s: the Gram matrix
      G_jk = D_s.D_j.D_k over the neighbours j,k of s has rank n_nbrs - 2 = rk Pic(S),
      so iota^* Pic(B) -> Pic(S) is onto and ker iota_* = 0 (no hypercharge flux; toric S is
      simply connected, so no Wilson line either);
  (2) anticanonical nefness of each hit base (Kbar . C >= 0 on all torus-invariant curves);
  (3) flatness-versus-Z2 lemma: the non-flat locus S . {b1 = 0} . {b2 = 0} has class
      S . Kbar . X with X = Kbar - L, while c4 != 0 (Z2 not enhanced to U(1)) needs X - S
      effective; S . Kbar . X = Kbar . S^2 + S . Kbar . (X - S) with both terms >= 0 for nef
      S and Kbar, so flatness forces Kbar . S^2 = 0.  Khovanskii-Teissier log-concavity
      (Kbar . S^2)^2 >= S^3 (Kbar^2 . S) with Kbar^2 . S > 0 (listed for every nef class in a
      box) then gives S^3 = 0; the scan checks that every such primitive class has S^2 = 0
      numerically (S is a fibre of a toric fibration over P1) and iota^* onto Pic(S);
  (4) the P3 table of allowed (s, l) with all coefficient classes effective and the
      non-flat count 4 s (4 - l).
"""
from fractions import Fraction as Fr
from itertools import combinations, product

import x18a_ring as R


def tau41_classes(K, Lc, S):
    """Return {name: class} as linear functions given callables on class vectors."""
    return {
        "b0": K + Lc - S, "b1": K, "b2": K - Lc,
        "c0": 2 * K + 2 * Lc - 3 * S, "c1": 2 * K + Lc - 2 * S, "c2": 2 * K - 2 * S,
        "c3": 2 * K - Lc - 2 * S, "c4": 2 * K - 2 * Lc - 2 * S,
    }


def p3_table(smax=4):
    rows = []
    for s in range(1, smax + 1):
        for l in range(-12, 13):
            cl = tau41_classes(4, l, s)
            if all(v >= 0 for v in cl.values()):
                rows.append({"s": s, "l": l, "nonflat_points": s * 4 * (4 - l),
                             "classes": cl})
    return rows


def rank_q(M):
    M = [[Fr(x) for x in row] for row in M]
    r = 0
    rows, cols = len(M), len(M[0]) if M else 0
    for c in range(cols):
        p = next((i for i in range(r, rows) if M[i][c] != 0), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        for i in range(rows):
            if i != r and M[i][c] != 0:
                f = M[i][c] / M[r][c]
                M[i] = [a - f * b for a, b in zip(M[i], M[r])]
        r += 1
    return r


class Base:
    def __init__(self, index):
        rays, cones, row = R.load_base(index)
        self.row = row
        self.name = row["name"]
        self.fan = R.Fan({i: tuple(v) for i, v in enumerate(rays)}, cones)
        self.fan.check()
        self.n = len(rays)
        self.rays = rays
        self.two_cones = sorted({tuple(sorted(f)) for f in self.fan.faces if len(f) == 2})

    def tri(self, a, b, c):
        """Triple intersection of divisors given as coefficient vectors over rays."""
        tot = Fr(0)
        for i, x in enumerate(a):
            if not x:
                continue
            for j, y in enumerate(b):
                if not y:
                    continue
                for k, z in enumerate(c):
                    if z:
                        tot += x * y * z * self.fan.intnum(tuple(sorted((i, j, k))))
        return tot

    def unit(self, i):
        return tuple(int(j == i) for j in range(self.n))

    @property
    def Kbar(self):
        return tuple(1 for _ in range(self.n))

    def curve_degree(self, D, tc):
        """D . C for the torus-invariant curve C of the 2-cone tc."""
        return self.tri(D, self.unit(tc[0]), self.unit(tc[1]))

    def is_nef(self, D):
        return all(self.curve_degree(D, tc) >= 0 for tc in self.two_cones)

    def toric_lemma(self):
        out = []
        for s in range(self.n):
            nb = sorted(j for j in range(self.n) if j != s and frozenset((s, j)) in self.fan.faces)
            G = [[self.fan.intnum(tuple(sorted((s, j, k)))) for k in nb] for j in nb]
            rk = rank_q(G)
            out.append({"divisor": s, "n_neighbours": len(nb), "gram_rank": rk,
                        "rank_Pic_S": len(nb) - 2, "ker_iota_star_zero": rk == len(nb) - 2,
                        "Kbar2_S": int(self.tri(self.Kbar, self.Kbar, self.unit(s)))})
        return out

    def kbar_nef(self):
        degs = [self.curve_degree(self.Kbar, tc) for tc in self.two_cones]
        return min(degs), sum(1 for d in degs if d == 0)

    def nef_box_scan(self, amax=2):
        """All nef classes sum a_i D_i, a in {0..amax}^n (deduplicated by curve degrees),
        with S^3, Kbar.S^2 and Kbar^2.S."""
        seen = {}
        for a in product(range(amax + 1), repeat=self.n):
            if not any(a):
                continue
            key = tuple(self.curve_degree(a, tc) for tc in self.two_cones)
            if key in seen or any(k < 0 for k in key):
                continue
            seen[key] = a
        out = []
        for key, a in seen.items():
            S3 = self.tri(a, a, a)
            out.append({"a": a, "S3": int(S3), "KS2": int(self.tri(self.Kbar, a, a)),
                        "K2S": int(self.tri(self.Kbar, self.Kbar, a))})
        return out

    def c2_dot(self, D):
        """c2(B) . D with c2 = sum over 2-cones D_i D_j (smooth complete toric)."""
        return sum(self.tri(self.unit(i), self.unit(j), D) for i, j in self.two_cones)

    def surface_data(self, a):
        """chi(S) = (c2 - Kbar S + S^2) S, b2 = chi - 2 (b1 = 0), rank of iota^* Pic(B)."""
        chi = self.c2_dot(a) - self.tri(self.Kbar, a, a) + self.tri(a, a, a)
        G = [[self.tri(a, self.unit(j), self.unit(k)) for k in range(self.n)] for j in range(self.n)]
        rk = rank_q(G)
        sq = [self.tri(a, a, self.unit(k)) for k in range(self.n)]
        from math import gcd
        g = 0
        for tc in self.two_cones:
            g = gcd(g, int(self.curve_degree(a, tc)))
        return {"chi": int(chi), "b2": int(chi) - 2, "rank_image": rk,
                "iota_star_onto": rk == int(chi) - 2, "S_squared_zero": all(x == 0 for x in sq),
                "primitive": g == 1}


def run():
    res = {"p3": p3_table()}
    res["bases"] = []
    for idx in (356, 410, 420):
        B = Base(idx)
        kmin, kzero = B.kbar_nef()
        scan = B.nef_box_scan()
        res["bases"].append({
            "name": B.name, "index": idx, "Kbar3": int(B.tri(B.Kbar, B.Kbar, B.Kbar)),
            "Kbar_min_curve_degree": int(kmin), "Kbar_trivial_curves": kzero,
            "toric_lemma": B.toric_lemma(), "n_nef_classes_scanned": len(scan),
            "min_K2S_nef": min(x["K2S"] for x in scan),
            "n_nef_big": sum(1 for x in scan if x["S3"] > 0),
            "min_K2S_nef_big": min(x["K2S"] for x in scan if x["S3"] > 0),
            "nef_K2S_zero": [x for x in scan if x["K2S"] == 0],
            "nef_KS2_zero": [dict(x, **B.surface_data(x["a"])) for x in scan if x["KS2"] == 0],
        })
        row = res["bases"][-1]
        prim = [x for x in row["nef_KS2_zero"] if x["primitive"]]
        row["flat_compatible_primitive"] = prim
        row["flat_compatible_all_fibres_onto"] = all(x["S_squared_zero"] and x["S3"] == 0 and x["iota_star_onto"]
                                                     for x in prim)
        row["nonprimitive_are_multiples"] = all(not x["primitive"] for x in row["nef_KS2_zero"] if x not in prim)
    return res


if __name__ == "__main__":
    r = run()
    for row in r["p3"]:
        print("P3", row["s"], row["l"], row["nonflat_points"])
    for b in r["bases"]:
        print(b["name"], "Kbar3", b["Kbar3"], "Kbar min deg", b["Kbar_min_curve_degree"], "zero", b["Kbar_trivial_curves"],
              "nef scanned", b["n_nef_classes_scanned"], "big", b["n_nef_big"], "min K2S", b["min_K2S_nef"],
              "min K2S big", b["min_K2S_nef_big"], "K2S=0:", [(x["a"], x["S3"], x["KS2"]) for x in b["nef_K2S_zero"]])
        print("   flat-compatible primitive nef classes:", [(x["a"], x["chi"], x["rank_image"], x["iota_star_onto"]) for x in b["flat_compatible_primitive"]], "all fibres onto:", b["flat_compatible_all_fibres_onto"])
        print("   toric lemma all ker=0:", all(t["ker_iota_star_zero"] for t in b["toric_lemma"]),
              [(t["divisor"], t["n_neighbours"], t["gram_rank"]) for t in b["toric_lemma"]])
