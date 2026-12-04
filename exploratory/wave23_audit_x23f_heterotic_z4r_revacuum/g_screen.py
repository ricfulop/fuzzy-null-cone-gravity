"""Vacuum-independent C2 screen over every remnant element of X23D's group.

Any vacuum (any support, any components, D-flat or not) that keeps a remnant
g = (e, u) has a stabiliser containing g, so its allowed Higgs and triplet mass
entries are a subset of the g-allowed entries:
    entry a*b allowed by g  <=>  e.(geo_a + geo_b - W)/N + (pab_a + pab_b).u = 0 mod 1.
C2 (exactly one light Higgs pair, no light colour triplet) needs a g-allowed
partial matching of size 5 in the 6x6 Higgs block and a perfect matching in the
3x3 triplet block, all allowed by ONE g with the prescribed matter and light-Higgs
phases. This module decides, exactly, for every discrete part e and all Cartan
lifts u at once (integer left-kernel test), whether such a g exists.
"""
import json
import sys
from itertools import permutations, product

import numpy as np

import couplings as C
import exact as X
import s1_phases as P
import spectrum as S

MULT = np.array([1, 1, 1, 2, 2, 2, 2, 2, 2], dtype=np.int64)


class Screen:
    def __init__(self, kind):
        self.kind = kind
        self.fields = S.build()["fields"]
        self.E = np.array([e for e in product(range(4), range(4), range(4), *([range(2)] * 6))
                           if P.theta_ok(kind, e)], dtype=np.int64)
        self.base = []
        for m in S.MATTER:
            self.base.append((list(self.fields[m]["pab"]), int(4 * P.PRESCRIBED[kind]), S.geo(self.fields[m])))
        for h in S.LIGHT_HIGGS:
            self.base.append((list(self.fields[h]["pab"]), 0, S.geo(self.fields[h])))
        self.cache = {}

    def entry_row(self, a, b):
        g = [x + y - w for x, y, w in zip(S.geo(self.fields[a]), S.geo(self.fields[b]), C.W_CHARACTER)]
        return (list(C.ext_weight(self.fields, a, b)), 0, tuple(g))

    def mask(self, rows):
        """Boolean array over discrete parts: is rows.u = target - e.geo/N (mod 1) solvable?"""
        A = [r for r, _, _ in rows]
        K = X.left_kernel(A)
        if not K:
            return np.ones(len(self.E), dtype=bool)
        Km = np.array([[y % 4 for y in k] for k in K], dtype=np.int64)
        cols = []
        for _, t4, g in rows:
            gv = np.array(g, dtype=np.int64) * MULT
            cols.append((t4 - self.E.dot(gv)) % 4)
        B = np.stack(cols, axis=1)
        return ((B.dot(Km.T)) % 4 == 0).all(axis=1)

    def run(self):
        hb, hh = C.HIGGS_BAR, C.HIGGS
        db, dd = C.DBAR, C.DEL
        base_mask = self.mask(self.base)
        single = {}
        for a in hb + db:
            for b in (hh if a in hb else dd):
                single[(a, b)] = self.mask(self.base + [self.entry_row(a, b)]) & base_mask
        # triplet perfect matchings
        trip = []
        for perm in permutations(range(3)):
            ent = [(db[i], dd[perm[i]]) for i in range(3)]
            pre = base_mask.copy()
            for e in ent:
                pre &= single[e]
            if not pre.any():
                continue
            m = self.mask(self.base + [self.entry_row(*e) for e in ent])
            if m.any():
                trip.append((ent, m))
        # Higgs partial matchings of size 5
        higgs = []
        n_tested = 0
        for skip_r in range(6):
            for skip_c in range(6):
                rows_ = [r for r in range(6) if r != skip_r]
                cols_ = [c for c in range(6) if c != skip_c]
                for perm in permutations(cols_):
                    ent = [(hb[r], hh[c]) for r, c in zip(rows_, perm)]
                    if self.kind == "z4r" and ("hb1", "h1") in ent:
                        continue
                    pre = base_mask.copy()
                    for e in ent:
                        pre &= single[e]
                    if not pre.any():
                        continue
                    n_tested += 1
                    m = self.mask(self.base + [self.entry_row(*e) for e in ent])
                    if m.any():
                        higgs.append((ent, m))
        joint = []
        for ent_h, mh in higgs:
            for ent_t, mt in trip:
                if not (mh & mt).any():
                    continue
                m = self.mask(self.base + [self.entry_row(*e) for e in ent_h + ent_t])
                if m.any():
                    joint.append((ent_h, ent_t, int(m.sum())))
        return {"kind": self.kind, "discrete_parts_theta_ok": int(len(self.E)),
                "discrete_parts_with_prescription": int(base_mask.sum()),
                "single_entries_allowable": sorted("%s-%s" % k for k, v in single.items() if v.any()),
                "triplet_perfect_matchings_allowable": len(trip),
                "higgs_rank5_matchings_tested": n_tested,
                "higgs_rank5_matchings_allowable": len(higgs),
                "joint_c2_patterns_allowable": len(joint),
                "joint_examples": [[["%s-%s" % e for e in h], ["%s-%s" % e for e in t], n]
                                   for h, t, n in joint[:5]]}


if __name__ == "__main__":
    kinds = sys.argv[1:] or ["z4r", "parity"]
    out = {k: Screen(k).run() for k in kinds}
    print(json.dumps(out, indent=1, sort_keys=True))
