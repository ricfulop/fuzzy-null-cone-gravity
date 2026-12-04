"""Audit X23F probe 4: published-support control from this audit's own selection rules.

Published support: Kappl et al. Eq. (3.2) with components (D.3), (D.8):
  phi1..phi14; x1[3], x2[2], x3[1], x4[2], x5[2]; xb1[3], xb3[2], xb4[2], xb5[2];
  y3[2], y4[1], y5[1,2], y6[1,2]   (29 components).
Hidden component labels are fixed up to the hidden Weyl group, which leaves every
rank below unchanged.

Selection rules for a superpotential term (component level):
  total 16-dim weight 0; doubled plane R-charges sum to (2,2,2) mod 4;
  sum k, sum l even; sum n1, n3, n5 even; and some representative of each
  free orbit gives sum n2, n4, n6 even (T(1,0) flips (n4,n6), T(0,1) (n2,n6),
  T(1,1) (n2,n4)).
A weight-zero monomial of components of 3, 3bar and SU(2) doublets is the leading
monomial of a nonzero product of delta/epsilon contractions, so a weight-zero
component monomial is taken as an allowed gauge-invariant dressing (generic
coefficients, as in the source's mass-matrix statements).
"""
import random
from fractions import Fraction as F
from itertools import combinations_with_replacement as cwr

import engine as E
import spectrum as S

P1 = 1000000007
P2 = 1000000009


def comp_weights(fields, data, name):
    """Weights of a field ordered by a fixed hidden/visible component labelling."""
    return sorted(fields[name]["weights"])


def hidden_label_maps(fields, data):
    """Fix labels [1],[2],[3] of SU(3)_h on x1 and [1],[2] of SU(2)_y on y3."""
    others3 = [r for r in data["roots"] if r not in data["su3h"]]
    others2 = [r for r in data["roots"] if r not in data["su2_slot5"]]

    def hid(w, others):
        perp = E.project_out([w], others)[0][0]
        ab = E.project_out([w], data["roots"])[0][0]
        return tuple(a - b for a, b in zip(perp, ab))
    h3 = sorted(set(hid(w, others3) for w in fields["x1"]["weights"]))
    h2 = sorted(set(hid(w, others2) for w in fields["y3"]["weights"]))
    return h3, h2, (lambda w: hid(w, others3)), (lambda w: hid(w, others2))


def published_components(fields, data):
    h3, h2, hid3, hid2 = hidden_label_maps(fields, data)
    comps = []
    for i in range(1, 15):
        comps.append(("phi%d" % i, fields["phi%d" % i]["weights"][0]))

    def pick3(name, lab, conj=False):
        target = h3[lab - 1]
        if conj:
            target = tuple(-a for a in target)
        ws = [w for w in fields[name]["weights"] if hid3(w) == target]
        assert len(ws) == 1
        return (name + "[%d]" % lab, ws[0])

    def pick2(name, lab):
        ws = [w for w in fields[name]["weights"] if hid2(w) == h2[lab - 1]]
        assert len(ws) == 1
        return (name + "[%d]" % lab, ws[0])
    comps += [pick3("x1", 3), pick3("x2", 2), pick3("x3", 1), pick3("x4", 2), pick3("x5", 2)]
    comps += [pick3("xb1", 3, True), pick3("xb3", 2, True), pick3("xb4", 2, True), pick3("xb5", 2, True)]
    comps += [pick2("y3", 2), pick2("y4", 1), pick2("y5", 1), pick2("y5", 2), pick2("y6", 1), pick2("y6", 2)]
    return comps


def abelian_rank_published(fields, data):
    comps = published_components(fields, data)
    import exact as X
    r16 = X.rank_q([list(w) for _, w in comps])
    return {"n_components": len(comps), "weight_rank": r16,
            "broken_hidden_cartans": 3, "abelian_rank": r16 - 3}


FLIP = {(1, 0): (0, 1, 1), (0, 1): (1, 0, 1), (1, 1): (1, 1, 0)}


def disc(fields, name):
    f = fields[name]
    k, l = f["sector"]
    n = [0 if x is None else x for x in f["n"]]
    return (tuple(r % 4 for r in f["R2"]), k, l, n[0], n[2], n[4], (n[1] % 2, n[3] % 2, n[5] % 2),
            f["sector"] if f["sector"] in FLIP else None)


def rules_ok(fields, names):
    R = [0, 0, 0]
    k = l = n1 = n3 = n5 = 0
    v = [0, 0, 0]
    flips = set()
    for nm in names:
        d = disc(fields, nm)
        R = [a + b for a, b in zip(R, d[0])]
        k += d[1]
        l += d[2]
        n1 += d[3]
        n3 += d[4]
        n5 += d[5]
        v = [a + b for a, b in zip(v, d[6])]
        if d[7] is not None:
            flips.add(FLIP[d[7]])
    if any(r % 4 != 2 for r in R) or k % 2 or l % 2 or n1 % 2 or n3 % 2 or n5 % 2:
        return False
    reach = {(0, 0, 0)}
    for fv in flips:
        reach |= {tuple((a + b) % 2 for a, b in zip(r, fv)) for r in reach}
    return tuple(x % 2 for x in v) in reach


HIGGS_BAR = ["hb1", "hb2", "hb3", "hb4", "hb5", "hb6"]
HIGGS = ["h1", "h2", "h3", "h4", "h5", "h6"]
DBAR = ["deltab1", "deltab2", "deltab3"]
DEL = ["delta1", "delta2", "delta3"]


def ext_weight(fields, a, b):
    return tuple(x + y for x, y in zip(fields[a]["pab"], fields[b]["pab"]))


def mass_blocks(fields, data, maxdeg=6):
    comps = published_components(fields, data)
    names = [c[0].split("[")[0] for c in comps]
    W = [tuple(int(4 * x) for x in c[1]) for c in comps]
    pairs = [(a, b) for a in HIGGS_BAR for b in HIGGS] + [(a, b) for a in DBAR for b in DEL]
    targets = {}
    for a, b in pairs:
        t = tuple(-int(4 * x) for x in ext_weight(fields, a, b))
        targets.setdefault(t, []).append((a, b))
    found = {p: [] for p in pairs}
    zero = tuple([0] * 16)
    for d in range(0, maxdeg + 1):
        for mono in cwr(range(len(comps)), d):
            w = zero
            for i in mono:
                w = tuple(x + y for x, y in zip(w, W[i]))
            if w in targets:
                for (a, b) in targets[w]:
                    if rules_ok(fields, [a, b] + [names[i] for i in mono]):
                        found[(a, b)].append(mono)
    return comps, found


def monomials_by_weight(W, deg):
    """All multisets of component indices of size <= deg, keyed by summed weight."""
    out = {}
    zero = tuple([0] * 16)
    frontier = [((), zero)]
    out.setdefault(zero, []).append(())
    for d in range(1, deg + 1):
        nxt = []
        for mono, w in frontier:
            start = mono[-1] if mono else 0
            for i in range(start, len(W)):
                w2 = tuple(a + b for a, b in zip(w, W[i]))
                m2 = mono + (i,)
                out.setdefault(w2, []).append(m2)
                nxt.append((m2, w2))
        frontier = nxt
    return out


def mass_blocks_support(fields, comps, maxdeg=6, pairs=None):
    """Like mass_blocks, for an arbitrary component support (name, weight); meet in the middle."""
    names = [c[0].split("[")[0] for c in comps]
    W = [tuple(int(4 * x) for x in c[1]) for c in comps]
    if pairs is None:
        pairs = [(a, b) for a in HIGGS_BAR for b in HIGGS] + [(a, b) for a in DBAR for b in DEL]
    half = (maxdeg + 1) // 2
    table = monomials_by_weight(W, half)
    found = {p: set() for p in pairs}
    for a, b in pairs:
        t = tuple(-int(4 * x) for x in ext_weight(fields, a, b))
        for w1, monos1 in table.items():
            w2 = tuple(x - y for x, y in zip(t, w1))
            monos2 = table.get(w2)
            if not monos2:
                continue
            for m1 in monos1:
                for m2 in monos2:
                    if len(m1) + len(m2) > maxdeg:
                        continue
                    mono = tuple(sorted(m1 + m2))
                    if mono in found[(a, b)]:
                        continue
                    if rules_ok(fields, [a, b] + [names[i] for i in mono]):
                        found[(a, b)].add(mono)
    return {p: sorted(v) for p, v in found.items()}


def support_mass_report(fields, comps, maxdeg=6):
    found = mass_blocks_support(fields, comps, maxdeg)
    out = {"min_dressing_degree": {"%s-%s" % k: (min(len(m) for m in v) if v else None)
                                   for k, v in found.items()}}
    ranks = {}
    for cut in range(0, maxdeg + 1):
        ranks[cut] = {
            "higgs_struct": structural_rank(HIGGS_BAR, HIGGS, found, cut),
            "triplet_struct": structural_rank(DBAR, DEL, found, cut),
            "higgs_p1": numeric_rank(HIGGS_BAR, HIGGS, found, comps, cut, P1, 101 + cut),
            "higgs_p2": numeric_rank(HIGGS_BAR, HIGGS, found, comps, cut, P2, 211 + cut),
            "triplet_p1": numeric_rank(DBAR, DEL, found, comps, cut, P1, 307 + cut),
            "triplet_p2": numeric_rank(DBAR, DEL, found, comps, cut, P2, 401 + cut),
        }
    out["ranks_by_dressing_degree"] = ranks
    out["n_monomials"] = {"%s-%s" % k: len(v) for k, v in found.items()}
    return out


def numeric_rank(rows, cols, found, comps, maxdeg, prime, seed):
    rng = random.Random(seed)
    vals = [rng.randrange(1, prime) for _ in comps]
    M = []
    for a in rows:
        row = []
        for b in cols:
            s = 0
            for mono in found[(a, b)]:
                if len(mono) > maxdeg:
                    continue
                t = rng.randrange(1, prime)
                for i in mono:
                    t = t * vals[i] % prime
                s = (s + t) % prime
            row.append(s)
        M.append(row)
    return rank_mod(M, prime)


def rank_mod(M, p):
    M = [r[:] for r in M]
    rk = 0
    ncol = len(M[0]) if M else 0
    for c in range(ncol):
        piv = next((i for i in range(rk, len(M)) if M[i][c] % p), None)
        if piv is None:
            continue
        M[rk], M[piv] = M[piv], M[rk]
        inv = pow(M[rk][c], p - 2, p)
        M[rk] = [x * inv % p for x in M[rk]]
        for i in range(len(M)):
            if i != rk and M[i][c] % p:
                f = M[i][c]
                M[i] = [(x - f * y) % p for x, y in zip(M[i], M[rk])]
        rk += 1
    return rk


def structural_rank(rows, cols, found, maxdeg):
    adj = {a: [b for b in cols if any(len(m) <= maxdeg for m in found[(a, b)])] for a in rows}
    match = {}

    def aug(a, seen):
        for b in adj[a]:
            if b in seen:
                continue
            seen.add(b)
            if b not in match or aug(match[b], seen):
                match[b] = a
                return True
        return False
    return sum(1 for a in rows if aug(a, set()))


def control_report(maxdeg=6):
    data = S.build()
    fields = data["fields"]
    comps, found = mass_blocks(fields, data, maxdeg)
    out = {"abelian": abelian_rank_published(fields, data)}
    mindeg = {"%s-%s" % k: (min(len(m) for m in v) if v else None) for k, v in found.items()}
    out["min_dressing_degree"] = mindeg
    ranks = {}
    for cut in range(0, maxdeg + 1):
        ranks[cut] = {
            "higgs_struct": structural_rank(HIGGS_BAR, HIGGS, found, cut),
            "triplet_struct": structural_rank(DBAR, DEL, found, cut),
            "higgs_p1": numeric_rank(HIGGS_BAR, HIGGS, found, comps, cut, P1, 11 + cut),
            "higgs_p2": numeric_rank(HIGGS_BAR, HIGGS, found, comps, cut, P2, 23 + cut),
            "triplet_p1": numeric_rank(DBAR, DEL, found, comps, cut, P1, 37 + cut),
            "triplet_p2": numeric_rank(DBAR, DEL, found, comps, cut, P2, 41 + cut),
        }
    out["ranks_by_dressing_degree"] = ranks
    out["n_monomials"] = {"%s-%s" % k: len(v) for k, v in found.items()}
    return out


if __name__ == "__main__":
    import json
    import sys
    md = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    r = control_report(md)
    print(json.dumps(r, indent=1, default=str))


W_CHARACTER = (2, 2, 2, 0, 0, 0, 0, 0, 0)


def stabilizer_allowed(fields, comps, pairs):
    """All-orders selection by the vacuum stabiliser H inside (Cartan torus) x (discrete group).

    H = {(e, u): every support component has phase 0}. By Pontryagin duality the
    characters trivial on H are the integer combinations of the support-component
    characters (w_c, geo_c) plus the moduli. A term a*b*(dressing) needs
    -(w_a + w_b) = sum k_c w_c and W_CHARACTER - g_a - g_b = sum k_c g_c (mod N)
    for some integers k_c >= 0; if no integer k exists at all, the entry is
    forbidden at every order (exact: integer Hermite normal form, exact.py).
    Returns {pair: True/False}.
    """
    import exact as X
    rows = []
    for name, w in comps:
        g = S.geo(fields[name.split("[")[0]])
        rows.append([F(x) for x in w] + [F(x) for x in g])
    for j, m in enumerate(S.MODULI):
        rows.append([F(0)] * 16 + [F(m) if i == j else F(0) for i in range(9)])
    out = {}
    for a, b in pairs:
        wa = ext_weight(fields, a, b)
        ga = S.geo(fields[a])
        gb = S.geo(fields[b])
        target = [-F(x) for x in wa] + [F(W_CHARACTER[i] - ga[i] - gb[i]) for i in range(9)]
        out[(a, b)] = X.zspan_coeffs(rows, target) is not None
    return out


def stabilizer_rank_bound(fields, comps):
    """Structural ranks of the H-allowed Higgs and triplet patterns: all-order upper bounds."""
    hp = [(a, b) for a in HIGGS_BAR for b in HIGGS]
    tp = [(a, b) for a in DBAR for b in DEL]
    ha = stabilizer_allowed(fields, comps, hp)
    ta = stabilizer_allowed(fields, comps, tp)
    fh = {p: ([()] if v else []) for p, v in ha.items()}
    ft = {p: ([()] if v else []) for p, v in ta.items()}
    return {"higgs_allowed": sorted("%s-%s" % p for p, v in ha.items() if v),
            "triplet_allowed": sorted("%s-%s" % p for p, v in ta.items() if v),
            "higgs_rank_bound": structural_rank(HIGGS_BAR, HIGGS, fh, 0),
            "triplet_rank_bound": structural_rank(DBAR, DEL, ft, 0),
            "hb1_h1_allowed": ha[("hb1", "h1")]}
