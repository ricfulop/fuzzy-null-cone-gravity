"""X23B spot checks of Track 23B's C4 charge-lattice and Yukawa-support claims.

Uses the X23B spectrum of the marked matrix (Table 14 row 1) and the Track 23B
output data copied into data/track23b_breaking_data.json (data only).

Coordinates: doubled right charges q = 2Q in the order
P1..P5 = psib1..5, E1..E3 = etab1..3, F1..F8 = phib1..8,
W2_W4 = wb2wb4, W5_Y1 = yb1wb5, Y3_Y6 = yb3yb6 (23B's right_basis).
A sign per right-right unit is allowed (orientation of the complex pairing);
it is fixed by requiring every X23B massless weight to lie in 23B's lattice
and every 23B witness weight to occur in the X23B spectrum.
"""
import itertools
import json
import os
from fractions import Fraction as Fr

import sympy as sp

from spectrum_x23b import full_spectrum, unit_names, HALF
from analysis_x23b import build, sector_name, mask

HERE = os.path.dirname(os.path.abspath(__file__))
MY_ORDER = (["psib%d" % k for k in range(1, 6)] + ["etab%d" % k for k in range(1, 4)]
            + ["phib%d" % k for k in range(1, 9)] + ["wb2wb4", "yb1wb5", "yb3yb6"])
Y12 = [-2, -2, -2, 3, -3] + [0] * 14   # 12Y on doubled coordinates (23B convention)


def load_23b():
    with open(os.path.join(HERE, "data", "track23b_breaking_data.json")) as f:
        return json.load(f)["data"]


def weights(model, spec, signs=(1, 1, 1)):
    """All massless states as (sector, fermion, helicity, doubled 19-vector, mult, desc)."""
    names = unit_names(model)
    idx = [names.index(n) for n in MY_ORDER]
    sg = [1] * 16 + list(signs)
    out = []
    for a, blocks in spec["sectors"].items():
        for blk in blocks:
            for (Q, h, m, d) in blk["states"]:
                v = tuple(int(2 * Q[k] * s) for k, s in zip(idx, sg))
                out.append((a, blk["fermion"], h, v, m, d))
    return out


def in_lattice(gens, v):
    """Lower-triangular generator set (gens[i] has pivot i) membership test."""
    v = list(v)
    for i in reversed(range(len(gens))):
        g = gens[i]
        piv = g[i]
        assert all(g[j] == 0 for j in range(i + 1, len(g)))
        if v[i] % piv:
            return False
        c = v[i] // piv
        v = [x - c * y for x, y in zip(v, g)]
    return all(x == 0 for x in v)


def coords(gens, v):
    v = list(v)
    c = [0] * len(gens)
    for i in reversed(range(len(gens))):
        g = gens[i]
        c[i] = v[i] // g[i]
        assert v[i] % g[i] == 0
        v = [x - c[i] * y for x, y in zip(v, g)]
    assert all(x == 0 for x in v)
    return c


def smith(rows):
    M = sp.Matrix(rows)
    from sympy.matrices.normalforms import smith_normal_form
    S = smith_normal_form(M, domain=sp.ZZ)
    d = [abs(int(S[i, i])) for i in range(min(S.shape))]
    return [x for x in d if x != 0], M.rank()


def lattice_hnf(vectors):
    """Lower-triangular basis (pivot i in row i) of the Z-span of integer vectors
    of full rank n, via column-style Hermite reduction."""
    n = len(vectors[0])
    rows = [list(v) for v in vectors if any(v)]
    basis = [None] * n
    for i in reversed(range(n)):
        # gather rows whose last nonzero index is i, reduce by gcd
        cand = [r for r in rows if max((j for j, x in enumerate(r) if x), default=-1) == i]
        rest = [r for r in rows if max((j for j, x in enumerate(r) if x), default=-1) != i]
        while len(cand) > 1:
            cand.sort(key=lambda r: abs(r[i]))
            p = cand[0]
            new = [p]
            for r in cand[1:]:
                q = r[i] // p[i]
                rr = [x - q * y for x, y in zip(r, p)]
                if rr[i] == 0:
                    rest.append(rr)
                else:
                    new.append(rr)
            cand = new
        if not cand:
            raise ValueError("lattice not of full rank at %d" % i)
        p = cand[0]
        if p[i] < 0:
            p = [-x for x in p]
        basis[i] = p
        rows = [r for r in rest if any(r)]
    return basis


def is_sm_neutral(v):
    p = v[:5]
    return p[0] == p[1] == p[2] and p[3] + p[4] == 0 and sum(a * b for a, b in zip(Y12, v)) == 0


def run():
    d = load_23b()
    gens = d["hnf_columns"]
    M = build(__import__("inputs_x23b").TABLE14[0]["C"])
    spec = full_spectrum(M)
    res = {}
    best = None
    for signs in itertools.product((1, -1), repeat=3):
        W = weights(M, spec, signs)
        allin = all(in_lattice(gens, w[3]) for w in W)
        wset = {w[3] for w in W}
        vev_found = sum(1 for v in d["candidate_neutral_VEV_charges"] if tuple(v) in wset)
        wit = all(tuple(v) in wset for k in ("QQQL", "UUDE")
                  for v in d["dimension_six_charge_witnesses"][k]["external_charges_times_2"])
        res[str(signs)] = {"all_massless_in_23B_lattice": allin, "vev_weights_found": vev_found,
                           "witness_weights_found": wit}
        if allin and vev_found == 24 and wit and best is None:
            best = signs
    out = {"sign_scan": res, "sign_map_RR": list(best) if best else None}
    if best is None:
        return out
    W = weights(M, spec, best)
    # independent candidate VEV set from the X23B spectrum
    heavy = set()
    for i in (1, 2, 3):
        a = mask(M, ["S", "b%d" % i])
        for (s, fer, h, v, m, dsc) in W:
            if s == a and not fer and h == 0 and is_sm_neutral(v) and all(x == 0 for x in v[8:16]):
                heavy.add((i, v))
    nsch = set()
    for (s, fer, h, v, m, dsc) in W:
        if s == 0 and not fer and h == 0 and all(x == 0 for x in v[:5]) and all(x == 0 for x in v[8:16]) and any(v):
            nsch.add(v)
    mine = sorted({v for (_, v) in heavy} | nsch)
    theirs = sorted(tuple(v) for v in d["candidate_neutral_VEV_charges"])
    out["heavy_neutral_weights_per_sector"] = {"S+b%d" % i: sum(1 for (j, _) in heavy if j == i) for i in (1, 2, 3)}
    out["charged_ns_singlet_weights"] = len(nsch)
    out["vev_set_equal_23B"] = mine == theirs
    # Smith invariants in 23B's lattice
    C23 = [coords(gens, v) for v in theirs]
    snf23, rk = smith(C23)
    out["vev_rank"] = rk
    out["smith_in_23B_lattice"] = snf23
    out["remaining_cartan_rank"] = 19 - rk
    # Smith invariants in the lattice generated by X23B massless weights only
    Lm = lattice_hnf([w[3] for w in W])
    out["massless_lattice_index_in_23B"] = int(abs(sp.Matrix([coords(gens, g) for g in Lm]).det()))
    snfm, rkm = smith([coords(Lm, v) for v in mine])
    out["smith_in_massless_lattice"] = snfm
    # 6Y primitivity on the massless lattice (12Y values have gcd 2)
    vals = [sum(a * b for a, b in zip(Y12, g)) for g in Lm]
    from math import gcd
    gg = 0
    for x in vals:
        gg = gcd(gg, abs(x))
    out["gcd_12Y_on_massless_lattice"] = gg
    # dimension-six witnesses: occur as same-helicity b_i fermion weights, sum zero
    wit = {}
    for k in ("QQQL", "UUDE"):
        ext = [tuple(v) for v in d["dimension_six_charge_witnesses"][k]["external_charges_times_2"]]
        found = []
        for v in ext:
            hs = sorted({(sector_name(M, s), str(h)) for (s, fer, h, vv, m, dsc) in W if fer and vv == v})
            found.append(hs)
        tot = [sum(c) for c in zip(*ext)]
        wit[k] = {"sectors_helicities": found, "sum_is_zero": all(x == 0 for x in tot)}
    out["witnesses"] = wit
    # Yukawa support: NS bidoublets x (4,2,1) x (4b,1,2) in each b_i at helicity +1/2
    bid = sorted({v for (s, fer, h, v, m, dsc) in W
                  if s == 0 and not fer and h == 0 and all(x == 0 for x in v[:3])
                  and sorted(map(abs, v[3:5])) == [0, 2]})
    fam = {}
    for i in (1, 2, 3):
        a = mask(M, ["b%d" % i])
        L = sorted({v for (s, fer, h, v, m, dsc) in W if s == a and fer and h == HALF
                    and sum(1 for x in v[:3] if x < 0) % 2 == 0 and sum(1 for x in v[3:5] if x < 0) % 2 == 0})
        R = sorted({v for (s, fer, h, v, m, dsc) in W if s == a and fer and h == HALF
                    and sum(1 for x in v[:3] if x < 0) % 2 == 1 and sum(1 for x in v[3:5] if x < 0) % 2 == 1})
        fam[i] = (L, R)
    nonps = lambda v: tuple(v[5:])
    yuk = {}
    entries = []
    for hv in bid:
        key = str(nonps(hv))
        rows = []
        for i in (1, 2, 3):
            L, R = fam[i]
            Lc = sorted({nonps(v) for v in L})
            Rc = sorted({nonps(v) for v in R})
            supp = [[1 if all(x + y + z == 0 for x, y, z in zip(l, r, nonps(hv))) else 0 for r in Rc] for l in Lc]
            for li, l in enumerate(Lc):
                for ri, r in enumerate(Rc):
                    if supp[li][ri]:
                        entries.append([list(nonps(hv)), list(l), list(r)])
            rows.append({"sector": "b%d" % i, "copies_L": len(Lc), "copies_R": len(Rc),
                         "support": supp, "rank": int(sp.Matrix(supp).rank()) if supp else 0})
        yuk[key] = rows
    out["bidoublet_nonPS_charges"] = sorted(yuk)
    out["yukawa_entries_nonPS"] = entries
    out["qqql"] = [list(v) for v in d["dimension_six_charge_witnesses"]["QQQL"]["external_charges_times_2"]]
    out["uude"] = [list(v) for v in d["dimension_six_charge_witnesses"]["UUDE"]["external_charges_times_2"]]
    out["yukawa_support_by_bidoublet_charge"] = yuk
    # rank with a charge class and its conjugate together, per b_i block
    comb = {}
    for i in (1, 2, 3):
        tot = None
        for key, rows in yuk.items():
            s = sp.Matrix(rows[i - 1]["support"])
            tot = s if tot is None else tot + s
        comb["b%d" % i] = int(tot.rank()) if tot is not None else 0
    out["yukawa_block_rank_all_bidoublets"] = comb
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=1, default=str))
