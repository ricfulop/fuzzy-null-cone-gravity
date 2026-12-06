"""Probe 1 (stencil ranks) and the tadpole budget L, recomputed independently.

For orome rays 82, 86, 87 in both published chambers this computes the
two-face star of S, the ray-specific disjointness test on X, and the neutral
rank of the retained condensers in Pic(V) = Z^97 / M under four supplies:

* per-target:            remove S and its neighbours only;
* all-three:             also remove the other marked rays (24K's D03);
* per-target, D_cf out:  as per-target, also deleting the coni-deleted
                         divisor D_cf (MMNS section 4.3: its E3 runs through
                         the warped throat, so MMNS drop it from W_np);
* all-three, D_cf out.

The rank is computed twice: by exact row reduction (class_rank) and by the
closed form 93 - u + rank(v_U), where U is the set of rays outside the
retained supply and v_U their lattice vectors. When v_U spans Q^4 the
second is #retained, which is why the per-target stencil saturates
h11 exactly: (h11 + 4) - 1 - (k + 1) + (k - 2) = h11.

It also recounts L = (N_O3 + sum chi(O7)) / 4 on both seeds and chambers.
"""

import json
import sys
import time
from fractions import Fraction
from itertools import combinations

import guard_x
import src_x
import toric_x as T

SEEDS = ("orome", "aule")
CHAMBERS = ("AdS", "dS")
MARKS = {"orome": (82, 86, 87), "aule": ()}
H11 = 93


def build(seed, chamber, record=None):
    rec = record or src_x.mmns_record(seed)
    poly = T.Polytope(rec["points"], rec["dual points"])
    fan = T.Fan(poly, rec[f"heights {chamber}"])
    return rec, poly, fan


def meets_on_x(poly, fan, j, s):
    """D_j . D_s . X is a nonempty curve iff {j, s} is a cone whose minimal face has dim <= 2."""
    if frozenset((j, s)) not in fan.faces_set:
        return False
    common = poly.tight[j] & poly.tight[s]
    return T.rank_q([poly.normals[f] for f in common]) >= 2


def surface_type(star):
    k = len(star["neighbours"])
    sq = star["self_intersections"]
    if any(c < -1 for c in sq):
        kind = "not del Pezzo (curve with C^2 <= -2)"
    elif k == 3:
        kind = "P2"
    elif k == 4:
        kind = "F0" if all(c == 0 for c in sq) else "dP1"
    else:
        kind = f"dP{k - 3}"
    return kind


def neutral(poly, condensers, removed):
    retained = [j for j in condensers if j not in removed]
    outside = [i for i in poly.active if i not in retained]
    rank_vu = T.rank_q([poly.pts[i] for i in outside]) if outside else 0
    closed = (len(poly.active) - 4) - len(outside) + rank_vu
    direct = T.class_rank(poly, retained)
    if closed != direct:
        raise AssertionError("closed-form neutral rank disagrees with row reduction")
    return {"retained": len(retained), "outside": sorted(outside), "rank_v_outside": rank_vu,
            "neutral_rank": direct}


def stencil(seed, chamber):
    rec, poly, fan = build(seed, chamber)
    condensers = sorted(rec[f"pure rigids {chamber}"])
    cf = rec["coni-deleted divisor"]
    out = {"seed": seed, "chamber": chamber, "condensers": len(condensers),
           "non_condensers": sorted(set(poly.active) - set(condensers)), "coni_deleted": cf,
           "cones": len(fan.cones), "volume": fan.volume, "targets": {}}
    hmap = fan.h
    for s in MARKS[seed]:
        star = T.two_face_star(poly, hmap, s)
        nbrs = star["neighbours"]
        k = len(nbrs)
        r = k - 2
        meet = sorted(j for j in poly.active if j != s and meets_on_x(poly, fan, j, s))
        if meet != sorted(nbrs):
            raise AssertionError("disjointness test disagrees with the two-face star")
        others = [m for m in MARKS[seed] if m != s]
        variants = {
            "per_target": {s, *nbrs},
            "all_three": {s, *nbrs, *others},
            "per_target_cf_deleted": {s, *nbrs, cf},
            "all_three_cf_deleted": {s, *nbrs, *others, cf},
        }
        ranks = {name: neutral(poly, condensers, rem) for name, rem in variants.items()}
        gram = T.surface_gram(star)
        cap = k // 2
        out["targets"][str(s)] = {
            "neighbours": nbrs,
            "self_intersections": star["self_intersections"],
            "surface": surface_type(star),
            "picard_rank_r": r,
            "K_S_squared": 12 - k,
            "gram_det": T.det_int(gram),
            "fine_unimodular_face": [star["fine"], star["unimodular"]],
            "cf_is_neighbour": cf in nbrs,
            "non_rigid_is_neighbour": any(j in nbrs for j in out["non_condensers"]),
            "other_marks_meeting_S": [m for m in others if m in nbrs],
            "required_neutral": H11 - r,
            "image_pair_cap": cap,
            "ranks": {name: dict(v, combined_upper=v["neutral_rank"] + r,
                                 combined_with_cap=v["neutral_rank"] + min(r, cap),
                                 deficit=H11 - (v["neutral_rank"] + r))
                      for name, v in ranks.items()},
        }
    return out, rec, poly, fan


def tadpole(rec, poly, fan):
    p1 = poly.pts[1]
    o7 = [i for i in poly.active if all((a - b) % 2 == 0 for a, b in zip(poly.pts[i], p1))]
    chi = {i: fan.chi_top(i) for i in o7}
    seen = set()
    n_o3 = Fraction(0)
    rows = []
    for c in fan.cones:
        for tri in combinations(c, 3):
            if tri in seen:
                continue
            seen.add(tri)
            if any(i in o7 for i in tri):
                continue
            tot = [p1[d] + sum(poly.pts[i][d] for i in tri) for d in range(4)]
            if all(x % 2 == 0 for x in tot):
                mult = fan.kappa(*tri)
                if mult:
                    rows.append([*tri, int(mult)])
                    n_o3 += mult
    sum_chi = sum(chi.values())
    published_o3 = sorted(tuple(sorted(x + 1 for x in row[:3])) + (row[3],) for row in rec["O3s"])
    mine_o3 = sorted(tuple(row[:3]) + (row[3],) for row in rows)
    return {
        "O7_divisors": o7,
        "O7_matches_MMNS": sorted(o7) == sorted(rec["O7s"]),
        "chi_O7": {str(i): int(v) for i, v in chi.items()},
        "sum_chi_O7": int(sum_chi),
        "N_O3": int(n_o3),
        "O3_rows_match_MMNS_one_based_shift": published_o3 == mine_o3,
        "L": Fraction(int(n_o3) + int(sum_chi), 4),
        "Q_O_from_hodge": 2 + H11 + 5,
    }


def main(out_path="outputs/stencil_ranks.json"):
    gate = guard_x.gate()
    cpu0, wall0 = guard_x.cpu_seconds(), time.time()
    result = {"gate": gate, "h11": {}, "stencil": {}, "tadpole": {}}
    for seed in SEEDS:
        rec = src_x.mmns_record(seed)
        poly = T.Polytope(rec["points"], rec["dual points"])
        dual = T.Polytope(rec["dual points"], rec["points"])
        h11, h21 = T.batyrev(poly, dual)
        result["h11"][seed] = {"h11": h11, "h21": h21, "record_h11": rec["h11"], "record_h21": rec["h21"]}
        for chamber in CHAMBERS:
            st, rec, poly, fan = stencil(seed, chamber)
            result["stencil"][f"{seed}_{chamber}"] = st
            tp = tadpole(rec, poly, fan)
            tp["L"] = str(tp["L"])
            result["tadpole"][f"{seed}_{chamber}"] = tp
    with open(out_path, "w") as handle:
        json.dump(result, handle, indent=1, sort_keys=True, allow_nan=False, default=str)
        handle.write("\n")
    guard_x.ledger("stencil_x", cpu0, wall0, "probe 1 ranks, h11, tadpole L")
    return result


if __name__ == "__main__":
    res = main(*(sys.argv[1:2]))
    for key, st in res["stencil"].items():
        for s, t in st["targets"].items():
            print(key, s, t["surface"], "r", t["picard_rank_r"], "req", t["required_neutral"],
                  {n: (v["neutral_rank"], v["deficit"]) for n, v in t["ranks"].items()})
    for key, tp in res["tadpole"].items():
        print(key, "N_O3", tp["N_O3"], "sumchi", tp["sum_chi_O7"], "L", tp["L"], tp["O7_matches_MMNS"],
              tp["O3_rows_match_MMNS_one_based_shift"])
    print(res["h11"])
