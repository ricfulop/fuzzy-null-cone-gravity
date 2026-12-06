"""Route a2 pre-screen beyond X24G's marks: which collapse surfaces leave rank slack?

Saturation identity (Probe 1 of report.md): with one non-rigid prime toric
divisor D_1 and the coni-deleted D_cf removed from the condenser supply, a
two-face-interior S with k neighbours (r = k - 2) has

    neutral + r = (h11 + 4 - 4) - (1 + k + e) + rank(v_U) + (k - 2) = h11 - 3 - e + rank(v_U),

where e counts D_1 and D_cf among the rays outside S and its neighbours and
rank(v_U) is 3 (all of U in the two-face's span) or 4. So rho = r needs
e <= 1, i.e. D_1 or D_cf must meet S. The slack recorded below uses the exact
neutral rank, not this formula.
Both lie only on two-faces listed in stencil output; this module enumerates,
for every two-face with interior points that contains D_1 or D_cf, all fine
unimodular triangulations, keeps the regular ones (LP, then exact integer
height certificate), and records each interior ray's surface type,
adjacency to D_1 / D_cf, e, the exact neutral rank and the image-pair cap.
Candidates with S in {P2, F0, dP1} and e <= 1 then get a global test: integer
heights on the whole two-skeleton that keep every other two-face as in the
published chamber and impose the new face triangulation.

It is a geometric pre-screen only: point contractibility, the orientifold
quiver with an O7 through the singular point, and the warped-throat effect of
an adjacent D_cf are not decided here.
"""

import json
import sys
import time
from fractions import Fraction
from itertools import combinations

import numpy as np
from scipy.optimize import linprog

import guard_x
import src_x
import stencil_x
import toric_x as T

SEEDS = ("orome", "aule")


# ------------------------------------------------------------------ 2d helpers
def plane_coords(pts, idx):
    """Injective integer projection of a two-face onto two coordinates."""
    base = pts[idx[0]]
    diffs = [[a - b for a, b in zip(pts[i], base)] for i in idx]
    for i, j in combinations(range(4), 2):
        rows = [(d[i], d[j]) for d in diffs]
        if any(r1[0] * r2[1] - r1[1] * r2[0] for r1, r2 in combinations(rows, 2)):
            return {p: (pts[p][i], pts[p][j]) for p in idx}
    raise ValueError("degenerate face")


def cross(o, a, b):
    return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])


def separated(t1, t2, xy):
    for ta, tb in ((t1, t2), (t2, t1)):
        for a, b in ((ta[0], ta[1]), (ta[1], ta[2]), (ta[2], ta[0])):
            c = next(x for x in ta if x not in (a, b))
            side = cross(xy[a], xy[b], xy[c])
            if all(cross(xy[a], xy[b], xy[q]) * side <= 0 for q in tb):
                return True
    return False


def hull_cycle(xy):
    """Boundary lattice points of the polygon in cyclic order."""
    keys = list(xy)
    pts = sorted(keys, key=lambda p: xy[p])
    def half(seq):
        out = []
        for p in seq:
            while len(out) >= 2 and cross(xy[out[-2]], xy[out[-1]], xy[p]) <= 0:
                out.pop()
            out.append(p)
        return out
    lower, upper = half(pts), half(pts[::-1])
    verts = lower[:-1] + upper[:-1]
    cyc = []
    for a, b in zip(verts, verts[1:] + verts[:1]):
        seg = [p for p in keys if cross(xy[a], xy[b], xy[p]) == 0 and
               min(xy[a][0], xy[b][0]) <= xy[p][0] <= max(xy[a][0], xy[b][0]) and
               min(xy[a][1], xy[b][1]) <= xy[p][1] <= max(xy[a][1], xy[b][1])]
        seg.sort(key=lambda p: (xy[p][0] - xy[a][0]) ** 2 + (xy[p][1] - xy[a][1]) ** 2)
        cyc.extend(seg[:-1])
    return cyc


def triangulations(idx, xy, limit=200000):
    """All fine unimodular triangulations, by advancing-front search over boundary edges."""
    area2 = {}
    tris = []
    for t in combinations(sorted(idx), 3):
        a = abs(cross(xy[t[0]], xy[t[1]], xy[t[2]]))
        if a:
            area2[t] = a
    unit = min(area2.values())
    tris = [t for t, a in area2.items() if a == unit]
    cyc = hull_cycle(xy)
    boundary = {frozenset((a, b)) for a, b in zip(cyc, cyc[1:] + cyc[:1])}
    n_int = len(idx) - len(cyc)
    need = 2 * n_int + len(cyc) - 2
    by_edge = {}
    for t in tris:
        for e in combinations(t, 2):
            by_edge.setdefault(frozenset(e), []).append(t)
    found = []

    def rec(chosen, open_edges):
        if len(found) >= limit:
            return
        if not open_edges:
            if len(chosen) == need and set().union(*map(set, chosen)) == set(idx):
                found.append(tuple(sorted(chosen)))
            return
        e = min(open_edges, key=lambda x: len(by_edge.get(x, ())))
        for t in by_edge.get(e, ()):
            if t in chosen or any(not separated(t, c, xy) for c in chosen):
                continue
            nxt = set(open_edges)
            for f in map(frozenset, combinations(t, 2)):
                if f in nxt:
                    nxt.discard(f)
                elif f not in boundary:
                    nxt.add(f)
                elif any(f <= set(c) for c in chosen):
                    break
            else:
                rec(chosen + [t], nxt)

    start = next(iter(boundary))
    rec([], {start})
    return sorted(set(found)), need


def lower_constraints(tris, idx, pos, xy_of):
    """Rows (coeff dict) for h(q) - I_T(q) >= 1, T a triangle, q another face point."""
    rows = []
    for t in tris:
        a, b, c = (xy_of[x] for x in t)
        det = cross(a, b, c)
        for q in idx:
            if q in t:
                continue
            p = xy_of[q]
            # barycentric coordinates of q with respect to (a, b, c)
            la = Fraction(cross(p, b, c), det)
            lb = Fraction(cross(a, p, c), det)
            lc = Fraction(cross(a, b, p), det)
            rows.append({q: Fraction(1), t[0]: -la, t[1]: -lb, t[2]: -lc})
    return rows


def regular_heights(rows, variables, scale=1000):
    """LP feasibility, then an exact integer certificate; None if infeasible."""
    if not rows:
        return {v: 0 for v in variables}
    pos = {v: k for k, v in enumerate(variables)}
    a = np.zeros((len(rows), len(variables)))
    for r, row in enumerate(rows):
        for v, c in row.items():
            a[r, pos[v]] -= float(c)
    res = linprog(np.zeros(len(variables)), A_ub=a, b_ub=-np.ones(len(rows)),
                  bounds=[(-1e4, 1e4)] * len(variables), method="highs")
    if res.status != 0:
        return None
    h = {v: int(round(res.x[pos[v]] * scale)) for v in variables}
    for row in rows:
        if sum(c * h[v] for v, c in row.items()) <= 0:
            return None
    return h


def surface_from_triangulation(pts, xy, tris, s):
    mine = [t for t in tris if s in t]
    adj = {}
    for t in mine:
        o = [x for x in t if x != s]
        adj.setdefault(o[0], set()).add(o[1])
        adj.setdefault(o[1], set()).add(o[0])
    cyc = [min(adj)]
    prev = None
    while True:
        nxt = sorted(adj[cyc[-1]] - ({prev} if prev is not None else set()))
        if prev is None:
            nxt = nxt[:1]
        if nxt[0] == cyc[0]:
            break
        prev = cyc[-1]
        cyc.append(nxt[0])
    vec = [(xy[x][0] - xy[s][0], xy[x][1] - xy[s][1]) for x in cyc]
    k = len(cyc)
    sq = []
    for i in range(k):
        pv, cv, nv = vec[i - 1], vec[i], vec[(i + 1) % k]
        sx, sy = pv[0] + nv[0], pv[1] + nv[1]
        a = Fraction(sx, cv[0]) if cv[0] else Fraction(sy, cv[1])
        if a.denominator != 1 or a * cv[0] != sx or a * cv[1] != sy:
            raise ValueError("star is not smooth")
        sq.append(-int(a))
    star = {"neighbours": cyc, "self_intersections": sq}
    return star


def published_face_triangulations(poly, fan):
    """Two-face triangulations induced by the chamber heights, for every two-face."""
    # all two-faces: closures of facet pairs whose common points span a plane
    two = set()
    for i in poly.active:
        for a, b in combinations(sorted(poly.tight[i]), 2):
            fs = frozenset((a, b))
            pts_in = [j for j in poly.active if poly.tight[j] >= fs]
            if len(pts_in) >= 3 and T.rank_q([[x - y for x, y in zip(poly.pts[j], poly.pts[pts_in[0]])]
                                              for j in pts_in[1:]]) == 2:
                two.add(frozenset.intersection(*[poly.tight[j] for j in pts_in]))
    out = {}
    for t in two:
        idx = [j for j in poly.active if poly.tight[j] >= t]
        xy = plane_coords(poly.pts, idx)
        tris = []
        for c in combinations(sorted(idx), 3):
            if not cross(xy[c[0]], xy[c[1]], xy[c[2]]):
                continue
            ok = True
            a, b, cc = (xy[x] for x in c)
            det = cross(a, b, cc)
            for q in idx:
                if q in c:
                    continue
                p = xy[q]
                la = Fraction(cross(p, b, cc), det)
                lb = Fraction(cross(a, p, cc), det)
                lc = Fraction(cross(a, b, p), det)
                if fan.h[q] <= la * fan.h[c[0]] + lb * fan.h[c[1]] + lc * fan.h[c[2]]:
                    ok = False
                    break
            if ok:
                tris.append(c)
        out[t] = (idx, xy, tris)
    return out


def screen(seed, base_chamber="AdS"):
    rec, poly, fan = stencil_x.build(seed, base_chamber)
    condensers = sorted(rec[f"pure rigids {base_chamber}"])
    cf = rec["coni-deleted divisor"]
    nonrigid = sorted(set(poly.active) - set(condensers))
    special = set(nonrigid) | {cf}
    published = published_face_triangulations(poly, fan)
    rows_out = []
    for t, (idx, xy, pub_tris) in sorted(published.items(), key=lambda kv: sorted(kv[0])):
        interior = [i for i in idx if poly.face_dim[i] == 2]
        if not interior or not (special & set(idx)):
            continue
        tris_all, need = triangulations(idx, xy)
        for tri in tris_all:
            rows = lower_constraints(tri, idx, None, xy)
            h = regular_heights(rows, idx)
            if h is None:
                continue
            for s in interior:
                star = surface_from_triangulation(poly.pts, xy, tri, s)
                nbrs = star["neighbours"]
                k = len(nbrs)
                kind = stencil_x.surface_type(star)
                outside_special = special - set(nbrs) - {s}
                e = len(outside_special)
                removed = {s, *nbrs, cf}
                nr = stencil_x.neutral(poly, condensers, removed)
                r = k - 2
                rows_out.append({
                    "seed": seed, "face": sorted(t), "face_points": idx, "triangulation": [list(x) for x in tri],
                    "is_published": sorted(tri) == sorted(pub_tris), "S": s, "k": k, "surface": kind,
                    "self_intersections": star["self_intersections"], "neighbours": nbrs,
                    "D1_adjacent": any(x in nbrs for x in nonrigid), "Dcf_adjacent": cf in nbrs,
                    "e": e, "neutral_rank_cf_deleted": nr["neutral_rank"], "r": r,
                    "combined_upper": nr["neutral_rank"] + r, "image_pair_cap": k // 2,
                    "rank_slack": nr["neutral_rank"] + r - stencil_x.H11,
                    "lemma_type": kind in ("P2", "F0", "dP1"),
                    "S_is_O7": all((a - b) % 2 == 0 for a, b in zip(poly.pts[s], poly.pts[1])),
                    "face_height_certificate": {str(k2): v for k2, v in h.items()},
                })
    # global extension for candidates
    for row in rows_out:
        row["global_extension"] = None
        if not (row["lemma_type"] and row["rank_slack"] >= 0):
            continue
        target = frozenset(row["face"])
        allrows = []
        variables = sorted(poly.active)
        for t, (idx, xy, pub_tris) in published.items():
            tri = [tuple(x) for x in row["triangulation"]] if t == target else pub_tris
            allrows.extend(lower_constraints(tri, idx, None, xy))
        h = regular_heights(allrows, variables)
        row["global_extension"] = h is not None
        if h is not None:
            row["global_height_certificate"] = {str(k2): v for k2, v in h.items()}
    return rows_out, {"nonrigid": nonrigid, "cf": cf, "two_faces": len(published)}


def main(out_path="outputs/route_a2_chambers.json"):
    gate = guard_x.gate()
    cpu0, wall0 = guard_x.cpu_seconds(), time.time()
    result = {"gate": gate, "seeds": {}}
    for seed in SEEDS:
        rows, meta = screen(seed)
        cands = [r for r in rows if r["lemma_type"] and r["rank_slack"] >= 0]
        result["seeds"][seed] = {"meta": meta, "rows": rows,
                                 "candidates": [{k: r[k] for k in ("face", "S", "surface", "k", "neighbours",
                                                                   "D1_adjacent", "Dcf_adjacent", "e", "r",
                                                                   "neutral_rank_cf_deleted", "rank_slack",
                                                                   "image_pair_cap", "is_published",
                                                                   "global_extension")}
                                                for r in cands]}
    with open(out_path, "w") as handle:
        json.dump(result, handle, indent=1, sort_keys=True, allow_nan=False)
        handle.write("\n")
    guard_x.ledger("chambers_x", cpu0, wall0, "two-face triangulation pre-screen for route a2")
    return result


if __name__ == "__main__":
    res = main(*(sys.argv[1:2]))
    for seed, d in res["seeds"].items():
        rows = d["rows"]
        print(seed, d["meta"], "rows", len(rows))
        from collections import Counter
        print(" types", Counter((r["surface"], r["e"]) for r in rows))
        for c in d["candidates"]:
            print("  CAND", c)
