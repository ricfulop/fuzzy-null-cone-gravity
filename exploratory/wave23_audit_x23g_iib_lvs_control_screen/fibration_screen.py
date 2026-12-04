"""Polytope-level genus-one fibration screen of the 429 tail polytopes (auditor code).

Usage:  python3 -I -B fibration_screen.py <download_dir>
  <download_dir>/cgi_{h11}_{h21}.html : the stored Kreuzer-Skarke service responses (never
                                         committed; their sha256 are in outputs/ks_recount.json)
Writes outputs/fibration_screen.json (counts and per-pair summaries only; no vertex data).

For each polytope Delta (the M-lattice polytope printed by the service) we form the dual
N-lattice polytope Delta*, list every 2-plane L through the origin whose lattice points in
Delta* span a reflexive polygon (exactly one interior lattice point, Pick's theorem), and
project the points of Delta* that are not interior to a facet onto Z^4 / L.  The number of
distinct primitive image directions n_B gives the Picard rank rho(B) = n_B - 2 of the toric
base of that fibration.

Use in the audit (scoped inference, report section F7/T4): if a phase is compatible with a
fibration whose base has rho(B) >= 2, no divisor with D^3 > 0 is diagonal in that phase.
The screen does not triangulate, so phase compatibility is NOT checked here.
"""
import json
import re
import sys
from fractions import Fraction as F
from math import gcd
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from polytope import facets, lattice_points  # noqa: E402
from toric import integer_kernel  # noqa: E402


def parse_bodies(text):
    """Yield (h11, h21, vertex list) for every polytope block in a service response."""
    lines = text.splitlines()
    i = 0
    while i < len(lines):
        m = re.match(r"\s*(\d+)\s+(\d+)\s+M:(\d+)\s+(\d+)\s+N:(\d+)\s+(\d+)\s+H:(\d+),(\d+)", lines[i])
        if not m:
            i += 1
            continue
        rows, cols = int(m.group(1)), int(m.group(2))
        h11, h21 = int(m.group(7)), int(m.group(8))
        mat = [[int(x) for x in lines[i + 1 + r].split()] for r in range(rows)]
        if any(len(r) != cols for r in mat):
            raise ValueError("ragged vertex block")
        verts = [tuple(mat[r][c] for r in range(rows)) for c in range(cols)]
        yield h11, h21, verts
        i += 1 + rows


def dual_polytope(mverts):
    out = []
    for (n, c) in facets([list(v) for v in mverts]):
        if c <= 0:
            raise ValueError("origin not interior")
        u = [F(-x, c) for x in n]
        if any(x.denominator != 1 for x in u):
            raise ValueError("dual vertex not integral: polytope not reflexive")
        out.append(tuple(int(x) for x in u))
    return sorted(set(out))


def wedge3(p, q, v):
    """The four 3x3 minors of the 4x3 matrix [p q v]; all zero iff v in span(p, q)."""
    out = []
    for drop in range(4):
        idx = [k for k in range(4) if k != drop]
        a = [p[k] for k in idx]
        b = [q[k] for k in idx]
        c = [v[k] for k in idx]
        out.append(a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
                   + a[2] * (b[0] * c[1] - b[1] * c[0]))
    return out


def plucker_key(p, q):
    w = [p[i] * q[j] - p[j] * q[i] for i in range(4) for j in range(i + 1, 4)]
    g = 0
    for x in w:
        g = gcd(g, abs(x))
    if g == 0:
        return None
    w = [x // g for x in w]
    first = next(x for x in w if x != 0)
    if first < 0:
        w = [-x for x in w]
    return tuple(w)


def hull2(pts):
    pts = sorted(set(pts))
    if len(pts) < 3:
        return pts

    def cr(o, a, b):
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])
    lower, upper = [], []
    for p in pts:
        while len(lower) >= 2 and cr(lower[-2], lower[-1], p) <= 0:
            lower.pop()
        lower.append(p)
    for p in reversed(pts):
        while len(upper) >= 2 and cr(upper[-2], upper[-1], p) <= 0:
            upper.pop()
        upper.append(p)
    return lower[:-1] + upper[:-1]


def reflexive_polygon(pts2):
    """True iff conv(pts2) is 2D with exactly one interior lattice point, the origin."""
    h = hull2(pts2)
    if len(h) < 3:
        return False
    area2 = 0
    bnd = 0
    for i in range(len(h)):
        a, b = h[i], h[(i + 1) % len(h)]
        area2 += a[0] * b[1] - a[1] * b[0]
        bnd += gcd(abs(b[0] - a[0]), abs(b[1] - a[1]))
    area2 = abs(area2)
    if area2 == 0:
        return False
    interior2 = area2 - bnd + 2  # Pick: 2I = 2A - B + 2
    if interior2 != 2:
        return False
    # origin must be strictly inside
    for i in range(len(h)):
        a, b = h[i], h[(i + 1) % len(h)]
        if a[0] * b[1] - a[1] * b[0] == 0:
            return False
    return True


def _cols(K):
    """Column vectors of an n x k matrix."""
    return [tuple(K[i][j] for i in range(len(K))) for j in range(len(K[0]))]


def screen_polytope(mverts, detail=False):
    nverts = dual_polytope(mverts)
    fs = facets([list(v) for v in nverts])
    pts = [p for p in lattice_points(nverts) if any(p)]
    on = {p: sum(1 for (n, c) in fs if sum(a * b for a, b in zip(n, p)) == c) for p in pts}
    rays = [p for p in pts if on[p] != 1]  # drop points interior to facets
    planes = {}
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            key = plucker_key(pts[i], pts[j])
            if key is not None and key not in planes:
                planes[key] = (pts[i], pts[j])
    fibrations = []
    for key, (p, q) in planes.items():
        inplane = [v for v in pts if not any(wedge3(p, q, v))]
        perp = _cols(integer_kernel([list(p), list(q)]))  # basis of L-perp (dual lattice)
        lat = _cols(integer_kernel([list(r) for r in perp]))  # saturated basis of L cap Z^4
        if len(perp) != 2 or len(lat) != 2:
            raise ValueError("unexpected kernel rank")
        e1, e2 = lat
        coords = []
        for v in inplane + [(0, 0, 0, 0)]:
            sol = None
            for a_, b_ in ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)):
                D = e1[a_] * e2[b_] - e1[b_] * e2[a_]
                if D:
                    x = F(v[a_] * e2[b_] - v[b_] * e2[a_], D)
                    y = F(e1[a_] * v[b_] - e1[b_] * v[a_], D)
                    sol = (x, y)
                    break
            if sol[0].denominator != 1 or sol[1].denominator != 1:
                raise ValueError("non-integral plane coordinates")
            coords.append((int(sol[0]), int(sol[1])))
        if not reflexive_polygon(coords):
            continue
        dirs = set()
        for v in rays:
            if v in inplane:
                continue
            w = tuple(sum(r[k] * v[k] for k in range(4)) for r in perp)
            g = gcd(abs(w[0]), abs(w[1]))
            if g == 0:
                raise ValueError("ray outside plane projects to zero")
            dirs.add((w[0] // g, w[1] // g))
        fib = {"n_fibre_points": len(inplane), "rho_base": len(dirs) - 2}
        if detail:
            fib["proj_rows"] = [list(r) for r in perp]
            fib["base_rays"] = sorted(dirs)
        fibrations.append(fib)
    return {
        "n_points_nonzero": len(pts), "n_rays": len(rays),
        "n_fibrations": len(fibrations),
        "min_rho_base": min((f["rho_base"] for f in fibrations), default=None),
        "has_P2_base": any(f["rho_base"] == 1 for f in fibrations),
        "all_rho_ge_2": bool(fibrations) and all(f["rho_base"] >= 2 for f in fibrations),
        **({"fibrations": fibrations} if detail else {}),
    }


def main():
    ddir = Path(sys.argv[1])
    rec = json.loads((HERE / "outputs" / "ks_recount.json").read_text())
    per_pair = {}
    totals = {"polytopes": 0, "no_fibration": 0, "has_P2_base": 0, "all_rho_ge_2": 0}
    for pair, info in sorted(rec["cgi_counts"].items()):
        a, b = (int(x) for x in pair.split(","))
        body = (ddir / f"cgi_{a}_{b}.html").read_bytes()
        import hashlib
        if hashlib.sha256(body).hexdigest() != info["sha256"]:
            raise SystemExit(f"hash mismatch for {pair}")
        res = [screen_polytope(v) for h11, h21, v in parse_bodies(body.decode("latin-1"))
               if (h11, h21) == (a, b)]
        if len(res) != info["count"]:
            raise SystemExit(f"parsed {len(res)} polytopes for {pair}, expected {info['count']}")
        per_pair[pair] = {
            "polytopes": len(res),
            "no_fibration": sum(r["n_fibrations"] == 0 for r in res),
            "has_P2_base": sum(r["has_P2_base"] for r in res),
            "all_rho_ge_2": sum(r["all_rho_ge_2"] for r in res),
            "min_rho_base": min((r["min_rho_base"] for r in res if r["min_rho_base"] is not None),
                                default=None),
        }
        for k in totals:
            totals[k] += per_pair[pair][k] if k != "polytopes" else len(res)
    out = {"method": "2D reflexive subpolytope scan of Delta* (no triangulation)",
           "totals": totals, "per_pair": per_pair}
    (HERE / "outputs" / "fibration_screen.json").write_text(
        json.dumps(out, indent=1, sort_keys=True, allow_nan=False) + "\n")
    print(json.dumps(totals, sort_keys=True))


if __name__ == "__main__":
    main()
