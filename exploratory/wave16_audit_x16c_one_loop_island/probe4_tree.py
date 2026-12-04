"""Probe 4c: the type-II tree point on 16C's one-loop finite-transfer system (R = 8, 4x, q0 = 4e-4).

The tree point (g0, g2, g3, g4) = (2 zeta3, zeta5, 2 zeta3^2, zeta7/2) is irrational, so an exact
interior statement needs exact rational witnesses at every corner of a small box around it
(convexity of the feasible Wilson set then contains the point). This probe tries the 8 corners
of the (g0, g2, g3) box of half-width 2^-16 with g4 free (projection), and the 16 corners of the
full (g0, g2, g3, g4) box (the point itself), on 16C's model (Bessel tail kept) and on the
surrogate-free model, without the wave-norm screen (the screen is not positivity).
Every corner witness is accepted only by the audit's own checker.

The heterotic Attack 1 control (g0 = 2 zeta3 + 1 plus a massless dilaton pole) cannot be tested
here: 16C's one-loop MHV source has no dilaton exchange term.

Usage: python probe4_tree.py [full]
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from fractions import Fraction

import mpmath as mp

import x16c_exact as X

CASE = dict(r=8, q0=.0004, E=.01, p_min=.01, factor=4, J=600)
HALF = Fraction(1, 2 ** 16)


def rat(v, bits=40):
    return Fraction(round(float(v) * 2 ** bits), 2 ** bits)


def boxes(model, centre, dims, rp):
    corners = []
    for signs in itertools.product((-1, 1), repeat=dims):
        t0 = time.time()
        fixed = {i: centre[i] + sg * HALF for i, sg in enumerate(signs)}
        rec = rp.find(model, fixed=fixed, screen=False, tries=[(5, 8, 600), (3, 4, 600), (2, 2, 600)])
        ok = False
        if "weights" in rec:
            ok = X.check_primal(model, rec)["all_exact"]
        corners.append(dict(signs=signs, exact=bool(ok), wilson=rec.get("wilson") if ok else None,
                            phase=[a["phase"] for a in rec["attempts"]], seconds=round(time.time() - t0, 1)))
        print(dims, json.dumps(corners[-1]), flush=True)
        if not ok:
            break
    n = 2 ** dims
    return dict(corners=corners, all_corners_exact=bool(len(corners) == n and all(c["exact"] for c in corners)))


def main(full=False):
    import reproduce as rp
    z3, z5, z7 = mp.zeta(3), mp.zeta(5), mp.zeta(7)
    point = dict(g0=2 * z3, g2=z5, g3=2 * z3 ** 2, g4=z7 / 2)
    centre = [rat(point[k]) for k in ("g0", "g2", "g3", "g4")]
    path = X.HERE / "results" / "probe4_tree.json"
    out = json.loads(path.read_text()) if path.exists() else {}
    out.update(case=CASE, tree_point={k: float(v) for k, v in point.items()}, half_width=str(HALF),
               rational_centre=[str(c) for c in centre])
    out.setdefault("models", {})
    for tail in (True, False):
        key = "bessel_tail" if tail else "no_tail"
        model = X.make_model(CASE, tail=tail)
        entry = out["models"].get(key, {})
        if not full:
            entry["projection_g0_g2_g3_g4_free"] = boxes(model, centre, 3, rp)
        else:
            entry["full_point_g0_g2_g3_g4"] = boxes(model, centre, 4, rp)
        out["models"][key] = entry
    out["heterotic"] = "undecided: 16C's one-loop MHV source has no massless dilaton pole; not testable without extending the source"
    path.write_text(json.dumps(out, indent=1, allow_nan=False) + "\n")


if __name__ == "__main__":
    main(full=len(sys.argv) > 1 and sys.argv[1] == "full")
