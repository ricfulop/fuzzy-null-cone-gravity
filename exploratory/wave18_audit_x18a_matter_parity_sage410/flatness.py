"""Audit X18A: forced vanishing of the coefficients d_i on base torus orbits and a
generic flatness screen for the (W2,W3) assignment.

For a point p in the torus orbit O(tau) of a base cone tau and a choice of fiber
component (lift sigma: e0 or e1 over W2, f0/f1/f2 over W3), the fiber of Y is cut
by sum_i d_i(p) * (exceptional factor) * (fiber monomial).  The b_i whose
exceptional factor contains a ray of sigma drop out.  The fiber component is
contained in Y iff every surviving d_i vanishes at p.  On O(tau) a section with
no monomial is identically zero, one monomial is a unit, otherwise it has zeros.
With k surviving non-unit sections and orbit dimension d, generic coefficients
give a non-flat locus of expected dimension d - k (flag k <= d).
"""
import json
from itertools import product
from pathlib import Path

from fivefold import B_EXC, Model


def screen(w2, w3):
    m = Model(w2, w3)
    sec = m.coefficient_sections()
    base_cones = [frozenset(int(n[1:]) for n in c) for c in m.base.faces]
    out = {"section_counts": {str(i): len(v) for i, v in sorted(sec.items())}, "forced_zero": [], "flags": []}
    for tau in sorted(base_cones, key=lambda c: (len(c), sorted(c))):
        d = 3 - len(tau)
        restricted = {}
        for i, mons in sec.items():
            live = [e for e in mons if all(e[j] == 0 for j in tau)]
            restricted[i] = len(live)
        zero = sorted(i for i, n in restricted.items() if n == 0)
        if zero and len(tau) >= 1:
            out["forced_zero"].append({"base_cone": sorted(tau), "d_identically_zero": zero})
        choices = [m.pull[j] for j in sorted(tau)]
        for lift in product(*choices):
            sigma = set(lift)
            if any(set(g) <= sigma for g in m.sr):
                continue
            surv = [i for i in sec if not (set(B_EXC[i]) & sigma)]
            live = [i for i in surv if restricted[i] > 0]
            units = [i for i in live if restricted[i] == 1]
            k = len(live)
            if units:
                continue
            if k <= d:
                out["flags"].append({"base_cone": sorted(tau), "lift": sorted(sigma),
                                     "surviving_nonunit": live, "orbit_dim": d})
    return out


if __name__ == "__main__":
    res = {f"{a}_{b}": screen(a, b) for a, b in ((4, 6), (2, 3))}
    path = Path(__file__).resolve().parent / "flatness.json"
    path.write_text(json.dumps(res, indent=1, allow_nan=False, sort_keys=True) + "\n")
    print(json.dumps(res, indent=1)[:4000])
