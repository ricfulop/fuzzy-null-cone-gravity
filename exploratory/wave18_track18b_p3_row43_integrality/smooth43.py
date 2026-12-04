"""Chart-by-chart smoothness certificate of an explicit member (passagemath-singular).

PROVENANCE: method adapted from Track 17A, commit 25897e0,
exploratory/wave17_track17a_matter_parity_p3/charts.py:check_fourfold (itself
adapted from 16A ddc1b73 smoothness_check.py): unit-ideal test of the relative
singular locus over GF(p) on every z-free chart, with
  * linear elimination of Q when one chart coordinate enters Q linearly with a
    constant coefficient (then Y is a hypersurface in C^5 and the test is
    (f, all partials) = (1));
  * otherwise the full ideal (Q, P, all 2x2 minors of Jac(Q, P));
  * the forced-zero overlap rule: if a previously certified chart differs from
    the current one in exactly one coordinate, that coordinate is inverted on
    the overlap, so any singular point not yet excluded has it equal to zero.
The z-free charts cover A = {Q = 0} because z != 0 on A (SR e0 z, e1 z) and
every cone containing z has a z-free neighbour containing the same face.
Usage: smooth43.py <member: gen|tun> <prime>; writes smooth_<member>_<prime>.json
(saved after every chart).
"""
import json
import sys
import time
from math import prod
from pathlib import Path

from sage.all__sagemath_singular import GF, PolynomialRing, matrix

from members43 import member
from toric43 import MONOMIALS, build_fan

HERE = Path(__file__).resolve().parent


def base_poly(ring, coeff, base):
    return sum(ring(c) * prod(u ** k for u, k in zip(base, e)) for e, c in coeff.items())


def is_unit(ring, polys):
    gb = ring.ideal(polys).groebner_basis()
    return len(gb) == 1 and gb[0] == 1


def chart_equations(ring, cone, mem):
    gens = ring.gens()
    coords = dict(zip(cone, gens))
    v = lambda n: coords.get(n, ring.one())
    w = v("f0") * v("f1") * v("f2")
    base = (w, v("a"), v("b"), v("c"))
    q = v("e0") * v("e1") - v("z") * base_poly(ring, mem["W2"], base)
    d = {i: base_poly(ring, p, base) for i, p in mem["d"].items()}
    f = sum(d[i] * prod(v(n) for n in m.split()) * (1 if "e0" in m.split() else v("z"))
            for i, m in MONOMIALS.items())
    return q, f, coords


def certify(mem_name, prime):
    mem = member(mem_name)
    rays, cones = build_fan()
    zfree = [tuple(sorted(c)) for c in cones if "z" not in c]
    ring = PolynomialRing(GF(prime), [f"u{i}" for i in range(6)], order="degrevlex")
    out_path = HERE / f"smooth_{mem_name}_{prime}.json"
    result = {"member": mem_name, "prime": prime, "n_z_free_charts": len(zfree), "charts": []}
    pending = list(zfree)
    covered = []
    while pending:
        def boundary(cone):
            diffs = [set(cone) - set(pre) for pre in covered]
            return sorted(set().union(*(dd for dd in diffs if len(dd) == 1)))
        cone = max(pending, key=lambda c: (len(boundary(c)), c))
        pending.remove(cone)
        t0 = time.time()
        q, f, coords = chart_equations(ring, cone, mem)
        zero = {coords[n]: ring.zero() for n in boundary(cone)}
        gens = ring.gens()
        linear = next((x for x in gens if x not in zero and q.derivative(x).is_constant()
                       and q.derivative(x) != 0), None)
        if linear is not None:
            f2 = f.subs({linear: linear - q / q.derivative(linear)})
            eqs = [f2] + [f2.derivative(x) for x in gens if x != linear]
            method = "eliminate " + [n for n, g in coords.items() if g == linear][0]
        else:
            jac = matrix(ring, [[h.derivative(x) for x in gens] for h in (q, f)])
            eqs = [q, f] + list(jac.minors(2))
            method = "full 2x2 minors"
        eqs = [e.subs(zero) if zero else e for e in eqs] + list(zero)
        unit = is_unit(ring, eqs)
        rec = {"cone": list(cone), "forced_zero": boundary(cone), "method": method,
               "unit": bool(unit), "seconds": round(time.time() - t0, 2)}
        result["charts"].append(rec)
        result["all_unit"] = all(r["unit"] for r in result["charts"])
        result["complete"] = not pending and result["all_unit"]
        out_path.write_text(json.dumps(result, indent=1, allow_nan=False) + "\n")
        print(json.dumps(rec), flush=True)
        if not unit:
            raise SystemExit(f"singular or unexpected on {cone} mod {prime}")
        covered.append(cone)
    return result


if __name__ == "__main__":
    certify(sys.argv[1], int(sys.argv[2]))
