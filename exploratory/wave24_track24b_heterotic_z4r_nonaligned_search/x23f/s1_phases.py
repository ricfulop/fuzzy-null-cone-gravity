"""Audit X23F probe 1-2: elementary-field phases on the 15 frozen strata.

For a discrete part e (9 exponents) and a Cartan lift u (real 16-vector), the
abelian/geometric phase of a field f is  alpha_f = e.geo(f)/N + pab(f).u  (turns).
Compatibility (the frozen class): every listed invariant I has
alpha_I = sum of its constituents' alpha = 0 mod 1, the 15 matter multiplets have
the prescribed phase (parity 1/2, Z4R 1/4), the light Higgs pair (hb1, h1) has 0,
and the theta charge e1+e2+e3 is even (parity) or 1 mod 4 (Z4R).

Certified statements (exact integer arithmetic, exact.py):
- contrast alpha_{x_i} - alpha_{x_1} is fixed for every compatible lift iff
  pab(x_i)-pab(x_1) lies in the Z-span of the constraint rows; the integer
  combination is the certificate and gives the fixed value.
- full-group scan: for every one of the 4096 discrete parts, whether the listed
  constraints are solvable, and whether they stay solvable after adding one of the
  two Pluecker-forced cross-baryon pairs {x1x2x4, x1x3x5} or {x1x2x5, x1x3x4}.
"""
import json
import os
from fractions import Fraction as F
from itertools import product

import exact as X
import spectrum as S

HERE = os.path.dirname(os.path.abspath(__file__))
PRESCRIBED = {"parity": F(1, 2), "z4r": F(1, 4)}


def load_frozen():
    with open(os.path.join(HERE, "frozen_witnesses.json"), encoding="utf-8") as fh:
        return json.load(fh)


def inv_fields(name):
    return name.split("*")


def inv_data(fields, name):
    q = tuple(F(0) for _ in range(16))
    g = [0] * 9
    for f in inv_fields(name):
        fd = fields[f]
        q = tuple(a + b for a, b in zip(q, fd["pab"]))
        gg = S.geo(fd)
        g = [a + b for a, b in zip(g, gg)]
    return q, tuple(g)


def constraint_rows(fields, support, kind, e, extra=()):
    """Rows (pab-part) and right-hand sides b with  row.u = b (mod 1)."""
    A, b, labels = [], [], []
    for name in list(support) + list(extra):
        q, g = inv_data(fields, name)
        A.append(list(q))
        b.append(-S.geo_phase(e, g))
        labels.append(name)
    for m in S.MATTER:
        fd = fields[m]
        A.append(list(fd["pab"]))
        b.append(PRESCRIBED[kind] - S.geo_phase(e, S.geo(fd)))
        labels.append(m)
    for hgs in S.LIGHT_HIGGS:
        fd = fields[hgs]
        A.append(list(fd["pab"]))
        b.append(-S.geo_phase(e, S.geo(fd)))
        labels.append(hgs)
    return A, b, labels


def theta_ok(kind, e):
    t = (e[0] + e[1] + e[2]) % 4
    return t % 2 == 0 if kind == "parity" else t == 1


def contrast(fields, A, b, e, i, j="x1"):
    """Fixed value of alpha_i - alpha_j for all compatible lifts, with certificate, or None."""
    c = [a - bb for a, bb in zip(fields[i]["pab"], fields[j]["pab"])]
    k = X.zspan_coeffs(A, c)
    if k is None:
        return None, None
    val = S.geo_phase(e, S.geo(fields[i])) - S.geo_phase(e, S.geo(fields[j]))
    val += sum((F(kk) * bb for kk, bb in zip(k, b)), F(0))
    return X.frac_mod1(val), k


def hidden_weights(fields, name, data):
    """Set of SU(3)_h weights (projection onto the SU(3)_h root span) of a field."""
    import engine as E
    others = [r for r in data["roots"] if r not in data["su3h"]]
    out = set()
    for w in fields[name]["weights"]:
        perp = E.project_out([w], others)[0][0]          # component orthogonal to non-SU3h roots
        ab = E.project_out([w], data["roots"])[0][0]     # abelian part
        out.add(tuple(a - c for a, c in zip(perp, ab)))
    return out


def multiset_equal(a, b):
    return sorted(a) == sorted(b)


CROSS_PAIRS = (("x1*x2*x4", "x1*x3*x5"), ("x1*x2*x5", "x1*x3*x4"))


def analyse(full_scan=True):
    data = S.build()
    fields = data["fields"]
    fz = load_frozen()
    # representation check: x1..x5 share one SU(3)_h weight set, xb1..xb5 the negated one
    hw = {n: hidden_weights(fields, n, data) for n in ["x1", "x2", "x3", "x4", "x5", "xb1", "xb2", "xb3", "xb4", "xb5"]}
    same_x = all(hw["x%d" % i] == hw["x1"] for i in range(2, 6))
    neg = set(tuple(-a for a in w) for w in hw["x1"])
    same_xb = all(hw["xb%d" % i] == neg for i in range(1, 6))
    res = {"rep_check": {"x_all_same_triplet_weights": same_x, "xb_all_conjugate": same_xb,
                         "n_hidden_weights_x1": len(hw["x1"])}, "runs": {}}
    for w in fz["witnesses"]:
        e = w["element"]
        kind = w["kind"]
        sup = w["support"]
        A, b, labels = constraint_rows(fields, sup, kind, e)
        ok, _ = X.solvable_mod1(A, b)
        u = X.solve_mod1(A, b) if ok else None
        r = {"kind": kind, "element": e, "theta_ok": theta_ok(kind, e), "solvable": ok,
             "both_baryons_listed": ("x1*x4*x5" in sup and "x1*x2*x3" in sup),
             "n_support": len(sup)}
        cons = {}
        certs = {}
        for i in ["x2", "x3", "x4", "x5"]:
            v, k = contrast(fields, A, b, e, i)
            cons[i] = None if v is None else str(v)
            certs[i] = None if k is None else {labels[j]: kk for j, kk in enumerate(k) if kk}
        r["contrasts_rel_x1"] = cons
        r["certificates"] = certs
        if all(cons[i] is not None for i in cons):
            m145 = [F(0), F(cons["x4"]), F(cons["x5"])]
            m123 = [F(0), F(cons["x2"]), F(cons["x3"])]
            r["multiset_x1x4x5"] = [str(x) for x in sorted(m145)]
            r["multiset_x1x2x3"] = [str(x) for x in sorted(m123)]
            r["S1_elementary"] = "PASS" if multiset_equal(m145, m123) else "FAIL"
            # cross-baryon phases (complete-invariant formulation)
            cb = {}
            for pair in CROSS_PAIRS:
                for nm in pair:
                    a, bb, cc = nm.split("*")
                    val = X.frac_mod1(F(cons[bb]) + F(cons[cc]) + (F(0) if a == "x1" else F(cons[a])))
                    # phase of x1*xb*xc relative to x1*x2*x3 (= 0 on compatible lifts)
                    rel = X.frac_mod1(val - (F(cons["x2"]) + F(cons["x3"])))
                    cb[nm] = str(rel)
            r["cross_baryon_phase"] = cb
        else:
            r["S1_elementary"] = "OPEN"
        # pair-neutrality test with the recorded element
        r["recorded_pair_solvable"] = [X.solvable_mod1(*constraint_rows(fields, sup, kind, e, pair)[:2])[0]
                                       for pair in CROSS_PAIRS]
        if u is not None:
            r["example_lift_den"] = max(x.denominator for x in u)
        res["runs"][w["id"]] = r
    if full_scan:
        res["full_group_scan"] = full_group_scan(fields, fz)
    return res


def scan_stratum(fields, sup, kind):
    """Counts over all 4096 discrete parts for one support and one prescription."""
    n_theta = n_solv = n_pair = 0
    survivors = []
    Ks = {}
    for extra in [()] + list(CROSS_PAIRS):
        A = constraint_rows(fields, sup, kind, [0] * 9, extra)[0]
        Ks[extra] = X.left_kernel(A)
    for e in product(range(4), range(4), range(4), range(2), range(2), range(2), range(2), range(2), range(2)):
        if not theta_ok(kind, e):
            continue
        n_theta += 1
        b = constraint_rows(fields, sup, kind, e)[1]
        if not all(X.frac_mod1(sum((F(a) * bb for a, bb in zip(y, b)), F(0))) == 0 for y in Ks[()]):
            continue
        n_solv += 1
        pair_ok = []
        for pair in CROSS_PAIRS:
            b2 = constraint_rows(fields, sup, kind, e, pair)[1]
            pair_ok.append(all(X.frac_mod1(sum((F(a) * bb for a, bb in zip(y, b2)), F(0))) == 0 for y in Ks[pair]))
        if any(pair_ok):
            n_pair += 1
            survivors.append(list(e))
    return {"discrete_parts_theta_ok": n_theta, "solvable_listed": n_solv,
            "solvable_with_a_cross_pair": n_pair, "survivors": survivors[:10]}


def full_group_scan(fields, fz):
    """All 4096 discrete parts x all Cartan lifts, per distinct support, both prescriptions."""
    strata = {}
    members = {}
    for w in fz["witnesses"]:
        key = tuple(sorted(w["support"]))
        if key not in strata:
            strata[key] = w["id"]
        members.setdefault(strata[key], []).append(w["id"])
    out = {"distinct_strata": len(strata), "members": members, "scan": {}}
    for key, rep in strata.items():
        out["scan"][rep] = {kind: scan_stratum(fields, list(key), kind) for kind in ("parity", "z4r")}
    return out


if __name__ == "__main__":
    import sys
    r = analyse(full_scan="--scan" in sys.argv)
    print(json.dumps(r, indent=1, default=str)[:6000])
