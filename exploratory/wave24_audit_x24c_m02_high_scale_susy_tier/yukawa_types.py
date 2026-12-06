"""Perturbative operator screen and Yukawa-type test for the 22B tetraquadric line-bundle targets.

X is the tetraquadric hypersurface in A = (P^1)^4 with normal bundle N = O(2,2,2,2); V = sum L_a,
a = 0..4.  10_a ~ H^1(L_a), 5b_{ab} ~ H^1(L_a L_b), 5_{ab} ~ H^1(L_a^* L_b^*), 1_{ab} ~ H^1(L_a L_b^*).
S(U(1)^5) charges: 10_a -> e_a, 5b_{ab} -> e_a + e_b, 5_{ab} -> -e_a - e_b, 1_{ab} -> e_a - e_b;
a product is allowed iff its charge is a multiple of (1,1,1,1,1).  VEV singlets are the sheet's
support roots; holomorphic insertions use non-negative powers only.  The perturbative VEV order p is
the minimal number of insertions.  Non-perturbative (axion/instanton) charge violation is NOT screened.

Type test (Blesneag-Buchbinder-Candelas-Lukas 1512.05322): from the Koszul sequence, a class in
H^1(X,K) is type 1 when it comes from H^1(A,K) and H^2(A, N^* K) = 0.  A renormalizable coupling whose
three classes are all type 1 vanishes identically.  Bott on P^1: h^0(O(k)) = k+1 (k >= 0),
h^1(O(k)) = -k-1 (k <= -2), nothing for k = -1; Kunneth on (P^1)^4.
"""
from __future__ import annotations

import itertools
from math import prod

import common as C

N_DEG = (2, 2, 2, 2)


def h_ambient(k):
    """Return {q: dim} of H^q((P^1)^4, O(k))."""
    if any(x == -1 for x in k):
        return {}
    q = sum(1 for x in k if x <= -2)
    d = prod((x + 1) if x >= 0 else (-x - 1) for x in k)
    return {q: d}


def koszul_type(k):
    """Type data of H^1(X, O(k)) for the tetraquadric."""
    hA = h_ambient(k)
    hN = h_ambient(tuple(a - b for a, b in zip(k, N_DEG)))
    t1 = hA.get(1, 0)
    t2 = hN.get(2, 0)
    if t1 and not t2:
        kind = "type1"
    elif t2 and not t1:
        kind = "type2"
    elif t1 and t2:
        kind = "mixed"
    else:
        kind = "none"
    return {"H1_A": t1, "H2_A_NstarK": t2, "kind": kind}


def vec(*xs):
    return tuple(sum(c) for c in zip(*xs))


def neg(x):
    return tuple(-c for c in x)


def e(i):
    return tuple(1 if j == i else 0 for j in range(5))


def sectors(sheet):
    """Group the sheet's fields into sectors with component content."""
    out = {}
    for f in sheet["fields"]:
        kind = f["kind"]
        idx = tuple(int(x) for x in f["sector"][1:])
        key = (kind, idx)
        out.setdefault(key, {})
        out[key][f["component"]] = out[key].get(f["component"], 0) + f["mult"]
    return out


def charge(key):
    kind, idx = key
    if kind == "10":
        return e(idx[0])
    if kind == "5b":
        return vec(e(idx[0]), e(idx[1]))
    if kind == "5":
        return neg(vec(e(idx[0]), e(idx[1])))
    if kind == "1":
        return vec(e(idx[0]), neg(e(idx[1])))
    raise ValueError(kind)


def bundle(key, deg):
    kind, idx = key
    L = [tuple(r) for r in deg]
    if kind == "10":
        return L[idx[0]]
    if kind == "5b":
        return vec(L[idx[0]], L[idx[1]])
    if kind == "5":
        return neg(vec(L[idx[0]], L[idx[1]]))
    if kind == "1":
        return vec(L[idx[0]], neg(L[idx[1]]))
    raise ValueError(kind)


def vev_order(q, roots, nmax=12):
    """Minimal p = sum n_r with q + sum n_r rho_r in Z(1,1,1,1,1), n_r >= 0; None if impossible."""
    if sum(q) % 5:
        return None
    k = sum(q) // 5
    target = tuple(k - c for c in q)          # need sum n_r rho_r = target
    rhos = [vec(e(a), neg(e(b))) for a, b in roots]
    best = None
    for ns in itertools.product(range(nmax + 1), repeat=len(rhos)):
        s = tuple(sum(n * r[i] for n, r in zip(ns, rhos)) for i in range(5))
        if s == target:
            p = sum(ns)
            best = p if best is None or p < best else best
    return best


def classify(sec):
    """Split 5b sectors into matter (has T) and Higgs-only (D without T)."""
    tens = [k for k in sec if k[0] == "10"]
    fb_matter = [k for k in sec if k[0] == "5b" and sec[k].get("T", 0) > 0]
    fb_higgs = [k for k in sec if k[0] == "5b" and sec[k].get("T", 0) == 0 and sec[k].get("D", 0) > 0]
    five = [k for k in sec if k[0] == "5"]
    return tens, fb_matter, fb_higgs, five


def screen_target(name, sheet):
    deg = sheet["degrees"]
    roots = [tuple(r) for r in sheet["support_root_pairs_0_based"]]
    sec = sectors(sheet)
    tens, fbm, fbh, five = classify(sec)
    ops = {
        # (label, list of sector pools, component names)
        "QLd": [tens, fbm, fbm],
        "udd": [tens, fbm, fbm],
        "LLe": [tens, fbm, fbm],
        "Yd": [tens, fbh, fbm],
        "Yu": [tens, tens, five],
        "LHu_bilinear": [fbm, five],
        "mu_bilinear": [fbh, five],
        "QQQL_d5": [tens, tens, tens, fbm],
    }
    res = {}
    for op, pools in ops.items():
        classes = []
        seen = set()
        for combo in itertools.product(*pools):
            key = tuple(sorted(combo)) if op not in ("QLd", "Yd", "Yu", "LHu_bilinear", "mu_bilinear") else combo
            if key in seen:
                continue
            seen.add(key)
            q = vec(*[charge(c) for c in combo])
            p = vev_order(q, roots)
            entry = {"sectors": [[c[0], list(c[1])] for c in combo], "vev_order": p}
            if p is not None and len(combo) == 3 and p == 0:
                types = [koszul_type(bundle(c, deg)) for c in combo]
                entry["types"] = [t["kind"] for t in types]
                entry["bbcl_vanishes"] = all(t["kind"] == "type1" for t in types)
            if p == 0 and len(combo) == 2:
                # a charge-neutral 5b-5 pair has no holomorphic tree mass, and a neutral product of the
                # (linearly independent) VEV roots needs n = 0: the bilinear is zero perturbatively
                entry["vev_order"] = None
                entry["neutral_pair_no_perturbative_mass"] = True
            if p is not None and len(combo) == 2 and p == 1:
                # bilinear through one VEV singlet: a genuine trilinear 5b-5-1 coupling
                for r in roots:
                    if vev_order(vec(q, charge(("1", r))), []) == 0:
                        sk = ("1", r)
                        trip = list(combo) + [sk]
                        types = [koszul_type(bundle(c, deg)) for c in trip]
                        entry["via_singlet"] = list(r)
                        entry["types"] = [t["kind"] for t in types]
                        entry["bbcl_vanishes"] = all(t["kind"] == "type1" for t in types)
            classes.append(entry)
        allowed = [c for c in classes if c["vev_order"] is not None]
        res[op] = {"n_sector_classes": len(classes), "n_allowed_perturbative": len(allowed),
                   "min_vev_order": min((c["vev_order"] for c in allowed), default=None),
                   "order0_classes": [c for c in allowed if c["vev_order"] == 0],
                   "order1_classes": [c for c in allowed if c["vev_order"] == 1],
                   "classes": classes}
    # renormalizable light-flavour RPV: any order-0 QLd/udd/LLe class that does not vanish by BBCL?
    surv = {op: [c for c in res[op]["order0_classes"] if not c.get("bbcl_vanishes", False)]
            for op in ("QLd", "udd", "LLe")}
    return {"roots": [list(r) for r in roots], "sectors": {f"{k[0]}:{','.join(map(str, k[1]))}": v
                                                         for k, v in sec.items()},
            "ops": res, "order0_RPV_surviving_BBCL": {k: len(v) for k, v in surv.items()},
            "order0_RPV_total": {op: len(res[op]["order0_classes"]) for op in ("QLd", "udd", "LLe")}}


def lambda_eps_requirement(order_prime, order_dprime, bound):
    """Largest VEV ratio eps with eps^(p'+p'') <= bound (O(1) coefficients)."""
    p = order_prime + order_dprime
    return bound ** (1 / p) if p > 0 else None


def screen_all():
    inp = C.load_inputs()
    out = {}
    for name in ("m2", "m4", "m5", "m7", "m8", "BCL-V0"):
        out[name] = screen_target(name, inp["tetraquadric"][name])
        out[name]["counts_24c"] = inp["tetraquadric"][name]["perturbative_trilinear_candidate_counts_24c"]
    return out


if __name__ == "__main__":
    r = screen_all()
    for name, v in r.items():
        print("==", name, "roots", v["roots"], "24C counts", v["counts_24c"])
        for op, d in v["ops"].items():
            print(f"   {op:14s} allowed {d['n_allowed_perturbative']:2d}/{d['n_sector_classes']:2d}"
                  f" min order {d['min_vev_order']}")
            for c in d["order0_classes"] + (d["order1_classes"] if op.endswith("bilinear") else []):
                print("        ", c["sectors"], c["vev_order"], c.get("types"), c.get("bbcl_vanishes"),
                      c.get("via_singlet"))
        print("   order-0 RPV total", v["order0_RPV_total"], "surviving BBCL", v["order0_RPV_surviving_BBCL"])
