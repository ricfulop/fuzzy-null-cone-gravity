"""Route E2 for chi(Y4): symbolic pushforward on a general base (independent of route E1).

Y4 is the proper transform of W = y^2 z - x^3 - s^3 f3 x z^2 - s^5 g5 z^3 in the projective
bundle X0 = P(O + L^2 + L^3) -> B, blown up along the seven Appendix B centres. Pushforwards:
  * blowup along a complete intersection of d divisors Z_1..Z_d (Esole-Jefferson-Kang,
    arXiv:1703.00905, Thm 1.8): f_* E^k = (-1)^(d-1) Z_1...Z_d h_{k-d}(Z) for k >= 1,
    f_* 1 = 1 (h = complete homogeneous symmetric polynomial, zero in negative degree);
  * projective bundle (EJK Thm 1.9 for P(O + L^2 + L^3)):
    pi_* H^a = -(-2)^a L^(a-2) / 2 + (-3)^a L^(a-2) / 3 for a >= 2, and 0 for a = 0, 1;
  * Chern class of a blowup along a complete intersection (Aluffi):
    c(T X~) = (1 + E) prod_l (1 + Z_l - E) / (1 + Z_l) f^* c(T X).
The result chi(Y4) = int_B P(L, S, c1, c2, c3) is evaluated with exact base intersection
numbers of B~ (computed on the toric 4-fold X~, int_B~ a = int_X~ a . [B~]).
Pure Python, exact Fraction arithmetic.
"""
from __future__ import annotations

import itertools
from fractions import Fraction as Fr

import base

VARS = ["H", "L", "S", "c1", "c2", "c3"] + [f"E{i}" for i in range(1, 8)]
IDX = {v: i for i, v in enumerate(VARS)}
WEIGHT = [1, 1, 1, 1, 2, 3] + [1] * 7
NV = len(VARS)
DEG = 5          # dim X0 = dim B + 2
CENTRES = [("x", "y", "s"), ("y", "e1"), ("x", "e2"), ("y", "e3"), ("e2", "e3"), ("e2", "e4"), ("e4", "e5")]
W_MULT = [2, 1, 1, 1, 1, 1, 1]


def wdeg(e):
    return sum(a * w for a, w in zip(e, WEIGHT))


def var(name, c=1):
    e = [0] * NV
    e[IDX[name]] = 1
    return {tuple(e): Fr(c)}


def const(c):
    return {tuple([0] * NV): Fr(c)} if c else {}


def add(*ps):
    out = {}
    for p in ps:
        for k, v in p.items():
            out[k] = out.get(k, 0) + v
    return {k: v for k, v in out.items() if v}


def scale(p, c):
    return {k: v * c for k, v in p.items() if v * c}


def mul(p, q, maxdeg=DEG):
    out = {}
    for a, x in p.items():
        da = wdeg(a)
        for b, y in q.items():
            if da + wdeg(b) > maxdeg:
                continue
            k = tuple(i + j for i, j in zip(a, b))
            out[k] = out.get(k, 0) + x * y
    return {k: v for k, v in out.items() if v}


def power(p, n, maxdeg=DEG):
    out = const(1)
    for _ in range(n):
        out = mul(out, p, maxdeg)
    return out


def inv1(p):
    """(1 + p)^(-1) for p of positive degree, truncated."""
    out, pw = const(1), const(1)
    for k in range(1, DEG + 1):
        pw = mul(pw, p)
        out = add(out, scale(pw, (-1) ** k))
    return out


def h_complete(zs, k):
    if k < 0:
        return {}
    out = {}
    for combo in itertools.combinations_with_replacement(range(len(zs)), k):
        t = const(1)
        for i in combo:
            t = mul(t, zs[i], 99)
        out = add(out, t)
    return out if k else const(1)


def chi_polynomial():
    """chi(Y4) as a polynomial in L, S, c1, c2, c3 of the base (top-degree part)."""
    H, L, S = var("H"), var("L"), var("S")
    cls = {"z": H, "x": add(H, scale(L, 2)), "y": add(H, scale(L, 3)), "s": S}
    c = add(const(1), var("c1"), var("c2"), var("c3"))
    for k in ("z", "x", "y"):
        c = mul(c, add(const(1), cls[k]))
    w = add(scale(H, 3), scale(L, 6))
    history = []
    for k, (centre, m) in enumerate(zip(CENTRES, W_MULT)):
        e = var(f"E{k + 1}")
        zs = [cls[n] for n in centre]
        fac = add(const(1), e)
        for z in zs:
            fac = mul(fac, mul(add(const(1), z, scale(e, -1)), inv1(z)))
        c = mul(c, fac)
        for n in centre:
            cls[n] = add(cls[n], scale(e, -1))
        cls[f"e{k + 1}"] = e
        w = add(w, scale(e, -m))
        history.append(zs)
    integrand = mul(mul(w, c), inv1(w))
    expr = {k: v for k, v in integrand.items() if wdeg(k) == DEG}
    for k in reversed(range(len(CENTRES))):
        ie = IDX[f"E{k + 1}"]
        zs = history[k]
        d = len(zs)
        prod = const(1)
        for z in zs:
            prod = mul(prod, z, 99)
        cache = {}
        out = {}
        for mon, coef in expr.items():
            a = mon[ie]
            rest = list(mon)
            rest[ie] = 0
            rest = {tuple(rest): coef}
            if a == 0:
                out = add(out, rest)
                continue
            if a not in cache:
                cache[a] = scale(mul(prod, h_complete(zs, a - d), 99), (-1) ** (d - 1))
            out = add(out, mul(rest, cache[a], 99))
        expr = out
    iH, iL = IDX["H"], IDX["L"]
    out = {}
    for mon, coef in expr.items():
        a = mon[iH]
        if a < 2:
            continue
        m = list(mon)
        m[iH] = 0
        m[iL] += a - 2
        f = Fr(-(-2) ** a, 2) + Fr((-3) ** a, 3)
        out = add(out, {tuple(m): coef * f})
    assert all(wdeg(k) == 3 for k in out)
    return out


def as_text(p):
    terms = []
    for mon, c in sorted(p.items()):
        mono = "*".join(f"{v}^{a}" if a > 1 else v for v, a in zip(VARS, mon) if a)
        terms.append(f"{c}*{mono}")
    return " + ".join(terms)


def base_numbers(lift="L1+"):
    """Exact int_B~ of the degree-3 monomials in L, S, c1(B~), c2(B~), c3(B~)."""
    if lift == "X":
        xt, steps = base.fan_x(), []
    else:
        xt, steps = base.fan_lift(lift), base.lift_steps(lift)
    integ4 = xt.make_integrator()
    n = len(xt.rays)
    lv = {"zA": 1, "u6": 1, "u4": 1, "u5": 1, "u3": 1}
    bco = {"zA": 1, "u6": 5, "u4": 5, "u5": 2, "u3": 3}
    for face, new in steps:
        lv[new] = sum(lv.get(f, 0) for f in face)
        bco[new] = sum(bco.get(f, 0) for f in face) - 1      # proper transform, multiplicity 1
    Lc = {xt.index(k): v for k, v in lv.items() if v}
    Bc = {xt.index(k): v for k, v in bco.items() if v}
    Sc = {xt.index("zA"): 1}

    def lin(d):
        return {(i,): c for i, c in d.items() if c}

    def pm(p, q, maxdeg=4):
        out = {}
        for a, x in p.items():
            for b, y in q.items():
                if len(a) + len(b) > maxdeg:
                    continue
                kk = tuple(sorted(a + b))
                out[kk] = out.get(kk, 0) + x * y
        return {k: v for k, v in out.items() if v}

    def integ(p):
        return sum(cf * integ4(k) for k, cf in pm(p, lin(Bc)).items() if len(k) == 4)

    tot = {(): 1}
    for i in range(n):
        tot = pm(tot, {(): 1, (i,): 1}, 3)
    inv, pw = {(): 1}, {(): 1}
    for k in range(1, 4):
        pw = pm(pw, lin(Bc), 3)
        for kk, v in pw.items():
            inv[kk] = inv.get(kk, 0) + (-1) ** k * v
    cb = pm(tot, inv, 3)
    gens = {"L": lin(Lc), "S": lin(Sc)}
    for d in (1, 2, 3):
        gens[f"c{d}"] = {k: v for k, v in cb.items() if len(k) == d}
    nums = {}
    # c1(B~) = L|B~ (Calabi-Yau condition): checked by pairing c1 - L with all degree-2 classes
    diff = {k: gens["c1"].get(k, 0) - gens["L"].get(k, 0) for k in set(gens["c1"]) | set(gens["L"])}
    c1_is_L = all(integ(pm(lin({i: 1}), pm(lin({j: 1}), diff))) == 0 for i in range(n) for j in range(n))
    for mon in itertools.product(range(4), repeat=5):
        if sum(a * w for a, w in zip(mon, (1, 1, 1, 2, 3))) != 3:
            continue
        p = {(): 1}
        for g, a in zip(("L", "S", "c1", "c2", "c3"), mon):
            for _ in range(a):
                p = pm(p, gens[g], 3)
        nums[mon] = integ(p)
    return nums, c1_is_L


def evaluate(poly, nums):
    tot = Fr(0)
    for mon, c in poly.items():
        assert all(a == 0 for a in mon[:1] + mon[6:])
        tot += c * nums[tuple(mon[1:6])]
    return tot


def run():
    P = chi_polynomial()
    out = {"chi_polynomial": as_text(P), "per_base": {}}
    for lift in ("X", "L1", "L1+", "L2+", "L3+"):
        nums, c1_is_L = base_numbers(lift)
        chi = evaluate(P, nums)
        out["per_base"][lift] = {
            "chi": str(chi), "c1_equals_L": c1_is_L, "chi_B": nums[(0, 0, 0, 0, 1)],
            "c1c2_B": nums[(0, 0, 1, 1, 0)], "L3": nums[(3, 0, 0, 0, 0)], "L2S": nums[(2, 1, 0, 0, 0)],
            "LS2": nums[(1, 2, 0, 0, 0)], "S3": nums[(0, 3, 0, 0, 0)]}
    return out


if __name__ == "__main__":
    import json
    import time
    t0 = time.process_time()
    res = run()
    res["cpu_seconds"] = round(time.process_time() - t0, 1)
    print(json.dumps(res, indent=1))
