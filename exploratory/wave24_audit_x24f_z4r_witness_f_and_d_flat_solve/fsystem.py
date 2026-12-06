"""Audit X24F probe B: the F-term system on the joint fixed space, built independently of 24F.

Construction (exact):
* Chart.  The 28 R0 components with x4, x5 rotated into the aligned slice x4 = x4[1] e_1,
  x5 = x5[2] e_2 by the complexified SU(2) of the SU(3)_h plane they span (any point with
  x4 ^ x5 != 0).  That leaves 26 torus coordinates; every R2 component lies on an axis fixed by
  that SU(2), so F = 0 is preserved.
* Generators.  First fundamental theorem generators of the hidden invariants in the Y = 0 SM
  singlets (engine audit_core.invariant_generators).  Each is restricted symbolically to the
  chart plus R2 components; its R2-degree-0 part is its "active value" and its R2-degree-1 part
  defines F-term cores.
* Superpotential monomials.  core x prod_k I_k^{n_k} (I_k the 27 active generators) with
  character chi(core) + sum n_k chi_k = chi_W modulo the torsion of the frozen group
  (16 gauge coordinates exact, R'_1..3 mod 4, six Z2).  F_psi = d/d psi at R2 = 0.
"""
import os
import sys
from fractions import Fraction as F
from functools import lru_cache

import sympy as sp

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
if os.path.join(HERE, "engine") not in sys.path:
    sys.path.insert(0, os.path.join(HERE, "engine"))

import audit_core as A  # noqa: E402
import fixed_space as FS  # noqa: E402

ALIGNED_DROP = {("x4", 2), ("x5", 1)}
SECTOR_PLANES = FS.SECTOR_PLANES


@lru_cache(maxsize=1)
def chart():
    r0, r2 = FS.r_lists()
    coords = [c for c in r0 if c not in ALIGNED_DROP]
    return {"r0": r0, "r2": r2, "coords": coords}


def _sym(n, i):
    return sp.Symbol("%s_%d" % (n, i))


def field_vector(n):
    """Components of field n on the chart: R0 coords as symbols, R2 components as symbols,
    every other component 0 (axes per engine audit_core.axes)."""
    ch = chart()
    keep = set(ch["coords"]) | set(ch["r2"])
    k = len(FS.comp_weights(n))
    return [(_sym(n, i) if (n, i) in keep else sp.Integer(0)) for i in range(k)]


def generator_poly(g):
    if len(g) == 1:
        return field_vector(g[0])[0]
    vs = [field_vector(n) for n in g]
    if len(g) == 2 and A.block_of(g[0])[0] == "x":
        return sp.expand(sum(a * b for a, b in zip(vs[0], vs[1])))
    if len(g) == 2:
        return sp.expand(vs[0][0] * vs[1][1] - vs[0][1] * vs[1][0])
    return sp.expand(sp.Matrix(vs).det())


@lru_cache(maxsize=1)
def structures():
    ch = chart()
    coord_syms = [_sym(*c) for c in ch["coords"]]
    r2_syms = [_sym(*c) for c in ch["r2"]]
    idx = {s: k for k, s in enumerate(coord_syms)}
    active, cores = [], []
    for g in A.invariant_generators():
        p = generator_poly(g)
        if p == 0:
            continue
        sub0 = {s: 0 for s in r2_syms}
        p0 = sp.expand(p.subs(sub0))
        if p0 != 0:
            terms = sp.Poly(p0, *coord_syms).terms()
            assert len(terms) == 1, (g, p0)          # every active generator is a signed monomial
            exp, cf = terms[0]
            active.append({"gen": g, "exp": tuple(exp), "sign": int(cf)})
            continue
        lin = {}
        for k, s in enumerate(r2_syms):
            d = sp.expand(sp.diff(p, s).subs(sub0))
            if d != 0:
                terms = sp.Poly(d, *coord_syms).terms()
                assert len(terms) == 1, (g, s, d)
                exp, cf = terms[0]
                lin[ch["r2"][k]] = (tuple(exp), int(cf))
        if lin:
            cores.append({"gen": g, "lin": lin})
    assert len(active) == 27, len(active)
    for a in active:
        a["chi"] = A.char_of(list(a["gen"]))
    for c in cores:
        c["chi"] = A.char_of(list(c["gen"]))
    return {"active": active, "cores": cores, "coords": ch["coords"], "r2": ch["r2"],
            "idx": idx}


# ------------------------------------------------------------------ characters and lattices
def chi_w():
    return A.w_char()


def residual(core_chi, n, active):
    tot = list(core_chi)
    for k, p in enumerate(n):
        if p:
            tot = [a + p * b for a, b in zip(tot, active[k]["chi"])]
    return A.sub(chi_w(), tot)


def is_zero_mod(v):
    return all(x == 0 for x in v[:16]) and all(v[16 + j] % m == 0 for j, m in enumerate(A.ORDERS))


def allowed(core_chi, n, active):
    return is_zero_mod(residual(core_chi, n, active))


def neutral(n, active):
    tot = [0] * 25
    for k, p in enumerate(n):
        if p:
            tot = [a + p * b for a, b in zip(tot, active[k]["chi"])]
    return is_zero_mod(tot)


def monomial_exp(n, active, base=None):
    """Chart exponent of prod I_k^{n_k} (times an optional base exponent) and its sign."""
    ncoord = len(active[0]["exp"])
    e = [0] * ncoord if base is None else list(base)
    sgn = 1
    for k, p in enumerate(n):
        if p:
            e = [a + p * b for a, b in zip(e, active[k]["exp"])]
            sgn *= active[k]["sign"] ** p
    return tuple(e), sgn


# ------------------------------------------------------------------ enumeration by degree
def _dfs(active, budget, start, cur, tot, out, want, exact_deg):
    deg = sum(cur)
    if (not exact_deg or deg == budget) and want(tot):
        out.append(tuple(cur))
    if deg == budget:
        return
    for k in range(start, len(active)):
        cur[k] += 1
        ntot = [a + b for a, b in zip(tot, active[k]["chi"])]
        _dfs(active, budget, k, cur, ntot, out, want, exact_deg)
        cur[k] -= 1


def neutral_monomials(max_deg):
    """All nonzero n with sum(n) <= max_deg and character 0 mod torsion."""
    S = structures()
    act = S["active"]
    out = []
    _dfs(act, max_deg, 0, [0] * len(act), [0] * 25, out, is_zero_mod, False)
    return [n for n in out if any(n)]


def dressings_up_to(core_chi, max_deg):
    """All n with sum(n) <= max_deg such that core * prod I^n has the W character."""
    S = structures()
    act = S["active"]
    tgt = chi_w()
    out = []
    _dfs(act, max_deg, 0, [0] * len(act), list(core_chi), out,
         lambda tot: is_zero_mod(A.sub(tgt, tot)), False)
    return out


if __name__ == "__main__":
    S = structures()
    print("active", len(S["active"]), "cores", len(S["cores"]))
    for c in S["cores"]:
        print("*".join(c["gen"]), {"%s[%d]" % k: v[1] for k, v in c["lin"].items()})
