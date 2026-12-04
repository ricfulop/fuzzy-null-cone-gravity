"""Generate lean/TQ22B.lean from lean/TQ22B_core.lean plus model data and certificates, compile it,
and write results/lean_certificates.json.

  uv run --isolated --no-project --with sympy==1.13.3 python -I -B lean_certs.py

Every certificate is computed here and re-checked here in exact integer arithmetic before it is
written; Lean then re-checks it with `decide +kernel` against definitions in the core
(lattice span, Farkas functional, projection rule, operator enumeration).  Python inputs used:
the candidate list, the exact cohomology table (results/cohomology_exact.json), the C2-PASS
configurations (results/scan.json) and the vacuum choices of Tasks 4-5.
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import subprocess
import sys
from itertools import combinations, product

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import sympy as sp  # noqa: E402

from candidates import AGLP_7862_Z2Z2, BCL_V0  # noqa: E402
from exact_linalg import hermite_rows, in_lattice  # noqa: E402
from lattice_tools import integer_kernel  # noqa: E402
from selection import (anomaly_vector, classify_ops, collect, instanton_lattice_rows,  # noqa: E402
                       lattice, operator_instances, pert_allowed, remnant_group)
from task4 import matter_parity  # noqa: E402
from task4b import edge_charge, theta_direction  # noqa: E402

LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
R = os.path.join(HERE, "results")
DIAG = (1, 1, 1, 1, 1)
MODEL_ORDER = ["m1", "m2", "m3", "m4", "m5", "m6", "m7", "m8", "m9", "m10", "bcl"]
KIND = {"10": 0, "10b": 1, "5b": 2, "5": 3, "1": 4}
COMP = {"Q": 0, "u": 1, "e": 2, "T": 0, "D": 1, "S": 0}
ROLE = {"Q": 0, "u": 1, "e": 2, "d": 3, "L": 4, "Hu": 5, "Hd": 6, "S": 7}


def load(name):
    with open(os.path.join(R, name)) as fh:
        return json.load(fh)


def models():
    out = dict(AGLP_7862_Z2Z2)
    out["bcl"] = BCL_V0
    return out


# ---------------------------------------------------------------- Lean literals
def v4(k):
    return "⟨" + ", ".join(str(int(x)) for x in k) + "⟩"


def v5(q):
    return "⟨" + ", ".join(str(int(x)) for x in q) + "⟩"


def lst(items, per_line=None, indent="  "):
    items = list(items)
    if not items:
        return "[]"
    if per_line is None:
        return "[" + ", ".join(items) + "]"
    lines = [", ".join(items[i:i + per_line]) for i in range(0, len(items), per_line)]
    return "[" + (",\n" + indent).join(lines) + "]"


def ints(xs):
    return "[" + ", ".join(str(int(x)) for x in xs) + "]"


# ---------------------------------------------------------------- integer certificates
def dot(a, b):
    return sum(int(x) * int(y) for x, y in zip(a, b))


def egcd(a, b):
    if b == 0:
        return (abs(a), 1 if a >= 0 else -1, 0)
    g, s, t = egcd(b, a % b)
    return g, t, s - (a // b) * t


def allow_cert(gens, q):
    """Integer coefficients c with sum c_i gens_i = q, or None."""
    rows = [list(g) for g in gens] + [list(q)]
    ker = integer_kernel(rows)
    u, g = None, 0
    for w in ker:
        b = w[-1]
        if b == 0:
            continue
        if u is None:
            u, g = list(w), b
            continue
        gg, s, t = egcd(g, b)
        u = [s * x + t * y for x, y in zip(u, w)]
        g = gg
    if u is None or abs(g) != 1:
        return None
    if u[-1] == 1:
        u = [-x for x in u]
    cs = u[:-1]
    assert tuple(sum(c * gi[j] for c, gi in zip(cs, gens)) for j in range(5)) == tuple(q)
    return cs


def forbid_ok(gens, q, cert):
    N, m = cert
    return all(dot(m, g) % N == 0 for g in gens) and dot(m, q) % N != 0


def forbid_cert(gens, q):
    """(N, m): m.g = 0 mod N for every generator, m.q != 0 mod N."""
    H = hermite_rows([list(g) for g in gens])
    assert not in_lattice(list(q), H)
    M = sp.Matrix(H)
    try:
        sol, params = M.T.gauss_jordan_solve(sp.Matrix(list(q)))
        x = sol.subs({p: 0 for p in params})
        in_span = True
    except ValueError:
        in_span = False
    if not in_span:
        for v in M.nullspace():
            den = sp.ilcm(*[sp.fraction(t)[1] for t in v])
            m = [int(t * den) for t in v]
            s = dot(m, q)
            if s:
                cert = (2 * abs(s), m)
                assert forbid_ok(gens, q, cert)
                return cert
        raise RuntimeError("no orthogonal functional")
    j = next(i for i, t in enumerate(x) if not t.is_integer)
    e = sp.Matrix([1 if i == j else 0 for i in range(M.rows)])
    phi, params = M.gauss_jordan_solve(e)
    phi = phi.subs({p: 0 for p in params})
    N = int(sp.ilcm(*[sp.fraction(t)[1] for t in phi]))
    m = [int(t * N) for t in phi]
    cert = (N, m)
    assert forbid_ok(gens, q, cert)
    return cert


def forbid_certs(gens, qs):
    certs = []
    for q in qs:
        if any(forbid_ok(gens, q, c) for c in certs):
            continue
        certs.append(forbid_cert(gens, q))
    return certs


def farkas_ok(vevs, q, y):
    return sum(y) == 0 and all(dot(y, v) >= 0 for v in vevs) and dot(y, q) > 0


def farkas_cert(vevs, q):
    s = sum(q)
    cands = [[5 * x - s for x in q]]
    for size in range(1, 5):
        for U in combinations(range(5), size):
            cands.append([size - (5 if i in U else 0) for i in range(5)])
    for y in cands:
        if farkas_ok(vevs, q, y):
            return y
    return None


def farkas_certs(vevs, qs):
    ys = []
    for q in qs:
        assert not pert_allowed(q, vevs)
        if any(farkas_ok(vevs, q, y) for y in ys):
            continue
        y = farkas_cert(vevs, q)
        assert y is not None, q
        ys.append(y)
    return ys


def pert_witness(vevs, q):
    s = sum(q)
    assert s % 5 == 0
    c = s // 5
    for ns in product(range(7), repeat=len(vevs)):
        tot = [q[i] + sum(n * v[i] for n, v in zip(ns, vevs)) for i in range(5)]
        if all(t == c for t in tot):
            return c, list(ns)
    return None


# ---------------------------------------------------------------- fields in Lean order
def unit(a):
    v = [0] * 5
    v[a] = 1
    return v


def lean_fields(fields):
    m = {(f["kind"], f["component"], tuple(f["charge"])): f["mult"] for f in fields}
    out = []

    def push(kind, comp, q):
        n = m.get((kind, comp, tuple(q)), 0)
        if n:
            out.append((kind, comp, tuple(q), n))

    for a in range(5):
        for comp in ("Q", "u", "e"):
            push("10", comp, unit(a))
        for comp in ("Q", "u", "e"):
            push("10b", comp, [-x for x in unit(a)])
    for a, b in combinations(range(5), 2):
        q = [x + y for x, y in zip(unit(a), unit(b))]
        push("5b", "T", q)
        push("5b", "D", q)
        push("5", "T", [-x for x in q])
        push("5", "D", [-x for x in q])
    for a in range(5):
        for b in range(5):
            if a != b:
                push("1", "S", [x - y for x, y in zip(unit(a), unit(b))])
    assert len(out) == len(fields), "field list not in canonical form"
    return out


def fld_lit(f):
    kind, comp, q, n = f
    return f"⟨{KIND[kind]}, {COMP[comp]}, {v5(q)}, {n}⟩"


# ---------------------------------------------------------------- generator
def main():
    tab = load("cohomology_exact.json")["table"]
    scan = load("scan.json")
    t12 = load("tasks12.json")["models"]
    t4b = load("task4b.json")
    MS = models()
    json_name = {m: ("bcl_v0" if m == "bcl" else m) for m in MODEL_ORDER}
    out = []
    summary = {"theorems": {}, "certificate_counts": {}}

    def thm(name, what):
        summary["theorems"][name] = what

    out.append("\n/-! ## 10. Model data (frozen candidate list, candidates.py) -/\n")
    for m in MODEL_ORDER:
        out.append(f"def {m} : List V4 := {lst([v4(k) for k in MS[m]])}")

    # ---- topology
    out.append("\n/-! ## 11. c1 = 0, D4 equivariance, index -12 and the anomaly bound for every model -/\n")
    for m in MODEL_ORDER:
        d = t12[json_name[m]]
        c2 = [int(x) for x in d["c2V"]]
        assert int(d["index"]) == -12 and d["c1_zero"]
        assert d["anomaly_status"] == "PASS" and all(24 - x >= 0 for x in c2)
        out.append(f"theorem topo_{m} : v4sum {m} = V4.zero ∧ {m}.all inD4 = true ∧ indexV {m} = -12 ∧\n"
                   f"    evenQuad {m} = true ∧ c2V {m} = {v4(c2)} ∧ anomalyOK {m} = true := by decide +kernel")
        thm(f"topo_{m}", f"c1 = 0, every L_a in D4, index = -12, c2(V) = {c2}, c2(TX) - c2(V) >= 0")

    # ---- poly-stability
    out.append("\n/-! ## 12. Poly-stability: exact zero slopes at an interior Kahler point -/\n")
    rational = ["m1", "m2", "m3", "m6", "m7", "m8", "m10", "bcl"]
    for m in rational:
        st = t12[json_name[m]]["polystability"]
        assert st["status"] == "PASS" and st["t_rational"] == [1, 1, 1, 1]
        out.append(f"theorem poly_{m} : slopes {m} ⟨1, 1, 1, 1⟩ = [0, 0, 0, 0, 0] := by decide +kernel")
        thm(f"poly_{m}", "all five slopes vanish at t = (1,1,1,1) in the interior of the Kahler cone")
    for m in ("m4", "m5", "m9"):
        out.append(f"""/-- No positive integer (hence, by `kap_homog`, no positive rational) Kahler point
zeroes every slope of {m}: the slope conditions force kappa ~ (3,3,1,1) and (c - 2a)^2 = 7 a^2. -/
theorem {m}_no_rational_point (t : V4) (ha : 0 < t.a) (hb : 0 < t.b) (hc : 0 < t.c) (hd : 0 < t.d)
    (h : slopes {m} t = [0, 0, 0, 0, 0]) : False := by
  simp only [slopes, {m}, List.map, List.cons.injEq, slope, dotK] at h
  obtain ⟨h1, h2, h3, h4, h5, -⟩ := h
  exact no_point_3311 t ha hb hc hd (by omega) (by omega) (by omega)
/-- The algebraic interior point t = (1, 1, 2 + sqrt 7, 2 + sqrt 7) zeroes every slope of {m} exactly. -/
theorem {m}_algebraic_point : {m}.map (fun k => slope7 k tAlg) = [⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩] := by
  decide +kernel""")
        thm(f"{m}_no_rational_point", "no positive integer/rational Kahler point with all slopes zero")
        thm(f"{m}_algebraic_point", "slopes vanish exactly in Z[sqrt 7] at t = (1,1,2+sqrt7,2+sqrt7)")

    # ---- cohomology table
    out.append("\n/-! ## 13. Equivariant cohomology table (results/cohomology_exact.json) -/\n")
    rows = []
    order = ["0,0", "1,0", "0,1", "1,1"]
    for key, ent in tab.items():
        k = [int(x) for x in key.split(",")]
        blocks = [ints(ent["chars"][c]) for c in order]
        rows.append(f"({v4(k)}, [{', '.join(blocks)}])")
    out.append("def tab : List (V4 × List (List Nat)) :=\n  " + lst(rows, per_line=2, indent="   "))
    out.append("/-- Every row: four character blocks, each with Euler characteristic chi(O(k))/4 (free\n"
               "action, holomorphic Lefschetz), hence total Euler characteristic chi(O(k)) = 2 e3 + 2 e1. -/\n"
               "theorem tab_rows_ok : tab.all rowOK = true := by decide +kernel")
    out.append(f"theorem tab_covers_all_models : {lst(MODEL_ORDER)}.all (tabHas tab) = true := by decide +kernel")
    thm("tab_rows_ok", f"{len(rows)} bundles: per-character Euler characteristics equal chi/4 (HRR + free action)")
    thm("tab_covers_all_models", "every bundle entering any of the 11 spectra is in the table")

    # ---- projection
    out.append("\n/-! ## 14. Downstairs spectra re-derived from the table, and the C2 matter rule -/\n")
    configs = {"bclpub": ("bcl", scan["bcl_v0"]["published_config"])}
    for m in ("bcl", "m1", "m2", "m4", "m5", "m7", "m8"):
        configs[f"{m}c0"] = (m, scan[json_name[m]]["c2_pass_configs"][0])
    F = {}
    for cname, (m, cfg) in configs.items():
        fl = lean_fields(cfg["fields"])
        F[cname] = (m, cfg, fl)
        chis = "[" + ", ".join(f"({c[0]}, {c[1]})" for c in cfg["chis"]) + "]"
        w2 = f"({cfg['w2'][0]}, {cfg['w2'][1]})"
        out.append(f"def F_{cname} : List Fld :=\n  " + lst([fld_lit(f) for f in fl], per_line=3, indent="   "))
        out.append(f"theorem proj_{cname} : fieldsOf tab {m} {chis} {w2} = F_{cname} ∧ c2Rule F_{cname} = true := by\n"
                   f"  decide +kernel")
        thm(f"proj_{cname}", f"{m}, twists {cfg['chis']}, W2 = {cfg['w2']}: projected spectrum equals the listed "
                             f"fields and passes the C2 matter rule")

    # ---- vacua and lattice certificates
    pub_fields = F["bclpub"][1]["fields"]
    m8_fields = F["m8c0"][1]["fields"]
    hdB = (0, 1, 0, 1, 0)
    hd8 = (0, 0, 1, 1, 0)
    vevsNA = [edge_charge(*e) for e in [(1, 0), (3, 0), (3, 2)]]
    vevs8 = [edge_charge(*e) for e in [(2, 4), (3, 4)]]
    vevsF = [edge_charge(*e) for e in [(1, 0), (3, 0), (1, 2), (3, 2)]]   # frozen P_BCL (DESIGN_GATE 5)
    ks_b, ks_8 = MS["bcl"], MS["m8"]

    def gens_of(ks, fields, vevs):
        return [DIAG] + instanton_lattice_rows(ks) + [anomaly_vector(fields)] + [tuple(v) for v in vevs]

    def ops_of(fields, hd):
        return {k: [q for _, q in v] for k, v in operator_instances(fields, hd).items()}

    lean_op = {"QLd": "opQLd F {hd}", "LLe": "opLLe F {hd}", "udd": "opUdd F", "LHu": "opLHu F {hd}",
               "QQQL": "opQQQL F {hd}", "udue": "opUdue F", "Yu": "opYu F", "Yd": "opYd F {hd}", "mu": "opMu F {hd}"}

    def op_expr(k, fname, hdname):
        return lean_op[k].replace("F", f"F_{fname}").replace("{hd}", hdname)

    out.append("\n/-! ## 15. Operator verdicts from the EXACT lattice and the perturbative rule -/\n")
    out.append(f"def hdB : V5 := {v5(hdB)}\ndef hd8 : V5 := {v5(hd8)}")
    out.append(f"def vevsNA : List V5 := {lst([v5(v) for v in vevsNA])}")
    out.append(f"def vevs8 : List V5 := {lst([v5(v) for v in vevs8])}")
    out.append(f"def vevsF : List V5 := {lst([v5(v) for v in vevsF])}")
    out.append("def G_bcl0 : List V5 := gensOf bcl F_bclpub []\n"
               "def G_bclNA : List V5 := gensOf bcl F_bclpub vevsNA\n"
               "def G_bclF : List V5 := gensOf bcl F_bclpub vevsF\n"
               "def G_m80 : List V5 := gensOf m8 F_m8c0 []\n"
               "def G_m8tb : List V5 := gensOf m8 F_m8c0 vevs8")
    vac = {"bcl0": (ks_b, pub_fields, hdB, [], "bclpub", "hdB", "G_bcl0"),
           "bclNA": (ks_b, pub_fields, hdB, vevsNA, "bclpub", "hdB", "G_bclNA"),
           "bclF": (ks_b, pub_fields, hdB, vevsF, "bclpub", "hdB", "G_bclF"),
           "m80": (ks_8, m8_fields, hd8, [], "m8c0", "hd8", "G_m80"),
           "m8tb": (ks_8, m8_fields, hd8, vevs8, "m8c0", "hd8", "G_m8tb")}
    # the Lean generator lists must agree with the Python ones
    for vname, (ks, fields, hd, vevs, fn, hdn, gn) in vac.items():
        gens = gens_of(ks, fields, vevs)
        ops = ops_of(fields, hd)
        counts = {k: len(ops[k]) for k in lean_op}
        out.append(f"theorem gens_{vname} : {gn} = {lst([v5(g) for g in gens])} := by decide +kernel")
        cnt = " ∧ ".join(f"({op_expr(k, fn, hdn)}).length = {counts[k]}" for k in lean_op)
        out.append(f"theorem counts_{vname} : {cnt} := by decide +kernel")
        thm(f"gens_{vname}", "EXACT generators: diag, five instanton rows, anomaly vector A, VEV charges")
        thm(f"counts_{vname}", f"operator instance counts {counts}")

    def forbid_block(vname, classes):
        ks, fields, hd, vevs, fn, hdn, gn = vac[vname]
        gens = gens_of(ks, fields, vevs)
        ops = ops_of(fields, hd)
        cl = classify_ops(operator_instances(fields, hd), tuple(tuple(v) for v in vevs), lattice(gens[1:]))
        parts, defs = [], []
        for k in classes:
            assert cl[k]["exact"] == 0, (vname, k)
            certs = forbid_certs(gens, ops[k])
            summary["certificate_counts"][f"{vname}_{k}_forbid"] = len(certs)
            cname = f"cF_{vname}_{k}"
            defs.append(f"def {cname} : List (Int × V5) := " +
                        lst([f"({N}, {v5(m)})" for N, m in certs], per_line=3, indent="   "))
            parts.append((k, cname))
        out.extend(defs)
        chk = " ∧ ".join(f"forbidAll {gn} ({op_expr(k, fn, hdn)}) {c} = true" for k, c in parts)
        out.append(f"theorem chk_forbid_{vname} : {chk} := by decide +kernel")
        concl = " ∧ ".join(f"(∀ q ∈ {op_expr(k, fn, hdn)}, ¬ InL {gn} q)" for k, _ in parts)
        projs = []
        for i in range(len(parts)):
            path = ".2" * i + (".1" if i < len(parts) - 1 else "")
            projs.append(f"forbidAll_sound _ _ _ chk_forbid_{vname}{path}")
        prf = ", ".join(projs)
        out.append(f"theorem forbidden_{vname} :\n    {concl} :=\n  ⟨{prf}⟩")
        thm(f"forbidden_{vname}", f"every instance of {classes} is outside the EXACT lattice (exactly forbidden)")

    forbid_block("bcl0", ["QLd", "LLe", "udd"])
    forbid_block("m80", ["QLd", "LLe", "udd", "Yu", "Yd"])
    forbid_block("m8tb", ["QLd", "LLe", "udd", "Yu", "Yd"])

    # BCL-NA: EXACT-allowed and PERTP-forbidden
    ks, fields, hd, vevs, fn, hdn, gn = vac["bclNA"]
    gens = gens_of(ks, fields, vevs)
    ops = ops_of(fields, hd)
    na_allow = ["QLd", "LLe", "udd", "QQQL", "udue"]
    na_pf = ["QLd", "LLe", "udd", "LHu", "QQQL", "udue", "Yd"]
    defs, chk_a, chk_p = [], [], []
    for k in na_allow:
        certs = []
        for q in ops[k]:
            if any(tuple(sum(c * g[j] for c, g in zip(cs, gens)) for j in range(5)) == tuple(q) for cs in certs):
                continue
            cs = allow_cert(gens, q)
            assert cs is not None, (k, q)
            certs.append(cs)
        summary["certificate_counts"][f"bclNA_{k}_allow"] = len(certs)
        defs.append(f"def cA_bclNA_{k} : List (List Int) := " + lst([ints(c) for c in certs], per_line=2, indent="   "))
        chk_a.append(f"allowAll G_bclNA ({op_expr(k, fn, hdn)}) cA_bclNA_{k} = true")
    for k in na_pf:
        ys = farkas_certs([tuple(v) for v in vevs], ops[k])
        summary["certificate_counts"][f"bclNA_{k}_pertforbid"] = len(ys)
        defs.append(f"def cP_bclNA_{k} : List V5 := " + lst([v5(y) for y in ys]))
        chk_p.append(f"pertForbidAll vevsNA ({op_expr(k, fn, hdn)}) cP_bclNA_{k} = true")
    yu_allowed, yu_forb = [], []
    for q in ops["Yu"]:
        if pert_allowed(q, [tuple(v) for v in vevs]):
            yu_allowed.append((q, pert_witness([tuple(v) for v in vevs], q)))
        else:
            yu_forb.append(q)
    assert len(yu_allowed) == 2 and len(yu_forb) == 2
    out.extend(defs)
    out.append("theorem chk_allow_bclNA : " + " ∧\n    ".join(chk_a) + " := by decide +kernel")
    out.append("theorem chk_pert_bclNA : " + " ∧\n    ".join(chk_p) + " := by decide +kernel")
    concl_a = " ∧ ".join(f"(∀ q ∈ {op_expr(k, fn, hdn)}, InL G_bclNA q)" for k in na_allow)
    projs = [f"allowAll_sound _ _ _ chk_allow_bclNA{'.2' * i}{'.1' if i < len(na_allow) - 1 else ''}"
             for i in range(len(na_allow))]
    out.append(f"theorem allowed_exact_bclNA :\n    {concl_a} :=\n  ⟨{', '.join(projs)}⟩")
    concl_p = " ∧ ".join(f"(∀ q ∈ {op_expr(k, fn, hdn)}, ¬ PertAllowed vevsNA q)" for k in na_pf)
    projs = [f"pertForbidAll_sound _ _ _ chk_pert_bclNA{'.2' * i}{'.1' if i < len(na_pf) - 1 else ''}"
             for i in range(len(na_pf))]
    out.append(f"theorem pert_forbidden_bclNA :\n    {concl_p} :=\n  ⟨{', '.join(projs)}⟩")
    thm("allowed_exact_bclNA", f"every instance of {na_allow} lies in the EXACT lattice (explicit integer combinations)")
    thm("pert_forbidden_bclNA", f"every instance of {na_pf} is perturbatively forbidden with the monad VEVs (Farkas)")
    wl = lst([f"({v5(q)}, ({c}, {ints(ns)}))" for q, (c, ns) in yu_allowed])
    fy = farkas_certs([tuple(v) for v in vevs], yu_forb)
    out.append(f"def yuAllowedNA : List (V5 × (Int × List Nat)) := {wl}")
    out.append(f"def yuForbNA : List V5 := {lst([v5(q) for q in yu_forb])}")
    out.append(f"def cP_bclNA_YuF : List V5 := {lst([v5(y) for y in fy])}")
    out.append("""theorem chk_yu_bclNA : (opYu F_bclpub).all (fun q => (yuAllowedNA.map (·.1)).contains q || yuForbNA.contains q) = true ∧
    (yuAllowedNA.map (·.1)).all (fun q => (opYu F_bclpub).contains q) = true ∧
    yuAllowedNA.all (fun p => checkPertAllow vevsNA p.1 p.2) = true ∧
    pertForbidAll vevsNA yuForbNA cP_bclNA_YuF = true := by decide +kernel
theorem yu_split_bclNA : (∀ p ∈ yuAllowedNA, PertAllowed vevsNA p.1) ∧ (∀ q ∈ yuForbNA, ¬ PertAllowed vevsNA q) := by
  refine ⟨fun p hp => pertAllow_sound vevsNA p.1 p.2 ?_, pertForbidAll_sound _ _ _ chk_yu_bclNA.2.2.2⟩
  have h := chk_yu_bclNA.2.2.1
  simp only [List.all_eq_true] at h
  exact h p hp""")
    # frozen P_BCL: tier A STOP and perturbative dimension-4/5 forbidden
    gF = gens_of(ks_b, pub_fields, vevsF)
    defs, chk_a, chk_p = [], [], []
    for k in ("QLd", "LLe", "udd"):
        cs = allow_cert(gF, ops[k][0])
        assert cs is not None
        defs.append(f"def cA_bclF_{k} : List Int := {ints(cs)}")
        chk_a.append(f"allowSome G_bclF ({op_expr(k, fn, hdn)}) cA_bclF_{k} = true")
    for k in ("QLd", "LLe", "udd", "QQQL", "udue"):
        ys = farkas_certs([tuple(v) for v in vevsF], ops[k])
        defs.append(f"def cP_bclF_{k} : List V5 := " + lst([v5(y) for y in ys]))
        chk_p.append(f"pertForbidAll vevsF ({op_expr(k, fn, hdn)}) cP_bclF_{k} = true")
    out.extend(defs)
    out.append("theorem chk_bclF : " + " ∧\n    ".join(chk_a + chk_p) + " := by decide +kernel")
    out.append("""/-- Frozen BCL-NA vacuum P_BCL: tier A STOP (a QLd, an LLe and a udd instance lie in the EXACT
lattice) while every dimension-4 and dimension-5 instance is perturbatively forbidden. -/
theorem tierA_stop_bclF : (∃ q ∈ opQLd F_bclpub hdB, InL G_bclF q) ∧ (∃ q ∈ opLLe F_bclpub hdB, InL G_bclF q) ∧
    (∃ q ∈ opUdd F_bclpub, InL G_bclF q) :=
  ⟨allowSome_sound _ _ _ chk_bclF.1, allowSome_sound _ _ _ chk_bclF.2.1, allowSome_sound _ _ _ chk_bclF.2.2.1⟩
theorem pert_forbidden_bclF : (∀ q ∈ opQLd F_bclpub hdB, ¬ PertAllowed vevsF q) ∧
    (∀ q ∈ opLLe F_bclpub hdB, ¬ PertAllowed vevsF q) ∧ (∀ q ∈ opUdd F_bclpub, ¬ PertAllowed vevsF q) ∧
    (∀ q ∈ opQQQL F_bclpub hdB, ¬ PertAllowed vevsF q) ∧ (∀ q ∈ opUdue F_bclpub, ¬ PertAllowed vevsF q) :=
  ⟨pertForbidAll_sound _ _ _ chk_bclF.2.2.2.1, pertForbidAll_sound _ _ _ chk_bclF.2.2.2.2.1,
   pertForbidAll_sound _ _ _ chk_bclF.2.2.2.2.2.1, pertForbidAll_sound _ _ _ chk_bclF.2.2.2.2.2.2.1,
   pertForbidAll_sound _ _ _ chk_bclF.2.2.2.2.2.2.2⟩
/-- D-flatness of P_BCL at the same point t' = (6,3,9,2): all four VEV squares positive. -/
theorem dflat_bclF : vsum ((([131, 61, 1, 191] : List Int).zip vevsF).map fun p => V5.smul p.1 p.2) =
    V5.neg (Kvec bcl (kap ⟨6, 3, 9, 2⟩)) ∧ vevsF.all (fun v => (singletCharges F_bclpub).contains v) = true := by
  decide +kernel""")
    thm("tierA_stop_bclF", "frozen P_BCL vacuum: QLd, LLe and udd instances lie in the EXACT lattice (tier A STOP)")
    thm("pert_forbidden_bclF", "frozen P_BCL vacuum: every QLd, LLe, udd, QQQL, udue instance perturbatively forbidden")
    thm("dflat_bclF", "frozen P_BCL: exact D-flat solution with VEV squares (131, 61, 1, 191) at t' = (6,3,9,2)")
    thm("yu_split_bclNA", "of the four Yu instances two are perturbatively allowed (explicit VEV monomials), two forbidden")

    # remnant orders by determinants
    out.append("\n/-! ## 16. Order of the discrete remnant Z^5 / Lambda (Z5 for BCL-NA, Z15 for m8 theta-broken) -/\n")
    for vname, expect in (("bclNA", 5), ("bclF", 5), ("m8tb", 15)):
        ks, fields, hd, vevs, fn, hdn, gn = vac[vname]
        gens = gens_of(ks, fields, vevs)
        B = hermite_rows([list(g) for g in gens])
        assert len(B) == 5
        det = int(sp.Matrix(B).det())
        assert abs(det) == expect, (vname, det)
        rem = remnant_group(gens[1:])
        assert rem == {"continuous_u1": 0, "finite_invariant_factors": [expect]}
        c1 = [allow_cert(B, g) for g in gens]
        c2 = [allow_cert(gens, b) for b in B]
        assert all(c is not None for c in c1 + c2)
        out.append(f"def B_{vname} : List V5 := {lst([v5(b) for b in B])}")
        out.append(f"def cS1_{vname} : List (List Int) := {lst([ints(c) for c in c1], per_line=2, indent='   ')}")
        out.append(f"def cS2_{vname} : List (List Int) := {lst([ints(c) for c in c2], per_line=2, indent='   ')}")
        out.append(f"""theorem chk_index_{vname} : spanCheck {gn} B_{vname} cS1_{vname} = true ∧
    spanCheck B_{vname} {gn} cS2_{vname} = true ∧ det5 B_{vname} = {det} := by decide +kernel
/-- Lambda = span(B) with |det B| = {expect}: the remnant Z^5/Lambda has order {expect}
(squarefree, hence cyclic). -/
theorem index_{vname} : (∀ g ∈ {gn}, InL B_{vname} g) ∧ (∀ b ∈ B_{vname}, InL {gn} b) ∧ det5 B_{vname} = {det} :=
  ⟨spanCheck_sound _ _ _ chk_index_{vname}.1, spanCheck_sound _ _ _ chk_index_{vname}.2.1, chk_index_{vname}.2.2⟩""")
        thm(f"index_{vname}", f"Lambda equals the span of a 5x5 basis with determinant {det}: remnant of order {expect}")

    # BCL-NA: U_X, B-L, nu^c, matter-parity witness, D-flat point
    out.append("\n/-! ## 17. BCL-NA: U_X(1), B - L, matter parity and the D-flat point -/\n")
    inst_ux = [dot((-1, -1, -1, -1, 4), r) for r in instanton_lattice_rows(ks_b)]
    a_ux = dot((-1, -1, -1, -1, 4), anomaly_vector(pub_fields))
    assert all(x % 5 == 0 for x in inst_ux)
    bl = t4b["bcl_na"]["B_minus_L"]
    assert all(v == "0" for v in bl["anomaly_QX"].values()) and all(v == "0" for v in bl["anomaly_BL"].values())
    out.append(f"""theorem ux_bclNA : (instRows bcl).map (dot qX) = {ints(inst_ux)} ∧ dot qX (anomA F_bclpub) = {a_ux} ∧
    vevsNA.map (dot qX) = [0, 0, 0] ∧ vevsNA.all (fun v => (singletCharges F_bclpub).contains v) = true ∧
    anom6 F_bclpub chX = [0, 0, 0, 0, 0, 0] ∧ anom6 F_bclpub chBL = [0, 0, 0, 0, 0, 0] ∧ nuC F_bclpub = 3 := by
  decide +kernel""")
    thm("ux_bclNA", f"instanton U_X charges {inst_ux} (multiples of 5), monad VEVs U_X-neutral and present downstairs, "
                    "all six U_X and B-L anomaly coefficients vanish, three singlets with B-L != 0")
    # matter-parity witness, recomputed
    ok, wit = matter_parity(pub_fields, hdB, [list(DIAG)] + [list(r) for r in lattice(gens_of(ks_b, pub_fields, vevsNA)[1:])],
                            [tuple(v) for v in vevsNA])
    assert ok is False
    went = []
    for key, n in wit.items():
        role, q = re.match(r"([A-Za-z]+)(\[.*\])", key).groups()
        went.append((ROLE[role], tuple(json.loads(q)), n))
        assert role != "S" or tuple(json.loads(q)) in {tuple(v) for v in vevsNA}
    mono = [sum(n * q[i] for _, q, n in went) for i in range(5)]
    cs = allow_cert(gens_of(ks_b, pub_fields, vevsNA), mono)
    assert cs is not None
    out.append("""def roleY : Nat → Int
  | 0 => 1 | 1 => -4 | 2 => 6 | 3 => 2 | 4 => -3 | 5 => 3 | 6 => -3 | _ => 0
/-- Frozen matter parities: Q, u, e, d, L odd; H_u, H_d and VEV'd singlets even. -/
def roleP (r : Nat) : Int := if r ≤ 4 then 1 else 0
def roleIn (fs : List Fld) (hd : V5) (vevs : List V5) (r : Nat) (q : V5) : Bool :=
  match r with
  | 0 => (ch (secQ fs)).contains q | 1 => (ch (secU fs)).contains q | 2 => (ch (secE fs)).contains q
  | 3 => (ch (secD fs)).contains q | 4 => (ch (secL fs hd)).contains q | 5 => (ch (secHu fs)).contains q
  | 6 => q == hd | _ => vevs.contains q
def mpWitnessOK (gens : List V5) (fs : List Fld) (hd : V5) (vevs : List V5) (w : List (Nat × V5 × Int))
    (cs : List Int) : Bool :=
  w.all (fun e => roleIn fs hd vevs e.1 e.2.1) &&
  lin cs gens == vsum (w.map fun e => V5.smul e.2.2 e.2.1) &&
  sumL (w.map fun e => e.2.2 * roleY e.1) == 0 &&
  sumL (w.map fun e => e.2.2 * roleP e.1) % 2 == 1""")
    out.append(f"def mpW_bclNA : List (Nat × V5 × Int) := {lst([f'({r}, {v5(q)}, {n})' for r, q, n in went])}")
    out.append(f"def mpC_bclNA : List Int := {ints(cs)}")
    out.append("""/-- A hypercharge-neutral monomial of SM fields and VEV'd singlets that lies in the EXACT lattice
but is odd under the frozen matter parity: matter parity is not an exact remnant of BCL-NA. -/
theorem matter_parity_broken_bclNA : mpWitnessOK G_bclNA F_bclpub hdB vevsNA mpW_bclNA mpC_bclNA = true := by
  decide +kernel""")
    thm("matter_parity_broken_bclNA", "explicit EXACT-allowed, Y-neutral, parity-odd monomial " + json.dumps(wit, sort_keys=True))
    dfl = t4b["bcl_na"]["dflat_point"]
    mu9 = [int(sp.Rational(x) * 9) for x in dfl["mu"]]
    c9 = [int(sp.Rational(x) * 9) for x in dfl["vev_squares"]]
    assert all(c > 0 for c in c9)
    out.append(f"""/-- t' = 3 (2, 1, 3, 2/3): slopes, positive VEV squares solving mu = - sum c q, and BCL cone (4.15). -/
theorem dflat_bclNA : slopes bcl ⟨6, 3, 9, 2⟩ = {ints(mu9)} ∧
    vsum ((({ints(c9)} : List Int).zip vevsNA).map fun p => V5.smul p.1 p.2) = V5.neg {v5(mu9)} ∧
    dotK ⟨1, 1, -1, -1⟩ (kap ⟨6, 3, 9, 2⟩) = 0 ∧ 0 < dotK ⟨-1, 1, 0, 0⟩ (kap ⟨6, 3, 9, 2⟩) ∧
    0 < dotK ⟨1, 1, -2, 0⟩ (kap ⟨6, 3, 9, 2⟩) := by decide +kernel""")
    thm("dflat_bclNA", f"exact D-flat point t' = (6,3,9,2): slopes {mu9}, VEV squares {c9} > 0, BCL cone (4.15) satisfied")

    # BCL pair bound
    out.append("\n/-! ## 18. BCL-V0: every D-flat theta-breaking vacuum allows QLd, LLe and udd exactly -/\n")
    thB = theta_direction(ks_b)
    out.append(f"def thetaB : V5 := {v5(thB)}")
    out.append("""theorem thetaB_massless : G_bcl0.all (fun g => dot thetaB g == 0) = true := by decide +kernel
theorem thetaB_K (s : V4) : dot thetaB (Kvec bcl s) = 0 := by
  simp [dot, thetaB, Kvec, bcl, dotK]
  omega""")
    sing = [tuple(f["charge"]) for f in pub_fields if f["kind"] == "1"]
    pos = [s for s in sing if dot(thB, s) > 0]
    neg = [s for s in sing if dot(thB, s) < 0]
    base = gens_of(ks_b, pub_fields, [])
    opsB = ops_of(pub_fields, hdB)
    for k in ("QLd", "LLe", "udd"):
        certs = []
        for ep in pos:
            for en in neg:
                g2 = base + [ep, en]
                found = None
                for q in opsB[k]:
                    cs = allow_cert(g2, q)
                    if cs is not None:
                        found = cs
                        break
                assert found is not None, (k, ep, en)
                certs.append(f"({v5(ep)}, {v5(en)}, {ints(found)})")
        summary["certificate_counts"][f"pairs_{k}"] = len(certs)
        out.append(f"def cPair_{k} : List (V5 × V5 × List Int) :=\n  " + lst(certs, per_line=1, indent="   "))
        out.append(f"""theorem chk_pairs_{k} : pairCheck G_bcl0 ({op_expr(k, 'bclpub', 'hdB')})
    ((singletCharges F_bclpub).filter fun v => decide (0 < dot thetaB v))
    ((singletCharges F_bclpub).filter fun v => decide (dot thetaB v < 0)) cPair_{k} = true := by decide +kernel
/-- Any VEV set S of downstairs singlets (positive weights c) solving the D-terms sum c q = -K s for
some s and breaking theta allows a {k} instance in the EXACT lattice of the vacuum. -/
theorem theta_broken_{k} (S : List (V5 × Int)) (s : V4)
    (hS : ∀ p ∈ S, p.1 ∈ singletCharges F_bclpub ∧ 0 < p.2)
    (hD : vsum (S.map fun p => V5.smul p.2 p.1) = V5.neg (Kvec bcl s))
    (hb : ∃ p ∈ S, dot thetaB p.1 ≠ 0) :
    ∃ q ∈ {op_expr(k, 'bclpub', 'hdB')}, InL (G_bcl0 ++ S.map Prod.fst) q :=
  theta_broken_allowed G_bcl0 (singletCharges F_bclpub) _ thetaB bcl thetaB_K cPair_{k} chk_pairs_{k} S s hS hD hb""")
        thm(f"theta_broken_{k}", f"BCL-V0 (published config): every D-flat theta-breaking VEV set allows a {k} "
                                 f"instance exactly ({len(pos)} x {len(neg)} sign pairs certified)")

    # m8 theta-broken D-flat point and theta
    out.append("\n/-! ## 19. m8: the theta-broken vacuum -/\n")
    th8 = theta_direction(ks_8)
    out.append(f"def theta8 : V5 := {v5(th8)}")
    out.append("""theorem m8_theta_broken_vacuum : G_m80.all (fun g => dot theta8 g == 0) = true ∧
    vevs8.all (fun v => dot theta8 v != 0) = true ∧
    vevs8.all (fun v => (singletCharges F_m8c0).contains v) = true ∧
    slopes m8 ⟨2, 2, 2, 1⟩ = [0, 0, -16, -16, 32] ∧
    vsum ((([16, 16] : List Int).zip vevs8).map fun p => V5.smul p.1 p.2) = V5.neg ⟨0, 0, -16, -16, 32⟩ := by
  decide +kernel""")
    thm("m8_theta_broken_vacuum", "theta8 massless at P = empty, broken by both VEVs (present downstairs); exact D-flat "
                                  "point t' = (2,2,2,1) with VEV squares (16,16)")

    # axioms
    names = list(summary["theorems"].keys()) + ["cubicD_eq", "kap_eq", "kap_homog", "indL_hrr", "no_point_3311",
                                                "forbidAll_sound", "allowAll_sound", "pertForbidAll_sound",
                                                "theta_broken_allowed", "inL_mono"]
    tail = "\n".join(f"#print axioms TQ22B.{n}" for n in names)
    with open(os.path.join(HERE, "lean", "TQ22B_core.lean")) as fh:
        core = fh.read()
    assert core.rstrip().endswith("end TQ22B")
    body = core.rstrip()[: -len("end TQ22B")]
    text = (body + "\n".join(out) + "\n\nend TQ22B\n\n" + tail + "\n")
    path = os.path.join(HERE, "lean", "TQ22B.lean")
    with open(path, "w") as fh:
        fh.write(text)
    env = dict(os.environ, ELAN_OFFLINE="1")
    proc = subprocess.run([LEAN, path], capture_output=True, text=True, env=env, cwd=os.path.join(HERE, "lean"))
    log = proc.stdout + proc.stderr
    axioms = {}
    for n in names:
        mm = re.search(r"'TQ22B\." + re.escape(n) + r"' depends on axioms: \[([^\]]*)\]", log)
        if mm:
            axioms[n] = sorted(a.strip() for a in mm.group(1).split(","))
        elif re.search(r"'TQ22B\." + re.escape(n) + r"' does not depend on any axioms", log):
            axioms[n] = []
        else:
            axioms[n] = None
    summary.update({
        "lean_file": "lean/TQ22B.lean", "core_file": "lean/TQ22B_core.lean",
        "sha256_lean": hashlib.sha256(text.encode()).hexdigest(),
        "sha256_core": hashlib.sha256(core.encode()).hexdigest(),
        "lean_version": "4.36.0 (pure Init)", "exit_code": proc.returncode,
        "n_errors": log.count(": error"), "n_warnings": log.count(": warning"),
        "axioms": axioms,
        "allowed_axioms": ["Classical.choice", "Quot.sound", "propext"],
        "axioms_ok": all(v is not None and set(v) <= {"Classical.choice", "Quot.sound", "propext"} for v in axioms.values()),
        "n_lines": text.count("\n"),
        "covers": [
            "c1 = 0, D4 equivariance, index -12, c2(V) and the anomaly bound for all 11 models",
            "poly-stability: exact zero slopes at t = (1,1,1,1) for 8 models; for m4, m5, m9 no rational interior "
            "point (sqrt 7 descent) and an exact zero in Z[sqrt 7] at (1,1,2+sqrt7,2+sqrt7)",
            "the cohomology table: per-character Euler characteristics chi/4 for all 209 bundles (consistency, not "
            "a recomputation of the individual h^q)",
            "the projection rule (twists, Wilson line) and the C2 matter rule for 8 configurations",
            "operator enumeration, the EXACT lattice and the perturbative VEV rule; tier-A verdicts for BCL-V0 P0, "
            "m8 P0 and m8 theta-broken; EXACT-allowed and PERT-forbidden operators of BCL-NA; remnant orders 5 and 15",
            "BCL-V0: every D-flat theta-breaking vacuum (downstairs singlet VEVs) allows QLd, LLe and udd exactly",
            "BCL-NA: U_X / B-L anomaly cancellation, instanton U_X charges in 5Z, a matter-parity-odd allowed "
            "monomial, and an exact D-flat point in the BCL cone",
        ],
        "does_not_cover": [
            "the individual cohomology dimensions h^q(X, L)^chi (Koszul/Bott ranks are Python, cross-checked by an "
            "independent implementation and by eq. (4.22) of 1404.2767)",
            "the selection rules themselves (that worldsheet instantons carry charges (k_a . w) and that the "
            "anomaly vector generates the axionic shift) are physics inputs, encoded as definitions",
            "Kahler-cone membership beyond positivity, non-Abelian D-terms (SU(2)'), F-flatness, and any "
            "numerical size of instanton effects",
            "the 768-configuration C2 scans and the exhaustive VEV scans (Python only)",
        ],
    })
    with open(os.path.join(R, "lean_certificates.json"), "w") as fh:
        json.dump(summary, fh, indent=1, sort_keys=True, allow_nan=False)
    print("lean exit", proc.returncode, "errors", summary["n_errors"], "warnings", summary["n_warnings"],
          "axioms_ok", summary["axioms_ok"], "lines", summary["n_lines"])
    if proc.returncode != 0 or summary["n_warnings"]:
        print(log[:6000])


if __name__ == "__main__":
    main()
