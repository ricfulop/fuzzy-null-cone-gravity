"""Probe 4 (C2) and the operator part of probes 2-3: stabiliser lattice, allowed mass patterns,
explicit nonnegative dressings, ranks, RPV and proton-decay operators.

Lattice method (independent of 24B's code): at the witness the active hidden invariants
I_k (nonzero generators) have integer characters chi_k (den * U(1) projection, R'_1..3,
six Z2).  A holomorphic operator O is allowed at all orders by the stabiliser iff
chi_W - chi_O lies in L = Z-span(chi_k) + torsion; an actual perturbative coupling needs a
nonnegative integer dressing sum n_k chi_k = chi_W - chi_O (mod torsion), found by MILP and
re-verified exactly.  The nonperturbative relaxation adds the instanton characters.
"""
from fractions import Fraction as F
from itertools import combinations_with_replacement, product

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

import audit_core as A
import probe_phases as PP
import probe_vacuum as PV

ROWS_L = A.HB                       # Lbar (6)
COLS_L = A.H + A.MATTER["l"]        # L (9)
ROWS_D = A.MATTER["db"] + A.DB      # Dbar (6)
COLS_D = A.DL                       # D (3)


def active():
    _, pts = A.load_witness()
    _, act = PV.active_invariants(pts)
    return act, pts


def lattices():
    act, _ = active()
    chars = [A.char_of(g) for g in act]
    H = A.hnf(chars + A.torsion_rows())
    inst = [A.instanton_character(g) for g in A.GROUPS]
    Hnp = A.hnf(chars + A.torsion_rows() + inst)
    return act, chars, H, Hnp, inst


def target(names):
    return A.sub(A.w_char(), A.char_of(names))


def allowed(names, H):
    return A.member(target(names), H)


def dressing(names, chars, max_pow=60):
    """Minimal-degree nonnegative dressing (MILP), verified exactly; None if infeasible."""
    tgt = target(names)
    nk = len(chars)
    nvar = nk + 9
    Aeq = np.zeros((25, nvar))
    for k, c in enumerate(chars):
        Aeq[:, k] = c
    for j, m in enumerate(A.ORDERS):
        Aeq[16 + j, nk + j] = -m
    cons = LinearConstraint(Aeq, np.array(tgt, float), np.array(tgt, float))
    cost = np.concatenate([np.ones(nk), np.zeros(9)])
    lb = np.concatenate([np.zeros(nk), -200 * np.ones(9)])
    ub = np.concatenate([max_pow * np.ones(nk), 200 * np.ones(9)])
    res = milp(cost, constraints=[cons], integrality=np.ones(nvar), bounds=Bounds(lb, ub))
    if res.status != 0 or res.x is None:
        return None
    n = [int(round(x)) for x in res.x[:nk]]
    tot = [sum(n[k] * chars[k][i] for k in range(nk)) for i in range(25)]
    ok = all(tot[i] == tgt[i] for i in range(16)) and \
        all((tot[16 + j] - tgt[16 + j]) % m == 0 for j, m in enumerate(A.ORDERS))
    assert ok, "MILP dressing failed exact re-verification"
    return n


def max_matching(rows, cols, edges):
    match = {}

    def try_row(r, seen):
        for c in cols:
            if (r, c) in edges and c not in seen:
                seen.add(c)
                if c not in match or try_row(match[c], seen):
                    match[c] = r
                    return True
        return False

    return sum(1 for r in rows if try_row(r, set()))


def block(rows, cols, H, Hnp, chars):
    upper = {(r, c) for r in rows for c in cols if allowed([r, c], H)}
    upper_np = {(r, c) for r in rows for c in cols if allowed([r, c], Hnp)}
    dress = {}
    for e in sorted(upper):
        dress[e] = dressing(list(e), chars)
    lower = {e for e, v in dress.items() if v is not None}
    return {"upper": upper, "upper_np": upper_np, "lower": lower, "dress": dress,
            "rank_upper": max_matching(rows, cols, upper),
            "rank_lower": max_matching(rows, cols, lower),
            "rank_upper_np": max_matching(rows, cols, upper_np)}


# ------------------------------------------------------------------ numeric rank at the witness
def invariant_value(gen, pts):
    """Exact-direction value times product of moduli (float)."""
    v = float(A.invariant_value_dirs(gen, pts))
    for n in gen:
        v *= float(pts[n][0]) ** 0.5
    return v


def numeric_rank(rows, cols, dress, act, pts, rng, ties=None, sign=1):
    """Rank of the mass matrix with random O(1) coefficients on the minimal dressings,
    evaluated at the witness.  ties: map entry -> partner entry whose coefficient is shared
    (D4), with relative sign `sign`."""
    vals = [invariant_value(g, pts) for g in act]
    coef = {}
    M = np.zeros((len(rows), len(cols)))
    for (r, c), n in dress.items():
        if n is None:
            continue
        key = (r, c)
        if ties and key in ties and ties[key] in coef:
            cf = sign * coef[ties[key]]
        else:
            cf = rng.normal()
        coef[key] = cf
        mono = 1.0
        for k, p in enumerate(n):
            if p:
                mono *= vals[k] ** p
        M[rows.index(r), cols.index(c)] = cf * mono
    s = np.linalg.svd(M, compute_uv=False)
    tol = s.max() * max(M.shape) * 1e-12 if s.size and s.max() > 0 else 0
    return int((s > tol).sum()), float(s.min() / s.max()) if s.max() > 0 else 0.0


def d4_partner(name):
    """Field differing only in n1 (the D4 doublet partner), else itself."""
    f = A.fields()[name]
    if f["n"][0] not in (0, 1):
        return name
    for m, g in A.fields().items():
        if m != name and g["sector"] == f["sector"] and g["n"][1:] == f["n"][1:] and \
                g["n"][0] == 1 - f["n"][0] and g["rep"] == f["rep"] and g["R"] == f["R"] and \
                g["pab"] == f["pab"]:
            return m
    return name


def d4_ties(rows, cols):
    ties = {}
    for r in rows:
        for c in cols:
            pr, pc = d4_partner(r), d4_partner(c)
            if (pr, pc) != (r, c) and pr in rows and pc in cols:
                ties[(r, c)] = (pr, pc)
    return ties


# ------------------------------------------------------------------ operators
def operator_table(H, Hnp):
    M = A.MATTER
    light_l = M["l"] + ["h4"]
    light_d = M["db"] + ["deltab1"]
    classes = {
        "LQD": [light_l, M["q"], light_d], "LLE": [light_l, light_l, M["eb"]],
        "UDD": [M["ub"], light_d, light_d], "LHu": [light_l, ["hb1", "hb3"]],
        "QQQL": [M["q"], M["q"], M["q"], light_l], "UUDE": [M["ub"], M["ub"], light_d, M["eb"]],
        "mu": [["hb1", "hb3"], ["h1", "h3", "h5", "h6"]],
    }
    out = {}
    for k, lists in classes.items():
        ops = set()
        for combo in product(*lists):
            ops.add(tuple(sorted(combo)))
        pert = sorted("*".join(o) for o in ops if allowed(list(o), H))
        npl = sorted("*".join(o) for o in ops if allowed(list(o), Hnp))
        out[k] = {"n_ops": len(ops), "allowed_all_orders_pert": pert,
                  "allowed_with_instanton": len(npl)}
    return out


def run(seed=24):
    act, chars, H, Hnp, inst = lattices()
    _, pts = active()
    resL = block(ROWS_L, COLS_L, H, Hnp, chars)
    resD = block(ROWS_D, COLS_D, H, Hnp, chars)
    rng = np.random.default_rng(seed)
    num = {}
    for lab, rows, cols, res in (("L", ROWS_L, COLS_L, resL), ("D", ROWS_D, COLS_D, resD)):
        ties = d4_ties(rows, cols)
        runs = []
        for sign in (1, -1):
            for _ in range(5):
                runs.append(numeric_rank(rows, cols, res["dress"], act, pts, rng, ties, sign))
        indep = [numeric_rank(rows, cols, res["dress"], act, pts, rng) for _ in range(5)]
        num[lab] = {"d4_tied_ranks": sorted({r for r, _ in runs}),
                    "d4_tied_min_sv_ratio": min(x for _, x in runs),
                    "independent_ranks": sorted({r for r, _ in indep}),
                    "n_ties": len(ties)}
    # consistency of the two explicit elements with the lattice
    tP, eP = PP.element("parity")
    tO, eO = PP.element("odd")
    chk = []
    for e in sorted(resL["upper"] | resD["upper"]):
        chk.append((PP.operator_phase(tP, eP, list(e)) == 0,
                    PP.operator_phase(tO, eO, list(e)) == F(1, 2)))
    deg = {"%s/%s" % e: sum(n) for e, n in {**resL["dress"], **resD["dress"]}.items() if n}
    return {
        "L_upper": sorted("%s/%s" % e for e in resL["upper"]),
        "L_upper_np_extra": sorted("%s/%s" % e for e in resL["upper_np"] - resL["upper"]),
        "D_upper": sorted("%s/%s" % e for e in resD["upper"]),
        "D_upper_np_extra": sorted("%s/%s" % e for e in resD["upper_np"] - resD["upper"]),
        "L_lower_missing": sorted("%s/%s" % e for e in resL["upper"] - resL["lower"]),
        "D_lower_missing": sorted("%s/%s" % e for e in resD["upper"] - resD["lower"]),
        "ranks": {"L_upper": resL["rank_upper"], "L_lower": resL["rank_lower"],
                  "L_upper_np": resL["rank_upper_np"], "D_upper": resD["rank_upper"],
                  "D_lower": resD["rank_lower"], "D_upper_np": resD["rank_upper_np"]},
        "numeric": num,
        "dressing_degrees": deg,
        "dressings": {"%s/%s" % e: {"*".join(act[k]): p for k, p in enumerate(n) if p}
                      for e, n in {**resL["dress"], **resD["dress"]}.items() if n},
        "upper_edges_consistent_with_parity_and_odd": all(a and b for a, b in chk),
        "operators": operator_table(H, Hnp),
        "instanton_characters_in_L": [A.member(c, H) for c in inst],
    }


if __name__ == "__main__":
    import json
    out = run()
    out.pop("dressings")
    print(json.dumps(out, indent=1, default=str))
