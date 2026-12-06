"""Audit X24F probe B: the V1 obstruction at all orders, with string selection rules beyond the
frozen additive ones.  Written for this audit; imports no code of Track 24F (its frozen TSV is read
as data only, from the path given on the command line or the default scratch copy).

What is computed (exact unless marked numerical):
1. Neutral lattice.  Lambda0 = {n in Z^27 : sum n_k chi_k = 0 mod torsion}.  Rank of the exact
   (16 gauge coordinates) constraint, rank of Lambda0 (x) Q, rank of its image under the chart
   exponent map E (26 x 27), and the torus-invariant rank 26 - rank(torus weights on the chart).
   A strictly positive neutral vector (MILP, re-verified exactly) shows that the neutral monoid
   group-generates Lambda0, so every row's all-order exponent differences span E(Lambda0).
2. Minimal dressings of every linear core (MILP), and for phib2 the full list of minimal dressings
   (binary-expanded MILP with no-good cuts), their distinct chart monomials, the D4 images, and
   the order-13 multiples by phi1 phi2 and phi6 phi7.
3. String rules beyond the frozen additive ones (arXiv:1107.2137):
   * H-momentum per plane, Nbar_R^i = sum_a R'^i_a / 2 - 1 (R' = 2 q_sh, no oscillators on this
     stratum), integer and >= 0;
   * Rule 5: in a Z2 plane with t_i <= 2 twisted fields there are no worldsheet instantons, so the
     coupling needs Nbar_R^i = 0 (no left-moving oscillators here);
   * untwisted-only couplings beyond cubic vanish (Eq. 3.30) -- a special case of Rule 5;
   * Rule 4 flag: all twisted fields of plane i at one fixed point and Nbar_R^i = 2 mod 4; it can
     act only at a square lattice point of that plane (moduli-special), so it is a flag.
   * D4 (Kappl et al. Table E.2): the n1 <-> 1 - n1 swap sigma with W1 = 0 is an exact symmetry
     of the couplings; c(sigma t) = s(t) c(t), and a sigma-odd self-conjugate term vanishes.
4. The rebuilt order-<=4 truncation compared with 24F's 57-term TSV, with each term's grades.
5. Exponent ranks: 24F's 11-row block and the full 16 rows, at 24F's truncation and at an
   augmented one (base terms times neutral monomials), with and without Rule 5.
6. Numerical: rank of the coefficient map c -> F(phi, c) at random torus points (independent,
   Rule 5 filtered, D4-tied) and on all 4^6 components of the D4-symmetric locus Z.
"""
import json
import os
import sys
from fractions import Fraction as F
from itertools import product

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
if os.path.join(HERE, "engine") not in sys.path:
    sys.path.insert(0, os.path.join(HERE, "engine"))

import audit_core as A  # noqa: E402
import fsystem as FSY  # noqa: E402
import probe_masses as PM  # noqa: E402
import probe_vacuum as PV  # noqa: E402

WARD_DROP = (("y1", 0), ("y2", 1))
SCRATCH_24F = ("/private/tmp/claude-501/-Users-ricfulop--local-share-openresearch-worktrees-db17dab4-"
               "9ce6-4c05-8419-37d96ef81d19-chat-40d05192-d3d4-4202-45be-7055fb6a9567/f94879df-0a0b-"
               "4bf0-9566-e18f40ff0b9c/scratchpad/t24f/exploratory/"
               "wave24_track24f_z4r_witness_f_and_d_flat_solve")
BLOCK11 = ["phib2", "xb3", "n2", "phib3", "phib4", "phib7", "x3", "xb4", "xb5", "y3", "y4"]


# ------------------------------------------------------------------ basic structures
def S():
    return FSY.structures()


def gname(g):
    return "*".join(g)


def row_label(c):
    n, i = c
    return n if A.block_of(n) is None else n


def rows16():
    return [c for c in S()["r2"] if c not in WARD_DROP]


def chi_matrix():
    return np.array([a["chi"] for a in S()["active"]], dtype=float).T   # 25 x 27


def exp_matrix():
    return [list(a["exp"]) for a in S()["active"]]                       # 27 x 26


def term_char(core, n):
    act = S()["active"]
    tot = list(core["chi"])
    for k, p in enumerate(n):
        if p:
            tot = [a + p * b for a, b in zip(tot, act[k]["chi"])]
    return tot


def allowed(core, n):
    return FSY.is_zero_mod(A.sub(A.w_char(), term_char(core, n)))


def neutral(n):
    return FSY.neutral(n, S()["active"])


# ------------------------------------------------------------------ selection rules beyond charges
def term_fields(core, n):
    out = list(core["gen"])
    for k, p in enumerate(n):
        out += list(S()["active"][k]["gen"]) * p
    return out


def plane_data(fields):
    fl = A.fields()
    t = [0, 0, 0]
    rs = [F(0)] * 3
    for f in fields:
        assert fl[f]["osc"] is None, f
        R = fl[f]["R"]
        for i in range(3):
            rs[i] += R[i]
            if R[i] == 1:
                t[i] += 1
    nbar = [r / 2 - 1 for r in rs]
    return t, nbar


def rule5(fields):
    """(ok, reason, t, Nbar_R).  H-momentum and Rule 5 of arXiv:1107.2137 for oscillator-free
    states in Z2 planes (instantons in plane i iff t_i >= 3)."""
    t, nbar = plane_data(fields)
    L = len(fields)
    if any(x.denominator != 1 or x < 0 for x in nbar):
        return False, "H-momentum", t, nbar
    assert sum(nbar) == L - 3
    for i in range(3):
        if t[i] <= 2 and nbar[i] != 0:
            return False, "Rule5-plane%d" % (i + 1), t, nbar
    return True, "", t, nbar


def rule4_flag(fields):
    """Planes where Rule 4 could act at a square-lattice point: all twisted fields of the plane
    at one fixed point (labels n[2i-2], n[2i-1]) and Nbar_R^i = 2 mod 4."""
    fl = A.fields()
    t, nbar = plane_data(fields)
    out = []
    for i in range(3):
        tw = [f for f in fields if fl[f]["R"][i] == 1]
        if not tw:
            continue
        labels = {(fl[f]["n"][2 * i], fl[f]["n"][2 * i + 1]) for f in tw}
        if len(labels) == 1 and nbar[i] % 4 == 2:
            out.append(i + 1)
    return out


def moduli_planes(fields):
    """Planes with worldsheet instantons (t_i >= 3): the coupling can depend on (T_i, U_i)."""
    t, _ = plane_data(fields)
    return [i + 1 for i in range(3) if t[i] >= 3]


# ------------------------------------------------------------------ D4 swap on generators and terms
_SIG = {}


def sigma_field(n):
    if n not in _SIG:
        _SIG[n] = PM.d4_partner(n)
    return _SIG[n]


def _perm_sign(src, dst):
    src = list(src)
    sgn = 1
    for i in range(len(dst)):
        j = src.index(dst[i])
        if j != i:
            src[i], src[j] = src[j], src[i]
            sgn = -sgn
    return sgn


def sigma_generator(g, index):
    """Image of generator g under sigma: (index of target generator, sign)."""
    img = tuple(sigma_field(f) for f in g)
    key = tuple(sorted(img))
    k = index[key]
    tgt = index["_gen"][k]
    if len(g) == 1:
        return k, 1
    if len(g) == 2 and A.block_of(g[0])[0] == "x":
        return k, 1
    return k, _perm_sign(img, tgt)


def gen_index(gens):
    idx = {tuple(sorted(g)): k for k, g in enumerate(gens)}
    idx["_gen"] = list(gens)
    return idx


def sigma_term(core_idx, n):
    """sigma(core * prod I^n) = s * core' * prod I^n' ; returns (core_idx', n', s)."""
    st = S()
    acts = [a["gen"] for a in st["active"]]
    cores = [c["gen"] for c in st["cores"]]
    ai, ci = gen_index(acts), gen_index(cores)
    kc, s = sigma_generator(cores[core_idx], ci)
    n2 = [0] * len(acts)
    for k, p in enumerate(n):
        if p:
            k2, sk = sigma_generator(acts[k], ai)
            n2[k2] += p
            s *= sk ** p
    return kc, tuple(n2), s


# ------------------------------------------------------------------ MILP helpers
def _milp_base(core_chi, order=None, positive=False, extra_rows=None, nmax=15):
    """Variables: n (27 ints) + 9 torsion slacks.  Constraint chi(core) + sum n chi = chi_W mod
    torsion (core_chi None means the neutral problem)."""
    act = S()["active"]
    nk = len(act)
    C = chi_matrix()
    tgt = np.array(A.w_char(), float) - (np.array(core_chi, float) if core_chi is not None else
                                         np.array(A.w_char(), float))
    if core_chi is None:
        tgt = np.zeros(25)
    Aeq = np.zeros((25, nk + 9))
    Aeq[:, :nk] = C
    for j, m in enumerate(A.ORDERS):
        Aeq[16 + j, nk + j] = -m
    cons = [LinearConstraint(Aeq, tgt, tgt)]
    if order is not None:
        row = np.zeros(nk + 9)
        row[:nk] = 1
        cons.append(LinearConstraint(row[None, :], order, order))
    if extra_rows:
        cons += extra_rows
    lb = np.concatenate([np.ones(nk) if positive else np.zeros(nk), -400 * np.ones(9)])
    ub = np.concatenate([nmax * np.ones(nk), 400 * np.ones(9)])
    cost = np.concatenate([np.ones(nk), np.zeros(9)])
    return cost, cons, Bounds(lb, ub), nk


def _verify_core(core, n):
    assert allowed(core, n), "MILP solution fails exact re-verification"


def min_dressing(core):
    cost, cons, bnd, nk = _milp_base(core["chi"])
    res = milp(cost, constraints=cons, integrality=np.ones(len(cost)), bounds=bnd)
    if res.status != 0:
        return None
    n = tuple(int(round(x)) for x in res.x[:nk])
    _verify_core(core, n)
    return n


def positive_neutral():
    cost, cons, bnd, nk = _milp_base(None, positive=True, nmax=40)
    res = milp(cost, constraints=cons, integrality=np.ones(len(cost)), bounds=bnd)
    assert res.status == 0
    n = tuple(int(round(x)) for x in res.x[:nk])
    assert all(x >= 1 for x in n) and neutral(n)
    return n


def enumerate_dressings(core, order, cap=400, nbits=4):
    """All n >= 0 with sum n = order and the W character (binary-expanded MILP, no-good cuts)."""
    act = S()["active"]
    nk = len(act)
    C = chi_matrix()
    nb = nk * nbits
    tgt = np.array(A.w_char(), float) - np.array(core["chi"], float)
    Aeq = np.zeros((25, nb + 9))
    for k in range(nk):
        for b in range(nbits):
            Aeq[:, k * nbits + b] = C[:, k] * (2 ** b)
    for j, m in enumerate(A.ORDERS):
        Aeq[16 + j, nb + j] = -m
    ordrow = np.zeros(nb + 9)
    for k in range(nk):
        for b in range(nbits):
            ordrow[k * nbits + b] = 2 ** b
    cons = [LinearConstraint(Aeq, tgt, tgt), LinearConstraint(ordrow[None, :], order, order)]
    lb = np.concatenate([np.zeros(nb), -400 * np.ones(9)])
    ub = np.concatenate([np.ones(nb), 400 * np.ones(9)])
    out = []
    cuts_A, cuts_lb = [], []
    while len(out) < cap:
        allc = list(cons)
        if cuts_A:
            allc.append(LinearConstraint(np.array(cuts_A), np.array(cuts_lb), np.inf))
        res = milp(np.zeros(nb + 9), constraints=allc, integrality=np.ones(nb + 9),
                   bounds=Bounds(lb, ub))
        if res.status != 0:
            break
        z = [int(round(x)) for x in res.x[:nb]]
        n = tuple(sum(z[k * nbits + b] * 2 ** b for b in range(nbits)) for k in range(nk))
        _verify_core(core, n)
        out.append(n)
        row = np.zeros(nb + 9)
        ones = 0
        for i, v in enumerate(z):
            if v:
                row[i] = -1
                ones += 1
            else:
                row[i] = 1
        cuts_A.append(row)
        cuts_lb.append(1 - ones)
    return out, len(out) >= cap


def min_rule5_dressing(core, nmax=15, bigM=200):
    """Minimal-order dressing that also passes H-momentum and Rule 5 (binary b_i per plane:
    b_i = 1 -> t_i >= 3; b_i = 0 -> sum R'^i = 2, i.e. Nbar_R^i = 0)."""
    act = S()["active"]
    fl = A.fields()
    nk = len(act)

    def tr(fields):
        t = [0, 0, 0]
        r = [0, 0, 0]
        for f in fields:
            for i in range(3):
                Ri = fl[f]["R"][i]
                r[i] += int(Ri)
                t[i] += 1 if Ri == 1 else 0
        return t, r
    tc, rc = tr(core["gen"])
    tk = [tr(a["gen"]) for a in act]
    cost, cons, _, _ = _milp_base(core["chi"])
    nv = nk + 9 + 3
    cost = np.concatenate([cost, np.zeros(3)])
    cons2 = []
    for c in cons:
        Am = np.zeros((c.A.shape[0], nv))
        Am[:, :nk + 9] = c.A
        cons2.append(LinearConstraint(Am, c.lb, c.ub))
    for i in range(3):
        # r_i - 2 >= 0 ; r_i - 2 <= bigM b_i ; t_i >= 3 b_i
        rr = np.zeros(nv)
        tt = np.zeros(nv)
        for k in range(nk):
            rr[k] = tk[k][1][i]
            tt[k] = tk[k][0][i]
        cons2.append(LinearConstraint(rr[None, :], 2 - rc[i], np.inf))
        r2 = rr.copy()
        r2[nk + 9 + i] = -bigM
        cons2.append(LinearConstraint(r2[None, :], -np.inf, 2 - rc[i]))
        t2 = tt.copy()
        t2[nk + 9 + i] = -3
        cons2.append(LinearConstraint(t2[None, :], -tc[i], np.inf))
    lb = np.concatenate([np.zeros(nk), -400 * np.ones(9), np.zeros(3)])
    ub = np.concatenate([nmax * np.ones(nk), 400 * np.ones(9), np.ones(3)])
    res = milp(cost, constraints=cons2, integrality=np.ones(nv), bounds=Bounds(lb, ub))
    if res.status != 0:
        return None
    n = tuple(int(round(x)) for x in res.x[:nk])
    _verify_core(core, n)
    ok = rule5(term_fields(core, n))[0]
    assert ok
    return n


# ------------------------------------------------------------------ F rows of a term
def term_rows(core, n):
    """{row component: (chart exponent, sign)} for core * prod I^n."""
    act = S()["active"]
    out = {}
    for comp, (e0, s0) in core["lin"].items():
        e, s = FSY.monomial_exp(n, act, base=e0)
        out[comp] = (e, s * s0)
    return out


# ------------------------------------------------------------------ 24F's frozen TSV as data
def read_24f_terms(path):
    st = S()
    acts = {tuple(sorted(a["gen"])): k for k, a in enumerate(st["active"])}
    cores = {gname(c["gen"]): k for k, c in enumerate(st["cores"])}
    out = []
    with open(path, encoding="utf-8") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            r = dict(zip(head, line.rstrip("\n").split("\t")))
            n = [0] * len(st["active"])
            for tok in r["dressing"].split():
                n[acts[tuple(sorted(tok.split("*")))]] += 1
            out.append({"id": r["operator"], "core": cores[r["core"]], "n": tuple(n),
                        "order": int(r["dressing_order"]), "degree": int(r["field_degree"])})
    return out


# ------------------------------------------------------------------ lattice ranks
def lattice_facts():
    st = S()
    act = st["active"]
    nk = len(act)
    C = [a["chi"] for a in act]
    exact = [[C[k][i] for k in range(nk)] for i in range(16)]
    r_exact = PV.rank_q(exact)
    null = PV.nullspace_q(exact, nk)                    # basis of Lambda0 (x) Q
    E = exp_matrix()
    img = [[sum(v[k] * E[k][j] for k in range(nk)) for j in range(len(E[0]))] for v in null]
    r_img = PV.rank_q(img)
    # torus weights on the chart coordinates (16 Cartan coordinates per coordinate's weight)
    import fixed_space as FS
    wts = []
    for (nme, i) in st["coords"]:
        wts.append(list(FS.comp_weights(nme)[i]))
    r_torus = PV.rank_q([[wts[c][j] for c in range(len(wts))] for j in range(16)])
    # every active exponent difference lies in the torus-invariant lattice?
    return {"n_active": nk, "exact_rank": r_exact, "lambda0_rank": len(null),
            "image_rank": r_img, "chart_coords": len(st["coords"]), "torus_rank": r_torus,
            "invariant_rank": len(st["coords"]) - r_torus, "null_basis": null, "image": img}


def affine_rank(exps_by_row, rows):
    diffs = []
    for r in rows:
        es = sorted(set(exps_by_row.get(r, [])))
        if len(es) > 1:
            e0 = es[0]
            diffs += [[a - b for a, b in zip(e, e0)] for e in es[1:]]
    return PV.rank_q(diffs) if diffs else 0


# ------------------------------------------------------------------ numerical coefficient maps
def coefficient_layout(terms, rows, tie=None):
    """Flatten (term, row) entries: exponent matrix, signs, row index, class index."""
    ridx = {r: i for i, r in enumerate(rows)}
    cls_idx = {}
    E, sg, ri, ci = [], [], [], []
    for t in terms:
        key = (t["core"], t["n"])
        cls, s0 = (tie[key] if tie else (key, 1))
        c = cls_idx.setdefault(cls, len(cls_idx))
        for comp, (e, s) in t["rows"].items():
            if comp in ridx:
                E.append(e)
                sg.append(s0 * s)
                ri.append(ridx[comp])
                ci.append(c)
    return (np.array(E, float), np.array(sg, float), np.array(ri), np.array(ci), len(rows),
            len(cls_idx))


def coefficient_matrix(terms, rows, logz, tie=None, layout=None):
    """Columns = coefficient classes; tie maps term key -> (class key, sign)."""
    E, sg, ri, ci, nr, nc = layout if layout is not None else coefficient_layout(terms, rows, tie)
    M = np.zeros((nr, nc), complex)
    np.add.at(M, (ri, ci), sg * np.exp(E @ logz))
    return M


def num_rank(M, tol=1e-9):
    if M.size == 0:
        return 0
    s = np.linalg.svd(M, compute_uv=False)
    return int((s > tol * s.max()).sum())


def build_tie(terms):
    """sigma-orbit classes over the given term set (closed under sigma); sigma-odd fixed terms
    are dropped (their coefficient vanishes)."""
    keys = {(t["core"], t["n"]) for t in terms}
    tie, odd = {}, []
    for (c, n) in sorted(keys):
        c2, n2, s = sigma_term(c, n)
        k2 = (c2, n2)
        assert k2 in keys, "term set not sigma-closed"
        if k2 == (c, n):
            if s == -1:
                odd.append((c, n))
            tie[(c, n)] = ((c, n), 1)
        else:
            rep = min((c, n), k2)
            tie[(c, n)] = (rep, 1 if rep == (c, n) else s)
    return tie, odd


def sigma_close(terms):
    st = S()
    have = {(t["core"], t["n"]) for t in terms}
    out = list(terms)
    for t in terms:
        c2, n2, _ = sigma_term(t["core"], t["n"])
        if (c2, n2) not in have:
            have.add((c2, n2))
            out.append(make_term(c2, n2, tag="sigma(%s)" % t.get("id", "")))
    return out


def make_term(ci, n, tag=""):
    core = S()["cores"][ci]
    flds = term_fields(core, n)
    ok, why, t, nbar = rule5(flds)
    return {"id": tag, "core": ci, "n": tuple(n), "rows": term_rows(core, n), "order": sum(n),
            "degree": len(flds), "rule5": ok, "rule5_reason": why, "t": t,
            "nbarR": [int(x) if x.denominator == 1 else str(x) for x in nbar],
            "moduli_planes": moduli_planes(flds), "rule4_flag": rule4_flag(flds),
            "untwisted_only": all(A.fields()[f]["sector"] == (0, 0) for f in flds)}


def dfs_dressings(core, max_order):
    return [n for n in FSY.dressings_up_to(core["chi"], max_order)]


def main(path24f=None):
    out = {}
    st = S()
    act, cores = st["active"], st["cores"]
    R16 = rows16()
    out["rows16"] = ["%s[%d]" % r for r in R16]
    # 1. lattices
    lf = lattice_facts()
    pos = positive_neutral()
    out["lattice"] = {k: lf[k] for k in ("n_active", "exact_rank", "lambda0_rank", "image_rank",
                                         "chart_coords", "torus_rank", "invariant_rank")}
    out["lattice"]["positive_neutral"] = list(pos)
    out["lattice"]["positive_neutral_order"] = sum(pos)
    out["lattice"]["all_order_deficit_V1"] = len(R16) - lf["image_rank"]
    out["lattice"]["all_order_deficit_V2"] = len(R16) - lf["image_rank"] - 6
    # 2. minimal dressings of every core
    mins = {}
    for ci, c in enumerate(cores):
        n = min_dressing(c)
        n5 = min_rule5_dressing(c)
        mins[gname(c["gen"])] = {"order": sum(n), "degree": len(term_fields(c, n)),
                                 "rule5_of_min": rule5(term_fields(c, n))[0],
                                 "rule5_min_order": sum(n5), "rule5_min_degree": len(term_fields(c, n5)),
                                 "rows": ["%s[%d]" % r for r in c["lin"]]}
    out["min_dressings"] = mins
    # phib2: all minimal dressings
    cphi = next(i for i, c in enumerate(cores) if c["gen"] == ("phib2",))
    order = mins["phib2"]["order"]
    sols, capped = enumerate_dressings(cores[cphi], order)
    exps = {}
    for n in sols:
        e, s = term_rows(cores[cphi], n)[("phib2", 0)]
        exps.setdefault(e, []).append(n)
    sig = {}
    for n in sols:
        c2, n2, s = sigma_term(cphi, n)
        sig[n] = (n2 in sols, s, n2 == n)
    names = [gname(a["gen"]) for a in act]

    def nstr(n):
        return " ".join("%s^%d" % (names[k], p) if p > 1 else names[k] for k, p in enumerate(n) if p)
    out["phib2"] = {"min_order": order, "n_min_dressings": len(sols), "enumeration_capped": capped,
                    "n_distinct_chart_monomials": len(exps),
                    "dressings": [nstr(n) for n in sols],
                    "rule5": [rule5(term_fields(cores[cphi], n))[0] for n in sols],
                    "sigma_closed": all(v[0] for v in sig.values()),
                    "sigma_fixed_odd": sum(1 for v in sig.values() if v[2] and v[1] == -1)}
    # order-13 multiples of 24F's W019
    if path24f is None:
        path24f = os.path.join(SCRATCH_24F, "superpotential_terms.tsv")
    t24 = read_24f_terms(path24f)
    w019 = next(t for t in t24 if t["id"] == "W019")
    k1 = names.index("phi1")
    k2 = names.index("phi2")
    k6 = names.index("phi6")
    k7 = names.index("phi7")
    mult = {}
    for lab, (a, b) in (("phi1*phi2", (k1, k2)), ("phi6*phi7", (k6, k7))):
        n = list(w019["n"])
        n[a] += 1
        n[b] += 1
        n = tuple(n)
        e = term_rows(cores[cphi], n)[("phib2", 0)][0]
        mult[lab] = {"allowed": allowed(cores[cphi], n),
                     "rule5": rule5(term_fields(cores[cphi], n))[0],
                     "distinct_from_W019": e != term_rows(cores[cphi], w019["n"])[("phib2", 0)][0]}
    out["phib2"]["W019_in_min_set"] = w019["n"] in sols
    out["phib2"]["order13_multiples"] = mult
    c2, n2, s = sigma_term(cphi, w019["n"])
    out["phib2"]["sigma_W019"] = {"dressing": nstr(n2), "sign": s, "same_as_W019": n2 == w019["n"],
                                  "in_24F_table": any(t["n"] == n2 and t["core"] == cphi for t in t24),
                                  "rule5": rule5(term_fields(cores[cphi], n2))[0]}
    # 3./4. rebuild order <= 4 truncation and compare with 24F
    base = []
    for ci, c in enumerate(cores):
        for n in dfs_dressings(c, 4):
            base.append(make_term(ci, n))
    covered = {t["core"] for t in base}
    tops = []
    for ci, c in enumerate(cores):
        if ci not in covered:
            o = sum(min_dressing(c))
            ns, cap = enumerate_dressings(c, o)
            assert not cap
            for n in ns:
                tops.append(make_term(ci, n))
    k24 = {(t["core"], t["n"]): t for t in t24}
    kbase = {(t["core"], t["n"]) for t in base}
    ktops = {(t["core"], t["n"]) for t in tops}
    out["truncation"] = {
        "order_le4_terms": len(base), "24F_order_le4": sum(1 for t in t24 if t["order"] <= 4),
        "order_le4_match": kbase == {k for k, t in k24.items() if t["order"] <= 4},
        "uncovered_cores": sorted({gname(cores[t["core"]]["gen"]) for t in tops}),
        "minimal_ties_all": len(tops), "24F_above4": sum(1 for t in t24 if t["order"] > 4),
        "24F_above4_in_tie_set": all(k in ktops for k, t in k24.items() if t["order"] > 4),
        "ties_per_core": {gname(cores[c]["gen"]): sum(1 for t in tops if t["core"] == c)
                          for c in sorted({t["core"] for t in tops})}}
    # grades of 24F's 57 terms
    rows_tab = []
    for t in t24:
        mt = make_term(t["core"], t["n"])
        assert mt["order"] == t["order"] and mt["degree"] == t["degree"], t["id"]
        c2, n2, s = sigma_term(t["core"], t["n"])
        rows_tab.append({"id": t["id"], "core": gname(cores[t["core"]]["gen"]), "order": t["order"],
                         "degree": t["degree"], "rule5": mt["rule5"], "reason": mt["rule5_reason"],
                         "untwisted_only": mt["untwisted_only"], "t": mt["t"], "nbarR": mt["nbarR"],
                         "moduli_planes": mt["moduli_planes"], "rule4_flag": mt["rule4_flag"],
                         "sigma_partner_in_table": (c2, n2) in k24, "sigma_self": (c2, n2) == (t["core"], t["n"]),
                         "sigma_sign": s, "rows": sorted("%s[%d]" % r for r in mt["rows"])})
    out["terms24F"] = rows_tab
    # 5. exponent ranks
    T24 = [make_term(t["core"], t["n"], t["id"]) for t in t24]

    def by_row(terms, rule5_only=False):
        d = {}
        for t in terms:
            if rule5_only and not t["rule5"]:
                continue
            for comp, (e, s) in t["rows"].items():
                d.setdefault(comp[0], []).append(e)
        return d
    blk = BLOCK11
    EM = exp_matrix()
    all16 = [r[0] for r in R16]
    neut = FSY.neutral_monomials(4)
    neut_terms = []
    aug = []
    seen = set()
    for t in T24 + [x for x in tops]:
        for nn in [tuple([0] * len(act))] + [tuple(x) for x in neut]:
            n = tuple(a + b for a, b in zip(t["n"], nn))
            if (t["core"], n) in seen:
                continue
            seen.add((t["core"], n))
            aug.append(make_term(t["core"], n))
    out["exponent_ranks"] = {
        "neutral_monomials_deg_le4": len(neut),
        "neutral_image_rank_deg_le4": PV.rank_q([[sum(v[k] * EM[k][j] for k in range(len(act)))
                                                  for j in range(26)] for v in neut]) if neut else 0,
        "block11_24F": affine_rank(by_row(T24), blk),
        "rows16_24F": affine_rank(by_row(T24), all16),
        "block11_24F_rule5": affine_rank(by_row(T24, True), blk),
        "augmented_terms": len(aug),
        "block11_aug": affine_rank(by_row(aug), blk),
        "rows16_aug": affine_rank(by_row(aug), all16),
        "rows16_aug_rule5": affine_rank(by_row(aug, True), all16),
        "per_row_aug_rule5": {r: affine_rank(by_row(aug, True), [r]) for r in all16},
        "rows_single_monomial_24F": sorted(r for r in all16 if len(set(by_row(T24).get(r, []))) == 1),
        "rows_single_monomial_24F_rule5": sorted(r for r in all16 if len(set(by_row(T24, True).get(r, []))) <= 1),
    }
    # 6. numerical coefficient-map ranks
    rng = np.random.default_rng(24061)
    ncoord = len(st["coords"])
    sets = {"T24": T24, "T24_rule5": [t for t in T24 if t["rule5"]],
            "aug": aug, "aug_rule5": [t for t in aug if t["rule5"]]}
    ranks = {}
    for lab, ts in sets.items():
        rr = []
        for _ in range(3):
            logz = rng.normal(size=ncoord) * 0.3 + 1j * rng.uniform(0, 2 * np.pi, ncoord)
            rr.append(num_rank(coefficient_matrix(ts, R16, logz)))
        ranks[lab] = rr
    # D4-tied: sigma-closed sets
    tied = {}
    for lab in ("T24_rule5", "aug_rule5"):
        ts = sigma_close(sets[lab])
        ts = [t for t in ts if t["rule5"]]
        tie, odd = build_tie(ts)
        ts2 = [t for t in ts if (t["core"], t["n"]) not in set(odd)]
        rr = []
        for _ in range(3):
            logz = rng.normal(size=ncoord) * 0.3 + 1j * rng.uniform(0, 2 * np.pi, ncoord)
            rr.append(num_rank(coefficient_matrix(ts2, R16, logz, tie)))
        tied[lab] = {"terms": len(ts2), "classes": len({tie[(t["core"], t["n"])][0] for t in ts2}),
                     "sigma_odd_vanishing": len(odd), "rank_random": rr}
    # rank on the D4-symmetric locus Z (all 4^6 ratio choices) for the augmented tied set
    pairs = [("n7", 0, "n8", 0), ("phi11", 0, "phi12", 0), ("phi13", 0, "phi14", 0),
             ("x4", 1, "x5", 2), ("y3", 1, "y5", 1), ("y4", 0, "y6", 0)]
    cidx = {c: i for i, c in enumerate(st["coords"])}
    ts = [t for t in sigma_close(sets["aug_rule5"]) if t["rule5"]]
    tie, odd = build_tie(ts)
    ts2 = [t for t in ts if (t["core"], t["n"]) not in set(odd)]
    zr = []
    lay = coefficient_layout(ts2, R16, tie)
    phases = [0, np.pi / 2, np.pi, 3 * np.pi / 2]
    base_logz = rng.normal(size=ncoord) * 0.3 + 1j * rng.uniform(0, 2 * np.pi, ncoord)
    for choice in product(range(4), repeat=6):
        logz = base_logz.copy()
        for (a, ia, b, ib), ph in zip(pairs, choice):
            logz[cidx[(b, ib)]] = logz[cidx[(a, ia)]] + 1j * phases[ph]
        zr.append(num_rank(coefficient_matrix(ts2, R16, logz, tie, lay)))
    tied["Z_locus"] = {"components": len(zr), "min_rank": int(min(zr)), "max_rank": int(max(zr)),
                       "dim_quotient": lf["invariant_rank"] - len(pairs)}
    out["coefficient_rank"] = {"independent": ranks, "d4_tied": tied}
    return out


if __name__ == "__main__":
    res = main(sys.argv[1] if len(sys.argv) > 1 else None)
    os.makedirs(os.path.join(HERE, "outputs"), exist_ok=True)
    with open(os.path.join(HERE, "outputs", "v1_probe.json"), "w", encoding="utf-8") as fh:
        json.dump(res, fh, indent=1, allow_nan=False, default=str)
    sm = {k: v for k, v in res.items() if k not in ("terms24F",)}
    print(json.dumps(sm, indent=1, default=str)[:12000])
