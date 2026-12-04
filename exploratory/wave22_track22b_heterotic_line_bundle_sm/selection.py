"""S(U(1)^5) selection rules, the exact (gauge) discrete remnant, and the frozen C4 tier-A rule.

Charges are integer 5-vectors modulo Z(1,1,1,1,1).

Three levels (frozen in DESIGN_GATE.md):
  * PERT0  perturbative rule at the Abelian locus (no singlet VEVs): q in Z(1,..,1).
  * PERTP  perturbative rule with holomorphic insertions of VEV'd singlets P:
           -q in Semigroup(q_alpha, alpha in P) + Z(1,..,1)   (exact uncapacitated-flow criterion).
  * EXACT  unbroken gauge remnant: q in Lambda_P = Z(1,..,1) + Lambda_inst + Z A + sum_P Z q_alpha,
           Lambda_inst = {(k_a . w)_a : w in H_2(X/Gamma, Z)_free}.  For the tetraquadric quotient,
           H^2(X/Gamma,Z)_free pulls back to D4 = {v in Z^4 : sum v even}, so H_2 = D4* =
           Z^4 + Z(1/2,1/2,1/2,1/2) in upstairs coordinates; worldsheet instantons on C carry
           S(U(1)^5) charge (deg L_a|_C)_a (Pfaffian zero-mode count), and A is the mixed
           S(U(1)^5)-SU(3)^2 anomaly vector of the downstairs spectrum (universal axion).
An operator forbidden at EXACT level is forbidden by an exact gauge symmetry; one allowed at EXACT
but forbidden at PERTP is generated at most non-perturbatively (instanton suppressed).
"""
from __future__ import annotations

from fractions import Fraction
from itertools import combinations, combinations_with_replacement

from exact_linalg import hermite_rows, in_lattice, rank_q, smith_diagonal

DIAG = (1, 1, 1, 1, 1)


def instanton_lattice_rows(ks):
    """Generators (k_a . w)_a for w in a Z-basis of D4* = <e1,e2,e3,e4,(1/2)(1,1,1,1)>."""
    rows = []
    m = len(ks[0])
    for i in range(m):
        rows.append(tuple(k[i] for k in ks))
    half = []
    for k in ks:
        s = sum(k)
        if s % 2:
            raise ValueError("line bundle not in D4: no equivariant structure")
        half.append(s // 2)
    rows.append(tuple(half))
    return rows


def lattice(gens):
    return hermite_rows([list(DIAG)] + [list(g) for g in gens])


def lattice_rank(gens):
    return rank_q([list(DIAG)] + [list(g) for g in gens])


def remnant_group(gens):
    """Invariant factors of Z^5 / Lambda (finite part) and the number of continuous U(1)s."""
    rows = [list(DIAG)] + [list(g) for g in gens]
    r = rank_q(rows)
    sd = smith_diagonal(rows)
    torsion = [d for d in sd if d > 1]
    return {"continuous_u1": 5 - r, "finite_invariant_factors": torsion}


def flow_feasible(r, edges):
    """Is r = sum_alpha n_alpha (e_a - e_b), n >= 0 integer, for edges (a,b)?  (Gale/Hoffman)."""
    if sum(r) != 0:
        return False
    nodes = range(len(r))
    for size in range(1, len(r) + 1):
        for U in combinations(nodes, size):
            Us = set(U)
            closed = not any((a in Us and b not in Us) for (a, b) in edges)
            if closed and sum(r[a] for a in Us) > 0:
                return False
    return True


def edges_of(charges):
    out = []
    for q in charges:
        pos = [i for i, x in enumerate(q) if x == 1]
        negs = [i for i, x in enumerate(q) if x == -1]
        if len(pos) != 1 or len(negs) != 1 or sum(abs(x) for x in q) != 2:
            raise ValueError("singlet charge not of the form e_a - e_b")
        out.append((pos[0], negs[0]))
    return out


def pert_allowed(q, vev_charges=()):
    """Holomorphic perturbative rule: q + sum n_alpha q_alpha in Z(1,..,1), n >= 0."""
    s = sum(q)
    if s % 5:
        return False
    c = s // 5
    r = tuple(c - x for x in q)
    if not vev_charges:
        return not any(r)
    return flow_feasible(r, edges_of(vev_charges))


def exact_allowed(q, hnf):
    return in_lattice(list(q), hnf)


def anomaly_vector(fields):
    """Mixed S(U(1)^5)-SU(3)^2 anomaly: sum over chiral colour triplets (2T = 1 each)."""
    A = [0] * 5
    for f in fields:
        c, mult = f["charge"], f["mult"]
        if f["kind"] == "10" and f["component"] == "Q":
            w = 2
        elif f["kind"] == "10" and f["component"] == "u":
            w = 1
        elif f["kind"] == "10b" and f["component"] == "Q":
            w = 2
        elif f["kind"] == "10b" and f["component"] == "u":
            w = 1
        elif f["kind"] in ("5b", "5") and f["component"] == "T":
            w = 1
        else:
            w = 0
        for i in range(5):
            A[i] += w * mult * c[i]
    return tuple(A)


def collect(fields):
    """Group the downstairs fields by role with multiplicities."""
    tens, fivebars, fives, singlets = {}, {}, {}, {}
    for f in fields:
        key = tuple(f["charge"])
        if f["kind"] == "10":
            d = tens.setdefault(key, {"Q": 0, "u": 0, "e": 0})
            d[f["component"]] += f["mult"]
        elif f["kind"] == "5b":
            d = fivebars.setdefault(key, {"T": 0, "D": 0})
            d[f["component"]] += f["mult"]
        elif f["kind"] == "5":
            d = fives.setdefault(key, {"T": 0, "D": 0})
            d[f["component"]] += f["mult"]
        elif f["kind"] == "1":
            singlets[key] = singlets.get(key, 0) + f["mult"]
    return tens, fivebars, fives, singlets


def hd_scenarios(fivebars):
    """Possible H_d sectors: 5bar sectors whose doublet count exceeds the triplet count."""
    return [s for s, d in fivebars.items() if d["D"] > d["T"]]


def operator_instances(fields, hd_sector):
    """Enumerate charge vectors of every superpotential operator instance (by sector)."""
    tens, fivebars, fives, singlets = collect(fields)
    Lsec = {s: d["D"] - (1 if s == hd_sector else 0) for s, d in fivebars.items()}
    Lsec = {s: m for s, m in Lsec.items() if m > 0}
    Qsec = {s: d["Q"] for s, d in tens.items() if d["Q"] > 0}
    usec = {s: d["u"] for s, d in tens.items() if d["u"] > 0}
    esec = {s: d["e"] for s, d in tens.items() if d["e"] > 0}
    dsec = {s: d["T"] for s, d in fivebars.items() if d["T"] > 0}
    husec = {s: d["D"] for s, d in fives.items() if d["D"] > 0}

    def add(*vs):
        return tuple(sum(x) for x in zip(*vs))

    ops = {k: [] for k in ("QLd", "LLe", "udd", "LHu", "QQQL", "udue", "Yu", "Yd", "Ye", "mu")}
    for q in Qsec:
        for l in Lsec:
            for d in dsec:
                ops["QLd"].append(((q, l, d), add(q, l, d)))
    for (l1, l2) in combinations_with_replacement(sorted(Lsec), 2):
        if l1 == l2 and Lsec[l1] < 2:
            continue
        for e in esec:
            ops["LLe"].append(((l1, l2, e), add(l1, l2, e)))
    for u in usec:
        for (d1, d2) in combinations_with_replacement(sorted(dsec), 2):
            if d1 == d2 and dsec[d1] < 2:
                continue
            ops["udd"].append(((u, d1, d2), add(u, d1, d2)))
    for l in Lsec:
        for h in husec:
            ops["LHu"].append(((l, h), add(l, h)))
    for (q1, q2, q3) in combinations_with_replacement(sorted(Qsec), 3):
        if q1 == q2 == q3 and Qsec[q1] < 2:
            continue
        for l in Lsec:
            ops["QQQL"].append(((q1, q2, q3, l), add(q1, q2, q3, l)))
    for (u1, u2) in combinations_with_replacement(sorted(usec), 2):
        if u1 == u2 and usec[u1] < 2:
            continue
        for d in dsec:
            for e in esec:
                ops["udue"].append(((u1, u2, d, e), add(u1, u2, d, e)))
    for q in Qsec:
        for u in usec:
            for h in husec:
                ops["Yu"].append(((q, u, h), add(q, u, h)))
    if hd_sector is not None:
        for q in Qsec:
            for d in dsec:
                ops["Yd"].append(((q, hd_sector, d), add(q, hd_sector, d)))
        for l in Lsec:
            for e in esec:
                ops["Ye"].append(((l, hd_sector, e), add(l, hd_sector, e)))
        for h in husec:
            ops["mu"].append(((hd_sector, h), add(hd_sector, h)))
    return ops


def classify_ops(ops, vev_charges, hnf):
    """For every operator class: (#instances, #pert0-allowed, #pertP-allowed, #exact-allowed)."""
    out = {}
    for name, inst in ops.items():
        p0 = sum(1 for _, q in inst if pert_allowed(q))
        pp = sum(1 for _, q in inst if pert_allowed(q, vev_charges))
        ex = sum(1 for _, q in inst if exact_allowed(q, hnf))
        out[name] = {"n": len(inst), "pert0": p0, "pertP": pp, "exact": ex}
    return out


def tier_a(classified):
    """Frozen tier-A rule: every QLd, LLe and udd instance forbidden by the EXACT rule."""
    bad = [k for k in ("QLd", "LLe", "udd") if classified[k]["exact"] > 0]
    return ("PASS" if not bad else "STOP"), bad


def bipartite_rank(rows_allowed):
    """Structural (generic) rank of a 0/1 pattern = maximum bipartite matching."""
    nr = len(rows_allowed)
    match_col = {}

    def try_row(r, seen):
        for c, ok in enumerate(rows_allowed[r]):
            if ok and c not in seen:
                seen.add(c)
                if c not in match_col or try_row(match_col[c], seen):
                    match_col[c] = r
                    return True
        return False

    return sum(1 for r in range(nr) if try_row(r, set()))


def expand_fields(sec_mult):
    out = []
    for s, m in sorted(sec_mult.items()):
        out.extend([s] * m)
    return out


def yukawa_ranks(fields, hd_sector, vev_charges=()):
    """Generic ranks of Y_u (Q u H_u) and Y_d (Q H_d d) allowed by the perturbative rule."""
    tens, fivebars, fives, _ = collect(fields)
    Q = expand_fields({s: d["Q"] for s, d in tens.items() if d["Q"]})
    U = expand_fields({s: d["u"] for s, d in tens.items() if d["u"]})
    D = expand_fields({s: d["T"] for s, d in fivebars.items() if d["T"]})
    HU = [s for s, d in fives.items() if d["D"]]

    def add(*vs):
        return tuple(sum(x) for x in zip(*vs))

    res = {}
    for h in HU:
        pat = [[pert_allowed(add(q, u, h), vev_charges) for u in U] for q in Q]
        res["Yu"] = bipartite_rank(pat)
    if hd_sector is not None:
        pat = [[pert_allowed(add(q, hd_sector, d), vev_charges) for d in D] for q in Q]
        res["Yd"] = bipartite_rank(pat)
    return res


def kappa_tetraquadric(t):
    """kappa_i = d_ijk t^j t^k with d_ijk = 2 for distinct indices."""
    out = []
    for i in range(4):
        o = [t[j] for j in range(4) if j != i]
        e2 = o[0] * o[1] + o[0] * o[2] + o[1] * o[2]
        out.append(4 * e2)
    return out
