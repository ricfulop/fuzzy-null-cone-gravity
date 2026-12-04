"""Attach the source's configuration labels (Table E.2) to this audit's engine irreps.

Labels only: every charge used later is recomputed from the engine weights.  The match
also re-derives every printed U(1) column (q_anom, q_Y, q_X, q1..q6) as one exact
root-orthogonal 16-vector, so a wrong label or a wrong projection convention raises.
"""
import os
from fractions import Fraction as F
from functools import lru_cache

import model_input as MI
import spec_engine as E

HERE = os.path.dirname(os.path.abspath(__file__))
COLS = ["q_anom", "q_Y", "q_X", "q1", "q2", "q3", "q4", "q5", "q6", "q_Z4R"]


def read_table():
    rows = []
    with open(os.path.join(HERE, "data", "table_e2.tsv"), encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            c = line.rstrip("\n").split("\t")
            sec, _, fp = c[0].partition(":")
            rows.append({"sector": sec, "fp": fp.split(",") if fp else None,
                         "rep": c[1].split(","), "q": [F(x) for x in c[2:12]],
                         "g": c[12].split("|"), "c": c[13].split("|")})
    return rows


def solve_exact(A, b):
    """Exact solution t of A t = b (rows of A rational), or None if inconsistent."""
    n = len(A[0])
    M = [list(map(F, r)) + [F(v)] for r, v in zip(A, b)]
    piv, r = [], 0
    for c in range(n):
        p = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        inv = 1 / M[r][c]
        M[r] = [x * inv for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [x - f * y for x, y in zip(M[i], M[r])]
        piv.append(c)
        r += 1
    if any(M[i][n] != 0 for i in range(r, len(M))):
        return None
    t = [F(0)] * n
    for i, c in enumerate(piv):
        t[c] = M[i][n]
    return tuple(t)


@lru_cache(maxsize=1)
def build():
    roots = E.gauge_roots()
    facs = E.root_factors(roots)
    first = [f for f in facs if any(r[i] != 0 for r in f for i in range(8))]
    second = [f for f in facs if f not in first]
    su3c = next(f for f in first if len(f) == 6)
    su2l = next(f for f in first if len(f) == 2)
    su3h = next(f for f in second if len(f) == 6)
    su2pair = [f for f in second if len(f) == 2]
    states, partner_ok = E.all_states()
    irreps = E.group_irreps(states, roots)
    T = E.vadd(*[s["w"] for s in states])
    for ir in irreps:
        pab = E.projector_out(ir["weights"], roots)
        assert len(set(pab)) == 1
        ir["pab"] = pab[0]

    def dim_in(ir, fac):
        other = [r for r in roots if r not in fac]
        return len(set(E.projector_out(ir["weights"], other)))

    tX = E.projector_out([MI.T_X], roots)[0]
    tY = MI.Y_PRINTED
    assert all(E.dot(tY, r) == 0 for r in roots)
    table = read_table()
    best = None
    for order in ((0, 1), (1, 0)):
        s4, s5 = su2pair[order[0]], su2pair[order[1]]
        for sgn in (1, -1):
            res = _match(irreps, table, (su3c, su2l, su3h, s4, s5), sgn, tX, tY, T, dim_in, roots)
            if res is not None:
                assert best is None, "ambiguous Table E.2 match"
                best = dict(order=order, sign=sgn, fields=res[0], gens=res[1])
    assert best is not None, "no consistent Table E.2 match"
    fac = {"SU3c": su3c, "SU2L": su2l, "SU3h": su3h,
           "SLOT4": su2pair[best["order"][0]], "SLOT5": su2pair[best["order"][1]]}
    return {"roots": roots, "factors": fac, "states": states, "irreps": irreps, "T": T,
            "fields": best["fields"], "gens": best["gens"], "sign": best["sign"],
            "partner_ok": partner_ok}


def _fp_ok(ir, row):
    if row["fp"] is None:
        return ir["sector"] == (0, 0) and ir["R"][int(row["sector"][1]) - 1] == 2
    secname = {(1, 0): "T10", (0, 1): "T01", (1, 1): "T11"}.get(ir["sector"])
    if secname != row["sector"]:
        return False
    for got, want in zip(ir["n"], row["fp"]):
        if want == "*":
            if got is not None:
                return False
        elif want == "n1":
            if got not in (0, 1):
                return False
        elif got != int(want):
            return False
    return True


def _match(irreps, table, facs, sgn, tX, tY, T, dim_in, roots):
    phi1 = [ir for ir in irreps if ir["sector"] == (0, 0) and ir["R"] == (2, 0, 0)
            and len(ir["weights"]) == 1 and sgn * E.dot(ir["pab"], tX) == -4]
    if len(phi1) != 1:
        return None
    anom_unit = sgn * E.dot(phi1[0]["pab"], T)
    used = set()
    fields = {}
    for row in table:
        dims = tuple(int(x.rstrip("b")) for x in row["rep"])
        hits = []
        for idx, ir in enumerate(irreps):
            if idx in used or not _fp_ok(ir, row):
                continue
            if tuple(dim_in(ir, f) for f in facs) != dims:
                continue
            if sgn * E.dot(ir["pab"], tY) != row["q"][1] or sgn * E.dot(ir["pab"], tX) != row["q"][2]:
                continue
            if 4 * sgn * E.dot(ir["pab"], T) / anom_unit != row["q"][0]:
                continue
            hits.append(idx)
        need = len(row["c"])
        if len(hits) != need:
            return None
        hits.sort(key=lambda i: irreps[i]["n"][0] or 0)
        for name, idx in zip(row["c"], hits):
            used.add(idx)
            fields[name] = dict(irreps[idx], name=name, general=row["g"][row["c"].index(name)],
                                printed=dict(zip(COLS, row["q"])), rep=row["rep"])
    if len(used) != len(irreps):
        return None
    gens = {}
    for k, col in enumerate(COLS[:-1]):
        A, b = [], []
        for f in fields.values():
            A.append([sgn * x for x in f["pab"]])
            b.append(f["printed"][col])
        for r in roots:
            A.append(list(r))
            b.append(F(0))
        t = solve_exact(A, b)
        if t is None:
            return None
        gens[col] = t
    return fields, gens


def discrete(field):
    """(R'_1, R'_2, R'_3 mod 4; k, l; n1, n3, n5, n2+n4+n6 mod 2) for a field."""
    k, l = field["sector"]
    n = [0 if x is None else x for x in field["n"]]
    R = [int(r) % 4 for r in field["R"]]
    return (R[0], R[1], R[2], k % 2, l % 2, n[0] % 2, n[2] % 2, n[4] % 2, (n[1] + n[3] + n[5]) % 2)


DISC_ORDER = (4, 4, 4, 2, 2, 2, 2, 2, 2)
