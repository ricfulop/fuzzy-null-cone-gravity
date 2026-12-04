"""Spectrum, factor identification and Table E.2 matching for Audit X23F.

Builds named fields from this audit's own engine (engine.py) and this audit's
own transcription of Table E.2 (table_e2_x23f.tsv). Every printed U(1) column
must be reproduced exactly by one root-orthogonal 16-vector; otherwise the
build raises. Field names follow the source's (c) labels: x1..x5, xb1..xb5,
y1..y6, z1..z6, phi*, phib*, n*, nb*, q1..q3, ub*, db*, l*, eb*, h*, hb*,
delta*, deltab*.
"""
from fractions import Fraction as F
from functools import lru_cache
import os
import engine as E
import exact as X

HERE = os.path.dirname(os.path.abspath(__file__))
SECNAME = {(0, 0): "U", (1, 0): "T10", (0, 1): "T01", (1, 1): "T11"}
YVEC = E.vec([0, 0, 0, F(1, 2), F(1, 2), F(-1, 3), F(-1, 3), F(-1, 3)], [0] * 8)


def read_table():
    rows = []
    with open(os.path.join(HERE, "table_e2_x23f.tsv"), encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#") or line.startswith("row\t") or not line.strip():
                continue
            c = line.rstrip("\n").split("\t")
            rows.append({
                "row": int(c[0]), "sector": c[1], "fp": c[2], "rep": tuple(c[3].split(",")),
                "q": [F(x) for x in c[4:14]], "g": c[14].split(","), "names": c[15].split(","),
            })
    return rows


QCOLS = ["q_anom", "q_Y", "q_X", "q1", "q2", "q3", "q4", "q5", "q6", "q_Z4R"]


def fp_string(sec, n):
    if sec == (0, 0):
        return "******"
    s = ""
    for a in range(6):
        if n[a] is None:
            s += "*"
        elif a == 0 and sec in ((0, 1), (1, 1)):
            s += "n"
        else:
            s += str(n[a])
    return s


@lru_cache(maxsize=1)
def build():
    roots = E.gauge_roots()
    facs = E.root_factors(roots)
    # classify factors
    info = []
    for f in facs:
        first = any(any(r[i] != 0 for i in range(8)) for r in f)
        info.append({"roots": f, "e8": 1 if first else 2, "size": len(f)})
    su3c = [f for f in info if f["e8"] == 1 and f["size"] == 6][0]["roots"]
    su2l = [f for f in info if f["e8"] == 1 and f["size"] == 2][0]["roots"]
    su3h = [f for f in info if f["e8"] == 2 and f["size"] == 6][0]["roots"]
    su2s = [f["roots"] for f in info if f["e8"] == 2 and f["size"] == 2]
    assert len(su2s) == 2
    allroots = list(roots)
    states = E.all_states()
    irr = E.irreps(states, roots)
    # abelian parts
    for i in irr:
        pab, _ = E.project_out([i["weights"][0]], allroots)
        i["pab"] = pab[0]
        for w in i["weights"][1:]:
            assert E.project_out([w], allroots)[0][0] == i["pab"]

    def dimin(i, fr):
        pr, _ = E.project_out(i["weights"], [r for r in allroots if r not in fr])
        return len(set(pr))
    # trace direction T (sum over all chiral weights)
    T = E.ZERO16
    for s in states:
        T = E.add(T, s["psh"])
    table = read_table()
    # try both assignments of the hidden SU(2)s to slots 4 and 5, and both global signs
    best = None
    for order in ((0, 1), (1, 0)):
        s4, s5 = su2s[order[0]], su2s[order[1]]
        for sgn in (1, -1):
            res = try_match(irr, table, su3c, su2l, su3h, s4, s5, sgn, T, dimin)
            if res is not None:
                assert best is None, "ambiguous match"
                best = (order, sgn, res)
    assert best is not None, "no consistent match to Table E.2"
    order, sgn, (fields, gens) = best
    data = {
        "roots": allroots, "su3c": su3c, "su2l": su2l, "su3h": su3h,
        "su2_slot4": su2s[order[0]], "su2_slot5": su2s[order[1]],
        "sign": sgn, "T": T, "fields": fields, "generators": gens,
        "n_states": len(states), "n_irreps": len(irr),
    }
    return data


def rep_of(i, su3c, su2l, su3h, s4, s5, dimin, ref3c, ref3h):
    dims = []
    for fr, ref in ((su3c, ref3c), (su2l, None), (su3h, ref3h), (s4, None), (s5, None)):
        d = dimin(i, fr)
        dims.append(d)
    return tuple(dims)


def su3_triality_sign(i, fr, allroots, refset):
    """+1 if the SU(3) weight set equals refset, -1 if it equals -refset, 0 for singlet."""
    pr, _ = E.project_out(i["weights"], [r for r in allroots if r not in fr])
    # projection onto the SU(3) root span = w - (component orthogonal to SU(3))
    ws = set()
    for w, wperp in zip(i["weights"], pr):
        ws.add(E.sub(w, wperp))
    if len(ws) == 1:
        return 0, ws
    neg = set(tuple(-x for x in w) for w in refset) if refset else None
    if refset is None:
        return None, ws
    if ws == refset:
        return 1, ws
    if ws == neg:
        return -1, ws
    return None, ws


def try_match(irr, table, su3c, su2l, su3h, s4, s5, sgn, T, dimin):
    allroots = su3c + su2l + su3h + s4 + s5
    # generators for q_anom (trace direction), q_Y, q_X, normalised later
    tX, _ = E.project_out([E.T_X_SOURCE], allroots)
    tX = tX[0]
    tY = YVEC  # already root-orthogonal (checked below)
    for r in allroots:
        if E.dot(tY, r) != 0:
            return None
    # anomalous direction = trace of all chiral weights (root-orthogonal); the
    # source's W3 differs from it by lattice vectors (Eq. 3.9), checked in reproduce
    for r in allroots:
        assert E.dot(T, r) == 0
    tA = T
    cand = {}
    for idx, i in enumerate(irr):
        dims = (dimin(i, su3c), dimin(i, su2l), dimin(i, su3h), dimin(i, s4), dimin(i, s5))
        key = (SECNAME[i["sector"]], fp_string(i["sector"], i["n"]))
        cand.setdefault(key, []).append((idx, dims))
    # normalise anomalous generator via phi1 (row 1): printed q_anom = 4
    # match rows by (sector, fp, dims, sgn*q_Y, sgn*q_X); then fit q_anom scale
    assign = {}
    for row in table:
        sec = row["sector"] if row["sector"] != "U1" and row["sector"] != "U2" and row["sector"] != "U3" else "U"
        key = (sec, row["fp"])
        if sec == "U":
            # untwisted rows: restrict by plane via R2
            pass
        rdims = tuple(int(x.rstrip("b")) for x in row["rep"])
        hits = []
        for (k, lst) in cand.items():
            if k[0] != sec:
                continue
            if sec != "U" and k[1].replace("0", "x").replace("1", "x") != row["fp"].replace("0", "x").replace("1", "x"):
                pass
            if sec != "U":
                # compare fp with 'n' wildcard for the D4 label
                kfp, rfp = k[1], row["fp"]
                ok = all(a == b or b == "n" and a in "n01" or (a == "n" and b == "n") for a, b in zip(kfp, rfp))
                if not ok:
                    continue
            for idx, dims in lst:
                i = irr[idx]
                if sec == "U" and "U%d" % (i["R2"].index(2) + 1) != row["sector"]:
                    continue
                if dims != rdims:
                    continue
                if sgn * E.dot(i["pab"], tY) != row["q"][1]:
                    continue
                if sgn * E.dot(i["pab"], tX) != row["q"][2]:
                    continue
                hits.append(idx)
        need = 2 if row["fp"].startswith("n") else 1
        if len(hits) > need:
            # break ties with the anomalous charge (source Eq. 3.9: t_anom = W3 + lattice),
            # normalised so that printed q_anom(phi1) = 4 (scale fixed below and re-checked)
            hits = [j for j in hits if 4 * sgn * E.dot(irr[j]["pab"], tA) / anom_unit(irr, sgn, tA, tX) == row["q"][0]]
        if len(hits) != need:
            return None
        assign[row["row"]] = sorted(hits, key=lambda j: (irr[j]["n"][0] or 0))
    used = [j for v in assign.values() for j in v]
    if len(used) != len(set(used)) or len(used) != len(irr):
        return None
    # solve every printed U(1) column by a root-orthogonal 16-vector
    gens = {}
    for col in range(10):
        if QCOLS[col] == "q_Z4R":
            continue
        A, b = [], []
        for row in table:
            for j in assign[row["row"]]:
                A.append([sgn * x for x in irr[j]["pab"]])
                b.append(row["q"][col])
        for r in allroots:
            A.append(list(r))
            b.append(F(0))
        t = exact_solve(A, b)
        if t is None:
            return None
        gens[QCOLS[col]] = t
    fields = {}
    for row in table:
        for pos, j in enumerate(assign[row["row"]]):
            i = irr[j]
            name = row["names"][pos]
            fields[name] = {
                "name": name, "row": row["row"], "sector": i["sector"], "n": i["n"],
                "R2": i["R2"], "osc": i["osc"], "weights": i["weights"], "pab": i["pab"],
                "rep": row["rep"], "printed": dict(zip(QCOLS, row["q"])),
            }
    return fields, gens


def anom_unit(irr, sgn, tA, tX):
    """sgn * pab.tA of phi1, identified as the unique untwisted U1 singlet with printed q_X = -4."""
    c = [i for i in irr if i["sector"] == (0, 0) and i["R2"] == (2, 0, 0) and len(i["weights"]) == 1
         and sgn * E.dot(i["pab"], tX) == -4]
    assert len(c) == 1
    return sgn * E.dot(c[0]["pab"], tA)


def exact_solve(A, b):
    """Exact rational solution of the overdetermined A t = b, or None."""
    n = len(A[0])
    M = [[F(x) for x in A[i]] + [F(b[i])] for i in range(len(A))]
    piv = []
    r = 0
    m = len(M)
    for c in range(n):
        p = next((i for i in range(r, m) if M[i][c] != 0), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        inv = 1 / M[r][c]
        M[r] = [x * inv for x in M[r]]
        for i in range(m):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [x - f * y for x, y in zip(M[i], M[r])]
        piv.append(c)
        r += 1
    for i in range(r, m):
        if M[i][n] != 0:
            return None
    t = [F(0)] * n
    for i, c in enumerate(piv):
        t[c] = M[i][n]
    return tuple(t)


def geo(field):
    """Discrete character 9-vector: (R1,R2,R3 doubled mod 4; k, l; n1, n3, n5, n2+n4+n6 mod 2)."""
    k, l = field["sector"]
    n = [0 if x is None else x for x in field["n"]]
    R = [r % 4 for r in field["R2"]]
    return (R[0], R[1], R[2], k % 2, l % 2, n[0] % 2, n[2] % 2, n[4] % 2, (n[1] + n[3] + n[5]) % 2)


MODULI = (4, 4, 4, 2, 2, 2, 2, 2, 2)


def geo_phase(e, g):
    """Phase in turns of discrete element e (9 exponents) on character g."""
    return sum((F(ei * gi, m) for ei, gi, m in zip(e, g, MODULI)), F(0))


MATTER = ["q1", "q2", "q3", "ub1", "ub2", "ub3", "db1", "db2", "db3", "l1", "l2", "l3", "eb1", "eb2", "eb3"]
LIGHT_HIGGS = ["hb1", "h1"]
