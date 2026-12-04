"""Auditor's exhaustive assignment scan over the seven tree-equality faces.

For every assignment the scan computes the full set of remnant orders N for which it passes
(N = 0 is the unbroken continuous U(1)'; N >= 1 is a Z_N remnant, i.e. operators with
q' in N Z are allowed). Mechanism (ii) (Higgsing) realizes N only as a gcd of VEV'd singlet
charges; mechanism (iii) (Stueckelberg) realizes any N >= 1 at charge level.

Two readings of the Higgs requirement are scanned:
  * "D08": H_u and H_d may be conjugate states of one locus (Track 21B's gate rule);
  * "brief": criterion 5 of the frozen brief, H_u and H_d on two distinct loci.
"""
from collections import Counter
from fractions import Fraction as Fr
from itertools import combinations, combinations_with_replacement, permutations
from math import gcd

from charges import equality_faces, table

SM_Y = {"Q": Fr(1, 6), "u": Fr(-2, 3), "d": Fr(1, 3), "L": Fr(-1, 2), "e": Fr(1),
        "Hu": Fr(1, 2), "Hd": Fr(-1, 2), "VEV": Fr(0)}
KIND = {"Q": "Q", "u": "T", "d": "T", "L": "D", "e": "S", "Hu": "D", "Hd": "D", "VEV": "S"}
# Orientation: u^c and d^c are antitriplets, i.e. conjugates of the colour-top 3 states.
ORIENT = {"Q": (1,), "u": (-1,), "d": (-1,), "L": (1, -1), "e": (1, -1),
          "Hu": (1, -1), "Hd": (1, -1), "VEV": (1, -1)}

# C04 canonical point: loci empty because a residual coefficient is a nonzero constant
# (charges.face('IA',(1,0)) forces b0,b2,c1,c2,d0,d2 to trivial classes), and the two loci
# that split (verified in splitting.py: T5 is a binary quadratic form, D3 a rank-2 ternary form).
C04_EMPTY = {"D1", "T1", "T2", "S1", "S3", "S4", "S5"}
C04_SPLIT = {"D3": ("D3r1", "D3r2"), "T5": ("T5r1", "T5r2")}


def states(model, y):
    tab = table(model, y)
    canonical = model == "IA" and y == (Fr(1), Fr(0))
    out = []
    for name, row in tab.items():
        if canonical and name in C04_EMPTY:
            continue
        names = C04_SPLIT.get(name, (name,)) if canonical else (name,)
        for n in names:
            out.append((n, row["kind"], row["Y"], row["qp_raw"]))
    return out


def pools(model, y):
    st = states(model, y)
    out = {}
    for sp, k in KIND.items():
        out[sp] = [(n + ("" if s == 1 else "*"), n, s * qp) for n, kind, Y, qp in st
                   if kind == k for s in ORIENT[sp] if s * Y == SM_Y[sp]]
    return out


def operators(a):
    q = [x[2] for x in a["Q"]]
    u = [x[2] for x in a["u"]]
    d = [x[2] for x in a["d"]]
    L = [x[2] for x in a["L"]]
    e = [x[2] for x in a["e"]]
    hu, hd = a["Hu"][2], a["Hd"][2]
    return {
        "up": [[q[i] + u[j] + hu for j in range(3)] for i in range(3)],
        "down": [[q[i] + d[j] + hd for j in range(3)] for i in range(3)],
        "lepton": [[L[i] + e[j] + hd for j in range(3)] for i in range(3)],
        "mu": [hu + hd],
        "LQD": [L[i] + q[j] + d[k] for i in range(3) for j in range(3) for k in range(3)],
        "LLE": [L[i] + L[j] + e[k] for i, j in combinations(range(3), 2) for k in range(3)],
        "UDD": [u[i] + d[j] + d[k] for i in range(3) for j, k in combinations(range(3), 2)],
        "LHu": [L[i] + hu for i in range(3)],
        "QQQL": [q[i] + q[j] + q[k] + L[l] for i, j, k in combinations_with_replacement(range(3), 3)
                 if len({i, j, k}) > 1 for l in range(3)],
        "uude": [u[i] + u[j] + d[k] + e[l] for i, j in combinations(range(3), 2)
                 for k in range(3) for l in range(3)],
    }


def ok(c, N):
    return c == 0 if N == 0 else c % N == 0


def rank3(mat, N):
    return any(all(ok(mat[i][p[i]], N) for i in range(3)) for p in permutations(range(3)))


def passes(ops, N, dim5=False):
    if not ok(ops["mu"][0], N):
        return False
    if not all(rank3(ops[t], N) for t in ("up", "down", "lepton")):
        return False
    forb = ("LQD", "LLE", "UDD", "LHu") + (("QQQL", "uude") if dim5 else ())
    return all(not ok(c, N) for t in forb for c in ops[t])


def passing_orders(ops, dim5=False):
    """All N in {0} U {1..M+1} that pass, M = max |charge|; every N > M behaves like N = M+1."""
    fo = flat(ops)
    assert all(c.denominator == 1 for v in fo.values() for c in v)
    M = int(max(abs(c) for v in fo.values() for c in v))
    return [N for N in [0] + list(range(1, M + 2)) if passes(ops, N, dim5)], M


def flat(ops):
    return {k: ([c for row in v for c in row] if isinstance(v[0], list) else list(v)) for k, v in ops.items()}


def vev_gcds(pool):
    charges = [abs(int(x[2])) for x in pool]
    out = set()
    for r in range(1, len(charges) + 1):
        for sub in combinations(charges, r):
            g = 0
            for c in sub:
                g = gcd(g, c)
            out.add(g)
    return out


def scan(dim5=False):
    faces = [f for f in equality_faces() if f["has_equality"]]
    total = 0
    rows = []
    per_face = []
    stueck_cases = 0
    for f in faces:
        model, y = f["model"], f["Y"]
        p = pools(model, y)
        fam = {sp: list(combinations_with_replacement(p[sp], 3)) for sp in ("Q", "u", "d", "L", "e")}
        n = 0
        assigns = []
        for Q in fam["Q"]:
            for u in fam["u"]:
                for d in fam["d"]:
                    for L in fam["L"]:
                        for e in fam["e"]:
                            for hu in p["Hu"]:
                                for hd in p["Hd"]:
                                    a = {"Q": Q, "u": u, "d": d, "L": L, "e": e, "Hu": hu, "Hd": hd}
                                    assigns.append(a)
        n = len(assigns)
        total += n
        # Operator units: divide raw sixths-lattice charges by G, the gcd of every SM-invariant
        # charge realized on this face (all operator charges and every Y-neutral singlet).
        G = 0
        for a in assigns:
            for v in flat(operators(a)).values():
                for c in v:
                    G = gcd(G, abs(int(c)))
        for x in p["VEV"]:
            G = gcd(G, abs(int(x[2])))
        G = G or 1
        p = {k: [(x[0], x[1], x[2] / G) for x in v] for k, v in p.items()}
        assigns = [{k: (tuple((x[0], x[1], x[2] / G) for x in v) if k in ("Q", "u", "d", "L", "e")
                        else (v[0], v[1], v[2] / G)) for k, v in a.items()} for a in assigns]
        gcds = vev_gcds(p["VEV"])
        Mface = 0
        face_surv = []
        for a in assigns:
            ops = operators(a)
            fo = flat(ops)
            M = int(max(abs(c) for v in fo.values() for c in v))
            Mface = max(Mface, M)
            orders, _ = passing_orders(ops, dim5)
            if not orders:
                continue
            distinct = a["Hu"][1] != a["Hd"][1]
            face_surv.append({"model": model, "Y": y, "assignment": {k: (v if isinstance(v, tuple) and isinstance(v[0], str) else v) for k, v in a.items()},
                              "orders": orders, "M": M, "distinct_Higgs_loci": distinct,
                              "higgs_orders": sorted(N for N in orders if N >= 2 and N in gcds),
                              "ops": fo})
        # 21B bookkeeping of Stueckelberg cases (orders 1..M_face plus 'all larger', per VEV subset).
        vev = p["VEV"]
        sub_cases = 0
        for r in range(len(vev) + 1):
            for sub in combinations(vev, r):
                g = 0
                for x in sub:
                    g = gcd(g, abs(int(x[2])))
                sub_cases += (Mface + 1) if g == 0 else sum(1 for k in range(1, g + 1) if g % k == 0)
        stueck_cases += n * sub_cases
        per_face.append({"model": model, "Y": y, "assignments": n, "pools": {k: [x[0] for x in v] for k, v in p.items()},
                         "survivor_assignments": len(face_surv), "VEV_gcds": sorted(gcds), "max_abs": Mface,
                         "operator_unit_G": G})
        rows.extend(face_surv)
    return {"assignments": total, "faces": per_face, "survivors": rows, "stueckelberg_cases": stueck_cases}


if __name__ == "__main__":
    r = scan()
    print("assignments", r["assignments"], "Stueckelberg cases", r["stueckelberg_cases"])
    for f in r["faces"]:
        print(f["model"], tuple(str(x) for x in f["Y"]), f["assignments"], "surv", f["survivor_assignments"],
              "VEVgcd", f["VEV_gcds"], "M", f["max_abs"], "G", f["operator_unit_G"])
    for s in r["survivors"]:
        a = s["assignment"]
        print(s["model"], tuple(str(x) for x in s["Y"]), {k: [x[0] for x in v] if k in ("Q", "u", "d", "L", "e") else v[0]
                                                         for k, v in a.items()}, "orders", s["orders"],
              "distinct", s["distinct_Higgs_loci"], "higgs", s["higgs_orders"])
        print("   ops", {k: sorted(set(int(c) for c in v)) for k, v in s["ops"].items()})
    r5 = scan(dim5=True)
    print("with dim-5 forbidden:", [(s["model"], s["orders"]) for s in r5["survivors"]])
