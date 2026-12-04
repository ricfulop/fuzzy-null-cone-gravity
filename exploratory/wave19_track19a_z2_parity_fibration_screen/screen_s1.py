"""Wave 19 Track 19A, screen S1: exact tree-level unification LP for every SU(2) x SU(3)
top combination over the F2 fiber, plus the SM hypercharge identification (own code).

Couplings (normalisation of 1807.01320 and X18A): with Y = lambda * sigma,
  alpha_Y^-1 = lambda^2 b.J^2,  alpha_1^-1 = (3/5) alpha_Y^-1,  alpha_{2,3}^-1 = W_{2,3}.J^2 / 2.
At alpha_2 = alpha_3 put v(W2) = v(W3) = 1 (v = D.J^2); b = 2 Kbar - c2 W2 - c3 W3 gives
  ratio := alpha_1^-1 / alpha_2^-1 = (6/5) lambda^2 (2 vK - c2 - c3),
so the minimum ratio is reached at the minimum vK over the polytope
  {v(d_m) >= 0 for all nine coefficients} in (vK, v7, v9)   (necessary for effectivity).
The polytope is pointed and its projection on vK is [vK_min, oo) (direction (1,1,1) raises
every v(d_m) by 1), so ratio 1 is reachable iff vK* = (5/(6 lambda^2) + c2 + c3)/2 >= vK_min.
"""
from fractions import Fraction as Fr
from itertools import combinations

import f2_engine
import matter
import tops

FUND3 = {(1, 0), (-1, 1), (0, -1)}
ANTI3 = {(-1, 0), (1, -1), (0, 1)}


def det3(A):
    return (A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1])
            - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0])
            + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0]))


def solve3(A, rhs):
    d = det3(A)
    if d == 0:
        return None
    out = []
    for k in range(3):
        M = [[(rhs[i] if j == k else A[i][j]) for j in range(3)] for i in range(3)]
        out.append(Fr(det3(M), d))
    return out


def constraints(classes, drop=()):
    """classes: {label: (cK, c7, c9, cW2, cW3)} -> rows (label, cK, c7, c9, const) at v(W)=1."""
    return [(lab, Fr(c[0]), Fr(c[1]), Fr(c[2]), Fr(c[3]) + Fr(c[4]))
            for lab, c in sorted(classes.items()) if lab not in drop]


def lp_min_vK(rows, extra=()):
    """Exact vertex enumeration: min vK subject to cK vK + c7 v7 + c9 v9 + const >= 0."""
    rows = list(rows) + list(extra)
    best = None
    for sub in combinations(rows, 3):
        A = [[r[1], r[2], r[3]] for r in sub]
        sol = solve3(A, [-r[4] for r in sub])
        if sol is None:
            continue
        if all(r[1] * sol[0] + r[2] * sol[1] + r[3] * sol[2] + r[4] >= 0 for r in rows):
            if best is None or sol[0] < best[0]:
                best = (sol[0], tuple(sol), tuple(sorted(str(r[0]) for r in rows
                                                       if r[1] * sol[0] + r[2] * sol[1] + r[3] * sol[2] + r[4] == 0)))
    return best


def pair_bound(Q2, Q3):
    """vK >= max_m (w2(m) + w3(m))/2 from v(d_m) + v(d_-m) = 2 vK - w(m)."""
    best = None
    for m in tops.MS:
        if m == (0, 0):
            continue
        w = tops.width(Q2, m) + tops.width(Q3, m)
        if best is None or Fr(w, 2) > best[0]:
            best = (Fr(w, 2), m)
    return best


def ratio(vK, lam, c2, c3):
    return Fr(6, 5) * lam * lam * (2 * vK - c2 - c3)


def vK_star(lam, c2, c3):
    return (Fr(5, 6) / (lam * lam) + c2 + c3) / 2


def sin2_from_ratio(r):
    """sin^2 theta_W = alpha_2^-1 / (alpha_2^-1 + alpha_Y^-1), alpha_Y^-1 = (5/3) alpha_1^-1."""
    return 1 / (1 + Fr(5, 3) * r)


def sm_lambda(reps2, reps3):
    """Hypercharge normalisations Y = lam sigma admitting the MSSM gauge quantum numbers:
    3-rep charges must contain {2/3, -1/3}/lam (u^c-bar, d^c-bar) and a doublet charge
    must be +-1/2/lam (L, H).  Returns the sorted list of admissible lam."""
    t3 = set()
    for q, w in reps3:
        if tuple(w) in FUND3:
            t3.add(q)
        elif tuple(w) in ANTI3:
            t3.add(-q)
    d2 = {q for q, w in reps2}
    out = set()
    for a in t3:
        if a == 0:
            continue
        for target in (Fr(2, 3), Fr(-1, 3)):
            lam = target / a
            if {Fr(2, 3), Fr(-1, 3)} <= {lam * x for x in t3} and \
                    any(abs(lam * x) == Fr(1, 2) for x in d2):
                out.add(lam)
    return sorted(out), sorted(t3), sorted(d2)


def analyze_combo(Q2, Q3):
    eng = f2_engine.analyze(Q2, Q3)
    b = eng["b"]
    assert b[0] == 2 and b[1] == 0 and b[2] == 0, b
    c2, c3 = -Fr(b[3]), -Fr(b[4])
    classes = {tops.LABEL[m]: tops.d_class(m, Q2, Q3) for m in tops.MS}
    rows = constraints(classes)
    vmin, vert, tight = lp_min_vK(rows)
    pb, pm = pair_bound(Q2, Q3)
    _, reps2 = matter.charge_spectrum(Q2, "e", eng["l"])
    _, reps3 = matter.charge_spectrum(Q3, "f", eng["l"])
    lams, t3, d2 = sm_lambda(reps2, reps3)
    out = {"Q2": Q2, "Q3": Q3, "class": tops.geometric_class(Q2, Q3),
           "crepant": f2_engine.crepancy_ok(Q2, Q3),
           "l": {k: v for k, v in eng["l"].items()}, "b": b, "c2": c2, "c3": c3,
           "classes": classes, "vK_min": vmin, "vertex": vert, "tight": tight,
           "pair_bound": pb, "pair_m": pm, "pair_bound_sharp": pb == vmin,
           "triplet_charges_3rep": t3, "doublet_charges": d2, "sm_lambdas": lams,
           "doublet_reps": reps2, "triplet_reps": reps3}
    if lams:
        lam = lams[-1]
        out["lambda"] = lam
        out["ratio_min"] = ratio(vmin, lam, c2, c3)
        out["vK_star"] = vK_star(lam, c2, c3)
        out["unification_feasible"] = out["vK_star"] >= vmin
        out["qsm_formal_ratio"] = ratio(Fr(1), lam, c2, c3)
        out["qsm_formal_sin2"] = sin2_from_ratio(out["qsm_formal_ratio"])
    else:
        out["lambda"] = None
        for lam, tag in ((Fr(1), "lam1"), (Fr(1, 2), "lam1_2")):
            out["formal_ratio_min_" + tag] = ratio(vmin, lam, c2, c3)
            out["formal_vK_star_" + tag] = vK_star(lam, c2, c3)
    return out


def y31_slice():
    """S7 = S9 = Kbar: v7 = v9 = vK (X18A slice)."""
    classes = {tops.LABEL[m]: tops.d_class(m, tops.Y31["Q2"], tops.Y31["Q3"]) for m in tops.MS}
    rows = constraints(classes)
    extra = [("slice7+", Fr(-1), Fr(1), Fr(0), Fr(0)), ("slice7-", Fr(1), Fr(-1), Fr(0), Fr(0)),
             ("slice9+", Fr(-1), Fr(0), Fr(1), Fr(0)), ("slice9-", Fr(1), Fr(0), Fr(-1), Fr(0))]
    vmin, vert, tight = lp_min_vK(rows, extra)
    return {"vK_min": vmin, "vertex": vert, "ratio_min": ratio(vmin, Fr(1), Fr(1, 2), Fr(2, 3))}


def escapes():
    """Formal LP with one coefficient switched off (d_m == 0 changes the fiber)."""
    classes = {tops.LABEL[m]: tops.d_class(m, tops.Y31["Q2"], tops.Y31["Q3"]) for m in tops.MS}
    out = {}
    for lab in (3, 8):
        vmin, vert, tight = lp_min_vK(constraints(classes, drop=(lab,)))
        out[f"d{lab}_off"] = {"vK_min": vmin, "vertex": vert,
                              "formal_ratio_min_same_b": ratio(vmin, Fr(1), Fr(1, 2), Fr(2, 3))}
    return out


def run():
    combos = [analyze_combo(q2, q3) for q2, q3 in tops.all_combinations()]
    paper = {name: analyze_combo(ref["Q2"], ref["Q3"]) for name, ref in (("Y31", tops.Y31), ("Y32", tops.Y32))}
    return {"combos": combos, "paper": paper, "y31_slice": y31_slice(), "escapes": escapes()}


if __name__ == "__main__":
    r = run()
    for c in r["combos"] + list(r["paper"].values()):
        print(c["class"], c["Q2"], c["Q3"], "vKmin", c["vK_min"], "pair", c["pair_bound"], c["pair_m"],
              "sharp", c["pair_bound_sharp"], "lam", c["lambda"], "T3", [str(x) for x in c["triplet_charges_3rep"]],
              "D", [str(x) for x in c["doublet_charges"]],
              "ratio_min", str(c.get("ratio_min", "")), "vK*", str(c.get("vK_star", "")),
              "sin2", str(c.get("qsm_formal_sin2", "")),
              "formal1", str(c.get("formal_ratio_min_lam1", "")), "formal1/2", str(c.get("formal_ratio_min_lam1_2", "")),
              "tight", c["tight"])
    print("slice", r["y31_slice"])
    print("escapes", r["escapes"])
