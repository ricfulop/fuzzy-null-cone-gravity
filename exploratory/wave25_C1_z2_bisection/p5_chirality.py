"""Wave 25 lane C1, P5 part 3b: chiral indices of the transversal vertical fluxes.

Matter surfaces as complete intersections in X5 (hypersurface coordinates of 1408.6831 eq. (4.3);
SR pairs of our fan: u v, u e1, u e2, v e0, v e3, v e4, w s, w e0, w e1, w e4, e0 e3, e1 e3, e1 e4):
  10   over T = {b1 = 0}:  e0 = 0 gives b1 u + e2 (b2 e1 + e4); S_10 = E0 . [b2 e1 + e4] . pi^*[b1]
  5_H  over C_H = {b1 c0 - b0 c1 = 0}: e2 = 0 gives w (b0 e0 e3 e4 + b1 v) + e0^2 e1 e4 (c0 e0 e3 e4
       + c1 v), which factors on C_H; S_H = E2 . [b1 v + b0 e0 e3 e4] . pi^*[C_H]
  5_M  over M = {b1^3 c4 - b1^2 b2 c3 + b1 b2^2 c2 - b2^3 c1 = 0}: e3 = 0 gives
       w (b1 u + b2 e2) + e4 Q(u, e2), Q(b2, -b1) = -M; S_M = E3 . [b1 u + b2 e2] . pi^*[M]
For 10 and 5_M the residual b1-division locus is a finite set of points, so no extra 2-dimensional
component appears. For 5_H, g = b1 v + b0 e0 e3 e4 u vanishes identically over the n_E6 = 6 points
b0 = b1 = 0, so E2 . [g] . pi^*[C_H] = S_H + 6 F with F = E2 . pi^*S . pi^*S (the e2 fibre surface
over one point; excess multiplicity 1 from the nondegenerate linear system in (b0, b1)); the SU(5)^3
anomaly chi(10) = chi(5bar_H) + chi(5bar_M) holds on every allowed flux only with this correction.
Higgs components: pi_*(G4 . E2 . [g]) restricts to S as Lambda = a h + b (E1 + E2) (image of Pic B),
so chi on C_i = C_i . Lambda - n_E6(C_i) int G4 . F, with n_E6(C1) = 1 (Y1 tuning), n_E6(C2) = 5. Integrals over X5 use
int_X5 a = int_B pi_*(a Z) by the same exact localization as p5_euler.py, restricted to the monomials
supported on each cone. Y4 integrals insert the divisor P = Kbar + sum_rho a_rho D_rho.
Weights: w_i = -C.E_i for the fibre curve of each surface; chi(R) is signed so that R is 10 or 5bar.
"""
import itertools
import json
import random
from fractions import Fraction as Fr

import p5_euler as e
import p5_fourfold as m
import p5_flux_lattice as fl

FIB = fl.FIB
BASE = fl.BASE
NPTS = 24
CONE_SETS = [set(c) for c in e.CONES]


def D(**kw):
    return {k: Fr(v) for k, v in kw.items() if v}


def add(*terms):
    out = {}
    for cf, d in terms:
        for k, v in d.items():
            out[k] = out.get(k, Fr(0)) + cf * v
    return {k: v for k, v in out.items() if v}


KBAR = D(H=4, S=-2, G=-1)
LCL = add((1, KBAR), (-1, D(H=1)))
SCL = D(S=1)
A_B1 = {r: sum(m.MONOS["b1"][i] * m.RAYS[r][i] for i in range(3)) + 1 for r in FIB}
PCL = add((1, KBAR), (1, {r: Fr(a) for r, a in A_B1.items() if a}))
E = {i: D(**{f"e{i}": 1}) for i in range(5)}
DU, DV, DW = D(u=1), D(v=1), D(w=1)


def push5_all(h, s, g, tau, prods):
    out = {p: Fr(0) for p in prods}
    for c, cs in zip(e.CONES, CONE_SETS):
        R = e.restrict_num(c, h, s, g, tau)
        Z = sum(R[f"e{i}"] for i in range(5))
        w = Z / (R[c[0]] * R[c[1]] * R[c[2]])
        for p in prods:
            if not set(p) <= cs:
                continue
            v = w
            for r in p:
                v *= R[r]
            out[p] += v
    return out


def fibre_polys5():
    prods = [p for k in range(2, 6) for p in itertools.combinations_with_replacement(FIB, k)]
    rng = random.Random(2513)
    taus = [Fr(j + 1, 7) for j in range(4)]
    wts = []
    for i, ti in enumerate(taus):
        w = Fr(1)
        for j, tj in enumerate(taus):
            if j != i:
                w *= (0 - tj) / (ti - tj)
        wts.append(w)
    pts, vals = [], []
    while len(pts) < NPTS:
        pt = tuple(Fr(rng.randint(-97, 97), rng.randint(1, 13)) for _ in range(3))
        try:
            vv = [push5_all(*pt, t, prods) for t in taus]
        except ZeroDivisionError:
            continue
        pts.append(pt)
        vals.append({p: sum(wts[i] * vv[i][p] for i in range(4)) for p in prods})
    polys = {}
    for p in prods:
        mons = e.monomials(len(p) - 2)
        A = [[pt[0] ** a * pt[1] ** b * pt[2] ** c for (a, b, c) in mons] for pt in pts[:len(mons)]]
        coef = e.solve(A, [vals[i][p] for i in range(len(mons))])
        for i in range(len(mons), NPTS):
            pt = pts[i]
            pred = sum(cf * pt[0] ** a * pt[1] ** b * pt[2] ** c for cf, (a, b, c) in zip(coef, mons))
            assert pred == vals[i][p], ("held-out interpolation failed", p)
        polys[tuple(sorted(p))] = dict(zip(mons, coef))
    return polys


def make_int5(polys):
    cache = {}

    def mono(names):
        key = tuple(sorted(names))
        if key in cache:
            return cache[key]
        fib = tuple(n for n in key if n in FIB)
        bmn = (key.count("H"), key.count("S"), key.count("G"))
        if len(fib) < 2:
            val = Fr(0)
        else:
            val = sum(cf * fl.triple(tuple(x + y for x, y in zip(mn, bmn))) for mn, cf in polys[fib].items())
        cache[key] = val
        return val

    def int5(divs):
        assert len(divs) == 5
        tot = Fr(0)
        for combo in itertools.product(*[list(d.items()) for d in divs]):
            cf = Fr(1)
            for _, v in combo:
                cf *= v
            tot += cf * mono([k for k, _ in combo])
        return tot
    return int5


SU5_5 = [(1, 0, 0, 0), (-1, 1, 0, 0), (0, -1, 1, 0), (0, 0, -1, 1), (0, 0, 0, -1)]
SU5_10 = [(0, 1, 0, 0), (1, -1, 1, 0), (-1, 0, 1, 0), (1, 0, -1, 1), (-1, 1, -1, 1),
          (1, 0, 0, -1), (0, -1, 0, 1), (-1, 1, 0, -1), (0, -1, 1, -1), (0, 0, -1, 0)]


def classify(wt):
    wt = tuple(int(x) for x in wt)
    neg = tuple(-x for x in wt)
    if wt in SU5_10:
        return "10", 1
    if neg in SU5_10:
        return "10", -1
    if neg in SU5_5:
        return "5bar", 1
    if wt in SU5_5:
        return "5bar", -1
    return "unknown", 0


def run():
    polys = fibre_polys5()
    int5 = make_int5(polys)
    res = {}
    lat_res, lpolys, prods, K, gram = fl.run()
    I4 = fl.make_I(lpolys)
    rng = random.Random(7)
    names = BASE + FIB
    ok = True
    for _ in range(40):
        q = [rng.choice(names) for _ in range(4)]
        ok &= I4(q) == int5([D(**{x: 1}) for x in q] + [PCL])
    res["X5_vs_Y4_engine_agree_40_random"] = ok
    CH = add((3, KBAR), (2, LCL), (-3, SCL))
    MM = add((5, KBAR), (-2, LCL), (-2, SCL))
    g_cls = add((1, KBAR), (1, DV))
    h_cls = add((1, KBAR), (1, DU))
    surf = {"10": [E[0], add((1, PCL), (-1, E[2])), KBAR], "10b": [E[0], E[2], KBAR],
            "5_H": [E[2], g_cls, CH], "5_M": [E[3], h_cls, MM]}
    res["class_checks"] = {k: all(int5([a, b, c, D(**{x: 1}), D(**{y: 1})])
                                  == int5([a, add((1, PCL), (-1, DW)), c, D(**{x: 1}), D(**{y: 1})])
                                  for x, y in itertools.combinations_with_replacement(names, 2))
                           for k, (a, b, c) in (("5_H", surf["5_H"]), ("5_M", surf["5_M"]))}
    curve_S = {"10": -2, "10b": -2, "5_H": -13, "5_M": -8}  # (matter curve . S)_B
    wts = {}
    for k, (a, b, c) in surf.items():
        ce = [int5([a, b, c, SCL, E[j]]) / curve_S[k] for j in range(1, 5)]
        wt = tuple(-x for x in ce)
        wts[k] = {"C_dot_E": [str(x) for x in ce], "C_dot_U": str(int5([a, b, c, SCL, DU]) / curve_S[k]),
                  "rep": classify(wt)[0], "sign": classify(wt)[1]}
    res["fibre_curves"] = wts

    def col(divs):
        return [int5([D(**{p[0]: 1}), D(**{p[1]: 1})] + divs) for p in prods]
    n = len(prods)
    c10 = col(surf["10b"])                  # carries a 10 weight
    cM = col(surf["5_M"])                    # carries a 5bar weight
    cF = col([E[2], SCL, SCL])               # E2 fibre surface over one point of S
    cHS, cHG, cHH = (col([E[2], g_cls, X]) for X in (SCL, D(G=1), D(H=1)))
    cHfull = col(surf["5_H"])
    n_E6 = 6                                 # T . beta0 on S (p4b): b0 = b1 = 0 makes g vanish identically

    def ev(cv, v):
        return sum(v[i] * cv[i] for i in range(n) if v[i])

    def pair(u, v):
        return sum(u[i] * gram[i][j] * v[j] for i in range(n) if u[i] for j in range(n) if v[j])
    # excess-intersection correction: anomaly residual on every allowed flux, for n = 0 and n = 6
    res["anomaly_residual_uncorrected_nonzero"] = any(
        ev(c10, v) + (ev(cHfull, v)) - ev(cM, v) != 0 for v in K)
    res["anomaly_holds_with_E6_excess_6"] = all(
        ev(c10, v) + (ev(cHfull, v) - n_E6 * ev(cF, v)) - ev(cM, v) == 0 for v in K)
    basis = []
    for v in K:
        trial = basis + [v]
        if fl.rank([[pair(a, b) for b in trial] for a in trial], len(trial)) == len(trial):
            basis = trial
        if len(basis) == 2:
            break
    res["allowed_flux_dim_mod_null"] = len(basis)
    table = []
    for v in basis:
        xS, xG = ev(cHS, v), ev(cHG, v)
        a, b = -xS, -xG / 2     # Lambda = a h + b (E1 + E2) on dP2 (S|_S = -h, G|_S = E1 + E2, H|_S = 0)
        f = ev(cF, v)
        row = {"10": ev(c10, v), "5barM": ev(cM, v),
               "5barH_C1": -((-b) - 1 * f),                 # C1 = E1 carries 1 E6 point
               "5barH_C2": -((13 * a + 11 * b) - 5 * f),     # C2 = 13h - 6E1 - 5E2 carries 5
               "H_pairing": ev(cHH, v)}
        row["5barH_total_check"] = row["5barH_C1"] + row["5barH_C2"] == -(ev(cHfull, v) - n_E6 * f)
        row["anomaly"] = row["10"] - row["5barH_C1"] - row["5barH_C2"] - row["5barM"]
        table.append(row)
    res["chirality_basis"] = [{k: str(x) for k, x in r.items()} for r in table]
    G2 = [[pair(a, b) for b in basis] for a in basis]
    res["gram_basis"] = [[str(x) for x in r] for r in G2]
    Mh = [[table[0]["5barH_C1"], table[1]["5barH_C1"]], [table[0]["5barH_C2"], table[1]["5barH_C2"]]]
    detH = Mh[0][0] * Mh[1][1] - Mh[0][1] * Mh[1][0]
    res["det_higgs_component_map"] = str(detH)
    res["vertical_no_go"] = detH != 0  # chi_H(C1) = chi_H(C2) = 0 forces G4 = 0 mod null, so chi(10) = 0
    A = [[table[0]["10"], table[1]["10"]],
         [table[0]["5barH_C1"] + table[0]["5barH_C2"], table[1]["5barH_C1"] + table[1]["5barH_C2"]]]
    det = A[0][0] * A[1][1] - A[0][1] * A[1][0]
    x = [3 * A[1][1] / det, -3 * A[1][0] / det]
    sol = {k: x[0] * table[0][k] + x[1] * table[1][k] for k in ("10", "5barH_C1", "5barH_C2", "5barM")}
    GG = sum(x[i] * x[j] * G2[i][j] for i in range(2) for j in range(2))
    res["unique_flux_chi10_3_total_H_0"] = {
        "coefficients": [str(t) for t in x], **{k: str(v) for k, v in sol.items()},
        "G4_squared": str(GG), "n_D3": str(Fr(549, 4) - GG / 2),
        "integral_component_chiralities": all(v.denominator == 1 for v in sol.values())}
    res["verdict"] = ("P5 vertical: pass criterion unreachable. On the 2-dimensional transversal "
                      "gauge-invariant vertical flux space the Higgs-component map (chi_H(C1), chi_H(C2)) "
                      "is invertible, so zero net chirality on both components forces G4 = 0 and chi(10) = 0.")
    return res


if __name__ == "__main__":
    print(json.dumps(run(), indent=1, allow_nan=False))
