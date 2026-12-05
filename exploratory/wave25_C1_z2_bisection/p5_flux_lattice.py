"""Wave 25 lane C1, P5 part 3a: vertical H^{2,2} and the transversal gauge-invariant flux space.

Generators: the 78 products D_a D_b of the 12 divisors {H, S, G (pullbacks), u, v, w, s, e0..e4}
on Y4. Quadruple intersections int_Y4 D_a D_b D_c D_d = int_B pi_*(fibre part . Z P) . (base part),
with pi_* by the exact localization of p5_euler.py (tau^0 part, monomial interpolation, held-out
checks). Constraints on G4 (1408.6831 eq. (2.34) for the bisection U = {u = 0}, plus gauge
invariance): G4.Da.Db = 0, G4.U.Da = 0, G4.E_i.Da = 0 for Da, Db in {H, S, G}, i = 1..4.
Output: rank of the Gram matrix (dim H^{2,2}_vert), the rank of the constrained flux space modulo
null directions, and the matrix of Theta_{ab} = G4.D_a.D_b (D in {E1..E4, U}) on that space.
"""
import itertools
import json
import random
from fractions import Fraction as Fr

import p5_euler as e
import p5_fourfold as m

FIB = ["u", "v", "w", "s", "e0", "e1", "e2", "e3", "e4"]
BASE = ["H", "S", "G"]
DIV = BASE + FIB
NPTS = 24


def fibre_monos(k):
    return list(itertools.combinations_with_replacement(FIB, k))


def push_all(h, s, g, tau, prods):
    out = {p: Fr(0) for p in prods}
    for c in e.CONES:
        R = e.restrict_num(c, h, s, g, tau)
        Z, P = e.ZP(R, h, s, g, tau)
        w = Z * P / (R[c[0]] * R[c[1]] * R[c[2]])
        for p in prods:
            v = w
            for r in p:
                v *= R[r]
            out[p] += v
    return out


def tau0_all(h, s, g, prods):
    taus = [Fr(j + 1, 7) for j in range(4)]
    vals = [push_all(h, s, g, t, prods) for t in taus]
    wts = []
    for i, ti in enumerate(taus):
        w = Fr(1)
        for j, tj in enumerate(taus):
            if j != i:
                w *= (0 - tj) / (ti - tj)
        wts.append(w)
    return {p: sum(wts[i] * vals[i][p] for i in range(4)) for p in prods}


def fibre_polys():
    prods = [p for k in range(1, 5) for p in fibre_monos(k)]
    rng = random.Random(2512)
    pts, vals = [], []
    while len(pts) < NPTS:  # resample points that hit a pole of an individual cone term
        pt = tuple(Fr(rng.randint(-97, 97), rng.randint(1, 13)) for _ in range(3))
        try:
            vals.append(tau0_all(*pt, prods))
            pts.append(pt)
        except ZeroDivisionError:
            continue
    polys = {}
    for p in prods:
        d = len(p) - 1
        mons = e.monomials(d)
        A = [[pt[0] ** a * pt[1] ** b * pt[2] ** c for (a, b, c) in mons] for pt in pts[:len(mons)]]
        coef = e.solve(A, [vals[i][p] for i in range(len(mons))])
        for i in range(len(mons), NPTS):
            pt = pts[i]
            pred = sum(cf * pt[0] ** a * pt[1] ** b * pt[2] ** c for cf, (a, b, c) in zip(coef, mons))
            assert pred == vals[i][p], ("held-out interpolation failed", p)
        polys[tuple(sorted(p))] = dict(zip(mons, coef))
    return polys


def triple(mn):
    key = tuple(sorted(["H"] * mn[0] + ["S"] * mn[1] + ["G"] * mn[2]))
    return m.TRIPLE.get(key, 0)


def make_I(polys):
    cache = {}

    def I(divs):
        key = tuple(sorted(divs))
        if key in cache:
            return cache[key]
        fib = tuple(sorted(d for d in divs if d in FIB))
        bmn = (sum(d == "H" for d in divs), sum(d == "S" for d in divs), sum(d == "G" for d in divs))
        if not fib:
            val = Fr(0)
        else:
            val = sum(cf * triple(tuple(x + y for x, y in zip(mn, bmn))) for mn, cf in polys[fib].items())
        cache[key] = val
        return val
    return I


def rref(rows, ncol):
    M = [r[:] for r in rows]
    piv = []
    r0 = 0
    for c in range(ncol):
        pr = next((i for i in range(r0, len(M)) if M[i][c] != 0), None)
        if pr is None:
            continue
        M[r0], M[pr] = M[pr], M[r0]
        f = M[r0][c]
        M[r0] = [x / f for x in M[r0]]
        for i in range(len(M)):
            if i != r0 and M[i][c] != 0:
                g = M[i][c]
                M[i] = [x - g * y for x, y in zip(M[i], M[r0])]
        piv.append(c)
        r0 += 1
        if r0 == len(M):
            break
    return M[:r0], piv


def kernel(rows, ncol):
    R, piv = rref(rows, ncol)
    free = [c for c in range(ncol) if c not in piv]
    basis = []
    for f in free:
        v = [Fr(0)] * ncol
        v[f] = Fr(1)
        for i, pc in enumerate(piv):
            v[pc] = -R[i][f]
        basis.append(v)
    return basis


def rank(rows, ncol):
    return len(rref(rows, ncol)[1]) if rows else 0


def run():
    polys = fibre_polys()
    I = make_I(polys)
    res = {}
    # divisor-level checks
    res["Ds_restricts_to_zero"] = all(I(["s"] + list(q)) == 0
                                      for q in itertools.combinations_with_replacement(DIV, 3))
    res["Dinf_absent"] = True  # inf never shares a cone with e_i: D_inf|Y4 = 0 (SR)
    sum_e_minus_S = all(sum(I([f"e{i}"] + list(q)) for i in range(5)) == I(["S"] + list(q))
                        for q in itertools.combinations_with_replacement(DIV, 3))
    res["sum_E_equals_S"] = sum_e_minus_S
    # divisor rank: pairing matrix of divisors with all triple products
    trip = list(itertools.combinations_with_replacement(DIV, 3))
    dmat = [[I([d] + list(q)) for q in trip] for d in DIV]
    res["h11_vertical_rank"] = rank(dmat, len(trip))
    # 2-form products
    prods = list(itertools.combinations_with_replacement(DIV, 2))
    gram = [[I(list(p) + list(q)) for q in prods] for p in prods]
    res["n_products"] = len(prods)
    res["h22_vert_rank"] = rank(gram, len(prods))
    # constraints
    cons = []
    labels = []
    for a, b in itertools.combinations_with_replacement(BASE, 2):
        cons.append([I(list(p) + [a, b]) for p in prods]); labels.append(f"G.{a}.{b}")
    for a in BASE:
        cons.append([I(list(p) + ["u", a]) for p in prods]); labels.append(f"G.U.{a}")
    for i in range(1, 5):
        for a in BASE:
            cons.append([I(list(p) + [f"e{i}", a]) for p in prods]); labels.append(f"G.E{i}.{a}")
    res["n_constraints"] = len(cons)
    res["constraint_rank_on_products"] = rank(cons, len(prods))
    K = kernel(cons, len(prods))
    n = len(prods)
    gK = [[sum(gram[p][q] * K[j][q] for q in range(n) if K[j][q] != 0) for j in range(len(K))]
          for p in range(n)]
    gk = [[sum(K[i][p] * gK[p][j] for p in range(n) if K[i][p] != 0) for j in range(len(K))]
          for i in range(len(K))]
    res["allowed_flux_rank_mod_null"] = rank(gk, len(K))
    # Theta map on allowed fluxes
    tdivs = ["e1", "e2", "e3", "e4", "u"]
    tpairs = list(itertools.combinations_with_replacement(tdivs, 2))
    theta = [[sum(K[i][p] * I(list(prods[p]) + list(tp)) for p in range(len(prods)) if K[i][p] != 0)
              for tp in tpairs] for i in range(len(K))]
    res["theta_rank_on_allowed"] = rank(theta, len(tpairs))
    res["theta_pairs"] = ["".join(tp) for tp in tpairs]
    res["polys_count"] = len(polys)
    return res, polys, prods, K, gram


if __name__ == "__main__":
    out = run()[0]
    print(json.dumps(out, indent=1, allow_nan=False))
