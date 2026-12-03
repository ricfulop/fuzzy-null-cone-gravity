"""Audit X18A probe 4 (O2): explicit integral remainder lifts on Sage 410.

If x_vert lies in L + sum Z S_{j,vert} for integral algebraic surfaces S_j, then
D = l + sum n_j S_j is an integral algebraic class with D_vert = x_vert, and
G' = D - c2/2 is a quantized (2,2) flux with the same vertical part as the unique
three-family flux G (so the same aggregate chiralities, transversality, Cartan and
massless-U(1) conditions; G' - G is orthogonal to every divisor product, hence
primitive in the F-theory limit).  Its D3 tadpole is exact without knowing c2's
non-vertical part:  N_D3 = -60 - (D^2 - D.c2)/2  (from 3 c2^2 - chi = 1440),
D^2 = x_vert^2 + n^T M n,  D.c2 = x_vert.c2 + sum n_j (S_j - S_{j,vert}).c2.
All lifts with N_D3 >= 0 are enumerated exactly (Fincke-Pohst with exact checks).
Writes lift.json.
"""
import json
import math
from fractions import Fraction as Fr
from pathlib import Path

from audit_flux import T, excess, strata_screen
from core import MATTER, TARGET, Core
from linalg import hnf_basis, int_solve, nullspace, rank, solve
from ring import add, lin, mul

HERE = Path(__file__).resolve().parent


def unique_flux(c):
    m = c.m
    c.build_lattice()
    cons = []
    for a in range(9):
        for nu in c.names:
            v = c.pair_vec_Y(mul(m.D(a), lin({nu: 1})))
            cons.append([v[i] for i in c.basis_idx])
    surf = c.matter()
    rows, rhs = list(cons), [Fr(0)] * len(cons)
    for k in MATTER:
        v = c.pair_vec_Y(surf[k])
        rows.append([v[i] for i in c.basis_idx])
        rhs.append(Fr(TARGET[k]))
    G, ker = solve(rows, rhs)
    assert G is not None and not ker
    return G


def enumerate_coset(Q, lin_, const, bound):
    """All integer c with c^T Q c + lin_.c + const <= bound (Q positive definite,
    exact rationals).  Float Fincke-Pohst with a safety margin, exact final test."""
    k = len(Q)
    Qf = [[float(x) for x in r] for r in Q]
    # complete the square: centre = -Q^{-1} lin / 2
    cen, _ = solve(Q, [-x / 2 for x in lin_])
    qmin = const + sum(lin_[i] * cen[i] for i in range(k)) / 2
    radius = float(bound - qmin) + 1e-3
    if radius < 0:
        return [], qmin
    # Cholesky of Q (float)
    L = [[0.0] * k for _ in range(k)]
    for i in range(k):
        for j in range(i + 1):
            s = Qf[i][j] - sum(L[i][p] * L[j][p] for p in range(j))
            L[i][j] = math.sqrt(s) if i == j else s / L[j][j]
    # q(c) - qmin = |L^T (c - cen)|^2 ; enumerate from the last coordinate
    cenf = [float(x) for x in cen]
    out = []

    def rec(i, c, partial):
        # coordinates i+1..k-1 fixed in c; bound for coordinate i
        # y_j = sum_{p>=j} L[p][j] (c_p - cen_p)
        off = sum(L[p][i] * (c[p] - cenf[p]) for p in range(i + 1, k))
        rem = radius - partial
        if rem < 0:
            return
        span = math.sqrt(rem) / L[i][i]
        lo = math.ceil(cenf[i] - off / L[i][i] - span - 1e-9)
        hi = math.floor(cenf[i] - off / L[i][i] + span + 1e-9)
        for v in range(lo, hi + 1):
            c[i] = v
            y = L[i][i] * (v - cenf[i]) + off
            if i == 0:
                out.append(list(c))
            else:
                rec(i - 1, c, partial + y * y)
        c[i] = 0

    rec(k - 1, [0] * k, 0.0)
    exact = []
    for cv in out:
        val = sum(cv[i] * Q[i][j] * cv[j] for i in range(k) for j in range(k)) + \
            sum(lin_[i] * cv[i] for i in range(k)) + const
        if val <= bound:
            exact.append((cv, val))
    return exact, qmin


def span_necessary_test(M, xS, x2, xc2, rho, bound):
    """Saturation-independent necessary test for any integral D in V + span(S_rem):
    D = x_vert + sum a_j S_{j,rem} with D.S_r = m_r in Z (so a = M^-1 (m - xS)),
    D^2 in Z, D.c2 in Z, D^2 = D.c2 mod 2 (Wu), and N_D3 = -60 - (D^2 - D.c2)/2 >= 0.
    Enumerates every m in Z^k inside the tadpole ellipsoid (float Fincke-Pohst with
    margin, exact re-check of every survivor)."""
    k = len(M)
    aug = [list(r) + [Fr(int(i == j)) for j in range(k)] for i, r in enumerate(M)]
    from linalg import rref
    R, _ = rref(aug)
    Minv = [row[k:] for row in R]
    assert all(v == 0 for v in rho)  # c2 has no remainder along the witnesses
    Mf = [[float(x) for x in r] for r in Minv]
    L = [[0.0] * k for _ in range(k)]
    for i in range(k):
        for j in range(i + 1):
            s_ = Mf[i][j] - sum(L[i][p] * L[j][p] for p in range(j))
            L[i][j] = math.sqrt(s_) if i == j else s_ / L[j][j]
    cen = [float(v) for v in xS]
    radius = float(bound) + 1e-3
    x2f, xc2f = float(x2), float(xc2)
    stats = {"points_in_ellipsoid": 0, "D2_integral": 0, "wu_parity_ok": 0}
    survivors = []
    m = [0] * k

    def rec(i, partial):
        off = sum(L[p][i] * (m[p] - cen[p]) for p in range(i + 1, k))
        rem = radius - partial
        if rem < 0:
            return
        span = math.sqrt(rem) / L[i][i]
        lo = math.ceil(cen[i] - off / L[i][i] - span - 1e-9)
        hi = math.floor(cen[i] - off / L[i][i] + span + 1e-9)
        for v in range(lo, hi + 1):
            m[i] = v
            y = L[i][i] * (v - cen[i]) + off
            if i == 0:
                R2f = partial + y * y
                if R2f > radius:
                    continue
                stats["points_in_ellipsoid"] += 1
                D2f = x2f + R2f
                if abs(D2f - round(D2f)) < 1e-6:
                    d = [Fr(m[j]) - xS[j] for j in range(k)]
                    R2 = sum(d[a] * Minv[a][b] * d[b] for a in range(k) for b in range(k))
                    D2 = x2 + R2
                    if D2.denominator == 1 and R2 <= bound:
                        stats["D2_integral"] += 1
                        if (D2 - xc2) % 2 == 0:
                            stats["wu_parity_ok"] += 1
                            survivors.append({"m": list(m), "N_D3": int(-60 - (D2 - xc2) / 2),
                                              "R2": str(R2)})
            else:
                rec(i - 1, partial + y * y)
        m[i] = 0

    rec(k - 1, 0.0)
    survivors.sort(key=lambda d: -d["N_D3"])
    stats["n_survivors"] = len(survivors)
    stats["survivors_top"] = survivors[:10]
    stats["N_D3_values"] = sorted({d["N_D3"] for d in survivors}, reverse=True)
    return stats


def run_case(index, w2, w3, graphs, tuned=()):
    c = Core(w2, w3, index)
    G = unique_flux(c)
    gv = c.full_vec(G)
    ch = c.amb.chern_Y()
    chi = c.amb.on_Y(ch[4])
    vc2 = c.pair_vec_Y(ch[2])
    xv = [a + b / 2 for a, b in zip(gv, vc2)]
    xc = c.coords(xv)
    x2 = c.pair(xc, xv)
    xc2 = c.pair(xc, vc2)
    contained, _ = strata_screen(c.m)
    wit = {}
    for f in sorted(contained.get(3, [])):
        wit["V(" + ",".join(f) + ")"] = ("toric", f, T(*f))
    for f in tuned:  # toric strata in Y only on a tuned smooth member (fibral-section, 18B method)
        wit["V(" + ",".join(f) + ")"] = ("tuned", list(f), T(*f))
    sY = add(lin({"y": 1}), lin({"f1": 1}), lin({"f2": 1}))
    for ui in graphs:
        wit[f"C_{ui}"] = ("graph", [ui], mul(lin({ui: 1}), lin({"x": 1}), sY))
    data = {}
    for name, (kind, rays, cls) in wit.items():
        vec = c.pair_vec_X(cls)
        proj = c.coords(vec)
        c2S = c.amb.integrate_X(mul(cls, ch[2]))
        data[name] = {"kind": kind, "rays": rays, "vec": vec, "proj": proj, "c2": c2S,
                      "x": c.pair(G, vec) + c2S / 2,
                      "rho": c2S - c.pair(proj, vc2)}  # (S - S_vert).c2
    toric = [k for k in data if data[k]["kind"] == "toric"]
    tuned_names = [k for k in data if data[k]["kind"] == "tuned"]
    out = {"base": index, "W2_W3": [w2, w3], "chi": int(chi),
           "x_vert_squared": str(x2), "x_vert_dot_c2": str(xc2),
           "c2_remainder_pairings": {k: str(v["rho"]) for k, v in data.items()},
           "c2_vertical_on_witnesses": all(v["rho"] == 0 for v in data.values()),
           "cases": {}}
    sets = {"toric": toric}
    for gk in [k for k in data if data[k]["kind"] == "graph"]:
        sets["toric+" + gk] = toric + [gk]
    for tk in tuned_names:
        sets["toric+" + tk] = toric + [tk]
    for label, names in sets.items():
        k = len(names)
        Sint = []
        for a in names:
            row = []
            for b in names:
                A_, B_ = data[a], data[b]
                if "graph" in (A_["kind"], B_["kind"]):
                    if a == b:
                        cls = wit[a][2]
                        nrm = [lin({wit[a][1][0]: 1}), lin({"x": 1}), sY]
                        e1 = add(*nrm)
                        e2 = add(mul(nrm[0], nrm[1]), mul(nrm[0], nrm[2]), mul(nrm[1], nrm[2]))
                        K = c.K
                        row.append(c.amb.integrate_X(mul(cls, add(e2, {kk: -v for kk, v in mul(K, e1).items()},
                                                                mul(K, K)))))
                    else:
                        assert "t" in (A_["rays"] if A_["kind"] == "toric" else B_["rays"])
                        row.append(Fr(0))
                else:  # toric or tuned toric strata: clean intersection formula
                    row.append(excess(c, A_["rays"], B_["rays"]))
            Sint.append(row)
        Pv = [[c.pair(data[a]["proj"], data[b]["vec"]) for b in names] for a in names]
        M = [[Sint[i][j] - Pv[i][j] for j in range(k)] for i in range(k)]
        bi = c.basis_idx
        A = [[c.gram[p][i] for p in range(len(c.pairs))] + [int(data[a]["vec"][i]) for a in names] for i in bi]
        z, kern = int_solve(A, [int(xv[i]) for i in bi])
        res = {"witnesses": names, "explicit_integral_lift_exists": z is not None}
        xS = [data[a]["x"] for a in names]
        res["span_necessary_test"] = span_necessary_test(M, xS, x2, xc2, [data[a]["rho"] for a in names],
                                                         -120 - x2 + xc2)
        if z is not None:
            n0 = z[-k:]
            Kgen = hnf_basis([kv[-k:] for kv in kern])
            res["witness_coefficient_lattice_rank"] = len(Kgen)
            idx = 1
            if len(Kgen) == k:
                from ring import det
                idx = abs(det(Kgen))
            res["witness_coefficient_lattice_index"] = idx
            rho = [data[a]["rho"] for a in names]
            # N_D3(n) = -60 - (x2 + n^T M n - xc2 - rho.n)/2 >= 0  <=>  q(n) <= bound
            bound = -120 - x2 + xc2
            # enumerate n in Z^k with q(n) = n^T M n - rho.n <= bound, then keep the
            # coset n0 + K (membership by echelon reduction against the HNF rows)
            sols_all, qmin = enumerate_coset(M, [-x for x in rho], Fr(0), bound)

            def member(v):
                v = list(v)
                for row in Kgen:
                    p = next(i for i, x in enumerate(row) if x)
                    if v[p] % row[p]:
                        return False
                    q = v[p] // row[p]
                    v = [a - q * b for a, b in zip(v, row)]
                return not any(v)

            sols = [(n, val) for n, val in sols_all if member([a - b for a, b in zip(n, n0)])]
            res["n_integer_points_in_tadpole_ellipsoid"] = len(sols_all)
            res["max_N_D3_over_lifts"] = str(-60 - (x2 + qmin - xc2) / 2) + " (real relaxation)"
            lifts = []
            for n, val in sols:
                nd3 = -60 - (x2 + val - xc2) / 2
                assert nd3.denominator == 1 and nd3 >= 0
                Mn = [sum(M[p][q] * n[q] for q in range(k)) for p in range(k)]
                pair_D = {a: data[a]["x"] + Mn[i] for i, a in enumerate(names)}
                assert all(v.denominator == 1 for v in pair_D.values())
                chir = {a: str(pair_D[a] - data[a]["c2"] / 2) for a in names}
                split_zero = all(pair_D[a] - data[a]["c2"] / 2 == 0 for a in names
                                 if data[a]["kind"] == "toric" and
                                 sum(1 for nm in data[a]["rays"] if nm.startswith("u")) == 2)
                lifts.append({"n": n, "N_D3": int(nd3), "G_prime_dot_S": chir,
                              "zero_chirality_on_split_components": split_zero,
                              "remainder_square_G_prime_minus_G": str(2 * (Fr(out_formal(chi, G, gv, c)) - nd3))})
            lifts.sort(key=lambda d: -d["N_D3"])
            res["n_lifts_with_nonnegative_N_D3"] = len(lifts)
            res["n_lifts_zero_split_chirality"] = sum(1 for d in lifts if d["zero_chirality_on_split_components"])
            res["N_D3_values"] = sorted({d["N_D3"] for d in lifts}, reverse=True)
            res["lifts_top"] = lifts[:12]
        out["cases"][label] = res
    return out


def out_formal(chi, G, gv, c):
    return chi / 24 - c.pair(G, gv) / 2


if __name__ == "__main__":
    res = {"410_4_6": run_case(410, 4, 6, ("u1", "u5"), tuned=(("e1", "u1", "y"),)),
           "410_2_3": run_case(410, 2, 3, ("u1",))}
    (HERE / "lift.json").write_text(json.dumps(res, indent=1, allow_nan=False, sort_keys=True) + "\n")
    for key, r in res.items():
        print(key, "c2 vertical on witnesses:", r["c2_vertical_on_witnesses"], r["c2_remainder_pairings"])
        for lab, cc in r["cases"].items():
            print(" ", lab, {k: v for k, v in cc.items() if k not in ("lifts_top", "witnesses", "span_necessary_test")})
            print("    span test", {k: v for k, v in cc["span_necessary_test"].items() if k != "survivors_top"})
            for d in cc.get("lifts_top", [])[:4]:
                print("    ", d)
