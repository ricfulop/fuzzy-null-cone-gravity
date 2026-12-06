"""Wave 25 lane C1, P5 part 4: add the matter-surface flux of the split Higgs component C1.

A(C1) = Ha(C1) + gamma . E|_{C1} + t pi^{-1}(C1)  (Bies-Mayrhofer-Weigand 1706.04616 eq. (3.10), footnote
20: extra gauge-invariant fluxes when a matter curve splits), with gamma = C^{-1} e_Ha (gauge
invariance in all of H^2(S), including the c = E1 - E2 direction) and t fixed by U-transversality
(U meets the fibre nodes P0 and P3, so t = -gamma_3 / 2 = 1/5).
Validation on the generic Higgs flux A(C_H) (same gamma, t, with the E6 excess): it must come out gauge
invariant and transversal in the vertical engine, and its C1 chirality must vanish (the anomaly for
A(C1) reduces to this, given the local numbers below).
Local fibre data on C1 (C1 = E1, n_E6 = 1, n_SU7 = 3, C1 . C2 = 6 transverse I6 nodes, no SO12 points):
  E6 point: Ha(C1) limits to {e2 = 0, c0 e0 e3 e4 u + c1 v = 0}, disjoint from the 10b curve {e0 = e2 = 0}
            (v e0 in the SR ideal), so n_f = e_Ha . C^{-1} e_10b;
  SU7 point: chain 0-1-Ha-Hb-Mb-Ma-4, so Ha . Ma = 0 and n_f = e_Ha . C^{-1} e_Ma;
  I6 node:  Ha(C1) and Ha(C2) share the fibre curve Z; excess bundle degree
            c1(Y).Z - c1(S1).Z - c1(S2).Z + 2 = 0 - 2 - 2 + 2 = -2, so n_f = -2 + e_Ha . C^{-1} e_Ha.
Self pairing: A(C1)^2 = int_{Ha(C1)} A(C1) = chi_{C1}(A(C_H)) - 6 n_node. Vertical cross terms:
V . A(C1) = int_{Ha(C1)} V (gauge invariance and transversality of V).
"""
import itertools
import json
from fractions import Fraction as Fr

import p5_chirality as pc
import p5_flux_lattice as fl

CINV = [[Fr(min(i, j) * (5 - max(i, j)), 5) for j in range(1, 5)] for i in range(1, 5)]
E_HA = (1, -1, 0, 0)     # C.E_i of the Higgs fibre curve Ha (weight of a 5)
E_10B = (1, -1, 0, 1)    # 10b (weight of a 10)
E_MA = (0, 0, -1, 1)     # Ma (weight of a 5bar)


def bil(u, v):
    return sum(u[i] * CINV[i][j] * v[j] for i in range(4) for j in range(4))


def solve3(A, b):
    M = [r[:] + [v] for r, v in zip(A, b)]
    for c in range(3):
        p = next(r for r in range(c, 3) if M[r][c] != 0)
        M[c], M[p] = M[p], M[c]
        M[c] = [x / M[c][c] for x in M[c]]
        for r in range(3):
            if r != c:
                M[r] = [x - M[r][c] * y for x, y in zip(M[r], M[c])]
    return [M[i][3] for i in range(3)]


def run():
    res = {}
    gamma = [sum(CINV[i][j] * E_HA[j] for j in range(4)) for i in range(4)]
    t = -gamma[2] / 2
    res["gamma"] = [str(x) for x in gamma]
    res["t_U_shift"] = str(t)
    # --- validation of gamma, t and the E6 excess on A(C_H) in the vertical engine
    int5 = pc.make_int5(pc.fibre_polys5())
    _, _, prods, K, gram = fl.run()
    add, E, S, KB, P = pc.add, pc.E, pc.SCL, pc.KBAR, pc.PCL
    CH = add((3, KB), (2, pc.LCL), (-3, S))
    MM = add((5, KB), (-2, pc.LCL), (-2, S))
    g = add((1, KB), (1, pc.DV))
    h = add((1, KB), (1, pc.DU))

    def D1(n_):
        return {n_: Fr(1)}
    A_CH = ([(1, [E[2], g, CH]), (-6, [E[2], S, S])]
            + [(gamma[j - 1], [E[j], CH, P]) for j in range(1, 5)] + [(t, [S, CH, P])])

    def pairA(d1, d2):
        return sum(c * int5([d1, d2] + cyc) for c, cyc in A_CH)
    res["A_CH_gauge_invariant"] = all(pairA(E[i], D1(a)) == 0 for i in range(1, 5) for a in fl.BASE)
    res["A_CH_transversal"] = (all(pairA(D1(a), D1(b)) == 0 for a in fl.BASE for b in fl.BASE)
                               and all(pairA(pc.DU, D1(a)) == 0 for a in fl.BASE))
    n = len(prods)
    pvec = [pairA(D1(p[0]), D1(p[1])) for p in prods]
    R, piv = fl.rref([gram[i][:] + [pvec[i]] for i in range(n)], n + 1)
    res["A_CH_vertical"] = n not in piv
    z = [Fr(0)] * n
    for r, c in zip(R, piv):
        z[c] = r[n]

    def col(divs):
        return [int5([D1(p[0]), D1(p[1])] + divs) for p in prods]
    cF, cHS, cHG = col([E[2], S, S]), col([E[2], g, S]), col([E[2], g, D1("G")])
    ev = lambda cv: sum(z[i] * cv[i] for i in range(n) if z[i])
    f, a, b = ev(cF), -ev(cHS), -ev(cHG) / 2
    chi_c1_ACH = -((-b) - f)
    res["A_CH_chi_5barH_C1"] = str(chi_c1_ACH)
    res["A_CH_chirality"] = {"10": str(ev(col([E[0], E[2], KB]))), "5barM": str(ev(col([E[3], h, MM]))),
                             "5barH_C2": str(-((13 * a + 11 * b) - 5 * f))}
    # --- local numbers and A(C1) chiralities
    n_e6, n_su7, n_node = bil(E_HA, E_10B), bil(E_HA, E_MA), -2 + bil(E_HA, E_HA)
    res["local"] = {"E6": str(n_e6), "SU7": str(n_su7), "I6_node": str(n_node)}
    res["anomaly_identity_1E6_eq_3SU7"] = 1 * n_e6 == 3 * n_su7 and chi_c1_ACH == 0
    Y12 = 6 * n_node                       # int_{Ha(C2)} A(C1) = int_{Ha(C1)} A(C2)
    Y11 = -chi_c1_ACH - Y12                # int_{Ha(C1)} A(C1) = int_{Ha(C1)} A(C_H) - Y12
    chiA = {"10": 1 * n_e6, "5barH_C1": -Y11, "5barH_C2": -Y12, "5barM": 3 * n_su7}
    res["A_C1_chirality"] = {k: str(v) for k, v in chiA.items()}
    res["A_C1_anomaly"] = str(chiA["10"] - chiA["5barH_C1"] - chiA["5barH_C2"] - chiA["5barM"])
    # --- vertical basis from p5_chirality
    pres = pc.run()
    tab = [{k: Fr(v) for k, v in r.items() if k in ("10", "5barM", "5barH_C1", "5barH_C2")}
           for r in pres["chirality_basis"]]
    G2 = [[Fr(x) for x in r] for r in pres["gram_basis"]]
    VA = [-r["5barH_C1"] for r in tab]     # int_{Ha(C1)} V = -chi_5barH(C1)(V)
    AA = Y11
    keys = ("10", "5barH_C1", "5barH_C2")
    Amat = [[tab[0][k], tab[1][k], chiA[k]] for k in keys]
    x, y, al = solve3(Amat, [Fr(3), Fr(0), Fr(0)])
    det = (Amat[0][0] * (Amat[1][1] * Amat[2][2] - Amat[1][2] * Amat[2][1])
           - Amat[0][1] * (Amat[1][0] * Amat[2][2] - Amat[1][2] * Amat[2][0])
           + Amat[0][2] * (Amat[1][0] * Amat[2][1] - Amat[1][1] * Amat[2][0]))
    res["det_3x3"] = str(det)
    chiM = x * tab[0]["5barM"] + y * tab[1]["5barM"] + al * chiA["5barM"]
    GG = (x * x * G2[0][0] + 2 * x * y * G2[0][1] + y * y * G2[1][1]
          + 2 * al * (x * VA[0] + y * VA[1]) + al * al * AA)
    nd3 = Fr(549, 4) - GG / 2
    res["solution"] = {"x": str(x), "y": str(y), "alpha": str(al), "chi_5barM": str(chiM),
                       "G4_squared_algebraic": str(GG), "n_D3_without_hypercharge": str(nd3)}
    # hypercharge flux decouples (A(C1), V pair to zero with E_Y ^ c by gauge invariance and c in
    # ker iota_*); its square is k^2 * 2 y^T C y * (1/25 or 1), y = (2,4,6,3): denominators 1 or 5
    hyp = []
    for k in range(0, 11):
        for norm in (Fr(12, 5), Fr(60)):
            hyp.append((nd3 - norm * k * k / 2).denominator)
    res["n_D3_denominators_over_hypercharge_scan"] = sorted(set(hyp))
    res["n_D3_integral_for_some_hypercharge"] = 1 in hyp
    res["verdict"] = ("P5 algebraic flux (vertical + A(C1) + hypercharge): unique solution of "
                      "chi(10) = 3, chi_H(C1) = chi_H(C2) = 0 has alpha = -65/1123 and G4^2 = 2340/1123; "
                      "n_D3 is non-integral for every hypercharge normalization, so the point is not "
                      "properly quantized. KILL scoped to algebraic fluxes on this base and top; mixed "
                      "vertical/horizontal integral classes OPEN.")
    return res


if __name__ == "__main__":
    print(json.dumps(run(), indent=1, allow_nan=False))
