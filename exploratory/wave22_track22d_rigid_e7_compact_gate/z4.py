"""Task 4 (Z4 on the compact background) and the Task 5 class tables (exact, own route).

Charges. An E3/M5 instanton on the vertical divisor pi^*D carries Cartan charges
    Theta_{i,D} = int_Y4 G_vert . C_i . pi^*D,
computed here by ambient integration on V (ring.py), not from the closed form -C phi M of 21C.
D runs over all 14 toric divisors of the lift X~+; by g003.py these generate H^2(B~+, Z), so
their charges generate the full vertical charge lattice L_lift. The SM-singlet selection rule
uses rows 4, 5, 6 (rows 1, 2, 3, 7 vanish identically for the F001 ansatz; checked).

Group. Z^3 / L_lift via Smith invariants (python-flint); the character is found by brute force
over (Z/d)^3: y with y . v = 0 mod d for every generator and y of order d.

Operators. Field charges (b4, b5, b6) and the Dynkin-456 map of 21C f82aad1 (flux.py,
lattice.py), restated here: a = (-4/5 b4 + b5, b4 - 2 b5 + b6, b5 - 2 b6) for an SM singlet
with total b3 = 6 b4 / 5.
"""
from __future__ import annotations

import itertools
from fractions import Fraction as Fr

import fluxdata as FD
import ring

H = Fr(1, 2)
COPIES = {"A": (H, 1, H), "B": (H, 0, H), "C": (H, 0, -H)}
Q_B = UC_B = EC_B = (3 * H, 1, H)
HU_B = (-3, -2, -1)
SINGLETS_56 = {"S1": (5 * H, 2, 3 * H), "S2": (5 * H, 2, H), "nuc": (5 * H, 1, H)}
FORBIDDEN = ("QLd", "LLe", "udd", "LHu")
BASE_TORIC = ("zA", "wA", "u1", "u2", "u3", "u4", "u5", "u6", "u7", "r1", "r2", "r3", "r4", "r5")
NEW_DIVISORS = ("r1", "r2", "r3", "r4", "r5")


def hd_b(copy):
    return tuple(-(q + x) for q, x in zip(Q_B, COPIES[copy]))


def bsum(*fields):
    return tuple(sum(Fr(f[k]) for f in fields) for k in range(3))


def neg(b):
    return tuple(-Fr(x) for x in b)


def dynkin456(b):
    b4, b5, b6 = (Fr(x) for x in b)
    a = (-Fr(4, 5) * b4 + b5, b4 - 2 * b5 + b6, b5 - 2 * b6)
    if not all(x.denominator == 1 for x in a):
        return None
    return tuple(int(x) for x in a)


def operators(copy):
    Q, U_, E = Q_B, UC_B, EC_B
    D_ = L_ = COPIES[copy]
    Hu, Hd = HU_B, hd_b(copy)
    S1, S2, N = SINGLETS_56["S1"], SINGLETS_56["S2"], SINGLETS_56["nuc"]
    Tu, Td, Tdp, Tup = Hu, Hd, neg(Hu), neg(Hd)
    return {
        "QLd": bsum(Q, L_, D_), "LLe": bsum(L_, L_, E), "udd": bsum(U_, D_, D_), "LHu": bsum(L_, Hu),
        "mu_HuHd": bsum(Hu, Hd), "Y_QuHu": bsum(Q, U_, Hu), "Y_QdHd": bsum(Q, D_, Hd),
        "Y_LeHd": bsum(L_, E, Hd), "Y_LHunu": bsum(L_, Hu, N), "QQQL": bsum(Q, Q, Q, L_),
        "uude": bsum(U_, U_, D_, E), "TuTd": bsum(Tu, Td), "TuTdp": bsum(Tu, Tdp),
        "TupTd": bsum(Tup, Td), "TupTdp": bsum(Tup, Tdp), "TuQQ": bsum(Tu, Q, Q),
        "TdQL": bsum(Td, Q, L_), "S1": S1, "S2": S2, "nuc": N, "S1S2": bsum(S1, S2),
    }


def smith(M):
    import flint
    S = flint.fmpz_mat(M).snf()
    return [int(S[i, i]) for i in range(min(S.nrows(), S.ncols()))]


def character(gens, order):
    """A primitive character y in (Z/order)^3 vanishing on the lattice (brute force)."""
    best = None
    for y in itertools.product(range(order), repeat=3):
        if all(sum(a * b for a, b in zip(y, g)) % order == 0 for g in gens):
            # order of y in Hom(Z^3, Z/order)
            k = next(k for k in range(1, order + 1) if all((k * c) % order == 0 for c in y))
            if k == order:
                best = y
                break
    return best


def theta_all(Lf, coset, divisors=BASE_TORIC):
    """Theta_{i,D} (i = 1..7) for every listed base divisor, by integration on V."""
    G = Lf.g_vert(coset)
    out = {}
    for d in divisors:
        Dpoly = Lf.lin(Lf.base_div(d))
        GD = ring.pmul(G, Dpoly, 3)
        out[d] = [Lf.R.int_y(ring.pmul(GD, Lf.lin(Lf.cartan(i)), 4)) for i in range(1, 8)]
    return out


def theta_fibral(Lf, coset):
    """int G . C_i . C_j for the fibral divisors C_j (j = 0..7)."""
    G = Lf.g_vert(coset)
    out = {}
    inv = {v: k for k, v in Lf.labels()["labels"].items()}
    for j in range(8):
        Cj = Lf.lin(Lf.comp[inv[j]])
        GC = ring.pmul(G, Cj, 3)
        out[j] = [Lf.R.int_y(ring.pmul(GC, Lf.lin(Lf.cartan(i)), 4)) for i in range(1, 8)]
    return out


def theta_on_sigma(coset, pairing):
    """Theta_{i,D} = -sum_a (C phi)_{i a} (D_a . D)_Sigma for a curve class on Sigma given by its
    pairings with (sigma, E1, E2, F) (used for the non-toric surface E_R, D|_Sigma = C_R)."""
    phi = FD.flux_matrix(**FD.COSETS[coset])
    cp = FD.c_phi(phi)
    return [-sum(cp[i][a] * pairing[a] for a in range(4)) for i in range(7)]


def class_of(y, order, v):
    return sum(a * b for a, b in zip(y, v)) % order


def coset_z4(Lf, coset, theta=None):
    theta = theta or theta_all(Lf, coset)
    rows = {d: [int(v[3]), int(v[4]), int(v[5])] for d, v in theta.items()}
    zero_rows = all(theta[d][i] == 0 for d in theta for i in (0, 1, 2, 6))
    gens = [rows[d] for d in BASE_TORIC]
    inv = smith([[g[i] for g in gens] for i in range(3)])
    order = 1
    for d in inv:
        order *= d if d else 0
    y = character(gens, order) if order else None
    copy = FD.COSETS[coset]["copy"]
    ops = operators(copy)
    a = {k: dynkin456(v) for k, v in ops.items()}
    cls = {k: class_of(y, order, v) for k, v in a.items()} if y else None
    return {"theta": {d: [str(x) for x in v] for d, v in theta.items()}, "rows456": rows,
            "rows_1237_zero": zero_rows, "smith": inv, "order": order, "character": list(y) if y else None,
            "charges": {k: list(v) for k, v in a.items()}, "classes": cls,
            "new_divisor_charges_zero": all(all(x == 0 for x in theta[d]) for d in NEW_DIVISORS)}


def mu_charge(coset):
    return dynkin456(operators(FD.COSETS[coset]["copy"])["mu_HuHd"])
