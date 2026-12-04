"""Exact fourfold Y4 = anticanonical hypersurface in X5 = P39 x P_F11 (Tasks 1-2).

With every F11 coefficient s_i a section of Kbar_B the ambient is the product
B x P_F11 (arXiv:2102.10115 Eq. (B.7): "X5 = B3 x P_F11") and
[Y4] = Kbar_B + Kbar_F.  int_Y a = int_X a [Y4].
"""
from __future__ import annotations

from fractions import Fraction as Fr
from functools import lru_cache
from itertools import combinations

import chow_ring as cr
import p39_base as pb
import toric_core as tc
from chow_ring import Cls

NB = 11
BASE_NAMES = [f"D{i}" for i in range(1, NB + 1)]
FIB_NAMES = tc.F11_NAMES
ALL_NAMES = BASE_NAMES + FIB_NAMES


def V(name, c=1):
    if name in FIB_NAMES:
        return Cls.fib_div(name, c)
    return Cls.base_div(int(name[1:]), c)


def Kbar_B():
    out = Cls()
    for n in BASE_NAMES:
        out = out + V(n)
    return out


def Kbar_F():
    out = Cls()
    for n in FIB_NAMES:
        out = out + V(n)
    return out


@lru_cache(None)
def Yclass():
    return Kbar_B() + Kbar_F()


def iY(c):
    return (c * Yclass()).integral_X()


def mul(*cs):
    out = Cls.const(1)
    for c in cs:
        out = out * c
    return out


# ---------------------------------------------------------------------------
# Chern classes: c(X) = prod (1 + D_I);  c(Y) = c(X)/(1 + [Y])
# ---------------------------------------------------------------------------
@lru_cache(None)
def chern_Y():
    cX = Cls.const(1)
    for n in ALL_NAMES:
        cX = cX * (Cls.const(1) + V(n))
    h = Yclass()
    inv = Cls.const(1)
    term = Cls.const(1)
    for _ in range(4):
        term = (term * h).scale(-1)
        inv = inv + term
    cY = cX * inv
    graded = {}
    for d in range(5):
        graded[d] = Cls({k: v for k, v in cY.b.items() if k[0] + k[1] == d})
    return graded


def c2Y():
    return chern_Y()[2]


def c1Y_is_zero():
    c1 = chern_Y()[1]
    return all(x == 0 for blk in c1.b.values() for row in blk for x in row)


def euler_Y():
    return iY(chern_Y()[4])


def c2_sq():
    c2 = c2Y()
    return iY(c2 * c2)


# ---------------------------------------------------------------------------
# Hodge numbers via Batyrev / Klemm-Lian-Roan-Yau for the free-sum polytope
# ---------------------------------------------------------------------------
def hodge_numbers():
    pd = pb.polytope_data()
    l_N = pd["lattice_points_N"] + 8 - 1          # free sum: 12 + 8 points share the origin
    l_M = pd["lattice_points_M"] * 6              # product with the 6-point F11 dual polygon
    h11 = l_N - 6                                 # facet and codim-2 l* of a free sum vanish
    h21 = sum(pd["lstar_facets_N"])               # 2-faces (base facet, empty); dual l* = 1
    sum_facets = sum(pd["lstar_facets_M"]) + 1    # (facet_B x Delta_F) and (Delta_B x edge_F): one F-edge has l*=1
    sum_codim2 = sum(a * b for a, b in pd["edge_pairs_lstarN_lstarM"]) + 3   # + (Delta_B x vertex_F): 3 F11 edge points
    h31 = l_M - 6 - sum_facets + sum_codim2
    h22 = 44 + 4 * h11 - 2 * h21 + 4 * h31
    return {"h11": h11, "h21": h21, "h31": h31, "h22": h22,
            "chi_from_hodge": 6 * (8 + h11 + h31 - h21), "l_Delta_N": l_N, "l_Delta_M": l_M}


# ---------------------------------------------------------------------------
# Flux, Shioda map, matter surfaces: arXiv:2102.10115 Eqs. (B.1), (B.6), (B.11)
# ---------------------------------------------------------------------------
def shioda():
    return (V("e4") - V("v") - Kbar_B() + V("e1", Fr(1, 2)) + V("e2", Fr(1, 3)) + V("u", Fr(2, 3)))


def G4_matter(kb3=18):
    """QSM matter-surface flux G4^a, arXiv:1903.00009 Eq. (A3) with S7 = S9 = Kbar."""
    K = Kbar_B()
    return (V("e4") * (V("e4") + K) + (V("e1") * K).scale(Fr(1, 2))
            + (K * (V("e2") + V("u").scale(2))).scale(Fr(1, 3)))


def G4_qsm(kb3=18):
    """G4 = a G4^a + Kbar/... ^ sigma with a = 15/Kbar^3, omega = 3 Kbar/Kbar^3
    (arXiv:2102.10115 Eq. (B.5); sign convention fixed so that every chirality is +3)."""
    K = Kbar_B()
    return G4_matter().scale(Fr(15, kb3)) + (K * shioda()).scale(Fr(3, kb3))


def A_prime():
    """Integral cycle A' of arXiv:2102.10115 Eq. (B.7) (signs as printed there),
    with t_i -> Kbar.  Numerically A' = 18 G4."""
    K = Kbar_B()
    core = ((V("e1") * V("e4")).scale(5) - (V("e1") * K).scale(3) - (V("e2") * K).scale(2)
            - (V("e4") * K).scale(6) + K * K - (V("u") * K).scale(4) + V("v") * K)
    return core.scale(-3)


def G4_printed_B6(kb3=18):
    """Eq. (B.6) as it appears in the arXiv v1 text layer; fails the checks (sign typo)."""
    K = Kbar_B()
    inner = V("e1", 3) + V("e2", -2) + V("e4", -6) + K + V("u", -4) + V("v")
    core = (V("e1") * V("e4")).scale(5) - K * inner
    return core.scale(Fr(-3, kb3))


G4 = G4_qsm


def matter_surfaces():
    K = Kbar_B()
    p1 = V("w") + K
    q1 = V("v") + K + V("e3")
    return {
        "(3,2)_1/6": K * V("e4") - V("e1") * V("e4"),
        "(1,2)_-1/2": K * p1 - V("e1") * p1 - K * V("v"),
        "(3b,1)_-2/3": K * V("e3") - V("v") * V("e3"),
        "(3b,1)_1/3": K * q1 + V("e2") * V("e3") - (V("e2") * q1).scale(2) - V("e3") * K - V("u") * q1,
        "(1,1)_1": K * V("v") - V("v") * V("w"),
    }


def flux_checks():
    G = G4()
    base = [V(n) for n in BASE_NAMES]
    out = {}
    out["G.Da.Db"] = max(abs(iY(G * a * b)) for a in base for b in base)
    out["G.D.Da_all"] = max(abs(iY(G * V(n) * a)) for n in ALL_NAMES for a in base)
    out["G.sigma.Da"] = [iY(G * shioda() * a) for a in base]
    S = matter_surfaces()
    out["chirality"] = {k: iY(G * s) for k, s in S.items()}
    out["half_G2"] = iY(G * G) / 2
    chi = euler_Y()
    out["chi_Y4"] = chi
    out["chi_over_24"] = chi / 24
    out["N_D3"] = chi / 24 - out["half_G2"]
    return out


def shioda_checks():
    sig = shioda()
    base = [V(n) for n in BASE_NAMES]
    K = Kbar_B()
    out = {}
    out["sigma.Da.Db.Dc"] = max(abs(iY(sig * a * b * c)) for a in base for b in base for c in base)
    out["sigma.S0.Da.Db"] = max(abs(iY(sig * V("v") * a * b)) for a in base for b in base)
    out["sigma.cartan.Da.Db"] = {n: max(abs(iY(sig * V(n) * a * b)) for a in base for b in base)
                                 for n in ("e1", "e2", "u")}
    # height pairing -pi_*(sigma^2) paired with Kbar.D_a
    out["-sigma^2.Kbar.Da"] = {n: -iY(sig * sig * K * V(n)) for n in BASE_NAMES}
    out["SU2_cartan"] = -iY(V("e1") * V("e1") * K * V("D1"))
    out["SU3_cartan"] = [[-iY(V(a) * V(b) * K * V("D1")) for b in ("e2", "u")] for a in ("e2", "u")]
    out["S_SU.Kbar.D1"] = iY(K * K * V("D1") * Cls.const(1)) if False else None
    return out


if __name__ == "__main__":
    import time
    t = time.time()
    cr.check_fiber_classes()
    print("c1Y = 0:", c1Y_is_zero(), round(time.time() - t, 2))
    print("chi:", euler_Y(), "c2^2:", c2_sq(), round(time.time() - t, 2))
    print(hodge_numbers())
    fc = flux_checks()
    for k, v in fc.items():
        print(k, v)
    print(shioda_checks())
    print(round(time.time() - t, 2))
