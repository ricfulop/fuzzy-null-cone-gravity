#!/usr/bin/env python3
"""Wave 25 Lane A, Unit 2: mpmath port of the U2-T2 amplitude for h gamma -> f fbar (U2-T3 input).

Feynman rules, i factors and diagram weights follow unit2_ward_exact.py at commit 9aa3812:
diagrams A and B (fermion exchange), C (contact) and D (s-channel photon through the h gamma gamma
vertex), with kappa = e = Q = 1 unless a caller passes kappa. The port is checked against the frozen
U2-T2 physical values at the exact rational kinematic points, so its relative signs and phases are
the ones the Ward identities certify.

Scope. Physical graviton polarisations are transverse and traceless. The eta_{mu nu} parts of the
vertices multiply the trace of eps and vanish for them, so the truncated vertices of U2-T2 are the
full vertices for physical states. They are not the full vertices for trace modes or for pure-gauge
modes with xi.k2 != 0, which U2-T2 does not test.

Run tests from this folder:  python3 -I -B -m pytest -p no:cacheprovider -W error -q test_unit2_hgamma_port.py
"""
import mpmath as mp

from unit2_photon_control import GAMMA, G0, I4, METRIC, dot, slash

I = mp.mpc(0, 1)
EX = (0, 1, 0, 0)  # transverse unit vectors, upper index
EY = (0, 0, 1, 0)


def vadd(a, b):
    return [a[i] + b[i] for i in range(4)]


def vsub(a, b):
    return [a[i] - b[i] for i in range(4)]


def neg(a):
    return [-x for x in a]


def lower2(t):
    """eps_{mu nu} from eps^{mu nu}."""
    return [[METRIC[a] * METRIC[b] * t[a][b] for b in range(4)] for a in range(4)]


def tensor(u, v):
    """Upper-index tensor u^mu v^nu."""
    return [[u[a] * v[b] for b in range(4)] for a in range(4)]


def graviton_tt_basis():
    """Normalised TT polarisations eps^{mu nu}, with eps.eps* = 1: plus and cross."""
    s = 1 / mp.sqrt(2)
    plus = [[s * (tensor(EX, EX)[a][b] - tensor(EY, EY)[a][b]) for b in range(4)] for a in range(4)]
    cross = [[s * (tensor(EX, EY)[a][b] + tensor(EY, EX)[a][b]) for b in range(4)] for a in range(4)]
    return {"plus": plus, "cross": cross}


def photon_vertex(e1, kappa=1):
    """Fermion-photon vertex -i e Q gamma.eps1 (e Q = 1)."""
    return slash(e1) * (-I)


def propagator(q, m):
    """Fermion propagator i(qslash + m)/(q^2 - m^2)."""
    return (slash(q) + I4 * m) * (I / (dot(q, q) - m * m))


def graviton_vertex(eps_low, q, kappa=1):
    """Fermion-graviton vertex -i (kappa/4) eps_{mu nu} gamma^mu q^nu, q = p_in + p_out."""
    out = mp.zeros(4, 4)
    for mu in range(4):
        for nu in range(4):
            c = eps_low[mu][nu]
            if c != 0:
                out += GAMMA[mu] * (c * q[nu])
    return out * (-I * kappa / 4)


def contact_vertex(eps_low, e1, kappa=1):
    """Contact vertex i (e Q kappa / 2) eps_{mu nu} gamma^mu eps1^nu."""
    out = mp.zeros(4, 4)
    for mu in range(4):
        for nu in range(4):
            c = eps_low[mu][nu]
            if c != 0:
                out += GAMMA[mu] * (c * e1[nu])
    return out * (I * kappa / 2)


def field_strength(k, e):
    """Upper-index F^{mu nu} = -i (k^mu e^nu - k^nu e^mu) for a field e^{-ikx}."""
    return [[-I * (k[a] * e[b] - k[b] * e[a]) for b in range(4)] for a in range(4)]


def hgg_vertex(eps_low, fa, fb, kappa=1):
    """Vertex i (kappa/2) [eps_{mu al} Fa^{mu nu} Fb^{al}_nu + eps_{mu al} Fb^{mu nu} Fa^{al}_nu]."""
    total = mp.mpc(0)
    for mu in range(4):
        for al in range(4):
            c = eps_low[mu][al]
            if c == 0:
                continue
            t1 = sum(fa[mu][nu] * METRIC[nu] * fb[al][nu] for nu in range(4))
            t2 = sum(fb[mu][nu] * METRIC[nu] * fa[al][nu] for nu in range(4))
            total += c * (t1 + t2)
    return total * (I * kappa / 2)


def s_channel(k1, k2, e1, eps_low, kappa=1):
    """Diagram D: internal photon with momentum -P into the h gamma gamma vertex, P = k1 + k2."""
    p_tot = vadd(k1, k2)
    fa = field_strength(k1, e1)
    total = mp.zeros(4, 4)
    for lam in range(4):
        e_b = [mp.mpf(1) if i == lam else mp.mpf(0) for i in range(4)]
        fb = field_strength(neg(p_tot), e_b)
        total += GAMMA[lam] * hgg_vertex(eps_low, fa, fb, kappa)
    return (-I) * (-I / dot(p_tot, p_tot)) * total


def amplitude(kin, e1, eps2_up, m, kappa=1, weights=(1, 1, 1, 1)):
    """Dirac matrix Gamma in ubar(p1) Gamma v(p2) for photon (k1, e1) and graviton (k2, eps2_up).

    weights = (A, B, C, D) multiplies the four diagrams (1 = the U2-T2 amplitude; the others are
    mutation controls).
    """
    wa, wb, wc, wd = weights
    p1, p2, k1, k2 = kin["p1"], kin["p2"], kin["k1"], kin["k2"]
    eps2_low = lower2(eps2_up)
    qa = vsub(p1, k1)  # internal momentum, photon next to ubar(p1)
    qb = vsub(p1, k2)  # internal momentum, graviton next to ubar(p1)
    sum_a = vadd(qa, neg(p2))  # diagram A: p_in = -p2 at the graviton vertex next to v(p2)
    sum_b = vadd(qb, p1)  # diagram B: p_out = p1 at the graviton vertex next to ubar(p1)
    ga = photon_vertex(e1) * propagator(qa, m) * graviton_vertex(eps2_low, sum_a, kappa)
    gb = graviton_vertex(eps2_low, sum_b, kappa) * propagator(qb, m) * photon_vertex(e1)
    gc = contact_vertex(eps2_low, e1, kappa)
    gd = s_channel(k1, k2, e1, eps2_low, kappa)
    return wa * ga + wb * gb + wc * gc + wd * gd


def squared(gam, kin, m):
    """Spin-summed |ubar Gamma v|^2 = Tr[(p1slash + m) Gamma (p2slash - m) Gammabar]."""
    gbar = G0 * gam.H * G0
    lhs = slash(kin["p1"]) + I4 * m
    rhs = slash(kin["p2"]) - I4 * m
    prod = lhs * gam * rhs * gbar
    return sum(prod[i, i] for i in range(4))


def kinematics_exact(p1, p2, k1, k2):
    return {"p1": p1, "p2": p2, "k1": k1, "k2": k2}


def u2t2_points():
    """The two exact on-shell points of unit2_ward_exact.py (commit 9aa3812), with their masses."""
    R = mp.mpf
    sym = kinematics_exact(
        [R(5), R(16) / 5, R(0), R(12) / 5], [R(5), -R(16) / 5, R(0), -R(12) / 5],
        [R(5), R(0), R(0), R(5)], [R(5), R(0), R(0), -R(5)],
    )
    gen = kinematics_exact(
        [R(5), R(4) / 3, R(8) / 3, R(8) / 3], [R(5), -R(4) / 3, -R(8) / 3, -R(8) / 3],
        [R(5), R(0), R(0), R(5)], [R(5), R(0), R(0), -R(5)],
    )
    return {"sym": (sym, R(3)), "gen": (gen, R(3))}


def pure_gauge(k, xi):
    """Upper-index k^mu xi^nu + xi^mu k^nu: the gauge mode of a graviton with momentum k."""
    return [[k[a] * xi[b] + xi[a] * k[b] for b in range(4)] for a in range(4)]


def eps2_physical_upper():
    """EPS2_PHYS of unit2_ward_exact.py: e1 e1 - e2 e2 (upper index, unnormalised)."""
    t1 = tensor(EX, EX)
    t2 = tensor(EY, EY)
    return [[t1[a][b] - t2[a][b] for b in range(4)] for a in range(4)]
