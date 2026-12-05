"""Unit A3b G0a: Einstein-Maxwell Feynman engine with external gravitons (gamma h -> gamma h, gamma gamma -> h h).

Every vertex and both propagators come from one expansion of the actions
  L = s_EH (MP^2/2) sqrt(-g) R  -  1/4 sqrt(-g) g^{ma} g^{nb} F_mn F_ab,   g = eta + 2 h / MP  (MP = 1),
in mostly-minus signature, using a multilinear nilpotent algebra: each external or internal plane wave
carries its own generator, and a vertex is the coefficient of the product of its generators at x = 0
(d -> -i k for incoming momentum k).  The graviton kinetic matrix (plus a gauge-fixing term with a free
parameter xi) and the photon kinetic matrix (Feynman gauge) are extracted the same way and inverted
numerically, so no propagator is typed in.  Gauge independence is tested by varying xi; the overall sign
s_EH cancels between the cubic vertex and the propagator (tested).  The result is compared in modulus
with the spinor tree kit (src/treekit.py), which was built from factorization alone.
"""
from __future__ import annotations

import itertools
import math

import mpmath as mp
import numpy as np

import treekit as T

NB = NC = S = None
_S_CACHE = {}


def set_nb(nb):
    """Select the nilpotent algebra with nb generators (dimension 2^nb)."""
    global NB, NC, S
    if nb not in _S_CACHE:
        nc = 1 << nb
        st = np.zeros((nc, nc, nc))
        for i in range(nc):
            for j in range(nc):
                if i & j == 0:
                    st[i, j, i | j] = 1.0
        _S_CACHE[nb] = st
    NB, NC, S = nb, 1 << nb, _S_CACHE[nb]


set_nb(4)
ETA = np.diag([1.0, -1.0, -1.0, -1.0])
KAPPA = 2.0
S_EH = -1.0  # Landau-Lifshitz sign for (+,-,-,-); mutation hook (must cancel)
XI = 1.0     # graviton gauge-fixing weight (amplitude must not depend on it)
INCLUDE_CONTACT = True  # mutation hook
INCLUDE_HHH = True      # mutation hook
BETA = 0.0  # HMRV beta (mostly-plus W F F coefficient, MP = 1); A3b G0b


def unit():
    u = np.zeros(NC, dtype=complex)
    u[0] = 1
    return u


def nm(spec, *arrs):
    """Contract tensors (last axis = nil components) with the nil product."""
    if len(arrs) == 1:
        return np.einsum(spec, *arrs)
    lhs, rhs = spec.split("->")
    ins = lhs.split(",")
    letters = iter("ABCDEFGHIJKLMNOP")
    out = arrs[0]
    cur = ins[0]
    for idx, b in zip(ins[1:], arrs[1:]):
        x, y, z = next(letters), next(letters), next(letters)
        keep = "".join(dict.fromkeys(cur + idx))
        out = np.einsum(f"{cur}{x},{idx}{y},{x}{y}{z}->{keep}{z}", out, b, S)
        cur = keep
    z = next(letters)
    return np.einsum(f"{cur}{z}->{rhs}{z}", out)


def build_fields(gravs, phots):
    """gravs/phots: lists of (bit, k_upper, pol) with pol lower-index (4,4) or (4,)."""
    g = np.zeros((4, 4, NC), dtype=complex)
    g[:, :, 0] = ETA
    dg = np.zeros((4, 4, 4, NC), dtype=complex)
    ddg = np.zeros((4, 4, 4, 4, NC), dtype=complex)
    for bit, k, eps in gravs:
        kl = ETA @ k
        g[:, :, 1 << bit] += KAPPA * eps
        dg[:, :, :, 1 << bit] += KAPPA * np.einsum("r,mn->rmn", -1j * kl, eps)
        ddg[:, :, :, :, 1 << bit] += KAPPA * np.einsum("s,r,mn->srmn", -kl, kl, eps)
    F = np.zeros((4, 4, NC), dtype=complex)
    for bit, k, e in phots:
        kl = ETA @ k
        F[:, :, 1 << bit] += -1j * (np.outer(kl, e) - np.outer(e, kl))
    return g, dg, ddg, F


def geometry(g, dg, ddg):
    delta = g.copy()
    delta[:, :, 0] -= ETA
    eta_n = np.zeros((4, 4, NC), dtype=complex)
    eta_n[:, :, 0] = ETA  # eta^{-1} = eta numerically
    ginv = eta_n.copy()
    term = eta_n.copy()
    for _ in range(NB):
        term = -nm("ab,bc,cd->ad", term, delta, eta_n)
        ginv = ginv + term
    det = np.zeros(NC, dtype=complex)
    for perm in itertools.permutations(range(4)):
        sign = np.linalg.det(np.eye(4)[list(perm)])
        p = unit()
        for r, c in enumerate(perm):
            p = np.einsum("i,j,ijk->k", p, g[r, c], S)
        det += sign * p
    x = -det - unit()
    sq = unit()
    xn = unit()
    for n in range(1, NB + 1):
        xn = np.einsum("i,j,ijk->k", xn, x, S)
        sq = sq + float(mp.binomial(0.5, n)) * xn
    dginv = -nm("ab,rbc,cd->rad", ginv, dg, ginv)
    # comb[s,m,n] = d_m g_{sn} + d_n g_{sm} - d_s g_{mn}
    comb = np.einsum("msnK->smnK", dg) + np.einsum("nsmK->smnK", dg) - dg
    Gam = 0.5 * nm("ls,smn->lmn", ginv, comb)
    dcomb = (np.einsum("rmsnK->rsmnK", ddg) + np.einsum("rnsmK->rsmnK", ddg) - ddg)
    dGam = 0.5 * nm("rls,smn->rlmn", dginv, comb) + 0.5 * nm("ls,rsmn->rlmn", ginv, dcomb)
    Ric = (np.einsum("llmnK->mnK", dGam) - np.einsum("nlmlK->mnK", dGam)
           + nm("lls,smn->mn", Gam, Gam) - nm("lns,sml->mn", Gam, Gam))
    R = nm("mn,mn->", ginv, Ric)
    if BETA == 0:
        return ginv, sq, R
    # R^l_{smn} = d_m Gam^l_{ns} - d_n Gam^l_{ms} + Gam^l_{mk} Gam^k_{ns} - Gam^l_{nk} Gam^k_{ms}
    Riem = (np.einsum("mlnsK->lsmnK", dGam) - np.einsum("nlmsK->lsmnK", dGam)
            + nm("lmk,kns->lsmn", Gam, Gam) - nm("lnk,kms->lsmn", Gam, Gam))
    Rlow = nm("lp,psmn->lsmn", g, Riem)
    gR = nm("ac,bd->abcd", g, Ric)
    gg = nm("ac,bd->abcd", g, g)
    # g_ac R_bd = gR[a,b,c,d]; g_ad R_bc = gR[a,b,d,c]; g_bc R_ad = gR[b,a,c,d]; g_bd R_ac = gR[b,a,d,c]
    W = (Rlow - 0.5 * (gR - np.einsum("abdcK->abcdK", gR) - np.einsum("bacdK->abcdK", gR)
                       + np.einsum("badcK->abcdK", gR))
         + (nm("abcd,->abcd", gg - np.einsum("abdcK->abcdK", gg), R) / 6.0))
    return ginv, sq, R, W


def lagrangian(gravs, phots, maxwell=True, eh=True):
    set_nb(max(b for b, _, _ in gravs + phots) + 1)
    g, dg, ddg, F = build_fields(gravs, phots)
    geo = geometry(g, dg, ddg)
    ginv, sq, R = geo[:3]
    L = np.zeros(NC, dtype=complex)
    if BETA != 0 and maxwell and phots:
        # mostly-minus engine: W_abcd (lower) flips sign relative to HMRV's (-,+,+,+), F^ab does not
        Fup = nm("ma,nb,ab->mn", ginv, ginv, F)
        WFF = nm("abcd,ab,cd->", geo[3], Fup, Fup)
        L = L - BETA * np.einsum("i,j,ijk->k", sq, WFF, S)
    if eh:
        L = L + S_EH * 0.5 * np.einsum("i,j,ijk->k", sq, R, S)
    if maxwell:
        FF = nm("ma,nb,mn,ab->", ginv, ginv, F, F)
        L = L - 0.25 * np.einsum("i,j,ijk->k", sq, FF, S)
    return L


def coeff(L, bits):
    return L[sum(1 << b for b in bits)]


def sym_basis():
    out = []
    for a in range(4):
        for b in range(a, 4):
            m = np.zeros((4, 4))
            m[a, b] = m[b, a] = 1.0
            out.append(m)
    return out


SB = sym_basis()
VB = list(np.eye(4))


def graviton_kinetic(q):
    K = np.zeros((10, 10), dtype=complex)
    ql = ETA @ q
    for i, ei in enumerate(SB):
        for j, ej in enumerate(SB):
            L = lagrangian([(0, q, ei), (1, -q, ej)], [], maxwell=False)
            # de Donder-type gauge fixing: XI * C_mu C^mu, C_mu = d^n h_mn - 1/2 d_mu h
            Ci = -1j * (KAPPA / 2) * (ei @ (ETA @ ql) - 0.5 * ql * np.trace(ETA @ ei))
            Cj = 1j * (KAPPA / 2) * (ej @ (ETA @ ql) - 0.5 * ql * np.trace(ETA @ ej))
            K[i, j] = coeff(L, (0, 1)) + 2 * XI * S_EH * (Ci @ ETA @ Cj)
    return K


def photon_kinetic(q):
    K = np.zeros((4, 4), dtype=complex)
    ql = ETA @ q
    for i, ei in enumerate(VB):
        for j, ej in enumerate(VB):
            L = lagrangian([], [(0, q, ei), (1, -q, ej)], eh=False)
            gf = -(-1j * (q @ ei)) * (1j * (q @ ej))  # -1/2 (d.A)^2 cross term, A lower: d^m A_m
            K[i, j] = coeff(L, (0, 1)) + gf
    return K


def pol_vec(theta, phi, lam):
    e1 = np.array([0, math.cos(theta) * math.cos(phi), math.cos(theta) * math.sin(phi), -math.sin(theta)])
    e2 = np.array([0, -math.sin(phi), math.cos(phi), 0.0])
    return ETA @ ((e1 + 1j * lam * e2) / math.sqrt(2))  # lower index


def mom(E, theta, phi):
    return E * np.array([1.0, math.sin(theta) * math.cos(phi), math.sin(theta) * math.sin(phi), math.cos(theta)])


def externals(E, theta, phi, species, lam_phys):
    dirs = [(0.0, 0.0), (math.pi, 0.0), (theta, phi), (math.pi - theta, phi + math.pi)]
    ext = []
    for i, (sp, lam, (th, ph)) in enumerate(zip(species, lam_phys, dirs)):
        k = mom(E, th, ph)
        if sp == "g":
            e = pol_vec(th, ph, lam)
        else:
            v = pol_vec(th, ph, lam // 2)
            e = np.outer(v, v)
        if i >= 2:
            k, e = -k, np.conj(e)
        ext.append((sp, k, e))
    return ext


def vertex(items):
    """items: list of (species, k, pol). Returns the coefficient of the product of their generators."""
    gravs = [(b, k, e) for b, (sp, k, e) in enumerate(items) if sp == "h"]
    phots = [(b, k, e) for b, (sp, k, e) in enumerate(items) if sp == "g"]
    L = lagrangian(gravs, phots)
    return coeff(L, tuple(range(len(items))))


def exchange(A, B, internal):
    """-V_A K^{-1} V_B for internal species, A and B lists of two external items."""
    q = -(A[0][1] + A[1][1])  # incoming to vertex A
    basis = SB if internal == "h" else VB
    VA = np.array([vertex(A + [(internal, q, e)]) for e in basis])
    VBv = np.array([vertex(B + [(internal, -q, e)]) for e in basis])
    K = graviton_kinetic(q) if internal == "h" else photon_kinetic(q)
    return -VA @ np.linalg.solve(K, VBv)


def amplitude(E, theta, phi, species, lam_phys):
    ext = externals(E, theta, phi, species, lam_phys)
    tot = 0j
    for (a, b), (c, d) in (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))):
        A, B = [ext[a], ext[b]], [ext[c], ext[d]]
        pair = sorted(x[0] for x in A)
        sides = (pair, sorted(x[0] for x in B))
        if pair == ["g", "h"]:
            tot += exchange(A, B, "g")       # photon exchange
        elif INCLUDE_HHH or ["h", "h"] not in sides:
            tot += exchange(A, B, "h")       # graviton exchange (uses the hhh vertex on an hh side)
    if INCLUDE_CONTACT:
        tot += vertex(ext)
    return tot


def kit_amplitude(E, theta, phi, species, lam_phys):
    mp.mp.dps = 30
    l, lt = T.physical_kinematics(mp.mpf(E), mp.mpf(theta), mp.mpf(phi))
    hels = [-lam_phys[0], -lam_phys[1], lam_phys[2], lam_phys[3]]
    return complex(T.amp4(list(species), hels, l, lt))


def _lams(sp):
    m = [1 if x == "g" else 2 for x in sp]
    return [tuple(a * b for a, b in zip(m, s)) for s in itertools.product((1, -1), repeat=4)]


def sweep(points=((0.8, 0.5, 0.0), (1.1, 0.9, 0.4), (1.3, 1.7, 2.3), (0.9, 2.6, 1.1))):
    rows, worst, n, nonzero = {}, 0.0, 0, 0
    for sp in (("g", "h", "g", "h"), ("g", "g", "h", "h")):
        for lam in _lams(sp):
            for E, th, ph in points:
                a = abs(amplitude(E, th, ph, sp, lam))
                k = abs(kit_amplitude(E, th, ph, sp, lam))
                err = abs(a - k) / max(1.0, k)
                worst = max(worst, err)
                n += 1
                nonzero += k > 1e-9
    return {"n_points": n, "n_nonzero": nonzero, "max_rel_err_modulus": worst}

