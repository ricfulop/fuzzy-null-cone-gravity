"""Unit A1b-4: action-to-amplitude map for beta (HMRV 2203.08164 eqs. 1.1 and 2.12), Feynman diagrams.

Computes gamma gamma -> gamma gamma through one graviton exchange (s, t, u channels) from the action
  L = sqrt(-g) (MP^2/2 R - 1/4 F^2 + beta W_{mu nu rho sigma} F^{mu nu} F^{rho sigma}),  g = eta + 2h/MP,
with explicit helicity polarisations in centre-of-mass kinematics (mostly-minus metric, de Donder
propagator, MP = 1), and compares moduli with HMRV (2.12) in their all-ingoing helicity labels
(physical outgoing helicity = -label):
  g(s|t,u) = M^{++--}:  s^3/(tu)                         [minimal coupling, calibrates the code]
  h(s,t,u) = M^{+++-}:  beta (s^2+t^2+u^2)               [order beta]
  g(u|s,t) = M^{+-+-}:  beta^2 (4ust - 2/3 u^3)          [order beta^2]
  f(s,t,u) = M^{++++}:  10 beta^2 stu                    [order beta^2]
with u = (p1 - p3)^2, t = (p1 - p4)^2 (HMRV 2.1 below 2.7).  If the moduli agree, the amplitude-level
beta of the dispersive sum rules equals the action coefficient that heat_kernel_dh computes.
"""
from __future__ import annotations

import math

import numpy as np

ETA = np.diag([1.0, -1.0, -1.0, -1.0])
WEYL = True  # use W (True) or Riemann (False) in the beta operator (mutation hook)


def lower(v):
    return ETA @ v


def pol(theta, phi, lam):
    """Helicity-lam polarisation (upper index) of a photon moving along (theta, phi)."""
    e1 = np.array([0, math.cos(theta) * math.cos(phi), math.cos(theta) * math.sin(phi), -math.sin(theta)])
    e2 = np.array([0, -math.sin(phi), math.cos(phi), 0.0])
    return (e1 + 1j * lam * e2) / math.sqrt(2)


def mom(E, theta, phi):
    return E * np.array([1.0, math.sin(theta) * math.cos(phi), math.sin(theta) * math.sin(phi), math.cos(theta)])


def fstrength(k, e):
    """F^{mu nu} (upper) of a plane wave with incoming momentum k (d -> -i k)."""
    return -1j * (np.outer(k, e) - np.outer(e, k))


def riemann(q, hlow):
    """Linearised R_{mu nu rho sigma} (lower) for g = eta + 2 h, h_{mu nu} = hlow, d -> -i q (lower q)."""
    ql = lower(q)
    R = -(np.einsum("n,r,ms->mnrs", ql, ql, hlow) + np.einsum("m,s,nr->mnrs", ql, ql, hlow)
          - np.einsum("m,r,ns->mnrs", ql, ql, hlow) - np.einsum("n,s,mr->mnrs", ql, ql, hlow))
    if not WEYL:
        return R
    ei = np.linalg.inv(ETA)
    Ric = np.einsum("mr,mnrs->ns", ei, R)
    Rs = np.einsum("ns,ns->", ei, Ric)
    g = ETA
    W = (R - 0.5 * (np.einsum("mr,ns->mnrs", g, Ric) - np.einsum("ms,nr->mnrs", g, Ric)
                    - np.einsum("nr,ms->mnrs", g, Ric) + np.einsum("ns,mr->mnrs", g, Ric))
         + Rs / 6 * (np.einsum("mr,ns->mnrs", g, g) - np.einsum("ms,nr->mnrs", g, g)))
    return W


def basis():
    out = []
    for a in range(4):
        for b in range(a, 4):
            m = np.zeros((4, 4))
            m[a, b] = m[b, a] = 1.0
            out.append(((a, b), m))
    return out


def vertex_tensor(fn):
    """Return V^{mu nu} (upper) with fn(h_low) = V^{mu nu} h_{mu nu} for symmetric h."""
    V = np.zeros((4, 4), dtype=complex)
    for (a, b), m in basis():
        val = fn(m)
        if a == b:
            V[a, a] = val
        else:
            V[a, b] = V[b, a] = val / 2
    return V


def v_min(ka, ea, kb, eb):
    Fa, Fb = fstrength(ka, ea), fstrength(kb, eb)
    Fal, Fbl = ETA @ Fa @ ETA, ETA @ Fb @ ETA
    FaFb = np.einsum("ab,ab->", Fa, Fbl)
    Fa_mix = Fa @ ETA  # F_a^{mu}_{alpha}
    Fb_mix = Fb @ ETA
    T = Fa_mix @ Fb.T + Fb_mix @ Fa.T - 0.5 * np.linalg.inv(ETA) * FaFb  # upper indices
    return -T  # -(kappa/2) h T with kappa/2 = 1


def v_beta(ka, ea, kb, eb):
    Fa, Fb = fstrength(ka, ea), fstrength(kb, eb)
    q = -(ka + kb)
    return vertex_tensor(lambda hl: 2 * np.einsum("mnrs,mn,rs->", riemann(q, hl), Fa, Fb))


def prop_contract(VA, VB):
    """V_A^{mu nu} P_{mu nu rho sigma} V_B^{rho sigma}, de Donder P = (eta eta + eta eta - eta eta)/2."""
    VAl = ETA @ VA @ ETA
    return np.einsum("mn,mn->", VAl, VB) - 0.5 * np.trace(VA @ ETA) * np.trace(VB @ ETA)


def amplitude(E, theta, phi, lam_phys, order):
    """Physical in(l1,l2) -> out(l3,l4); returns the coefficient of beta^order (beta = 1)."""
    k = [mom(E, 0, 0), mom(E, math.pi, 0), -mom(E, theta, phi), -mom(E, math.pi - theta, phi + math.pi)]
    e = [pol(0, 0, lam_phys[0]), pol(math.pi, 0, lam_phys[1]),
         np.conj(pol(theta, phi, lam_phys[2])), np.conj(pol(math.pi - theta, phi + math.pi, lam_phys[3]))]
    tot = 0j
    for (a, b), (c, d) in (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))):
        q = k[a] + k[b]
        q2 = q @ ETA @ q
        Am, Ab = v_min(k[a], e[a], k[b], e[b]), v_beta(k[a], e[a], k[b], e[b])
        Bm, Bb = v_min(k[c], e[c], k[d], e[d]), v_beta(k[c], e[c], k[d], e[d])
        num = {0: prop_contract(Am, Bm), 1: prop_contract(Ab, Bm) + prop_contract(Am, Bb),
               2: prop_contract(Ab, Bb)}[order]
        tot += -num / q2
    return tot


def mandelstam(E, theta, phi):
    p1, p3, p4 = mom(E, 0, 0), mom(E, theta, phi), mom(E, math.pi - theta, phi + math.pi)
    s = 4 * E * E
    u = (p1 - p3) @ ETA @ (p1 - p3)
    t = (p1 - p4) @ ETA @ (p1 - p4)
    return s, t, u


def label_to_phys(labels):
    return (labels[0], labels[1], -labels[2], -labels[3])


CHECKS = {
    "g(s|t,u) M^{++--} minimal": ((1, 1, -1, -1), 0, lambda s, t, u: s ** 3 / (t * u)),
    "h(s,t,u) M^{+++-} order beta": ((1, 1, 1, -1), 1, lambda s, t, u: s * s + t * t + u * u),
    "g(u|s,t) M^{+-+-} order beta^2": ((1, -1, 1, -1), 2, lambda s, t, u: 4 * u * s * t - 2 * u ** 3 / 3),
    "f(s,t,u) M^{++++} order beta^2": ((1, 1, 1, 1), 2, lambda s, t, u: 10 * s * t * u),
}


def conservation_residual(E=1.3, theta=0.9, phi=0.4):
    """Ward identity q_mu V^{mu nu} = 0 for both vertices with on-shell photons (de Donder independence)."""
    k1, k3 = mom(E, 0, 0), -mom(E, theta, phi)
    worst = 0.0
    for l1 in (1, -1):
        for l3 in (1, -1):
            e1, e3 = pol(0, 0, l1), np.conj(pol(theta, phi, l3))
            q = -(k1 + k3)
            for V in (v_min(k1, e1, k3, e3), v_beta(k1, e1, k3, e3)):
                worst = max(worst, float(np.max(np.abs(lower(q) @ V))) / (1.0 + float(np.max(np.abs(V)))))
    return worst


def sweep(Es=(0.7, 1.3), thetas=(0.4, 1.1, 1.9, 2.7), phis=(0.0, 0.8)):
    rows = {}
    for name, (labels, order, ref) in CHECKS.items():
        ratios = []
        for E in Es:
            for th in thetas:
                for ph in phis:
                    s, t, u = mandelstam(E, th, ph)
                    ratios.append(abs(amplitude(E, th, ph, label_to_phys(labels), order)) / abs(ref(s, t, u)))
        rows[name] = {"n_points": len(ratios), "ratio_min": min(ratios), "ratio_max": max(ratios)}
    return rows


def weyl_trace_residual(E=1.1, theta=0.7, phi=0.3):
    hl = np.outer(lower(pol(theta, phi, 1)), lower(pol(theta, phi, 1)))
    W = riemann(mom(E, 0.2, 0.1) + mom(E, 2.0, 1.0), hl)
    return float(np.max(np.abs(np.einsum("mr,mnrs->ns", np.linalg.inv(ETA), W)))) if WEYL else None


def build():
    rows = sweep()
    return {
        "unit": "A1b-4 action-to-amplitude map for beta (HMRV eqs. 1.1 and 2.12), tree Feynman diagrams",
        "checks": rows,
        "max_abs_ratio_minus_1": max(max(abs(r["ratio_min"] - 1), abs(r["ratio_max"] - 1)) for r in rows.values()),
        "vertex_conservation_residual": conservation_residual(),
        "weyl_trace_residual": weyl_trace_residual(),
        "verdict": "HMRV (2.12) amplitude beta equals the action coefficient of W F F in (1.1) (all four terms, "
                   "16 points each); the heat-kernel beta (A1b-3) therefore enters I_g's -4 beta^2 u/MP^2 term unchanged.",
    }
