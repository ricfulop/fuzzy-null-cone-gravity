"""Finite-transfer lower arcs transcribed from the Track 2 scratch mirror."""

from functools import lru_cache
from math import pi

import numpy as np
from scipy.special import roots_legendre

from spectral import stripped_mhv_parts

@lru_cache(maxsize=None)
def arc_rule(order):
    """Upper half of the circle. The endpoint follows from hermitian analyticity."""
    t, w = roots_legendre(order)
    ends = np.array([0., .005, .03, .12, .5, 1.4, 2.5, 3.0, pi])
    mid = (ends[:-1]+ends[1:])/2
    width = np.diff(ends)/2
    return np.exp(1j*(mid[:, None]+width[:, None]*t)).ravel(), (width[:, None]*w).ravel()/pi


def arc_coordinates(transfer, order):
    unit, weights = arc_rule(order)
    transfer = np.asarray(transfer)[..., None]
    contour = (1-transfer/2)*unit
    return transfer/2+contour, contour*weights


def project_mhv(system, amplitude, order):
    """Apply the B2, F2, B3 and finite-reference arc moments to an amplitude."""
    q = (system["p"]**2)[:, None]
    ref = system["q0"]
    phi = system["Phi"] * system["meas"]
    width = len(phi)
    s, w = arc_coordinates(q[:, 0], order)
    sf, wf = arc_coordinates(ref, order)
    f, ff = amplitude(s, -q), amplitude(sf, -ref)
    wf_f = wf*ff
    improve = np.real(np.sum(wf_f/(sf*(sf-q)), axis=1))
    direct = w*f
    b2 = np.real(np.sum(direct*s*s/(s-q), axis=1)) - q[:, 0]**3*improve
    f2 = -np.real(np.sum(direct, axis=1))
    b3 = np.real(np.sum(direct/s, axis=1)) - q[:, 0]*improve
    cf3 = np.real(np.sum(wf_f/sf))
    cf5 = np.real(np.sum(wf_f/sf**3))
    return np.r_[phi @ b2, phi @ f2, phi @ b3, np.zeros(width), cf3, cf5]


def moments(system, lam, spectrum, resolution, order=48):
    """Evaluate normalized lower arcs without running through overlapping cuts.

    The angular domain starts at the configured p_min. Reference quantities use
    t_ref=-q0 in place of the divergent forward limit. In units of the
    mass gap squared, each circle joins 1 and q-1, and surrounds [0,q].
    """
    p = system["p"]
    ref = system["q0"]
    q = (p*p)[:, None]
    phi = system["Phi"] * system["meas"]
    phi2 = system["Phi_p2"] * system["meas"]
    width = len(phi)
    s, w = arc_coordinates(q[:, 0], order)
    sf, wf = arc_coordinates(ref, order)
    pieces = zip(stripped_mhv_parts(s, -q, lam, resolution, spectrum),
                 stripped_mhv_parts(sf, -ref, lam, resolution, spectrum))
    out = {}
    for label, (f, ff) in zip(("soft", "gr_remainder", "matter"), pieces):
        wf_f = wf*ff
        improve = np.real(np.sum(wf_f/(sf*(sf-q)), axis=1))
        direct = w*f
        b2 = np.real(np.sum(direct*s*s/(s-q), axis=1)) - q[:, 0]**3*improve
        f2 = -np.real(np.sum(direct, axis=1))
        b3 = np.real(np.sum(direct/s, axis=1)) - q[:, 0]*improve
        cf3 = np.real(np.sum(wf_f/sf))
        cf5 = np.real(np.sum(wf_f/sf**3))
        out[label] = np.r_[phi @ b2, phi @ f2, phi @ b3, np.zeros(width), cf3, cf5]
    # BKZ (F34). This rational one-minus contribution has zero cut.
    # 1/2 ∮ (2s-q)G gives 2*(coefficient)/q^2 by the residue at infinity.
    rational = phi2 @ (lam*spectrum.bose_minus_fermi/(720*pi*q[:, 0]**2))
    out["one_minus_rational"] = np.r_[np.zeros(3*width), rational, 0., 0.]
    return out


def soft_dressing(s, t, lam, resolution):
    """Universal one-loop soft factor shared by Einstein and local tree terms."""
    u = -s-t
    ls, lt, lu = [np.log(-v/resolution**2) for v in (s,t,u)]
    return (lam/pi)*(s*lt*lu + t*ls*lu + u*ls*lt)
