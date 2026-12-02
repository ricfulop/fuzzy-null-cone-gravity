"""Finite-transfer dispersive moments on the Wave 12 spin and mass grids."""

import sys
from functools import lru_cache
from math import exp, lgamma, pi

import numpy as np
from scipy.special import eval_jacobi, eval_legendre, j0, jv, roots_legendre

from common import EXPLORATORY
from spectral import stripped_mhv_parts

WAVE12 = EXPLORATORY / "wave12_pillar2_loop_positivity_and_modular_gravity"
sys.path.insert(0, str(WAVE12))
import module2c_2loop_goroff_sagnotti_and_1loop_sdp as wave12  # noqa: E402
import module2d_sm_vs_mssm_1loop_sdp_and_genus1_convergence as legacy  # noqa: E402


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


def moments(system, lam, spectrum, resolution, order=48):
    """Evaluate normalized lower arcs without running through overlapping cuts.

    The angular domain has p >= resolution. Reference quantities use
    t_ref=-p_ir^2 in place of the divergent forward limit. In units of the
    mass gap squared, each circle joins 1 and q-1, and surrounds [0,q].
    """
    p = system["p"]
    ref = system["p_ir"]**2
    keep = p >= system["p_ir"]
    p = p[keep]
    q = (p*p)[:, None]
    phi = system["Phi"][:, keep] * system["meas"][keep]
    phi2 = system["Phi_p2"][:, keep] * system["meas"][keep]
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


def finite_system(base):
    """Re-evaluate the frozen UV rays for finite transfer in the reference rows."""
    system = dict(base)
    r = base["R"]+1
    keep = base["p"] >= base["p_ir"]
    q = base["p2"][keep]
    phi = base["Phi"][:, keep]*base["meas"][keep]
    phi2 = base["Phi_p2"][:, keep]*base["meas"][keep]
    q0 = base["p_ir"]**2

    @lru_cache(maxsize=None)
    def diagonal(helicity, mass2, spin):
        x = mass2
        z, z0 = 1-2*q/x, 1-2*q0/x
        incoming = helicity == 0
        if incoming:
            angular, reference = eval_legendre(spin, z), eval_legendre(spin, z0)
            cut = x
        else:
            angular = eval_jacobi(spin-4, 0, 8, z)
            reference = eval_jacobi(spin-4, 0, 8, z0)
            cut = q0-x
        sub = reference / (x*cut*(cut-q))
        if incoming:
            b2 = angular*x/(x-q) - q**3*sub
            f2 = -angular/x
            b3 = angular/x**2 - q*sub
            cf3, cf5 = reference/x**2, reference/x**4
        else:
            b2 = angular*((x-q)/x)**2 + q**3*sub
            f2 = angular/x
            b3 = angular/(x*(x-q)) + q*sub
            cf3, cf5 = -reference/(x*cut), -reference/(x*cut**3)
        return np.r_[phi @ b2, phi @ f2, phi @ b3, np.zeros(r), cf3, cf5]

    system["C_sc"] = np.column_stack([
        diagonal(4 if ch.startswith("h4") else 0, x, int(spin))
        for ch, x, spin, _ in base["sc_meta"]
    ])
    pf = base["pf"]
    inside = pf >= base["p_ir"]
    # The original fine grid does not split at p_ir. Use fresh composite GL
    # nodes on the actual compact interval for the large-impact rays.
    xq, wq = roots_legendre(24)
    bounds = np.linspace(base["p_ir"], base["p_max"], 49)
    mid, half = (bounds[1:]+bounds[:-1])/2, np.diff(bounds)/2
    new_pf = (mid[:, None]+half[:, None]*xq).ravel()
    new_meas = new_pf*(half[:, None]*wq).ravel()
    # Transfer the original QR bases by evaluating their polynomials on new nodes.
    z_new = 2*new_pf/base["p_max"]-1
    z_old = 2*pf[inside]/base["p_max"]-1
    old_raw = np.polynomial.chebyshev.chebvander(z_old, r-1)*(base["p_max"]-pf[inside, None])**4
    new_raw = np.polynomial.chebyshev.chebvander(z_new, r-1)*(base["p_max"]-new_pf[:, None])**4
    tf = np.linalg.lstsq(old_raw, base["Phi_f"][:, inside].T, rcond=None)[0]
    # Fit the second QR transform on the original adaptive nodes, where Phi_p2 is saved.
    zp = 2*base["p"]/base["p_max"]-1
    raw_p2 = (np.polynomial.chebyshev.chebvander(zp, r-1)
              * ((base["p_max"]-base["p"])**4 * base["p2"])[:, None])
    tf2 = np.linalg.lstsq(raw_p2, base["Phi_p2"].T, rcond=None)[0]
    phif = new_raw @ tf * new_meas[:, None]
    phi2f = (new_raw*new_pf[:, None]**2) @ tf2 * new_meas[:, None]

    columns = []
    for _, x, spin, _ in base["cp_meta"]:
        if np.isfinite(x):
            angular = eval_jacobi(int(spin)-4, 4, 4, 1-2*q/x)
            prefactor = exp(.5*(lgamma(spin+5)+lgamma(spin-3))-lgamma(spin+1))
            mixed = prefactor*(phi2 @ (angular*(2*x-q)/x**3))
            columns.append((diagonal(0, x, int(spin)), diagonal(4, x, int(spin)),
                            np.r_[np.zeros(3*r), mixed, 0., 0.]))
        else:
            elastic = np.r_[j0(spin*new_pf) @ phif, np.zeros(3*r+2)]
            mixed = (jv(4, spin*new_pf) * (2/new_pf**4)) @ phi2f
            columns.append((elastic, elastic, np.r_[np.zeros(3*r), mixed, 0., 0.]))
    for name, vectors in zip(("C_0p", "C_4p", "C_04"), zip(*columns)):
        system[name] = np.column_stack(vectors)

    # Contact and exchange dictionary in the same finite-t reference basis.
    z = np.zeros(r)
    system["v_pole"] = np.r_[phi @ (1/q), z, z, z, 0., 0.]
    system["v_g0"] = np.r_[phi @ (q*q), z, phi.sum(axis=1), z, 1., 0.]
    system["v_g2"] = np.r_[2*q0*(phi @ q**3), z, 2*q0*(phi @ q), z, 2*q0**2, 2.]
    system["v_a3sq"] = np.r_[z, phi @ (q*q), phi @ q, z, q0, 0.]
    system["v_a3"] = np.r_[z, z, z, phi2 @ (1/q), 0., 0.]
    return system
