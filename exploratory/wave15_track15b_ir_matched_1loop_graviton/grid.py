"""Finite-transfer heavy rays for the restricted 4D moment problem."""

from dataclasses import dataclass
from math import pi, sqrt

import numpy as np
from numpy.polynomial import Polynomial
from numpy.polynomial.chebyshev import chebvander
from scipy.special import eval_jacobi, eval_legendre, jv, roots_legendre


@dataclass(frozen=True)
class Grid:
    refinement: int
    r: int = 8
    p_min: float = .01
    q0: float = .0001
    p_max: float = .995
    heavy_min: float = 1.
    tail: bool = True
    quadrature: int = 28


def composite(bounds, order):
    x, w = roots_legendre(order)
    left, right = bounds[:-1], bounds[1:]
    mid, width = (right + left)/2, (right - left)/2
    return (mid[:, None] + width[:, None]*x).ravel(), (width[:, None]*w).ravel()


def setup(grid):
    # Split explicitly at the lower endpoint and resolve the fastest Bessel rays.
    endpoints = np.unique(np.r_[np.geomspace(grid.p_min, .1, 13),
                                 np.linspace(.1, grid.p_max, 49)])
    p, w = composite(endpoints, grid.quadrature)
    raw = chebvander(2*p/grid.p_max - 1, grid.r) * (grid.p_max-p[:, None])**4
    return dict(p=p, q0=grid.q0, meas=p*w, Phi=raw.T, Phi_p2=(raw*p[:, None]**2).T)


def contact(system, name):
    """Apply the identical arc subtraction to a regular local polynomial."""
    def poly(q):
        s = Polynomial([0, 1])
        t, u = -q, q-s
        k = s*s+t*t+u*u
        return dict(g0=Polynomial([1]), g2=k, g3=s*t*u, g4=k*k)[name]

    q = system["p"]**2
    ref = poly(system["q0"])
    # The reference kernel is [f(q) - f(0)]/q, evaluated without cancellation.
    sub = Polynomial(ref.coef[1:] if len(ref.coef)>1 else [0])(q)
    left = np.array([poly(v)(0) for v in q])
    right = np.array([poly(v)(v) for v in q])
    return local(system, q*q*right-q**3*sub, 0*q, left-q*sub, 0*q,
                 ref(0), ref.coef[2] if len(ref.coef)>2 else 0.)


def local(system, b2, f2, b3, mixed, cf3=0., cf5=0.):
    phi = system["Phi"] * system["meas"]
    phi2 = system["Phi_p2"] * system["meas"]
    return np.r_[phi @ b2, phi @ f2, phi @ b3, phi2 @ mixed, cf3, cf5]


def interval_grid(breaks, counts, factor, geometric=True):
    axis = np.geomspace if geometric else np.linspace
    return np.concatenate([axis(a, b, n*factor+1)[:-1]
                           for a,b,n in zip(breaks[:-1], breaks[1:], counts)] + [breaks[-1:]])


def heavy(grid, system, return_impacts=False):
    """Return scalar and 2x2 PSD ray columns and per-ray quadrature cell caps."""
    factor = grid.refinement
    masses = interval_grid([grid.heavy_min, 1.4*grid.heavy_min,
                            30*grid.heavy_min, 4000*grid.heavy_min], [5, 9, 4], factor)
    # Voronoi cells in log(s). The intervals tile the same domain at each density.
    edges = np.r_[masses[0], np.sqrt(masses[1:]*masses[:-1]), masses[-1]]
    weights = np.diff(edges)
    # Fill spins through 12 times density, plus fixed high-spin anchors in the 1x domain.
    spins = sorted(set(range(12*factor+1)) | {16, 24, 40, 60, 80, 81})
    q, q0 = system["p"]**2, grid.q0
    x = masses[:, None]
    z, z0 = 1-2*q/x, 1-2*q0/x
    phi = system["Phi"] * system["meas"]
    phi2 = system["Phi_p2"] * system["meas"]
    r = len(phi)
    sc, sc_caps, blocks, block_caps = [], [], [], []
    scalar_impacts, block_impacts = [], []

    def diag(j, left):
        if left:
            a, ref = eval_jacobi(j-4, 0, 8, z), eval_jacobi(j-4, 0, 8, z0)
            cut = q0-x
            sub = ref/(x*cut*(cut-q))
            b2, f2 = a*((x-q)/x)**2+q**3*sub, a/x
            b3, cf3, cf5 = a/(x*(x-q))+q*sub, -ref/(x*cut), -ref/(x*cut**3)
        else:
            a, ref = eval_legendre(j, z), eval_legendre(j, z0)
            sub = ref/(x*x*(x-q))
            b2, f2 = a*x/(x-q)-q**3*sub, -a/x
            b3, cf3, cf5 = a/x**2-q*sub, ref/x**2, ref/x**4
        return np.c_[b2@phi.T, f2@phi.T, b3@phi.T, np.zeros((len(x), r)), cf3, cf5]

    for j in spins:
        # d_j uses the 16 pi partial-wave convention and 8 pi G amplitude stripping.
        cap = 2*(2*j+1)*weights/(pi*masses**4)
        if j < 4:
            if j % 2 == 0:
                sc.append(diag(j, False))
                sc_caps.extend(cap)
                scalar_impacts.extend(2*j/np.sqrt(masses))
        elif j % 2:
            sc.append(diag(j, True))
            sc_caps.extend(cap)
            scalar_impacts.extend(2*j/np.sqrt(masses))
        else:
            pref = sqrt((j+1)*(j+2)*(j+3)*(j+4)/((j-3)*(j-2)*(j-1)*j))
            mix = pref*(eval_jacobi(j-4, 4, 4, z)*(2*x-q)/x**3) @ phi2.T
            vv = np.c_[np.zeros((len(x), 3*r)), mix, np.zeros((len(x), 2))]
            blocks.append(np.stack([diag(j, False), diag(j, True), vv], axis=1))
            block_caps.extend(cap)
            block_impacts.extend(2*j/np.sqrt(masses))

    if grid.tail:
        impacts = interval_grid([0., 15., 60., 500.], [12, 12, 20], factor, False)
        elastic = np.c_[jv(0, impacts[:, None]*system["p"]) @ phi.T,
                        np.zeros((len(impacts), 3*r+2))]
        cross = np.c_[np.zeros((len(impacts), 3*r)),
                      (jv(4, impacts[:, None]*system["p"]) * (2/q**2)) @ phi2.T,
                      np.zeros((len(impacts), 2))]
        blocks.append(np.stack([elastic, elastic, cross], axis=1))
        block_caps.extend(np.full(len(impacts), np.inf))
        block_impacts.extend(impacts)
    result = np.vstack(sc), np.concatenate(blocks), np.array(sc_caps), np.array(block_caps), dict(
        masses=len(masses), max_spin=max(spins), spin_count=len(spins),
        impact_count=len(impacts) if grid.tail else 0)
    if return_impacts:
        return (*result, np.array(scalar_impacts), np.array(block_impacts))
    return result
