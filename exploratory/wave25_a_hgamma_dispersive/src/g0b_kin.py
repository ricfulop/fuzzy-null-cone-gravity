"""A3b G0b: engine externals from exact complex spinor kinematics (all outgoing), for residues at complex poles.

Momenta and polarizations come from src/contact_basis (exact Gaussian rationals; polarization without the 1/sqrt 2,
reference spinors explicit) and are converted to mpmath. The engine takes incoming momenta k = -p and lower-index
polarizations; a graviton of helicity +-2 uses e = v (x) v with v the helicity +-1 vector.
"""
from __future__ import annotations

import mpmath as mp
import numpy as np

import contact_basis as CB


def to_mp(q):
    q = CB._q(q)
    return mp.mpc(mp.mpf(q.a.numerator) / q.a.denominator, mp.mpf(q.b.numerator) / q.b.denominator)


def spinors_mp(lam, lt):
    return [[to_mp(x) for x in v] for v in lam], [[to_mp(x) for x in v] for v in lt]


def externals(species, hels, lam, lt, refs):
    ext = []
    for i, (sp, h) in enumerate(zip(species, hels)):
        p = [to_mp(c) for c in CB.momentum(lam[i], lt[i])]
        hv = h if sp == "g" else h // 2
        e = np.array([to_mp(c) * CB.ETA[m] for m, c in enumerate(CB.polarization(lam[i], lt[i], hv, refs[i]))],
                     dtype=object)
        if sp == "h":
            e = np.outer(e, e)
        ext.append((sp, -np.array(p, dtype=object), e))
    return ext


def default_refs(lam, lt):
    """Reference spinors: leg i uses leg (i + 1) mod 4 for both chiralities (any choice is gauge-equivalent)."""
    return [(lam[(i + 1) % 4], lt[(i + 1) % 4]) for i in range(4)]
