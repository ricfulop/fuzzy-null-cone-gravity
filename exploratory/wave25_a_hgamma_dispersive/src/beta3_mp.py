"""A3b G0b: multiprecision A1b-4 gamma gamma h vertices (minimal and beta W F F) on complex 3-point kinematics.

Derived from src/beta_amplitude_map.py (A1b-4) by declared substitutions only, as for the engine (D42): object dtype,
mpmath trig, and eta^{-1} -> eta (exact for diag(1,-1,-1,-1)). A 3-point amplitude is V^{mu nu}(k_a, e_a, k_b, e_b)
contracted with the graviton polarization e_{mu nu} (lower), k incoming = -p (all-outgoing spinors), photon e upper.
"""
from __future__ import annotations

import os
import types

import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "beta_amplitude_map.py")
SUBS = [("dtype=complex", "dtype=object"), ("np.linalg.inv(ETA)", "ETA"), ("import math\n", "import mpmath as mp\n"),
        ("math.", "mp.")]


def build():
    with open(SRC) as f:
        text = f.read()
    for old, new in SUBS:
        if old not in text:
            raise ValueError(f"substitution anchor missing: {old!r}")
        text = text.replace(old, new)
    mod = types.ModuleType("beta_amplitude_map_mp")
    exec(compile(text, SRC + " [mp]", "exec"), mod.__dict__)
    return mod, text


def ang(x, y):
    return x[0] * y[1] - x[1] * y[0]


def vec(l, lt):
    P = [[l[a] * lt[b] for b in range(2)] for a in range(2)]
    return [(P[0][0] + P[1][1]) / 2, (P[0][1] + P[1][0]) / 2, (P[1][0] - P[0][1]) / (2 * mp.mpc(0, 1)),
            (P[0][0] - P[1][1]) / 2]


def pol(l, lt, hel, ref):
    """contact_basis convention (no 1/sqrt 2), contravariant."""
    mu, mut = ref
    if hel < 0:
        return [c / ang(lt, mut) for c in vec(l, mut)]
    return [c / ang(mu, l) for c in vec(mu, lt)]


def amp3(mod, which, hels, l, lt, ref):
    """gamma(1) gamma(2) h(3), all outgoing; which = 'min' or 'beta'; graviton helicity hels[2] = +-2."""
    ETA = mod.ETA
    ka, kb = [-np.array(vec(l[i], lt[i]), dtype=object) for i in (0, 1)]
    ea, eb = [np.array(pol(l[i], lt[i], hels[i], ref), dtype=object) for i in (0, 1)]
    v = np.array(pol(l[2], lt[2], hels[2] // 2, ref), dtype=object)
    vl = ETA @ v
    eh = np.outer(vl, vl)
    V = (mod.v_min if which == "min" else mod.v_beta)(ka, ea, kb, eb)
    return np.einsum("mn,mn->", V, eh)


def kin3(rng, kind):
    """Complex 3-point kinematics. kind 'sq': angles vanish (lam_i = a_i lam0), squares generic;
    kind 'ang': squares vanish."""
    def c():
        return mp.mpc(rng.randint(-9, 9) or 1, rng.randint(-9, 9))
    l0, lt0 = [c(), c()], [c(), c()]
    a = [c(), c(), c()]
    if kind == "sq":
        lt1, lt2 = [c(), c()], [c(), c()]
        lt3 = [-(a[0] * lt1[k] + a[1] * lt2[k]) / a[2] for k in range(2)]
        return [[a[i] * x for x in l0] for i in range(3)], [lt1, lt2, lt3]
    l1, l2 = [c(), c()], [c(), c()]
    l3 = [-(a[0] * l1[k] + a[1] * l2[k]) / a[2] for k in range(2)]
    return [l1, l2, l3], [[a[i] * x for x in lt0] for i in range(3)]
