"""Deterministic verification sweep for the A1 tree kit (treekit.py)."""
from __future__ import annotations

import random

import mpmath as mp

import treekit as T

PAIRS = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
DPS = 60
EPS = "1e-28"


def factorization_sweep(amp4=None, alphabet="hg", fermion_only=False):
    """Compare <ij>[ji] M4 at <ij> or [ij] ~ 1e-28 against the exact three-point product.

    alphabet 'hg' is unit A1; alphabet 'hgf' with fermion_only=True is unit A3a (exactly
    two helicity-1/2 legs; four-fermion assignments are out of scope).
    """
    amp4 = amp4 or T.amp4
    mp.mp.dps = DPS
    eps = mp.mpf(EPS)
    n_checks = n_nonzero = 0
    worst = mp.mpf(0)
    nonzero_amps = set()
    assignments = T.all_assignments(alphabet, 2 if fermion_only else 4)
    if fermion_only:
        assignments = [x for x in assignments if "f" in x[0]]
    for a, (sp, hl) in enumerate(assignments):
        for b, (i, j) in enumerate(PAIRS):
            for c, kind in enumerate(("ang", "sq")):
                seed = 1000003 * a + 101 * b + c
                l, lt = T.kin_degenerate(random.Random(seed), i, j, kind, eps)
                lim = -T.mand(l, lt, i, j) * amp4(sp, hl, l, lt)  # <ij>[ji] = -s_ij here
                l0, lt0 = T.kin_degenerate(random.Random(seed), i, j, kind, mp.mpf(0))
                res = T.residue(sp, hl, l0, lt0, i, j, kind)
                n_checks += 1
                if abs(res) > mp.mpf("1e-20"):
                    n_nonzero += 1
                    nonzero_amps.add(("".join(sp), tuple(str(h) for h in hl)))
                scale = max(abs(res), abs(lim), mp.mpf(1))
                worst = max(worst, abs(lim - res) / scale)
    return {
        "n_assignments": len(assignments),
        "n_channel_checks": n_checks,
        "n_nonzero_residues": n_nonzero,
        "n_nonzero_amplitudes": len(nonzero_amps),
        "max_rel_residue_error": float(worst),
    }


def forward_sweep(amp4=None):
    """Elastic helicity-preserving forward limits, normalised by s^2/(-t) (kappa/2 = 1)."""
    amp4 = amp4 or T.amp4
    mp.mp.dps = DPS
    out = {}
    l, lt = T.physical_kinematics(mp.mpf(1), mp.mpf("1e-12"))
    s, t = T.mand(l, lt, 0, 1), T.mand(l, lt, 0, 2)
    for sp in ("hhhh", "gggg", "ghgh", "hghg"):
        spl = list(sp)
        for flip in (1, -1):
            hl = [-flip * T.HEL[spl[0]][0], -T.HEL[spl[1]][0],
                  flip * T.HEL[spl[2]][0], T.HEL[spl[3]][0]]
            r = amp4(spl, hl, l, lt) * (-t) / s ** 2
            out[f"{sp}:{'+' if flip == 1 else '-'}"] = [float(mp.re(r)), float(mp.im(r))]
    return out


def zero_classification():
    """Assignments with amp4 identically zero must have zero residue in every channel."""
    rep = factorization_sweep()
    return rep["n_nonzero_amplitudes"]


def fermion_forward_sweep():
    """Elastic helicity-preserving forward limits with one helicity-1/2 leg pair.

    Returns, per configuration, M (-t)/s^2 times the in-state phase i^(2 h_in) of the
    crossed incoming fermion (h_in its physical incoming helicity).  One uniform phase rule
    must make every entry +1 (universal attraction); the raw modulus must be 1.
    """
    mp.mp.dps = DPS
    out = {}
    l, lt = T.physical_kinematics(mp.mpf(1), mp.mpf("1e-12"))
    s, t = T.mand(l, lt, 0, 1), T.mand(l, lt, 0, 2)
    for sp in ("fhfh", "hfhf", "fgfg", "gfgf"):
        spl = list(sp)
        fi = spl.index("f")
        for f1 in (1, -1):
            for f2 in (1, -1):
                hl = [-f1 * T.HEL[spl[0]][0], -f2 * T.HEL[spl[1]][0],
                      f1 * T.HEL[spl[2]][0], f2 * T.HEL[spl[3]][0]]
                h_in = -hl[fi]
                r = T.amp4(spl, hl, l, lt) * (-t) / s ** 2 * mp.mpc(0, 1) ** int(2 * h_in)
                key = f"{sp}:{'+' if f1 == 1 else '-'}{'+' if f2 == 1 else '-'}"
                out[key] = [float(mp.re(r)), float(mp.im(r))]
    return out
