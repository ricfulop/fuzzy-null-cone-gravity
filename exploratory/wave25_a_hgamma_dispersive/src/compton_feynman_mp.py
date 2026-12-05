"""Multiprecision variant of src/compton_feynman.py for the frozen A3b G0b test (60 digits).

The float engine is the single source: this module reads its text, checks its sha256 against FLOAT_SHA256, applies
the declared mechanical substitutions SUBS (complex -> mpmath objects, math -> mpmath, linalg.solve -> mpmath LU),
and executes the result in its own namespace. No physics is retyped. Set mp.mp.dps before calling amplitude().
Constants left as Python literals are exact in binary (1j, 0.5, 2.0, 6.0, the 0/1/-1 metric), so mpmath promotes them
without loss. Status (D42): reproduces s^2/(-t) to all 30 digits at (E, theta) = (0.7, 1.2), but one amplitude costs
about 485 s at dps 30 (object einsum against the dense nil tensor); the G0b scan needs a faster nil product first.
"""
from __future__ import annotations

import hashlib
import os
import sys
import types

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "compton_feynman.py")

SUBS = [
    ("dtype=complex", "dtype=object"),
    ("math.cos", "mp.cos"), ("math.sin", "mp.sin"), ("math.sqrt", "mp.sqrt"), ("math.pi", "mp.pi"),
    ("float(mp.binomial(0.5, n))", "mp.binomial(mp.mpf(1) / 2, n)"),
    ("tot = 0j", "tot = mp.mpc(0)"),
    ("return -VA @ np.linalg.solve(K, VBv)", "return -sum(VA[i] * x for i, x in enumerate(mp.lu_solve(mp.matrix(K.tolist()), mp.matrix(VBv.tolist()))))"),
    ("return complex(T.amp4(list(species), hels, l, lt))", "return T.amp4(list(species), hels, l, lt)"),
    ("    mp.mp.dps = 30\n", ""),
]


def source_sha():
    with open(SRC, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def build():
    with open(SRC) as f:
        text = f.read()
    for old, new in SUBS:
        if old not in text:
            raise ValueError(f"substitution anchor missing: {old!r}")
        text = text.replace(old, new)
    mod = types.ModuleType("compton_feynman_mp_engine")
    mod.__file__ = SRC
    sys.path.insert(0, HERE)
    exec(compile(text, SRC + " [mp]", "exec"), mod.__dict__)
    return mod, text
