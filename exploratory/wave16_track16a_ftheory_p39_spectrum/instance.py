"""The explicit P39 instance: integer coefficients for s1, s2, s3, s5, s6, s9.

Each s_i is a section of Kbar on P39: a combination of the 12 monomials
x^{<m,v>+1}, m in the dual polytope Delta_M.  Coefficients are drawn once from
a seeded generator (nonzero integers in [-5, 5]) and frozen in
data/instance_coefficients.json; this module regenerates and cross-checks them.
"""
from __future__ import annotations

import json
import random
from pathlib import Path

import p39_base as pb
import toric_core as tc

HERE = Path(__file__).resolve().parent
SEED = 20261203
NAMES = ["s1", "s2", "s3", "s5", "s6", "s9"]


def m_points():
    return sorted(pb.polytope_data()["M_points"])


def generate():
    rng = random.Random(SEED)
    pts = m_points()
    coeffs = {}
    for s in NAMES:
        row = []
        for _ in pts:
            c = 0
            while c == 0:
                c = rng.randint(-5, 5)
            row.append(c)
        coeffs[s] = row
    return {"seed": SEED, "M_points": [list(p) for p in pts], "coefficients": coeffs}


def load():
    p = HERE / "data" / "instance_coefficients.json"
    if not p.exists():
        d = generate()
        p.write_text(json.dumps(d, indent=1, allow_nan=False) + "\n")
    d = json.loads(p.read_text())
    assert d == generate(), "frozen instance differs from seeded regeneration"
    return d


def cox_exponents(m):
    """exponent vector of x^{<m,v_i>+1} in the Cox ring of P39"""
    return [tc.dot(m, v) + 1 for v in pb.RAYS]


def laurent_terms(name):
    """[(m, c)] so that s = sum c t^m on the torus."""
    d = load()
    return [(tuple(m), c) for m, c in zip(d["M_points"], d["coefficients"][name])]


if __name__ == "__main__":
    d = load()
    print(json.dumps(d))
