"""Shared constants and exact helpers for the X21G audit.

Nothing here imports code from Track 21G. Audited numbers are read from the
byte-identical copies in audited_inputs/ (see audited_inputs/MANIFEST.tsv).
"""
from fractions import Fraction as Q
import json
from math import comb
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.set_int_max_str_digits(0)

BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
AUDITED = "f7c90c887a34bfe9329a38c5f0b914ca70c1e331"
GATE = "cca9bd430b0a8841b3c947cfb70ff25e59261efb"
TRACK = "exploratory/wave21_track21g_discriminating_island_observable_map"

# Frozen 21G model (design_gate.json): lambda = G M^2, E = p_min, S3-Beta22 on [4E^2, 1/4].
LAM = Q(1, 800)
E = Q(1, 100)
QA = 4 * E * E
QB = Q(1, 4)
PI_LO = Q(3141592653589793, 10**15)
PI_HI = Q(3141592653589794, 10**15)

T6 = (Q(309, 8192), Q(17, 16384), Q(3, 4096), Q(1, 16384))
NEARBY = {
    "reverse_T6": tuple(-c for c in T6),
    "negative_g0_eighth": (Q(-1, 8), Q(0), Q(0), Q(0)),
    "negative_g2_only": (Q(0), Q(-17, 16384), Q(0), Q(0)),
}


def read_json(rel):
    with (ROOT / rel).open() as fh:
        return json.load(fh)


def write_json(rel, value):
    path = ROOT / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as fh:
        fh.write(json.dumps(value, indent=2, allow_nan=False, sort_keys=True) + "\n")


def beta_moment(k, a=QA, b=QB):
    """Exact <q^k> for the normalized S3-Beta22 weight 30 t^2 (1-t)^2 dt, q=a+(b-a)t."""
    width = b - a
    return sum(comb(k, m) * a ** (k - m) * width ** m * Q(60, (m + 3) * (m + 4) * (m + 5))
               for m in range(k + 1))


def beta_l2(a=QA, b=QB):
    """Exact int w(q)^2 dq for the normalized S3-Beta22 weight: 900 B(5,5)/(b-a) = (10/7)/(b-a)."""
    return Q(10, 7) / (b - a)


def cf3_bare(a=QA, b=QB):
    """Bare cf3 pairing of (g0,g2,g3,g4): contacts evaluated at s=0, t=-q, u=q."""
    return (Q(1), 2 * beta_moment(2, a, b), Q(0), 4 * beta_moment(4, a, b))


def cf5_bare(a=QA, b=QB):
    """Bare cf5 pairing: coefficient of s^2 in each contact at t=-q, u=q-s."""
    return (Q(0), Q(2), beta_moment(1, a, b), 12 * beta_moment(2, a, b))


def dot(u, v):
    return sum(x * y for x, y in zip(u, v))


def fstr(x):
    return f"{x.numerator}/{x.denominator}" if isinstance(x, Q) else str(x)
