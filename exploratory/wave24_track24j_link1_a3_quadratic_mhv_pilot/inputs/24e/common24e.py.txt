"""Shared constants, exact helpers and the light-load guard for Track 24E.

Everything here mirrors design_gate.json (frozen at commit 1ac1d37); a test
checks that the two agree.
"""
from fractions import Fraction as Q
import json
from math import comb, ceil, floor
import os
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parent
sys.set_int_max_str_digits(0)
for sub in ("vendor/16c", "vendor/21g"):
    path = str(ROOT / sub)
    if path not in sys.path:
        sys.path.insert(0, path)

BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
GATE_COMMIT = "1ac1d37a5df92855b1167f199daa556f3080bcf9"
CONTACTS = ("g0", "g2", "g3", "g4")
MASS_POWERS = (6, 10, 12, 14)

A_MIN = Q(1, 2500)
ROWS = {  # id: (moment, a, b, kernel power on the low-energy side)
    "R1": ("cf3", A_MIN, Q(1, 4), 1),
    "R2": ("cf3", A_MIN, Q(1, 16), 1),
    "R3": ("cf5", A_MIN, Q(1, 4), 3),
    "R4": ("cf5", A_MIN, Q(1, 16), 3),
}
ROW_IDS = tuple(ROWS)

LAMBDA_PIECES = ((Q(1, 1600), Q(1, 800)), (Q(1, 800), Q(1, 400)),
                 (Q(1, 400), Q(1, 200)), (Q(1, 200), Q(1, 100)))
L_WINDOW = (Q(-10), Q(-42587, 10000))         # L = ln E
ELL_WINDOW = (2 * L_WINDOW[0], 2 * L_WINDOW[1])  # l = 2 ln E

PI_LOW = Q(3141592653589793, 10**15)
PI_HIGH = Q(3141592653589794, 10**15)
LN2_LOW = Q(6931471805599453, 10**16)
LN2_HIGH = Q(6931471805599454, 10**16)

T6 = (Q(309, 8192), Q(17, 16384), Q(3, 4096), Q(1, 16384))

LOAD_LIMIT = 16.0


def wait_for_load(limit=LOAD_LIMIT, poll=20, log=None):
    """Light-load rule: block until the 1-minute load average is at most `limit`."""
    waited = 0
    while os.getloadavg()[0] > limit:
        if log is not None and waited % 300 == 0:
            print(f"[load guard] 1-min load {os.getloadavg()[0]:.1f} > {limit}; waiting", file=log,
                  flush=True)
        time.sleep(poll)
        waited += poll
    return waited


def write_json(rel, value):
    path = ROOT / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(value, indent=2, allow_nan=False, sort_keys=True) + "\n"
    path.write_text(text)
    return path


def read_json(rel):
    return json.loads((ROOT / rel).read_text())


def fstr(x):
    x = Q(x)
    return f"{x.numerator}/{x.denominator}" if x.denominator != 1 else str(x.numerator)


def qparse(s):
    return Q(s)


def beta_moment(k, a, b):
    """Exact <q^k> for the normalized weight 30 t^2 (1-t)^2 dt, q = a + (b-a) t."""
    width = b - a
    return sum(comb(k, m) * a ** (k - m) * width ** m * Q(60, (m + 3) * (m + 4) * (m + 5))
               for m in range(k + 1))


def bare_columns(row):
    """Tree contact columns: residue at s = 0 of P(s, t=-q) / s^k, smeared."""
    moment, a, b, _ = ROWS[row]
    if moment == "cf3":
        return (Q(1), 2 * beta_moment(2, a, b), Q(0), 4 * beta_moment(4, a, b))
    return (Q(0), Q(2), beta_moment(1, a, b), 12 * beta_moment(2, a, b))


def round_up(x, digits=10**12):
    return Q(ceil(Q(x) * digits), digits)


def round_down(x, digits=10**12):
    return Q(floor(Q(x) * digits), digits)


def arb_bounds(value, digits=10**15):
    """Outward rational bounds [lo, hi] of an arb ball."""
    def endpoint(v):
        m, e = v.man_exp()
        return Q(int(m)) * Q(2) ** int(e)
    return round_down(endpoint(value.lower()), digits), round_up(endpoint(value.upper()), digits)


def mat_inv(m):
    """Exact inverse of a small rational matrix (Gauss-Jordan)."""
    n = len(m)
    a = [[Q(v) for v in row] + [Q(int(i == j)) for j in range(n)] for i, row in enumerate(m)]
    for c in range(n):
        p = next(r for r in range(c, n) if a[r][c] != 0)
        a[c], a[p] = a[p], a[c]
        piv = a[c][c]
        a[c] = [v / piv for v in a[c]]
        for r in range(n):
            if r != c and a[r][c] != 0:
                f = a[r][c]
                a[r] = [x - f * y for x, y in zip(a[r], a[c])]
    return [row[n:] for row in a]


def mat_det(m):
    n = len(m)
    a = [[Q(v) for v in row] for row in m]
    det = Q(1)
    for c in range(n):
        p = next((r for r in range(c, n) if a[r][c] != 0), None)
        if p is None:
            return Q(0)
        if p != c:
            a[c], a[p] = a[p], a[c]
            det = -det
        det *= a[c][c]
        for r in range(c + 1, n):
            f = a[r][c] / a[c][c]
            a[r] = [x - f * y for x, y in zip(a[r], a[c])]
    return det
