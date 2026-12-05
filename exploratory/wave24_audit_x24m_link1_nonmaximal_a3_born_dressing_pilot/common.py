"""Shared constants and exact helpers for audit X24M (independent code; nothing imported from 24M).

Frozen convention (24E 1c9930b, re-used by 24M's design gate): t = -q is held fixed,
s = q/2 + z, u = q/2 - z, c = q/2, contour |z| = R = 1 - q/2.  The corrected map is
(s_B, t_B, u_B) = (t, s, u).  C1 is the full-circle moment oint z^-7 F dz/(2 pi i) smeared
with the signed weight P'''(v), P = v^5 (1 - v)^5, q = 1/2500 + (1/4 - 1/2500) v.
"""
from fractions import Fraction as Q
import json
import os
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"
# The repository holding the audited commits; reproduce.py points this at the real checkout when it
# reruns the scripts in a temporary copy of this folder.
REPO = Path(os.environ.get("X24M_REPO", str(ROOT.parent.parent)))
sys.set_int_max_str_digits(0)

BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
BRANCH = "research/wave24-audit-x24m-link1-nonmaximal-a3-born-dressing-pilot-2026-12-04"
BRANCH_24M = "research/wave24-track24m-link1-nonmaximal-a3-born-dressing-pilot-2026-12-04"
DIR_24M = "exploratory/wave24_track24m_link1_nonmaximal_a3_born_dressing_pilot"
C24M = {
    "gate": "7c62244ea380b5559ea871c77e7c34c47c6490bf",
    "controls": "6f24604b3a0a8cd57c2de96375289c6314a8ad7c",
    "results": "ecc82aaeee1cfec221a089a69f692d747ea6491e",
    "cpu": "6410ec9257241e49aaafc9964785c74d761d3fda",
}
C24E = "1c9930b47caa776eb90327209adfadf55d5d1a83"
DIR_24E = "exploratory/wave24_track24e_link1_one_loop_inclusion_island"
QUARANTINED = ("c3c4dca", "a0a5f68", "417c8be")
MIRROR = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/"
              "wave24-audit-x24m-link1-nonmaximal-a3-born-dressing-pilot-2026-12-04")

A_MIN = Q(1, 2500)
B_C1 = Q(1, 4)
LAMBDA_PIECES = {"P1": (Q(1, 1600), Q(1, 800)), "P2": (Q(1, 800), Q(1, 400)),
                 "P3": (Q(1, 400), Q(1, 200)), "P4": (Q(1, 200), Q(1, 100))}
L_WINDOW = (Q(-10), Q(-42587, 10000))            # ln E
ELL_WINDOW = (2 * L_WINDOW[0], 2 * L_WINDOW[1])  # ell = 2 ln E

LOAD_LIMIT = 16.0
JOB_CAP_S = 1800          # 30 core-minutes per job
BUDGET_S = 9000           # 2.5 core-hours, hard cap
PROBE2_S = 3600           # 1 core-hour for the dressed-contact probe
THREAD_ENV = {"OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "2",
              "TORCH_NUM_THREADS": "4", "ELAN_OFFLINE": "1", "PYTHONDONTWRITEBYTECODE": "1"}
FLINT_PY = ["uv", "run", "--isolated", "--no-project", "--with", "python-flint==0.9.0",
            "--with", "numpy", "--with", "mpmath", "python", "-I"]
LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"


def wait_load(limit=LOAD_LIMIT):
    """In-process light-load guard: back off while the 1-minute load average exceeds the limit."""
    waited = 0
    while os.getloadavg()[0] > limit:
        time.sleep(15)
        waited += 15
    return round(os.getloadavg()[0], 3), waited


def fstr(x):
    x = Q(x)
    return str(x.numerator) if x.denominator == 1 else f"{x.numerator}/{x.denominator}"


def dumps(obj):
    return json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n"


def write_json(rel, obj):
    path = ROOT / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(dumps(obj))
    return path


def read_json(rel):
    return json.loads((ROOT / rel).read_text())


# ------------------------------------------------------------------ smearing weight

def weight_poly_v():
    """Coefficients (index = power of v) of P'''(v), P = v^5 (1 - v)^5."""
    p = [Q(0)] * 11
    for j in range(6):
        p[5 + j] = Q((-1) ** j * binom(5, j))
    # i(i-1)(i-2) p_i multiplies v^(i-3); index k of the list is the power of v.
    return [Q(i * (i - 1) * (i - 2)) * p[i] for i in range(3, 11)], 0  # (coeffs, lowest power)


def weight_poly_q(a=A_MIN, b=B_C1):
    """W(q) with P'''(v) dv = W(q) dq, as a coefficient list in q (dv = dq / (b - a))."""
    coeffs, low = weight_poly_v()
    width = b - a
    out = [Q(0)] * (low + len(coeffs))
    for k, ck in enumerate(coeffs):
        power = low + k
        # v^power = ((q - a)/width)^power
        for j in range(power + 1):
            out[j] += ck * binom(power, j) * (-a) ** (power - j) / width ** power
    return [x / width for x in out]


def binom(n, k):
    from math import comb
    return comb(n, k)


def smear_monomial(n, a=A_MIN, b=B_C1):
    """Exact Phi[q^n] = int_0^1 P'''(v) (a + (b - a) v)^n dv."""
    coeffs, low = weight_poly_v()
    width = b - a
    total = Q(0)
    for k, ck in enumerate(coeffs):
        power = low + k
        for j in range(n + 1):
            total += ck * binom(n, j) * a ** (n - j) * width ** j * Q(1, power + j + 1)
    return total
