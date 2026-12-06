"""Shared constants, exact helpers, the archived 24E affine row model and the light-load guard.

Conventions (inherited from 24E, commit 1c9930b, and its vendored 16C ircore):
  * s joins the equal-helicity legs, t = -q is held fixed and u = q - s; BKZ's labels map as
    t_B -> s, s_B -> t, u_B -> u (16C gr_one_loop_parts docstring).
  * f is the MHV amplitude with the spinor factor and 8 pi G stripped; M_gap = 1, lambda = G M_gap^2.
  * Row moments: cf3 = oint f(s, -q)/s ds/(2 pi i), cf5 = oint f(s, -q)/s^3 ds/(2 pi i) on the circle
    |s - q/2| = 1 - q/2, smeared with the normalized Beta(3,3) weight in q on [1/2500, b].
"""
from fractions import Fraction as Q
import hashlib
import json
from math import ceil, comb, floor
import os
from pathlib import Path
import resource
import signal
import sys
import time

ROOT = Path(__file__).resolve().parent
sys.set_int_max_str_digits(0)

BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
C24E = "1c9930b47caa776eb90327209adfadf55d5d1a83"
C24H = "76e0353ab1bd88a52c881b0d0e2150e3997af03d"
CX24E = "ebd577c5579168e6c66bfb5fcd17f14403fc872f"
CX24H = "77f7b57f1c6ca262bd46a13b1e564e9f2733cd3b"
DIR24E = "exploratory/wave24_track24e_link1_one_loop_inclusion_island"
DIR24H = "exploratory/wave24_track24h_link1_l1g_pilot_and_c5_contract"
DIRX24E = "exploratory/wave24_audit_x24e_link1_one_loop_inclusion_island"
DIRX24H = "exploratory/wave24_audit_x24h_link1_l1g_pilot_and_c5_contract"

CONTACTS = ("g0", "g2", "g3", "g4")
A_MIN = Q(1, 2500)
ROWS = {  # id: (moment, a, b, kernel power k in oint f / s^k)
    "R1": ("cf3", A_MIN, Q(1, 4), 1),
    "R2": ("cf3", A_MIN, Q(1, 16), 1),
    "R3": ("cf5", A_MIN, Q(1, 4), 3),
    "R4": ("cf5", A_MIN, Q(1, 16), 3),
}
ROW_IDS = tuple(ROWS)
LAMBDA_PIECES = ((Q(1, 1600), Q(1, 800)), (Q(1, 800), Q(1, 400)),
                 (Q(1, 400), Q(1, 200)), (Q(1, 200), Q(1, 100)))
PIECE_IDS = ("P1", "P2", "P3", "P4")
L_WINDOW = (Q(-10), Q(-42587, 10000))          # L = ln E
ELL_WINDOW = (2 * L_WINDOW[0], 2 * L_WINDOW[1])  # l = 2 ln E

MARGIN = Q(100, 10**10)   # design-gate margin rule: factor 100 x tolerance 1e-10
LOAD_LIMIT = 16.0
JOB_CPU_CAP_S = 1800      # 30 core-minutes per job (two threads at most)
BUDGET_S = {"A": 900, "B": 3600, "C": 900, "total": 7200}

INPUT_SHA = {
    "inputs/24e/one_loop_ab.json": "1adc9a1141d1537e6830ca6ea884fd1c66f9c3f5981ec799ad859bbdba6bfbff",
    "inputs/24e/inner_box.json": "0a13204ec302b20802372efc7a8d97944fd47b6ed344bf434135d173e656d5b2",
    "inputs/24e/support.json": "fe59f1618527e4f55eb76f61fb153b774b6a6059b76a10629251cb0265dda6cb",
}


# ------------------------------------------------------------------ exact helpers

def fstr(x):
    x = Q(x)
    return f"{x.numerator}/{x.denominator}" if x.denominator != 1 else str(x.numerator)


def round_up(x, digits=10**12):
    return Q(ceil(Q(x) * digits), digits)


def round_down(x, digits=10**12):
    return Q(floor(Q(x) * digits), digits)


def beta_moment(k, a, b):
    """Exact <q^k> for the normalized weight 30 t^2 (1-t)^2 dt, q = a + (b - a) t."""
    width = b - a
    return sum(comb(k, m) * a ** (k - m) * width ** m * Q(60, (m + 3) * (m + 4) * (m + 5))
               for m in range(k + 1))


def bare_columns(row):
    """Tree contact columns (24E): residue at s = 0 of P(s, t = -q)/s^k, smeared."""
    moment, a, b, _ = ROWS[row]
    if moment == "cf3":
        return (Q(1), 2 * beta_moment(2, a, b), Q(0), 4 * beta_moment(4, a, b))
    return (Q(0), Q(2), beta_moment(1, a, b), 12 * beta_moment(2, a, b))


def sha256_bytes(data):
    return hashlib.sha256(data).hexdigest()


def sha256_file(rel):
    return sha256_bytes((ROOT / rel).read_bytes())


def reject_constant(value):
    raise ValueError(f"non-JSON constant {value}")


def read_json(rel):
    return json.loads((ROOT / rel).read_text(), parse_constant=reject_constant)


def dumps(value):
    return json.dumps(value, indent=2, allow_nan=False, sort_keys=True) + "\n"


def write_json(rel, value):
    path = ROOT / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(dumps(value))
    return path


class I:
    """Closed rational interval."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        self.lo = Q(lo)
        self.hi = Q(lo) if hi is None else Q(hi)
        if self.lo > self.hi:
            raise ValueError("reversed interval")

    def __add__(self, o):
        o = o if isinstance(o, I) else I(o)
        return I(self.lo + o.lo, self.hi + o.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, o):
        return self + (-(o if isinstance(o, I) else I(o)))

    def __rsub__(self, o):
        return I(o) - self

    def __mul__(self, o):
        o = o if isinstance(o, I) else I(o)
        p = (self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi)
        return I(min(p), max(p))

    __rmul__ = __mul__

    def mag(self):
        return max(abs(self.lo), abs(self.hi))

    def mig(self):
        return Q(0) if self.lo <= 0 <= self.hi else min(abs(self.lo), abs(self.hi))

    def contains(self, x):
        return self.lo <= Q(x) <= self.hi

    def pair(self):
        return [fstr(self.lo), fstr(self.hi)]


# ------------------------------------------------------------------ archived 24E model

def verified_inputs():
    for rel, digest in INPUT_SHA.items():
        if sha256_file(rel) != digest:
            raise ValueError(f"archived input digest mismatch: {rel}")
    return True


def load_model():
    """{row: {SA, SB, C0, DA, DB}} as rational intervals, from the pinned 24E certificate."""
    verified_inputs()
    rows = read_json("inputs/24e/one_loop_ab.json")["rows"]
    model = {}
    for r in ROW_IDS:
        e = rows[r]

        def enc(name, part):
            return I(Q(e[name][part]["lo"]), Q(e[name][part]["hi"]))
        model[r] = {"SA": enc("source", "A"), "SB": enc("source", "B"),
                    "C0": [I(v) for v in bare_columns(r)],
                    "DA": [enc(g, "A") for g in CONTACTS], "DB": [enc(g, "B") for g in CONTACTS]}
    return model


def load_support():
    data = read_json("inputs/24e/support.json")["rows"]
    return {r: Q(data[r]["N_upper"]) for r in ROW_IDS}


def load_inner_r():
    return {r: Q(v) for r, v in zip(ROW_IDS, read_json("inputs/24e/inner_box.json")["r"])}


def source(model, row, lam, ell):
    e = model[row]
    return lam * (e["SA"] + ell * e["SB"])


def column(model, row, k, lam, ell):
    e = model[row]
    return e["C0"][k] + lam * (e["DA"][k] + ell * e["DB"][k])


# ------------------------------------------------------------------ light-load guard

THREAD_ENV = {"OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "2",
              "TORCH_NUM_THREADS": "4", "ELAN_OFFLINE": "1", "PYTHONDONTWRITEBYTECODE": "1"}


def set_thread_env():
    for k, v in THREAD_ENV.items():
        os.environ[k] = v


def wait_for_load(limit=LOAD_LIMIT, poll=20, log=sys.stderr):
    """Back off (inside this process) while the 1-minute load average exceeds the limit."""
    waited = 0
    while os.getloadavg()[0] > limit:
        if waited % 300 == 0:
            print(f"[guard] 1-min load {os.getloadavg()[0]:.1f} > {limit}; waiting", file=log, flush=True)
        time.sleep(poll)
        waited += poll
    return waited


class JobCapExceeded(RuntimeError):
    pass


def _cap_handler(signum, frame):
    raise JobCapExceeded("job exceeded its 30 core-minute CPU cap")


def cpu_now():
    r = resource.getrusage(resource.RUSAGE_SELF)
    return r.ru_utime + r.ru_stime


def guarded(part, name, func, *args, **kwargs):
    """Run one compute job: load check first, CPU cap via ITIMER_PROF, ledger entry after."""
    set_thread_env()
    load0 = os.getloadavg()[0]
    waited = wait_for_load()
    load1 = os.getloadavg()[0]
    signal.signal(signal.SIGPROF, _cap_handler)
    signal.setitimer(signal.ITIMER_PROF, JOB_CPU_CAP_S)
    cpu0, wall0 = cpu_now(), time.time()
    try:
        out = func(*args, **kwargs)
    finally:
        signal.setitimer(signal.ITIMER_PROF, 0)
    entry = {"part": part, "job": name, "cpu_s": round(cpu_now() - cpu0, 2),
             "wall_s": round(time.time() - wall0, 2), "load_1min_first_check": round(load0, 2),
             "load_1min_at_start": round(load1, 2), "waited_s": waited, "threads_cap": 2}
    ledger_add(entry)
    return out


LEDGER = "results/cpu_ledger.json"


def ledger_add(entry):
    path = ROOT / LEDGER
    data = json.loads(path.read_text()) if path.exists() else {"entries": []}
    data["entries"] = [e for e in data["entries"] if e["job"] != entry["job"]] + [entry]
    totals = {}
    for e in data["entries"]:
        totals[e["part"]] = round(totals.get(e["part"], 0) + e["cpu_s"], 2)
    data["totals_cpu_s"] = totals
    data["total_cpu_s"] = round(sum(totals.values()), 2)
    data["budget_cpu_s"] = BUDGET_S
    write_json(LEDGER, data)
