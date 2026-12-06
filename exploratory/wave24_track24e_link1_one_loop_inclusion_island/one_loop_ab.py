"""L1-c: rigorous A/B (log E) split of the one-loop source and contact dressings per row.

With l = 2 ln E and L_x = log(-x) - l, the N8 soft source and the 16C cut-matched
dressing are exactly affine in l (the l^2 terms carry s + t + u = 0):

  f1/lambda = f_A + l f_B,
    f_A = (1/pi) [u ls lt + t ls lu + s lt lu] / (s t u),
    f_B = (1/pi) [s ls + t lt + u lu] / (s t u);
  D[P] = D_A + l D_B,
    D_A = -(1/pi) [P/2 sum_x x lx^2 + sum_x x lx H_x[P]],
    D_B = (1/pi) [P sum_x x lx + sum_x x H_x[P]].

Each row moment is (1/pi) Re int over the upper half of |s - q/2| = 1 - q/2 of F(s) / s^k
(k = 1 for cf3, 3 for cf5), smeared with the normalized Beta(3,3) weight in q on [a, b].
Rigorous values are nested acb.integral enclosures (python-flint), with the 21G
branch conventions; a float Gauss-Legendre evaluation of the 16C formulas at two
IR scales is the independent cross-check of the split.
"""
import argparse
import math
import sys
import time

import numpy as np

import common24e as c
from flint import acb, arb, ctx, fmpq

from one_loop import h_channel  # vendored 21G (f7c90c8), exact wave data from 16C ircore

PARTS = ("A", "B")
NAMES = ("source",) + c.CONTACTS


def ball(x):
    x = c.Q(x)
    return arb(fmpq(x.numerator, x.denominator))


def _logs(s, q, analytic):
    i = acb(0, 1)
    pi = arb.pi()
    ls = (-i * s).log(analytic=analytic) - i * pi / 2
    lt = q.log(analytic=analytic)
    lu = (i * (q - s)).log(analytic=analytic) + i * pi / 2
    return ls, lt, lu


def integrand(name, part, s, q, analytic):
    """Per-lambda A or B part at (s, t = -q)."""
    pi = arb.pi()
    t = -q
    u = q - s
    ls, lt, lu = _logs(s, q, analytic)
    if name == "source":
        if part == "A":
            return (u * lt * ls + t * ls * lu + s * lt * lu) / (s * t * u) / pi
        return (s * ls + t * lt + u * lu) / (s * t * u) / pi
    k2 = s * s + t * t + u * u
    contact = {"g0": acb(1), "g2": k2, "g3": s * t * u, "g4": k2 * k2}[name]
    hs, ht, hu = h_channel(name, s, t, True), h_channel(name, t, s, False), h_channel(name, u, s, False)
    if part == "A":
        return -(contact * (s * ls**2 + t * lt**2 + u * lu**2) / 2
                 + s * ls * hs + t * lt * ht + u * lu * hu) / pi
    return (contact * (s * ls + t * lt + u * lu) + s * hs + t * ht + u * hu) / pi


def integrate(name, part, row, tol=1e-11):
    """Rigorous ball for the row moment of the named A or B part (per lambda)."""
    _, a, b, power = c.ROWS[row]
    qa, length = ball(a), ball(b - a)
    i = acb(0, 1)
    pi = arb.pi()

    def outer(y, outer_analytic):
        q = qa + length * y
        total = acb(0)
        for phase in (1, i):
            def inner(v, inner_analytic):
                rot = phase * (1 + i * v) / (1 - i * v)
                radius = (1 - q / 2) * rot
                s = q / 2 + radius
                return (2 * radius / (pi * (1 + v * v)) / s**power
                        * integrand(name, part, s, q, inner_analytic or outer_analytic))
            total += acb.integral(inner, 0, 1, abs_tol=tol, rel_tol=tol,
                                  eval_limit=2000, depth_limit=30)
        return 30 * y * y * (1 - y) ** 2 * total

    return acb.integral(outer, 0, 1, abs_tol=tol, rel_tol=tol,
                        eval_limit=4000, depth_limit=30).real


# ----------------------------------------------------------------- float cross-check

def _gl(edges, order):
    x, w = np.polynomial.legendre.leggauss(order)
    a, b = np.asarray(edges[:-1], float), np.asarray(edges[1:], float)
    mid, half = (a + b) / 2, (b - a) / 2
    return (mid[:, None] + half[:, None] * x).ravel(), (half[:, None] * w).ravel()


def float_moment(func, row, order=20):
    """(1/pi) Re int_0^pi F(s) r e^{i th} / s^k dth, Beta-smeared; func(s, t) is complex."""
    _, a, b, power = c.ROWS[row]
    th, wth = _gl(np.linspace(0.0, math.pi, 97), order)
    edges = [0.0, 1e-5, 1e-4, 1e-3, 1e-2, 0.03, 0.06, 0.1] + list(np.linspace(0.1, 1.0, 19)[1:])
    tt, wt = _gl(edges, order)
    q = float(a) + float(b - a) * tt
    wq = 30 * tt**2 * (1 - tt) ** 2 * wt
    r = 1 - q / 2
    s = q[:, None] / 2 + r[:, None] * np.exp(1j * th)[None, :]
    jac = r[:, None] * np.exp(1j * th)[None, :] * wth[None, :]
    vals = func(s, -q[:, None] + 0 * s) / s**power
    arc = np.real((vals * jac).sum(axis=1)) / math.pi
    return float(np.dot(arc, wq))


N8_COUNTS = {"scalars": 70, "weyl": 56, "vectors": 28, "gravitinos": 8}


def float_ab(row):
    """Independent check through 16C ircore at two IR scales: X(E) = X_A + 2 ln E X_B.

    The source here is the full N8 amplitude (soft + hard GR + N8 matter loops), so the
    comparison also re-tests the hard-term cancellation of n8_identity.py numerically."""
    from ircore import cut_matched, gr_one_loop_parts, matter_one_loop
    e1, e2 = 1e-2, 1e-3
    out = {}

    def src(E):
        def f(s, t):
            soft, hard = gr_one_loop_parts(s, t, E)
            return soft + hard + matter_one_loop(s, t, N8_COUNTS)
        return float_moment(f, row)

    def hard_plus_matter(s, t):
        _soft, hard = gr_one_loop_parts(s, t, 1e-2)
        return hard + matter_one_loop(s, t, N8_COUNTS)
    out["hard_plus_N8_matter"] = float_moment(hard_plus_matter, row)
    for name in NAMES:
        if name == "source":
            v1, v2 = src(e1), src(e2)
        else:
            v1 = float_moment(lambda s, t, n=name: cut_matched(n, s, t, e1), row)
            v2 = float_moment(lambda s, t, n=name: cut_matched(n, s, t, e2), row)
        l1, l2 = 2 * math.log(e1), 2 * math.log(e2)
        bpart = (v1 - v2) / (l1 - l2)
        out[name] = {"A": v1 - l1 * bpart, "B": bpart}
    return out


# ----------------------------------------------------------------- driver

PREC = 96
TOL = 1e-11
MAX_RADIUS = c.Q(1, 10**7)


def n8_identity_check():
    """Re-run the vendored 21G symbolic identity: pure-GR hard terms + N8 matter = 0."""
    import n8_identity  # vendor/21g
    return [str(v) for v in n8_identity.identity()]


def run(log=sys.stderr):
    ctx.prec = PREC
    assert ball(c.PI_LOW) < arb.pi() < ball(c.PI_HIGH)
    out = {"prec_bits": PREC, "tol": TOL, "rows": {}, "float_crosscheck": {},
           "conventions": "per lambda; X(l) = X_A + l X_B with l = 2 ln E; bounds outward-rounded to 1e-15"}
    cpu0 = time.process_time()
    for row in c.ROW_IDS:
        c.wait_for_load(log=log)
        flt = float_ab(row)
        out["float_crosscheck"][row] = flt
        rec = {}
        for name in NAMES:
            rec[name] = {}
            for part in PARTS:
                t0 = time.process_time()
                val = integrate(name, part, row, tol=TOL)
                if not val.is_finite() or val.rad() > float(MAX_RADIUS):
                    raise RuntimeError(f"enclosure too wide: {row} {name} {part} {val}")
                lo, hi = c.arb_bounds(val)
                ref = flt[name][part]
                rec[name][part] = {"lo": c.fstr(lo), "hi": c.fstr(hi), "mid": float(val.mid()),
                                   "radius": float(val.rad()), "float_check": ref,
                                   "float_diff": abs(float(val.mid()) - ref),
                                   "cpu_s": round(time.process_time() - t0, 2)}
                print(row, name, part, val, f"float {ref:.12g}", file=log, flush=True)
        out["rows"][row] = rec
    out["n8_identity"] = n8_identity_check()
    out["hard_plus_N8_matter_float"] = {r: out["float_crosscheck"][r]["hard_plus_N8_matter"]
                                        for r in c.ROW_IDS}
    out["max_float_diff"] = max(v[p]["float_diff"] for r in out["rows"].values()
                                for v in r.values() for p in PARTS)
    out["cpu_seconds"] = round(time.process_time() - cpu0, 1)
    return out


def load():
    """Rational enclosures {row: {name: {part: (lo, hi)}}} from the committed certificate."""
    data = c.read_json("certificates/one_loop_ab.json")
    return {row: {name: {p: (c.Q(v[p]["lo"]), c.Q(v[p]["hi"])) for p in PARTS}
                  for name, v in rec.items()} for row, rec in data["rows"].items()}


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.parse_args()
    res = run()
    c.write_json("certificates/one_loop_ab.json", res)
    print("max float diff", res["max_float_diff"], "cpu", res["cpu_seconds"], "n8", res["n8_identity"])
