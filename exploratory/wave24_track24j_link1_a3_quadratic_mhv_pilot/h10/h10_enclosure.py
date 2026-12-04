"""Part A, gate G0: rigorous enclosure of the pure-GR F35 hard remainder in each frozen row.

Row moment (24E convention): H_f = int_0^1 30 t^2 (1-t)^2 (1/pi) Re int_0^pi F(s) r e^{i th} / s^k dth dt,
q = a + (b - a) t, r = 1 - q/2, s = q/2 + r e^{i th}, F = hard/(2 pi) per lambda with (16C, BKZ F35)
  hard = P8/t_B^8 (L^2 + pi^2) + (s_B - u_B) P4a/(30 t_B^7) L + P4b/(180 t_B^6),
  s_B = -q, t_B = s, u_B = q - s, L = log(-s_B) - log(-u_B) = log q - log(s - q).
Certificate: the (t, th) square is cut into dyadic cells; on each cell the integrand is evaluated
once with arb/acb balls covering the whole cell, so its real part encloses every value there and
the cell integral lies in [Re lower, Re upper] x area / pi. The branch of log(s - q) on the upper
arc (Im(s - q) >= 0) is evaluated as log(-i (s - q)) + i pi/2, which never meets the principal cut.
Primary kernel k = 1 (cf3), 3 (cf5); diagnostic kernel k + 2 (24H / X24H convention).
Origin test: X_f(l) = S_A + l S_B + H_f; slack = r_f/lambda_hi - lambda_hi |X_f(l)| at l = l_lo, l_hi
(the maximum of |lambda X| over a piece sits at lambda_hi and at an end of l by convexity).
"""
from fractions import Fraction as Q
import math
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import common24j as c  # noqa: E402

from flint import acb, arb, ctx, fmpq  # noqa: E402

P8 = (4, 14, 28, 35, 28, 14, 4)
P4A = (261, 809, 1126, 809, 261)
P4B = (1682, 5303, 7422, 5303, 1682)
PREC = 80


def ball_q(x):
    x = Q(x)
    return arb(fmpq(x.numerator, x.denominator))


def homog(coeffs, s, u):
    n = len(coeffs) - 1
    return sum(cf * s ** (n - i) * u ** i for i, cf in enumerate(coeffs))


def hard_acb(s, q):
    i = acb(0, 1)
    pi = arb.pi()
    sB, tB, uB = -q, s, q - s
    L = acb(q.log()) - ((-i) * (s - q)).log() - i * pi / 2
    return (homog(P8, sB, uB) / tB ** 8 * (L * L + pi * pi)
            + (sB - uB) * homog(P4A, sB, uB) / (30 * tB ** 7) * L
            + homog(P4B, sB, uB) / (180 * tB ** 6)) / (2 * pi)


def arb_endpoints(x):
    def ep(v):
        m, e = v.man_exp()
        return Q(int(m)) * Q(2) ** int(e)
    return ep(x.lower()), ep(x.upper())


def _cell_value(A, W, power, t0, t1, u0, u1):
    i = acb(0, 1)
    t = arb(fmpq((t0 + t1).numerator, (t0 + t1).denominator) / 2,
            fmpq((t1 - t0).numerator, (t1 - t0).denominator) / 2)
    w = 30 * t * t * (1 - t) * (1 - t)
    q = A + W * t
    r = 1 - q / 2
    th = arb.pi() * arb(fmpq((u0 + u1).numerator, (u0 + u1).denominator) / 2,
                        fmpq((u1 - u0).numerator, (u1 - u0).denominator) / 2)
    e = (i * th).exp()
    s = q / 2 + r * e
    return w * hard_acb(s, q) * r * e / s ** power


def cell_enclosure(row, power, nt, nu, tol=None, max_cells=2000000):
    """Exact rational [lo, hi] enclosing H_f with kernel s^-power. Start from nt x nu dyadic cells
    of the unit square (t, u = theta/pi); bisect a cell (longer side first) until its ball is
    finite (and, if tol is given, the width of its real part is at most tol). The sums are rigorous
    for any width: plain ball evaluation overestimates by roughly the ratio of the three F35 terms to
    their sum (about 10), so the enclosure is wide but valid. The cell integral of Re(G)/pi is
    Re(G) * dt * du."""
    _, a, b, _ = c.ROWS[row]
    A, W = ball_q(a), ball_q(b - a)
    lo_sum, hi_sum, abs_sum = Q(0), Q(0), Q(0)
    stack = [(Q(it, nt), Q(it + 1, nt), Q(iu, nu), Q(iu + 1, nu)) for it in range(nt) for iu in range(nu)]
    done = 0
    while stack:
        t0, t1, u0, u1 = stack.pop()
        val = _cell_value(A, W, power, t0, t1, u0, u1)
        ok = val.is_finite()
        if ok:
            lo, hi = arb_endpoints(val.real)
            ok = tol is None or hi - lo <= tol
        if not ok:
            if t1 - t0 >= u1 - u0:
                m = (t0 + t1) / 2
                stack += [(t0, m, u0, u1), (m, t1, u0, u1)]
            else:
                m = (u0 + u1) / 2
                stack += [(t0, t1, u0, m), (t0, t1, m, u1)]
            if len(stack) + done > max_cells:
                raise ArithmeticError(f"refinement did not converge for {row}")
            continue
        area = (t1 - t0) * (u1 - u0)
        lo_sum += lo * area
        hi_sum += hi * area
        abs_sum += max(abs(lo), abs(hi)) * area
        done += 1
    return lo_sum, hi_sum, abs_sum, done


def float_moment(row, power, nq=64, nth=256):
    """Independent float Gauss-Legendre value (signed and |.| integrals), X24H-style splitting."""
    from numpy.polynomial.legendre import leggauss
    _, a, b, _ = c.ROWS[row]
    a, b = float(a), float(b)
    xq, wq = leggauss(nq)
    xt, wt = leggauss(nth)
    edges = np.array([0, .001, .01, .05, .2, .5, 1])
    theta = np.pi * (xt + 1) / 2
    wtheta = wt * np.pi / 2
    signed = absolute = 0.0
    for lo, hi in zip(edges[:-1], edges[1:]):
        x = lo + (hi - lo) * (xq + 1) / 2
        wx = wq * (hi - lo) / 2 * 30 * x ** 2 * (1 - x) ** 2
        q = (a + (b - a) * x)[:, None]
        r = 1 - q / 2
        e = np.exp(1j * theta)[None, :]
        s = q / 2 + r * e
        sB, tB, uB = -q + 0 * s, s, q - s
        L = np.log(q) - np.log(s - q)
        hard = (homog(P8, sB, uB) / tB ** 8 * (L * L + np.pi ** 2)
                + (sB - uB) * homog(P4A, sB, uB) / (30 * tB ** 7) * L
                + homog(P4B, sB, uB) / (180 * tB ** 6)) / (2 * np.pi)
        vals = hard * r * e / s ** power
        signed += float(np.sum(wx[:, None] * wtheta[None, :] * vals.real)) / np.pi
        absolute += float(np.sum(wx[:, None] * wtheta[None, :] * np.abs(vals))) / np.pi
    return signed, absolute


def origin_slacks(H):
    model = c.load_model()
    r = c.load_inner_r()
    out = {}
    for pid, (lam_lo, lam_hi) in zip(c.PIECE_IDS, c.LAMBDA_PIECES):
        rows = {}
        for f in c.ROW_IDS:
            Hf = c.I(*H[f])
            worst = Q(0)
            for ell in c.ELL_WINDOW:
                X = model[f]["SA"] + c.I(ell) * model[f]["SB"] + Hf
                worst = max(worst, lam_hi * X.mag())
            rows[f] = {"inner_radius": c.fstr(r[f] / lam_hi), "max_origin_target": c.fstr(c.round_up(worst, 10**9)),
                       "slack_lower": c.fstr(c.round_down(r[f] / lam_hi - worst, 10**9))}
        out[pid] = {"rows": rows, "min_slack": min((v["slack_lower"] for v in rows.values()), key=Q),
                    "lambda": [c.fstr(lam_lo), c.fstr(lam_hi)]}
    return out


def admissible_hard(model=None):
    """X24H-style admissible |H| per piece: (r_f/lambda_hi^2 - max_l |S|), min over rows (diagnostic)."""
    model = model or c.load_model()
    r = c.load_inner_r()
    out = {}
    for pid, (_, lam_hi) in zip(c.PIECE_IDS, c.LAMBDA_PIECES):
        vals = []
        for f in c.ROW_IDS:
            smax = max((model[f]["SA"] + c.I(ell) * model[f]["SB"]).mag() for ell in c.ELL_WINDOW)
            vals.append(r[f] / lam_hi ** 2 - smax)
        out[pid] = float(min(vals))
    return out


def run(nt=256, nu=2048):
    ctx.prec = PREC
    enc, diag, flt = {}, {}, {}
    for f in c.ROW_IDS:
        k = c.ROWS[f][3]
        out = {}
        for label, power in (("primary", k), ("diagnostic", k + 2)):
            lo, hi, ab, cells = cell_enclosure(f, power, nt, nu)
            out[label] = {"lo": c.fstr(c.round_down(lo, 10**12)), "hi": c.fstr(c.round_up(hi, 10**12)),
                          "width": float(hi - lo), "abs_integral_upper": float(ab), "kernel_power": power,
                          "cells": cells}
        enc[f], diag[f] = out["primary"], out["diagnostic"]
        s1, a1 = float_moment(f, k)
        s2, a2 = float_moment(f, k + 2)
        flt[f] = {"primary_signed": s1, "primary_abs": a1, "diagnostic_signed": s2, "diagnostic_abs": a2,
                  "primary_inside_enclosure": Q(enc[f]["lo"]) <= Q(s1) <= Q(enc[f]["hi"]),
                  "diagnostic_inside_enclosure": Q(diag[f]["lo"]) <= Q(s2) <= Q(diag[f]["hi"])}
        print(f, enc[f]["lo"], enc[f]["hi"], s1, "| diag", s2, enc[f]["cells"], file=sys.stderr, flush=True)
    H = {f: (Q(enc[f]["lo"]), Q(enc[f]["hi"])) for f in c.ROW_IDS}
    Hd = {f: (Q(diag[f]["lo"]), Q(diag[f]["hi"])) for f in c.ROW_IDS}
    x24h = c.read_json("inputs/x24h/h10_numeric.json")
    return {
        "method": f"arb/acb ball evaluation on adaptively bisected dyadic (t, theta/pi) cells from a {nt} x {nu} "
                  f"grid (non-finite cells bisected), prec {PREC} bits; outward rational sums; G0 needs only |H| far "
                  "below the admissible hard magnitude, so no width target is imposed",
        "rigorous": True,
        "H_primary": enc, "H_diagnostic_kernel_plus_2": diag, "float_crosscheck": flt,
        "pieces": origin_slacks(H), "pieces_diagnostic_kernel": origin_slacks(Hd),
        "admissible_hard_per_piece_float": admissible_hard(),
        "x24h_table_reproduction": {r["row"]: {"x24h_signed": r["signed"],
                                               "ours_diagnostic_signed": flt[r["row"]]["diagnostic_signed"],
                                               "abs_diff": abs(r["signed"] - flt[r["row"]]["diagnostic_signed"])}
                                    for r in x24h},
    }


if __name__ == "__main__":
    nt = int(sys.argv[1]) if len(sys.argv) > 1 else 256
    nu = int(sys.argv[2]) if len(sys.argv) > 2 else 2048
    res = c.guarded("A", f"h10_enclosure_{nt}x{nu}", run, nt, nu)
    c.write_json("h10/enclosure.json", res)
    print({p: v["min_slack"] for p, v in res["pieces"].items()}, file=sys.stderr)
