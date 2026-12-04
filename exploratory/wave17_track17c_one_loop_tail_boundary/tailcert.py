"""Rigorous upper bounds for the Parseval spin-tail norms (Track 17C, Task 1).

Run in an isolated interpreter with python-flint (ball arithmetic, Arb):

    uv run --isolated --no-project --with python-flint==0.9.0 python -I tailcert.py IN.json OUT.json

IN.json: {"y": [38 exact fraction strings, y in V], "nodes": [{"x": "<exact fraction>"}, ...],
          "prec": 128}
OUT.json: per node and family f in (eq, opp, mix) an exact dyadic upper bound (fraction string)
on sqrt(2 N_f(x)), N_f(x) = int (L_f h_f)^2 dz, computed by acb.integral (rigorous, Petras
algorithm) of the exact rational integrand on the continuum smearing domain
p in [1/100, 199/200] with p_max = 199/200. See tail.py for the derivation; this file repeats
the formulas independently in ball arithmetic:

    h_eq  = (x/4) [Pi_b2 x/(x-q) - Pi_f2/x + Pi_b3/x^2]
    h_opp = (x/4) [Pi_b2 ((x-q)/x)^2 + Pi_f2/x + Pi_b3/(x(x-q))] / (1-q/x)^4
    h_mix = Pi_mix (2x-q) / (4 q (1-q/x)^2)
    L h   = (x/4) [(1-q/x) h'' + (1-3q/x) h'/p] - V h,  V_eq = 0, V_opp = 16/(1-q/x),
            V_mix = 4x/(q(1-q/x)),   dz = (4p/x) dp.
"""
from __future__ import annotations

import json
import sys
import time
from fractions import Fraction

from flint import acb, acb_series, arb, ctx, fmpq

P_MIN = fmpq(1, 100)
P_MAX = fmpq(199, 200)
W = 9
NAN = acb("nan")


def to_fmpq(s):
    f = Fraction(s)
    return fmpq(f.numerator, f.denominator)


def clenshaw(c, u):
    b1 = b2 = 0 * u
    for ck in reversed(c[1:]):
        b1, b2 = ck + 2 * u * b1 - b2, b1
    return c[0] + u * b1 - b2


def make_integrand(y, x, fam):
    fams = dict(b2=y[0:W], f2=y[W:2 * W], b3=y[2 * W:3 * W], mix=y[3 * W:4 * W])
    xa = acb(x)
    pm = acb(P_MAX)
    cnt = [0]

    def integrand(z, analytic):
        cnt[0] += 1
        p = acb_series([z, 1], prec=3)
        q = p * p
        u = 2 * p / pm - 1
        damp = (pm - p) ** 4
        try:
            if fam == "mix":
                Pm = clenshaw([acb(v) for v in fams["mix"]], u) * damp
                h = Pm * (2 * xa - q) / (4 * q * (1 - q / xa) ** 2)
                V = 4 * xa / (q * (1 - q / xa))
            else:
                Pb2 = clenshaw([acb(v) for v in fams["b2"]], u) * damp
                Pf2 = clenshaw([acb(v) for v in fams["f2"]], u) * damp
                Pb3 = clenshaw([acb(v) for v in fams["b3"]], u) * damp
                if fam == "eq":
                    h = (xa / 4) * (Pb2 * xa / (xa - q) - Pf2 / xa + Pb3 / xa ** 2)
                    V = None
                else:
                    h = (xa / 4) * (Pb2 * ((xa - q) / xa) ** 2 + Pf2 / xa + Pb3 / (xa * (xa - q))) / (1 - q / xa) ** 4
                    V = 16 / (1 - q / xa)
        except (ValueError, ZeroDivisionError):
            return NAN
        c = h.coeffs() + [acb(0)] * 3
        h0, h1, h2 = c[0], c[1], 2 * c[2]
        zq = z * z
        L = (xa / 4) * ((1 - zq / xa) * h2 + (1 - 3 * zq / xa) * h1 / z)
        if V is not None:
            L -= V.coeffs()[0] * h0
        return L * L * 4 * z / xa

    return integrand, cnt


def upper_dyadic(b):
    """Exact Fraction >= every point of the real ball b."""
    if not b.is_finite():
        raise ValueError("non-finite ball")
    m, e = b.mid().man_exp()
    r, er = b.rad().man_exp()
    val = Fraction(int(m)) * (Fraction(2) ** int(e))
    rad = Fraction(int(r)) * (Fraction(2) ** int(er))
    return val + rad


def main():
    inp = json.load(open(sys.argv[1]))
    ctx.prec = int(inp.get("prec", 128))
    y = [to_fmpq(s) for s in inp["y"]]
    out = dict(prec=ctx.prec, nodes=[])
    t0 = time.time()
    for nd in inp["nodes"]:
        x = to_fmpq(nd["x"])
        row = dict(x=nd["x"])
        for fam in ("eq", "opp", "mix"):
            f, cnt = make_integrand(y, x, fam)
            val = acb.integral(f, acb(P_MIN), acb(P_MAX), rel_tol=arb(2) ** -40, eval_limit=10 ** 7)
            N = val.real
            if not N.is_finite() or not val.imag.contains(0):
                raise ValueError(f"integral not resolved at x={nd['x']} {fam}: {val}")
            U = max(upper_dyadic(N), Fraction(0))
            sq = (2 * arb(fmpq(U.numerator, U.denominator))).sqrt()
            row[fam] = dict(N_upper=str(U), sqrt2N_upper=str(upper_dyadic(sq)), evals=cnt[0])
        out["nodes"].append(row)
    out["seconds"] = round(time.time() - t0, 2)
    json.dump(out, open(sys.argv[2], "w"), indent=1, allow_nan=False)


if __name__ == "__main__":
    main()
