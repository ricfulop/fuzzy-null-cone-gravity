"""Probe 2 (certified part): rigorous ball enclosures of the universal soft dressing on C1.

For one polynomial P and one part (A or B) this computes, with python-flint acb.integral,
    B_soft = (1/pi)    Phi[ (1/pi) Re int_0^pi z^-6 P S1 dtheta ],   S1 = sum_x x log(-x)
    A_soft = -(1/2pi)  Phi[ (1/pi) Re int_0^pi z^-6 P S2 dtheta ],   S2 = sum_x x log(-x)^2
on z = R e^{i theta}, R = 1 - q/2 (the upper half-circle; the integrand is real-analytic so the
full circle is (1/pi) Re of the upper half).  Branch cuts are kept off the path with
log(-s) = log(-i s) - i pi/2 and log(-u) = log(i u) + i pi/2 (Im s >= 0 on the path).
The outer integral runs over v in [0, 1] with the signed weight P'''(v); Re is taken at the end
so the outer integrand stays holomorphic.  B is also known exactly (dressed_exact.py); the
enclosure here is an independent check of that closed form.

Run with the pinned interpreter:  uv run --isolated --no-project --with python-flint==0.9.0 ...
"""
import argparse
import json
import sys
import time
from pathlib import Path

from flint import acb, arb, ctx, fmpq

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True  # python -I ignores PYTHONDONTWRITEBYTECODE
sys.path.insert(0, str(HERE))
import common as c          # noqa: E402
import dressed_exact as dx  # noqa: E402  (polynomial tables only)

POLYS = {"X2": dx.X2, "XY": dx.CONTACTS["h_xy"], "X3": dx.CONTACTS["h_x3"],
         "Y2": dx.CONTACTS["h_y2"], "X2Y": dx.CONTACTS["h_x2y"], "X4": dx.CONTACTS["h_x4"],
         "XY2": dx.CONTACTS["h_xy2"], "Y": dx.Y}


def ball(x):
    x = c.Q(x)
    return arb(fmpq(x.numerator, x.denominator))


def weight(v):
    coeffs, low = c.weight_poly_v()
    tot = acb(0)
    for k, ck in enumerate(coeffs):
        tot += ball(ck) * v ** (low + k)
    return tot


def certified(poly, part, tol):
    d, coeffs = poly
    pcs = [(m, ball(cm)) for m, cm in coeffs.items()]
    qa, width = ball(c.A_MIN), ball(c.B_C1 - c.A_MIN)
    i = acb(0, 1)
    pi = arb.pi()

    def outer(v, outer_analytic):
        q = qa + width * v
        r = 1 - q / 2
        cc = q / 2

        def inner(th, inner_analytic):
            an = inner_analytic or outer_analytic
            z = r * (i * th).exp()
            s, u, t = cc + z, cc - z, -q
            ls = (-i * s).log(analytic=an) - i * pi / 2
            lu = (i * u).log(analytic=an) + i * pi / 2
            lt = q.log(analytic=an)
            if part == "B":
                sx = s * ls + t * lt + u * lu
            else:
                sx = s * ls ** 2 + t * lt ** 2 + u * lu ** 2
            pz = acb(0)
            for m, cm in pcs:
                pz += cm * q ** (d - m) * z ** m
            return pz * sx / z ** 6

        val = acb.integral(inner, 0, pi, abs_tol=tol, rel_tol=tol, eval_limit=4000, depth_limit=40)
        return weight(v) * val

    total = acb.integral(outer, 0, 1, abs_tol=tol, rel_tol=tol, eval_limit=4000, depth_limit=40)
    moment = total.real / pi
    return moment / pi if part == "B" else -moment / (2 * pi)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--name", required=True, choices=sorted(POLYS))
    ap.add_argument("--part", required=True, choices=("A", "B"))
    ap.add_argument("--tol", type=float, default=1e-13)
    ap.add_argument("--prec", type=int, default=128)
    args = ap.parse_args()
    c.wait_load()
    ctx.prec = args.prec
    t0 = time.process_time()
    val = certified(POLYS[args.name], args.part, args.tol)
    lo, hi = val.lower(), val.upper()
    out = {"name": args.name, "part": args.part, "tol": args.tol, "prec": args.prec,
           "mid": val.mid().str(25, radius=False), "radius": val.rad().str(3, radius=False),
           "lo": lo.str(25, radius=False), "hi": hi.str(25, radius=False),
           "finite": bool(val.is_finite()), "process_cpu_seconds": round(time.process_time() - t0, 3)}
    path = c.RESULTS / "certified" / f"{args.name}_{args.part}.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(out, indent=2, sort_keys=True, allow_nan=False) + "\n")
    print(json.dumps(out))


if __name__ == "__main__":
    main()
