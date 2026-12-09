"""Exact gamma-residue normalization and two-resolution PV controls."""
from fractions import Fraction
from math import factorial
import json

import mpmath as mp
from flint import arb, ctx
from model import S_box, smeared_uv
from w46_mp import V, smeared, S_box as box_mp


def scaled(error, reference):
    return abs(error) / max(1, abs(reference))


def residue_contours():
    rows = []
    with mp.workdps(85):
        nodes = [mp.expjpi(mp.mpf(k)/160)/2 for k in range(320)]
        for n in (1, 2, 3, 7, 20, 50, 100, 118):
            for th in (Fraction(1, 3), Fraction(1, 7), Fraction(43, 97)):
                q = mp.mpf(th.numerator) / th.denominator
                prod = Fraction(1)
                for k in range(1, n):
                    prod *= (k - n * th)**2
                first = n*n*th*(1-th)*prod/(factorial(n-1)*factorial(n))
                second = prod/factorial(n)**2
                xs = [n + node for node in nodes]
                terms = [node * V(x, -q*x, -(1-q)*x) for x, node in zip(xs, nodes)]
                measured = (-mp.fsum(terms)/len(nodes),
                            -mp.fsum(term/(x**3*q*(1-q)) for term, x in zip(terms, xs))/len(nodes))
                errors = []
                for exact, value in zip((first, second), measured):
                    ref = mp.mpf(exact.numerator)/exact.denominator
                    # At exact zeros use an absolute error.
                    errors.append(float(abs(value-ref) / (abs(ref) if ref else 1)))
                rows.append({"n": n, "theta": str(th), "relative_or_zero_absolute": errors})
    return rows


ORIGINAL = [
    ("b", 1.0000001, .5), ("b", .9999999, .5),
    ("b", 2.0000001, .5), ("b", 1.9999999, .5),
    ("b", 4.0000001, .5), ("b", 3., 0.),
    ("c", .8500001, .5), ("c", 2.5000001, .5),
    ("c", 1.7000001, .5), ("c", 3., .5),
]


def edge_cases():
    for kind, alpha, z in ORIGINAL:
        yield "original", kind, alpha, z
    for kind, lo, hi in (("b", 1., 2.), ("c", .85, 2.5)):
        for n in (1, 2, 3, 7):
            for exp in (3, 6, 9):
                for edge in (n*lo*(1+10.**-exp), n*hi*(1-10.**-exp)):
                    for z in (-.9, 0., .7):
                        yield "extended", kind, edge, z


def precise_pv(alpha, theta, kind, dps=32, pad="0.18"):
    with mp.workdps(dps):
        beta = mp.mpf("0.4") if kind == "c" else 0
        return smeared(alpha, theta, kind, beta, pad=pad, maxdegree=7)


def edges():
    rows = []
    for label, kind, alpha, z in edge_cases():
        th = (1-z)/2
        fast = smeared_uv(alpha, [th], [1-th], kind, 0.4 if kind == "c" else 0, n_node=32)
        central, qerr = precise_pv(alpha, th, kind)
        ref, ref_err = precise_pv(alpha, th, kind, dps=52, pad="0.25")
        names = {"uv": "f_uv", "pp": "d_pp", "pm": "d_pm"}
        with mp.workdps(52):
            rows.append({"set": label, "kind": kind, "alpha": alpha, "z": z,
                         "arbitrary_precision_scaled_max": float(max(scaled(central[k]-v, v) for k, v in ref.items())),
                         "fast_scaled_max": float(max(scaled(complex(fast[names[k]][0])-v, v) for k, v in ref.items())),
                         "reference_quad_estimate_max": float(max(ref_err.values())),
                         "pv_working_quad_estimate_max": float(max(qerr.values()))})
    return rows


def arb_box(alpha):
    """Independent Arb enclosure for the upper rim of the timelike box."""
    with ctx.workprec(260):
        q = arb(float(alpha))
        threshold = arb(4)/10**12
        v = (1-threshold/q).sqrt()
        logarithm = ((1+v)**2*q/threshold).log()
        space = 2*((1+threshold).sqrt()*(1/threshold).sqrt().asinh()-1)
        real = ((2-v*logarithm)/q-space)/(q+1)
        imag = arb.pi()*v/(q*(q+1))
        return complex(float(real),float(imag)), float(max(real.rad(),imag.rad()))


def box_check():
    rows = []
    with mp.workdps(60):
        a = 4*mp.mpf("1e-12")
        for alpha in (1e-8, 0.85, 1.03, 20.5, 55, 100.5):
            exact = box_mp(mp.mpf(alpha), a, mp.mpf(1))
            err = abs(complex(S_box(alpha, float(a), 1.)[0])-exact)/abs(exact)
            enclosure, radius = arb_box(alpha)
            rows.append({"alpha": alpha, "relative_error": float(err),
                         "arb_260bit_absolute_radius_max": radius,
                         "arb_mpmath_midpoint_relative_agreement": abs(enclosure-complex(exact))/abs(complex(exact))})
    return rows


if __name__ == "__main__":
    import sys
    calc = {"residues": residue_contours, "pv": edges, "box": box_check}[sys.argv[1]]
    print(json.dumps(calc(), indent=2, sort_keys=True, allow_nan=False))
