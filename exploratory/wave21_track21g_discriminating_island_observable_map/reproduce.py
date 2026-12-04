"""Rebuild analytic bounds, witnesses and rational separation certificates."""
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import ceil, floor
from pathlib import Path
import sys

import numpy as np
from flint import arb, ctx

from one_loop import integrate, ball
from ircore import cut_matched, gr_one_loop_parts, matter_one_loop, arc
from reachability import gate
from support import PI_HIGH, PI_LOW, Q_UP, MASS_EDGES, X, grid, intervals, lower, upper
from support import numerical_support, raw_upper, raw_witness

ROOT = Path(__file__).resolve().parent
sys.set_int_max_str_digits(0)
COLUMNS = ("g0", "g2", "g3", "g4")
N8 = dict(scalars=70, weyl=56, vectors=28, gravitinos=8)


def read(name):
    return json.loads((ROOT / name).read_text())


def write(name, value):
    (ROOT / name).write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")


def affine_interval(source, columns, point):
    lo, hi = source
    for val, (clo, chi) in zip(point, columns):
        lo += min(val*clo, val*chi)
        hi += max(val*clo, val*chi)
    return lo, hi


def bare(q_a):
    # P(0,-q) = (1,2q^2,0,4q^4) for the four contacts.
    from math import comb
    width = Q_UP-q_a
    def q_moment(k):
        return sum(comb(k,m)*q_a**(k-m)*width**m*Q(60,(m+3)*(m+4)*(m+5))
                   for m in range(k+1))
    return Q(1), 2*q_moment(2), Q(0), 4*q_moment(4)


def numerical_rhs(q_a, order=96):
    """Independent 16C formulas, including the unsimplified N=8 hard terms."""
    t, w = np.polynomial.legendre.leggauss(order)
    t, w = (t+1)/2, w/2
    q = float(q_a)+float(Q_UP-q_a)*t
    s, ws = arc(q, order=24)
    inputs = (s, -q[:,None])
    soft, hard = gr_one_loop_parts(*inputs, 0.01)
    source = soft + hard + matter_one_loop(*inputs, N8)
    def smear(amp):
        return float(np.dot((ws*amp/s).sum(axis=1).real, 30*w*t*t*(1-t)**2))
    return [smear(source), *(smear(cut_matched(n,*inputs,0.01)) for n in COLUMNS)]


def witness_interval(q_a, nodes=None):
    neg, pos, terms = raw_witness(q_a, nodes)
    # Deliberate inward rounding. The witness uses the rational fraction
    # b/(full signed contribution), with b the exact analytically defined target.
    a, b = Q(ceil(neg*10**8), 10**8), Q(floor(pos*10**8), 10**8)
    return (a,b), len(terms)


def verdict(point, source, columns, inner, cap_hi):
    a,b = affine_interval(source, columns, point)
    if a > cap_hi or -b > cap_hi:
        sign = 1 if a > cap_hi else -1
        target_lower = a if sign == 1 else -b
        return {"classification": "CERTIFIED_OUTSIDE", "sign": sign,
                "target_lo": str(target_lower), "support_hi": str(cap_hi),
                "margin": str(target_lower-cap_hi)}
    if inner[0] <= a and b <= inner[1]:
        return {"classification": "EXACT_INSIDE", "target": [str(a), str(b)]}
    return {"classification": "OPEN", "target": [str(a), str(b)]}


def ray(source, cols, point, inner, cap):
    slope_lo, slope_hi = affine_interval((Q(0),Q(0)), cols, point)
    assert 0 < slope_lo <= slope_hi
    return floor((inner[1]-source[1])/slope_hi), ceil((cap-source[0])/slope_lo)+1


def input_points():
    controls = read("controls.json")
    center = tuple(map(Q, controls["T6"]))
    points = {"T6": center}
    points.update({k: tuple(map(Q, v["point"])) for k,v in controls["nearby"].items()})
    for k, v in controls["comparators"].items():
        if k.endswith("ray_scales"):
            sign = 1 if k.startswith("positive") else -1
            points.update({str(sign*n)+"_T6": tuple(sign*n*c for c in center) for n in v})
        else:
            points[k] = tuple(map(Q, v))
    return points


def assemble():
    ctx.prec = 128
    assert ball(PI_LOW) < arb.pi() < ball(PI_HIGH)
    design = read("design_gate.json")
    points = input_points()
    grids = {str(factor): grid(factor) for factor in (4,8)}
    rows = {}
    for ratio in (2,4,8,16):
        q_a = Q(ratio,10000)
        loops = [integrate(name,q_a,Q_UP,5e-9) for name in ("source", *COLUMNS)]
        assert all(val.is_finite() and val.rad() < 1e-5 for val in loops), loops
        numbers = numerical_rhs(q_a)
        loop_bounds = [(lower(val),upper(val)) for val in loops]
        assert all(abs(float(val.mid())-num) < 1e-6 for val,num in zip(loops,numbers))
        bcols = bare(q_a)
        cells = intervals(q_a)
        raw_caps = {k: raw_upper(cells,nodes) for k,nodes in grids.items()}
        raw_caps["continuum"] = raw_upper(cells)
        raw_caps["continuum_to_X"] = raw_upper(cells[:-1])
        raw_caps["continuum_from_X"] = raw_upper(cells[-1:])
        rev = {k: witness_interval(q_a,nodes) for k,nodes in grids.items()}
        rev["continuum"] = witness_interval(q_a)
        calc = {}
        for lamp in design["model"]["lambda_scan_fixed_light"]:
            lam = Q(lamp)
            source = tuple(lam*a for a in loop_bounds[0])
            columns = [(b+lam*l,b+lam*h) for b,(l,h) in zip(bcols,loop_bounds[1:])]
            calc[lamp] = {}
            for kind,(wn,nw) in rev.items():
                inner = tuple(a/lam for a in wn)
                support = raw_caps[kind]/lam
                tests = {k: verdict(v,source,columns,inner,support) for k,v in points.items()}
                calc[lamp][kind] = {
                    "inside_interval": list(map(str,inner)), "witness_terms": nw,
                    "support_upper": str(support), "target_source": list(map(str,source)),
                    "target_columns": [list(map(str,c)) for c in columns],
                    "positive_T6_ray": list(ray(source,columns,points["T6"],inner,support)),
                    "points": tests,
                }
        rows[str(ratio)] = {
            "q_interval": [str(q_a),str(Q_UP)],
            "bare": list(map(str,bcols)),
            "one_loop_enclosures_per_lambda": [list(map(str,v)) for v in loop_bounds],
            "independent_quadrature_per_lambda": numbers,
            "mass_cells": [{"x": [str(lo),None if hi is None else str(hi)], **v} for lo,hi,v in cells],
            "support_bounds_times_lambda": {k: str(v) for k,v in raw_caps.items()},
            "lambda_scan": calc,
        }
        print("IR ratio",ratio,"continuum",calc["1/800"]["continuum"]["positive_T6_ray"],flush=True)
    nominal = rows["4"]["lambda_scan"]["1/800"]
    numerical = numerical_support(Q(1,2500),grids["4"])
    pl, ph = affine_interval((Q(0),Q(0)),
                              [tuple(map(Q,c)) for c in nominal["4"]["target_columns"]],
                              points["T6"])
    estimate = (800*numerical[1]-float(Q(nominal["4"]["target_source"][0])))/float((pl+ph)/2)
    island = {
        "model": design["model"],
        "status": "rank-one projection, variational exact supports bounded above and below",
        "bins": {k: [[str(x),str(dx)] for x,dx in nodes] for k,nodes in grids.items()},
        "scans": rows,
        "nominal_numerical": {"support_times_lambda": numerical, "positive_T6_exit": estimate,
                              "finite_spin_beta": 64, "gauss_order": 96},
        "original_X17C_T6_ray": {"inside": 85954, "outside_approx": 25621610},
        "scheme_conversion": None,
    }
    write("island.json", island)
    write("certs/nominal.json", nominal)
    witness = {}
    for kind, props in nominal.items():
        # The positive polynomial equal J=0 has a particularly simple exact T6 witness.
        lo, hi = list(map(Q, props["points"]["T6"]["target"]))
        if kind == "continuum":
            end = Q(33,32)
            moment = 1-1/end
            guarded_cap = Q(1600)/(PI_HIGH*end**3)
            location = {"x_interval": ["1",str(end)]}
        else:
            x, dx = grids[kind][0]
            assert x == 1
            moment = Q(1)
            guarded_cap = 1600*dx/PI_HIGH
            location = {"x": str(x), "dx": str(dx)}
        assert 0 <= lo/moment <= hi/moment < guarded_cap
        witness[kind] = {
            **location, "J": 0, "family": "equal", "moment": str(moment),
            "exact_weight": "b(T6)/moment", "weight_interval": list(map(str,(lo/moment,hi/moment))),
            "safe_cap_lower": str(guarded_cap), "all_other_channels_zero": True,
        }
    write("certs/T6_witness.json", witness)
    certs = [v for v in nominal["continuum"]["points"].values()
             if v["classification"] == "CERTIFIED_OUTSIDE"]
    assert certs
    return island


def handoff(island):
    data = island["scans"]
    nominal = data["4"]["lambda_scan"]["1/800"]
    near = list(read("controls.json")["nearby"])
    stable = {k for k in nominal["continuum"]["points"]
              if all(m["points"][k]["classification"] == "CERTIFIED_OUTSIDE"
                     for a in data.values()
                     for b in a["lambda_scan"].values() for m in b.values())}
    inside = nominal["continuum"]["points"]["T6"]["classification"] == "EXACT_INSIDE"
    outside = any(v["classification"] == "CERTIFIED_OUTSIDE"
                  for v in nominal["continuum"]["points"].values())
    verdict = gate(retains_contact=True, summable=True, outside=outside, inside=inside,
                   stable=bool(stable.intersection(near)), continuum=True, scope=True)
    return {
        "wave": "21G",
        "core_link": "Link 1 / Gate 3",
        "verdict": verdict,
        "recommendation": "HOLD",
        "scope": "rank-one MHV projected moment; no multivariate C5 membership",
        "cap_power": 3,
        "nearby_controls": {k: nominal["continuum"]["points"][k]["classification"] for k in near},
        "stable_rejections": sorted(stable),
        "benchmarked_T6": nominal["continuum"]["points"]["T6"]["classification"],
        "T6_ray_binned_factor4": nominal["4"]["positive_T6_ray"],
        "T6_ray_continuum": nominal["continuum"]["positive_T6_ray"],
        "T6_ray_original_X17C": island["original_X17C_T6_ray"],
        "nominal_numerical": island["nominal_numerical"],
        "continuum_mass": "closed for this rank-one support enclosure, including above X",
        "helicity": "MHV only; a3=0 on unbroken SUSY slice only; general a3,f0 open",
        "C5": read("c5_interface.json")["status"],
        "Modal": "NOT NEEDED",
        "scheme_error": "open",
        "remote_spend_usd": 0,
        "next": "Joint continuum smeared reference and null rows, with a valid nearby control excluded after matching",
        "files": {name: sha256((ROOT/name).read_bytes()).hexdigest()
                  for name in ("design_gate.json","controls.json","certs/nominal.json","certs/T6_witness.json","island.json",
                               "observable_map.json","c5_interface.json","report.md","separators/smooth_cf3.md",
                               "vendor/MANIFEST.tsv","lean/status.json")},
    }


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "--handoff":
        write("wave23_handoff.json", handoff(read("island.json")))
    else:
        assemble()
