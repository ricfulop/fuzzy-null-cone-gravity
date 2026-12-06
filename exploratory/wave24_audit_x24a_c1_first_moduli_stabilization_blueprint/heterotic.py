"""Independent F-term root isolation in log-scaled volumes and dilaton."""

import argparse
import itertools as it
import json
import math

import numpy as np
from scipy.optimize import brentq, least_squares

MP = 2.435e18
MODEL = {"22B": (30, 4), "BHOP": (18, 3)}


def geometry(y, model):
    if model == "22B":
        monomials = [(0.5, np.bincount(indices, minlength=4))
                     for indices in it.combinations(range(4), 3)]
    else:
        monomials = [(1/6, np.array([2, 1, 0])), (1/6, np.array([1, 2, 0])),
                     (1, np.ones(3))]
    volume = 0.0
    grad = np.zeros_like(y)
    for coefficient, powers in monomials:
        term = coefficient * np.prod(y**powers)
        volume += term
        grad += powers * term
    return volume, grad / (volume*y)


def solution(model, w, a, b):
    casimir, n = MODEL[model]
    lam = 8*math.pi**2/casimir

    def calculate(z):
        x, *rest = np.exp(z)
        y = np.array(rest)
        v, ty = geometry(y, model)
        ty = ty / 2
        u = 1/(2*x)
        wtot = w / (1 + u + sum(ty))
        terms = np.r_[x, y] + np.log(wtot*np.r_[u, ty] / np.r_[a, [b]*n])
        return terms, x/lam, y/(2*math.pi), v/(2*math.pi)**3, wtot

    # The large-y branch is isolated by multiple starting scales. Accept only
    # converged full real F terms and keep the widest-cycle root within bounds.
    roots = []
    for guess in (5, 10, 20):
        seed = np.full(n+1, math.log(guess))
        fit = least_squares(lambda z: calculate(z)[0], seed, bounds=(-3, 6),
                            gtol=1e-13, xtol=1e-13, ftol=1e-13)
        err, s, t, vol, wtot = calculate(fit.x)
        if max(abs(err)) < 1e-9 and 0.05 < s < 50 and np.all((t > 0.05) & (t < 50)):
            gs = math.sqrt(vol/(4*math.pi*s))
            roots.append({"s": float(s), "t": t.tolist(), "t_min": float(min(t)),
                          "V": float(vol), "gs": gs, "m32": MP * wtot / math.sqrt(2*s*vol),
                          "W": float(wtot), "residual": float(max(abs(err)))})
    return max(roots, key=lambda r: r["t_min"], default=None)


def run_grid(model):
    rows = []
    for w, a, b in it.product((.1, .05, .01, .005), (.1, 1., 10.), (.1, 1., 12.)):
        point = solution(model, w, a, b)
        rows.append({"W0": -w, "A": a, "B": b, "root": point})
    valid = [r["root"] for r in rows if r["root"] is not None and
             r["root"]["t_min"] >= 1 and r["root"]["gs"] < 1]
    extrap = []
    for scale in (1e10, 1e12):
        w = 10**brentq(lambda q: math.log(solution(model, 10**q, 10, 1)["m32"]/scale), -12, -4)
        candidate = solution(model, w, 10, 1)
        # Because all F-terms are linear in the common scale of W, the
        # dimensionless control parameters of the benchmark are invariant.
        base = solution(model, .01, 10, 1)
        factor = scale/base["m32"]
        extrap.append({"target": scale, "fixed_prefactors": {"W0": -w, **candidate},
                       "fixed_geometry_scaled": {"W0": -.01*factor, "A": 10*factor,
                                                 "B": factor, "gs": base["gs"],
                                                 "t_min": base["t_min"]}})
    return {"rows": rows, "found": sum(r["root"] is not None for r in rows),
            "in_control": len(valid), "strict": sum(r["gs"] <= .3 for r in valid),
            "floor": min(r["m32"] for r in valid), "max": max(r["m32"] for r in valid),
            "target_scale_sensitivities": extrap}


def topological_checks(source):
    record = json.load(source)
    names = ("m1", "m2", "m4", "m5", "m7", "m8")
    models = {name: record["aglp_models"][name] for name in names}
    models["bcl_v0"] = record["bcl"]["v0"]
    slopes = {name: [12 * sum(k) for k in charges] for name, charges in models.items()}
    # Cover intersection polynomial 9u²v + 9uv² + 54uvw.
    # Coefficient / multiplicity gives each unordered triple intersection.
    products = {(0, 0, 1): 3, (0, 1, 1): 3, (0, 1, 2): 9}
    l = (1, 2, 3)
    def pair(i, j, k):
        return products.get(tuple(sorted((i, j, k))), 0)
    cover = [11*pair(0, 0, k) + 8*pair(1, 1, k) - 4*pair(0, 1, k)
             + sum(l[i]*l[j]*pair(i, j, k) for i, j in it.product(range(3), repeat=2))
             for k in range(3)]
    assert all(x % 9 == 0 for x in cover)
    return {"cover_slopes_in_t2": slopes, "bhop_cover": cover,
            "bhop_quotient_pairings": [x//9 for x in cover],
            "thresholds_only_f_vis_over_s": 1-3, "thresholds_only_f_hid_loop_over_s": 3}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("candidates")
    args = parser.parse_args()
    with open(args.candidates) as source:
        results = topological_checks(source)
    for model in MODEL:
        results[model] = run_grid(model)
    print(json.dumps(results, indent=2, allow_nan=False))
