"""Replay clean pinned 22D arithmetic and test additional marked matter surfaces."""

import itertools
import json
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / ".replay"))

import c09
import g003
import mu
import ring
import task3
import task3_run
import z4


def marked_matter(L):
    """Toric codimension-two strata entirely on W after setting ambient f3=0.

    Intersect with B and f3, and integrate over V against the pushed-forward
    surface. The E7 matter curve has zero intersection with x3 - x4.
    """
    R = L.R
    f3 = R.cls({**{n:4*c for n,c in R.data["l"].items() if n!="zA"},
                "zA":1,"e1":1,"e2":1,"e3":1,"e4":1,"e5":2,"e6":2,"e7":3})
    matter = ring.pmul(ring.linear(R.B), ring.linear(f3), 2)
    samples = []
    fibre = ["x", "y", "z", "zA", *[f"e{i}" for i in range(1, 8)]]
    non_f_terms = [e for _,e in R.data["W"] if e[R.v.index("x")] != 1]
    for a, b in itertools.combinations(fibre, 2):
        if not ({a, b} & set(fibre[3:])) or frozenset((R.v.index(a), R.v.index(b))) not in R._face_cone:
            continue
        # y^2 z, -x^3 and -g5 terms must vanish on the toric stratum.
        inds = [R.v.index(t) for t in (a, b)]
        if any(not any(e[i] for i in inds) for e in non_f_terms):
            continue
        pushed = ring.pmul(matter, ring.pmul(ring.linear(R.D(a)), ring.linear(R.D(b)), 2), 4)
        c2 = R.int_v(ring.pmul(pushed, L.c2, 6))
        gv = {c: R.int_v(ring.pmul(pushed, L.g_vert(c), 6)) for c in ("P0", "B45", "C45")}
        samples.append({"stratum": [a,b], "c2": str(c2), "vertical": {k:str(v) for k,v in gv.items()},
                        "shifted": {k:str(v + Fraction(c2,2)) for k,v in gv.items()}})
    return samples


def mu_bracket(data, key):
    point = mu.t_of(mu.KPAR[key], Fraction(1,3))
    lower = data.lb_lp(key, point)
    upper, charges, gs = data.ub_search(key, [point])
    old = data.x21c_relaxation(key, point)
    witness = {k:v for k,v in upper[2].items() if v}
    actual_charge = [sum(witness[k]*charges[k][i] for k in witness) for i in range(3)]

    def volumes(w):
        ts = mu.t_of(mu.KPAR[key], w)
        return (sum(Fraction(v)*data.vol_from_g(data.g[k], ts) for k,v in lower[2].items()),
                sum(n*data.vol_from_g(gs[k],ts) for k,n in witness.items()))
    endpoints = [volumes(w) for w in (0, Fraction(1,3), Fraction(2,3))]
    # Bernstein coefficients on [0,2/3] bound the polynomials on the full interval.
    envelopes = [[l, 2*m-(l+r)/2, r] for l,m,r in zip(*endpoints)]
    return {"lower_tau": str(lower[0]), "upper_tau": str(upper[0]), "sigma_tau": str(data.tau_sigma),
            "lower_S": data.S(lower[0]), "upper_S": data.S(upper[0]), "old_lower_S": data.S(old),
            "witness": witness, "witness_charge": actual_charge, "mu_charge": list(z4.mu_charge(key)),
            "whole_interval_bracket_covers_window":
                data.S(max(envelopes[0])) < 22.39 and data.S(min(envelopes[1])) > 41.70,
            "whole_interval_bernstein_coefficients": [list(map(str,row)) for row in envelopes]}


def run():
    result = task3_run.main()
    result.pop("cpu_seconds")
    L = task3.Lift()
    result["marked_matter"] = marked_matter(L)
    result["C09_parity"] = c09.run()
    data = mu.MuData()
    result["mu_frozen"] = mu_bracket(data, "B45")
    result["mu_frozen_C45"] = mu_bracket(data, "C45")
    result["G003"] = g003.run()
    result["new_divisor_charges"] = {
        c:{r:list(map(int, values)) for r,values in z4.theta_all(L,c).items()
           if r in ("wA","r1","r2","r3","r4","r5")}
        for c in ("P0","B45","C45")
    }
    result["fibral_classes"] = {
        c: [int(sum(y_i * p for y_i,p in zip(y, v[3:6]))) % 4
            for j,v in sorted(z4.theta_fibral(L,c).items()) if j in (4,5,6)]
        for c,y in (("B45",(2,1,3)), ("C45",(2,1,2)))
    }
    return result


if __name__ == "__main__":
    (HERE / "integrals.json").write_text(json.dumps(run(), indent=2, allow_nan=False, default=str) + "\n")
