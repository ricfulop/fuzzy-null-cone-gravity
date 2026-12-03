"""Probe 1b: do 16C's 'certified outside' separators survive spins beyond J = 600?

For each selected boundary ray, take 16C's own rational separator y and add the
capped explicit rays with 600 < J <= J_max on the same 4x mass grid. Report the
exact capped support added by each spin band, the separator's crossing parameter
t*(J_max) = (support - y.rhs(center)) / (y.C d), and whether 16C's outside endpoint
is still excluded. Also evaluates the large-J asymptotics of the reference rows.

Usage: python probe1_spin_extension.py [support|asymptotics|all]
"""
from __future__ import annotations

import json
import sys
import time
from fractions import Fraction

import numpy as np

import x16c_exact as X

JMAX_LIST = (600, 700, 800, 1000, 1200, 1600, 2000, 2400)
PICKS = (0, 6, 12, 18)


def save(stage, payload):
    p = X.HERE / "results" / "probe1_spin_extension.json"
    data = json.loads(p.read_text()) if p.exists() else {}
    data[stage] = payload
    p.write_text(json.dumps(data, indent=1, allow_nan=False) + "\n")


def extra_rays(case, j_lo, j_hi):
    import ircore as ic
    sm = ic.Smearing(r=case["r"], p_min=case["p_min"])
    return ic.heavy_rays(sm, case["q0"], case["factor"], tail=False, spins=list(range(j_lo, j_hi + 1)))


def support():
    details = X.load16c("island_boundary.json")
    case = details["case"]
    model = X.make_model(case)
    center = {i: Fraction(v) for i, v in enumerate(details["center"])}
    nrow = len(model["source"])
    base = {}
    for i in PICKS:
        ray = details["rays"][i]
        y = [Fraction(v) for v in ray["y"]]
        d = ray["direction"]
        sup0 = X.capped_support(model["rays"], y)
        ycd = X.pairing(y, [sum((X.fr(model["C"][r, k]) * d[k] for k in range(4)), Fraction(0)) for r in range(nrow)])
        yb = X.pairing(y, X.rhs_vector(model, center))
        base[i] = dict(y=y, d=d, sup=sup0, ycd=ycd, yb=yb, t_out=Fraction(ray["outside"]))
    rows = []
    prev = 600
    added = {i: Fraction(0) for i in PICKS}
    for jmax in JMAX_LIST[1:]:
        t0 = time.time()
        R = extra_rays(case, prev + 1, jmax)
        band = {}
        for i in PICKS:
            b = base[i]
            s = X.capped_support(R, b["y"])
            added[i] += s
            sup = b["sup"] + added[i]
            tstar = (sup - b["yb"]) / b["ycd"]
            band[i] = dict(band_support=float(s), cumulative_added=float(added[i]),
                           t_star=float(tstar), t_star_over_16c_outside=float(tstar / b["t_out"]),
                           outside_endpoint_still_excluded=bool(tstar < b["t_out"]))
        rows.append(dict(J_max=jmax, band=(prev + 1, jmax), n_new_scalar=int(len(R.nn)), n_new_block=int(len(R.psd)),
                         rays={str(k): v for k, v in band.items()}, seconds=round(time.time() - t0, 1)))
        print(json.dumps(rows[-1]), flush=True)
        prev = jmax
    save("support", dict(case=case, picks=list(PICKS),
                         base={str(i): dict(support_J600=float(b["sup"]), t_star_J600=float((b["sup"] - b["yb"]) / b["ycd"]),
                                            t_out_16c=float(b["t_out"])) for i, b in base.items()},
                         extension=rows))


def asymptotics():
    """Large-J behaviour of a separator pairing at fixed mass: y.n_J ~ J^{-1/2} from the unsmeared
    reference rows, times caps ~ (2J+1): the band support grows like J^{3/2} (no convergent tail)."""
    details = X.load16c("island_boundary.json")
    case = details["case"]
    y = np.array([float(Fraction(v)) for v in details["rays"][0]["y"]])
    import ircore as ic
    sm = ic.Smearing(r=case["r"], p_min=case["p_min"])
    js = [600, 1200, 2400, 4800]
    out = []
    for jm in js:
        R = ic.heavy_rays(sm, case["q0"], case["factor"], tail=False, spins=list(range(jm - 49, jm + 1)))
        x = np.array([m[2] for m in R.meta_n])
        pair = R.nn @ y
        cost = np.maximum(pair, 0) * R.cn
        # first mass node only (x = 1) for a clean power law
        sel = np.isclose(x, x.min())
        out.append(dict(J_window=[jm - 49, jm], max_abs_pairing_x1=float(np.max(np.abs(pair[sel]))),
                        window_cost_all_masses=float(cost.sum())))
        print(json.dumps(out[-1]), flush=True)
    a = np.log([o["max_abs_pairing_x1"] for o in out])
    c = np.log([o["window_cost_all_masses"] for o in out])
    lj = np.log([j for j in js])
    save("asymptotics", dict(windows=out, pairing_power=float(np.polyfit(lj, a, 1)[0]),
                             window_cost_power=float(np.polyfit(lj, c, 1)[0])))


def jtable():
    """First sign change of the unsmeared reference factor P_J(1 - 2 q0/x) (exact recurrence),
    versus the J <= 600 cutoff, on 16C's q0 values and representative mass nodes."""
    q0s = (2.5e-05, 5e-05, 1e-04, 1.5e-04, 2e-04, 3e-04, 4e-04, 8e-04)
    xs = (1.0, 4.0, 30.0, 100.0, 1000.0, 4000.0)
    rows = []
    for q0 in q0s:
        for x in xs:
            z = 1 - 2 * q0 / x
            p0, p1, j = 1.0, z, 1
            while p1 > 0 and j < 100000:
                p0, p1 = p1, ((2 * j + 1) * z * p1 - j * p0) / (j + 1)
                j += 1
            rows.append(dict(q0=q0, x=x, first_sign_change_J=j, bessel_estimate=float(1.2024 * np.sqrt(x / q0) - .5),
                             within_J600=bool(j <= 600), b_at_J600_sqrt_q0=float(2 * 600 / np.sqrt(x) * np.sqrt(q0))))
    x_complete = {f"{q0:g}": float(max([r["x"] for r in rows if r["q0"] == q0 and r["within_J600"]] or [0])) for q0 in q0s}
    save("jtable", dict(rows=rows, largest_listed_mass_with_first_zero_inside_J600=x_complete,
                        note="beyond the first zero the capped (2J+1) caps keep every higher spin relevant"))
    print(json.dumps(x_complete))


if __name__ == "__main__":
    stage = sys.argv[1] if len(sys.argv) > 1 else "all"
    for s in (("support", "asymptotics", "jtable") if stage == "all" else (stage,)):
        globals()[s]()
