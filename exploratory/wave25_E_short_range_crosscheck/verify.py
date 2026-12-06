#!/usr/bin/env python3
"""Cross-lab verification of the short-range gravity Day-0 filter built by @calcite.

Recomputes every numerical claim from first principles (mpmath, Fractions, a
seeded Monte Carlo) and merges them with the text-level verdicts recorded in
sources.json. Writes results.json next to this file as RFC-8259 JSON.

Run:  PYTHONDONTWRITEBYTECODE=1 python3 -B verify.py
"""
import hashlib
import json
import math
import os
import random
from fractions import Fraction

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
mp.mp.dps = 40

HBARC_MEV_UM = mp.mpf("197.3269804")  # hbar c in meV um
R_OBS_UM = mp.mpf(52)                  # minimum experimental separation, um
PCT_TOL = mp.mpf("0.005")              # percentage points
# (R in um, stated potential tail %, stated radial-force tail %) at r = 52 um
TABLE_STATED = [
    ("30", "21.46", "37.99"),
    ("38.6", "35.13", "62.38"),
    ("52", "58.20", "104.23"),
]


def q_of(x):
    return mp.e ** (-x)


def pot_tail_closed(x):
    q = q_of(x)
    return q / (1 - q)


def force_tail_closed(x):
    q = q_of(x)
    return q / (1 - q) + x * q / ((1 + x) * (1 - q) ** 2)


def pot_tail_sum(x, nmax=400):
    q = q_of(x)
    return sum(q ** n for n in range(2, nmax)) / q


def force_tail_sum(x, nmax=400):
    q = q_of(x)
    return sum((1 + n * x) * q ** n for n in range(2, nmax)) / ((1 + x) * q)


def c08_closed_vs_sum(samples=20):
    """C08: closed forms agree with direct mode sums at sampled x in [0.5, 10]."""
    worst = mp.mpf(0)
    for k in range(samples):
        x = mp.mpf("0.5") + k * mp.mpf("9.5") / (samples - 1)
        worst = max(worst,
                    abs(pot_tail_closed(x) - pot_tail_sum(x)),
                    abs(force_tail_closed(x) - force_tail_sum(x)))
    return bool(worst < mp.mpf("1e-12")), {"max_abs_diff": mp.nstr(worst, 3)}


def table_check(force_fn=force_tail_closed, pot_fn=pot_tail_closed):
    """C09: table at r = 52 um agrees with the stated percentages to 0.005 pp."""
    rows, ok = [], True
    for R_s, pot_s, force_s in TABLE_STATED:
        x = R_OBS_UM / mp.mpf(R_s)
        pot = 100 * pot_fn(x)
        force = 100 * force_fn(x)
        d_pot = abs(pot - mp.mpf(pot_s))
        d_force = abs(force - mp.mpf(force_s))
        rows.append({"R_um": R_s, "x": mp.nstr(x, 8),
                     "pot_pct": mp.nstr(pot, 8), "stated_pot_pct": pot_s,
                     "force_pct": mp.nstr(force, 8), "stated_force_pct": force_s})
        ok = ok and d_pot <= PCT_TOL and d_force <= PCT_TOL
    return bool(ok), rows


def c10_monotone(step=mp.mpf("0.5"), rmax=2000):
    """C10: both tails strictly decrease in r >= 52 um, so the maximum is at 52 um."""
    ok = True
    for R_s, _, _ in TABLE_STATED:
        R = mp.mpf(R_s)
        prev, r = None, R_OBS_UM
        while r <= rmax:
            cur = (pot_tail_closed(r / R), force_tail_closed(r / R))
            if prev is not None and (cur[0] > prev[0] or cur[1] > prev[1]):
                ok = False
            prev, r = cur, r + step
    return bool(ok), {"r_grid_um": [52, rmax], "step_um": str(step)}


def cut_root(target=mp.mpf("0.10")):
    """C11: radius at which the force tail at r = 52 um equals the 10% target."""
    f = lambda R: force_tail_closed(R_OBS_UM / R) - target
    return mp.findroot(f, mp.mpf("17.7"))


def c11_check(target=mp.mpf("0.10")):
    root = cut_root(target)
    ok = abs(root - mp.mpf("17.6991")) < mp.mpf("5e-5")
    return bool(ok), {"root_um": mp.nstr(root, 10), "stated_um": "17.6991"}


def c05_check(hbarc=HBARC_MEV_UM):
    """C05: mass energies of the 38.6 and 30 um crossings."""
    rows, ok = {}, True
    for lam_s, stated in (("38.6", "5.11210"), ("30", "6.57757")):
        val = hbarc / mp.mpf(lam_s)
        d = abs(val - mp.mpf(stated))
        rows[lam_s] = {"computed_meV": mp.nstr(val, 10), "stated_meV": stated,
                       "abs_diff_meV": mp.nstr(d, 3)}
        ok = ok and d <= mp.mpf("5e-6")
    return bool(ok), rows


def c12_check(states_per_level=2, massive_factor=Fraction(1, 3)):
    """C12: exact massive/massless ratio for static conserved sources, times the level degeneracy.

    eta = diag(-1,1,1,1), T_00 = m, all other components zero.
    Then T.T = m^2 and T^2 = m^2 (trace = -m). Massless exchange is
    proportional to T.T - (1/2) T^2 and massive to T.T - (1/3) T^2.
    """
    TT = Fraction(1)
    T2 = Fraction(1)
    massless = TT - Fraction(1, 2) * T2
    massive = TT - massive_factor * T2
    ratio = massive / massless
    alpha_level1 = ratio * states_per_level
    circle_states = [k for k in range(-3, 4) if abs(k) == 1]
    ok = (ratio == Fraction(4, 3)
          and len(circle_states) == states_per_level
          and alpha_level1 == Fraction(8, 3))
    return bool(ok), {"ratio": str(ratio), "states_level1": len(circle_states),
                      "alpha_level1": str(alpha_level1)}


def c13_check(edge_width=None, trials=2000, seed=20261204):
    """C13: identical profiles inside an arc of half width w have alpha_1 >= 1 for w/R <= arccos sqrt(3/8).

    Analytic reason: alpha_1 = (8/3)|f_1|^2 and |f_1|^2 >= (Re f_1)^2 >= cos^2(w),
    so alpha_1 >= (8/3) cos^2(w) >= 1 exactly when cos^2(w) >= 3/8.
    """
    bound = mp.acos(mp.sqrt(mp.mpf(3) / 8))
    stated_ok = abs(bound - mp.mpf("0.9117383")) < mp.mpf("1e-7")
    w = float(bound) if edge_width is None else float(edge_width)
    rng = random.Random(seed)
    worst = float("inf")
    for _ in range(trials):
        k = rng.randint(2, 7)
        thetas = [rng.uniform(-w, w) for _ in range(k)]
        weights = [rng.expovariate(1.0) for _ in range(k)]
        total = sum(weights)
        re = sum((wk / total) * math.cos(th) for wk, th in zip(weights, thetas))
        im = sum((wk / total) * math.sin(th) for wk, th in zip(weights, thetas))
        worst = min(worst, (8.0 / 3.0) * (re * re + im * im))
    edge_alpha = (8.0 / 3.0) * math.cos(w) ** 2  # two equal points at +-w
    ok = bool(stated_ok and worst >= 1.0 - 1e-9 and edge_alpha >= 1.0 - 1e-9)
    return ok, {"bound_rad": mp.nstr(bound, 12), "monte_carlo_min_alpha1": repr(worst),
                "edge_two_point_alpha1": repr(edge_alpha), "w_rad": repr(w)}


def text_verdicts():
    with open(os.path.join(HERE, "sources.json"), encoding="utf-8") as fh:
        return json.load(fh)["claim_verdicts_from_text"]


def overall(verdicts):
    crit = ["C01", "C03", "C07a", "C07b", "C09"]
    if any(verdicts[c] == "NOT_VERIFIED" for c in crit):
        return "NOT_VERIFIED"
    if verdicts["C07c"] == "INCONCLUSIVE":
        return "VERIFIED_WITH_OPEN_IDENTIFICATION"
    if verdicts["C04"] == "INCONCLUSIVE":
        return "VERIFIED_WITH_PENDING_CROSSCHECK"
    return "VERIFIED"


def _sha256(path):
    with open(path, "rb") as fh:
        return hashlib.sha256(fh.read()).hexdigest()


def run():
    text = text_verdicts()
    computed = {}
    ok08, info08 = c08_closed_vs_sum()
    ok09, rows09 = table_check()
    ok10, info10 = c10_monotone()
    ok11, info11 = c11_check()
    ok05, rows05 = c05_check()
    ok12, info12 = c12_check()
    ok13, info13 = c13_check()
    computed["C05"] = "VERIFIED" if ok05 else "NOT_VERIFIED"
    computed["C08"] = "VERIFIED" if ok08 else "NOT_VERIFIED"
    computed["C09"] = "VERIFIED" if ok09 else "NOT_VERIFIED"
    computed["C10"] = "VERIFIED" if ok10 else "NOT_VERIFIED"
    computed["C11"] = "VERIFIED" if ok11 else "NOT_VERIFIED"
    computed["C12"] = "VERIFIED" if ok12 else "NOT_VERIFIED"
    computed["C13"] = "VERIFIED" if ok13 else "NOT_VERIFIED"
    verdicts = {}
    for cid, entry in text.items():
        verdicts[cid] = entry["verdict"]
    for cid, v in computed.items():
        verdicts[cid] = v
    # C14 depends on C01 and C06 (text verdicts)
    verdicts["C14"] = "VERIFIED" if (verdicts["C01"] == "VERIFIED" and verdicts["C06"] == "VERIFIED") else "INCONCLUSIVE"
    details = {"C05": rows05, "C08": info08, "C09": rows09, "C10": info10,
               "C11": info11, "C12": info12, "C13": info13}
    gate_path = os.path.join(HERE, "design_gate.json")
    with open(gate_path, encoding="utf-8") as fh:
        gate_ids = [c["id"] for c in json.load(fh)["claims"]]
    result = {
        "schema_version": 1,
        "track": "wave25_E_short_range_crosscheck",
        "design_gate_sha256": _sha256(gate_path),
        "sources_sha256": _sha256(os.path.join(HERE, "sources.json")),
        "claim_ids_in_gate": gate_ids,
        "verdicts": {k: verdicts[k] for k in gate_ids},
        "overall": overall(verdicts),
        "details": details,
    }
    out = os.path.join(HERE, "results.json")
    with open(out, "w", encoding="utf-8") as fh:
        json.dump(result, fh, indent=2, sort_keys=True, allow_nan=False)
        fh.write("\n")
    return result


if __name__ == "__main__":
    res = run()
    print(json.dumps({"overall": res["overall"], "verdicts": res["verdicts"]},
                     indent=2, sort_keys=True, allow_nan=False))
