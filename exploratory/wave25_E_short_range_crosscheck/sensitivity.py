#!/usr/bin/env python3
"""Post-verdict sensitivity check for the separation convention (board #114).

Outside the frozen gate: design_gate.json, sources.json, verify.py and
results.json are not changed. This script reuses verify.py's closed forms to
reproduce calcite's 49.6 um run and its +/-0.7 um band, and solves the 10%
force-tail radius at each separation. Writes sensitivity.json (RFC-8259).

Run:  PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=2 python3 -B sensitivity.py
"""
import hashlib
import json
import os

import mpmath as mp

import verify as v

HERE = os.path.dirname(os.path.abspath(__file__))
mp.mp.dps = 40

R_TAIL_UM = mp.mpf(30)        # radius for the tails, as in calcite's table
TARGET = mp.mpf("0.10")       # 10% force-tail target
PCT_TOL = mp.mpf("0.005")     # calcite quotes percentages to two decimals
RAD_TOL = mp.mpf("0.005")     # calcite quotes radii in um to two decimals
# (separation in um, calcite's force tail in % at R = 30 um)
SEPARATIONS = [("48.9", "43.15"), ("49.6", "41.91"), ("50.3", "40.72"), ("52", "37.99")]
FORCE_BAND = (mp.mpf("40.72"), mp.mpf("43.15"))  # calcite's band, 48.9 to 50.3 um
CUT_BAND = (mp.mpf("16.64"), mp.mpf("17.12"))    # calcite's 10% radius band, um
CUT_52 = mp.mpf("17.6991")                       # C11 value at 52 um


def tails_pct(r_um, force_fn=None, pot_fn=None):
    force_fn = force_fn or v.force_tail_closed
    pot_fn = pot_fn or v.pot_tail_closed
    x = mp.mpf(r_um) / R_TAIL_UM
    return 100 * force_fn(x), 100 * pot_fn(x)


def cut_radius_um(r_um, force_fn=None):
    """Radius R at which the force tail at separation r_um equals the target."""
    force_fn = force_fn or v.force_tail_closed
    r = mp.mpf(r_um)
    return mp.findroot(lambda R: force_fn(r / R) - TARGET, r / mp.mpf("2.94"))


def _within(value, lo, hi, tol):
    return bool(lo - tol <= value <= hi + tol)


def check_force_quote(r_s, quoted):
    force, _ = tails_pct(mp.mpf(r_s))
    ok = bool(abs(force - mp.mpf(quoted)) <= PCT_TOL)
    return ok, mp.nstr(force, 8)


def check_force_in_band(r_s, force_fn=None):
    force, _ = tails_pct(mp.mpf(r_s), force_fn=force_fn)
    return _within(force, *FORCE_BAND, PCT_TOL), mp.nstr(force, 8)


def check_cut_in_band(r_s, cut_fn=None):
    cut = cut_fn(mp.mpf(r_s)) if cut_fn else cut_radius_um(r_s)
    return _within(cut, *CUT_BAND, RAD_TOL), mp.nstr(cut, 8)


def _sha256(path):
    with open(path, "rb") as fh:
        return hashlib.sha256(fh.read()).hexdigest()


def run():
    rows, checks = [], {}
    for r_s, quoted in SEPARATIONS:
        force, pot = tails_pct(mp.mpf(r_s))
        cut = cut_radius_um(r_s)
        quote_ok, _ = check_force_quote(r_s, quoted)
        rows.append({
            "r_um": r_s,
            "R_tail_um": "30",
            "force_tail_pct": mp.nstr(force, 10),
            "pot_tail_pct": mp.nstr(pot, 10),
            "calcite_force_pct": quoted,
            "force_matches_calcite": quote_ok,
            "cut_radius_10pct_um": mp.nstr(cut, 10),
        })
        checks["force_quote_" + r_s.replace(".", "p")] = quote_ok
    checks["force_49p6_in_calcite_band"] = check_force_in_band("49.6")[0]
    checks["cut_49p6_in_calcite_band"] = check_cut_in_band("49.6")[0]
    cut52 = cut_radius_um("52")
    checks["cut_52_matches_C11"] = bool(abs(cut52 - CUT_52) < mp.mpf("5e-5"))
    ratio_49 = cut_radius_um("49.6") / mp.mpf("49.6")
    ratio_52 = cut52 / mp.mpf("52")
    checks["cut_scales_linearly"] = bool(abs(ratio_49 - ratio_52) < mp.mpf("1e-20") * ratio_52)
    result = {
        "schema_version": 1,
        "track": "wave25_E_short_range_crosscheck",
        "scope": "post-verdict addendum after board #114; outside the frozen gate",
        "design_gate_sha256": _sha256(os.path.join(HERE, "design_gate.json")),
        "verify_py_sha256": _sha256(os.path.join(HERE, "verify.py")),
        "R_tail_um": "30",
        "calcite_force_band_pct": ["40.72", "43.15"],
        "calcite_cut_band_um": ["16.64", "17.12"],
        "cut_radius_52_um": mp.nstr(cut52, 10),
        "rows": rows,
        "checks": checks,
        "all_checks_pass": bool(all(checks.values())),
    }
    out = os.path.join(HERE, "sensitivity.json")
    with open(out, "w", encoding="utf-8") as fh:
        json.dump(result, fh, indent=2, sort_keys=True, allow_nan=False)
        fh.write("\n")
    return result


if __name__ == "__main__":
    res = run()
    print(json.dumps({"all_checks_pass": res["all_checks_pass"], "checks": res["checks"]},
                     indent=2, sort_keys=True, allow_nan=False))
