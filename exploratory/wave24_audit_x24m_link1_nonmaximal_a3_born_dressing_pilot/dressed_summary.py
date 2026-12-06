"""Probe 2 summary: dressed C1 columns per lambda piece and the structural route inputs.

Reads results/dressed_exact.json (exact B), results/certified/*.json (ball enclosures of A_soft
and B_soft) and results/dressed_float.json (float split).  Column = lambda (A_soft + ell B_soft)
per unit coefficient, universal soft part only; the non-universal remainder enters A (all d) and,
for d = 8, an unknown multiple of Phi[q^3] in B.  Interval arithmetic is mpmath.iv (outward).
Every decimal string read back (25-digit ball endpoints, 30-digit exact B, the 15-digit A
enclosures stored here) is widened outward by more than its rounding error before use.
"""
import argparse
import json

import mpmath as mp
from mpmath import iv

import common as c
import dressed_exact as dx

mp.mp.dps = 40
iv.dps = 40

MAP = {  # column name -> (certified polynomial, multiplier)
    "h_x2": ("X2", 1), "h_xy": ("XY", 1), "h_x3": ("X3", 1), "h_y2": ("Y2", 1),
    "h_x2y": ("X2Y", 1), "h_x4": ("X4", 1), "h_xy2": ("XY2", 1),
    "g_nm_0": ("Y2", 2), "g_nm_x": ("XY2", 2),
    "a3_allplus_10stu": ("Y", 10), "a3_singleminus_2stu": ("Y", 2), "a3_C1_12stu": ("Y", 12),
}
A3 = "a3_C1_12stu"


def ends(x):
    """Lower and upper endpoints of an mpmath interval as plain mpf numbers."""
    return mp.mpf(x._mpi_[0]), mp.mpf(x._mpi_[1])


def qiv(x):
    x = c.Q(x)
    return iv.mpf(x.numerator) / x.denominator


def widen(lo, hi, digits):
    """Interval [lo, hi] from decimal strings rounded to `digits` significant digits, widened outward by
    10^(1 - digits) relative (twice the worst rounding error) so it still contains the true endpoints."""
    lo, hi = mp.mpf(lo), mp.mpf(hi)
    rel = mp.mpf(10) ** (1 - digits)
    return iv.mpf([lo - abs(lo) * rel - mp.mpf("1e-60"), hi + abs(hi) * rel + mp.mpf("1e-60")])


def out_strs(x, digits=15):
    """Outward-rounded decimal strings of an interval: rounding to nearest after a one-unit outward step."""
    lo, hi = ends(x)
    rel = mp.mpf(10) ** (1 - digits)
    return [mp.nstr(lo - abs(lo) * rel, digits), mp.nstr(hi + abs(hi) * rel, digits)]


def cert(name, part):
    d = json.loads((c.RESULTS / "certified" / f"{name}_{part}.json").read_text())
    assert d["finite"]
    return widen(d["lo"], d["hi"], 25), mp.mpf(d["mid"])


def main():
    ex = json.loads((c.RESULTS / "dressed_exact.json").read_text())
    fl = json.loads((c.RESULTS / "dressed_float.json").read_text())["split"]
    ell = iv.mpf([ends(qiv(c.ELL_WINDOW[0]))[0], ends(qiv(c.ELL_WINDOW[1]))[1]])   # exact endpoints, outward
    out = {"columns": {}, "pieces": {}, "checks": {}}
    exact_in_ball = True
    float_dev = mp.mpf(0)
    for col, (poly, k) in MAP.items():
        a_iv, a_mid = cert(poly, "A")
        b_iv, _ = cert(poly, "B")
        b_exact = mp.mpf(ex["columns"][col]["B_soft_per_lambda_ell"]) / k
        exact_in_ball &= bool(b_exact in b_iv)
        float_dev = max(float_dev, abs(fl[poly]["A"] - a_mid), abs(fl[poly]["B"] - b_exact))
        A = a_iv * k
        bstr = ex["columns"][col]["B_soft_per_lambda_ell"]       # exact value printed to 30 digits
        B = widen(bstr, bstr, 30)
        zero = -A / B   # ell at which the universal soft column vanishes
        za, zb = ends(zero)
        ell_lo, ell_hi = ends(ell)
        out["columns"][col] = {
            "degree": ex["columns"][col]["degree"],
            "bare_C1_exact": ex["columns"][col]["bare_C1_exact"],
            "B_soft_exact_value": ex["columns"][col]["B_soft_per_lambda_ell"],
            "A_soft_enclosure": out_strs(A),
            "remainder_independent_B": ex["columns"][col]["remainder_independent"],
            "soft_zero_ell": [mp.nstr(za, 10), mp.nstr(zb, 10)],
            "soft_zero_inside_window": bool(zb >= ell_lo and za <= ell_hi),
        }
    ba = mp.mpf(ex["columns"][A3]["B_soft_per_lambda_ell"])
    a_a3 = widen(*out["columns"][A3]["A_soft_enclosure"], 15)
    b_a3 = widen(ex["columns"][A3]["B_soft_per_lambda_ell"], ex["columns"][A3]["B_soft_per_lambda_ell"], 30)
    for pid, (lo, hi) in c.LAMBDA_PIECES.items():
        lam = iv.mpf([ends(qiv(lo))[0], ends(qiv(hi))[1]])
        rows = {}
        a3col = lam * (a_a3 + ell * b_a3)
        for col, info in out["columns"].items():
            A = widen(*info["A_soft_enclosure"], 15)
            B = widen(info["B_soft_exact_value"], info["B_soft_exact_value"], 30)
            val = lam * (A + ell * B)
            va, vb = ends(val)
            rows[col] = {"universal_soft_column": [mp.nstr(va, 8), mp.nstr(vb, 8)],
                         "nonzero_on_piece": bool(va > 0 or vb < 0)}
        out["pieces"][pid] = {"lambda": [c.fstr(lo), c.fstr(hi)], "columns": rows,
                              "a3_response_per_unit_a3": [mp.nstr(ends(a3col)[0], 8), mp.nstr(ends(a3col)[1], 8)]}
    contacts = [k for k in MAP if not k.startswith("a3")]
    ratios = {k: mp.nstr(mp.mpf(out["columns"][k]["B_soft_exact_value"]) / ba, 8) for k in contacts}
    certified_nonzero = [k for k in contacts if out["columns"][k]["remainder_independent_B"]
                         and mp.mpf(out["columns"][k]["B_soft_exact_value"]) != 0]
    out["route_inputs"] = {
        "new_contacts": len(contacts),
        "bare_columns_zero": sum(out["columns"][k]["bare_C1_exact"] == "0" for k in contacts),
        "universal_B_nonzero": sum(mp.mpf(out["columns"][k]["B_soft_exact_value"]) != 0 for k in contacts),
        "certified_remainder_independent_nonzero": len(certified_nonzero),
        "certified_nonzero_names": certified_nonzero,
        "a3_B_nonzero_remainder_independent": bool(ba != 0),
        "same_order_as_a3": "lambda * ell (both columns are O(lambda ln E); bare parts vanish)",
        "B_ratio_to_a3_C1": ratios,
        "B_ratio_abs_range": [mp.nstr(min(abs(mp.mpf(v)) for v in ratios.values()), 6),
                              mp.nstr(max(abs(mp.mpf(v)) for v in ratios.values()), 6)],
        "soft_columns_nonzero_on_every_piece": all(r["nonzero_on_piece"] for p in out["pieces"].values()
                                                   for r in p["columns"].values()),
    }
    deg9 = ex["degree9_bare"]
    a3rng = [mp.mpf(x) for x in ex["a3_ell_response_range_abs"]]
    out["truncation"] = {
        name: {"bare_C1": v["bare_C1_exact"],
               "ratio_to_a3_ell_response": [mp.nstr(abs(mp.mpf(v["bare_C1"])) / a3rng[1], 6),
                                            mp.nstr(abs(mp.mpf(v["bare_C1"])) / a3rng[0], 6)]}
        for name, v in deg9.items()}
    out["checks"] = {"exact_B_inside_every_enclosure": exact_in_ball,
                     "float_split_max_abs_dev": mp.nstr(float_dev, 3),
                     "closed_form_I_mu_max_abs_diff": ex["closed_form_crosscheck_max_abs_diff"],
                     "smearing_moments": ex["smearing_moments"]}
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    c.wait_load()
    res = main()
    if args.write:
        c.write_json("results/probe2_summary.json", res)
    else:
        print(c.dumps(res), end="")
