"""Exterior validation tables: Leaver QNMs vs published values, low-frequency greybody vs the
Brito-Cardoso-Pani analytic formula, maximum superradiant amplification vs Maggio et al. 2019,
grid holdout interpolation errors, and the a = 0 Teukolsky vs Regge-Wheeler basis check.
Writes data/qnm_validation.json, data/greybody_validation.json, data/zmax_validation.json,
data/holdout_errors.json, data/convention_check.json."""
from __future__ import annotations

import json
import math
import sys

import mpmath as mp
import numpy as np
from scipy.optimize import minimize_scalar

import echo
import kerr_core as kc
import teukolsky_radial as tr
import wall_model as wm

# published l = m = 2, n = 0, s = -2 values (M omega, M = 1)
QNM_REFS = [
    {"a": 0.0, "omega": [0.37367166, -0.08896229],
     "source": "Blazquez-Salcedo, Khoo, Kunz & Gonzalez-Romero, arXiv:2312.10754v2, Table 1 (polar-led), p. 16; "
               "4-digit cross-reference 0.3737 - 0.0890i in Berti, Cardoso & Starinets, arXiv:0905.2975v2, p. 33"},
    {"a": 0.25, "omega": [0.41051791, -0.08804765],
     "source": "Huang & Li, arXiv:2512.23510v2, Table II, p. 6"},
    {"a": 0.5, "omega": [0.46412303, -0.08563883],
     "source": "Huang & Li, arXiv:2512.23510v2, Table II, p. 6"},
    {"a": 0.68965517, "omega": [0.52807220, -0.08117468],
     "source": "Blazquez-Salcedo, Khoo, Kunz & Gonzalez-Romero, arXiv:2312.10754v2, Table 1 (polar-led), p. 16"},
    {"a": 0.75, "omega": [0.55681739, -0.07860254],
     "source": "Huang & Li, arXiv:2512.23510v2, Table II, p. 6"},
    {"a": 0.8, "omega": [0.58601697, -0.07562955],
     "source": "Huang & Li, arXiv:2512.23510v2, Table III (m = 2), p. 6"},
    {"a": 0.9, "omega": [0.67161427, -0.06486924],
     "source": "Huang & Li, arXiv:2512.23510v2, Table IV, p. 8"},
]
TOL_QNM = 1e-6


def qnm_table():
    rows = []
    for ref in QNM_REFS:
        g = complex(*ref["omega"])
        w, info = kc.qnm_leaver(ref["a"], 2, 2, guess=g, nterms=300, dps=25)
        rel = abs(w - g) / abs(g)
        rows.append({"a": ref["a"], "published": ref["omega"], "computed": [w.real, w.imag], "rel_err": rel,
                     "published_digits": 8, "cf_residual": float(info["cf_residual"]),
                     "depth_change": float(info["depth_change"]), "pass": bool(rel <= TOL_QNM), "source": ref["source"]})
    return {"tolerance_rel": TOL_QNM, "rows": rows, "all_pass": all(r["pass"] for r in rows)}


def bcp_lowfreq_greybody(a, w, l=2, s=-2, m=2):
    """Brito, Cardoso & Pani, Superradiance, arXiv:1501.06570v8, Eqs. (4.103)-(4.104), p. 62:
    Gamma = -Z, Z = Z0 [(l-s)!(l+s)!/(l!)^2]^2 with
    Z0 = -8 r+ k w^(2l+1) b^(2l) [(l!)^2/((2l)!(2l+1)!!)]^2 prod_{n=1}^{l} (1 + (k/(pi r+ T))^2/n^2) ... (M = 1),
    where k = w - m Omega_H, b = r+ - r-, and T = (r+ - r-)/(4 pi r+^2) as defined on that page."""
    rp, rm = kc.horizons(a)
    b = rp - rm
    k = w - m * kc.omega_h(a)
    T = b / (4 * math.pi * rp * rp)
    dfact = 1.0
    for j in range(1, 2 * l + 2, 2):
        dfact *= j
    pre = (math.factorial(l) ** 2 / (math.factorial(2 * l) * dfact)) ** 2
    prod = 1.0
    for n in range(1, l + 1):
        prod *= 1 + (k / (math.pi * rp * T)) ** 2 / n ** 2
    # BCP write the product as prod (1 + 4 k^2 ... ); with their T this equals the form above
    Z0 = -8 * rp * k * w ** (2 * l + 1) * b ** (2 * l) * pre * prod
    sfac = (math.factorial(l - s) * math.factorial(l + s) / math.factorial(l) ** 2) ** 2
    return -Z0 * sfac


def greybody_table():
    rows = []
    for a in (0.0, 0.69, 0.9):
        for w in (0.0025, 0.005, 0.01, 0.02):
            p = tr.teukolsky_problem(a, w, -2, 2, 2)
            S = tr.smatrix(p)
            G = float(S["greybody"])
            Ga = bcp_lowfreq_greybody(a, w)
            rows.append({"a": a, "omega": w, "teukolsky": G, "bcp_lowfreq": Ga, "rel_dev": abs(G - Ga) / abs(Ga),
                         "rel_dev_over_omega": abs(G - Ga) / abs(Ga) / w})
    # the leading-order formula is exact as w -> 0: require rel_dev/w bounded and rel_dev(0.0025) <= 2%
    small = [r for r in rows if r["omega"] == 0.0025]
    return {"source": "Brito, Cardoso & Pani, arXiv:1501.06570v8, Eqs. (4.103)-(4.104), p. 62 (T as defined there)",
            "rows": rows, "criterion": "rel_dev at omega = 0.0025 <= 0.02 and rel_dev decreasing with omega",
            "all_pass": all(r["rel_dev"] <= 0.02 for r in small) and
            all(rows[i]["rel_dev"] < rows[i + 1]["rel_dev"] for i in range(len(rows) - 1)
                if rows[i]["a"] == rows[i + 1]["a"])}


def zmax(a):
    mO = 2 * kc.omega_h(a)

    def amp(w):
        p = tr.teukolsky_problem(a, w, -2, 2, 2)
        S = tr.smatrix(p)
        return abs(complex(S["R_inf"])) ** 2 - 1.0

    xs = np.linspace(0.70, 0.995, 24) * mO
    vals = [amp(x) for x in xs]
    j = int(np.argmax(vals))
    lo, hi = xs[max(j - 1, 0)], xs[min(j + 1, len(xs) - 1)]
    r = minimize_scalar(lambda x: -amp(x), bounds=(lo, hi), method="bounded", options={"xatol": 1e-5})
    return {"a": a, "m_Omega_H": mO, "omega_at_max": float(r.x), "Z_max": float(-r.fun), "scan_max": float(max(vals))}


def zmax_table():
    rows = [zmax(a) for a in (0.69, 0.7, 0.79, 0.9)]
    return {"source": "Maggio, Cardoso, Dolan & Pani, PRD 99, 064007 (2019), arXiv:1807.08840v3, Sec. IV and Fig. 5, "
                      "pp. 10-11: an absorption of at least about 0.3% (6%) is needed for chi <~ 0.7 (0.9)",
            "rows": rows,
            "check": "Z_max(0.7) within [0.002, 0.004] and Z_max(0.9) within [0.04, 0.08]",
            "pass": bool(0.002 <= rows[1]["Z_max"] <= 0.004 and 0.04 <= rows[3]["Z_max"] <= 0.08)}


def holdout_table():
    out = {}
    for tag, hold in (("a0p69", "holdout_a0p69"), ("a0p79", "holdout_a0p79")):
        bh = echo.BHInterp(tag)
        rows = echo.holdout_errors(bh, hold)
        out[tag] = {"rows": rows, "max_R_abs_err": max(r["R_abs_err"] for r in rows),
                    "max_T_abs_err": max(r["T_abs_err"] for r in rows)}
    out["tolerance_abs"] = 1e-4
    out["pass"] = all(out[t]["max_R_abs_err"] <= 1e-4 and out[t]["max_T_abs_err"] <= 1e-4 for t in ("a0p69", "a0p79"))
    return out


def convention_table():
    fams = [wm.Ohmic(gamma=0.1), wm.Ohmic(gamma=0.5), wm.Drude(gamma=0.5, W=1.0)]
    return echo.convention_check(fams, eps=1e-40)


def dump(name, obj):
    with open(f"data/{name}.json", "w") as fh:
        json.dump(obj, fh, indent=1, allow_nan=False)
    print(name, "written", flush=True)


if __name__ == "__main__":
    jobs = {"qnm_validation": qnm_table, "greybody_validation": greybody_table, "zmax_validation": zmax_table,
            "holdout_errors": holdout_table, "convention_check": convention_table}
    for k in sys.argv[1:] or list(jobs):
        dump(k, jobs[k]())
