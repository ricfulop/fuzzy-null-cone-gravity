#!/usr/bin/env python3
"""Post-verdict construction check of the 95% limits on the Yukawa strength alpha.

Outside the frozen gate: design_gate.json, sources.json, verify.py and results.json are not changed.

Sources, recorded in construction_results.json:
  1. Table 11.4 (Sec. 11.4) and App. A.1 of J. G. Lee, PhD thesis, University of Washington (2020),
     read through the alphaXiv extraction on 2026-12-04. The PRL (arXiv:2002.11761) gives the
     signed +alpha and -alpha limits only in its Supplemental Material, which was not read.
  2. Abstract of Tan et al., Phys. Rev. Lett. 124, 051301 (2020), read through the APS abstract page
     by a summarising fetch that returned one sentence in two pieces. The article body was not read.

Checks:
  A. |alpha95| is the upper edge of the symmetric window [-x, x] that holds 95.45% (2 sigma) of
     N(alpha*, sigma). The thesis text writes 0.95 for this integral; the table matches 0.9545.
  B. Crossings of alpha = 1 and alpha = 8/3, log-linear in ln(lambda) between adjacent rows.
     The |alpha95| column gives about 38.6 um (headline) and 30.2 um (toroidal R).
     The signed +alpha95 column (Delta chi^2 = 6.17) gives about 40.7 um for alpha = 1.
  C. The label fixtures in board #155 and #211 flip as stated.
  D. The C04 gate rule applied to the HUST abstract.
  E. The |alpha95| column equals the one-sided edge alpha* + z sigma, z = Phi^-1(0.9545), to within 1 %.

Run:  PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=2 python3 -B construction_check.py
"""
import hashlib
import json
import math
import os
from statistics import NormalDist

import verify as v

HERE = os.path.dirname(os.path.abspath(__file__))

# Table 11.4 rows: (lambda [mm], alpha*, sigma_alpha, +alpha95, -alpha95, |alpha95|)
ROWS = [
    (0.0100, 1530.0, 923.0, 3990.0, -520.0, 3090.0),
    (0.0110, 668.0, 406.0, 1730.0, -232.0, 1350.0),
    (0.0130, 176.0, 108.0, 465.0, -63.5, 359.0),
    (0.0140, 102.0, 63.0, 268.0, -37.3, 208.0),
    (0.0160, 40.3, 25.3, 106.0, -15.2, 83.0),
    (0.0180, 18.9, 12.0, 49.4, -7.36, 39.2),
    (0.0200, 10.1, 6.47, 26.3, -4.02, 21.0),
    (0.0220, 5.91, 3.83, 15.4, -2.41, 12.4),
    (0.0250, 3.03, 2.0, 7.9, -1.27, 6.4),
    (0.0280, 1.75, 1.17, 4.51, -0.886, 3.73),
    (0.0320, 0.963, 0.661, 2.56, -0.507, 2.08),
    (0.0350, 0.663, 0.464, 1.77, -0.36, 1.45),
    (0.0400, 0.394, 0.286, 1.06, -0.226, 0.877),
    (0.0450, 0.257, 0.194, 0.699, -0.157, 0.585),
    (0.0500, 0.179, 0.142, 0.494, -0.117, 0.419),
    (0.0560, 0.124, 0.104, 0.35, -0.0884, 0.3),
    (0.0630, 0.0862, 0.078, 0.251, -0.0685, 0.218),
    (0.0710, 0.0601, 0.06, 0.183, -0.055, 0.162),
    (0.0790, 0.0437, 0.0485, 0.14, -0.0469, 0.126),
    (0.0890, 0.0304, 0.0393, 0.106, -0.0407, 0.097),
    (0.1000, 0.021, 0.0326, 0.0813, -0.0365, 0.0766),
]
COL = {"plus": 3, "minus": 4, "abs": 5}
COVERAGE_2SIGMA = math.erf(2.0 / math.sqrt(2.0))  # 0.9544997...
COVERAGE_TEXT = 0.95                               # what the thesis text writes
REL_TOL = 0.005                                    # 0.5 % relative tolerance on table values

CROSSINGS = {
    "abs_alpha95_equals_1": ("abs", 0.0350, 0.0400, 1.0),
    "abs_alpha95_equals_8_3": ("abs", 0.0280, 0.0320, 8.0 / 3.0),
    "plus_alpha95_equals_1": ("plus", 0.0400, 0.0450, 1.0),
    "plus_alpha95_equals_8_3": ("plus", 0.0280, 0.0320, 8.0 / 3.0),
    "minus_alpha95_magnitude_equals_1": ("minus", 0.0250, 0.0280, 1.0),
}

# (lambda [um], alpha tested, column, expected excluded?)
FIXTURES = [
    (40.0, 1.0, "abs", True),
    (40.0, 1.0, "plus", False),
    (45.0, 0.6, "abs", True),
    (45.0, 0.6, "plus", False),
]

HUST_RECORD = {
    "paper": "Tan et al., Phys. Rev. Lett. 124, 051301 (2020)",
    "doi": "10.1103/PhysRevLett.124.051301",
    "title_as_indexed": "Improvement for Testing the Gravitational Inverse-Square Law at the Submillimeter Range",
    "index_check": "Scite verify_papers, 2026-12-04: verified; year 2020; no editorial notices; no contrasting evidence",
    "abstract_page": "https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.124.051301",
    "read_method": "summarising page fetch; the sentence came back in two pieces of at most 120 characters",
    "quote_piece_1": "The result shows that, at a 95% confidence level, the gravitational inverse-square law holds (|α|≤1)",
    "quote_piece_2": "down to a length scale λ=48  μm.",
    "body_read": False,
}


def phi(z):
    """Standard normal cumulative distribution function."""
    return 0.5 * (1.0 + math.erf(z / math.sqrt(2.0)))


def window_edge(mu, sigma, coverage):
    """Return x > 0 with phi((x-mu)/sigma) - phi((-x-mu)/sigma) = coverage (bisection)."""
    def f(x):
        return phi((x - mu) / sigma) - phi((-x - mu) / sigma) - coverage
    lo, hi = 0.0, mu + 40.0 * sigma + 1.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0.0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def window_check(coverage):
    """Worst relative deviation of the table's |alpha95| from the symmetric window edge."""
    worst, detail = 0.0, []
    for lam, mu, sig, _plus, _minus, abs95 in ROWS:
        edge = window_edge(mu, sig, coverage)
        dev = abs(edge - abs95) / abs95
        worst = max(worst, dev)
        detail.append({"lambda_um": round(1000.0 * lam, 1), "window_edge": edge,
                       "table_abs95": abs95, "rel_dev": dev})
    return worst, detail


def one_sided_check():
    """Worst relative deviation of |alpha95| from alpha* + z sigma, z = Phi^-1(0.9545).

    When the lower edge of the symmetric window carries little mass, its upper edge is the
    one-sided Gaussian quantile. This is an interpretation check, not a second construction.
    """
    z = NormalDist().inv_cdf(COVERAGE_2SIGMA)
    worst, detail = 0.0, []
    for lam, mu, sig, _plus, _minus, abs95 in ROWS:
        approx = mu + z * sig
        dev = abs(approx - abs95) / abs95
        worst = max(worst, dev)
        detail.append({"lambda_um": round(1000.0 * lam, 1), "mu_plus_z_sigma": approx,
                       "table_abs95": abs95, "rel_dev": dev})
    return z, worst, detail


def value_at(lam_mm, col):
    """Table value (magnitude) in column col at lambda = lam_mm."""
    for row in ROWS:
        if abs(row[0] - lam_mm) < 1e-12:
            return abs(row[COL[col]])
    raise KeyError(lam_mm)


def log_cross_um(lam_a, y_a, lam_b, y_b, level):
    """Lambda (um) where y = level, log-linear in ln(lambda) between two adjacent rows."""
    t = (math.log(y_a) - math.log(level)) / (math.log(y_a) - math.log(y_b))
    return 1000.0 * math.exp(math.log(lam_a) + t * (math.log(lam_b) - math.log(lam_a)))


def crossings():
    out = {}
    for name, (col, la, lb, level) in CROSSINGS.items():
        out[name] = log_cross_um(la, value_at(la, col), lb, value_at(lb, col), level)
    return out


def fixture_check():
    rows = []
    for lam_um, alpha_test, col, expect in FIXTURES:
        limit = value_at(lam_um / 1000.0, col)
        excluded = bool(limit < alpha_test)
        rows.append({"lambda_um": lam_um, "alpha_test": alpha_test, "column": col,
                     "limit": limit, "excluded": excluded, "expected": expect,
                     "ok": excluded == expect})
    return rows


def monotone_ok():
    ok = True
    for prev, nxt in zip(ROWS, ROWS[1:]):
        ok = ok and nxt[3] < prev[3] and nxt[5] < prev[5]
    return bool(ok)


def c04_rule(lam_um, cl_percent, bound):
    """C04 gate rule: VERIFIED if the paper states a 95% unit-strength crossing at 48 um."""
    if cl_percent == 95 and lam_um == 48 and bound == "abs_alpha_le_1":
        return "VERIFIED"
    return "NOT_VERIFIED"


def _sha256(path):
    with open(path, "rb") as fh:
        return hashlib.sha256(fh.read()).hexdigest()


def run():
    w2, detail2 = window_check(COVERAGE_2SIGMA)
    wtext, _ = window_check(COVERAGE_TEXT)
    z1, w1, detail1 = one_sided_check()
    cross = crossings()
    fix = fixture_check()
    c04 = c04_rule(48, 95, "abs_alpha_le_1")
    with open(os.path.join(HERE, "results.json"), encoding="utf-8") as fh:
        verdicts = dict(json.load(fh)["verdicts"])
    verdicts["C04"] = c04
    overall = v.overall(verdicts)
    checks = {
        "window_2sigma_within_tolerance": bool(w2 <= REL_TOL),
        "one_sided_edge_within_1_percent": bool(w1 <= 0.01),
        "table_rows_monotone": monotone_ok(),
        "abs_crossing_1_near_38_6_um": bool(38.5 < cross["abs_alpha95_equals_1"] < 38.8),
        "abs_crossing_8_3_near_30_um": bool(30.0 < cross["abs_alpha95_equals_8_3"] < 30.5),
        "plus_crossing_1_near_40_7_um": bool(40.5 < cross["plus_alpha95_equals_1"] < 40.9),
        "plus_crossing_8_3_near_31_7_um": bool(31.5 < cross["plus_alpha95_equals_8_3"] < 31.9),
        "minus_crossing_1_near_26_9_um": bool(26.5 < cross["minus_alpha95_magnitude_equals_1"] < 27.3),
        "label_fixtures_flip_as_stated": bool(all(r["ok"] for r in fix)),
        "c04_verified_on_abstract": bool(c04 == "VERIFIED"),
        "overall_if_c04_verified": bool(overall == "VERIFIED"),
    }
    result = {
        "schema_version": 1,
        "track": "wave25_E_short_range_crosscheck",
        "scope": "post-verdict construction check; outside the frozen gate; frozen files unchanged",
        "frozen_sha256": {name: _sha256(os.path.join(HERE, name))
                          for name in ("design_gate.json", "results.json", "sources.json", "verify.py")},
        "thesis_table_11_4": {
            "citation": "J. G. Lee, PhD thesis, University of Washington (2020)",
            "locators": ["Sec. 11.4 Yukawa fits (text on the sign and |alpha| constructions)",
                         "Table 11.4 (lambda, alpha*, sigma, +alpha95, -alpha95, |alpha95|, chi^2)",
                         "App. A.1 data list (run6302 at s = 49.6 +- 0.7 um)"],
            "read_via": "alphaXiv extraction, 2026-12-04",
            "rows": [list(r) for r in ROWS],
        },
        "construction_reading": {
            "signed_pm_alpha95": "Delta chi^2 = 6.17 surface (thesis Sec. 11.4 text)",
            "abs_alpha95": "symmetric Gaussian window of N(alpha*, sigma): integral from -|alpha95| to +|alpha95| "
                           "equals 2-sigma coverage 0.9545 (text writes 0.95)",
            "chi2_two_dof_coverage_of_6p17": 1.0 - math.exp(-6.17 / 2.0),
        },
        "coverage": {"two_sigma": COVERAGE_2SIGMA, "text_writes": COVERAGE_TEXT},
        "window_check_2sigma": {"worst_rel_dev": w2, "rows": detail2},
        "window_check_text_0p95": {"worst_rel_dev": wtext,
                                   "reproduces_table": bool(wtext <= REL_TOL)},
        "one_sided_edge": {"z_two_sigma": z1, "worst_rel_dev": w1, "rows": detail1,
                           "reading": "abs95 equals alpha* + z sigma to within the tolerance; "
                                      "the lower edge carries little mass"},
        "crossings_um": cross,
        "label_fixtures": fix,
        "run6302": {"separation_um": "49.6 +- 0.7", "N120_fNm": "1.7514 +- 0.3756",
                    "note": "listed in App. A.1; below the 52 um floor in the PRL text"},
        "hust_abstract": HUST_RECORD,
        "c04_verdict": c04,
        "overall_if_c04_verified": overall,
        "checks": checks,
        "all_checks_pass": bool(all(checks.values())),
    }
    out = os.path.join(HERE, "construction_results.json")
    with open(out, "w", encoding="utf-8") as fh:
        json.dump(result, fh, indent=2, sort_keys=True, allow_nan=False)
        fh.write("\n")
    return result


if __name__ == "__main__":
    res = run()
    print(json.dumps({"all_checks_pass": res["all_checks_pass"],
                      "crossings_um": res["crossings_um"],
                      "window_check_2sigma_worst": res["window_check_2sigma"]["worst_rel_dev"],
                      "window_check_text_0p95_worst": res["window_check_text_0p95"]["worst_rel_dev"],
                      "c04": res["c04_verdict"], "overall_if_c04_verified": res["overall_if_c04_verified"]},
                     indent=2, sort_keys=True, allow_nan=False))
