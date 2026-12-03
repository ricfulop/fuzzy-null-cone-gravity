#!/usr/bin/env python3
"""Probe 3c: analysis of this audit's own cosmology fits (p3_cosmology_results.json) against the audited table.

  * best-fit chi2 per (release, SN, model): mine minus audited;
  * Delta chi2 (thawing, CPL minus LambdaCDM), the chi2 ordering claim, and Delta AIC / Delta BIC with
    k = 4 / 6 / 5 free parameters (+ SN intercept, common) and n = scalar data-vector length;
  * the same Delta chi2 without SDSS f sigma8 (double-counting probe) and with an assumed DESI-SDSS
    cross-correlation rho = +-0.3 (stress test only; no published cross-covariance is used);
  * the profile likelihood of the thawing amplitude A (Delta chi2 = 1 interval) against the audited
    posterior median and 68% interval.
Audited numbers are read from the committed cosmology_results.json bytes (git show); no audited module is imported.

Usage: python3 p3c_fit_analysis.py   (writes p3c_fit_analysis.json, about 1 s)
"""

from __future__ import annotations

import json
import math
import subprocess
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
OUT = HERE / "p3c_fit_analysis.json"
GATE6 = "90ccf207dba76260721ac9f98326e2b9e073a5d5"
G6DIR = "exploratory/wave14_gate5_6_noncl_ikkt_and_cosmology"
NDATA = {"DR2": 13, "DR1": 12, "DES-SN5YR": 1829, "Pantheon+": 1590, "fs8": 3, "planck": 3}
KEXTRA = {"LambdaCDM": 0, "CPL": 2, "thawing": 1}
COMBOS = [("DR2", "DES-SN5YR"), ("DR1", "DES-SN5YR"), ("DR2", "Pantheon+"), ("DR1", "Pantheon+")]


def audited():
    b = subprocess.run(["git", "-C", str(REPO), "show", f"{GATE6}:{G6DIR}/cosmology_results.json"],
                       capture_output=True, check=True).stdout
    return json.loads(b)


def profile_interval(A, chi):
    """Minimum by a parabola through the three lowest grid points; Delta chi2 = 1 crossings by linear interpolation."""
    A, chi = np.asarray(A, float), np.asarray(chi, float)
    o = np.argsort(A); A, chi = A[o], chi[o]
    i = int(np.argmin(chi)); i = min(max(i, 1), len(A) - 2)
    c2, c1, c0 = np.polyfit(A[i - 1:i + 2], chi[i - 1:i + 2], 2)
    a_min = -c1 / (2 * c2); chi_min = c0 - c1 * c1 / (4 * c2)
    lvl = chi_min + 1.0
    lo = hi = None
    for k in range(len(A) - 1):
        if (chi[k] - lvl) * (chi[k + 1] - lvl) < 0:
            x = A[k] + (lvl - chi[k]) * (A[k + 1] - A[k]) / (chi[k + 1] - chi[k])
            if x < a_min:
                lo = x
            elif hi is None:
                hi = x
    return {"A_min": float(a_min), "chi2_min": float(chi_min), "A_lo_dchi2_1": lo, "A_hi_dchi2_1": hi,
            "dchi2_at_A0": float(chi[0] - chi_min), "grid": A.tolist(), "chi2": chi.tolist()}


def main():
    mine = json.loads((HERE / "p3_cosmology_results.json").read_text())
    aud = audited()
    res = {"probe": "P3c fit analysis", "imports_from_audited_code": 0}
    fits = {(r["release"], r["sn"], r["model"]): r for r in mine["fits"]}
    rows, worst = [], 0.0
    for (rel, sn) in COMBOS:
        g = aud["groups"][f"{rel} {sn}"]
        n = NDATA[rel] + NDATA[sn] + NDATA["fs8"] + NDATA["planck"]
        row = {"release": rel, "sn": sn, "n_data": n}
        for m in ("LambdaCDM", "CPL", "thawing"):
            a = g[m]["chi2"]; b = fits[(rel, sn, m)]["my_bestfit"]["chi2"]
            row[m] = {"audited_chi2": a, "my_chi2": b, "mine_minus_audited": b - a}
            worst = max(worst, abs(b - a))
        for m in ("CPL", "thawing"):
            d_a = g[m]["chi2"] - g["LambdaCDM"]["chi2"]
            d_m = row[m]["my_chi2"] - row["LambdaCDM"]["my_chi2"]
            k = KEXTRA[m]
            row[f"delta_{m}_vs_LCDM"] = {
                "audited_dchi2": d_a, "my_dchi2": d_m,
                "my_daic": d_m + 2 * k, "audited_daic": g[m]["delta_vs"]["LambdaCDM"]["aic"],
                "my_dbic": d_m + k * math.log(n), "audited_dbic": g[m]["delta_vs"]["LambdaCDM"]["bic"]}
        row["ordering_LCDM_gt_thawing_gt_CPL_mine"] = bool(row["LambdaCDM"]["my_chi2"] > row["thawing"]["my_chi2"] > row["CPL"]["my_chi2"])
        rows.append(row)
    res["fits"] = rows
    res["max_abs_my_minus_audited_chi2"] = worst
    res["ordering_holds_all_combos"] = all(r["ordering_LCDM_gt_thawing_gt_CPL_mine"] for r in rows)
    res["max_abs_daic_dbic_mismatch"] = max(abs(r[f"delta_{m}_vs_LCDM"][f"my_d{c}"] - r[f"delta_{m}_vs_LCDM"][f"audited_d{c}"])
                                            for r in rows for m in ("CPL", "thawing") for c in ("aic", "bic"))

    nof = {}
    for r in mine["no_fs8_and_cross_cov"]:
        nof[(r["release"], r["sn"], r["model"], r["rho"])] = r["components"]["chi2"]
    dc = []
    for (rel, sn) in COMBOS:
        fit = {m: fits[(rel, sn, m)]["my_bestfit"]["chi2"] for m in ("LambdaCDM", "CPL", "thawing")}
        for m in ("CPL", "thawing"):
            e = {"release": rel, "sn": sn, "model": m, "dchi2_with_fs8": fit[m] - fit["LambdaCDM"]}
            if (rel, sn, m, None) in nof:
                e["dchi2_without_fs8"] = nof[(rel, sn, m, None)] - nof[(rel, sn, "LambdaCDM", None)]
                e["shift_without_fs8"] = e["dchi2_without_fs8"] - e["dchi2_with_fs8"]
            for rho in (0.3, -0.3):
                if (rel, sn, m, rho) in nof:
                    e[f"dchi2_rho_{rho:+.1f}"] = nof[(rel, sn, m, rho)] - nof[(rel, sn, "LambdaCDM", rho)]
                    e[f"shift_rho_{rho:+.1f}"] = e[f"dchi2_rho_{rho:+.1f}"] - e["dchi2_with_fs8"]
            dc.append(e)
    res["double_counting"] = dc
    res["max_abs_shift_without_fs8"] = max(abs(e["shift_without_fs8"]) for e in dc if "shift_without_fs8" in e)
    res["max_abs_shift_rho_pm0p3"] = max(abs(e[k]) for e in dc for k in e if k.startswith("shift_rho"))

    prof = {}
    for (rel, sn) in (("DR2", "DES-SN5YR"), ("DR1", "Pantheon+")):
        pts = [(r["A"], r["chi2"]) for r in mine["thawing_profile"] if r["release"] == rel and r["sn"] == sn]
        p = profile_interval([x[0] for x in pts], [x[1] for x in pts])
        t = aud["groups"][f"{rel} {sn}"]["thawing"]
        pc = t["posterior_percentiles_2_5_16_50_84_97_5"]["A"]
        p.update({"n_grid_points": len(pts), "audited_best_fit_A": t["best_fit"]["A"], "audited_posterior_median_A": pc[2],
                  "audited_posterior_68": [pc[1], pc[3]],
                  "profile_min_minus_my_free_fit_chi2": p["chi2_min"] - fits[(rel, sn, "thawing")]["my_bestfit"]["chi2"],
                  "dchi2_at_A0_minus_my_dchi2_vs_LCDM": p["dchi2_at_A0"] - (fits[(rel, sn, "LambdaCDM")]["my_bestfit"]["chi2"]
                                                                       - fits[(rel, sn, "thawing")]["my_bestfit"]["chi2"])})
        prof[f"{rel} {sn}"] = p
    res["thawing_profile"] = prof
    OUT.write_text(json.dumps(res, indent=2, allow_nan=False) + "\n")
    print(json.dumps({k: v for k, v in res.items() if k not in ("fits", "double_counting")}, indent=1))
    for e in dc:
        print(e)


if __name__ == "__main__":
    main()
