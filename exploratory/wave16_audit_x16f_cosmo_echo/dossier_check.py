"""X16F probe 4: check 16F's falsifier dossier v1 against its own fits, DESI DR2 and this audit.

Reads 16F's committed JSON from `git show 39e51fa:<path>` (data only; no code is executed).
"""
import json
import subprocess
from math import sqrt

import numpy as np
from scipy.stats import norm

from audit_common import HERE, load, pinned, save

REPO = HERE.parents[1]
COMMIT = "39e51fae62d53faf9dab2fea2c41ace140b1a04e"
FOLDER = "exploratory/wave16_track16f_cosmo_echo_robustness"


def strict_loads(text):
    def bad(token):
        raise ValueError(f"non-RFC-8259 constant {token}")
    return json.loads(text, parse_constant=bad)


def show(name):
    return subprocess.run(["git", "-C", str(REPO), "show", f"{COMMIT}:{FOLDER}/{name}"], capture_output=True,
                          text=True, check=True).stdout


def numeric_paths(obj, prefix=""):
    if isinstance(obj, dict):
        return [p for k, v in obj.items() for p in numeric_paths(v, f"{prefix}/{k}")]
    if isinstance(obj, list):
        return [p for i, v in enumerate(obj) for p in numeric_paths(v, f"{prefix}/{i}")]
    return [prefix] if isinstance(obj, (int, float)) and not isinstance(obj, bool) else []


def crossing_z(w0, wa):
    # w(a) = w0 + wa (1 - a) = -1  ->  1 - a = -(1 + w0) / wa
    x = -(1.0 + w0) / wa
    return x / (1.0 - x) if 0.0 < x < 1.0 else None


def desi_bin(z_target=0.934, kind="DM_over_rs"):
    mean = pinned("desi_dr2_mean")
    cov = np.loadtxt(pinned("desi_dr2_cov"))
    rows = [ln.split() for ln in mean.read_text().splitlines() if ln.strip() and not ln.startswith("#")]
    for i, (z, v, k) in enumerate(rows):
        if abs(float(z) - z_target) < 1e-3 and k == kind:
            return float(v), float(sqrt(cov[i, i]))
    raise KeyError(z_target)


def main():
    out = {"commit": COMMIT, "findings": []}
    dossier = strict_loads(show("falsifier_dossier_v1.json"))
    cosmo = strict_loads(show("cosmology_results.json"))
    valid = strict_loads(show("validation_results.json"))
    echo16 = strict_loads(show("echo_results.json"))
    out["strict_json"] = True
    out["ids"] = [d["id"] for d in dossier]
    out["labels"] = sorted({d["label"] for d in dossier})

    def note(kind, entry, text, **numbers):
        out["findings"].append({"severity": kind, "entry": entry, "text": text, **numbers})

    # w(z) entries against the primary grid cell and the 1.4x accuracy validation
    for d in dossier[:2]:
        sn = d["current"]["sample"]
        cell = next(g for g in cosmo["grid"] if g["sn"] == sn and g["cmb"] == "TTTEEE+low" and not g["rsd"]
                    and g["prior"] == "wave15")
        w0, wa = cell["CPL"]["theta"][7:9]
        zc = crossing_z(w0, wa)
        q = cell["nonphantom"]["chi2"] - cell["CPL"]["chi2"]
        acc = valid[sn]["difference"]
        fc = d["forecast"]["Euclid_DR1"]
        dm_dev = max(abs(a - b) for m in ("CPL", "nonphantom")
                     for a, b in zip(fc[m]["DM_over_rd"], cell[m]["derived"]["distance_forecast"]["DM_over_rd"]))
        z_one = [float(norm.isf(p)) for p in (hi for lo, hi in d["current"]["uncertainty"]["monte_carlo_p_intervals"].values())]
        rec = {"value": d["current"]["value"], "grid_q": q, "grid_q_field": cell["q"], "crossing_z": d["current"]["best_fit_crossing_z"],
               "crossing_z_recomputed": zc, "accuracy_shift": d["current"]["uncertainty"]["numerical_accuracy_shift"],
               "validation_shift": acc, "euclid_dm_max_abs_dev_vs_grid": dm_dev,
               "one_sided_z_reported": d["current"]["uncertainty"]["one_sided_z_range_across_two_tangent_nulls"],
               "one_sided_z_from_upper_p": z_one,
               "euclid_dm_max_split_cpl_vs_np": max(abs(a - b) for a, b in zip(fc["CPL"]["DM_over_rd"], fc["nonphantom"]["DM_over_rd"])),
               "euclid_dh_max_split_cpl_vs_np": max(abs(a - b) for a, b in zip(fc["CPL"]["DH_over_rd"], fc["nonphantom"]["DH_over_rd"]))}
        out[d["id"]] = rec
        ok = abs(rec["value"] - q) < 1e-9 and abs(zc - rec["crossing_z"]) < 1e-9 and abs(acc - rec["accuracy_shift"]) < 1e-12
        note("VERIFIED_PASS" if ok else "MAJOR", d["id"], "value, crossing redshift and accuracy shift equal the committed fit",
             value=rec["value"], crossing_z=zc)
        split = rec["euclid_dm_max_split_cpl_vs_np"]
        note("VERIFIED_PASS" if dm_dev < 1e-3 * split else "MINOR", d["id"],
             "Euclid DR1 model distances agree with the committed grid-cell derived distances to well below the "
             "CPL/non-phantom split (a separate CAMB evaluation, not an independent forecast)", max_abs_dev=dm_dev,
             model_split=split)
        if d["label"] != "phenomenological":
            note("MAJOR", d["id"], "label is not phenomenological")
        lo_rep = min(rec["one_sided_z_reported"])
        lo_mc = min(z_one)
        note("MINOR", d["id"], "the quoted one-sided z range uses Monte Carlo point estimates; the upper ends of the "
             "tabulated p intervals give a lower edge of z", reported_low=lo_rep, low_from_interval=lo_mc)
        cal_path = HERE / "cosmo_calibration_results.json"
        if cal_path.exists():
            cal = load("cosmo_calibration_results.json")[sn]
            sup_p = cal["sup_p_over_tested_nulls"]
            z_sup = float(norm.isf(sup_p))
            rec["audit_sup_p_nonlinear"] = sup_p
            rec["audit_z_one_sided_at_sup_p"] = z_sup
            sev = "MAJOR" if z_sup < lo_rep - 0.3 else ("MINOR" if z_sup < lo_rep - 0.1 else "VERIFIED_PASS")
            note(sev, d["id"], "tangent-null z range versus this audit's nonlinear-in-dark-energy calibration "
                 "(supremum p over the tested null points)", reported_low=lo_rep, audit_z=z_sup, audit_p=sup_p)

    # BAO entry against the pinned DESI DR2 file
    d = next(d for d in dossier if d["id"] == "bao-z0934")
    v, s = desi_bin()
    dr3 = d["forecast"]["conditional_DR3_sigma"]
    out["bao-z0934"] = {"value": d["current"]["value"], "desi_value": v, "sigma": d["current"]["uncertainty"]["one_sigma"],
                        "desi_sigma": s, "dr3_sigma": dr3, "dr3_sigma_recomputed": s * sqrt(3.0 / 5.0),
                        "numeric_fields": numeric_paths(d)}
    out["bao-z0934"]["has_model_prediction"] = any(
        any(tag in path.lower() for tag in ("pred", "model", "lcdm", "theory")) for path in out["bao-z0934"]["numeric_fields"])
    ok = abs(v - d["current"]["value"]) < 1e-8 and abs(s - out["bao-z0934"]["sigma"]) < 1e-10 and abs(dr3 - s * sqrt(0.6)) < 1e-12
    note("VERIFIED_PASS" if ok else "MAJOR", "bao-z0934", "measured value, sigma and the 3/5-year exposure scaling match DESI DR2", value=v, sigma=s)
    if not out["bao-z0934"]["has_model_prediction"]:
        note("MINOR", "bao-z0934", "the entry carries no frozen LCDM prediction for D_M(0.934)/r_d, so the 3-sigma residual "
             "threshold cannot be evaluated from the dossier alone")

    # echo entries against 16F's echo results and this audit's gate-matched calibration
    audit = load("echo_audit_results.json")
    for d in dossier[3:]:
        ev = d["id"].removeprefix("echo-")
        e = echo16["events"][ev]
        rank = d["current"]["nominal_slide_rank"]
        rec = {"value": d["current"]["value"], "echo_on_stat": e["on_stat"], "rank": rank, "echo_rank": e["slide_rank"]["p_rank"],
               "familywise_p_max": d["threshold"]["familywise_p_max"], "status": d["status"]}
        dom = audit[ev]["domains"]
        rec["audit_gate_matched_p"] = {k: v["gated_vs_gate_matched_bg"]["p"] for k, v in dom.items()}
        ind = audit[ev]["independence"]
        rec["independent_windows"] = ind["independent_per_detector"]
        rec["min_resolvable_p"] = ind["min_resolvable_p"]
        out[d["id"]] = rec
        ok = abs(rec["value"] - e["on_stat"]) < 1e-12 and abs(rank - e["slide_rank"]["p_rank"]) < 1e-15
        note("VERIFIED_PASS" if ok else "MAJOR", d["id"], "value and nominal rank equal 16F's echo results", value=rec["value"], rank=rank)
        if "gate" not in json.dumps(d).lower():
            ratio = rec["audit_gate_matched_p"]["raw"] / rank
            note("MAJOR" if ratio > 3 else "MINOR", d["id"], "the entry records the gated statistic and nominal rank "
                 "without the gate-exchangeability caveat; ratio of gate-matched to nominal p shown",
                 ratio=ratio, **rec["audit_gate_matched_p"])
        if "min_resolvable_p" in rec and rec["min_resolvable_p"] > rec["familywise_p_max"]:
            note("MAJOR", d["id"], "the threshold cannot be crossed with 32 s of data: the smallest resolvable p from "
                 "independent windows exceeds the familywise threshold", min_resolvable_p=rec["min_resolvable_p"],
                 threshold=rec["familywise_p_max"])
    save("dossier_check_results.json", out)
    for f in out["findings"]:
        print(f["severity"], f["entry"], f["text"][:90])


if __name__ == "__main__":
    main()
