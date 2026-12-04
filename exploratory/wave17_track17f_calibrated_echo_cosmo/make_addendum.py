"""Compose falsifier_dossier_v2_1_addendum.json: a dated addendum registered BEFORE the on-source echo evaluation.

It adds one secondary echo analysis (a transient veto) motivated only by background diagnostics; the primary
analysis of falsifier_dossier_v2.json and its verdict rules are unchanged. Run once; its sha256 and UTC time go
into decisions.tsv and the file is committed before the 'onsource' stage runs.
"""
import json
import math
import time

import numpy as np

import echo_search as es
from common import HERE, load, sha256

THRESH = 25.0


def anchor_max_abs(event):
    b = load("echo_background.json")[event]
    _, ts, _ = es.background(event)
    s = {d: es.stream(event, d) for d in ("H1", "L1")}
    t0 = float(s["H1"]["t0"])
    out = np.zeros(ts.size)
    for i, t in enumerate(ts):
        for d, sh in (("H1", 0.0), ("L1", b["L1_minus_H1_s"])):
            a = t + sh - t0
            lo = int(math.floor((a - 4.25) * es.FS))
            hi = int(math.ceil((a + b["latest_end_s"] + 4.0) * es.FS))
            out[i] = max(out[i], float(np.abs(s[d]["y"][lo:hi]).max()))
    return out


def diagnostics():
    bg = load("echo_background.json")
    out = {}
    for ev in bg:
        _, ts, lam = es.background(ev)
        prim = [i for i, r in enumerate(bg[ev]["rows"]) if r["use"] == "conditional_injection"]
        mx = anchor_max_abs(ev)
        keep = mx <= THRESH
        rec = {}
        for label, mask in (("registered_v2", np.ones(ts.size, bool)), ("transient_vetoed", keep)):
            L = lam[mask][:, prim]
            m = len(set(np.argmax(L, axis=0).tolist()))
            rec[label] = {"n_windows": int(mask.sum()), "distinct_row_maximizers_primary": m,
                          "familywise_floor_if_onsource_wins_one_row": (m + 1) / (int(mask.sum()) + 1),
                          "max_lambda_over_median_primary": float((L.max(axis=0) / np.median(L, axis=0)).max())}
        rec["anchor_max_abs_whitened_quantiles_50_90_99"] = np.quantile(mx, [0.5, 0.9, 0.99]).tolist()
        rec["n_vetoed"] = int((~keep).sum())
        out[ev] = rec
    return out


def main():
    doc = {
        "schema": "wave17_track17f_falsifier_dossier_v2_1_addendum",
        "label": "phenomenological",
        "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "amends": {"file": "falsifier_dossier_v2.json", "sha256": sha256(HERE / "falsifier_dossier_v2.json")},
        "status": "registered before any on-source echo statistic was computed",
        "what_was_computed_before_this_addendum": [
            "whitening, IMR peak fits (merger only), the full gate-matched background, the exchangeability test and "
            "the literal-gate check (all background-only)",
            "the maximum whitened |y| inside the on-source analysis window (data-quality check only: "
            "H1/L1 4.55/3.87 for GW150914 and 4.51/4.08 for GW190519_153544); no echo statistic"],
        "reason": ("Background-only diagnostics show loud non-Gaussian transients inside CAT2-clean O3a data around "
                   "GW190519_153544 (whitened |y| up to ~3.9e3; the loudest background window has a primary-row "
                   "statistic ~2.7e4 times the row median). Under the registered min-p rule these windows rank first "
                   "in every primary row, so no plausible echo can reach P <= 0.0027 for that event even though "
                   "N = 907 exceeds 370. GW150914 has no such transient."),
        "primary_analysis": "unchanged: falsifier_dossier_v2.json entry echo_gate_matched_imr_referenced_v2 is the "
                            "primary analysis and sets the echo verdict",
        "secondary_analysis": {
            "id": "echo_transient_vetoed_secondary_v2_1",
            "rule": (f"A background anchor is vetoed if any whitened, usable sample of either detector inside "
                     f"[t_k - 4.25 s, t_k + latest end + 4 s] (L1 shifted by the on-source offset) has |y| > {THRESH:g}. "
                     "The same rule is applied to the on-source window; a vetoed on-source window is reported as "
                     "vetoed with no p. The veto is evaluated on uninjected data."),
            "threshold_rationale": ("Gaussian whitened noise exceeds |y| = 25 with probability ~1e-137 per sample; the "
                                    "on-source mergers peak below 5 per sample in whitened data"),
            "everything_else": "identical to the primary analysis (statistic, gate, bank, pooled min-p, Clopper-Pearson, "
                               "Sidak); injections use the 40 nearest non-vetoed anchors and null controls the 200 "
                               "nearest non-vetoed anchors",
            "reporting": "reported beside the primary result, labelled secondary; it cannot change the primary verdict",
        },
        "attainable_floor_reporting": ("For each event and family, report the number m of distinct background windows "
                                       "that rank first in some row and (m + 1)/(N + 1), the familywise P reached when "
                                       "the on-source window ranks first in exactly one row"),
        "background_diagnostics": diagnostics(),
        "unchanged": ["events", "bank and 17E classification", "time origin", "whitening", "gate geometry",
                      "statistic and weights", "threshold 0.0027", "w(z) entry", "BAO entry"],
    }
    text = json.dumps(doc, allow_nan=False, indent=1) + "\n"
    (HERE / "falsifier_dossier_v2_1_addendum.json").write_text(text)
    print(json.dumps(doc["background_diagnostics"], indent=1))


if __name__ == "__main__":
    main()
