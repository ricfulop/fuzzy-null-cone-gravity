"""Optional relay item: compare 16E's Planck-wall first-echo delays with where 16F's statistic peaks.

Reads 16E's echo_template.json (data only) from commit 6cc111e with git show. Its caveats are copied
verbatim into the output so they travel with the comparison.
"""
import json
import subprocess

from audit_common import HERE, load, save

COMMIT = "6cc111e3f38354f4145a24c69f1e7b0ac3544b08"
PATH = "exploratory/wave16_track16e_kerr_wall_response/echo_template.json"
ADA_GW150914 = {"delay_s": 0.2925, "sigma_s": 0.0092, "source": "arXiv:1612.00266v2, Table II, p. 4"}


def main():
    raw = subprocess.run(["git", "-C", str(HERE.parents[1]), "show", f"{COMMIT}:{PATH}"], capture_output=True,
                         text=True, check=True).stdout
    tmpl = json.loads(raw)
    audit = load("echo_audit_results.json")
    out = {"commit": COMMIT, "path": PATH, "caveats_verbatim": tmpl["caveats"], "status_note": tmpl["status_note"],
           "events": {}}
    for ev in ("GW150914", "GW190519_153544"):
        sets = [p for p in tmpl["parameter_sets"] if p["remnant"] == ev]
        planck = [p for p in sets if p["epsilon"] == 1e-80]
        first = lambda group: sorted({round(p["echoes"][0]["delay_s_detector"], 5) for p in group
                                      if p["echoes"] and p["echoes"][0].get("delay_s_detector") is not None})
        a = audit[ev]
        delays = a["delays_s"]
        search = 106 / 4096
        peaks = {"gated_raw_16F": a["replicate"]["argmax_gated"]["seconds_after_merger"],
                 "ungated": a["replicate"]["argmax_ungated"]["seconds_after_merger"],
                 "whitened_gate": a["domains"]["whitened"]["argmax_gated"]["seconds_after_merger"],
                 "notched_gate": a["domains"]["notched"]["argmax_gated"]["seconds_after_merger"]}
        valid = first([p for p in planck if p["status"] == "valid"])
        fits = a["ringdown_subtraction"]["variants"]["1.0"]["fits"]
        shift = {f["detector"]: f["time_shift_ms"] / 1000.0 for f in fits}
        peaks_from_h1_imr_peak = {k: v - shift["H1"] for k, v in peaks.items()}
        rec = {"status_counts_all_eps": {s: sum(p["status"] == s for p in sets) for s in {p["status"] for p in sets}},
               "planck_wall_first_echo_s_valid": valid,
               "planck_wall_first_echo_s_all": first(planck),
               "leading_delay_s_90_range": planck[0]["leading_delay_s_90_range"],
               "16F_bank_delay_range_s": [min(delays), max(delays)],
               "16F_searched_window_s": [min(delays) - search, max(delays) + search],
               "argmax_seconds_after_event_gps": peaks,
               "imr_peak_minus_event_gps_s": shift,
               "argmax_seconds_after_h1_imr_peak": peaks_from_h1_imr_peak,
               "gated_peak_inside_valid_planck_range": bool(valid and min(valid) - 0.002 <= peaks["gated_raw_16F"] <= max(valid) + 0.002),
               "valid_range_inside_16F_search_window": bool(valid and min(delays) - search <= min(valid) and max(valid) <= max(delays) + search)}
        if ev == "GW150914":
            rec["ADA_2016"] = ADA_GW150914
        out["events"][ev] = rec
        print(ev, json.dumps(rec)[:500])
    out["trials_note"] = ("The template-bank maximization is inside the statistic and is calibrated by the background, so "
                          "restricting a bank to 16E's 80 valid parameter sets would define a new statistic rather than "
                          "change a trials factor. The binding limits are the 19 (GW150914) and 8 (GW190519) "
                          "independent noise windows in 32 s of data and the two-event look-elsewhere factor; neither "
                          "depends on which wall parameter sets are valid.")
    save("relay_16e_delay.json", out)


if __name__ == "__main__":
    main()
