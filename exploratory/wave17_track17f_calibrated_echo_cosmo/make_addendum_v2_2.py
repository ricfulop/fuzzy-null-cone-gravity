"""Compose falsifier_dossier_v2_2_addendum.json: the X17E audit relay, registered before any on-source look.

The orchestrator relayed the cross-family audit X17E of Track 17E's handoff after dossier v2 and its v2.1
addendum were registered. This addendum records the wording changes, the caveats and the new priority order.
It changes no statistic, threshold or verdict rule. Run once; its sha256 and UTC time go into decisions.tsv
and the file is committed before the echo 'onsource' stage and before any cosmology fit to data.
"""
import json
import time

from common import HERE, SCRATCH, load, sha256

X17E = SCRATCH / "wave17-audit-x17e-wall-principle-2026-12-03"
REVIVAL_S = {"GW150914": 17.4, "GW190519_153544": 36.9}


def train_check():
    bg = load("echo_background.json")
    out = {}
    for ev, rev in REVIVAL_S.items():
        end = bg[ev]["latest_end_s"]
        out[ev] = {"latest_template_end_after_imr_peak_s": end, "first_revival_s": rev,
                   "fraction_of_revival_time": end / rev, "ends_well_before_revival": end < 0.25 * rev}
    return out


def main():
    doc = {
        "schema": "wave17_track17f_falsifier_dossier_v2_2_addendum",
        "label": "phenomenological",
        "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "amends": [{"file": "falsifier_dossier_v2.json", "sha256": sha256(HERE / "falsifier_dossier_v2.json")},
                   {"file": "falsifier_dossier_v2_1_addendum.json",
                    "sha256": sha256(HERE / "falsifier_dossier_v2_1_addendum.json")}],
        "status": ("registered before any on-source echo statistic was computed and before any cosmology fit to "
                   "data in this track"),
        "what_was_computed_before_this_addendum": [
            "everything listed in the v2.1 addendum",
            "injections and null controls at background anchors only (in progress; no on-source window is used)",
            "no cosmology likelihood has been evaluated on data in this track"],
        "source": {
            "relay": "orchestrator relay of audit X17E (cross-family audit of the Track 17E handoff)",
            "x17e_commit": "7ad0669f31c4bb0caedfdbadf9b29d97019dde0d",
            "x17e_audited_17e_commit": "582dc8e8c4a9710f978e8d54160fccd67a3a412c",
            "wave18_handoff_md_sha256": sha256(X17E / "wave18_handoff.md"),
            "wave18_handoff_json_sha256": sha256(X17E / "wave18_handoff.json"),
            "use": "wording, caveats and priority only; no X17E code is imported or run",
        },
        "bank": ("unchanged: X17E reproduced 64 conditional injections, 16 separate thermal rows, 8 null controls "
                 "and 24 gain-flagged exclusions with the row IDs and order of 7ae8031; no row is relabelled or added"),
        "wording_supersedes": {
            "old": "No derived nonzero echo prediction exists after Track 17E.",
            "new": ("No derived nonzero echo exists within the tested hypothesis class (17E; X17E). The claim is "
                    "conditional: Paper II's projected self-energy Sigma_P has not been computed at a Kerr port."),
            "never_write": "that the program's principles rule echoes out",
            "applies_to": "every report, dossier and handoff statement from this track",
        },
        "local_count_caveat": {
            "rule": ("Do not quote a growing-mode (local small-gap) count of 0 or 1 as a property of GW150914 or "
                     "GW190519_153544."),
            "reason": ("The 2,2 local count flips at a critical spin certified in (0.748, 0.7495), which lies inside "
                       "GW190519_153544's 90% spin interval [0.66, 0.86]; under X17E's split-normal surrogate the "
                       "probability of the opposite count is 0.30 (GW190519_153544) and 0.027 (GW150914). Flipping "
                       "the port sign (B -> -B) swaps both counts."),
            "effect_on_this_track": "none: no statistic, bank row or threshold here uses the count",
        },
        "window_caveat": {
            "statement": ("The finite-bath bound is for an exp(-eta t)-windowed response, which weights the last "
                          "echoes by about 0.5. The first, sign-reversed revival comes at 2 pi/Delta: 17.4 s "
                          "(GW150914) and 36.9 s (GW190519_153544)."),
            "injection_train_check": train_check(),
            "reweighting": ("none: the bank's pulse transfers are used as registered (unwindowed 16E transfers, "
                            "pulses n = 1..3); the ~0.5 weight on the last echoes is reported as a limit"),
        },
        "priority": {
            "echo": "a low-priority conditional phenomenological search",
            "gate_5_falsifier_weight": "w(z) and BAO, with the A_L caveat stated on every phantom statement",
            "completion_order": ["A_L-robust phantom test", "BAO entry", "dossier v2 and addenda",
                                 "remaining echo calibration items"],
        },
        "unchanged": ["events", "bank and its classification", "time origin", "whitening", "gate geometry",
                      "statistic and weights", "threshold 0.0027", "v2.1 secondary analysis",
                      "w(z) entry statistic, combinations, calibration and thresholds", "BAO entry",
                      "verdict rules"],
    }
    text = json.dumps(doc, allow_nan=False, indent=1) + "\n"
    (HERE / "falsifier_dossier_v2_2_addendum.json").write_text(text)
    print(json.dumps(doc["window_caveat"]["injection_train_check"], indent=1))


if __name__ == "__main__":
    main()
