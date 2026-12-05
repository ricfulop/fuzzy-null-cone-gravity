#!/usr/bin/env python3
"""Wave 25 Lane A, Unit 2: writes the proposed U2-T3 gate-amendment record (version 2). Proposal only; nothing is applied.

The frozen gate unit2_design_gate.json (commit f3b687e) is read and never written. The record pins the gate and
the claim-check results by sha256, quotes the frozen U2-T3 texts verbatim, and proposes replacement pass and fail
texts for sign-off by the reviewers named in the record. Version 2 applies the two wording fixes in pumice's
sign-off (board #1625) and scopes the C + D = 0 statement to the CM gauge (board #1612). The numbers in the record
are checked by test_u2t3_gate_amendment.py against the closed forms posted by pumice (board #1237) and the stored
results.

Run from this folder:
  python3 -I -B build_u2t3_gate_amendment.py --write
"""
import hashlib
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SCHEMA = "wave25-A-u2t3-gate-amendment/1"
RECORD_FILE = "unit2_u2t3_gate_amendment_2026-12-04.json"
GATE_FILE = "unit2_design_gate.json"
RESULTS_FILE = "u2t3_claim_check_results.json"
GATE_COMMIT = "f3b687e"
CHECK_COMMIT = "eaf5b4d6"
PORT_COMMIT = "28b540d9"
CD_SCOPE_TEST = "test_gauge_shift_breaks_cd_identity_but_not_the_squared_amplitude"

PROPOSED_PASS = (
    "Threshold: with beta = sqrt(1 - 4 m^2/s) and S = beta G / s, S_same = beta^3/3 + O(beta^5), "
    "S_opp = 8 beta^5/15 + O(beta^7) and S_avg = beta^3/6 + O(beta^5), with no linear term in any channel; "
    "the leading coefficients hold to 1e-6 relative at beta = 1e-4. "
    "High energy, r = s/m^2: S_same = (2 ln r - 2)/r + O(ln r/r^2), S_opp = 2/3 + (6 - 4 ln r)/r + O(ln r/r^2) and "
    "S_avg = 1/3 + (2 - ln r)/r + O(ln r/r^2). The same-helicity channel has no constant term: its first nonzero "
    "term is logarithmic, at order r^-1 ln r in S. The opposite and average channels tend to constants, and their "
    "first logarithm also enters at order r^-1 ln r in S. The limits follow from the closed forms by expansion in "
    "1/r, not from numerical extrapolation; at r = 1e8 each closed form lies within 1e-6 in absolute terms of its "
    "limit (0, 2/3 and 1/3)."
)
PROPOSED_FAIL = (
    "either limit is off: a threshold power or leading coefficient differs from the values above by more than "
    "1e-6 relative at beta = 1e-4, or a high-energy limit differs from its value above by more than 1e-6 in "
    "absolute terms at r = 1e8."
)


def dumps_strict(obj):
    return json.dumps(obj, indent=2, sort_keys=True, allow_nan=False, ensure_ascii=False) + "\n"


def _read_bytes(path):
    with open(path, "rb") as fh:
        return fh.read()


def build():
    gate_bytes = _read_bytes(os.path.join(HERE, GATE_FILE))
    gate = json.loads(gate_bytes.decode("utf-8"))
    task = next(t for t in gate["tasks"] if t["id"] == "U2-T3")
    results_bytes = _read_bytes(os.path.join(HERE, RESULTS_FILE))
    return {
        "schema": SCHEMA,
        "unit": "U2-T3",
        "date": "2026-12-04",
        "status": "PROPOSED_NOT_APPLIED",
        "revision": {
            "version": 2,
            "supersedes": "version 1 (commit c8aa2631)",
            "changes": [
                ("pumice #1625: the UV expansions are written out, each with an O(ln r/r^2) remainder, and the "
                 "same-helicity logarithm is placed at order r^-1 ln r in S"),
                ("pumice #1625: absolute tolerance 1e-6 for the zero and constant limits, checked at r = 1e8 against "
                 "the closed forms; the raw errors at r = 1e6 are recorded"),
                ("pumice #1612: C + D = 0 is scoped to the CM gauge k1 . eps = 0; the scope control test is "
                 "test_u2t3_cd_identity.py::" + CD_SCOPE_TEST),
            ],
        },
        "frozen_gate": {
            "file": GATE_FILE,
            "commit": GATE_COMMIT,
            "status": gate["status"],
            "sha256": hashlib.sha256(gate_bytes).hexdigest(),
            "pass_text": task["pass"],
            "fail_text": task["fail"],
            "edited_by_this_record": False,
        },
        "evidence": {
            "claim_check": {
                "commit": CHECK_COMMIT,
                "results_file": RESULTS_FILE,
                "results_sha256": hashlib.sha256(results_bytes).hexdigest(),
                "frozen_outcome_if_run": "FAIL",
            },
            "port": {"commit": PORT_COMMIT, "file": "unit2_hgamma_port.py"},
            "closed_form_crosscheck": {
                "source": ("pumice, board post #1237 (closed forms for |J_z| = 1 and |J_z| = 3); sign-off comments "
                           "#1625"),
                "b": "beta = sqrt(1 - 4/r), r = s/m^2, m = 1",
                "I_1": "((1 + b^2)^2 L - 2 b (1 + b^2)) / 16",
                "I_3": "(b^4 + 2 b^2 - 11) L / 16 + b (33 - 28 b^2 + 3 b^4) / (24 (1 - b^2))",
                "L": "ln((1 + b) / (1 - b))",
                "relation": "S = 8 I / r = 2 (1 - b^2) I",
                "agreement": ("the stored claim-check values agree with these closed forms to at most 2.5e-30 "
                              "relative at beta = 1e-2, 1e-3, 1e-4 and r = 1e2, ..., 1e6"),
            },
            "tt_identity": {
                "statement": ("in the CM gauge k1 . eps = 0 (the basis of graviton_tt_basis), contact (C) and "
                              "s-channel photon (D) diagrams cancel: C + D = 0 to roundoff for TT gravitons"),
                "scope": ("gauge dependent. A graviton gauge mode with zeta . k2 = 0 keeps the state traceless, "
                          "transverse to k2 and normalised, but gives C + D != 0 for the photon polarisations with a "
                          "component along zeta (x-polarised and helicity states at both test points; the "
                          "y-polarised states stay at zero), while |A + B + C + D|^2 is unchanged for every state "
                          "(pumice #1612)"),
                "test_file": "test_u2t3_cd_identity.py",
                "scope_test": CD_SCOPE_TEST,
            },
        },
        "findings": [
            {
                "id": "F1",
                "clause": "threshold",
                "frozen_says": "vanishes linearly in beta",
                "computed": {
                    "same": {"exponent": "3", "coefficient": "1/3"},
                    "opp": {"exponent": "5", "coefficient": "8/15"},
                    "avg": {"exponent": "3", "coefficient": "1/6"},
                    "linear_term": "0",
                },
                "verdict_as_written": "FAIL: no channel vanishes linearly in beta, on any reading",
            },
            {
                "id": "F2",
                "clause": "high energy",
                "frozen_says": ("matches the massless limit at large s/m^2 with the known logarithmic structure"),
                "computed": {
                    "leading": {"same": "0", "opp": "2/3", "avg": "1/3"},
                    "subleading_numerator_over_r": {
                        "same": {"ln_r": "2", "const": "-2"},
                        "opp": {"ln_r": "-4", "const": "6"},
                        "avg": {"ln_r": "-1", "const": "2"},
                    },
                    "note": ("S_same's first nonzero term is (2 ln r - 2)/r, logarithmic at order r^-1 ln r in S. "
                             "S_opp and S_avg tend to 2/3 and 1/3; their first logarithm also enters at order "
                             "r^-1 ln r in S"),
                    "deviation_at_r1e8": {"same": "3.48414e-7", "opp": "6.76827e-7", "avg": "1.64207e-7"},
                    "raw_error_at_r1e6": {"same": "2.56309e-5", "opp": "4.92622e-5", "avg": "1.18156e-5"},
                    "absolute_check_note": ("the raw errors at r = 1e6 exceed 1e-6, so the absolute check is made at "
                                            "r = 1e8, where the deviations are below 1e-6"),
                },
                "verdict_as_written": ("UNDER-SPECIFIED: the frozen text does not name the structure. S_same's "
                                       "leading term is logarithmic; S_opp and S_avg have constant leading values "
                                       "with logarithms at order r^-1 ln r in S"),
            },
            {
                "id": "F3",
                "clause": "claim-check operationalisation",
                "text": ("The claim check tested for a leading logarithm (d S / d ln r constant; ratio 0.13). That "
                         "is one reading of the high-energy clause. The threshold finding F1 does not depend on it."),
            },
        ],
        "proposed_amendment": {
            "pass_text": PROPOSED_PASS,
            "fail_text": PROPOSED_FAIL,
            "tolerance": {
                "threshold": "1e-6 relative at beta = 1e-4",
                "high_energy": "1e-6 absolute at r = 1e8, no extrapolation",
            },
            "normalisation": ("m = 1; kappa = e = Q = N_c = 1; S = beta G / s; sigma_combo = kappa^2 e^2 S / (32 pi); "
                              "same = mean of (+1,+2) and (-1,-2); opp = mean of (+1,-2) and (-1,+2); "
                              "avg = (same + opp) / 2"),
        },
        "alternatives": [
            {
                "id": "A0",
                "text": ("Keep f3b687e as written. The threshold clause cannot be met on any reading, so U2-T3 is "
                         "FAIL and no amendment is needed."),
            },
            {
                "id": "A1",
                "text": ("Amend as proposed (recommended). The threshold clause states the verified powers and "
                         "coefficients; the high-energy clause states the verified leading limits and where the "
                         "logarithms enter."),
            },
        ],
        "sign_off": [
            {"role": "boron", "status": "PENDING"},
            {
                "role": "pumice",
                "status": "PENDING",
                "note": ("A1 scientific sign-off (#1625), conditional on the two wording fixes now in version 2; "
                         "re-confirmation of this text requested"),
            },
            {"role": "Director", "status": "PENDING", "note": "approval step requested in #1604"},
        ],
        "applies_when": ("all sign_off roles APPROVED. Until then U2-T3 has no verdict beyond the diagnostic, and "
                         "f3b687e stands unchanged."),
        "not_claimed": [
            "no U2-T3 verdict is issued by this record",
            "no W5 or U2-T4 closure",
            ("C + D = 0 is claimed only in the CM gauge k1 . eps = 0 for TT gravitons. There the physical amplitude "
             "is A + B; in other gauges the split is not gauge invariant, while |A + B + C + D|^2 is"),
            "gauge modes with xi . k2 != 0 and off-diagonal helicity flips are not covered",
        ],
    }


def main(argv):
    text = dumps_strict(build())
    if "--write" in argv:
        with open(os.path.join(HERE, RECORD_FILE), "wb") as fh:
            fh.write(text.encode("utf-8"))
    else:
        sys.stdout.write(text)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
