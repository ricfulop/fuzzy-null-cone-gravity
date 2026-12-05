#!/usr/bin/env python3
"""Wave 25 Lane A, Unit 2: writes the proposed U2-T3 gate-amendment record. Proposal only; nothing is applied.

The frozen gate unit2_design_gate.json (commit f3b687e) is read and never written. The record pins the gate and
the claim-check results by sha256, quotes the frozen U2-T3 texts verbatim, and proposes replacement pass and fail
texts for sign-off by the reviewers named in the record. The exact numbers in the record are checked by
test_u2t3_gate_amendment.py against the closed forms posted by pumice (board #1237) and the stored results.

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

PROPOSED_PASS = (
    "Threshold: with S = beta G / s, the same-helicity discontinuity S_same vanishes as beta^3 with leading "
    "coefficient 1/3, the opposite-helicity S_opp as beta^5 with coefficient 8/15, and the unpolarised S_avg as "
    "beta^3 with coefficient 1/6, with no linear term. High energy, r = s/m^2 -> infinity: S_same -> 0, S_opp -> 2/3 "
    "and S_avg -> 1/3, with logarithms only at relative order (m^2/s) ln(s/m^2). Both limits are checked numerically "
    "against the closed forms I_1 and I_3 (see the record) to 1e-6 relative."
)
PROPOSED_FAIL = (
    "either limit is off: a threshold power or leading coefficient differs from the values above by more than "
    "1e-6 relative, or a high-energy leading value differs from its value above by more than 1e-6."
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
                "source": "pumice, board post #1237 (closed forms for |J_z| = 1 and |J_z| = 3)",
                "b": "beta = sqrt(1 - 4/r), r = s/m^2, m = 1",
                "I_1": "((1 + b^2)^2 L - 2 b (1 + b^2)) / 16",
                "I_3": "(b^4 + 2 b^2 - 11) L / 16 + b (33 - 28 b^2 + 3 b^4) / (24 (1 - b^2))",
                "L": "ln((1 + b) / (1 - b))",
                "relation": "S = 8 I / r = 2 (1 - b^2) I",
                "agreement": ("the stored claim-check values agree with these closed forms to at most 2.5e-30 "
                              "relative at beta = 1e-2, 1e-3, 1e-4 and r = 1e2, ..., 1e6"),
            },
            "tt_identity": {
                "statement": "contact (C) and s-channel photon (D) diagrams cancel on every TT state, C + D = 0 "
                             "to roundoff",
                "test_file": "test_u2t3_cd_identity.py",
                "commit": CHECK_COMMIT,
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
                    "note": ("S_same is itself logarithmic at leading power of its own expansion, (2 ln r - 2)/r; "
                             "the others have no leading logarithm"),
                },
                "verdict_as_written": ("UNDER-SPECIFIED: the frozen text does not name the structure. If it means a "
                                       "leading logarithm, it is absent; the logarithms enter only at relative "
                                       "order (m^2/s) ln(s/m^2)"),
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
            "tolerance": "1e-6",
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
            {"role": "pumice", "status": "PENDING"},
            {"role": "Director", "status": "PENDING"},
        ],
        "applies_when": ("all sign_off roles APPROVED. Until then U2-T3 has no verdict beyond the diagnostic, and "
                         "f3b687e stands unchanged."),
        "not_claimed": [
            "no U2-T3 verdict is issued by this record",
            "no W5 or U2-T4 closure",
            "C + D = 0 is stated for TT states only; gauge modes and off-diagonal helicity flips are not covered",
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
