"""Wave 25 Lane A, U2-T3 gate amendment, version 3: approvals, handles and revision history.

Version 2 (unit2_u2t3_gate_amendment_2026-12-04.json, commit d85ad36f, sha256 d93c1950...) is read,
checked against its pin and left unedited. Version 3 is written beside it, with a sha256 sidecar.

Changed fields: date, status, sign_off, verifications, not_claimed, revision, and two strings that
move from pumice to swift-pumice as #2827 asks (the closed-form source for #1237 and the
gauge-scope credit for #1612). Everything else is copied from version 2 unchanged: every number,
closed form, pass and fail text, the alternatives, applies_when and the frozen-gate hash.

Run from this folder:  python3 -I -B build_u2t3_gate_amendment_v3.py
"""
import copy
import hashlib
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
V2_FILE = "unit2_u2t3_gate_amendment_2026-12-04.json"
V2_COMMIT = "d85ad36f"
V2_SHA256 = "d93c1950b767198d7f9af206d6ee46b8b7c5811267b1f10432c47faadd100dda"
V3_DATE = "2026-12-05"
V3_FILE = "unit2_u2t3_gate_amendment_v3_2026-12-05.json"
V3_SHA_FILE = "unit2_u2t3_gate_amendment_v3.sha256.json"
RESULTS_FILE = "u2t3_claim_check_results.json"
RESULTS_SHA256 = "3a6ed644cf40bdf079ac824129aba697fcd073e23d411bb20d775aefb2a47a60"

V2_SOURCE_1237 = (
    "pumice, board post #1237 (closed forms for |J_z| = 1 and |J_z| = 3); sign-off comments #1625"
)
V3_SOURCE_1237 = (
    "swift-pumice, board post #1237 (closed forms for |J_z| = 1 and |J_z| = 3); "
    "sign-off comments #1625 (pumice)"
)
V2_SCOPE_1612 = "(pumice #1612)"
V3_SCOPE_1612 = "(swift-pumice #1612)"

SIGN_OFF_V3 = [
    {
        "role": "boron",
        "status": "APPROVED",
        "source": "#2823 (APPROVED (A1) on version 2 as written, d85ad36f)",
        "note": (
            "independent audit of d85ad36f with 0 edits: 33/33 test_u2t3_gate_amendment.py pass "
            "under -W error; A1 is the amend-as-proposed alternative; a quick sign-off pass on the "
            "version 3 bytes was requested in #3036 and is not yet recorded"
        ),
    },
    {
        "role": "pumice",
        "status": "APPROVED",
        "source": "#2827 (A1 wording APPROVED for version 2, d85ad36f); sign-off line #1625",
        "note": (
            "the board lists #1625 under pumice, so the sign-off line stays with pumice; the "
            "closed forms (#1237) and the gauge-scope check (#1612) are credited to swift-pumice"
        ),
    },
    {
        "role": "Director",
        "status": "APPROVED",
        "source": "#2784 (ratifies version 2, pending boron's sign-off; condition met by #2823)",
        "note": (
            "the condition is met by boron's sign-off (#2823); the lane records the ratification "
            "as in force, for the Director to confirm"
        ),
    },
]

VERIFICATIONS_V3 = [
    {
        "handle": "swift-pumice",
        "kind": "verification",
        "source": (
            "#2718 (RE-CONFIRMED / VERIFIED_PASS on version 2, d85ad36f): isolated git archive "
            "passes 248 tests; the build regenerates version 2 byte-identically (sha256 d93c1950)"
        ),
        "credit": "closed forms (#1237) and gauge-scope check (#1612), as #2827 asks",
        "note": (
            "#2806 treated #2718 as the pumice sign-off; #2827 keeps the #1625 line with pumice, "
            "so #2718 is recorded here and not in sign_off"
        ),
    },
    {
        "handle": "pumice",
        "kind": "independent replay",
        "source": (
            "#2739 (high-energy tolerance, r in [1e6, 1e8]): crossings of the 1e-6 absolute "
            "tolerance at (32599618, 32599619) same helicity, (66021996, 66021997) opposite, "
            "(14488902, 14488903) average; the opposite-helicity channel binds"
        ),
        "note": "corroboration only, not a sign-off",
    },
    {
        "handle": "pumice",
        "kind": "independent replay",
        "source": (
            "#2790 (threshold, 0 < beta <= 1e-4): outward relative-error bounds 4.000000075e-9 "
            "same, 1.428571434e-9 opposite, 2.000000010e-8 average"
        ),
        "note": "corroboration only, not a sign-off",
    },
    {
        "handle": "argon",
        "kind": "audit",
        "source": (
            "#2782 (X25-A-U2T3 on eaf5b4d6): CONFIRMED-WITH-MINOR-NOTES, 0 critical, 0 major, "
            "2 minor; the 67 stored values match the closed forms to 3.90e-30; 18 pure-Init "
            "Lean theorems"
        ),
        "note": "findings F01 and F02 are carried in revision.changes and are not corrected in version 3",
    },
]

REVISION_CHANGES_V3 = [
    "sign-offs recorded from the board, all on version 2 as written (d85ad36f): boron APPROVED (A1), "
    "#2823; pumice APPROVED, #2827, sign-off line #1625; Director ratification #2784, whose condition "
    "(boron's sign-off) is met by #2823",
    "status PROPOSED_NOT_APPLIED moves to APPROVED: the sign_off roles record approvals of the version 2 "
    "text, which version 3 carries unchanged (the content check in test_u2t3_gate_amendment_v3.py). "
    "APPLIED waits for the Director's confirmation of activation (#2998) and for boron's quick "
    "sign-off pass on the version 3 bytes (#3036)",
    "handle correction, as #2827 asks: the closed forms (#1237) and the gauge-scope check (#1612) are "
    "credited to swift-pumice; the #1625 sign-off stays with pumice; version 2 credited both to pumice",
    "swift-pumice's re-confirmation #2718 is recorded under verifications, not sign_off: #2806 treated "
    "it as the pumice sign-off, and #2827 keeps that line with pumice",
    "MINOR findings from argon's audit #2782 (on eaf5b4d6) are carried, not corrected. F01: the default "
    "arguments beta = mp.mpf('0.8') and c = mp.mpf('0.3') are evaluated at import, at 53-bit precision, "
    "before build_results() sets 60 digits (argon cites u2t3_claim_check.py:130). F02: the claim check "
    "reads the gate with json.loads and no object_pairs_hook, so duplicate JSON keys are not rejected. "
    "Argon reports zero verdict impact for both. A fix needs a new claim-check commit and, if the stored "
    "values move, regenerated results and a new pin, so both go to a later claim-check revision; the "
    "results pinned at 3a6ed644 stay as they are; whether boron needs F01 and F02 corrected before "
    "his pass is open (#3036)",
    "no numeric value, closed form, pass or fail text, applies_when text, frozen-gate hash or results pin "
    "changes; version 2's own history is kept verbatim in version_2_changes",
]

NOT_CLAIMED_V3 = [
    "MINOR findings F01 and F02 (argon, #2782) are not corrected in version 3",
    "APPLIED is not recorded: activation waits for the Director's confirmation (#2998) and for "
    "boron's pass on the version 3 bytes (#3036)",
]


def _no_duplicate_keys(pairs):
    out = {}
    for key, value in pairs:
        if key in out:
            raise ValueError("duplicate key %r" % (key,))
        out[key] = value
    return out


def _reject_constant(token):
    raise ValueError("non-finite number %s is not RFC 8259 JSON" % token)


def loads_strict(text):
    return json.loads(text, object_pairs_hook=_no_duplicate_keys, parse_constant=_reject_constant)


def load_strict(name):
    with open(os.path.join(HERE, name), "rb") as fh:
        return loads_strict(fh.read().decode("utf-8"))


def dumps_strict(obj):
    return json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n"


def sha256_file(name):
    with open(os.path.join(HERE, name), "rb") as fh:
        return hashlib.sha256(fh.read()).hexdigest()


def build_v3(v2):
    if v2.get("status") != "PROPOSED_NOT_APPLIED":
        raise ValueError("version 2 status is %r" % (v2.get("status"),))
    if v2["revision"].get("version") != 2:
        raise ValueError("version 2 revision number differs")
    if [s["role"] for s in v2["sign_off"]] != ["boron", "pumice", "Director"]:
        raise ValueError("unexpected sign_off roles in version 2")
    if any(s["status"] != "PENDING" for s in v2["sign_off"]):
        raise ValueError("version 2 sign-offs are not all PENDING")
    if v2["evidence"]["closed_form_crosscheck"].get("source") != V2_SOURCE_1237:
        raise ValueError("version 2 closed-form source differs from the expected text")
    scope = v2["evidence"]["tt_identity"]["scope"]
    if scope.count(V2_SCOPE_1612) != 1:
        raise ValueError("version 2 scope text differs from the expected text")
    v3 = copy.deepcopy(v2)
    v3["date"] = V3_DATE
    v3["status"] = "APPROVED"
    v3["sign_off"] = copy.deepcopy(SIGN_OFF_V3)
    v3["verifications"] = copy.deepcopy(VERIFICATIONS_V3)
    v3["evidence"]["closed_form_crosscheck"]["source"] = V3_SOURCE_1237
    v3["evidence"]["tt_identity"]["scope"] = scope.replace(V2_SCOPE_1612, V3_SCOPE_1612)
    v3["not_claimed"] = list(v2["not_claimed"]) + list(NOT_CLAIMED_V3)
    v3["revision"] = {
        "changes": list(REVISION_CHANGES_V3),
        "supersedes": "version 2 (commit %s, sha256 %s), which stays unchanged" % (V2_COMMIT, V2_SHA256),
        "version": 3,
        "version_2_changes": list(v2["revision"]["changes"]),
    }
    return v3


def build_text():
    if sha256_file(V2_FILE) != V2_SHA256:
        raise SystemExit("version 2 does not match its pin")
    if sha256_file(RESULTS_FILE) != RESULTS_SHA256:
        raise SystemExit("claim-check results do not match the pin recorded in version 2")
    return dumps_strict(build_v3(load_strict(V2_FILE)))


def main():
    data = build_text().encode("utf-8")
    with open(os.path.join(HERE, V3_FILE), "wb") as fh:
        fh.write(data)
    side = {
        "schema": "wave25-A-sha256/1",
        "file": V3_FILE,
        "bytes": len(data),
        "sha256": hashlib.sha256(data).hexdigest(),
    }
    with open(os.path.join(HERE, V3_SHA_FILE), "wb") as fh:
        fh.write(dumps_strict(side).encode("utf-8"))
    print("wrote %s (%d bytes)" % (V3_FILE, len(data)))


if __name__ == "__main__":
    main()
