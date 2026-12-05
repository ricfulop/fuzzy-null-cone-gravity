#!/usr/bin/env python3
"""Handoff validator for the Lane E1a cross-check.

validate_handoff and validate_decisions recompute every derived field from the
frozen design_gate.json and return the list of mismatches (empty when clean).
The recomputation reuses verify_dim6_corridor, so it catches tampering and drift
in the committed outputs, not an error in a formula that both files share.
Standard library only.
"""
import json
import math
import sys
from pathlib import Path

import verify_dim6_corridor as v

HERE = Path(__file__).resolve().parent

TOP_KEYS = ("design_gate_sha256", "inputs", "scaling_audit", "anchors", "corridor", "summary")
INPUT_ECHO = {
    "tau_superK_yr": v.TAU_SK,
    "tau_hyperK_10yr_candidate_yr": v.TAU_HK10,
    "tau_hyperK_20yr_snowmass_yr": v.TAU_HK20,
    "tau_ref_yr": v.TAU_REF,
    "M_ref_GeV": v.M_REF,
    "alpha_G_inv_ref": v.A_REF,
    "normalization_band_factor": v.BAND,
    "M_SUSY_GeV": v.M_SUSY,
    "triple_tolerance_alpha_inv": v.TRIPLE_TOL,
}
DECISIONS_HEADER = "decision_id\tkind\tname\tvalue\tbasis"


def _reject(token):
    raise ValueError("non-finite JSON constant rejected: " + token)


def _same(got, want):
    if isinstance(got, bool) or isinstance(want, bool):
        return got is want
    numeric = (int, float)
    if isinstance(got, numeric) and isinstance(want, numeric):
        return math.isclose(float(got), float(want), rel_tol=1e-12, abs_tol=0.0)
    return got == want


def _section(payload, key):
    value = payload.get(key)
    return value if isinstance(value, list) else []


def _record(label, got, want):
    """Compare one record field by field; a missing or extra field is a mismatch."""
    if not isinstance(got, dict):
        return [label + " not an object"]
    return [
        "%s.%s" % (label, field)
        for field in sorted(set(got) | set(want))
        if field not in got or field not in want or not _same(got[field], want[field])
    ]


def validate_handoff(payload):
    """Return the mismatches between a verification payload and a fresh recomputation."""
    if not isinstance(payload, dict):
        return ["payload not an object"]
    problems = ["payload.unexpected." + key for key in sorted(set(payload) - set(TOP_KEYS))]
    if not _same(payload.get("design_gate_sha256"), v.GATE_SHA256):
        problems.append("design_gate_sha256")
    if isinstance(payload.get("inputs"), dict):
        problems += _record("inputs", payload["inputs"], INPUT_ECHO)
    else:
        problems.append("inputs not an object")

    anchors = v.build_anchors()
    got_anchors = _section(payload, "anchors")
    if len(got_anchors) != len(anchors):
        problems.append("anchors.count")
    for got, want in zip(got_anchors, anchors):
        problems += _record("anchors[%s]" % want["anchor"], got, want)

    audit = v.scaling_audit()
    got_audit = _section(payload, "scaling_audit")
    if len(got_audit) != len(audit):
        problems.append("scaling_audit.count")
    for got, want in zip(got_audit, audit):
        problems += _record("scaling_audit[%g]" % want["alpha_G_inv"], got, want)

    corridor = v.corridor_rows()
    got_corridor = _section(payload, "corridor")
    if len(got_corridor) != len(corridor):
        problems.append("corridor.count")
    for got, want in zip(got_corridor, corridor):
        problems += _record("corridor[%g]" % want["alpha_G_inv"], got, want)

    if payload.get("summary") != v.summarize(anchors):
        problems.append("summary")
    return problems


def validate_decisions(text):
    """Return the mismatches between decisions.tsv text and the fresh decision table."""
    expected = [DECISIONS_HEADER] + ["\t".join(row) for row in v.decision_rows(v.build_anchors())]
    got = text.splitlines()
    problems = []
    if len(got) != len(expected):
        problems.append("decisions.tsv row count %d != %d" % (len(got), len(expected)))
    for line_no, (line, want) in enumerate(zip(got, expected), 1):
        if line != want:
            problems.append("decisions.tsv line %d" % line_no)
    return problems


def main():
    payload = json.loads((HERE / "verification.json").read_text(encoding="utf-8"), parse_constant=_reject)
    problems = validate_handoff(payload)
    problems += validate_decisions((HERE / "decisions.tsv").read_text(encoding="utf-8"))
    for problem in problems:
        print("MISMATCH", problem)
    print("handoff mismatches: %d" % len(problems))
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
