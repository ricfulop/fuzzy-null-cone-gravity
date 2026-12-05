#!/usr/bin/env python3
"""Handoff replay for the Lane E1a cross-check, revision 5.

check_directory replays a folder's handoff from the frozen design_gate.json:
verification.json field by field, decisions.tsv and report.md line by line. It
returns the mismatches, an empty list when clean. Inputs, reachability controls,
class labels, booleans, pins, the gate hash and the fixed grid keys (alpha_G^-1 in the
scaling audit and the corridor) compare exactly. Derived floats (one-loop anchors, the
other scaling-audit and corridor fields, scale gain) compare at relative tolerance 1e-12,
so last-digit libm differences across platforms do not count as tampering. Keys, list
contents and text files compare exactly. Committed numbers
are read as exact decimals, so a change below one binary64 ulp is also caught. A duplicate
JSON key or a non-finite constant is a mismatch. The replay reuses
verify_dim6_corridor, so it catches tampering and drift in the committed outputs,
not an error in a formula that both files share. Standard library only.
"""
import argparse
import math
import sys
from decimal import Decimal
from pathlib import Path

import verify_dim6_corridor as v

HERE = Path(__file__).resolve().parent

TOP_KEYS = (
    "design_gate_sha256",
    "inputs",
    "gate_pins",
    "reachability_controls",
    "scaling_audit",
    "anchors",
    "corridor",
    "summary",
    "scale_gain",
)
CONTROL_KEYS = ("all_ok", "points", "intervals")
# Exact gate values (Decimal), not the binary64 views the replay uses for display.
INPUT_ECHO = {
    "tau_superK_yr": v.IN["tau_superK_yr"]["value"],
    "tau_hyperK_10yr_candidate_yr": v.IN["tau_hyperK_10yr_candidate_yr"]["value"],
    "tau_hyperK_20yr_snowmass_yr": v.IN["tau_hyperK_20yr_snowmass_yr"]["value"],
    "tau_ref_yr": v.IN["tau_ref"]["value"],
    "M_ref_GeV": v.IN["tau_ref"]["M_ref_GeV"],
    "alpha_G_inv_ref": v.IN["tau_ref"]["alpha_G_inv_ref"],
    "normalization_band_factor": v.IN["normalization_band_factor"]["value"],
    "M_SUSY_GeV": v.IN["M_SUSY_GeV"]["value"],
    "triple_tolerance_alpha_inv": v.RULES["triple_tolerance_alpha_inv"],
}
DECISIONS_HEADER = "decision_id\tkind\tname\tvalue\tbasis"
# Fixed grid keys: literal half-steps of the scaling audit (26, 38, 50) and the corridor (20 + 0.5 n).
# They are exact binary64 values, so an exact comparison does not depend on libm. Computed
# observables, including the one-loop anchor alphas, keep the relative tolerance.
GRID_KEY_FIELDS = ("alpha_G_inv",)


def _same(got, want, exact=False):
    """Exact rational equality for inputs and controls (exact=True); relative 1e-12 for derived
    floats; labels and text exact. Lists and dicts compare element by element, so a float view
    and the exact Decimal of the same decimal agree. A non-finite or non-numeric exact value is a
    mismatch, not an exception."""
    if isinstance(got, bool) or isinstance(want, bool):
        return got is want
    numeric = (int, float, Decimal)
    if isinstance(got, numeric) and isinstance(want, numeric):
        if exact:
            try:
                return v.exact(got) == v.exact(want)
            except (TypeError, ValueError):
                return False
        return math.isclose(float(got), float(want), rel_tol=1e-12, abs_tol=0.0)
    if isinstance(got, list) and isinstance(want, list):
        return len(got) == len(want) and all(_same(a, b, exact) for a, b in zip(got, want))
    if isinstance(got, dict) and isinstance(want, dict):
        return set(got) == set(want) and all(_same(got[k], want[k], exact) for k in got)
    return got == want


def _section(payload, key):
    value = payload.get(key)
    return value if isinstance(value, list) else []


def _record(label, got, want, exact=False, exact_fields=()):
    """Compare one record field by field; a missing or extra field is a mismatch. The fields named
    in exact_fields compare exactly even when the rest of the record uses the derived tolerance."""
    if not isinstance(got, dict):
        return [label + " not an object"]
    return [
        "%s.%s" % (label, field)
        for field in sorted(set(got) | set(want))
        if field not in got or field not in want
        or not _same(got[field], want[field], exact or field in exact_fields)
    ]


def _controls_mismatches(got, want):
    """Replay the reachability controls: extra keys, the all_ok flag, then each point and interval.

    got is the committed file, want the replay. The replay's tau and interval values are binary64
    views kept for display, so each is replaced by the gate's exact Decimal before the comparison.
    """
    problems = ["reachability_controls.unexpected." + key for key in sorted(set(got) - set(CONTROL_KEYS))]
    if not _same(got.get("all_ok"), want["all_ok"]):
        problems.append("reachability_controls.all_ok")
    gate = v.GATE["reachability_controls"]
    exact_fields = (
        ("points", "tau_years", [row["tau_years"] for row in gate["points"]]),
        ("intervals", "interval_years", [row["interval_years"] for row in gate["intervals"]]),
    )
    for key, field, exact_values in exact_fields:
        rows = _section(got, key)
        replays = want[key]
        if len(rows) != len(replays):
            problems.append("reachability_controls.%s.count" % key)
        for index, (row, replay) in enumerate(zip(rows, replays)):
            exact_replay = dict(replay, **{field: exact_values[index]})
            problems += _record("reachability_controls.%s[%d]" % (key, index), row, exact_replay, exact=True)
    return problems


def _text_mismatches(label, text, expected):
    """Exact comparison of a text file with its replay, reported line by line."""
    if text == expected:
        return []
    got_lines = text.splitlines()
    want_lines = expected.splitlines()
    problems = []
    if len(got_lines) != len(want_lines):
        problems.append("%s line count %d != %d" % (label, len(got_lines), len(want_lines)))
    for line_no, (got, want) in enumerate(zip(got_lines, want_lines), 1):
        if got != want:
            problems.append("%s line %d" % (label, line_no))
    if not problems:
        problems.append("%s trailing text" % label)
    return problems


def validate_handoff(payload):
    """Return the mismatches between verification.json content and a fresh replay."""
    if not isinstance(payload, dict):
        return ["payload not an object"]
    problems = ["payload.unexpected." + key for key in sorted(set(payload) - set(TOP_KEYS))]
    if not _same(payload.get("design_gate_sha256"), v.GATE_SHA256):
        problems.append("design_gate_sha256")
    if isinstance(payload.get("inputs"), dict):
        problems += _record("inputs", payload["inputs"], INPUT_ECHO, exact=True)
    else:
        problems.append("inputs not an object")
    if isinstance(payload.get("gate_pins"), dict):
        problems += _record("gate_pins", payload["gate_pins"], v.gate_pins())
    else:
        problems.append("gate_pins not an object")
    if isinstance(payload.get("reachability_controls"), dict):
        problems += _controls_mismatches(payload["reachability_controls"], v.reachability_controls())
    else:
        problems.append("reachability_controls not an object")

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
        problems += _record("scaling_audit[%g]" % want["alpha_G_inv"], got, want, exact_fields=GRID_KEY_FIELDS)

    corridor = v.corridor_rows()
    got_corridor = _section(payload, "corridor")
    if len(got_corridor) != len(corridor):
        problems.append("corridor.count")
    for got, want in zip(got_corridor, corridor):
        problems += _record("corridor[%g]" % want["alpha_G_inv"], got, want, exact_fields=GRID_KEY_FIELDS)

    summary = payload.get("summary")
    if isinstance(summary, dict):
        problems += _record("summary", summary, v.summarize(anchors))
    else:
        problems.append("summary not an object")

    gain = payload.get("scale_gain")
    if isinstance(gain, dict):
        problems += _record("scale_gain", gain, v.scale_gain())
    else:
        problems.append("scale_gain not an object")
    return problems


def _decisions_text():
    rows = [DECISIONS_HEADER] + ["\t".join(row) for row in v.decision_rows(v.build_anchors())]
    return "\n".join(rows) + "\n"


def _report_text():
    anchors = v.build_anchors()
    return v.render_report(anchors, v.scaling_audit(), v.summarize(anchors), v.corridor_rows())


def validate_decisions(text):
    """Return the mismatches between decisions.tsv and a fresh replay."""
    return _text_mismatches("decisions.tsv", text, _decisions_text())


def validate_report(text):
    """Return the mismatches between report.md and a fresh replay."""
    return _text_mismatches("report.md", text, _report_text())


def _read(base, name):
    return (base / name).read_bytes().decode("utf-8")


def check_directory(base):
    """Replay the three handoff files found in base. Unreadable or non-strict files are mismatches."""
    base = Path(base)
    problems = []
    try:
        payload = v.strict_loads(_read(base, "verification.json"), parse_float=Decimal)
        problems += validate_handoff(payload)
    except (OSError, ValueError) as err:
        problems.append("verification.json unreadable or not strict JSON: %s" % err)
    for name, check in (("decisions.tsv", validate_decisions), ("report.md", validate_report)):
        try:
            problems += check(_read(base, name))
        except (OSError, ValueError) as err:
            problems.append("%s unreadable: %s" % (name, err))
    return problems


def main(argv=None):
    parser = argparse.ArgumentParser(description="Replay the E1a handoff from the frozen gate.")
    parser.add_argument("--dir", type=Path, default=HERE,
                        help="folder holding verification.json, decisions.tsv and report.md (default: this folder)")
    args = parser.parse_args(argv)
    problems = check_directory(args.dir)
    for problem in problems:
        print("MISMATCH", problem)
    print("handoff mismatches: %d" % len(problems))
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
