"""Freeze the 24M claims the verdict compares against, read with `git show` at the 24M CPU commit.

Nothing is imported from 24M: JSON files are parsed and Python sources are only scanned as text.
Output: results/inputs_24m.json (so the verdict and the tests run without git).
"""
import json
import re
import subprocess

import common as c

SHA = c.C24M["cpu"]


def show(rel):
    return subprocess.run(["git", "show", f"{SHA}:{c.DIR_24M}/{rel}"], cwd=c.REPO, capture_output=True,
                          text=True, check=True).stdout


def self_supplied_literal(src, func):
    """True when `func` only tests membership of one string literal and every call site passes a tuple
    or list holding that same literal: the control then returns True by construction, not by measurement."""
    m = re.search(rf'def {func}\((\w+)\):\s*\n\s*return\s+"([^"]+)"\s+in\s+\1\b', src)
    if not m:
        return False
    lit = m.group(2)
    calls = re.findall(rf'(?<!def ){func}\(\s*[\(\[]\s*"([^"]+)"\s*,?\s*[\)\]]\s*\)', src)
    others = re.findall(rf'(?<!def ){func}\(', src)
    return bool(calls) and len(calls) == len(others) and all(x == lit for x in calls)


def main():
    handoff = json.loads(show("wave24_handoff.json"))["summary"]
    design = json.loads(show("design_gate.json"))
    cut = json.loads(show("pilot/cut_inventory.json"))
    verdict_src = show("verdict.py")
    checks_src = show("pilot_checks.py")
    findings = [ln.split("\t") for ln in show("findings.tsv").splitlines()[1:] if ln.strip()]
    gate_outcomes = {}
    for gate in ("N1", "N2", "N3", "N4"):
        m = re.search(rf'grades\["{gate}"\] = "PASS" if .* else "(FAIL-[a-z]+)"', verdict_src)
        gate_outcomes[gate] = m.group(1) if m else None
    c.write_json("results/inputs_24m.json", {
        "commit": SHA,
        "pilot": handoff["pilot"], "pilot_gates": handoff["pilot_gates"], "link1": handoff["link1"],
        "link1_grades": handoff["link1_grades"], "c5_v2_2": handoff["c5_v2_2"], "counts": handoff["counts"],
        "severity": handoff["severity"], "next_recommendation": handoff["next_recommendation"],
        "findings": {f[0]: {"severity": f[1], "text": f[2]} for f in findings},
        "design_gates": design["gates"],
        "n3_text_mentions_tail": bool(re.search(r"tail|d\s*>=\s*9|degree\s*9", design["gates"]["N3"], re.I)),
        "n3_code_mentions_tail": bool(re.search(r"tail|truncat", verdict_src, re.I)),
        "counting_prose_requires_tail_bound": "Terms beyond this truncation require an error bound"
                                              in design["counting"]["basis"],
        "circular_control_self_supplied_literal": self_supplied_literal(checks_src, "circular"),
        "circular_control_reported": json.loads(show("pilot/checks.json"))["N1"]["circular_control_detected"],
        "cut_remainder_checks": cut["remainder_checks"],
        "cut_scope": cut["scope"],
        "n2_inputs_read_from_cut_inventory": "pilot/cut_inventory.json" in checks_src,
        "verdict_failure_labels": gate_outcomes,
        "pilot_report_says_no_structural_failure": "no measured structural rank failure" in show("report.md"),
    })


if __name__ == "__main__":
    main()
