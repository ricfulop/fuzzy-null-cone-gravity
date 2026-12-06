"""Build the track result and handoff from the archived measurements."""
from collections import Counter
import csv

from replay_c5 import own_records
from row_model import ROOT, read_json, sha256_file, write_json
from verdict import c5_grade, link1, pilot_grades, pilot_verdict

AUDIT = "inputs/x24j/c5_adversaries.json"
FILES = ("design_gate.json", "pilot/checks.json", "pilot/transcription.md", "pilot/cut_inventory.json",
         "c5_interface_v22.py", "c5/replay_git.json", "c5/replay_archive.json", "lean/status.json", "report.md",
         "reproduce.py")


def score(measured, git, archive):
    pilot = pilot_grades(measured)
    verdict = pilot_verdict(pilot)
    c5 = c5_grade(git, archive, read_json(AUDIT)["link1_definition"])
    base = measured["N1"]["n8"]["archived_box_replay_agrees"]
    grade = "CERTIFIED" if base else "OPEN"
    sm_refs = {}
    l1 = {"L1-a": grade, "L1-b": grade, "L1-c": grade, "L1-d": "CONDITIONAL",
          "L1-e": "CONDITIONAL" if c5 == "READY" else "OPEN", "L1-f": "CONDITIONAL", "L1-g": "OPEN"}
    summary = {
        "pilot": verdict, "pilot_gates": {name: pilot.get(name, "NOT-RUN") for name in ("N1","N2","N3","N4","N5")},
        "candidate": read_json("design_gate.json")["candidates"][0]["id"], "c5_v2_2": c5,
        "c5_scope": "Frozen N=8 MHV slice", "c5_link3": "NOT-READY" if not sm_refs else c5,
        "link1": link1(l1, refs=sm_refs)["verdict"], "link1_grades": l1,
        "continuation_authorized": False,
        "next_recommendation": (
            {"computation": "nonmaximal pilot continuation", "estimated_core_hours": [4, 8],
             "gate": "Separate authorization with frozen enclosure and joint certificate checks."}
            if verdict == "PILOT-PASS" else
            {"computation": "graviton–photon rows", "estimated_core_hours": [6, 12],
             "gate": "Freeze mixed-channel normalization, light spectrum and finite-transfer scheme, recover diagonal controls and certify a joint heavy-support enclosure with all new contacts profiled."}
        ),
        "row_recovery": {"matches": measured["N1"]["n8"]["matches"],
                         "comparisons": measured["N1"]["n8"]["comparisons"],
                         "inherited_leaves": measured["N1"]["n8"]["archived_leaves"]},
        "controls": measured["N1"]["controls"],
        "counts": measured.get("N2", {}).get("counts", {}),
        "replay_records_per_environment": len(git["records"]),
        "replay_policy_benchmarks": {
            mode: dict(Counter(e["result"]["replay_policy"] for e in report["records"].values()
                               if e["result"]["scope"] == "REPLAY-BENCHMARK"))
            for mode, report in (("git", git), ("archive", archive))
        }
    }
    return summary


def result():
    summary = score(read_json("pilot/checks.json"), read_json("c5/replay_git.json"), read_json("c5/replay_archive.json"))
    levels = ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN")
    with (ROOT / "findings.tsv").open() as f:
        tally = Counter(row["severity"] for row in csv.DictReader(f, delimiter="\t"))
    summary["severity"] = {level: tally[level] for level in levels}
    return summary


def handoff():
    gate = read_json("design_gate.json")
    return {"schema": 1, "track": "24M", "base": gate["base"], "brief_sha256": gate["brief_sha256"],
            "summary": result(), "measurement_files": {file: sha256_file(file) for file in FILES},
            "scope_limits": ["No measured nonmaximal response or certified two-sided a3 bound",
                             "C5 benchmark only on the capped N=8 MHV model",
                             "No approved Standard Model or L1-d matching evidence"],
            "remote_spend_usd": 0, "push": False, "pull_request": False}


if __name__ == "__main__":
    write_json("c5/records/24M_adversarial.json", own_records(read_json(AUDIT)))
    write_json("results.json", result())
    write_json("wave24_handoff.json", handoff())
