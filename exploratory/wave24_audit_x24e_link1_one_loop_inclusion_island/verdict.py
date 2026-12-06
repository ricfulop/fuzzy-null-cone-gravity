"""Derive decision fields from recorded per-criterion judgments."""
import csv
import json
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent
KEYS = tuple(f"L1-{letter}" for letter in "abcdefg")
GRADES = {"CERTIFIED", "CONDITIONAL", "NUMERICAL", "OPEN", "OBSTRUCTED"}
SEVERITIES = ("CRITICAL","MAJOR","MINOR","VERIFIED_PASS","OPEN")


def verdict(criteria):
    status = {k: criteria[k]["grade"] for k in KEYS}
    if set(status.values()) - GRADES:
        raise ValueError("Unknown criterion grade")
    if "OBSTRUCTED" in status.values():
        label = "LINK1-FAIL"
    elif set(status.values()) == {"CERTIFIED"}:
        label = "LINK1-PASS"
    else:
        label = "LINK1-CONDITIONAL"
    ready = all(status[k]=="CERTIFIED" for k in ("L1-a","L1-b","L1-c","L1-e"))
    return {"track_verdict":label,
            "audit_of_track_verdict":"CONFIRMED" if label=="LINK1-CONDITIONAL" else "AMENDED",
            "core_link_1":"PASS" if label=="LINK1-PASS" else ("PARTIAL" if "CERTIFIED" in status.values() else "OPEN"),
            "c5_interface":"READY" if ready else "NOT-READY",
            "criteria":{k:dict(grade=status[k], audit=criteria[k]["audit"]) for k in KEYS}}


def assemble():
    plans = json.loads((ROOT/"criteria.json").read_text())
    def optional(name, default):
        path = ROOT/name
        return json.loads(path.read_text()) if path.exists() else default
    evidence = optional("arithmetic.json", {})
    loops = optional("loops.json", [])
    validation = json.loads((ROOT/"verification.json").read_text())
    with (ROOT/"findings.tsv").open() as f:
        counts = Counter(row["severity"] for row in csv.DictReader(f,delimiter="\t"))
    decision = verdict(plans["criteria"])
    pending = [k for k in plans["priority"] if decision["criteria"][k]["grade"]!="CERTIFIED"]
    return {
        "track":"X24E", "audited_track":"24E",
        "base_commit":plans["base_commit"], "audited_commit":plans["audited_commit"],
        **decision, "severity_tally":{k:counts[k] for k in SEVERITIES},
        "support_N":evidence.get("support"), "vertices":evidence.get("vertices"),
        "random_exact_leaves":sum(p["random_count"] for p in evidence.get("boxes", [])),
        "tiling_counts":[p["leaf_count"] for p in evidence.get("boxes", [])],
        "loop_enclosures":len(loops), "positive_controls":{k:evidence.get("frozen", {})[k][0]
                                  for k in sorted(evidence.get("frozen", {})) if k.startswith("PC")},
        "frozen_records":len(evidence.get("frozen", {})), "adversarial_records":len(evidence.get("adversarial", {})),
        "gap_window_GeV":evidence.get("gaps"), "dimensional_reach_GeV":max(evidence.get("dimensional_reach", []), default=None),
        "matching_ladder":{k:v[0] for k,v in evidence.get("tolerance", {}).items()},
        "next_computation":plans["next_computations"][pending[0]] if pending else None,
        "verification":validation,
    }


if __name__=="__main__":
    (ROOT/"wave24_handoff.json").write_text(json.dumps(assemble(),indent=2,allow_nan=False,sort_keys=True)+"\n")
