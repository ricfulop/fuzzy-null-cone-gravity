"""Freeze audit verdict computation and build the Wave 24 handoff."""
import csv
import json
from collections import Counter
from hashlib import sha256

from reanalysis import HERE


SEVERITIES = {"CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN"}
GATES = ("V1", "V2", "V3")
REQUIRED = (*GATES, "A01", "A02", "A03")
PASS = "VERIFIED_PASS"


def route(grades):
    if all(grades[k] == "CRITICAL" for k in GATES):
        return "KILL"
    if all(grades[k] == PASS for k in REQUIRED):
        return "PASS"
    return "HOLD"


def findings_by_id():
    with (HERE/"findings.tsv").open() as f:
        records = list(csv.DictReader(f, delimiter="\t"))
    grades = {r["id"]:r["grade"] for r in records}
    if len(records) != len(grades) or not set(grades.values()) <= SEVERITIES:
        raise ValueError("findings need unique IDs and supported grades")
    return grades


def confirmation(grade):
    return {"VERIFIED_PASS":"CONFIRMED", "CRITICAL":"REFUTED", "OPEN":"OPEN",
            "MAJOR":"OPEN", "MINOR":"CONFIRMED"}[grade]


def omega8_handoff(chains):
    output = {}
    for name, item in chains.items():
        if item["metadata"]["omega"] != 8:
            continue
        entry = {"n":item["n"], "sha256":item["sha256"],
                 "start_block":item["metadata"]["block"],
                 "irreducible_marker":item["irrep_proxy_ranges"]}
        for source, field in (("estimates","full_post_burnin_window"),
                              ("marker_after","settled_after_final_entry")):
            if source in item:
                entry[field] = {k:{p:item[source][k][p] for p in ("mean","se")}
                                for k in ("gate","X3","X10")}
        output[name] = entry
    return output


def handoff():
    def read(name):
        return json.loads((HERE/name).read_text())
    r = read("archive_results.json")
    n = read("independent_results.json")
    g = findings_by_id()
    by_omega = {}
    for omega, gate in zip(("8", "4.2", "2"), GATES):
        archived = r["results"][omega]["combined"]
        by_omega[omega] = {"gate_status":confirmation(g[gate]),
                           "scope": "irreducible-start conditional" if omega == "8" else "production",
                           "target":r["targets"]["3:"+omega]["mean"],
                           "gate":archived["gate"], "X3":archived["X3"], "X10":archived["X10"],
                           "W1_z":archived["W1"]["z_target"], "W2_z":archived["W2"]["z_target"]}
    files = ("archive_results.json", "independent_results.json", "findings.tsv", "decisions.tsv",
             "figure8.json", "lean_results.json", "producer_checks.json", "provenance.json",
             "basin_results.json", "timing.json", "replay_verification.json")
    return {"scope":"polarized SU(3) finite N",
            "recommendation":route(g), "core_link":2, "gate_closures":[],
            "grades":g, "severity_tally":{k:Counter(g.values())[k] for k in sorted(SEVERITIES)},
            "archive":by_omega,
            "M1":{"limitation":confirmation(g["A04"]), "resolved":g["A01"] == PASS},
            "M2":{"archived_limitation":confirmation(g["A05"]),
                  "independent_four_percent":g["A02"] == PASS},
            "independent_4p2":{k:{p:n["pool_4p2"][k][p] for p in ("mean","se","count")}
                              for k in ("gate","X3","X10","cos")},
            "independent_8":omega8_handoff(n["chains"]),
            "su4":{"omega":[4.2,8],
                   "targets":[r["targets"]["4:4.2"]["mean"],r["targets"]["4:8"]["mean"]],
                   "conditional_pilot_core_hours":4,"cap_core_hours":30,"remote_dollars":0},
            "chain_cpu_hours":sum(c["cpu_seconds"] for c in n["chains"].values())/3600,
            "files_sha256":{name:sha256((HERE/name).read_bytes()).hexdigest() for name in files}}


if __name__ == "__main__":
    from reanalysis import write_json
    write_json(HERE/"wave24_handoff.json", handoff())
