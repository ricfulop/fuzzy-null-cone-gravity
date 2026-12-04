"""Git ancestry and gate-timing checks (Probe 1 and Probe 7).  Needs the repository's git
history; writes ancestry.json.  Usage: python3 ancestry.py
"""
import json
import os
import subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
GATE = "1679075bf13883a527907ecbb4b5e9efc3f14763"
RESULTS = "254adb9c40d5b262368a6105639ab538f79dc149"
QUARANTINE = ["c3c4dca", "a0a5f68", "417c8be"]
SUB = "exploratory/wave21_track21b_rank_two_gauge_charge_parity"


def git(*args):
    p = subprocess.run(["git", *args], cwd=HERE, capture_output=True, text=True)
    return p.returncode, p.stdout


def is_ancestor(a, b):
    return git("merge-base", "--is-ancestor", a, b)[0] == 0


def main():
    out = {"base_is_ancestor_of_HEAD": is_ancestor(BASE, "HEAD"),
           "quarantined_ancestor_of_HEAD": {q: is_ancestor(q, "HEAD") for q in QUARANTINE},
           "gate_is_ancestor_of_results": is_ancestor(GATE, RESULTS),
           "base_is_ancestor_of_gate": is_ancestor(BASE, GATE),
           "quarantined_ancestor_of_results": {q: is_ancestor(q, RESULTS) for q in QUARANTINE}}
    _, gate_files = git("diff", "--name-only", BASE, GATE)
    _, res_files = git("diff", "--name-only", GATE, RESULTS)
    out["gate_commit_files"] = gate_files.split()
    out["results_files_outside_folder"] = [f for f in res_files.split() if not f.startswith(SUB + "/")]
    _, d = git("diff", "-U0", GATE, RESULTS, "--", ":(top)" + SUB + "/decisions.tsv")
    removed = [l for l in d.splitlines() if l.startswith("-") and not l.startswith("---")]
    added = [l[1:].split("\t")[0] for l in d.splitlines() if l.startswith("+") and not l.startswith("+++")]
    out["decisions_rows_removed_by_results"] = len(removed)
    out["decisions_rows_added_by_results"] = added
    _, t = git("show", "-s", "--format=%ci", GATE)
    _, t2 = git("show", "-s", "--format=%ci", RESULTS)
    out["gate_time"], out["results_time"] = t.strip(), t2.strip()
    return out


if __name__ == "__main__":
    r = main()
    with open(os.path.join(HERE, "ancestry.json"), "w") as fh:
        json.dump(r, fh, indent=1, allow_nan=False)
    print(json.dumps(r, indent=1))
