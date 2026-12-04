"""Trace decision text, immutable data roles, and the public gate record."""
import csv
import io
import json
import re
import subprocess

from reanalysis import HERE, SOURCE, TRACK, archived, write_json

BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"


def git(*args):
    return subprocess.run(["git", *args], cwd=HERE, check=True, capture_output=True, text=True).stdout


def decisions(contents):
    return {r["id"]: r["decision"] for r in csv.DictReader(io.StringIO(contents), delimiter="\t")}


def provenance():
    production = archived("logs/production_log.txt").decode()
    launches = dict((name, date) for date, name in re.findall(r"(?m)^(\d{4}-\d\d-\d\d \d\d:\d\d:\d\d) launch (\w+)", production))
    logs = git("log", "--reverse", "--format=%H %aI %cI", f"{BASE}..{TRACK}").splitlines()
    first, previous, changes = {}, {}, {}
    for log in logs:
        sha, author, committer = log.split()
        current = decisions(git("show", sha+":"+SOURCE+"decisions.tsv"))
        for key, value in current.items():
            stamp = {"commit":sha, "author":author, "committer":committer}
            first.setdefault(key, stamp)
            if key in previous and previous[key] != value:
                changes.setdefault(key, []).append(stamp)
        previous = current
    gate_first = git("log", "--reverse", "--format=%H %cI", f"{BASE}..{TRACK}", "--",
                    ":(top)"+SOURCE+"logs/analyze_stdout.txt", ":(top)"+SOURCE+"results/results.json").splitlines()
    original_size = sum(int(m.group(1)) for m in re.finditer(
        r"(?m)^100644 blob [\da-f]+\s+(\d+)\s", git("ls-tree","--full-tree","-rl",TRACK,"--",SOURCE)))
    handoff = json.loads(archived("track18d_handoff.json"))
    return {"decision_first_commits":first, "changed_decisions":changes,
            "launches_local_est":launches, "gate_output_commits":gate_first,
            "gate_log":archived("logs/analyze_stdout.txt").decode().splitlines(),
            "manifest_passes":json.loads(archived("runs/manifest.json"))["passes"],
            "repository_bytes":original_size,
            "runner_summary": [line for line in production.splitlines() if "done; total CPU" in line],
            "archived_verdict_value": handoff["recommendation"]}


if __name__ == "__main__":
    write_json(HERE/"provenance.json", provenance())
