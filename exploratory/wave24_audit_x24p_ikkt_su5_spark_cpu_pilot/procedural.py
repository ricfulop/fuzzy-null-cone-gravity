"""Probe E procedural evidence from 24P's git history (read-only git show / git log).

    python3 procedural.py          # writes results/procedural.json

Records, for the audited track 24P:
  * freeze immutability: every file added by the Task 0 gate f608a02b, byte-compared with
    the archived commit 99925516 (SHA-256 of both blobs);
  * the post-freeze commit list touching 24P's folder, with the files each changed;
  * D10: the files changed by the dependency pin 2c4af4a4 and the classes they fall in
    (frozen, kernel/sampler/statistics/verdict, version-check code, records);
  * SHA-256 of 24P's archived ledger, analysis and checkpoint files at 99925516 so the
    offline analysis can confirm archive24p/ holds byte copies.
Nothing from 24P is executed.
"""
from __future__ import annotations

import hashlib
import json
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
DESIGN = json.loads((HERE / "audit_design.json").read_text())
TARGET = DESIGN["target"]
FOLDER = TARGET["folder"]
PIN = "2c4af4a4d67027444da15728478ba5fe3e9f7d3b"
# commits recorded by the failed preflight (run 6ac2b8e9) and by the retry (run c8c56e11)
FAILED_RUN_COMMIT = "c16ce671"
RETRY_RUN_COMMIT = "060b7203"
CODE_CLASSES = {
    "frozen": ("design_gate.json", "verdict.py", "test_verdict.py"),
    "numerics": ("kernel/", "sampler.py", "blocked.py", "analysis.py", "storage.py"),
}


def git(*args, binary=False):
    top = subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=HERE, capture_output=True,
                         check=True).stdout.decode().strip()
    out = subprocess.run(["git", *args], cwd=top, capture_output=True, check=True)
    return out.stdout if binary else out.stdout.decode()


def blob_sha(commit, path):
    try:
        raw = git("show", f"{commit}:{path}", binary=True)
    except subprocess.CalledProcessError:
        return None
    return hashlib.sha256(raw).hexdigest()


def classify(name):
    rel = name.split(FOLDER + "/", 1)[-1]
    if rel in CODE_CLASSES["frozen"]:
        return "frozen"
    if any(rel == c or rel.startswith(c) for c in CODE_CLASSES["numerics"]):
        return "numerics"
    if rel == "spark.py":
        return "runner"
    return "records"


def main():
    added = [p for p in git("show", "--name-only", "--diff-filter=A", "--format=", TARGET["freeze"]).split()
             if p]
    freeze = []
    for path in added:
        a, b = blob_sha(TARGET["freeze"], path), blob_sha(TARGET["commit"], path)
        freeze.append({"path": path.split(FOLDER + "/", 1)[-1], "sha256_freeze": a, "sha256_target": b,
                       "identical": a is not None and a == b})
    log = git("log", "--format=%H %s", f"{TARGET['freeze']}..{TARGET['commit']}", "--", FOLDER).splitlines()
    commits = []
    for line in log:
        sha, subject = line.split(" ", 1)
        files = [p for p in git("show", "--name-only", "--format=", sha).split() if p.startswith(FOLDER)]
        commits.append({"commit": sha, "subject": subject,
                        "files": sorted(p.split(FOLDER + "/", 1)[-1] for p in files),
                        "classes": sorted({classify(p) for p in files})})
    pin_files = [p for p in git("show", "--name-only", "--format=", PIN).split() if p.startswith(FOLDER)]
    pin_diff = git("show", "--format=", PIN, "--", f"{FOLDER}/spark.py")
    removed = [ln[1:].strip() for ln in pin_diff.splitlines() if ln.startswith("-") and not ln.startswith("---")]
    added_lines = [ln[1:].strip() for ln in pin_diff.splitlines() if ln.startswith("+") and not ln.startswith("+++")]
    tolerance_words = ("tol", "limit", "1e-", "threshold")
    d10 = {"pin_commit": PIN,
           "files": sorted(p.split(FOLDER + "/", 1)[-1] for p in pin_files),
           "classes": {p.split(FOLDER + "/", 1)[-1]: classify(p) for p in pin_files},
           "runner_removed_lines": removed, "runner_added_lines": added_lines,
           "runner_lines_touch_tolerance": any(w in ln for ln in removed + added_lines for w in tolerance_words)}
    span = [p for p in git("diff", "--name-only", FAILED_RUN_COMMIT, RETRY_RUN_COMMIT, "--", FOLDER).split() if p]
    span_classes = {p.split(FOLDER + "/", 1)[-1]: classify(p) for p in span}
    d10["span"] = {"from_commit": FAILED_RUN_COMMIT, "to_commit": RETRY_RUN_COMMIT,
                   "classes": span_classes,
                   "frozen_changed": sorted(k for k, v in span_classes.items() if v == "frozen"),
                   "numerics_changed": sorted(k for k, v in span_classes.items() if v == "numerics"),
                   "kernel_changed": sorted(k for k in span_classes if k.startswith("kernel/"))}
    records = {}
    for name in ("results/cpu_ledger.jsonl", "results/analysis.json", "results/kernel.json",
                 "results/mac_replay.json", "design_gate.json",
                 *(f"results/{s}_{c}.npz" for s in ("spread", "near-commuting") for c in range(3))):
        records[name] = blob_sha(TARGET["commit"], f"{FOLDER}/{name}")
    out = {"freeze": {"commit": TARGET["freeze"], "files": freeze,
                      "identical": bool(freeze) and all(f["identical"] for f in freeze)},
           "post_freeze_commits": commits, "d10": d10, "target_blobs": records}
    with open(HERE / "results" / "procedural.json", "w") as fh:
        fh.write(json.dumps(out, indent=1, sort_keys=True, allow_nan=False) + "\n")
    print(json.dumps({"freeze_identical": out["freeze"]["identical"], "commits": len(commits),
                      "d10_classes": d10["classes"]}))


if __name__ == "__main__":
    main()
