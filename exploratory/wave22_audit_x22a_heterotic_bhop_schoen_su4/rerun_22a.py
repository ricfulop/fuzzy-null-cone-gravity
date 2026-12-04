"""Probe 7 and S01: replay Track 22A at its commit in a throwaway directory (git archive, never a
merge) and record provenance, its handoff check, its Lean run and its pytest counts.

Nothing timing-dependent is serialized (the pytest summary line carries seconds)."""
import json
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

TRACK_COMMIT = "59057df3071b26d4353895ac8c842176f84aeb20"
GATE_COMMIT = "659a7c375a525109743415f52f5158236ed57bc8"
BASE_COMMIT = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
QUARANTINE = ("c3c4dca", "a0a5f68", "417c8be")
TRACK_DIR = "exploratory/wave22_track22a_heterotic_bhop_schoen_su4"
GATE_FILES = ("design.md", "gate.py", "test_design.py")
TASK_BRIEF = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/"
                  "wave22-briefs-2026-12-03/dispatched/task_22a.md")
ENV = {"OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "2",
       "TORCH_NUM_THREADS": "4", "ELAN_OFFLINE": "1", "PYTHONDONTWRITEBYTECODE": "1"}


def git(*args, check=True):
    top = subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=Path(__file__).resolve().parent,
                         capture_output=True, text=True, check=True).stdout.strip()
    return subprocess.run(["git", *args], cwd=top, capture_output=True, text=True, check=check)


def ancestor(a, b):
    return git("merge-base", "--is-ancestor", a, b, check=False).returncode == 0


def provenance():
    import hashlib
    gate_diff = git("diff", "--name-only", GATE_COMMIT, TRACK_COMMIT, "--",
                    *(f"{TRACK_DIR}/{f}" for f in GATE_FILES)).stdout.split()
    files = git("ls-tree", "-r", "--name-only", TRACK_COMMIT, "--", TRACK_DIR).stdout.split()
    brief = hashlib.sha256(TASK_BRIEF.read_bytes()).hexdigest() if TASK_BRIEF.exists() else None
    return {
        "base_is_ancestor_of_gate": ancestor(BASE_COMMIT, GATE_COMMIT),
        "gate_is_ancestor_of_track": ancestor(GATE_COMMIT, TRACK_COMMIT),
        "quarantine_ancestor_of_track": {q: ancestor(q, TRACK_COMMIT) for q in QUARANTINE},
        "gate_files_changed_after_gate": gate_diff,
        "track_file_count": len(files),
        "task_brief_sha256": brief,
    }


def leaf_count(obj):
    if isinstance(obj, dict):
        return sum(leaf_count(v) for v in obj.values())
    if isinstance(obj, list):
        return sum(leaf_count(v) for v in obj)
    return 1


def replay():
    env = {**os.environ, **ENV}
    with tempfile.TemporaryDirectory(prefix="x22a-replay-") as work:
        top = git("rev-parse", "--show-toplevel").stdout.strip()
        tar = subprocess.run(["git", "archive", "--format=tar", TRACK_COMMIT, TRACK_DIR], cwd=top,
                             capture_output=True, check=True).stdout
        subprocess.run(["tar", "-x", "-C", work], input=tar, check=True)
        root = Path(work) / TRACK_DIR
        handoff = json.loads((root / "handoff.json").read_text())
        check = subprocess.run([sys.executable, "reproduce.py", "--check"], cwd=root, env=env,
                               capture_output=True, text=True)
        lean = subprocess.run([sys.executable, "verify_lean.py"], cwd=root, env=env,
                              capture_output=True, text=True)
        lean_json = json.loads(lean.stdout) if lean.returncode == 0 else None
        tests = subprocess.run([sys.executable, "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-v"],
                               cwd=root, env=env, capture_output=True, text=True)
        out = tests.stdout
        count = lambda word: sum(int(n) for n in re.findall(rf"(\d+) {word}", out.splitlines()[-1]))
        per_test = re.findall(r"::(\w+) (PASSED|FAILED|SKIPPED|ERROR)", out)
        leftovers = sorted(p.name for p in root.rglob("*") if p.name == "__pycache__" or p.suffix == ".pyc")
        leaf_test = (root / "test_results.py").read_text()
        return {
            "handoff_check_exit": check.returncode,
            "handoff_leaves": leaf_count(handoff),
            "lean_exit": lean.returncode,
            "lean": None if lean_json is None else {
                "theorems": lean_json["theorems"], "warnings": lean_json["warnings"],
                "sorry": lean_json["sorry"], "axioms": lean_json["axioms"],
                "mutations_failing": sum(1 for m in lean_json["mutations"] if m["exit_code"] != 0)},
            "pytest_exit": tests.returncode,
            "pytest": {"passed": count("passed"), "failed": count("failed"), "skipped": count("skipped"),
                       "warnings": count("warning")},
            "tests": [name for name, status in per_test],
            "statuses": sorted({status for _, status in per_test}),
            "bytecode_left_after_run": leftovers,
            "leaf_test_mutates_every_leaf": ("for path in leaf_paths(raw)" in leaf_test
                                             and '{"altered":True}' in leaf_test
                                             and "pytest.raises(AssertionError)" in leaf_test),
        }


def run():
    return {"provenance": provenance(), "replay": replay()}


if __name__ == "__main__":
    print(json.dumps(run(), indent=1, allow_nan=False))
