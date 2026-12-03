"""Audit X19B: clean replay of Track 19B (commit 89ed222) and JSON mutation tests.

usage: python replay19b.py CLONE_DIR [--full]
CLONE_DIR is a `git clone --shared` of this repository checked out (detached) at
89ed22250c1cde7cbc779f22bea95f8b90be5031.  Nothing from 19B is imported here:
every 19B program runs as a subprocess inside the clone.  Mutated files are
restored byte for byte.  Writes replay19b.json next to this file.
"""
import filecmp
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
AUDITED = "89ed22250c1cde7cbc779f22bea95f8b90be5031"
BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
QUARANTINE = ("c3c4dca", "a0a5f68", "417c8be")
FOLDER = "exploratory/wave19_track19b_p3_row33_marked_test"
MIRROR = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/"
              "wave19-track19b-p3-row33-marked-test-2026-12-03")
UV = ["uv", "run", "--isolated", "--no-project", "--with", "passagemath-singular==10.8.15",
      "--with", "sympy==1.14.0", "--with", "pytest"]
ENV = dict(os.environ, OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2",
           TORCH_NUM_THREADS="4", ELAN_OFFLINE="1", PYTHONDONTWRITEBYTECODE="1")


def run(cmd, cwd, timeout=7200):
    t = time.time()
    p = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, env=ENV, timeout=timeout)
    return p, round(time.time() - t, 1)


def pytest_counts(text):
    tail = text.strip().splitlines()[-1] if text.strip() else ""
    counts = {k: 0 for k in ("passed", "failed", "skipped", "warnings", "errors")}
    for n, k in re.findall(r"(\d+) (passed|failed|skipped|warnings?|errors?)", tail):
        key = k if k.endswith("s") else k + "s"
        if key == "warning":
            key = "warnings"
        counts[key if key in counts else k] = int(n)
    return counts, tail


def git(cwd, *args):
    return subprocess.run(["git", *args], cwd=cwd, capture_output=True, text=True)


def control_chars(folder):
    bad = []
    for p in sorted(folder.rglob("*")):
        if p.is_file() and p.suffix in {".md", ".py", ".json", ".tsv", ".lean"}:
            text = p.read_text()
            if any(ord(ch) < 32 and ch not in "\n\t" for ch in text):
                bad.append(p.name)
    return bad


def mirror_identical(folder):
    cmp = filecmp.dircmp(folder, MIRROR)
    files = sorted(p.name for p in folder.iterdir() if p.is_file())
    same = (not cmp.left_only and not cmp.right_only and not cmp.diff_files and not cmp.funny_files)
    deep = all(filecmp.cmp(folder / f, MIRROR / f, shallow=False) for f in files)
    return same and deep, len(files)


def mutate_and_test(folder, filename, path_keys, new_value):
    target = folder / filename
    original = target.read_bytes()
    try:
        obj = json.loads(original)
        cur = obj
        for k in path_keys[:-1]:
            cur = cur[k]
        old = cur[path_keys[-1]]
        cur[path_keys[-1]] = new_value
        target.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n")
        p, secs = run([*UV, "python", "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-q",
                       "-x", "test_track.py"], folder)
        counts, tail = pytest_counts(p.stdout)
        return {"file": filename, "path": list(map(str, path_keys)), "old": old, "new": new_value,
                "failed_tests": counts["failed"] + counts["errors"], "summary": tail,
                "caught": p.returncode != 0, "seconds": secs}
    finally:
        target.write_bytes(original)
        assert target.read_bytes() == original


def main():
    clone = Path(sys.argv[1]).resolve()
    full = "--full" in sys.argv
    folder = clone / FOLDER
    out = {"audited_commit": AUDITED}
    out["head"] = git(clone, "rev-parse", "HEAD").stdout.strip()
    assert out["head"] == AUDITED
    out["status_clean"] = git(clone, "status", "--porcelain").stdout.strip() == ""
    out["base_is_ancestor"] = git(clone, "merge-base", "--is-ancestor", BASE, "HEAD").returncode == 0
    out["quarantine_not_ancestor"] = {c: git(clone, "merge-base", "--is-ancestor", c, "HEAD").returncode == 1
                                      for c in QUARANTINE}
    out["file_count"] = len([p for p in folder.iterdir() if p.is_file()])
    out["mirror_byte_identical"], _ = mirror_identical(folder)
    out["control_character_files"] = control_chars(folder)
    forbidden = "".join(map(chr, (111, 114, 120)))
    out["banned_token_files"] = [p.name for p in folder.rglob("*") if p.is_file()
                                 and forbidden in p.read_text().lower()]
    msg = git(clone, "log", f"{BASE}..HEAD", "--format=%B").stdout
    out["banned_token_in_commit_message"] = forbidden in msg.lower()
    # pristine pytest
    p, secs = run([*UV, "python", "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-v",
                   "test_track.py"], folder)
    counts, tail = pytest_counts(p.stdout)
    out["pytest"] = {**counts, "summary": tail, "seconds": secs, "returncode": p.returncode,
                     "test_ids": re.findall(r"^(test_track\.py::\S+) PASSED", p.stdout, re.M)}
    # Lean via 19B's own checker (4 theorems, 3 live mutations)
    p, secs = run([*UV, "python", "-c", "import json; from lean_check import lean_check; "
                   "print(json.dumps(lean_check()))"], folder)
    out["lean"] = json.loads(p.stdout.strip().splitlines()[-1]) if p.returncode == 0 else {"error": p.stderr[-2000:]}
    out["lean"]["seconds"] = secs
    # reproduce.py: light replay always; full replay (all chart certificates) with --full
    p, secs = run([*UV, "python", "reproduce.py", "--light"], folder)
    out["reproduce_light"] = {"returncode": p.returncode, "last_line": p.stdout.strip().splitlines()[-1]
                              if p.stdout.strip() else "", "seconds": secs}
    changed = git(clone, "status", "--porcelain").stdout.strip()
    out["reproduce_light_changed_files"] = changed.splitlines() if changed else []
    if full:
        p, secs = run([*UV, "python", "reproduce.py"], folder, timeout=4 * 7200)
        out["reproduce_full"] = {"returncode": p.returncode, "last_line": p.stdout.strip().splitlines()[-1]
                                 if p.stdout.strip() else "", "seconds": secs,
                                 "stdout_tail": p.stdout.strip().splitlines()[-6:]}
        changed = git(clone, "status", "--porcelain").stdout.strip()
        out["reproduce_full_changed_files"] = changed.splitlines() if changed else []
        if changed:
            diff = git(clone, "diff", "--stat").stdout
            out["reproduce_full_diff_stat"] = diff.strip().splitlines()
    # mutation tests on serialized headline entries
    muts = [
        ("science.json", ["point_fibre", "G"], "1/2"),
        ("science.json", ["point_fibre", "c2"], "1"),
        ("science.json", ["row43", "x_prime_pairing"], "1/4"),
        ("handoff.json", ["point_fibre", "x"], "1/4"),
        ("handoff.json", ["row43_optional", "x_prime_pairing"], "-1/2"),
        ("witness_member.json", ["coefficients", "6", 0, 4], 24),
    ]
    out["mutations"] = [mutate_and_test(folder, *m) for m in muts]
    out["all_mutations_caught"] = all(m["caught"] for m in out["mutations"])
    # restore any bytecode or stray files and confirm the clone is pristine again
    for pyc in folder.rglob("*.pyc"):
        pyc.unlink()
    out["clone_clean_after"] = git(clone, "status", "--porcelain", "--untracked-files=all").stdout.strip().splitlines()
    (HERE / ("replay19b_full.json" if full else "replay19b.json")).write_text(
        json.dumps(out, indent=1, allow_nan=False) + "\n")
    print(json.dumps({k: v for k, v in out.items() if k != "mutations"}, indent=1))
    print([(m["path"], m["caught"]) for m in out["mutations"]])


if __name__ == "__main__":
    main()
