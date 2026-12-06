"""Replay 24D's own verification at 8c59db6 in a throwaway clone (probe 7).

    python3 -B replay_24d.py <empty-scratch-dir>      # writes outputs/replay_24d.json

The clone runs 24D's run_verify.sh steps one at a time, each through 24D's local_job.py
(which refuses to start above load 16 and caps CPU at 850 s), after this process has checked
the 1-minute load itself.  Nothing from 24D is imported here: its code runs only as child
processes inside the clone, and only its output files are read back.
"""
import sys

sys.dont_write_bytecode = True

import os  # noqa: E402
import re  # noqa: E402
import resource  # noqa: E402
import subprocess  # noqa: E402
import time  # noqa: E402
from pathlib import Path  # noqa: E402

from common import ENV, HERE, OUT, load_guard, read_json, write_json  # noqa: E402

COMMIT = "8c59db6a7bffa1d39259aa48a05de15ac41808be"
BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
QUARANTINED = ("c3c4dca", "a0a5f68", "417c8be")
FOLDER = "exploratory/wave24_track24d_bhop_threshold_log_coefficients"
PDFFONTS = "/opt/homebrew/bin/pdffonts"
STEPS = [
    ("reproduce_stage1", ["python3", "reproduce.py", "--stage1"]),
    ("reproduce_stage2", ["python3", "reproduce.py", "--stage2"]),
    ("verify_lean", ["python3", "verify_lean.py"]),
    ("plot", ["python3", "figures/plot_thresholds.py"]),
    ("pytest", ["python3", "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-v"]),
]


def git(repo, *args, strip=True):
    p = subprocess.run(["git", "-C", str(repo), *args], capture_output=True, text=True)
    return p.returncode, (p.stdout.strip() if strip else p.stdout)


def child_cpu():
    r = resource.getrusage(resource.RUSAGE_CHILDREN)
    return r.ru_utime + r.ru_stime


def pytest_counts(text):
    tail = text.strip().splitlines()[-1] if text.strip() else ""
    counts = {k: 0 for k in ("passed", "failed", "skipped", "warnings", "errors", "error")}
    for n, word in re.findall(r"(\d+) (passed|failed|skipped|warnings?|errors?)", tail):
        key = "warnings" if word.startswith("warning") else word
        counts[key] = counts.get(key, 0) + int(n)
    return counts


def fonts(pdf):
    p = subprocess.run([PDFFONTS, str(pdf)], capture_output=True, text=True)
    names = []
    for line in p.stdout.splitlines()[2:]:
        if line.strip():
            names.append(line.split()[0].split("+", 1)[-1])
    return sorted(set(names))


def main(scratch):
    scratch = Path(scratch).resolve()
    repo = HERE.parents[1]
    clone = scratch / "replay24d"
    if clone.exists():
        raise SystemExit(f"{clone} exists; pass an empty directory")
    out = {"commit": COMMIT, "steps": []}
    rc, _ = git(scratch.parent, "clone", "--quiet", "--no-checkout", str(repo), str(clone))
    if rc:
        subprocess.run(["git", "clone", "--quiet", "--no-checkout", str(repo), str(clone)], check=True)
    git(clone, "checkout", "--quiet", "--detach", COMMIT)
    out["head"] = git(clone, "rev-parse", "HEAD")[1]
    out["base_is_ancestor"] = git(clone, "merge-base", "--is-ancestor", BASE, COMMIT)[0] == 0
    out["quarantined_ancestors"] = [q for q in QUARANTINED
                                    if git(clone, "merge-base", "--is-ancestor", q, COMMIT)[0] == 0]
    tracked = git(clone, "ls-tree", "-r", "--name-only", COMMIT, "--", FOLDER)[1].splitlines()
    out["tracked_files"] = len(tracked)
    out["tracked_pdfs"] = sorted(f[len(FOLDER) + 1:] for f in tracked if f.lower().endswith(".pdf"))
    out["tracked_large_files"] = sorted(
        f[len(FOLDER) + 1:] for f in tracked if (clone / f).stat().st_size > 2_000_000)
    work = clone / FOLDER
    env = dict(os.environ, **ENV)
    for name, cmd in STEPS:
        tries = 0
        while True:
            guard = load_guard()
            c0, w0 = child_cpu(), time.time()
            p = subprocess.run(["python3", "local_job.py", *cmd], cwd=work, env=env,
                               capture_output=True, text=True)
            tries += 1
            if p.returncode != 75 or tries >= 6:
                break
        row = {"step": name, "returncode": p.returncode, "tries": tries, **guard,
               "cpu_s": round(child_cpu() - c0, 1), "wall_s": round(time.time() - w0, 1)}
        if name == "pytest":
            row["counts"] = pytest_counts(p.stdout)
            row["collected"] = sum(1 for line in p.stdout.splitlines()
                                   if re.search(r"::\S+ (PASSED|FAILED|SKIPPED|ERROR)", line))
        else:
            row["stdout_tail"] = [line for line in p.stdout.strip().splitlines()[-3:]
                                  if not re.search(r"\d+\.\d+s\b|load", line)]
        out["steps"].append(row)
    lean = read_json(work / "lean_results.json")
    out["lean"] = lean
    muts = lean.get("mutations", {})
    out["lean_mutations_live"] = sum(1 for v in (muts.values() if isinstance(muts, dict) else muts)
                                     if (v.get("rejected") if isinstance(v, dict) else v))
    out["figure_fonts"] = {p.name: fonts(p) for p in sorted((work / "figures").glob("*.pdf"))}
    status = git(clone, "status", "--porcelain", "--", FOLDER, strip=False)[1].splitlines()
    out["files_changed_by_replay"] = sorted(line[3:][len(FOLDER) + 1:] for line in status if line.strip())
    out["changed_pdf_metadata_only"] = {}
    for rel in out["files_changed_by_replay"]:
        if rel.endswith(".pdf"):
            old = subprocess.run(["git", "-C", str(clone), "show", f"{COMMIT}:{FOLDER}/{rel}"],
                                 capture_output=True).stdout
            new = (work / rel).read_bytes()
            strip = re.compile(rb"/CreationDate \(D:[^)]*\)")
            out["changed_pdf_metadata_only"][rel] = strip.sub(b"", old) == strip.sub(b"", new)
    out["cpu_s_total"] = round(sum(r["cpu_s"] for r in out["steps"]), 1)
    write_json(OUT / "replay_24d.json", out)
    print({r["step"]: r["returncode"] for r in out["steps"]}, out["lean_mutations_live"])


if __name__ == "__main__":
    main(sys.argv[1])
