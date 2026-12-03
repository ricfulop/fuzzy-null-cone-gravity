"""X17D Probe 6: rerun Track 17D's own pytest (18 tests) and Lean replay from a CLEAN CLONE, check
ancestry, and compare 17D's mirror byte-for-byte with its commit.

The clone is a throw-away `git clone --shared --no-checkout` of the project repository with a sparse
checkout of 17D's folder at 7b7c4ac on 17D's branch name (17D's git-provenance test requires it):
    git clone -q --shared --no-checkout <repo> <clone>
    git -C <clone> sparse-checkout set exploratory/wave17_track17d_ikkt_polarized_localization
    git -C <clone> checkout -q -b research/wave17-track17d-ikkt-polarized-localization-2026-12-03 7b7c4ac...
Usage: python3 rerun_17d.py <clone_root>.  lean_results.json is restored with `git checkout --` afterwards.
Writes results/track17d_rerun.json.
"""
from __future__ import annotations

import filecmp
import json
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
COMMIT = "7b7c4ac1a5a345471edb6777768ae80fc818e019"
FOLDER = "exploratory/wave17_track17d_ikkt_polarized_localization"
MIRROR = "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave17-track17d-ikkt-polarized-localization-2026-12-03"


def tree_equal(a, b):
    cmp = filecmp.dircmp(a, b)
    if cmp.left_only or cmp.right_only or cmp.funny_files:
        return False
    _, mismatch, errors = filecmp.cmpfiles(a, b, cmp.common_files, shallow=False)
    return not mismatch and not errors and all(tree_equal(os.path.join(a, d), os.path.join(b, d))
                                               for d in cmp.common_dirs)


def main(clone):
    folder = os.path.join(clone, FOLDER)
    env = dict(os.environ, OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2",
               TORCH_NUM_THREADS="4", ELAN_OFFLINE="1", PYTHONDONTWRITEBYTECODE="1")
    git = lambda *a: subprocess.run(["git", *a], cwd=folder, capture_output=True, text=True)  # noqa: E731
    head = git("rev-parse", "HEAD").stdout.strip()
    branch = git("branch", "--show-current").stdout.strip()
    anc = {c: git("merge-base", "--is-ancestor", c, "HEAD").returncode for c in ("35f67a9", "c3c4dca", "a0a5f68", "417c8be")}
    py = subprocess.run([sys.executable, "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-v"],
                        cwd=folder, capture_output=True, text=True, env=env)
    last = py.stdout.strip().splitlines()[-1]
    counts = {k: int(v) for v, k in re.findall(r"(\d+) (passed|failed|skipped|warnings?|errors?)", last)}
    lean = subprocess.run([sys.executable, "lean_checks.py"], cwd=folder, capture_output=True, text=True, env=env)
    with open(os.path.join(folder, "lean_results.json")) as fh:
        lr = json.load(fh)
    lean_identical = git("diff", "--quiet", "--", "lean_results.json").returncode == 0
    git("checkout", "--", "lean_results.json")
    status = git("status", "--porcelain").stdout.strip()
    out = {"clone_head": head, "clone_branch": branch, "head_is_17d_commit": head == COMMIT,
           "ancestry_exit_codes": anc,
           "pytest_exit": py.returncode, "pytest_summary": last, "pytest_counts": counts,
           "lean_exit": lean.returncode, "lean_version": lr["version"], "lean_theorems": len(lr["theorems"]),
           "lean_axioms": lr["axioms"], "lean_warnings": lr["warnings"], "lean_sorry": lr["sorry"],
           "lean_mutations_rejected": sum(1 for m in lr["mutations"] if m["compiler_exit"] != 0),
           "lean_results_reproduced_byte_identical": lean_identical,
           "clone_clean_after": status == "",
           "mirror_identical_to_commit": tree_equal(MIRROR, folder)}
    with open(os.path.join(HERE, "results", "track17d_rerun.json"), "w") as fh:
        json.dump(out, fh, indent=1, allow_nan=False)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main(sys.argv[1])
