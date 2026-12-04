"""X17D Probe 6: mutate single entries of Track 17D's JSON ledgers inside a throw-away CLEAN CLONE
(sparse checkout of 7b7c4ac on 17D's branch name), rerun 17D's own pytest, record which tests fail,
then restore the file with git checkout.  Nothing here is written into 17D's branch or mirror.

Usage: python3 json_mutation_17d.py <clean_clone_root>
Writes results/json_mutations_17d.json.
"""
from __future__ import annotations

import json
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))

def load_json(path):
    with open(path) as fh:
        return json.load(fh)

FOLDER = "exploratory/wave17_track17d_ikkt_polarized_localization"


def set_path(node, path, fn):
    for key in path[:-1]:
        node = node[key]
    node[path[-1]] = fn(node[path[-1]])


MUTATIONS = [
    ("J1_handoff_total_Z_last_digit", "handoff.json", ["totals", 0, "methods", "gauss", "Z_SU"],
     lambda v: v * (1 + 1e-12)),
    ("J2_residue_N4_trivial_sector", "residue_results.json", ["4", "sectors", 0, "Z_over_base"],
     lambda v: "21559315154/280985600000"),
    ("J3_anchor_T2_root", "anchor_results.json", ["T2", "omega_direct"], lambda v: v + 1e-9),
    # sectors[15] is the N = 4, (1,1,2), Omega = 4.2 row of 17D's ledger
    ("J4_real_sector_adaptive_Z_N4_112_om4p2", "real_benchmarks.json", ["sectors", 15, "methods", "adaptive", "Z"],
     lambda v: v * (1 + 1e-7)),
    ("J5_lean_axiom_list", "lean_results.json", ["axioms"], lambda v: ["sorryAx"]),
]


def main(root):
    folder = os.path.join(root, FOLDER)
    env = dict(os.environ, OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2",
               TORCH_NUM_THREADS="4", ELAN_OFFLINE="1", PYTHONDONTWRITEBYTECODE="1")
    rows = []
    for name, fname, path, fn in MUTATIONS:
        target = os.path.join(folder, fname)
        data = load_json(target)
        before = data
        for key in path:
            before = before[key]
        set_path(data, path, fn)
        with open(target, "w") as fh:
            json.dump(data, fh, indent=1, allow_nan=False)
        proc = subprocess.run([sys.executable, "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-q", "-rf"],
                              cwd=folder, capture_output=True, text=True, env=env)
        subprocess.run(["git", "checkout", "--", fname], cwd=folder, check=True)
        failed = sorted(set(re.findall(r"^FAILED \S+::(\w+)", proc.stdout, flags=re.M)))
        summary = proc.stdout.strip().splitlines()[-1] if proc.stdout.strip() else ""
        rows.append({"mutation": name, "file": fname, "path": [str(p) for p in path], "original": repr(before),
                     "pytest_exit": proc.returncode, "failed_tests": failed, "summary": summary,
                     "caught": proc.returncode != 0 and bool(failed)})
        print(name, proc.returncode, failed, summary, flush=True)
    clean = subprocess.run(["git", "status", "--porcelain"], cwd=folder, capture_output=True, text=True).stdout
    out = {"clone_restored_clean": clean.strip() == "", "mutations": rows}
    with open(os.path.join(HERE, "results", "json_mutations_17d.json"), "w") as fh:
        json.dump(out, fh, indent=1, allow_nan=False)


if __name__ == "__main__":
    main(sys.argv[1])
