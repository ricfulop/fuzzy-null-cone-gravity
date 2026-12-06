"""Reproduce every Track 24A output and compare with the committed files.

    python3 reproduce.py               # verify public data by sha256 (download to W24A_CACHE if absent), rerun all
    python3 reproduce.py --no-download # rerun only what needs no public data (heterotic, IIA, scores, figures, Lean)

Steps run one at a time with 2 threads, in this folder.  Each output is compared with its committed version
(JSON numerically with relative tolerance 1e-9, ignoring 'cpu_seconds'; other files byte for byte).  When an
output agrees, the committed bytes are restored, so a clean run leaves `git status` unchanged.  Exit code 1 on
any disagreement.  Downloaded files are only read as data (data_sources.py); nothing downloaded is executed.
"""
from __future__ import annotations

import json
import math
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ENV = {**os.environ, "OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "2",
       "TORCH_NUM_THREADS": "4", "ELAN_OFFLINE": "1", "PYTHONDONTWRITEBYTECODE": "1"}

DATA_STEPS = [
    (["run_k1.py", "7-51-13590", "8"], ["results/k1_7-51-13590.json"]),
    (["run_k1.py", "5-113-4627-main", "4"], ["results/k1_5-113-4627-main.json"]),
    (["run_k1.py", "volcheck"], ["results/k1_volume_check.json"]),
    (["run_k1.py", "chirality"], ["results/k1_chirality_tension.json"]),
    (["kklt_k2.py"], ["results/k2_aule.json"]),
]
LOCAL_STEPS = [
    (["heterotic_potential.py"], ["results/heterotic.json"]),
    (["iia_ng.py"], ["results/iia_ng.json"]),
    (["scores.py"], ["scores.tsv", "results/summary.json"]),
    (["figures.py"], [f"figures/{s}.{e}" for s in ("fig1_heterotic_control", "fig2_gravitino_window", "fig3_scores")
                      for e in ("png", "pdf")]),
    (["verify_lean.py"], ["results/lean_check.json"]),
    (["handoff.py"], ["wave24_handoff.json"]),
]


def close(a, b, path="") -> list:
    if isinstance(a, dict) and isinstance(b, dict):
        out = []
        for k in sorted(set(a) | set(b)):
            if k == "cpu_seconds":
                continue
            if k not in a or k not in b:
                out.append(f"{path}/{k}: missing")
            else:
                out += close(a[k], b[k], f"{path}/{k}")
        return out
    if isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            return [f"{path}: length {len(a)} != {len(b)}"]
        return [d for i, (x, y) in enumerate(zip(a, b)) for d in close(x, y, f"{path}[{i}]")]
    if isinstance(a, float) or isinstance(b, float):
        if isinstance(a, (int, float)) and isinstance(b, (int, float)) and math.isclose(a, b, rel_tol=1e-9,
                                                                                        abs_tol=1e-300):
            return []
        return [f"{path}: {a!r} != {b!r}"]
    return [] if a == b else [f"{path}: {a!r} != {b!r}"]


def run_step(cmd, outputs) -> list:
    before = {o: (HERE / o).read_bytes() if (HERE / o).exists() else None for o in outputs}
    p = subprocess.run([sys.executable, "-W", "error", *cmd], cwd=HERE, env=ENV, capture_output=True, text=True)
    if p.returncode != 0:
        return [f"{' '.join(cmd)}: exit {p.returncode}: {p.stderr.strip()[-400:]}"]
    problems = []
    for o, old in before.items():
        new = (HERE / o).read_bytes()
        if old is None:
            problems.append(f"{o}: no committed version")
            continue
        if o.endswith(".json"):
            diffs = close(json.loads(old), json.loads(new))
        else:
            diffs = [] if old == new else ["bytes differ"]
        if diffs:
            problems.append(f"{o}: {diffs[:5]}")
        else:
            (HERE / o).write_bytes(old)
    return problems


def main(argv) -> int:
    steps = list(LOCAL_STEPS)
    if "--no-download" not in argv:
        sys.dont_write_bytecode = True
        sys.path.insert(0, str(HERE))
        import data_sources as ds

        for key in ds.SOURCES:
            ds.fetch(key)
            print("verified", key)
        steps = DATA_STEPS + steps
    bad = 0
    for cmd, outs in steps:
        probs = run_step(cmd, outs)
        print("OK  " if not probs else "DIFF", " ".join(cmd), *probs)
        bad += bool(probs)
    print("reproduced" if not bad else f"{bad} step(s) differ")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
