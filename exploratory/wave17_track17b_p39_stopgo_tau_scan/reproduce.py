"""Reproduce every number of Track 17B from the committed sources and data.

    python reproduce.py            # all stages, then compare with the committed outputs
    python reproduce.py --no-scan  # skip the ~30 min tau_* scan, reuse results/tau_scan_raw.jsonl
    python reproduce.py --stages p39_frst,p39_stopgo

Each stage runs in a fresh `uv run --isolated --no-project` environment with pinned
packages and the brief's thread caps.  Before running, the committed outputs are
snapshotted; afterwards each regenerated JSON is compared with its snapshot, ignoring
only wall-clock fields ("seconds").  Exit status 0 iff every comparison matches.
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PINS = ["numpy==2.5.5", "scipy==1.18.1", "python-flint==0.9.0"]
ENV = dict(os.environ, OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2",
           TORCH_NUM_THREADS="4", ELAN_OFFLINE="1", PYTHONDONTWRITEBYTECODE="1")

STAGES = [
    ("p39_frst", ["p39_frst.py"], PINS, ["results/p39_frst.json"]),
    ("p39_stopgo", ["p39_stopgo.py"], PINS, ["results/p39_stopgo_raw.json", "p39_stopgo.json"]),
    ("tau_scan", ["tau_scan.py", "30", "18", "10", "6"], PINS, ["results/tau_scan_raw.jsonl"]),
    ("tau_certify", ["tau_certify.py"], PINS, ["results/tau_certificates.json", "results/hit_bases.json"]),
    ("make_lean", ["make_lean.py"], PINS, []),
    ("lean_check", ["lean_check.py"], [], ["results/lean_check.json"]),
    ("tau_summary", ["tau_summary.py"], PINS, ["tau_star_scan.json"]),
    ("figure", ["make_figure.py"], ["numpy==2.5.5", "matplotlib==3.11.2"], []),
]
TEXT_OUTPUTS = ["lean/Track17B.lean"]


def strip(obj):
    if isinstance(obj, dict):
        return {k: strip(v) for k, v in obj.items() if k != "seconds"}
    if isinstance(obj, list):
        return [strip(v) for v in obj]
    return obj


def read_json(path):
    with open(path) as fh:
        if path.endswith(".jsonl"):
            return [strip(json.loads(line)) for line in fh]
        return strip(json.load(fh))


def run_stage(name, args, pins):
    cmd = ["uv", "run", "--isolated", "--no-project"]
    for p in pins:
        cmd += ["--with", p]
    cmd += ["python"] + args
    print(f"== {name}: {' '.join(args)}", flush=True)
    if name == "tau_scan":
        raw = os.path.join(HERE, "results", "tau_scan_raw.jsonl")
        if os.path.exists(raw):
            os.remove(raw)  # the scan appends; start clean
    r = subprocess.run(cmd, cwd=HERE, env=ENV)
    if r.returncode != 0:
        sys.exit(f"stage {name} failed with exit {r.returncode}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--no-scan", action="store_true")
    ap.add_argument("--stages", default=None)
    a = ap.parse_args()
    chosen = [s for s in STAGES if (a.stages is None or s[0] in a.stages.split(","))
              and not (a.no_scan and s[0] == "tau_scan")]
    snap = {}
    for _, _, _, outs in chosen:
        for o in outs:
            p = os.path.join(HERE, o)
            if os.path.exists(p):
                snap[o] = read_json(p)
    text_snap = {t: open(os.path.join(HERE, t)).read() for t in TEXT_OUTPUTS if os.path.exists(os.path.join(HERE, t))}
    for name, args, pins, _ in chosen:
        run_stage(name, args, pins)
    bad = []
    for o, old in snap.items():
        new = read_json(os.path.join(HERE, o))
        ok = new == old
        print(f"compare {o}: {'MATCH' if ok else 'DIFFERS'}")
        if not ok:
            bad.append(o)
    if any(s[0] == "make_lean" for s in chosen):
        for t, old in text_snap.items():
            ok = open(os.path.join(HERE, t)).read() == old
            print(f"compare {t}: {'MATCH' if ok else 'DIFFERS'}")
            if not ok:
                bad.append(t)
    if bad:
        sys.exit(f"outputs differ from the committed versions: {bad}")
    print("all regenerated outputs match the committed versions")


if __name__ == "__main__":
    main()
