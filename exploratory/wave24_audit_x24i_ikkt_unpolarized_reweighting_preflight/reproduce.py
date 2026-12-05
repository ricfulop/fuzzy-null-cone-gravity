"""Reproduce the X24I audit from committed inputs.

  python3 -B reproduce.py --check     recompute analysis from committed chains and 24I's commit
                                      (git archive) and compare with results/analysis.json
  python3 -B reproduce.py --hashes    verify chain sha256 values in results/chain_sha256.json
  python3 -B reproduce.py --chains    print the manifest commands that regenerate the chains
                                      (local CPU only, one process, 1 thread; ~3.0 core-hours)

The check writes nothing except a ledger line; analysis numbers must agree to 1e-12 relative
(identical code and data give bit-identical results on the same platform).
"""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
VOLATILE = {"cpu_seconds", "load1", "load_wait_s"}


def walk(a, b, path, bad):
    if isinstance(b, dict):
        if set(a) - VOLATILE != set(b) - VOLATILE:
            bad.append([path, "keys"])
        for k in b:
            if k in VOLATILE or k not in a:
                continue
            walk(a[k], b[k], f"{path}/{k}", bad)
    elif isinstance(b, list):
        if len(a) != len(b):
            bad.append([path, "len"])
        for i, (x, y) in enumerate(zip(a, b)):
            walk(x, y, f"{path}[{i}]", bad)
    elif isinstance(b, float) and isinstance(a, (int, float)):
        if abs(a - b) > 1e-12 * max(abs(a), abs(b), 1e-300) and abs(a - b) > 1e-15:
            bad.append([path, a, b])
    elif a != b:
        bad.append([path, a, b])


def check():
    import time
    import analysis
    import x24i
    t0, w0 = time.process_time(), time.time()
    load, _ = x24i.wait_for_load()
    stored = json.loads((HERE / "results" / "analysis.json").read_text())
    fresh = json.loads(json.dumps(analysis.recompute(), default=analysis._js))
    bad = []
    walk(fresh, stored, "", bad)
    print(json.dumps({"mismatches": bad[:20], "n_mismatch": len(bad)}))
    with (HERE / "results" / "cpu_ledger.jsonl").open("a") as fh:
        fh.write(json.dumps({"stage": "analysis", "job": "reproduce_check", "cpu_s": time.process_time() - t0,
                             "wall_s": time.time() - w0, "load1": load, "unix_time": time.time()},
                            allow_nan=False, sort_keys=True) + "\n")
    return 0 if not bad else 1


def hashes():
    table = json.loads((HERE / "results" / "chain_sha256.json").read_text())
    bad = [k for k, v in table.items() if hashlib.sha256((HERE / k).read_bytes()).hexdigest() != v]
    print(json.dumps({"files": len(table), "bad": bad}))
    return 0 if not bad else 1


def chains():
    print("./run_manifest.sh su3_hmc_plus su3_hmc_minus   # SU(3) HMC starts, amended targets (A1-A3)")
    print("./run_queue.sh                                  # SU(4) starts interleaved chunk by chunk, then su3_gibbs (D14)")
    print("python3 -B reencode_npz.py                      # lossless re-encoding of archives that trip the token scan (D19)")
    return 0


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "--check"
    sys.exit({"--check": check, "--hashes": hashes, "--chains": chains}[mode]())
