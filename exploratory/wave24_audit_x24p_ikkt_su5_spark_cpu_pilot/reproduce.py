"""Rebuild or check every X24P derived output from the files in this folder.

    python3 reproduce.py           # rerun procedural (if git is available), analysis, handoff, figures
    python3 reproduce.py --check   # recompute in memory and require exact agreement with the files

--check verifies: archived 24P inputs against the target blob hashes, the X24I/23H kernel inputs
against their provenance hashes, recovered Spark files against their manifests, the frozen
Task 0 files, analysis.json (recomputed and compared byte for byte), the verdict reduction,
and wave24_handoff.json (rebuilt and compared).  It needs neither git nor network access.
"""
from __future__ import annotations

import hashlib
import json
import subprocess
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

INPUT_SHA = {"inputs/ikkt_a.py": "8344571ad240e11b2c00af835c93ab9fa4a6704531c69d64570cde5a7d4bab3b",
             "inputs/ikkt_b.py": "4c704de99e88850acaedb6d1a9baa8883410ce8e7bf234ae33ed576f50d7ee9f"}


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def check():
    problems = []
    proc = json.loads((HERE / "results" / "procedural.json").read_text())
    for name, digest in proc["target_blobs"].items():
        local = HERE / "archive24p" / Path(name).name
        if local.exists() and sha(local) != digest:
            problems.append(f"archive mismatch {name}")
    for name, digest in INPUT_SHA.items():
        if sha(HERE / name) != digest:
            problems.append(f"input mismatch {name}")
    for d in sorted((HERE / "results").glob("spark_s*")):
        man = json.loads((d / "recovered.json").read_text())
        for name, meta in man["files"].items():
            if sha(d / name) != meta["sha256"]:
                problems.append(f"spark file mismatch {d.name}/{name}")
    frozen = json.loads((HERE / "results" / "frozen_sha256.json").read_text())
    for name in ("audit_design.json", "verdict.py"):
        if sha(HERE / name) != frozen[name]:
            problems.append(f"frozen file changed {name}")
    import analysis
    import handoff
    import verdict
    old = (HERE / "results" / "analysis.json").read_bytes()
    new = analysis.build_text()[0].encode()
    if new != old:
        problems.append("analysis.json differs from recomputation")
    a = json.loads(old)
    if verdict.reduce_all(a["grades"]) != a["verdict"]:
        problems.append("verdict does not follow from grades")
    if handoff.build() != json.loads((HERE / "wave24_handoff.json").read_text()):
        problems.append("wave24_handoff.json differs from rebuild")
    print(json.dumps({"check": "PASS" if not problems else "FAIL", "problems": problems,
                      "verdict": a["verdict"]}, indent=1))
    return 0 if not problems else 1


def rebuild():
    py = sys.executable
    try:
        subprocess.run(["git", "rev-parse", "--git-dir"], cwd=HERE, check=True, capture_output=True)
        subprocess.run([py, "-B", "procedural.py"], cwd=HERE, check=True)
    except (subprocess.CalledProcessError, FileNotFoundError):
        print("git unavailable: keeping results/procedural.json")
    for script in ("analysis.py", "handoff.py", "figures.py"):
        subprocess.run([py, "-B", script], cwd=HERE, check=True)
    return 0


if __name__ == "__main__":
    sys.exit(check() if "--check" in sys.argv else rebuild())
