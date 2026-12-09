"""Verify the frozen decision, archived Spark bytes and local replay."""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import subprocess
import sys

from harvest import EXPERIMENT, FILES, RUN, SNAPSHOT, decode_transport
from lean_check import check as check_lean
from verdict import DESIGN, evaluate

HERE = Path(__file__).resolve().parent
LANE = "exploratory/wave48_unified_eikonal_horizon_bridge"
MIRROR = "artifacts/wave48-unified-eikonal-horizon-bridge-2026-12-08"
FREEZE = "abbf8836cbcaefa057c4a89cf1b046e0e253e238"
MAIN_READY_SOURCE = "535bad445ce509a350e0f2957a6f519396327341"
TASK0 = ("design_gate.json", "verdict.py", "tests/test_gate.py")


def digest(data):
    return sha256(data).hexdigest()


def read(name):
    return json.loads((HERE/name).read_bytes(), parse_constant=lambda x: _invalid_json(x))


def _invalid_json(name):
    raise ValueError("invalid JSON constant "+name)


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def verify(repo, log):
    manifest = read("integrity.json")
    for rel, want in manifest["files"].items():
        path = HERE/rel
        got = digest(path.read_bytes())
        require(got == want, f"bundle file hash mismatch: {rel}")
    for rel, want in manifest["pinned_inputs"].items():
        require(digest((repo/rel).read_bytes()) == want, f"input hash mismatch: {rel}")
    for filename, want in manifest["task0_blobs"].items():
        require(digest((HERE/filename).read_bytes()) == want, f"Task-0 bytes differ: {filename}")
    for p in HERE.rglob("*"):
        if p.suffix in (".py",".md",".json",".lean",".svg"):
            payload = p.read_bytes().lower()
            require(bytes([111,114,120]) not in payload and b"/"+b"users/" not in payload,
                    f"hygiene violation: {p.name}")
    if HERE == repo/LANE and (repo/MIRROR).is_dir():
        subprocess.run(["diff","-rq",str(HERE),str(repo/MIRROR)], check=True)
    git = ["git","-C",str(repo)]
    if subprocess.run([*git,"cat-file","-e",f"{FREEZE}^{{commit}}"], capture_output=True).returncode == 0:
        require(subprocess.check_output([*git,"rev-parse",f"{FREEZE}^"],text=True).strip()
                == DESIGN["baseline"], "freeze parent differs")
        for filename in TASK0:
            require(subprocess.check_output([*git,"show",f"{FREEZE}:{LANE}/{filename}"])
                    == (HERE/filename).read_bytes(), f"freeze Git bytes differ: {filename}")
        # Check the lane's immutable research tip rather than the caller's HEAD.
        if subprocess.run([*git,"cat-file","-e",f"{MAIN_READY_SOURCE}^{{commit}}"],
                          capture_output=True).returncode == 0:
            for q in DESIGN["quarantined"]:
                known = subprocess.run([*git,"cat-file","-e",f"{q}^{{commit}}"],
                                       capture_output=True).returncode == 0
                require(not known or subprocess.run([*git,"merge-base","--is-ancestor",q,MAIN_READY_SOURCE],
                                                    capture_output=True).returncode == 1,
                        f"quarantine ancestry check failed: {q}")
    ledger = read("results/spark_ledger.json")
    require((ledger["runId"],ledger["expId"],ledger["commit"]) == (RUN,EXPERIMENT,SNAPSHOT)
            and ledger["arch"] == "aarch64" and ledger["host"].split(".")[0] == "spark-0808"
            and 0 < ledger["peak_rss_mb"] < 4000 and ledger["wall_s"] > 0 and ledger["paid_usd"] == 0
            and set(ledger["sha256"]) == FILES and set(ledger["chunk_counts"]) == FILES
            and re.fullmatch(r"[0-9a-f]{64}",ledger["raw_log_sha256"]),
            "invalid Spark ledger")
    payloads = {name:(HERE/"results"/name).read_bytes() for name in FILES}
    require({name:digest(data) for name,data in payloads.items()} == ledger["sha256"], "Spark payload hash mismatch")
    if log:
        recovered, metadata = decode_transport(log.read_bytes())
        require(recovered == payloads and metadata == ledger, "raw Spark log disagrees with the archive")
    verdict = evaluate(*(read("results/"+name+".json") for name in ("eikonal","horizon","eft")))
    require(read("results/verdict.json") == verdict, "frozen verdict differs")
    require(check_lean() == read("results/lean.json"), "Lean mutation record differs")
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
               VECLIB_MAXIMUM_THREADS="1")
    replay = json.loads(subprocess.check_output(
        [sys.executable,"-B","-W","error",str(repo/LANE/"replay_local.py")], env=env))
    archive = read("results/local_replay.json")
    import numpy as np
    np.testing.assert_allclose([r["minimum"] for r in replay["resolution"]],
                               [r["minimum"] for r in archive["resolution"]], rtol=1e-7, atol=5e-8)
    np.testing.assert_allclose([r["one_sided_slope_gap"] for r in replay["resolution"]],
                               [r["one_sided_slope_gap"] for r in archive["resolution"]], rtol=5e-6, atol=5e-8)
    return verdict


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true", required=True)
    parser.add_argument("--log", type=Path)
    parser.add_argument("--repo", type=Path, default=Path(os.environ.get("W48_REPOSITORY_ROOT", str(HERE.parents[1]))))
    args = parser.parse_args()
    verdict = verify(args.repo.resolve(), args.log)
    print(verdict["verdict"], "| archived Spark payloads, local numerical anchors, Lean, and custody verified")


if __name__ == "__main__":
    main()
