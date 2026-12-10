"""Build results/spark_ledger.json from the tracked Spark run's log.

The log is harvested with spark/harvest.py (every payload's SHA-256 and byte count is
checked against the run's own SUMMARY line, and each payload is stored in results/ as the
hex text of the run's own zlib stream, <name>.zlib.hex).  The ledger records the run identity, the slim snapshot, the payload digests
and the telemetry the frozen gate's spark criteria read.  Timings are never recorded.
"""
import argparse
import hashlib
import importlib.util
import json
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results"
GATE = json.loads((HERE / "design_gate.json").read_text())
LEDGER = HERE / GATE["sources"]["spark"]


def _harvest_module():
    spec = importlib.util.spec_from_file_location("lane_spark_harvest", HERE / "spark" / "harvest.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def snapshot_files_sha256(repo: Path, commit: str) -> dict:
    """sha256 of every exploratory/ file in the slim snapshot the run executed (git blobs, no checkout)."""
    names = subprocess.run(["git", "-C", str(repo), "ls-tree", "-r", "--name-only", commit, "--", "exploratory"],
                           capture_output=True, text=True, check=True).stdout.split()
    out = {}
    for name in names:
        blob = subprocess.run(["git", "-C", str(repo), "show", f"{commit}:{name}"],
                              capture_output=True, check=True).stdout
        out[name] = hashlib.sha256(blob).hexdigest()
    return out


def snapshot_gzip_bytes(repo: Path, commit: str) -> int:
    archive = subprocess.run(["git", "-C", str(repo), "archive", "--format=tar.gz", commit],
                             capture_output=True, check=True).stdout
    return len(archive)


def build(log: Path, run_id: str, experiment_id: str, experiment_slug: str, snapshot: str,
          gzip_bytes: int, snapshot_files: dict) -> dict:
    spark = GATE["spark"]
    telemetry = _harvest_module().harvest(log, RESULTS)
    files = telemetry.pop("files")
    caps = telemetry.get("thread_caps", {})
    caps_ok = all(caps.get(k) == v for k, v in spark["thread_caps"].items())
    measurements = {
        "I_spark_host": spark["host"],
        "I_spark_workers": int(telemetry["workers"]),
        "I_spark_peak_rss_KiB": int(telemetry["peak_sampled_tree_RSS_KiB"]),
        "I_spark_mem_available_KiB": int(telemetry["MemAvailable_KiB_at_start"]),
        "I_spark_paid_usd": 0,
        "I_spark_snapshot_gzip_bytes": int(gzip_bytes),
        "I_spark_payload_sha_verified": True,
        "I_spark_thread_caps_ok": bool(caps_ok),
        "I_spark_exit_code": int(telemetry["exit_code"]),
    }
    payloads = {}
    for name, meta in sorted(files.items()):
        rel = f"results/{meta['stored']}"
        disk = hashlib.sha256((HERE / rel).read_bytes()).hexdigest()
        if disk != meta["file_sha256"]:
            raise SystemExit(f"payload file {rel} does not match the harvest")
        payloads[rel] = meta
    return {
        "schema": 1,
        "baseline": GATE["baseline"],
        "measurements": measurements,
        "run": {
            "backend": "ssh",
            "host": spark["host"],
            "experiment_id": experiment_id,
            "experiment_slug": experiment_slug,
            "run_id": run_id,
            "snapshot_commit": snapshot,
            "snapshot_branch": spark["snapshot_branch"],
            "snapshot_base": spark["snapshot_base"],
            "snapshot_files_sha256": snapshot_files,
            "run_command": "bash exploratory/wave51_audit_x_unified_desert_cosmo_r4/spark/run.sh",
            "paid_usd": 0,
        },
        "payloads": payloads,
        "telemetry": telemetry,
    }


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("log", type=Path, help="the tracked run's saved log")
    ap.add_argument("--run-id", required=True)
    ap.add_argument("--experiment-id", required=True)
    ap.add_argument("--experiment-slug", required=True)
    ap.add_argument("--snapshot", required=True, help="full SHA of the slim snapshot commit")
    ap.add_argument("--gzip-bytes", type=int, help="override: snapshot git-archive tar.gz size")
    args = ap.parse_args(argv)
    gz = args.gzip_bytes
    if gz is None:
        gz = snapshot_gzip_bytes(HERE.parents[1], args.snapshot)
    files = snapshot_files_sha256(HERE.parents[1], args.snapshot)
    ledger = build(args.log, args.run_id, args.experiment_id, args.experiment_slug, args.snapshot, gz, files)
    LEDGER.write_text(json.dumps(ledger, indent=2, sort_keys=True, allow_nan=False) + "\n")
    print(json.dumps(ledger["measurements"], indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
