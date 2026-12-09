"""Rebuild the W49-XCOSMO Spark result files from the run log, byte for byte.

Provenance: adapted from exploratory/wave48_audit_x_desert_complete/harvest_spark.py
(merged on main in 3b5960d9); only this docstring differs.

The Spark sweep (spark_sweep.py) streams every result file on stdout as
    DATA <file> <idx> <total> <base64(zlib(bytes))>
    HASH <file> <sha256 of the uncompressed bytes>
and ends with one LEDGER <json> line and SUMMARY complete.  This script reads a
saved copy of that log, reassembles each file, checks its sha256 against the HASH
line, writes it under results/spark/ and writes results/spark_ledger.json.

Usage:
    python3 -B harvest_spark.py LOG --exp-id ID --run-id ID --commit SHA --snapshot-bytes N
The raw log itself is never committed.
"""
from __future__ import annotations

import argparse
import base64
import hashlib
import json
import re
import sys
import zlib
from pathlib import Path

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
OUT = HERE / "results" / "spark"
LEDGER = HERE / "results" / "spark_ledger.json"
LINE = re.compile(r"(DATA|HASH|LEDGER|SUMMARY|ADMISSION|RUNTIME)\s(.*)$")


def parse(text: str) -> dict:
    data: dict = {}
    hashes: dict = {}
    ledger = None
    summary = None
    runtime = None
    for raw in text.splitlines():
        m = LINE.search(raw)
        if not m:
            continue
        kind, rest = m.group(1), m.group(2)
        if kind == "DATA":
            name, idx, total, chunk = rest.split(" ", 3)
            data.setdefault(name, {"total": int(total), "parts": {}})["parts"][int(idx)] = chunk.strip()
        elif kind == "HASH":
            name, digest = rest.split()
            hashes[name] = digest
        elif kind == "LEDGER":
            ledger = json.loads(rest)
        elif kind == "SUMMARY":
            summary = rest.strip()
        elif kind == "RUNTIME":
            runtime = rest.strip()
    return {"data": data, "hashes": hashes, "ledger": ledger, "summary": summary, "runtime": runtime}


def rebuild(parsed: dict) -> dict[str, bytes]:
    files: dict[str, bytes] = {}
    for name, rec in sorted(parsed["data"].items()):
        total = rec["total"]
        parts = rec["parts"]
        if sorted(parts) != list(range(total)):
            raise ValueError(f"{name}: chunks {sorted(parts)} do not cover 0..{total - 1}")
        payload = zlib.decompress(base64.b64decode("".join(parts[i] for i in range(total))))
        digest = hashlib.sha256(payload).hexdigest()
        if parsed["hashes"].get(name) != digest:
            raise ValueError(f"{name}: sha256 {digest} differs from the HASH line {parsed['hashes'].get(name)}")
        led = (parsed["ledger"] or {}).get("files", {}).get(name, {})
        if led.get("sha256") != digest:
            raise ValueError(f"{name}: sha256 differs from the LEDGER entry")
        json.loads(payload)  # strict JSON
        files[name] = payload
    missing = set((parsed["ledger"] or {}).get("files", {})) - set(files)
    if missing:
        raise ValueError(f"files in the ledger but not in the log: {sorted(missing)}")
    return files


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("log")
    ap.add_argument("--exp-id", required=True)
    ap.add_argument("--run-id", required=True)
    ap.add_argument("--commit", required=True)
    ap.add_argument("--snapshot-bytes", type=int, required=True)
    a = ap.parse_args()
    parsed = parse(Path(a.log).read_text(encoding="utf-8", errors="replace"))
    if parsed["summary"] != "complete" or parsed["ledger"] is None:
        raise SystemExit(f"run did not complete: SUMMARY={parsed['summary']!r}")
    files = rebuild(parsed)
    OUT.mkdir(parents=True, exist_ok=True)
    for name, payload in files.items():
        (OUT / name).write_bytes(payload)
    led = parsed["ledger"]
    adm = led.get("admission", {})
    record = {
        "host": led.get("host"),
        "host_ip": "100.76.107.42",
        "arch": led.get("arch"),
        "expId": a.exp_id,
        "runId": a.run_id,
        "run_id_seen_by_job": led.get("run_id"),
        "experiment_commit": a.commit,
        "snapshot_gzip_bytes": a.snapshot_bytes,
        "wall_s": led.get("wall_s"),
        "peak_rss_mb": led.get("peak_rss_mb"),
        "peak_rss_detail": led.get("peak_rss"),
        "paid_usd": led.get("paid_usd"),
        "workers": led.get("workers"),
        "task_errors": led.get("task_errors"),
        "gpu_used": adm.get("gpu_used"),
        "runtime": parsed["runtime"],
        "admission": {k: adm.get(k) for k in ("node", "machine", "system", "python", "numpy", "scipy", "torch",
                                              "cuda", "nvidia_smi", "cpu_count", "mem_total_mb",
                                              "mem_available_mb", "loadavg", "thread_caps", "admitted")},
        "summary": parsed["summary"],
        "files": {n: {"sha256": hashlib.sha256(p).hexdigest(), "bytes": len(p)} for n, p in files.items()},
    }
    LEDGER.write_text(json.dumps(record, sort_keys=True, indent=1, allow_nan=False) + "\n", encoding="utf-8")
    print(f"rebuilt {len(files)} files; ledger written; host={record['host']} arch={record['arch']} "
          f"wall_s={record['wall_s']} peak_rss_mb={record['peak_rss_mb']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
