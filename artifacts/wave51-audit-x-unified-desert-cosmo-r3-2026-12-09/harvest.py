"""Verify Spark's chunked, lossless transport against the run ledger."""
import argparse
import base64
import hashlib
import json
from pathlib import Path
import zlib


def harvest(log, target, *, experiment_id=None, snapshot_bytes=None):
    packets = {}
    size = None
    ledgers = []
    for line in log.read_text().splitlines():
        if line.startswith("DATA angular_sweep.json "):
            _, _, index, count, chunk = line.split()
            index, count = int(index), int(count)
            if index in packets or (size is not None and size != count):
                raise ValueError("duplicate packet or inconsistent transport count")
            packets[index] = chunk
            size = count
        elif line.startswith("LEDGER "):
            ledgers.append(json.loads(line.removeprefix("LEDGER ")))
    if size is None or set(packets) != set(range(size)) or len(ledgers) != 1:
        raise ValueError("missing or extra packet or ledger")
    data = zlib.decompress(base64.b64decode("".join(packets[i] for i in range(size)), validate=True))
    ledger = ledgers[0]
    expected = {"bytes": len(data), "sha256": hashlib.sha256(data).hexdigest(), "chunks": size}
    if ledger["files"] != {"angular_sweep.json": expected}:
        raise ValueError("Spark transport hash/length/count mismatch")
    if (ledger["host"] != "spark-0808" or ledger["MemAvailable_KiB"] < 4*1024**2
            or ledger["peak_sampled_tree_RSS_KiB"] >= ledger["rss_limit_KiB"]
            or ledger["thread_caps"] != {"OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2"}
            or ledger["workers"] > 3 or ledger["metered_usd"] != 0):
        raise ValueError("Spark guardrail mismatch")
    if experiment_id is not None:
        ledger["experiment_slug"] = ledger["expId"]
        ledger["expId"] = experiment_id
    if snapshot_bytes is not None:
        if not 0 < snapshot_bytes < 2_500_000:
            raise ValueError("Spark snapshot size")
        ledger["gzip_snapshot_bytes"] = snapshot_bytes
    target.mkdir(exist_ok=True)
    (target/"angular_sweep.json").write_bytes(data)
    (target/"spark_ledger.json").write_text(json.dumps(ledger, sort_keys=True, indent=2)+"\n")
    return ledger


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("log", type=Path)
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parent/"results")
    parser.add_argument("--experiment-id")
    parser.add_argument("--snapshot-bytes", type=int)
    args = parser.parse_args()
    print(json.dumps(harvest(args.log, args.output, experiment_id=args.experiment_id, snapshot_bytes=args.snapshot_bytes), sort_keys=True))
