"""Recover and verify each complete compressed stdout payload."""
import argparse
import base64
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import zlib


def harvest(log):
    chunks = defaultdict(dict)
    totals = {}
    hashes = {}
    ledger = None
    completed = 0
    for line in Path(log).read_text().splitlines():
        if line.startswith("DATA "):
            _, name, index, count, value = line.split()
            index, count = int(index), int(count)
            if index in chunks[name] or totals.setdefault(name, count) != count:
                raise ValueError("duplicate or contradictory transport index")
            chunks[name][index] = value
        elif line.startswith("HASH "):
            _, name, value = line.split()
            if name in hashes:
                raise ValueError("duplicate hash")
            hashes[name] = value
        elif line.startswith("LEDGER "):
            if ledger is not None:
                raise ValueError("duplicate ledger")
            ledger = json.loads(line.removeprefix("LEDGER "))
        elif line == "SUMMARY complete":
            completed += 1
    if not ledger or completed != 1 or set(ledger["files"]) != set(hashes) or set(hashes) != set(chunks):
        raise ValueError("incomplete transport")
    payloads = {}
    for name, metadata in ledger["files"].items():
        if name != "spark_boxes.json" or len(chunks[name]) != metadata["chunks"]:
            raise ValueError("unexpected payload or chunk count")
        if sorted(chunks[name]) != list(range(totals[name])):
            raise ValueError("non-contiguous payload")
        packed = "".join(chunks[name][i] for i in range(totals[name]))
        raw = zlib.decompress(base64.b64decode(packed, validate=True))
        if hashlib.sha256(raw).hexdigest() != hashes[name] or hashes[name] != metadata["sha256"]:
            raise ValueError("SHA-256 mismatch")
        if len(raw) != metadata["bytes"]:
            raise ValueError("byte count mismatch")
        payloads[name] = raw
    return ledger, payloads


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("log")
    parser.add_argument("experiment")
    parser.add_argument("run")
    parser.add_argument("snapshot")
    parser.add_argument("archive_size", type=int)
    args = parser.parse_args()
    ledger, payloads = harvest(args.log)
    ledger.update(experiment_id=args.experiment, run_id=args.run, snapshot=args.snapshot,
                  gzip_archive_bytes=args.archive_size)
    results = Path(__file__).with_name("results")
    for name, raw in payloads.items():
        (results / name).write_bytes(raw)
    (results / "spark_ledger.json").write_text(json.dumps(ledger, indent=2, sort_keys=True) + "\n")
