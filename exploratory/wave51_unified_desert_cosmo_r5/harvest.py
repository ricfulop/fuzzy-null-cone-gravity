"""Recover and SHA-256 verify lossless compressed stdout payloads from a Spark run log (R5)."""
from __future__ import annotations

import argparse
import base64
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import zlib

ALLOWED_FILES = {"spark_boxes.json", "spark_controls.json"}


def harvest(log: str | Path) -> tuple[dict, dict[str, bytes]]:
    chunks: dict[str, dict[int, str]] = defaultdict(dict)
    totals: dict[str, int] = {}
    hashes: dict[str, str] = {}
    ledger = None
    completed = 0
    for line in Path(log).read_text().splitlines():
        if line.startswith("DATA "):
            _, name, index_s, count_s, value = line.split()
            index, count = int(index_s), int(count_s)
            if index in chunks[name] or totals.setdefault(name, count) != count:
                raise ValueError(f"duplicate or contradictory transport index for {name}")
            chunks[name][index] = value
        elif line.startswith("HASH "):
            _, name, value = line.split()
            if name in hashes:
                raise ValueError(f"duplicate hash for {name}")
            hashes[name] = value
        elif line.startswith("LEDGER "):
            if ledger is not None:
                raise ValueError("duplicate ledger")
            ledger = json.loads(line.removeprefix("LEDGER "))
        elif line == "SUMMARY complete":
            completed += 1
    if not ledger or completed != 1 or set(ledger["files"]) != set(hashes) or set(hashes) != set(chunks):
        raise ValueError("incomplete transport")
    if set(ledger["files"]) != ALLOWED_FILES:
        raise ValueError(f"unexpected payload set: {sorted(ledger['files'])}")
    payloads: dict[str, bytes] = {}
    for name, metadata in ledger["files"].items():
        if len(chunks[name]) != metadata["chunks"]:
            raise ValueError(f"chunk count mismatch for {name}")
        if sorted(chunks[name]) != list(range(totals[name])):
            raise ValueError(f"non-contiguous payload for {name}")
        packed = "".join(chunks[name][i] for i in range(totals[name]))
        raw = zlib.decompress(base64.b64decode(packed, validate=True))
        if hashlib.sha256(raw).hexdigest() != hashes[name] or hashes[name] != metadata["sha256"]:
            raise ValueError(f"SHA-256 mismatch for {name}")
        if len(raw) != metadata["bytes"]:
            raise ValueError(f"byte count mismatch for {name}")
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
    ledger.update(
        experiment_id=args.experiment,
        run_id=args.run,
        snapshot=args.snapshot,
        gzip_archive_bytes=args.archive_size,
    )
    results = Path(__file__).with_name("results")
    results.mkdir(parents=True, exist_ok=True)
    for name, raw in payloads.items():
        (results / name).write_bytes(raw)
    (results / "spark_ledger.json").write_text(json.dumps(ledger, indent=2, sort_keys=True) + "\n")
    print("HARVEST_OK", json.dumps({k: len(v) for k, v in payloads.items()}))
