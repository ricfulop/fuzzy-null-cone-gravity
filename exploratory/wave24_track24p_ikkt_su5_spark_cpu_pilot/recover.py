"""Recover and verify artifacts carried by a tracked run's immutable stdout."""
import argparse
import base64
from hashlib import sha256
import json
from pathlib import Path
import re
import zlib

from storage import OUT


def read(log, run_id):
    pieces = {}
    checksums = {}
    rows = []
    for line in log.splitlines():
        if match := re.search(r"(?:^|\s)DATA ([a-z0-9_\-.]+) (\d+) (\d+) ([\w+/=]+)$", line):
            name, index, total, data = match.groups()
            pieces.setdefault(name, []).append((int(index), int(total), data))
        elif match := re.search(r"(?:^|\s)HASH ([a-z0-9_\-.]+) ([0-9a-f]{64})$", line):
            name, digest = match.groups()
            if name in checksums:
                raise ValueError("duplicate tracked digest")
            checksums[name] = digest
        elif "LEDGER {" in line:
            rows.append(json.loads(line.split("LEDGER ", 1)[1]))
    if len(rows) != 1 or rows[0].get("exp_run_id") != run_id or pieces.keys() != checksums.keys():
        raise ValueError("incomplete or misidentified tracked output")
    payloads = {}
    for name, chunks in pieces.items():
        ordered = sorted(chunks)
        if name != "kernel.json" and not re.fullmatch(r"(spread|near-commuting)_[0-2]\.npz", name):
            raise ValueError("unexpected artifact name")
        if [c[:2] for c in ordered] != [(i, len(chunks)) for i in range(1, len(chunks)+1)]:
            raise ValueError("missing or duplicate tracked artifact segment")
        raw = zlib.decompress(base64.b64decode("".join(c[2] for c in ordered), validate=True))
        if sha256(raw).hexdigest() != checksums[name]:
            raise ValueError("tracked artifact hash mismatch")
        payloads[name] = raw
    row = rows[0] | {"artifact_sha256": checksums}
    if row["stage"] == "chain" and payloads:
        expected = f'{row["start"]}_{row["chunk"]}.npz'
        if checksums != {expected: row["sha256"]}:
            raise ValueError("archive identity differs from ledger")
    return row, payloads


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("log", type=Path)
    parser.add_argument("run_id")
    options = parser.parse_args()
    row, artifacts = read(options.log.read_text(), options.run_id)
    ledger = OUT / "cpu_ledger.jsonl"
    if any(json.loads(line).get("exp_run_id") == options.run_id for line in ledger.read_text().splitlines()):
        raise ValueError("run identity already ingested")
    for name, raw in artifacts.items():
        target = OUT / name
        if target.exists():
            raise ValueError("refusing to overwrite an existing checkpoint")
        target.write_bytes(raw)
    with ledger.open("a") as stream:
        stream.write(json.dumps(row, sort_keys=True, allow_nan=False) + "\n")
    print(row)


if __name__ == "__main__":
    main()
