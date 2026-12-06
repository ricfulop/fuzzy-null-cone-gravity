"""Recover and verify artifacts carried by a tracked run's immutable stdout."""
import argparse
import base64
from hashlib import sha256
import json
from pathlib import Path
import re
import sys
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
    if not rows or any(row.get("exp_run_id") != run_id for row in rows) or pieces.keys() != checksums.keys():
        raise ValueError("incomplete or misidentified tracked output")
    if len(rows) > 1:
        if len({row.get("start") for row in rows}) != 1 or any(row["stage"] != "chain" for row in rows):
            raise ValueError("multiple ledger rows must describe one start")
        chunks = [row["chunk"] for row in rows]
        if chunks != list(range(chunks[0], chunks[-1] + 1)):
            raise ValueError("tracked chunk rows out of order")
    attributed = set()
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
    for row in rows:
        if row["stage"] == "chain":
            name = f'{row["start"]}_{row["chunk"]}.npz'
            digest = row.get("sha256")
            covered = {name: digest} if digest else {}
        else:
            covered = dict(checksums)
        if any(checksums.get(name) != digest for name, digest in covered.items()):
            raise ValueError("archive identity differs from ledger")
        attributed.update(covered)
        row["artifact_sha256"] = covered
    if attributed != set(checksums):
        raise ValueError("tracked artifact lacks a ledger row")
    return rows, payloads


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("log", type=Path)
    parser.add_argument("run_id")
    options = parser.parse_args()
    raw = sys.stdin.read() if str(options.log) == "-" else options.log.read_text()
    rows, artifacts = read(raw, options.run_id)
    ledger = OUT / "cpu_ledger.jsonl"
    if any(json.loads(line).get("exp_run_id") == options.run_id for line in ledger.read_text().splitlines()):
        raise ValueError("run identity already ingested")
    for name, raw in artifacts.items():
        target = OUT / name
        if target.exists():
            raise ValueError("refusing to overwrite an existing checkpoint")
        target.write_bytes(raw)
    with ledger.open("a") as stream:
        for row in rows:
            stream.write(json.dumps(row, sort_keys=True, allow_nan=False) + "\n")
            print(row)


if __name__ == "__main__":
    main()
