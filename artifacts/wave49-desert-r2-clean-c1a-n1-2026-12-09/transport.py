"""Lossless stdout transport for compact Spark artifacts."""
from base64 import b64decode, b64encode
from hashlib import sha256
import json
from pathlib import Path
import re
import zlib

NAME = re.compile(r"[a-z][a-z0-9_]*\.json\Z")
VALID_HASH = re.compile(r"[0-9a-f]{64}\Z")


def json_bytes(value):
    return (json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n").encode()


def emit(name, value):
    raw = json_bytes(value)
    digest = sha256(raw).hexdigest()
    payload = b64encode(zlib.compress(raw, 9)).decode("ascii")
    chunks = [payload[i:i + 2000] for i in range(0, len(payload), 2000)]
    for idx, chunk in enumerate(chunks, 1):
        print(f"DATA {name} {idx} {len(chunks)} {chunk}", flush=True)
    print(f"HASH {name} {digest}", flush=True)
    return {"sha256": digest, "bytes": len(raw), "chunks": len(chunks)}


def decode(log):
    hashes, groups, totals = {}, {}, {}
    ledger = None
    finished = 0
    for line in log.splitlines():
        marker = re.search(r"(?<![A-Za-z_])(?:DATA |HASH |LEDGER |SUMMARY )", line)
        if marker is None:
            continue
        line = line[marker.start():].strip()
        if line.startswith("DATA "):
            _, name, index, total, chunk = line.split()
            index, total = int(index), int(total)
            if not NAME.fullmatch(name) or index < 1 or index > total:
                raise ValueError("Malformed DATA record")
            group = groups.setdefault(name, {})
            if index in group or totals.setdefault(name, total) != total:
                raise ValueError(f"Duplicate or inconsistent DATA for {name}")
            group[index] = chunk
        elif line.startswith("HASH "):
            _, name, digest = line.split()
            if name in hashes or not VALID_HASH.fullmatch(digest):
                raise ValueError(f"Duplicate or invalid HASH for {name}")
            hashes[name] = digest
        elif line.startswith("LEDGER "):
            if ledger is not None:
                raise ValueError("Duplicate LEDGER")
            ledger = json.loads(line.removeprefix("LEDGER "))
        elif line == "SUMMARY complete":
            finished += 1
    if (finished != 1 or ledger is None or not groups or
            groups.keys() != hashes.keys() or groups.keys() != ledger["files"].keys()):
        raise ValueError("Incomplete transport")
    files = {}
    for name, group in groups.items():
        total = totals[name]
        if group.keys() != set(range(1, total + 1)):
            raise ValueError(f"Incomplete chunks for {name}")
        compressed = b64decode("".join(group[i] for i in range(1, total + 1)), validate=True)
        frame = zlib.decompressobj()
        raw = frame.decompress(compressed)
        if not frame.eof or frame.unused_data or frame.unconsumed_tail:
            raise ValueError(f"Invalid compression frame for {name}")
        calculated = {"sha256": sha256(raw).hexdigest(), "bytes": len(raw), "chunks": total}
        if calculated["sha256"] != hashes[name] or calculated != ledger["files"][name]:
            raise ValueError(f"Ledger mismatch for {name}")
        json.loads(raw)
        files[name] = raw
    return files, ledger


def harvest(log, results_dir, run_id):
    files, ledger = decode(Path(log).read_text())
    if ledger["run_id"] != run_id:
        raise ValueError("Run identifier does not match the requested log")
    destination = Path(results_dir)
    destination.mkdir(exist_ok=True)
    for name, raw in files.items():
        (destination / name).write_bytes(raw)
    (destination / "spark_ledger.json").write_bytes(json_bytes(ledger))


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("log")
    parser.add_argument("run_id")
    args = parser.parse_args()
    harvest(args.log, Path(__file__).with_name("results"), args.run_id)
