"""Decode and verify chunked base64/gzip stdout packets and completion ledgers from Spark runs."""
import argparse
import base64
import gzip
from hashlib import sha256
import json
from pathlib import Path
import re


def hex_sha256(data):
    return sha256(data).hexdigest()


def decode_stream(raw_bytes):
    headers = {}
    chunks = {}
    completion = None
    for raw_line in raw_bytes.splitlines():
        line = raw_line.decode("utf-8", errors="replace").strip()
        if line.startswith("PAYLOAD "):
            _, label, count, plain_sha, packed_sha = line.split()
            if label in headers or not re.fullmatch(r"[a-z0-9_]+", label):
                raise ValueError(f"Invalid or duplicate payload label: {label}")
            headers[label] = (int(count), plain_sha, packed_sha)
            chunks[label] = {}
        elif line.startswith("CHUNK "):
            _, label, idx_str, chunk_sha, b64 = line.split()
            if label not in chunks:
                raise ValueError(f"Chunk without header: {label}")
            idx = int(idx_str)
            block = base64.b64decode(b64, validate=True)
            if hex_sha256(block) != chunk_sha or idx in chunks[label]:
                raise ValueError(f"Corrupt or duplicate chunk: {label}/{idx}")
            chunks[label][idx] = block
        elif line.startswith("COMPLETE "):
            if completion is not None:
                raise ValueError("Duplicate COMPLETE ledger")
            completion = json.loads(line.removeprefix("COMPLETE "))

    if completion is None or not headers or set(headers) != set(completion.get("digests", {})):
        raise ValueError("Missing COMPLETE ledger or payload digest mismatch")

    outputs = {}
    receipts = {}
    for label, (count, plain_sha, packed_sha) in headers.items():
        if set(chunks[label]) != set(range(count)):
            raise ValueError(f"Incomplete chunks for {label}")
        packed = b"".join(chunks[label][i] for i in range(count))
        plain = gzip.decompress(packed)
        if hex_sha256(packed) != packed_sha or hex_sha256(plain) != plain_sha:
            raise ValueError(f"Reassembled digest mismatch for {label}")
        if plain_sha != completion["digests"][label]:
            raise ValueError(f"Completion digest mismatch for {label}")
        json.loads(plain)
        outputs[label] = plain
        receipts[label] = {
            "chunks": count,
            "bytes": len(plain),
            "gzip_sha256": packed_sha,
            "sha256": plain_sha,
        }
    return outputs, receipts, completion


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("log", type=Path)
    parser.add_argument("--experiment-slug")
    parser.add_argument("experiment")
    parser.add_argument("run")
    parser.add_argument("snapshot")
    parser.add_argument("archive_bytes", type=int)
    args = parser.parse_args()

    raw = args.log.read_bytes()
    outputs, receipts, completion = decode_stream(raw)
    ident = completion.get("identity")
    if ident is not None:
        actual = (ident.get("EXPERIMENT"), ident.get("RUN_ID"), ident.get("COMMIT"))
        expected = {(x, args.run, args.snapshot) for x in (args.experiment, args.experiment_slug) if x}
        if actual not in expected and actual != (None, None, None):
            raise ValueError(f"Run identity mismatch: {actual}")

    out_dir = Path(__file__).resolve().parent / "results"
    out_dir.mkdir(parents=True, exist_ok=True)
    for label, plain in outputs.items():
        (out_dir / f"{label}.json").write_bytes(plain)
    ledger = {
        "experiment": args.experiment,
        "run": args.run,
        "snapshot": args.snapshot,
        "archive_gzip_bytes": args.archive_bytes,
        "log_sha256": hex_sha256(raw),
        "log_bytes": len(raw),
        "receipt": receipts,
        "completion": completion,
    }
    (out_dir / f"run_{completion['workload']}.json").write_text(
        json.dumps(ledger, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    print(f"Verified {len(outputs)} payloads from Spark run {args.run} ({completion['workload']})")


if __name__ == "__main__":
    main()
