"""Verify the per-chunk, compressed and plain digests of a finished run log."""
import argparse
import base64
import gzip
from hashlib import sha256
import json
from pathlib import Path
import re


def hex_hash(data):
    return sha256(data).hexdigest()


def decode(archive):
    headers, chunks, complete = {}, {}, None
    for raw_line in archive.splitlines():
        line = raw_line.decode(errors="replace").strip()
        if line.startswith("PAYLOAD "):
            _, label, count, plain_hash, packed_hash = line.split()
            if label in headers or not re.fullmatch(r"[a-z0-9_]+", label):
                raise ValueError(f"Invalid or repeated payload label: {label}")
            headers[label] = (int(count), plain_hash, packed_hash)
            chunks[label] = {}
        if line.startswith("CHUNK "):
            _, label, index, hash_expected, value = line.split()
            data = base64.b64decode(value, validate=True)
            index = int(index)
            if hex_hash(data) != hash_expected or index in chunks[label]:
                raise ValueError(f"Corrupt or duplicate chunk: {label}/{index}")
            chunks[label][index] = data
        if line.startswith("COMPLETE "):
            if complete is not None:
                raise ValueError("Repeated completion record")
            complete = json.loads(line.removeprefix("COMPLETE "))
    if complete is None or not headers or set(headers) != set(complete["digests"]):
        raise ValueError("Missing completion record or digest inventory")
    outputs, receipts = {}, {}
    for label, (count, hash_plain, hash_packed) in headers.items():
        if set(chunks[label]) != set(range(count)):
            raise ValueError(f"Missing transport chunks for {label}")
        packed = b"".join(chunks[label][index] for index in range(count))
        plain = gzip.decompress(packed)
        if hex_hash(packed) != hash_packed or hex_hash(plain) != hash_plain:
            raise ValueError(f"Reassembled hash mismatch for {label}")
        if hash_plain != complete["digests"][label]:
            raise ValueError(f"Completion digest mismatch for {label}")
        json.loads(plain)
        outputs[label] = plain
        receipts[label] = {"chunks":count,"bytes":len(plain),"gzip_sha256":hash_packed,
                           "sha256":hash_plain}
    return outputs, receipts, complete


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("log", type=Path)
    parser.add_argument("--experiment-slug")
    for name in ("experiment", "run", "snapshot", "archive_bytes"):
        parser.add_argument(name)
    args = parser.parse_args()
    archive = args.log.read_bytes()
    outputs, receipts, complete = decode(archive)
    if complete.get("identity") is not None:
        identity = complete["identity"]
        actual = (identity["EXPERIMENT"], identity["RUN_ID"], identity["COMMIT"])
        expected = {(x,args.run,args.snapshot) for x in (args.experiment,args.experiment_slug) if x}
        if actual not in expected and actual != (None,None,None):
            raise ValueError(f"Run identity mismatch: {actual}")
    out = Path(__file__).resolve().parent/"results"
    for label, plain in outputs.items():
        (out/f"{label}.json").write_bytes(plain)
    ledger = {"experiment":args.experiment,"run":args.run,"snapshot":args.snapshot,
              "archive_gzip_bytes":int(args.archive_bytes),"log_sha256":hex_hash(archive),
              "log_bytes":len(archive),"receipt":receipts,"completion":complete}
    (out/f"run_{complete['workload']}.json").write_text(json.dumps(ledger,indent=2,sort_keys=True)+"\n")
    print(f"Verified {len(outputs)} payloads in run {args.run}")


if __name__ == "__main__":
    main()
