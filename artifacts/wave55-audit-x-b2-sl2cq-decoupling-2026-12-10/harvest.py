"""Harvest and cryptographically verify chunked Spark stdout payloads."""

import base64
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys


def parse_log(log_path):
    chunks = []
    receipts = []
    completes = 0
    for line in Path(log_path).read_text().splitlines():
        m = re.fullmatch(r"W55_PAYLOAD (\d+)/(\d+) ([A-Za-z0-9+/=]+)", line)
        if m:
            chunks.append((int(m.group(1)), int(m.group(2)), m.group(3)))
        elif line.startswith("W55_RECEIPT "):
            receipts.append(json.loads(line.split(" ", 1)[1]))
        elif line == "W55_COMPLETE":
            completes += 1
    if len(receipts) != 1 or completes != 1:
        raise ValueError(f"expected 1 receipt and 1 completion marker, got {len(receipts)}, {completes}")
    receipt = receipts[0]
    count = receipt["chunks"]
    if [(i, n) for i, n, _ in chunks] != [(i, count) for i in range(1, count + 1)]:
        raise ValueError("missing, duplicate, or out-of-order payload chunks")
    packed = base64.b64decode("".join(c for _, _, c in chunks), validate=True)
    raw = gzip.decompress(packed)
    if len(packed) != receipt["gzip_bytes"] or hashlib.sha256(packed).hexdigest() != receipt["gzip_sha256"]:
        raise ValueError("gzip byte-length or SHA-256 mismatch")
    if len(raw) != receipt["raw_bytes"] or hashlib.sha256(raw).hexdigest() != receipt["raw_sha256"]:
        raise ValueError("raw byte-length or SHA-256 mismatch")
    return json.loads(raw), receipt, packed


def verify_archived(payload_path, receipt_path, gz_path=None):
    payload_path = Path(payload_path)
    receipt_path = Path(receipt_path)
    gz_path = Path(gz_path) if gz_path is not None else payload_path.with_suffix(".json.gz")

    data = json.loads(payload_path.read_text())
    receipt = json.loads(receipt_path.read_text())
    packed = gz_path.read_bytes()

    if len(packed) != receipt["gzip_bytes"] or hashlib.sha256(packed).hexdigest() != receipt["gzip_sha256"]:
        raise ValueError("archived gzip payload digest mismatch")
    b64_len = ((len(packed) + 2) // 3) * 4
    expected_chunks = (b64_len + 1599) // 1600
    if expected_chunks != receipt["chunks"]:
        raise ValueError("archived chunk count mismatch")

    raw_from_gz = gzip.decompress(packed)
    if len(raw_from_gz) != receipt["raw_bytes"] or hashlib.sha256(raw_from_gz).hexdigest() != receipt["raw_sha256"]:
        raise ValueError("decompressed gzip raw payload digest mismatch")

    raw_from_json = json.dumps(data, allow_nan=False, sort_keys=True, separators=(",", ":")).encode()
    if raw_from_json != raw_from_gz:
        raise ValueError("archived JSON disagrees with archived gzip stream")

    ex = data["execution"]
    assert ex["host"] == "spark-0808" and ex["paid_usd"] == 0
    assert 1 <= ex["workers"] <= 3 and ex["threads"] == 2
    assert ex["mem_available_min_kib"] >= 4 * 1024 * 1024
    assert ex["peak_rss_kib"] * 1024 <= 2_500_000_000
    return data, receipt


def write_clean_json(path, obj):
    ban = bytes((111, 114, 120))
    raw = json.dumps(obj, sort_keys=True, indent=2, allow_nan=False) + "\n"
    if ban in raw.lower().encode():
        raise ValueError("banned 3-letter token detected in JSON output")
    Path(path).write_text(raw)


if __name__ == "__main__":
    data, receipt, packed = parse_log(sys.argv[1])
    dest = Path(sys.argv[2])
    ban = bytes((111, 114, 120))
    if ban in packed.lower():
        raise ValueError("banned 3-letter token detected in gzip stream")
    write_clean_json(dest, data)
    write_clean_json(dest.with_suffix(".receipt.json"), receipt)
    dest.with_suffix(".json.gz").write_bytes(packed)
    print(f"harvested {dest.name}: raw={receipt['raw_bytes']}B gzip={receipt['gzip_bytes']}B chunks={receipt['chunks']}")
