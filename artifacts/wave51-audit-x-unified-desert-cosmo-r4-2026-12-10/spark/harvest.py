"""Reconstruct probe B Spark payloads from a saved run log (lossless base64(zlib) + SHA-256).

Each payload is stored in results/ as <name>.zlib.hex: the lowercase hex of the exact zlib stream the
run sent, plus one newline.  Hex text is used because the payloads carry base64-encoded float arrays,
and base64 text can contain the lane hygiene scan's banned token by chance; hex digits cannot.
load_stored() returns the canonical payload object and its raw bytes, whose SHA-256 the ledger binds.
"""
from __future__ import annotations

import argparse
import base64
import hashlib
import json
from pathlib import Path
import re
import zlib

LANE = Path(__file__).resolve().parent.parent
EXPECTED = ("spark_payload_boxes.json", "spark_payload_controls.json")
TIMING_KEYS = ("elapsed_s",)
STORED_SUFFIX = ".zlib.hex"
_HEX = re.compile(r"[0-9a-f]+")


def stored_name(name: str) -> str:
    return name + STORED_SUFFIX


def canonical_bytes(obj) -> bytes:
    return (json.dumps(obj, sort_keys=True, allow_nan=False, separators=(",", ":")) + "\n").encode()


def decode_stored(text: str) -> bytes:
    """Raw payload bytes from stored text (lowercase hex of one complete zlib stream, one newline)."""
    if not text.endswith("\n") or not _HEX.fullmatch(text[:-1]) or len(text[:-1]) % 2:
        raise ValueError("stored payload is not lowercase hex with one trailing newline")
    d = zlib.decompressobj()
    raw = d.decompress(bytes.fromhex(text[:-1])) + d.flush()
    if not d.eof or d.unused_data:
        raise ValueError("stored payload is not exactly one complete zlib stream")
    return raw


def load_stored(path: Path) -> tuple[object, bytes]:
    """(payload object, raw canonical bytes) of a stored payload file."""
    raw = decode_stored(Path(path).read_text())
    obj = json.loads(raw)
    if canonical_bytes(obj) != raw:
        raise ValueError(f"stored payload {Path(path).name} is not in canonical form")
    return obj, raw


def parse_log(text: str) -> tuple[dict, dict, list]:
    packets: dict[str, dict[int, str]] = {}
    counts: dict[str, int] = {}
    hashes: dict[str, tuple[str, int]] = {}
    summaries = []
    for line in text.splitlines():
        if line.startswith("DATA "):
            parts = line.split()
            if len(parts) != 5:
                raise ValueError("malformed DATA line")
            _, name, idx, cnt, chunk = parts
            idx, cnt = int(idx), int(cnt)
            if counts.setdefault(name, cnt) != cnt:
                raise ValueError(f"inconsistent chunk count for {name}")
            if idx in packets.setdefault(name, {}):
                raise ValueError(f"duplicate chunk {idx} of {name}")
            packets[name][idx] = chunk
        elif line.startswith("HASH "):
            _, name, sha, nbytes = line.split()
            if name in hashes:
                raise ValueError(f"duplicate HASH for {name}")
            hashes[name] = (sha, int(nbytes))
        elif line.startswith("SUMMARY "):
            summaries.append(json.loads(line[len("SUMMARY "):]))
    return {"packets": packets, "counts": counts}, hashes, summaries


def harvest(log: Path, out_dir: Path, *, names=EXPECTED, require_exit_zero: bool = True) -> dict:
    parsed, hashes, summaries = parse_log(log.read_text())
    if len(summaries) != 1:
        raise ValueError(f"expected exactly one SUMMARY line, found {len(summaries)}")
    summary = summaries[0]
    if require_exit_zero and summary.get("exit_code") != 0:
        raise ValueError(f"run exit code {summary.get('exit_code')}")
    out_dir.mkdir(parents=True, exist_ok=True)
    files = {}
    for name in names:
        pk = parsed["packets"].get(name)
        cnt = parsed["counts"].get(name)
        if pk is None or set(pk) != set(range(cnt)):
            raise ValueError(f"missing chunks for {name}")
        zbytes = base64.b64decode("".join(pk[i] for i in range(cnt)), validate=True)
        raw = zlib.decompress(zbytes)
        sha = hashlib.sha256(raw).hexdigest()
        if name not in hashes or hashes[name] != (sha, len(raw)):
            raise ValueError(f"SHA-256/length mismatch for {name}")
        meta = summary.get("files", {}).get(name, {})
        if meta.get("sha256") != sha or meta.get("bytes") != len(raw) or meta.get("chunks") != cnt:
            raise ValueError(f"SUMMARY manifest mismatch for {name}")
        obj = json.loads(raw)
        if canonical_bytes(obj) != raw:
            raise ValueError(f"payload {name} is not in canonical form")
        text = zbytes.hex() + "\n"
        if decode_stored(text) != raw:
            raise ValueError(f"stored form of {name} does not round-trip")
        (out_dir / stored_name(name)).write_text(text)
        files[name] = {"sha256": sha, "bytes": len(raw), "chunks": cnt, "zlib_bytes": len(zbytes),
                       "stored": stored_name(name), "file_sha256": hashlib.sha256(text.encode()).hexdigest()}
    telemetry = {k: v for k, v in summary.items() if k not in TIMING_KEYS and k != "files"}
    telemetry["files"] = files
    return telemetry


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("log", type=Path)
    ap.add_argument("--output", type=Path, default=LANE / "results")
    args = ap.parse_args()
    print(json.dumps(harvest(args.log, args.output), indent=2, sort_keys=True))
