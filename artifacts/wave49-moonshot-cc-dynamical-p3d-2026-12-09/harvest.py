"""Recover the exact Spark result bytes and the run ledger from a complete Wave 49 Track 4 run log.

    python3 -B harvest.py LOG --run-id RUN --commit SHA [--out-dir results]

Every DATA chunk is checked for completeness, every decompressed payload against its HASH line and the
ledger's file_sha256, and the ledger against the frozen integrity contract (host, architecture, paid USD,
threads, workers, peak RSS, completion). Nothing is written unless every check passes. The written result
files are byte-identical to what the box serialised, so the frozen reducer can re-hash them.
"""
from __future__ import annotations

import argparse
import base64
import hashlib
import json
import re
import zlib
from pathlib import Path

HERE = Path(__file__).resolve().parent
GATE = json.loads((HERE / "design_gate.json").read_text(encoding="utf-8"))
FILES = tuple(Path(GATE["results_files"][k]).name for k in ("w1", "w2", "w3", "w4"))
LEDGER_NAME = Path(GATE["results_files"]["ledger"]).name
BANNED = re.compile(bytes([111, 114, 120]).decode("ascii"), re.IGNORECASE)
HOST_PATHS = tuple("/" + p + "/" for p in ("Users", "home", "private", "tmp", "var/folders"))


class HarvestError(Exception):
    pass


def _hygiene(name: str, raw: bytes) -> None:
    text = raw.decode("utf-8")
    if BANNED.search(text):
        raise HarvestError(f"{name} contains the banned token")
    for p in HOST_PATHS:
        if p in text:
            raise HarvestError(f"{name} contains a host path")


def decode_transport(raw: bytes, run_id=None, commit=None):
    chunks, counts, hashes, ledgers, summaries = {}, {}, {}, [], []
    lines = [ln.strip() for ln in raw.decode("utf-8", errors="replace").splitlines()]
    for no, line in enumerate(lines):
        if line.startswith("DATA "):
            _, name, idx, count, piece = line.split()
            idx, count = int(idx), int(count)
            got = chunks.setdefault(name, {})
            if name not in FILES or idx in got or not 1 <= idx <= count or counts.setdefault(name, count) != count:
                raise HarvestError(f"invalid DATA chunk for {name}")
            got[idx] = piece
        elif line.startswith("HASH "):
            _, name, digest = line.split()
            if name not in FILES or name in hashes:
                raise HarvestError(f"invalid HASH line for {name}")
            hashes[name] = digest
        elif line.startswith("LEDGER "):
            ledgers.append((no, json.loads(line[len("LEDGER "):])))
        elif line.startswith("SUMMARY "):
            summaries.append((no, line.strip()))
    if len(ledgers) != 1 or len(summaries) != 1 or summaries[0][1] != "SUMMARY complete":
        raise HarvestError("missing, repeated or failed completion markers")
    (ledger_line, ledger), = ledgers
    if summaries[0][0] < ledger_line:
        raise HarvestError("SUMMARY precedes LEDGER")
    req = GATE["integrity"]["required_ledger"]
    checks = {
        "host": ledger.get("host") == req["host"] and ledger.get("host") not in GATE["integrity"]["forbidden_hosts"],
        "arch": ledger.get("arch") == req["arch"],
        "paid": ledger.get("paid_usd") == req["paid_usd"],
        "threads": ledger.get("threads") == req["threads"],
        "workers": isinstance(ledger.get("max_workers"), int) and 1 <= ledger["max_workers"] <= req["max_workers"],
        "rss": isinstance(ledger.get("peak_rss_mb"), (int, float)) and 0 < ledger["peak_rss_mb"] < req["peak_rss_mb_max"],
        "summary": ledger.get("summary_complete") is True and not ledger.get("errors"),
        "mode": ledger.get("mode") == "full",
        "files": set(hashes) == set(FILES) and set(chunks) == set(FILES) and ledger.get("file_sha256") == hashes,
        "run": run_id is None or ledger.get("run") == run_id,
        "commit": commit is None or ledger.get("commit") == commit,
    }
    failed = sorted(k for k, ok in checks.items() if not ok)
    if failed:
        raise HarvestError(f"ledger checks failed: {failed}")
    payloads = {}
    for name in FILES:
        want = range(1, counts[name] + 1)
        if set(chunks[name]) != set(want):
            raise HarvestError(f"missing chunks for {name}")
        payload = zlib.decompress(base64.b64decode("".join(chunks[name][i] for i in want), validate=True))
        if hashlib.sha256(payload).hexdigest() != hashes[name]:
            raise HarvestError(f"sha256 mismatch for {name}")
        _hygiene(name, payload)
        payloads[name] = payload
    ledger = dict(ledger)
    ledger["harvest"] = {"raw_log_sha256": hashlib.sha256(raw).hexdigest(), "raw_log_bytes": len(raw),
                         "chunk_counts": dict(sorted(counts.items())),
                         "warning_lines": sum(1 for ln in lines if "Warning" in ln and not ln.startswith("DATA "))}
    ledger_bytes = (json.dumps(ledger, indent=2, sort_keys=True, allow_nan=False) + "\n").encode("utf-8")
    _hygiene(LEDGER_NAME, ledger_bytes)
    return payloads, ledger_bytes


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("log", type=Path)
    ap.add_argument("--run-id", default=None)
    ap.add_argument("--commit", default=None)
    ap.add_argument("--out-dir", type=Path, default=HERE / "results")
    args = ap.parse_args(argv)
    payloads, ledger_bytes = decode_transport(args.log.read_bytes(), args.run_id, args.commit)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    for name, payload in payloads.items():
        (args.out_dir / name).write_bytes(payload)
    (args.out_dir / LEDGER_NAME).write_bytes(ledger_bytes)
    print("harvested", ", ".join(sorted(payloads)), "and", LEDGER_NAME)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
