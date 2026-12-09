"""Lossless Spark stdout DATA/HASH/LEDGER harvester for Wave 48 Track 3."""
from __future__ import annotations

import argparse
import base64
import hashlib
import json
import zlib
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
RESULTS_DIR = HERE / "results"


def harvest_from_log(log_path: Path, exp_id: str, spark_commit: str) -> dict[str, Any]:
    """Decode chunked DATA/HASH/LEDGER lines from a Spark log and verify all SHA-256 digests."""
    chunks: dict[str, dict[int, tuple[int, str]]] = {}
    hashes: dict[str, str] = {}
    ledger: dict[str, Any] | None = None
    summary_complete = False

    for raw_line in log_path.read_text(encoding="utf-8", errors="replace").splitlines():
        line = raw_line.strip()
        if line.startswith("DATA "):
            parts = line.split(" ", 4)
            if len(parts) != 5:
                raise ValueError(f"Malformed DATA line: {line[:80]}")
            _, fname, idx_s, tot_s, piece = parts
            idx, tot = int(idx_s), int(tot_s)
            chunks.setdefault(fname, {})[idx] = (tot, piece)
        elif line.startswith("HASH "):
            parts = line.split(" ", 2)
            if len(parts) != 3:
                raise ValueError(f"Malformed HASH line: {line[:80]}")
            hashes[parts[1]] = parts[2]
        elif line.startswith("LEDGER "):
            ledger = json.loads(line[len("LEDGER ") :])
        elif line == "SUMMARY complete":
            summary_complete = True

    if not summary_complete:
        raise RuntimeError("Missing 'SUMMARY complete' marker in Spark log")
    if ledger is None:
        raise RuntimeError("Missing LEDGER JSON line in Spark log")

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    verified_files: dict[str, dict[str, Any]] = {}
    for fname, idx_map in sorted(chunks.items()):
        totals = {t for t, _ in idx_map.values()}
        if len(totals) != 1:
            raise RuntimeError(f"Inconsistent chunk totals for {fname}: {totals}")
        tot = next(iter(totals))
        if set(idx_map.keys()) != set(range(1, tot + 1)):
            raise RuntimeError(f"Missing chunks for {fname}: got {len(idx_map)} of {tot}")
        b64_full = "".join(idx_map[i][1] for i in range(1, tot + 1))
        raw_bytes = zlib.decompress(base64.b64decode(b64_full.encode("ascii")))
        digest = hashlib.sha256(raw_bytes).hexdigest()
        if hashes.get(fname) != digest:
            raise RuntimeError(f"HASH mismatch for {fname}: {digest} vs {hashes.get(fname)}")
        if ledger["file_sha256"].get(fname) != digest:
            raise RuntimeError(f"LEDGER SHA-256 mismatch for {fname}: {digest} vs {ledger['file_sha256'].get(fname)}")
        # Strict JSON parse validation (no NaN/Infinity)
        json.loads(raw_bytes.decode("utf-8"), parse_constant=lambda c: (_ for _ in ()).throw(ValueError(c)))
        out_path = RESULTS_DIR / fname
        out_path.write_bytes(raw_bytes)
        verified_files[fname] = {"sha256": digest, "bytes": len(raw_bytes), "chunks": tot}

    if set(verified_files.keys()) != set(ledger["file_sha256"].keys()):
        raise RuntimeError("Decoded file set differs from LEDGER file_sha256 keys")

    clean_ledger = {
        "track": ledger["track"],
        "exp_id": exp_id,
        "run_id": ledger["run_id"],
        "spark_snapshot_commit": spark_commit,
        "host": ledger["host"],
        "arch": ledger["arch"],
        "system": ledger["system"],
        "python": ledger["python"],
        "numpy": ledger["numpy"],
        "scipy": ledger["scipy"],
        "wall_s": ledger["wall_s"],
        "peak_rss_mb": ledger["peak_rss_mb"],
        "paid_usd": ledger["paid_usd"],
        "grid_counts": ledger["grid_counts"],
        "file_sha256": ledger["file_sha256"],
        "verified_files": verified_files,
        "summary_complete": True,
    }
    ledger_path = RESULTS_DIR / "spark_ledger.json"
    ledger_path.write_text(json.dumps(clean_ledger, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    return clean_ledger


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--log-path", type=Path, required=True)
    parser.add_argument("--exp-id", required=True)
    parser.add_argument("--spark-commit", required=True)
    args = parser.parse_args()
    ledger = harvest_from_log(args.log_path, args.exp_id, args.spark_commit)
    print(json.dumps(ledger, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
