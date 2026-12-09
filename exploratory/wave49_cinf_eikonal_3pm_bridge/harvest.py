"""Recover exact Spark payload bytes from the completed Spark run log and verify SHA-256."""
import argparse
import base64
from hashlib import sha256
import json
from pathlib import Path
import zlib

FILES = {"e1_spark.json", "e2.json", "eft.json"}
RUN = "6f415356-d35c-48b4-9bf1-96d0ebb7c64d"
EXPERIMENT = "3d789ee7-178c-43a7-9302-e9076ffec80d"
SLUG = "w49-cinf-eikonal-3pm-spark-sweep"
SNAPSHOT = "1756688d67689503529ad429d4215f67a67f0480"


def encode(data):
    return (json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n").encode()


def decode_transport(raw):
    parts, counts, hashes, ledgers = {}, {}, {}, []
    for line in raw.decode().splitlines():
        if line.startswith("DATA "):
            _, name, idx, count, piece = line.split()
            idx, count = int(idx), int(count)
            chunks = parts.setdefault(name, {})
            if (
                name not in FILES
                or idx in chunks
                or not 1 <= idx <= count
                or counts.setdefault(name, count) != count
            ):
                raise ValueError(f"Invalid payload chunk for {name}: {idx}/{count}")
            chunks[idx] = piece
        elif line.startswith("HASH "):
            _, name, digest = line.split()
            if name not in FILES or name in hashes:
                raise ValueError(f"Invalid payload digest for {name}")
            hashes[name] = digest
        elif line.startswith("LEDGER "):
            ledgers.append(json.loads(line[7:]))
    if sum(line == b"SUMMARY complete" for line in raw.splitlines()) != 1 or len(ledgers) != 1:
        raise ValueError("Missing or repeated completion markers")
    (ledger,) = ledgers
    if (
        set(hashes) != FILES
        or set(parts) != FILES
        or hashes != ledger["sha256"]
        or ledger["runId"] != RUN
        or ledger["expId"] != SLUG
        or ledger["commit"] != SNAPSHOT
        or ledger["arch"] != "aarch64"
        or ledger["host"].split(".")[0] != "spark-0808"
        or not 0 < ledger["peak_rss_mb"] < 3000
        or ledger["paid_usd"] != 0
    ):
        raise ValueError("Spark ledger does not match the pinned run contract")
    payloads = {}
    for name in sorted(FILES):
        expected = range(1, counts[name] + 1)
        if set(parts[name]) != set(expected):
            raise ValueError("Missing chunks for " + name)
        payload = zlib.decompress(
            base64.b64decode("".join(parts[name][i] for i in expected), validate=True)
        )
        if sha256(payload).hexdigest() != hashes[name]:
            raise ValueError("SHA-256 mismatch for " + name)
        payloads[name] = payload
    ledger["runner_exp_ref"] = ledger["expId"]
    ledger["expId"] = EXPERIMENT
    ledger["raw_log_sha256"] = sha256(raw).hexdigest()
    ledger["raw_log_bytes"] = len(raw)
    ledger["chunk_counts"] = counts
    return payloads, ledger


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("log", type=Path)
    args = parser.parse_args()
    payloads, ledger = decode_transport(args.log.read_bytes())
    result = Path(__file__).with_name("results")
    result.mkdir(exist_ok=True)
    for name, raw in payloads.items():
        (result / name).write_bytes(raw)
    (result / "spark_ledger.json").write_bytes(encode(ledger))
    print("Harvested", sorted(payloads), "wall_s=", round(ledger["wall_s"], 3), "peak_rss_mb=", round(ledger["peak_rss_mb"], 2))


if __name__ == "__main__":
    main()
