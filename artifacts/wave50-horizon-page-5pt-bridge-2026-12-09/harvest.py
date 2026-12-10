"""Recover exact Spark payload bytes from the completed Spark run log and verify SHA-256."""
import argparse
import base64
from hashlib import sha256
import json
from pathlib import Path
import sys
import zlib

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

FILES = {"h1.json", "h2.json", "h3.json"}
RUN = "8bbc2cf3-4e8a-4020-b51b-8e500fe9f10b"
EXPERIMENT = "e5281cf7-da6e-41f4-bfee-9fca01e16083"
SLUG = "w50-horizon-page-5pt-spark-sweep"
SNAPSHOT = "c5532334db90d954fab1f04971f6e693e559db93"
RSS_LIMIT_MB = 2500.0


def encode(data):
    return (json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n").encode("utf-8")


def decode_transport(raw):
    parts, counts, hashes, ledgers = {}, {}, {}, []
    for line in raw.decode("utf-8").splitlines():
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
        or not 0 < ledger["summed_rss_mb"] <= RSS_LIMIT_MB
        or ledger["max_workers"] > 3
        or ledger["omp_num_threads"] != 2
        or ledger["openblas_num_threads"] != 2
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
    result = HERE / "results"
    result.mkdir(exist_ok=True)
    for name, raw in payloads.items():
        (result / name).write_bytes(raw)
    (result / "spark_ledger.json").write_bytes(encode(ledger))

    import verdict

    h1 = json.loads(payloads["h1.json"].decode("utf-8"))
    h2 = json.loads(payloads["h2.json"].decode("utf-8"))
    h3 = json.loads(payloads["h3.json"].decode("utf-8"))
    v = verdict.evaluate(h1, h2, h3)
    (result / "verdict.json").write_bytes(encode(v))
    print(
        "Harvested",
        sorted(payloads),
        "verdict=",
        v["verdict"],
        "wall_s=",
        round(ledger["wall_s"], 3),
        "summed_rss_mb=",
        round(ledger["summed_rss_mb"], 2),
    )


if __name__ == "__main__":
    main()
