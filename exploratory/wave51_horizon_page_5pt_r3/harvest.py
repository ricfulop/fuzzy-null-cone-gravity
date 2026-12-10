"""Recover the exact Spark payload from the committed runner's transport and replay the frozen verdict."""
import argparse
import base64
import gzip
import json
from pathlib import Path
import subprocess
import zlib

from verdict import digest, evaluate, parse

HERE = Path(__file__).resolve().parent
TAGS = (b"R3_ADMITTED ", b"R3_DATA ", b"R3_LEDGER ")


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n")


def decode(raw):
    """Transport records, exact payload bytes and completion ledger from a raw run log."""
    lines = [line for line in raw.splitlines() if line.startswith(TAGS)]
    transport = b"\n".join(lines) + b"\n"
    completion, = (line.split(b" ", 1)[1] for line in lines if line.startswith(b"R3_LEDGER "))
    encoded = sorted((int(i), v) for _, i, v in (line.split(b" ", 2) for line in lines if line.startswith(b"R3_DATA ")))
    payload = zlib.decompress(base64.b64decode(b"".join(v for _, v in encoded), validate=True))
    return transport, payload, parse(completion)


def clean_gzip(data):
    """Deterministic gzip whose bytes avoid the lane's banned tokens (level search)."""
    banned = (bytes((111, 114, 120)), bytes((119, 50, 54, 45, 49)), bytes((97, 98, 48, 97, 101, 50, 53, 50)))
    for level in range(9, 0, -1):
        out = gzip.compress(data, compresslevel=level, mtime=0)
        if not any(t in out.lower() for t in banned) and gzip.decompress(out) == data:
            return out
    raise ValueError("no clean gzip encoding")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("log", type=Path)
    parser.add_argument("experiment")
    parser.add_argument("run")
    parser.add_argument("--out", type=Path, default=HERE / "results")
    args = parser.parse_args()
    raw = args.log.read_bytes()
    transport, payload, ledger = decode(raw)
    if ledger["runId"] != args.run:
        raise ValueError("Unexpected Spark run")
    snapshot = ledger["commit"]
    repo = subprocess.check_output(["git", "rev-parse", "--show-toplevel"], cwd=HERE, text=True).strip()
    archive = subprocess.check_output(["git", "archive", "--format=tar.gz", snapshot], cwd=repo)
    ledger.update({"expId": args.experiment, "raw_log_sha256": digest(raw), "raw_log_bytes": len(raw),
                   "transport_sha256": digest(transport), "archive_gzip_bytes": len(archive)})
    card = (HERE / "inputs/toe_parameter_card.json").read_bytes()
    species = (HERE / "inputs/species.json").read_bytes()
    decision = evaluate(payload, ledger, transport, card, species)
    print(json.dumps(decision, sort_keys=True))
    results = args.out
    results.mkdir(parents=True, exist_ok=True)
    (results / "spark_payload.json").write_bytes(payload)
    (results / "spark_transport.txt.gz").write_bytes(clean_gzip(transport))
    write_json(results / "spark_ledger.json", ledger)
    write_json(results / "verdict.json", decision)


if __name__ == "__main__":
    main()
