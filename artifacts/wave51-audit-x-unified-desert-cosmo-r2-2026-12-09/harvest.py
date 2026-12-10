"""Read an unabridged Spark log and validate lossless transport."""
import argparse
import base64
from hashlib import sha256
from json import dumps, loads
from pathlib import Path
import zlib


def harvest(log):
    metadata = []
    chunks = {}
    for line in log.splitlines():
        if line.startswith("SWEEP_CHUNK "):
            _, index, data = line.split()
            index = int(index)
            if index in chunks:
                raise ValueError("Duplicate chunk")
            chunks[index] = data
        elif line.startswith("SWEEP_LEDGER "):
            metadata.append(loads(line.partition(" ")[2]))
    if len(metadata) != 1:
        raise ValueError("Expected one Spark ledger")
    ledger = metadata[0]
    info = ledger["files"]["spark_sweep.json"]
    if set(chunks) != set(range(info["chunks"])):
        raise ValueError("Incomplete transport")
    encoded = base64.b64decode("".join(chunks[n] for n in range(len(chunks))), validate=True)
    transport = zlib.decompressobj()
    payload = transport.decompress(encoded) + transport.flush()
    if not transport.eof or transport.unused_data:
        raise ValueError("Incomplete or trailing transport bytes")
    if len(payload) != info["bytes"] or sha256(payload).hexdigest() != info["sha256"]:
        raise ValueError("Spark transport checksum mismatch")
    return ledger, payload


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("log", type=Path)
    parser.add_argument("experiment")
    parser.add_argument("run")
    parser.add_argument("snapshot")
    parser.add_argument("archive_bytes", type=int)
    args = parser.parse_args()
    ledger, payload = harvest(args.log.read_text())
    ledger.update(expId=args.experiment, runId=args.run, snapshot=args.snapshot,
                  gzip_bytes=args.archive_bytes)
    output = Path(__file__).parent / "results"
    (output / "spark_sweep.json").write_bytes(payload)
    (output / "spark_ledger.json").write_text(dumps(ledger, indent=2, sort_keys=True) + "\n")
