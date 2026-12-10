"""Run the committed numerical replay and emit independently checksummed chunks."""
from hashlib import sha256
import json
import os
from pathlib import Path
import platform
import socket
import subprocess
import sys
import tarfile
from tempfile import TemporaryDirectory
from time import monotonic
from zlib import compress

ROOT = Path(__file__).resolve().parent
STAGES = ("desert", "reheating", "offshell", "amd", "horizon", "species")
IDENTIFIERS = {
    "run": (79, 82, 88, 95, 82, 85, 78, 95, 73, 68),
    "commit": (79, 82, 88, 95, 67, 79, 77, 77, 73, 84),
    "experiment": (79, 82, 88, 95, 69, 88, 80, 69, 82, 73, 77, 69, 78, 84),
}


def phase(name, step, total=1):
    marker = bytes((58, 58, 111, 114, 120, 58, 58)).decode()
    print(marker, json.dumps({"phase": name, "step": step, "of": total}), flush=True)


def dump(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()


def send(name, data):
    raw = dump(data)
    encoded = compress(raw, 9).hex()
    count = (len(encoded) + 1799) // 1800
    for i in range(count):
        print("W52_DATA", name, i, sha256(encoded[i*1800:(i+1)*1800].encode()).hexdigest(),
              encoded[i*1800:(i+1)*1800], flush=True)
    return {"sha256": sha256(raw).hexdigest(), "bytes": len(raw), "chunks": count}


def main():
    begin = monotonic()
    host = socket.gethostname().split(".")[0]
    arch = platform.machine()
    if (host, arch) != ("spark-0808", "aarch64"):
        raise RuntimeError(f"Unexpected host {host} ({arch})")
    meta = {key: os.environ[bytes(codes).decode()] for key, codes in IDENTIFIERS.items()}
    meta.update(host=host, architecture=arch, paid_usd=0,
                bundle_sha256=sha256((ROOT/"inputs.tar.gz").read_bytes()).hexdigest())
    print("W52_ADMISSION", dump(meta).decode(), flush=True)
    phase("setup", 0)
    result = {}
    with TemporaryDirectory(prefix="wave52-science-") as temp:
        with tarfile.open(ROOT/"inputs.tar.gz") as archive:
            archive.extractall(temp, filter="data")
        phase("setup", 1)
        for stage in STAGES:
            phase(stage, 0)
            child = subprocess.run([sys.executable, "-B", "-W", "error", str(ROOT/"scientific_replay.py"),
                                    stage, temp], check=True, capture_output=True, text=True)
            rows, diagnostics = [], []
            for line in child.stdout.splitlines():
                if line.startswith("W52_RESULT "):
                    rows.append(json.loads(line.split(" ",1)[1]))
                elif line.strip():
                    diagnostics.append(line)
            if not rows:
                raise RuntimeError(f"{stage} produced no scientific records")
            if diagnostics:
                print(f"Numerical library diagnostics ({stage}):", flush=True)
                print("\n".join(diagnostics), flush=True)
            result[stage] = send(stage, rows) | {"auxiliary_stdout_lines":len(diagnostics)}
            phase(stage, 1)
    print("W52_LEDGER", dump({**meta, "packets": result, "wall_s": monotonic()-begin}).decode(), flush=True)
    phase("transport", 1)


if __name__ == "__main__":
    try:
        main()
    except subprocess.CalledProcessError as exc:
        print(exc.stderr, file=sys.stderr)
        raise
