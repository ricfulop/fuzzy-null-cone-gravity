"""Spark supervisor for Wave 52 Track 3 independent numerical cross-check on spark-0808."""
from __future__ import annotations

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
STAGES = ("rge18", "amd98", "klt50", "species11", "area_kA", "no2to2_hp")
IDENTIFIERS = {
    "run": (79, 82, 88, 95, 82, 85, 78, 95, 73, 68),
    "commit": (79, 82, 88, 95, 67, 79, 77, 77, 73, 84),
    "experiment": (79, 82, 88, 95, 69, 88, 80, 69, 82, 73, 77, 69, 78, 84),
}


def phase(name: str, step: int, total: int = 1) -> None:
    marker = bytes((58, 58, 111, 114, 120, 58, 58)).decode()
    print(marker, json.dumps({"phase": name, "step": step, "of": total}), flush=True)


def dump(obj) -> bytes:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()


def send(name: str, data) -> dict:
    raw = dump(data)
    encoded = compress(raw, 9).hex()
    count = (len(encoded) + 1799) // 1800
    for idx in range(count):
        frag = encoded[idx * 1800 : (idx + 1) * 1800]
        print("W52X_DATA", name, idx, sha256(frag.encode()).hexdigest(), frag, flush=True)
    return {"sha256": sha256(raw).hexdigest(), "bytes": len(raw), "chunks": count}


def main() -> None:
    begin = monotonic()
    host = socket.gethostname().split(".")[0]
    arch = platform.machine()
    if (host, arch) != ("spark-0808", "aarch64"):
        raise RuntimeError(f"Unexpected host {host} ({arch})")
    meta = {key: os.environ[bytes(codes).decode()] for key, codes in IDENTIFIERS.items()}
    meta.update(
        host=host,
        architecture=arch,
        paid_usd=0,
        bundle_sha256=sha256((ROOT / "inputs.tar.gz").read_bytes()).hexdigest(),
    )
    print("W52X_ADMISSION", dump(meta).decode(), flush=True)
    phase("setup", 0)
    result = {}
    with TemporaryDirectory(prefix="wave52x-science-") as temp:
        with tarfile.open(ROOT / "inputs.tar.gz") as archive:
            archive.extractall(temp, filter="data")
        phase("setup", 1)
        for stage in STAGES:
            phase(stage, 0)
            child = subprocess.run(
                [sys.executable, "-B", str(ROOT / "scientific_audit.py"), stage, temp],
                check=True,
                capture_output=True,
                text=True,
            )
            rows, diagnostics = [], []
            for line in child.stdout.splitlines():
                if line.startswith("W52X_RESULT "):
                    rows.append(json.loads(line.split(" ", 1)[1]))
                elif line.strip():
                    diagnostics.append(line)
            if not rows:
                raise RuntimeError(f"{stage} produced no scientific records")
            if diagnostics:
                print(f"Auxiliary stdout diagnostics ({stage}):", flush=True)
                print("\n".join(diagnostics), flush=True)
            result[stage] = send(stage, rows) | {
                "auxiliary_stdout_lines": len(diagnostics),
                "stderr_lines": len([ln for ln in child.stderr.splitlines() if ln.strip()]),
            }
            phase(stage, 1)
    print(
        "W52X_LEDGER",
        dump({**meta, "packets": result, "wall_s": monotonic() - begin}).decode(),
        flush=True,
    )
    phase("transport", 1)


if __name__ == "__main__":
    try:
        main()
    except subprocess.CalledProcessError as exc:
        print(exc.stdout, file=sys.stderr)
        print(exc.stderr, file=sys.stderr)
        raise
