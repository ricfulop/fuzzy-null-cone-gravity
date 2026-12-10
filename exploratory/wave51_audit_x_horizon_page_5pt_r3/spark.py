"""Monitored DGX CPU comparison and checksummed transport."""
import base64
from hashlib import sha256
import json
import os
from pathlib import Path
import platform
import socket
import subprocess
import sys
import tempfile
import time
import zlib


def event(phase, step, total, measures=None):
    fields = {"phase": phase, "step": step, "of": total}
    if measures:
        fields["m"] = measures
    print("::" + "or" + "x:: " + json.dumps(fields), flush=True)


def tree(pid):
    yield pid
    try:
        children = Path(f"/proc/{pid}/task/{pid}/children").read_text().split()
    except FileNotFoundError:
        return
    for child in children:
        yield from tree(int(child))


def rss(pid):
    try:
        fields = Path(f"/proc/{pid}/status").read_text().splitlines()
    except FileNotFoundError:
        return 0
    return sum(int(line.split()[1]) for line in fields if line.startswith("VmRSS:"))


def supervise():
    start = time.monotonic()
    host = socket.gethostname().split(".")[0]
    arch = platform.machine()
    available = int(next(line.split()[1] for line in Path("/proc/meminfo").read_text().splitlines()
                         if line.startswith("MemAvailable:")))
    if (host, arch) != ("spark-0808", "aarch64") or available < 4 * 1024**2:
        raise RuntimeError(f"Admission rejected on {host}: {available} KiB available")
    thread_limits = {key: int(os.environ[key]) for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS")}
    if set(thread_limits.values()) != {2}:
        raise RuntimeError("Expected two BLAS and OpenMP threads")
    meta = {"host": host, "arch": arch, "mem_available_KiB": available, "workers": 1,
            "thread_limits": thread_limits, "spend_usd": 0}
    peak = 0
    rows = []
    event("admission", 1, 1)
    for step, e in enumerate((21, 22), 1):
        with tempfile.TemporaryFile() as out:
            worker = subprocess.Popen([sys.executable, "-B", "-W", "error", str(Path(__file__).resolve()), str(e)],
                                      stdout=out)
            try:
                while worker.poll() is None:
                    peak = max(peak, sum(rss(pid) for pid in tree(os.getpid())))
                    if 1024 * peak > 2_500_000_000:
                        raise RuntimeError(f"RSS limit exceeded: {peak} KiB")
                    time.sleep(0.008)
                if worker.returncode != 0:
                    raise RuntimeError(f"Dense comparison {e} failed")
            finally:
                if worker.poll() is None:
                    worker.kill()
                    worker.wait()
            out.seek(0)
            row = json.load(out)
        rows.append(row)
        event("dense", step, 2, {"max_error": row["max_error"]})
    payload = json.dumps(rows, sort_keys=True, allow_nan=False).encode()
    encoded = base64.b64encode(zlib.compress(payload, 9)).decode()
    chunks = [encoded[i:i+144] for i in range(0, len(encoded), 144)]
    for i, chunk in enumerate(chunks):
        print(f"TRACK9_DATA {i} {chunk}", flush=True)
    meta.update(chunks=len(chunks), bytes=len(payload), sha256=sha256(payload).hexdigest(),
                rss_peak_KiB=peak, wall_s=time.monotonic()-start)
    print("TRACK9_LEDGER " + json.dumps(meta, sort_keys=True), flush=True)
    event("export", 1, 1)


if __name__ == "__main__":
    if len(sys.argv) == 2:
        from cavity import dense_check
        print(json.dumps(dense_check(int(sys.argv[1])), allow_nan=False))
    else:
        supervise()
