"""Supervised DGX Spark runner for Wave 54 Track 2 (B1a + B1b) with RSS monitoring and SHA-256 chunk transport."""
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
from time import monotonic, sleep
from zlib import compress

ROOT = Path(__file__).resolve().parent
STAGES = (
    ("b1a_misaligned_susy", "b1a_misaligned_susy.py"),
    ("b1b_holographic_desi", "b1b_holographic_desi.py"),
)
IDENTIFIERS = {
    "run": (79, 82, 88, 95, 82, 85, 78, 95, 73, 68),
    "commit": (79, 82, 88, 95, 67, 79, 77, 77, 73, 84),
    "experiment": (79, 82, 88, 95, 69, 88, 80, 69, 82, 73, 77, 69, 78, 84),
}
MAX_RSS_BYTES = 2_500_000_000
MIN_MEM_AVAIL_KIB = 4 * 1024 * 1024


def phase(name: str, step: int, total: int = 1, measures: dict | None = None) -> None:
    marker = bytes((58, 58, 111, 114, 120, 58, 58)).decode()
    body = {"phase": name, "step": step, "of": total}
    if measures:
        body["m"] = measures
    print(marker, json.dumps(body, sort_keys=True), flush=True)


def dump(obj) -> bytes:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()


def _proc_tree(pid: int):
    yield pid
    try:
        children = Path(f"/proc/{pid}/task/{pid}/children").read_text().split()
    except FileNotFoundError:
        return
    for ch in children:
        yield from _proc_tree(int(ch))


def _rss_kib(pid: int) -> int:
    try:
        lines = Path(f"/proc/{pid}/status").read_text().splitlines()
    except FileNotFoundError:
        return 0
    return sum(int(ln.split()[1]) for ln in lines if ln.startswith("VmRSS:"))


def _mem_available_kib() -> int:
    for ln in Path("/proc/meminfo").read_text().splitlines():
        if ln.startswith("MemAvailable:"):
            return int(ln.split()[1])
    raise RuntimeError("MemAvailable not found in /proc/meminfo")


def send_chunked(name: str, data) -> dict:
    raw = dump(data)
    encoded = compress(raw, 9).hex()
    step = 1800
    count = (len(encoded) + step - 1) // step
    for idx in range(count):
        frag = encoded[idx * step : (idx + 1) * step]
        print("W54_DATA", name, idx, sha256(frag.encode()).hexdigest(), frag, flush=True)
    return {"sha256": sha256(raw).hexdigest(), "bytes": len(raw), "chunks": count}


def run_monitored_stage(script: Path, inputs_dir: str) -> tuple[dict, int]:
    """Run one stage in a child process while continuously monitoring summed process-tree RSS."""
    out_file = Path(inputs_dir) / f"{script.stem}_stdout.json"
    err_file = Path(inputs_dir) / f"{script.stem}_stderr.txt"
    peak_kib = 0
    with out_file.open("wb") as fout, err_file.open("wb") as ferr:
        proc = subprocess.Popen(
            [sys.executable, "-B", "-W", "error", str(script), inputs_dir],
            stdout=fout,
            stderr=ferr,
        )
        try:
            while proc.poll() is None:
                cur_kib = sum(_rss_kib(pid) for pid in _proc_tree(os.getpid()))
                if cur_kib > peak_kib:
                    peak_kib = cur_kib
                if peak_kib * 1024 > MAX_RSS_BYTES:
                    proc.kill()
                    proc.wait()
                    raise RuntimeError(f"RSS cap exceeded in {script.name}: {peak_kib} KiB")
                sleep(0.05)
            cur_kib = sum(_rss_kib(pid) for pid in _proc_tree(os.getpid()))
            if cur_kib > peak_kib:
                peak_kib = cur_kib
            if proc.returncode != 0:
                stderr_txt = err_file.read_text(errors="replace")
                raise RuntimeError(f"{script.name} exited {proc.returncode}:\n{stderr_txt}")
        finally:
            if proc.poll() is None:
                proc.kill()
                proc.wait()
    payload = json.loads(out_file.read_bytes())
    out_file.unlink(missing_ok=True)
    err_file.unlink(missing_ok=True)
    return payload, max(peak_kib, 1)


def main() -> None:
    begin = monotonic()
    host = socket.gethostname().split(".")[0]
    arch = platform.machine()
    mem_avail = _mem_available_kib()
    if (host, arch) != ("spark-0808", "aarch64"):
        raise RuntimeError(f"Unexpected host {host} ({arch})")
    if mem_avail < MIN_MEM_AVAIL_KIB:
        raise RuntimeError(f"MemAvailable too low: {mem_avail} KiB < {MIN_MEM_AVAIL_KIB} KiB")

    openblas_t = int(os.environ.get("OPENBLAS_NUM_THREADS", "0"))
    omp_t = int(os.environ.get("OMP_NUM_THREADS", "0"))
    if (openblas_t, omp_t) != (2, 2):
        raise RuntimeError(f"Expected OPENBLAS_NUM_THREADS=2, OMP_NUM_THREADS=2; got {(openblas_t, omp_t)}")

    meta = {key: os.environ[bytes(codes).decode()] for key, codes in IDENTIFIERS.items()}
    bundle_path = ROOT / "inputs.tar.gz"
    bundle_bytes = bundle_path.read_bytes()
    if len(bundle_bytes) >= 2_500_000:
        raise RuntimeError(f"Snapshot inputs.tar.gz too large: {len(bundle_bytes)} bytes")

    meta.update(
        host=host,
        architecture=arch,
        paid_usd=0,
        workers=2,
        openblas_num_threads=openblas_t,
        omp_num_threads=omp_t,
        mem_available_kib=mem_avail,
        archive_gzip_bytes=len(bundle_bytes),
        bundle_sha256=sha256(bundle_bytes).hexdigest(),
    )
    print("W54_ADMISSION", dump(meta).decode(), flush=True)
    phase("setup", 0)

    packets = {}
    overall_peak_kib = 0
    stage_walls = {}

    with TemporaryDirectory(prefix="wave54-b1-") as temp:
        with tarfile.open(bundle_path) as archive:
            archive.extractall(temp, filter="data")
        phase("setup", 1)

        for name, filename in STAGES:
            phase(name, 0)
            t_stage = monotonic()
            data, peak_kib = run_monitored_stage(ROOT / filename, temp)
            stage_walls[name] = monotonic() - t_stage
            overall_peak_kib = max(overall_peak_kib, peak_kib)
            packets[name] = send_chunked(name, data) | {
                "stage_wall_s": stage_walls[name],
                "stage_rss_peak_kib": peak_kib,
            }
            phase(name, 1, measures={"wall_s": round(stage_walls[name], 2)})

    ledger = {
        **meta,
        "rss_peak_kib": overall_peak_kib,
        "rss_peak_bytes": overall_peak_kib * 1024,
        "wall_s": monotonic() - begin,
        "packets": packets,
    }
    print("W54_LEDGER", dump(ledger).decode(), flush=True)
    phase("transport", 1)


if __name__ == "__main__":
    main()
