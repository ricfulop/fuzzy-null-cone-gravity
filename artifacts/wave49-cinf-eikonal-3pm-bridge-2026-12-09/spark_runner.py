"""Run Wave 49 Track 3 Pillar E1 + E2 + live AMD-01 on Spark and transport lossless JSON via stdout."""
import base64
from hashlib import sha256
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import resource
import subprocess
import time
import zlib

MARKER = "::" + bytes([111, 114, 120]).decode() + "::"
ENV_PREFIX = bytes([79, 82, 88]).decode()


def progress(phase, step, **items):
    print(MARKER, json.dumps(dict(phase=phase, step=step, **items), allow_nan=False), flush=True)


def admission():
    host, arch = platform.node(), platform.machine()
    line = next(
        row for row in Path("/proc/meminfo").read_text().splitlines() if row.startswith("MemAvailable:")
    )
    available_kib = int(line.split()[1])
    probe = {
        "host": host,
        "arch": arch,
        "python": platform.python_version(),
        "mem_available_kib": available_kib,
        "load_average": list(os.getloadavg()),
        "logical_cpus": os.cpu_count(),
    }
    print("ADMISSION", json.dumps(probe, sort_keys=True), flush=True)
    if host.split(".")[0] != "spark-0808" or arch != "aarch64":
        raise RuntimeError(f"Unexpected compute host or architecture: {host} {arch}")
    if available_kib < 6 * 1024 * 1024:
        raise RuntimeError("Spark has less than 6 GiB MemAvailable")
    return probe


def hardware(probe):
    import numpy
    import scipy

    probe.update(numpy=numpy.__version__, scipy=scipy.__version__)
    for pkg in ("torch", "mpmath", "flint"):
        try:
            probe[pkg] = importlib.metadata.version(pkg)
        except importlib.metadata.PackageNotFoundError:
            probe[pkg] = None
    try:
        status = subprocess.run(["nvidia-smi"], text=True, capture_output=True, timeout=12, check=False)
        probe["nvidia_smi"] = {
            "exit_code": status.returncode,
            "stdout": status.stdout,
            "stderr": status.stderr,
        }
        probe["cuda_driver_visible"] = "CUDA Version:" in status.stdout and status.returncode == 0
    except (FileNotFoundError, subprocess.TimeoutExpired) as exc:
        probe["nvidia_smi"] = str(exc)
        probe["cuda_driver_visible"] = False
    return probe


def serialize(payload):
    return (
        json.dumps(payload, sort_keys=True, allow_nan=False, separators=(",", ":"), default=lambda v: v.item())
        + "\n"
    ).encode()


def emit(filename, payload):
    raw = serialize(payload)
    encoded = base64.b64encode(zlib.compress(raw, level=9)).decode("ascii")
    size = 2048
    total = (len(encoded) + size - 1) // size
    for offset in range(0, len(encoded), size):
        print("DATA", filename, offset // size + 1, total, encoded[offset : offset + size], flush=True)
    digest = sha256(raw).hexdigest()
    print("HASH", filename, digest, flush=True)
    return digest


def main():
    started = time.monotonic()
    progress("admission", 0, of=1, unit="probe")
    probe = hardware(admission())
    print("HARDWARE", json.dumps(probe, sort_keys=True), flush=True)
    progress("admission", 1, of=1, unit="probe")

    from compat import ensure_kernels_compat

    ensure_kernels_compat()
    import e1_spark
    import e2_eikonal_3pm
    import eft_live

    max_workers = 3
    hashes = {}

    progress("e1_linear_pw", 0, of=len(e1_spark.linear_pw_alphas()), unit="alphas")
    e1_data = e1_spark.run(progress, max_workers=max_workers)
    hashes["e1_spark.json"] = emit("e1_spark.json", e1_data)

    progress("e2_eikonal", 0, of=len(e2_eikonal_3pm.alpha_ladder()), unit="energies")
    e2_data = e2_eikonal_3pm.run(progress, max_workers=max_workers)
    hashes["e2.json"] = emit("e2.json", e2_data)

    progress("eft", 0, of=1, unit="gate")
    sp_root = e1_data["species"]["horizons"]["100.5"]["root_gev_250"]
    eft_data = eft_live.run(species_ceiling_gev=sp_root)
    hashes["eft.json"] = emit("eft.json", eft_data)
    progress("eft", 1, of=1, unit="gate")

    progress("export", 0, of=1, unit="ledger")
    rss_self = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024 / 1e6
    rss_child = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss * 1024 / 1e6
    peak_rss_mb = max(rss_self, rss_child)
    if peak_rss_mb >= 3000.0:
        raise RuntimeError(f"Peak RSS {peak_rss_mb:.1f} MB exceeded 3000 MB shared-box ceiling")
    ledger = {
        "host": probe["host"],
        "arch": probe["arch"],
        "expId": os.environ.get(ENV_PREFIX + "_EXPERIMENT", "local"),
        "runId": os.environ.get(ENV_PREFIX + "_RUN_ID", "local"),
        "commit": os.environ.get(ENV_PREFIX + "_COMMIT", "local"),
        "wall_s": time.monotonic() - started,
        "peak_rss_mb": peak_rss_mb,
        "rss_self_mb": rss_self,
        "rss_children_mb": rss_child,
        "paid_usd": 0,
        "max_workers": max_workers,
        "sha256": hashes,
        "hardware": probe,
    }
    print("LEDGER", json.dumps(ledger, sort_keys=True, allow_nan=False), flush=True)
    progress("export", 1, of=1, unit="ledger")
    print("SUMMARY complete", flush=True)


if __name__ == "__main__":
    main()
