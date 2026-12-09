"""Compute on Spark and transport compact strict JSON through the run log."""
import base64
from hashlib import sha256
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import resource
import subprocess
import sys
import time
import zlib

HERE = Path(__file__).resolve().parent
MARKER = "::"+bytes([111,114,120]).decode()+"::"
ENV = bytes([79,82,88]).decode()


def progress(phase, step, **items):
    print(MARKER, json.dumps(dict(phase=phase, step=step, **items), allow_nan=False))


def admission():
    host, arch = platform.node(), platform.machine()
    line = next(row for row in Path("/proc/meminfo").read_text().splitlines()
                if row.startswith("MemAvailable:"))
    available_kib = int(line.split()[1])
    probe = dict(host=host, arch=arch, python=platform.python_version(), mem_available_kib=available_kib,
                 load_average=os.getloadavg(), logical_cpus=os.cpu_count())
    print("ADMISSION", json.dumps(probe, sort_keys=True))
    if host.split(".")[0] != "spark-0808" or arch != "aarch64":
        raise RuntimeError(f"unexpected compute host or architecture: {host} {arch}")
    if available_kib < 6*1024**2:
        raise RuntimeError("Spark has less than 6 GiB MemAvailable")
    resource.setrlimit(resource.RLIMIT_AS, (4_000_000_000, 4_000_000_000))
    return probe


def hardware(probe):
    import numpy
    import scipy

    probe.update(numpy=numpy.__version__, scipy=scipy.__version__)
    try:
        probe["torch"] = importlib.metadata.version("torch")
    except importlib.metadata.PackageNotFoundError:
        probe["torch"] = None
    try:
        status = subprocess.run(["nvidia-smi"], text=True, capture_output=True, timeout=12, check=False)
        probe["nvidia_smi"] = dict(exit_code=status.returncode, stdout=status.stdout, stderr=status.stderr)
        # Driver capability only. No torch CUDA context or GPU allocation is needed.
        probe["cuda_driver_visible"] = "CUDA Version:" in status.stdout and status.returncode == 0
    except (FileNotFoundError, subprocess.TimeoutExpired) as exc:
        probe["nvidia_smi"] = str(exc)
        probe["cuda_driver_visible"] = False
    return probe


def serialize(payload):
    return (json.dumps(payload, sort_keys=True, allow_nan=False, separators=(",", ":"),
                       default=lambda v: v.item())+"\n").encode()


def emit(filename, payload):
    raw = serialize(payload)
    encoded = base64.b64encode(zlib.compress(raw, level=9)).decode("ascii")
    size = 2048
    total = (len(encoded)+size-1)//size
    for offset in range(0,len(encoded),size):
        print("DATA",filename,offset//size+1,total,encoded[offset:offset+size])
    digest = sha256(raw).hexdigest()
    print("HASH",filename,digest)
    return digest


def main():
    started = time.monotonic()
    progress("admission", 0, of=1, unit="probe")
    probe = hardware(admission())
    print("HARDWARE",json.dumps(probe,sort_keys=True))
    progress("admission", 1, of=1, unit="probe")
    from compat import optional_mpmath
    optional_mpmath()
    import eikonal
    import eft
    import horizon

    progress("eikonal",0,of=len(eikonal.alpha_ladder()),unit="energies")
    hashes = {"eikonal.json": emit("eikonal.json", eikonal.run(progress))}
    progress("principal_series",0,of=7,unit="areas")
    hashes["horizon.json"] = emit("horizon.json", horizon.run(progress))
    progress("eft",0,of=1,unit="gate")
    hashes["eft.json"] = emit("eft.json", eft.run())
    progress("eft",1,of=1,unit="gate")
    progress("export",0,of=1,unit="ledger")
    rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024/1e6
    ledger = dict(host=probe["host"], arch=probe["arch"], expId=os.environ[ENV+"_EXPERIMENT"],
                  runId=os.environ[ENV+"_RUN_ID"], commit=os.environ[ENV+"_COMMIT"],
                  wall_s=time.monotonic()-started, peak_rss_mb=rss_mb, paid_usd=0,
                  sha256=hashes, hardware=probe)
    if rss_mb >= 4000:
        raise RuntimeError("RSS exceeds resource contract")
    print("LEDGER", json.dumps(ledger, sort_keys=True, allow_nan=False))
    progress("export",1,of=1,unit="ledger")
    print("SUMMARY complete")


if __name__ == "__main__":
    main()
