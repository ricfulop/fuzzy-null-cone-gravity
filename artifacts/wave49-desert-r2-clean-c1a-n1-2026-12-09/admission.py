"""Standard-library preflight for the shared Spark host."""
import json
import os
from pathlib import Path
import platform
import subprocess


def probe():
    mem = {}
    for line in Path("/proc/meminfo").read_text().splitlines():
        key, _, value = line.partition(":")
        if key in {"MemTotal", "MemAvailable"}:
            mem[key] = int(value.split()[0]) * 1024
    load = os.getloadavg()
    cpus = len(os.sched_getaffinity(0))
    host = platform.node()
    if host.split(".")[0] != "spark-0808" or platform.machine() != "aarch64":
        raise RuntimeError(f"Unexpected compute target: {host} {platform.machine()}")
    if mem["MemAvailable"] < 6 * 1024 ** 3 or load[0] > cpus:
        raise RuntimeError(f"Shared host admission denied: {mem['MemAvailable']} bytes free, {load[0]} load/{cpus} CPUs")
    try:
        gpu = subprocess.run(["nvidia-smi", "--query-gpu=name", "--format=csv,noheader"],
                             capture_output=True, text=True, timeout=8, check=False)
        gpu_names = gpu.stdout.strip().splitlines()
    except (OSError, subprocess.TimeoutExpired):
        gpu_names = []
    import numpy
    import scipy
    return {"hostname": host, "architecture": platform.machine(), "system": platform.system(),
            "available_bytes": mem["MemAvailable"], "total_bytes": mem["MemTotal"],
            "load": load, "available_cpus": cpus, "gpu_names": gpu_names,
            "python": platform.python_version(), "numpy": numpy.__version__, "scipy": scipy.__version__,
            "thread_caps": {name: int(os.environ[name]) for name in (
                "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"
            )}, "cuda_visible_devices": os.environ["CUDA_VISIBLE_DEVICES"]}


if __name__ == "__main__":
    print(json.dumps(probe(), allow_nan=False), flush=True)
