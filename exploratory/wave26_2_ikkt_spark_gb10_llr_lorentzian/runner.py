"""Registered Spark entry point. Stdlib admission precedes numerical imports."""
import argparse
import importlib.util
import json
import os
import platform
import shutil
import subprocess
import sys
from pathlib import Path


def record(label, value):
    print(label + " " + json.dumps(value, allow_nan=False, sort_keys=True), flush=True)


def progress(**fields):
    record("::" + chr(111) + chr(114) + chr(120) + "::", fields)


def admission(estimated_gb):
    mib = None
    for line in Path("/proc/meminfo").read_text().splitlines():
        if line.startswith("MemAvailable:"):
            mib = int(line.split()[1])
            break
    load1 = os.getloadavg()[0]
    minimum_kib = max(2.0, 2 * estimated_gb) * 1_000_000
    return {
        "load1": load1,
        "available_gb": None if mib is None else mib / 1_000_000,
        "minimum_gb": minimum_kib / 1_000_000,
        "admitted": load1 <= 14.0 and mib is not None and mib >= minimum_kib,
    }


def command(args, timeout=20):
    try:
        result = subprocess.run(args, text=True, capture_output=True, timeout=timeout)
        return {"code": result.returncode, "stdout": result.stdout[:3500].strip(),
                "stderr": result.stderr[-1500:].strip()}
    except FileNotFoundError:
        return {"code": None, "diagnostic": "executable not found"}
    except subprocess.TimeoutExpired:
        return {"code": None, "diagnostic": f"exceeded {timeout}s"}


STACK = {
    "numpy": "import numpy as p; print(p.__version__)",
    "scipy": "import scipy as p; print(p.__version__)",
    "torch": "import torch as p; print(p.__version__, p.version.cuda, p.cuda.is_available()); "
             "print(p.cuda.get_device_name(0), p.cuda.get_device_capability(0)) if p.cuda.is_available() else None",
    "cupy": "import cupy as p; print(p.__version__, p.cuda.runtime.getDeviceCount())",
    "jax": "import jax as p; print(p.__version__, p.devices())",
    "numba": "import numba as p; from numba import cuda; print(p.__version__, cuda.is_available())",
}


def probe(admitted):
    smi = ["nvidia-smi", "--query-gpu=name,driver_version,compute_cap,memory.total",
           "--format=csv,noheader"]
    results = {
        "system": platform.system(), "machine": platform.machine(),
        "hostname": platform.node(), "python": platform.python_version(),
        "nvidia_smi": command(smi, 8), "nvcc": command(["nvcc", "--version"], 8),
        "nvcc_standard_locations": [
            str(p) for p in Path("/usr/local").glob("cuda*/bin/nvcc") if p.is_file()
        ],
        "cxx": shutil.which("g++"),
    }
    if admitted:
        for module, code in STACK.items():
            results[module] = command([sys.executable, "-B", "-c", code])
    else:
        results["degraded_to_fast_probe"] = True
    return results


def spark_gpu():
    if importlib.util.find_spec("torch") is not None:
        try:
            import torch

            if torch.cuda.is_available():
                torch.set_float32_matmul_precision("highest")
                return "torch"
        except (ImportError, RuntimeError, OSError) as error:
            record("CUDA_STACK_ERROR", {"backend": "torch", "error": str(error)})
    if importlib.util.find_spec("cupy") is not None:
        try:
            import cupy

            if cupy.cuda.runtime.getDeviceCount():
                return "cupy"
        except (ImportError, RuntimeError, OSError) as error:
            record("CUDA_STACK_ERROR", {"backend": "cupy", "error": str(error)})
    return None


def benchmark(local):
    from kernel_vector import run

    device = None if local else spark_gpu()
    measured = []

    def tick(row):
        measured.append(row)
        fields = {"N": row["N"], "bits": row["bits"], "median_s": row["median_s"]}
        record("KERNEL_ROW", fields | {"backend": row["backend"]})
        progress(step=len(measured), row="kernel", m=fields)

    progress(phase="kernel", step=0, of=20 if device else 10, unit="cases")
    result = run(device=device, count=3, tick=tick)
    result["execution"] = "local_cpu_fallback" if local else "spark"
    result["machine"] = platform.machine()
    record("KERNEL_RESULT", result)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--local-cpu-benchmark", action="store_true")
    args = parser.parse_args()
    if args.local_cpu_benchmark:
        benchmark(local=True)
        return
    mode_path = Path(__file__).with_name("run_mode.json")
    mode = json.loads(mode_path.read_text())["mode"] if mode_path.exists() else "probe"
    progress(phase="admission", step=0, of=1, unit="check")
    gate = admission(1.0 if mode == "benchmark" else 0.25)
    record("ADMISSION", gate)
    progress(step=1, m={"load1": gate["load1"]})
    progress(phase="probe", step=0, of=1, unit="probe")
    result = probe(gate["admitted"])
    record("SPARK_PROBE", result)
    progress(step=1, m={"gpu_cli": int(result["nvidia_smi"]["code"] == 0)})
    if mode == "benchmark" and gate["admitted"]:
        benchmark(local=False)
    progress(spend=0)


if __name__ == "__main__":
    main()
