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


def current_admission(phase, estimated_gb):
    gate = admission(estimated_gb)
    record("STAGE_ADMISSION", {"stage": phase, **gate})
    return gate["admitted"]


def physics(local, selected=None):
    # Keep the diagnostics independent so a phase failure cannot erase the
    # Lorentzian controls or accidentally qualify density comparisons.
    from density import Budget, archived_refinement, run as run_density
    from lorentzian import run as run_lorentzian

    emit = lambda phase, step: progress(phase=phase, step=step, of=1, unit="test")
    if selected in (None, "lorentzian") and (local or current_admission("lorentzian", 0.5)):
        emit("lorentzian", 0)
        record("LORENTZIAN_RESULT", run_lorentzian())
        emit("lorentzian", 1)
    if selected not in (None, "phase") or not (local or current_admission("refinement", 0.75)):
        return
    emit("refinement", 0)
    checkpoints = Path(__file__).with_name("p12_checkpoints")
    try:
        report = archived_refinement(checkpoints, boundary_only=local)
    except ValueError as error:
        if local:
            raise
        report = archived_refinement(checkpoints, boundary_only=True)
        report["replay_diagnostic"] = str(error)
    record("REFINEMENT_RESULT", report)
    emit("refinement", 1)
    if local or current_admission("density", 0.75):
        emit("density", 0)
        # Keep the fallback a bounded exploratory method check. The tracked
        # configuration uses the larger default budget with block stability.
        budget = Budget(4, 24, 12, 64, 8, 4) if local else None
        result = run_density(qualification=report, allow_exploratory=True, budget=budget)
        record("DENSITY_RESULT", result)
        emit("density", 1)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--local-cpu-benchmark", action="store_true")
    parser.add_argument("--local-cpu-physics", choices=("lorentzian", "phase"))
    args = parser.parse_args()
    if args.local_cpu_benchmark:
        benchmark(local=True)
        return
    if args.local_cpu_physics:
        physics(local=True, selected=args.local_cpu_physics)
        return
    mode_path = Path(__file__).with_name("run_mode.json")
    mode = json.loads(mode_path.read_text())["mode"] if mode_path.exists() else "probe"
    progress(phase="admission", step=0, of=1, unit="check")
    gate = admission(1.0 if mode in ("benchmark", "combined") else 0.75)
    record("ADMISSION", gate)
    progress(step=1, m={"load1": gate["load1"]})
    if mode == "science" and gate["admitted"]:
        physics(local=False)
        progress(spend=0)
        return
    progress(phase="probe", step=0, of=1, unit="probe")
    result = probe(gate["admitted"])
    record("SPARK_PROBE", result)
    progress(step=1, m={"gpu_cli": int(result["nvidia_smi"]["code"] == 0)})
    if mode in ("benchmark", "combined") and gate["admitted"] and current_admission("kernel", 1.0):
        benchmark(local=False)
    if mode == "combined" and gate["admitted"]:
        physics(local=False)
    progress(spend=0)


if __name__ == "__main__":
    main()
