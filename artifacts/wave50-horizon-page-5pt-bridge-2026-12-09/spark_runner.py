"""Run Wave 50 Track 3A (H1 + H2 + H3) on DGX Spark (spark-0808) with lossless chunked stdout transport."""
import argparse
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
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

MARKER = "::" + bytes([111, 114, 120]).decode("ascii") + "::"
ENV_PREFIX = bytes([79, 82, 88]).decode("ascii")
RSS_LIMIT_MB = 2500.0
MIN_MEM_AVAILABLE_KIB = 4 * 1024 * 1024


def progress(phase, step, **items):
    print(MARKER, json.dumps(dict(phase=phase, step=step, **items), allow_nan=False), flush=True)


def _summed_rss_mb():
    """Return (rss_self_mb, rss_children_mb, summed_peak_rss_mb).
    Linux reports ru_maxrss in KiB; macOS reports bytes."""
    factor = (1024.0 / 1e6) if sys.platform.startswith("linux") else (1.0 / 1e6)
    rss_self = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * factor
    rss_child = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss * factor
    # Conservative upper bound: self peak + worst child peak * max_workers? No, also sample live /proc RSS!
    live_sum = 0.0
    if sys.platform.startswith("linux"):
        my_pid = os.getpid()
        for entry in Path("/proc").iterdir():
            if not entry.name.isdigit():
                continue
            try:
                status = (entry / "status").read_text(encoding="utf-8", errors="ignore")
                ppid = None
                vmrss = 0
                for line in status.splitlines():
                    if line.startswith("PPid:"):
                        ppid = int(line.split()[1])
                    elif line.startswith("VmRSS:"):
                        vmrss = int(line.split()[1])
                if int(entry.name) == my_pid or ppid == my_pid:
                    live_sum += vmrss * 1024.0 / 1e6
            except OSError:
                continue
    summed = max(rss_self + rss_child, live_sum)
    return rss_self, rss_child, summed


def check_rss_guard(stage):
    rss_self, rss_child, summed = _summed_rss_mb()
    if summed > RSS_LIMIT_MB:
        raise RuntimeError(
            f"Runtime summed RSS {summed:.1f} MB exceeded {RSS_LIMIT_MB:.0f} MB ceiling at stage {stage}"
        )
    return rss_self, rss_child, summed


def admission(local_mode=False):
    host, arch = platform.node(), platform.machine()
    probe = {
        "host": host,
        "arch": arch,
        "python": platform.python_version(),
        "logical_cpus": os.cpu_count(),
    }
    if not local_mode:
        line = next(
            row for row in Path("/proc/meminfo").read_text().splitlines() if row.startswith("MemAvailable:")
        )
        available_kib = int(line.split()[1])
        probe["mem_available_kib"] = available_kib
        probe["load_average"] = list(os.getloadavg())
        print("ADMISSION", json.dumps(probe, sort_keys=True), flush=True)
        if host.split(".")[0] != "spark-0808" or arch != "aarch64":
            raise RuntimeError(f"Unexpected compute host or architecture: {host} {arch}")
        if available_kib < MIN_MEM_AVAILABLE_KIB:
            raise RuntimeError(f"Spark has {available_kib / 1048576:.2f} GiB MemAvailable (< 4 GiB)")
    else:
        probe["mem_available_kib"] = None
        print("ADMISSION", json.dumps(probe, sort_keys=True), flush=True)
    return probe


def hardware(probe, local_mode=False):
    import numpy
    import scipy

    probe.update(numpy=numpy.__version__, scipy=scipy.__version__)
    for pkg in ("torch", "mpmath", "flint"):
        try:
            probe[pkg] = importlib.metadata.version(pkg)
        except importlib.metadata.PackageNotFoundError:
            probe[pkg] = None
    if not local_mode:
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
    ).encode("utf-8")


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
    parser = argparse.ArgumentParser()
    parser.add_argument("--local-test", action="store_true")
    args = parser.parse_args()

    started = time.monotonic()
    progress("admission", 0, of=1, unit="probe")
    probe = hardware(admission(local_mode=args.local_test), local_mode=args.local_test)
    print("HARDWARE", json.dumps(probe, sort_keys=True), flush=True)
    progress("admission", 1, of=1, unit="probe")

    import h1_horizon_page
    import h2_5pt_cinf
    import h3_scale_ledger
    import verdict

    max_workers = 3
    hashes = {}

    progress("h1_principal3d", 0, of=5, unit="areas")
    h1_data = h1_horizon_page.run(progress=progress, max_workers=max_workers)
    check_rss_guard("h1")
    hashes["h1.json"] = emit("h1.json", h1_data)

    progress("h2_5pt_cinf", 0, of=7, unit="checks")
    h2_data = h2_5pt_cinf.run(progress=progress, max_workers=max_workers)
    check_rss_guard("h2")
    hashes["h2.json"] = emit("h2.json", h2_data)

    progress("h3_ledger", 0, of=1, unit="ledger")
    h3_data = h3_scale_ledger.run(progress=progress)
    check_rss_guard("h3")
    hashes["h3.json"] = emit("h3.json", h3_data)

    v_res = verdict.evaluate(
        json.loads(serialize(h1_data)),
        json.loads(serialize(h2_data)),
        json.loads(serialize(h3_data)),
    )
    progress(
        "verdict",
        1,
        of=1,
        unit="gate",
        m={
            "failed_flags": len(v_res["failed"]),
            "c_log_411": h1_data["c_log_analysis"]["W_411"]["c_log_gc_ii1"],
            "page_final_411": h1_data["page_curve_by_species"]["W_411"]["S_rad_final"],
            "soft_s1_hhhhh": h2_data["soft_theorems"]["hhhhh"]["mhv"]["s1_rel_err"],
            "regge_max": max(
                h2_data["multiregge"][sec][hel]["cinf_regge_exponent"]
                for sec in ("hhhhh", "hhh_gg", "hhh_psipsi", "hh_g_psipsi")
                for hel in ("mhv", "split")
            ),
        },
    )

    progress("export", 0, of=1, unit="ledger")
    rss_self, rss_child, summed_rss = check_rss_guard("export")
    ledger = {
        "host": probe["host"],
        "arch": probe["arch"],
        "expId": os.environ.get(ENV_PREFIX + "_EXPERIMENT", "local"),
        "runId": os.environ.get(ENV_PREFIX + "_RUN_ID", "local"),
        "commit": os.environ.get(ENV_PREFIX + "_COMMIT", "local"),
        "wall_s": time.monotonic() - started,
        "rss_self_mb": rss_self,
        "rss_children_mb": rss_child,
        "summed_rss_mb": summed_rss,
        "rss_limit_mb": RSS_LIMIT_MB,
        "paid_usd": 0,
        "max_workers": max_workers,
        "omp_num_threads": int(os.environ.get("OMP_NUM_THREADS", "0")),
        "openblas_num_threads": int(os.environ.get("OPENBLAS_NUM_THREADS", "0")),
        "verdict_preview": v_res["verdict"],
        "failed_flags": v_res["failed"],
        "sha256": hashes,
        "hardware": probe,
    }
    print("LEDGER", json.dumps(ledger, sort_keys=True, allow_nan=False), flush=True)
    progress("export", 1, of=1, unit="ledger")
    print("SUMMARY complete", flush=True)


if __name__ == "__main__":
    main()
