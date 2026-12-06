"""Guard a tracked single-process CPU workload on the designated Spark."""
import argparse
import json
import math
import os
from pathlib import Path
import platform
import resource
import socket
import subprocess

SPARK_HOST = "spark-0808"
THREAD_VARIABLES = (
    "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
    "TORCH_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS",
)


def available_kib(text):
    rows = [row.split() for row in text.splitlines() if row.split()[:1] == ["MemAvailable:"]]
    if len(rows) != 1 or len(rows[0]) != 3 or rows[0][2] != "kB":
        raise ValueError("Expected one MemAvailable field in kB")
    value = int(rows[0][1])
    if value < 0:
        raise ValueError("MemAvailable must be nonnegative")
    return value


def emit(**record):
    print(json.dumps(record, allow_nan=False), flush=True)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--estimated-peak-rss-mib", type=int, required=True)
    parser.add_argument("--threads", type=int, required=True)
    parser.add_argument("--max-load", type=float, help="Optional one-minute load ceiling for this job")
    parser.add_argument("command", nargs=argparse.REMAINDER)
    args = parser.parse_args(argv)
    command = args.command[1:] if args.command[:1] == ["--"] else args.command
    if args.estimated_peak_rss_mib <= 0 or not 1 <= args.threads <= 16 or not command:
        parser.error("Provide a positive peak RSS estimate, 1–16 threads, and a workload")
    if args.max_load is not None and not (math.isfinite(args.max_load) and args.max_load > 0):
        parser.error("--max-load must be finite and positive")

    host = socket.gethostname().split(".", 1)[0]
    if (host, platform.system(), platform.machine()) != (SPARK_HOST, "Linux", "aarch64"):
        emit(status="HOST_MISMATCH", host=host, expected_host=SPARK_HOST)
        return 2

    required = 2 * args.estimated_peak_rss_mib * 1024
    try:
        available = available_kib(Path("/proc/meminfo").read_text())
        one_minute_load = os.getloadavg()[0]
    except (OSError, ValueError) as error:
        emit(status="RESOURCE_CHECK_FAILED", host=host, reason=str(error))
        return 2

    admission = dict(host=host, available_kib=available, required_kib=required,
                     requested_threads=args.threads, one_minute_load=one_minute_load,
                     max_load_1m=args.max_load)
    if available < required:
        emit(status="MEMORY_BACKOFF", **admission)
        return 75
    if args.max_load is not None and one_minute_load > args.max_load:
        emit(status="LOAD_BACKOFF", **admission)
        return 75

    thread_env = os.environ | {variable: str(args.threads) for variable in THREAD_VARIABLES}
    emit(status="START", **admission)
    try:
        result = subprocess.run(command, env=thread_env, check=False)
    except OSError as error:
        emit(status="WORKLOAD_START_FAILED", host=host, reason=str(error))
        return 2

    # Linux reports the largest child's resident set, in KiB.
    peak_rss = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    emit(status="EXIT", host=host, child_returncode=result.returncode, peak_child_rss_kib=peak_rss)
    return result.returncode if result.returncode >= 0 else 128 - result.returncode


if __name__ == "__main__":
    raise SystemExit(main())
