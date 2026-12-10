"""Spark runner for Wave 55 Track 1A Probe 2: full 100-cell grid + 20-cell N=32 stress test."""

import base64
import gc
import gzip
import hashlib
import json
import os
from pathlib import Path
import platform
import resource
import socket
import sys
import threading
import time

from independent_sl2cq import PROFILES, evaluate_cell, evaluate_classical

AREAS = [1024, 16384, 262144, 2097152, 8388608]
BASE_DEPTHS = [4, 8, 12, 16, 24]
STRESS_DEPTH = 32
STRESS_AREAS = [1024, 16384, 262144, 2097152, 8388608]


def progress(**fields):
    marker = bytes((111, 114, 120)).decode()
    print(f"::{marker}:: " + json.dumps(fields, sort_keys=True), flush=True)


def proc_kib(path, prefix):
    for line in Path(path).read_text().splitlines():
        if line.startswith(prefix + ":"):
            return int(line.split()[1])
    raise RuntimeError(f"missing {prefix} in {path}")


def run_grid(selected=None, on_step=lambda phase, step, total, m: None):
    if selected is None:
        grid = [(a, d, p) for a in AREAS for d in BASE_DEPTHS for p in PROFILES]
        grid.extend((a, STRESS_DEPTH, p) for a in STRESS_AREAS for p in PROFILES)
        depths = BASE_DEPTHS + [STRESS_DEPTH]
    else:
        grid = list(selected)
        depths = sorted({d for _, d, _ in grid})

    rows = []
    for idx, (area, depth, profile) in enumerate(grid, 1):
        row = evaluate_cell(area, depth, profile, include_full_n8=True)
        rows.append(row)
        on_step(
            "sweep",
            idx,
            len(grid),
            {
                "area": area,
                "depth": depth,
                "gf_fixed_gram": row["exchange"]["gf"]["fixed_gram_column"],
                "gf_edge_log10": row["exchange"]["gf"]["edge_block_log10"],
                "g_band_cross": row["spectral_bands"]["g"]["cross_spectral_band"],
            },
        )
        gc.collect()

    classical = evaluate_classical(depths)
    return {
        "areas": AREAS,
        "base_depths": BASE_DEPTHS,
        "stress_depth": STRESS_DEPTH,
        "stress_areas": STRESS_AREAS,
        "profiles": list(PROFILES),
        "rows": rows,
        "classical": classical,
    }


def emit_chunked_payload(payload):
    raw = json.dumps(payload, allow_nan=False, sort_keys=True, separators=(",", ":")).encode()
    packed = gzip.compress(raw, mtime=0)
    b64 = base64.b64encode(packed).decode("ascii")
    chunk_size = 1600
    chunks = [b64[i : i + chunk_size] for i in range(0, len(b64), chunk_size)]
    receipt = {
        "chunks": len(chunks),
        "raw_bytes": len(raw),
        "gzip_bytes": len(packed),
        "raw_sha256": hashlib.sha256(raw).hexdigest(),
        "gzip_sha256": hashlib.sha256(packed).hexdigest(),
    }
    for i, chunk in enumerate(chunks, 1):
        print(f"W55_PAYLOAD {i}/{len(chunks)} {chunk}", flush=True)
    print("W55_RECEIPT " + json.dumps(receipt, sort_keys=True), flush=True)


def main():
    host = socket.gethostname()
    if host != "spark-0808":
        raise RuntimeError(f"Spark production run requires spark-0808, got {host}")
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"):
        if os.environ.get(key) != "2":
            raise RuntimeError(f"{key} must be 2")

    min_avail_kib = 4 * 1024 * 1024
    max_rss_bytes = 2_500_000_000
    resource.setrlimit(resource.RLIMIT_AS, (max_rss_bytes, max_rss_bytes))

    avail0 = proc_kib("/proc/meminfo", "MemAvailable")
    if avail0 < min_avail_kib:
        raise RuntimeError(f"MemAvailable too low: {avail0} KiB")

    done = threading.Event()
    stats = {"mem_available_min_kib": avail0, "sampled_rss_max_kib": 0}

    def monitor():
        while not done.is_set():
            rss_kib = proc_kib("/proc/self/status", "VmRSS")
            avail_kib = proc_kib("/proc/meminfo", "MemAvailable")
            stats["sampled_rss_max_kib"] = max(stats["sampled_rss_max_kib"], rss_kib)
            stats["mem_available_min_kib"] = min(stats["mem_available_min_kib"], avail_kib)
            if rss_kib * 1024 > max_rss_bytes or avail_kib < min_avail_kib:
                print("W55_RESOURCE_GUARD_EXCEEDED", file=sys.stderr, flush=True)
                os._exit(2)
            done.wait(0.25)

    watcher = threading.Thread(target=monitor, daemon=True)
    watcher.start()

    total_cells = len(AREAS) * len(BASE_DEPTHS) * len(PROFILES) + len(STRESS_AREAS) * len(PROFILES)
    progress(
        plan=[
            {"phase": "sweep", "of": total_cells, "unit": "cells"},
            {"phase": "transport", "of": 1, "unit": "payload"},
        ]
    )

    t0 = time.monotonic()
    payload = run_grid(
        on_step=lambda phase, step, total, m: progress(phase=phase, step=step, of=total, m=m)
    )
    elapsed = round(time.monotonic() - t0, 3)

    progress(phase="transport", step=0, of=1)
    done.set()
    watcher.join()

    peak_rss_kib = int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    if peak_rss_kib * 1024 > max_rss_bytes:
        raise RuntimeError(f"peak RSS exceeded: {peak_rss_kib} KiB")

    payload["execution"] = {
        "host": host,
        "machine": platform.machine(),
        "workers": 1,
        "threads": 2,
        "paid_usd": 0,
        "elapsed_seconds": elapsed,
        "peak_rss_kib": peak_rss_kib,
        **stats,
    }
    emit_chunked_payload(payload)
    progress(phase="transport", step=1, of=1)
    print("W55_COMPLETE", flush=True)


if __name__ == "__main__":
    main()
