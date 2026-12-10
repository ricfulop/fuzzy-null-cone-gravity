"""Three-worker diagnostic sweep with a parent-plus-descendant RSS guard."""
import base64
from concurrent.futures import ProcessPoolExecutor
import hashlib
from itertools import product
import json
import multiprocessing
import os
from pathlib import Path
import platform
import signal
import threading
import time
import zlib

WORKERS = 3
RSS_KIB = 2_500_000
MIN_AVAILABLE_KIB = 4 * 1024 * 1024


def memory_kib():
    return int(next(line.split()[1] for line in Path("/proc/meminfo").read_text().splitlines()
                    if line.startswith("MemAvailable:")))


def process_tree(pid):
    directory = Path(f"/proc/{pid}")
    try:
        status = (directory / "status").read_text().splitlines()
    except (FileNotFoundError, ProcessLookupError):
        return 0
    rss = next((int(item.split()[1]) for item in status if item.startswith("VmRSS:")), 0)
    children = set()
    for child_file in (directory / "task").glob("*/children"):
        try:
            children.update(child_file.read_text().split())
        except (FileNotFoundError, ProcessLookupError):
            continue
    return rss + sum(process_tree(int(child)) for child in children)


def report(**record):
    prefix = "::" + "".join(chr(c) for c in (111, 114, 120)) + "::"
    print(prefix, json.dumps(record), flush=True)


def send(name, value):
    raw = (json.dumps(value, sort_keys=True, allow_nan=False, separators=(",", ":")) + "\n").encode()
    digest = hashlib.sha256(raw).hexdigest()
    payload = base64.b64encode(zlib.compress(raw, 9)).decode()
    chunks = [payload[i:i + 3000] for i in range(0, len(payload), 3000)]
    for i, chunk in enumerate(chunks):
        print(f"DATA {name} {i} {len(chunks)} {chunk}", flush=True)
    print(f"HASH {name} {digest}", flush=True)
    return {"sha256": digest, "bytes": len(raw), "chunks": len(chunks)}


def main():
    start = time.monotonic()
    report(phase="admission", step=0)
    available = memory_kib()
    print("ADMISSION", json.dumps({"MemAvailable_KiB": available, "workers": WORKERS}), flush=True)
    if available < MIN_AVAILABLE_KIB:
        raise RuntimeError("Spark has less than 4 GiB available")
    stop = threading.Event()
    peak = [0]

    def watch():
        while not stop.is_set():
            rss = process_tree(os.getpid())
            peak[0] = max(rss, peak[0])
            if rss > RSS_KIB:
                print(f"RSS guard exceeded: {rss} KiB", flush=True)
                os.killpg(os.getpgrp(), signal.SIGTERM)
                return
            stop.wait(0.05)

    from flow import box_point
    import numpy
    import scipy

    report(phase="admission", step=1, of=1)
    offsets = list(product(range(-3, 4), repeat=3))
    offsets.sort(key=lambda row: (max(map(abs, row)) > 2, row))
    rows = []
    # Spawn before the watchdog is started. The monitored process group is the
    # run's own group, and workers inherit the caps from the shell.
    with ProcessPoolExecutor(max_workers=WORKERS, mp_context=multiprocessing.get_context("spawn")) as pool:
        futures = [pool.submit(box_point, row) for row in offsets]
        monitor = threading.Thread(target=watch, daemon=True)
        monitor.start()
        for i, future in enumerate(futures, 1):
            rows.append(future.result())
            if i == 125 or i % 20 == 0 or i == len(offsets):
                report(phase="boxes", step=i, of=len(offsets), m={"points": i})
    stop.set()
    monitor.join()
    report(phase="transport", step=0, of=1)
    grids = {"2": rows[:125], "3": sorted(rows, key=lambda row: row["offsets"])}
    files = {"spark_boxes.json": send("spark_boxes.json", grids)}
    ledger = {
        "MemAvailable_KiB": available, "peak_sampled_tree_RSS_KiB": peak[0], "workers": WORKERS,
        "thread_caps": {key: os.environ[key] for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS")},
        "host": platform.node(), "architecture": platform.machine(), "python": platform.python_version(),
        "numpy": numpy.__version__, "scipy": scipy.__version__,
        "elapsed_s": time.monotonic() - start, "paid_usd": 0, "files": files,
    }
    print("LEDGER", json.dumps(ledger, sort_keys=True), flush=True)
    report(phase="transport", step=1, of=1)
    print("SUMMARY complete", flush=True)


if __name__ == "__main__":
    main()
