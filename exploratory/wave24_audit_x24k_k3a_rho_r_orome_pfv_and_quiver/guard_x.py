"""In-process load gate and CPU ledger for audit X24K.

Every compute entry point calls `gate()` before its job and `ledger()` after
it. The gate backs off while the 1-minute load average exceeds 16, as the task
requires; the ledger appends user+system CPU seconds of this process to
outputs/compute_ledger.tsv.
"""

import os
import resource
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
LOAD_LIMIT = 16.0
THREAD_ENV = {"OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "2"}


def gate(limit=LOAD_LIMIT, pause=20.0, max_wait=14400.0):
    for key, value in THREAD_ENV.items():
        os.environ.setdefault(key, value)
    waited = 0.0
    while os.getloadavg()[0] > limit:
        if waited >= max_wait:
            raise RuntimeError("load stayed above the gate; job not started")
        time.sleep(pause)
        waited += pause
    return {"load_1min": round(os.getloadavg()[0], 2), "waited_s": waited}


def cpu_seconds():
    """User + system CPU of this process and of every child it has waited for."""
    total = 0.0
    for who in (resource.RUSAGE_SELF, resource.RUSAGE_CHILDREN):
        use = resource.getrusage(who)
        total += use.ru_utime + use.ru_stime
    return total


def ledger(job, started_cpu, started_wall, note=""):
    path = HERE / "outputs" / "compute_ledger.tsv"
    path.parent.mkdir(exist_ok=True)
    new = not path.exists()
    cpu = cpu_seconds() - started_cpu
    wall = time.time() - started_wall
    with path.open("a") as handle:
        if new:
            handle.write("job\tcpu_seconds\twall_seconds\tthreads\tnote\n")
        handle.write(f"{job}\t{cpu:.2f}\t{wall:.2f}\t1\t{note}\n")
    return cpu
