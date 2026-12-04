"""Run one serial, load-gated local job with a conservative core-time ceiling."""
import os
import resource
import sys
import time
from pathlib import Path

if __name__ == "__main__":
    next_notice = 0
    while True:
        load = os.getloadavg()[0]
        if load <= 16:
            break
        if time.monotonic() >= next_notice:
            print(f"Waiting for load <= 16 (current {load:.2f})", flush=True)
            next_notice = time.monotonic() + 25
        time.sleep(5)
    print(f"Starting {sys.argv[1]} at load {load:.2f}", flush=True)
    os.environ.update(OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2",
                      MKL_NUM_THREADS="2", TORCH_NUM_THREADS="4", VECLIB_MAXIMUM_THREADS="2",
                      ELAN_OFFLINE="1", PYTHONDONTWRITEBYTECODE="1",
                      MPLCONFIGDIR=str(Path.cwd() / ".mpl-cache"))
    # Aggregate process CPU time is capped at 15 core-minutes.
    resource.setrlimit(resource.RLIMIT_CPU, (880, 900))
    os.execv(sys.executable, [sys.executable, "-B", *sys.argv[1:]])
