"""Run one bounded local job and append measured parent-plus-child CPU use."""
import datetime as dt
import os
from pathlib import Path
import resource
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parent
LIMIT = 840


def main():
    label, folder, *command = sys.argv[1:]
    env = dict(os.environ, OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2",
               MKL_NUM_THREADS="2", TORCH_NUM_THREADS="4", ELAN_OFFLINE="1",
               PYTHONDONTWRITEBYTECODE="1")
    initial = load = os.getloadavg()[0]
    waiting = time.monotonic()
    while load > 16:
        time.sleep(5)
        load = os.getloadavg()[0]
    delay = time.monotonic() - waiting
    started = dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    wall = time.monotonic()
    cpu = time.process_time()
    try:
        status = subprocess.run(command, cwd=folder, env=env, timeout=LIMIT).returncode
    except subprocess.TimeoutExpired:
        status = 124
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    elapsed_cpu = (after.ru_utime + after.ru_stime - before.ru_utime - before.ru_stime
                   + time.process_time() - cpu)
    elapsed_wall = time.monotonic() - wall
    ledger = ROOT / "cpu_ledger.tsv"
    with ledger.open("a") as handle:
        if handle.tell() == 0:
            handle.write("job\tutc\tload_initial\tload_start\twait_s\twall_s\tcpu_s\texit\n")
        handle.write(f"{label}\t{started}\t{initial:.2f}\t{load:.2f}\t{delay:.2f}\t"
                     f"{elapsed_wall:.3f}\t{elapsed_cpu:.3f}\t{status}\n")
    return status


if __name__ == "__main__":
    sys.exit(main())
