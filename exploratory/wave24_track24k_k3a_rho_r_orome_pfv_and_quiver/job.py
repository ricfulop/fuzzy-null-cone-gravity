"""Wait for local load, then run one bounded job with inherited thread caps."""

import fcntl
import json
import os
from pathlib import Path
import resource
import signal
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parent
THREADS = {
    "OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2",
    "MKL_NUM_THREADS": "2", "TORCH_NUM_THREADS": "4", "ELAN_OFFLINE": "1",
    "PYTHONDONTWRITEBYTECODE": "1", "MPLCONFIGDIR": str(ROOT / "scratch" / "mpl"),
}


def main(label, command):
    scratch = ROOT / "scratch"
    scratch.mkdir(exist_ok=True)
    with (scratch / "job.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        return run_locked(label,command,scratch)


def run_locked(label, command, scratch):
    load = os.getloadavg()[0]
    while load > 16:
        print(f"{label}: load {load:.2f}; waiting for <= 16", flush=True)
        time.sleep(15)
        load = os.getloadavg()[0]
    print(f"{label}: starting at load {load:.2f}", flush=True)
    # At two threads, 15 minutes of wall time caps the job at 30 core-minutes.
    start = time.monotonic()
    with subprocess.Popen(command, cwd=ROOT, env=os.environ | THREADS,
                          start_new_session=True) as process:
        try:
            exit_code=process.wait(timeout=895)
        except subprocess.TimeoutExpired:
            os.killpg(process.pid,signal.SIGKILL)
            process.wait()
            exit_code=124
    usage = resource.getrusage(resource.RUSAGE_CHILDREN)
    row = {"job": label, "start_load": load, "elapsed_seconds": time.monotonic() - start,
           "cpu_seconds": usage.ru_utime + usage.ru_stime, "exit_code": exit_code}
    with (scratch / "jobs.jsonl").open("a") as log:
        log.write(json.dumps(row, allow_nan=False) + "\n")
    return exit_code


if __name__ == "__main__":
    sys.exit(main(sys.argv[1], sys.argv[2:]))
