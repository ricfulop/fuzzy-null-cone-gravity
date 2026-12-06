"""Run bounded local verification, with the load guard inside this process."""

import fcntl
import json
import os
import resource
import subprocess
import sys
import tempfile
import time
from pathlib import Path


def main():
    if len(sys.argv) < 3:
        raise SystemExit("usage: local_job.py LEDGER COMMAND [ARGS...]")
    ledger, command = Path(sys.argv[1]), sys.argv[2:]
    lock = Path(tempfile.gettempdir()) / "wave24g_local.lock"
    with lock.open("w") as handle:
        try:
            fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise SystemExit(75) from None
        load = os.getloadavg()[0]
        if load > 16:
            print(f"Back off: 1-minute load {load:.3f} exceeds 16", file=sys.stderr)
            raise SystemExit(75)
        used = (sum(json.loads(line)["cpu_s"] for line in ledger.read_text().splitlines())
                if ledger.exists() else 0)
        remaining_s = 7200 - used
        if remaining_s <= 0:
            raise SystemExit("Stage 1 CPU budget exhausted")
        before = time.monotonic()
        env = {**os.environ, "OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2",
               "MKL_NUM_THREADS": "2", "TORCH_NUM_THREADS": "4", "ELAN_OFFLINE": "1",
               "PYTHONDONTWRITEBYTECODE": "1"}
        code = 124
        try:
            # Two threads × 900 wall seconds = 30 core-minutes.
            code = subprocess.run(command, env=env, timeout=min(900, remaining_s/2),
                                  check=False).returncode
        finally:
            usage = resource.getrusage(resource.RUSAGE_CHILDREN)
            with ledger.open("a") as file:
                print(json.dumps({"job": Path(command[0]).name, "load1": load, "rc": code,
                                  "wall_s": time.monotonic()-before,
                                  "cpu_s": usage.ru_utime+usage.ru_stime}, allow_nan=False),
                      file=file)
    raise SystemExit(code)


if __name__ == "__main__":
    main()
