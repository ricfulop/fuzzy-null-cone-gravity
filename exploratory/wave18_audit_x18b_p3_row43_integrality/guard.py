"""Run one local command under the Wave 18 caps and load guard."""
import os
import subprocess
import sys
import time


def guarded(command, **kwargs):
    env = {**os.environ, "OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "2",
           "TORCH_NUM_THREADS": "4", "ELAN_OFFLINE": "1", "PYTHONDONTWRITEBYTECODE": "1"}
    while (load := os.getloadavg()[0]) > 24:
        print(f"Waiting for local load (one minute {load:.2f})", file=sys.stderr, flush=True)
        time.sleep(30)
    print(f"Start at load {load:.2f}: {command[0]}", file=sys.stderr, flush=True)
    return subprocess.run(command, env=env, **kwargs)


if __name__ == "__main__":
    sys.exit(guarded(sys.argv[1:]).returncode)
