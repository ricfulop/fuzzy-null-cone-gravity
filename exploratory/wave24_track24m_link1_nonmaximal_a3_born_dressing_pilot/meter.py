"""Run one metered job. Child CPU is charged to its parent job."""
import json
import os
from pathlib import Path
import resource
import signal
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parent
LEDGER = ROOT / "cpu_ledger.json"
LIMITS = {"B": 7200, "C": 900, "reserve": 1800}


def wait_load():
    while os.getloadavg()[0] > 16:
        time.sleep(10)
    return round(os.getloadavg()[0], 3)


def cpu(which):
    used = resource.getrusage(which)
    return used.ru_utime + used.ru_stime


def run(part, name, command):
    load = wait_load()
    rows = json.loads(LEDGER.read_text()) if LEDGER.exists() else []
    remaining = LIMITS[part] - sum(r["core_seconds"] for r in rows if r["part"] == part)
    overall = 9000 - sum(r["core_seconds"] for r in rows)
    # At most two worker threads. The wall deadline is conservative for this CPU cap.
    deadline = min(remaining, overall, 1800) / 2
    if deadline < 1:
        raise RuntimeError("CPU budget exhausted")
    env = dict(os.environ, OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2",
               TORCH_NUM_THREADS="4", ELAN_OFFLINE="1", PYTHONDONTWRITEBYTECODE="1")
    before = cpu(resource.RUSAGE_SELF), cpu(resource.RUSAGE_CHILDREN)
    t0 = time.monotonic()
    process = subprocess.Popen(command, cwd=ROOT, env=env, start_new_session=True)
    try:
        code = process.wait(timeout=deadline)
    except BaseException:
        os.killpg(process.pid, signal.SIGKILL)
        code = process.wait()
        raise
    finally:
        parent = cpu(resource.RUSAGE_SELF) - before[0]
        child = cpu(resource.RUSAGE_CHILDREN) - before[1]
        rows.append({"job": name, "part": part, "command": command, "load_1m": load,
                     "parent_cpu_seconds": round(parent, 6), "job_and_descendants_cpu_seconds": round(child, 6),
                     "core_seconds": round(parent + child, 6), "exit": code,
                     "wall_seconds": round(time.monotonic() - t0, 6)})
        LEDGER.write_text(json.dumps(rows, indent=2, allow_nan=False) + "\n")
    return code


if __name__ == "__main__":
    sys.exit(run(sys.argv[1], sys.argv[2], sys.argv[3:]))
