"""Run one metered job: in-process load check, budget check, 30 core-minute RLIMIT_CPU, ledger row.

Usage: python3 meter.py <part> <job-name> <command...>
Child CPU (user + system, all threads and descendants) is charged to the job.
"""
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import time

import common as c

LEDGER = c.ROOT / "cpu_ledger.json"
PART_CAPS = {"probe2": c.PROBE2_S}


def _cpu_children():
    used = resource.getrusage(resource.RUSAGE_CHILDREN)
    return used.ru_utime + used.ru_stime


def _limit():
    resource.setrlimit(resource.RLIMIT_CPU, (c.JOB_CAP_S, c.JOB_CAP_S + 5))
    os.setsid()


def load_rows():
    if LEDGER.exists():
        return json.loads(LEDGER.read_text())["jobs"]
    return []


def save(rows):
    total = round(sum(r["core_seconds"] for r in rows), 6)
    by_part = {}
    for r in rows:
        by_part[r["part"]] = round(by_part.get(r["part"], 0) + r["core_seconds"], 6)
    LEDGER.write_text(c.dumps({
        "budget_core_seconds": c.BUDGET_S, "probe2_cap_core_seconds": c.PROBE2_S,
        "job_cap_core_seconds": c.JOB_CAP_S, "load_limit_1m": c.LOAD_LIMIT,
        "threads_max": 2, "total_core_seconds": total, "by_part": dict(sorted(by_part.items())),
        "unmetered_note": ("Interactive git/cat/grep commands, the pre-ledger python-flint import "
                           "check and sub-second interactive sanity checks of edited helpers "
                           "(< 10 core-seconds in all, estimated) are not metered."),
        "jobs": rows}))


def run(part, name, command, cwd=None, stdout=None):
    """Run one job; stdout (an open binary file) captures the child's output when given."""
    load, waited = c.wait_load()
    rows = load_rows()
    spent = sum(r["core_seconds"] for r in rows)
    part_spent = sum(r["core_seconds"] for r in rows if r["part"] == part)
    if spent >= c.BUDGET_S or part_spent >= PART_CAPS.get(part, c.BUDGET_S):
        raise RuntimeError("CPU budget exhausted")
    env = dict(os.environ, **c.THREAD_ENV)
    before = _cpu_children()
    t0 = time.monotonic()
    started = time.strftime("%Y-%m-%dT%H:%M:%S%z")
    proc = subprocess.Popen(command, cwd=cwd or c.ROOT, env=env, preexec_fn=_limit,
                            stdout=stdout, stderr=subprocess.STDOUT if stdout else None)
    code = proc.wait()
    used = _cpu_children() - before
    rows.append({"job": name, "part": part, "command": [str(x) for x in command],
                 "started": started, "load_1m_at_start": load, "load_wait_seconds": waited,
                 "core_seconds": round(used, 6), "wall_seconds": round(time.monotonic() - t0, 6),
                 "exit": code})
    save(rows)
    return code


if __name__ == "__main__":
    sys.exit(run(sys.argv[1], sys.argv[2], sys.argv[3:]))
