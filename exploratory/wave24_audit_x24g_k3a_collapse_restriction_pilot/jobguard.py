"""One light-load job: in-process load check, CPU rlimit, ledger row.

Rules (task file): one compute process at a time, at most 2 BLAS threads, no job
over 30 core-minutes, and back off while the 1-minute load exceeds 16, read in
this process before each job.

Command line: python -I jobguard.py LEDGER LABEL CWD -- cmd args...
"""

import os
import resource
import subprocess
import sys
import time
from pathlib import Path

LOAD_CAP = 16.0
JOB_CAP_CPU_S = 30 * 60
ENV = {"OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "2",
       "TORCH_NUM_THREADS": "4", "ELAN_OFFLINE": "1", "PYTHONDONTWRITEBYTECODE": "1"}
HEADER = "job\tstart_utc\tload_1min_at_launch\twaited_s\tcpu_s\twall_s\texit\tover_cap\n"


def wait_for_light_load(log=None):
    waited = 0
    while True:
        load = os.getloadavg()[0]  # one reading decides launch and is the value logged
        if load <= LOAD_CAP:
            return load, waited
        if log is not None and waited % 600 == 0:
            log.write(f"# waiting: load {load:.2f} > {LOAD_CAP}\n")
            log.flush()
        time.sleep(30)
        waited += 30


def limit_cpu():
    resource.setrlimit(resource.RLIMIT_CPU, (JOB_CAP_CPU_S, JOB_CAP_CPU_S))


def children_cpu():
    kids = resource.getrusage(resource.RUSAGE_CHILDREN)
    return kids.ru_utime + kids.ru_stime


def job(ledger, label, cmd, cwd, capture=True):
    """Run cmd once under the rules; append a ledger row; return (proc, cpu_s, load)."""
    load, waited = wait_for_light_load()
    c0, w0 = children_cpu(), time.time()
    start = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    proc = subprocess.run(cmd, cwd=cwd, env={**os.environ, **ENV}, capture_output=capture, text=True,
                          preexec_fn=limit_cpu)
    cpu, wall = children_cpu() - c0, time.time() - w0
    path = Path(ledger)
    if not path.exists():
        path.write_text(HEADER)
    with path.open("a") as handle:
        handle.write(f"{label}\t{start}\t{load:.2f}\t{waited}\t{cpu:.2f}\t{wall:.2f}\t{proc.returncode}\t"
                     f"{'YES' if cpu >= JOB_CAP_CPU_S else 'no'}\n")
    return proc, round(cpu, 2), round(load, 2)


if __name__ == "__main__":
    ledger, label, cwd = sys.argv[1], sys.argv[2], sys.argv[3]
    cmd = sys.argv[sys.argv.index("--") + 1:]
    proc, _, _ = job(ledger, label, cmd, cwd, capture=False)
    sys.exit(proc.returncode)
