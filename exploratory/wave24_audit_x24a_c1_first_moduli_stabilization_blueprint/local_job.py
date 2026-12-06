"""Wait for a light-load slot, run one command, and append measured CPU usage."""

import datetime
import os
import resource
import subprocess
import sys
import time
from pathlib import Path

ledger = Path(__file__).resolve().parent / "compute.tsv"
cmd = sys.argv[1:]
if not cmd:
    sys.exit("provide a command")
env = dict(os.environ, OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2",
           MKL_NUM_THREADS="2", TORCH_NUM_THREADS="4", ELAN_OFFLINE="1",
           PYTHONDONTWRITEBYTECODE="1")
while (load := os.getloadavg()[0]) > 16:
    print(f"Waiting for load <=16 ({load:.2f})", file=sys.stderr, flush=True)
    time.sleep(15)
previous = 0.0
if ledger.exists():
    previous = sum(float(row.split("\t")[3]) for row in ledger.read_text().splitlines()[1:])
if previous >= 6 * 3600 - 1800:
    sys.exit("insufficient budget to reserve worst-case CPU time")
wall_limit = 900
started = datetime.datetime.now(datetime.timezone.utc).isoformat()
a = resource.getrusage(resource.RUSAGE_CHILDREN)
p = subprocess.Popen(cmd, env=env, start_new_session=True)
try:
    p.wait(timeout=wall_limit)
except subprocess.TimeoutExpired:
    os.killpg(p.pid, 9)
    p.wait()
b = resource.getrusage(resource.RUSAGE_CHILDREN)
cpu = b.ru_utime + b.ru_stime - a.ru_utime - a.ru_stime
if not ledger.exists():
    ledger.write_text("utc\tload1\tthreads_cap\tcpu_seconds\texit\tjob\n")
with ledger.open("a") as stream:
    stream.write(f"{started}\t{load:.2f}\t2\t{cpu:.4f}\t{p.returncode}\t{' '.join(cmd[:4])}\n")
sys.exit(p.returncode)
