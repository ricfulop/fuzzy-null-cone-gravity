"""Light-load runner: one job at a time, each in a child process with a CPU rlimit.

Usage: python -I run_audit.py OUTDIR [controls] [label ...]
       (no labels: controls plus every frozen phase)
Writes OUTDIR/phase_<record>_<phase>.json, OUTDIR/controls.json, and appends to
OUTDIR/compute_ledger.tsv and OUTDIR/runner.log. A job whose output already
exists is skipped, so an interrupted chain can be resumed.

Rules enforced here: <= 2 BLAS threads, one compute process at a time, the
1-minute load is read in this process before every job and the job waits while
it exceeds 16, and every job runs under RLIMIT_CPU = 30 core-minutes (the kernel
stops a job that would exceed the cap; the ledger records it).
"""

import json
import os
import resource
import subprocess
import sys
import time
from pathlib import Path

for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(var, "2")
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

LOAD_CAP = 16.0
JOB_CAP_CPU_S = 30 * 60
ALL_LABELS = (
    "5-113-4627-main/corrected", "5-113-4627-alternative/corrected", "7-51-13590/corrected",
    "5-81-3213/corrected", "4-214-647/corrected",
    "aule/AdS", "aule/dS", "orome/AdS", "orome/dS", "manwe/AdS", "manwe/dS",
    "lorien/AdS", "lorien/dS", "tulkas/AdS", "tulkas/dS",
)


def wait_for_light_load(log):
    waited = 0
    while True:
        load = os.getloadavg()[0]  # one reading decides launch and is the value logged
        if load <= LOAD_CAP:
            return load, waited
        if waited % 600 == 0:
            log.write(f"# waiting: load {load:.2f} > {LOAD_CAP}\n")
            log.flush()
        time.sleep(30)
        waited += 30


def children_cpu():
    kids = resource.getrusage(resource.RUSAGE_CHILDREN)
    return kids.ru_utime + kids.ru_stime


def _limit_cpu():
    resource.setrlimit(resource.RLIMIT_CPU, (JOB_CAP_CPU_S, JOB_CAP_CPU_S))


def output_name(label):
    return "controls.json" if label == "controls" else f"phase_{label.replace('/', '_')}.json"


def child(outdir, label):
    """Compute one job in this (child) process and write its JSON."""
    out = Path(outdir) / output_name(label)
    if label == "controls":
        from controls_x import run as run_controls
        res = run_controls()
    else:
        from audit_rank import audit_phase, load_phases
        (ph,) = list(load_phases({label}))
        res = audit_phase(ph)
    tmp = out.with_suffix(".tmp")
    tmp.write_text(json.dumps(res, allow_nan=False, separators=(",", ":")))
    tmp.rename(out)


def main(outdir, labels):
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    labels = labels or ["controls", *ALL_LABELS]
    unknown = [x for x in labels if x != "controls" and x not in ALL_LABELS]
    if unknown:
        raise SystemExit(f"unknown labels: {unknown}")
    ledger = out / "compute_ledger.tsv"
    if not ledger.exists():
        ledger.write_text("job\tstart_utc\tload_1min_at_launch\twaited_s\tcpu_s\twall_s\texit\tover_cap\n")
    with open(out / "runner.log", "a") as log:
        for label in labels:
            if (out / output_name(label)).exists():
                log.write(f"skip {label} (output exists)\n")
                log.flush()
                continue
            load, waited = wait_for_light_load(log)
            c0, w0 = children_cpu(), time.time()
            start = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
            proc = subprocess.run([sys.executable, "-I", str(HERE / "run_audit.py"), "--child", outdir, label],
                                  preexec_fn=_limit_cpu, env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1"))
            cpu, wall = children_cpu() - c0, time.time() - w0
            with ledger.open("a") as handle:
                handle.write(f"audit:{label}\t{start}\t{load:.2f}\t{waited}\t{cpu:.2f}\t{wall:.2f}\t"
                             f"{proc.returncode}\t{'YES' if cpu >= JOB_CAP_CPU_S else 'no'}\n")
            log.write(f"done {label} exit {proc.returncode} cpu {cpu:.1f}s load {load:.2f}\n")
            log.flush()
            if proc.returncode != 0:
                raise SystemExit(f"job {label} failed with exit {proc.returncode}")


if __name__ == "__main__":
    if sys.argv[1] == "--child":
        child(sys.argv[2], sys.argv[3])
    else:
        main(sys.argv[1], sys.argv[2:])
