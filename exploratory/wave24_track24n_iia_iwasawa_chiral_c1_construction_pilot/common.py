"""Shared helpers for Track 24N: environment caps, in-process load guard, strict JSON, CPU ledger.

Adapted from Track 24L common.py (commit 3790efd3aa589170fced67be44b3997e3e568d6a,
sha256 1fabb55d0ff21592e55f7c7124a2de367fb93329f2c827b40bbbba5a574c3647): same environment caps
and load guard; the ledger now also records the job's process CPU seconds and its status.
"""
import os

for _k, _v in (("OMP_NUM_THREADS", "2"), ("OPENBLAS_NUM_THREADS", "2"),
               ("MKL_NUM_THREADS", "2"), ("TORCH_NUM_THREADS", "4"),
               ("ELAN_OFFLINE", "1"), ("PYTHONDONTWRITEBYTECODE", "1")):
    os.environ.setdefault(_k, _v)

import hashlib
import json
import time

HERE = os.path.dirname(os.path.abspath(__file__))
LOAD_LIMIT = 16.0
LEDGER = "cpu_ledger.tsv"
LEDGER_HEADER = ("job\tstage\tstarted_utc\tload_1min_at_check\tload_1min_at_start\twaited_s"
                 "\twall_s\tcpu_s\tstatus\n")


def load_guard(tag, limit=LOAD_LIMIT, max_wait_s=3600):
    """Check the 1-minute load inside this process; back off while it is above the limit."""
    waited = 0
    first = os.getloadavg()[0]
    load = first
    while load > limit and waited < max_wait_s:
        time.sleep(30)
        waited += 30
        load = os.getloadavg()[0]
    return {"job": tag, "load_1min_at_check": round(first, 2),
            "load_1min_at_start": round(load, 2), "waited_s": waited,
            "started_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}


def path(name):
    return os.path.join(HERE, name)


def dump_json(name, obj):
    with open(path(name), "w", encoding="utf-8") as f:
        json.dump(obj, f, indent=1, sort_keys=False, allow_nan=False, ensure_ascii=True)
        f.write("\n")


def load_json(name):
    with open(path(name), encoding="utf-8") as f:
        return json.load(f)


def sha256_file(name):
    with open(path(name), "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def append_ledger(row):
    """Append one job record (every job, including failed and debug runs) to the CPU ledger."""
    p = path(LEDGER)
    new = not os.path.exists(p)
    with open(p, "a", encoding="utf-8") as f:
        if new:
            f.write(LEDGER_HEADER)
        f.write("{job}\t{stage}\t{started_utc}\t{load_1min_at_check}\t{load_1min_at_start}\t{waited_s}"
                "\t{wall_s}\t{cpu_s}\t{status}\n".format(**row))


def run_job(tag, stage, fn, *args, **kwargs):
    """Run fn in this process after the load guard; record wall and process CPU seconds."""
    g = load_guard(tag)
    w0, c0 = time.time(), _cpu_now()
    status = "ok"
    try:
        out = fn(*args, **kwargs)
    except Exception:
        status = "error"
        raise
    finally:
        row = dict(g, stage=stage, wall_s=round(time.time() - w0, 3),
                   cpu_s=round(_cpu_now() - c0, 3), status=status)
        append_ledger(row)
    return out


def _cpu_now():
    """Process CPU (all threads) plus the CPU of finished child processes (the 24L replay)."""
    import resource
    ch = resource.getrusage(resource.RUSAGE_CHILDREN)
    return time.process_time() + ch.ru_utime + ch.ru_stime
