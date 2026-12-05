"""Shared helpers for Track 24N: environment caps, in-process load guard, strict JSON, CPU ledger.

Adapted from Track 24L common.py (commit 3790efd3aa589170fced67be44b3997e3e568d6a,
sha256 1fabb55d0ff21592e55f7c7124a2de367fb93329f2c827b40bbbba5a574c3647): same environment caps
and load guard; the ledger now also records the job's process CPU seconds and its status.
"""
import os
import signal
import sys

sys.dont_write_bytecode = True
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


class LoadTimeout(Exception):
    pass


def load_guard(tag, limit=LOAD_LIMIT, max_wait_s=6 * 3600):
    """Check the 1-minute load inside this process; back off while it is above the limit. The job never
    starts above the limit: after max_wait_s the guard raises LoadTimeout instead of proceeding."""
    waited = 0
    first = os.getloadavg()[0]
    load = first
    while load > limit:
        if waited >= max_wait_s:
            raise LoadTimeout("%s: 1-minute load %.2f above %.1f after %d s" % (tag, load, limit, waited))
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


class _Terminated(Exception):
    pass


def _on_term(signum, frame):
    raise _Terminated("signal %d" % signum)


def append_manual(row):
    """Record a job that could not record itself (killed before the SIGTERM handler existed)."""
    append_ledger(row)


JOB_CPU_CAP_S = 1800      # 30 core-minutes per job (task budget); the frozen per-job ceiling is 0.5 core-h


def _on_prof(signum, frame):
    raise _Terminated("per-job CPU cap of %d s reached" % JOB_CPU_CAP_S)


def run_job(tag, stage, fn, *args, **kwargs):
    """Run fn in this process after the load guard; record wall and process CPU seconds.
    SIGTERM and the per-job CPU timer (ITIMER_PROF, process CPU) are turned into an exception so a stopped
    job still writes its ledger row. A load-guard timeout is recorded as a job that did not start."""
    signal.signal(signal.SIGTERM, _on_term)
    signal.signal(signal.SIGPROF, _on_prof)
    try:
        g = load_guard(tag)
    except (LoadTimeout, _Terminated) as e:
        append_ledger({"job": tag, "stage": stage, "started_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                       "load_1min_at_check": "NA", "load_1min_at_start": "NA", "waited_s": "NA",
                       "wall_s": 0, "cpu_s": 0,
                       "status": "not_started_load" if isinstance(e, LoadTimeout) else "not_started_signal"})
        raise
    w0, c0 = time.time(), _cpu_now()
    status = "ok"
    signal.setitimer(signal.ITIMER_PROF, JOB_CPU_CAP_S)
    try:
        out = fn(*args, **kwargs)
    except _Terminated:
        status = "terminated"
        raise
    except Exception:
        status = "error"
        raise
    finally:
        signal.setitimer(signal.ITIMER_PROF, 0)
        cpu = round(_cpu_now() - c0, 3)
        _JOBS_CPU[0] += cpu
        row = dict(g, stage=stage, wall_s=round(time.time() - w0, 3), cpu_s=cpu, status=status)
        append_ledger(row)
    return out


_JOBS_CPU = [0.0]
_T0 = time.time()


def record_process_overhead(tag, stage):
    """Ledger row for this process's CPU outside its jobs (imports, load-guard polling, file writes), so the
    ledger total is the full process CPU."""
    append_ledger({"job": tag, "stage": stage, "started_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(_T0)),
                   "load_1min_at_check": "NA", "load_1min_at_start": "NA", "waited_s": "NA",
                   "wall_s": round(time.time() - _T0, 3), "cpu_s": round(max(_cpu_now() - _JOBS_CPU[0], 0.0), 3),
                   "status": "process_overhead"})


def child_cpu_limit():
    """preexec_fn for replay child processes: the same 30 core-minute cap as RLIMIT_CPU."""
    import resource
    resource.setrlimit(resource.RLIMIT_CPU, (JOB_CPU_CAP_S, JOB_CPU_CAP_S))


def ledger_cpu(stage_prefix):
    """Total CPU seconds in the ledger for rows whose stage starts with stage_prefix."""
    tot = 0.0
    with open(path(LEDGER), encoding="utf-8") as f:
        next(f)
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if parts[1].startswith(stage_prefix):
                tot += float(parts[7])
    return tot


def _cpu_now():
    """Process CPU (all threads) plus the CPU of finished child processes (the 24L replay)."""
    import resource
    ch = resource.getrusage(resource.RUSAGE_CHILDREN)
    return time.process_time() + ch.ru_utime + ch.ru_stime
