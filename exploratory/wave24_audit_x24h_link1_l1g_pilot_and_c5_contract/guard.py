"""One job at a time: in-process load check, thread caps, a 30-core-minute cap, CPU accounting."""

import resource
import subprocess
import time

from common import job_env, load_average

LOAD_LIMIT = 16.0
JOB_SECONDS = 1800 // 2          # 30 core-minutes at <= 2 threads
LEDGER = []


def wait_for_load():
    load = load_average()
    first = load
    while load > LOAD_LIMIT:
        time.sleep(15)
        load = load_average()
    return first, load


def child_cpu():
    usage = resource.getrusage(resource.RUSAGE_CHILDREN)
    return usage.ru_utime + usage.ru_stime


def run_job(label, command, cwd, stdin=None, env_extra=None):
    first, load = wait_for_load()
    env = job_env()
    env.update(env_extra or {})
    before, start = child_cpu(), time.monotonic()
    proc = subprocess.run(command, cwd=cwd, env=env, input=stdin, capture_output=True,
                          timeout=JOB_SECONDS, check=False)
    entry = {'job': label, 'load_at_check': round(first, 2), 'load_at_launch': round(load, 2),
             'cpu_seconds': round(child_cpu() - before, 3), 'wall_seconds': round(time.monotonic() - start, 3),
             'exit': proc.returncode}
    LEDGER.append(entry)
    return proc, entry
