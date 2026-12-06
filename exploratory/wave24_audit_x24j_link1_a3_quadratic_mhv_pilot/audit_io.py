"""Pinned inputs, serial execution and audit outputs."""
import hashlib
import json
import os
from pathlib import Path
import resource
import signal
import subprocess
import time

HERE = Path(__file__).resolve().parent
BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
GATE = "4424097df18f6f40ae33ff6b90c94d8a8cc8087e"
TRACK = "a77fc97e751f7e6467b23daf5d69922694d04307"
TRACK_PATH = "exploratory/wave24_track24j_link1_a3_quadratic_mhv_pilot"
COMMIT_E = "1c9930b47caa776eb90327209adfadf55d5d1a83"
SOURCE_E = "exploratory/wave24_track24e_link1_one_loop_inclusion_island"
LEAN = Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
ENV = {
    "OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "2",
    "VECLIB_MAXIMUM_THREADS": "2", "NUMEXPR_NUM_THREADS": "2",
    "TORCH_NUM_THREADS": "4", "ELAN_OFFLINE": "1", "PYTHONDONTWRITEBYTECODE": "1",
}


def invalid_constant(value):
    raise ValueError(value)


def read(path):
    return json.loads((HERE / path).read_text(), parse_constant=invalid_constant)


def write(path, value):
    (HERE / path).write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n")


def git_show(revision):
    return subprocess.check_output(["git", "show", revision], cwd=HERE)


def at(commit, path):
    return json.loads(git_show(f"{commit}:{path}"), parse_constant=invalid_constant)


def source_e(name):
    return at(COMMIT_E, f"{SOURCE_E}/certificates/{name}.json")


def cpu_used():
    usage = [resource.getrusage(which) for which in (resource.RUSAGE_SELF, resource.RUSAGE_CHILDREN)]
    return sum(item.ru_utime + item.ru_stime for item in usage)


def guarded(name, job, *, record=True, wall_seconds=890):
    """Count self and descendant CPU and include a conservative wall cap for two threads."""
    os.environ.update(ENV)
    first = load = os.getloadavg()[0]
    while load > 16:
        print(f"{name}: waiting at load {load:.2f}", flush=True)
        time.sleep(20)
        load = os.getloadavg()[0]
    print(f"{name}: start load {load:.2f}", flush=True)
    begin, cpu_begin = time.monotonic(), cpu_used()

    def expire(_signal, _frame):
        raise TimeoutError(f"{name}: per-job wall cap")

    handlers = signal.signal(signal.SIGALRM, expire)
    signal.setitimer(signal.ITIMER_REAL, wall_seconds)
    ok = False
    try:
        result = job()
        ok = True
        return result
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
        signal.signal(signal.SIGALRM, handlers)
        elapsed_cpu = round(cpu_used() - cpu_begin, 3)
        if record:
            path = HERE / "cpu_ledger.json"
            data = read(path) if path.exists() else {"jobs": [], "remote_usd": 0}
            data["jobs"].append({"job": name, "load_first": first, "load_start": load,
                                 "cpu_seconds": elapsed_cpu, "wall_seconds": round(time.monotonic()-begin, 3),
                                 "threads_max": 2, "completed": ok})
            write(path, data)
            if sum(j["cpu_seconds"] for j in data["jobs"]) > 9000:
                raise RuntimeError("aggregate CPU budget exceeded")


def digest(data):
    return hashlib.sha256(data).hexdigest()
