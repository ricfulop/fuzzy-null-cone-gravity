"""Shared helpers for Track 24L: environment caps, load guard, strict JSON I/O."""
import os

for _k, _v in (("OMP_NUM_THREADS", "2"), ("OPENBLAS_NUM_THREADS", "2"),
               ("MKL_NUM_THREADS", "2"), ("TORCH_NUM_THREADS", "4"),
               ("ELAN_OFFLINE", "1"), ("PYTHONDONTWRITEBYTECODE", "1")):
    os.environ.setdefault(_k, _v)

import json
import time

HERE = os.path.dirname(os.path.abspath(__file__))
LOAD_LIMIT = 16.0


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


def append_compute(row):
    """Append one job record to compute.tsv (job, load, seconds, core-seconds)."""
    p = path("compute.tsv")
    new = not os.path.exists(p)
    with open(p, "a", encoding="utf-8") as f:
        if new:
            f.write("job\tstarted_utc\tload_1min_at_check\tload_1min_at_start\twaited_s\twall_s\tcpu_s\n")
        f.write("{job}\t{started_utc}\t{load_1min_at_check}\t{load_1min_at_start}\t{waited_s}\t{wall_s}\t{cpu_s}\n".format(**row))
