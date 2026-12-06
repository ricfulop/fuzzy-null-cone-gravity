"""Shared helpers for the X24D audit: thread caps, load guard, strict JSON, exact numbers.

Nothing here imports 24D code.  Thread caps are set before numpy or scipy load.
"""
import json
import os
import resource
import time
from fractions import Fraction as Q
from pathlib import Path

ENV = {
    "OMP_NUM_THREADS": "2",
    "OPENBLAS_NUM_THREADS": "2",
    "MKL_NUM_THREADS": "2",
    "TORCH_NUM_THREADS": "4",
    "ELAN_OFFLINE": "1",
    "PYTHONDONTWRITEBYTECODE": "1",
}
for _key, _value in ENV.items():
    os.environ[_key] = _value

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
LOAD_MAX = 16.0


def load_guard(max_wait_s=3600, poll_s=30):
    """Light-load rule: block while the 1-minute load average exceeds 16."""
    waited = 0
    while True:
        load = os.getloadavg()[0]
        if load <= LOAD_MAX:
            return {"load_1m_at_start": round(load, 2), "waited_s": waited}
        if waited >= max_wait_s:
            raise RuntimeError(f"load {load:.2f} stayed above {LOAD_MAX} for {waited} s")
        time.sleep(poll_s)
        waited += poll_s


def cpu_seconds():
    own = resource.getrusage(resource.RUSAGE_SELF)
    kids = resource.getrusage(resource.RUSAGE_CHILDREN)
    return own.ru_utime + own.ru_stime + kids.ru_utime + kids.ru_stime


def fr(x):
    """Exact rational as a 'p/q' string (or an integer string)."""
    x = Q(x)
    return str(x.numerator) if x.denominator == 1 else f"{x.numerator}/{x.denominator}"


def to_jsonable(obj):
    if isinstance(obj, Q):
        return fr(obj)
    if isinstance(obj, dict):
        return {str(k): to_jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [to_jsonable(v) for v in obj]
    if isinstance(obj, bool) or obj is None or isinstance(obj, (int, str)):
        return obj
    if isinstance(obj, float):
        return obj
    if hasattr(obj, "item"):
        return obj.item()
    raise TypeError(f"not serializable: {type(obj)}")


def dumps(obj):
    return json.dumps(to_jsonable(obj), allow_nan=False, indent=2, ensure_ascii=False, sort_keys=True) + "\n"


def write_json(path, obj):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    text = dumps(obj)
    with open(path, "w", encoding="utf-8") as handle:
        handle.write(text)
    return path


def read_json(path):
    with open(path, encoding="utf-8") as handle:
        return json.load(handle)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))
