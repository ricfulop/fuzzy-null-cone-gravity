"""Shared paths and strict-JSON helpers for the Wave 15 X15E audit.

Nothing here imports Track 15E or Wave 14 code. The only external modules
loaded anywhere in this audit are
  * main's Attack 1 builder (exact_sum_rules_4d.py, at the branch base), and
  * the Gate 0 SHA-256 data loader (dataset_loaders.py), used for data only.
Both are loaded through ``load_module`` below so the provenance is explicit.
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import math
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
SCRATCH_ROOT = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4")
TRACK15E_MIRROR = SCRATCH_ROOT / "wave15-track15e-ikkt-bootstrap-cosmo-2026-12-02"
GATE0_MIRROR = SCRATCH_ROOT / "wave14-gate0-hardening-and-dispatch-2026-12-02"
GATE56_MIRROR = SCRATCH_ROOT / "wave14-gate5-6-ikkt-cosmology-2026-12-02"
ATTACK1_BUILDER = REPO / "exploratory/nonstring_4d_graviton/attack1_extremal_spectrum/exact_sum_rules_4d.py"
CACHE = Path(os.environ.get("X15E_CACHE", str(HERE / "_cache")))
RESULTS = HERE / "audit_results.json"

THREAD_ENV = {
    "OMP_NUM_THREADS": "2",
    "OPENBLAS_NUM_THREADS": "2",
    "MKL_NUM_THREADS": "2",
    "TORCH_NUM_THREADS": "4",
    "ELAN_OFFLINE": "1",
    "PYTHONDONTWRITEBYTECODE": "1",
}
for _k, _v in THREAD_ENV.items():
    os.environ.setdefault(_k, _v)
sys.dont_write_bytecode = True


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 16), b""):
            h.update(chunk)
    return h.hexdigest()


def load_module(path: Path, name: str):
    """Load one file as an isolated module (no package side effects)."""
    spec = importlib.util.spec_from_file_location(name, str(path))
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def clean(obj):
    """Recursively convert to strict RFC-8259 JSON types; reject non-finite floats."""
    if isinstance(obj, dict):
        return {str(k): clean(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [clean(v) for v in obj]
    if hasattr(obj, "tolist"):
        return clean(obj.tolist())
    if isinstance(obj, bool) or obj is None or isinstance(obj, str):
        return obj
    if isinstance(obj, int):
        return int(obj)
    if isinstance(obj, float):
        if not math.isfinite(obj):
            raise ValueError("non-finite float in audit output")
        return float(obj)
    try:
        value = float(obj)
    except (TypeError, ValueError):
        return str(obj)
    if not math.isfinite(value):
        raise ValueError("non-finite float in audit output")
    return value


def dump(path: Path, payload) -> None:
    text = json.dumps(clean(payload), indent=1, allow_nan=False, sort_keys=False)
    path.write_text(text + "\n", encoding="utf-8")


def merge_section(section: str, payload) -> None:
    """Write one top-level section of audit_results.json, keeping the others."""
    import fcntl

    CACHE.mkdir(parents=True, exist_ok=True)
    with open(CACHE / "results.lock", "w") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        data = {}
        if RESULTS.exists():
            data = json.loads(RESULTS.read_text(encoding="utf-8"))
        data[section] = clean(payload)
        dump(RESULTS, data)
        fcntl.flock(lock, fcntl.LOCK_UN)


def read_json(path: Path):
    return json.loads(Path(path).read_text(encoding="utf-8"))
