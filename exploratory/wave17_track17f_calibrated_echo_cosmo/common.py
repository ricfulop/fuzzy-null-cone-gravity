"""Shared helpers for Wave 17 Track 17F: thread caps, hash-pinned inputs, strict JSON.

Written for Track 17F. No code from quarantined commits is used.
"""
import hashlib
import json
import os
from pathlib import Path

for _key, _val in (("OMP_NUM_THREADS", "2"), ("OPENBLAS_NUM_THREADS", "2"), ("MKL_NUM_THREADS", "2"),
                   ("TORCH_NUM_THREADS", "4"), ("ELAN_OFFLINE", "1"), ("PYTHONDONTWRITEBYTECODE", "1")):
    os.environ.setdefault(_key, _val)

HERE = Path(__file__).resolve().parent
SCRATCH = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4")
HUB = SCRATCH / "observational_datasets_cache"
# Large intermediate arrays (whitened strain, filter outputs, CAMB grids) live outside the repository.
CACHE = Path(os.environ.get("W17F_CACHE", str(SCRATCH / "wave17-track17f-cache")))


def sha256(path):
    with Path(path).open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def sha256_bytes(blob):
    return hashlib.sha256(blob).hexdigest()


def manifest():
    return json.loads((HERE / "data_manifest.json").read_text())


ROOTS = {"hub": HUB, "scratch": SCRATCH, "cache": CACHE}


def pinned(name):
    """Local path of a manifest input after checking its sha256 (inputs are untrusted data)."""
    entry = manifest()["inputs"][name]
    path = ROOTS[entry.get("root", "hub")] / entry["relative_path"]
    digest = sha256(path)
    if digest != entry["sha256"]:
        raise ValueError(f"sha256 mismatch for {name}: {digest}")
    return path


def strict(value):
    """Convert numpy scalars and arrays to plain Python for RFC-8259 JSON; reject non-finite floats."""
    import numpy as np
    if isinstance(value, dict):
        return {str(k): strict(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [strict(v) for v in value]
    if isinstance(value, np.ndarray):
        return strict(value.tolist())
    if isinstance(value, np.bool_):
        return bool(value)
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, np.floating):
        value = float(value)
    if isinstance(value, float) and (value != value or value in (float("inf"), float("-inf"))):
        raise ValueError("non-finite number in strict JSON output")
    return value


def dumps(value):
    return json.dumps(strict(value), allow_nan=False, indent=1)


def save(name, value):
    (HERE / name).write_text(dumps(value) + "\n")


def load(name):
    return json.loads((HERE / name).read_text())


def cache_dir(*parts):
    path = CACHE.joinpath(*parts)
    path.mkdir(parents=True, exist_ok=True)
    return path
