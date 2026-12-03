"""Shared helpers for the X16F audit: strict JSON, hash-pinned inputs, thread caps.

Written independently for Wave 16 Audit X16F. No code from Track 16F is imported.
"""
import hashlib
import json
import os
from pathlib import Path

for _key, _val in (("OMP_NUM_THREADS", "2"), ("OPENBLAS_NUM_THREADS", "2"), ("MKL_NUM_THREADS", "2"),
                   ("TORCH_NUM_THREADS", "4"), ("ELAN_OFFLINE", "1"), ("PYTHONDONTWRITEBYTECODE", "1")):
    os.environ.setdefault(_key, _val)

HERE = Path(__file__).resolve().parent
HUB = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/observational_datasets_cache")
# Downloads live outside the repository (untrusted data, never executed).
DOWNLOADS = Path(os.environ.get(
    "X16F_DOWNLOADS",
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave16-audit-x16f-downloads"))


def sha256(path):
    with Path(path).open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def manifest():
    return json.loads((HERE / "data_manifest.json").read_text())


def pinned(name):
    """Return the local path of a manifest entry after checking its sha256."""
    entry = manifest()[name]
    root = HUB if entry["location"] == "hub" else DOWNLOADS
    path = root / entry["relative_path"]
    digest = sha256(path)
    if digest != entry["sha256"]:
        raise ValueError(f"sha256 mismatch for {name}: {digest}")
    return path


def strict(value):
    """Convert numpy scalars and arrays to plain Python for RFC-8259 JSON."""
    import numpy as np
    if isinstance(value, dict):
        return {str(k): strict(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [strict(v) for v in value]
    if isinstance(value, np.ndarray):
        return strict(value.tolist())
    if isinstance(value, (np.floating,)):
        return float(value)
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.bool_,)):
        return bool(value)
    if isinstance(value, float) and (value != value or value in (float("inf"), float("-inf"))):
        raise ValueError("Non-finite number in strict JSON output")
    return value


def save(name, value):
    text = json.dumps(strict(value), allow_nan=False, indent=1, sort_keys=False)
    (HERE / name).write_text(text + "\n")


def load(name):
    return json.loads((HERE / name).read_text())
