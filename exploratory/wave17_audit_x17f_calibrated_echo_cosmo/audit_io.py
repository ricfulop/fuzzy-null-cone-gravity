"""Paths and serialization for the frozen 17F audit."""
import hashlib
import json
import os
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCRATCH = Path(os.getenv("AUDIT_SCRATCH", "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4"))
TRACK = "exploratory/wave17_track17f_calibrated_echo_cosmo"
SNAPSHOT = HERE / ".snapshot" / TRACK
CACHE = SCRATCH / "wave17-track17f-cache"
TIP = "7623682c05750d4c246947bbdcd9064ef79a4e57"
BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"

def load(name):
    return json.loads((SNAPSHOT / name).read_text())

def save(name, value):
    (HERE / name).write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")

def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()

def pinned(name):
    manifest = load("data_manifest.json")
    record = manifest["inputs"][name]
    roots = {"hub": SCRATCH / "observational_datasets_cache", "scratch": SCRATCH, "cache": CACHE}
    path = roots[record.get("root", "hub")] / record["relative_path"]
    if digest(path) != record["sha256"]:
        raise ValueError(f"Input hash mismatch: {name}")
    return path
