"""Strict results and hash-pinned public inputs."""
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess

HERE = Path(__file__).resolve().parent
INPUTS = Path(os.environ.get("W16F_INPUTS", HERE / ".inputs"))
HUB = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/observational_datasets_cache")


def sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def save(name, value):
    (HERE / name).write_text(json.dumps(value, allow_nan=False, indent=2) + "\n")


def checked(name):
    entry = json.loads((HERE / "data_manifest.json").read_text())[name]
    local = INPUTS / entry["path"]
    shared = HUB / entry["path"]
    if not local.is_file() and shared.is_file() and sha(shared) == entry["sha256"]:
        return shared
    if not local.is_file():
        local.parent.mkdir(parents=True, exist_ok=True)
        temporary = local.with_suffix(".part")
        subprocess.run(["curl", "--fail", "--location", "--silent", "--show-error",
                        "--retry", "2", entry["url"], "-o", str(temporary)], check=True)
        if sha(temporary) != entry["sha256"]:
            temporary.unlink()
            raise ValueError(f"Downloaded hash mismatch for {name}")
        shutil.move(temporary, local)
    if sha(local) != entry["sha256"]:
        raise ValueError(f"Local hash mismatch for {name}")
    return local


def cache_file(name):
    INPUTS.mkdir(parents=True, exist_ok=True)
    return INPUTS / name
