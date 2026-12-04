"""Pinned inputs, git access and strict JSON for the X20E audit.

Every input is read with `git show <commit>:<path>` from a clean, non-quarantined
commit and checked against a sha256 recorded here. Nothing from Track 20E is
imported: its files are read as data only.
"""

import gzip
import hashlib
import json
import os
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent

BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
PRE_20E = "12bc495ddcbf54223183d2e0580ad19370ed8afb"
RES_20E = "167a62c9d6ea12c9fb7b8e86b5d0aee7dacc3aaf"
T19E = "84b24ac"
X19E = "427b03c"
QUARANTINE = ("c3c4dca", "a0a5f68", "417c8be")

F19E = "exploratory/wave19_track19e_kerr_port_lehmann_response/"
FX19E = "exploratory/wave19_audit_x19e_kerr_port_lehmann_response/"
F20E = "exploratory/wave20_track20e_kerr_port_contact_impedance/"

PINS = {
    (T19E, F19E + "response.csv"):
        "60895e58a4e186c7631c886fe93dbec0c59decec5d89feee789ad9ea67e54c80",
    (T19E, F19E + "atoms.json.gz"):
        "91cf57a3112e665959bec8f0a6e7489892a18bf608b769cc0ed951ecd98d1e7a",
    (T19E, F19E + "prereg_19e.json"):
        "4e64df40c5680e8e5849ea3293fe2b76bcc931da05a6dddc473732b5460b9142",
    (X19E, FX19E + "kerr_gains_own.json"):
        "b94e73f4214ea01c243f5e96e917b41aa268454cecfb404be4ada2e1c42c2b28",
    (X19E, FX19E + "audit_results.json"):
        "e56580d54fe2545cb10f21cd7a7f0a6eb49d5da6e2d5683769aec323a2467e08",
    (PRE_20E, F20E + "prereg_20e.json"):
        "6531c83c85d76e0b82f15c8b95ed7c623d54315a65692a6bfdcca5ecc0cf9c32",
    (RES_20E, F20E + "wave21_handoff.json"):
        "281f7dedbe749b7194e68b979c2547cd87a4df27b04e79ae2cfc7491930075d4",
    (RES_20E, F20E + "port_table.csv.gz"):
        "5f1241d5fcbba4231108bfcc44c88965eb8a3ac0a64d638e58d4b5f6775bd18a",
    (RES_20E, F20E + "geometry.json"):
        "8110cee64778994e81e36b0ab07bb6859b835c8b97080d13da5b8853e84a522a",
    (RES_20E, F20E + "report.md"):
        "55717249ed3dfcc4722430307e49658baa8a7ea720de458f95f7a9bff5029fd9",
}

ENV_CAPS = {"OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "2",
            "TORCH_NUM_THREADS": "4", "ELAN_OFFLINE": "1", "PYTHONDONTWRITEBYTECODE": "1"}
os.environ.update(ENV_CAPS)


def git(*args, check=True):
    return subprocess.run(("git", *args), cwd=HERE, check=check, capture_output=True)


def blob(commit, path):
    data = git("show", f"{commit}:{path}").stdout
    expected = PINS.get((commit, path))
    if expected is not None and hashlib.sha256(data).hexdigest() != expected:
        raise ValueError(f"sha256 mismatch for {commit}:{path}")
    return data


def _reject(token):
    raise ValueError(f"non-finite JSON constant {token}")


def _unique(pairs):
    out = dict(pairs)
    if len(out) != len(pairs):
        raise ValueError("duplicate JSON key")
    return out


def strict_loads(text):
    return json.loads(text, parse_constant=_reject, object_pairs_hook=_unique)


def pinned_json(commit, path):
    data = blob(commit, path)
    if path.endswith(".gz"):
        data = gzip.decompress(data)
    return strict_loads(data.decode())


def dumps(obj):
    return json.dumps(obj, indent=1, sort_keys=True, allow_nan=False, ensure_ascii=False) + "\n"


def write_json(name, obj):
    """Write strict JSON into this folder, or into $X20E_OUT_DIR when set (tests)."""
    out = Path(os.environ.get("X20E_OUT_DIR", HERE))
    (out / name).write_text(dumps(obj))
    return obj


def read_json(name):
    return strict_loads((HERE / name).read_text())
