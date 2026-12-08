"""Shared helpers for the W43-W26-1R2 lane: paths, pinned commits, git blobs, strict JSON, module loading.

The pinned W26-1R and X26-1R lanes are read-only inputs.  Their modules are imported only with
bytecode writing disabled, so nothing is ever written inside them.  This module never imports
the lane's verdict.py, so it can share a process with the W26-1R modules (whose verdict.py has
the same file name).
"""
from __future__ import annotations

import hashlib
import importlib.util
import json
import os
import subprocess
import sys
from pathlib import Path
from types import ModuleType
from typing import Any

sys.dont_write_bytecode = True

LANE = Path(__file__).resolve().parent
REPO = LANE.parents[1]
LANE_REL = "exploratory/wave43_w26_1r2_uv_gate_patch"
MIRROR_REL = "artifacts/wave43-w26-1r2-uv-gate-patch-2026-12-07"
RESULTS = LANE / "results"
PATCHED_GATE = LANE / "uv_eft_gate.py"

BASE_COMMIT = "41c9103d4139b2107d9999b92626c6f3e0ee792d"
FREEZE_COMMIT = "496f85048193554020f7c21d2d8d6ac7bda0a798"
TARGET_COMMIT = "2d7ad976731483480fc7aa340900f0ed10494a7c"
AUDIT_COMMIT = "0d7f53e0ec39b700bad9f839304a1a6743854a07"
QUARANTINED = ("c3c4dca468a3024c2850e16d0cb2809dc2bc34e9", "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
               "417c8bef2b3726c30a28f50eb7ae417347029945")
W29_REL = "exploratory/wave29_w26_1r_coupled_eft_sdp_repair"
X26_REL = "exploratory/wave42_audit_x26_1r_coupled_eft_sdp"
W29_LANE = REPO / W29_REL
X26_LANE = REPO / X26_REL
BOUNDS_SHA256 = "eef277c3d55623d3aa6ae8c5be7b859f43c15f14afe800641720a100adaf2eb1"
STATUSES = ("ADMISSIBLE", "REJECT_SINGLE_CHANNEL", "REJECT_COUPLED_SDP", "FAIL_CLOSED_INVALID")


# ---------------------------------------------------------------------------
# Strict JSON (same rules as verdict.py)
# ---------------------------------------------------------------------------
def _reject_constant(token: str) -> Any:
    raise ValueError(f"non-finite JSON constant {token!r}")


def _no_duplicates(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for key, value in pairs:
        if key in out:
            raise ValueError(f"duplicate JSON key {key!r}")
        out[key] = value
    return out


def loads_strict_json(text: str) -> Any:
    return json.loads(text, parse_constant=_reject_constant, object_pairs_hook=_no_duplicates)


def load_strict_json(path: Path | str) -> Any:
    with open(path, "r", encoding="utf-8") as handle:
        return loads_strict_json(handle.read())


def dump_strict_json(obj: Any) -> str:
    return json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n"


def write_json(path: Path, obj: Any) -> None:
    path.write_text(dump_strict_json(obj), encoding="utf-8")


def is_strict_json(obj: Any) -> bool:
    try:
        json.dumps(obj, allow_nan=False)
    except (TypeError, ValueError, OverflowError, RecursionError):
        return False
    return True


def canonical(obj: Any) -> str:
    """Byte-comparable JSON text of a response (sorted keys, no NaN)."""
    return json.dumps(obj, sort_keys=True, allow_nan=False, separators=(",", ":"))


# ---------------------------------------------------------------------------
# Git and hashes
# ---------------------------------------------------------------------------
def git(*args: str) -> str:
    return subprocess.check_output(["git", "-C", str(REPO), *args], text=True)


def git_bytes(*args: str) -> bytes:
    return subprocess.check_output(["git", "-C", str(REPO), *args])


def blob(commit: str, relpath: str) -> bytes:
    return git_bytes("show", f"{commit}:{relpath}")


def tree_files(commit: str, relpath: str) -> dict[str, str]:
    """{path relative to relpath: blob sha1} for every file under relpath at commit."""
    out = {}
    for line in git("ls-tree", "-r", commit, "--", relpath).splitlines():
        meta, path = line.split("\t", 1)
        out[path[len(relpath) + 1:]] = meta.split()[2]
    return out


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


# ---------------------------------------------------------------------------
# Module loading
# ---------------------------------------------------------------------------
def load_by_path(name: str, path: Path) -> ModuleType:
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load {path.name}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def load_patched_gate(path: Path = PATCHED_GATE, name: str = "w43_uv_eft_gate") -> ModuleType:
    """The patched gate (standalone, stdlib only) under a private module name."""
    return load_by_path(name, path)


def load_original_gate() -> ModuleType:
    """The pinned W26-1R gate (2d7ad976) from its read-only lane, under private module names.

    It imports `verdict` for its strict-JSON reader; the W26-1R verdict module is supplied under
    that name only while the gate is imported, and any module already bound to it is restored."""
    if "w29_uv_eft_gate" in sys.modules:
        return sys.modules["w29_uv_eft_gate"]
    saved = sys.modules.get("verdict")
    sys.modules["verdict"] = load_by_path("w29_verdict", W29_LANE / "verdict.py")
    try:
        return load_by_path("w29_uv_eft_gate", W29_LANE / "uv_eft_gate.py")
    finally:
        if saved is None:
            sys.modules.pop("verdict", None)
        else:
            sys.modules["verdict"] = saved


def child_env() -> dict[str, str]:
    env = dict(os.environ)
    for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
              "NUMEXPR_NUM_THREADS"):
        env[k] = "1"
    env.update(PYTHONDONTWRITEBYTECODE="1", ELAN_OFFLINE="1", LEAN_NUM_THREADS="1")
    return env
