"""Shared strict JSON, SHA-256, and immutable git-pinned B1/B2 input loaders for Wave 25 B6."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import subprocess
from typing import Any

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
GATE_PATH = HERE / "design_gate.json"
FROZEN_GATE_SHA256 = "84b078138db25bd1bb0f5da5377e1a8a38e4629466571ac492b2250e5876a74f"

B1_COMMIT = "066377ea918821b2454e526ded3809ab98d1028a"
B2_COMMIT = "6221a3e90433a0f70cfbe7390523ff403b22e183"

GIT_INPUT_SPECS: dict[str, tuple[str, str]] = {
    "b1_to_b2_handoff.json": (B1_COMMIT, "exploratory/wave25_B1_ks_geom_fi_screen/b1_to_b2_handoff.json"),
    "b1_results.json": (B1_COMMIT, "exploratory/wave25_B1_ks_geom_fi_screen/results.json"),
    "b2_b1_handoff_evaluated.json": (B2_COMMIT, "exploratory/wave25_B2_ks_pfv_chirality/b1_handoff_evaluated.json"),
}


def _unique_object(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"Duplicate JSON key: {k!r}")
        out[k] = v
    return out


def load_strict_json_bytes(data: bytes, label: str = "<bytes>") -> dict[str, Any]:
    obj = json.loads(data.decode("utf-8"), object_pairs_hook=_unique_object)
    if not isinstance(obj, dict):
        raise ValueError(f"{label} must contain a JSON object")
    return obj


def load_strict_json(path: Path) -> dict[str, Any]:
    return load_strict_json_bytes(path.read_bytes(), str(path))


def load_git_blob_bytes(commit: str, rel_path: str) -> bytes:
    proc = subprocess.run(
        ["git", "show", f"{commit}:{rel_path}"],
        cwd=REPO_ROOT,
        capture_output=True,
        check=False,
    )
    if proc.returncode != 0:
        raise RuntimeError(f"git show {commit}:{rel_path} failed: {proc.stderr.decode('utf-8', 'replace')}")
    return proc.stdout


def load_pinned_input(name: str) -> tuple[bytes, dict[str, Any]]:
    commit, rel_path = GIT_INPUT_SPECS[name]
    raw = load_git_blob_bytes(commit, rel_path)
    return raw, load_strict_json_bytes(raw, f"{commit[:7]}:{rel_path}")


def write_strict_json(path: Path, payload: dict[str, Any]) -> str:
    text = json.dumps(payload, indent=2, sort_keys=True, allow_nan=False, ensure_ascii=True) + "\n"
    data = text.encode("utf-8")
    path.write_bytes(data)
    return hashlib.sha256(data).hexdigest()


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def canonical_json_bytes(obj: Any) -> bytes:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False, ensure_ascii=True).encode(
        "utf-8"
    )
