"""Fail-closed upstream pin custody loader for Wave 25 C1b (works in git worktree and .git-less mirrors)."""
from __future__ import annotations

import hashlib
import subprocess
from pathlib import Path
from typing import Any

import verdict as v0

LANE_DIR = Path(__file__).resolve().parent


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _in_git_repo(start_dir: Path) -> Path | None:
    try:
        out = subprocess.check_output(
            ["git", "rev-parse", "--show-toplevel"],
            cwd=str(start_dir),
            stderr=subprocess.DEVNULL,
        )
        return Path(out.decode("utf-8").strip())
    except Exception:
        return None


def verify_and_load_all_pins(
    lane_dir: Path | None = None,
    *,
    cross_check_git: bool = True,
) -> tuple[dict[str, Any], dict[str, dict[str, Any]]]:
    """Load and SHA-256 + byte-length verify all 12 upstream pinned inputs from inputs_snapshot/."""
    ldir = lane_dir if lane_dir is not None else LANE_DIR
    gate0 = v0.strict_load_file(ldir / "design_gate.json")
    amend1 = v0.strict_load_file(ldir / "design_gate_amendment_01.json")
    snap_dir = ldir / "inputs_snapshot"
    repo_root = _in_git_repo(ldir) if cross_check_git else None
    c1_f384 = amend1["c1_content_commit_f384c2fc"]["commit"]

    loaded: dict[str, Any] = {}
    records: dict[str, dict[str, Any]] = {}

    for pin_name, spec in gate0["upstream_pinned_inputs"].items():
        snap_path = snap_dir / f"{pin_name}.json"
        if not snap_path.is_file():
            raise FileNotFoundError(f"Missing pinned snapshot: {snap_path}")
        raw = snap_path.read_bytes()
        actual_len = len(raw)
        actual_sha = _sha256_bytes(raw)
        if actual_len != spec["bytes"]:
            raise ValueError(
                f"Byte-length mismatch on {pin_name}: expected {spec['bytes']}, got {actual_len}"
            )
        if actual_sha != spec["sha256"]:
            raise ValueError(
                f"SHA-256 mismatch on {pin_name}: expected {spec['sha256']}, got {actual_sha}"
            )
        git_checked = False
        f384_checked = False
        if repo_root is not None:
            git_raw = subprocess.check_output(
                ["git", "show", f"{spec['commit']}:{spec['path']}"],
                cwd=str(repo_root),
            )
            if git_raw != raw:
                raise ValueError(f"Snapshot {pin_name} differs from git {spec['commit']}")
            git_checked = True
            if pin_name.startswith("c1_"):
                f384_raw = subprocess.check_output(
                    ["git", "show", f"{c1_f384}:{spec['path']}"],
                    cwd=str(repo_root),
                )
                if f384_raw != raw:
                    raise ValueError(f"Snapshot {pin_name} differs from f384c2fc")
                f384_checked = True

        loaded[pin_name] = v0.strict_loads(raw.decode("utf-8", errors="strict"))
        records[pin_name] = {
            "commit": spec["commit"],
            "path": spec["path"],
            "bytes": actual_len,
            "sha256": actual_sha,
            "verified": True,
            "git_cross_checked": git_checked,
            "f384c2fc_byte_identical": f384_checked if pin_name.startswith("c1_") else None,
        }

    return loaded, records
