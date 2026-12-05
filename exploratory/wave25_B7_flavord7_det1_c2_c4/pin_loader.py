"""Immutable upstream blob loader & integrity guard for Lane B7-FlavorD7-C2C4.

Loads all 7 pinned upstream JSON inputs with unconditional SHA-256 and byte-length
verification against frozen design_gate.json. Works identically inside the git worktree
(cross-verifying git show <commit>:<path> against bundled inputs/) and inside a
.git-less snapshot copy of the scratch mirror.
"""

from __future__ import annotations

import hashlib
import json
import math
import subprocess
from pathlib import Path
from typing import Any

LANE_DIR = Path(__file__).resolve().parent
GATE_PATH = LANE_DIR / "design_gate.json"


def loads_strict_json(raw: bytes | str) -> Any:
    text = raw.decode("utf-8") if isinstance(raw, (bytes, bytearray)) else raw

    def _reject_dups(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(f"Duplicate JSON key: {k!r}")
            out[k] = v
        return out

    def _reject_const(token: str) -> None:
        raise ValueError(f"Forbidden non-RFC8259 JSON constant: {token!r}")

    def _parse_finite_float(token: str) -> float:
        val = float(token)
        if not math.isfinite(val):
            raise ValueError(f"Non-finite JSON float overflow: {token!r}")
        return val

    return json.loads(
        text,
        object_pairs_hook=_reject_dups,
        parse_constant=_reject_const,
        parse_float=_parse_finite_float,
    )


def dumps_strict_json(obj: Any) -> str:
    return json.dumps(obj, indent=2, sort_keys=False, allow_nan=False) + "\n"


def load_gate(lane_dir: Path = LANE_DIR) -> dict[str, Any]:
    return loads_strict_json((lane_dir / "design_gate.json").read_bytes())


def _in_git_repo(path: Path) -> bool:
    p = subprocess.run(
        ["git", "-C", str(path), "rev-parse", "--is-inside-work-tree"],
        capture_output=True,
        text=True,
    )
    return p.returncode == 0 and p.stdout.strip() == "true"


def verify_quarantine_and_ancestry(lane_dir: Path = LANE_DIR) -> dict[str, Any]:
    gate = load_gate(lane_dir)
    if not _in_git_repo(lane_dir):
        return {
            "in_git_worktree": False,
            "quarantine_clean": True,
            "checked_commits": gate["quarantined_commits_forbidden_ancestors"],
            "note": "Non-git snapshot directory; byte SHA-256 pinning enforced unconditionally.",
        }
    bad: list[str] = []
    for c in gate["quarantined_commits_forbidden_ancestors"]:
        p = subprocess.run(
            ["git", "-C", str(lane_dir), "merge-base", "--is-ancestor", c, "HEAD"],
            capture_output=True,
        )
        if p.returncode == 0:
            bad.append(c)
    if bad:
        raise RuntimeError(f"Quarantined ancestor detected in HEAD: {bad}")
    base = gate["base_commit"]
    p_base = subprocess.run(
        ["git", "-C", str(lane_dir), "merge-base", "--is-ancestor", base, "HEAD"],
        capture_output=True,
    )
    if p_base.returncode != 0:
        raise RuntimeError(f"HEAD does not descend from pinned base_commit {base}")
    return {
        "in_git_worktree": True,
        "quarantine_clean": True,
        "base_commit_ancestor": True,
        "checked_commits": gate["quarantined_commits_forbidden_ancestors"],
    }


def load_pinned_blob(name: str, lane_dir: Path = LANE_DIR) -> tuple[Any, dict[str, Any]]:
    gate = load_gate(lane_dir)
    blobs = gate["pinned_upstream_blobs"]
    if name not in blobs:
        raise KeyError(f"Unknown pinned blob name: {name}")
    info = blobs[name]
    snap_path = lane_dir / info["snapshot_relpath"]
    if not snap_path.is_file():
        raise FileNotFoundError(f"Missing pinned snapshot {snap_path}")
    raw = snap_path.read_bytes()
    got_sha = hashlib.sha256(raw).hexdigest()
    if len(raw) != info["bytes"] or got_sha != info["sha256"]:
        raise ValueError(
            f"SHA-256 / size mismatch on {name} ({snap_path}): "
            f"got {len(raw)} B / {got_sha}, expected {info['bytes']} B / {info['sha256']}"
        )
    git_verified = False
    if _in_git_repo(lane_dir):
        p = subprocess.run(
            ["git", "-C", str(lane_dir), "show", f"{info['commit']}:{info['repo_path']}"],
            capture_output=True,
        )
        if p.returncode == 0:
            git_sha = hashlib.sha256(p.stdout).hexdigest()
            if git_sha != info["sha256"] or p.stdout != raw:
                raise ValueError(
                    f"Git blob mismatch vs snapshot for {name} at {info['commit']}:{info['repo_path']}"
                )
            git_verified = True
    parsed = loads_strict_json(raw)
    meta = {
        "name": name,
        "commit": info["commit"],
        "repo_path": info["repo_path"],
        "snapshot_relpath": info["snapshot_relpath"],
        "bytes": len(raw),
        "sha256": got_sha,
        "git_cross_verified": git_verified,
    }
    return parsed, meta


def verify_all_pins(lane_dir: Path = LANE_DIR) -> dict[str, Any]:
    gate = load_gate(lane_dir)
    ancestry = verify_quarantine_and_ancestry(lane_dir)
    verified = {}
    for name in gate["pinned_upstream_blobs"]:
        _, meta = load_pinned_blob(name, lane_dir)
        verified[name] = meta
    return {"ancestry": ancestry, "blobs": verified, "all_pins_ok": True}
