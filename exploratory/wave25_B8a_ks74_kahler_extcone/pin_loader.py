"""Strict RFC-8259 JSON and frozen-pin custody loader for Wave 25 Lane B8a.

Directly binds every vendored snapshot in ``inputs/`` (and, when inside a git
checkout, the pinned git blob via ``git show``) against the immutable Task-0
``design_gate.json`` SHA-256 and byte-length digests — preventing vendored/manifest
rebind bypasses while remaining 100% functional inside .git-less mirror copies.
"""

from __future__ import annotations

import hashlib
import json
import math
import re
import subprocess
from pathlib import Path
from typing import Any

LANE_DIR = Path(__file__).resolve().parent

FROZEN_DESIGN_GATE_SHA256 = (
    "011a483758cbb25b7fdba89b1c62c9e8738675fb26718b650e4ce4c37303f01d"
)
FROZEN_VERDICT_PY_SHA256 = (
    "604bcc8a49e1f4ac16ef6e140e0a1ab6cc45b9430fd9c18d97d6be689b167a46"
)

_NONZERO_DECIMAL_RE = re.compile(r"[1-9]")


def strict_json_loads(text: str) -> Any:
    """Parse strict finite RFC-8259 JSON rejecting duplicate keys, NaN/Inf, overflow, and underflow."""

    def _no_dups(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(f"Duplicate JSON key: {k!r}")
            out[k] = v
        return out

    def _no_const(tok: str) -> None:
        raise ValueError(f"Non-RFC8259 constant: {tok!r}")

    def _finite_exact_float(tok: str) -> float:
        val = float(tok)
        if not math.isfinite(val):
            raise ValueError(f"Non-finite float literal (overflow): {tok!r}")
        if val == 0.0:
            mantissa = tok.lower().split("e", 1)[0]
            if _NONZERO_DECIMAL_RE.search(mantissa):
                raise ValueError(f"Nonzero float literal underflowed to 0.0: {tok!r}")
        return val

    return json.loads(
        text,
        object_pairs_hook=_no_dups,
        parse_constant=_no_const,
        parse_float=_finite_exact_float,
    )


def strict_json_dumps(obj: Any, *, indent: int | None = 2) -> str:
    """Serialize deterministic strict finite RFC-8259 JSON."""
    if indent is None:
        return json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return json.dumps(obj, sort_keys=True, indent=indent, allow_nan=False) + "\n"


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> tuple[str, int]:
    raw = path.read_bytes()
    return sha256_bytes(raw), len(raw)


def _find_git_root(start: Path) -> Path | None:
    cur = start.resolve()
    for parent in (cur, *cur.parents):
        if (parent / ".git").exists():
            return parent
    return None


def load_frozen_gate(lane_dir: Path = LANE_DIR) -> dict[str, Any]:
    """Load design_gate.json and enforce its exact Task-0 frozen SHA-256."""
    gate_path = lane_dir / "design_gate.json"
    verdict_path = lane_dir / "verdict.py"
    gate_sha, _ = sha256_file(gate_path)
    if gate_sha != FROZEN_DESIGN_GATE_SHA256:
        raise ValueError(
            f"Frozen design_gate.json digest mismatch: got {gate_sha}, expected {FROZEN_DESIGN_GATE_SHA256}"
        )
    verdict_sha, _ = sha256_file(verdict_path)
    if verdict_sha != FROZEN_VERDICT_PY_SHA256:
        raise ValueError(
            f"Frozen verdict.py digest mismatch: got {verdict_sha}, expected {FROZEN_VERDICT_PY_SHA256}"
        )
    return strict_json_loads(gate_path.read_text(encoding="utf-8"))


def verify_ancestry_and_quarantine(
    gate: dict[str, Any], lane_dir: Path = LANE_DIR
) -> dict[str, Any]:
    """Check 70cee3f ancestry and 3/3 quarantine non-ancestry when inside a git checkout."""
    git_root = _find_git_root(lane_dir)
    if git_root is None:
        return {
            "in_git_repo": False,
            "anchor_verified": None,
            "quarantine_clear": None,
            "note": ".git-less mirror copy; snapshot hashes bound directly to frozen design_gate.json.",
        }
    anchor = gate["anchor_commit"]
    rc_anc = subprocess.run(
        ["git", "-C", str(git_root), "merge-base", "--is-ancestor", anchor, "HEAD"],
        capture_output=True,
        check=False,
    ).returncode
    if rc_anc != 0:
        raise ValueError(f"Anchor commit {anchor} is not an ancestor of HEAD (rc={rc_anc})")

    quarantine_results: dict[str, int] = {}
    for q in gate["quarantined_commits_forbidden_ancestors"]:
        rc_q = subprocess.run(
            ["git", "-C", str(git_root), "merge-base", "--is-ancestor", q, "HEAD"],
            capture_output=True,
            check=False,
        ).returncode
        if rc_q == 0:
            raise ValueError(f"Quarantined commit {q} is an ancestor of HEAD!")
        if rc_q != 1:
            raise ValueError(
                f"Quarantine non-ancestry check for {q} failed closed: expected rc==1, got rc={rc_q}"
            )
        quarantine_results[q] = rc_q

    return {
        "in_git_repo": True,
        "anchor_commit": anchor,
        "anchor_verified": True,
        "quarantine_rc": quarantine_results,
        "quarantine_clear": True,
    }


def verify_and_load_pinned_inputs(
    lane_dir: Path = LANE_DIR,
    *,
    verify_git_blobs: bool = True,
) -> tuple[dict[str, Any], dict[str, Any], dict[str, Any]]:
    """Verify frozen gate + all 6/6 vendored snapshots (+ git blobs if in git).

    Returns ``(gate, loaded_blobs, audit_record)``.
    """
    gate = load_frozen_gate(lane_dir)
    ancestry = verify_ancestry_and_quarantine(gate, lane_dir)
    git_root = _find_git_root(lane_dir) if verify_git_blobs else None

    loaded: dict[str, Any] = {}
    pin_records: dict[str, dict[str, Any]] = {}

    for name, info in gate["pinned_upstream_blobs"].items():
        snap_path = lane_dir / info["snapshot_relpath"]
        if not snap_path.is_file():
            raise FileNotFoundError(f"Missing vendored snapshot for {name}: {snap_path}")
        snap_raw = snap_path.read_bytes()
        snap_sha = sha256_bytes(snap_raw)
        if len(snap_raw) != info["bytes"]:
            raise ValueError(
                f"Snapshot byte-length mismatch for {name}: got {len(snap_raw)}, expected {info['bytes']}"
            )
        if snap_sha != info["sha256"]:
            raise ValueError(
                f"Snapshot SHA-256 mismatch for {name}: got {snap_sha}, expected {info['sha256']}"
            )

        git_blob_verified: bool | None = None
        if git_root is not None:
            blob_spec = f"{info['commit']}:{info['repo_path']}"
            git_raw = subprocess.check_output(["git", "-C", str(git_root), "show", blob_spec])
            git_sha = sha256_bytes(git_raw)
            if len(git_raw) != info["bytes"] or git_sha != info["sha256"]:
                raise ValueError(
                    f"Git blob {blob_spec} mismatch: len={len(git_raw)}, sha={git_sha}"
                )
            if git_raw != snap_raw:
                raise ValueError(f"Snapshot bytes differ from git blob {blob_spec}")
            git_blob_verified = True

        loaded[name] = strict_json_loads(snap_raw.decode("utf-8"))
        pin_records[name] = {
            "commit": info["commit"],
            "repo_path": info["repo_path"],
            "snapshot_relpath": info["snapshot_relpath"],
            "bytes": len(snap_raw),
            "sha256": snap_sha,
            "frozen_gate_match": True,
            "git_blob_verified": git_blob_verified,
        }

    audit = {
        "frozen_design_gate_sha256": FROZEN_DESIGN_GATE_SHA256,
        "frozen_verdict_py_sha256": FROZEN_VERDICT_PY_SHA256,
        "ancestry": ancestry,
        "verified_pins_count": len(pin_records),
        "pins": pin_records,
        "all_pins_verified": len(pin_records) == len(gate["pinned_upstream_blobs"]),
    }
    return gate, loaded, audit


def export_snapshots_from_git(lane_dir: Path = LANE_DIR) -> dict[str, str]:
    """One-time helper (in git checkout) to materialize all 6 pinned blobs into inputs/."""
    gate = load_frozen_gate(lane_dir)
    git_root = _find_git_root(lane_dir)
    if git_root is None:
        raise RuntimeError("export_snapshots_from_git requires a git checkout")
    written: dict[str, str] = {}
    for name, info in gate["pinned_upstream_blobs"].items():
        blob_spec = f"{info['commit']}:{info['repo_path']}"
        raw = subprocess.check_output(["git", "-C", str(git_root), "show", blob_spec])
        sha = sha256_bytes(raw)
        if len(raw) != info["bytes"] or sha != info["sha256"]:
            raise ValueError(f"Pinned blob {blob_spec} does not match design_gate.json")
        out_path = lane_dir / info["snapshot_relpath"]
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_bytes(raw)
        written[name] = sha
    return written
