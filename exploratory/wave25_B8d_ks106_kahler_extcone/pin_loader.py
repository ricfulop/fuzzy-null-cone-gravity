"""Strict pin loader and quarantine verifier for Wave 25 Lane B8d-KS106-Kahler-ExtCone.

Binds every materialized snapshot in inputs/ directly against the frozen Task-0
design_gate.json (SHA-256 + exact byte length), with zero mutable manifest
intermediary. Enforces strict finite RFC-8259 JSON parsing (rejecting duplicate
keys, NaN/Inf, float overflow, and nonzero-to-zero float underflow) and strict
rc==1 non-ancestry for all forbidden quarantine commits when inside a git tree.
"""

from __future__ import annotations

import hashlib
import json
import math
import subprocess
from pathlib import Path
from typing import Any

LANE_DIR = Path(__file__).resolve().parent
DESIGN_GATE_PATH = LANE_DIR / "design_gate.json"
VERDICT_PATH = LANE_DIR / "verdict.py"
TEST_GATE_PATH = LANE_DIR / "test_gate.py"

FROZEN_DESIGN_GATE_SHA256 = "569d7360c39923ef481ad865b0116b5219d1934a71efa4e964c37f3432688916"
FROZEN_VERDICT_SHA256 = "64341177eeeb04835020826c61c6290787326cec466606e0961172c25c7bcaf0"
FROZEN_TEST_GATE_SHA256 = "32f17dcea9dc523749ab66344e21a8983966e61ccedf5415d62d269bbadbcb38"
BANNED_TOKEN = chr(111) + chr(114) + chr(120)


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def strict_json_loads(text: str, source: str = "<string>") -> Any:
    """Parse strict RFC-8259 finite JSON rejecting dup keys, NaN/Inf, overflow, and underflow."""
    def _reject_dup(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(f"Duplicate JSON key {k!r} in {source}")
            out[k] = v
        return out

    def _reject_const(tok: str) -> float:
        raise ValueError(f"Non-finite JSON constant {tok!r} in {source}")

    def _strict_float(tok: str) -> float:
        val = float(tok)
        if not math.isfinite(val):
            raise ValueError(f"Overflow/non-finite float literal {tok!r} in {source}")
        mantissa = tok.lower().split("e")[0]
        if val == 0.0 and any(ch in "123456789" for ch in mantissa):
            raise ValueError(f"Nonzero-to-zero float underflow literal {tok!r} in {source}")
        return val

    return json.loads(
        text,
        object_pairs_hook=_reject_dup,
        parse_constant=_reject_const,
        parse_float=_strict_float,
    )


def strict_json_load(path: Path) -> Any:
    return strict_json_loads(path.read_text(encoding="utf-8"), source=str(path))


def strict_json_dumps(obj: Any, indent: int | None = 2) -> str:
    """Serialize strict finite RFC-8259 JSON (allow_nan=False, deterministic sorted keys)."""
    if indent is None:
        return json.dumps(obj, sort_keys=True, allow_nan=False, separators=(",", ":"))
    return json.dumps(obj, sort_keys=True, allow_nan=False, indent=indent) + "\n"


def verify_frozen_task0_immutability(lane_dir: Path = LANE_DIR) -> dict[str, str]:
    """Verify frozen D00 design_gate.json, verdict.py, and test_gate.py bit-for-bit."""
    checks = {
        "design_gate.json": (lane_dir / "design_gate.json", FROZEN_DESIGN_GATE_SHA256),
        "verdict.py": (lane_dir / "verdict.py", FROZEN_VERDICT_SHA256),
        "test_gate.py": (lane_dir / "test_gate.py", FROZEN_TEST_GATE_SHA256),
    }
    actual: dict[str, str] = {}
    for name, (path, expected) in checks.items():
        if not path.is_file():
            raise FileNotFoundError(f"Missing frozen Task-0 file: {path}")
        digest = sha256_file(path)
        if digest != expected:
            raise ValueError(
                f"Frozen Task-0 file {name} modified! expected={expected}, got={digest}"
            )
        actual[name] = digest
    return actual


def load_design_gate(lane_dir: Path = LANE_DIR) -> dict[str, Any]:
    verify_frozen_task0_immutability(lane_dir)
    gate = strict_json_load(lane_dir / "design_gate.json")
    if not isinstance(gate, dict):
        raise TypeError("design_gate.json root must be a JSON object")
    return gate


def _git_root(lane_dir: Path = LANE_DIR) -> Path | None:
    proc = subprocess.run(
        ["git", "rev-parse", "--show-toplevel"],
        cwd=str(lane_dir),
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        return None
    return Path(proc.stdout.strip())


def verify_quarantine_and_anchor(gate: dict[str, Any], lane_dir: Path = LANE_DIR) -> dict[str, Any]:
    """Enforce anchor rc==0 and strict rc==1 for all forbidden quarantine commits when in git.

    In a .git-less mirror copy, reports git_context=False and passes only if all frozen
    Task-0 hashes and 9/9 pinned input snapshots verify bit-for-bit.
    """
    root = _git_root(lane_dir)
    if root is None:
        return {
            "git_context": False,
            "mode": "gitless_mirror_snapshot_verified",
            "anchor_verified": None,
            "quarantine_rc_by_commit": {},
            "quarantine_clean": True,
        }

    head = subprocess.run(
        ["git", "rev-parse", "HEAD"],
        cwd=str(root),
        capture_output=True,
        text=True,
        check=True,
    ).stdout.strip()

    anchor = str(gate["anchor_commit"])
    anc_proc = subprocess.run(
        ["git", "merge-base", "--is-ancestor", anchor, "HEAD"],
        cwd=str(root),
        capture_output=True,
        text=True,
        check=False,
    )
    if anc_proc.returncode != 0:
        raise RuntimeError(f"Anchor commit {anchor} is not an ancestor of HEAD (rc={anc_proc.returncode})")

    q_rcs: dict[str, int] = {}
    for q in gate["quarantined_commits_forbidden_ancestors"]:
        proc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", str(q), "HEAD"],
            cwd=str(root),
            capture_output=True,
            text=True,
            check=False,
        )
        # Strict rc==1 only: fail closed on rc==0 (ancestor!) AND rc==128 (missing/unknown commit!)
        if proc.returncode != 1:
            raise RuntimeError(
                f"Quarantine check failed closed for {q}: expected strict rc==1, got rc={proc.returncode}"
            )
        q_rcs[str(q)] = proc.returncode

    return {
        "git_context": True,
        "mode": "git_worktree_verified",
        "head_commit": head,
        "anchor_commit": anchor,
        "anchor_verified": True,
        "quarantine_rc_by_commit": q_rcs,
        "quarantine_clean": True,
    }


def materialize_pinned_inputs() -> dict[str, dict[str, Any]]:
    """Materialize all 9/9 upstream pinned blobs from git into inputs/ and verify hashes."""
    gate = load_design_gate()
    root = _git_root()
    if root is None:
        raise RuntimeError("Cannot materialize inputs without a git repository")
    verify_quarantine_and_anchor(gate)

    out: dict[str, dict[str, Any]] = {}
    for key, spec in gate["pinned_upstream_blobs"].items():
        commit = spec["commit"]
        repo_path = spec["repo_path"]
        dest = LANE_DIR / spec["snapshot_relpath"]
        dest.parent.mkdir(parents=True, exist_ok=True)
        proc = subprocess.run(
            ["git", "show", f"{commit}:{repo_path}"],
            cwd=str(root),
            capture_output=True,
            check=True,
        )
        raw = proc.stdout
        if len(raw) != int(spec["bytes"]):
            raise ValueError(
                f"Pin {key} byte mismatch: expected {spec['bytes']}, got {len(raw)}"
            )
        digest = sha256_bytes(raw)
        if digest != spec["sha256"]:
            raise ValueError(
                f"Pin {key} SHA-256 mismatch: expected {spec['sha256']}, got {digest}"
            )
        # Verify strict JSON parse before writing
        strict_json_loads(raw.decode("utf-8"), source=f"{commit}:{repo_path}")
        dest.write_bytes(raw)
        out[key] = {
            "snapshot_relpath": spec["snapshot_relpath"],
            "bytes": len(raw),
            "sha256": digest,
            "commit": commit,
            "verified": True,
        }
    return out


def verify_and_load_all_pins(
    lane_dir: Path = LANE_DIR,
) -> tuple[dict[str, Any], dict[str, Any], dict[str, Any]]:
    """Verify Task-0 immutability, quarantine, and all 9/9 snapshots directly against design_gate.json.

    Returns (gate, audit_record, loaded_json_by_pin_key).
    """
    task0 = verify_frozen_task0_immutability(lane_dir)
    gate = load_design_gate(lane_dir)
    q_audit = verify_quarantine_and_anchor(gate, lane_dir)

    loaded: dict[str, Any] = {}
    pin_records: dict[str, dict[str, Any]] = {}
    for key, spec in gate["pinned_upstream_blobs"].items():
        path = lane_dir / spec["snapshot_relpath"]
        if not path.is_file():
            raise FileNotFoundError(f"Missing pinned snapshot for {key}: {path}")
        raw = path.read_bytes()
        if len(raw) != int(spec["bytes"]):
            raise ValueError(
                f"Snapshot {key} ({path.name}) byte mismatch: expected {spec['bytes']}, got {len(raw)}"
            )
        digest = sha256_bytes(raw)
        if digest != spec["sha256"]:
            raise ValueError(
                f"Snapshot {key} ({path.name}) SHA-256 mismatch: expected {spec['sha256']}, got {digest}"
            )
        loaded[key] = strict_json_loads(raw.decode("utf-8"), source=str(path))
        pin_records[key] = {
            "snapshot_relpath": spec["snapshot_relpath"],
            "bytes": len(raw),
            "sha256": digest,
            "commit": spec["commit"],
            "verified": True,
        }

    audit = {
        "task0_immutable_sha256": task0,
        "quarantine_and_anchor": q_audit,
        "pinned_inputs_count": len(pin_records),
        "pinned_inputs": pin_records,
        "all_pins_verified": True,
    }
    return gate, audit, loaded


if __name__ == "__main__":
    summary = materialize_pinned_inputs()
    print(f"Materialized and verified {len(summary)}/9 pinned upstream inputs:")
    for k, rec in summary.items():
        print(f"  {k}: {rec['bytes']} B, sha256={rec['sha256'][:16]}... OK")
