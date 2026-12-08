"""Read-only loader of the W26-1R2 gate (W43 AMD-01 patch) for live scoring in the W46-XFERMIONSCAT audit.

The gate module is loaded by file path after its SHA-256, the certified-bounds SHA-256 (BOUNDS_SHA256) and the
AMD-01 acceptance record are checked against design_gate.json; nothing is written to the gate lane.
"""
from __future__ import annotations

import hashlib
import importlib.util
import json
from pathlib import Path

LANE = Path(__file__).resolve().parent
REPO = LANE.parents[1]
GATE_PY_REL = "exploratory/wave43_w26_1r2_uv_gate_patch/uv_eft_gate.py"
BOUNDS_REL = "exploratory/wave43_w26_1r2_uv_gate_patch/results/gate_bounds.json"
AMD01_REL = "artifacts/wave43-w26-1r2-amd01-acceptance-2026-12-08.json"
BOUNDS_SHA256 = "eef277c3d55623d3aa6ae8c5be7b859f43c15f14afe800641720a100adaf2eb1"


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def pinned() -> dict:
    gate = json.loads((LANE / "design_gate.json").read_text(encoding="utf-8"))
    return gate["read_only_inputs_sha256"]


def verify() -> dict:
    pins = pinned()
    rows = {}
    ok = True
    for rel, want in sorted(pins.items()):
        got = sha256(REPO / rel)
        rows[rel] = {"expected": want, "actual": got, "ok": got == want}
        ok = ok and got == want
    amd = json.loads((REPO / AMD01_REL).read_text(encoding="utf-8"))
    bounds_ok = pins[BOUNDS_REL] == BOUNDS_SHA256
    return {"files": rows, "all_ok": bool(ok and bounds_ok), "bounds_sha256_matches_task": bounds_ok,
            "amd01_record_keys": sorted(amd)[:12]}


def load():
    """Return the gate module after the SHA checks (raises if any pinned input differs)."""
    chk = verify()
    if not chk["all_ok"]:
        raise RuntimeError("pinned W26-1R2 inputs differ: " + json.dumps(chk["files"], sort_keys=True))
    spec = importlib.util.spec_from_file_location("w46_readonly_uv_eft_gate", REPO / GATE_PY_REL)
    if spec is None or spec.loader is None:
        raise RuntimeError("cannot load the W26-1R2 gate")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod
