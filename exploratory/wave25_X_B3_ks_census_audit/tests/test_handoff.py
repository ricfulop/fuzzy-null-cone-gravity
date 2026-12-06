"""Determinism, full leaf-tamper, and input-mutation suite for wave25_handoff.json."""

from __future__ import annotations

import copy
import hashlib
import json
import os
import pathlib
import subprocess
import sys

import pytest

AUDIT_DIR = pathlib.Path(__file__).resolve().parents[1]
if str(AUDIT_DIR) not in sys.path:
    sys.path.insert(0, str(AUDIT_DIR))

from build_handoff import build_handoff  # noqa: E402
from verdict import compute_verdict  # noqa: E402


def _strict_load(path: pathlib.Path) -> dict:
    return json.loads(
        path.read_text(encoding="utf-8"),
        parse_constant=lambda c: (_ for _ in ()).throw(ValueError(c)),
    )


def _iter_leaf_paths(obj, prefix: tuple = ()):
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from _iter_leaf_paths(v, prefix + (k,))
    elif isinstance(obj, list):
        for idx, v in enumerate(obj):
            yield from _iter_leaf_paths(v, prefix + (idx,))
    else:
        yield prefix, obj


def _mutate_at(obj, path: tuple):
    cur = obj
    for key in path[:-1]:
        cur = cur[key]
    last = path[-1]
    val = cur[last]
    if isinstance(val, bool):
        cur[last] = not val
    elif isinstance(val, int):
        cur[last] = val + 1
    elif isinstance(val, float):
        cur[last] = val + 1.0
    elif isinstance(val, str):
        cur[last] = "TAMPERED_" + val
    elif val is None:
        cur[last] = "TAMPERED"
    else:
        raise TypeError(f"Unexpected leaf type {type(val)} at {path}")


def test_reproduce_check_is_byte_identical() -> None:
    env = dict(
        os.environ,
        OMP_NUM_THREADS="2",
        OPENBLAS_NUM_THREADS="2",
        MKL_NUM_THREADS="2",
        ELAN_OFFLINE="1",
        PYTHONDONTWRITEBYTECODE="1",
    )
    res = subprocess.run(
        [sys.executable, "-B", "reproduce.py", "--check"],
        cwd=AUDIT_DIR,
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    assert res.returncode == 0, res.stdout + res.stderr
    assert '"check": "PASS"' in res.stdout


def test_every_handoff_leaf_tamper_detected() -> None:
    committed = _strict_load(AUDIT_DIR / "wave25_handoff.json")
    fresh = build_handoff()
    assert committed == fresh

    leaves = list(_iter_leaf_paths(committed))
    assert len(leaves) >= 45

    for path, _ in leaves:
        tampered = copy.deepcopy(committed)
        _mutate_at(tampered, path)
        assert tampered != fresh, f"Tamper at {path} failed to alter handoff"


def test_mutating_pinned_results_breaks_sha256_and_verdict() -> None:
    committed = _strict_load(AUDIT_DIR / "wave25_handoff.json")
    p1_p3_bytes = (AUDIT_DIR / "results" / "p1_p3_audit.json").read_bytes()
    actual_sha = hashlib.sha256(p1_p3_bytes).hexdigest()
    assert committed["pinned_outputs_sha256"]["p1_p3_audit_json"] == actual_sha

    mutated = copy.deepcopy(json.loads(p1_p3_bytes.decode("utf-8")))
    mutated["P2"]["grade"] = "FAIL"
    mutated_sha = hashlib.sha256(json.dumps(mutated).encode("utf-8")).hexdigest()
    assert mutated_sha != actual_sha

    flipped = compute_verdict(
        {
            "P1_provenance_freeze_and_replay": mutated["P1"]["grade"],
            "P2_independent_census_and_mirror_symmetry": mutated["P2"]["grade"],
            "P3_independent_b2_replay_and_lefschetz_reconciliation": mutated["P3"]["grade"],
            "P4_f0_open_limit_and_lean_formalization": "VERIFIED_PASS",
            "P5_figures_tamper_and_mirror": "VERIFIED_PASS",
        }
    )
    assert flipped["overall_verdict"] == "REFUTED"
