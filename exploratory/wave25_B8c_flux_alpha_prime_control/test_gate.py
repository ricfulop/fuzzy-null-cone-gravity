"""Task-0 frozen design-gate & fail-closed verdict verification suite for Lane B8c."""
from __future__ import annotations

import hashlib
import subprocess
import sys
from pathlib import Path
from typing import Any

import pytest

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
SCRATCH_ROOT = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4")
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from verdict import (
    REQUIRED_GATES,
    REQUIRED_TASKS,
    VALID_VERDICTS,
    dumps_strict_json,
    loads_strict_json,
    reduce_b8c_verdict,
)


def _all_done() -> dict[str, str]:
    return {t: "COMPLETED" for t in REQUIRED_TASKS}


def _base_gates(**overrides: Any) -> dict[str, Any]:
    g: dict[str, Any] = {k: True for k in REQUIRED_GATES}
    g["kklt_stabilized_chamber_passed_controls"] = False
    g.update(overrides)
    return g


def test_design_gate_strict_json_and_schema() -> None:
    raw = (HERE / "design_gate.json").read_text(encoding="utf-8")
    gate = loads_strict_json(raw)
    assert gate["schema"] == "wave25_B8c_ks74_flux_alpha_prime_control_design_gate_v1"
    assert gate["owner"] == "swift-photon"
    assert gate["compute_budget"]["remote_spend_usd"] == 0
    assert gate["compute_budget"]["tracked_runs_allowed"] == 0
    assert tuple(gate["required_tasks"]) == REQUIRED_TASKS
    assert tuple(gate["physics_gates"]) == REQUIRED_GATES
    assert tuple(gate["verdict_classes"]) == VALID_VERDICTS
    assert len(gate["upstream_immutable_pins"]) == 9
    for name, pin in gate["upstream_immutable_pins"].items():
        sha = pin["sha256"]
        assert len(sha) == 64 and all(c in "0123456789abcdef" for c in sha), f"Bad sha for {name}"


def test_upstream_pins_match_scratch_and_git_custody() -> None:
    gate = loads_strict_json((HERE / "design_gate.json").read_text(encoding="utf-8"))
    has_git = (REPO_ROOT / ".git").exists()
    for name, pin in gate["upstream_immutable_pins"].items():
        scr = SCRATCH_ROOT / pin["scratch_relpath"]
        if scr.exists():
            got = hashlib.sha256(scr.read_bytes()).hexdigest()
            assert got == pin["sha256"], f"Scratch SHA mismatch for {name}"
        if has_git:
            proc = subprocess.run(
                ["git", "show", f"{pin['commit_ref']}:{pin['repo_relpath']}"],
                cwd=str(REPO_ROOT),
                capture_output=True,
                check=True,
            )
            got_git = hashlib.sha256(proc.stdout).hexdigest()
            assert got_git == pin["sha256"], f"Git custody SHA mismatch for {name}"


def test_strict_json_rejects_nan_duplicates_overflow_surrogates_and_nonstr_keys() -> None:
    with pytest.raises(ValueError):
        loads_strict_json('{"a": 1, "a": 2}')
    with pytest.raises(ValueError):
        loads_strict_json('{"a": {"b": 1, "b": 2}}')
    with pytest.raises(ValueError):
        loads_strict_json('{"x": NaN}')
    with pytest.raises(ValueError):
        loads_strict_json('{"x": Infinity}')
    with pytest.raises(ValueError):
        loads_strict_json('{"x": 1e400}')
    with pytest.raises(ValueError):
        loads_strict_json('{"x": "a\x00b"}')
    with pytest.raises(TypeError):
        dumps_strict_json({1: "a"})  # type: ignore[dict-item]
    with pytest.raises(UnicodeEncodeError):
        dumps_strict_json({"\ud800": 1})
    with pytest.raises(ValueError):
        dumps_strict_json({"x": float("nan")})
    assert loads_strict_json(dumps_strict_json({"ok": [1, 2.5, True, None]})) == {"ok": [1, 2.5, True, None]}


def test_verdict_reducer_reachability_and_fail_closed() -> None:
    ts_inc = _all_done()
    ts_inc[REQUIRED_TASKS[0]] = "PENDING"
    v_blk = reduce_b8c_verdict(ts_inc, _base_gates())
    assert v_blk["verdict"] == "BLOCKED"
    assert v_blk["alpha_prime_gv_control_certified"] is False

    v_blk2 = reduce_b8c_verdict(_all_done(), _base_gates(ks74_04_m_lattice_101_3_obstruction_certified=False))
    assert v_blk2["verdict"] == "BLOCKED"

    v_obs = reduce_b8c_verdict(_all_done(), _base_gates(), stabilized_chamber_available=False)
    assert v_obs["verdict"] == "FLUX_BOUND_AND_ALPHA_PRIME_OBSTRUCTED"
    assert v_obs["alpha_prime_gv_control_certified"] is False
    assert v_obs["link3_full_pass_claimed"] is False
    assert v_obs["link4_day0_pass_claimed"] is False

    v_obs2 = reduce_b8c_verdict(_all_done(), _base_gates(), stabilized_chamber_available=True)
    assert v_obs2["verdict"] == "FLUX_BOUND_AND_ALPHA_PRIME_OBSTRUCTED"
    assert v_obs2["alpha_prime_gv_control_certified"] is False

    v_full = reduce_b8c_verdict(
        _all_done(),
        _base_gates(kklt_stabilized_chamber_passed_controls=True),
        stabilized_chamber_available=True,
    )
    assert v_full["verdict"] == "FULL_B8C_FLUX_AND_ALPHA_PRIME_CERTIFIED"
    assert v_full["alpha_prime_gv_control_certified"] is True
    assert v_full["link3_full_pass_claimed"] is False
    assert v_full["link4_day0_pass_claimed"] is False

    with pytest.raises(TypeError):
        reduce_b8c_verdict(_all_done(), _base_gates(bbhl_negative_xi_lvs_obstructed=1))
    with pytest.raises(TypeError):
        reduce_b8c_verdict(_all_done(), _base_gates(), stabilized_chamber_available="no")  # type: ignore[arg-type]
    with pytest.raises(ValueError):
        reduce_b8c_verdict(
            _all_done(),
            _base_gates(kklt_stabilized_chamber_passed_controls=True),
            stabilized_chamber_available=False,
        )


def test_quarantine_and_hygiene() -> None:
    banned = chr(111) + chr(114) + chr(120)
    for p in HERE.glob("*"):
        if p.is_file():
            raw = p.read_bytes()
            assert b"\x00" not in raw, f"NUL byte in {p.name}"
            assert banned not in raw.decode("utf-8").lower(), f"Banned token in {p.name}"
    if (REPO_ROOT / ".git").exists():
        gate = loads_strict_json((HERE / "design_gate.json").read_text(encoding="utf-8"))
        anc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", gate["required_ancestor"], "HEAD"],
            cwd=str(REPO_ROOT),
            capture_output=True,
        )
        assert anc.returncode == 0
        for bad in gate["quarantine_forbidden_ancestors"]:
            proc = subprocess.run(
                ["git", "merge-base", "--is-ancestor", bad, "HEAD"],
                cwd=str(REPO_ROOT),
                capture_output=True,
            )
            assert proc.returncode == 1, f"Quarantined ancestor {bad} detected!"
