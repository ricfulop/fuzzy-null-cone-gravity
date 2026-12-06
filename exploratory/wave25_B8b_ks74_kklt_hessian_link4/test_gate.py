"""Task-0 frozen design-gate & fail-closed verdict verification suite for Lane B8b."""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path
from typing import Any

import pytest

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from verdict import (
    REQUIRED_GATES,
    REQUIRED_TASKS,
    VALID_VERDICTS,
    dumps_strict_json,
    loads_strict_json,
    reduce_b8b_verdict,
)


def _all_done() -> dict[str, str]:
    return {t: "COMPLETED" for t in REQUIRED_TASKS}


def _base_gates(**overrides: Any) -> dict[str, Any]:
    g: dict[str, Any] = {k: False for k in REQUIRED_GATES}
    g["h1_ckm94_pairing_calibration_pass"] = True
    g["h2_ker_q_nullspace_control_pass"] = True
    g.update(overrides)
    return g


def test_design_gate_strict_json_and_schema() -> None:
    raw = (HERE / "design_gate.json").read_text(encoding="utf-8")
    gate = loads_strict_json(raw)
    assert gate["schema"] == "wave25_B8b_ks74_kklt_hessian_link4_design_gate_v1"
    assert gate["owner"] == "boron"
    assert gate["compute_budget"]["remote_spend_usd"] == 0
    assert gate["compute_budget"]["tracked_runs_allowed"] == 0
    assert tuple(gate["required_tasks"]) == REQUIRED_TASKS
    assert tuple(gate["physics_gates"]) == REQUIRED_GATES
    assert tuple(gate["verdict_classes"]) == VALID_VERDICTS
    assert len(gate["upstream_immutable_pins"]) == 7
    for name, pin in gate["upstream_immutable_pins"].items():
        sha = pin["sha256"]
        assert len(sha) == 64 and all(c in "0123456789abcdef" for c in sha), f"Bad sha for {name}"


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


def test_all_six_verdict_classes_reachable_and_monotonic() -> None:
    # 1) BLOCKED (incomplete task or failed H1/H2 control)
    ts_inc = _all_done()
    ts_inc[REQUIRED_TASKS[0]] = "PENDING"
    assert reduce_b8b_verdict(ts_inc, _base_gates())["verdict"] == "BLOCKED"
    assert reduce_b8b_verdict(_all_done(), _base_gates(h1_ckm94_pairing_calibration_pass=False))["verdict"] == "BLOCKED"
    assert reduce_b8b_verdict(_all_done(), _base_gates(h2_ker_q_nullspace_control_pass=False))["verdict"] == "BLOCKED"

    # 2) OBSTRUCTED_NEUTRAL_RANK_OR_ALIGNMENT
    v2 = reduce_b8b_verdict(_all_done(), _base_gates(b8a_stretched_aligned_chamber_available=False))
    assert v2["verdict"] == "OBSTRUCTED_NEUTRAL_RANK_OR_ALIGNMENT"
    assert v2["gate_5_credit"] == "OPEN"

    # 3) OBSTRUCTED_HESSIAN_OR_CONTROL (x_I <= 2 or non-pos-def 146x146 or failed alpha'/GV)
    v3 = reduce_b8b_verdict(
        _all_done(),
        _base_gates(
            b8a_stretched_aligned_chamber_available=True,
            forward_73mod_diw_converged_and_x_gt_2=False,
        ),
    )
    assert v3["verdict"] == "OBSTRUCTED_HESSIAN_OR_CONTROL"

    # 4) BULK_73MOD_KKLT_CERTIFIED_LINK4_EXCLUDED (any 1 of 73 modes excluded per #3068)
    v4 = reduce_b8b_verdict(
        _all_done(),
        _base_gates(
            b8a_stretched_aligned_chamber_available=True,
            forward_73mod_diw_converged_and_x_gt_2=True,
            hessian_146x146_fd_verified_pos_def=True,
            b8c_alpha_prime_and_gv_control_certified=True,
            link4_any_mode_or_corridor_excluded=True,
        ),
    )
    assert v4["verdict"] == "BULK_73MOD_KKLT_CERTIFIED_LINK4_EXCLUDED"
    assert v4["gate_5_credit"] == "EXCLUDED"

    # 5) BULK_73MOD_KKLT_CERTIFIED_CONDITIONAL_OPEN (certified bulk, local S / torsion / dS open)
    v5 = reduce_b8b_verdict(
        _all_done(),
        _base_gates(
            b8a_stretched_aligned_chamber_available=True,
            forward_73mod_diw_converged_and_x_gt_2=True,
            hessian_146x146_fd_verified_pos_def=True,
            b8c_alpha_prime_and_gv_control_certified=True,
            link4_all_73_modes_and_corridors_survives_day0=True,
        ),
    )
    assert v5["verdict"] == "BULK_73MOD_KKLT_CERTIFIED_CONDITIONAL_OPEN"
    assert v5["link3_full_pass_claimed"] is False

    # 6) FULL_C1_C2_LINK4_SURVIVES_DAY0 (requires every gate True and excluded=False)
    v6 = reduce_b8b_verdict(
        _all_done(),
        _base_gates(
            b8a_stretched_aligned_chamber_available=True,
            forward_73mod_diw_converged_and_x_gt_2=True,
            hessian_146x146_fd_verified_pos_def=True,
            b8c_alpha_prime_and_gv_control_certified=True,
            unconditional_73_zero_flux_and_torsion_verified=True,
            local_S_quiver_and_ds_uplift_verified=True,
            link4_all_73_modes_and_corridors_survives_day0=True,
        ),
    )
    assert v6["verdict"] == "FULL_C1_C2_LINK4_SURVIVES_DAY0"
    assert v6["gate_5_credit"] == "SURVIVES_DAY0"
    assert v6["link3_full_pass_claimed"] is True


def test_non_bool_and_contradictory_gates_rejected() -> None:
    bad_int = _base_gates(b8a_stretched_aligned_chamber_available=1)
    with pytest.raises(TypeError):
        reduce_b8b_verdict(_all_done(), bad_int)
    contradictory = _base_gates(
        link4_any_mode_or_corridor_excluded=True,
        link4_all_73_modes_and_corridors_survives_day0=True,
    )
    with pytest.raises(ValueError):
        reduce_b8b_verdict(_all_done(), contradictory)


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
