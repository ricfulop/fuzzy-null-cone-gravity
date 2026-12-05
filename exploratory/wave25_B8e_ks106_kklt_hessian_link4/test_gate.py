"""Frozen Task-0 (D00) integrity, 10/10 upstream pin custody, strict JSON, and 6-class verdict test suite for Lane B8e."""
from __future__ import annotations

import hashlib
import os
import subprocess
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
SCRATCH_ROOT = (
    Path(os.environ["WAVE25_SCRATCH_ROOT"])
    if os.environ.get("WAVE25_SCRATCH_ROOT")
    else Path.home() / ".local/share/openresearch/files/scratch-db17dab4"
)
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from verdict import (
    REQUIRED_GATES,
    REQUIRED_TASKS,
    VALID_VERDICTS,
    dumps_strict_json,
    loads_strict_json,
    reduce_b8e_verdict,
)


def _all_done() -> dict[str, str]:
    return {t: "COMPLETED" for t in REQUIRED_TASKS}


def _all_true_gates() -> dict[str, bool]:
    return {
        g: (False if g == "link4_any_mode_or_corridor_excluded" else True)
        for g in REQUIRED_GATES
    }


def test_design_gate_strict_json_schema_and_10of10_upstream_pins() -> None:
    raw = (HERE / "design_gate.json").read_text(encoding="utf-8")
    dg = loads_strict_json(raw)
    assert dg["schema"] == "wave25_B8e_design_gate_v1"
    assert dg["lane"] == "B8e-KS106-KKLT-Hessian-Link4"
    assert dg["immutable_after_freeze"] is True
    assert tuple(dg["required_tasks"]) == REQUIRED_TASKS
    assert tuple(dg["required_gates"]) == REQUIRED_GATES
    assert tuple(dg["valid_verdicts"]) == VALID_VERDICTS

    # Verify deterministic canonical formatting
    assert dumps_strict_json(dg) == raw

    # Verify all 10/10 upstream immutable pins against BOTH scratch and git (when inside git repo)!
    pins = dg["upstream_immutable_pins"]
    assert len(pins) == 10
    has_git = (REPO_ROOT / ".git").exists()
    for slot, info in pins.items():
        sp = SCRATCH_ROOT / info["scratch_relpath"]
        assert sp.exists(), f"Missing scratch pin for {slot}: {sp}"
        s_bytes = sp.read_bytes()
        assert len(s_bytes) == info["bytes"], f"Scratch byte length mismatch on {slot}"
        assert hashlib.sha256(s_bytes).hexdigest() == info["sha256"], f"Scratch SHA mismatch on {slot}"
        if has_git:
            g_bytes = subprocess.check_output(
                ["git", "show", f"{info['commit_ref']}:{info['repo_relpath']}"],
                cwd=str(REPO_ROOT),
            )
            assert g_bytes == s_bytes, f"Git vs scratch byte mismatch on {slot}"


def test_strict_json_rejects_nan_duplicates_overflow_controls_and_nonstr_keys() -> None:
    for bad in (
        '{"a": NaN}',
        '{"a": Infinity}',
        '{"a": -Infinity}',
        '{"a": 1, "a": 2}',
        '{"a": 1e500}',
        '{"a": "\x00"}',
        '{"a": "\x7f"}',
    ):
        with pytest.raises(ValueError):
            loads_strict_json(bad)

    for bad_obj in ({"a": float("nan")}, {"a": float("inf")}, {"a": "\ud800"}, {"a": "\x00"}, {"a": "\x7f"}):
        with pytest.raises((ValueError, UnicodeEncodeError)):
            dumps_strict_json(bad_obj)

    with pytest.raises(TypeError):
        dumps_strict_json({1: "non-str-key"})  # type: ignore[dict-item]


def test_all_six_verdict_classes_reachable_and_monotonic() -> None:
    seen: set[str] = set()

    # 1. BLOCKED (incomplete task or failed E1/E2 check)
    t_inc = _all_done()
    t_inc["E6_figures_reproduce_check_and_tamper_suite"] = "PENDING"
    r1 = reduce_b8e_verdict(t_inc, _all_true_gates())
    assert r1["verdict"] == "BLOCKED" and r1["gate_5_credit"] == "OPEN"
    seen.add(r1["verdict"])

    g_e1_fail = _all_true_gates()
    g_e1_fail["e1_b8d_intake_and_farkas_nogo_verified"] = False
    assert reduce_b8e_verdict(_all_done(), g_e1_fail)["verdict"] == "BLOCKED"

    # 2. OBSTRUCTED_WORLDSHEET_OR_PFAFFIAN_CONTROL
    g_ws = _all_true_gates()
    g_ws["b8e_controlled_worldsheet_and_pfaffian_vacuum_available"] = False
    r2 = reduce_b8e_verdict(_all_done(), g_ws)
    assert r2["verdict"] == "OBSTRUCTED_WORLDSHEET_OR_PFAFFIAN_CONTROL"
    assert r2["gate_5_credit"] == "OPEN"
    assert r2["link3_full_pass_claimed"] is False and r2["link4_day0_pass_claimed"] is False
    seen.add(r2["verdict"])

    g_b8c = _all_true_gates()
    g_b8c["b8c_alpha_prime_and_gv_control_certified"] = False
    assert reduce_b8e_verdict(_all_done(), g_b8c)["verdict"] == "OBSTRUCTED_WORLDSHEET_OR_PFAFFIAN_CONTROL"

    # 3. OBSTRUCTED_HESSIAN_OR_OPEN_D7_SCHUR
    g_hess = _all_true_gates()
    g_hess["hessian_210x210_fd_verified_pos_def"] = False
    r3 = reduce_b8e_verdict(_all_done(), g_hess)
    assert r3["verdict"] == "OBSTRUCTED_HESSIAN_OR_OPEN_D7_SCHUR" and r3["gate_5_credit"] == "OPEN"
    seen.add(r3["verdict"])

    # 4. BULK_105MOD_KKLT_CERTIFIED_LINK4_EXCLUDED
    g_ex = _all_true_gates()
    g_ex["link4_any_mode_or_corridor_excluded"] = True
    g_ex["link4_all_105_modes_and_corridors_survives_day0"] = False
    r4 = reduce_b8e_verdict(_all_done(), g_ex)
    assert r4["verdict"] == "BULK_105MOD_KKLT_CERTIFIED_LINK4_EXCLUDED" and r4["gate_5_credit"] == "EXCLUDED"
    seen.add(r4["verdict"])

    # 5. BULK_105MOD_KKLT_CERTIFIED_CONDITIONAL_OPEN
    g_open = _all_true_gates()
    g_open["coupled_218x218_d7_position_schur_certified"] = False
    r5 = reduce_b8e_verdict(_all_done(), g_open)
    assert r5["verdict"] == "BULK_105MOD_KKLT_CERTIFIED_CONDITIONAL_OPEN" and r5["gate_5_credit"] == "OPEN"
    seen.add(r5["verdict"])

    # 6. FULL_C1_C2_LINK4_SURVIVES_DAY0
    r6 = reduce_b8e_verdict(_all_done(), _all_true_gates())
    assert r6["verdict"] == "FULL_C1_C2_LINK4_SURVIVES_DAY0"
    assert r6["gate_5_credit"] == "SURVIVES_DAY0"
    assert r6["link3_full_pass_claimed"] is True and r6["link4_day0_pass_claimed"] is True
    seen.add(r6["verdict"])

    assert seen == set(VALID_VERDICTS)


def test_non_bool_contradictory_and_unknown_keys_rejected() -> None:
    g_bad_type = dict(_all_true_gates())
    g_bad_type["hessian_210x210_fd_verified_pos_def"] = 1  # type: ignore[assignment]
    with pytest.raises(TypeError):
        reduce_b8e_verdict(_all_done(), g_bad_type)

    g_contra = _all_true_gates()
    g_contra["link4_any_mode_or_corridor_excluded"] = True
    g_contra["link4_all_105_modes_and_corridors_survives_day0"] = True
    with pytest.raises(ValueError, match="Contradictory Link 4 gates"):
        reduce_b8e_verdict(_all_done(), g_contra)

    t_extra = _all_done()
    t_extra["spurious_task"] = "COMPLETED"
    with pytest.raises(ValueError, match="Unknown task keys"):
        reduce_b8e_verdict(t_extra, _all_true_gates())


def test_quarantine_ancestry_and_hygiene() -> None:
    banned = chr(111) + chr(114) + chr(120)
    hardcoded_home = "/" + "users/"
    for p in sorted(HERE.rglob("*")):
        if p.is_file() and "__pycache__" not in p.parts:
            txt = p.read_text("utf-8", errors="ignore").lower()
            assert banned not in txt, f"Banned token in {p.relative_to(HERE)}"
            assert hardcoded_home not in txt, f"Hardcoded user home path in {p.relative_to(HERE)}"

    if (REPO_ROOT / ".git").exists():
        for anc in ("37e2de51", "70cee3ff"):
            rc = subprocess.run(["git", "merge-base", "--is-ancestor", anc, "HEAD"], cwd=str(REPO_ROOT)).returncode
            assert rc == 0, f"Required ancestor {anc} missing: rc={rc}"
        for q in ("c3c4dca", "a0a5f68", "417c8be"):
            rc = subprocess.run(["git", "merge-base", "--is-ancestor", q, "HEAD"], cwd=str(REPO_ROOT)).returncode
            assert rc == 1, f"Strict quarantine rc==1 failed for {q}: got rc={rc}"
