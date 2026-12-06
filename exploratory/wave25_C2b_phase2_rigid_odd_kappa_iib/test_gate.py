"""Task 0 frozen gate tests for Wave 25 C2b Phase 2."""
from __future__ import annotations

import pathlib
import subprocess
import sys

import pytest

PHASE2_DIR = pathlib.Path(__file__).resolve().parent
if str(PHASE2_DIR) not in sys.path:
    sys.path.insert(0, str(PHASE2_DIR))

import verdict as V  # noqa: E402

BANNED = chr(111) + chr(114) + chr(120)
GATE_PATH = PHASE2_DIR / "design_gate.json"


def _done() -> dict[str, str]:
    return {t: "COMPLETED" for t in V.REQUIRED_TASKS}


def _base_gates(**overrides: bool) -> dict[str, bool]:
    g = {
        "rigid_4mod_hessian_pos_def": True,
        "three_gen_chiral_exotic_free_smooth_orientifold": False,
        "tadpole_headroom_positive": True,
        "explicit_pfv_w0_constructed": False,
        "ds_uplift_verified": False,
        "link4_day0_all_corridors_compatible": False,
    }
    g.update(overrides)
    return g


def test_gate_strict_json_and_schema():
    gate = V.loads_strict_json(GATE_PATH.read_text(encoding="utf-8"))
    assert gate["schema"] == "wave25_C2b_phase2_rigid_odd_kappa_gate_v1"
    assert gate["frozen"] is True
    assert set(gate["tasks"].keys()) == set(V.REQUIRED_TASKS)
    assert set(gate["verdict_classes"]) == set(V.VALID_VERDICTS)
    assert len(gate["pinned_link4_receivers"]) == 4


def test_strict_json_rejects_nan_and_duplicates():
    with pytest.raises(ValueError):
        V.loads_strict_json('{"x": NaN}')
    with pytest.raises(ValueError):
        V.loads_strict_json('{"x": -Infinity}')
    with pytest.raises(ValueError):
        V.loads_strict_json('{"k": 1, "k": 2}')


def test_all_five_verdict_classes_reachable():
    # 1. PHASE2_BLOCKED
    inc = _done()
    inc[V.REQUIRED_TASKS[0]] = "PENDING"
    assert V.reduce_phase2_verdict(inc, _base_gates())["verdict"] == "PHASE2_BLOCKED"

    # 2. PHASE2_OBSTRUCTED_SCOPED
    assert V.reduce_phase2_verdict(
        _done(), _base_gates(rigid_4mod_hessian_pos_def=False)
    )["verdict"] == "PHASE2_OBSTRUCTED_SCOPED"

    # 3. PHASE2_PARTIAL_CHIRAL_OR_TADPOLE_OPEN
    assert V.reduce_phase2_verdict(
        _done(), _base_gates(three_gen_chiral_exotic_free_smooth_orientifold=False)
    )["verdict"] == "PHASE2_PARTIAL_CHIRAL_OR_TADPOLE_OPEN"

    # 4. PHASE2_CONDITIONAL_PFV_UPLIFT_OPEN
    assert V.reduce_phase2_verdict(
        _done(),
        _base_gates(
            three_gen_chiral_exotic_free_smooth_orientifold=True,
            tadpole_headroom_positive=True,
            explicit_pfv_w0_constructed=False,
        ),
    )["verdict"] == "PHASE2_CONDITIONAL_PFV_UPLIFT_OPEN"

    # 5. PHASE2_GLOBAL_C1_C2_PASS
    assert V.reduce_phase2_verdict(
        _done(),
        _base_gates(
            rigid_4mod_hessian_pos_def=True,
            three_gen_chiral_exotic_free_smooth_orientifold=True,
            tadpole_headroom_positive=True,
            explicit_pfv_w0_constructed=True,
            ds_uplift_verified=True,
            link4_day0_all_corridors_compatible=True,
        ),
    )["verdict"] == "PHASE2_GLOBAL_C1_C2_PASS"


def test_non_bool_gate_rejected():
    bad = _base_gates()
    bad["rigid_4mod_hessian_pos_def"] = 1  # type: ignore[assignment]
    with pytest.raises(ValueError):
        V.reduce_phase2_verdict(_done(), bad)


def test_quarantine_and_hygiene():
    gate = V.loads_strict_json(GATE_PATH.read_text(encoding="utf-8"))
    for bad in gate["quarantine_forbidden_ancestors"]:
        rc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", bad, "HEAD"],
            cwd=PHASE2_DIR,
            check=False,
        ).returncode
        assert rc != 0, f"Forbidden ancestor {bad} in HEAD"
    for p in PHASE2_DIR.rglob("*"):
        if p.is_file() and "__pycache__" not in p.parts:
            assert BANNED not in p.name.lower(), p.name
            if p.suffix in {".py", ".json", ".tsv", ".md", ".lean"}:
                txt = p.read_text(encoding="utf-8")
                assert BANNED not in txt.lower(), f"Banned token in {p}"
                assert "\x00" not in txt, f"Null byte in {p}"
