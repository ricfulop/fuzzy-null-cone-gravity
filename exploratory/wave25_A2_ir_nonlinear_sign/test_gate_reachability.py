"""Pre-sweep design gate, reachability, hygiene, and Lean 4.36.0 verification."""

from __future__ import annotations

import json
import os
import subprocess
import tempfile
from pathlib import Path
import pytest

from verdict import VALID_VERDICTS, compute_verdict

ROOT = Path(__file__).resolve().parent
LEAN_BIN = Path(
    "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
)
BANNED_TOKEN = chr(111) + chr(114) + chr(120)
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


def _load_gate() -> dict:
    raw = (ROOT / "design_gate.json").read_text(encoding="utf-8")
    return json.loads(raw)


def test_design_gate_strict_json_and_schema() -> None:
    gate = _load_gate()
    # Re-serialize strictly under RFC-8259
    dumped = json.dumps(gate, allow_nan=False)
    assert isinstance(dumped, str) and len(dumped) > 100
    assert gate["budget"]["remote_usd"] == 0.0
    assert gate["errata_compliance"]["push_or_pr_allowed"] is False
    assert set(gate["verdict_classes"]) == set(VALID_VERDICTS)


def test_hygiene_no_banned_token_or_control_bytes() -> None:
    for path in ROOT.rglob("*"):
        if not path.is_file():
            continue
        if path.suffix in {".png", ".pdf", ".pyc"} or "__pycache__" in path.parts:
            continue
        data = path.read_bytes()
        assert BANNED_TOKEN.encode("ascii") not in data.lower(), (
            f"Banned token found in {path}"
        )
        for b in data:
            if b < 0x20 and b not in (0x09, 0x0A, 0x0D):
                raise AssertionError(f"Control byte {hex(b)} in {path}")
            if b == 0x7F:
                raise AssertionError(f"DEL byte 0x7F in {path}")


def test_decisions_tsv_no_duplicates() -> None:
    lines = [
        ln.strip()
        for ln in (ROOT / "decisions.tsv").read_text(encoding="utf-8").splitlines()
        if ln.strip()
    ]
    assert len(lines) >= 2
    ids = [ln.split("\t")[0] for ln in lines[1:]]
    assert len(ids) == len(set(ids)), f"Duplicate decision IDs: {ids}"


def test_verdict_reachability_all_classes() -> None:
    gate = _load_gate()

    # 1. INCOMPLETE
    res_inc = compute_verdict(
        {
            "M1_BRIDGE_LEAN": "PASS",
            "M2_STRIPPED_IR": "OPEN",
            "M3_DD_STRIP": "PASS",
            "M4_NONLINEAR_SDP": "PASS",
        },
        {"t6_positive_retained": True},
        gate,
    )
    assert res_inc["overall_verdict"] == "INCOMPLETE"

    # 2. SIGN_ESCAPE_T6
    res_t6 = compute_verdict(
        {
            "M1_BRIDGE_LEAN": "PASS",
            "M2_STRIPPED_IR": "PASS",
            "M3_DD_STRIP": "PASS",
            "M4_NONLINEAR_SDP": "PASS",
        },
        {
            "best_abs_g0_ir_scalar": 1.8,
            "best_abs_g0_ir_mhv": 1.9,
            "best_abs_g0_dd_strip": 2.1,
            "best_abs_g0_nonlinear_sdp": 40.0,
            "t6_positive_retained": True,
            "nonlinear_symmetry_broken": True,
            "mhv_certified_valid": True,
        },
        gate,
    )
    assert res_t6["overall_verdict"] == "SIGN_ESCAPE_T6"
    assert res_t6["c5_sign_upgrade_ready"] is True
    assert res_t6["control_exclusions"]["reverse_T6"] is True

    # 3. SIGN_ESCAPE_STRONG
    res_strong = compute_verdict(
        {
            "M1_BRIDGE_LEAN": "PASS",
            "M2_STRIPPED_IR": "PASS",
            "M3_DD_STRIP": "PASS",
            "M4_NONLINEAR_SDP": "PARTIAL",
        },
        {
            "best_abs_g0_ir_scalar": 35.0,
            "best_abs_g0_ir_mhv": 42.0,
            "best_abs_g0_dd_strip": 45.0,
            "best_abs_g0_nonlinear_sdp": 180.0,
            "t6_positive_retained": True,
            "nonlinear_symmetry_broken": True,
            "mhv_certified_valid": True,
        },
        gate,
    )
    assert res_strong["overall_verdict"] == "SIGN_ESCAPE_STRONG"
    assert res_strong["control_exclusions"]["negative_g0_hundred"] is True
    assert res_strong["control_exclusions"]["reverse_T6"] is False

    # 4. SIGN_ESCAPE_PARTIAL
    res_partial = compute_verdict(
        {
            "M1_BRIDGE_LEAN": "PASS",
            "M2_STRIPPED_IR": "PARTIAL",
            "M3_DD_STRIP": "PARTIAL",
            "M4_NONLINEAR_SDP": "PASS",
        },
        {
            "best_abs_g0_ir_scalar": 150.0,
            "best_abs_g0_ir_mhv": 1.0,  # uncertified estimate MUST NOT exclude reverse_T6
            "best_abs_g0_dd_strip": 120.0,
            "best_abs_g0_nonlinear_sdp": 190.0,
            "t6_positive_retained": True,
            "nonlinear_symmetry_broken": True,
            "mhv_certified_valid": False,
        },
        gate,
    )
    assert res_partial["overall_verdict"] == "SIGN_ESCAPE_PARTIAL"
    assert res_partial["control_exclusions"]["reverse_T6"] is False
    assert res_partial["best_mhv_abs_g0"] == 190.0
    assert res_partial["best_scalar_abs_g2"] == 120.0

    # 4b. Channel-isolation & x_max=4 regression (per cross-lab review #333):
    # Scalar M3 (24.14) MUST NOT contaminate MHV control_exclusions or upgrade x_max=4 (304.31)
    # from SIGN_ESCAPE_PARTIAL to SIGN_ESCAPE_STRONG.
    res_xmax4 = compute_verdict(
        {
            "M1_BRIDGE_LEAN": "PASS",
            "M2_STRIPPED_IR": "PARTIAL",
            "M3_DD_STRIP": "PASS",
            "M4_NONLINEAR_SDP": "PASS",
        },
        {
            "best_abs_g0_ir_scalar": 334.94,
            "best_abs_g0_ir_mhv": 1.06,
            "best_abs_g0_dd_strip": 24.14,
            "best_abs_g0_nonlinear_sdp": 304.31,
            "m4_mhv_interval_1_800": {"g0_min": -304.31, "g0_max": 397.74},
            "nonlinear_symmetry_broken": True,
            "mhv_certified_valid": False,
        },
        gate,
    )
    assert res_xmax4["overall_verdict"] == "SIGN_ESCAPE_PARTIAL"
    assert res_xmax4["control_exclusions"]["negative_g0_hundred"] is False
    assert res_xmax4["headline_provenance"]["best_scalar_channel_bound"] == 24.14
    assert res_xmax4["headline_provenance"]["t6_positive_retained"] is True
    assert res_xmax4["headline_provenance"]["t6_retention_source"] == "measured_m4_mhv_interval"

    # 4c. Measured T6 retention check: if g0_max < T6 (+2.404), t6_positive_retained MUST flip False
    res_no_t6 = compute_verdict(
        {
            "M1_BRIDGE_LEAN": "PASS",
            "M2_STRIPPED_IR": "PARTIAL",
            "M3_DD_STRIP": "PASS",
            "M4_NONLINEAR_SDP": "PASS",
        },
        {
            "best_abs_g0_nonlinear_sdp": 19.68,
            "m4_mhv_interval_1_800": {"g0_min": -19.68, "g0_max": 1.0},
            "nonlinear_symmetry_broken": True,
            "mhv_certified_valid": False,
        },
        gate,
    )
    assert res_no_t6["headline_provenance"]["t6_positive_retained"] is False
    assert res_no_t6["control_exclusions"]["negative_g0_hundred"] is False
    assert res_no_t6["overall_verdict"] == "SIGN_ESCAPE_PARTIAL"

    # 5. SIGN_ESCAPE_FAIL
    res_fail = compute_verdict(
        {
            "M1_BRIDGE_LEAN": "PASS",
            "M2_STRIPPED_IR": "FAIL",
            "M3_DD_STRIP": "FAIL",
            "M4_NONLINEAR_SDP": "FAIL",
        },
        {
            "best_abs_g0_ir_scalar": 500.0,
            "t6_positive_retained": True,
            "nonlinear_symmetry_broken": False,
        },
        gate,
    )
    assert res_fail["overall_verdict"] == "SIGN_ESCAPE_FAIL"


def test_single_grade_mutation_flips_verdict() -> None:
    gate = _load_gate()
    base_grades = {
        "M1_BRIDGE_LEAN": "PASS",
        "M2_STRIPPED_IR": "PASS",
        "M3_DD_STRIP": "PASS",
        "M4_NONLINEAR_SDP": "PASS",
    }
    metrics = {
        "best_abs_g0_ir_scalar": 1.8,
        "best_abs_g0_ir_mhv": 1.9,
        "best_abs_g0_dd_strip": 2.1,
        "best_abs_g0_nonlinear_sdp": 40.0,
        "t6_positive_retained": True,
        "nonlinear_symmetry_broken": True,
        "mhv_certified_valid": True,
    }
    assert compute_verdict(base_grades, metrics, gate)["overall_verdict"] == "SIGN_ESCAPE_T6"

    mutated = dict(base_grades)
    mutated["M1_BRIDGE_LEAN"] = "FAIL"
    assert compute_verdict(mutated, metrics, gate)["overall_verdict"] == "SIGN_ESCAPE_FAIL"

    mutated2 = dict(base_grades)
    mutated2["M3_DD_STRIP"] = "OPEN"
    assert compute_verdict(mutated2, metrics, gate)["overall_verdict"] == "INCOMPLETE"


def test_lean_compiles_cleanly_and_kills_four_mutations() -> None:
    lean_file = ROOT / "lean" / "Wave25A2.lean"
    source = lean_file.read_text(encoding="utf-8")
    assert "sorry" not in source
    assert "native_decide" not in source

    env = dict(os.environ, ELAN_OFFLINE="1")
    proc = subprocess.run(
        [str(LEAN_BIN), str(lean_file)],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )
    assert proc.returncode == 0, f"Lean failed:\n{proc.stdout}\n{proc.stderr}"
    assert proc.stderr.strip() == "", f"Unexpected Lean stderr: {proc.stderr}"
    assert "warning:" not in proc.stdout.lower(), f"Lean warnings:\n{proc.stdout}"

    # Verify axioms subset for every #print axioms line
    axiom_lines = [
        ln for ln in proc.stdout.splitlines() if "depend" in ln and "Wave25A2." in ln
    ]
    assert len(axiom_lines) == 12
    for ln in axiom_lines:
        if "does not depend on any axioms" in ln:
            continue
        bracket = ln.split("[", 1)[1].rsplit("]", 1)[0]
        used = {tok.strip() for tok in bracket.split(",") if tok.strip()}
        assert used <= ALLOWED_AXIOMS, f"Disallowed axioms: {used}"

    # Verify 4 live breaking mutations
    mutations = [
        ("dotInt a (reflectBox cap r) = - dotInt a r", "dotInt a (reflectBox cap r) = dotInt a r"),
        ("¬ (-R = B + (-g) + D * ((2 * S - I) - S) + R_mid)", "-R = B + (-g) + D * ((2 * S - I) - S) + R_mid"),
        ("(8 * 8 : Int) = 2 * 32", "(8 * 8 : Int) = 2 * 31"),
        ("657 * 5 < 8752 ∧ 450 * 5 < 2503", "657 * 5 < 8752 ∧ 550 * 5 < 2503"),
    ]
    with tempfile.TemporaryDirectory() as td:
        for idx, (old, new) in enumerate(mutations):
            assert old in source, f"Mutation target {idx} not found"
            mut_path = Path(td) / f"mut_{idx}.lean"
            mut_path.write_text(source.replace(old, new, 1), encoding="utf-8")
            mproc = subprocess.run(
                [str(LEAN_BIN), str(mut_path)],
                capture_output=True,
                text=True,
                env=env,
                check=False,
            )
            assert mproc.returncode != 0, f"Mutation {idx} unexpectedly compiled!"


def test_clarabel_one_cone_smoke() -> None:
    """Smoke test for Clarabel SOCP array casting, residuals, and RFC-8259 serialization."""
    from nonlinear_sdp import _build_ir_safe_row_and_dispersion, evaluate_pair

    tiny = _build_ir_safe_row_and_dispersion(J_max=2, N_x=6)
    lin = evaluate_pair(tiny, 0.05, "linear_box")
    nl = evaluate_pair(tiny, 0.05, "nonlinear_with_born")
    assert lin["ok"] and nl["ok"]
    assert lin["reflection_asymmetry_rel"] < 1e-8
    assert nl["max_dual_residual"] < 1e-6
    assert nl["max_unitarity_violation"] < 1e-6
    serialized = json.dumps({"lin": lin, "nl": nl}, allow_nan=False)
    assert isinstance(serialized, str) and len(serialized) > 50

    # Forced unsolved/infeasible endpoint (Born amplitude > 1 exceeds unitarity disk)
    # Must serialize strictly under RFC-8259 with JSON null, never NaN/Inf.
    infeas = evaluate_pair(tiny, 50.0, "nonlinear_with_born")
    assert infeas["ok"] is False
    assert infeas["g0_min"] is None and infeas["g0_max"] is None
    infeas_json = json.dumps(infeas, allow_nan=False)
    assert "null" in infeas_json and "NaN" not in infeas_json and "Infinity" not in infeas_json


def test_m2_nonpositive_tail_sentinel_strict_json() -> None:
    """Verify M2 emits JSON null (never inf/nan) when lead_b3_coeff <= 0."""
    import numpy as np
    from ir_stripped import _hankel_tail_certificate

    # f(u) = (1-u)^2 * (1 + 5u) has f'(0) = (+5 - 2)/q_max > 0 => lead_b3_coeff < 0
    tc = _hankel_tail_certificate(np.array([1.0, 5.0]), q_max=0.5, edge_power=2, b_check_max=40.0)
    assert tc["lead_b3_coeff"] < 0.0
    assert tc["b_cert_threshold"] is None
    assert tc["certified_all_b_positive"] is False
    raw = json.dumps(tc, allow_nan=False)
    assert '"b_cert_threshold": null' in raw
