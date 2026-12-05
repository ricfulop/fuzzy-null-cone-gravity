"""Pre-sweep design gate, verdict reachability, channel-isolation, hygiene, and Lean 4.36.0 tests for Wave 25 A2b."""

from __future__ import annotations

import json
import os
import subprocess
import tempfile
from pathlib import Path

from verdict import VALID_VERDICTS, compute_verdict

ROOT = Path(__file__).resolve().parent
LEAN_BIN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
BANNED_TOKEN = chr(111) + chr(114) + chr(120)
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


def _load_gate() -> dict:
    return json.loads((ROOT / "design_gate.json").read_text(encoding="utf-8"))


def test_design_gate_strict_json_and_schema() -> None:
    gate = _load_gate()
    raw = json.dumps(gate, allow_nan=False)
    assert len(raw) > 200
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
        assert BANNED_TOKEN.encode("ascii") not in data.lower(), f"Banned token in {path}"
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
    assert len(lines) >= 5
    ids = [ln.split("\t")[0] for ln in lines[1:]]
    assert len(ids) == len(set(ids))


def test_verdict_reachability_all_five_classes() -> None:
    gate = _load_gate()

    # 1. INCOMPLETE
    v_inc = compute_verdict(
        {
            "M1_LEAN_STRUCTURAL": "PASS",
            "M2_SPINNING_DD_STRIP": "OPEN",
            "M3_CROSSING_NONLINEAR_MHV": "PASS",
            "M4_CHANNEL_SYNTHESIS": "PASS",
        },
        {},
        gate,
    )
    assert v_inc["overall_verdict"] == "INCOMPLETE"

    # 2. A2B_T6_CERTIFIED
    v_t6 = compute_verdict(
        {
            "M1_LEAN_STRUCTURAL": "PASS",
            "M2_SPINNING_DD_STRIP": "PASS",
            "M3_CROSSING_NONLINEAR_MHV": "PASS",
            "M4_CHANNEL_SYNTHESIS": "PASS",
        },
        {
            "m3_crossing_mhv_abs_g0": 2.1,
            "m3_mhv_interval_1_800": {"g0_min": -2.1, "g0_max": 25.0},
            "m3_jmax_invariance_broken": True,
            "m2_hh_dd_strip_certified": False,
        },
        gate,
    )
    assert v_t6["overall_verdict"] == "A2B_T6_CERTIFIED"
    assert v_t6["c5_sign_upgrade_ready"] is True
    assert v_t6["control_exclusions"]["reverse_T6"] is True

    # 3. A2B_STRONG_ADVANCE (via crossing-coupled M3 tightening >= 1.15x over A2 19.68)
    v_strong = compute_verdict(
        {
            "M1_LEAN_STRUCTURAL": "PASS",
            "M2_SPINNING_DD_STRIP": "PARTIAL",
            "M3_CROSSING_NONLINEAR_MHV": "PASS",
            "M4_CHANNEL_SYNTHESIS": "PASS",
        },
        {
            "m3_crossing_mhv_abs_g0": 12.0,
            "m3_mhv_interval_1_800": {"g0_min": -12.0, "g0_max": 30.0},
            "m3_jmax_invariance_broken": True,
            "m2_gg_dd_strip_certified": False,
        },
        gate,
    )
    assert v_strong["overall_verdict"] == "A2B_STRONG_ADVANCE"
    assert v_strong["c5_sign_upgrade_ready"] is False
    assert v_strong["control_exclusions"]["reverse_T6"] is False
    assert v_strong["control_exclusions"]["negative_g0_hundred"] is True

    # 4. A2B_PARTIAL_ADVANCE (certified crossing obstruction + J_max coupling without >= 1.15x tightening)
    v_part = compute_verdict(
        {
            "M1_LEAN_STRUCTURAL": "PASS",
            "M2_SPINNING_DD_STRIP": "PARTIAL",
            "M3_CROSSING_NONLINEAR_MHV": "PARTIAL",
            "M4_CHANNEL_SYNTHESIS": "PASS",
        },
        {
            "m3_crossing_mhv_abs_g0": 19.5,
            "m3_mhv_interval_1_800": {"g0_min": -19.5, "g0_max": 42.0},
            "m3_jmax_invariance_broken": True,
            "m2_crossing_obstruction_certified": True,
        },
        gate,
    )
    assert v_part["overall_verdict"] == "A2B_PARTIAL_ADVANCE"

    # 5. A2B_NULL_OR_OBSTRUCTED
    v_null = compute_verdict(
        {
            "M1_LEAN_STRUCTURAL": "PASS",
            "M2_SPINNING_DD_STRIP": "FAIL",
            "M3_CROSSING_NONLINEAR_MHV": "FAIL",
            "M4_CHANNEL_SYNTHESIS": "PASS",
        },
        {"m3_jmax_invariance_broken": False},
        gate,
    )
    assert v_null["overall_verdict"] == "A2B_NULL_OR_OBSTRUCTED"


def test_channel_isolation_and_measured_t6_retention() -> None:
    """Non-MHV spinning DD-strip bounds NEVER flip 4-graviton MHV controls; T6 retention is measured."""
    gate = _load_gate()
    grades = {
        "M1_LEAN_STRUCTURAL": "PASS",
        "M2_SPINNING_DD_STRIP": "PASS",
        "M3_CROSSING_NONLINEAR_MHV": "PARTIAL",
        "M4_CHANNEL_SYNTHESIS": "PASS",
    }
    # Strong photon (gamma_gamma) & mixed (h_gamma) DD-strip bounds, weak M3 MHV (150.0)
    v_iso = compute_verdict(
        grades,
        {
            "m2_gg_dd_strip_certified": True,
            "m2_gg_dd_strip_bound": 1.2,
            "m2_hg_dd_strip_certified": True,
            "m2_hg_dd_strip_bound": 1.5,
            "m2_hh_dd_strip_certified": False,
            "m3_crossing_mhv_abs_g0": 150.0,
            "m3_mhv_interval_1_800": {"g0_min": -150.0, "g0_max": 200.0},
            "m3_jmax_invariance_broken": False,
        },
        gate,
    )
    assert v_iso["overall_verdict"] == "A2B_STRONG_ADVANCE"
    assert v_iso["c5_sign_upgrade_ready"] is False
    assert v_iso["best_mhv_abs_g0"] == 150.0
    assert v_iso["control_exclusions"]["reverse_T6"] is False
    assert v_iso["control_exclusions"]["negative_g0_hundred"] is False

    # Measured T6 retention fails if g0_max < +2.4041
    v_bad_t6 = compute_verdict(
        grades,
        {
            "m3_crossing_mhv_abs_g0": 1.5,
            "m3_mhv_interval_1_800": {"g0_min": -1.5, "g0_max": 1.0},
            "m3_jmax_invariance_broken": True,
        },
        gate,
    )
    assert v_bad_t6["headline_provenance"]["t6_positive_retained"] is False
    assert v_bad_t6["control_exclusions"]["reverse_T6"] is False
    assert v_bad_t6["overall_verdict"] != "A2B_T6_CERTIFIED"


def test_single_grade_mutation_flips_verdict() -> None:
    gate = _load_gate()
    base = {
        "M1_LEAN_STRUCTURAL": "PASS",
        "M2_SPINNING_DD_STRIP": "PASS",
        "M3_CROSSING_NONLINEAR_MHV": "PASS",
        "M4_CHANNEL_SYNTHESIS": "PASS",
    }
    metrics = {
        "m3_crossing_mhv_abs_g0": 2.0,
        "m3_mhv_interval_1_800": {"g0_min": -2.0, "g0_max": 20.0},
        "m3_jmax_invariance_broken": True,
    }
    assert compute_verdict(base, metrics, gate)["overall_verdict"] == "A2B_T6_CERTIFIED"

    mut1 = dict(base)
    mut1["M1_LEAN_STRUCTURAL"] = "FAIL"
    assert compute_verdict(mut1, metrics, gate)["overall_verdict"] == "A2B_NULL_OR_OBSTRUCTED"

    mut2 = dict(base)
    mut2["M4_CHANNEL_SYNTHESIS"] = "OPEN"
    assert compute_verdict(mut2, metrics, gate)["overall_verdict"] == "INCOMPLETE"


def test_lean_a2b_compiles_cleanly_and_kills_four_mutations() -> None:
    lean_file = ROOT / "lean" / "Wave25A2b.lean"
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
    assert proc.stderr.strip() == "", f"Lean stderr:\n{proc.stderr}"
    assert "warning:" not in proc.stdout.lower(), f"Lean warnings:\n{proc.stdout}"

    axiom_lines = [
        ln for ln in proc.stdout.splitlines() if "depend" in ln and "Wave25A2b." in ln
    ]
    assert len(axiom_lines) == 12
    for ln in axiom_lines:
        if "does not depend on any axioms" in ln:
            continue
        bracket = ln.split("[", 1)[1].rsplit("]", 1)[0]
        used = {tok.strip() for tok in bracket.split(",") if tok.strip()}
        assert used <= ALLOWED_AXIOMS, f"Disallowed axioms: {used}"

    mutations = [
        ("mink4 p E 0 0 E p 0 (sgn * k) = 0", "mink4 p E 0 0 E p 0 (sgn * k) = 1"),
        ("mink4 p E 0 0 p E 0 0 = k * k", "mink4 p E 0 0 p E 0 0 = -(k * k)"),
        ("coupledRealPart B0 K00 K02 I0 I2 ≠ coupledRealPart B0 K00 K02 I0 0",
         "coupledRealPart B0 K00 K02 I0 I2 = coupledRealPart B0 K00 K02 I0 0"),
        ("(17 * 115 < 1968) ∧ (2 * 10000 < 24041)", "(18 * 115 < 1968) ∧ (2 * 10000 < 24041)"),
    ]
    with tempfile.TemporaryDirectory() as td:
        for idx, (old, new) in enumerate(mutations):
            assert old in source, f"Mutation {idx} target missing"
            mp = Path(td) / f"mut_{idx}.lean"
            mp.write_text(source.replace(old, new, 1), encoding="utf-8")
            mproc = subprocess.run(
                [str(LEAN_BIN), str(mp)],
                capture_output=True,
                text=True,
                env=env,
                check=False,
            )
            assert mproc.returncode != 0, f"Mutation {idx} unexpectedly compiled!"
