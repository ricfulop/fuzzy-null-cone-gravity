"""Task 0 frozen-gate reachability, hygiene, and pure-Init Lean 4.36.0 tests for Wave 25 Lane A2c."""

from __future__ import annotations

import json
import os
import subprocess
import tempfile
from pathlib import Path

import pytest

from verdict import CHANNELS, REQUIRED_TASKS, VALID_VERDICTS, compute_verdict

ROOT = Path(__file__).resolve().parent
LEAN_BIN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


def _load_gate() -> dict:
    raw = (ROOT / "design_gate.json").read_text(encoding="utf-8")
    gate = json.loads(raw)
    json.dumps(gate, allow_nan=False)
    return gate


def test_design_gate_strict_json_and_schema() -> None:
    gate = _load_gate()
    assert gate["schema_version"] == 1
    assert gate["lane"] == "A2c"
    assert gate["git_base"]["quarantined_must_not_be_ancestor"] is True
    assert gate["errata_compliance"]["remote_usd_cap"] == 0.0
    assert gate["errata_compliance"]["c5_sign_upgrade_always_false"] is True
    assert set(gate["target_channels"].keys()) == set(CHANNELS)
    assert set(gate["tasks"].keys()) == set(REQUIRED_TASKS)
    assert list(gate["verdict_classes"]) == list(VALID_VERDICTS)


def test_hygiene_no_banned_token_or_control_bytes() -> None:
    banned = chr(111) + chr(114) + chr(120)
    text_suffixes = {".py", ".json", ".md", ".tsv", ".lean", ".txt"}
    for path in sorted(ROOT.rglob("*")):
        if not path.is_file() or path.suffix not in text_suffixes:
            continue
        raw = path.read_bytes()
        for b in raw:
            if b < 0x20 and b not in (9, 10, 13):
                raise AssertionError(f"Control byte 0x{b:02x} in {path}")
            if b == 0x7F:
                raise AssertionError(f"DEL byte 0x7f in {path}")
        txt = raw.decode("utf-8")
        assert banned not in txt.lower(), f"Banned token in {path}"


def test_decisions_tsv_no_duplicates() -> None:
    lines = [ln for ln in (ROOT / "decisions.tsv").read_text(encoding="utf-8").splitlines() if ln.strip()]
    ids = [ln.split("\t")[0] for ln in lines[1:]]
    assert len(ids) >= 5
    assert len(ids) == len(set(ids))


def test_verdict_reachability_all_five_classes_and_c5_always_false() -> None:
    gate = _load_gate()
    all_true = {ch: True for ch in CHANNELS}
    all_false = {ch: False for ch in CHANNELS}

    # 1. INCOMPLETE
    v_inc = compute_verdict(
        {t: "OPEN" for t in REQUIRED_TASKS},
        {},
        gate,
    )
    assert v_inc["overall_verdict"] == "INCOMPLETE"
    assert v_inc["c5_sign_upgrade_ready"] is False

    # 2. A2C_ALL3_CONTINUUM_CERTIFIED
    v_all = compute_verdict(
        {t: "PASS" for t in REQUIRED_TASKS},
        {
            "channels_1d_iv_certified": all_true,
            "channels_4x4_continuum_certified": all_true,
            "channels_counterexample_found": all_false,
        },
        gate,
    )
    assert v_all["overall_verdict"] == "A2C_ALL3_CONTINUUM_CERTIFIED"
    assert v_all["c5_sign_upgrade_ready"] is False  # B2 never upgrades B4 C5!

    # 3. A2C_PARTIAL_CONTINUUM_CERTIFIED
    v_part = compute_verdict(
        {
            "M1_LEAN_CONTINUUM_BRIDGE": "PASS",
            "M2_HARDENED_1D_BLASCHKE_IV": "PASS",
            "M3_UNIFORM_4X4_CONTINUUM_CERT": "PARTIAL",
            "M4_CONTINUUM_SYNTHESIS": "PASS",
        },
        {
            "channels_1d_iv_certified": all_true,
            "channels_4x4_continuum_certified": {"gamma_gamma_F4": True, "h_gamma_WF2": False, "h_h_B2_R3": False},
            "channels_counterexample_found": all_false,
        },
        gate,
    )
    assert v_part["overall_verdict"] == "A2C_PARTIAL_CONTINUUM_CERTIFIED"
    assert v_part["c5_sign_upgrade_ready"] is False

    # 4. A2C_1D_ONLY_CERTIFIED
    v_1d = compute_verdict(
        {
            "M1_LEAN_CONTINUUM_BRIDGE": "PASS",
            "M2_HARDENED_1D_BLASCHKE_IV": "PASS",
            "M3_UNIFORM_4X4_CONTINUUM_CERT": "PARTIAL",
            "M4_CONTINUUM_SYNTHESIS": "PASS",
        },
        {
            "channels_1d_iv_certified": all_true,
            "channels_4x4_continuum_certified": all_false,
            "channels_counterexample_found": all_false,
        },
        gate,
    )
    assert v_1d["overall_verdict"] == "A2C_1D_ONLY_CERTIFIED"
    assert v_1d["c5_sign_upgrade_ready"] is False

    # 5. A2C_COUNTEREXAMPLE_OR_OBSTRUCTED
    v_obs = compute_verdict(
        {
            "M1_LEAN_CONTINUUM_BRIDGE": "PASS",
            "M2_HARDENED_1D_BLASCHKE_IV": "PASS",
            "M3_UNIFORM_4X4_CONTINUUM_CERT": "FAIL",
            "M4_CONTINUUM_SYNTHESIS": "PASS",
        },
        {
            "channels_1d_iv_certified": all_true,
            "channels_4x4_continuum_certified": all_false,
            "channels_counterexample_found": {"gamma_gamma_F4": False, "h_gamma_WF2": True, "h_h_B2_R3": False},
        },
        gate,
    )
    assert v_obs["overall_verdict"] == "A2C_COUNTEREXAMPLE_OR_OBSTRUCTED"
    assert v_obs["c5_sign_upgrade_ready"] is False

    reached = {v["overall_verdict"] for v in (v_inc, v_all, v_part, v_1d, v_obs)}
    assert reached == set(VALID_VERDICTS)


def test_single_grade_mutation_flips_verdict() -> None:
    gate = _load_gate()
    all_true = {ch: True for ch in CHANNELS}
    all_false = {ch: False for ch in CHANNELS}
    m_full = {
        "channels_1d_iv_certified": all_true,
        "channels_4x4_continuum_certified": all_true,
        "channels_counterexample_found": all_false,
    }
    base = compute_verdict({t: "PASS" for t in REQUIRED_TASKS}, m_full, gate)
    mut = compute_verdict(
        {
            "M1_LEAN_CONTINUUM_BRIDGE": "FAIL",
            "M2_HARDENED_1D_BLASCHKE_IV": "PASS",
            "M3_UNIFORM_4X4_CONTINUUM_CERT": "PASS",
            "M4_CONTINUUM_SYNTHESIS": "PASS",
        },
        m_full,
        gate,
    )
    assert base["overall_verdict"] == "A2C_ALL3_CONTINUUM_CERTIFIED"
    assert mut["overall_verdict"] == "A2C_COUNTEREXAMPLE_OR_OBSTRUCTED"


def test_lean_a2c_compiles_cleanly_and_kills_four_mutations() -> None:
    lean_file = ROOT / "lean" / "Wave25A2c.lean"
    source = lean_file.read_text(encoding="utf-8")
    assert "sorry" not in source
    assert "native_decide" not in source
    env = dict(os.environ, ELAN_OFFLINE="1")
    proc = subprocess.run([str(LEAN_BIN), str(lean_file)], capture_output=True, text=True, env=env, check=False)
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert proc.stderr.strip() == ""
    assert "warning:" not in proc.stdout.lower()

    axiom_lines = [ln for ln in proc.stdout.splitlines() if "depend" in ln and "Wave25A2c." in ln]
    assert len(axiom_lines) == 15
    axioms_used: set[str] = set()
    for ln in axiom_lines:
        if "does not depend on any axioms" in ln:
            continue
        bracket = ln.split("[", 1)[1].rsplit("]", 1)[0]
        for tok in bracket.split(","):
            if tok.strip():
                axioms_used.add(tok.strip())
    assert axioms_used <= ALLOWED_AXIOMS

    mutations = [
        ("0 < lam_min + delta", "0 > lam_min + delta"),
        ("0 < lead * b * b - c3 * b - c4d - 3 * c4o", "0 > lead * b * b - c3 * b - c4d - 3 * c4o"),
        ("0 ≤ 4 * k * k - q * q", "0 > 4 * k * k - q * q"),
        ("(2 : Int) ≠ 4", "(2 : Int) = 4"),
        ("4 * t * (D - t) ≤ D * D", "4 * t * (D - t) > D * D"),
        ("0 ≤ 3 * s * D - t * D - 2 * s * t", "0 > 3 * s * D - t * D - 2 * s * t"),
    ]
    killed = 0
    with tempfile.TemporaryDirectory() as td:
        for idx, (old, new) in enumerate(mutations):
            assert old in source
            mp = Path(td) / f"mut_{idx}.lean"
            mp.write_text(source.replace(old, new, 1), encoding="utf-8")
            mproc = subprocess.run([str(LEAN_BIN), str(mp)], capture_output=True, text=True, env=env, check=False)
            if mproc.returncode != 0:
                killed += 1
    assert killed == 6
