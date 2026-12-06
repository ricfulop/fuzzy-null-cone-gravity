"""Pre-computation gate freeze, reachability, and hygiene tests for Wave 25 A4b."""
from __future__ import annotations

from copy import deepcopy
import hashlib
import json
from pathlib import Path
import pytest

import verdict

HERE = Path(__file__).resolve().parent
BANNED = bytes((111, 114, 120))


def _all_certified_fixture() -> dict:
    return {
        "M1": {
            "checks": {
                "schwinger_eh_exact": True,
                "heat_kernel_a6_dh_exact": True,
                "w_boson_c_ff_xi_independent": True,
                "hmrv_beta_reconciled": True,
                "unit_conversion_M_eq_2m_exact": True,
                "independent_dual_check_ok": True,
            }
        },
        "M2": {
            "checks": {
                "all_sm_thresholds_enclosed": True,
                "hadronic_bracket_rigorous": True,
                "pole_msbar_enclosed": True,
                "alpha_running_enclosed": True,
                "sm_positive_control_checked": True,
                "uv_agnostic_counterterm_separated": True,
            },
            "max_exact_species_rel_width": "1/1000000",
        },
        "M3": {
            "checks": {
                "low_energy_moments_exact": True,
                "r_low_margin_preserved": True,
                "b_crit_scaling_certified": True,
                "sign_flip_witness_verified": True,
                "negativity_amplitude_bounded": True,
                "finite_transfer_bridge_audited": True,
            },
            "c1_grid_count": 5,
            "epsilon_witness_count": 3,
        },
        "M4": {
            "guards": {k: True for k in verdict.REQUIRED_SM_CONTRACT_GUARDS},
            "mismatched_count": 0,
            "crashed_count": 0,
            "missing_w_returns_hold": True,
            "unit_clash_returns_reject": True,
            "production_link1_conditional": True,
        },
        "M5": {
            "compiled_ok": True,
            "axioms_used": ["propext", "Quot.sound"],
            "warnings": 0,
            "sorry_count": 0,
            "native_decide_count": 0,
            "theorem_count": 12,
            "live_mutations_killed": 4,
            "live_mutations_escaped": 0,
        },
        "M6": {
            "pytest_failed": 0,
            "pytest_skipped": 0,
            "pytest_warnings": 0,
            "banned_token_hits": 0,
            "control_byte_hits": 0,
            "rfc8259_json_strict": True,
            "figures_arial_only": True,
            "figures_300dpi": True,
            "mirror_diff_zero": True,
            "handoff_tamper_checked": True,
            "input_mutation_checked": True,
        },
    }


def test_design_gate_strict_json_and_verdict_sha():
    raw = (HERE / "design_gate.json").read_text(encoding="utf-8")
    gate = json.loads(raw, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(c)))
    assert gate["track_id"] == "wave25_A4b_sm_matching_enclosure"
    v_sha = hashlib.sha256((HERE / "verdict.py").read_bytes()).hexdigest()
    assert gate["verdict_code"]["sha256"] == v_sha
    assert len(gate["upstream_provenance"]) == 8
    for item in gate["upstream_provenance"].values():
        assert len(item["sha256"]) == 64


def test_all_verdict_classes_reachable():
    gate = json.loads((HERE / "design_gate.json").read_text(encoding="utf-8"))
    base = _all_certified_fixture()

    # 1. A4B-CERTIFIED-SM-MATCHING + READY + LINK1-CONDITIONAL (production empty registry)
    out_cert = verdict.evaluate_all(base)
    assert out_cert["a4b_verdict"] == "A4B-CERTIFIED-SM-MATCHING"
    assert out_cert["c5_sm_contract_verdict"] == "READY"
    assert out_cert["link1_global_verdict"] == "LINK1-CONDITIONAL"
    assert out_cert["core_link_1_status"] == "PARTIAL"

    # 2. Synthetic approved 7-slot SM registry -> LINK1-PASS
    syn = deepcopy(base)
    syn["link1_sm_approval_registry"] = {
        r: {"status": "APPROVED", "sha256": "a" * 64} for r in verdict.REQUIRED_ERRATUM60_ROLES
    }
    out_pass = verdict.evaluate_all(syn)
    assert out_pass["link1_global_verdict"] == "LINK1-PASS"
    assert out_pass["core_link_1_status"] == "PASS"

    # 3. A4B-CONDITIONAL + NOT-READY
    cond = deepcopy(base)
    cond["M4"]["guards"]["beta_factor2_guard"] = False
    out_cond = verdict.evaluate_all(cond)
    assert out_cond["a4b_verdict"] == "A4B-CONDITIONAL"
    assert out_cond["c5_sm_contract_verdict"] == "NOT-READY"
    assert out_cond["link1_global_verdict"] == "LINK1-CONDITIONAL"

    # 4. A4B-OBSTRUCTED + LINK1-FAIL
    obs = deepcopy(base)
    obs["M1"]["checks"]["derivation_contradiction"] = True
    out_obs = verdict.evaluate_all(obs)
    assert out_obs["a4b_verdict"] == "A4B-OBSTRUCTED"
    assert out_obs["link1_global_verdict"] == "LINK1-FAIL"

    # 5. INCOMPLETE
    inc = deepcopy(base)
    del inc["M3"]
    out_inc = verdict.evaluate_all(inc)
    assert out_inc["a4b_verdict"] == "INCOMPLETE"

    assert set(gate["reachability_contract"]["a4b_verdict_classes"]) == {
        out_cert["a4b_verdict"],
        out_cond["a4b_verdict"],
        out_obs["a4b_verdict"],
        out_inc["a4b_verdict"],
    }
    assert set(gate["reachability_contract"]["c5_sm_contract_verdict_classes"]) == {
        out_cert["c5_sm_contract_verdict"],
        out_cond["c5_sm_contract_verdict"],
    }
    assert set(gate["reachability_contract"]["link1_global_verdict_classes"]) == {
        out_pass["link1_global_verdict"],
        out_cert["link1_global_verdict"],
        out_obs["link1_global_verdict"],
    }


def test_single_gate_mutation_flips():
    base = _all_certified_fixture()
    assert verdict.evaluate_all(base)["a4b_verdict"] == "A4B-CERTIFIED-SM-MATCHING"

    # Each individual gate degraded flips overall verdict
    m1 = deepcopy(base)
    m1["M1"]["checks"]["w_boson_c_ff_xi_independent"] = False
    assert verdict.evaluate_all(m1)["a4b_verdict"] == "A4B-CONDITIONAL"

    m2 = deepcopy(base)
    m2["M2"]["max_exact_species_rel_width"] = "1/100"
    assert verdict.evaluate_all(m2)["a4b_verdict"] == "A4B-CONDITIONAL"

    m2_obs = deepcopy(base)
    m2_obs["M2"]["checks"]["sm_positive_control_violated"] = True
    assert verdict.evaluate_all(m2_obs)["a4b_verdict"] == "A4B-OBSTRUCTED"

    m3 = deepcopy(base)
    m3["M3"]["epsilon_witness_count"] = 2
    assert verdict.evaluate_all(m3)["a4b_verdict"] == "A4B-CONDITIONAL"

    m3_obs = deepcopy(base)
    m3_obs["M3"]["checks"]["r_low_positivity_broken_at_H0"] = True
    assert verdict.evaluate_all(m3_obs)["a4b_verdict"] == "A4B-OBSTRUCTED"

    m4 = deepcopy(base)
    m4["M4"]["mismatched_count"] = 1
    assert verdict.evaluate_all(m4)["a4b_verdict"] == "A4B-OBSTRUCTED"

    m5 = deepcopy(base)
    m5["M5"]["axioms_used"] = ["propext", "Lean.ofReduceBool"]
    assert verdict.evaluate_all(m5)["a4b_verdict"] == "A4B-OBSTRUCTED"

    m5_mut = deepcopy(base)
    m5_mut["M5"]["live_mutations_escaped"] = 1
    assert verdict.evaluate_all(m5_mut)["a4b_verdict"] == "A4B-CONDITIONAL"

    m6 = deepcopy(base)
    m6["M6"]["banned_token_hits"] = 1
    assert verdict.evaluate_all(m6)["a4b_verdict"] == "A4B-OBSTRUCTED"


def test_exact_rational_rejects_floats():
    base = _all_certified_fixture()
    base["M2"]["max_exact_species_rel_width"] = 1e-6
    with pytest.raises(ValueError, match="Exact rational"):
        verdict.evaluate_all(base)


def test_gate_hygiene_and_decisions_unique():
    for path in HERE.iterdir():
        if path.is_file():
            data = path.read_bytes()
            assert BANNED not in data.lower(), f"banned token in {path.name}"
            for b in data:
                if b < 0x20 and b not in (0x09, 0x0A) or b == 0x7F:
                    raise AssertionError(f"control byte {b:#x} in {path.name}")
    rows = (HERE / "decisions.tsv").read_text(encoding="utf-8").splitlines()
    assert len(rows) == 11
    assert len(set(rows)) == len(rows)
    ids = [r.split("\t")[0] for r in rows[1:]]
    assert len(set(ids)) == len(ids) == 10
