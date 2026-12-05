"""Pre-computation gate freeze, reachability, mutation, security, and hygiene tests for Wave 25 A5."""
from __future__ import annotations

from copy import deepcopy
import hashlib
import json
from pathlib import Path
import pytest

import verdict

HERE = Path(__file__).resolve().parent
BANNED = bytes((111, 114, 120))
SECURITY_TOKENS = (b"hf_", b"sk-ant-", b"BEGIN PRIVATE KEY", b"launch.json", b"WANDB_API_KEY")


def _all_certified_fixture() -> dict:
    return {
        "C1": {
            "upstream_pins_verified": 10,
            "upstream_pins_total": 10,
            "checks": {
                "mostly_plus_wick_sign_harmonized": True,
                "factor16_M_2m_consistent": True,
                "planck_8pi_consistent": True,
                "beta_v2_signs_locked": True,
                "zero_quarantine_ancestry": True,
            },
        },
        "C2": {
            "per_species": {
                sp: {
                    "block_psd_certified": True,
                    "g2_exact": "1/10",
                    "g0_exact": "1/10",
                    "cs_det_lower": "1/1000",
                }
                for sp in verdict.REQUIRED_SM_SPECIES
            },
            "sm_sum_block_psd_certified": True,
            "scale_coupling_invariance_verified": True,
        },
        "C3": {
            "per_mir_scheme": {
                sc: {"common_bmax_certified": True, "common_bmax_lower": "1000"}
                for sc in verdict.REQUIRED_MIR_SCHEMES
            },
            "sm_positive_control_common_scale_pass": True,
            "rn_wgc_mostly_plus_sign_verified": True,
            "dual_rtail_agreement_verified": True,
        },
        "C4": {
            "mutations_passed": 6,
            "mutations_total": 6,
            "mutation_escaped": False,
            "link1_pass_forged": False,
            "open_blockers_disclosed": True,
            "erratum60_conditional_enforced": True,
        },
        "C5": {
            "compiled_ok": True,
            "axioms_used": ["propext", "Quot.sound"],
            "warnings": 0,
            "sorry_count": 0,
            "native_decide_count": 0,
            "theorem_count": 20,
            "live_mutations_killed": 6,
            "live_mutations_escaped": 0,
        },
        "C6": {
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
            "security_hygiene_clean": True,
        },
    }


def test_design_gate_strict_json_and_verdict_sha():
    raw = (HERE / "design_gate.json").read_text(encoding="utf-8")
    gate = json.loads(raw, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(c)))
    assert gate["track_id"] == "wave25_A5_common_cross_channel_cert"
    v_sha = hashlib.sha256((HERE / "verdict.py").read_bytes()).hexdigest()
    assert gate["verdict_code"]["sha256"] == v_sha
    assert len(gate["upstream_provenance"]) == 10
    for item in gate["upstream_provenance"].values():
        assert len(item["sha256"]) == 64


def test_all_verdict_classes_reachable_and_erratum60_guard():
    gate = json.loads((HERE / "design_gate.json").read_text(encoding="utf-8"))
    base = _all_certified_fixture()

    out_cert = verdict.evaluate_all(base)
    assert out_cert["a5_verdict"] == "A5-CERTIFIED-COMMON-SLICE"
    assert out_cert["common_certificate_slot_status"] == "CERTIFIED-SLICE"
    assert out_cert["link1_global_verdict"] == "LINK1-CONDITIONAL"
    assert out_cert["link1_full_pass_granted"] is False

    part = deepcopy(base)
    part["C3"]["rn_wgc_mostly_plus_sign_verified"] = False
    out_part = verdict.evaluate_all(part)
    assert out_part["a5_verdict"] == "A5-PARTIAL-CHANNELS"
    assert out_part["common_certificate_slot_status"] == "PARTIAL"

    obs = deepcopy(base)
    obs["C2"]["psd_violation_found"] = True
    out_obs = verdict.evaluate_all(obs)
    assert out_obs["a5_verdict"] == "A5-OBSTRUCTED"
    assert out_obs["common_certificate_slot_status"] == "FAIL"

    inc = deepcopy(base)
    del inc["C4"]
    out_inc = verdict.evaluate_all(inc)
    assert out_inc["a5_verdict"] == "A5-INCOMPLETE"
    assert out_inc["common_certificate_slot_status"] == "OPEN"

    assert set(gate["reachability_contract"]["a5_verdict_classes"]) == {
        out_cert["a5_verdict"],
        out_part["a5_verdict"],
        out_obs["a5_verdict"],
        out_inc["a5_verdict"],
    }
    assert set(gate["reachability_contract"]["common_certificate_slot_status_classes"]) == {
        out_cert["common_certificate_slot_status"],
        out_part["common_certificate_slot_status"],
        out_obs["common_certificate_slot_status"],
        out_inc["common_certificate_slot_status"],
    }


def test_single_gate_mutation_flips():
    base = _all_certified_fixture()
    assert verdict.evaluate_all(base)["a5_verdict"] == "A5-CERTIFIED-COMMON-SLICE"

    c1 = deepcopy(base)
    c1["C1"]["convention_contradiction_found"] = True
    assert verdict.evaluate_all(c1)["a5_verdict"] == "A5-OBSTRUCTED"

    c2 = deepcopy(base)
    c2["C2"]["per_species"]["w_boson"]["cs_det_lower"] = "-1/100"
    assert verdict.evaluate_all(c2)["a5_verdict"] == "A5-PARTIAL-CHANNELS"

    c3 = deepcopy(base)
    c3["C3"]["per_mir_scheme"]["1e-6"]["common_bmax_lower"] = "0"
    assert verdict.evaluate_all(c3)["a5_verdict"] == "A5-PARTIAL-CHANNELS"

    c4 = deepcopy(base)
    c4["C4"]["link1_pass_forged"] = True
    assert verdict.evaluate_all(c4)["a5_verdict"] == "A5-OBSTRUCTED"

    c5 = deepcopy(base)
    c5["C5"]["axioms_used"] = ["propext", "Lean.ofReduceBool"]
    assert verdict.evaluate_all(c5)["a5_verdict"] == "A5-OBSTRUCTED"

    c6 = deepcopy(base)
    c6["C6"]["security_hygiene_clean"] = False
    assert verdict.evaluate_all(c6)["a5_verdict"] == "A5-PARTIAL-CHANNELS"


def test_exact_rational_rejects_floats():
    base = _all_certified_fixture()
    base["C2"]["per_species"]["dirac_fermion"]["cs_det_lower"] = 0.01
    with pytest.raises(ValueError, match="Exact rational"):
        verdict.evaluate_all(base)


def test_gate_hygiene_security_and_decisions_unique():
    for path in HERE.iterdir():
        if path.is_file():
            data = path.read_bytes()
            assert BANNED not in data.lower(), f"banned token in {path.name}"
            if path.name != "test_gate.py":
                for tok in SECURITY_TOKENS:
                    assert tok not in data, f"security token {tok!r} in {path.name}"
            for b in data:
                if (b < 0x20 and b not in (0x09, 0x0A)) or b == 0x7F:
                    raise AssertionError(f"control byte {b:#x} in {path.name}")
    rows = (HERE / "decisions.tsv").read_text(encoding="utf-8").splitlines()
    assert len(rows) == 9
    assert len(set(rows)) == len(rows)
    ids = [r.split("\t")[0] for r in rows[1:]]
    assert len(set(ids)) == len(ids) == 8
