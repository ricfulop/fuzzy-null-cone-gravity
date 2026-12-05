"""Pre-computation gate freeze, reachability, mutation, and hygiene tests for Wave 25 A1-Rtail-AllSpin."""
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
    rungs = verdict.REQUIRED_RUNGS
    return {
        "T1": {
            "checks": {
                "mu_j_negative_for_all_j_ge_2": True,
                "a1_a2_lower_bounds_certified": True,
                "ig1_sturm_liouville_ibp_zero_boundary": True,
                "ig2_five_term_positive_legendre_identity": True,
                "ig2_k2_jacobi_legendre_reduction_exact": True,
                "phase_eliminating_r_alpha_v2_vanishes": True,
                "mehler_dirichlet_kernel_monotone_verified": True,
            }
        },
        "T2": {
            "per_rung": {
                r: {
                    "global_positive_certified": True,
                    "min_C0_0_10_lower": "7/100",
                    "min_b3_C0_10_inf_lower": "1/100",
                }
                for r in rungs
            },
            "c1_280033_negative_witness_confirmed": True,
        },
        "T3": {
            "per_rung": {
                r: {
                    "ig1_region1_certified": True,
                    "ig1_min_margin_ratio_lower": "2",
                    "ig2_region1_certified": True,
                    "ig2_min_margin_ratio_lower": "6/5",
                }
                for r in rungs
            }
        },
        "T4": {
            "per_rung": {
                r: {
                    "ig1_region2_certified": True,
                    "ig1_min_margin_ratio_lower": "3",
                    "ig2_region2_certified": True,
                    "ig2_min_margin_ratio_lower": "3/2",
                }
                for r in rungs
            },
            "direct_finite_l_spot_checks_passed": 12,
            "direct_finite_l_spot_checks_total": 12,
        },
        "T5": {
            "compiled_ok": True,
            "axioms_used": ["propext", "Quot.sound"],
            "warnings": 0,
            "sorry_count": 0,
            "native_decide_count": 0,
            "theorem_count": 18,
            "live_mutations_killed": 6,
            "live_mutations_escaped": 0,
        },
        "T6": {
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
    assert gate["track_id"] == "wave25_A1_rtail_allspin_cert"
    v_sha = hashlib.sha256((HERE / "verdict.py").read_bytes()).hexdigest()
    assert gate["verdict_code"]["sha256"] == v_sha
    assert len(gate["upstream_provenance"]) == 4
    for item in gate["upstream_provenance"].values():
        assert len(item["sha256"]) == 64


def test_all_verdict_classes_reachable():
    gate = json.loads((HERE / "design_gate.json").read_text(encoding="utf-8"))
    base = _all_certified_fixture()

    out_cert = verdict.evaluate_all(base)
    assert out_cert["rtail_verdict"] == "RTAIL-ALLSPIN-CERTIFIED"
    assert out_cert["g1_rtail_status"] == "CERTIFIED"
    assert out_cert["link1_global_verdict"] == "LINK1-CONDITIONAL"

    part = deepcopy(base)
    part["T4"]["per_rung"]["2801/100"]["ig2_min_margin_ratio_lower"] = "9/10"
    out_part = verdict.evaluate_all(part)
    assert out_part["rtail_verdict"] == "RTAIL-PARTIAL-WINDOW"
    assert out_part["g1_rtail_status"] == "CERTIFIED-FINITE"

    obs = deepcopy(base)
    obs["T4"]["spot_check_bound_violated"] = True
    out_obs = verdict.evaluate_all(obs)
    assert out_obs["rtail_verdict"] == "RTAIL-OBSTRUCTED"
    assert out_obs["g1_rtail_status"] == "FAIL"

    inc = deepcopy(base)
    del inc["T3"]
    out_inc = verdict.evaluate_all(inc)
    assert out_inc["rtail_verdict"] == "INCOMPLETE"
    assert out_inc["g1_rtail_status"] == "OPEN"

    assert set(gate["reachability_contract"]["rtail_verdict_classes"]) == {
        out_cert["rtail_verdict"],
        out_part["rtail_verdict"],
        out_obs["rtail_verdict"],
        out_inc["rtail_verdict"],
    }
    assert set(gate["reachability_contract"]["g1_rtail_status_classes"]) == {
        out_cert["g1_rtail_status"],
        out_part["g1_rtail_status"],
        out_obs["g1_rtail_status"],
        out_inc["g1_rtail_status"],
    }


def test_single_gate_mutation_flips():
    base = _all_certified_fixture()
    assert verdict.evaluate_all(base)["rtail_verdict"] == "RTAIL-ALLSPIN-CERTIFIED"

    t1 = deepcopy(base)
    t1["T1"]["checks"]["mehler_dirichlet_kernel_monotone_verified"] = False
    assert verdict.evaluate_all(t1)["rtail_verdict"] == "RTAIL-PARTIAL-WINDOW"

    t2 = deepcopy(base)
    t2["T2"]["claimed_positive_rung_negative_witness"] = True
    assert verdict.evaluate_all(t2)["rtail_verdict"] == "RTAIL-OBSTRUCTED"

    t3 = deepcopy(base)
    t3["T3"]["per_rung"]["2801/100"]["ig2_min_margin_ratio_lower"] = "1"
    assert verdict.evaluate_all(t3)["rtail_verdict"] == "RTAIL-PARTIAL-WINDOW"

    t4 = deepcopy(base)
    t4["T4"]["direct_finite_l_spot_checks_passed"] = 11
    assert verdict.evaluate_all(t4)["rtail_verdict"] == "RTAIL-PARTIAL-WINDOW"

    t5 = deepcopy(base)
    t5["T5"]["axioms_used"] = ["propext", "Lean.ofReduceBool"]
    assert verdict.evaluate_all(t5)["rtail_verdict"] == "RTAIL-OBSTRUCTED"

    t5_mut = deepcopy(base)
    t5_mut["T5"]["live_mutations_escaped"] = 1
    assert verdict.evaluate_all(t5_mut)["rtail_verdict"] == "RTAIL-PARTIAL-WINDOW"

    t6 = deepcopy(base)
    t6["T6"]["banned_token_hits"] = 1
    assert verdict.evaluate_all(t6)["rtail_verdict"] == "RTAIL-OBSTRUCTED"


def test_exact_rational_rejects_floats():
    base = _all_certified_fixture()
    base["T3"]["per_rung"]["2801/100"]["ig1_min_margin_ratio_lower"] = 2.5
    with pytest.raises(ValueError, match="Exact rational"):
        verdict.evaluate_all(base)


def test_gate_hygiene_and_decisions_unique():
    for path in HERE.iterdir():
        if path.is_file():
            data = path.read_bytes()
            assert BANNED not in data.lower(), f"banned token in {path.name}"
            for b in data:
                if (b < 0x20 and b not in (0x09, 0x0A)) or b == 0x7F:
                    raise AssertionError(f"control byte {b:#x} in {path.name}")
    rows = (HERE / "decisions.tsv").read_text(encoding="utf-8").splitlines()
    assert len(rows) == 11
    assert len(set(rows)) == len(rows)
    ids = [r.split("\t")[0] for r in rows[1:]]
    assert len(set(ids)) == len(ids) == 10
