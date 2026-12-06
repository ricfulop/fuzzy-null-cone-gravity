"""Task-0 frozen gate tests for Wave 26 Track W26-1.

Verifies:
  1. Strict RFC-8259 JSON parsing of design_gate.json (duplicate-key and NaN rejection).
  2. Reachability of ALL 5 declared verdict classes on concrete synthetic payloads.
  3. Live single-field grade-flip tests across all 5 stages (W1-W5), dyadic outward-rounding
     invariants, native bool-vs-int guards, Lean zero-Classical.choice enforcement, and
     honest link1_full_pass_claimed=False enforcement.
  4. Zero hardcoded host-path or banned-token hygiene in frozen Task-0 files.
"""
from __future__ import annotations

import copy
import math
from fractions import Fraction
from pathlib import Path

import pytest

import verdict as V

LANE = Path(__file__).resolve().parent
GATE_PATH = LANE / "design_gate.json"
VERDICT_PATH = LANE / "verdict.py"


def _dyadic(q: Fraction, direction: str) -> dict:
    # Represent q = m * 2^-60 outward-rounded
    exp = -60
    scale = 1 << 60
    num = q.numerator * scale
    den = q.denominator
    if direction == "lower":
        m = num // den
        q_dy = Fraction(m, scale)
        f = float(q_dy)
        while Fraction(f) > q_dy or Fraction(repr(f)) > q_dy:
            f = math.nextafter(f, -math.inf)
    else:
        m = -(-num // den)
        q_dy = Fraction(m, scale)
        f = float(q_dy)
        while Fraction(f) < q_dy or Fraction(repr(f)) < q_dy:
            f = math.nextafter(f, math.inf)
    return {"man": str(m), "exp": exp, "float_outward": f}


def _passing_payload(gate: dict) -> dict:
    a5_caps = gate["conventions_and_constants"]["a5_binding_lumen_r2_caps_tilde"]
    w1 = {
        "a3b_c1_84_cutoff_resolved": True,
        "eps_cert_lb_rational": "441445000000000/1000000000000000000",
        "eps_refute_ub_rational": "441445000000001/1000000000000000000",
        "all_j_le_200_certified_at_eps_lb": True,
        "refutation_witness_j200_negative_at_eps_ub": True,
        "witness_i3_ub": _dyadic(Fraction(-1, 10**12), "upper"),
        "allspin_continuum_eps0_certified": True,
        "negative_control_overtight_rejected": True,
        "hgamma_bmax_corridor": {
            sc: {
                "b_tilde_max": int(a5_caps[sc] * 10),
                "b_raw_Mb_max": int(a5_caps[sc] * 10 - 1),
                "exceeds_a5_lumen_r2": True,
            }
            for sc in ("H0_over_me", "1e-10", "1e-6")
        },
        "sm_1loop_hgamma_discontinuities": {
            "erratum_e1_mostly_plus_signs_verified": True,
            "ward_identities_exact_zero": True,
            "ward_species_checked": ["complex_scalar", "dirac_fermion", "w_boson"],
            "dirac_i1_i3_match_u2t3_v3": True,
            "scalar_and_w_i1_i3_derived": True,
            "all_3_sm_rosters_inside_hgamma_corridor": True,
            "sm_rosters_checked": [
                "hadronic_piK",
                "sm_light_spectrum_v1_msbar_uds",
                "quark_uds_constituent_proxy",
            ],
            "reverse_sign_beta_control_verified": True,
        },
    }

    def _witness(dim: int, imp_pct: Fraction) -> dict:
        return {
            "max_matrix_block_dim": dim,
            "min_diag_lb": _dyadic(Fraction(1, 1000), "lower"),
            "min_psd_margin_lb": _dyadic(Fraction(1, 10000), "lower"),
            "tail_floor_lb": _dyadic(Fraction(5, 1), "lower"),
            "tail_eps_ub": _dyadic(Fraction(1, 2), "upper"),
            "strictly_tighter_than_a5_cartesian": True,
            "improvement_over_a5_pct_lb": _dyadic(imp_pct, "lower"),
        }

    w2 = {
        "coupled_channels_linked": ["hh", "hgamma", "gamma_gamma", "hpsi"],
        "j_cut": 200,
        "x0_rational": "1/10",
        "all_spin_continuum_certified": True,
        "sm_1loop_strictly_inside_coupled_sdp": True,
        "sm_violation_control_rejected": True,
        "dual_matrix_psd_witnesses": {
            "coupled_gg_hgamma_beta2_g2": _witness(2, Fraction(5, 1)),
            "coupled_gg_hh_4x4_cross": _witness(4, Fraction(8, 1)),
            "coupled_4sector_hh_hgamma_gg_hpsi": _witness(4, Fraction(12, 1)),
        },
        "offdiag_psd_mutation_controls": [
            {
                "name": "ctrl_gg_hh_offdiag",
                "diagonals_positive": True,
                "rejected_as_expected": True,
                "witness_det_ub": _dyadic(Fraction(-1, 100), "upper"),
            },
            {
                "name": "ctrl_hgamma_flip_offdiag",
                "diagonals_positive": True,
                "rejected_as_expected": True,
                "witness_det_ub": _dyadic(Fraction(-1, 50), "upper"),
            },
        ],
    }

    w3 = {
        "evaluator_module_tested": True,
        "fail_closed_invalid_inputs_rejected": True,
        "honest_open_assumptions_reported": True,
        "coupled_strictly_excludes_cartesian_survivor": True,
        "test_cases_passed": 12,
        "test_cases_total": 12,
    }

    w4 = {
        "lean_version": "Lean (version 4.36.0, arm64-apple-darwin24.6.0, Release)",
        "imports": ["Init"],
        "used_axioms": ["propext", "Quot.sound"],
        "build_succeeded": True,
        "zero_warnings": True,
        "zero_sorry_or_admit": True,
        "zero_native_decide": True,
        "zero_classical_choice": True,
        "theorem_count": 28,
        "axiom_free_theorem_count": 14,
        "mutations_total": 10,
        "mutations_rejected": 10,
    }

    w5 = {
        "figures_present_and_verified": True,
        "figures_300dpi": True,
        "arial_only_pdf_fonts": True,
        "upstream_pins_verified": True,
        "frozen_task0_byte_identical": True,
        "zero_banned_tokens": True,
        "zero_host_paths": True,
        "strict_rfc8259_json": True,
        "zero_secrets": True,
        "reproduce_check_passed": True,
        "leaf_tamper_100pct_caught": True,
        "git_provenance_clean": True,
        "compute_spend_usd": 0,
        "tracked_cloud_runs": 0,
        "link1_full_pass_claimed": False,
        "link1_full_pass_granted": False,
    }

    return {
        "W1": w1,
        "W2": w2,
        "W3": w3,
        "W4": w4,
        "W5": w5,
        "link1_full_pass_claimed": False,
        "link1_full_pass_granted": False,
    }


def test_design_gate_strict_json_and_hygiene(tmp_path: Path) -> None:
    gate = V.load_strict_json(GATE_PATH)
    assert gate["track_id"] == "wave26_1_coupled_multichannel_eft_sdp"
    assert gate["verdict_classes"] == list(V.VERDICT_CLASSES)
    assert gate["honest_scope_policy"]["link1_full_pass_claimed"] is False

    # Reject duplicate keys and NaN
    dup_p = tmp_path / "dup.json"
    dup_p.write_text('{"a": 1, "a": 2}\n', encoding="utf-8")
    with pytest.raises(ValueError, match="Duplicate JSON key"):
        V.load_strict_json(dup_p)

    nan_p = tmp_path / "nan.json"
    nan_p.write_text('{"a": NaN}\n', encoding="utf-8")
    with pytest.raises(ValueError, match="Non-standard JSON constant"):
        V.load_strict_json(nan_p)

    # Zero host paths or banned 3-letter token in frozen Task-0 files
    banned = (chr(111) + chr(114) + chr(120)).encode("ascii")
    host_prefix = (chr(47) + "Users" + chr(47)).encode("ascii")
    for p in (GATE_PATH, VERDICT_PATH, Path(__file__).resolve()):
        raw = p.read_bytes()
        assert host_prefix not in raw, f"Host path leaked in {p.name}"
        assert banned not in raw.lower(), f"Banned token leaked in {p.name}"


def test_all_five_verdict_classes_reachable() -> None:
    gate = V.load_strict_json(GATE_PATH)
    base = _passing_payload(gate)
    seen = set()

    # 1. W26_1_COUPLED_MULTICHANNEL_CERTIFIED
    r1 = V.evaluate_all(base, gate)
    assert r1["track_verdict"] == "W26_1_COUPLED_MULTICHANNEL_CERTIFIED"
    assert r1["l1_open_01_closed"] is True
    assert r1["l1_open_05_closed"] is True
    assert r1["link1_full_pass_claimed"] is False
    seen.add(r1["track_verdict"])

    # 2. W26_1_PARTIAL_SINGLE_CHANNEL_ONLY (W1 certified, W2 not strictly tighter)
    p2 = copy.deepcopy(base)
    p2["W2"]["dual_matrix_psd_witnesses"]["coupled_gg_hh_4x4_cross"]["strictly_tighter_than_a5_cartesian"] = False
    r2 = V.evaluate_all(p2, gate)
    assert r2["stage_statuses"]["W1"] == "CERTIFIED"
    assert r2["stage_statuses"]["W2"] == "CONDITIONAL"
    assert r2["track_verdict"] == "W26_1_PARTIAL_SINGLE_CHANNEL_ONLY"
    seen.add(r2["track_verdict"])

    # 3. W26_1_HGAMMA_OPEN (W2 certified, W1 all-spin not certified)
    p3 = copy.deepcopy(base)
    p3["W1"]["allspin_continuum_eps0_certified"] = False
    r3 = V.evaluate_all(p3, gate)
    assert r3["stage_statuses"]["W1"] == "CONDITIONAL"
    assert r3["stage_statuses"]["W2"] == "CERTIFIED"
    assert r3["track_verdict"] == "W26_1_HGAMMA_OPEN"
    seen.add(r3["track_verdict"])

    # 4. W26_1_INCOMPLETE (W1 and W2 not run)
    p4 = copy.deepcopy(base)
    p4["W1"] = None
    p4["W2"] = None
    r4 = V.evaluate_all(p4, gate)
    assert r4["track_verdict"] == "W26_1_INCOMPLETE"
    seen.add(r4["track_verdict"])

    # 5. W26_1_OBSTRUCTED (Lean uses Classical.choice)
    p5 = copy.deepcopy(base)
    p5["W4"]["used_axioms"] = ["propext", "Classical.choice"]
    r5 = V.evaluate_all(p5, gate)
    assert r5["stage_statuses"]["W4"] == "OBSTRUCTED"
    assert r5["track_verdict"] == "W26_1_OBSTRUCTED"
    seen.add(r5["track_verdict"])

    assert seen == set(V.VERDICT_CLASSES)


def test_live_grade_flips_and_fail_closed_guards() -> None:
    gate = V.load_strict_json(GATE_PATH)
    base = _passing_payload(gate)

    # Flip 1: W1 gap wider than 1e-12 -> CONDITIONAL -> W26_1_HGAMMA_OPEN
    p = copy.deepcopy(base)
    p["W1"]["eps_cert_lb_rational"] = "441441/1000000000"
    p["W1"]["eps_refute_ub_rational"] = "441449/1000000000"
    r = V.evaluate_all(p, gate)
    assert r["stage_statuses"]["W1"] == "CONDITIONAL"
    assert r["track_verdict"] == "W26_1_HGAMMA_OPEN"

    # Flip 2: W1 refutation witness nonnegative -> OBSTRUCTED
    p = copy.deepcopy(base)
    p["W1"]["witness_i3_ub"] = _dyadic(Fraction(1, 10**12), "upper")
    r = V.evaluate_all(p, gate)
    assert r["stage_statuses"]["W1"] == "OBSTRUCTED"
    assert r["track_verdict"] == "W26_1_OBSTRUCTED"

    # Flip 3: W2 inward-rounded dyadic -> OBSTRUCTED
    p = copy.deepcopy(base)
    d = p["W2"]["dual_matrix_psd_witnesses"]["coupled_gg_hgamma_beta2_g2"]["min_diag_lb"]
    d["float_outward"] = math.nextafter(d["float_outward"], math.inf)
    d["float_outward"] = math.nextafter(d["float_outward"], math.inf)
    r = V.evaluate_all(p, gate)
    assert r["stage_statuses"]["W2"] == "OBSTRUCTED"
    assert r["track_verdict"] == "W26_1_OBSTRUCTED"

    # Flip 4: W2 off-diagonal control fails to reject -> OBSTRUCTED
    p = copy.deepcopy(base)
    p["W2"]["offdiag_psd_mutation_controls"][0]["rejected_as_expected"] = False
    r = V.evaluate_all(p, gate)
    assert r["stage_statuses"]["W2"] == "OBSTRUCTED"
    assert r["track_verdict"] == "W26_1_OBSTRUCTED"

    # Flip 5: W3 no coupled-exclusive rejection witness -> CONDITIONAL -> PARTIAL
    p = copy.deepcopy(base)
    p["W3"]["coupled_strictly_excludes_cartesian_survivor"] = False
    r = V.evaluate_all(p, gate)
    assert r["stage_statuses"]["W3"] == "CONDITIONAL"
    assert r["track_verdict"] == "W26_1_PARTIAL_SINGLE_CHANNEL_ONLY"

    # Flip 6: W4 Lean imports beyond Init -> OBSTRUCTED
    p = copy.deepcopy(base)
    p["W4"]["imports"] = ["Init", "Std"]
    r = V.evaluate_all(p, gate)
    assert r["stage_statuses"]["W4"] == "OBSTRUCTED"
    assert r["track_verdict"] == "W26_1_OBSTRUCTED"

    # Flip 7: W4 bool-as-int coercion -> OBSTRUCTED
    p = copy.deepcopy(base)
    p["W4"]["mutations_total"] = True
    p["W4"]["mutations_rejected"] = True
    r = V.evaluate_all(p, gate)
    assert r["stage_statuses"]["W4"] == "OBSTRUCTED"

    # Flip 8: W5 link1_full_pass_claimed=True -> OBSTRUCTED
    p = copy.deepcopy(base)
    p["link1_full_pass_claimed"] = True
    r = V.evaluate_all(p, gate)
    assert r["stage_statuses"]["W5"] == "OBSTRUCTED"
    assert r["track_verdict"] == "W26_1_OBSTRUCTED"

    # Flip 9: W5 nonzero remote spend or bool as 0 -> OBSTRUCTED
    p = copy.deepcopy(base)
    p["W5"]["compute_spend_usd"] = False
    r = V.evaluate_all(p, gate)
    assert r["stage_statuses"]["W5"] == "OBSTRUCTED"
    assert r["track_verdict"] == "W26_1_OBSTRUCTED"
