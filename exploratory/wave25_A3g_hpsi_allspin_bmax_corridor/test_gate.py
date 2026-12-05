"""Frozen Task-0 gate integrity, strict typing, lossless dyadic outwardness (#3665),
exact integer-cube b_max, 5-class reachability, provenance, and #1238 hygiene tests
for Wave 25 Lane A3g.
"""
from __future__ import annotations

import csv
from fractions import Fraction as Q
import hashlib
import json
import math
import pathlib

import pytest

from verdict import (
    EXPECTED_MIR_OVER_M,
    REQUIRED_CHANNELS,
    REQUIRED_MIR_SCHEMES,
    UNIT_IDS,
    VALID_UNIT_GRADES,
    VERDICT_CLASSES,
    exact_delta_ir,
    grade_g0_identities,
    grade_g1_allspin,
    grade_g2_bmax_corridor,
    grade_g3_lean,
    grade_g4_packaging,
    parse_and_verify_dyadic_bound,
    reduce_verdict,
)

HERE = pathlib.Path(__file__).resolve().parent
GATE_PATH = HERE / "design_gate.json"
DECISIONS_PATH = HERE / "decisions.tsv"
SCRATCH_ROOT = pathlib.Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4")
BANNED_TOKEN = (chr(111) + chr(114) + chr(120)).encode("ascii")


def _reject_const(token: str) -> None:
    raise ValueError(f"Non-RFC-8259 JSON constant: {token}")


def _load_gate() -> dict:
    def _no_dups(pairs: list[tuple[str, object]]) -> dict[str, object]:
        out: dict[str, object] = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(f"Duplicate JSON key: {k}")
            out[k] = v
        return out

    data = json.loads(GATE_PATH.read_text(encoding="utf-8"), parse_constant=_reject_const, object_pairs_hook=_no_dups)
    assert isinstance(data, dict)
    return data


def _make_dyadic(man: int, exp: int, direction: str) -> dict[str, object]:
    exact = Q(man, 1) * (Q(2, 1) ** exp) if exp >= 0 else Q(man, 1 << (-exp))
    f = float(exact)
    if direction == "lower":
        while not (Q(f) <= exact and Q(repr(f)) <= exact):
            f = math.nextafter(f, -math.inf)
    else:
        while not (Q(f) >= exact and Q(repr(f)) >= exact):
            f = math.nextafter(f, math.inf)
    return {"man": str(man), "exp": exp, "display_float": f}


def test_gate_rfc8259_schema_and_live_upstream_sha256_pins():
    gate = _load_gate()
    assert gate["schema_version"] == "wave25-a3g-design-gate-v1"
    assert gate["erratum60_slot"] == "graviton_fermion_boxes"
    assert gate["erratum60_link1_guard"]["link1_full_pass_granted"] is False
    assert tuple(gate["verdict_classes"]) == VERDICT_CLASSES
    assert tuple(gate["valid_unit_grades"]) == VALID_UNIT_GRADES
    assert tuple(gate["units"].keys()) == UNIT_IDS

    # Exact A5 C3 shared-scale binding
    scales = gate["shared_a5_c3_scales"]["mir_schemes_exact"]
    assert set(scales.keys()) == set(REQUIRED_MIR_SCHEMES)
    for sc in REQUIRED_MIR_SCHEMES:
        assert Q(scales[sc]) == EXPECTED_MIR_OVER_M[sc]

    pins = gate["upstream_readonly_sha256"]
    assert len(pins) == 6
    for rel, expected in pins.items():
        assert len(expected) == 64 and all(c in "0123456789abcdef" for c in expected)
        p = SCRATCH_ROOT / rel
        assert p.is_file(), f"Missing upstream pinned file: {p}"
        actual = hashlib.sha256(p.read_bytes()).hexdigest()
        assert actual == expected, f"SHA-256 mismatch on {rel}: expected {expected}, got {actual}"


def test_all_five_verdict_classes_reachable_and_erratum60_guard():
    base = {u: "VERIFIED_PASS" for u in UNIT_IDS}

    v_full = reduce_verdict(base)
    assert v_full["overall_verdict"] == "A3G_CERTIFIED_ALLSPIN_BMAX"
    assert v_full["link1_full_pass_granted"] is False

    only_allspin = dict(base)
    only_allspin["G2_flatspace_bmax_corridor"] = "CONDITIONAL"
    v_as = reduce_verdict(only_allspin)
    assert v_as["overall_verdict"] == "A3G_CERTIFIED_ALLSPIN_ONLY"
    assert v_as["link1_full_pass_granted"] is False

    cond = dict(base)
    cond["G1_arb_allspin_uniform_certificate"] = "CONDITIONAL"
    v_cond = reduce_verdict(cond)
    assert v_cond["overall_verdict"] == "A3G_CONDITIONAL"
    assert v_cond["link1_full_pass_granted"] is False

    inc = dict(cond)
    inc["G3_lean4_formalization"] = "OPEN"
    v_inc = reduce_verdict(inc)
    assert v_inc["overall_verdict"] == "A3G_INCOMPLETE"
    assert v_inc["link1_full_pass_granted"] is False

    fail = dict(inc)
    fail["G0_jacobi_legendre_mehler_identities"] = "FAIL"
    v_fail = reduce_verdict(fail)
    assert v_fail["overall_verdict"] == "A3G_FAIL"
    assert v_fail["link1_full_pass_granted"] is False


def test_dyadic_dual_outward_display_controls_krypton_3665():
    # Exact @krypton #3665 boundary controls:
    # 1) Fraction(0.3) binary64 value is strictly LESS than decimal 3/10, so display_float=0.3 is inward
    #    for exact = Fraction(0.3) as a LOWER bound because Fraction(repr(0.3)) = 3/10 > Fraction(0.3)!
    exact_03 = Q(0.3)
    m_03, e_03 = exact_03.numerator, -int(exact_03.denominator.bit_length() - 1)
    assert Q(m_03, 1 << (-e_03)) == exact_03
    with pytest.raises(ValueError, match="inward"):
        parse_and_verify_dyadic_bound({"man": str(m_03), "exp": e_03, "display_float": 0.3}, "lower", "t_03")
    safe_03 = _make_dyadic(m_03, e_03, "lower")
    assert parse_and_verify_dyadic_bound(safe_03, "lower", "t_03_safe") == exact_03

    # 2) q = Fraction(0.1) - 2^-60: decimal "0.1" is below q, but binary64 Fraction(0.1) is ABOVE q!
    q_01 = Q(0.1) - Q(1, 1 << 60)
    m_01, e_01 = q_01.numerator, -int(q_01.denominator.bit_length() - 1)
    assert Q(m_01, 1 << (-e_01)) == q_01
    with pytest.raises(ValueError, match="inward"):
        parse_and_verify_dyadic_bound({"man": str(m_01), "exp": e_01, "display_float": 0.1}, "lower", "t_01")
    safe_01 = _make_dyadic(m_01, e_01, "lower")
    assert parse_and_verify_dyadic_bound(safe_01, "lower", "t_01_safe") == q_01


def test_per_unit_graders_reachable_strict_and_fail_closed():
    # G0
    assert grade_g0_identities(
        beta3_convex_exact=True, beta5_convex_exact=True, mehler_fubini_max_rel_err=1e-35, mutations_killed=3
    ) == "VERIFIED_PASS"
    assert grade_g0_identities(
        beta3_convex_exact=True, beta5_convex_exact=True, mehler_fubini_max_rel_err=1e-29, mutations_killed=3
    ) == "FAIL"
    with pytest.raises(ValueError, match="exact bool"):
        grade_g0_identities(
            beta3_convex_exact=1, beta5_convex_exact=True, mehler_fubini_max_rel_err=0.0, mutations_killed=3  # type: ignore[arg-type]
        )

    # G1 synthetic reachability & seam refusal
    ch_ok = {
        f"{fn}__beta_{b}": {
            "box_certified": True,
            "tail_certified": True,
            "omega_cut": "20",
            "box_min_lb": _make_dyadic(1, -12, "lower"),
            "tail_coeff_lb": _make_dyadic(1, -2, "lower"),
            "m4_remainder_ub": _make_dyadic(30, 0, "upper"),
            "box_count": 100,
        }
        for fn, b in REQUIRED_CHANNELS
    }
    assert grade_g1_allspin(
        channels=ch_ok,
        seam_k55_pure_lb=_make_dyadic(1, -20, "lower"),
        seam_k56_pure_lb=_make_dyadic(1, -20, "lower"),
        seam_k55_ortho_lb=_make_dyadic(1, -20, "lower"),
        seam_k56_ortho_lb=_make_dyadic(1, -20, "lower"),
        overtight_mutation_rejected=True,
    ) == "VERIFIED_PASS"
    # Seam k55 upper-bound violation (claiming lb_at_k55 > exact k=55 true minimum 3.077e-6) -> FAIL
    assert grade_g1_allspin(
        channels=ch_ok,
        seam_k55_pure_lb=_make_dyadic(1, -10, "lower"),
        seam_k56_pure_lb=_make_dyadic(1, -20, "lower"),
        seam_k55_ortho_lb=_make_dyadic(1, -20, "lower"),
        seam_k56_ortho_lb=_make_dyadic(1, -20, "lower"),
        overtight_mutation_rejected=True,
    ) == "FAIL"

    # G2 exact integer-cube reachability & +1 off-by-one refusal
    a_p = _make_dyadic(4, 0, "lower")  # 4
    a_o = _make_dyadic(5, 0, "lower")  # 5
    schemes = {}
    for sc in REQUIRED_MIR_SCHEMES:
        eps = EXPECTED_MIR_OVER_M[sc]
        d_ir = exact_delta_ir(eps)
        def _icbrt_strict_lt(a_val: Q, d_val: Q) -> int:
            # Find largest integer b with b^3 * d_val < a_val <= (b+1)^3 * d_val
            num = a_val.numerator * d_val.denominator
            den = a_val.denominator * d_val.numerator
            lo, hi = 0, 1
            while (hi ** 3) * den < num:
                hi *= 2
            while lo + 1 < hi:
                mid = (lo + hi) // 2
                if (mid ** 3) * den < num:
                    lo = mid
                else:
                    hi = mid
            return lo
        schemes[sc] = {
            "m_IR_over_M": f"{eps.numerator}/{eps.denominator}",
            "delta_ir_exact": f"{d_ir.numerator}/{d_ir.denominator}",
            "b_tilde_max_pure": _icbrt_strict_lt(Q(4), d_ir),
            "b_tilde_max_ortho": _icbrt_strict_lt(Q(5), d_ir),
        }
    assert grade_g2_bmax_corridor(
        a_eff_pure_lb=a_p,
        a_eff_ortho_lb=a_o,
        schemes=schemes,
        j0_4_counterexample_verified=True,
        coord_factor_exact_one_verified=True,
    ) == "VERIFIED_PASS"
    # +1 above integer cube MUST fail closed!
    schemes_bad = {k: dict(v) for k, v in schemes.items()}
    schemes_bad["1e-6"]["b_tilde_max_pure"] += 1
    assert grade_g2_bmax_corridor(
        a_eff_pure_lb=a_p,
        a_eff_ortho_lb=a_o,
        schemes=schemes_bad,
        j0_4_counterexample_verified=True,
        coord_factor_exact_one_verified=True,
    ) == "FAIL"

    # G3 & G4
    assert grade_g3_lean(
        compiles_clean=True, zero_warnings=True, zero_sorry_and_forbidden=True,
        theorem_count=22, axioms_subset_allowed=True, zero_classical_choice=True, mutations_killed=7,
    ) == "VERIFIED_PASS"
    assert grade_g3_lean(
        compiles_clean=True, zero_warnings=True, zero_sorry_and_forbidden=True,
        theorem_count=21, axioms_subset_allowed=True, zero_classical_choice=True, mutations_killed=7,
    ) == "FAIL"
    assert grade_g4_packaging(
        figures_arial_only=True, handoff_exact_match=True, every_leaf_tamper_passed=True,
        readonly_reproduce_passed=True, mirror_diff_clean=True, security_hygiene_clean=True,
    ) == "VERIFIED_PASS"
    assert grade_g4_packaging(
        figures_arial_only=True, handoff_exact_match=True, every_leaf_tamper_passed=True,
        readonly_reproduce_passed=True, mirror_diff_clean=True, security_hygiene_clean=False,
    ) == "FAIL"


def test_decisions_tsv_unique_and_hygiene_and_security():
    with DECISIONS_PATH.open("r", encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    ids = [r["decision_id"] for r in rows]
    assert len(ids) >= 1 and len(ids) == len(set(ids))
    secret_markers = (
        b"HF_" + b"TOKEN=",
        b"TINKER_" + b"API_KEY=",
        b"OPENAI_" + b"API_KEY=",
        b"ANTHROPIC_" + b"API_KEY=",
    )
    for p in sorted(HERE.rglob("*")):
        if p.is_dir() or "__pycache__" in p.parts:
            continue
        raw = p.read_bytes()
        if p.suffix.lower() not in (".png", ".pdf"):
            assert BANNED_TOKEN not in raw.lower(), f"Banned token in {p.name}"
            assert not any((b < 0x20 and b not in (9, 10, 13)) or b == 0x7F for b in raw), f"Control byte in {p.name}"
            for mk in secret_markers:
                assert mk not in raw, f"Secret env marker in {p.name}"
