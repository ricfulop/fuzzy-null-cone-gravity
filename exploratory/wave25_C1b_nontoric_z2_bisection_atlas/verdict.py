"""Fail-closed grade-driven verdict reducer for Wave 25 Lane C1b.

Computes the lane verdict exclusively from verified raw exact-rational/integer
metrics and gate checks. Never reads or trusts pre-computed verdict strings.
"""
from __future__ import annotations

from fractions import Fraction
from typing import Any


VALID_VERDICTS = (
    "C1B_ESCAPE_CANDIDATE_FOUND",
    "C1B_PARTIAL_ESCAPE_BASE_LOCUS_ONLY",
    "C1B_OBSTRUCTED_SCOPED",
    "C1B_BENCHMARK_MISMATCH",
    "C1B_INCOMPLETE_OR_FAILED",
)


def _as_frac(val: Any, field: str) -> Fraction:
    if isinstance(val, bool) or val is None:
        raise ValueError(f"{field}: expected rational/int, got {val!r}")
    if isinstance(val, Fraction):
        return val
    if isinstance(val, int):
        return Fraction(val, 1)
    if isinstance(val, str):
        return Fraction(val)
    raise ValueError(f"{field}: float or unsupported type disallowed ({type(val).__name__})")


def _as_int(val: Any, field: str) -> int:
    if isinstance(val, bool) or not isinstance(val, int):
        raise ValueError(f"{field}: expected exact int, got {val!r}")
    return val


def _as_bool(val: Any, field: str) -> bool:
    if not isinstance(val, bool):
        raise ValueError(f"{field}: expected bool, got {val!r}")
    return val


def evaluate_verdict(evidence: dict[str, Any], gate: dict[str, Any]) -> dict[str, Any]:
    """Deterministically reduce raw C1b evidence + frozen gate to a verdict dict."""
    if not isinstance(evidence, dict) or not isinstance(gate, dict):
        raise ValueError("evidence and gate must be dicts")

    reasons: list[str] = []

    # 1. Policy & provenance checks (fail-closed)
    prov = evidence.get("provenance", {})
    if not isinstance(prov, dict):
        return _fail_result("C1B_INCOMPLETE_OR_FAILED", ["missing provenance block"])

    remote_spend = _as_frac(prov.get("remote_spend_usd", -1), "provenance.remote_spend_usd")
    tracked_runs = _as_int(prov.get("tracked_runs_launched", -1), "provenance.tracked_runs_launched")
    quar_clean = _as_bool(prov.get("quarantine_clean", False), "provenance.quarantine_clean")
    pins_ok = _as_bool(prov.get("upstream_pins_verified", False), "provenance.upstream_pins_verified")

    if remote_spend != 0:
        reasons.append(f"remote_spend_usd={remote_spend} != 0")
    if tracked_runs != 0:
        reasons.append(f"tracked_runs_launched={tracked_runs} != 0")
    if not quar_clean:
        reasons.append("quarantine_clean is False")
    if not pins_ok:
        reasons.append("upstream_pins_verified is False")

    # 2. Task F1: Benchmark B1 reproduction + universal formula + h11=1 no-go
    f1 = evidence.get("task_F1", {})
    if not isinstance(f1, dict):
        return _fail_result("C1B_INCOMPLETE_OR_FAILED", ["missing task_F1"])

    exp_b1 = gate["benchmark_b1_expected"]
    b1_checks = {
        "kbar_cubed": _as_int(f1.get("b1_kbar_cubed", -1), "task_F1.b1_kbar_cubed") == exp_b1["kbar_cubed"],
        "chi_y4": _as_int(f1.get("b1_chi_y4", -1), "task_F1.b1_chi_y4") == exp_b1["chi_y4"],
        "det_k3": _as_frac(f1.get("b1_det_k3", "0"), "task_F1.b1_det_k3") == Fraction(exp_b1["det_k3"]),
        "g4_sq_alg": _as_frac(f1.get("b1_g4_sq_alg", "0"), "task_F1.b1_g4_sq_alg") == Fraction(exp_b1["g4_sq_alg"]),
        "n_d3": _as_frac(f1.get("b1_n_d3", "0"), "task_F1.b1_n_d3") == Fraction(exp_b1["n_d3_without_hypercharge"]),
        "fulton_excess": _as_int(f1.get("b1_fulton_excess_deg", 0), "task_F1.b1_fulton_excess_deg") == exp_b1["fulton_node_excess_deg"],
        "universal_chi_zero_residual": _as_bool(f1.get("universal_chi_zero_residual", False), "task_F1.universal_chi_zero_residual"),
        "h11_eq_1_nogo_proved": _as_bool(f1.get("h11_eq_1_nogo_proved", False), "task_F1.h11_eq_1_nogo_proved"),
    }
    f1_pass = all(b1_checks.values())
    if not f1_pass:
        bad = [k for k, ok in b1_checks.items() if not ok]
        return _fail_result("C1B_BENCHMARK_MISMATCH", [f"F1 mismatch on: {bad}"])

    # 3. Task F4: Lean, mutations, zero-import crosscheck, hygiene
    f4 = evidence.get("task_F4", {})
    if not isinstance(f4, dict):
        return _fail_result("C1B_INCOMPLETE_OR_FAILED", ["missing task_F4"])

    f4_gate = gate["acceptance_criteria"]["task_F4"]
    lean_thms = _as_int(f4.get("lean_theorem_count", 0), "task_F4.lean_theorem_count")
    lean_cc = _as_int(f4.get("lean_classical_choice_count", 99), "task_F4.lean_classical_choice_count")
    lean_muts_rej = _as_int(f4.get("lean_mutations_rejected", 0), "task_F4.lean_mutations_rejected")
    lean_muts_tot = _as_int(f4.get("lean_mutations_total", 0), "task_F4.lean_mutations_total")
    lean_clean = _as_bool(f4.get("lean_zero_warnings_sorry", False), "task_F4.lean_zero_warnings_sorry")
    zero_imp_ok = _as_bool(f4.get("zero_import_crosscheck_passed", False), "task_F4.zero_import_crosscheck_passed")

    if lean_thms < f4_gate["min_lean_theorems"]:
        reasons.append(f"lean_theorem_count={lean_thms} < {f4_gate['min_lean_theorems']}")
    if lean_cc > f4_gate["max_classical_choice_axioms"]:
        reasons.append(f"lean_classical_choice_count={lean_cc} > {f4_gate['max_classical_choice_axioms']}")
    if lean_muts_rej < f4_gate["min_live_mutations_rejected"] or lean_muts_rej != lean_muts_tot:
        reasons.append(f"lean_mutations={lean_muts_rej}/{lean_muts_tot}")
    if not lean_clean:
        reasons.append("lean_zero_warnings_sorry is False")
    if not zero_imp_ok:
        reasons.append("zero_import_crosscheck_passed is False")

    # 4. Tasks F2 & F3: Inspect EVERY atlas candidate directly from raw fields
    candidates = evidence.get("atlas_candidates", [])
    if not isinstance(candidates, list) or len(candidates) == 0:
        reasons.append("atlas_candidates is empty")
        return _fail_result("C1B_INCOMPLETE_OR_FAILED", reasons)

    families_covered = set()
    base_locus_clean_ids: list[str] = []
    full_escape_ids: list[str] = []
    obstructed_ids: list[str] = []

    for idx, cand in enumerate(candidates):
        if not isinstance(cand, dict):
            reasons.append(f"candidate[{idx}] is not a dict")
            continue
        cid = str(cand.get("candidate_id", f"idx_{idx}"))
        fam = str(cand.get("family", ""))
        families_covered.add(fam)

        is_smooth_nontoric = _as_bool(cand.get("smooth_nontoric_base", False), f"{cid}.smooth_nontoric_base")
        flat_fiber = _as_bool(cand.get("flat_fiber_no_b1_b2_S", False), f"{cid}.flat_fiber_no_b1_b2_S")
        c4_eff = _as_bool(cand.get("c4_effective", False), f"{cid}.c4_effective")
        no_fixed_comp = _as_bool(cand.get("zero_forced_fixed_components", False), f"{cid}.zero_forced_fixed_components")
        higgs_i6_ok = _as_bool(cand.get("higgs_split_i6_yukawa_ok", False), f"{cid}.higgs_split_i6_yukawa_ok")
        hyper_m2 = _as_bool(cand.get("ker_iota_star_minus2_exists", False), f"{cid}.ker_iota_star_minus2_exists")

        geom_clean = (
            is_smooth_nontoric
            and flat_fiber
            and c4_eff
            and no_fixed_comp
            and higgs_i6_ok
            and hyper_m2
        )

        if geom_clean:
            base_locus_clean_ids.append(cid)

        # Raw F3 flux / tadpole check
        gram_pd = _as_bool(cand.get("gram_posdef", False), f"{cid}.gram_posdef")
        shifted_ok = _as_bool(cand.get("shifted_quantization_consistent", False), f"{cid}.shifted_quantization_consistent")
        chi_10 = _as_frac(cand.get("chi_10", "0"), f"{cid}.chi_10")
        chi_5m = _as_frac(cand.get("chi_5bar_m", "0"), f"{cid}.chi_5bar_m")
        chi_h1 = _as_frac(cand.get("chi_5bar_h_c1", "99"), f"{cid}.chi_5bar_h_c1")
        chi_h2 = _as_frac(cand.get("chi_5bar_h_c2", "99"), f"{cid}.chi_5bar_h_c2")
        n_d3 = _as_frac(cand.get("n_d3_best_algebraic", "-1/2"), f"{cid}.n_d3_best_algebraic")

        tadpole_integral_nonneg = (n_d3.denominator == 1 and n_d3 >= 0)
        chiral_ok = (chi_10 == 3 and chi_5m == 3 and chi_h1 == 0 and chi_h2 == 0)

        if geom_clean and gram_pd and shifted_ok and chiral_ok and tadpole_integral_nonneg:
            full_escape_ids.append(cid)
        else:
            obstructed_ids.append(cid)

    required_families = set(gate["atlas_families_preregistered"].keys())
    missing_fams = sorted(required_families - families_covered)
    if missing_fams:
        reasons.append(f"missing preregistered families: {missing_fams}")

    if reasons:
        return _fail_result("C1B_INCOMPLETE_OR_FAILED", reasons)

    if len(full_escape_ids) >= 1:
        verdict = "C1B_ESCAPE_CANDIDATE_FOUND"
    elif len(base_locus_clean_ids) >= 1:
        verdict = "C1B_PARTIAL_ESCAPE_BASE_LOCUS_ONLY"
    else:
        verdict = "C1B_OBSTRUCTED_SCOPED"

    return {
        "verdict": verdict,
        "f1_benchmark_pass": True,
        "families_covered": sorted(families_covered),
        "total_candidates_evaluated": len(candidates),
        "base_locus_clean_count": len(base_locus_clean_ids),
        "base_locus_clean_ids": base_locus_clean_ids,
        "full_escape_count": len(full_escape_ids),
        "full_escape_ids": full_escape_ids,
        "obstructed_count": len(obstructed_ids),
        "link3_full_pass_claimed": False,
        "link4_day0_pass_claimed": False,
        "gate_5_credit": "OPEN",
        "moduli_stabilization_claimed": False,
        "reasons": [],
    }


def _fail_result(verdict: str, reasons: list[str]) -> dict[str, Any]:
    return {
        "verdict": verdict,
        "f1_benchmark_pass": verdict != "C1B_BENCHMARK_MISMATCH",
        "families_covered": [],
        "total_candidates_evaluated": 0,
        "base_locus_clean_count": 0,
        "base_locus_clean_ids": [],
        "full_escape_count": 0,
        "full_escape_ids": [],
        "obstructed_count": 0,
        "link3_full_pass_claimed": False,
        "link4_day0_pass_claimed": False,
        "gate_5_credit": "OPEN",
        "moduli_stabilization_claimed": False,
        "reasons": reasons,
    }
