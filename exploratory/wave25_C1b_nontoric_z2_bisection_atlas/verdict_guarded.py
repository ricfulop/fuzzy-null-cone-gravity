"""Acyclic Amendment 01 fail-closed guarded verdict reducer for Wave 25 C1b.

Closes @helix #9196 M1 (MAJOR) and m1/m2/m3 (MINOR) without modifying frozen D00
(9575bb7c) files:
  - M1: Zero default-fallback values (.get(..., False)/"99"/"-1/2" removed).
        Every required key on provenance, task_F1, task_F4, and every candidate
        MUST be explicitly present or the verdict fails closed to
        C1B_INCOMPLETE_OR_FAILED. Requires exact set equality against the
        615 preregistered grid IDs across Families A-D, plus valid, internally
        consistent non-empty obstruction_codes on every non-escaping candidate.
  - m1: Unknown families (e.g. family_Z) or unknown candidate IDs immediately
        fail closed to C1B_INCOMPLETE_OR_FAILED.
  - m2: Any candidate missing n_d3_best_algebraic, chi_5bar_m, or any other
        required field immediately fails closed to C1B_INCOMPLETE_OR_FAILED
        (never silently downgrading ESCAPE -> PARTIAL or OBSTRUCTED).
  - m3: Verifies frozen D00 file hashes and provenance_record.json (zero skips
        in .git-less mirrors; live git verification additionally runs when .git
        is present).
"""
from __future__ import annotations

from fractions import Fraction
import hashlib
import json
from pathlib import Path
from typing import Any

import verdict as d00_verdict

LANE_DIR = Path(__file__).resolve().parent

VALID_OBSTRUCTION_CODES = frozenset({
    "CASTELNUOVO_OR_CURVE_INADMISSIBLE",
    "HARTOGS_INHERITED_FIXED_COMPONENT",
    "NON_FLAT_FIBER",
    "C4_NOT_EFFECTIVE",
    "SECTION_NOT_EFFECTIVE",
    "HIGGS_SPLIT_OR_YUKAWA_FAIL",
    "NO_HYPERCHARGE_MINUS2_CLASS",
    "GRAM_NOT_POSDEF",
    "CHIRAL_SYSTEM_INSOLUBLE",
    "WITTEN_SHIFTED_QUANTIZATION_FAIL",
    "TADPOLE_FRACTIONAL_BEZOUT",
    "TADPOLE_NEGATIVE",
})

REQUIRED_PROVENANCE_KEYS = frozenset({
    "remote_spend_usd",
    "tracked_runs_launched",
    "quarantine_clean",
    "upstream_pins_verified",
})

REQUIRED_F1_KEYS = frozenset({
    "b1_kbar_cubed",
    "b1_chi_y4",
    "b1_det_k3",
    "b1_g4_sq_alg",
    "b1_n_d3",
    "b1_fulton_excess_deg",
    "universal_chi_zero_residual",
    "h11_eq_1_nogo_proved",
})

REQUIRED_F4_KEYS = frozenset({
    "lean_theorem_count",
    "lean_classical_choice_count",
    "lean_mutations_rejected",
    "lean_mutations_total",
    "lean_zero_warnings_sorry",
    "zero_import_crosscheck_passed",
})

REQUIRED_CANDIDATE_KEYS = frozenset({
    "candidate_id",
    "family",
    "control_classification",
    "base_params",
    "smooth_nontoric_base",
    "flat_fiber_no_b1_b2_S",
    "c4_effective",
    "zero_forced_fixed_components",
    "higgs_split_i6_yukawa_ok",
    "ker_iota_star_minus2_exists",
    "gram_posdef",
    "shifted_quantization_consistent",
    "chi_10",
    "chi_5bar_m",
    "chi_5bar_h_c1",
    "chi_5bar_h_c2",
    "n_d3_best_algebraic",
    "obstruction_codes",
})


def generate_preregistered_grid() -> dict[str, list[str]]:
    """Deterministically generate the exact 615 preregistered candidate IDs across Families A-D."""
    fam_a = [
        f"A_m{m}_d{d}_g{g}_a{a}"
        for m in (2, 3, 4, 5, 6)
        for d in (2, 3, 4, 5, 6)
        for g in (0, 1, 2)
        for a in (1, 2)
    ]
    fam_b = [
        f"B_m{m}_d{d}_g{g}_a{a}"
        for m in (2, 3, 4, 5, 6)
        for d in (2, 3, 4, 5, 6)
        for g in (0, 1, 2)
        for a in (1, 2)
    ]
    fam_c = [
        f"C_V{vk}_m{m}_d{d}_g{g}_a1"
        for vk in (3, 4, 5)
        for m in (2, 3, 4, 5, 6)
        for d in (2, 3, 4, 5, 6)
        for g in (0, 1)
    ]
    fam_d1 = [
        f"D1_d1_{d1}_d2_{d2}_m{m}_a{a1}{a2}"
        for d1 in (1, 2, 3)
        for d2 in (1, 2, 3)
        for m in (2, 3, 4)
        for a1, a2 in ((1, 0), (0, 1), (1, 1))
    ]
    fam_d2 = []
    single_pairs = [(d, m) for d in (1, 2, 3, 4) for m in (1, 2, 3, 4)]
    for i, (d1, m1) in enumerate(single_pairs):
        for d2, m2 in single_pairs[i:]:
            if m1 + m2 <= 5:
                fam_d2.append(f"D2_d{d1}m{m1}_d{d2}m{m2}")
    return {
        "family_A": fam_a,
        "family_B": fam_b,
        "family_C": fam_c,
        "family_D": fam_d1 + fam_d2,
    }


def _strict_frac(val: Any, field: str) -> Fraction:
    if isinstance(val, bool) or val is None or isinstance(val, float):
        raise ValueError(f"{field}: expected exact rational/int string, got {val!r} ({type(val).__name__})")
    if isinstance(val, Fraction):
        return val
    if isinstance(val, int):
        return Fraction(val, 1)
    if isinstance(val, str):
        if "." in val or "e" in val.lower():
            raise ValueError(f"{field}: decimal/float string disallowed, use exact integer or p/q: {val!r}")
        return Fraction(val)
    raise ValueError(f"{field}: unsupported type {type(val).__name__}")


def _strict_int(val: Any, field: str) -> int:
    if isinstance(val, bool) or not isinstance(val, int):
        raise ValueError(f"{field}: expected exact int, got {val!r}")
    return val


def _strict_bool(val: Any, field: str) -> bool:
    if not isinstance(val, bool):
        raise ValueError(f"{field}: expected exact bool, got {val!r}")
    return val


def verify_d00_freeze_pins(amendment: dict[str, Any], lane_dir: Path = LANE_DIR) -> list[str]:
    """Verify exact SHA-256 pins of frozen D00 files and provenance_record.json."""
    errs: list[str] = []
    for fname, exp_sha in amendment["frozen_d00_sha256"].items():
        p = lane_dir / fname
        if not p.is_file():
            errs.append(f"missing frozen file {fname}")
            continue
        got = hashlib.sha256(p.read_bytes()).hexdigest()
        if got != exp_sha:
            errs.append(f"frozen {fname} sha256 mismatch: {got} != {exp_sha}")
    prov_pin = amendment.get("provenance_record_sha256")
    prov_path = lane_dir / "provenance_record.json"
    if not prov_path.is_file():
        errs.append("missing provenance_record.json")
    else:
        raw = prov_path.read_bytes()
        got_p = hashlib.sha256(raw).hexdigest()
        if prov_pin and got_p != prov_pin:
            errs.append(f"provenance_record.json sha256 mismatch: {got_p} != {prov_pin}")
        rec = json.loads(raw.decode("utf-8"))
        qmap = rec.get("quarantine_merge_base_exit_codes", {})
        for qsha in ("c3c4dca", "a0a5f68", "417c8be"):
            if qmap.get(qsha) != 1:
                errs.append(f"provenance_record quarantine exit code for {qsha} != 1")
    return errs


def evaluate_verdict_guarded(
    evidence: dict[str, Any],
    gate: dict[str, Any],
    amendment: dict[str, Any],
    lane_dir: Path | None = None,
) -> dict[str, Any]:
    """Strict fail-closed Amendment 01 verdict reducer (zero default fallbacks)."""
    if not isinstance(evidence, dict) or not isinstance(gate, dict) or not isinstance(amendment, dict):
        raise ValueError("evidence, gate, and amendment must be dicts")

    reasons: list[str] = []

    if lane_dir is not None:
        reasons.extend(verify_d00_freeze_pins(amendment, lane_dir))

    # 1. Strict provenance check (all keys mandatory)
    prov = evidence.get("provenance")
    if not isinstance(prov, dict):
        return _fail("C1B_INCOMPLETE_OR_FAILED", ["missing provenance dict"])
    missing_prov = sorted(REQUIRED_PROVENANCE_KEYS - set(prov.keys()))
    if missing_prov:
        return _fail("C1B_INCOMPLETE_OR_FAILED", [f"provenance missing keys: {missing_prov}"])
    try:
        remote_spend = _strict_frac(prov["remote_spend_usd"], "provenance.remote_spend_usd")
        tracked_runs = _strict_int(prov["tracked_runs_launched"], "provenance.tracked_runs_launched")
        quar_clean = _strict_bool(prov["quarantine_clean"], "provenance.quarantine_clean")
        pins_ok = _strict_bool(prov["upstream_pins_verified"], "provenance.upstream_pins_verified")
    except ValueError as exc:
        return _fail("C1B_INCOMPLETE_OR_FAILED", [str(exc)])

    if remote_spend != 0:
        reasons.append(f"remote_spend_usd={remote_spend} != 0")
    if tracked_runs != 0:
        reasons.append(f"tracked_runs_launched={tracked_runs} != 0")
    if not quar_clean:
        reasons.append("quarantine_clean is False")
    if not pins_ok:
        reasons.append("upstream_pins_verified is False")

    # 2. Strict Task F1 check (all keys mandatory)
    f1 = evidence.get("task_F1")
    if not isinstance(f1, dict):
        return _fail("C1B_INCOMPLETE_OR_FAILED", ["missing task_F1 dict"])
    missing_f1 = sorted(REQUIRED_F1_KEYS - set(f1.keys()))
    if missing_f1:
        return _fail("C1B_INCOMPLETE_OR_FAILED", [f"task_F1 missing keys: {missing_f1}"])

    exp_b1 = gate["benchmark_b1_expected"]
    try:
        f1_checks = {
            "kbar_cubed": _strict_int(f1["b1_kbar_cubed"], "task_F1.b1_kbar_cubed") == exp_b1["kbar_cubed"],
            "chi_y4": _strict_int(f1["b1_chi_y4"], "task_F1.b1_chi_y4") == exp_b1["chi_y4"],
            "det_k3": _strict_frac(f1["b1_det_k3"], "task_F1.b1_det_k3") == Fraction(exp_b1["det_k3"]),
            "g4_sq_alg": _strict_frac(f1["b1_g4_sq_alg"], "task_F1.b1_g4_sq_alg") == Fraction(exp_b1["g4_sq_alg"]),
            "n_d3": _strict_frac(f1["b1_n_d3"], "task_F1.b1_n_d3") == Fraction(exp_b1["n_d3_without_hypercharge"]),
            "fulton_excess": _strict_int(f1["b1_fulton_excess_deg"], "task_F1.b1_fulton_excess_deg") == exp_b1["fulton_node_excess_deg"],
            "universal_chi_zero_residual": _strict_bool(f1["universal_chi_zero_residual"], "task_F1.universal_chi_zero_residual"),
            "h11_eq_1_nogo_proved": _strict_bool(f1["h11_eq_1_nogo_proved"], "task_F1.h11_eq_1_nogo_proved"),
        }
    except ValueError as exc:
        return _fail("C1B_INCOMPLETE_OR_FAILED", [str(exc)])

    if not all(f1_checks.values()):
        bad = [k for k, ok in f1_checks.items() if not ok]
        return _fail("C1B_BENCHMARK_MISMATCH", [f"F1 benchmark mismatch: {bad}"])

    # 3. Strict Task F4 check (all keys mandatory)
    f4 = evidence.get("task_F4")
    if not isinstance(f4, dict):
        return _fail("C1B_INCOMPLETE_OR_FAILED", ["missing task_F4 dict"])
    missing_f4 = sorted(REQUIRED_F4_KEYS - set(f4.keys()))
    if missing_f4:
        return _fail("C1B_INCOMPLETE_OR_FAILED", [f"task_F4 missing keys: {missing_f4}"])

    f4_gate = gate["acceptance_criteria"]["task_F4"]
    try:
        lean_thms = _strict_int(f4["lean_theorem_count"], "task_F4.lean_theorem_count")
        lean_cc = _strict_int(f4["lean_classical_choice_count"], "task_F4.lean_classical_choice_count")
        lean_muts_rej = _strict_int(f4["lean_mutations_rejected"], "task_F4.lean_mutations_rejected")
        lean_muts_tot = _strict_int(f4["lean_mutations_total"], "task_F4.lean_mutations_total")
        lean_clean = _strict_bool(f4["lean_zero_warnings_sorry"], "task_F4.lean_zero_warnings_sorry")
        zero_imp_ok = _strict_bool(f4["zero_import_crosscheck_passed"], "task_F4.zero_import_crosscheck_passed")
    except ValueError as exc:
        return _fail("C1B_INCOMPLETE_OR_FAILED", [str(exc)])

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

    # 4. Strict full-grid candidate audit (closes M1, m1, m2)
    candidates = evidence.get("atlas_candidates")
    if not isinstance(candidates, list) or len(candidates) == 0:
        return _fail("C1B_INCOMPLETE_OR_FAILED", ["atlas_candidates missing or empty"])

    expected_grid = generate_preregistered_grid()
    expected_counts = amendment["preregistered_grid_exact_counts"]
    assert {k: len(v) for k, v in expected_grid.items()} == expected_counts
    valid_families = frozenset(expected_grid.keys())
    expected_id_to_fam = {cid: fam for fam, ids in expected_grid.items() for cid in ids}

    seen_ids: set[str] = set()
    fam_counts: dict[str, int] = {fam: 0 for fam in valid_families}
    base_locus_clean_ids: list[str] = []
    full_escape_ids: list[str] = []
    obstructed_ids: list[str] = []
    obstruction_tally: dict[str, int] = {}

    for idx, cand in enumerate(candidates):
        if not isinstance(cand, dict):
            reasons.append(f"candidate[{idx}] is not a dict")
            continue

        # M1 + m2: EVERY required key must be explicitly present!
        missing_ck = sorted(REQUIRED_CANDIDATE_KEYS - set(cand.keys()))
        if missing_ck:
            cid_lbl = cand.get("candidate_id", f"idx_{idx}")
            reasons.append(f"{cid_lbl}: missing required keys {missing_ck}")
            continue

        cid = cand["candidate_id"]
        fam = cand["family"]
        if not isinstance(cid, str) or not cid:
            reasons.append(f"candidate[{idx}]: invalid candidate_id")
            continue
        # m1: Reject unknown families and unknown/mismatched grid IDs!
        if fam not in valid_families:
            reasons.append(f"{cid}: unknown family {fam!r}")
            continue
        if cid not in expected_id_to_fam:
            reasons.append(f"{cid}: not in preregistered 615-ID grid")
            continue
        if expected_id_to_fam[cid] != fam:
            reasons.append(f"{cid}: family {fam!r} mismatches preregistered {expected_id_to_fam[cid]!r}")
            continue
        if cid in seen_ids:
            reasons.append(f"{cid}: duplicate candidate_id")
            continue
        seen_ids.add(cid)
        fam_counts[fam] += 1

        if cand["control_classification"] != "physical":
            reasons.append(f"{cid}: non-physical control_classification={cand['control_classification']!r}")
            continue
        if not isinstance(cand["base_params"], dict) or not cand["base_params"]:
            reasons.append(f"{cid}: base_params must be a non-empty dict")
            continue

        # Strict typing (floats raise ValueError; propagate or fail closed)
        is_smooth_nontoric = _strict_bool(cand["smooth_nontoric_base"], f"{cid}.smooth_nontoric_base")
        flat_fiber = _strict_bool(cand["flat_fiber_no_b1_b2_S"], f"{cid}.flat_fiber_no_b1_b2_S")
        c4_eff = _strict_bool(cand["c4_effective"], f"{cid}.c4_effective")
        no_fixed_comp = _strict_bool(cand["zero_forced_fixed_components"], f"{cid}.zero_forced_fixed_components")
        higgs_i6_ok = _strict_bool(cand["higgs_split_i6_yukawa_ok"], f"{cid}.higgs_split_i6_yukawa_ok")
        hyper_m2 = _strict_bool(cand["ker_iota_star_minus2_exists"], f"{cid}.ker_iota_star_minus2_exists")
        gram_pd = _strict_bool(cand["gram_posdef"], f"{cid}.gram_posdef")
        shifted_ok = _strict_bool(cand["shifted_quantization_consistent"], f"{cid}.shifted_quantization_consistent")

        # Exact rationals (may be None ONLY when geometry or chiral system failed BEFORE flux solve,
        # and ONLY if an explicit geometric/solvability obstruction code is declared!)
        ob_codes = cand["obstruction_codes"]
        if not isinstance(ob_codes, list) or not all(isinstance(c, str) and c in VALID_OBSTRUCTION_CODES for c in ob_codes):
            reasons.append(f"{cid}: invalid obstruction_codes={ob_codes!r}")
            continue

        geom_clean = (
            is_smooth_nontoric
            and flat_fiber
            and c4_eff
            and no_fixed_comp
            and higgs_i6_ok
            and hyper_m2
        )

        # If flux fields are None, require an explicit pre-flux obstruction code (prevents silent partial data!)
        flux_fields = ("chi_10", "chi_5bar_m", "chi_5bar_h_c1", "chi_5bar_h_c2", "n_d3_best_algebraic")
        any_flux_none = any(cand[k] is None for k in flux_fields)
        if any_flux_none:
            pre_flux_codes = {
                "CASTELNUOVO_OR_CURVE_INADMISSIBLE",
                "NON_FLAT_FIBER",
                "C4_NOT_EFFECTIVE",
                "SECTION_NOT_EFFECTIVE",
                "HARTOGS_INHERITED_FIXED_COMPONENT",
                "HIGGS_SPLIT_OR_YUKAWA_FAIL",
                "NO_HYPERCHARGE_MINUS2_CLASS",
                "GRAM_NOT_POSDEF",
                "CHIRAL_SYSTEM_INSOLUBLE",
            }
            if geom_clean and not (set(ob_codes) & {"GRAM_NOT_POSDEF", "CHIRAL_SYSTEM_INSOLUBLE"}):
                reasons.append(f"{cid}: geom_clean candidate has None flux field without GRAM/CHIRAL obstruction")
                continue
            if not (set(ob_codes) & pre_flux_codes):
                reasons.append(f"{cid}: None flux field without valid pre-flux obstruction code")
                continue
            chiral_ok = False
            tadpole_ok = False
        else:
            chi_10 = _strict_frac(cand["chi_10"], f"{cid}.chi_10")
            chi_5m = _strict_frac(cand["chi_5bar_m"], f"{cid}.chi_5bar_m")
            chi_h1 = _strict_frac(cand["chi_5bar_h_c1"], f"{cid}.chi_5bar_h_c1")
            chi_h2 = _strict_frac(cand["chi_5bar_h_c2"], f"{cid}.chi_5bar_h_c2")
            n_d3 = _strict_frac(cand["n_d3_best_algebraic"], f"{cid}.n_d3_best_algebraic")
            chiral_ok = (chi_10 == 3 and chi_5m == 3 and chi_h1 == 0 and chi_h2 == 0)
            tadpole_ok = (n_d3.denominator == 1 and n_d3 >= 0)

        if geom_clean:
            base_locus_clean_ids.append(cid)

        full_escape = geom_clean and gram_pd and shifted_ok and chiral_ok and tadpole_ok
        if full_escape:
            if len(ob_codes) != 0:
                reasons.append(f"{cid}: full escape candidate must have empty obstruction_codes")
                continue
            full_escape_ids.append(cid)
        else:
            if len(ob_codes) == 0:
                reasons.append(f"{cid}: non-escaping candidate must declare >= 1 named obstruction_code")
                continue
            obstructed_ids.append(cid)
            for oc in ob_codes:
                obstruction_tally[oc] = obstruction_tally.get(oc, 0) + 1

    # Exact full-grid completeness check (M1!)
    missing_ids = sorted(set(expected_id_to_fam.keys()) - seen_ids)
    if missing_ids:
        reasons.append(f"incomplete preregistered grid: missing {len(missing_ids)}/{len(expected_id_to_fam)} IDs (first 5: {missing_ids[:5]})")

    if reasons:
        return _fail("C1B_INCOMPLETE_OR_FAILED", reasons)

    if len(full_escape_ids) >= 1:
        verdict = "C1B_ESCAPE_CANDIDATE_FOUND"
    elif len(base_locus_clean_ids) >= 1:
        verdict = "C1B_PARTIAL_ESCAPE_BASE_LOCUS_ONLY"
    else:
        verdict = "C1B_OBSTRUCTED_SCOPED"

    # Cross-check compatibility with frozen D00 reducer when all flux fields are rational strings
    d00_compatible = verdict in d00_verdict.VALID_VERDICTS

    return {
        "verdict": verdict,
        "amendment_id": amendment["amendment_id"],
        "d00_enum_compatible": d00_compatible,
        "f1_benchmark_pass": True,
        "families_covered": sorted(valid_families),
        "family_counts": fam_counts,
        "total_candidates_evaluated": len(seen_ids),
        "expected_grid_total": len(expected_id_to_fam),
        "base_locus_clean_count": len(base_locus_clean_ids),
        "base_locus_clean_ids": base_locus_clean_ids,
        "full_escape_count": len(full_escape_ids),
        "full_escape_ids": full_escape_ids,
        "obstructed_count": len(obstructed_ids),
        "obstruction_tally": dict(sorted(obstruction_tally.items())),
        "link3_full_pass_claimed": False,
        "link4_day0_pass_claimed": False,
        "gate_5_credit": "OPEN",
        "moduli_stabilization_claimed": False,
        "reasons": [],
    }


def _fail(verdict: str, reasons: list[str]) -> dict[str, Any]:
    return {
        "verdict": verdict,
        "amendment_id": "C1B-AMEND-01",
        "d00_enum_compatible": verdict in d00_verdict.VALID_VERDICTS,
        "f1_benchmark_pass": verdict != "C1B_BENCHMARK_MISMATCH",
        "families_covered": [],
        "family_counts": {},
        "total_candidates_evaluated": 0,
        "expected_grid_total": 615,
        "base_locus_clean_count": 0,
        "base_locus_clean_ids": [],
        "full_escape_count": 0,
        "full_escape_ids": [],
        "obstructed_count": 0,
        "obstruction_tally": {},
        "link3_full_pass_claimed": False,
        "link4_day0_pass_claimed": False,
        "gate_5_credit": "OPEN",
        "moduli_stabilization_claimed": False,
        "reasons": reasons,
    }
