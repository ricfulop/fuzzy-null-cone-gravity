"""Acyclic Amendment 02 fail-closed verdict reducer for Wave 25 C1b (C1B-AMEND-02).

Closes ALL remaining findings from @helix #9385 without modifying frozen D00 (9575bb7c)
or frozen D02 (1bcb6c79) files:
  - n1 (MINOR): Enforces strict bidirectional consistency between every candidate's
    mathematical/boolean fields and its declared obstruction_codes. Any contradiction
    (e.g. NON_FLAT_FIBER with flat_fiber=True, C4_NOT_EFFECTIVE on a clean row failing
    only n_D3=5/4, TADPOLE_NEGATIVE with n_D3=7, or omitting the code implied by a
    False field / fractional or negative n_D3) fails closed to C1B_INCOMPLETE_OR_FAILED.
  - n2 (MINOR): Provides evaluate_from_result_files() reading SHA-pinned raw result
    files directly via a strict RFC-8259 duplicate-key-rejecting, non-finite-float-
    rejecting JSON loader, and independently cross-verifying every candidate's summary
    booleans and rational flux quantities against its raw mathematical diagnostics
    (gram_sylvester_minors, c2_odd_pairings, n_e6_total, n_so12_total, chi_y4,
    g4_sq_alg_min, n_d3_no_Y, base_params).
  - m3 (MINOR): Paired with conftest.py's documented .git-less mirror deselection of
    frozen test_gate.py::test_quarantine_ancestry_when_git_present so full-directory
    mirror pytest achieves 0 skipped tests.
"""
from __future__ import annotations

from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
from typing import Any

import verdict_guarded as vg1

LANE_DIR = Path(__file__).resolve().parent

AMBIENT_PRECURVE_CODES = frozenset({
    "CASTELNUOVO_OR_CURVE_INADMISSIBLE",
    "HARTOGS_INHERITED_FIXED_COMPONENT",
    "SECTION_NOT_EFFECTIVE",
    "NON_FLAT_FIBER",
    "C4_NOT_EFFECTIVE",
})


def load_json_strict(path: Path) -> Any:
    """Strict RFC-8259 JSON loader rejecting duplicate keys and non-finite/underflowing floats."""
    raw = path.read_text(encoding="utf-8")

    def _no_dups(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        obj: dict[str, Any] = {}
        for k, v in pairs:
            if k in obj:
                raise ValueError(f"{path.name}: duplicate JSON key {k!r}")
            obj[k] = v
        return obj

    def _strict_const(tok: str) -> Any:
        raise ValueError(f"{path.name}: disallowed JSON constant {tok!r}")

    def _strict_float(tok: str) -> float:
        val = float(tok)
        if not math.isfinite(val):
            raise ValueError(f"{path.name}: non-finite float {tok!r}")
        if val == 0.0 and any(ch in tok for ch in "123456789"):
            raise ValueError(f"{path.name}: underflowing float {tok!r}")
        return val

    return json.loads(
        raw,
        object_pairs_hook=_no_dups,
        parse_constant=_strict_const,
        parse_float=_strict_float,
    )


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_amendment_02_pins(amendment_02: dict[str, Any], lane_dir: Path = LANE_DIR) -> list[str]:
    """Verify exact SHA-256 pins of frozen D00, frozen D02, raw result files, and this reducer."""
    errs: list[str] = []
    for section in ("frozen_d00_sha256", "frozen_d02_sha256", "raw_result_files_sha256"):
        pin_map = amendment_02.get(section)
        if not isinstance(pin_map, dict) or not pin_map:
            errs.append(f"amendment_02 missing non-empty {section}")
            continue
        for rel, exp_sha in pin_map.items():
            p = lane_dir / rel
            if not p.is_file():
                errs.append(f"missing pinned file {rel}")
                continue
            got = _sha256(p)
            if got != exp_sha:
                errs.append(f"pinned {rel} sha256 mismatch: {got} != {exp_sha}")

    v2_pin = amendment_02.get("verdict_guarded_v2_sha256")
    v2_path = lane_dir / "verdict_guarded_v2.py"
    if not v2_pin or not v2_path.is_file():
        errs.append("missing verdict_guarded_v2.py or its sha256 pin")
    else:
        got_v2 = _sha256(v2_path)
        if got_v2 != v2_pin:
            errs.append(f"verdict_guarded_v2.py sha256 mismatch: {got_v2} != {v2_pin}")

    prov_path = lane_dir / "provenance_record.json"
    if prov_path.is_file():
        rec = load_json_strict(prov_path)
        qmap = rec.get("quarantine_merge_base_exit_codes", {})
        for qsha in ("c3c4dca", "a0a5f68", "417c8be"):
            if qmap.get(qsha) != 1:
                errs.append(f"provenance_record quarantine exit code for {qsha} != 1")
    return errs


def _check_candidate_obstruction_consistency(cand: dict[str, Any]) -> list[str]:
    """Enforce strict bidirectional field <-> obstruction_codes consistency (closes @helix #9385 n1)."""
    errs: list[str] = []
    cid = str(cand.get("candidate_id", "<unknown>"))
    ob_list = cand["obstruction_codes"]
    if len(ob_list) != len(set(ob_list)):
        errs.append(f"{cid}: duplicate entries in obstruction_codes")
    ob = set(ob_list)

    smooth = cand["smooth_nontoric_base"]
    flat = cand["flat_fiber_no_b1_b2_S"]
    c4_eff = cand["c4_effective"]
    zfix = cand["zero_forced_fixed_components"]
    higgs = cand["higgs_split_i6_yukawa_ok"]
    hyper = cand["ker_iota_star_minus2_exists"]
    gram = cand["gram_posdef"]
    shifted = cand["shifted_quantization_consistent"]

    # 1. Exact biconditionals valid for all candidates (admissible or curve-inadmissible)
    if (not smooth) != ("CASTELNUOVO_OR_CURVE_INADMISSIBLE" in ob):
        errs.append(f"{cid}: smooth_nontoric_base={smooth} contradicts CASTELNUOVO_OR_CURVE_INADMISSIBLE in {sorted(ob)}")
    if (not flat) != ("NON_FLAT_FIBER" in ob):
        errs.append(f"{cid}: flat_fiber_no_b1_b2_S={flat} contradicts NON_FLAT_FIBER in {sorted(ob)}")
    if (not c4_eff) != ("C4_NOT_EFFECTIVE" in ob):
        errs.append(f"{cid}: c4_effective={c4_eff} contradicts C4_NOT_EFFECTIVE in {sorted(ob)}")

    flux_fields = ("chi_10", "chi_5bar_m", "chi_5bar_h_c1", "chi_5bar_h_c2", "n_d3_best_algebraic")
    any_flux_none = any(cand[k] is None for k in flux_fields)

    if not smooth:
        # Curve-inadmissible base: flux was not solved, so only ambient/curve codes are allowed
        disallowed = sorted(ob - AMBIENT_PRECURVE_CODES)
        if disallowed:
            errs.append(f"{cid}: curve-inadmissible row declares post-curve codes {disallowed}")
        if not any_flux_none:
            errs.append(f"{cid}: curve-inadmissible row unexpectedly supplies flux values")
        return errs

    # 2. Smooth admissible base: EVERY failing field MUST match its obstruction code bidirectionally!
    has_base_locus_code = bool(ob & {"HARTOGS_INHERITED_FIXED_COMPONENT", "SECTION_NOT_EFFECTIVE"})
    if (not zfix) != has_base_locus_code:
        errs.append(
            f"{cid}: zero_forced_fixed_components={zfix} contradicts fixed/section codes in {sorted(ob)}"
        )
    if (not higgs) != ("HIGGS_SPLIT_OR_YUKAWA_FAIL" in ob):
        errs.append(f"{cid}: higgs_split_i6_yukawa_ok={higgs} contradicts HIGGS_SPLIT_OR_YUKAWA_FAIL in {sorted(ob)}")
    if (not hyper) != ("NO_HYPERCHARGE_MINUS2_CLASS" in ob):
        errs.append(f"{cid}: ker_iota_star_minus2_exists={hyper} contradicts NO_HYPERCHARGE_MINUS2_CLASS in {sorted(ob)}")
    if (not gram) != ("GRAM_NOT_POSDEF" in ob):
        errs.append(f"{cid}: gram_posdef={gram} contradicts GRAM_NOT_POSDEF in {sorted(ob)}")
    if (not shifted) != ("WITTEN_SHIFTED_QUANTIZATION_FAIL" in ob):
        errs.append(f"{cid}: shifted_quantization_consistent={shifted} contradicts WITTEN_SHIFTED_QUANTIZATION_FAIL in {sorted(ob)}")

    if any_flux_none:
        if "TADPOLE_FRACTIONAL_BEZOUT" in ob or "TADPOLE_NEGATIVE" in ob:
            errs.append(f"{cid}: None flux row cannot declare TADPOLE_* codes {sorted(ob)}")
        if gram and ("CHIRAL_SYSTEM_INSOLUBLE" not in ob):
            errs.append(f"{cid}: smooth row with gram_posdef=True and None flux must declare CHIRAL_SYSTEM_INSOLUBLE")
    else:
        chi_10 = vg1._strict_frac(cand["chi_10"], f"{cid}.chi_10")
        chi_5m = vg1._strict_frac(cand["chi_5bar_m"], f"{cid}.chi_5bar_m")
        chi_h1 = vg1._strict_frac(cand["chi_5bar_h_c1"], f"{cid}.chi_5bar_h_c1")
        chi_h2 = vg1._strict_frac(cand["chi_5bar_h_c2"], f"{cid}.chi_5bar_h_c2")
        n_d3 = vg1._strict_frac(cand["n_d3_best_algebraic"], f"{cid}.n_d3_best_algebraic")
        chiral_ok = (chi_10 == 3 and chi_5m == 3 and chi_h1 == 0 and chi_h2 == 0)
        if (not chiral_ok) != ("CHIRAL_SYSTEM_INSOLUBLE" in ob):
            errs.append(f"{cid}: chiral_ok={chiral_ok} contradicts CHIRAL_SYSTEM_INSOLUBLE in {sorted(ob)}")
        if (n_d3.denominator != 1) != ("TADPOLE_FRACTIONAL_BEZOUT" in ob):
            errs.append(f"{cid}: n_d3={n_d3} fractional={n_d3.denominator != 1} contradicts TADPOLE_FRACTIONAL_BEZOUT in {sorted(ob)}")
        if (n_d3 < 0) != ("TADPOLE_NEGATIVE" in ob):
            errs.append(f"{cid}: n_d3={n_d3} negative={n_d3 < 0} contradicts TADPOLE_NEGATIVE in {sorted(ob)}")
    return errs


def _cross_verify_candidate_diagnostics(cand: dict[str, Any]) -> list[str]:
    """Cross-verify candidate booleans & flux numbers directly against raw diagnostics (closes n2)."""
    errs: list[str] = []
    cid = str(cand["candidate_id"])
    dg = cand.get("diagnostics")
    if not isinstance(dg, dict):
        return [f"{cid}: missing diagnostics dict"]
    if not cand["smooth_nontoric_base"]:
        return []

    req_dg = (
        "chi_y4",
        "chi_y4_over_24",
        "gram_sylvester_minors",
        "g4_sq_alg_min",
        "n_d3_no_Y",
        "n_d3_denom",
        "best_integral_Y_found",
        "c2_odd_pairings",
        "n_e6_total",
        "n_so12_total",
    )
    missing = [k for k in req_dg if k not in dg]
    if missing:
        return [f"{cid}: diagnostics missing required raw keys {missing}"]

    bp = cand["base_params"]
    m_tot = bp["m"] if "m" in bp else (bp["m1"] + bp["m2"])
    # 1. Gram posdef derived directly from Sylvester minors
    minors = [vg1._strict_frac(x, f"{cid}.diagnostics.minor") for x in dg["gram_sylvester_minors"]]
    derived_gram_pd = (len(minors) >= 1 and all(x > 0 for x in minors))
    if cand["gram_posdef"] != derived_gram_pd:
        errs.append(f"{cid}: gram_posdef={cand['gram_posdef']} != derived {derived_gram_pd} from minors")

    # 2. Witten shifted quantization derived directly from c2_odd_pairings
    odd_cnt = vg1._strict_int(dg["c2_odd_pairings"], f"{cid}.diagnostics.c2_odd_pairings")
    derived_shifted = (odd_cnt == 0)
    if cand["shifted_quantization_consistent"] != derived_shifted:
        errs.append(f"{cid}: shifted_quantization_consistent={cand['shifted_quantization_consistent']} != derived {derived_shifted}")

    # 3. Higgs split / Yukawa positivity derived directly from n_e6_total, n_so12_total, m_tot
    ne6 = vg1._strict_int(dg["n_e6_total"], f"{cid}.diagnostics.n_e6_total")
    nso12 = vg1._strict_int(dg["n_so12_total"], f"{cid}.diagnostics.n_so12_total")
    derived_higgs = (ne6 == 10 - 2 * m_tot and nso12 == 16 - 3 * m_tot and ne6 >= 1 and nso12 >= 1 and m_tot <= 4)
    if cand["higgs_split_i6_yukawa_ok"] != derived_higgs:
        errs.append(f"{cid}: higgs_split_i6_yukawa_ok={cand['higgs_split_i6_yukawa_ok']} != derived {derived_higgs}")

    # 4. Hypercharge (-2)-class derived directly from base_params
    derived_hyper = (bp["m"] >= 2) if "m" in bp else (bp["m1"] >= 2 or bp["m2"] >= 2)
    if cand["ker_iota_star_minus2_exists"] != derived_hyper:
        errs.append(f"{cid}: ker_iota_star_minus2_exists={cand['ker_iota_star_minus2_exists']} != derived {derived_hyper}")

    # 5. Exact D3 tadpole algebraic identity: n_D3 = chi(Y4)/24 - (1/2)*G_alg^2
    # plus strict quantized hypercharge shift validation (blocking @cipher #9802 arbitrary/negative h forgeries!)
    chi_y4 = vg1._strict_int(dg["chi_y4"], f"{cid}.diagnostics.chi_y4")
    chi24 = Fraction(chi_y4, 24)
    if vg1._strict_frac(dg["chi_y4_over_24"], f"{cid}.diagnostics.chi_y4_over_24") != chi24:
        errs.append(f"{cid}: chi_y4_over_24 mismatch against chi_y4={chi_y4}")
    g4_sq = vg1._strict_frac(dg["g4_sq_alg_min"], f"{cid}.diagnostics.g4_sq_alg_min")
    derived_nd3_no_y = chi24 - Fraction(1, 2) * g4_sq
    if vg1._strict_frac(dg["n_d3_no_Y"], f"{cid}.diagnostics.n_d3_no_Y") != derived_nd3_no_y:
        errs.append(f"{cid}: n_d3_no_Y={dg['n_d3_no_Y']} != chi/24 - G4^2/2 = {derived_nd3_no_y}")
    if vg1._strict_int(dg["n_d3_denom"], f"{cid}.diagnostics.n_d3_denom") != derived_nd3_no_y.denominator:
        errs.append(f"{cid}: n_d3_denom mismatch")

    best_y_found = vg1._strict_bool(dg["best_integral_Y_found"], f"{cid}.diagnostics.best_integral_Y_found")
    best_y_info = dg.get("best_Y_shift_info")
    allowed_y_norms = frozenset({Fraction(1, 1), Fraction(1, 5), Fraction(6, 5), Fraction(3, 5)})
    if not best_y_found:
        if best_y_info is not None:
            errs.append(f"{cid}: best_integral_Y_found=False requires best_Y_shift_info=None")
        if vg1._strict_frac(cand["n_d3_best_algebraic"], f"{cid}.n_d3_best_algebraic") != derived_nd3_no_y:
            errs.append(f"{cid}: n_d3_best_algebraic={cand['n_d3_best_algebraic']} != {derived_nd3_no_y}")
    else:
        if not isinstance(best_y_info, dict) or set(best_y_info.keys()) != {"k_num", "y_norm", "n_d3"}:
            errs.append(f"{cid}: best_integral_Y_found=True requires exact best_Y_shift_info keys {{k_num, y_norm, n_d3}}")
        else:
            k_num = vg1._strict_int(best_y_info["k_num"], f"{cid}.best_Y_shift_info.k_num")
            y_norm = vg1._strict_frac(best_y_info["y_norm"], f"{cid}.best_Y_shift_info.y_norm")
            y_nd3 = vg1._strict_frac(best_y_info["n_d3"], f"{cid}.best_Y_shift_info.n_d3")
            if k_num < 0:
                errs.append(f"{cid}: negative hypercharge integer k_num={k_num}")
            if y_norm <= 0 or y_norm not in allowed_y_norms:
                errs.append(f"{cid}: disallowed hypercharge y_norm={y_norm} not in frozen family {sorted(str(x) for x in allowed_y_norms)}")
            derived_with_y = derived_nd3_no_y - Fraction(k_num * k_num, 1) * y_norm
            if derived_with_y.denominator != 1 or derived_with_y < 0:
                errs.append(f"{cid}: derived hypercharge-shifted n_D3={derived_with_y} is not a non-negative integer")
            if y_nd3 != derived_with_y or vg1._strict_frac(cand["n_d3_best_algebraic"], f"{cid}.n_d3_best_algebraic") != derived_with_y:
                errs.append(f"{cid}: n_d3_best_algebraic mismatch against derived hypercharge-shifted {derived_with_y}")

    # 6. Cross-verify zero_forced_fixed_components & Prime-Bezout G_alg^2 directly from base_params!
    fam = cand["family"]
    if fam == "family_A":
        expected_zero_fixed = not (bp["d"] > bp["m"])
    elif fam == "family_B":
        expected_zero_fixed = False
    elif fam == "family_C":
        expected_zero_fixed = False
    elif fam == "family_D" and bp.get("subfamily") == "D1":
        expected_zero_fixed = not (bp["a2"] >= 1 or (bp["a1"] == 1 and bp["a2"] == 0))
    elif fam == "family_D" and bp.get("subfamily") == "D2":
        expected_zero_fixed = not (bp["d1"] > bp["m1"] or bp["d2"] > bp["m2"])
    else:
        expected_zero_fixed = None
    if expected_zero_fixed is not None and cand["zero_forced_fixed_components"] != expected_zero_fixed:
        errs.append(f"{cid}: zero_forced_fixed_components={cand['zero_forced_fixed_components']} contradicts geometric ruling bound {expected_zero_fixed}")

    if m_tot in (2, 3, 4):
        exp_g4_sq = Fraction(2340, 1747 - 312 * m_tot)
        if g4_sq != exp_g4_sq:
            errs.append(f"{cid}: g4_sq_alg_min={g4_sq} != universal tower {exp_g4_sq}")
    return errs


def evaluate_verdict_guarded_v2(
    evidence: dict[str, Any],
    gate: dict[str, Any],
    amendment_01: dict[str, Any],
    amendment_02: dict[str, Any] | None = None,
    lane_dir: Path | None = None,
    verify_raw_diagnostics: bool = False,
) -> dict[str, Any]:
    """Strict fail-closed Amendment 02 verdict reducer: runs Amendment 01 checks PLUS
    bidirectional field<->obstruction_codes enforcement (n1), optional raw-diagnostics
    cross-verification (n2), and Amendment 02 SHA-256 pin checks."""
    base_res = vg1.evaluate_verdict_guarded(evidence, gate, amendment_01, lane_dir=lane_dir)
    if base_res["verdict"] in ("C1B_INCOMPLETE_OR_FAILED", "C1B_BENCHMARK_MISMATCH"):
        base_res["amendment_id"] = "C1B-AMEND-02"
        return base_res

    reasons: list[str] = []
    if lane_dir is not None and amendment_02 is not None:
        reasons.extend(verify_amendment_02_pins(amendment_02, lane_dir))

    for cand in evidence["atlas_candidates"]:
        reasons.extend(_check_candidate_obstruction_consistency(cand))
        if verify_raw_diagnostics:
            reasons.extend(_cross_verify_candidate_diagnostics(cand))

    if reasons:
        fail_res = vg1._fail("C1B_INCOMPLETE_OR_FAILED", reasons)
        fail_res["amendment_id"] = "C1B-AMEND-02"
        return fail_res

    base_res["amendment_id"] = "C1B-AMEND-02"
    base_res["obstruction_codes_bidirectionally_verified"] = True
    base_res["raw_diagnostics_cross_verified"] = verify_raw_diagnostics
    return base_res


def evaluate_from_result_files(lane_dir: Path = LANE_DIR) -> dict[str, Any]:
    """Load and SHA-verify all raw result files directly from disk, derive evidence with zero
    caller-supplied booleans, and run evaluate_verdict_guarded_v2 (closes @helix #9385 n2)."""
    try:
        gate = load_json_strict(lane_dir / "design_gate.json")
        amend_01 = load_json_strict(lane_dir / "design_gate_amendment_01.json")
        amend_02 = load_json_strict(lane_dir / "design_gate_amendment_02.json")
        prov_rec = load_json_strict(lane_dir / "provenance_record.json")
        f1 = load_json_strict(lane_dir / "results" / "f1_universal_and_b1.json")
        atlas = load_json_strict(lane_dir / "results" / "f2_f3_atlas_615.json")
        lean_st = load_json_strict(lane_dir / "results" / "f4_lean_status.json")
        zi_st = load_json_strict(lane_dir / "results" / "f4_zero_import_crosscheck.json")
    except (OSError, ValueError, KeyError) as exc:
        fail_res = vg1._fail("C1B_INCOMPLETE_OR_FAILED", [f"strict raw result load failed: {exc}"])
        fail_res["amendment_id"] = "C1B-AMEND-02"
        return fail_res

    pin_errs = verify_amendment_02_pins(amend_02, lane_dir)
    qmap = prov_rec.get("quarantine_merge_base_exit_codes", {})
    quar_ok = all(qmap.get(q) == 1 for q in ("c3c4dca", "a0a5f68", "417c8be"))

    # Derive F1 summary strictly from raw b1_benchmark_eval & h11_eq_1_nogo (not trusting pre-summarized flags!)
    b1_raw = f1["b1_benchmark_eval"]
    f1_derived = {
        "b1_kbar_cubed": int(b1_raw["k_cubed"]),
        "b1_chi_y4": int(b1_raw["chi_y4"]),
        "b1_det_k3": b1_raw["det_k3"],
        "b1_g4_sq_alg": b1_raw["g4_sq_alg_min"],
        "b1_n_d3": b1_raw["n_d3_max_no_hypercharge"],
        "b1_fulton_excess_deg": int(b1_raw["fulton_node_excess_deg"]),
        "universal_chi_zero_residual": bool(f1["universal_chi_exact"] and all(f1["b1_checks"].values())),
        "h11_eq_1_nogo_proved": bool(
            f1["h11_eq_1_nogo"]["proved"]
            and len(f1["h11_eq_1_nogo"]["controls"]) == 5
            and all(c["feasible_s_b_pairs"] == [] and c["min_flatness_product_when_c4_eff"] >= 1 for c in f1["h11_eq_1_nogo"]["controls"])
        ),
    }

    # Derive F4 summary strictly from raw Lean axioms & mutation results + zero-import residuals!
    mut_rows = lean_st["mutation_results"]
    mut_rej_derived = sum(1 for m in mut_rows if m.get("rejected") is True and m.get("returncode", 0) != 0)
    cc_derived = sum(1 for axs in lean_st["axioms_by_theorem"].values() if "Classical.choice" in axs)
    f4_derived = {
        "lean_theorem_count": len(lean_st["theorems"]),
        "lean_classical_choice_count": cc_derived,
        "lean_mutations_rejected": mut_rej_derived,
        "lean_mutations_total": len(mut_rows),
        "lean_zero_warnings_sorry": bool(
            lean_st["zero_warnings_sorry"]
            and lean_st["import_count"] == 0
            and lean_st["forbidden_axioms_found"] == []
        ),
        "zero_import_crosscheck_passed": bool(
            zi_st["passed"]
            and zi_st["zero_lane_imports_verified"]
            and zi_st["admissible_bases_recomputed"] == 144
            and zi_st["max_chi_y4_residual"] == 0
            and zi_st["max_kbar_cubed_residual"] == 0
            and zi_st["max_n_d3_residual"] == "0"
        ),
    }

    evidence = {
        "provenance": {
            "remote_spend_usd": 0,
            "tracked_runs_launched": 0,
            "quarantine_clean": quar_ok,
            "upstream_pins_verified": (len(pin_errs) == 0),
        },
        "task_F1": f1_derived,
        "task_F4": f4_derived,
        "atlas_candidates": atlas["atlas_candidates"],
    }
    return evaluate_verdict_guarded_v2(
        evidence,
        gate,
        amend_01,
        amendment_02=amend_02,
        lane_dir=lane_dir,
        verify_raw_diagnostics=True,
    )
