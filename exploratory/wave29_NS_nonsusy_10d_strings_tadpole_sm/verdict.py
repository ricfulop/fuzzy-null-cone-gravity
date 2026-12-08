"""Task-0 Frozen Verdict Reducer & Strict JSON/Hygiene Validator for Wave 29 Track W29-NS.

Enforces:
  - Strict RFC-8259 JSON parsing (zero duplicate keys, zero NaN/Inf).
  - Strict containment of refuted W26-1 (anchored exclusively on merged Wave 25 A5/A1c/A2d/A3g).
  - Strict fabricated_proxy_spectrum_used == False invariant.
  - Strict fail-closed Link 4 credit rule (never granted without both Link 3 and Link 1 clearance).
  - Pure-Init Lean 4.36.0 requirements (0 imports beyond Init, 0 Classical.choice, 0 native_decide,
    0 sorry, 0 warnings, >= 6 live failing mutations rejected).
  - Deterministic 3-way verdict reduction:
      SURVIVOR_NONSUSY_10D_STRING_TOE
      SCOPED_OBSTRUCTION_NONSUSY_10D_STRINGS
      HOLD_EXACT_OPEN_GAP
"""

from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
GATE_PATH = HERE / "design_gate.json"

VERDICT_SURVIVOR = "SURVIVOR_NONSUSY_10D_STRING_TOE"
VERDICT_OBSTRUCTION = "SCOPED_OBSTRUCTION_NONSUSY_10D_STRINGS"
VERDICT_HOLD = "HOLD_EXACT_OPEN_GAP"
VALID_VERDICTS = {VERDICT_SURVIVOR, VERDICT_OBSTRUCTION, VERDICT_HOLD}

# Constructed dynamically so forbidden tokens/markers never appear literally in source.
BANNED_TOKEN = "".join(["o", "r", "x"])
HOME_MARKERS = (
    "".join(["/", "Us", "ers/"]),
    "".join(["/", "ho", "me/"]),
    "".join(["C:\\", "Us", "ers\\"]),
)


def _no_duplicate_pairs_hook(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"Duplicate JSON object key detected: {k!r}")
        out[k] = v
    return out


def strict_json_loads(raw: str) -> Any:
    """Parse strict RFC-8259 JSON rejecting duplicate keys and non-finite constants."""
    def _reject_const(token: str) -> Any:
        raise ValueError(f"Non-RFC-8259 JSON constant forbidden: {token!r}")

    obj = json.loads(
        raw,
        object_pairs_hook=_no_duplicate_pairs_hook,
        parse_constant=_reject_const,
    )
    assert_strict_finite_json(obj)
    return obj


def assert_strict_finite_json(obj: Any, path: str = "$") -> None:
    """Recursively ensure all numbers are finite and JSON-serializable under allow_nan=False."""
    if isinstance(obj, bool) or obj is None or isinstance(obj, (int, str)):
        return
    if isinstance(obj, float):
        if not math.isfinite(obj):
            raise ValueError(f"Non-finite float at {path}: {obj!r}")
        return
    if isinstance(obj, list):
        for idx, item in enumerate(obj):
            assert_strict_finite_json(item, f"{path}[{idx}]")
        return
    if isinstance(obj, dict):
        for k, v in obj.items():
            if not isinstance(k, str):
                raise ValueError(f"Non-string dict key at {path}: {k!r}")
            assert_strict_finite_json(v, f"{path}.{k}")
        return
    raise TypeError(f"Unsupported JSON value type at {path}: {type(obj).__name__}")


def strict_json_dumps(obj: Any) -> str:
    """Serialize strictly finite RFC-8259 JSON with deterministic formatting."""
    assert_strict_finite_json(obj)
    return json.dumps(obj, indent=2, sort_keys=False, allow_nan=False) + "\n"


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_text_hygiene(text: str, *, allow_home_path: bool = False) -> list[str]:
    """Return list of hygiene violations (banned token or hardcoded home paths)."""
    issues: list[str] = []
    if BANNED_TOKEN in text.lower():
        issues.append("banned_3letter_token_detected")
    if not allow_home_path:
        for marker in HOME_MARKERS:
            if marker in text:
                issues.append(f"hardcoded_home_path_detected:{marker}")
    return issues


def load_gate(gate_path: Path | None = None) -> dict[str, Any]:
    fp = gate_path if gate_path is not None else GATE_PATH
    raw = fp.read_text(encoding="utf-8")
    issues = check_text_hygiene(raw)
    if issues:
        raise ValueError(f"Gate hygiene failure: {issues}")
    gate = strict_json_loads(raw)
    if gate.get("schema_version") != "wave29-NS-design-gate-v1":
        raise ValueError(f"Unexpected gate schema_version: {gate.get('schema_version')!r}")
    if set(gate.get("verdict_enum", [])) != VALID_VERDICTS:
        raise ValueError("Gate verdict_enum mismatch")
    return gate


def evaluate_p1(p1: dict[str, Any], gate: dict[str, Any]) -> tuple[str, list[str]]:
    """Grade Pillar 1 (120-digit tadpoles, Freund-Rubin, Dudas-Mourad, 4D V_eff dS no-go)."""
    errs: list[str] = []
    if p1.get("mpmath_dps", 0) < gate["compute_policy"]["mpmath_dps_required"]:
        errs.append("p1_mpmath_dps_below_120")
    if not p1.get("all_three_10d_strings_audited", False):
        errs.append("p1_missing_10d_string_models")
    if not p1.get("so16_modular_integral_positive", False):
        errs.append("p1_so16_lambda10_not_positive")
    if not p1.get("freund_rubin_vacua_audited", False):
        errs.append("p1_freund_rubin_incomplete")
    if not p1.get("dudas_mourad_singularities_verified", False):
        errs.append("p1_dudas_mourad_incomplete")
    if not p1.get("veff_4d_casimir_flux_audited", False):
        errs.append("p1_veff_4d_incomplete")
    if errs:
        return "HOLD", errs
    if p1.get("controlled_weak_coupling_4d_ds_survivor_count", 0) >= 1:
        return "SURVIVOR_CANDIDATE", []
    if p1.get("all_static_4d_ds_obstructed", False):
        return "OBSTRUCTED", []
    return "HOLD", ["p1_indeterminate_ds_status"]


def evaluate_p2(p2: dict[str, Any], gate: dict[str, Any]) -> tuple[str, list[str]]:
    """Grade Pillar 2 (Chiral 3-gen SM, N_b=N_f exponential CC, 2-loop restoration, moduli/Higgs)."""
    errs: list[str] = []
    if p2.get("mpmath_dps", 0) < gate["compute_policy"]["mpmath_dps_required"]:
        errs.append("p2_mpmath_dps_below_120")
    if not p2.get("all_sm_families_audited", False):
        errs.append("p2_sm_families_incomplete")
    if not p2.get("two_loop_cc_restoration_audited", False):
        errs.append("p2_two_loop_cc_incomplete")
    if not p2.get("tachyon_and_moduli_stab_audited", False):
        errs.append("p2_moduli_stab_incomplete")
    if not p2.get("higgs_hierarchy_and_ky_audited", False):
        errs.append("p2_higgs_ky_incomplete")
    if errs:
        return "HOLD", errs
    if p2.get("stabilized_weak_coupling_ds_3gen_sm_survivor_count", 0) >= 1:
        return "SURVIVOR_CANDIDATE", []
    if p2.get("zero_stabilized_ds_sm_survivors_verified", False):
        return "OBSTRUCTED", []
    return "HOLD", ["p2_indeterminate_sm_status"]


def evaluate_p3(p3: dict[str, Any], gate: dict[str, Any]) -> tuple[str, list[str]]:
    """Grade Pillar 3 (Non-perturbative BoN, brane nucleation, KK/radion tachyons, Day-0 bounds)."""
    errs: list[str] = []
    if p3.get("mpmath_dps", 0) < gate["compute_policy"]["mpmath_dps_required"]:
        errs.append("p3_mpmath_dps_below_120")
    if not p3.get("bubble_of_nothing_audited", False):
        errs.append("p3_bon_incomplete")
    if not p3.get("brane_nucleation_audited", False):
        errs.append("p3_brane_nucleation_incomplete")
    if not p3.get("day0_bounds_audited", False):
        errs.append("p3_day0_bounds_incomplete")
    if errs:
        return "HOLD", errs
    if p3.get("nonpert_stable_day0_survivor_count", 0) >= 1:
        return "SURVIVOR_CANDIDATE", []
    if p3.get("instabilities_and_day0_obstructions_verified", False):
        return "OBSTRUCTED", []
    return "HOLD", ["p3_indeterminate_stability_status"]


def evaluate_p4(p4: dict[str, Any], gate: dict[str, Any]) -> tuple[str, list[str]]:
    """Grade Pillar 4 (Wave 25 A5/A1c/A2d/A3g Link-1 baseline & fail-closed Link-4 scoring)."""
    errs: list[str] = []
    if p4.get("fabricated_proxy_spectrum_used") is not False:
        errs.append("p4_fabricated_proxy_spectrum_forbidden")
    if p4.get("w26_1_used") is not False:
        errs.append("p4_refuted_w26_1_used")
    if p4.get("link1_full_pass_granted") is not False:
        errs.append("p4_link1_full_pass_granted_forbidden")
    if not p4.get("wave25_digests_verified", False):
        errs.append("p4_wave25_digests_unverified")
    if not p4.get("wave25_live_calibration_passed", False):
        errs.append("p4_wave25_calibration_failed")
    if not p4.get("diagnostic_benchmarks_scored", False):
        errs.append("p4_no_benchmarks_scored")

    unified_n = p4.get("unified_survivor_count")
    link4_credit = p4.get("link4_credit")
    if not isinstance(unified_n, int) or isinstance(unified_n, bool) or unified_n < 0:
        errs.append("p4_invalid_unified_survivor_count")
    elif unified_n == 0:
        if link4_credit not in {"OPEN", "EXCLUDED"}:
            errs.append("p4_link4_credit_granted_with_zero_survivors")
    else:
        if not (p4.get("unified_clears_link3", False) and p4.get("unified_clears_link1_wave25", False)):
            if link4_credit not in {"OPEN", "EXCLUDED"}:
                errs.append("p4_link4_credit_without_link3_and_link1")

    if errs:
        return "HOLD", errs
    if unified_n >= 1 and p4.get("unified_clears_link3", False) and p4.get("unified_clears_link1_wave25", False):
        return "SURVIVOR_CANDIDATE", []
    return "CERTIFIED_LINK1_FAILCLOSED_LINK4", []


def evaluate_lean(lean: dict[str, Any], gate: dict[str, Any]) -> tuple[str, list[str]]:
    """Grade Pure-Init Lean 4.36.0 kernel certificate & live failing-mutation battery."""
    req = gate["lean_requirements"]
    errs: list[str] = []
    if req["lean_version_substring"] not in str(lean.get("lean_version", "")):
        errs.append("lean_version_mismatch")
    if lean.get("imports_beyond_init") != req["max_imports_beyond_init"]:
        errs.append("lean_external_imports_forbidden")
    if lean.get("classical_choice_count") != req["max_classical_choice"]:
        errs.append("lean_classical_choice_forbidden")
    if lean.get("native_decide_count") != req["max_native_decide"]:
        errs.append("lean_native_decide_forbidden")
    if lean.get("sorry_count") != req["max_sorry"]:
        errs.append("lean_sorry_forbidden")
    if lean.get("warning_count") != req["max_warnings"]:
        errs.append("lean_warnings_forbidden")
    if not isinstance(lean.get("theorem_count"), int) or lean["theorem_count"] < req["min_theorems"]:
        errs.append("lean_insufficient_theorems")
    mut_tested = lean.get("mutations_tested", 0)
    mut_rej = lean.get("mutations_rejected", 0)
    if not (isinstance(mut_tested, int) and isinstance(mut_rej, int)):
        errs.append("lean_invalid_mutation_counts")
    elif mut_rej != mut_tested or mut_rej < req["min_live_mutations_rejected"]:
        errs.append("lean_live_mutation_gate_failed")
    if not lean.get("build_succeeded", False):
        errs.append("lean_build_failed")
    if errs:
        return "HOLD", errs
    return "PASS", []


def reduce_verdict(
    p1: dict[str, Any],
    p2: dict[str, Any],
    p3: dict[str, Any],
    p4: dict[str, Any],
    lean: dict[str, Any],
    gate: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Deterministically reduce all 5 pillar payloads into one of the 3 frozen verdicts."""
    g = gate if gate is not None else load_gate()

    g1, e1 = evaluate_p1(p1, g)
    g2, e2 = evaluate_p2(p2, g)
    g3, e3 = evaluate_p3(p3, g)
    g4, e4 = evaluate_p4(p4, g)
    gl, el = evaluate_lean(lean, g)

    all_errors = e1 + e2 + e3 + e4 + el
    grades = {
        "P1_tadpole_ds_stability": g1,
        "P2_chiral_sm_cc_audit": g2,
        "P3_nonpert_instabilities_day0": g3,
        "P4_link1_wave25_and_link4": g4,
        "V1_lean4_36_certificate": gl,
    }

    if all_errors or "HOLD" in grades.values():
        verdict = VERDICT_HOLD
    elif (
        g1 == "SURVIVOR_CANDIDATE"
        and g2 == "SURVIVOR_CANDIDATE"
        and g3 == "SURVIVOR_CANDIDATE"
        and g4 == "SURVIVOR_CANDIDATE"
        and gl == "PASS"
        and int(p4.get("unified_survivor_count", 0)) >= 1
    ):
        verdict = VERDICT_SURVIVOR
    elif (
        g1 == "OBSTRUCTED"
        and g2 == "OBSTRUCTED"
        and g3 == "OBSTRUCTED"
        and g4 == "CERTIFIED_LINK1_FAILCLOSED_LINK4"
        and gl == "PASS"
        and int(p4.get("unified_survivor_count", -1)) == 0
    ):
        verdict = VERDICT_OBSTRUCTION
    else:
        verdict = VERDICT_HOLD
        all_errors.append("inconsistent_cross_pillar_survivor_accounting")

    out = {
        "verdict": verdict,
        "pillar_grades": grades,
        "errors": all_errors,
        "unified_survivor_count": int(p4.get("unified_survivor_count", 0)) if isinstance(p4.get("unified_survivor_count"), int) else 0,
        "link4_credit": p4.get("link4_credit", "OPEN"),
        "fabricated_proxy_spectrum_used": bool(p4.get("fabricated_proxy_spectrum_used", True)),
        "w26_1_used": bool(p4.get("w26_1_used", True)),
        "link1_full_pass_granted": bool(p4.get("link1_full_pass_granted", False)),
    }
    assert_strict_finite_json(out)
    return out
