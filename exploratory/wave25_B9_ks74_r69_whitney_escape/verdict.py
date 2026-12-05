"""Fail-closed verdict classifier for Wave 25 Lane B9 (KS_74_4_28 R69 w[2] escape audit)."""

from __future__ import annotations

from fractions import Fraction
from typing import Any

VALID_VERDICTS = (
    "B9-ALL-ESCAPES-OBSTRUCTED",
    "B9-CONDITIONAL-NONAMBIENT-OR-WHITNEY-ESCAPE",
    "B9-ODD-FLUX-ONLY-SUPPRESSED",
    "B9-INCOMPLETE-OR-INVALID",
)

VALID_W1_CLASSES = (
    "PROPER_NONFACTORIZED_WHITNEY",
    "FACTORIZED_INTO_BRANE_PAIRS",
    "FIXED_COMPONENT_COLLAPSE",
)

VALID_W4_CLASSES = (
    "CONTROLLED_INTERIOR_ADS_FOUND",
    "EXTREME_PFAFFIAN_HIERARCHY_OR_UNCONTROLLED_REGIME",
    "OBSTRUCTED_KAHLER_OR_BBHL_OR_HESSIAN",
)


def _req_bool(obj: dict[str, Any], key: str, errs: list[str]) -> bool | None:
    if key not in obj:
        errs.append(f"missing bool key: {key}")
        return None
    val = obj[key]
    if type(val) is not bool:
        errs.append(f"key {key} must be strict bool, got {type(val).__name__}")
        return None
    return val


def _req_int(obj: dict[str, Any], key: str, errs: list[str], min_val: int | None = None) -> int | None:
    if key not in obj:
        errs.append(f"missing int key: {key}")
        return None
    val = obj[key]
    if type(val) is not int:
        errs.append(f"key {key} must be strict int (not bool/float), got {type(val).__name__}")
        return None
    if min_val is not None and val < min_val:
        errs.append(f"key {key}={val} < {min_val}")
        return None
    return val


def _req_str(obj: dict[str, Any], key: str, errs: list[str], allowed: tuple[str, ...] | None = None) -> str | None:
    if key not in obj:
        errs.append(f"missing str key: {key}")
        return None
    val = obj[key]
    if type(val) is not str or not val.strip():
        errs.append(f"key {key} must be non-empty str")
        return None
    if allowed is not None and val not in allowed:
        errs.append(f"key {key}={val!r} not in {allowed}")
        return None
    return val


def _req_frac(obj: dict[str, Any], key: str, errs: list[str]) -> Fraction | None:
    if key not in obj:
        errs.append(f"missing fraction key: {key}")
        return None
    val = obj[key]
    if type(val) is bool or not isinstance(val, (int, str)):
        errs.append(f"key {key} must be exact int or fraction str, got {type(val).__name__}")
        return None
    try:
        return Fraction(val)
    except (ValueError, ZeroDivisionError) as exc:
        errs.append(f"key {key}={val!r} invalid Fraction: {exc}")
        return None


def evaluate_b9_verdict(summary: dict[str, Any]) -> dict[str, Any]:
    """Classify B9 task outputs strictly fail-closed."""
    if not isinstance(summary, dict):
        return {
            "verdict": "B9-INCOMPLETE-OR-INVALID",
            "valid": False,
            "errors": ["summary must be a dict"],
            "viable_escape_routes": [],
        }

    errs: list[str] = []

    # 1. Non-negotiable global scope & provenance guards
    upstream_pins_ok = _req_bool(summary, "upstream_pins_verified", errs)
    w1_done = _req_bool(summary, "w1_complete", errs)
    w2_done = _req_bool(summary, "w2_complete", errs)
    w3_done = _req_bool(summary, "w3_complete", errs)
    w4_done = _req_bool(summary, "w4_complete", errs)
    w5a_ok = _req_bool(summary, "w5a_zero_import_crosscheck_pass", errs)
    w5b_ok = _req_bool(summary, "w5b_lean_pure_init_pass", errs)
    lean_thms = _req_int(summary, "w5b_lean_theorem_count", errs, min_val=0)
    lean_muts = _req_int(summary, "w5b_lean_mutants_killed", errs, min_val=0)
    lean_cc = _req_bool(summary, "w5b_lean_uses_classical_choice", errs)
    link3_claimed = _req_bool(summary, "link3_full_pass_claimed", errs)
    link4_claimed = _req_bool(summary, "link4_day0_pass_claimed", errs)
    proxy_used = _req_bool(summary, "fabricated_proxy_spectrum_used", errs)

    if link3_claimed is True:
        errs.append("non-negotiable guard violated: link3_full_pass_claimed must be False")
    if link4_claimed is True:
        errs.append("non-negotiable guard violated: link4_day0_pass_claimed must be False")
    if proxy_used is True:
        errs.append("non-negotiable guard violated: fabricated_proxy_spectrum_used must be False")
    if lean_cc is True:
        errs.append("non-negotiable guard violated: Lean proof must not use Classical.choice")
    if lean_thms is not None and lean_thms < 20:
        errs.append(f"Lean theorem count {lean_thms} < 20")
    if lean_muts is not None and lean_muts < 8:
        errs.append(f"Lean mutants killed {lean_muts} < 8")

    # 2. W1: Whitney brane route
    w1_cls = _req_str(summary, "w1_classification", errs, allowed=VALID_W1_CLASSES)
    w1_proper = _req_bool(summary, "w1_whitney_proper_nonfactorized", errs)
    w1_split_viable = _req_bool(summary, "w1_split_brane_escape_viable", errs)
    w1_fw_ok = _req_bool(summary, "w1_fw_and_chirality_ok", errs)
    w1_tadpole_ok = _req_bool(summary, "w1_tadpole_ok_for_w2", errs)
    w1_viable = _req_bool(summary, "w1_whitney_escape_viable", errs)

    if w1_cls == "PROPER_NONFACTORIZED_WHITNEY" and w1_proper is False:
        errs.append("contradiction: w1_classification=PROPER_NONFACTORIZED_WHITNEY but w1_whitney_proper_nonfactorized=False")
    if w1_cls in ("FACTORIZED_INTO_BRANE_PAIRS", "FIXED_COMPONENT_COLLAPSE") and w1_proper is True:
        errs.append(f"contradiction: w1_classification={w1_cls} but w1_whitney_proper_nonfactorized=True")
    if w1_viable is True:
        if not (w1_proper is True or w1_split_viable is True):
            errs.append("contradiction: w1_whitney_escape_viable=True without proper Whitney or split-brane escape")
        if w1_fw_ok is not True or w1_tadpole_ok is not True:
            errs.append("contradiction: w1_whitney_escape_viable=True requires w1_fw_and_chirality_ok and w1_tadpole_ok_for_w2")

    # 3. W2: Non-ambient K3 flux route
    w2_blowup_nogo = _req_bool(summary, "w2_blowup_pure_exceptional_nogo_proved", errs)
    w2_amb_nogo = _req_bool(summary, "w2_ambient_chirality_clean_nogo_proved", errs)
    w2_glue_exists = _req_bool(summary, "w2_nonambient_nikulin_coset_exists", errs)
    w2_min_cost = _req_frac(summary, "w2_min_tadpole_cost_quotient", errs)
    w2_avail_margin = _req_frac(summary, "w2_available_w2_margin_quotient", errs)
    w2_viable = _req_bool(summary, "w2_nonambient_escape_viable", errs)

    if w2_min_cost is not None and w2_min_cost <= 0:
        errs.append(f"w2_min_tadpole_cost_quotient must be > 0, got {w2_min_cost}")
    if w2_viable is True:
        if w2_glue_exists is not True:
            errs.append("contradiction: w2_nonambient_escape_viable=True requires w2_nonambient_nikulin_coset_exists=True")
        if w2_min_cost is not None and w2_avail_margin is not None and w2_min_cost > w2_avail_margin:
            errs.append(
                f"contradiction: w2_nonambient_escape_viable=True with cost {w2_min_cost} > margin {w2_avail_margin}"
            )
    if w2_blowup_nogo is False or w2_amb_nogo is False:
        errs.append("W2 must certify both blow-up and ambient no-go theorems")

    # 4. W3: Delta=0 odd-flux O(1) instanton route
    w3_odd_cycles_count = _req_int(summary, "w3_obstructed_e3_with_odd_h11_count", errs, min_val=0)
    w3_viable = _req_bool(summary, "w3_odd_flux_escape_viable", errs)
    if w3_odd_cycles_count is not None and w3_odd_cycles_count > 4:
        errs.append(f"w3_obstructed_e3_with_odd_h11_count={w3_odd_cycles_count} > 4")
    if w3_viable is True and w3_odd_cycles_count != 4:
        errs.append("contradiction: w3_odd_flux_escape_viable=True requires all 4/4 obstructed E3s to admit odd-flux completion")

    # 5. W4: Full-rank 73/73 Kahler/BBHL/Hessian check
    w4_cls = _req_str(summary, "w4_full_rank_73_classification", errs, allowed=VALID_W4_CLASSES)
    w4_obstructed = _req_bool(summary, "w4_full_rank_73_obstructed", errs)
    if w4_cls == "OBSTRUCTED_KAHLER_OR_BBHL_OR_HESSIAN" and w4_obstructed is False:
        errs.append("contradiction: w4 classification OBSTRUCTED but w4_full_rank_73_obstructed=False")
    if w4_cls != "OBSTRUCTED_KAHLER_OR_BBHL_OR_HESSIAN" and w4_obstructed is True:
        errs.append(f"contradiction: w4 classification {w4_cls} but w4_full_rank_73_obstructed=True")

    if (
        errs
        or upstream_pins_ok is not True
        or w1_done is not True
        or w2_done is not True
        or w3_done is not True
        or w4_done is not True
        or w5a_ok is not True
        or w5b_ok is not True
    ):
        if upstream_pins_ok is False:
            errs.append("upstream_pins_verified is False")
        if w1_done is False or w2_done is False or w3_done is False or w4_done is False:
            errs.append("one or more of W1..W4 is incomplete")
        if w5a_ok is False:
            errs.append("w5a_zero_import_crosscheck_pass is False")
        if w5b_ok is False:
            errs.append("w5b_lean_pure_init_pass is False")
        return {
            "verdict": "B9-INCOMPLETE-OR-INVALID",
            "valid": False,
            "errors": errs,
            "viable_escape_routes": [],
        }

    viable: list[str] = []
    if w1_viable:
        viable.append("W1_WHITNEY_OR_SPLIT_BRANE")
    if w2_viable:
        viable.append("W2_NONAMBIENT_K3_FLUX")
    if w3_viable:
        viable.append("W3_DELTA0_ODD_FLUX_E3")

    if w4_obstructed or not viable:
        verdict = "B9-ALL-ESCAPES-OBSTRUCTED"
    elif w1_viable or w2_viable:
        verdict = "B9-CONDITIONAL-NONAMBIENT-OR-WHITNEY-ESCAPE"
    else:
        verdict = "B9-ODD-FLUX-ONLY-SUPPRESSED"

    return {
        "verdict": verdict,
        "valid": True,
        "errors": [],
        "viable_escape_routes": viable,
        "w4_full_rank_73_classification": w4_cls,
    }
