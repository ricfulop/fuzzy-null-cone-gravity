"""Fail-closed verdict classifier for Wave 25 Lane B10 (KS_114_4_05 R20 smooth-K3 L=60 audit)."""

from __future__ import annotations

from fractions import Fraction
from typing import Any

VALID_VERDICTS = (
    "B10-FULL-CONTROLLED-INTERIOR-ADS-FOUND",
    "B10-ALL-EVEN-WEAK-PFV-FOUND-KAHLER-PFAFFIAN-WALL",
    "B10-EVEN-M-ONLY-WEAK-PFV-FOUND",
    "B10-NO-WEAK-PFV-OR-GEOMETRY-OBSTRUCTED",
    "B10-INCOMPLETE-OR-INVALID",
)

VALID_K3_CLASSES = (
    "CONTROLLED_O1_PFAFFIAN_ADS_FOUND",
    "EXTREME_PFAFFIAN_HIERARCHY_OR_UNCONTROLLED_REGIME",
    "OBSTRUCTED_KAHLER_OR_BBHL_OR_HESSIAN",
)

VALID_K2_WHITNEY_CLASSES = (
    "PROPER_NONFACTORIZED_WHITNEY",
    "FACTORIZED_INTO_BRANE_PAIRS",
    "FIXED_COMPONENT_COLLAPSE",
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


def evaluate_b10_verdict(summary: dict[str, Any]) -> dict[str, Any]:
    """Classify B10 task outputs strictly fail-closed."""
    if not isinstance(summary, dict):
        return {
            "verdict": "B10-INCOMPLETE-OR-INVALID",
            "valid": False,
            "errors": ["summary must be a dict"],
        }

    errs: list[str] = []

    # 1. Global provenance & completeness guards
    pins_ok = _req_bool(summary, "upstream_pins_verified", errs)
    k1_done = _req_bool(summary, "k1_complete", errs)
    k2_done = _req_bool(summary, "k2_complete", errs)
    k3_done = _req_bool(summary, "k3_complete", errs)
    k4a_ok = _req_bool(summary, "k4a_zero_import_crosscheck_pass", errs)
    k4b_ok = _req_bool(summary, "k4b_lean_pure_init_pass", errs)
    lean_thms = _req_int(summary, "k4b_lean_theorem_count", errs, min_val=0)
    lean_muts = _req_int(summary, "k4b_lean_mutants_killed", errs, min_val=0)
    lean_cc = _req_bool(summary, "k4b_lean_uses_classical_choice", errs)
    link3_claimed = _req_bool(summary, "link3_full_pass_claimed", errs)
    link4_claimed = _req_bool(summary, "link4_day0_pass_claimed", errs)
    proxy_used = _req_bool(summary, "fabricated_proxy_spectrum_used", errs)

    if link4_claimed is True:
        errs.append("non-negotiable guard violated: link4_day0_pass_claimed must be False")
    if proxy_used is True:
        errs.append("non-negotiable guard violated: fabricated_proxy_spectrum_used must be False")
    if lean_cc is True:
        errs.append("non-negotiable guard violated: Lean proof must not use Classical.choice")
    if lean_thms is not None and lean_thms < 24:
        errs.append(f"Lean theorem count {lean_thms} < 24")
    if lean_muts is not None and lean_muts < 10:
        errs.append(f"Lean mutants killed {lean_muts} < 10")

    # 2. K1: HKTY/GV & weak-coupling PFV racetracks
    k1_torsion_free = _req_bool(summary, "k1_mirror_torsion_free", errs)
    k1_gv_exact = _req_bool(summary, "k1_gv_all_exact_integers", errs)
    k1_even_m_pass_count = _req_int(summary, "k1_weak_even_m_lp_complete_count", errs, min_val=0)
    k1_all_even_pass_count = _req_int(summary, "k1_weak_all_even_both_lp_complete_count", errs, min_val=0)
    k1_all_even_cov_dw_pass = _req_bool(summary, "k1_all_even_both_covariant_dw_pass", errs)

    if (
        k1_even_m_pass_count is not None
        and k1_all_even_pass_count is not None
        and k1_all_even_pass_count > k1_even_m_pass_count
    ):
        errs.append(
            f"contradiction: k1_weak_all_even_both_lp_complete_count ({k1_all_even_pass_count}) > "
            f"k1_weak_even_m_lp_complete_count ({k1_even_m_pass_count})"
        )
    if k1_all_even_cov_dw_pass is True and (k1_all_even_pass_count is None or k1_all_even_pass_count == 0):
        errs.append("contradiction: k1_all_even_both_covariant_dw_pass=True with 0 all_even_both passes")

    # 3. K2: Primal 584-cone fan, 113/113 zero-flux rank, smooth-K3 D_152 lattice
    k2_uncond_113 = _req_bool(summary, "k2_unconditional_113_zero_flux_verified", errs)
    k2_whitney_cls = _req_str(summary, "k2_d152_whitney_classification", errs, allowed=VALID_K2_WHITNEY_CLASSES)
    k2_curves = _req_int(summary, "k2_d152_e3_curves_count", errs, min_val=0)
    k2_rk = _req_int(summary, "k2_d152_ambient_rank", errs, min_val=0)
    k2_abs_det = _req_int(summary, "k2_d152_ambient_abs_det", errs, min_val=1)
    k2_prim = _req_bool(summary, "k2_d152_strictly_primitive", errs)

    if k2_rk is not None and k2_curves is not None and k2_rk > k2_curves:
        errs.append(f"contradiction: k2_d152_ambient_rank ({k2_rk}) > k2_d152_e3_curves_count ({k2_curves})")

    # 4. K3: 113-modulus Kahler cone, R*, Farkas walls, BBHL & 226x226 SUGRA Hessian
    k3_r_star_full = _req_frac(summary, "k3_full_113_R_star", errs)
    k3_r_star_disj = _req_frac(summary, "k3_k3_disjoint_94_R_star", errs)
    k3_cls = _req_str(summary, "k3_kahler_sugra_classification", errs, allowed=VALID_K3_CLASSES)
    k3_live_226_no_tach = _req_bool(summary, "k3_live_226x226_tachyon_free_exists", errs)
    k3_fd_pass = _req_bool(summary, "k3_mpmath_50dps_fd_pass", errs)
    k3_o1_pfaff_ok = _req_bool(summary, "k3_O1_pfaffian_stretched_cone_feasible", errs)

    if k3_r_star_full is not None and k3_r_star_full < 1:
        errs.append(f"invalid k3_full_113_R_star={k3_r_star_full} < 1")
    if k3_r_star_disj is not None and k3_r_star_disj < 1:
        errs.append(f"invalid k3_k3_disjoint_94_R_star={k3_r_star_disj} < 1")
    if k3_cls == "CONTROLLED_O1_PFAFFIAN_ADS_FOUND" and k3_o1_pfaff_ok is not True:
        errs.append("contradiction: CONTROLLED_O1_PFAFFIAN_ADS_FOUND requires k3_O1_pfaffian_stretched_cone_feasible=True")
    if k3_cls != "CONTROLLED_O1_PFAFFIAN_ADS_FOUND" and k3_o1_pfaff_ok is True:
        errs.append(f"contradiction: k3_O1_pfaffian_stretched_cone_feasible=True incompatible with {k3_cls}")
    if k3_cls != "CONTROLLED_O1_PFAFFIAN_ADS_FOUND" and link3_claimed is True:
        errs.append("non-negotiable guard violated: link3_full_pass_claimed=True requires CONTROLLED_O1_PFAFFIAN_ADS_FOUND")

    if (
        errs
        or pins_ok is not True
        or k1_done is not True
        or k2_done is not True
        or k3_done is not True
        or k4a_ok is not True
        or k4b_ok is not True
        or k1_gv_exact is not True
        or k3_fd_pass is not True
    ):
        if pins_ok is False:
            errs.append("upstream_pins_verified is False")
        if k1_done is False or k2_done is False or k3_done is False:
            errs.append("one or more of K1..K3 is incomplete")
        if k4a_ok is False:
            errs.append("k4a_zero_import_crosscheck_pass is False")
        if k4b_ok is False:
            errs.append("k4b_lean_pure_init_pass is False")
        if k1_gv_exact is False:
            errs.append("k1_gv_all_exact_integers is False")
        if k3_fd_pass is False:
            errs.append("k3_mpmath_50dps_fd_pass is False")
        return {
            "verdict": "B10-INCOMPLETE-OR-INVALID",
            "valid": False,
            "errors": errs,
        }

    # Fail-closed classification ladder
    if not k1_torsion_free or not k2_uncond_113 or k1_even_m_pass_count == 0 or k3_cls == "OBSTRUCTED_KAHLER_OR_BBHL_OR_HESSIAN":
        verdict = "B10-NO-WEAK-PFV-OR-GEOMETRY-OBSTRUCTED"
    elif k1_all_even_pass_count > 0 and k1_all_even_cov_dw_pass and k3_cls == "CONTROLLED_O1_PFAFFIAN_ADS_FOUND" and k3_live_226_no_tach:
        verdict = "B10-FULL-CONTROLLED-INTERIOR-ADS-FOUND"
    elif k1_all_even_pass_count > 0 and k1_all_even_cov_dw_pass:
        verdict = "B10-ALL-EVEN-WEAK-PFV-FOUND-KAHLER-PFAFFIAN-WALL"
    else:
        verdict = "B10-EVEN-M-ONLY-WEAK-PFV-FOUND"

    return {
        "verdict": verdict,
        "valid": True,
        "errors": [],
        "k2_d152_whitney_classification": k2_whitney_cls,
        "k2_d152_strictly_primitive": k2_prim,
        "k2_d152_ambient_abs_det": k2_abs_det,
        "k3_kahler_sugra_classification": k3_cls,
    }
