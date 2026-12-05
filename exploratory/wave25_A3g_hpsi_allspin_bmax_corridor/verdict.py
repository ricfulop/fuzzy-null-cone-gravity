"""Frozen Task-0 fail-closed verdict engine for Wave 25 Lane A3g
(h psi -> h psi Uniform All-Spin Continuum Positivity + Source-Bound 4D Flat-Space b_max Corridor).

Design invariants frozen BEFORE solver code:
  1. Strict native types ONLY (type(v) is bool / int, finite non-bool numbers, exact Fraction strings).
  2. Lossless Arb dyadic serialization ({man: str, exp: int} -> m * 2^e) + dual outward display-float
     check verifying BOTH Fraction(f) and Fraction(repr(f)) lie outward of m * 2^e (@krypton #3665).
  3. Exact integer-cube b_max verification b_max^3 * delta_IR < A_eff <= (b_max + 1)^3 * delta_IR
     across all 3 A5 C3 shared scales (H0_over_me, 1e-10, 1e-6).
  4. Exact k=55 -> 56 seam binding against A3f D08 (3.077096332965e-6 pure / 4.238277828324e-6 ortho).
  5. Hard Erratum-60 invariant: link1_full_pass_granted is ALWAYS False.
"""
from __future__ import annotations

from fractions import Fraction as Q
import math
from typing import Any

UNIT_IDS: tuple[str, ...] = (
    "G0_jacobi_legendre_mehler_identities",
    "G1_arb_allspin_uniform_certificate",
    "G2_flatspace_bmax_corridor",
    "G3_lean4_formalization",
    "G4_packaging_figures_and_a5_handoff",
)

VALID_UNIT_GRADES: tuple[str, ...] = (
    "VERIFIED_PASS",
    "CONDITIONAL",
    "OPEN",
    "FAIL",
)

VERDICT_CLASSES: tuple[str, ...] = (
    "A3G_CERTIFIED_ALLSPIN_BMAX",
    "A3G_CERTIFIED_ALLSPIN_ONLY",
    "A3G_CONDITIONAL",
    "A3G_INCOMPLETE",
    "A3G_FAIL",
)

REQUIRED_MIR_SCHEMES: tuple[str, ...] = ("H0_over_me", "1e-10", "1e-6")

EXPECTED_MIR_OVER_M: dict[str, Q] = {
    "H0_over_me": Q(2245193, 798435859375 * 10**33),
    "1e-10": Q(1, 10**10),
    "1e-6": Q(1, 10**6),
}

EXACT_K55_PURE_MIN_UB = Q("3.077096332965e-6")
EXACT_K55_ORTHO_MIN_UB = Q("4.238277828324e-6")

REQUIRED_CHANNELS: tuple[tuple[str, int], ...] = (
    ("pure_positive_alpha_7_10", 3),
    ("pure_positive_alpha_7_10", 5),
    ("ortho_c1_free_alpha_3_10", 3),
    ("ortho_c1_free_alpha_3_10", 5),
)


def require_strict_bool(val: object, name: str) -> bool:
    if type(val) is not bool:
        raise ValueError(f"{name} must be an exact bool, got {type(val).__name__}: {val!r}")
    return val


def require_strict_int(val: object, name: str) -> int:
    if type(val) is not int:
        raise ValueError(f"{name} must be an exact int, got {type(val).__name__}: {val!r}")
    return val


def require_finite_float(val: object, name: str) -> float:
    if type(val) is bool or not isinstance(val, (int, float)):
        raise ValueError(f"{name} must be a finite number, got {type(val).__name__}: {val!r}")
    fval = float(val)
    if not math.isfinite(fval):
        raise ValueError(f"{name} must be finite, got {val!r}")
    return fval


def parse_exact_fraction(val: object, name: str) -> Q:
    if type(val) is not str or not val.strip():
        raise ValueError(f"{name} must be a non-empty exact rational string, got {val!r}")
    try:
        return Q(val.strip())
    except Exception as exc:
        raise ValueError(f"{name} invalid rational string {val!r}: {exc}") from exc


def parse_and_verify_dyadic_bound(obj: object, direction: str, name: str) -> Q:
    """Parse lossless {man: str, exp: int, display_float: float} dyadic endpoint (m * 2^e)
    and enforce dual outward display check: BOTH Fraction(f) and Fraction(repr(f)) MUST lie
    outward of the exact dyadic endpoint (@krypton #3665 / @pumice #3625).
      direction == 'lower': Fraction(f) <= exact AND Fraction(repr(f)) <= exact
      direction == 'upper': Fraction(f) >= exact AND Fraction(repr(f)) >= exact
    """
    if direction not in ("lower", "upper"):
        raise ValueError(f"Invalid direction {direction!r}")
    if not isinstance(obj, dict):
        raise ValueError(f"{name} must be a dict, got {type(obj).__name__}")
    man_raw = obj.get("man")
    exp_raw = obj.get("exp")
    if type(man_raw) is not str or not man_raw.strip():
        raise ValueError(f"{name}.man must be an integer string, got {man_raw!r}")
    try:
        man = int(man_raw)
    except ValueError as exc:
        raise ValueError(f"{name}.man invalid integer string {man_raw!r}") from exc
    if str(man) != man_raw:
        raise ValueError(f"{name}.man must be canonical integer string, got {man_raw!r}")
    exp = require_strict_int(exp_raw, f"{name}.exp")
    if abs(exp) > 100_000:
        raise ValueError(f"{name}.exp out of sane range: {exp}")
    exact = Q(man, 1) * (Q(2, 1) ** exp) if exp >= 0 else Q(man, 1 << (-exp))

    disp = require_finite_float(obj.get("display_float"), f"{name}.display_float")
    f_bin = Q(disp)
    f_dec = Q(repr(disp))
    if direction == "lower":
        if not (f_bin <= exact and f_dec <= exact):
            raise ValueError(
                f"{name} display_float {disp!r} is inward of exact lower bound {exact} "
                f"(bin={f_bin}, dec={f_dec})"
            )
    else:
        if not (f_bin >= exact and f_dec >= exact):
            raise ValueError(
                f"{name} display_float {disp!r} is inward of exact upper bound {exact} "
                f"(bin={f_bin}, dec={f_dec})"
            )
    return exact


def exact_delta_ir(eps: Q) -> Q:
    """Exact rational IR-excision upper bound eps^2 / (1 - eps^2)^5 on p in [0, eps]."""
    if not (Q(0) < eps < Q(1, 2)):
        raise ValueError(f"eps must satisfy 0 < eps < 1/2, got {eps}")
    e2 = eps * eps
    one_minus_e2 = Q(1) - e2
    return e2 / (one_minus_e2 ** 5)


def grade_g0_identities(
    *,
    beta3_convex_exact: bool,
    beta5_convex_exact: bool,
    mehler_fubini_max_rel_err: float,
    mutations_killed: int,
) -> str:
    b3 = require_strict_bool(beta3_convex_exact, "g0.beta3_convex_exact")
    b5 = require_strict_bool(beta5_convex_exact, "g0.beta5_convex_exact")
    err = require_finite_float(mehler_fubini_max_rel_err, "g0.mehler_fubini_max_rel_err")
    muts = require_strict_int(mutations_killed, "g0.mutations_killed")
    if b3 and b5 and (0.0 <= err < 1e-30) and muts >= 3:
        return "VERIFIED_PASS"
    return "FAIL"


def grade_g1_allspin(
    *,
    channels: dict[str, dict[str, Any]],
    seam_k55_pure_lb: dict[str, Any],
    seam_k56_pure_lb: dict[str, Any],
    seam_k55_ortho_lb: dict[str, Any],
    seam_k56_ortho_lb: dict[str, Any],
    overtight_mutation_rejected: bool,
) -> str:
    if not isinstance(channels, dict):
        raise ValueError("g1.channels must be a dict")
    expected_keys = {f"{fn}__beta_{b}" for fn, b in REQUIRED_CHANNELS}
    if set(channels.keys()) != expected_keys:
        raise ValueError(f"g1.channels keys {sorted(channels.keys())} != required {sorted(expected_keys)}")

    for key in sorted(expected_keys):
        ch = channels[key]
        if not isinstance(ch, dict):
            raise ValueError(f"g1.channels[{key!r}] must be a dict")
        if require_strict_bool(ch.get("box_certified"), f"{key}.box_certified") is not True:
            return "FAIL"
        if require_strict_bool(ch.get("tail_certified"), f"{key}.tail_certified") is not True:
            return "FAIL"
        om_cut = parse_exact_fraction(ch.get("omega_cut"), f"{key}.omega_cut")
        if om_cut <= 0:
            return "FAIL"
        box_min_lb = parse_and_verify_dyadic_bound(ch.get("box_min_lb"), "lower", f"{key}.box_min_lb")
        c_tail_lb = parse_and_verify_dyadic_bound(ch.get("tail_coeff_lb"), "lower", f"{key}.tail_coeff_lb")
        m4_ub = parse_and_verify_dyadic_bound(ch.get("m4_remainder_ub"), "upper", f"{key}.m4_remainder_ub")
        if not (box_min_lb > 0 and c_tail_lb > 0 and m4_ub > 0):
            return "FAIL"
        boxes = require_strict_int(ch.get("box_count"), f"{key}.box_count")
        if boxes < 1:
            return "FAIL"

    p55 = parse_and_verify_dyadic_bound(seam_k55_pure_lb, "lower", "g1.seam_k55_pure_lb")
    p56 = parse_and_verify_dyadic_bound(seam_k56_pure_lb, "lower", "g1.seam_k56_pure_lb")
    o55 = parse_and_verify_dyadic_bound(seam_k55_ortho_lb, "lower", "g1.seam_k55_ortho_lb")
    o56 = parse_and_verify_dyadic_bound(seam_k56_ortho_lb, "lower", "g1.seam_k56_ortho_lb")
    if not (Q(0) < p55 <= EXACT_K55_PURE_MIN_UB and p56 > Q(0)):
        return "FAIL"
    if not (Q(0) < o55 <= EXACT_K55_ORTHO_MIN_UB and o56 > Q(0)):
        return "FAIL"
    if require_strict_bool(overtight_mutation_rejected, "g1.overtight_mutation_rejected") is not True:
        return "FAIL"
    return "VERIFIED_PASS"


def grade_g2_bmax_corridor(
    *,
    a_eff_pure_lb: dict[str, Any],
    a_eff_ortho_lb: dict[str, Any],
    schemes: dict[str, dict[str, Any]],
    j0_4_counterexample_verified: bool,
    coord_factor_exact_one_verified: bool,
) -> str:
    a_pure = parse_and_verify_dyadic_bound(a_eff_pure_lb, "lower", "g2.a_eff_pure_lb")
    a_ortho = parse_and_verify_dyadic_bound(a_eff_ortho_lb, "lower", "g2.a_eff_ortho_lb")
    if not (a_pure > 0 and a_ortho > 0):
        return "FAIL"
    if not isinstance(schemes, dict) or set(schemes.keys()) != set(REQUIRED_MIR_SCHEMES):
        raise ValueError(f"g2.schemes must have exact keys {REQUIRED_MIR_SCHEMES}")

    for sc in REQUIRED_MIR_SCHEMES:
        row = schemes[sc]
        if not isinstance(row, dict):
            raise ValueError(f"g2.schemes[{sc!r}] must be a dict")
        eps = parse_exact_fraction(row.get("m_IR_over_M"), f"g2.{sc}.m_IR_over_M")
        if eps != EXPECTED_MIR_OVER_M[sc]:
            raise ValueError(f"g2.{sc}.m_IR_over_M {eps} != frozen A5 C3 scale {EXPECTED_MIR_OVER_M[sc]}")
        d_ir_stored = parse_exact_fraction(row.get("delta_ir_exact"), f"g2.{sc}.delta_ir_exact")
        d_ir_expected = exact_delta_ir(eps)
        if d_ir_stored != d_ir_expected:
            raise ValueError(f"g2.{sc}.delta_ir_exact {d_ir_stored} != {d_ir_expected}")

        for tag, a_eff in (("pure", a_pure), ("ortho", a_ortho)):
            b_int = require_strict_int(row.get(f"b_tilde_max_{tag}"), f"g2.{sc}.b_tilde_max_{tag}")
            if b_int < 1:
                return "FAIL"
            # Exact integer-cube verification: b^3 * delta_IR < A_eff <= (b + 1)^3 * delta_IR
            if not (Q(b_int ** 3) * d_ir_expected < a_eff <= Q((b_int + 1) ** 3) * d_ir_expected):
                return "FAIL"
            # Verify strict separation from @pumice #3185 naive cutoff ring (b_max * m_IR < 1/20, 10x below 1/2)
            if not (Q(b_int) * eps < Q(1, 20)):
                return "FAIL"

    if require_strict_bool(j0_4_counterexample_verified, "g2.j0_4_counterexample_verified") is not True:
        return "FAIL"
    if require_strict_bool(coord_factor_exact_one_verified, "g2.coord_factor_exact_one_verified") is not True:
        return "FAIL"
    return "VERIFIED_PASS"


def grade_g3_lean(
    *,
    compiles_clean: bool,
    zero_warnings: bool,
    zero_sorry_and_forbidden: bool,
    theorem_count: int,
    axioms_subset_allowed: bool,
    zero_classical_choice: bool,
    mutations_killed: int,
) -> str:
    ok = (
        require_strict_bool(compiles_clean, "g3.compiles_clean")
        and require_strict_bool(zero_warnings, "g3.zero_warnings")
        and require_strict_bool(zero_sorry_and_forbidden, "g3.zero_sorry_and_forbidden")
        and require_strict_int(theorem_count, "g3.theorem_count") >= 22
        and require_strict_bool(axioms_subset_allowed, "g3.axioms_subset_allowed")
        and require_strict_bool(zero_classical_choice, "g3.zero_classical_choice")
        and require_strict_int(mutations_killed, "g3.mutations_killed") >= 7
    )
    return "VERIFIED_PASS" if ok else "FAIL"


def grade_g4_packaging(
    *,
    figures_arial_only: bool,
    handoff_exact_match: bool,
    every_leaf_tamper_passed: bool,
    readonly_reproduce_passed: bool,
    mirror_diff_clean: bool,
    security_hygiene_clean: bool,
) -> str:
    ok = (
        require_strict_bool(figures_arial_only, "g4.figures_arial_only")
        and require_strict_bool(handoff_exact_match, "g4.handoff_exact_match")
        and require_strict_bool(every_leaf_tamper_passed, "g4.every_leaf_tamper_passed")
        and require_strict_bool(readonly_reproduce_passed, "g4.readonly_reproduce_passed")
        and require_strict_bool(mirror_diff_clean, "g4.mirror_diff_clean")
        and require_strict_bool(security_hygiene_clean, "g4.security_hygiene_clean")
    )
    return "VERIFIED_PASS" if ok else "FAIL"


def reduce_verdict(unit_grades: dict[str, str]) -> dict[str, Any]:
    """Deterministic 5-class grade-driven reducer with hard link1_full_pass_granted=False (Erratum 51/60)."""
    if not isinstance(unit_grades, dict):
        raise TypeError("unit_grades must be a dict")
    if set(unit_grades.keys()) != set(UNIT_IDS):
        raise ValueError(f"unit_grades keys {sorted(unit_grades.keys())} != required {sorted(UNIT_IDS)}")
    for uid, g in unit_grades.items():
        if type(g) is not str or g not in VALID_UNIT_GRADES:
            raise ValueError(f"Invalid grade for {uid}: {g!r}")

    vals = list(unit_grades.values())
    if any(v == "FAIL" for v in vals):
        overall = "A3G_FAIL"
    elif any(v == "OPEN" for v in vals):
        overall = "A3G_INCOMPLETE"
    elif (
        unit_grades["G0_jacobi_legendre_mehler_identities"] == "VERIFIED_PASS"
        and unit_grades["G1_arb_allspin_uniform_certificate"] == "VERIFIED_PASS"
        and unit_grades["G2_flatspace_bmax_corridor"] == "CONDITIONAL"
        and unit_grades["G3_lean4_formalization"] == "VERIFIED_PASS"
        and unit_grades["G4_packaging_figures_and_a5_handoff"] == "VERIFIED_PASS"
    ):
        overall = "A3G_CERTIFIED_ALLSPIN_ONLY"
    elif any(v == "CONDITIONAL" for v in vals):
        overall = "A3G_CONDITIONAL"
    else:
        overall = "A3G_CERTIFIED_ALLSPIN_BMAX"

    return {
        "overall_verdict": overall,
        "unit_grades": {u: unit_grades[u] for u in UNIT_IDS},
        "erratum60_slot": "graviton_fermion_boxes",
        "link1_full_pass_granted": False,
    }
