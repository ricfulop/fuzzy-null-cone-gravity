"""Syntax and fail-closed semantic checks for the Wave 25 Day-0 filter."""

from __future__ import annotations

import hashlib
import importlib.util
import json
import math
import re
from decimal import Decimal
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
from typing import Any

from jsonschema import Draft202012Validator, FormatChecker


HERE = Path(__file__).resolve().parent
SCHEMA_PATH = HERE / "schema.json"
CORRIDOR_IDS = {
    "proton_decay",
    "primordial_r_and_axion_isocurvature",
    "thermal_axiverse_delta_neff",
    "axiverse_fa_and_superradiance",
    "bao_and_neutrino_mass",
    "short_range_gravity",
}
CANDIDATE_RESPONSE_MATCH_CLAIM = (
    "Candidate apparatus response was evaluated and matched for the complete "
    "single-attractive-Yukawa prediction."
)
CANDIDATE_AXIVERSE_SCREEN_CLAIM = (
    "Candidate-specific axiverse subcorridor screen was evaluated against the "
    "pinned owner implementation."
)
EXACT_RATIONAL_DIRECT_BHSR_METHOD = "exact_rational_direct_bhsr_v1"
EXACT_RATIONAL_DIRECT_BHSR_CLAIM = (
    "Candidate-specific direct BHSR exclusion was established by exact "
    "rational replay of the pinned owner rules."
)
EXACT_RATIONAL_DIRECT_BHSR_OPEN_CLAIM = (
    "Candidate-specific exact rational direct BHSR replay of the pinned "
    "owner rules returned OPEN."
)
CANDIDATE_YUKAWA_TEMPLATE_CLAIM = (
    "Candidate-specific single-attractive-Yukawa template and coordinates were verified."
)
CANDIDATE_MODEL_RESPONSE_CLAIM = (
    "Candidate-specific Yukawa template and complete apparatus response were evaluated and matched."
)
PARAMETER_DIGEST_ALGORITHM = "exact_decimal_tagged_json_v1"


def _is_exact_bhsr_evidence_record(record: Any) -> bool:
    typed = record.get("candidate_axiverse_screen") if isinstance(record, dict) else None
    return isinstance(typed, dict) and (
        typed.get("evaluation_method") == EXACT_RATIONAL_DIRECT_BHSR_METHOD
        or "exact_excluding_bhs" in typed
    )


def _is_candidate_axiverse_screen_record(record: Any) -> bool:
    return isinstance(record, dict) and (
        record.get("kind") == "candidate_axiverse_screen"
        or isinstance(record.get("candidate_axiverse_screen"), dict)
    )


def _exact_bhsr_evidence_ids_linked_by_check(
    check: dict[str, Any], source_by_id: dict[str, dict[str, Any]]
) -> list[str]:
    return [
        source_id
        for source_id in check.get("evidence_ids", [])
        if isinstance(source_id, str)
        and _is_exact_bhsr_evidence_record(source_by_id.get(source_id))
    ]


def _candidate_axiverse_screen_ids_linked_by_check(
    check: dict[str, Any], source_by_id: dict[str, dict[str, Any]]
) -> list[str]:
    return [
        source_id
        for source_id in check.get("evidence_ids", [])
        if isinstance(source_id, str)
        and _is_candidate_axiverse_screen_record(source_by_id.get(source_id))
    ]


def load_schema() -> dict[str, Any]:
    schema = strict_json_loads(SCHEMA_PATH.read_text(encoding="utf-8"))
    Draft202012Validator.check_schema(schema)
    return schema


def strict_json_loads(text: str) -> Any:
    """Parse RFC-8259 JSON while rejecting Python's NaN and duplicate-key extensions."""
    def reject_constant(value: str) -> None:
        raise ValueError(f"non-RFC-8259 numeric token: {value}")

    def reject_duplicate_keys(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        result: dict[str, Any] = {}
        for key, value in pairs:
            if key in result:
                raise ValueError(f"duplicate JSON object key: {key}")
            result[key] = value
        return result

    return json.loads(
        text,
        parse_float=Decimal,
        parse_constant=reject_constant,
        object_pairs_hook=reject_duplicate_keys,
    )


def _contains_nonfinite(value: Any) -> bool:
    if isinstance(value, float):
        return not math.isfinite(value)
    if isinstance(value, Decimal):
        return not value.is_finite()
    if isinstance(value, dict):
        return any(_contains_nonfinite(item) for item in value.values())
    if isinstance(value, list):
        return any(_contains_nonfinite(item) for item in value)
    return False


def _comparison_outcome(comparison: dict[str, Any]) -> str:
    """Return satisfied, violated, or unresolved for a scalar or bounded interval."""
    lhs = comparison["lhs"]
    operator = comparison["operator"]
    rhs = comparison["rhs"]
    if lhs is None:
        return "unresolved"
    if operator not in {"<", "<=", "=", ">", ">=", "in", "not_in"}:
        raise ValueError(f"unsupported comparison operator: {operator}")

    def exact(value: Any) -> Decimal:
        if isinstance(value, bool) or not isinstance(value, (int, float, Decimal)):
            raise ValueError("comparison operands must be finite real numbers")
        result = value if isinstance(value, Decimal) else Decimal(str(value))
        if not result.is_finite():
            raise ValueError("comparison operands must be finite real numbers")
        return result

    if operator in {"in", "not_in"}:
        if not isinstance(rhs, list) or len(rhs) != 2:
            raise ValueError("comparison range must contain exactly two endpoints")
        rhs_lo, rhs_hi = exact(rhs[0]), exact(rhs[1])
        if rhs_lo > rhs_hi:
            raise ValueError("comparison range lower bound exceeds upper bound")
    else:
        rhs_value = exact(rhs)

    if isinstance(lhs, dict):
        if set(lhs) != {"lower", "upper"}:
            raise ValueError("candidate interval must contain lower and upper endpoints")
        lower = None if lhs["lower"] is None else exact(lhs["lower"])
        upper = None if lhs["upper"] is None else exact(lhs["upper"])
        if lower is None and upper is None:
            raise ValueError("candidate interval must have at least one finite endpoint")
        if lower is not None and upper is not None and lower > upper:
            raise ValueError("candidate interval lower bound exceeds upper bound")
    else:
        lower = upper = exact(lhs)

    if lower is not None and upper is not None and lower == upper:
        value = lower
        if operator == "<":
            if value == rhs_value:
                return "unresolved"
            return "satisfied" if value < rhs_value else "violated"
        if operator == "<=":
            return "satisfied" if value <= rhs_value else "violated"
        if operator == ">":
            if value == rhs_value:
                return "unresolved"
            return "satisfied" if value > rhs_value else "violated"
        if operator == ">=":
            return "satisfied" if value >= rhs_value else "violated"
        if operator == "=":
            return "satisfied" if value == rhs_value else "violated"
        if operator == "in":
            return "satisfied" if rhs_lo <= value <= rhs_hi else "violated"
        return "satisfied" if not rhs_lo <= value <= rhs_hi else "violated"

    if operator == "<":
        if upper is not None and upper < rhs_value:
            return "satisfied"
        if lower is not None and lower > rhs_value:
            return "violated"
    elif operator == "<=":
        if upper is not None and upper <= rhs_value:
            return "satisfied"
        if lower is not None and lower > rhs_value:
            return "violated"
    elif operator == ">":
        if lower is not None and lower > rhs_value:
            return "satisfied"
        if upper is not None and upper < rhs_value:
            return "violated"
    elif operator == ">=":
        if lower is not None and lower >= rhs_value:
            return "satisfied"
        if upper is not None and upper < rhs_value:
            return "violated"
    elif operator == "=":
        if lower is not None and upper is not None and lower == upper == rhs_value:
            return "satisfied"
        if (upper is not None and upper < rhs_value) or (lower is not None and lower > rhs_value):
            return "violated"
    elif operator == "in":
        if lower is not None and upper is not None and lower >= rhs_lo and upper <= rhs_hi:
            return "satisfied"
        if (upper is not None and upper < rhs_lo) or (lower is not None and lower > rhs_hi):
            return "violated"
    elif operator == "not_in":
        if (upper is not None and upper < rhs_lo) or (lower is not None and lower > rhs_hi):
            return "satisfied"
        if lower is not None and upper is not None and lower >= rhs_lo and upper <= rhs_hi:
            return "violated"
    return "unresolved"


def _same_numeric_value(left: Any, right: Any) -> bool:
    if isinstance(left, bool) or isinstance(right, bool):
        return left is right
    if isinstance(left, dict) and isinstance(right, dict):
        return set(left) == set(right) and all(_same_numeric_value(left[key], right[key]) for key in left)
    if left is None or right is None:
        return left is right
    if (
        isinstance(left, (int, float, Decimal))
        and not isinstance(left, bool)
        and isinstance(right, (int, float, Decimal))
        and not isinstance(right, bool)
    ):
        try:
            return Decimal(str(left)) == Decimal(str(right))
        except Exception:
            return False
    return False


def _is_finite_number(value: Any) -> bool:
    if isinstance(value, bool):
        return False
    if isinstance(value, Decimal):
        return value.is_finite()
    if isinstance(value, int):
        return True
    return isinstance(value, float) and math.isfinite(value)


def _numeric_interval(value: Any) -> tuple[Decimal | None, Decimal | None] | None:
    """Return a validated closed scalar/interval, or None for missing/malformed data."""
    if isinstance(value, bool):
        return None
    if _is_finite_number(value):
        exact = value if isinstance(value, Decimal) else Decimal(str(value))
        return exact, exact
    if (
        isinstance(value, dict)
        and set(value) == {"lower", "upper"}
        and all(endpoint is None or _is_finite_number(endpoint) for endpoint in value.values())
    ):
        lower, upper = value["lower"], value["upper"]
        lower = None if lower is None else (lower if isinstance(lower, Decimal) else Decimal(str(lower)))
        upper = None if upper is None else (upper if isinstance(upper, Decimal) else Decimal(str(upper)))
        if lower is None and upper is None:
            return None
        if lower is not None and upper is not None and lower > upper:
            return None
        return lower, upper
    return None


def _canonical_parameter_value(value: Any) -> Any:
    """Encode JSON parameters with exact decimal numbers and type tags."""
    if value is None:
        return ["null"]
    if isinstance(value, bool):
        return ["boolean", value]
    if isinstance(value, str):
        return ["string", value]
    if isinstance(value, (int, float, Decimal)):
        number = Decimal(str(value))
        if not number.is_finite():
            raise ValueError("parameter digest cannot contain non-finite numbers")
        sign, digits, exponent = number.as_tuple()
        digits = list(digits)
        if not any(digits):
            return ["number", 0, "0", 0]
        while digits[-1] == 0:
            digits.pop()
            exponent += 1
        return ["number", sign, "".join(str(digit) for digit in digits), exponent]
    if isinstance(value, list):
        return ["array", [_canonical_parameter_value(item) for item in value]]
    if isinstance(value, dict) and all(isinstance(key, str) for key in value):
        return [
            "object",
            [[key, _canonical_parameter_value(value[key])] for key in sorted(value)],
        ]
    raise ValueError(f"unsupported value in candidate parameters: {type(value).__name__}")


def _parameter_digest(parameters: dict[str, Any]) -> str:
    """Hash the versioned tagged JSON representation of a candidate parameter object."""
    canonical = [PARAMETER_DIGEST_ALGORITHM, _canonical_parameter_value(parameters)]
    payload = json.dumps(canonical, ensure_ascii=True, separators=(",", ":"))
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def _positive_finite_interval(value: Any) -> bool:
    interval = _numeric_interval(value)
    return (
        interval is not None
        and interval[0] is not None
        and interval[1] is not None
        and interval[0] > 0
    )


def _nonnegative_finite_interval(value: Any) -> bool:
    interval = _numeric_interval(value)
    return (
        interval is not None
        and interval[0] is not None
        and interval[1] is not None
        and interval[0] >= 0
    )


def _load_short_range_reference() -> dict[str, Any]:
    return strict_json_loads((HERE / "short_range_reference.json").read_text(encoding="utf-8"))


def _load_axiverse_reference() -> dict[str, Any]:
    return strict_json_loads((HERE / "axiverse_reference.json").read_text(encoding="utf-8"))


@lru_cache(maxsize=1)
def _load_pinned_axiverse_owner() -> tuple[Any, dict[str, Any]]:
    """Load the exact, vendored owner implementation after verifying both pins."""
    reference = _load_axiverse_reference()
    code_path = HERE / reference["vendored_evaluator_path"]
    gate_path = HERE / reference["vendored_gate_path"]
    expected = {
        code_path: reference["verdict_py_sha256"],
        gate_path: reference["design_gate_sha256"],
    }
    for path, digest in expected.items():
        actual = hashlib.sha256(path.read_bytes()).hexdigest()
        if actual != digest:
            raise ValueError(f"pinned axiverse owner file hash mismatch: {path.name}")
    spec = importlib.util.spec_from_file_location("_e_schema_pinned_axiverse_owner", code_path)
    if spec is None or spec.loader is None:
        raise ValueError("pinned axiverse owner evaluator could not be loaded")
    owner = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(owner)
    gate = strict_json_loads(gate_path.read_text(encoding="utf-8"))
    return owner, gate


def _owner_number_tree(value: Any) -> Any:
    """Convert exact parsed JSON numbers to the owner's float API conservatively."""
    if isinstance(value, bool) or value is None or isinstance(value, str):
        return value
    if isinstance(value, Decimal):
        result = float(value)
        if not math.isfinite(result):
            raise ValueError("owner input is outside finite binary64 range")
        return result
    if isinstance(value, int):
        return value
    if isinstance(value, float):
        if not math.isfinite(value):
            raise ValueError("owner input must be finite")
        return value
    if isinstance(value, list):
        return [_owner_number_tree(item) for item in value]
    if isinstance(value, dict):
        if set(value) == {"lower", "upper"}:
            lower, upper = value["lower"], value["upper"]
            if (
                not isinstance(lower, (int, float, Decimal))
                or isinstance(lower, bool)
                or not isinstance(upper, (int, float, Decimal))
                or isinstance(upper, bool)
            ):
                raise ValueError("owner intervals require two finite numeric endpoints")
            lower_exact = lower if isinstance(lower, Decimal) else Decimal(str(lower))
            upper_exact = upper if isinstance(upper, Decimal) else Decimal(str(upper))
            if not lower_exact.is_finite() or not upper_exact.is_finite() or lower_exact > upper_exact:
                raise ValueError("owner interval is non-finite or inverted")
            return [
                _owner_float_endpoint(lower_exact, lower=True),
                _owner_float_endpoint(upper_exact, lower=False),
            ]
        return {key: _owner_number_tree(item) for key, item in value.items()}
    return value


def _owner_float_endpoint(value: Decimal, *, lower: bool) -> float:
    """Round a Decimal endpoint outward before passing it to the float owner API."""
    rounded = float(value)
    if not math.isfinite(rounded):
        raise ValueError("owner input is outside finite binary64 range")
    represented = Decimal.from_float(rounded)
    if lower and represented > value:
        rounded = math.nextafter(rounded, -math.inf)
    elif not lower and represented < value:
        rounded = math.nextafter(rounded, math.inf)
    if not math.isfinite(rounded):
        raise ValueError("outward owner endpoint is outside finite binary64 range")
    return rounded


def _owner_interval_object(value: Any) -> Any:
    """Preserve scalar/interval inputs as exact endpoint dictionaries for outward packing."""
    if isinstance(value, bool):
        return value
    if isinstance(value, dict) and set(value) == {"lower", "upper"}:
        interval = _numeric_interval(value)
    elif isinstance(value, list) and len(value) == 2:
        endpoints = value
        if any(isinstance(endpoint, bool) or not isinstance(endpoint, (int, float, Decimal)) for endpoint in endpoints):
            return value
        interval = tuple(endpoint if isinstance(endpoint, Decimal) else Decimal(str(endpoint)) for endpoint in endpoints)
        if not all(endpoint.is_finite() for endpoint in interval) or interval[0] > interval[1]:
            return value
    elif isinstance(value, (int, float, Decimal)):
        exact = value if isinstance(value, Decimal) else Decimal(str(value))
        interval = (exact, exact) if exact.is_finite() else None
    else:
        interval = None
    if interval is None or interval[0] is None or interval[1] is None:
        return value
    return {"lower": interval[0], "upper": interval[1]}


def _exact_fraction(value: Any) -> Fraction:
    """Convert a finite JSON numeric value to its exact rational value."""
    if isinstance(value, bool) or not isinstance(value, (int, float, Decimal)):
        raise ValueError("exact QCD comparisons require finite numeric inputs")
    exact = value if isinstance(value, Decimal) else Decimal(str(value))
    if not exact.is_finite():
        raise ValueError("exact QCD comparisons require finite numeric inputs")
    return Fraction(exact)


def _qcd_exact_replay_status(data: dict[str, Any], scope_verified: Any, gate: dict[str, Any]) -> str:
    """Apply the pinned QCD threshold rules without binary64-derived mass edges."""
    if scope_verified is not True:
        return "OPEN"
    f_a = _numeric_interval(data.get("f_a_GeV"))
    if f_a is None or f_a[0] is None or f_a[1] is None or f_a[0] <= 0:
        return "OPEN"
    qcd = gate["primary_sources"]["qcd_axion_corridor"]
    try:
        f_lo, f_hi = (_exact_fraction(endpoint) for endpoint in f_a)
        mass_base = _exact_fraction(qcd["m_a_at_1e12_GeV_uEV"])
        mass_sigma = _exact_fraction(qcd["m_a_sigma_total_uEV"])
        mass_lo_numerator = (mass_base - mass_sigma) * 10**12
        mass_hi_numerator = (mass_base + mass_sigma) * 10**12
        model_class = data.get("qcd_model_class")
        if model_class == "KSVZ":
            limit_uEV = _exact_fraction(qcd["ksvz_m_a_upper_95_meV"]) * 1000
            if mass_lo_numerator > limit_uEV * f_hi:
                return "EXCLUDED"
            if mass_hi_numerator < limit_uEV * f_lo:
                return "SURVIVES_DAY0"
            return "OPEN"
        if model_class == "DFSZ":
            if data.get("admx_dfsz_applicable") is not True:
                return "OPEN"
            fraction = _numeric_interval(data.get("local_dm_fraction"))
            if fraction is None or fraction[0] is None or fraction[1] is None:
                return "OPEN"
            if fraction[0] != 1 or fraction[1] != 1:
                return "OPEN"
            band_lo, band_hi = (
                _exact_fraction(endpoint)
                for endpoint in qcd["admx_dfsz_current_band_uEV"]
            )
            if mass_lo_numerator >= band_lo * f_hi and mass_hi_numerator <= band_hi * f_lo:
                return "EXCLUDED"
            return "OPEN"
    except (ArithmeticError, KeyError, TypeError, ValueError):
        return "OPEN"
    return "OPEN"


def _efold_corner_exceeds_requirement(
    alpha: Fraction, spin: Fraction, amplitude: Fraction, requirement: Fraction
) -> bool:
    """Check a strict Kerr e-fold bound using rational arithmetic only.

    The corner condition is ``A * (a - 2 alpha (1 + sqrt(1-a^2))) > R``.
    Writing ``B = A * (a - 2 alpha) - R`` and ``K = 2 A alpha`` makes this
    equivalent to ``B > 0`` and ``B^2 > K^2 (1-a^2)``. The positivity check
    preserves the direction when squaring, and the strict comparisons retain
    exact contact as non-exclusion.
    """
    if not (0 < alpha and 0 < spin < 1 and 0 < amplitude and requirement >= 0):
        return False
    b = amplitude * (spin - 2 * alpha) - requirement
    k = 2 * amplitude * alpha
    return b > 0 and b * b > k * k * (1 - spin * spin)


def _direct_bhsr_exclusion_certified(
    data: dict[str, Any], excluding_bhs: Any, gate: dict[str, Any]
) -> bool:
    """Recheck every strict m=1 exclusion condition with exact or outward bounds.

    This certificate covers the direct (m_a, f_pert) route. Geometry-derived
    boxes stay open for exclusions until their transcendental mass map has an
    equivalent certified enclosure.
    """
    if data.get("route") != "direct" or not isinstance(excluding_bhs, list) or not excluding_bhs:
        return False
    mass_iv = _numeric_interval(data.get("m_a_eV"))
    f_iv = _numeric_interval(data.get("f_pert_GeV"))
    if (
        mass_iv is None
        or f_iv is None
        or any(endpoint is None for endpoint in (*mass_iv, *f_iv))
    ):
        return False

    try:
        m_lo, m_hi = (_exact_fraction(endpoint) for endpoint in mass_iv)
        f_lo = _exact_fraction(f_iv[0])
        if m_lo <= 0 or m_hi < m_lo or f_lo <= 0:
            return False

        constants = gate["physical_constants"]
        rules = gate["primary_sources"]["bhsr_physics_rules"]
        catalog = gate["primary_sources"]["bhsr_stellar_catalog"]
        solar_energy = _exact_fraction(constants["solar_gravitational_energy_eV"])
        hbar = _exact_fraction(constants["hbar_eV_s"])
        sec_per_year = _exact_fraction(constants["sec_per_julian_year"])
        salpeter = _exact_fraction(constants["salpeter_timescale_yr"])
        alpha_cap = _exact_fraction(rules["m1_perturbative_alpha_max"])
        efold_required = _exact_fraction(rules["efold_requirement"])
        binary_prefactor = _exact_fraction(rules["binary_disruption_prefactor"])
        safety = _exact_fraction(rules["f_CD_safety_margin_factor"])
        f_ref = _exact_fraction(rules["f_CD_reference_GeV"])
        t_ref = _exact_fraction(rules["f_CD_t_ref_yr"])
        mu_ref = _exact_fraction(rules["f_CD_mu_ref_eV"])
        alpha_ref = _exact_fraction(rules["f_CD_alpha_ref"])
        a_ref = _exact_fraction(rules["f_CD_a_ref"])

        for bh_name in excluding_bhs:
            bh = catalog.get(bh_name) if isinstance(bh_name, str) else None
            if not isinstance(bh, dict) or bh.get("role") != "conservative_day0_screen":
                continue
            mass_center = _exact_fraction(bh["mass_Msun"])
            mass_bh_lo = mass_center - _exact_fraction(bh["mass_err_minus"])
            mass_bh_hi = mass_center + _exact_fraction(bh["mass_err_plus"])
            spin_value = bh.get("spin_lower_2sigma", bh.get("spin_lower_3sigma"))
            spin = _exact_fraction(spin_value)
            t_eff = min(_exact_fraction(bh["age_low_yr"]), salpeter)
            p_orb = _exact_fraction(bh["P_orb_days"])
            companion_hi = _exact_fraction(bh["M_comp_Msun"]) + _exact_fraction(
                bh.get("M_comp_err_plus", 0)
            )
            if mass_bh_lo <= 0 or mass_bh_hi < mass_bh_lo or not 0 < spin < 1 or t_eff <= 0 or p_orb <= 0:
                continue

            alpha_box_lo = m_lo * mass_bh_lo / solar_energy
            alpha_box_hi = m_hi * mass_bh_hi / solar_energy
            if alpha_box_hi > alpha_cap:
                continue

            # Exact comparison alpha_box_hi < a/[2(1+sqrt(1-a^2))].
            kerr_rhs = spin - 2 * alpha_box_hi
            if kerr_rhs <= 0 or 4 * alpha_box_hi**2 * (1 - spin**2) >= kerr_rhs**2:
                continue

            # Raise the positive ninth-root binary-tide threshold to power 9.
            binary_alpha_power9 = (
                binary_prefactor**9
                * mass_bh_lo**2
                / p_orb**2
                / spin
                * (1 + companion_hi / mass_bh_lo)
            )
            if alpha_box_lo**9 < binary_alpha_power9:
                continue

            # Check each growth-rate corner without approximating the Kerr
            # square root. Squaring is exact after requiring the left side to
            # be positive, so strict contact cannot become an exclusion.
            corners_clear = True
            for mass_axion in (m_lo, m_hi):
                for mass_bh in (mass_bh_lo, mass_bh_hi):
                    alpha = mass_axion * mass_bh / solar_energy
                    amplitude = alpha**8 * mass_axion * t_eff * sec_per_year / (24 * hbar)
                    if not _efold_corner_exceeds_requirement(
                        alpha, spin, amplitude, efold_required
                    ):
                        corners_clear = False
                        break
                if not corners_clear:
                    break
            if not corners_clear:
                continue

            # Compare f_pert > safety * f_CD by raising both positive sides
            # to the fourth power, eliminating all fractional powers exactly.
            alpha_fcd = m_lo * mass_bh_lo / solar_energy
            fcd_power4 = (
                f_ref**4
                * (t_ref / t_eff) ** 2
                * (mu_ref / m_lo) ** 2
                * (alpha_ref / alpha_fcd) ** 10
                * (a_ref / spin) ** 3
            )
            if f_lo**4 <= safety**4 * fcd_power4:
                continue
            return True
    except (ArithmeticError, KeyError, TypeError, ValueError):
        return False
    return False


def _direct_bhsr_exclusion_witnesses(
    data: dict[str, Any], candidate_bhs: list[str], gate: dict[str, Any]
) -> list[str]:
    """Return each pinned conservative binary that independently certifies exclusion."""
    return [
        name
        for name in sorted(candidate_bhs)
        if _direct_bhsr_exclusion_certified(data, [name], gate)
    ]


_BHSR_MASS_KEYS = frozenset(
    {
        "m_a_ev", "ma_ev", "m_a_gev", "mass_ev", "m_ev", "mass", "m_a",
        "axion_mass_ev",
        "m_a_lo_ev", "m_a_hi_ev", "m_a_lower_ev", "m_a_upper_ev",
        "mass_lo_ev", "mass_hi_ev", "mass_lower_ev", "mass_upper_ev",
        "m_lo_ev", "m_hi_ev", "mass_min_ev", "mass_max_ev", "masses_ev",
        "m_a_ev_interval", "mass_ev_interval", "m_a_interval_ev", "m_a_range_ev",
        "m_a_bounds_ev", "mass_interval_ev", "mass_range_ev", "mass_bounds_ev",
        "m_a_interval", "m_a_range", "m_a_bounds", "mass_interval", "mass_range",
        "log10_m_a_ev", "log10_m_a_gev", "log10_mass_ev",
    }
)
_BHSR_COUPLING_KEYS = frozenset(
    {
        "f_pert_gev", "fpert_gev", "f_a_gev", "fa_gev", "f_gev", "f_pert", "f_a",
        "f_a_lo_gev", "f_a_hi_gev", "f_a_lower_gev", "f_a_upper_gev",
        "f_pert_lo_gev", "f_pert_hi_gev", "f_pert_lower_gev", "f_pert_upper_gev",
        "f_a_lower", "f_a_upper", "f_pert_lower", "f_pert_upper",
        "f_a_gev_interval", "f_pert_gev_interval", "decay_constant_gev",
        "decay_constants_gev", "couplings_gev", "coupling_gev", "f_a_interval_gev",
        "f_a_range_gev",
        "f_a_bounds_gev", "f_pert_interval_gev", "f_pert_range_gev", "f_pert_bounds_gev",
        "log10_f_a_gev", "log10_f_pert_gev",
    }
)
_BHSR_STRONG_MASS_KEYS = frozenset(
    {
        "m_a_ev", "ma_ev", "m_a_gev", "m_a", "axion_mass_ev", "m_a_lo_ev",
        "m_a_hi_ev",
        "m_a_lower_ev", "m_a_upper_ev", "m_a_ev_interval", "m_a_interval_ev",
        "m_a_range_ev", "m_a_bounds_ev", "m_a_interval", "m_a_range", "m_a_bounds",
        "log10_m_a_ev", "log10_m_a_gev", "masses_ev",
    }
)
_BHSR_STRONG_COUPLING_KEYS = frozenset(
    {
        "f_pert_gev", "fpert_gev", "f_a_gev", "fa_gev", "f_pert", "f_a",
        "f_a_lo_gev", "f_a_hi_gev", "f_a_lower_gev", "f_a_upper_gev",
        "f_pert_lo_gev", "f_pert_hi_gev", "f_pert_lower_gev", "f_pert_upper_gev",
        "f_a_gev_interval", "f_pert_gev_interval", "decay_constant_gev",
        "decay_constants_gev", "f_a_interval_gev", "f_a_range_gev",
        "f_a_bounds_gev",
        "f_pert_interval_gev", "f_pert_range_gev", "f_pert_bounds_gev",
        "log10_f_a_gev", "log10_f_pert_gev",
    }
)
_BHSR_TAU_KEYS = frozenset({"tau_a", "instanton_prefactor_gev"})
_BHSR_GENERIC_WEAK_COUPLING_KEYS = frozenset({"coupling_gev", "couplings_gev"})


def _looks_like_bhsr_mode_rows(
    value: Any,
    *,
    axion_context: bool = False,
    multirow_context: bool = False,
    inherited_keys: frozenset[str] = frozenset(),
    descend_nested_dicts: bool = True,
) -> bool:
    mass_keys = _BHSR_MASS_KEYS
    coupling_keys = _BHSR_COUPLING_KEYS
    strong_mass_keys = _BHSR_STRONG_MASS_KEYS
    strong_coupling_keys = _BHSR_STRONG_COUPLING_KEYS
    field_keys = mass_keys | coupling_keys | _BHSR_TAU_KEYS

    def dict_field_keys(node: Any) -> set[str]:
        if not isinstance(node, dict):
            return set()
        keys = {str(key).lower().replace("-", "_") for key in node}
        for child in node.values():
            if isinstance(child, dict):
                keys.update(dict_field_keys(child))
        return keys

    def nested_container_keys(node: Any) -> set[str]:
        if isinstance(node, dict):
            keys = {str(key).lower().replace("-", "_") for key in node}
            for child in node.values():
                keys.update(nested_container_keys(child))
            return keys
        if isinstance(node, list):
            keys: set[str] = set()
            for child in node:
                keys.update(nested_container_keys(child))
            return keys
        return set()

    if isinstance(value, list):
        child_multirow = multirow_context or (axion_context and len(value) > 1)
        return any(
            _looks_like_bhsr_mode_rows(
                row,
                axion_context=axion_context,
                multirow_context=child_multirow,
                inherited_keys=inherited_keys,
                descend_nested_dicts=descend_nested_dicts,
            )
            for row in value
            if isinstance(row, dict)
        )
    if not isinstance(value, dict):
        return False

    norm_items = [
        (str(key).lower().replace("-", "_"), child)
        for key, child in value.items()
    ]
    direct_keys = {key for key, _ in norm_items}
    row_keys = set(inherited_keys) | direct_keys
    # Wrapper aliases can also carry scalar leaves rather than containers.
    # Treat those as weak field names; context/mode rules still decide whether
    # a generic mass/coupling pair is a BHSR ledger.
    scalar_wrapper_fields = {
        "mass" if key == "masses" else "coupling_gev"
        for key, child in norm_items
        if child is not None
        and not isinstance(child, (dict, list))
        and key in {"masses", "coupling", "couplings"}
    }
    row_keys.update(scalar_wrapper_fields)
    has_field_key = bool(row_keys.intersection(field_keys))
    if has_field_key and descend_nested_dicts:
        row_keys.update(dict_field_keys(value))
    # `mass`/`masses` and `coupling`/`couplings` are wrapper names, not all of
    # which are field aliases. Inspect both wrapper families together, or a
    # one-sided wrapper when this same row has a registered field key; a parent
    # such as axiverse_subcorridors cannot pool fields across siblings.
    mass_wrappers = [
        child
        for key, child in norm_items
        if key in {"mass", "masses"} and isinstance(child, (dict, list))
    ]
    coupling_wrappers = [
        child
        for key, child in norm_items
        if key in {"coupling", "couplings"} and isinstance(child, (dict, list))
    ]
    has_scannable_wrappers = descend_nested_dicts and (
        (bool(mass_wrappers) and bool(coupling_wrappers))
        or (has_field_key and (bool(mass_wrappers) or bool(coupling_wrappers)))
    )
    if has_scannable_wrappers:
        for wrapper in (*mass_wrappers, *coupling_wrappers):
            row_keys.update(nested_container_keys(wrapper))
    has_mass = bool(row_keys.intersection(mass_keys))
    has_coupling = bool(row_keys.intersection(coupling_keys))
    strong_mass = bool(row_keys.intersection(strong_mass_keys))
    strong_coupling = bool(row_keys.intersection(strong_coupling_keys))
    explicit_mode_id = bool(row_keys.intersection({"mode_id", "mode_index", "mode_number"}))
    # Explicit axion-mass names establish context with the two generic
    # coupling_GeV spellings. Keep masses_eV strong for existing inheritance
    # into nested records, but do not use that generic column in this pairing.
    specific_axion_mass = bool(
        row_keys.intersection(strong_mass_keys - {"masses_ev"})
    )
    generic_geV_coupling = bool(
        row_keys.intersection(_BHSR_GENERIC_WEAK_COUPLING_KEYS)
    )
    strong_pair = (strong_coupling and has_mass) or (
        specific_axion_mass and generic_geV_coupling
    )
    if strong_pair or (
        has_mass
        and has_coupling
        and (axion_context or multirow_context or explicit_mode_id)
    ):
        return True
    return _BHSR_TAU_KEYS.issubset(row_keys)


def _has_unreplayed_bhsr_mode_ledger(value: Any) -> bool:
    """Find an unregistered mass/coupling payload without mistaking scalar owner inputs."""

    system_tokens = {"bhsr", "axiverse", "axion", "axions", "superradiance"}
    ledger_tokens = {"modes", "spectrum", "spectra", "ledger", "ledgers", "row", "rows", "table", "tables"}
    collection_tokens = {"mode", "modes", "spectrum", "spectra", "ledger", "ledgers", "row", "rows", "records", "table", "tables", "axion", "axions"}
    field_keys = _BHSR_MASS_KEYS | _BHSR_COUPLING_KEYS | _BHSR_TAU_KEYS
    strong_keys = _BHSR_STRONG_MASS_KEYS | _BHSR_STRONG_COUPLING_KEYS

    def visit(
        node: Any,
        path: tuple[Any, ...],
        inherited_keys: frozenset[str] = frozenset(),
        multirow_context: bool = False,
    ) -> bool:
        path_tokens = {
            token
            for component in path
            if isinstance(component, str)
            for token in re.findall(r"[a-z]+", component.lower())
        }
        axion_context = bool(path_tokens.intersection(system_tokens))
        is_owner_scalar_record = (
            path in {
                ("axiverse_subcorridors", "bhsr"),
                ("axiverse_subcorridors", "qcd_cooling"),
                ("axiverse_subcorridors", "ula_structure"),
            }
            and isinstance(node, dict)
        )
        if not is_owner_scalar_record and _looks_like_bhsr_mode_rows(
            node,
            axion_context=axion_context,
            multirow_context=multirow_context,
            inherited_keys=inherited_keys,
            descend_nested_dicts=bool(path),
        ):
            return True
        if isinstance(node, dict):
            child_dicts = sum(isinstance(child, dict) for child in node.values())
            indexed_mapping = (
                len(node) > 1
                and child_dicts == len(node)
                and all(str(key).isdigit() for key in node)
            )
            indexed_mode_marker = any(
                (match := re.fullmatch(r"mode_(\d+)", str(key).lower())) is not None
                and isinstance(child, dict)
                and type(child.get("id")) is int
                and child["id"] == int(match.group(1))
                for key, child in node.items()
            )
            weak_row_siblings = {
                key
                for key, child in node.items()
                if isinstance(child, dict)
                and _looks_like_bhsr_mode_rows(
                    child,
                    multirow_context=True,
                    descend_nested_dicts=False,
                )
            }
            explicitly_grouped_rows = indexed_mode_marker and len(weak_row_siblings) >= 2
            child_multirow = multirow_context or (
                child_dicts > 1
                and (bool(path_tokens.intersection(collection_tokens)) or indexed_mapping)
            )
            norm_items = [
                (str(key).lower().replace("-", "_"), child)
                for key, child in node.items()
            ]
            direct_inherited_keys = {
                key
                for key, child in norm_items
                # Filter each normalized occurrence before set conversion so
                # a null case-variant cannot erase a populated alias.
                if key in field_keys
                and not (key in _BHSR_GENERIC_WEAK_COUPLING_KEYS and child is None)
            }
            scalar_coupling_aliases = (
                frozenset({"coupling_gev"})
                if any(
                    key in {"coupling", "couplings"}
                    and child is not None
                    and not isinstance(child, (dict, list))
                    for key, child in norm_items
                )
                else frozenset()
            )
            child_inherited = (
                inherited_keys
                | frozenset(direct_inherited_keys)
                | scalar_coupling_aliases
                if not is_owner_scalar_record
                else frozenset()
            )
            for key, child in node.items():
                raw_key = str(key)
                key_tokens = set(re.findall(r"[a-z]+", raw_key.lower()))
                context_tokens = path_tokens | key_tokens
                note_status_only = (
                    bool(key_tokens.intersection({"note", "notes"}))
                    and isinstance(child, dict)
                    and set(child) == {"status"}
                    and child.get("status") == "single_scalar"
                )
                attached_ledger_key = bool(context_tokens.intersection(system_tokens)) and (
                    bool(key_tokens.intersection(ledger_tokens)) or key_tokens in ({"axion"}, {"axions"})
                ) and not note_status_only
                if attached_ledger_key and child not in (None, [], {}, ""):
                    return True
                # Use the current child key rather than ancestor path tokens:
                # a note below an axion/spectrum container is metadata, not a
                # new collection edge for inherited fields.
                child_collection_context = (
                    bool(key_tokens.intersection(collection_tokens))
                    and not bool(key_tokens.intersection({"note", "notes"}))
                )
                inherited_axion_fields = (
                    bool(child_inherited.intersection(strong_keys | _BHSR_TAU_KEYS))
                    or axion_context
                )
                inherited_generic_coupling = bool(
                    child_inherited.intersection(_BHSR_GENERIC_WEAK_COUPLING_KEYS)
                )
                # In the weak-only path, carry only the coupling aliases, not
                # unrelated parent mass fields. Preserve the full key set for
                # explicit axion or strong-field inheritance. Each weak child
                # row still needs axion or mode evidence to reject.
                child_keys = frozenset()
                if isinstance(child, (dict, list)) and child_collection_context:
                    if inherited_axion_fields:
                        child_keys = child_inherited
                    elif inherited_generic_coupling:
                        child_keys = frozenset(
                            child_inherited.intersection(_BHSR_GENERIC_WEAK_COUPLING_KEYS)
                        )
                child_mode_context = bool(key_tokens.intersection({"mode", "modes"}))
                if visit(
                    child,
                    path + (raw_key,),
                    child_keys,
                    child_multirow
                    or child_mode_context
                    or (explicitly_grouped_rows and key in weak_row_siblings),
                ):
                    return True
        elif isinstance(node, list):
            # A generic table is not a mode ledger based on row count alone.
            # Weak mass/coupling pairs need axion context or an explicit mode key;
            # strong axion-specific fields are still detected without either.
            list_multirow = len(node) > 1 and axion_context
            return any(
                visit(
                    child,
                    path + (index,),
                    inherited_keys,
                    multirow_context or list_multirow,
                )
                for index, child in enumerate(node)
            )
        return False

    return visit(value, ())


def _corridor_evidence_references_unreplayed_bhsr_ledger(corridor: dict[str, Any]) -> bool:
    evidence = corridor.get("evidence")
    if not isinstance(evidence, list):
        return False
    for record in evidence:
        if not isinstance(record, dict):
            continue
        text = " ".join(
            record[field]
            for field in ("identifier", "locator", "claim")
            if isinstance(record.get(field), str)
        ).lower()
        tokens = set(re.findall(r"[a-z]+", text))
        is_axiverse_corridor = corridor.get("corridor_id") == "axiverse_fa_and_superradiance"
        has_bhsr_context = bool(tokens.intersection({"bhsr", "superradiance"}))
        has_axion_context = bool(tokens.intersection({"axion", "axions"}))
        has_ledger = bool(tokens.intersection({"ledger", "ledgers"}))
        number_words = (
            r"(?:twenty|thirty|forty|fifty|sixty|seventy|eighty|ninety)"
            r"(?:[- ](?:one|two|three|four|five|six|seven|eight|nine))?"
        )
        has_candidate_count = bool(
            re.search(
                rf"(?:^|[^a-z])(?:\d{{2,}}|{number_words})\s*(?:[-_ ]?)"
                rf"(?:axions?\s*[-_ ]?)?(?:mode|modes|field|fields)(?:$|[^a-z])",
                text,
            )
        )
        normalized_identifier = str(record.get("identifier", "")).lower()
        has_candidate_artifact_id = bool(
            re.search(
                r"(?:bhsr|axiverse|superradiance|axion|axions)[_-]"
                r"(?:mode|modes|spectrum|spectra|ledger|table|catalog|dataset)[_-]\d{2,}(?:\D|$)",
                normalized_identifier,
            )
        )
        is_peer_artifact = record.get("kind") == "peer_artifact"
        candidate_artifact_signal = is_peer_artifact and has_candidate_artifact_id
        candidate_verdict_tokens = {
            "survive", "survives", "surviving", "survived", "exclude", "excludes",
            "excluded", "exclusion", "compatible", "incompatible", "accepted", "rejected",
        }
        candidate_axion_verdict = (
            is_peer_artifact
            and has_axion_context
            and has_candidate_count
            and bool(tokens.intersection(candidate_verdict_tokens))
        )
        has_multimode_signal = (
            "unreplayed" in tokens
            or "modes" in tokens
            or has_candidate_count
            or candidate_artifact_signal
        )
        has_artifact_shape = has_ledger or (
            has_multimode_signal
            and bool(
                tokens.intersection(
                    {"mode", "modes", "table", "tables", "spectrum", "spectra", "catalog", "catalogs", "dataset", "datasets"}
                )
            )
        )
        evidence_context = (
            is_axiverse_corridor
            or has_bhsr_context
            or candidate_axion_verdict
            or candidate_artifact_signal
        )
        if evidence_context and has_artifact_shape:
            return True
    return False


def _replay_axiverse_subcorridor(subcorridor_id: str, data: dict[str, Any], scope_verified: Any) -> str:
    """Recompute one claimed status through the pinned owner or named exact path."""
    owner, gate = _load_pinned_axiverse_owner()
    if data.get("applicable") is False:
        return "NOT_APPLICABLE"
    evaluation_method = data.get("evaluation_method")
    if evaluation_method is not None and (
        not isinstance(evaluation_method, str)
        or evaluation_method != EXACT_RATIONAL_DIRECT_BHSR_METHOD
    ):
        return "OPEN"
    if evaluation_method == EXACT_RATIONAL_DIRECT_BHSR_METHOD:
        if (
            type(data.get("applicable")) is not bool
            or data["applicable"] is not True
            or scope_verified is not True
            or subcorridor_id != "bhsr"
            or data.get("route") != "direct"
        ):
            return "OPEN"
        catalog = gate["primary_sources"]["bhsr_stellar_catalog"]
        candidate_bhs = [
            name
            for name, binary in catalog.items()
            if isinstance(binary, dict) and binary.get("role") == "conservative_day0_screen"
        ]
        witnesses = _direct_bhsr_exclusion_witnesses(data, candidate_bhs, gate)
        submitted_witnesses = data.get("exact_excluding_bhs")
        if (
            not isinstance(submitted_witnesses, list)
            or any(not isinstance(name, str) for name in submitted_witnesses)
            or len(set(submitted_witnesses)) != len(submitted_witnesses)
            or submitted_witnesses != witnesses
        ):
            return "OPEN"
        return "EXCLUDED" if witnesses else "OPEN"
    cfg: dict[str, Any] = {"applicable": True, "scope_verified": scope_verified}
    if subcorridor_id == "bhsr":
        route = data.get("route")
        if route == "iib_instanton":
            try:
                reference = _load_axiverse_reference()
                tau = _numeric_interval(data.get("tau_a"))
                tau_cutoff = Decimal(reference["subcorridors"]["bhsr"]["tau_a_min_for_bhsr"])
                if tau is None or tau[0] is None or tau[1] is None or tau[0] < tau_cutoff:
                    return "OPEN"
                packed_tau = _owner_number_tree(_owner_interval_object(data.get("tau_a")))
                if not isinstance(packed_tau, list) or packed_tau[0] < 1.0 / math.pi:
                    return "OPEN"
            except (ArithmeticError, KeyError, TypeError, ValueError):
                return "OPEN"
            cfg["tau_a"] = _owner_interval_object(data.get("tau_a"))
            cfg["instanton_prefactor_GeV"] = _owner_interval_object(data.get("instanton_prefactor_GeV"))
        elif route == "direct":
            cfg["m_a_eV"] = _owner_interval_object(data.get("m_a_eV"))
            cfg["f_pert_GeV"] = _owner_interval_object(data.get("f_pert_GeV"))
        else:
            return "OPEN"
        evaluator = owner.evaluate_bhsr
    elif subcorridor_id == "qcd_cooling":
        is_admx_dfsz = data.get("admx_dfsz_applicable") is True
        cfg.update(
            {
                "f_a_GeV": _owner_interval_object(data.get("f_a_GeV")),
                "model_class": data.get("qcd_model_class"),
            }
        )
        if data.get("qcd_model_class") == "DFSZ" and is_admx_dfsz:
            cfg["local_dm_fraction"] = _owner_interval_object(data.get("local_dm_fraction"))
        evaluator = owner.evaluate_qcd_axion
    elif subcorridor_id == "ula_structure":
        mass = _numeric_interval(data.get("m_a_eV"))
        grid = [Decimal(value) for value in gate["primary_sources"]["ula_structure_corridor"]["masses_eV"]]
        if mass is None or mass[0] is None or mass[1] is None or mass[0] != mass[1] or mass[0] not in grid:
            return "OPEN"
        cfg.update({"m_a_eV": float(mass[0]), "omega_a_h2": _owner_interval_object(data.get("omega_a_h2"))})
        evaluator = owner.evaluate_ula
    else:
        return "OPEN"
    try:
        result = evaluator(_owner_number_tree(cfg), gate)
    except (ArithmeticError, KeyError, TypeError, ValueError, OverflowError):
        return "OPEN"
    if _contains_nonfinite(result):
        return "OPEN"
    raw_status = result.get("status") if isinstance(result, dict) else None
    mapped_status = {
        "EXCLUDED_95": "EXCLUDED",
        "WITHIN_SCREEN": "SURVIVES_DAY0",
        "OPEN": "OPEN",
        "FLAGGED_SENSITIVITY": "FLAGGED_FOR_FOLLOWUP",
        "NOT_APPLICABLE": "NOT_APPLICABLE",
    }.get(raw_status, "OPEN")
    if subcorridor_id == "qcd_cooling":
        return _qcd_exact_replay_status(data, scope_verified, gate)
    if subcorridor_id == "bhsr":
        if data.get("route") == "iib_instanton" and mapped_status in {"EXCLUDED", "SURVIVES_DAY0"}:
            return "OPEN"
        if mapped_status == "EXCLUDED":
            if not _direct_bhsr_exclusion_certified(data, result.get("excluding_bhs"), gate):
                return "OPEN"
    return mapped_status


def _axiverse_inputs_complete(subcorridor_id: str, data: dict[str, Any], reference: dict[str, Any]) -> bool:
    if subcorridor_id == "bhsr":
        route = data.get("route")
        if route == "iib_instanton":
            tau = _numeric_interval(data.get("tau_a"))
            tau_min = Decimal(reference["subcorridors"]["bhsr"]["tau_a_min_for_bhsr"])
            return (
                tau is not None
                and tau[0] is not None
                and tau[1] is not None
                and tau[0] >= tau_min
                and _positive_finite_interval(data.get("instanton_prefactor_GeV"))
            )
        if route == "direct":
            return (
                _positive_finite_interval(data.get("m_a_eV"))
                and _positive_finite_interval(data.get("f_pert_GeV"))
            )
        return False
    if subcorridor_id == "qcd_cooling":
        if not _positive_finite_interval(data.get("f_a_GeV")):
            return False
        model_class = data.get("qcd_model_class")
        if model_class not in reference["subcorridors"]["qcd_cooling"]["model_classes"]:
            return False
        admx_applicable = data.get("admx_dfsz_applicable", False)
        if type(admx_applicable) is not bool or (admx_applicable and model_class != "DFSZ"):
            return False
        if admx_applicable:
            fraction = _numeric_interval(data.get("local_dm_fraction"))
            return (
                model_class == "DFSZ"
                and fraction is not None
                and fraction[0] is not None
                and fraction[1] is not None
                and fraction[0] == 1
                and fraction[1] == 1
            )
        if model_class == "DFSZ":
            return False
        return True
    if subcorridor_id == "ula_structure":
        mass = _numeric_interval(data.get("m_a_eV"))
        omega = _numeric_interval(data.get("omega_a_h2"))
        if (
            mass is None
            or omega is None
            or any(x is None for x in (*mass, *omega))
            or mass[0] != mass[1]
        ):
            return False
        grid = [Decimal(value) for value in reference["subcorridors"]["ula_structure"]["mass_eV_grid"]]
        on_grid = mass[0] in grid
        return on_grid and omega[0] >= 0
    return False


def _axiverse_assessment_errors(
    candidate: dict[str, Any],
    corridor: dict[str, Any],
    check: dict[str, Any],
    source_by_id: dict[str, dict[str, Any]],
    reference: dict[str, Any],
) -> list[str]:
    errors: list[str] = []
    parameters = candidate["parameters"]
    has_unreplayed_mode_ledger = (
        _has_unreplayed_bhsr_mode_ledger(parameters)
        or _corridor_evidence_references_unreplayed_bhsr_ledger(corridor)
    )
    assessment = parameters.get("axiverse_subcorridors")
    check_assessment = check.get("axiverse_assessment")
    if not isinstance(assessment, dict) or set(assessment) != {"bhsr", "qcd_cooling", "ula_structure"}:
        return ["axiverse_fa_and_superradiance: decisive status requires all three owner subcorridor records"]
    scope_verified = parameters.get("axiverse_scope_verified")
    if type(scope_verified) is not bool:
        errors.append("axiverse_fa_and_superradiance: axiverse_scope_verified must be a strict boolean")
    if not isinstance(check_assessment, dict):
        errors.append("axiverse_fa_and_superradiance: decisive status requires the pinned owner assessment record")
        return errors
    try:
        digest = _parameter_digest(parameters)
    except ValueError:
        digest = None
        errors.append("axiverse_fa_and_superradiance: candidate parameters cannot be canonically hashed")
    expected_ref = {
        "reference_id": reference["reference_id"],
        "owner_commit": reference["owner_commit"],
        "design_gate_sha256": reference["design_gate_sha256"],
        "handoff_sha256": reference["handoff_sha256"],
        "verdict_py_sha256": reference["verdict_py_sha256"],
    }
    for key, value in expected_ref.items():
        if check_assessment.get(key) != value:
            errors.append(f"axiverse_fa_and_superradiance: owner assessment {key} does not match pinned reference")
    if (
        check_assessment.get("candidate_id") != candidate["candidate_id"]
        or check_assessment.get("parameter_set_sha256") != candidate.get("parameter_set_sha256")
        or candidate.get("parameter_set_sha256") != digest
        or check_assessment.get("scope_verified") is not scope_verified
    ):
        errors.append("axiverse_fa_and_superradiance: owner assessment is not bound to the verified candidate parameter set")

    linked_screen_ids = _candidate_axiverse_screen_ids_linked_by_check(check, source_by_id)
    for linked_id in linked_screen_ids:
        linked_record = source_by_id.get(linked_id)
        linked_typed = (
            linked_record.get("candidate_axiverse_screen")
            if isinstance(linked_record, dict)
            else None
        )
        if not isinstance(linked_typed, dict):
            errors.append("axiverse_fa_and_superradiance: check-linked candidate screen lacks its typed payload")
            continue
        linked_subcorridor_id = linked_typed.get("subcorridor_id")
        if not isinstance(linked_subcorridor_id, str) or linked_subcorridor_id not in (
            "bhsr",
            "qcd_cooling",
            "ula_structure",
        ):
            errors.append("axiverse_fa_and_superradiance: check-linked candidate screen has an invalid subcorridor_id")
        elif (
            not isinstance(assessment.get(linked_subcorridor_id), dict)
            or assessment[linked_subcorridor_id].get("evidence_id") != linked_id
        ):
            errors.append("axiverse_fa_and_superradiance: every check-linked candidate screen must match its subcorridor evidence_id")

    linked_exact_ids = _exact_bhsr_evidence_ids_linked_by_check(check, source_by_id)
    linked_exact_bhsr_ids: list[str] = []
    for linked_id in linked_exact_ids:
        linked_record = source_by_id.get(linked_id)
        linked_typed = (
            linked_record.get("candidate_axiverse_screen")
            if isinstance(linked_record, dict)
            else None
        )
        if _is_exact_bhsr_evidence_record(linked_record):
            if linked_typed.get("subcorridor_id") != "bhsr":
                errors.append("axiverse_fa_and_superradiance: exact BHSR evidence must identify the bhsr subcorridor")
            else:
                linked_exact_bhsr_ids.append(linked_id)

    applicable_statuses: list[str] = []
    has_non_applicable_subcorridor = False
    for subcorridor_id in ("bhsr", "qcd_cooling", "ula_structure"):
        data = assessment[subcorridor_id]
        if not isinstance(data, dict) or type(data.get("applicable")) is not bool:
            errors.append(f"axiverse_fa_and_superradiance/{subcorridor_id}: applicability must be a strict boolean")
            continue
        evaluation_method = data.get("evaluation_method")
        evidence_id = data.get("evidence_id")
        evidence = source_by_id.get(evidence_id) if isinstance(evidence_id, str) else None
        typed = evidence.get("candidate_axiverse_screen") if isinstance(evidence, dict) else None
        if subcorridor_id == "bhsr" and linked_exact_bhsr_ids and (
            evaluation_method != EXACT_RATIONAL_DIRECT_BHSR_METHOD
            or len(linked_exact_bhsr_ids) != 1
            or evidence_id != linked_exact_bhsr_ids[0]
        ):
            errors.append("axiverse_fa_and_superradiance/bhsr: check-linked exact evidence must be named by the subcorridor record")
        if "exact_excluding_bhs" in data and evaluation_method != EXACT_RATIONAL_DIRECT_BHSR_METHOD:
            errors.append(f"axiverse_fa_and_superradiance/{subcorridor_id}: exact witness list requires the exact rational method")
        if isinstance(typed, dict):
            if "exact_excluding_bhs" in typed and evaluation_method != EXACT_RATIONAL_DIRECT_BHSR_METHOD:
                errors.append(f"axiverse_fa_and_superradiance/{subcorridor_id}: typed exact witness list requires the exact rational method")
            if "evaluation_method" in typed and typed.get("evaluation_method") != evaluation_method:
                errors.append(f"axiverse_fa_and_superradiance/{subcorridor_id}: typed evidence method does not match candidate parameters")
            if (
                evaluation_method == EXACT_RATIONAL_DIRECT_BHSR_METHOD
                and "exact_excluding_bhs" in typed
                and typed.get("exact_excluding_bhs") != data.get("exact_excluding_bhs")
            ):
                errors.append(f"axiverse_fa_and_superradiance/{subcorridor_id}: typed exact witness list does not match candidate parameters")
        if evaluation_method is not None and (
            not isinstance(evaluation_method, str)
            or evaluation_method != EXACT_RATIONAL_DIRECT_BHSR_METHOD
        ):
            errors.append(f"axiverse_fa_and_superradiance/{subcorridor_id}: unsupported evaluation method")
            continue
        if evaluation_method == EXACT_RATIONAL_DIRECT_BHSR_METHOD and (
            subcorridor_id != "bhsr" or data.get("route") != "direct"
        ):
            errors.append(f"axiverse_fa_and_superradiance/{subcorridor_id}: exact rational method is limited to direct BHSR")
            continue
        status = data.get("status")
        if data["applicable"] is False:
            has_non_applicable_subcorridor = True
            if evaluation_method == EXACT_RATIONAL_DIRECT_BHSR_METHOD:
                errors.append(f"axiverse_fa_and_superradiance/{subcorridor_id}: exact method cannot be used for a non-applicable subcorridor")
            if "evidence_id" in data:
                errors.append(f"axiverse_fa_and_superradiance/{subcorridor_id}: non-applicable subcorridor cannot carry candidate-screen evidence")
            unexpected_fields = set(data) - {"applicable", "status", "scope_reason"}
            if unexpected_fields:
                errors.append(
                    f"axiverse_fa_and_superradiance/{subcorridor_id}: non-applicable subcorridor cannot carry prediction or evidence fields"
                )
            if status != "NOT_APPLICABLE" or not isinstance(data.get("scope_reason"), str) or not data["scope_reason"].strip():
                errors.append(f"axiverse_fa_and_superradiance/{subcorridor_id}: non-applicable scope requires NOT_APPLICABLE and a reason")
            continue
        if evaluation_method == EXACT_RATIONAL_DIRECT_BHSR_METHOD:
            submitted_witnesses = data.get("exact_excluding_bhs")
            if (
                not isinstance(submitted_witnesses, list)
                or any(not isinstance(name, str) for name in submitted_witnesses)
                or len(set(submitted_witnesses)) != len(submitted_witnesses)
            ):
                errors.append(f"axiverse_fa_and_superradiance/{subcorridor_id}: exact witness list must be a duplicate-free string list")
            else:
                _, gate = _load_pinned_axiverse_owner()
                catalog = gate["primary_sources"]["bhsr_stellar_catalog"]
                candidate_bhs = [
                    name
                    for name, binary in catalog.items()
                    if isinstance(binary, dict) and binary.get("role") == "conservative_day0_screen"
                ]
                expected_witnesses = _direct_bhsr_exclusion_witnesses(data, candidate_bhs, gate)
                if submitted_witnesses != expected_witnesses:
                    errors.append(f"axiverse_fa_and_superradiance/{subcorridor_id}: exact witness list does not match the pinned catalog replay")
        if not isinstance(status, str) or status not in {"EXCLUDED", "SURVIVES_DAY0", "OPEN", "FLAGGED_FOR_FOLLOWUP"}:
            errors.append(f"axiverse_fa_and_superradiance/{subcorridor_id}: invalid owner subcorridor status")
            continue
        applicable_statuses.append(status)
        replayed_status = _replay_axiverse_subcorridor(subcorridor_id, data, scope_verified)
        if status != replayed_status:
            replay_name = (
                "exact rational replay"
                if evaluation_method == EXACT_RATIONAL_DIRECT_BHSR_METHOD
                else "pinned owner replay"
            )
            errors.append(
                f"axiverse_fa_and_superradiance/{subcorridor_id}: claimed status {status} "
                f"does not match {replay_name} {replayed_status}"
            )
        decisive = status in {"EXCLUDED", "SURVIVES_DAY0"}
        if decisive and (scope_verified is not True or not _axiverse_inputs_complete(subcorridor_id, data, reference)):
            errors.append(f"axiverse_fa_and_superradiance/{subcorridor_id}: decisive status lacks complete candidate-specific stabilized inputs")
            continue
        requires_evidence_binding = decisive or "evidence_id" in data
        if requires_evidence_binding:
            evidence_id = data.get("evidence_id")
            evidence = source_by_id.get(evidence_id) if isinstance(evidence_id, str) else None
            typed = evidence.get("candidate_axiverse_screen") if isinstance(evidence, dict) else None
            expected_typed = {
                "candidate_id": candidate["candidate_id"],
                "parameter_set_sha256": candidate.get("parameter_set_sha256"),
                **expected_ref,
                "subcorridor_id": subcorridor_id,
                "status": status,
                "scope_verified": True if decisive else scope_verified,
                "applicable": True,
            }
            if "evaluation_method" in data or (isinstance(typed, dict) and "evaluation_method" in typed):
                expected_typed["evaluation_method"] = evaluation_method
            if evaluation_method == EXACT_RATIONAL_DIRECT_BHSR_METHOD:
                expected_typed["exact_excluding_bhs"] = data.get("exact_excluding_bhs")
            if evaluation_method == EXACT_RATIONAL_DIRECT_BHSR_METHOD:
                expected_claim = (
                    EXACT_RATIONAL_DIRECT_BHSR_OPEN_CLAIM
                    if status == "OPEN"
                    else EXACT_RATIONAL_DIRECT_BHSR_CLAIM
                )
            else:
                expected_claim = CANDIDATE_AXIVERSE_SCREEN_CLAIM
            if (
                evidence_id not in check.get("evidence_ids", [])
                or not isinstance(evidence, dict)
                or evidence.get("kind") != "candidate_axiverse_screen"
                or evidence.get("claim") != expected_claim
                or not isinstance(typed, dict)
                or any(
                    typed.get(key) != value for key, value in expected_typed.items()
                )
                or typed.get("evaluation_method") != evaluation_method
            ):
                errors.append(f"axiverse_fa_and_superradiance/{subcorridor_id}: result lacks candidate-bound evidence for its evaluation method")

    if not applicable_statuses:
        expected_status = "unresolved"
    elif "EXCLUDED" in applicable_statuses:
        expected_status = "incompatible"
    elif (
        all(status == "SURVIVES_DAY0" for status in applicable_statuses)
        and not has_non_applicable_subcorridor
    ):
        expected_status = "compatible"
    else:
        expected_status = "unresolved"
    if expected_status == "compatible" and has_unreplayed_mode_ledger:
        expected_status = "unresolved"
    owner_status = check_assessment.get("status")
    if not isinstance(owner_status, str) or reference["status_map"].get(owner_status) != expected_status:
        errors.append("axiverse_fa_and_superradiance: owner assessment status does not follow the subcorridor results")
    if corridor["status"] != expected_status or check["status"] != expected_status:
        errors.append(f"axiverse_fa_and_superradiance: candidate verdict must be {expected_status} from the pinned owner subcorridors")
    return errors


def _same_interval(left: Any, right: Any) -> bool:
    left_interval = _numeric_interval(left)
    right_interval = _numeric_interval(right)
    return left_interval is not None and right_interval is not None and left_interval == right_interval


def _candidate_yukawa_terms_match(parameters: dict[str, Any]) -> bool:
    """If explicit terms are supplied, require one well-formed term equal to scored coordinates."""
    if "short_range_yukawa_terms" not in parameters:
        return True
    terms = parameters["short_range_yukawa_terms"]
    if not isinstance(terms, list) or len(terms) != 1 or not isinstance(terms[0], dict):
        return False
    term = terms[0]
    if not {"alpha", "lambda_um"}.issubset(term) or not set(term).issubset(
        {"alpha", "lambda_um", "sign", "sign_convention"}
    ):
        return False
    if not _same_interval(term.get("alpha"), parameters.get("short_range_alpha")):
        return False
    if not _same_interval(term.get("lambda_um"), parameters.get("short_range_lambda_um")):
        return False
    if "sign" in term and term["sign"] != "attractive":
        return False
    if "sign_convention" in term and term["sign_convention"] != "positive_is_attractive":
        return False
    return True


def _candidate_yukawa_template_is_valid(
    evidence: Any,
    candidate: dict[str, Any],
) -> bool:
    if not isinstance(evidence, dict):
        return False
    parameters = candidate["parameters"]
    template = candidate.get("short_range_template")
    typed = evidence.get("candidate_yukawa_template")
    if not isinstance(template, dict) or not isinstance(typed, dict):
        return False
    try:
        digest = _parameter_digest(parameters)
    except ValueError:
        return False
    return (
        evidence.get("kind") in {"candidate_yukawa_template", "candidate_response_match", "candidate_model_response"}
        and evidence.get("claim") in {CANDIDATE_YUKAWA_TEMPLATE_CLAIM, CANDIDATE_MODEL_RESPONSE_CLAIM}
        and typed.get("candidate_id") == candidate.get("candidate_id")
        and typed.get("parameter_set_sha256") == candidate.get("parameter_set_sha256") == digest
        and typed.get("candidate_model_class") == candidate.get("model_class")
        and typed.get("candidate_class_scope") == candidate.get("class_scope")
        and typed.get("template_id") == template.get("template_id") == "single_attractive_yukawa"
        and type(typed.get("term_count")) is int
        and typed.get("term_count") == template.get("term_count") == 1
        and _same_interval(typed.get("short_range_alpha"), parameters.get("short_range_alpha"))
        and _same_interval(typed.get("short_range_lambda_um"), parameters.get("short_range_lambda_um"))
        and _candidate_yukawa_terms_match(parameters)
    )


def _candidate_response_match_is_valid(
    match_record: Any,
    box_exclusion: dict[str, Any],
    candidate: dict[str, Any],
    short_rule: dict[str, Any],
    source_handoff_sha256: str,
) -> bool:
    if not isinstance(match_record, dict):
        return False
    parameters = candidate["parameters"]
    try:
        parameter_digest = _parameter_digest(parameters)
    except ValueError:
        return False
    return (
        match_record.get("candidate_id") == candidate["candidate_id"]
        and match_record.get("parameter_set_sha256") == candidate["parameter_set_sha256"] == parameter_digest
        and match_record.get("reference_id") == box_exclusion.get("reference_id")
        and match_record.get("reference_sha256") == source_handoff_sha256
        and match_record.get("reference_sha256") == box_exclusion.get("reference_sha256")
        and match_record.get("experiment") == short_rule["experiment"]
        and match_record.get("construction") == short_rule["construction"]
        and match_record.get("likelihood_convention") == short_rule["likelihood_convention"]
        and match_record.get("candidate_sign_convention") == short_rule["candidate_sign_convention"]
        and match_record.get("candidate_template_id") == candidate.get("short_range_template", {}).get("template_id")
        and type(match_record.get("term_count")) is int
        and match_record.get("term_count") == candidate.get("short_range_template", {}).get("term_count") == 1
        and match_record.get("apparatus_match") == "matched"
        and match_record.get("response_complete") is True
        and _same_interval(match_record.get("short_range_alpha"), parameters.get("short_range_alpha"))
        and _same_interval(match_record.get("short_range_lambda_um"), parameters.get("short_range_lambda_um"))
        and _candidate_yukawa_terms_match(parameters)
    )


def _semantic_errors(document: dict[str, Any]) -> list[str]:
    errors: list[str] = []
    short_reference = _load_short_range_reference()
    short_rule = short_reference["rule"]
    axiverse_reference = _load_axiverse_reference()
    candidate = document["candidate"]
    candidate_parameters = candidate["parameters"]
    if document["aggregate"]["status"] in {"excluded", "survives_day0"}:
        candidate_id = candidate.get("candidate_id")
        if (
            not isinstance(candidate_id, str)
            or not candidate_id.strip()
            or candidate_id.strip().upper().startswith("REPLACE_WITH_")
        ):
            errors.append("decisive aggregate requires a non-placeholder candidate_id")
        model_class = candidate.get("model_class")
        if (
            not isinstance(model_class, str)
            or not model_class.strip()
            or model_class.strip().upper().startswith("REPLACE_WITH_")
        ):
            errors.append("decisive aggregate requires a non-placeholder model_class")
        class_scope = candidate.get("class_scope")
        if (
            not isinstance(class_scope, str)
            or not class_scope.strip()
            or "REPLACE_WITH_" in class_scope.strip().upper()
            or class_scope.strip() == "State the parameter region and assumptions this candidate represents."
        ):
            errors.append("decisive aggregate requires a candidate-specific class_scope")
        try:
            actual_parameter_digest = _parameter_digest(candidate_parameters)
        except ValueError:
            actual_parameter_digest = None
            errors.append("decisive aggregate requires canonically hashable candidate parameters")
        if candidate.get("parameter_set_sha256") != actual_parameter_digest:
            errors.append("decisive aggregate parameter_set_sha256 must match candidate.parameters")
    corridors = document["corridors"]
    if document["aggregate"]["status"] == "survives_day0" and (
        _has_unreplayed_bhsr_mode_ledger(candidate_parameters)
        or any(
            _corridor_evidence_references_unreplayed_bhsr_ledger(corridor)
            for corridor in corridors
        )
    ):
        errors.append(
            "survives_day0 aggregate cannot include an unreplayed BHSR mode ledger in candidate parameters or corridor evidence"
        )
    ids = [corridor["corridor_id"] for corridor in corridors]
    if set(ids) != CORRIDOR_IDS or len(ids) != len(CORRIDOR_IDS):
        errors.append("corridors must contain each of the six supported IDs exactly once")

    required_ids = {corridor["corridor_id"] for corridor in corridors if corridor["required"]}
    if required_ids != CORRIDOR_IDS or len(corridors) != len(CORRIDOR_IDS):
        errors.append("all six supported corridors must be required")
    declared_required = document["aggregate"]["required_corridors"]
    if len(declared_required) != len(set(declared_required)) or set(declared_required) != required_ids:
        errors.append("aggregate.required_corridors must exactly match required corridor rows")

    for corridor in corridors:
        cid = corridor["corridor_id"]
        applicability = corridor["applicability"]
        status = corridor["status"]
        checks = corridor["checks"]
        source_id_list = [source["identifier"] for source in corridor["evidence"]]
        source_ids = set(source_id_list)
        source_by_id = {source["identifier"]: source for source in corridor["evidence"]}
        if len(source_id_list) != len(source_ids):
            errors.append(f"{cid}: evidence identifiers must be unique within a corridor")

        candidate_screen_source_ids = {
            source["identifier"]
            for source in corridor["evidence"]
            if _is_candidate_axiverse_screen_record(source)
        }
        if candidate_screen_source_ids:
            if cid != "axiverse_fa_and_superradiance":
                errors.append(
                    f"{cid}: candidate axiverse screen evidence can only be stored in the axiverse corridor"
                )
            linked_candidate_screen_source_ids = {
                source_id
                for check in checks
                for source_id in _candidate_axiverse_screen_ids_linked_by_check(check, source_by_id)
            }
            unlinked_candidate_screen_source_ids = (
                candidate_screen_source_ids - linked_candidate_screen_source_ids
            )
            if unlinked_candidate_screen_source_ids:
                errors.append(
                    f"{cid}: every candidate axiverse screen evidence record must be linked by a check"
                )
        check_statuses = [check["status"] for check in checks]

        if (
            document["aggregate"]["status"] in {"excluded", "survives_day0"}
            and applicability == "out_of_scope"
            and not source_ids
        ):
            errors.append(f"{cid}: a decisive aggregate requires evidence for every out-of-scope corridor")

        check_ids = [check["check_id"] for check in checks]
        if len(check_ids) != len(set(check_ids)):
            errors.append(f"{cid}: check_id values must be unique within a corridor")

        validated_candidate_screen_ids: set[str] = set()
        prevalidated_candidate_screen_check_ids: set[int] = set()
        if cid == "axiverse_fa_and_superradiance":
            for candidate_check in checks:
                screen_ids = _candidate_axiverse_screen_ids_linked_by_check(candidate_check, source_by_id)
                if screen_ids and candidate_check.get("purpose") == "current_exclusion":
                    assessment_errors = _axiverse_assessment_errors(
                        candidate,
                        corridor,
                        candidate_check,
                        source_by_id,
                        axiverse_reference,
                    )
                    errors.extend(assessment_errors)
                    if not assessment_errors:
                        validated_candidate_screen_ids.update(screen_ids)
                    prevalidated_candidate_screen_check_ids.add(id(candidate_check))

        for check in checks:
            check_id = check["check_id"]
            check_status = check["status"]
            purpose = check["purpose"]
            if "axiverse_assessment" in check and not (
                cid == "axiverse_fa_and_superradiance" and purpose == "current_exclusion"
            ):
                errors.append(
                    f"{cid}/{check_id}: axiverse_assessment is only valid on the axiverse current-exclusion check"
                )
            linked_screen_ids = _candidate_axiverse_screen_ids_linked_by_check(check, source_by_id)
            linked_candidate_screen = bool(linked_screen_ids)
            if linked_candidate_screen and cid != "axiverse_fa_and_superradiance":
                errors.append(f"{cid}/{check_id}: candidate axiverse screen evidence can only be linked from the axiverse corridor")
            elif linked_candidate_screen and purpose != "current_exclusion" and not set(linked_screen_ids).issubset(validated_candidate_screen_ids):
                errors.append(f"{cid}/{check_id}: candidate axiverse screen reuse requires a validated current-exclusion anchor")
            if any(source_id not in source_ids for source_id in check.get("evidence_ids", [])):
                errors.append(f"{cid}/{check_id}: evidence_ids must resolve to corridor evidence")
            if cid == "axiverse_fa_and_superradiance" and (
                (purpose == "current_exclusion" and check_status in {"compatible", "incompatible"})
                or (purpose == "current_exclusion" and "axiverse_assessment" in check)
                or (purpose == "current_exclusion" and "axiverse_subcorridors" in candidate_parameters)
                or (purpose == "current_exclusion" and linked_candidate_screen)
            ):
                if id(check) not in prevalidated_candidate_screen_check_ids:
                    errors.extend(
                        _axiverse_assessment_errors(
                            candidate,
                            corridor,
                            check,
                            source_by_id,
                            axiverse_reference,
                        )
                    )
            comparison = check.get("comparison")
            box_exclusion = check.get("box_exclusion")
            if comparison:
                threshold_label = comparison["threshold_label"]
                lhs = comparison["lhs"]
                if lhs is not None and comparison.get("candidate_label") != threshold_label:
                    errors.append(f"{cid}/{check_id}: candidate and threshold labels must match")
                if cid == "short_range_gravity" and threshold_label not in {"abs_alpha", "signed_positive"}:
                    errors.append(f"{cid}/{check_id}: short-range bound needs abs_alpha or signed_positive label")
                if cid == "short_range_gravity" and purpose == "current_exclusion":
                    errors.append(f"{cid}/{check_id}: a standalone comparison cannot decide the conjunctive Yukawa box")
                if check_status in {"compatible", "incompatible", "projected_test_priority", "beyond_projected_sensitivity"}:
                    outcome = _comparison_outcome(comparison)
                    expected_outcome = (
                        "satisfied"
                        if check_status in {"compatible", "projected_test_priority"}
                        else "violated"
                    )
                    if outcome != expected_outcome:
                        errors.append(f"{cid}/{check_id}: recorded comparison outcome is {outcome}, not {expected_outcome}")
                elif check_status == "unresolved" and _comparison_outcome(comparison) != "unresolved":
                    errors.append(f"{cid}/{check_id}: unresolved check has a decisive comparison outcome")
                elif check_status == "not_applicable":
                    errors.append(f"{cid}/{check_id}: not_applicable check cannot carry a decision comparison")
            if check_status == "open_not_excluded_by_bounded_window" and (
                cid != "short_range_gravity" or purpose != "current_exclusion"
            ):
                errors.append(f"{cid}/{check_id}: bounded-window open status is only valid for a current short-range check")
            if box_exclusion is not None:
                if cid != "short_range_gravity" or purpose != "current_exclusion":
                    errors.append(f"{cid}/{check_id}: Yukawa box rule is only valid for current short-range checks")
                if comparison is not None:
                    errors.append(f"{cid}/{check_id}: a Yukawa box rule cannot also carry a standalone comparison")
                if check_status not in {"incompatible", "unresolved", "open_not_excluded_by_bounded_window"}:
                    errors.append(f"{cid}/{check_id}: Yukawa box rule cannot establish compatibility")
                alpha_interval = _numeric_interval(candidate_parameters.get("short_range_alpha"))
                lambda_interval = _numeric_interval(candidate_parameters.get("short_range_lambda_um"))
                candidate_template = candidate.get("short_range_template")
                expected_box_status = "unresolved"
                reason = "template_scope"
                reference_matches = (
                    box_exclusion.get("reference_id") == short_reference["reference_id"]
                    and box_exclusion.get("reference_sha256") == short_reference["source_handoff_sha256"]
                    and box_exclusion.get("experiment") == short_rule["experiment"]
                    and box_exclusion.get("construction") == short_rule["construction"]
                    and box_exclusion.get("likelihood_convention") == short_rule["likelihood_convention"]
                    and box_exclusion.get("candidate_sign_convention") == short_rule["candidate_sign_convention"]
                )
                match_evidence_id = box_exclusion.get("match_evidence_id")
                matched_record = source_by_id.get(match_evidence_id)
                match_payload = (
                    matched_record.get("candidate_response_match") if isinstance(matched_record, dict) else None
                )
                template_evidence_id = (
                    candidate_template.get("evidence_id") if isinstance(candidate_template, dict) else None
                )
                template_evidence = source_by_id.get(template_evidence_id)
                template_typed_valid = _candidate_yukawa_template_is_valid(template_evidence, candidate)
                candidate_template_matches = (
                    isinstance(candidate_template, dict)
                    and candidate_template.get("template_id") == "single_attractive_yukawa"
                    and type(candidate_template.get("term_count")) is int
                    and candidate_template.get("term_count") == 1
                    and template_evidence is not None
                    and template_evidence_id in check.get("evidence_ids", [])
                    and template_typed_valid
                    and box_exclusion.get("candidate_template_id") == candidate_template.get("template_id")
                )
                has_candidate_match_evidence = (
                    box_exclusion.get("apparatus_match") == "matched"
                    and box_exclusion.get("candidate_model_id") == document["candidate"]["candidate_id"]
                    and match_evidence_id in check.get("evidence_ids", [])
                    and matched_record is not None
                )
                candidate_response_match_valid = (
                    has_candidate_match_evidence
                    and isinstance(matched_record, dict)
                    and matched_record.get("kind") in {"candidate_response_match", "candidate_model_response"}
                    and matched_record.get("claim") in {CANDIDATE_RESPONSE_MATCH_CLAIM, CANDIDATE_MODEL_RESPONSE_CLAIM}
                    and _candidate_response_match_is_valid(
                        match_payload,
                        box_exclusion,
                        document["candidate"],
                        short_rule,
                        short_reference["source_handoff_sha256"],
                    )
                )
                if (
                    applicability == "in_scope"
                    and reference_matches
                ):
                    if alpha_interval is None or lambda_interval is None:
                        reason = "missing_prediction"
                    elif not candidate_template_matches:
                        reason = "template_scope"
                    elif box_exclusion.get("apparatus_match") != "matched":
                        reason = "template_scope"
                    elif not has_candidate_match_evidence:
                        reason = "missing_match_evidence"
                    elif not candidate_response_match_valid:
                        reason = "candidate_response_mismatch"
                    else:
                        alpha_lower, alpha_upper = alpha_interval
                        lambda_lower, lambda_upper = lambda_interval
                        if (
                            (lambda_lower is not None and lambda_lower <= 0)
                            or (lambda_upper is not None and lambda_upper <= 0)
                        ):
                            reason = "invalid_candidate_input"
                        elif lambda_lower is None:
                            reason = "partial_coverage"
                        elif alpha_lower is None or alpha_lower <= 0:
                            reason = "template_scope"
                        else:
                            alpha_min = Decimal(str(short_rule["alpha_at_least"]))
                            lambda_min = Decimal(str(short_rule["lambda_strictly_above_um"]))
                            lambda_max = Decimal(str(short_rule["lambda_upper_um"]))
                            alpha_contained = alpha_lower >= alpha_min
                            lambda_contained = (
                                lambda_lower is not None
                                and lambda_upper is not None
                                and lambda_lower > lambda_min
                                and lambda_upper <= lambda_max
                            )
                            alpha_disjoint = alpha_upper is not None and alpha_upper < alpha_min
                            lambda_disjoint = (
                                (lambda_upper is not None and lambda_upper <= lambda_min)
                                or (lambda_lower is not None and lambda_lower > lambda_max)
                            )
                            if alpha_disjoint or lambda_disjoint:
                                expected_box_status = "open_not_excluded_by_bounded_window"
                                reason = ""
                            elif alpha_contained and lambda_contained:
                                expected_box_status = "incompatible"
                                reason = ""
                            else:
                                reason = (
                                    "partial_coverage"
                                    if lambda_lower is None or lambda_upper is None
                                    else "interval_straddle"
                                )
                elif reference_matches and box_exclusion.get("apparatus_match") == "matched" and not has_candidate_match_evidence:
                    reason = "missing_match_evidence"
                elif reference_matches and has_candidate_match_evidence and not candidate_response_match_valid:
                    reason = "candidate_response_mismatch"
                elif reference_matches and has_candidate_match_evidence and not candidate_template_matches:
                    reason = "template_scope"
                if check_status != expected_box_status:
                    errors.append(f"{cid}/{check_id}: box outcome must be {expected_box_status}")
                if expected_box_status == "unresolved" and check.get("unresolved_reason") != reason:
                    errors.append(f"{cid}/{check_id}: unresolved_reason must be {reason} for this box rule")
            elif cid == "short_range_gravity" and purpose == "current_exclusion" and check_status in {
                "compatible",
                "incompatible",
                "open_not_excluded_by_bounded_window",
            }:
                errors.append(f"{cid}/{check_id}: a decisive short-range result requires the conjunctive Yukawa box rule")

        if applicability == "out_of_scope" and cid == "short_range_gravity" and (
            any(key in candidate_parameters for key in ("short_range_alpha", "short_range_lambda_um", "short_range_yukawa_terms", "short_range_template"))
            or "short_range_template" in candidate
        ):
            errors.append("short_range_gravity: candidate-specific Yukawa inputs cannot be marked out_of_scope")
        if applicability == "out_of_scope" and cid == "axiverse_fa_and_superradiance" and any(
            key in candidate_parameters
            for key in (
                "axiverse_scope_verified",
                "axiverse_subcorridors",
                "tau_a",
                "instanton_prefactor_GeV",
                "m_a_eV",
                "f_pert_GeV",
                "f_a_GeV",
                "omega_a_h2",
                "qcd_model_class",
                "admx_dfsz_applicable",
                "local_dm_fraction",
            )
        ):
            errors.append("axiverse_fa_and_superradiance: candidate-specific axiverse inputs cannot be marked out_of_scope")
        if applicability == "out_of_scope" and status != "not_applicable":
            errors.append(f"{cid}: out-of-scope corridor must be not_applicable")
        elif applicability == "out_of_scope" and any(s != "not_applicable" for s in check_statuses):
            errors.append(f"{cid}: out-of-scope corridor checks must all be not_applicable")
        elif applicability == "unknown" and status != "unresolved":
            errors.append(f"{cid}: unknown applicability must remain unresolved")
        elif applicability == "unknown" and any(s != "unresolved" for s in check_statuses):
            errors.append(f"{cid}: checks must remain unresolved while applicability is unknown")
        elif applicability == "in_scope":
            gate_checks = [check for check in checks if check["purpose"] == "current_exclusion"]
            gate_statuses = [check["status"] for check in gate_checks]
            if status == "compatible" and (
                not gate_checks
                or not any(s == "compatible" for s in gate_statuses)
                or any(s not in {"compatible", "not_applicable"} for s in gate_statuses)
                or not source_ids
            ):
                errors.append(f"{cid}: compatible corridor needs current gate checks, each resolved compatible or not_applicable, and evidence")
            if status == "incompatible" and (
                "incompatible" not in gate_statuses or not source_ids
            ):
                errors.append(f"{cid}: incompatible corridor needs a failed current gate check and evidence")
            if status == "unresolved" and "incompatible" in gate_statuses:
                errors.append(f"{cid}: a supported incompatible check cannot be hidden by unresolved status")
            if status == "unresolved" and gate_statuses and any(s == "compatible" for s in gate_statuses) and all(s in {"compatible", "not_applicable"} for s in gate_statuses):
                errors.append(f"{cid}: fully resolved current gate checks cannot remain unresolved")
            if status == "unresolved" and not gate_checks:
                errors.append(f"{cid}: at least one current exclusion check is required")
            if status == "not_applicable":
                errors.append(f"{cid}: in-scope corridor cannot be not_applicable")

    short_range = next(row for row in corridors if row["corridor_id"] == "short_range_gravity")
    short_box_checks = [check for check in short_range["checks"] if "box_exclusion" in check]
    if len(short_box_checks) > 1:
        errors.append("short_range_gravity: the current Yukawa box may be evaluated only once")
    short_alpha = candidate_parameters.get("short_range_alpha")
    alpha_bound_checks = [
        check
        for check in short_range["checks"]
        if check.get("purpose") == "current_exclusion"
        and check.get("comparison", {}).get("quantity") == "alpha"
        and check.get("comparison", {}).get("lhs") is not None
    ]
    if alpha_bound_checks and short_alpha is None:
        errors.append("decisive alpha bounds require candidate.parameters.short_range_alpha")
    if short_alpha is not None:
        alpha_interval = _numeric_interval(short_alpha)
        if alpha_interval is None:
            errors.append("short_range_alpha must be a number or a lower/upper interval")
            alpha_lower = None
            alpha_upper = None
        else:
            alpha_lower, alpha_upper = alpha_interval
        if alpha_bound_checks and alpha_lower is not None and alpha_lower > 0:
            for check in alpha_bound_checks:
                if not _same_numeric_value(check["comparison"]["lhs"], short_alpha):
                    errors.append(f"{check['check_id']}: compared alpha must match the candidate alpha input")
        if alpha_lower is None or alpha_lower <= 0:
            if short_range["status"] != "unresolved":
                errors.append("non-positive or sign-uncertain alpha requires an unresolved short-range template check")
            if any(check["status"] not in {"unresolved", "not_applicable"} for check in short_range["checks"]):
                errors.append("non-positive or sign-uncertain alpha cannot receive a Yukawa verdict")

    short_lambda = candidate_parameters.get("short_range_lambda_um")
    explicit_missing_lambda_interval = (
        isinstance(short_lambda, dict)
        and set(short_lambda) == {"lower", "upper"}
        and short_lambda["lower"] is None
        and short_lambda["upper"] is None
    )
    if (
        short_lambda is not None
        and _numeric_interval(short_lambda) is None
        and not explicit_missing_lambda_interval
    ):
        errors.append("short_range_lambda_um must be a number or a lower/upper interval")

    required_rows = [row for row in corridors if row["required"]]
    failed = [
        f"{row['corridor_id']}/{check['check_id']}"
        for row in required_rows
        if row["applicability"] == "in_scope"
        for check in row["checks"]
        if check["purpose"] == "current_exclusion" and check["status"] == "incompatible"
    ]
    if failed:
        expected_status = "excluded"
    elif required_rows and all(
        (row["applicability"] == "in_scope" and row["status"] == "compatible")
        or (row["applicability"] == "out_of_scope" and row["status"] == "not_applicable")
        for row in required_rows
    ) and any(row["applicability"] == "in_scope" for row in required_rows):
        expected_status = "survives_day0"
    else:
        expected_status = "unresolved"

    aggregate = document["aggregate"]
    if aggregate["status"] != expected_status:
        errors.append(f"aggregate.status must be {expected_status} from its corridor rows")
    if expected_status == "excluded":
        if aggregate.get("exclusion_reasons") != failed:
            errors.append("aggregate.exclusion_reasons must list every required failed check in order")
    elif "exclusion_reasons" in aggregate:
        errors.append("aggregate.exclusion_reasons is only valid for an excluded candidate")
    return errors


def validate_document(document: dict[str, Any]) -> None:
    """Raise ValueError unless JSON shape and fail-closed decision logic both pass."""
    if _contains_nonfinite(document):
        raise ValueError("document contains a non-finite number, which RFC-8259 JSON forbids")
    validator = Draft202012Validator(load_schema(), format_checker=FormatChecker())
    schema_errors = sorted(validator.iter_errors(document), key=lambda e: list(map(str, e.path)))
    if schema_errors:
        details = "; ".join(
            f"/{'/'.join(map(str, error.path))}: {error.message}" for error in schema_errors
        )
        raise ValueError(f"schema validation failed: {details}")
    semantic_errors = _semantic_errors(document)
    if semantic_errors:
        raise ValueError("semantic validation failed: " + "; ".join(semantic_errors))


def validate_file(path: str | Path) -> None:
    validate_document(strict_json_loads(Path(path).read_text(encoding="utf-8")))


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("document", type=Path)
    args = parser.parse_args()
    validate_file(args.document)
    print(f"valid: {args.document}")
