"""Frozen multi-corridor fail-closed Active Inverse Filter classifier (Wave 25 E-Matrix).

Reconciles all seven audited Wave 25 Link 4 corridors into one deterministic,
pure-Python evaluator feeding backward as a Day-0 triage filter for Link 3
compactification candidates (B1/B2/B5, C1, C2a, C2b, C3).
"""

from __future__ import annotations

import json
import math
from typing import Any, Mapping

CORRIDOR_IDS: tuple[str, ...] = (
    "proton_dim6_p_epio",
    "proton_dim5_p_Knu",
    "primordial_r_and_axion_cdi",
    "axiverse_fa_and_superradiance",
    "thermal_axiverse_and_modulus_dneff",
    "cosmological_neutrino_mass_sum",
    "short_range_gravity_2d_box",
)

SLOT_STATUSES: tuple[str, ...] = (
    "COMPATIBLE",
    "EXCLUDED",
    "UNRESOLVED",
    "OPEN_NOT_EXCLUDED_BY_BOUNDED_WINDOW",
    "OPEN",
    "TEMPLATE_CHECK_REQUIRED",
)

AGGREGATE_STATUSES: tuple[str, ...] = (
    "SURVIVES_DAY0",
    "EXCLUDED_DAY0",
    "UNRESOLVED_OR_OPEN",
)

# Primary audited thresholds (PDG/SK/BK18/Planck PR4 NPIPE/DESI DR2/Eot-Wash/BHSR)
E1A_SK_DIM6_YR: float = 2.4e34
E1A_HK_10YR_FORECAST_YR: float = 7.8e34
E1A_HK_20YR_FORECAST_YR: float = 1.0e35

E1B_SK_DIM5_YR: float = 5.9e33
E1B_DUNE_FORECAST_YR: float = 1.3e34

BK18_R005_UPPER_95: float = 0.036
PR4_NPIPE_BETA_ISO_95: float = 0.0245
DEFAULT_A_S: float = 2.1e-9

BHSR_UNQUENCHED_M_LO_EV: float = 2.5e-13
BHSR_UNQUENCHED_M_HI_EV: float = 3.0e-11
BHSR_UNQUENCHED_F_GEV: float = 1.0e16
BHSR_QUENCHED_SAFE_F_GEV: float = 1.0e14

THERMAL_DNEFF_UPPER_95: float = 0.17

NEUTRINO_NO_FLOOR_EV: float = 0.05878431004734465
NEUTRINO_NO_CEIL_EV: float = 0.101
NEUTRINO_IO_FLOOR_EV: float = 0.09892232664659655
NEUTRINO_IO_CEIL_EV: float = 0.133

LEE_ALPHA_MIN: float = 1.0
LEE_LAMBDA_OPEN_LO_UM: float = 38.6
LEE_LAMBDA_CLOSED_HI_UM: float = 100.0
LEE_CONSTRUCTION_ID: str = "abs_alpha+gaussian_window_2sigma"


def _reject_json_constant(token: str) -> Any:
    raise ValueError(f"Non-RFC-8259 JSON constant rejected: {token!r}")


def loads_strict_json(text: str) -> Any:
    """Parse JSON strictly per RFC 8259, rejecting NaN and Infinity tokens."""
    return json.loads(text, parse_constant=_reject_json_constant)


def load_strict_json(path: str) -> Any:
    """Load and parse a UTF-8 JSON file strictly per RFC 8259."""
    with open(path, "r", encoding="utf-8") as handle:
        return loads_strict_json(handle.read())


def dumps_strict_json(obj: Any) -> str:
    """Serialize to RFC-8259 JSON with sorted keys and no NaN/Infinity."""
    return json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=True, allow_nan=False) + "\n"


def _finite_float(value: Any, name: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise TypeError(f"{name} must be finite float/int (not bool), got {type(value).__name__}")
    out = float(value)
    if not math.isfinite(out):
        raise ValueError(f"{name} must be finite, got {value!r}")
    return out


def _interval_lo_hi(
    lo: Any,
    hi: Any,
    *,
    allow_none_hi: bool = False,
    name: str = "interval",
) -> tuple[float, float | None] | None:
    if lo is not None:
        lo_f = _finite_float(lo, f"{name}.lo")
    else:
        lo_f = None
    if hi is not None:
        hi_f = _finite_float(hi, f"{name}.hi")
    else:
        hi_f = None

    if lo_f is None:
        return None
    if hi_f is None:
        if allow_none_hi:
            return (lo_f, None)
        return None
    if lo_f > hi_f:
        raise ValueError(f"{name} lower bound {lo_f} exceeds upper bound {hi_f}")
    return (lo_f, hi_f)


def _positive_finite(value: Any, name: str) -> float:
    out = _finite_float(value, name)
    if out <= 0.0:
        raise ValueError(f"{name} must be strictly positive, got {out}")
    return out


def classify_proton_dim6(tau_lo_yr: Any, tau_hi_yr: Any) -> dict[str, Any]:
    """E1a: p -> e+ pi0 vs Super-K 2.4e34 yr (90% CL) with HK forecasts separated."""
    bounds = _interval_lo_hi(tau_lo_yr, tau_hi_yr, name="tau_p_epio_yr")
    if bounds is None:
        return {
            "status": "UNRESOLVED",
            "reason": "missing_prediction",
            "current_bound_yr": E1A_SK_DIM6_YR,
            "hk_10yr_7p8e34_within_reach": None,
            "hk_20yr_1e35_cl_unstated_within_reach": None,
        }
    lo, hi = bounds
    assert hi is not None
    if lo < 0.0:
        raise ValueError(f"tau_p_epio_yr cannot be negative: [{lo}, {hi}]")

    if hi < E1A_SK_DIM6_YR:
        status = "EXCLUDED"
        reason = "upper_below_sk_2p4e34_yr_90cl"
    elif lo >= E1A_SK_DIM6_YR:
        status = "COMPATIBLE"
        reason = "lower_at_or_above_sk_2p4e34_yr_90cl"
    else:
        status = "UNRESOLVED"
        reason = "straddles_sk_2p4e34_yr_threshold"

    return {
        "status": status,
        "reason": reason,
        "current_bound_yr": E1A_SK_DIM6_YR,
        "hk_10yr_7p8e34_within_reach": hi < E1A_HK_10YR_FORECAST_YR,
        "hk_20yr_1e35_cl_unstated_within_reach": hi < E1A_HK_20YR_FORECAST_YR,
    }


def classify_proton_dim5(tau_lo_yr: Any, tau_hi_yr: Any) -> dict[str, Any]:
    """E1b: p -> K+ nu vs Super-K 5.9e33 yr (90% CL) and DUNE 1.3e34 yr forecast."""
    bounds = _interval_lo_hi(tau_lo_yr, tau_hi_yr, name="tau_p_Knu_yr")
    if bounds is None:
        return {
            "status": "UNRESOLVED",
            "reason": "missing_prediction",
            "current_bound_yr": E1B_SK_DIM5_YR,
            "dune_400ktyr_1p3e34_forecast": {
                "threshold_yr": E1B_DUNE_FORECAST_YR,
                "within_forecast_reach": None,
            },
        }
    lo, hi = bounds
    assert hi is not None
    if lo < 0.0:
        raise ValueError(f"tau_p_Knu_yr cannot be negative: [{lo}, {hi}]")

    if hi < E1B_SK_DIM5_YR:
        status = "EXCLUDED"
        reason = "upper_below_sk_5p9e33_yr_90cl"
    elif lo > E1B_SK_DIM5_YR:
        status = "COMPATIBLE"
        reason = "lower_strictly_above_sk_5p9e33_yr_90cl"
    else:
        status = "UNRESOLVED"
        reason = "straddles_or_touches_sk_5p9e33_yr_threshold"

    return {
        "status": status,
        "reason": reason,
        "current_bound_yr": E1B_SK_DIM5_YR,
        "dune_400ktyr_1p3e34_forecast": {
            "threshold_yr": E1B_DUNE_FORECAST_YR,
            "within_forecast_reach": hi < E1B_DUNE_FORECAST_YR,
        },
    }


def _eval_harmonic_axion_cdi(params: Mapping[str, Any]) -> dict[str, Any]:
    for req_key in ("F_a", "theta_i", "H_inf", "f_I", "D", "n_ii", "correlation"):
        if req_key not in params:
            raise KeyError(f"Missing axion_params field: {req_key!r}")

    f_a_frac = _positive_finite(params["F_a"], "axion_params.F_a")
    if f_a_frac > 1.0:
        raise ValueError(f"axion_params.F_a must satisfy 0 < F_a <= 1, got {f_a_frac}")
    theta_i = _positive_finite(params["theta_i"], "axion_params.theta_i")
    h_inf = _positive_finite(params["H_inf"], "axion_params.H_inf")
    f_i = _positive_finite(params["f_I"], "axion_params.f_I")
    d_coeff = _positive_finite(params["D"], "axion_params.D")
    n_ii = _finite_float(params["n_ii"], "axion_params.n_ii")
    correlation = _finite_float(params["correlation"], "axion_params.correlation")
    a_s = _positive_finite(params.get("A_s", DEFAULT_A_S), "axion_params.A_s")

    if n_ii != 1.0 or correlation != 0.0:
        return {
            "status": "UNRESOLVED",
            "reason": "out_of_scope_n_ii_or_correlation",
            "beta_iso_exact": None,
            "beta_iso_linear": None,
        }

    t_gh = h_inf / (2.0 * math.pi)
    sigma_theta = t_gh / f_i
    s_ratio = sigma_theta / theta_i
    amp_linear = (f_a_frac * d_coeff * sigma_theta) ** 2
    beta_linear = amp_linear / (a_s + amp_linear)

    if t_gh >= f_i:
        return {
            "status": "UNRESOLVED",
            "reason": "pq_restoration_T_GH_ge_f_I",
            "t_gh_gev": t_gh,
            "s_ratio": s_ratio,
            "beta_iso_exact": None,
            "beta_iso_linear": beta_linear,
        }

    is_harmonic = abs(d_coeff * theta_i - 2.0) <= 1e-6 * max(1.0, abs(d_coeff * theta_i))
    if is_harmonic:
        amp_exact = (f_a_frac ** 2) * (2.0 * s_ratio * s_ratio * (2.0 + s_ratio * s_ratio)) / (
            (1.0 + s_ratio * s_ratio) ** 2
        )
        beta_exact = amp_exact / (a_s + amp_exact)
    elif s_ratio <= 0.1:
        beta_exact = beta_linear
    else:
        return {
            "status": "UNRESOLVED",
            "reason": "anharmonic_large_fluctuation",
            "t_gh_gev": t_gh,
            "s_ratio": s_ratio,
            "beta_iso_exact": None,
            "beta_iso_linear": beta_linear,
        }

    if beta_exact > PR4_NPIPE_BETA_ISO_95:
        status = "EXCLUDED"
        reason = "beta_iso_exceeds_pr4_npipe_0p0245"
    elif beta_exact < PR4_NPIPE_BETA_ISO_95:
        status = "COMPATIBLE"
        reason = "beta_iso_below_pr4_npipe_0p0245"
    else:
        status = "UNRESOLVED"
        reason = "beta_iso_exact_boundary_contact"

    return {
        "status": status,
        "reason": reason,
        "t_gh_gev": t_gh,
        "s_ratio": s_ratio,
        "beta_iso_exact": beta_exact,
        "beta_iso_linear": beta_linear,
    }


def classify_tensor_and_axion_cdi(
    r_lo: Any,
    r_hi: Any,
    axion_params: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    """BK18 r_0.05 < 0.036 + Planck PR4 NPIPE beta_iso < 0.0245 with X-E-AxionIso guards."""
    r_bounds = _interval_lo_hi(r_lo, r_hi, name="tensor_r")
    if r_bounds is None:
        tensor_status = "UNRESOLVED"
        tensor_reason = "missing_tensor_prediction"
    else:
        lo_r, hi_r = r_bounds
        assert hi_r is not None
        if lo_r < 0.0:
            raise ValueError(f"tensor_r cannot be negative: [{lo_r}, {hi_r}]")
        if lo_r > BK18_R005_UPPER_95:
            tensor_status = "EXCLUDED"
            tensor_reason = "r_lo_exceeds_bk18_0p036"
        elif hi_r < BK18_R005_UPPER_95:
            tensor_status = "COMPATIBLE"
            tensor_reason = "r_hi_below_bk18_0p036"
        else:
            tensor_status = "UNRESOLVED"
            tensor_reason = "r_straddles_or_touches_bk18_0p036"

    if axion_params is None:
        return {
            "status": tensor_status,
            "reason": tensor_reason,
            "tensor_status": tensor_status,
            "axion_status": "NOT_APPLIED_NO_PREINFLATIONARY_PQ",
            "beta_iso_exact": None,
            "beta_iso_linear": None,
        }

    ax_res = _eval_harmonic_axion_cdi(axion_params)
    ax_status = ax_res["status"]
    if tensor_status == "EXCLUDED" or ax_status == "EXCLUDED":
        status = "EXCLUDED"
        reason = "tensor_or_axion_cdi_excluded"
    elif tensor_status == "COMPATIBLE" and ax_status == "COMPATIBLE":
        status = "COMPATIBLE"
        reason = "tensor_and_axion_cdi_compatible"
    else:
        status = "UNRESOLVED"
        reason = f"tensor={tensor_status},axion={ax_res['reason']}"

    return {
        "status": status,
        "reason": reason,
        "tensor_status": tensor_status,
        "axion_status": ax_status,
        "axion_reason": ax_res["reason"],
        "beta_iso_exact": ax_res["beta_iso_exact"],
        "beta_iso_linear": ax_res["beta_iso_linear"],
    }


def classify_axiverse_bhsr(
    m_a_lo_eV: Any,
    m_a_hi_eV: Any,
    f_pert_lo_GeV: Any,
    f_pert_hi_GeV: Any,
    scope_verified: Any,
) -> dict[str, Any]:
    """BHSR & instanton f_a filter with AMD-01 strict Python boolean scope_verified guard."""
    if type(scope_verified) is not bool or scope_verified is not True:
        return {
            "status": "OPEN",
            "reason": "scope_verified_not_true",
        }

    m_bounds = _interval_lo_hi(m_a_lo_eV, m_a_hi_eV, name="m_a_eV")
    f_bounds = _interval_lo_hi(f_pert_lo_GeV, f_pert_hi_GeV, name="f_pert_GeV")
    if m_bounds is None or f_bounds is None:
        return {
            "status": "OPEN",
            "reason": "missing_mass_or_decay_constant_interval",
        }
    m_lo, m_hi = m_bounds
    f_lo, f_hi = f_bounds
    assert m_hi is not None and f_hi is not None
    if m_lo < 0.0 or f_lo < 0.0:
        raise ValueError("BHSR mass and f_pert must be non-negative")

    if (
        m_lo > BHSR_UNQUENCHED_M_LO_EV
        and m_hi < BHSR_UNQUENCHED_M_HI_EV
        and f_lo >= BHSR_UNQUENCHED_F_GEV
    ):
        status = "EXCLUDED"
        reason = "inside_unquenched_stellar_bhsr_band"
    elif (
        m_hi < BHSR_UNQUENCHED_M_LO_EV
        or m_lo > BHSR_UNQUENCHED_M_HI_EV
        or f_hi < BHSR_QUENCHED_SAFE_F_GEV
    ):
        status = "COMPATIBLE"
        reason = "disjoint_from_bhsr_window_or_low_fa"
    else:
        status = "UNRESOLVED"
        reason = "bhsr_boundary_or_quenched_overlap"

    return {"status": status, "reason": reason}


def classify_thermal_dneff(dneff_lo: Any, dneff_hi: Any) -> dict[str, Any]:
    """Thermal Delta N_eff vs 0.17 (95% CL) supporting lower-only bounds [lo, None]."""
    bounds = _interval_lo_hi(
        dneff_lo,
        dneff_hi,
        allow_none_hi=True,
        name="thermal_dneff",
    )
    if bounds is None:
        return {
            "status": "UNRESOLVED",
            "reason": "missing_dneff_prediction",
            "threshold": THERMAL_DNEFF_UPPER_95,
        }
    lo, hi = bounds
    if lo < 0.0:
        raise ValueError(f"thermal_dneff cannot be negative: [{lo}, {hi}]")

    if lo > THERMAL_DNEFF_UPPER_95:
        status = "EXCLUDED"
        reason = "lower_strictly_above_0p17"
    elif hi is not None and hi < THERMAL_DNEFF_UPPER_95:
        status = "COMPATIBLE"
        reason = "upper_strictly_below_0p17"
    else:
        status = "UNRESOLVED"
        reason = "contacts_or_straddles_0p17_or_open_upper"

    return {
        "status": status,
        "reason": reason,
        "threshold": THERMAL_DNEFF_UPPER_95,
    }


def classify_neutrino_sum(ordering: Any, sum_lo_eV: Any, sum_hi_eV: Any) -> dict[str, Any]:
    """DESI DR2 oscillation-prior neutrino mass sum 95% bounds (NO < 0.101, IO < 0.133)."""
    bounds = _interval_lo_hi(sum_lo_eV, sum_hi_eV, name="sum_mnu_eV")
    if ordering not in ("NO", "IO") or bounds is None:
        return {
            "status": "UNRESOLVED",
            "reason": "missing_ordering_or_mass_interval",
        }
    lo, hi = bounds
    assert hi is not None
    if lo < 0.0:
        raise ValueError(f"sum_mnu_eV cannot be negative: [{lo}, {hi}]")

    if ordering == "NO":
        floor, ceil = NEUTRINO_NO_FLOOR_EV, NEUTRINO_NO_CEIL_EV
    else:
        floor, ceil = NEUTRINO_IO_FLOOR_EV, NEUTRINO_IO_CEIL_EV

    if hi < floor:
        status = "EXCLUDED"
        reason = "upper_below_oscillation_floor"
    elif lo > ceil:
        status = "EXCLUDED"
        reason = "lower_above_desi_dr2_osc_prior_95_ceiling"
    elif lo > floor and hi < ceil:
        status = "COMPATIBLE"
        reason = "strictly_inside_physical_osc_prior_window"
    else:
        status = "UNRESOLVED"
        reason = "contacts_or_straddles_floor_or_ceiling"

    return {
        "status": status,
        "reason": reason,
        "ordering": ordering,
        "floor_eV": floor,
        "ceiling_eV": ceil,
    }


def classify_short_range_gravity(
    alpha_lo: Any,
    alpha_hi: Any,
    lam_lo_um: Any,
    lam_hi_um: Any,
    matched_single_yukawa: Any,
    construction: Any,
    harmonics_complete: Any,
) -> dict[str, Any]:
    """Lee et al. 2020 exact 2D box [1, inf) x (38.6, 100] um under single-Yukawa match."""
    a_bounds = _interval_lo_hi(alpha_lo, alpha_hi, name="short_range_alpha")
    l_bounds = _interval_lo_hi(lam_lo_um, lam_hi_um, name="short_range_lambda_um")
    if (
        matched_single_yukawa is not True
        or construction != LEE_CONSTRUCTION_ID
        or harmonics_complete is not True
        or a_bounds is None
        or l_bounds is None
    ):
        return {
            "status": "TEMPLATE_CHECK_REQUIRED",
            "reason": "unmatched_template_or_incomplete_harmonics_or_missing_box",
        }

    a_lo, a_hi = a_bounds
    l_lo, l_hi = l_bounds
    assert a_hi is not None and l_hi is not None
    if l_lo < 0.0:
        raise ValueError(f"short_range_lambda_um cannot be negative: [{l_lo}, {l_hi}]")

    contained = (
        a_lo >= LEE_ALPHA_MIN
        and l_lo > LEE_LAMBDA_OPEN_LO_UM
        and l_hi <= LEE_LAMBDA_CLOSED_HI_UM
    )
    if contained:
        return {
            "status": "EXCLUDED",
            "reason": "box_contained_in_lee_2020_exclusion",
        }

    intersects = (
        a_hi >= LEE_ALPHA_MIN
        and l_hi > LEE_LAMBDA_OPEN_LO_UM
        and l_lo <= LEE_LAMBDA_CLOSED_HI_UM
    )
    if intersects:
        return {
            "status": "UNRESOLVED",
            "reason": "box_intersects_or_straddles_lee_2020_boundary",
        }

    return {
        "status": "OPEN_NOT_EXCLUDED_BY_BOUNDED_WINDOW",
        "reason": "box_disjoint_from_38p6_100um_window_not_global_pass",
    }


def aggregate_candidate(corridor_results: Mapping[str, Mapping[str, Any]]) -> dict[str, Any]:
    """Conjunctive fail-closed aggregator across all 7 required Link 4 corridors."""
    missing = [cid for cid in CORRIDOR_IDS if cid not in corridor_results]
    extra = [cid for cid in corridor_results if cid not in CORRIDOR_IDS]
    if missing or extra:
        raise ValueError(f"Corridor key mismatch: missing={missing!r}, extra={extra!r}")

    statuses: dict[str, str] = {}
    for cid in CORRIDOR_IDS:
        entry = corridor_results[cid]
        if not isinstance(entry, Mapping):
            raise TypeError(f"Corridor {cid!r} result must be Mapping")
        if entry.get("required") is False:
            raise ValueError(f"Corridor {cid!r} may not opt out via required=False")
        st = entry.get("status")
        if st not in SLOT_STATUSES:
            raise ValueError(f"Unsupported status {st!r} in corridor {cid!r}")
        statuses[cid] = st

    if "EXCLUDED" in statuses.values():
        agg = "EXCLUDED_DAY0"
    elif all(st == "COMPATIBLE" for st in statuses.values()):
        agg = "SURVIVES_DAY0"
    else:
        agg = "UNRESOLVED_OR_OPEN"

    status_counts = {
        st: sum(1 for val in statuses.values() if val == st)
        for st in SLOT_STATUSES
    }
    return {
        "aggregate_status": agg,
        "corridor_statuses": statuses,
        "status_counts": status_counts,
        "gate_5_open": any(st in ("OPEN", "OPEN_NOT_EXCLUDED_BY_BOUNDED_WINDOW", "TEMPLATE_CHECK_REQUIRED", "UNRESOLVED") for st in statuses.values()),
    }
