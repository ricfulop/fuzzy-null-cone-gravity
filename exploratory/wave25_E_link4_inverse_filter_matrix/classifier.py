"""Frozen multi-corridor fail-closed Active Inverse Filter classifier (Wave 25 E-Matrix, AMD-10).

Reconciles all seven audited Wave 25 Link 4 corridors into one deterministic,
pure-Python evaluator feeding backward as a Day-0 triage filter for Link 3
compactification candidates (B1/B1b/B2/B5, C1, C2a, C2b, C3), enforcing exact parity
with audited corridor gates including 7887dd4/036e2c03 (E-Axiverse-fa: exact-Fraction
direct BHSR exact_rational_direct_bhsr_v1 eliminating binary64 boundaries/tie-windows/
quench brackets #3175/#3248/#3267/#3999/#4094/#4602/#4852, 64-digit outward 3-region
log-space BHSR enclosure + direct-mass precedence, exact-Decimal ULA Table 2 + metadata,
and exact-Fraction QCD DFSZ/KSVZ with strict local_dm_fraction == 1), 86c0d34/6dd9851
(E-short-range-gravity v4/v4.1 with shared Mapping validator & tagged-null canonical
signature #2665/#2678/#2694/#2709/#2723/#3102), E-cosmo v2.8/v2.9 (2e34d2bf/445f7f7e/f1fa58d0:
lossless exact-Decimal sum_eV_exact/lightest_eV_exact echoes with safe None on float
overflow/underflow #3009/#3027/#3059 + exact Rule 1/Rule E/Rule B + D124 Slice 1 closeout),
E1a/E1b exact Fraction rational support + strict JSON entrypoints, and E-Schema 4986069a
(v3.3.18) with settled q4/q7 Narrow D3-25 slot reduction and Tier 0/1/2 strict axiverse intake.
"""

from __future__ import annotations

from decimal import (
    Context,
    Decimal,
    DecimalException,
    DivisionByZero,
    InvalidOperation,
    Overflow,
    ROUND_CEILING,
    ROUND_FLOOR,
    localcontext,
)
from fractions import Fraction
import hashlib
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

ALLOWED_STATUSES_BY_CORRIDOR: dict[str, frozenset[str]] = {
    "proton_dim6_p_epio": frozenset({"COMPATIBLE", "EXCLUDED", "UNRESOLVED", "OPEN"}),
    "proton_dim5_p_Knu": frozenset({"COMPATIBLE", "EXCLUDED", "UNRESOLVED", "OPEN"}),
    "primordial_r_and_axion_cdi": frozenset({"COMPATIBLE", "EXCLUDED", "UNRESOLVED", "OPEN"}),
    "axiverse_fa_and_superradiance": frozenset({"COMPATIBLE", "EXCLUDED", "UNRESOLVED", "OPEN"}),
    "thermal_axiverse_and_modulus_dneff": frozenset({"COMPATIBLE", "EXCLUDED", "UNRESOLVED", "OPEN"}),
    "cosmological_neutrino_mass_sum": frozenset({"COMPATIBLE", "EXCLUDED", "UNRESOLVED", "OPEN"}),
    "short_range_gravity_2d_box": frozenset(
        {"EXCLUDED", "UNRESOLVED", "OPEN_NOT_EXCLUDED_BY_BOUNDED_WINDOW", "TEMPLATE_CHECK_REQUIRED"}
    ),
}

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
E1B_HK_10YR_FORECAST_YR: float = 3.2e34

BK18_R005_UPPER_95: float = 0.036
PR4_NPIPE_BETA_ISO_95: float = 0.0245
DEFAULT_A_S: float = 2.1e-9

THERMAL_DNEFF_UPPER_95: float = 0.17

NEUTRINO_NO_BOX3_FLOOR_EV: float = 0.057826228915180425
NEUTRINO_NO_FLOOR_EV: float = 0.05878431004734465
NEUTRINO_NO_CEIL_EV: float = 0.101
NEUTRINO_NO_KILL_CEIL_EV: float = 0.105
NEUTRINO_NO_LIGHTEST_KILL_EV: float = 0.023

NEUTRINO_IO_BOX3_FLOOR_EV: float = 0.09758237272825773
NEUTRINO_IO_FLOOR_EV: float = 0.09892232664659655
NEUTRINO_IO_CEIL_EV: float = 0.133
NEUTRINO_IO_KILL_CEIL_EV: float = 0.135
NEUTRINO_IO_LIGHTEST_KILL_EV: float = 0.024

ECOSMO_V2_THRESHOLDS: dict[str, dict[str, float]] = {
    "NO": {
        "floor_box3": NEUTRINO_NO_BOX3_FLOOR_EV,
        "floor_central": NEUTRINO_NO_FLOOR_EV,
        "survival_edge": NEUTRINO_NO_CEIL_EV,
        "kill_sum": NEUTRINO_NO_KILL_CEIL_EV,
        "kill_lightest": NEUTRINO_NO_LIGHTEST_KILL_EV,
    },
    "IO": {
        "floor_box3": NEUTRINO_IO_BOX3_FLOOR_EV,
        "floor_central": NEUTRINO_IO_FLOOR_EV,
        "survival_edge": NEUTRINO_IO_CEIL_EV,
        "kill_sum": NEUTRINO_IO_KILL_CEIL_EV,
        "kill_lightest": NEUTRINO_IO_LIGHTEST_KILL_EV,
    },
}

ECOSMO_V2_FLAG_THRESHOLDS: dict[str, float] = {
    "flag_fc_0p053": 0.053,
    "flag_wcdm_desy5_degenerate_0p0586": 0.0586,
    "flag_lcdm_degenerate_0p0642": 0.0642,
    "flag_w0wa_desy5_fc_0p126": 0.126,
    "flag_w0wa_desy5_degenerate_0p129": 0.129,
    "flag_w0wa_degenerate_0p163": 0.163,
    "flag_w0wa_fc_0p177": 0.177,
}

NUFIT6_IC24_SPLITTING_BOX_3SIGMA_FRAC: dict[str, dict[str, tuple[Fraction, Fraction]]] = {
    "NO": {
        "min": (Fraction(692, 10**7), Fraction(2451, 10**6)),
        "max": (Fraction(805, 10**7), Fraction(2578, 10**6)),
        "best": (Fraction(749, 10**7), Fraction(2513, 10**6)),
    },
    "IO": {
        "min": (Fraction(2421, 10**6) - Fraction(805, 10**7), Fraction(2421, 10**6)),
        "max": (Fraction(2547, 10**6) - Fraction(692, 10**7), Fraction(2547, 10**6)),
        "best": (Fraction(2484, 10**6) - Fraction(749, 10**7), Fraction(2484, 10**6)),
    },
}

# Exact Rule B symbolic edge labels & metadata matching design_gate_v2_8.json (2e34d2bf)
ECOSMO_V2_8_SPLITTING_LABELS: dict[str, dict[str, tuple[str, str]]] = {
    "NO": {
        "min": ("a_lo = 0.0000692", "b_lo = 0.002451"),
        "max": ("a_hi = 0.0000805", "b_hi = 0.002578"),
    },
    "IO": {
        "min": ("c_lo = 0.002421", "a_hi = 0.0000805"),
        "max": ("c_hi = 0.002547", "a_lo = 0.0000692"),
    },
}

ECOSMO_V2_TO_SLOT: dict[str, str] = {
    "FAIL_OSC": "EXCLUDED",
    "KILLED_OSC_95": "EXCLUDED",
    "SURVIVES_OSC_LCDM": "COMPATIBLE",
    "MARGINAL_OSC": "UNRESOLVED",
    "UNRESOLVED_CONTACT": "UNRESOLVED",
    "UNRESOLVED_CONVENTION": "UNRESOLVED",
    "UNRESOLVED_DE": "UNRESOLVED",
    "UNRESOLVED_INTERVAL": "UNRESOLVED",
}

LEE_ALPHA_MIN: float = 1.0
LEE_LAMBDA_OPEN_LO_UM: float = 38.6
LEE_LAMBDA_CLOSED_HI_UM: float = 100.0
LEE_CONSTRUCTION_ID: str = "abs_alpha+gaussian_window_2sigma"
ALLOWED_GRAVITY_JSON_KEYS: frozenset[str] = frozenset(
    {"model", "alpha", "range_um", "lambda_um", "matched_single_yukawa", "construction", "harmonics_complete"}
)
ALLOWED_PROTON_DIM6_JSON_KEYS: frozenset[str] = frozenset({"tau_p_epio_yr"})
ALLOWED_PROTON_DIM5_JSON_KEYS: frozenset[str] = frozenset({"tau_p_Knu_yr"})

# Exact Decimal thresholds for binary64-free boundary comparisons (AMD-03/05)
E1A_SK_DIM6_YR_D: Decimal = Decimal("2.4e34")
E1A_HK_10YR_FORECAST_YR_D: Decimal = Decimal("7.8e34")
E1A_HK_20YR_FORECAST_YR_D: Decimal = Decimal("1.0e35")

E1B_SK_DIM5_YR_D: Decimal = Decimal("5.9e33")
E1B_DUNE_FORECAST_YR_D: Decimal = Decimal("1.3e34")
E1B_HK_10YR_FORECAST_YR_D: Decimal = Decimal("3.2e34")

BK18_R005_UPPER_95_D: Decimal = Decimal("0.036")
THERMAL_DNEFF_UPPER_95_D: Decimal = Decimal("0.17")

ECOSMO_V2_THRESHOLDS_D: dict[str, dict[str, Decimal]] = {
    ord_key: {k: Decimal(str(v)) for k, v in vals.items()}
    for ord_key, vals in ECOSMO_V2_THRESHOLDS.items()
}
ECOSMO_V2_FLAG_THRESHOLDS_D: dict[str, Decimal] = {
    k: Decimal(str(v)) for k, v in ECOSMO_V2_FLAG_THRESHOLDS.items()
}

LEE_ALPHA_MIN_D: Decimal = Decimal("1")
LEE_LAMBDA_OPEN_LO_UM_D: Decimal = Decimal("38.6")
LEE_LAMBDA_CLOSED_HI_UM_D: Decimal = Decimal("100")

# Exact pinned E-Axiverse-fa (commit 7887dd4) constants, physics rules, 5-BH catalog, QCD & ULA tables.
AXIVERSE_7887DD4_CONSTANTS: dict[str, float] = {
    "G_M_sun_over_c2_m": 1476.625038050125,
    "hbar_c_eV_m": 1.973269804e-07,
    "hbar_eV_s": 6.582119569e-16,
    "reduced_planck_mass_GeV": 2.4353637e+18,
    "salpeter_timescale_yr": 45000000.0,
    "sec_per_julian_year": 31557600.0,
    "solar_gravitational_energy_eV": 1.336337765423e-10,
}

AXIVERSE_7887DD4_BHSR_RULES: dict[str, Any] = {
    "a_max_physical_cap": 0.998,
    "binary_disruption_prefactor": 0.013,
    "efold_requirement": 180.0,
    "extended_alpha_max": 0.66,
    "f_CD_a_ref": 0.9,
    "f_CD_alpha_ref": 0.01,
    "f_CD_mu_ref_eV": 1e-13,
    "f_CD_reference_GeV": 300000000000000.0,
    "f_CD_safety_margin_factor": 2.0,
    "f_CD_t_ref_yr": 10000000000.0,
    "m1_perturbative_alpha_max": 0.15,
    "quenched_safety_factor_below_f_CD": 0.05,
    "smbh_f_pert_sensitivity_floor_GeV": 1000000000000000.0,
    "smbh_reference_band_eV": [2.6e-21, 9.6e-17],
    "stellar_extended_f_pert_sensitivity_floor_GeV": 100000000000000.0,
    "stellar_full_sensitivity_band_eV": [1e-14, 1e-10],
}

AXIVERSE_7887DD4_BH_CATALOG: dict[str, dict[str, Any]] = {
    "Cyg_X1_Cnsrv": {
        "M_comp_Msun": 40.0,
        "M_comp_err_plus": 0.0,
        "P_orb_days": 5.599829,
        "age_high_yr": 7600000.0,
        "age_low_yr": 4800000.0,
        "mass_Msun": 21.2,
        "mass_err_minus": 2.2,
        "mass_err_plus": 2.2,
        "role": "conservative_day0_screen",
        "spin_lower_2sigma": 0.85,
    },
    "GRO_J1655_40": {
        "M_comp_Msun": 4.0,
        "M_comp_err_plus": 0.0,
        "P_orb_days": 2.622,
        "age_high_yr": 1000000000.0,
        "age_low_yr": 340000000.0,
        "mass_Msun": 6.3,
        "mass_err_minus": 0.5,
        "mass_err_plus": 0.5,
        "role": "conservative_day0_screen",
        "spin_lower_2sigma": 0.48,
    },
    "GRS_1915_105": {
        "M_comp_Msun": 0.47,
        "M_comp_err_plus": 0.27,
        "P_orb_days": 33.85,
        "age_high_yr": 5000000000.0,
        "age_low_yr": 3000000000.0,
        "mass_Msun": 12.4,
        "mass_err_minus": 1.0,
        "mass_err_plus": 2.0,
        "role": "conservative_day0_screen",
        "spin_lower_3sigma": 0.95,
    },
    "LMC_X1": {
        "M_comp_Msun": 31.79,
        "M_comp_err_plus": 3.48,
        "P_orb_days": 3.9093,
        "age_high_yr": 6000000.0,
        "age_low_yr": 5000000.0,
        "mass_Msun": 10.91,
        "mass_err_minus": 1.4,
        "mass_err_plus": 1.4,
        "role": "conservative_day0_screen",
        "spin_lower_2sigma": 0.74,
    },
    "M33_X7": {
        "M_comp_Msun": 20.0,
        "M_comp_err_plus": 0.0,
        "P_orb_days": 3.453,
        "age_high_yr": 3000000.0,
        "age_low_yr": 2000000.0,
        "mass_Msun": 15.65,
        "mass_err_minus": 1.45,
        "mass_err_plus": 1.45,
        "role": "conservative_day0_screen",
        "spin_lower_2sigma": 0.74,
    },
}

AXIVERSE_7887DD4_QCD: dict[str, Any] = {
    "admx_dfsz_current_band_uEV": [2.66, 3.31],
    "dmradio_gut_forecast_band_neV": [0.4, 120.0],
    "ksvz_m_a_upper_95_meV": 16.0,
    "m_a_at_1e12_GeV_uEV": 5.7,
    "m_a_sigma_total_uEV": 0.07211102550927978,
}

AXIVERSE_7887DD4_ULA: dict[str, Any] = {
    "masses_eV": [1e-32, 1e-31, 1e-30, 1e-29, 1e-28, 1e-27, 1e-26, 1e-25, 1e-24],
    "planck_plus_boss_omega_a_h2_upper_95": [
        0.00321,
        0.0014,
        0.00099,
        0.00097,
        0.00095,
        0.00181,
        0.00689,
        0.03306,
        0.10858,
    ],
}

# Explicit ambient-independent 64-digit outward directed-rounding BHSR enclosure (AMD-08 D31).
PI_LO_64: Decimal = Decimal("3.141592653589793238462643383279502884197169399375105820974944592")
PI_HI_64: Decimal = Decimal("3.141592653589793238462643383279502884197169399375105820974944593")
PI_60_D: Decimal = PI_LO_64
INV_PI_LO_64: Decimal = Decimal("0.3183098861837906715377675267450287240689192914809128974953346881")
INV_PI_HI_64: Decimal = Decimal("0.3183098861837906715377675267450287240689192914809128974953346882")
SQRT2_LO_64: Decimal = Decimal("1.414213562373095048801688724209698078569671875376948073176679737")
SQRT2_HI_64: Decimal = Decimal("1.414213562373095048801688724209698078569671875376948073176679738")

M_PL_RED_GEV_D: Decimal = Decimal("2.4353637e18")
BHSR_MIN_BAND_EV_D: Decimal = Decimal("2.6e-21")
BHSR_SMBH_LO_D: Decimal = Decimal("2.6e-21")
BHSR_SMBH_HI_D: Decimal = Decimal("9.6e-17")
BHSR_STELLAR_LO_D: Decimal = Decimal("1e-14")
BHSR_STELLAR_HI_D: Decimal = Decimal("1e-10")
BHSR_SMBH_F_FLOOR_D: Decimal = Decimal("1e15")

_BHSR_CTX_FLOOR: Context = Context(
    prec=64,
    rounding=ROUND_FLOOR,
    Emax=999999999,
    Emin=-999999999,
    traps=[InvalidOperation, DivisionByZero, Overflow],
)
_BHSR_CTX_CEIL: Context = Context(
    prec=64,
    rounding=ROUND_CEILING,
    Emax=999999999,
    Emin=-999999999,
    traps=[InvalidOperation, DivisionByZero, Overflow],
)


def _ln_bracket_64(x: Decimal) -> tuple[Decimal, Decimal]:
    """Return outward [ln_lo, ln_hi] enclosing exact ln(x) independent of ambient context."""
    # Decimal.ln() error is < 1 ULP; 4-ULP outward padding guarantees strict containment.
    v = _BHSR_CTX_FLOOR.ln(x)
    lo = v
    hi = v
    for _ in range(4):
        lo = _BHSR_CTX_FLOOR.next_minus(lo)
        hi = _BHSR_CTX_FLOOR.next_plus(hi)
    return (lo, hi)


_LN_LOW_LO, _ = _ln_bracket_64(BHSR_SMBH_LO_D)
_LN_BHSR_MIN_BAND_D: Decimal = _LN_LOW_LO
_, _LN_GAP_LO_HI = _ln_bracket_64(BHSR_SMBH_HI_D)
_LN_GAP_HI_LO, _ = _ln_bracket_64(BHSR_STELLAR_LO_D)
_, _LN_HIGH_HI = _ln_bracket_64(BHSR_STELLAR_HI_D)

_NORM_LO_64: Decimal = _BHSR_CTX_FLOOR.multiply(_BHSR_CTX_FLOOR.multiply(Decimal(2), PI_LO_64), SQRT2_LO_64)
_NORM_HI_64: Decimal = _BHSR_CTX_CEIL.multiply(_BHSR_CTX_CEIL.multiply(Decimal(2), PI_HI_64), SQRT2_HI_64)
_LN_NORM_LO_64, _ = _ln_bracket_64(_NORM_LO_64)
_, _LN_NORM_HI_64 = _ln_bracket_64(_NORM_HI_64)
_LN_MPL_LO_64, _LN_MPL_HI_64 = _ln_bracket_64(M_PL_RED_GEV_D)
_LN_1E9_LO_64, _LN_1E9_HI_64 = _ln_bracket_64(Decimal("1e9"))

AXIVERSE_7887DD4_ULA_MASSES_D: tuple[Decimal, ...] = tuple(
    Decimal(f"1e-{exp}") for exp in range(32, 23, -1)
)
AXIVERSE_7887DD4_ULA_LIMITS_D: tuple[Decimal, ...] = tuple(
    Decimal(s)
    for s in (
        "0.00321",
        "0.0014",
        "0.00099",
        "0.00097",
        "0.00095",
        "0.00181",
        "0.00689",
        "0.03306",
        "0.10858",
    )
)

VALID_7887DD4_SUB_VERDICTS = frozenset(
    {"EXCLUDED_95", "FLAGGED_SENSITIVITY", "WITHIN_SCREEN", "OPEN", "NOT_APPLICABLE"}
)

RAW_7887DD4_TO_SLOT: dict[str, str] = {
    "EXCLUDED_95": "EXCLUDED",
    "WITHIN_SCREEN": "COMPATIBLE",
    "FLAGGED_SENSITIVITY": "UNRESOLVED",
    "OPEN": "OPEN",
}

RAW_7887DD4_OVERALL_TO_SLOT: dict[str, str] = {
    "EXCLUDED": "EXCLUDED",
    "SURVIVES_DAY0": "COMPATIBLE",
    "FLAGGED_FOR_FOLLOWUP": "UNRESOLVED",
    "OPEN": "OPEN",
}

ESCHEMA_AXIVERSE_FORBIDDEN_OUT_OF_SCOPE_KEYS: frozenset[str] = frozenset(
    {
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
    }
)

ESCHEMA_AXIVERSE_SUBCORRIDOR_KEYS: frozenset[str] = frozenset(
    {"bhsr", "qcd_cooling", "ula_structure"}
)

EMATRIX_AXIVERSE_SUBCORRIDOR_KEYS: frozenset[str] = frozenset(
    {"bhsr", "qcd_axion", "ula"}
)

AXIVERSE_SLOT_POLICY_AMD10: str = "E_SCHEMA_D3_25_ALL_THREE_APPLICABLE_SURVIVE"

ESCHEMA_PARAMETER_DIGEST_ALGORITHM: str = "exact_decimal_tagged_json_v1"

ESCHEMA_AXIVERSE_OWNER_REFERENCE: dict[str, str] = {
    "reference_id": "e_axiverse_fa_7887dd4",
    "owner_commit": "7887dd4",
    "design_gate_sha256": "b01857af259bd12ed67b08492c5b3ba8b603afdcd0c855a3af1cff7559709268",
    "handoff_sha256": "f3be9bd859d784f557876a0b5fa814845603b04fede93d9dd328bf0b8015feb5",
    "verdict_py_sha256": "ffd5783cc0cdd5a2ea4d44e7257ac67fced3383b3589a4beaf49e52cde3aafc2",
}

ESCHEMA_AXIVERSE_STATUS_MAP: dict[str, str] = {
    "EXCLUDED": "incompatible",
    "SURVIVES_DAY0": "compatible",
    "OPEN": "unresolved",
    "FLAGGED_FOR_FOLLOWUP": "unresolved",
    "NOT_APPLICABLE": "not_applicable",
}

ESCHEMA_RAW_SUB_TO_OWNER_STATUS: dict[str, str] = {
    "EXCLUDED_95": "EXCLUDED",
    "WITHIN_SCREEN": "SURVIVES_DAY0",
    "OPEN": "OPEN",
    "FLAGGED_SENSITIVITY": "FLAGGED_FOR_FOLLOWUP",
    "NOT_APPLICABLE": "NOT_APPLICABLE",
}

ESCHEMA_CANDIDATE_AXIVERSE_SCREEN_CLAIM: str = (
    "Candidate-specific axiverse subcorridor screen was evaluated against the "
    "pinned owner implementation."
)

ESCHEMA_EXACT_RATIONAL_DIRECT_BHSR_METHOD: str = "exact_rational_direct_bhsr_v1"

ESCHEMA_EXACT_RATIONAL_DIRECT_BHSR_CLAIM: str = (
    "Candidate-specific direct BHSR exclusion was established by exact "
    "rational replay of the pinned owner rules."
)

ESCHEMA_EXACT_RATIONAL_DIRECT_BHSR_OPEN_CLAIM: str = (
    "Candidate-specific exact rational direct BHSR replay of the pinned "
    "owner rules returned OPEN."
)

ESCHEMA_AXIVERSE_NUMERIC_INTERVAL_FIELDS: frozenset[str] = frozenset(
    {
        "m_a_eV",
        "f_pert_GeV",
        "tau_a",
        "instanton_prefactor_GeV",
        "f_a_GeV",
        "local_dm_fraction",
        "omega_a_h2",
    }
)

ESCHEMA_AXIVERSE_NONNEGATIVE_INTERVAL_FIELDS: frozenset[str] = frozenset(
    {"local_dm_fraction", "omega_a_h2"}
)

ESCHEMA_TAU_A_MIN_D: Decimal = Decimal(
    "0.31830988618379067153776752674502872406891929148092"
)

ESCHEMA_NUMERIC_INTERVAL_ONLY_FIELDS: frozenset[tuple[str, str]] = frozenset(
    {
        ("bhsr", "tau_a"),
        ("qcd_axion", "f_a_GeV"),
        ("qcd_axion", "local_dm_fraction"),
        ("ula", "m_a_eV"),
    }
)

ESCHEMA_CURRENT_EXCLUSION_STATUSES: frozenset[str] = frozenset(
    {"compatible", "incompatible", "unresolved", "not_applicable"}
)

ESCHEMA_FUTURE_SENSITIVITY_STATUSES: frozenset[str] = frozenset(
    {"projected_test_priority", "beyond_projected_sensitivity", "unresolved", "not_applicable"}
)


def _reject_json_constant(token: str) -> Any:
    raise ValueError(f"Non-RFC-8259 JSON constant rejected: {token!r}")


def _reject_duplicate_json_keys(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for key, value in pairs:
        if key in out:
            raise ValueError(f"Duplicate JSON object key rejected: {key!r}")
        out[key] = value
    return out


def loads_strict_json(text: str, *, parse_float: Any = float) -> Any:
    """Parse JSON strictly per RFC 8259, rejecting NaN/Infinity and duplicate keys."""
    return json.loads(
        text,
        parse_float=parse_float,
        parse_constant=_reject_json_constant,
        object_pairs_hook=_reject_duplicate_json_keys,
    )


def load_strict_json(path: str, *, parse_float: Any = float) -> Any:
    """Load and parse a UTF-8 JSON file strictly per RFC 8259."""
    with open(path, "r", encoding="utf-8") as handle:
        return loads_strict_json(handle.read(), parse_float=parse_float)


def loads_strict_json_decimal(text: str) -> Any:
    """Parse JSON strictly per RFC 8259 preserving arbitrary-precision Decimal numbers."""
    return loads_strict_json(text, parse_float=Decimal)


def load_strict_json_decimal(path: str) -> Any:
    """Load and parse a UTF-8 JSON file strictly per RFC 8259 with exact Decimal numbers."""
    return load_strict_json(path, parse_float=Decimal)


def dumps_strict_json(obj: Any) -> str:
    """Serialize to RFC-8259 JSON with sorted keys and no NaN/Infinity."""
    return json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=True, allow_nan=False) + "\n"


def _format_strict_json_decimal(obj: Any, level: int = 0) -> str:
    """Recursively serialize objects to sorted-key indented RFC-8259 JSON preserving finite Decimal tokens."""
    if obj is None:
        return "null"
    if isinstance(obj, bool):
        return "true" if obj else "false"
    if isinstance(obj, int):
        return str(obj)
    if isinstance(obj, float):
        if not math.isfinite(obj):
            raise ValueError(f"Non-RFC-8259 float rejected: {obj!r}")
        return json.dumps(obj, allow_nan=False)
    if isinstance(obj, Decimal):
        if not obj.is_finite():
            raise ValueError(f"Non-RFC-8259 Decimal rejected: {obj!r}")
        return str(obj)
    if isinstance(obj, str):
        return json.dumps(obj, ensure_ascii=True)
    if isinstance(obj, (list, tuple)):
        if not obj:
            return "[]"
        inner_indent = "  " * (level + 1)
        closing_indent = "  " * level
        items = [f"{inner_indent}{_format_strict_json_decimal(v, level + 1)}" for v in obj]
        return "[\n" + ",\n".join(items) + f"\n{closing_indent}]"
    if isinstance(obj, Mapping):
        if not obj:
            return "{}"
        for k in obj.keys():
            if not isinstance(k, str):
                raise TypeError(f"JSON object keys must be str, got {type(k).__name__}")
        inner_indent = "  " * (level + 1)
        closing_indent = "  " * level
        items = [
            f"{inner_indent}{json.dumps(k, ensure_ascii=True)}: {_format_strict_json_decimal(obj[k], level + 1)}"
            for k in sorted(obj.keys())
        ]
        return "{\n" + ",\n".join(items) + f"\n{closing_indent}}}"
    raise TypeError(f"Object of type {type(obj).__name__} is not strict JSON serializable")


def dumps_strict_json_decimal(obj: Any) -> str:
    """Serialize to RFC-8259 JSON with sorted keys while preserving exact finite Decimal numbers."""
    return _format_strict_json_decimal(obj, 0) + "\n"


def _finite_float(value: Any, name: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float, Decimal)):
        raise TypeError(f"{name} must be finite float/int (not bool), got {type(value).__name__}")
    if isinstance(value, Decimal):
        if not value.is_finite():
            raise ValueError(f"{name} must be finite, got {value!r}")
        out = float(value)
    else:
        out = float(value)
    if not math.isfinite(out):
        raise ValueError(f"{name} must be finite, got {value!r}")
    return out


def _positive_finite(value: Any, name: str) -> float:
    out = _finite_float(value, name)
    if out <= 0.0:
        raise ValueError(f"{name} must be strictly positive, got {out}")
    return out


def _finite_decimal(value: Any, name: str, *, allow_float: bool = True) -> Decimal:
    if isinstance(value, bool) or not isinstance(value, (int, float, Decimal)):
        raise TypeError(f"{name} must be finite real (not bool), got {type(value).__name__}")
    if isinstance(value, Decimal):
        if not value.is_finite():
            raise ValueError(f"{name} must be finite, got {value!r}")
        return value
    if isinstance(value, int):
        return Decimal(value)
    if not allow_float:
        raise TypeError(f"{name} requires exact Decimal or int when strict_decimal=True, got float")
    if not math.isfinite(value):
        raise ValueError(f"{name} must be finite, got {value!r}")
    return Decimal(str(value))


def _positive_decimal(value: Any, name: str, *, allow_float: bool = True) -> Decimal:
    out = _finite_decimal(value, name, allow_float=allow_float)
    if out <= Decimal(0):
        raise ValueError(f"{name} must be strictly positive, got {out}")
    return out


def _interval_lo_hi_decimal(
    lo: Any,
    hi: Any,
    *,
    allow_none_hi: bool = False,
    allow_float: bool = True,
    name: str = "interval",
) -> tuple[Decimal, Decimal | None] | None:
    lo_d = _finite_decimal(lo, f"{name}.lo", allow_float=allow_float) if lo is not None else None
    hi_d = _finite_decimal(hi, f"{name}.hi", allow_float=allow_float) if hi is not None else None

    if lo_d is None:
        return None
    if hi_d is None:
        if allow_none_hi:
            return (lo_d, None)
        return None
    if lo_d > hi_d:
        raise ValueError(f"{name} lower bound {lo_d} exceeds upper bound {hi_d}")
    return (lo_d, hi_d)


def _parse_scalar_or_interval_decimal(
    val: Any,
    name: str,
    *,
    positive: bool = True,
    allow_float: bool = True,
) -> tuple[Decimal, Decimal]:
    check = _positive_decimal if positive else _finite_decimal
    if isinstance(val, (list, tuple)):
        if len(val) != 2:
            raise ValueError(f"{name} interval must have length 2, got {len(val)}")
        lo = check(val[0], f"{name}[0]", allow_float=allow_float)
        hi = check(val[1], f"{name}[1]", allow_float=allow_float)
        if not positive and lo < Decimal(0):
            raise ValueError(f"{name} must be non-negative, got {lo}")
        if lo > hi:
            raise ValueError(f"{name} lower bound {lo} exceeds upper bound {hi}")
        return (lo, hi)
    scalar = check(val, name, allow_float=allow_float)
    if not positive and scalar < Decimal(0):
        raise ValueError(f"{name} must be non-negative, got {scalar}")
    return (scalar, scalar)


def _interval_lo_hi(
    lo: Any,
    hi: Any,
    *,
    allow_none_hi: bool = False,
    name: str = "interval",
) -> tuple[float, float | None] | None:
    lo_f = _finite_float(lo, f"{name}.lo") if lo is not None else None
    hi_f = _finite_float(hi, f"{name}.hi") if hi is not None else None

    if lo_f is None:
        return None
    if hi_f is None:
        if allow_none_hi:
            return (lo_f, None)
        return None
    if lo_f > hi_f:
        raise ValueError(f"{name} lower bound {lo_f} exceeds upper bound {hi_f}")
    return (lo_f, hi_f)


def _parse_scalar_or_interval(val: Any, name: str, *, positive: bool = True) -> tuple[float, float]:
    check = _positive_finite if positive else _finite_float
    if isinstance(val, (list, tuple)):
        if len(val) != 2:
            raise ValueError(f"{name} interval must have length 2, got {len(val)}")
        lo = check(val[0], f"{name}[0]")
        hi = check(val[1], f"{name}[1]")
        if not positive and lo < 0.0:
            raise ValueError(f"{name} must be non-negative, got {lo}")
        if lo > hi:
            raise ValueError(f"{name} lower bound {lo} exceeds upper bound {hi}")
        return (lo, hi)
    scalar = check(val, name)
    if not positive and scalar < 0.0:
        raise ValueError(f"{name} must be non-negative, got {scalar}")
    return (scalar, scalar)


def _finite_exact_rational(value: Any, name: str, *, allow_float: bool = True) -> Fraction:
    """Convert int, finite Decimal, exact Fraction, or allowed float to exact Fraction."""
    if isinstance(value, bool) or not isinstance(value, (int, float, Decimal, Fraction)):
        raise TypeError(f"{name} must be finite real (not bool), got {type(value).__name__}")
    if isinstance(value, Fraction):
        return value
    if isinstance(value, Decimal):
        if not value.is_finite():
            raise ValueError(f"{name} must be finite, got {value!r}")
        return Fraction(value)
    if isinstance(value, int):
        return Fraction(value)
    if not allow_float:
        raise TypeError(f"{name} requires exact Decimal, int, or Fraction when strict_decimal=True, got float")
    if not math.isfinite(value):
        raise ValueError(f"{name} must be finite, got {value!r}")
    return Fraction(Decimal(str(value)))


def _interval_lo_hi_rational(
    lo: Any,
    hi: Any,
    *,
    allow_none_hi: bool = False,
    allow_float: bool = True,
    name: str = "interval",
) -> tuple[Fraction, Fraction | None] | None:
    lo_q = _finite_exact_rational(lo, f"{name}.lo", allow_float=allow_float) if lo is not None else None
    hi_q = _finite_exact_rational(hi, f"{name}.hi", allow_float=allow_float) if hi is not None else None
    if lo_q is None:
        return None
    if hi_q is None:
        if allow_none_hi:
            return (lo_q, None)
        return None
    if lo_q > hi_q:
        raise ValueError(f"{name} lower bound {lo_q} exceeds upper bound {hi_q}")
    return (lo_q, hi_q)


def classify_proton_dim6(
    tau_lo_yr: Any,
    tau_hi_yr: Any,
    *,
    strict_decimal: bool = False,
) -> dict[str, Any]:
    """E1a: p -> e+ pi0 vs Super-K 2.4e34 yr (90% CL) with HK forecasts separated.

    Note (#1426/#1510): E1a rev 4 (fa8f21fe) uses <= 7.8e34 yr for its HK 10-yr forecast
    predicate, whereas E-Matrix uses strict < 7.8e34 yr and keeps both conventions separate.
    Pass strict_decimal=True (or use classify_proton_dim6_json) to forbid binary64 floats;
    exact Fraction inputs are supported directly (#1699).
    """
    if type(strict_decimal) is not bool:
        raise TypeError("strict_decimal must be bool")
    bounds = _interval_lo_hi_rational(
        tau_lo_yr,
        tau_hi_yr,
        allow_float=not strict_decimal,
        name="tau_p_epio_yr",
    )
    if bounds is None:
        return {
            "status": "UNRESOLVED",
            "reason": "missing_prediction",
            "current_bound_yr": E1A_SK_DIM6_YR,
            "hk_10yr_7p8e34_within_reach": None,
            "hk_10yr_7p8e34_overlaps_reach": None,
            "hk_20yr_1e35_cl_unstated_within_reach": None,
            "hk_20yr_1e35_cl_unstated_overlaps_reach": None,
        }
    lo, hi = bounds
    assert hi is not None
    if lo <= 0:
        raise ValueError(f"tau_p_epio_yr must be strictly positive: [{lo}, {hi}]")

    sk_q = Fraction(E1A_SK_DIM6_YR_D)
    hk10_q = Fraction(E1A_HK_10YR_FORECAST_YR_D)
    hk20_q = Fraction(E1A_HK_20YR_FORECAST_YR_D)

    if hi < sk_q:
        status = "EXCLUDED"
        reason = "upper_below_sk_2p4e34_yr_90cl"
    elif lo >= sk_q:
        status = "COMPATIBLE"
        reason = "lower_at_or_above_sk_2p4e34_yr_90cl"
    else:
        status = "UNRESOLVED"
        reason = "straddles_sk_2p4e34_yr_threshold"

    return {
        "status": status,
        "reason": reason,
        "current_bound_yr": E1A_SK_DIM6_YR,
        "hk_10yr_7p8e34_within_reach": hi < hk10_q,
        "hk_10yr_7p8e34_overlaps_reach": lo < hk10_q,
        "hk_20yr_1e35_cl_unstated_within_reach": hi < hk20_q,
        "hk_20yr_1e35_cl_unstated_overlaps_reach": lo < hk20_q,
    }


def classify_proton_dim6_json(raw_json: str) -> dict[str, Any]:
    """Parse strict RFC-8259 JSON with exact Decimal values and classify p -> e+ pi0."""
    payload = loads_strict_json_decimal(raw_json)
    if not isinstance(payload, Mapping):
        raise TypeError("Proton dim-6 JSON payload must be a JSON object")
    unknown_keys = sorted(set(payload.keys()) - ALLOWED_PROTON_DIM6_JSON_KEYS)
    if unknown_keys:
        raise ValueError(f"Unexpected keys in proton dim-6 JSON payload: {unknown_keys!r}")
    tau_val = payload.get("tau_p_epio_yr")
    if tau_val is None:
        return classify_proton_dim6(None, None, strict_decimal=True)
    if isinstance(tau_val, list):
        if len(tau_val) != 2:
            raise ValueError("tau_p_epio_yr must be a 2-element list when supplied as an interval")
        return classify_proton_dim6(tau_val[0], tau_val[1], strict_decimal=True)
    return classify_proton_dim6(tau_val, tau_val, strict_decimal=True)


def classify_proton_dim5(
    tau_lo_yr: Any,
    tau_hi_yr: Any,
    *,
    strict_decimal: bool = False,
) -> dict[str, Any]:
    """E1b: p -> K+ nu vs Super-K 5.9e33 yr (90% CL) and DUNE 1.3e34 / HK 3.2e34 yr forecasts."""
    if type(strict_decimal) is not bool:
        raise TypeError("strict_decimal must be bool")
    bounds = _interval_lo_hi_rational(
        tau_lo_yr,
        tau_hi_yr,
        allow_float=not strict_decimal,
        name="tau_p_Knu_yr",
    )
    if bounds is None:
        return {
            "status": "UNRESOLVED",
            "reason": "missing_prediction",
            "current_bound_yr": E1B_SK_DIM5_YR,
            "dune_400ktyr_1p3e34_forecast": {
                "threshold_yr": E1B_DUNE_FORECAST_YR,
                "within_forecast_reach": None,
                "fully_within_forecast_reach": None,
                "overlaps_forecast_reach": None,
            },
            "hk_10yr_3p2e34_forecast": {
                "threshold_yr": E1B_HK_10YR_FORECAST_YR,
                "within_forecast_reach": None,
                "fully_within_forecast_reach": None,
                "overlaps_forecast_reach": None,
            },
        }
    lo, hi = bounds
    assert hi is not None
    if lo <= 0:
        raise ValueError(f"tau_p_Knu_yr must be strictly positive: [{lo}, {hi}]")

    sk_q = Fraction(E1B_SK_DIM5_YR_D)
    dune_q = Fraction(E1B_DUNE_FORECAST_YR_D)
    hk_q = Fraction(E1B_HK_10YR_FORECAST_YR_D)

    if hi < sk_q:
        status = "EXCLUDED"
        reason = "upper_below_sk_5p9e33_yr_90cl"
    elif lo > sk_q:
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
            "within_forecast_reach": hi < dune_q,
            "fully_within_forecast_reach": hi < dune_q,
            "overlaps_forecast_reach": lo < dune_q,
        },
        "hk_10yr_3p2e34_forecast": {
            "threshold_yr": E1B_HK_10YR_FORECAST_YR,
            "within_forecast_reach": hi < hk_q,
            "fully_within_forecast_reach": hi < hk_q,
            "overlaps_forecast_reach": lo < hk_q,
        },
    }


def classify_proton_dim5_json(raw_json: str) -> dict[str, Any]:
    """Parse strict RFC-8259 JSON with exact Decimal values and classify p -> K+ nu."""
    payload = loads_strict_json_decimal(raw_json)
    if not isinstance(payload, Mapping):
        raise TypeError("Proton dim-5 JSON payload must be a JSON object")
    unknown_keys = sorted(set(payload.keys()) - ALLOWED_PROTON_DIM5_JSON_KEYS)
    if unknown_keys:
        raise ValueError(f"Unexpected keys in proton dim-5 JSON payload: {unknown_keys!r}")
    tau_val = payload.get("tau_p_Knu_yr")
    if tau_val is None:
        return classify_proton_dim5(None, None, strict_decimal=True)
    if isinstance(tau_val, list):
        if len(tau_val) != 2:
            raise ValueError("tau_p_Knu_yr must be a 2-element list when supplied as an interval")
        return classify_proton_dim5(tau_val[0], tau_val[1], strict_decimal=True)
    return classify_proton_dim5(tau_val, tau_val, strict_decimal=True)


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
    r_bounds = _interval_lo_hi_decimal(r_lo, r_hi, name="tensor_r")
    if r_bounds is None:
        tensor_status = "UNRESOLVED"
        tensor_reason = "missing_tensor_prediction"
    else:
        lo_r, hi_r = r_bounds
        assert hi_r is not None
        if lo_r < Decimal(0):
            raise ValueError(f"tensor_r cannot be negative: [{lo_r}, {hi_r}]")
        if lo_r > BK18_R005_UPPER_95_D:
            tensor_status = "EXCLUDED"
            tensor_reason = "r_lo_exceeds_bk18_0p036"
        elif hi_r < BK18_R005_UPPER_95_D:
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
        reason = "tensor_and_or_axion_cdi_excluded"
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


def kerr_r_plus(spin: float) -> float:
    """Dimensionless Kerr outer horizon radius r_+/M = 1 + sqrt(1 - a_*^2)."""
    if not (0.0 < spin < 1.0):
        raise ValueError(f"Kerr dimensionless spin must satisfy 0 < a_* < 1, got {spin}")
    return 1.0 + math.sqrt(1.0 - spin * spin)


def kerr_omega_horizon(spin: float) -> float:
    """Dimensionless Kerr horizon angular velocity M*Omega_H = a_* / (2 * r_+)."""
    return spin / (2.0 * kerr_r_plus(spin))


def gravitational_alpha(m_a_eV: float, mass_Msun: float, solar_energy_eV: float) -> float:
    """Gravitational fine-structure constant alpha = G * M * m_a / (hbar * c)."""
    return mass_Msun * m_a_eV / solar_energy_eV


def binary_tidal_alpha_min(
    mass_Msun: float,
    spin: float,
    p_orb_days: float,
    m_comp_Msun: float,
    prefactor: float,
) -> float:
    """Minimum alpha avoiding companion tidal level mixing (2412.03655v3 Eq. 79)."""
    return (
        prefactor
        * (mass_Msun ** (2.0 / 9.0))
        * (p_orb_days ** (-2.0 / 9.0))
        * (spin ** (-1.0 / 9.0))
        * ((1.0 + m_comp_Msun / mass_Msun) ** (1.0 / 9.0))
    )


def gamma_211_sr_per_yr(
    m_a_eV: float,
    mass_Msun: float,
    spin: float,
    constants: Mapping[str, float] = AXIVERSE_7887DD4_CONSTANTS,
) -> float:
    """Detweiler |211> superradiant growth rate Gamma_SR in yr^-1."""
    solar_energy_eV = float(constants["solar_gravitational_energy_eV"])
    hbar_eV_s = float(constants["hbar_eV_s"])
    sec_per_yr = float(constants["sec_per_julian_year"])
    alpha = gravitational_alpha(m_a_eV, mass_Msun, solar_energy_eV)
    r_plus = kerr_r_plus(spin)
    gap = spin - 2.0 * alpha * r_plus
    if gap <= 0.0:
        return 0.0
    rate_eV = (1.0 / 24.0) * (alpha ** 8) * m_a_eV * gap
    return (rate_eV / hbar_eV_s) * sec_per_yr


def f_cd_spindown_cutoff_GeV(
    m_a_eV: float,
    mass_Msun: float,
    spin: float,
    t_bh_yr: float,
    constants: Mapping[str, float] = AXIVERSE_7887DD4_CONSTANTS,
    rules: Mapping[str, Any] = AXIVERSE_7887DD4_BHSR_RULES,
) -> float:
    """Self-interaction no-spindown scale f_CD in GeV (2011.11646v2 Eq. 62)."""
    solar_energy_eV = float(constants["solar_gravitational_energy_eV"])
    alpha = gravitational_alpha(m_a_eV, mass_Msun, solar_energy_eV)
    f_ref = float(rules["f_CD_reference_GeV"])
    t_ref = float(rules["f_CD_t_ref_yr"])
    mu_ref = float(rules["f_CD_mu_ref_eV"])
    alpha_ref = float(rules["f_CD_alpha_ref"])
    a_ref = float(rules["f_CD_a_ref"])
    return (
        f_ref
        * ((t_ref / t_bh_yr) ** 0.5)
        * ((mu_ref / m_a_eV) ** 0.5)
        * ((alpha_ref / alpha) ** 2.5)
        * ((a_ref / spin) ** 0.75)
    )


def map_tau_to_axion_box(
    tau_interval: tuple[float, float],
    prefactor_GeV_interval: tuple[float, float],
    constants: Mapping[str, float] = AXIVERSE_7887DD4_CONSTANTS,
) -> tuple[tuple[float, float], tuple[float, float]]:
    """Map Type IIB divisor volume tau_a and UV scale Lambda_UV to (m_a_eV, f_a_GeV)."""
    tau_lo, tau_hi = tau_interval
    if tau_lo < 1.0 / math.pi:
        raise ValueError(f"tau_a must be >= 1/pi for stretched monotonic map, got {tau_lo}")
    lam_lo, lam_hi = prefactor_GeV_interval
    m_pl = float(constants["reduced_planck_mass_GeV"])
    norm = 2.0 * math.pi * math.sqrt(2.0)

    f_lo = m_pl / (norm * tau_hi)
    f_hi = m_pl / (norm * tau_lo)

    m_lo_eV = ((lam_lo * lam_lo * norm * tau_hi / m_pl) * math.exp(-math.pi * tau_hi)) * 1e9
    m_hi_eV = ((lam_hi * lam_hi * norm * tau_lo / m_pl) * math.exp(-math.pi * tau_lo)) * 1e9
    return ((m_lo_eV, m_hi_eV), (f_lo, f_hi))


def _bh_conservative_params(bh: Mapping[str, Any], t_sal_yr: float) -> dict[str, float]:
    m_c = float(bh["mass_Msun"])
    m_lo = m_c - float(bh["mass_err_minus"])
    m_hi = m_c + float(bh["mass_err_plus"])
    a_lo = float(bh.get("spin_lower_2sigma", bh.get("spin_lower_3sigma")))
    t_eff = min(float(bh["age_low_yr"]), t_sal_yr)
    t_hi = min(float(bh["age_high_yr"]), t_sal_yr)
    p_orb = float(bh["P_orb_days"])
    m_comp_hi = float(bh["M_comp_Msun"]) + float(bh.get("M_comp_err_plus", 0.0))
    return {
        "m_lo": m_lo,
        "m_hi": m_hi,
        "a_lo": a_lo,
        "t_eff": t_eff,
        "t_hi": t_hi,
        "p_orb": p_orb,
        "m_comp_hi": m_comp_hi,
    }


def _ln_bhsr_mass_enclosure_64(
    tau_lo_d: Decimal,
    tau_hi_d: Decimal,
    lam_lo_d: Decimal,
    lam_hi_d: Decimal,
) -> tuple[Decimal, Decimal]:
    """Return outward [ln_m_lo_lower, ln_m_hi_upper] in 64-digit directed-rounding Decimal arithmetic."""
    if tau_lo_d > tau_hi_d or lam_lo_d > lam_hi_d:
        raise ValueError("Invalid BHSR interval order")
    if tau_lo_d < INV_PI_LO_64:
        raise ValueError(f"tau_a must be >= 1/pi for stretched monotonic map, got {tau_lo_d}")

    # Upper bound on m_a occurs at (tau_lo, lam_hi)
    ln_lam_hi_lo, ln_lam_hi_hi = _ln_bracket_64(lam_hi_d)
    ln_tau_lo_lo, ln_tau_lo_hi = _ln_bracket_64(tau_lo_d)
    hi_pos = _BHSR_CTX_CEIL.add(
        _BHSR_CTX_CEIL.add(_BHSR_CTX_CEIL.multiply(Decimal(2), ln_lam_hi_hi), _LN_NORM_HI_64),
        _BHSR_CTX_CEIL.add(ln_tau_lo_hi, _LN_1E9_HI_64),
    )
    hi_neg = _BHSR_CTX_FLOOR.add(_LN_MPL_LO_64, _BHSR_CTX_FLOOR.multiply(PI_LO_64, tau_lo_d))
    ln_m_hi_upper = _BHSR_CTX_CEIL.subtract(hi_pos, hi_neg)

    # Lower bound on m_a occurs at (tau_hi, lam_lo)
    ln_lam_lo_lo, _ = _ln_bracket_64(lam_lo_d)
    ln_tau_hi_lo, _ = _ln_bracket_64(tau_hi_d)
    lo_pos = _BHSR_CTX_FLOOR.add(
        _BHSR_CTX_FLOOR.add(_BHSR_CTX_FLOOR.multiply(Decimal(2), ln_lam_lo_lo), _LN_NORM_LO_64),
        _BHSR_CTX_FLOOR.add(ln_tau_hi_lo, _LN_1E9_LO_64),
    )
    lo_neg = _BHSR_CTX_CEIL.add(_LN_MPL_HI_64, _BHSR_CTX_CEIL.multiply(PI_HI_64, tau_hi_d))
    ln_m_lo_lower = _BHSR_CTX_FLOOR.subtract(lo_pos, lo_neg)

    return (ln_m_lo_lower, ln_m_hi_upper)


def _ln_bhsr_mass_hi_dec60(tau_lo_d: Decimal, lam_hi_d: Decimal) -> Decimal:
    """Backward-compatible wrapper returning upper enclosure of ln(m_a_hi / eV)."""
    return _ln_bhsr_mass_enclosure_64(tau_lo_d, tau_lo_d, lam_hi_d, lam_hi_d)[1]


def _alpha_strict_lt_kerr_omega_exact(alpha: Fraction, spin: Fraction) -> bool:
    """Exact square-root-free predicate for alpha < spin / (2 * (1 + sqrt(1 - spin^2)))."""
    rhs = spin - 2 * alpha
    return rhs > 0 and 4 * alpha * alpha * (1 - spin * spin) < rhs * rhs


def _alpha_le_kerr_omega_exact(alpha: Fraction, spin: Fraction) -> bool:
    """Exact square-root-free predicate for alpha <= spin / (2 * (1 + sqrt(1 - spin^2)))."""
    rhs = spin - 2 * alpha
    return rhs > 0 and 4 * alpha * alpha * (1 - spin * spin) <= rhs * rhs


def _efold_corner_exceeds_exact(
    alpha: Fraction,
    spin: Fraction,
    amplitude: Fraction,
    requirement: Fraction,
) -> bool:
    """Exact square-root-free predicate for Gamma_211 * t_eff > requirement."""
    if not (alpha > 0 and 0 < spin < 1 and amplitude > 0 and requirement >= 0):
        return False
    b = amplitude * (spin - 2 * alpha) - requirement
    k = 2 * amplitude * alpha
    return b > 0 and b * b > k * k * (1 - spin * spin)


def _evaluate_bhsr_boxes_exact_rational(
    m_lo: Fraction,
    m_hi: Fraction,
    f_lo: Fraction,
    f_hi: Fraction,
    constants: Mapping[str, Any] = AXIVERSE_7887DD4_CONSTANTS,
    rules: Mapping[str, Any] = AXIVERSE_7887DD4_BHSR_RULES,
    catalog: Mapping[str, Mapping[str, Any]] = AXIVERSE_7887DD4_BH_CATALOG,
) -> dict[str, Any]:
    """Exact-Fraction direct BHSR box evaluator matching exact_rational_direct_bhsr_v1."""
    if m_lo <= 0 or m_hi < m_lo or f_lo <= 0 or f_hi < f_lo:
        raise ValueError(
            f"BHSR m_a_eV and f_pert_GeV must be strictly positive intervals: "
            f"m=[{m_lo}, {m_hi}], f=[{f_lo}, {f_hi}]"
        )

    def _q(val: Any, label: str) -> Fraction:
        return _finite_exact_rational(val, label, allow_float=True)

    e_sun = _q(constants["solar_gravitational_energy_eV"], "constants.solar_gravitational_energy_eV")
    hbar = _q(constants["hbar_eV_s"], "constants.hbar_eV_s")
    sec_yr = _q(constants["sec_per_julian_year"], "constants.sec_per_julian_year")
    t_sal = _q(constants["salpeter_timescale_yr"], "constants.salpeter_timescale_yr")

    alpha_m1_cap = _q(rules["m1_perturbative_alpha_max"], "rules.m1_perturbative_alpha_max")
    alpha_ext_cap = _q(rules["extended_alpha_max"], "rules.extended_alpha_max")
    efold_req = _q(rules["efold_requirement"], "rules.efold_requirement")
    bin_pref = _q(rules["binary_disruption_prefactor"], "rules.binary_disruption_prefactor")
    safety_hi = _q(rules["f_CD_safety_margin_factor"], "rules.f_CD_safety_margin_factor")
    quench_lo = _q(rules["quenched_safety_factor_below_f_CD"], "rules.quenched_safety_factor_below_f_CD")
    a_max_cap = _q(rules["a_max_physical_cap"], "rules.a_max_physical_cap")
    f_ref = _q(rules["f_CD_reference_GeV"], "rules.f_CD_reference_GeV")
    t_ref = _q(rules["f_CD_t_ref_yr"], "rules.f_CD_t_ref_yr")
    mu_ref = _q(rules["f_CD_mu_ref_eV"], "rules.f_CD_mu_ref_eV")
    alpha_ref = _q(rules["f_CD_alpha_ref"], "rules.f_CD_alpha_ref")
    a_ref = _q(rules["f_CD_a_ref"], "rules.f_CD_a_ref")
    ext_f_floor = _q(
        rules["stellar_extended_f_pert_sensitivity_floor_GeV"],
        "rules.stellar_extended_f_pert_sensitivity_floor_GeV",
    )

    conservative_bhs = sorted(
        (k, v) for k, v in catalog.items() if isinstance(v, Mapping) and v.get("role") == "conservative_day0_screen"
    )
    excluding_bhs: list[str] = []
    straddling_bhs: list[str] = []
    extended_m_bhs: list[str] = []
    all_quenched = True
    f_lo_p4 = f_lo**4
    f_hi_p4 = f_hi**4
    safety_hi_p4 = safety_hi**4
    quench_lo_p4 = quench_lo**4

    for bh_name, bh in conservative_bhs:
        m_c = _q(bh["mass_Msun"], f"{bh_name}.mass_Msun")
        m_bh_lo = m_c - _q(bh["mass_err_minus"], f"{bh_name}.mass_err_minus")
        m_bh_hi = m_c + _q(bh["mass_err_plus"], f"{bh_name}.mass_err_plus")
        spin_raw = bh["spin_lower_2sigma"] if "spin_lower_2sigma" in bh else bh["spin_lower_3sigma"]
        a_lo = _q(spin_raw, f"{bh_name}.spin_lower")
        t_eff = min(_q(bh["age_low_yr"], f"{bh_name}.age_low_yr"), t_sal)
        t_hi = min(_q(bh["age_high_yr"], f"{bh_name}.age_high_yr"), t_sal)
        p_orb = _q(bh["P_orb_days"], f"{bh_name}.P_orb_days")
        m_comp_hi = _q(bh["M_comp_Msun"], f"{bh_name}.M_comp_Msun") + _q(
            bh.get("M_comp_err_plus", 0), f"{bh_name}.M_comp_err_plus"
        )

        alpha_box_lo = m_lo * m_bh_lo / e_sun
        alpha_box_hi = m_hi * m_bh_hi / e_sun
        bin_lo_p9 = (bin_pref**9) * (m_bh_lo**2) / (p_orb**2) / a_lo * (1 + m_comp_hi / m_bh_lo)
        bin_hi_any_p9 = (bin_pref**9) * (m_bh_hi**2) / (p_orb**2) / a_max_cap

        corner_ok: list[bool] = []
        for m_ax in (m_lo, m_hi):
            for m_bh in (m_bh_lo, m_bh_hi):
                al = m_ax * m_bh / e_sun
                amp = (al**8) * m_ax * t_eff * sec_yr / (24 * hbar)
                corner_ok.append(_efold_corner_exceeds_exact(al, a_lo, amp, efold_req))

        fcd_worst_p4 = (
            (f_ref**4)
            * ((t_ref / t_eff) ** 2)
            * ((mu_ref / m_lo) ** 2)
            * ((alpha_ref / alpha_box_lo) ** 10)
            * ((a_ref / a_lo) ** 3)
        )
        fcd_best_p4 = (
            (f_ref**4)
            * ((t_ref / t_hi) ** 2)
            * ((mu_ref / m_hi) ** 2)
            * ((alpha_ref / alpha_box_hi) ** 10)
            * ((a_ref / a_max_cap) ** 3)
        )

        if not (f_hi_p4 < quench_lo_p4 * fcd_best_p4):
            all_quenched = False

        in_full_m1 = (
            alpha_box_hi <= alpha_m1_cap
            and _alpha_strict_lt_kerr_omega_exact(alpha_box_hi, a_lo)
            and (alpha_box_lo**9 >= bin_lo_p9)
            and all(corner_ok)
        )
        if in_full_m1 and (f_lo_p4 > safety_hi_p4 * fcd_worst_p4):
            excluding_bhs.append(bh_name)

        mass_overlaps_m1 = (
            (alpha_box_hi**9 >= bin_hi_any_p9)
            and (alpha_box_lo <= alpha_m1_cap)
            and _alpha_le_kerr_omega_exact(alpha_box_lo, a_lo)
        )
        if mass_overlaps_m1 and any(corner_ok) and (f_hi_p4 >= quench_lo_p4 * fcd_best_p4):
            if bh_name not in excluding_bhs:
                straddling_bhs.append(bh_name)

        if alpha_box_lo > alpha_m1_cap and alpha_box_hi <= alpha_ext_cap and f_lo >= ext_f_floor:
            extended_m_bhs.append(bh_name)

    if excluding_bhs:
        return {
            "status": RAW_7887DD4_TO_SLOT["EXCLUDED_95"],
            "raw_7887dd4_status": "EXCLUDED_95",
            "reason": f"Conservative exact-rational m=1 BHSR exclusion by {excluding_bhs}.",
            "excluding_bhs": excluding_bhs,
            "sensitivity_followup_required": False,
            "evaluation_method": "exact_rational_direct_bhsr_v1",
        }

    smbh_lo, smbh_hi = (_q(x, "rules.smbh_reference_band_eV") for x in rules["smbh_reference_band_eV"])
    st_lo, st_hi = (_q(x, "rules.stellar_full_sensitivity_band_eV") for x in rules["stellar_full_sensitivity_band_eV"])
    smbh_f_floor = _q(rules["smbh_f_pert_sensitivity_floor_GeV"], "rules.smbh_f_pert_sensitivity_floor_GeV")

    disjoint_smbh = m_hi < smbh_lo or m_lo > smbh_hi
    disjoint_stellar = m_hi < st_lo or m_lo > st_hi

    if disjoint_smbh and disjoint_stellar:
        return {
            "status": RAW_7887DD4_TO_SLOT["WITHIN_SCREEN"],
            "raw_7887dd4_status": "WITHIN_SCREEN",
            "reason": "Mass interval lies outside both SMBH and stellar BHSR bands (exact rational).",
            "sensitivity_followup_required": False,
            "evaluation_method": "exact_rational_direct_bhsr_v1",
        }

    if disjoint_smbh and conservative_bhs and all_quenched:
        return {
            "status": RAW_7887DD4_TO_SLOT["WITHIN_SCREEN"],
            "raw_7887dd4_status": "WITHIN_SCREEN",
            "reason": "Deeply self-interaction quenched below 0.05 * f_CD_min across all BHs (exact rational).",
            "sensitivity_followup_required": False,
            "evaluation_method": "exact_rational_direct_bhsr_v1",
        }

    if disjoint_stellar and f_hi < smbh_f_floor:
        return {
            "status": RAW_7887DD4_TO_SLOT["WITHIN_SCREEN"],
            "raw_7887dd4_status": "WITHIN_SCREEN",
            "reason": "Below SMBH self-interaction threshold f_pert < 1e15 GeV and outside stellar band (exact rational).",
            "sensitivity_followup_required": False,
            "evaluation_method": "exact_rational_direct_bhsr_v1",
        }

    if straddling_bhs:
        return {
            "status": RAW_7887DD4_TO_SLOT["OPEN"],
            "raw_7887dd4_status": "OPEN",
            "reason": f"Interval overlaps or straddles conservative m=1 boundary for {straddling_bhs}.",
            "straddling_bhs": straddling_bhs,
            "sensitivity_followup_required": False,
            "evaluation_method": "exact_rational_direct_bhsr_v1",
        }

    if m_lo >= smbh_lo and m_hi <= smbh_hi and f_lo >= smbh_f_floor:
        return {
            "status": RAW_7887DD4_TO_SLOT["FLAGGED_SENSITIVITY"],
            "raw_7887dd4_status": "FLAGGED_SENSITIVITY",
            "reason": "Lies in SMBH sensitivity band with exact f_pert >= 1e15 GeV (not a Day-0 exclusion).",
            "sensitivity_followup_required": True,
            "evaluation_method": "exact_rational_direct_bhsr_v1",
        }

    if extended_m_bhs:
        return {
            "status": RAW_7887DD4_TO_SLOT["FLAGGED_SENSITIVITY"],
            "raw_7887dd4_status": "FLAGGED_SENSITIVITY",
            "reason": f"Lies in extended m>=2 regime (0.15 < alpha <= 0.66) for {extended_m_bhs}.",
            "extended_bhs": extended_m_bhs,
            "sensitivity_followup_required": True,
            "evaluation_method": "exact_rational_direct_bhsr_v1",
        }

    return {
        "status": RAW_7887DD4_TO_SLOT["OPEN"],
        "raw_7887dd4_status": "OPEN",
        "reason": "Straddles sensitivity band boundary or intermediate quenching margin.",
        "sensitivity_followup_required": False,
        "evaluation_method": "exact_rational_direct_bhsr_v1",
    }


def _evaluate_bhsr_boxes(
    m_lo: float,
    m_hi: float,
    f_lo: float,
    f_hi: float,
    constants: Mapping[str, float] = AXIVERSE_7887DD4_CONSTANTS,
    rules: Mapping[str, Any] = AXIVERSE_7887DD4_BHSR_RULES,
    catalog: Mapping[str, Mapping[str, Any]] = AXIVERSE_7887DD4_BH_CATALOG,
    *,
    exact_disjoint_smbh: bool | None = None,
    exact_disjoint_stellar: bool | None = None,
    exact_in_smbh_band: bool | None = None,
) -> dict[str, Any]:
    if (
        not (math.isfinite(m_lo) and math.isfinite(m_hi) and math.isfinite(f_lo) and math.isfinite(f_hi))
        or m_lo <= 0.0
        or m_hi <= 0.0
        or f_lo <= 0.0
        or f_hi <= 0.0
    ):
        return {
            "status": RAW_7887DD4_TO_SLOT["OPEN"],
            "raw_7887dd4_status": "OPEN",
            "reason": "Non-finite or underflowed mass/f_a box in binary64 BHSR evaluation (fail-closed OPEN).",
            "sensitivity_followup_required": False,
        }

    t_sal = float(constants["salpeter_timescale_yr"])
    e_sun = float(constants["solar_gravitational_energy_eV"])
    alpha_m1_cap = float(rules["m1_perturbative_alpha_max"])
    alpha_ext_cap = float(rules["extended_alpha_max"])
    efold_req = float(rules["efold_requirement"])
    bin_pref = float(rules["binary_disruption_prefactor"])
    safety_hi = float(rules["f_CD_safety_margin_factor"])
    quench_lo = float(rules["quenched_safety_factor_below_f_CD"])
    a_max_cap = float(rules["a_max_physical_cap"])

    excluding_bhs: list[str] = []
    straddling_bhs: list[str] = []
    extended_m_bhs: list[str] = []
    quenched_thresholds: list[float] = []

    for bh_name, bh in catalog.items():
        if bh.get("role") != "conservative_day0_screen":
            continue
        p = _bh_conservative_params(bh, t_sal)
        m_bh_lo, m_bh_hi = p["m_lo"], p["m_hi"]
        a_lo = p["a_lo"]
        t_eff = p["t_eff"]
        alpha_sr_cap = kerr_omega_horizon(a_lo)

        alpha_box_lo = gravitational_alpha(m_lo, m_bh_lo, e_sun)
        alpha_box_hi = gravitational_alpha(m_hi, m_bh_hi, e_sun)
        alpha_bin_lo = binary_tidal_alpha_min(
            m_bh_lo, a_lo, p["p_orb"], p["m_comp_hi"], bin_pref
        )

        try:
            corner_efolds = [
                gamma_211_sr_per_yr(m_c, M_c, a_lo, constants) * t_eff
                for m_c in (m_lo, m_hi)
                for M_c in (m_bh_lo, m_bh_hi)
            ]
            f_cd_worst_hi = f_cd_spindown_cutoff_GeV(
                m_lo, m_bh_lo, a_lo, t_eff, constants, rules
            )
            f_cd_best_lo = f_cd_spindown_cutoff_GeV(
                m_hi, m_bh_hi, a_max_cap, p["t_hi"], constants, rules
            )
        except (OverflowError, ZeroDivisionError, ValueError):
            return {
                "status": RAW_7887DD4_TO_SLOT["OPEN"],
                "raw_7887dd4_status": "OPEN",
                "reason": "Non-finite or overflowed f_CD/superradiance intermediate in binary64 BHSR evaluation (fail-closed OPEN).",
                "sensitivity_followup_required": False,
            }
        if not all(math.isfinite(val) for val in (*corner_efolds, f_cd_worst_hi, f_cd_best_lo)):
            return {
                "status": RAW_7887DD4_TO_SLOT["OPEN"],
                "raw_7887dd4_status": "OPEN",
                "reason": "Non-finite or overflowed f_CD/superradiance intermediate in binary64 BHSR evaluation (fail-closed OPEN).",
                "sensitivity_followup_required": False,
            }
        quenched_thresholds.append(quench_lo * f_cd_best_lo)

        in_full_m1 = (
            alpha_box_hi <= alpha_m1_cap
            and alpha_box_hi < alpha_sr_cap
            and alpha_box_lo >= alpha_bin_lo
            and min(corner_efolds) > efold_req
        )
        if in_full_m1 and f_lo > safety_hi * f_cd_worst_hi:
            excluding_bhs.append(bh_name)

        alpha_bh_min_any = gravitational_alpha(m_lo, m_bh_lo, e_sun)
        alpha_bh_max_any = gravitational_alpha(m_hi, m_bh_hi, e_sun)
        alpha_bin_hi_any = binary_tidal_alpha_min(
            m_bh_hi, a_max_cap, p["p_orb"], 0.0, bin_pref
        )
        mass_overlaps_m1 = (alpha_bh_max_any >= alpha_bin_hi_any) and (
            alpha_bh_min_any <= min(alpha_m1_cap, alpha_sr_cap)
        )
        if mass_overlaps_m1 and max(corner_efolds) > efold_req and f_hi >= quench_lo * f_cd_best_lo:
            if bh_name not in excluding_bhs:
                straddling_bhs.append(bh_name)

        if (
            alpha_box_lo > alpha_m1_cap
            and alpha_box_hi <= alpha_ext_cap
            and f_lo >= float(rules["stellar_extended_f_pert_sensitivity_floor_GeV"])
        ):
            extended_m_bhs.append(bh_name)

    if excluding_bhs:
        return {
            "status": RAW_7887DD4_TO_SLOT["EXCLUDED_95"],
            "raw_7887dd4_status": "EXCLUDED_95",
            "reason": f"Conservative m=1 BHSR exclusion by {excluding_bhs}.",
            "excluding_bhs": excluding_bhs,
            "sensitivity_followup_required": False,
        }

    smbh_lo, smbh_hi = [float(x) for x in rules["smbh_reference_band_eV"]]
    st_lo, st_hi = [float(x) for x in rules["stellar_full_sensitivity_band_eV"]]
    smbh_f_floor = float(rules["smbh_f_pert_sensitivity_floor_GeV"])

    disjoint_smbh = exact_disjoint_smbh if exact_disjoint_smbh is not None else (m_hi < smbh_lo or m_lo > smbh_hi)
    disjoint_stellar = exact_disjoint_stellar if exact_disjoint_stellar is not None else (m_hi < st_lo or m_lo > st_hi)

    if disjoint_smbh and disjoint_stellar:
        return {
            "status": RAW_7887DD4_TO_SLOT["WITHIN_SCREEN"],
            "raw_7887dd4_status": "WITHIN_SCREEN",
            "reason": "Mass interval lies outside both SMBH and stellar BHSR bands.",
            "sensitivity_followup_required": False,
        }

    if disjoint_smbh and quenched_thresholds and f_hi < min(quenched_thresholds):
        return {
            "status": RAW_7887DD4_TO_SLOT["WITHIN_SCREEN"],
            "raw_7887dd4_status": "WITHIN_SCREEN",
            "reason": "Deeply self-interaction quenched below 0.05 * f_CD_min across all BHs.",
            "sensitivity_followup_required": False,
        }

    if disjoint_stellar and f_hi < smbh_f_floor:
        return {
            "status": RAW_7887DD4_TO_SLOT["WITHIN_SCREEN"],
            "raw_7887dd4_status": "WITHIN_SCREEN",
            "reason": "Below SMBH self-interaction threshold f_pert < 1e15 GeV and outside stellar band.",
            "sensitivity_followup_required": False,
        }

    if straddling_bhs:
        return {
            "status": RAW_7887DD4_TO_SLOT["OPEN"],
            "raw_7887dd4_status": "OPEN",
            "reason": f"Interval overlaps or straddles conservative m=1 boundary for {straddling_bhs}.",
            "straddling_bhs": straddling_bhs,
            "sensitivity_followup_required": False,
        }

    in_smbh_band = (
        exact_in_smbh_band
        if exact_in_smbh_band is not None
        else (m_lo >= smbh_lo and m_hi <= smbh_hi and f_lo >= smbh_f_floor)
    )
    if in_smbh_band:
        return {
            "status": RAW_7887DD4_TO_SLOT["FLAGGED_SENSITIVITY"],
            "raw_7887dd4_status": "FLAGGED_SENSITIVITY",
            "reason": "Lies in SMBH sensitivity band with f_pert >= 1e15 GeV (not a Day-0 exclusion).",
            "sensitivity_followup_required": True,
        }

    if extended_m_bhs:
        return {
            "status": RAW_7887DD4_TO_SLOT["FLAGGED_SENSITIVITY"],
            "raw_7887dd4_status": "FLAGGED_SENSITIVITY",
            "reason": f"Lies in extended m>=2 regime (0.15 < alpha <= 0.66) for {extended_m_bhs}.",
            "extended_bhs": extended_m_bhs,
            "sensitivity_followup_required": True,
        }

    return {
        "status": RAW_7887DD4_TO_SLOT["OPEN"],
        "raw_7887dd4_status": "OPEN",
        "reason": "Straddles sensitivity band boundary or intermediate quenching margin.",
        "sensitivity_followup_required": False,
    }


def classify_axiverse_bhsr(
    m_a_lo_eV: Any = None,
    m_a_hi_eV: Any = None,
    f_pert_lo_GeV: Any = None,
    f_pert_hi_GeV: Any = None,
    scope_verified: Any = False,
    *,
    tau_a: Any = None,
    instanton_prefactor_GeV: Any = None,
    strict_decimal: bool = False,
) -> dict[str, Any]:
    """BHSR & instanton f_a filter with exact-Fraction direct evaluator & 64-digit outward 3-region log enclosure."""
    if type(strict_decimal) is not bool:
        raise TypeError(f"strict_decimal must be bool, got {type(strict_decimal).__name__}")
    if type(scope_verified) is not bool or scope_verified is not True:
        return {
            "status": "OPEN",
            "raw_7887dd4_status": "OPEN",
            "reason": "scope_verified_not_true",
            "sensitivity_followup_required": False,
        }

    allow_float = not strict_decimal
    uses_fraction = any(isinstance(v, Fraction) for v in (m_a_lo_eV, m_a_hi_eV, f_pert_lo_GeV, f_pert_hi_GeV))

    # Parse direct mass/f_pert bounds FIRST so reversed/non-positive edges are never dropped (#1539, #1569).
    if uses_fraction:
        m_bounds_q = _interval_lo_hi_rational(m_a_lo_eV, m_a_hi_eV, allow_float=allow_float, name="m_a_eV")
        f_bounds_q = _interval_lo_hi_rational(f_pert_lo_GeV, f_pert_hi_GeV, allow_float=allow_float, name="f_pert_GeV")
        if m_bounds_q is not None and f_bounds_q is not None:
            m_lo_q, m_hi_q = m_bounds_q
            f_lo_q, f_hi_q = f_bounds_q
            assert m_hi_q is not None and f_hi_q is not None
            if m_lo_q <= 0 or f_lo_q <= 0:
                raise ValueError(
                    f"BHSR m_a_eV and f_pert_GeV must be strictly positive: m=[{m_lo_q},{m_hi_q}], f=[{f_lo_q},{f_hi_q}]"
                )
            disjoint_region_q: str | None = None
            if m_hi_q < Fraction(BHSR_SMBH_LO_D):
                disjoint_region_q = "below_smbh_2p6e_21_eV"
            elif m_lo_q > Fraction(BHSR_SMBH_HI_D) and m_hi_q < Fraction(BHSR_STELLAR_LO_D):
                disjoint_region_q = "inter_band_gap_9p6e_17_to_1e_14_eV"
            elif m_lo_q > Fraction(BHSR_STELLAR_HI_D):
                disjoint_region_q = "above_stellar_1e_10_eV"
            if disjoint_region_q is not None:
                return {
                    "status": RAW_7887DD4_TO_SLOT["WITHIN_SCREEN"],
                    "raw_7887dd4_status": "WITHIN_SCREEN",
                    "reason": (
                        f"Exact rational mass interval certified wholly inside single disjoint region {disjoint_region_q} "
                        "outside both SMBH and stellar BHSR bands."
                    ),
                    "sensitivity_followup_required": False,
                    "exact_decimal_disjoint_certified": True,
                    "disjoint_region": disjoint_region_q,
                    "evaluation_method": "exact_rational_direct_bhsr_v1",
                }
            return _evaluate_bhsr_boxes_exact_rational(m_lo_q, m_hi_q, f_lo_q, f_hi_q)
    else:
        m_bounds_d = _interval_lo_hi_decimal(m_a_lo_eV, m_a_hi_eV, allow_float=allow_float, name="m_a_eV")
        f_bounds_d = _interval_lo_hi_decimal(f_pert_lo_GeV, f_pert_hi_GeV, allow_float=allow_float, name="f_pert_GeV")

        if m_bounds_d is not None and f_bounds_d is not None:
            m_lo_d, m_hi_d = m_bounds_d
            f_lo_d, f_hi_d = f_bounds_d
            assert m_hi_d is not None and f_hi_d is not None
            if m_lo_d <= Decimal(0) or f_lo_d <= Decimal(0):
                raise ValueError(
                    f"BHSR m_a_eV and f_pert_GeV must be strictly positive: m=[{m_lo_d},{m_hi_d}], f=[{f_lo_d},{f_hi_d}]"
                )

            # Single-region exact Decimal whole-box disjointness before rational conversion (#1522, #1555, #1575, #1586).
            disjoint_region: str | None = None
            if m_hi_d < BHSR_SMBH_LO_D:
                disjoint_region = "below_smbh_2p6e_21_eV"
            elif m_lo_d > BHSR_SMBH_HI_D and m_hi_d < BHSR_STELLAR_LO_D:
                disjoint_region = "inter_band_gap_9p6e_17_to_1e_14_eV"
            elif m_lo_d > BHSR_STELLAR_HI_D:
                disjoint_region = "above_stellar_1e_10_eV"

            if disjoint_region is not None:
                return {
                    "status": RAW_7887DD4_TO_SLOT["WITHIN_SCREEN"],
                    "raw_7887dd4_status": "WITHIN_SCREEN",
                    "reason": (
                        f"Exact Decimal mass interval certified wholly inside single disjoint region {disjoint_region} "
                        "outside both SMBH and stellar BHSR bands."
                    ),
                    "sensitivity_followup_required": False,
                    "exact_decimal_disjoint_certified": True,
                    "disjoint_region": disjoint_region,
                    "evaluation_method": "exact_rational_direct_bhsr_v1",
                }

            if max(abs(x.adjusted()) for x in (m_lo_d, m_hi_d, f_lo_d, f_hi_d)) > 300:
                return {
                    "status": RAW_7887DD4_TO_SLOT["OPEN"],
                    "raw_7887dd4_status": "OPEN",
                    "reason": "Extreme exponent in direct BHSR evaluation outside exact rational exponent cap (fail-closed OPEN).",
                    "sensitivity_followup_required": False,
                    "evaluation_method": "exact_rational_direct_bhsr_v1",
                }

            return _evaluate_bhsr_boxes_exact_rational(
                Fraction(m_lo_d),
                Fraction(m_hi_d),
                Fraction(f_lo_d),
                Fraction(f_hi_d),
            )

    if tau_a is not None:
        if instanton_prefactor_GeV is None:
            return {
                "status": "OPEN",
                "raw_7887dd4_status": "OPEN",
                "reason": "geometry_only_tau_a_missing_instanton_prefactor",
                "sensitivity_followup_required": False,
            }
        tau_d = _parse_scalar_or_interval_decimal(tau_a, "bhsr.tau_a", positive=True, allow_float=allow_float)
        lam_d = _parse_scalar_or_interval_decimal(
            instanton_prefactor_GeV, "bhsr.instanton_prefactor_GeV", positive=True, allow_float=allow_float
        )
        if tau_d[0] < INV_PI_LO_64:
            raise ValueError(f"tau_a must be >= 1/pi for stretched monotonic map, got {tau_d[0]}")
        if tau_d[0] < INV_PI_HI_64:
            return {
                "status": RAW_7887DD4_TO_SLOT["OPEN"],
                "raw_7887dd4_status": "OPEN",
                "reason": "tau_a sits inside the 64-digit 1/pi uncertainty strip (fail-closed OPEN).",
                "sensitivity_followup_required": False,
            }

        try:
            ln_m_lo_lower, ln_m_hi_upper = _ln_bhsr_mass_enclosure_64(
                tau_d[0], tau_d[1], lam_d[0], lam_d[1]
            )
        except DecimalException:
            return {
                "status": RAW_7887DD4_TO_SLOT["OPEN"],
                "raw_7887dd4_status": "OPEN",
                "reason": "Extreme exponent or DecimalException in 64-digit log-space BHSR enclosure (fail-closed OPEN).",
                "sensitivity_followup_required": False,
            }

        log_disjoint_region: str | None = None
        if ln_m_hi_upper < _LN_LOW_LO:
            log_disjoint_region = "below_smbh_2p6e_21_eV"
        elif ln_m_lo_lower > _LN_GAP_LO_HI and ln_m_hi_upper < _LN_GAP_HI_LO:
            log_disjoint_region = "inter_band_gap_9p6e_17_to_1e_14_eV"
        elif ln_m_lo_lower > _LN_HIGH_HI:
            log_disjoint_region = "above_stellar_1e_10_eV"

        if log_disjoint_region is not None:
            return {
                "status": RAW_7887DD4_TO_SLOT["WITHIN_SCREEN"],
                "raw_7887dd4_status": "WITHIN_SCREEN",
                "reason": (
                    f"Mass interval certified wholly inside single disjoint region {log_disjoint_region} "
                    "in outward 64-digit log space without evaluating f_CD."
                ),
                "sensitivity_followup_required": False,
                "log_space_disjoint_certified": True,
                "disjoint_region": log_disjoint_region,
            }

        tau_iv = (float(tau_d[0]), float(tau_d[1]))
        lam_iv = (float(lam_d[0]), float(lam_d[1]))
        if not all(math.isfinite(v) for v in (*tau_iv, *lam_iv)) or tau_iv[0] < 1.0 / math.pi:
            return {
                "status": RAW_7887DD4_TO_SLOT["OPEN"],
                "raw_7887dd4_status": "OPEN",
                "reason": "Non-finite or binary64 1/pi boundary rounding in tau_a BHSR evaluation (fail-closed OPEN).",
                "sensitivity_followup_required": False,
            }
        (m_lo, m_hi), (f_lo, f_hi) = map_tau_to_axion_box(tau_iv, lam_iv)
        exact_disjoint_smbh = (ln_m_hi_upper < _LN_LOW_LO) or (ln_m_lo_lower > _LN_GAP_LO_HI)
        exact_disjoint_stellar = (ln_m_hi_upper < _LN_GAP_HI_LO) or (ln_m_lo_lower > _LN_HIGH_HI)
        return _evaluate_bhsr_boxes(
            m_lo,
            m_hi,
            f_lo,
            f_hi,
            exact_disjoint_smbh=exact_disjoint_smbh,
            exact_disjoint_stellar=exact_disjoint_stellar,
        )

    return {
        "status": "OPEN",
        "raw_7887dd4_status": "OPEN",
        "reason": "missing_mass_or_decay_constant_interval",
        "sensitivity_followup_required": False,
    }


def classify_axiverse_qcd_axion(
    cfg: Mapping[str, Any],
    *,
    strict_decimal: bool = False,
) -> dict[str, Any]:
    """Evaluate 7887dd4 QCD axion KSVZ NS-cooling (<=16 meV), exact ADMX DFSZ, and DMRadio-GUT tag."""
    if type(strict_decimal) is not bool:
        raise TypeError("strict_decimal must be bool")
    applicable = cfg.get("applicable", True)
    if type(applicable) is not bool:
        raise TypeError("qcd_axion.applicable must be bool")
    if not applicable:
        return {
            "status": "NOT_APPLICABLE",
            "raw_7887dd4_status": "NOT_APPLICABLE",
            "reason": "QCD axion corridor marked not applicable.",
            "dmradio_gut_target": False,
            "evaluation_method": "exact_fraction_qcd_axion_v1",
        }
    scope_verified = cfg.get("scope_verified")
    if type(scope_verified) is not bool or scope_verified is not True or cfg.get("f_a_GeV") is None:
        return {
            "status": "OPEN",
            "raw_7887dd4_status": "OPEN",
            "reason": "Missing f_a_GeV or unverified QCD coupling scope.",
            "dmradio_gut_target": False,
            "evaluation_method": "exact_fraction_qcd_axion_v1",
        }

    allow_float = not strict_decimal
    f_lo_d, f_hi_d = _parse_scalar_or_interval_decimal(
        cfg["f_a_GeV"], "qcd_axion.f_a_GeV", positive=True, allow_float=allow_float
    )
    model_class = cfg.get("model_class", "")
    qcd = AXIVERSE_7887DD4_QCD

    m_base_u = Fraction(str(qcd["m_a_at_1e12_GeV_uEV"]))
    m_sig_u = Fraction(str(qcd["m_a_sigma_total_uEV"]))
    scale_1e12 = Fraction(10**12)
    f_lo_q = Fraction(f_lo_d)
    f_hi_q = Fraction(f_hi_d)

    m_lo_u = (m_base_u - m_sig_u) * scale_1e12 / f_hi_q
    m_hi_u = (m_base_u + m_sig_u) * scale_1e12 / f_lo_q
    m_lo_eV = float(m_lo_u * Fraction(1, 10**6))
    m_hi_eV = float(m_hi_u * Fraction(1, 10**6))

    # DMRadio band [0.4, 120.0] neV = [0.0004, 0.12] ueV
    dm_lo_u = Fraction(str(qcd["dmradio_gut_forecast_band_neV"][0])) / Fraction(1000)
    dm_hi_u = Fraction(str(qcd["dmradio_gut_forecast_band_neV"][1])) / Fraction(1000)
    dmradio_target = not (m_hi_u < dm_lo_u or m_lo_u > dm_hi_u)

    ksvz_limit_u = Fraction(str(qcd["ksvz_m_a_upper_95_meV"])) * Fraction(1000)
    admx_lo_u = Fraction(str(qcd["admx_dfsz_current_band_uEV"][0]))
    admx_hi_u = Fraction(str(qcd["admx_dfsz_current_band_uEV"][1]))

    if model_class == "KSVZ":
        if m_lo_u > ksvz_limit_u:
            raw = "EXCLUDED_95"
            reason = "KSVZ QCD axion m_a_min exceeds 16 meV isolated NS cooling 95% bound."
        elif m_hi_u < ksvz_limit_u:
            raw = "WITHIN_SCREEN"
            reason = "KSVZ QCD axion m_a_max lies strictly below 16 meV NS cooling 95% bound."
        else:
            raw = "OPEN"
            reason = "KSVZ QCD axion mass interval straddles 16 meV NS cooling threshold."
        return {
            "status": RAW_7887DD4_TO_SLOT[raw],
            "raw_7887dd4_status": raw,
            "reason": reason,
            "m_a_eV_box": [m_lo_eV, m_hi_eV],
            "dmradio_gut_target": dmradio_target,
            "evaluation_method": "exact_fraction_qcd_axion_v1",
        }

    if model_class == "DFSZ":
        dm_frac = cfg.get("local_dm_fraction")
        dfsz_app = cfg.get("admx_dfsz_applicable", True)
        if dm_frac is not None and dfsz_app is True:
            frac_lo_d, frac_hi_d = _parse_scalar_or_interval_decimal(
                dm_frac, "qcd_axion.local_dm_fraction", positive=False, allow_float=allow_float
            )
            if frac_lo_d == Decimal(1) and frac_hi_d == Decimal(1) and m_lo_u >= admx_lo_u and m_hi_u <= admx_hi_u:
                return {
                    "status": RAW_7887DD4_TO_SLOT["EXCLUDED_95"],
                    "raw_7887dd4_status": "EXCLUDED_95",
                    "reason": "DFSZ 100% DM lies inside ADMX narrow haloscope band [2.66, 3.31] ueV.",
                    "m_a_eV_box": [m_lo_eV, m_hi_eV],
                    "dmradio_gut_target": dmradio_target,
                    "evaluation_method": "exact_fraction_qcd_axion_v1",
                }
        return {
            "status": RAW_7887DD4_TO_SLOT["OPEN"],
            "raw_7887dd4_status": "OPEN",
            "reason": "DFSZ cooling bound outside KSVZ-only 16 meV scope; explicit DFSZ cooling likelihood or exact 100% DM inside ADMX required.",
            "m_a_eV_box": [m_lo_eV, m_hi_eV],
            "dmradio_gut_target": dmradio_target,
            "evaluation_method": "exact_fraction_qcd_axion_v1",
        }

    return {
        "status": RAW_7887DD4_TO_SLOT["OPEN"],
        "raw_7887dd4_status": "OPEN",
        "reason": f"Unsupported or unspecified QCD axion model_class {model_class!r}.",
        "m_a_eV_box": [m_lo_eV, m_hi_eV],
        "dmradio_gut_target": dmradio_target,
        "evaluation_method": "exact_fraction_qcd_axion_v1",
    }


def classify_axiverse_ula(
    cfg: Mapping[str, Any],
    *,
    strict_decimal: bool = False,
) -> dict[str, Any]:
    """Evaluate 7887dd4 ULA CMB+LSS corridor with exact Decimal Table 2 membership and ceilings."""
    if type(strict_decimal) is not bool:
        raise TypeError("strict_decimal must be bool")
    applicable = cfg.get("applicable", True)
    if type(applicable) is not bool:
        raise TypeError("ula.applicable must be bool")
    if not applicable:
        return {
            "status": "NOT_APPLICABLE",
            "raw_7887dd4_status": "NOT_APPLICABLE",
            "reason": "ULA corridor marked not applicable.",
            "evaluation_method": "exact_decimal_ula_table2_v1",
        }
    scope_verified = cfg.get("scope_verified")
    if (
        type(scope_verified) is not bool
        or scope_verified is not True
        or cfg.get("omega_a_h2") is None
        or cfg.get("m_a_eV") is None
    ):
        return {
            "status": "OPEN",
            "raw_7887dd4_status": "OPEN",
            "reason": "Missing m_a_eV, omega_a_h2, or scope_verified.",
            "evaluation_method": "exact_decimal_ula_table2_v1",
        }

    allow_float = not strict_decimal
    m_lo_d, m_hi_d = _parse_scalar_or_interval_decimal(
        cfg["m_a_eV"], "ula.m_a_eV", positive=True, allow_float=allow_float
    )
    om_lo_d, om_hi_d = _parse_scalar_or_interval_decimal(
        cfg["omega_a_h2"], "ula.omega_a_h2", positive=False, allow_float=allow_float
    )

    if m_lo_d != m_hi_d:
        return {
            "status": "OPEN",
            "raw_7887dd4_status": "OPEN",
            "reason": "ULA mass interval is non-degenerate; Rogers et al. Table 2 has no verified interpolation rule.",
            "evaluation_method": "exact_decimal_ula_table2_v1",
        }

    matched_idx = None
    for idx, mass_tab_d in enumerate(AXIVERSE_7887DD4_ULA_MASSES_D):
        if m_lo_d == mass_tab_d:
            matched_idx = idx
            break

    if matched_idx is None:
        return {
            "status": "OPEN",
            "raw_7887dd4_status": "OPEN",
            "reason": "ULA mass lies outside exact Rogers et al. Table 2 grid (no unverified interpolation).",
            "evaluation_method": "exact_decimal_ula_table2_v1",
        }

    limit_d = AXIVERSE_7887DD4_ULA_LIMITS_D[matched_idx]
    caveat_1e26 = AXIVERSE_7887DD4_ULA_MASSES_D[matched_idx] == Decimal("1e-26")
    if om_lo_d > limit_d:
        raw = "EXCLUDED_95"
        reason = f"Omega_a h^2 lower bound {om_lo_d} exceeds Planck+BOSS 95% ceiling {limit_d}."
    elif om_hi_d < limit_d:
        raw = "WITHIN_SCREEN"
        reason = f"Omega_a h^2 upper bound {om_hi_d} is below Planck+BOSS 95% ceiling {limit_d}."
    else:
        raw = "OPEN"
        reason = f"Omega_a h^2 interval straddles Planck+BOSS 95% ceiling {limit_d}."
    return {
        "status": RAW_7887DD4_TO_SLOT[raw],
        "raw_7887dd4_status": raw,
        "reason": reason,
        "boss_caveat_1e26": caveat_1e26,
        "evaluation_method": "exact_decimal_ula_table2_v1",
    }


def _parse_scalar_or_interval_rational_or_decimal(
    val: Any,
    name: str,
    *,
    positive: bool = True,
    allow_float: bool = True,
) -> tuple[Fraction | Decimal, Fraction | Decimal]:
    if isinstance(val, Fraction) or (
        isinstance(val, (list, tuple)) and any(isinstance(x, Fraction) for x in val)
    ):
        if isinstance(val, (list, tuple)):
            if len(val) != 2:
                raise ValueError(f"{name} interval must have length 2, got {len(val)}")
            lo = _finite_exact_rational(val[0], f"{name}[0]", allow_float=allow_float)
            hi = _finite_exact_rational(val[1], f"{name}[1]", allow_float=allow_float)
        else:
            lo = _finite_exact_rational(val, name, allow_float=allow_float)
            hi = lo
        if positive and lo <= 0:
            raise ValueError(f"{name} must be strictly positive, got {lo}")
        if not positive and lo < 0:
            raise ValueError(f"{name} must be non-negative, got {lo}")
        if lo > hi:
            raise ValueError(f"{name} lower bound {lo} exceeds upper bound {hi}")
        return (lo, hi)
    return _parse_scalar_or_interval_decimal(val, name, positive=positive, allow_float=allow_float)


def reduce_axiverse_sub_verdicts_d3_25(sub_verdicts: Mapping[str, str]) -> dict[str, Any]:
    """Reduce 7887dd4 sub-verdicts under operator q4 D3-25 while preserving raw overall parity."""
    if not isinstance(sub_verdicts, Mapping):
        raise TypeError("sub_verdicts must be Mapping")
    if set(sub_verdicts.keys()) != ESCHEMA_AXIVERSE_SUBCORRIDOR_KEYS:
        raise ValueError(
            f"sub_verdicts keys must be {sorted(ESCHEMA_AXIVERSE_SUBCORRIDOR_KEYS)!r}, got {sorted(sub_verdicts.keys())!r}"
        )
    for key, grade in sub_verdicts.items():
        if type(grade) is not str or grade not in VALID_7887DD4_SUB_VERDICTS:
            raise ValueError(f"Invalid sub-corridor grade {grade!r} for {key!r}")

    grades = list(sub_verdicts.values())
    applicable = [g for g in grades if g != "NOT_APPLICABLE"]
    if "EXCLUDED_95" in grades:
        raw_overall = "EXCLUDED"
    elif "OPEN" in grades or not applicable:
        raw_overall = "OPEN"
    elif "FLAGGED_SENSITIVITY" in applicable:
        raw_overall = "FLAGGED_FOR_FOLLOWUP"
    elif all(g == "WITHIN_SCREEN" for g in applicable):
        raw_overall = "SURVIVES_DAY0"
    else:
        raw_overall = "OPEN"

    has_na = "NOT_APPLICABLE" in grades
    if raw_overall == "SURVIVES_DAY0" and has_na:
        slot_status = "UNRESOLVED"
        d3_25_na_downgraded = True
    else:
        slot_status = RAW_7887DD4_OVERALL_TO_SLOT[raw_overall]
        d3_25_na_downgraded = False

    if slot_status == "EXCLUDED":
        e_schema_status = "incompatible"
    elif slot_status == "COMPATIBLE":
        e_schema_status = "compatible"
    else:
        e_schema_status = "unresolved"

    return {
        "status": slot_status,
        "raw_7887dd4_overall_status": raw_overall,
        "e_schema_status": e_schema_status,
        "d3_25_na_downgraded": d3_25_na_downgraded,
        "slot_policy": AXIVERSE_SLOT_POLICY_AMD10,
    }


def evaluate_axiverse_7887dd4_bundle(
    candidate: Mapping[str, Any],
    *,
    strict_decimal: bool = False,
) -> dict[str, Any]:
    """Evaluate full 7887dd4 (BHSR + QCD cooling + ULA) bundle and reduce with q4 D3-25."""
    if type(strict_decimal) is not bool:
        raise TypeError("strict_decimal must be bool")
    if not isinstance(candidate, Mapping):
        raise TypeError("candidate must be Mapping")
    allow_float = not strict_decimal

    bhsr_cfg = candidate.get("bhsr", {"applicable": False})
    if not isinstance(bhsr_cfg, Mapping):
        raise TypeError("bhsr must be Mapping")
    bhsr_app = bhsr_cfg.get("applicable", True)
    if type(bhsr_app) is not bool:
        raise TypeError("bhsr.applicable must be bool")
    if not bhsr_app:
        bhsr_res: dict[str, Any] = {
            "status": "NOT_APPLICABLE",
            "raw_7887dd4_status": "NOT_APPLICABLE",
            "reason": "BHSR marked not applicable.",
            "sensitivity_followup_required": False,
        }
    else:
        m_raw = bhsr_cfg.get("m_a_eV")
        f_raw = bhsr_cfg.get("f_pert_GeV")
        m_lo, m_hi = (
            _parse_scalar_or_interval_rational_or_decimal(
                m_raw, "bhsr.m_a_eV", positive=True, allow_float=allow_float
            )
            if m_raw is not None
            else (None, None)
        )
        f_lo, f_hi = (
            _parse_scalar_or_interval_rational_or_decimal(
                f_raw, "bhsr.f_pert_GeV", positive=True, allow_float=allow_float
            )
            if f_raw is not None
            else (None, None)
        )
        bhsr_res = classify_axiverse_bhsr(
            m_lo,
            m_hi,
            f_lo,
            f_hi,
            bhsr_cfg.get("scope_verified", False),
            tau_a=bhsr_cfg.get("tau_a"),
            instanton_prefactor_GeV=bhsr_cfg.get("instanton_prefactor_GeV"),
            strict_decimal=strict_decimal,
        )

    qcd_cfg = candidate.get("qcd_axion", {"applicable": False})
    if not isinstance(qcd_cfg, Mapping):
        raise TypeError("qcd_axion must be Mapping")
    ula_cfg = candidate.get("ula", {"applicable": False})
    if not isinstance(ula_cfg, Mapping):
        raise TypeError("ula must be Mapping")

    qcd_res = classify_axiverse_qcd_axion(qcd_cfg, strict_decimal=strict_decimal)
    ula_res = classify_axiverse_ula(ula_cfg, strict_decimal=strict_decimal)

    sub_verdicts = {
        "bhsr": bhsr_res["raw_7887dd4_status"],
        "qcd_cooling": qcd_res["raw_7887dd4_status"],
        "ula_structure": ula_res["raw_7887dd4_status"],
    }
    reduced = reduce_axiverse_sub_verdicts_d3_25(sub_verdicts)

    explicit_all_three_applicable = (
        isinstance(candidate.get("bhsr"), Mapping)
        and candidate["bhsr"].get("applicable") is True
        and isinstance(candidate.get("qcd_axion"), Mapping)
        and candidate["qcd_axion"].get("applicable") is True
        and isinstance(candidate.get("ula"), Mapping)
        and candidate["ula"].get("applicable") is True
    )
    slot_status = reduced["status"]
    e_schema_status = reduced["e_schema_status"]
    missing_explicit_applicable_downgraded = False
    if slot_status == "COMPATIBLE" and not explicit_all_three_applicable:
        slot_status = "UNRESOLVED"
        e_schema_status = "unresolved"
        missing_explicit_applicable_downgraded = True

    return {
        "status": slot_status,
        "raw_7887dd4_overall_status": reduced["raw_7887dd4_overall_status"],
        "e_schema_status": e_schema_status,
        "d3_25_na_downgraded": reduced["d3_25_na_downgraded"],
        "missing_explicit_applicable_downgraded": missing_explicit_applicable_downgraded,
        "slot_policy": reduced["slot_policy"],
        "q4_d3_25_adopted": True,
        "sub_verdicts": sub_verdicts,
        "bhsr": bhsr_res,
        "qcd_cooling": qcd_res,
        "ula_structure": ula_res,
        "dmradio_gut_target": bool(qcd_res.get("dmradio_gut_target", False)),
    }


def _canonical_eschema_parameter_value(value: Any) -> Any:
    """Encode JSON parameters with exact decimal numbers and type tags matching E-Schema 4986069a."""
    if value is None:
        return ["null"]
    if isinstance(value, bool):
        return ["boolean", value]
    if isinstance(value, str):
        return ["string", value]
    if isinstance(value, (int, float, Decimal)):
        number = value if isinstance(value, Decimal) else Decimal(str(value))
        if not number.is_finite():
            raise ValueError("parameter digest cannot contain non-finite numbers")
        sign, digits, exponent = number.as_tuple()
        digits_list = list(digits)
        if not any(digits_list):
            return ["number", 0, "0", 0]
        while digits_list[-1] == 0:
            digits_list.pop()
            exponent += 1
        return ["number", sign, "".join(str(digit) for digit in digits_list), exponent]
    if isinstance(value, list):
        return ["array", [_canonical_eschema_parameter_value(item) for item in value]]
    if isinstance(value, Mapping) and all(isinstance(key, str) for key in value):
        return [
            "object",
            [[key, _canonical_eschema_parameter_value(value[key])] for key in sorted(value)],
        ]
    raise ValueError(f"unsupported value in candidate parameters: {type(value).__name__}")


def compute_eschema_parameter_digest(parameters: Mapping[str, Any]) -> str:
    """Compute SHA-256 of versioned tagged JSON candidate parameters matching E-Schema 4986069a."""
    if not isinstance(parameters, Mapping):
        raise TypeError("candidate parameters must be Mapping")
    canonical = [ESCHEMA_PARAMETER_DIGEST_ALGORITHM, _canonical_eschema_parameter_value(parameters)]
    payload = json.dumps(canonical, ensure_ascii=True, separators=(",", ":"))
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def _project_eschema_numeric_or_interval(
    value: Any,
    *,
    positive: bool,
    allow_pair_list: bool = True,
    min_value: Decimal | None = None,
) -> Any:
    """Project valid E-Schema scalar/pair/{'lower','upper'} inputs; else fail closed to None (OPEN)."""
    if value is None or isinstance(value, bool):
        return None
    if isinstance(value, Mapping):
        if set(value.keys()) != {"lower", "upper"}:
            return None
        endpoints = (value["lower"], value["upper"])
    elif isinstance(value, (list, tuple)):
        if not allow_pair_list or len(value) != 2:
            return None
        endpoints = (value[0], value[1])
    elif isinstance(value, (int, float, Decimal)):
        try:
            d = value if isinstance(value, Decimal) else Decimal(str(value))
        except DecimalException:
            return None
        if not d.is_finite():
            return None
        if (positive and d <= Decimal(0)) or (not positive and d < Decimal(0)):
            return None
        if min_value is not None and d < min_value:
            return None
        return value
    else:
        return None

    lo, hi = endpoints
    if (
        lo is None
        or hi is None
        or isinstance(lo, bool)
        or isinstance(hi, bool)
        or not isinstance(lo, (int, float, Decimal))
        or not isinstance(hi, (int, float, Decimal))
    ):
        return None
    try:
        lo_d = lo if isinstance(lo, Decimal) else Decimal(str(lo))
        hi_d = hi if isinstance(hi, Decimal) else Decimal(str(hi))
    except DecimalException:
        return None
    if not lo_d.is_finite() or not hi_d.is_finite() or lo_d > hi_d:
        return None
    if (positive and lo_d <= Decimal(0)) or (not positive and lo_d < Decimal(0)):
        return None
    if min_value is not None and lo_d < min_value:
        return None
    return [lo, hi]


def _normalize_strict_axiverse_subcorridor(
    sub_id: str,
    raw_sub: Any,
    axiverse_scope_verified: bool,
    *,
    namespace: str = "e_matrix",
) -> dict[str, Any]:
    """Validate and normalize one subcorridor dict under AMD-10 Tier 1 and Tier 2 rules."""
    if not isinstance(raw_sub, Mapping):
        raise TypeError(f"{sub_id} subcorridor must be Mapping")
    if "applicable" not in raw_sub:
        raise ValueError(f"{sub_id}.applicable is required")
    applicable = raw_sub["applicable"]
    if type(applicable) is not bool:
        raise TypeError(f"{sub_id}.applicable must be strict bool, got {type(applicable).__name__}")

    if applicable is False:
        unexpected = set(raw_sub.keys()) - {"applicable", "status", "scope_reason"}
        if unexpected:
            raise ValueError(
                f"{sub_id}: non-applicable subcorridor cannot carry extra fields {sorted(unexpected)!r}"
            )
        reason = raw_sub.get("scope_reason")
        if not isinstance(reason, str) or not reason.strip():
            raise ValueError(f"{sub_id}: non-applicable subcorridor requires non-blank scope_reason")
        if raw_sub.get("status") != "NOT_APPLICABLE":
            raise ValueError(
                f"{sub_id}: non-applicable subcorridor requires status='NOT_APPLICABLE', got {raw_sub.get('status')!r}"
            )
        return {"applicable": False}

    translated = dict(raw_sub)
    if namespace == "e_schema":
        if sub_id == "bhsr":
            route = translated.get("route")
            if route == "direct":
                translated.pop("tau_a", None)
                translated.pop("instanton_prefactor_GeV", None)
            elif route == "iib_instanton":
                translated.pop("m_a_eV", None)
                translated.pop("f_pert_GeV", None)
            else:
                translated.pop("m_a_eV", None)
                translated.pop("f_pert_GeV", None)
                translated.pop("tau_a", None)
                translated.pop("instanton_prefactor_GeV", None)
        for field in ESCHEMA_AXIVERSE_NUMERIC_INTERVAL_FIELDS:
            if field in translated:
                translated[field] = _project_eschema_numeric_or_interval(
                    translated[field],
                    positive=(field not in ESCHEMA_AXIVERSE_NONNEGATIVE_INTERVAL_FIELDS),
                    allow_pair_list=((sub_id, field) not in ESCHEMA_NUMERIC_INTERVAL_ONLY_FIELDS),
                    min_value=(ESCHEMA_TAU_A_MIN_D if (sub_id == "bhsr" and field == "tau_a") else None),
                )

    if "scope_verified" in raw_sub:
        local_sv = raw_sub["scope_verified"]
        if type(local_sv) is not bool:
            raise TypeError(f"{sub_id}.scope_verified must be strict bool, got {type(local_sv).__name__}")
        translated["scope_verified"] = (axiverse_scope_verified is True) and (local_sv is True)
    else:
        translated["scope_verified"] = axiverse_scope_verified is True

    if sub_id == "qcd_axion":
        if "model_class" in translated:
            raise ValueError(
                "qcd_axion: strict AMD-10 intake requires 'qcd_model_class' rather than internal 'model_class'"
            )
        if "qcd_model_class" not in translated:
            raise ValueError("qcd_axion.qcd_model_class is required for applicable QCD subcorridor")
        mc = translated.pop("qcd_model_class")
        if type(mc) is not str:
            raise TypeError(f"qcd_axion.qcd_model_class must be str, got {type(mc).__name__}")
        if mc not in {"KSVZ", "DFSZ"}:
            raise ValueError(f"qcd_axion.qcd_model_class must be exact 'KSVZ' or 'DFSZ', got {mc!r}")
        translated["model_class"] = mc

        if "admx_dfsz_applicable" in translated:
            admx_val = translated["admx_dfsz_applicable"]
            if type(admx_val) is not bool:
                raise TypeError(
                    f"{mc} qcd_axion.admx_dfsz_applicable must be strict bool when present, got {type(admx_val).__name__}"
                )
            if mc == "KSVZ" and admx_val is True:
                raise ValueError("KSVZ qcd_axion forbids admx_dfsz_applicable=True")
        elif mc == "DFSZ":
            # Omitted admx_dfsz_applicable on DFSZ defaults strictly to False (fail-closed OPEN).
            translated["admx_dfsz_applicable"] = False

    return translated


def evaluate_axiverse_strict_bundle(
    payload: Mapping[str, Any],
    *,
    namespace: str = "e_matrix",
    strict_decimal: bool = False,
) -> dict[str, Any]:
    """Enforce AMD-10 Tier 1 (i)-(v) and Tier 2 pre-dispatch guards across E-Matrix or E-Schema keys."""
    if type(strict_decimal) is not bool:
        raise TypeError("strict_decimal must be bool")
    if namespace not in {"e_matrix", "e_schema"}:
        raise ValueError(f"namespace must be 'e_matrix' or 'e_schema', got {namespace!r}")
    if not isinstance(payload, Mapping):
        raise TypeError("payload must be Mapping")

    unexpected_top = set(payload.keys()) - {"axiverse_scope_verified", "axiverse_subcorridors"}
    if unexpected_top:
        raise ValueError(f"Unexpected top-level axiverse bundle keys: {sorted(unexpected_top)!r}")

    if "axiverse_scope_verified" not in payload:
        raise ValueError("axiverse_scope_verified is required")
    scope_verified = payload["axiverse_scope_verified"]
    if type(scope_verified) is not bool:
        raise TypeError(
            f"axiverse_scope_verified must be strict bool, got {type(scope_verified).__name__}"
        )

    if "axiverse_subcorridors" not in payload:
        raise ValueError("axiverse_subcorridors is required")
    subcorridors = payload["axiverse_subcorridors"]
    if not isinstance(subcorridors, Mapping):
        raise TypeError("axiverse_subcorridors must be Mapping")

    expected_keys = (
        EMATRIX_AXIVERSE_SUBCORRIDOR_KEYS if namespace == "e_matrix" else ESCHEMA_AXIVERSE_SUBCORRIDOR_KEYS
    )
    if set(subcorridors.keys()) != expected_keys:
        raise ValueError(
            f"axiverse_subcorridors for namespace={namespace!r} must have exact keys "
            f"{sorted(expected_keys)!r}, got {sorted(subcorridors.keys())!r}"
        )

    raw_bhsr = subcorridors["bhsr"]
    raw_qcd = subcorridors["qcd_axion"] if namespace == "e_matrix" else subcorridors["qcd_cooling"]
    raw_ula = subcorridors["ula"] if namespace == "e_matrix" else subcorridors["ula_structure"]

    translated = {
        "bhsr": _normalize_strict_axiverse_subcorridor("bhsr", raw_bhsr, scope_verified, namespace=namespace),
        "qcd_axion": _normalize_strict_axiverse_subcorridor("qcd_axion", raw_qcd, scope_verified, namespace=namespace),
        "ula": _normalize_strict_axiverse_subcorridor("ula", raw_ula, scope_verified, namespace=namespace),
    }
    res = evaluate_axiverse_7887dd4_bundle(translated, strict_decimal=strict_decimal)
    if (
        namespace == "e_schema"
        and isinstance(raw_bhsr, Mapping)
        and raw_bhsr.get("applicable") is True
        and raw_bhsr.get("route") == "iib_instanton"
        and res["sub_verdicts"]["bhsr"] in {"EXCLUDED_95", "WITHIN_SCREEN"}
    ):
        res["sub_verdicts"]["bhsr"] = "OPEN"
        res["bhsr"] = {
            **res["bhsr"],
            "status": "OPEN",
            "raw_7887dd4_status": "OPEN",
            "eschema_iib_instanton_capped_open": True,
        }
        reduced = reduce_axiverse_sub_verdicts_d3_25(res["sub_verdicts"])
        res["status"] = reduced["status"]
        res["raw_7887dd4_overall_status"] = reduced["raw_7887dd4_overall_status"]
        res["e_schema_status"] = reduced["e_schema_status"]
        res["d3_25_na_downgraded"] = reduced["d3_25_na_downgraded"]
    res["intake_policy"] = "AMD-10_STRICT_WRAPPER_V1"
    res["input_namespace"] = namespace
    res["axiverse_scope_verified"] = scope_verified
    res["bundle_dispatched"] = True
    return res


def _eschema_numeric_interval(value: Any) -> tuple[Decimal, Decimal] | None:
    """Parse E-Schema scalar or {'lower','upper'} dict strictly (rejecting Python lists)."""
    if value is None or isinstance(value, bool):
        return None
    if isinstance(value, (int, float, Decimal)):
        try:
            d = value if isinstance(value, Decimal) else Decimal(str(value))
        except DecimalException:
            return None
        return (d, d) if d.is_finite() else None
    if isinstance(value, Mapping) and set(value.keys()) == {"lower", "upper"}:
        lo, hi = value["lower"], value["upper"]
        if (
            lo is None
            or hi is None
            or isinstance(lo, bool)
            or isinstance(hi, bool)
            or not isinstance(lo, (int, float, Decimal))
            or not isinstance(hi, (int, float, Decimal))
        ):
            return None
        try:
            lo_d = lo if isinstance(lo, Decimal) else Decimal(str(lo))
            hi_d = hi if isinstance(hi, Decimal) else Decimal(str(hi))
        except DecimalException:
            return None
        if not lo_d.is_finite() or not hi_d.is_finite() or lo_d > hi_d:
            return None
        return (lo_d, hi_d)
    return None


def _eschema_axiverse_inputs_complete(subcorridor_id: str, data: Mapping[str, Any]) -> bool:
    """Mirror E-Schema 4986069a _axiverse_inputs_complete for decisive subcorridor verdicts."""
    if subcorridor_id == "bhsr":
        route = data.get("route")
        if route == "iib_instanton":
            tau = _eschema_numeric_interval(data.get("tau_a"))
            lam = _eschema_numeric_interval(data.get("instanton_prefactor_GeV"))
            return (
                tau is not None
                and lam is not None
                and tau[0] >= ESCHEMA_TAU_A_MIN_D
                and lam[0] > Decimal(0)
            )
        if route == "direct":
            m_iv = _eschema_numeric_interval(data.get("m_a_eV"))
            f_iv = _eschema_numeric_interval(data.get("f_pert_GeV"))
            return (
                m_iv is not None
                and f_iv is not None
                and m_iv[0] > Decimal(0)
                and f_iv[0] > Decimal(0)
            )
        return False
    if subcorridor_id == "qcd_cooling":
        f_iv = _eschema_numeric_interval(data.get("f_a_GeV"))
        if f_iv is None or f_iv[0] <= Decimal(0):
            return False
        mc = data.get("qcd_model_class")
        if mc not in {"KSVZ", "DFSZ"}:
            return False
        admx = data.get("admx_dfsz_applicable", False)
        if type(admx) is not bool or (admx and mc != "DFSZ"):
            return False
        if admx:
            fr = _eschema_numeric_interval(data.get("local_dm_fraction"))
            return fr is not None and fr[0] == Decimal(1) and fr[1] == Decimal(1)
        if mc == "DFSZ":
            return False
        return True
    if subcorridor_id == "ula_structure":
        m_iv = _eschema_numeric_interval(data.get("m_a_eV"))
        o_iv = _eschema_numeric_interval(data.get("omega_a_h2"))
        if m_iv is None or o_iv is None or m_iv[0] != m_iv[1]:
            return False
        return m_iv[0] in AXIVERSE_7887DD4_ULA_MASSES_D and o_iv[0] >= Decimal(0)
    return False


def _is_candidate_axiverse_screen_record(record: Any) -> bool:
    """Return True if an E-Schema corridor evidence entry is a typed candidate axiverse screen."""
    return isinstance(record, Mapping) and (
        record.get("kind") == "candidate_axiverse_screen"
        or isinstance(record.get("candidate_axiverse_screen"), Mapping)
    )


def _is_exact_bhsr_evidence_record(record: Any) -> bool:
    """Return True if a candidate axiverse screen entry claims the exact rational direct BHSR method."""
    typed = record.get("candidate_axiverse_screen") if isinstance(record, Mapping) else None
    return isinstance(typed, Mapping) and (
        typed.get("evaluation_method") == ESCHEMA_EXACT_RATIONAL_DIRECT_BHSR_METHOD
        or "exact_excluding_bhs" in typed
    )


def _typed_field_matches(actual: Any, expected: Any) -> bool:
    """Strict equality helper that never equates bools with ints inside typed evidence checks."""
    if type(expected) is bool:
        return actual is expected
    return type(actual) is not bool and actual == expected


def _validate_eschema_axiverse_assessment(
    candidate: Mapping[str, Any],
    check: Mapping[str, Any],
    bundle_res: Mapping[str, Any],
    source_by_id: Mapping[str, Mapping[str, Any]],
    *,
    reject_decisive_on_unknown: bool = False,
) -> None:
    """Validate pinned E-Schema owner assessment binding, check linkage, and per-subcorridor typed screen evidence."""
    check_assessment = check.get("axiverse_assessment")
    if not isinstance(check_assessment, Mapping):
        raise ValueError(
            "axiverse_fa_and_superradiance: triggered current_exclusion check requires the pinned owner assessment record"
        )
    params = candidate.get("parameters", {})
    if not isinstance(params, Mapping):
        raise TypeError("candidate.parameters must be Mapping")

    try:
        digest = compute_eschema_parameter_digest(params)
    except (ValueError, TypeError) as exc:
        raise ValueError("axiverse_fa_and_superradiance: candidate parameters cannot be canonically hashed") from exc

    for key, expected_val in ESCHEMA_AXIVERSE_OWNER_REFERENCE.items():
        actual_val = check_assessment.get(key)
        if type(actual_val) is not str or actual_val != expected_val:
            raise ValueError(f"axiverse_fa_and_superradiance: owner assessment {key} does not match pinned reference")

    candidate_id = candidate.get("candidate_id")
    cand_digest = candidate.get("parameter_set_sha256")
    if (
        not isinstance(candidate_id, str)
        or not candidate_id.strip()
        or check_assessment.get("candidate_id") != candidate_id
        or not isinstance(cand_digest, str)
        or cand_digest != digest
        or check_assessment.get("parameter_set_sha256") != digest
        or check_assessment.get("scope_verified") is not params.get("axiverse_scope_verified")
    ):
        raise ValueError(
            "axiverse_fa_and_superradiance: owner assessment is not bound to the verified candidate parameter set"
        )

    bundle_e_schema_status = bundle_res["e_schema_status"]
    if reject_decisive_on_unknown and bundle_e_schema_status != "unresolved":
        raise ValueError(
            "axiverse_fa_and_superradiance: unknown applicability with triggered current_exclusion check "
            f"cannot mask decisive bundle verdict {bundle_e_schema_status!r}"
        )

    subcorridors = params.get("axiverse_subcorridors")
    if not isinstance(subcorridors, Mapping) or set(subcorridors.keys()) != ESCHEMA_AXIVERSE_SUBCORRIDOR_KEYS:
        raise ValueError("axiverse_fa_and_superradiance: decisive status requires all three owner subcorridor records")

    check_evidence_ids = check.get("evidence_ids", [])
    linked_screen_ids = [
        eid
        for eid in check_evidence_ids
        if isinstance(eid, str) and eid in source_by_id and _is_candidate_axiverse_screen_record(source_by_id[eid])
    ]
    linked_exact_bhsr_ids: list[str] = []
    for linked_id in linked_screen_ids:
        linked_record = source_by_id[linked_id]
        linked_typed = linked_record.get("candidate_axiverse_screen")
        if not isinstance(linked_typed, Mapping):
            raise ValueError("axiverse_fa_and_superradiance: check-linked candidate screen lacks its typed payload")
        linked_sub_id = linked_typed.get("subcorridor_id")
        if type(linked_sub_id) is not str or linked_sub_id not in ESCHEMA_AXIVERSE_SUBCORRIDOR_KEYS:
            raise ValueError("axiverse_fa_and_superradiance: check-linked candidate screen has an invalid subcorridor_id")
        sub_rec = subcorridors.get(linked_sub_id)
        if not isinstance(sub_rec, Mapping) or sub_rec.get("evidence_id") != linked_id:
            raise ValueError(
                "axiverse_fa_and_superradiance: every check-linked candidate screen must match its subcorridor evidence_id"
            )
        if _is_exact_bhsr_evidence_record(linked_record):
            if linked_sub_id != "bhsr":
                raise ValueError("axiverse_fa_and_superradiance: exact BHSR evidence must identify the bhsr subcorridor")
            linked_exact_bhsr_ids.append(linked_id)

    for subcorridor_id in ("bhsr", "qcd_cooling", "ula_structure"):
        data = subcorridors[subcorridor_id]
        if data.get("applicable") is False:
            continue
        evaluation_method = data.get("evaluation_method")
        evidence_id = data.get("evidence_id")
        evidence = source_by_id.get(evidence_id) if isinstance(evidence_id, str) else None
        typed = evidence.get("candidate_axiverse_screen") if isinstance(evidence, Mapping) else None

        if subcorridor_id == "bhsr" and linked_exact_bhsr_ids and (
            evaluation_method != ESCHEMA_EXACT_RATIONAL_DIRECT_BHSR_METHOD
            or len(linked_exact_bhsr_ids) != 1
            or evidence_id != linked_exact_bhsr_ids[0]
        ):
            raise ValueError(
                "axiverse_fa_and_superradiance/bhsr: check-linked exact evidence must be named by the subcorridor record"
            )
        if "exact_excluding_bhs" in data and evaluation_method != ESCHEMA_EXACT_RATIONAL_DIRECT_BHSR_METHOD:
            raise ValueError(
                f"axiverse_fa_and_superradiance/{subcorridor_id}: exact witness list requires the exact rational method"
            )
        if isinstance(typed, Mapping):
            if "exact_excluding_bhs" in typed and evaluation_method != ESCHEMA_EXACT_RATIONAL_DIRECT_BHSR_METHOD:
                raise ValueError(
                    f"axiverse_fa_and_superradiance/{subcorridor_id}: typed exact witness list requires the exact rational method"
                )
            if "evaluation_method" in typed and typed.get("evaluation_method") != evaluation_method:
                raise ValueError(
                    f"axiverse_fa_and_superradiance/{subcorridor_id}: typed evidence method does not match candidate parameters"
                )
            if (
                evaluation_method == ESCHEMA_EXACT_RATIONAL_DIRECT_BHSR_METHOD
                and "exact_excluding_bhs" in typed
                and typed.get("exact_excluding_bhs") != data.get("exact_excluding_bhs")
            ):
                raise ValueError(
                    f"axiverse_fa_and_superradiance/{subcorridor_id}: typed exact witness list does not match candidate parameters"
                )
        if evaluation_method is not None and (
            type(evaluation_method) is not str
            or evaluation_method != ESCHEMA_EXACT_RATIONAL_DIRECT_BHSR_METHOD
        ):
            raise ValueError(f"axiverse_fa_and_superradiance/{subcorridor_id}: unsupported evaluation method")
        if evaluation_method == ESCHEMA_EXACT_RATIONAL_DIRECT_BHSR_METHOD:
            if subcorridor_id != "bhsr" or data.get("route") != "direct":
                raise ValueError(
                    f"axiverse_fa_and_superradiance/{subcorridor_id}: exact rational method is limited to direct BHSR"
                )
            submitted_witnesses = data.get("exact_excluding_bhs")
            if (
                not isinstance(submitted_witnesses, list)
                or any(type(name) is not str for name in submitted_witnesses)
                or len(set(submitted_witnesses)) != len(submitted_witnesses)
            ):
                raise ValueError(
                    f"axiverse_fa_and_superradiance/{subcorridor_id}: exact witness list must be a duplicate-free string list"
                )
            expected_witnesses = list(bundle_res["bhsr"].get("excluding_bhs", []))
            if submitted_witnesses != expected_witnesses:
                raise ValueError(
                    f"axiverse_fa_and_superradiance/{subcorridor_id}: exact witness list does not match the pinned catalog replay"
                )
            replayed_status = "EXCLUDED" if expected_witnesses else "OPEN"
        else:
            replayed_status = ESCHEMA_RAW_SUB_TO_OWNER_STATUS[bundle_res["sub_verdicts"][subcorridor_id]]

        if "status" in data:
            claimed_sub_status = data["status"]
            if type(claimed_sub_status) is not str or claimed_sub_status not in {
                "EXCLUDED",
                "SURVIVES_DAY0",
                "OPEN",
                "FLAGGED_FOR_FOLLOWUP",
            }:
                raise ValueError(f"axiverse_fa_and_superradiance/{subcorridor_id}: invalid owner subcorridor status")
            if claimed_sub_status != replayed_status:
                raise ValueError(
                    f"axiverse_fa_and_superradiance/{subcorridor_id}: claimed status {claimed_sub_status} "
                    f"does not match pinned owner replay {replayed_status}"
                )

        status = replayed_status
        decisive = status in {"EXCLUDED", "SURVIVES_DAY0"}
        if decisive and (
            params.get("axiverse_scope_verified") is not True
            or not _eschema_axiverse_inputs_complete(subcorridor_id, data)
        ):
            raise ValueError(
                f"axiverse_fa_and_superradiance/{subcorridor_id}: decisive status lacks complete candidate-specific stabilized inputs"
            )
        requires_evidence_binding = decisive or ("evidence_id" in data)
        if requires_evidence_binding:
            expected_typed: dict[str, Any] = {
                "candidate_id": candidate_id,
                "parameter_set_sha256": digest,
                **ESCHEMA_AXIVERSE_OWNER_REFERENCE,
                "subcorridor_id": subcorridor_id,
                "status": status,
                "scope_verified": True if decisive else params.get("axiverse_scope_verified"),
                "applicable": True,
            }
            if "evaluation_method" in data or (isinstance(typed, Mapping) and "evaluation_method" in typed):
                expected_typed["evaluation_method"] = evaluation_method
            if evaluation_method == ESCHEMA_EXACT_RATIONAL_DIRECT_BHSR_METHOD:
                expected_typed["exact_excluding_bhs"] = data.get("exact_excluding_bhs")
                expected_claim = (
                    ESCHEMA_EXACT_RATIONAL_DIRECT_BHSR_OPEN_CLAIM
                    if status == "OPEN"
                    else ESCHEMA_EXACT_RATIONAL_DIRECT_BHSR_CLAIM
                )
            else:
                expected_claim = ESCHEMA_CANDIDATE_AXIVERSE_SCREEN_CLAIM

            if (
                not isinstance(evidence_id, str)
                or evidence_id not in check_evidence_ids
                or not isinstance(evidence, Mapping)
                or evidence.get("kind") != "candidate_axiverse_screen"
                or evidence.get("claim") != expected_claim
                or not isinstance(typed, Mapping)
                or any(not _typed_field_matches(typed.get(k), v) for k, v in expected_typed.items())
                or typed.get("evaluation_method") != evaluation_method
            ):
                raise ValueError(
                    f"axiverse_fa_and_superradiance/{subcorridor_id}: result lacks candidate-bound evidence for its evaluation method"
                )

    owner_status = check_assessment.get("status")
    if (
        type(owner_status) is not str
        or owner_status not in ESCHEMA_AXIVERSE_STATUS_MAP
        or ESCHEMA_AXIVERSE_STATUS_MAP[owner_status] != bundle_e_schema_status
    ):
        raise ValueError("axiverse_fa_and_superradiance: owner assessment status does not follow the subcorridor results")

    if check.get("status") != bundle_e_schema_status:
        raise ValueError(
            f"axiverse_fa_and_superradiance: check status {check.get('status')!r} does not match "
            f"D3-25 strict bundle reduction {bundle_e_schema_status!r}"
        )


def evaluate_axiverse_eschema_corridor(
    candidate: Mapping[str, Any],
    corridor: Mapping[str, Any],
    *,
    strict_decimal: bool = False,
) -> dict[str, Any]:
    """Evaluate an E-Schema axiverse corridor through Tier 0 applicability routing + Tier 1/2 guards."""
    if not isinstance(candidate, Mapping):
        raise TypeError("candidate must be Mapping")
    if not isinstance(corridor, Mapping):
        raise TypeError("corridor must be Mapping")
    if type(strict_decimal) is not bool:
        raise TypeError("strict_decimal must be bool")

    params = candidate.get("parameters", {})
    if not isinstance(params, Mapping):
        raise TypeError("candidate.parameters must be Mapping")

    applicability = corridor.get("applicability")
    if applicability not in {"out_of_scope", "unknown", "in_scope"}:
        raise ValueError(f"Unsupported corridor applicability: {applicability!r}")

    corridor_status = corridor.get("status")
    if corridor_status not in ESCHEMA_CURRENT_EXCLUSION_STATUSES:
        raise ValueError(f"Unsupported E-Schema corridor status: {corridor_status!r}")

    checks = corridor.get("checks")
    if not isinstance(checks, list) or any(not isinstance(c, Mapping) for c in checks):
        raise TypeError("corridor.checks must be a list of Mapping entries")
    seen_check_ids: set[str] = set()
    check_statuses: list[Any] = []
    for c in checks:
        if "check_id" in c and c["check_id"] is not None:
            chk_id = c["check_id"]
            if type(chk_id) is not str or not chk_id.strip():
                raise ValueError("axiverse_fa_and_superradiance: check_id must be a non-blank string when present")
            if chk_id in seen_check_ids:
                raise ValueError("axiverse_fa_and_superradiance: check_id values must be unique within a corridor")
            seen_check_ids.add(chk_id)
        purpose = c.get("purpose")
        if purpose not in {"current_exclusion", "future_sensitivity"}:
            raise ValueError(f"Unsupported check purpose in corridor.checks: {purpose!r}")
        st = c.get("status")
        valid_for_purpose = (
            ESCHEMA_CURRENT_EXCLUSION_STATUSES
            if purpose == "current_exclusion"
            else ESCHEMA_FUTURE_SENSITIVITY_STATUSES
        )
        if st not in valid_for_purpose:
            raise ValueError(f"Unsupported check status {st!r} for purpose {purpose!r}")
        if "axiverse_assessment" in c and purpose != "current_exclusion":
            raise ValueError("axiverse_fa_and_superradiance: axiverse_assessment is only valid on current_exclusion checks")
        check_statuses.append(st)

    source_by_id: dict[str, Mapping[str, Any]] = {}
    evidence_ids_list: list[str] = []
    has_evidence = "evidence" in corridor
    if has_evidence:
        evidence = corridor["evidence"]
        if not isinstance(evidence, list) or any(not isinstance(rec, Mapping) for rec in evidence):
            raise TypeError("corridor.evidence must be a list of Mapping entries")
        seen_ids: set[str] = set()
        for rec in evidence:
            rec_id = rec.get("identifier")
            if not isinstance(rec_id, str) or not rec_id.strip():
                raise ValueError("axiverse_fa_and_superradiance: corridor evidence entry requires non-blank identifier")
            if rec_id in seen_ids:
                raise ValueError("axiverse_fa_and_superradiance: evidence identifiers must be unique within a corridor")
            seen_ids.add(rec_id)
            evidence_ids_list.append(rec_id)
            source_by_id[rec_id] = rec

    has_source_ids = "source_ids" in corridor
    if has_source_ids:
        raw_source_ids = corridor["source_ids"]
        if not isinstance(raw_source_ids, list) or any(not isinstance(sid, str) or not sid.strip() for sid in raw_source_ids):
            raise TypeError("corridor.source_ids must be a list of non-blank strings")
        if has_evidence and set(raw_source_ids) != set(evidence_ids_list):
            raise ValueError("axiverse_fa_and_superradiance: corridor source_ids and evidence identifiers disagree")
        source_ids = list(raw_source_ids)
    elif has_evidence:
        source_ids = list(evidence_ids_list)
    else:
        source_ids = []

    known_source_ids = set(source_ids)
    for c in checks:
        if "evidence_ids" in c:
            c_eids = c["evidence_ids"]
            if not isinstance(c_eids, list) or any(not isinstance(eid, str) for eid in c_eids):
                raise TypeError("check.evidence_ids must be a list of strings")
            if (has_evidence or has_source_ids) and any(eid not in known_source_ids for eid in c_eids):
                raise ValueError("axiverse_fa_and_superradiance: check evidence_ids must resolve to corridor evidence")

    if has_evidence:
        candidate_screen_source_ids = {
            rec_id for rec_id, rec in source_by_id.items() if _is_candidate_axiverse_screen_record(rec)
        }
        if candidate_screen_source_ids:
            linked_candidate_screen_source_ids = {
                eid
                for c in checks
                for eid in c.get("evidence_ids", [])
                if eid in candidate_screen_source_ids
            }
            if candidate_screen_source_ids - linked_candidate_screen_source_ids:
                raise ValueError(
                    "axiverse_fa_and_superradiance: every candidate axiverse screen evidence record must be linked by a check"
                )

    def _check_linked_screen_ids(c: Mapping[str, Any]) -> list[str]:
        return [
            eid
            for eid in c.get("evidence_ids", [])
            if isinstance(eid, str) and eid in source_by_id and _is_candidate_axiverse_screen_record(source_by_id[eid])
        ]

    def _validate_future_screen_reuse(validated_ids: set[str]) -> None:
        for c in checks:
            if c.get("purpose") != "current_exclusion":
                f_ids = _check_linked_screen_ids(c)
                if f_ids and not set(f_ids).issubset(validated_ids):
                    raise ValueError(
                        "axiverse_fa_and_superradiance: candidate axiverse screen reuse requires a validated current-exclusion anchor"
                    )
                if c.get("linked_candidate_screen") and not validated_ids:
                    raise ValueError(
                        "axiverse_fa_and_superradiance: candidate axiverse screen reuse requires a validated current-exclusion anchor"
                    )

    if applicability == "out_of_scope":
        forbidden_present = sorted(k for k in ESCHEMA_AXIVERSE_FORBIDDEN_OUT_OF_SCOPE_KEYS if k in params)
        if forbidden_present:
            raise ValueError(
                "axiverse_fa_and_superradiance: candidate-specific axiverse inputs cannot be marked "
                f"out_of_scope ({forbidden_present!r})"
            )
        scope_reason = corridor.get("scope_reason")
        if not isinstance(scope_reason, str) or not scope_reason.strip():
            raise ValueError("axiverse_fa_and_superradiance: out_of_scope corridor requires non-blank scope_reason")
        if corridor_status != "not_applicable" or any(st != "not_applicable" for st in check_statuses):
            raise ValueError("axiverse_fa_and_superradiance: out_of_scope corridor and checks must all be 'not_applicable'")
        if any(
            "axiverse_assessment" in c or _check_linked_screen_ids(c) or c.get("linked_candidate_screen")
            for c in checks
        ):
            raise ValueError(
                "axiverse_fa_and_superradiance: out_of_scope corridor cannot carry axiverse assessment or candidate screen links"
            )
        if corridor.get("decisive_aggregate") is True and not source_ids:
            raise ValueError("axiverse_fa_and_superradiance: decisive out_of_scope corridor requires non-empty source_ids")
        return {
            "status": "UNRESOLVED",
            "e_schema_status": "not_applicable",
            "applicability": "out_of_scope",
            "out_of_scope_not_applicable": True,
            "bundle_dispatched": False,
            "slot_policy": AXIVERSE_SLOT_POLICY_AMD10,
            "intake_policy": "AMD-10_TIER0_OUT_OF_SCOPE_BYPASS_V1",
        }

    # Purpose-agnostic strict boolean check on axiverse_scope_verified whenever present without subcorridors (#11246 B).
    if "axiverse_scope_verified" in params and "axiverse_subcorridors" not in params:
        sv_val = params["axiverse_scope_verified"]
        if type(sv_val) is not bool:
            raise TypeError(
                f"axiverse_fa_and_superradiance: axiverse_scope_verified must be a strict boolean, got {type(sv_val).__name__}"
            )

    def _check_links_candidate_screen(c: Mapping[str, Any]) -> bool:
        return bool(c.get("linked_candidate_screen") or _check_linked_screen_ids(c))

    def _is_triggered_current_exclusion(c: Mapping[str, Any]) -> bool:
        if c.get("purpose") != "current_exclusion":
            return False
        return (
            c.get("status") in {"compatible", "incompatible"}
            or "axiverse_assessment" in c
            or "axiverse_subcorridors" in params
            or _check_links_candidate_screen(c)
        )

    triggered_checks = [c for c in checks if _is_triggered_current_exclusion(c)]
    validated_candidate_screen_ids: set[str] = set()

    if applicability == "unknown":
        if corridor_status != "unresolved" or any(st != "unresolved" for st in check_statuses):
            raise ValueError("axiverse_fa_and_superradiance: unknown applicability corridor and checks must be 'unresolved'")
        if triggered_checks:
            for c in triggered_checks:
                if not isinstance(c.get("axiverse_assessment"), Mapping):
                    raise ValueError(
                        "axiverse_fa_and_superradiance: triggered current_exclusion check requires the pinned owner assessment record"
                    )
            payload = {
                k: params[k]
                for k in ("axiverse_scope_verified", "axiverse_subcorridors")
                if k in params
            }
            bundle_res = evaluate_axiverse_strict_bundle(
                payload, namespace="e_schema", strict_decimal=strict_decimal
            )
            for c in triggered_checks:
                _validate_eschema_axiverse_assessment(
                    candidate,
                    c,
                    bundle_res,
                    source_by_id,
                    reject_decisive_on_unknown=True,
                )
                validated_candidate_screen_ids.update(_check_linked_screen_ids(c))
            _validate_future_screen_reuse(validated_candidate_screen_ids)
            return {
                "status": "UNRESOLVED",
                "e_schema_status": "unresolved",
                "applicability": "unknown",
                "assessment_bound": True,
                "typed_evidence_bound": True,
                "bundle_dispatched": True,
                "bundle_result": bundle_res,
                "slot_policy": AXIVERSE_SLOT_POLICY_AMD10,
                "intake_policy": "AMD-10_TIER0_UNKNOWN_TRIGGERED_UNRESOLVED_V1",
            }
        _validate_future_screen_reuse(validated_candidate_screen_ids)
        if "axiverse_subcorridors" in params:
            payload = {
                k: params[k]
                for k in ("axiverse_scope_verified", "axiverse_subcorridors")
                if k in params
            }
            bundle_res = evaluate_axiverse_strict_bundle(
                payload, namespace="e_schema", strict_decimal=strict_decimal
            )
            return {
                "status": "UNRESOLVED",
                "e_schema_status": "unresolved",
                "applicability": "unknown",
                "capped_by_unknown_applicability": True,
                "bundle_dispatched": True,
                "bundle_result": bundle_res,
                "slot_policy": AXIVERSE_SLOT_POLICY_AMD10,
                "intake_policy": "AMD-10_TIER0_UNKNOWN_PAYLOAD_VALIDATED_CAPPED_V1",
            }
        return {
            "status": "UNRESOLVED",
            "e_schema_status": "unresolved",
            "applicability": "unknown",
            "bundle_dispatched": False,
            "slot_policy": AXIVERSE_SLOT_POLICY_AMD10,
            "intake_policy": "AMD-10_TIER0_UNKNOWN_BYPASS_V1",
        }

    # applicability == "in_scope" (validate.py L1893-1914)
    if corridor_status == "not_applicable":
        raise ValueError("axiverse_fa_and_superradiance: in_scope corridor cannot be 'not_applicable'")

    gate_checks = [c for c in checks if c.get("purpose") == "current_exclusion"]
    gate_statuses = [c["status"] for c in gate_checks]
    if corridor_status == "compatible" and (
        not gate_checks
        or not any(st == "compatible" for st in gate_statuses)
        or any(st not in {"compatible", "not_applicable"} for st in gate_statuses)
        or not source_ids
    ):
        raise ValueError(
            "axiverse_fa_and_superradiance: compatible in_scope corridor needs current exclusion checks, "
            "each compatible or not_applicable, and evidence"
        )
    if corridor_status == "incompatible" and ("incompatible" not in gate_statuses or not source_ids):
        raise ValueError("axiverse_fa_and_superradiance: incompatible in_scope corridor needs a failed check and evidence")
    if corridor_status == "unresolved":
        if "incompatible" in gate_statuses:
            raise ValueError("axiverse_fa_and_superradiance: incompatible current check cannot be masked by unresolved")
        if not gate_checks:
            raise ValueError("axiverse_fa_and_superradiance: at least one current_exclusion check is required for in_scope")
        if (
            gate_statuses
            and any(st == "compatible" for st in gate_statuses)
            and all(st in {"compatible", "not_applicable"} for st in gate_statuses)
        ):
            raise ValueError("axiverse_fa_and_superradiance: fully compatible current checks cannot remain unresolved")

    for c in triggered_checks:
        if not isinstance(c.get("axiverse_assessment"), Mapping):
            raise ValueError(
                "axiverse_fa_and_superradiance: triggered current_exclusion check requires the pinned owner assessment record"
            )

    if not triggered_checks and "axiverse_subcorridors" not in params:
        _validate_future_screen_reuse(validated_candidate_screen_ids)
        return {
            "status": "UNRESOLVED",
            "e_schema_status": "unresolved",
            "applicability": "in_scope",
            "bundle_dispatched": False,
            "slot_policy": AXIVERSE_SLOT_POLICY_AMD10,
            "intake_policy": "AMD-10_TIER0_INSCOPE_CLEAN_UNRESOLVED_BYPASS_V1",
        }

    payload = {
        k: params[k]
        for k in ("axiverse_scope_verified", "axiverse_subcorridors")
        if k in params
    }
    res = evaluate_axiverse_strict_bundle(payload, namespace="e_schema", strict_decimal=strict_decimal)
    for c in triggered_checks:
        _validate_eschema_axiverse_assessment(candidate, c, res, source_by_id)
        validated_candidate_screen_ids.update(_check_linked_screen_ids(c))
    _validate_future_screen_reuse(validated_candidate_screen_ids)
    if res["e_schema_status"] != corridor_status:
        raise ValueError(
            f"axiverse_fa_and_superradiance: claimed E-Schema status {corridor_status!r} does not match "
            f"D3-25 strict bundle reduction {res['e_schema_status']!r}"
        )
    res["applicability"] = "in_scope"
    res["assessment_bound"] = bool(triggered_checks)
    res["typed_evidence_bound"] = bool(triggered_checks)
    res["intake_policy"] = "AMD-10_ESCHEMA_STRICT_DISPATCH_V1"
    return res


def classify_thermal_dneff(dneff_lo: Any, dneff_hi: Any) -> dict[str, Any]:
    """Thermal Delta N_eff vs 0.17 (95% CL) supporting lower-only bounds [lo, None]."""
    bounds = _interval_lo_hi_decimal(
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
    if lo < Decimal(0):
        raise ValueError(f"thermal_dneff cannot be negative: [{lo}, {hi}]")

    if lo > THERMAL_DNEFF_UPPER_95_D:
        status = "EXCLUDED"
        reason = "lower_strictly_above_0p17"
    elif hi is not None and hi < THERMAL_DNEFF_UPPER_95_D:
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


def compare_sum_vs_splitting_corner_exact(
    ordering: str,
    corner: str,
    sum_eV: Any,
    lightest_eV: Any,
) -> int:
    """Exact Rule E sign of sum_eV - (x + sqrt(x^2 + d1) + sqrt(x^2 + d2)) via Fraction algebra."""
    if ordering not in ("NO", "IO"):
        raise ValueError(f"ordering must be 'NO' or 'IO', got {ordering!r}")
    if corner not in ("min", "max", "best"):
        raise ValueError(f"corner must be 'min', 'max', or 'best', got {corner!r}")
    s_d = _finite_decimal(sum_eV, "sum_eV")
    x_d = _finite_decimal(lightest_eV, "lightest_eV")
    if s_d < Decimal(0):
        raise ValueError(f"sum_eV must be non-negative, got {s_d}")
    if x_d < Decimal(0):
        raise ValueError(f"lightest_eV must be non-negative, got {x_d}")
    s = Fraction(s_d)
    x = Fraction(x_d)
    d1, d2 = NUFIT6_IC24_SPLITTING_BOX_3SIGMA_FRAC[ordering][corner]
    a = x * x + d1
    b = x * x + d2
    t = s - x
    if t < 0:
        return -1
    q = t * t - a - b
    if q < 0:
        return -1
    if q == 0:
        return 0 if (a == 0 and b == 0) else -1
    disc = q * q - 4 * a * b
    if disc < 0:
        return -1
    if disc > 0:
        return 1
    return 0


def _ecosmo_rule_b_reference(
    ordering: str,
    corner: str,
    lightest_d: Decimal,
    cosmology: str,
) -> dict[str, Any]:
    """Emit exact symbolic Rule B irrational edge metadata matching E-cosmo v2.8 (calcite #2728)."""
    x = Fraction(lightest_d)
    d1, d2 = NUFIT6_IC24_SPLITTING_BOX_3SIGMA_FRAC[ordering][corner]
    r1 = x * x + d1
    r2 = x * x + d2
    radicands = [f"{r1.numerator}/{r1.denominator}", f"{r2.numerator}/{r2.denominator}"]
    thr_d = ECOSMO_V2_THRESHOLDS_D[ordering]

    if corner == "best":
        edge_id = f"{ordering} central floor"
        outside_verdict = "MARGINAL_OSC"
        edge_verdict = "UNRESOLVED_DE" if cosmology == "DE" else "SURVIVES_OSC_LCDM"
    elif x == 0:
        edge_id = f"{ordering} box3 floor"
        outside_verdict = "FAIL_OSC"
        edge_verdict = "MARGINAL_OSC"
    else:
        edge_id = f"S_{corner}({ordering}, {lightest_d})"
        outside_verdict = "FAIL_OSC"
        if cosmology == "DE":
            # All nonzero-x 3-sigma box edges at physical lightest masses exceed floor_central.
            edge_verdict = (
                "MARGINAL_OSC"
                if compare_sum_vs_splitting_corner_exact(ordering, corner, thr_d["floor_central"], lightest_d) == 1
                else "UNRESOLVED_DE"
            )
        elif lightest_d > thr_d["kill_lightest"]:
            edge_verdict = "KILLED_OSC_95"
        else:
            cmp_kill = compare_sum_vs_splitting_corner_exact(ordering, corner, thr_d["kill_sum"], lightest_d)
            if cmp_kill < 0:
                edge_verdict = "KILLED_OSC_95"
            elif lightest_d == thr_d["kill_lightest"]:
                edge_verdict = "UNRESOLVED_CONTACT"
            else:
                cmp_surv = compare_sum_vs_splitting_corner_exact(ordering, corner, thr_d["survival_edge"], lightest_d)
                if cmp_surv < 0:
                    edge_verdict = "UNRESOLVED_CONVENTION"
                elif cmp_surv == 0:
                    edge_verdict = "UNRESOLVED_CONTACT"
                else:
                    edge_verdict = "SURVIVES_OSC_LCDM"

    out: dict[str, Any] = {
        "id": edge_id,
        "ordering": ordering,
        "corner": corner,
        "lightest_eV": str(lightest_d),
        "radicands_with_x2": radicands,
        "in_box_side": "closed",
        "outside_verdict": outside_verdict,
        "edge_verdict": edge_verdict,
    }
    if corner in ECOSMO_V2_8_SPLITTING_LABELS[ordering]:
        out["splittings"] = list(ECOSMO_V2_8_SPLITTING_LABELS[ordering][corner])
    return out


def _ecosmo_symbolic_subregions(
    ordering: str,
    cosmology: str,
    lo: Decimal,
    hi: Decimal,
    l_val: Decimal | None,
) -> list[dict[str, Any]]:
    """List crossed Rule B symbolic irrational box/floor references for fixed-lightest or sum-only intervals."""
    crossings: list[dict[str, Any]] = []
    if l_val is None:
        if (
            compare_sum_vs_splitting_corner_exact(ordering, "min", lo, Decimal(0)) < 0
            and compare_sum_vs_splitting_corner_exact(ordering, "min", hi, Decimal(0)) >= 0
        ):
            crossings.append(_ecosmo_rule_b_reference(ordering, "min", Decimal(0), cosmology))
        if (
            compare_sum_vs_splitting_corner_exact(ordering, "best", lo, Decimal(0)) < 0
            and compare_sum_vs_splitting_corner_exact(ordering, "best", hi, Decimal(0)) >= 0
        ):
            crossings.append(_ecosmo_rule_b_reference(ordering, "best", Decimal(0), cosmology))
    else:
        if (
            compare_sum_vs_splitting_corner_exact(ordering, "min", lo, l_val) < 0
            and compare_sum_vs_splitting_corner_exact(ordering, "min", hi, l_val) >= 0
        ):
            crossings.append(_ecosmo_rule_b_reference(ordering, "min", l_val, cosmology))
        if (
            compare_sum_vs_splitting_corner_exact(ordering, "max", lo, l_val) <= 0
            and compare_sum_vs_splitting_corner_exact(ordering, "max", hi, l_val) > 0
        ):
            crossings.append(_ecosmo_rule_b_reference(ordering, "max", l_val, cosmology))
    return crossings


def _ecosmo_float_echo(val: Decimal | None) -> tuple[float | None, bool | None]:
    """Return finite binary64 echo or (None, False) when Decimal underflows to 0.0 or overflows to inf."""
    if val is None:
        return (None, None)
    f = float(val)
    if not math.isfinite(f) or (val != Decimal(0) and f == 0.0):
        return (None, False)
    return (f, True)


def evaluate_ecosmo_v2_point(
    ordering: Any,
    sum_eV: Any,
    *,
    cosmology: Any = "LCDM",
    lightest_eV: Any = None,
) -> dict[str, Any]:
    """Exact E-cosmo v2.8/v2.9 scalar evaluator with lossless Decimal echo & safe float overflow/underflow."""
    if ordering not in ("NO", "IO"):
        raise ValueError(f"ordering must be 'NO' or 'IO', got {ordering!r}")
    if cosmology not in ("LCDM", "DE"):
        raise ValueError(f"cosmology must be 'LCDM' or 'DE', got {cosmology!r}")
    s_val = _finite_decimal(sum_eV, "sum_mnu_eV")
    if s_val < Decimal(0):
        raise ValueError(f"sum_mnu_eV must be non-negative, got {s_val}")
    if s_val == Decimal(0) and s_val.is_signed():
        s_val = Decimal(0)
    l_val: Decimal | None = None
    if lightest_eV is not None:
        l_val = _finite_decimal(lightest_eV, "lightest_eV")
        if l_val < Decimal(0):
            raise ValueError(f"lightest_eV must be non-negative, got {l_val}")
        if l_val == Decimal(0) and l_val.is_signed():
            l_val = Decimal(0)
        if Fraction(s_val) < 3 * Fraction(l_val):
            raise ValueError(f"sum_mnu_eV ({s_val}) cannot be below 3 * lightest_eV ({l_val})")

    thr = ECOSMO_V2_THRESHOLDS_D[ordering]
    flags = {name: (s_val > val) for name, val in ECOSMO_V2_FLAG_THRESHOLDS_D.items()}

    if l_val is None:
        outside_box = compare_sum_vs_splitting_corner_exact(ordering, "min", s_val, Decimal(0)) < 0
    else:
        outside_box = (
            compare_sum_vs_splitting_corner_exact(ordering, "min", s_val, l_val) < 0
            or compare_sum_vs_splitting_corner_exact(ordering, "max", s_val, l_val) > 0
        )

    if outside_box:
        disp = "FAIL_OSC"
    elif compare_sum_vs_splitting_corner_exact(ordering, "best", s_val, Decimal(0)) < 0:
        disp = "MARGINAL_OSC"
    elif cosmology == "DE":
        disp = "UNRESOLVED_DE"
    elif s_val > thr["kill_sum"] or (l_val is not None and l_val > thr["kill_lightest"]):
        disp = "KILLED_OSC_95"
    elif s_val == thr["survival_edge"] or (l_val is not None and l_val == thr["kill_lightest"]):
        disp = "UNRESOLVED_CONTACT"
    elif s_val > thr["survival_edge"]:
        disp = "UNRESOLVED_CONVENTION"
    else:
        disp = "SURVIVES_OSC_LCDM"

    s_float, s_repr = _ecosmo_float_echo(s_val)
    l_float, l_repr = _ecosmo_float_echo(l_val)

    return {
        "status": ECOSMO_V2_TO_SLOT[disp],
        "raw_ecosmo_v2_status": disp,
        "ordering": ordering,
        "cosmology": cosmology,
        "sum_eV": s_float,
        "sum_eV_exact": str(s_val),
        "sum_eV_float_representable": s_repr,
        "lightest_eV": l_float,
        "lightest_eV_exact": str(l_val) if l_val is not None else None,
        "lightest_eV_float_representable": l_repr,
        "flags": flags,
        "exact_edge_policy": "strict_contact_unresolved_and_closed_box_per_ecosmo_v2_8",
        "exact_echo_policy": "lossless_decimal_strings_with_null_on_float_overflow_or_underflow_per_amd09",
    }


def classify_neutrino_sum(
    ordering: Any,
    sum_lo_eV: Any,
    sum_hi_eV: Any,
    *,
    cosmology: Any = "LCDM",
    lightest_lo_eV: Any = None,
    lightest_hi_eV: Any = None,
) -> dict[str, Any]:
    """DESI DR2 oscillation-prior neutrino mass sum two-tier corridor aligned with E-cosmo v2.8 (2e34d2bf)."""
    if cosmology not in ("LCDM", "DE"):
        raise ValueError(f"cosmology must be 'LCDM' or 'DE', got {cosmology!r}")
    if ordering is None:
        return {
            "status": "UNRESOLVED",
            "raw_ecosmo_v2_status": "UNRESOLVED_MISSING",
            "reason": "missing_ordering_or_mass_interval",
            "cosmology": cosmology,
        }
    if ordering not in ("NO", "IO"):
        raise ValueError(f"ordering must be 'NO', 'IO', or None, got {ordering!r}")

    bounds = _interval_lo_hi_decimal(sum_lo_eV, sum_hi_eV, name="sum_mnu_eV")
    if bounds is None:
        return {
            "status": "UNRESOLVED",
            "raw_ecosmo_v2_status": "UNRESOLVED_MISSING",
            "reason": "missing_ordering_or_mass_interval",
            "ordering": ordering,
            "cosmology": cosmology,
        }
    lo, hi = bounds
    assert hi is not None
    if lo < Decimal(0):
        raise ValueError(f"sum_mnu_eV cannot be negative: [{lo}, {hi}]")

    l_lo: Decimal | None = None
    l_hi: Decimal | None = None
    if lightest_lo_eV is not None or lightest_hi_eV is not None:
        if lightest_lo_eV is None or lightest_hi_eV is None:
            raise ValueError("lightest_lo_eV and lightest_hi_eV must both be provided when either is non-None")
        l_lo = _finite_decimal(lightest_lo_eV, "lightest_eV.lo")
        l_hi = _finite_decimal(lightest_hi_eV, "lightest_eV.hi")
        if l_lo < Decimal(0):
            raise ValueError(f"lightest_eV cannot be negative: [{l_lo}, {l_hi}]")
        if l_lo > l_hi:
            raise ValueError(f"lightest_eV lower bound {l_lo} exceeds upper bound {l_hi}")
        if Fraction(hi) < 3 * Fraction(l_lo):
            raise ValueError(f"sum_mnu_eV upper bound ({hi}) cannot be below 3 * lightest_lo_eV ({l_lo})")

    thr_f = ECOSMO_V2_THRESHOLDS[ordering]
    paired_feasible: bool | None
    symbolic_crossings: list[dict[str, Any]] = []

    if l_lo is not None and l_hi is not None and l_lo < l_hi:
        # Joint 2D box: union of closed boxes is [S_min(l_lo), S_max(l_hi)] (never receives survival/kill credit).
        wholly_outside = (
            compare_sum_vs_splitting_corner_exact(ordering, "min", hi, l_lo) < 0
            or compare_sum_vs_splitting_corner_exact(ordering, "max", lo, l_hi) > 0
        )
        if wholly_outside:
            paired_feasible = False
            status = "EXCLUDED"
            raw_status = "FAIL_OSC"
            reason = "joint_box_wholly_outside_nufit6_3sigma_splitting_hull"
        else:
            paired_feasible = True
            status = "UNRESOLVED"
            raw_status = "UNRESOLVED_INTERVAL"
            reason = "joint_box_meets_nufit6_3sigma_splitting_hull_unclipped_per_v2_8"
    else:
        fixed_l = l_lo
        symbolic_crossings = _ecosmo_symbolic_subregions(ordering, cosmology, lo, hi, fixed_l)
        if fixed_l is None:
            wholly_outside = compare_sum_vs_splitting_corner_exact(ordering, "min", hi, Decimal(0)) < 0
            straddles_edge = (
                not wholly_outside
                and compare_sum_vs_splitting_corner_exact(ordering, "min", lo, Decimal(0)) < 0
            )
            paired_feasible = None
        else:
            wholly_outside = (
                compare_sum_vs_splitting_corner_exact(ordering, "min", hi, fixed_l) < 0
                or compare_sum_vs_splitting_corner_exact(ordering, "max", lo, fixed_l) > 0
            )
            straddles_edge = (
                not wholly_outside
                and (
                    compare_sum_vs_splitting_corner_exact(ordering, "min", lo, fixed_l) < 0
                    or compare_sum_vs_splitting_corner_exact(ordering, "max", hi, fixed_l) > 0
                )
            )
            paired_feasible = not wholly_outside

        if wholly_outside:
            status = "EXCLUDED"
            raw_status = "FAIL_OSC"
            reason = "interval_wholly_outside_nufit6_3sigma_splitting_box"
        elif straddles_edge:
            status = "UNRESOLVED"
            raw_status = "UNRESOLVED_INTERVAL"
            reason = "straddles_irrational_box_or_floor_edge_unclipped_per_v2_8"
        else:
            # Rule (iii): wholly inside closed box -> evaluate exact endpoints; uniform -> that label, else UNRESOLVED_INTERVAL.
            p_lo = evaluate_ecosmo_v2_point(ordering, lo, cosmology=cosmology, lightest_eV=fixed_l)
            p_hi = evaluate_ecosmo_v2_point(ordering, hi, cosmology=cosmology, lightest_eV=fixed_l)
            raw_lo = p_lo["raw_ecosmo_v2_status"]
            raw_hi = p_hi["raw_ecosmo_v2_status"]
            if raw_lo == raw_hi:
                raw_status = raw_lo
                status = ECOSMO_V2_TO_SLOT[raw_status]
                reason = f"wholly_in_box_uniform_{raw_status.lower()}"
            else:
                raw_status = "UNRESOLVED_INTERVAL"
                status = "UNRESOLVED"
                reason = f"wholly_in_box_endpoint_disposition_differs_{raw_lo}_vs_{raw_hi}"

    flags_upper = {name: (hi > val) for name, val in ECOSMO_V2_FLAG_THRESHOLDS_D.items()}
    flags_guaranteed = {name: (lo > val) for name, val in ECOSMO_V2_FLAG_THRESHOLDS_D.items()}
    return {
        "status": status,
        "raw_ecosmo_v2_status": raw_status,
        "reason": reason,
        "paired_box_feasible": paired_feasible,
        "ordering": ordering,
        "cosmology": cosmology,
        "floor_box3_eV": thr_f["floor_box3"],
        "floor_central_eV": thr_f["floor_central"],
        "floor_eV": thr_f["floor_central"],
        "survival_edge_eV": thr_f["survival_edge"],
        "ceiling_eV": thr_f["survival_edge"],
        "kill_sum_eV": thr_f["kill_sum"],
        "kill_lightest_eV": thr_f["kill_lightest"],
        "flags_upper": flags_upper,
        "flags_guaranteed": flags_guaranteed,
        "symbolic_boundary_crossings": symbolic_crossings,
        "exact_edge_policy": "strict_contact_unresolved_and_closed_box_per_ecosmo_v2_8",
        "paired_empty_box_policy": "fail_osc_outside_closed_nufit6_box_per_ecosmo_v2_8_d38",
        "paired_joint_clipping_policy": "unclipped_unresolved_interval_per_ecosmo_v2_8_d38",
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
    """Lee et al. 2020 exact 2D box [1, inf) x (38.6, 100] um using exact Decimal comparisons."""
    if lam_lo_um is not None:
        _positive_decimal(lam_lo_um, "short_range_lambda_um.lo")
    if lam_hi_um is not None:
        _positive_decimal(lam_hi_um, "short_range_lambda_um.hi")
    a_bounds = _interval_lo_hi_decimal(alpha_lo, alpha_hi, name="short_range_alpha")
    l_bounds = _interval_lo_hi_decimal(lam_lo_um, lam_hi_um, name="short_range_lambda_um")

    if (
        type(matched_single_yukawa) is not bool
        or matched_single_yukawa is not True
        or construction != LEE_CONSTRUCTION_ID
        or type(harmonics_complete) is not bool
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

    if a_lo <= Decimal(0):
        return {
            "status": "TEMPLATE_CHECK_REQUIRED",
            "reason": "non_positive_or_sign_uncertain_alpha_outside_attractive_scope",
        }

    contained = (
        a_lo >= LEE_ALPHA_MIN_D
        and l_lo > LEE_LAMBDA_OPEN_LO_UM_D
        and l_hi <= LEE_LAMBDA_CLOSED_HI_UM_D
    )
    if contained:
        return {
            "status": "EXCLUDED",
            "reason": "box_contained_in_lee_2020_exclusion",
        }

    intersects = (
        a_hi >= LEE_ALPHA_MIN_D
        and l_hi > LEE_LAMBDA_OPEN_LO_UM_D
        and l_lo <= LEE_LAMBDA_CLOSED_HI_UM_D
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


def _extract_gravity_mapping_parts(
    payload: Mapping[str, Any],
    *,
    allow_prematched_fixture_defaults: bool = False,
) -> tuple[Any, Any, Any, Any, Any, Any, Any]:
    if type(allow_prematched_fixture_defaults) is not bool:
        raise TypeError("allow_prematched_fixture_defaults must be bool")
    if not isinstance(payload, Mapping):
        raise TypeError("Short-range gravity payload must be a Mapping")
    unknown_keys = sorted(set(payload.keys()) - ALLOWED_GRAVITY_JSON_KEYS)
    if unknown_keys:
        raise ValueError(f"Unexpected keys in short-range gravity payload: {unknown_keys!r}")

    alpha = payload.get("alpha")
    if alpha is not None and (not isinstance(alpha, list) or len(alpha) != 2):
        raise ValueError("short_range alpha must be a 2-element list when supplied")
    if "range_um" in payload and "lambda_um" in payload:
        raise ValueError("Conflicting range aliases: supply at most one of 'range_um' or 'lambda_um'")
    lam = payload["range_um"] if "range_um" in payload else payload.get("lambda_um")
    if lam is not None and (not isinstance(lam, list) or len(lam) != 2):
        raise ValueError("short_range range_um must be a 2-element list when supplied")

    a_lo = alpha[0] if isinstance(alpha, list) else None
    a_hi = alpha[1] if isinstance(alpha, list) else None
    l_lo = lam[0] if isinstance(lam, list) else None
    l_hi = lam[1] if isinstance(lam, list) else None

    if "model" in payload:
        model_val = payload["model"]
        if not isinstance(model_val, str):
            raise TypeError(f"short_range model must be str, got {type(model_val).__name__}")
        if model_val != "single_yukawa":
            return (a_lo, a_hi, l_lo, l_hi, False, payload.get("construction", "unmatched"), False)

    if allow_prematched_fixture_defaults and payload.get("model") == "single_yukawa":
        matched = payload.get("matched_single_yukawa", True)
        construction = payload.get("construction", LEE_CONSTRUCTION_ID)
        harmonics_complete = payload.get("harmonics_complete", True)
    else:
        matched = payload.get("matched_single_yukawa")
        construction = payload.get("construction")
        harmonics_complete = payload.get("harmonics_complete")
    return (a_lo, a_hi, l_lo, l_hi, matched, construction, harmonics_complete)


def classify_short_range_gravity_mapping(
    payload: Mapping[str, Any],
    *,
    allow_prematched_fixture_defaults: bool = False,
) -> dict[str, Any]:
    """Validate and classify a short-range gravity Mapping directly without float coercion (#2694)."""
    a_lo, a_hi, l_lo, l_hi, matched, construction, harmonics_complete = _extract_gravity_mapping_parts(
        payload, allow_prematched_fixture_defaults=allow_prematched_fixture_defaults
    )
    if "model" in payload and payload["model"] != "single_yukawa":
        out = classify_short_range_gravity(a_lo, a_hi, l_lo, l_hi, False, construction, False)
        out["reason"] = "non_single_yukawa_model_requires_template_check"
        return out
    return classify_short_range_gravity(a_lo, a_hi, l_lo, l_hi, matched, construction, harmonics_complete)


def _tag_gravity_meta(val: Any) -> tuple[str, Any]:
    if val is None:
        return ("none", None)
    if type(val) is bool:
        return ("bool", val)
    if type(val) is int:
        return ("int", val)
    if isinstance(val, str):
        return ("str", val)
    if isinstance(val, (Decimal, Fraction, float)):
        q = _finite_exact_rational(val, "gravity_meta")
        return ("rat", (q.numerator, q.denominator))
    return (type(val).__name__, str(val))


def _tag_gravity_endpoint(val: Any, name: str) -> tuple[str, Any]:
    """Preserve explicit null endpoints alongside rational values in gravity signatures (#3102)."""
    if val is None:
        return ("null", None)
    q = _finite_exact_rational(val, name)
    return ("rat", (q.numerator, q.denominator))


def canonical_short_range_gravity_signature(
    payload: Mapping[str, Any],
    *,
    allow_prematched_fixture_defaults: bool = False,
) -> tuple[Any, ...]:
    """Validate gravity Mapping and return an alias/precision/null-safe, type-tagged signature (#2694/#2709/#2723/#3102)."""
    res = classify_short_range_gravity_mapping(
        payload, allow_prematched_fixture_defaults=allow_prematched_fixture_defaults
    )
    alpha = payload.get("alpha")
    if isinstance(alpha, list):
        alpha_canon: Any = (
            _tag_gravity_endpoint(alpha[0], "alpha[0]"),
            _tag_gravity_endpoint(alpha[1], "alpha[1]"),
        )
    else:
        alpha_canon = ("none", None)

    lam = payload["range_um"] if "range_um" in payload else payload.get("lambda_um")
    if isinstance(lam, list):
        lam_canon: Any = (
            _tag_gravity_endpoint(lam[0], "range_um[0]"),
            _tag_gravity_endpoint(lam[1], "range_um[1]"),
        )
    else:
        lam_canon = ("none", None)

    return (
        _tag_gravity_meta(payload.get("model")),
        alpha_canon,
        lam_canon,
        _tag_gravity_meta(payload.get("matched_single_yukawa")),
        _tag_gravity_meta(payload.get("construction")),
        _tag_gravity_meta(payload.get("harmonics_complete")),
        res["status"],
        res["reason"],
    )


def classify_short_range_gravity_json(
    raw_json: str,
    *,
    allow_prematched_fixture_defaults: bool = False,
) -> dict[str, Any]:
    """Parse raw JSON with exact Decimal numbers and classify short-range gravity.

    Requires all three explicit evidence fields ('matched_single_yukawa', 'construction',
    'harmonics_complete') by default; set allow_prematched_fixture_defaults=True only
    for pre-matched owner boundary fixtures (#1193/#1194).
    """
    if type(allow_prematched_fixture_defaults) is not bool:
        raise TypeError("allow_prematched_fixture_defaults must be bool")
    payload = loads_strict_json_decimal(raw_json)
    if not isinstance(payload, Mapping):
        raise TypeError("Short-range gravity JSON payload must be a JSON object")
    return classify_short_range_gravity_mapping(
        payload, allow_prematched_fixture_defaults=allow_prematched_fixture_defaults
    )


def aggregate_candidate(
    corridor_results: Mapping[str, Mapping[str, Any]],
    *,
    vacuum_stabilized_and_derived: bool = False,
) -> dict[str, Any]:
    """Conjunctive fail-closed aggregator across all 7 required Link 4 corridors."""
    if type(vacuum_stabilized_and_derived) is not bool:
        raise TypeError("vacuum_stabilized_and_derived must be bool")

    missing = [cid for cid in CORRIDOR_IDS if cid not in corridor_results]
    extra = [cid for cid in corridor_results if cid not in CORRIDOR_IDS]
    if missing or extra:
        raise ValueError(f"Corridor key mismatch: missing={missing!r}, extra={extra!r}")

    statuses: dict[str, str] = {}
    for cid in CORRIDOR_IDS:
        entry = corridor_results[cid]
        if not isinstance(entry, Mapping):
            raise TypeError(f"Corridor {cid!r} result must be Mapping")
        if "required" in entry and (type(entry["required"]) is not bool or entry["required"] is not True):
            raise ValueError(f"Corridor {cid!r} may not opt out or weaken required={entry['required']!r}")
        st = entry.get("status")
        if st not in SLOT_STATUSES:
            raise ValueError(f"Unsupported status {st!r} in corridor {cid!r}")
        if st not in ALLOWED_STATUSES_BY_CORRIDOR[cid]:
            raise ValueError(f"Disallowed status {st!r} for corridor {cid!r}")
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
    has_open_or_unresolved_slots = any(
        st in ("OPEN", "OPEN_NOT_EXCLUDED_BY_BOUNDED_WINDOW", "TEMPLATE_CHECK_REQUIRED", "UNRESOLVED")
        for st in statuses.values()
    )
    all_six_non_gravity_compatible = all(
        statuses[cid] == "COMPATIBLE" for cid in CORRIDOR_IDS if cid != "short_range_gravity_2d_box"
    )
    bounded_gravity_only_blocker = (
        all_six_non_gravity_compatible
        and statuses["short_range_gravity_2d_box"] == "OPEN_NOT_EXCLUDED_BY_BOUNDED_WINDOW"
    )
    gate_5_open = not (vacuum_stabilized_and_derived is True and agg == "SURVIVES_DAY0")
    return {
        "aggregate_status": agg,
        "corridor_statuses": statuses,
        "status_counts": status_counts,
        "has_open_or_unresolved_slots": has_open_or_unresolved_slots,
        "all_six_non_gravity_compatible": all_six_non_gravity_compatible,
        "bounded_gravity_only_blocker": bounded_gravity_only_blocker,
        "gate_5_open": gate_5_open,
    }
