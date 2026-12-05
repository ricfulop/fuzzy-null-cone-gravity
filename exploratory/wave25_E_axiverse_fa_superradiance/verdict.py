"""Grade-driven evaluator and Day-0 survival classifier for Lane E-Axiverse-fa.

All physical constants, black-hole catalogs, QCD axion parameters, and ULA
bounds are loaded at evaluation time from the frozen design_gate.json so that
changing any threshold in design_gate.json directly changes downstream results.
Zero hardcoded literal verdicts; strict RFC-8259 JSON handling.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any


VALID_SUB_VERDICTS = frozenset(
    {"EXCLUDED_95", "FLAGGED_SENSITIVITY", "WITHIN_SCREEN", "OPEN", "NOT_APPLICABLE"}
)
VALID_OVERALL_VERDICTS = frozenset(
    {"EXCLUDED", "SURVIVES_DAY0", "FLAGGED_FOR_FOLLOWUP", "OPEN"}
)


def _reject_non_rfc8259_constant(token: str) -> Any:
    raise ValueError(f"Non-RFC-8259 JSON constant rejected: {token!r}")


def load_strict_json(path: Path) -> dict[str, Any]:
    """Load strict RFC-8259 JSON, rejecting NaN/Infinity/-Infinity."""
    raw = path.read_text(encoding="utf-8")
    obj = json.loads(raw, parse_constant=_reject_non_rfc8259_constant)
    if not isinstance(obj, dict):
        raise ValueError(f"Expected JSON object in {path}")
    return obj


def dump_strict_json(obj: Any, path: Path) -> None:
    """Serialize strict RFC-8259 JSON with allow_nan=False."""
    text = json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n"
    path.write_text(text, encoding="utf-8")


def _parse_number(val: Any, name: str, positive: bool = True) -> float:
    if isinstance(val, bool) or not isinstance(val, (int, float)):
        raise ValueError(f"{name} must be a finite real number, got {val!r}")
    fval = float(val)
    if not math.isfinite(fval):
        raise ValueError(f"{name} must be finite, got {val!r}")
    if positive and fval <= 0.0:
        raise ValueError(f"{name} must be strictly positive, got {val!r}")
    if not positive and fval < 0.0:
        raise ValueError(f"{name} must be non-negative, got {val!r}")
    return fval


def parse_interval(val: Any, name: str, positive: bool = True) -> tuple[float, float]:
    """Parse scalar or [lo, hi] interval, enforcing finite bounds and lo <= hi."""
    if isinstance(val, list):
        if len(val) != 2:
            raise ValueError(f"{name} interval must have length 2, got {len(val)}")
        lo = _parse_number(val[0], f"{name}[0]", positive=positive)
        hi = _parse_number(val[1], f"{name}[1]", positive=positive)
        if lo > hi:
            raise ValueError(f"{name} interval inverted: {lo} > {hi}")
        return (lo, hi)
    scalar = _parse_number(val, name, positive=positive)
    return (scalar, scalar)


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
    constants: dict[str, Any],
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
    constants: dict[str, Any],
    rules: dict[str, Any],
) -> float:
    """Self-interaction no-spindown scale f_CD in GeV (2011.11646v2 Eq. 62).

    Strictly decreasing in both m_a_eV and mass_Msun (~ m_a^-3 M^-2.5).
    """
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
    constants: dict[str, Any],
) -> tuple[tuple[float, float], tuple[float, float]]:
    """Map Type IIB divisor volume tau_a and UV scale Lambda_UV to (m_a_eV, f_a_GeV).

    Uses f_a = M_Pl / (2*pi*sqrt(2)*tau_a) and m_a = (Lambda_UV^2 / f_a) * exp(-pi*tau_a).
    For tau_a >= 1/pi, tau_a * exp(-pi*tau_a) is strictly decreasing in tau_a, so the
    exact enclosure over [tau_lo, tau_hi] x [lam_lo, lam_hi] attains extrema at corners.
    """
    tau_lo, tau_hi = tau_interval
    if tau_lo < 1.0 / math.pi:
        raise ValueError(f"tau_a must be >= 1/pi for stretched monotonic map, got {tau_lo}")
    lam_lo, lam_hi = prefactor_GeV_interval
    m_pl = float(constants["reduced_planck_mass_GeV"])
    norm = 2.0 * math.pi * math.sqrt(2.0)

    f_lo = m_pl / (norm * tau_hi)
    f_hi = m_pl / (norm * tau_lo)

    # m_a_GeV = (lam^2 * norm * tau / m_pl) * exp(-pi * tau)
    m_lo_eV = ((lam_lo * lam_lo * norm * tau_hi / m_pl) * math.exp(-math.pi * tau_hi)) * 1e9
    m_hi_eV = ((lam_hi * lam_hi * norm * tau_lo / m_pl) * math.exp(-math.pi * tau_lo)) * 1e9
    return ((m_lo_eV, m_hi_eV), (f_lo, f_hi))


def _resolve_bhsr_boxes(
    cfg: dict[str, Any], gate: dict[str, Any]
) -> tuple[tuple[float, float] | None, tuple[float, float] | None, str | None]:
    constants = gate["physical_constants"]
    if "tau_a" in cfg and (cfg.get("m_a_eV") is None or cfg.get("f_pert_GeV") is None):
        if cfg["tau_a"] is None or cfg.get("instanton_prefactor_GeV") is None:
            return (None, None, "Geometry-only tau_a missing instanton_prefactor_GeV.")
        if cfg.get("scope_verified") is not True:
            return (
                None,
                None,
                "BHSR geometry-mode scope_verified must be explicitly true "
                "(verified wrapping, canonical mode, single dominant cosine f_pert=f_a).",
            )
        tau_iv = parse_interval(cfg["tau_a"], "bhsr.tau_a", positive=True)
        lam_iv = parse_interval(
            cfg["instanton_prefactor_GeV"], "bhsr.instanton_prefactor_GeV", positive=True
        )
        m_iv, f_iv = map_tau_to_axion_box(tau_iv, lam_iv, constants)
        return (m_iv, f_iv, None)

    if cfg.get("m_a_eV") is None or cfg.get("f_pert_GeV") is None:
        return (None, None, "Missing m_a_eV or f_pert_GeV interval.")
    if cfg.get("scope_verified") is not True:
        return (None, None, "BHSR scope_verified must be explicitly true.")
    m_iv = parse_interval(cfg["m_a_eV"], "bhsr.m_a_eV", positive=True)
    f_iv = parse_interval(cfg["f_pert_GeV"], "bhsr.f_pert_GeV", positive=True)
    return (m_iv, f_iv, None)


def _bh_conservative_params(bh: dict[str, Any], t_sal_yr: float) -> dict[str, float]:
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


def evaluate_bhsr(cfg: dict[str, Any], gate: dict[str, Any]) -> dict[str, Any]:
    """Evaluate cosmology-independent black-hole superradiance corridor."""
    if not cfg.get("applicable", True):
        return {"status": "NOT_APPLICABLE", "reason": "BHSR marked not applicable."}

    m_iv, f_iv, missing_reason = _resolve_bhsr_boxes(cfg, gate)
    if missing_reason is not None or m_iv is None or f_iv is None:
        return {"status": "OPEN", "reason": missing_reason or "Incomplete BHSR inputs."}

    m_lo, m_hi = m_iv
    f_lo, f_hi = f_iv
    constants = gate["physical_constants"]
    rules = gate["primary_sources"]["bhsr_physics_rules"]
    catalog = gate["primary_sources"]["bhsr_stellar_catalog"]
    t_sal = float(constants["salpeter_timescale_yr"])
    e_sun = float(constants["solar_gravitational_energy_eV"])
    alpha_m1_cap = float(rules["m1_perturbative_alpha_max"])
    alpha_ext_cap = float(rules["extended_alpha_max"])
    efold_req = float(rules["efold_requirement"])
    bin_pref = float(rules["binary_disruption_prefactor"])
    safety_hi = float(rules["f_CD_safety_margin_factor"])
    quench_lo = float(rules["quenched_safety_factor_below_f_CD"])
    a_max_cap = float(rules["a_max_physical_cap"])

    conservative_bhs = {
        k: v for k, v in catalog.items() if v.get("role") == "conservative_day0_screen"
    }

    excluding_bhs: list[str] = []
    straddling_bhs: list[str] = []
    extended_m_bhs: list[str] = []
    quenched_thresholds: list[float] = []

    for bh_name, bh in conservative_bhs.items():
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

        # Monotonicity: Gamma_211_SR is unimodal on (0, alpha_sr_cap), so its
        # minimum over [m_lo, m_hi] x [m_bh_lo, m_bh_hi] lies on the 4 corners.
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
        quenched_thresholds.append(quench_lo * f_cd_best_lo)

        in_full_m1 = (
            alpha_box_hi <= alpha_m1_cap
            and alpha_box_hi < alpha_sr_cap
            and alpha_box_lo >= alpha_bin_lo
            and min(corner_efolds) > efold_req
        )
        if in_full_m1 and f_lo > safety_hi * f_cd_worst_hi:
            excluding_bhs.append(bh_name)

        # Partial overlap with conservative m=1 spin-down band or transition f-band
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

        # Extended higher-m regime (sensitivity flag only)
        if (
            alpha_box_lo > alpha_m1_cap
            and alpha_box_hi <= alpha_ext_cap
            and f_lo >= float(rules["stellar_extended_f_pert_sensitivity_floor_GeV"])
        ):
            extended_m_bhs.append(bh_name)

    if excluding_bhs:
        return {
            "status": "EXCLUDED_95",
            "reason": f"Conservative m=1 BHSR exclusion by {excluding_bhs}.",
            "excluding_bhs": excluding_bhs,
        }

    smbh_lo, smbh_hi = [float(x) for x in rules["smbh_reference_band_eV"]]
    st_lo, st_hi = [float(x) for x in rules["stellar_full_sensitivity_band_eV"]]
    smbh_f_floor = float(rules["smbh_f_pert_sensitivity_floor_GeV"])

    disjoint_smbh = m_hi < smbh_lo or m_lo > smbh_hi
    disjoint_stellar = m_hi < st_lo or m_lo > st_hi

    if disjoint_smbh and disjoint_stellar:
        return {
            "status": "WITHIN_SCREEN",
            "reason": "Mass interval lies outside both SMBH and stellar BHSR bands.",
        }

    if disjoint_smbh and quenched_thresholds and f_hi < min(quenched_thresholds):
        return {
            "status": "WITHIN_SCREEN",
            "reason": "Deeply self-interaction quenched below 0.05 * f_CD_min across all BHs.",
        }

    if disjoint_stellar and f_hi < smbh_f_floor:
        return {
            "status": "WITHIN_SCREEN",
            "reason": "Below SMBH self-interaction threshold f_pert < 1e15 GeV and outside stellar band.",
        }

    if straddling_bhs:
        return {
            "status": "OPEN",
            "reason": f"Interval overlaps or straddles conservative m=1 boundary for {straddling_bhs}.",
            "straddling_bhs": straddling_bhs,
        }

    in_smbh_band = m_lo >= smbh_lo and m_hi <= smbh_hi and f_lo >= smbh_f_floor
    if in_smbh_band:
        return {
            "status": "FLAGGED_SENSITIVITY",
            "reason": "Lies in SMBH sensitivity band with f_pert >= 1e15 GeV (not a Day-0 exclusion).",
        }

    if extended_m_bhs:
        return {
            "status": "FLAGGED_SENSITIVITY",
            "reason": f"Lies in extended m>=2 regime (0.15 < alpha <= 0.66) for {extended_m_bhs}.",
            "extended_bhs": extended_m_bhs,
        }

    return {
        "status": "OPEN",
        "reason": "Straddles sensitivity band boundary or intermediate quenching margin.",
    }


def evaluate_qcd_axion(cfg: dict[str, Any], gate: dict[str, Any]) -> dict[str, Any]:
    """Evaluate scoped QCD axion neutron-star cooling, ADMX DFSZ, and DMRadio-GUT tag."""
    if not cfg.get("applicable", True):
        return {
            "status": "NOT_APPLICABLE",
            "reason": "QCD axion corridor marked not applicable.",
            "dmradio_gut_target": False,
        }
    if cfg.get("scope_verified") is not True or cfg.get("f_a_GeV") is None:
        return {
            "status": "OPEN",
            "reason": "Missing f_a_GeV or unverified QCD coupling scope.",
            "dmradio_gut_target": False,
        }

    f_lo, f_hi = parse_interval(cfg["f_a_GeV"], "qcd_axion.f_a_GeV", positive=True)
    model_class = cfg.get("model_class", "")
    qcd = gate["primary_sources"]["qcd_axion_corridor"]

    m_base = float(qcd["m_a_at_1e12_GeV_uEV"]) * 1e-6
    m_sig = float(qcd["m_a_sigma_total_uEV"]) * 1e-6
    m_lo_eV = (m_base - m_sig) * (1e12 / f_hi)
    m_hi_eV = (m_base + m_sig) * (1e12 / f_lo)

    dm_lo_eV = float(qcd["dmradio_gut_forecast_band_neV"][0]) * 1e-9
    dm_hi_eV = float(qcd["dmradio_gut_forecast_band_neV"][1]) * 1e-9
    dmradio_target = not (m_hi_eV < dm_lo_eV or m_lo_eV > dm_hi_eV)

    ksvz_limit_eV = float(qcd["ksvz_m_a_upper_95_meV"]) * 1e-3
    admx_lo_eV = float(qcd["admx_dfsz_current_band_uEV"][0]) * 1e-6
    admx_hi_eV = float(qcd["admx_dfsz_current_band_uEV"][1]) * 1e-6

    if model_class == "KSVZ":
        if m_lo_eV > ksvz_limit_eV:
            return {
                "status": "EXCLUDED_95",
                "reason": "KSVZ QCD axion m_a_min exceeds 16 meV isolated NS cooling 95% bound.",
                "m_a_eV_box": [m_lo_eV, m_hi_eV],
                "dmradio_gut_target": dmradio_target,
            }
        if m_hi_eV < ksvz_limit_eV:
            return {
                "status": "WITHIN_SCREEN",
                "reason": "KSVZ QCD axion m_a_max lies strictly below 16 meV NS cooling 95% bound.",
                "m_a_eV_box": [m_lo_eV, m_hi_eV],
                "dmradio_gut_target": dmradio_target,
            }
        return {
            "status": "OPEN",
            "reason": "KSVZ QCD axion mass interval straddles 16 meV NS cooling threshold.",
            "m_a_eV_box": [m_lo_eV, m_hi_eV],
            "dmradio_gut_target": dmradio_target,
        }

    if model_class == "DFSZ":
        dm_frac = cfg.get("local_dm_fraction")
        if dm_frac is not None:
            frac_lo, _ = parse_interval(dm_frac, "qcd_axion.local_dm_fraction", positive=False)
            if frac_lo >= 1.0 and m_lo_eV >= admx_lo_eV and m_hi_eV <= admx_hi_eV:
                return {
                    "status": "EXCLUDED_95",
                    "reason": "DFSZ 100% DM lies inside ADMX narrow haloscope band [2.66, 3.31] ueV.",
                    "m_a_eV_box": [m_lo_eV, m_hi_eV],
                    "dmradio_gut_target": dmradio_target,
                }
        return {
            "status": "OPEN",
            "reason": "DFSZ cooling bound outside KSVZ-only 16 meV scope; explicit DFSZ cooling likelihood required.",
            "m_a_eV_box": [m_lo_eV, m_hi_eV],
            "dmradio_gut_target": dmradio_target,
        }

    return {
        "status": "OPEN",
        "reason": f"Unsupported or unspecified QCD axion model_class {model_class!r}.",
        "m_a_eV_box": [m_lo_eV, m_hi_eV],
        "dmradio_gut_target": dmradio_target,
    }


def evaluate_ula(cfg: dict[str, Any], gate: dict[str, Any]) -> dict[str, Any]:
    """Evaluate ULA CMB+LSS structure corridor against Rogers et al. Table 2."""
    if not cfg.get("applicable", True):
        return {"status": "NOT_APPLICABLE", "reason": "ULA corridor marked not applicable."}
    if cfg.get("scope_verified") is not True or cfg.get("omega_a_h2") is None or cfg.get("m_a_eV") is None:
        return {"status": "OPEN", "reason": "Missing m_a_eV, omega_a_h2, or scope_verified."}

    m_val = _parse_number(cfg["m_a_eV"], "ula.m_a_eV", positive=True)
    om_lo, om_hi = parse_interval(cfg["omega_a_h2"], "ula.omega_a_h2", positive=False)
    ula = gate["primary_sources"]["ula_structure_corridor"]
    masses = [float(x) for x in ula["masses_eV"]]
    limits = [float(x) for x in ula["planck_plus_boss_omega_a_h2_upper_95"]]

    matched_idx = None
    for idx, mass_tab in enumerate(masses):
        if abs(m_val - mass_tab) <= 1e-9 * mass_tab:
            matched_idx = idx
            break

    if matched_idx is None:
        return {
            "status": "OPEN",
            "reason": "ULA mass lies outside exact Rogers et al. Table 2 grid (no unverified interpolation).",
        }

    limit = limits[matched_idx]
    caveat_1e26 = abs(masses[matched_idx] - 1e-26) <= 1e-35
    if om_lo > limit:
        return {
            "status": "EXCLUDED_95",
            "reason": f"Omega_a h^2 lower bound {om_lo} exceeds Planck+BOSS 95% ceiling {limit}.",
            "boss_caveat_1e26": caveat_1e26,
        }
    if om_hi < limit:
        return {
            "status": "WITHIN_SCREEN",
            "reason": f"Omega_a h^2 upper bound {om_hi} is below Planck+BOSS 95% ceiling {limit}.",
            "boss_caveat_1e26": caveat_1e26,
        }
    return {
        "status": "OPEN",
        "reason": f"Omega_a h^2 interval straddles Planck+BOSS 95% ceiling {limit}.",
        "boss_caveat_1e26": caveat_1e26,
    }


def reduce_overall_verdict(sub_verdicts: dict[str, str]) -> str:
    """Pure grade-driven Day-0 overall status reducer."""
    for key, grade in sub_verdicts.items():
        if grade not in VALID_SUB_VERDICTS:
            raise ValueError(f"Invalid sub-corridor grade {grade!r} for {key!r}")

    grades = list(sub_verdicts.values())
    if "EXCLUDED_95" in grades:
        return "EXCLUDED"
    if "OPEN" in grades:
        return "OPEN"
    applicable = [g for g in grades if g != "NOT_APPLICABLE"]
    if not applicable:
        return "OPEN"
    if "FLAGGED_SENSITIVITY" in applicable:
        return "FLAGGED_FOR_FOLLOWUP"
    if all(g == "WITHIN_SCREEN" for g in applicable):
        return "SURVIVES_DAY0"
    return "OPEN"


def evaluate_candidate(candidate: dict[str, Any], gate: dict[str, Any]) -> dict[str, Any]:
    """Evaluate a full candidate payload against the frozen design gate."""
    bhsr_res = evaluate_bhsr(candidate.get("bhsr", {"applicable": False}), gate)
    qcd_res = evaluate_qcd_axion(candidate.get("qcd_axion", {"applicable": False}), gate)
    ula_res = evaluate_ula(candidate.get("ula", {"applicable": False}), gate)

    sub_verdicts = {
        "bhsr": bhsr_res["status"],
        "qcd_cooling": qcd_res["status"],
        "ula_structure": ula_res["status"],
    }
    overall_status = reduce_overall_verdict(sub_verdicts)
    return {
        "overall_status": overall_status,
        "sub_verdicts": sub_verdicts,
        "bhsr": bhsr_res,
        "qcd_cooling": qcd_res,
        "ula_structure": ula_res,
        "dmradio_gut_target": bool(qcd_res.get("dmradio_gut_target", False)),
    }
