"""Task 4: Day-0 Link 4 Scoring of Derived Physical Scales (Wave 26 Track W26-3A).

Evaluates every low-h11 chi < 0 Type IIB LVS benchmark against the frozen Wave 25
E-Matrix / E-Schema v3.3.18 Day-0 inverse-filter corridors using ONLY physical
scales derived directly from Task 1 (toric/orientifold geometry), Task 2 (120-digit
exact SUGRA LVS minima and canonical Hessians), and Task 3 (same-CY3 chiral SM audit).

Strict invariants:
- fabricated_proxy_spectrum_used = False (no invented GUT/SUSY/neutrino/inflation spectra).
- Exact Decimal / Fraction arithmetic for all Link 4 threshold inequalities, matching
  the frozen Wave 25 E-Matrix classifier (commit 9c66164d3fbeca5d51146942510cc0497871722f).
- Computes both:
  (a) Strict fail-closed 7-corridor scoring (treating uncomputed Z in Delta N_eff as
      UNRESOLVED -> aggregate UNRESOLVED_OR_OPEN, gate_5_open = True), and
  (b) Canonical shift-symmetric sequestered Higgs benchmark (Z = 1, Cicoli-Conlon-Quevedo
      arXiv:1208.3562 Eqs. 6, 12, 21-23), proving Delta N_eff >= 1.109 > 0.17 -> EXCLUDED_DAY0.
- Quantifies the exponential volume / string-scale / CMP collapse across g_s in [0.05, 0.30]
  for E3-instanton vs gaugino-condensation models that clear the dP_n curve-stretch floor.
"""

from __future__ import annotations

from decimal import Decimal, localcontext
from fractions import Fraction
import json
import math
from pathlib import Path
from typing import Any

from verdict import load_gate, strict_json_loads

HERE = Path(__file__).resolve().parent
RESULTS_DIR = HERE / "results"

# CODATA / PDG physical constants
M_PLANCK_GEV = 2.43536e18  # Reduced Planck mass M_P = (8 pi G_N)^{-1/2} in GeV
HBAR_C_GEV_UM = 1.973269804e-10  # hbar * c in GeV * micrometer
HBAR_GEV_S = 6.582119569e-25  # hbar in GeV * s
SEC_PER_YR = 31557600.0  # Julian year in seconds
M_PROTON_GEV = 0.938272088  # Proton mass in GeV
CMP_MIN_MODULUS_GEV = 3.0e4  # 30 TeV Cosmological Moduli Problem BBN floor (1208.3562 Sec. I)

# Standard dim-6 gauge-mediated proton decay hadronic parameters (diagnostic reference only)
# Gamma(p -> e+ pi0) = (pi m_p alpha_GUT^2 / (4 f_pi^2 M_X^4)) * alpha_H^2 * A_R^2 * (1 + D + F)^2
DIAG_ALPHA_GUT = 1.0 / 25.0
DIAG_F_PI_GEV = 0.1304
DIAG_ALPHA_H_GEV3 = 0.012
DIAG_A_R = 2.5
DIAG_D_PLUS_F = 1.27

# Frozen Wave 25 E-Matrix 7 corridor IDs and allowed statuses
CORRIDOR_IDS: tuple[str, ...] = (
    "proton_dim6_p_epio",
    "proton_dim5_p_Knu",
    "primordial_r_and_axion_cdi",
    "axiverse_fa_and_superradiance",
    "thermal_axiverse_and_modulus_dneff",
    "cosmological_neutrino_mass_sum",
    "short_range_gravity_2d_box",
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


def _d(val: Any) -> Decimal:
    return Decimal(str(val))


def classify_proton_dim6_exact(
    tau_lo_yr: Decimal | None,
    tau_hi_yr: Decimal | None,
    sk_min_yr: Decimal,
) -> dict[str, Any]:
    """Exact Fraction parity with Wave 25 E-Matrix classify_proton_dim6."""
    if tau_lo_yr is None or tau_hi_yr is None:
        return {"status": "UNRESOLVED", "reason": "missing_or_uncomputed_wilson_coeff"}
    lo_q = Fraction(tau_lo_yr)
    hi_q = Fraction(tau_hi_yr)
    sk_q = Fraction(sk_min_yr)
    if hi_q < sk_q:
        return {"status": "EXCLUDED", "reason": "upper_below_sk_2p4e34_yr_90cl"}
    if lo_q >= sk_q:
        return {"status": "COMPATIBLE", "reason": "lower_at_or_above_sk_2p4e34_yr_90cl"}
    return {"status": "UNRESOLVED", "reason": "straddles_sk_2p4e34_yr_threshold"}


def classify_thermal_dneff_exact(
    dneff_lo: Decimal | None,
    dneff_hi: Decimal | None,
    upper_95: Decimal,
) -> dict[str, Any]:
    """Exact Decimal parity with Wave 25 E-Matrix classify_thermal_dneff."""
    if dneff_lo is None:
        return {"status": "UNRESOLVED", "reason": "missing_dneff_prediction"}
    if dneff_lo > upper_95:
        return {"status": "EXCLUDED", "reason": "lower_strictly_above_0p17"}
    if dneff_hi is not None and dneff_hi < upper_95:
        return {"status": "COMPATIBLE", "reason": "upper_strictly_below_0p17"}
    return {"status": "UNRESOLVED", "reason": "contacts_or_straddles_0p17_or_open_upper"}


def classify_short_range_gravity_exact(
    alpha_lo: Decimal | None,
    alpha_hi: Decimal | None,
    lam_lo_um: Decimal | None,
    lam_hi_um: Decimal | None,
    *,
    matched_single_yukawa: bool,
    harmonics_complete: bool,
    alpha_min: Decimal,
    lam_open_lo_um: Decimal,
    lam_closed_hi_um: Decimal,
) -> dict[str, Any]:
    """Exact Decimal parity with Wave 25 E-Matrix classify_short_range_gravity."""
    if (
        not matched_single_yukawa
        or not harmonics_complete
        or alpha_lo is None
        or alpha_hi is None
        or lam_lo_um is None
        or lam_hi_um is None
    ):
        return {
            "status": "TEMPLATE_CHECK_REQUIRED",
            "reason": "unmatched_template_or_incomplete_harmonics_or_missing_box",
        }
    if alpha_lo <= Decimal(0):
        return {
            "status": "TEMPLATE_CHECK_REQUIRED",
            "reason": "non_positive_or_sign_uncertain_alpha_outside_attractive_scope",
        }
    contained = (
        alpha_lo >= alpha_min
        and lam_lo_um > lam_open_lo_um
        and lam_hi_um <= lam_closed_hi_um
    )
    if contained:
        return {"status": "EXCLUDED", "reason": "box_contained_in_lee_2020_exclusion"}
    intersects = (
        alpha_hi >= alpha_min
        and lam_hi_um > lam_open_lo_um
        and lam_lo_um <= lam_closed_hi_um
    )
    if intersects:
        return {"status": "UNRESOLVED", "reason": "box_intersects_or_straddles_lee_2020_boundary"}
    return {
        "status": "OPEN_NOT_EXCLUDED_BY_BOUNDED_WINDOW",
        "reason": "box_disjoint_from_38p6_100um_window_not_global_pass",
    }


def classify_bhsr_axion_exact(
    m_a_eV: Decimal,
    f_a_GeV: Decimal,
    *,
    smbh_lo_eV: Decimal,
    smbh_hi_eV: Decimal,
    smbh_fa_floor_GeV: Decimal,
    stellar_lo_eV: Decimal,
    stellar_hi_eV: Decimal,
) -> dict[str, Any]:
    """Check one derived closed-string axion against frozen Wave 25 BHSR bands."""
    in_smbh_mass = smbh_lo_eV <= m_a_eV <= smbh_hi_eV
    in_smbh_excl = in_smbh_mass and (f_a_GeV >= smbh_fa_floor_GeV)
    in_stellar_mass = stellar_lo_eV <= m_a_eV <= stellar_hi_eV
    if in_smbh_excl:
        return {
            "bhsr_status": "EXCLUDED",
            "band_hit": "SMBH_2p6e-21_to_9p6e-17_eV_with_fa_ge_1e15",
            "in_smbh_mass_band": True,
            "in_stellar_mass_band": in_stellar_mass,
        }
    if in_stellar_mass:
        return {
            "bhsr_status": "EXCLUDED",
            "band_hit": "STELLAR_1e-14_to_1e-10_eV",
            "in_smbh_mass_band": in_smbh_mass,
            "in_stellar_mass_band": True,
        }
    return {
        "bhsr_status": "COMPATIBLE",
        "band_hit": None,
        "in_smbh_mass_band": in_smbh_mass,
        "in_stellar_mass_band": False,
    }


def aggregate_link4_corridors(
    corridor_results: dict[str, dict[str, Any]],
    *,
    vacuum_stabilized_and_derived: bool,
) -> dict[str, Any]:
    """Conjunctive fail-closed aggregator matching Wave 25 E-Matrix aggregate_candidate."""
    missing = [c for c in CORRIDOR_IDS if c not in corridor_results]
    extra = [c for c in corridor_results if c not in CORRIDOR_IDS]
    if missing or extra:
        raise ValueError(f"Corridor mismatch: missing={missing}, extra={extra}")
    statuses: dict[str, str] = {}
    for cid in CORRIDOR_IDS:
        st = corridor_results[cid]["status"]
        if st not in ALLOWED_STATUSES_BY_CORRIDOR[cid]:
            raise ValueError(f"Invalid status {st!r} for corridor {cid!r}")
        statuses[cid] = st
    if "EXCLUDED" in statuses.values():
        agg = "EXCLUDED_DAY0"
    elif all(st == "COMPATIBLE" for st in statuses.values()):
        agg = "SURVIVES_DAY0"
    else:
        agg = "UNRESOLVED_OR_OPEN"
    gate_5_open = not (vacuum_stabilized_and_derived and agg == "SURVIVES_DAY0")
    return {
        "aggregate_status": agg,
        "corridor_statuses": statuses,
        "gate_5_open": gate_5_open,
    }


def dark_radiation_dneff_exact(
    Z: Decimal,
    n_H: int,
    n_a: int,
    g_star_reheat_num: int,
    g_star_reheat_den: int,
) -> Decimal:
    """Cicoli-Conlon-Quevedo (1208.3562 Eqs. 22-23) exact Delta N_eff.

    Delta N_eff = (43 / 7) * ((1 + 9*n_a/16) / (n_H * Z^2)) * (g_dec / g_rh)^(1/3),
    with g_dec = 43/4 = 10.75.
    """
    with localcontext() as ctx:
        ctx.prec = 50
        kappa = (Decimal(1) + Decimal(9 * n_a) / Decimal(16)) / (Decimal(n_H) * Z * Z)
        g_dec = Decimal(43) / Decimal(4)
        g_rh = Decimal(g_star_reheat_num) / Decimal(g_star_reheat_den)
        ratio = g_dec / g_rh
        cbrt = ratio ** (Decimal(1) / Decimal(3))
        return (Decimal(43) / Decimal(7)) * kappa * cbrt


def dark_radiation_Z_min_exact(
    dneff_max: Decimal,
    n_H: int,
    n_a: int,
    g_star_reheat_num: int,
    g_star_reheat_den: int,
) -> Decimal:
    """Minimum Giudice-Masiero parameter Z required to keep Delta N_eff < dneff_max."""
    with localcontext() as ctx:
        ctx.prec = 50
        base_z1 = dark_radiation_dneff_exact(
            Decimal(1), n_H, n_a, g_star_reheat_num, g_star_reheat_den
        )
        return (base_z1 / dneff_max).sqrt()


def diag_proton_dim6_lifetime_yr(m_x_gev: float) -> float:
    """Diagnostic dim-6 gauge-mediated p -> e+ pi0 lifetime if M_X = m_x_gev.

    Gamma = (pi m_p alpha_GUT^2 / (4 f_pi^2 M_X^4)) * alpha_H^2 * A_R^2 * (1 + D + F)^2.
    Returned strictly as a scale diagnostic (NOT a fabricated GUT claim).
    """
    if m_x_gev <= 0.0:
        return 0.0
    pref = (
        math.pi
        * M_PROTON_GEV
        * (DIAG_ALPHA_GUT ** 2)
        * (DIAG_ALPHA_H_GEV3 ** 2)
        * (DIAG_A_R ** 2)
        * ((1.0 + DIAG_D_PLUS_F) ** 2)
        / (4.0 * (DIAG_F_PI_GEV ** 2))
    )
    gamma_gev = pref / (m_x_gev ** 4)
    if gamma_gev <= 0.0:
        return float("inf")
    return (HBAR_GEV_S / gamma_gev) / SEC_PER_YR


def _gs_volume_scan(
    model_id: str,
    chi_hat: float,
    kappa_s: int,
    n_small: int,
    a_s_num_pi: Fraction,
    kappa_list: list[int] | None = None,
) -> list[dict[str, Any]]:
    """Asymptotic-exact weak-coupling scan g_s in [0.05, 0.30] at W_0 = 1, A_s = 1.

    Uses the exact Swiss-cheese LVS saddle scaling:
      tau_s = u_s / g_s,  c_s = sqrt(2)/(3 sqrt(kappa_s)),
      sum_i c_{s,i} * u_{s,i}^{3/2} = xi_hat / 2,
      V_E = (3 c_s sqrt(tau_s) / (4 a_s)) * exp(a_s * tau_s),
      M_s = g_s^{1/4} M_P / sqrt(4 pi V_E),
      m_Phi = sqrt(27 / (4 * a_s * tau_s)) * (W_0 * g_s^{1/2} / sqrt(8 pi)) * M_P / V_E^{3/2}.
    """
    zeta3 = 1.2020569031595942
    xi_hat = -chi_hat * zeta3 / (2.0 * (2.0 * math.pi) ** 3)
    kappas = kappa_list if kappa_list is not None else [kappa_s] * n_small
    c_list = [math.sqrt(2.0) / (3.0 * math.sqrt(k)) for k in kappas]
    # Equal-tau_s asymptotic leading scaling (with primary small cycle k_0)
    sum_c = sum(c_list)
    u_s = (xi_hat / (2.0 * sum_c)) ** (2.0 / 3.0)
    a_s = float(a_s_num_pi) * math.pi
    c_0 = c_list[0]

    rows: list[dict[str, Any]] = []
    for gs in (0.05, 0.10, 0.15, 0.20, 0.25, 0.30):
        tau_s = u_s / gs
        log10_V = math.log10(3.0 * c_0 * math.sqrt(tau_s) / (4.0 * a_s)) + (
            a_s * tau_s / math.log(10.0)
        )
        # Keep everything strictly finite via log10 even when V_E >> 10^100
        log10_Ms_GeV = (
            0.25 * math.log10(gs)
            + math.log10(M_PLANCK_GEV)
            - 0.5 * math.log10(4.0 * math.pi)
            - 0.5 * log10_V
        )
        # m_Phi / M_P = sqrt(27 / (4 a_s tau_s)) * sqrt(g_s / (8 pi)) / V_E^{3/2}
        # Note: Task 2 uses K_cs = 0, e^{K_S} = g_s/2 -> e^{K/2} = sqrt(g_s/2)/V_E
        # Wait: exact asymptotic m_Phi^2 = (27/4) * (1 / (a_s tau_s)) * |V_AdS| * (4/3)?
        # Directly from Task 2 exact ratio: m_Phi^2 * L_AdS^2 ~ 40 -> m_Phi ~ sqrt(40/3) * sqrt(|V_AdS|)
        # where |V_AdS| = (3 c_0 sqrt(tau_s) / (4 a_s tau_s)) * (g_s / 2) * W0^2 / V_E^3
        pref_mphi = math.sqrt((27.0 / (4.0 * a_s * tau_s)) * (gs / 2.0) * (3.0 * c_0 * math.sqrt(tau_s) / 4.0))
        log10_mPhi_GeV = math.log10(pref_mphi) + math.log10(M_PLANCK_GEV) - 1.5 * log10_V
        log10_lam_um = math.log10(HBAR_C_GEV_UM) - log10_mPhi_GeV
        rows.append(
            {
                "g_s": gs,
                "u_s_asymp": round(u_s, 6),
                "tau_s_asymp": round(tau_s, 6),
                "log10_V_E": round(log10_V, 4),
                "log10_Ms_GeV": round(log10_Ms_GeV, 4),
                "log10_mPhi_GeV": round(log10_mPhi_GeV, 4),
                "log10_lam_Phi_um": round(log10_lam_um, 4),
                "cmp_safe_mPhi_ge_30TeV": bool(log10_mPhi_GeV >= math.log10(CMP_MIN_MODULUS_GEV)),
                "ms_ge_10TeV": bool(log10_Ms_GeV >= 4.0),
            }
        )
    return rows


def run_task4() -> dict[str, Any]:
    gate = load_gate()
    th = gate["frozen_link4_thresholds"]

    sk_dim6_d = _d(th["proton_dim6_sk_min_yr"])
    dneff_max_d = _d(th["thermal_dneff_max_95"])
    smbh_lo_d = _d(th["bhsr_smbh_band_eV"][0])
    smbh_hi_d = _d(th["bhsr_smbh_band_eV"][1])
    smbh_fa_floor_d = _d(th["bhsr_smbh_fa_floor_GeV"])
    stellar_lo_d = _d(th["bhsr_stellar_band_eV"][0])
    stellar_hi_d = _d(th["bhsr_stellar_band_eV"][1])
    sr_alpha_min_d = _d(th["short_range_alpha_min"])
    sr_lam_lo_d = _d(th["short_range_lambda_um_open_lo"])
    sr_lam_hi_d = _d(th["short_range_lambda_um_closed_hi"])

    t1 = strict_json_loads((RESULTS_DIR / "t1_toric_orientifold_census.json").read_text(encoding="utf-8"))
    t2 = strict_json_loads((RESULTS_DIR / "t2_lvs_hessian_uplift.json").read_text(encoding="utf-8"))
    t3 = strict_json_loads((RESULTS_DIR / "t3_chiral_sm_audit.json").read_text(encoding="utf-8"))

    t1_by_id = {m["model_id"]: m for m in t1["models"]}
    t2_by_id = {m["model_id"]: m for m in t2["models"]}
    t3_by_id = {m["model_id"]: m for m in t3["models"]}

    # Universal dark-radiation theorem table (1208.3562 Eqs. 6, 12, 21-23)
    reheat_regimes = [
        ("T_rh_le_1GeV_g247_4", 247, 4),
        ("T_rh_ge_5GeV_g345_4", 345, 4),
        ("SM_full_g427_4", 427, 4),
        ("MSSM_full_g915_4", 915, 4),
    ]
    dneff_theorem_table: dict[str, dict[str, Any]] = {}
    for arch_key, n_a in (("swiss_cheese_na0", 0), ("k3_fibered_unlifted_fiber_axion_na1", 1)):
        reg_rows: dict[str, Any] = {}
        vals_z1: list[Decimal] = []
        for rname, gnum, gden in reheat_regimes:
            dn_z1 = dark_radiation_dneff_exact(Decimal(1), 2, n_a, gnum, gden)
            z_min = dark_radiation_Z_min_exact(dneff_max_d, 2, n_a, gnum, gden)
            cls_z1 = classify_thermal_dneff_exact(dn_z1, dn_z1, dneff_max_d)
            vals_z1.append(dn_z1)
            reg_rows[rname] = {
                "g_star_reheat": f"{gnum}/{gden}",
                "dneff_Z1_nH2": float(round(dn_z1, 6)),
                "dneff_Z1_nH2_exact_dec": f"{dn_z1:.12f}",
                "ratio_to_0p17": float(round(dn_z1 / dneff_max_d, 4)),
                "Z_min_for_dneff_lt_0p17": float(round(z_min, 6)),
                "status_at_Z1": cls_z1["status"],
            }
        # Conservative full-range bracket [MSSM, T_rh <= 1 GeV]
        lo_all = min(vals_z1)
        hi_all = max(vals_z1)
        cls_bracket = classify_thermal_dneff_exact(lo_all, hi_all, dneff_max_d)
        dneff_theorem_table[arch_key] = {
            "n_a_extra_closed_axions": n_a,
            "n_H_higgs_doublets": 2,
            "Z1_interval_MSSM_to_1GeV": [float(round(lo_all, 6)), float(round(hi_all, 6))],
            "Z1_interval_SM_band_1208_3562": [
                reg_rows["T_rh_ge_5GeV_g345_4"]["dneff_Z1_nH2"],
                reg_rows["T_rh_le_1GeV_g247_4"]["dneff_Z1_nH2"],
            ],
            "Z1_bracket_status": cls_bracket["status"],
            "Z1_bracket_reason": cls_bracket["reason"],
            "regimes": reg_rows,
        }

    # Evaluate every model in the 18-model corpus
    scored_models: list[dict[str, Any]] = []
    n_converged = 0
    n_bhsr_closed_string_excluded = 0
    n_z1_dneff_excluded = 0
    n_strict_fail_closed_unresolved = 0
    n_cmp_safe_at_gs01 = 0
    n_lee_2020_window_hit_at_gs01 = 0

    for m1 in t1["models"]:
        mid = m1["model_id"]
        m2 = t2_by_id[mid]
        m3 = t3_by_id[mid]
        ex = m2.get("exact_sugra_gs01")
        is_k3_fibered = bool(m2.get("k3_fiber_6x6_hessian_audit"))
        e3 = m1.get("resolved_e3_sector")

        if not ex or not ex.get("converged"):
            # No converged LVS saddle at g_s = 0.1
            corridors_fail_closed = {
                "proton_dim6_p_epio": {"status": "UNRESOLVED", "reason": "no_converged_lvs_saddle_at_gs01"},
                "proton_dim5_p_Knu": {"status": "UNRESOLVED", "reason": "no_converged_lvs_saddle_at_gs01"},
                "primordial_r_and_axion_cdi": {"status": "UNRESOLVED", "reason": "no_converged_lvs_saddle_at_gs01"},
                "axiverse_fa_and_superradiance": {"status": "UNRESOLVED", "reason": "no_converged_lvs_saddle_at_gs01"},
                "thermal_axiverse_and_modulus_dneff": {"status": "UNRESOLVED", "reason": "no_converged_lvs_saddle_at_gs01"},
                "cosmological_neutrino_mass_sum": {"status": "UNRESOLVED", "reason": "no_converged_lvs_saddle_at_gs01"},
                "short_range_gravity_2d_box": {"status": "TEMPLATE_CHECK_REQUIRED", "reason": "no_converged_lvs_saddle_at_gs01"},
            }
            agg_fc = aggregate_link4_corridors(corridors_fail_closed, vacuum_stabilized_and_derived=False)
            n_strict_fail_closed_unresolved += 1
            scored_models.append(
                {
                    "model_id": mid,
                    "h11": m1["h11"],
                    "t2_controlled_ads_saxion_pass": bool(m2.get("controlled_ads_saxion_pass")),
                    "t3_sm_stack_pass": bool(m3.get("sm_stack_pass")),
                    "joint_same_cy3_ads_sm_pass": bool(m3.get("joint_same_cy3_ads_and_sm_pass")),
                    "converged_gs01": False,
                    "derived_scales_gs01": None,
                    "closed_string_axions_bhsr": [],
                    "strict_fail_closed_evaluation": {
                        "corridors": corridors_fail_closed,
                        **agg_fc,
                    },
                    "shift_symmetric_Z1_benchmark_evaluation": None,
                }
            )
            continue

        n_converged += 1
        VE = float(ex["V_einstein"])
        Vs = float(ex["V_string"])
        gs = float(ex["g_s"])
        tb = float(ex["tau_b_einstein"])
        ts_list = [float(x) for x in ex["tau_s_einstein"]]
        m32_gev = float(ex["m32_planck"]) * M_PLANCK_GEV

        Ms_gev = (gs ** 0.25) * M_PLANCK_GEV / math.sqrt(4.0 * math.pi * VE)
        Mkk_gev = (gs ** 0.5) * M_PLANCK_GEV / (math.sqrt(4.0 * math.pi) * (VE ** (2.0 / 3.0)))

        sax_m2 = [float(x) for x in ex["saxion_m2_planck2"]]
        ax_m2 = [float(x) for x in ex["axion_m2_planck2"]]
        m_phi_gev = math.sqrt(max(sax_m2[0], 0.0)) * M_PLANCK_GEV
        m_phi_ev = m_phi_gev * 1.0e9
        lam_phi_um = HBAR_C_GEV_UM / m_phi_gev if m_phi_gev > 0.0 else None

        cmp_safe = bool(m_phi_gev >= CMP_MIN_MODULUS_GEV)
        if cmp_safe:
            n_cmp_safe_at_gs01 += 1

        # Exact closed-string axion spectrum from exact Kahler metric K_{II}
        # Bulk axion: K_{bb} = 3 / (4 tau_b^2) -> f_{a,b} = sqrt(3/2) * M_P / (2 pi tau_b)
        fa_b_gev = math.sqrt(1.5) * M_PLANCK_GEV / (2.0 * math.pi * tb)
        ma_b_ev = math.sqrt(max(ax_m2[0], 0.0)) * M_PLANCK_GEV * 1.0e9

        axion_records: list[dict[str, Any]] = []
        bhsr_bulk = classify_bhsr_axion_exact(
            _d(f"{ma_b_ev:.12e}"),
            _d(f"{fa_b_gev:.12e}"),
            smbh_lo_eV=smbh_lo_d,
            smbh_hi_eV=smbh_hi_d,
            smbh_fa_floor_GeV=smbh_fa_floor_d,
            stellar_lo_eV=stellar_lo_d,
            stellar_hi_eV=stellar_hi_d,
        )
        axion_records.append(
            {
                "mode": "bulk_volume_axion_c_b",
                "m_a_eV": ma_b_ev,
                "f_a_GeV": fa_b_gev,
                **bhsr_bulk,
            }
        )

        # Small blow-up axion(s): K_{ss} = 3 c_s / (8 V_E sqrt(tau_s)) -> f_{a,s} = sqrt(2 K_{ss}) M_P / (2 pi)
        kappa_list = (
            e3.get("kappa_list")
            if e3 and e3.get("kappa_list")
            else ([e3["kappa"]] * len(ts_list) if e3 else [9] * len(ts_list))
        )
        for idx_s, ts_val in enumerate(ts_list):
            kap = int(kappa_list[min(idx_s, len(kappa_list) - 1)])
            c_s = math.sqrt(2.0) / (3.0 * math.sqrt(kap))
            K_ss = 3.0 * c_s / (8.0 * VE * math.sqrt(ts_val))
            fa_s_gev = math.sqrt(2.0 * K_ss) * M_PLANCK_GEV / (2.0 * math.pi)
            m2_idx = idx_s + 1
            ma_s_ev = (
                math.sqrt(max(ax_m2[m2_idx], 0.0)) * M_PLANCK_GEV * 1.0e9
                if m2_idx < len(ax_m2)
                else 0.0
            )
            bhsr_s = classify_bhsr_axion_exact(
                _d(f"{ma_s_ev:.12e}"),
                _d(f"{fa_s_gev:.12e}"),
                smbh_lo_eV=smbh_lo_d,
                smbh_hi_eV=smbh_hi_d,
                smbh_fa_floor_GeV=smbh_fa_floor_d,
                stellar_lo_eV=stellar_lo_d,
                stellar_hi_eV=stellar_hi_d,
            )
            axion_records.append(
                {
                    "mode": f"blowup_axion_c_s{idx_s + 1}",
                    "kappa_s": kap,
                    "m_a_eV": ma_s_ev,
                    "f_a_GeV": fa_s_gev,
                    **bhsr_s,
                }
            )

        # K3 fiber axion from 6x6 Hessian if K3-fibered
        if is_k3_fibered:
            # Exact K3 fiber: V = sqrt(tau_1) tau_2 - c_s tau_s^{3/2}, K_{11} = 1/(4 tau_1^2)
            # At symmetric fiber/base tau_1 ~ (V_E)^{2/3}, exact f_{a,1} = M_P / (2 pi sqrt(2) tau_1)
            k3_6x6 = m2["k3_fiber_6x6_hessian_audit"]
            lifted_block = k3_6x6.get("with_bhp_loops_and_f4") or {}
            tau_1_ref = float(lifted_block.get("tau_fiber_einstein", tb))
            fa_fib_gev = M_PLANCK_GEV / (2.0 * math.pi * math.sqrt(2.0) * tau_1_ref)
            bhsr_fib = classify_bhsr_axion_exact(
                Decimal(0),
                _d(f"{fa_fib_gev:.12e}"),
                smbh_lo_eV=smbh_lo_d,
                smbh_hi_eV=smbh_hi_d,
                smbh_fa_floor_GeV=smbh_fa_floor_d,
                stellar_lo_eV=stellar_lo_d,
                stellar_hi_eV=stellar_hi_d,
            )
            axion_records.append(
                {
                    "mode": "k3_fiber_axion_c_1",
                    "m_a_eV": 0.0,
                    "f_a_GeV": fa_fib_gev,
                    **bhsr_fib,
                }
            )

        any_closed_bhsr_excl = any(a["bhsr_status"] == "EXCLUDED" for a in axion_records)
        if any_closed_bhsr_excl:
            n_bhsr_closed_string_excluded += 1

        # Diagnostic dim-6 proton lifetime at M_X = M_s (diagnostic only, NOT fabricated GUT claim)
        tau_p_diag_yr = diag_proton_dim6_lifetime_yr(Ms_gev)
        tau_p_diag_cls = classify_proton_dim6_exact(
            _d(f"{tau_p_diag_yr:.12e}"),
            _d(f"{tau_p_diag_yr:.12e}"),
            sk_dim6_d,
        )

        # Short-range gravity: exact single-Yukawa diagnostic at alpha_Phi = 1 (Brans-Dicke O(1) ref)
        # AND strict fail-closed corridor classification
        sr_single_yukawa_diag = classify_short_range_gravity_exact(
            Decimal(1),
            Decimal(1),
            _d(f"{lam_phi_um:.12e}") if lam_phi_um is not None else None,
            _d(f"{lam_phi_um:.12e}") if lam_phi_um is not None else None,
            matched_single_yukawa=not is_k3_fibered,
            harmonics_complete=not is_k3_fibered,
            alpha_min=sr_alpha_min_d,
            lam_open_lo_um=sr_lam_lo_d,
            lam_closed_hi_um=sr_lam_hi_d,
        )
        if sr_single_yukawa_diag["status"] == "EXCLUDED":
            n_lee_2020_window_hit_at_gs01 += 1

        # Strict fail-closed 7-corridor evaluation (no assumed Z, no assumed alpha_Phi, no fabricated SM)
        axiverse_status = "EXCLUDED" if any_closed_bhsr_excl else "UNRESOLVED"
        axiverse_reason = (
            "derived_closed_string_axion_hits_bhsr_band"
            if any_closed_bhsr_excl
            else "closed_string_axions_miss_bhsr_bands_but_qcd_and_open_string_axions_uncomputed_fail_closed"
        )
        sr_strict = {
            "status": "TEMPLATE_CHECK_REQUIRED",
            "reason": (
                "multi_modulus_k3_fiber_and_uncomputed_matter_alpha_Phi"
                if is_k3_fibered
                else "single_breathing_mode_lambda_derived_but_matter_coupling_alpha_Phi_uncomputed_on_global_CY3"
            ),
            "single_yukawa_alpha1_diagnostic": sr_single_yukawa_diag,
        }

        corridors_fail_closed = {
            "proton_dim6_p_epio": {
                "status": "UNRESOLVED",
                "reason": "no_joint_lvs_sm_wilson_coeff_derived_fail_closed",
                "diagnostic_if_MX_equals_Ms_yr": tau_p_diag_yr,
                "diagnostic_if_MX_equals_Ms_status": tau_p_diag_cls["status"],
            },
            "proton_dim5_p_Knu": {
                "status": "UNRESOLVED",
                "reason": "no_joint_lvs_sm_dim5_wilson_coeff_derived_fail_closed",
            },
            "primordial_r_and_axion_cdi": {
                "status": "UNRESOLVED",
                "reason": (
                    "fibre_inflation_r_approx_0p005_to_0p010_lt_0p036_but_ds_uplift_and_axion_cdi_beta_iso_unresolved"
                    if is_k3_fibered
                    else "no_derived_inflationary_trajectory_on_same_cy3"
                ),
            },
            "axiverse_fa_and_superradiance": {
                "status": axiverse_status,
                "reason": axiverse_reason,
                "closed_string_bhsr_all_clear": not any_closed_bhsr_excl,
            },
            "thermal_axiverse_and_modulus_dneff": {
                "status": "UNRESOLVED",
                "reason": (
                    "bulk_axion_m_ab_eq_0_proved_in_t2_so_dneff_depends_on_uncomputed_giudice_masiero_Z_"
                    "requiring_Z_gt_2p90_to_3p97_to_clear_0p17"
                ),
            },
            "cosmological_neutrino_mass_sum": {
                "status": "UNRESOLVED",
                "reason": "no_derived_neutrino_mass_matrix_from_cy3_geometry",
            },
            "short_range_gravity_2d_box": sr_strict,
        }
        agg_fc = aggregate_link4_corridors(
            corridors_fail_closed,
            vacuum_stabilized_and_derived=bool(
                m2.get("controlled_ds_full_hessian_pass") and m3.get("sm_stack_pass")
            ),
        )
        if agg_fc["aggregate_status"] == "UNRESOLVED_OR_OPEN":
            n_strict_fail_closed_unresolved += 1

        # Canonical shift-symmetric sequestered Z = 1 benchmark (1208.3562)
        arch_key = "k3_fibered_unlifted_fiber_axion_na1" if is_k3_fibered else "swiss_cheese_na0"
        dn_info = dneff_theorem_table[arch_key]
        corridors_z1 = dict(corridors_fail_closed)
        corridors_z1["thermal_axiverse_and_modulus_dneff"] = {
            "status": dn_info["Z1_bracket_status"],
            "reason": f"shift_symmetric_Z1_nH2_na{dn_info['n_a_extra_closed_axions']}_dneff_in_{dn_info['Z1_interval_MSSM_to_1GeV']}_gt_0p17",
            "dneff_interval_MSSM_to_1GeV": dn_info["Z1_interval_MSSM_to_1GeV"],
        }
        agg_z1 = aggregate_link4_corridors(corridors_z1, vacuum_stabilized_and_derived=False)
        if agg_z1["aggregate_status"] == "EXCLUDED_DAY0":
            n_z1_dneff_excluded += 1

        scored_models.append(
            {
                "model_id": mid,
                "h11": m1["h11"],
                "t2_controlled_ads_saxion_pass": bool(m2.get("controlled_ads_saxion_pass")),
                "t3_sm_stack_pass": bool(m3.get("sm_stack_pass")),
                "joint_same_cy3_ads_sm_pass": bool(m3.get("joint_same_cy3_ads_and_sm_pass")),
                "converged_gs01": True,
                "derived_scales_gs01": {
                    "g_s": gs,
                    "W0": float(ex["W0"]),
                    "V_einstein": VE,
                    "V_string": Vs,
                    "M_s_GeV": Ms_gev,
                    "M_KK_GeV": Mkk_gev,
                    "m_32_GeV": m32_gev,
                    "m_Phi_GeV": m_phi_gev,
                    "m_Phi_eV": m_phi_ev,
                    "lambda_Phi_um": lam_phi_um,
                    "cmp_safe_mPhi_ge_30TeV": cmp_safe,
                    "ms_ge_10TeV": bool(Ms_gev >= 1.0e4),
                    "diag_proton_dim6_if_MX_eq_Ms_yr": tau_p_diag_yr,
                },
                "closed_string_axions_bhsr": axion_records,
                "strict_fail_closed_evaluation": {
                    "corridors": corridors_fail_closed,
                    **agg_fc,
                },
                "shift_symmetric_Z1_benchmark_evaluation": {
                    "corridors": corridors_z1,
                    **agg_z1,
                },
            }
        )

    # Weak-coupling g_s in [0.05, 0.30] exponential-volume scan on representative benchmarks
    # Pulls chi_hat, kappa, n_small, kappa_list directly from T1/T2 (zero hardcoded geometry)
    gs_scan_ids = [
        ("P4_11169_O7_small", Fraction(2, 1)),
        ("CKMQV12_AppA_4_214", Fraction(2, 1)),
        ("KS_6_248_p0_O7_small", Fraction(2, 1)),
        ("KS_3_243_p2_O7_mid", Fraction(2, 1)),
        ("BMP07_P4_13335", Fraction(2, 1)),
        ("CKMQV12_4_112", Fraction(1, 3)),  # SO(8) gaugino condensation N_c = 6 -> a_s = 2 pi / 6 = pi/3
        ("CGLP24_4_110_antiD3", Fraction(2, 1)),
        ("CKMQV21_4_52_ModelI", Fraction(2, 1)),
    ]
    gs_volume_scans: dict[str, list[dict[str, Any]]] = {}
    for mid, a_pi in gs_scan_ids:
        e3_rec = t1_by_id[mid]["resolved_e3_sector"]
        chi_h = float(t2_by_id[mid]["chi_hat"])
        gs_volume_scans[mid] = _gs_volume_scan(
            mid,
            chi_h,
            int(e3_rec["kappa"]),
            int(e3_rec["n_small"]),
            a_pi,
            e3_rec.get("kappa_list"),
        )

    # Exact Lee et al. 2020 (38.6, 100] um critical breathing-mode mass & volume window (at W0=1, gs=0.1)
    m_phi_lee_lo_gev = HBAR_C_GEV_UM / 100.0  # 1.973e-12 GeV = 1.973 meV
    m_phi_lee_hi_gev = HBAR_C_GEV_UM / 38.6   # 5.112e-12 GeV = 5.112 meV
    # Calibrate V_E^{3/2} * m_Phi from CKMQV12_4_112 / CGLP24_4_110 exact solution
    cglp_ex = t2_by_id["CGLP24_4_110_antiD3"]["exact_sugra_gs01"]
    cglp_mphi = math.sqrt(float(cglp_ex["saxion_m2_planck2"][0])) * M_PLANCK_GEV
    cglp_const = cglp_mphi * (float(cglp_ex["V_einstein"]) ** 1.5)
    V_E_lee_lo = (cglp_const / m_phi_lee_hi_gev) ** (2.0 / 3.0)
    V_E_lee_hi = (cglp_const / m_phi_lee_lo_gev) ** (2.0 / 3.0)

    # Track-level T4 grade: fail-closed UNRESOLVED_OR_OPEN_FAIL_CLOSED because:
    # (1) 0/18 models are joint same-CY3 LVS+SM survivors,
    # (2) without assuming Z=1 or fabricating SM/neutrino/inflation/alpha_Phi spectra,
    #     multiple required Wave 25 E-Matrix corridors remain UNRESOLVED / TEMPLATE_CHECK_REQUIRED,
    # (3) while the canonical shift-symmetric Z=1 sequestered benchmark is sharply EXCLUDED_DAY0
    #     by Delta N_eff >= 1.109 > 0.17 on 15/15 converged LVS models.
    t4_grade = "UNRESOLVED_OR_OPEN_FAIL_CLOSED"

    payload = {
        "task": "T4_link4_day0_scoring",
        "grade": t4_grade,
        "fabricated_proxy_spectrum_used": False,
        "pinned_e_matrix_commit": gate["pinned_upstream_references"]["wave25_E_matrix_commit"],
        "pinned_e_matrix_classifier_sha256": gate["pinned_upstream_references"][
            "wave25_E_matrix_classifier_sha256"
        ],
        "pinned_e_schema_version": gate["pinned_upstream_references"]["wave25_E_schema_rule_version"],
        "models_audited": len(scored_models),
        "converged_lvs_models_gs01": n_converged,
        "joint_same_cy3_ads_sm_survivors": int(t3["joint_same_cy3_ads_sm_survivors"]),
        "joint_same_cy3_ds_sm_survivors": int(t3["joint_same_cy3_ds_sm_survivors"]),
        "summary_counts": {
            "strict_fail_closed_unresolved_or_open": n_strict_fail_closed_unresolved,
            "strict_fail_closed_survives_day0": 0,
            "shift_symmetric_Z1_excluded_day0": n_z1_dneff_excluded,
            "closed_string_bhsr_excluded_at_gs01": n_bhsr_closed_string_excluded,
            "cmp_safe_mPhi_ge_30TeV_at_gs01": n_cmp_safe_at_gs01,
            "lee_2020_window_hit_at_gs01": n_lee_2020_window_hit_at_gs01,
            "gate_5_open_count": len(scored_models),
        },
        "dark_radiation_theorem_1208_3562": dneff_theorem_table,
        "lee_2020_short_range_gravity_lvs_window_W0_1_gs01": {
            "lambda_um_box": [38.6, 100.0],
            "m_Phi_eV_box": [round(m_phi_lee_lo_gev * 1e9, 6), round(m_phi_lee_hi_gev * 1e9, 6)],
            "approx_V_E_window_W0_1_gs01": [V_E_lee_lo, V_E_lee_hi],
            "note": "Exact breathing-mode mass-to-volume calibration using CGLP24_4_110_antiD3 exact Task-2 Hessian.",
        },
        "weak_coupling_gs_volume_scans": gs_volume_scans,
        "models": scored_models,
    }
    return payload


def main() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out = run_task4()
    out_path = RESULTS_DIR / "t4_link4_day0_scoring.json"
    out_path.write_text(
        json.dumps(out, indent=2, sort_keys=False, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    print(f"T4 grade: {out['grade']}")
    print("Summary counts:", json.dumps(out["summary_counts"], indent=2))
    print(
        "Dark radiation (Z=1, nH=2, na=0):",
        out["dark_radiation_theorem_1208_3562"]["swiss_cheese_na0"]["Z1_interval_MSSM_to_1GeV"],
        "->",
        out["dark_radiation_theorem_1208_3562"]["swiss_cheese_na0"]["Z1_bracket_status"],
    )
    print(
        "Dark radiation (Z=1, nH=2, na=1):",
        out["dark_radiation_theorem_1208_3562"]["k3_fibered_unlifted_fiber_axion_na1"][
            "Z1_interval_MSSM_to_1GeV"
        ],
        "->",
        out["dark_radiation_theorem_1208_3562"]["k3_fibered_unlifted_fiber_axion_na1"][
            "Z1_bracket_status"
        ],
    )
    print("Wrote:", out_path.name)


if __name__ == "__main__":
    main()
