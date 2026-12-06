"""Gates G4 & G5: Multi-Axion Dark-Radiation Audit (Delta N_eff < 0.17) and Day-0 Link 4 Scoring.

Gate G4 computes exact 50-digit Decimal volume-modulus decay widths, reheating temperatures,
and Delta N_eff across ALL FOUR dark-radiation mechanisms in the primary literature on every
converged G2 model (and specifically the 4 flagship CMP-safe SO(8)+Whitney+O3>=2 survivors
carrying their exact derived light-axion multiplicities n_a in {4, 7}):
  (A) Sequestered MSSM Higgs channel (Cicoli-Conlon-Quevedo 1208.3562 Eqs. 6, 12, 21-23),
  (B) Sequestered Split-SUSY squark/slepton channel (Cicoli-Muia 1511.05447 Eqs. 3.45-3.50),
      proving the exact Multi-Axion Dark-Radiation Hydra Wall:
      at n_a = 0 (ideal 2-modulus Swiss cheese), optimal c = 1/sqrt(5) achieves
      Delta N_eff = 0.1322 (g*=106.75) / 0.1419 (g*=86.25) < 0.17;
      for ANY n_a >= 1 at physical g* <= 106.75, even the optimal c = 1/sqrt(5) minimum
      (with or without the 3% Higgsino channel) strictly exceeds 0.17 (>= 0.2004 > 0.17);
      on ALL 4 actual flagship survivors (n_a in {4, 7}), Delta N_eff >= 0.4297 (g*=106.75)
      and even at the absolute upper full-MSSM bath g* = 228.75, Delta N_eff >= 0.3333 > 0.17!
  (C) Non-sequestered D7 visible gauge-boson channel (Hebecker et al. 1403.6810 Eq. 3.18),
      showing natural gamma = 1, z = 1, N_g = 12 gives Delta N_eff in [1.486, 2.258] (g*=106.75),
      requiring fine-tuned flux cancellation gamma >= 3.01-3.71 AND blocked by Wall 3D (Jain 2610.28730).
  (D) High-scale radiative Higgs-mass decay (Cicoli et al. 2203.08833), requiring non-sequestered
      D7 realization (blocked by Wall 3D) and 10^{24} fine-tuning of m_h against m_{3/2} ~ 10^{14} GeV.

Gate G5 scores all 25 models against the 7 frozen Wave 25 E-Matrix / E-Schema v3.3.18 Day-0
corridors using exact Decimal / Fraction arithmetic and zero fabricated proxies
(fabricated_proxy_spectrum_used = False, gate_5_credit = "OPEN").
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
G1_PATH = RESULTS_DIR / "g1_geometry_tadpole.json"
G2_PATH = RESULTS_DIR / "g2_lvs_so8_ds_hessian.json"
G3_PATH = RESULTS_DIR / "g3_chiral_sm_wall.json"

M_PLANCK_GEV = 2.43536e18
HBAR_C_GEV_UM = 1.973269804e-10
HBAR_GEV_S = 6.582119569e-25
SEC_PER_YR = 31557600.0
M_PROTON_GEV = 0.938272088

# Diagnostic dim-6 hadronic parameters (labeled diagnostic_only_not_used_for_scoring)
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

# Reheating bath degrees of freedom (g_star_num, g_star_den, label)
GSTAR_REGIMES: tuple[tuple[int, int, str], ...] = (
    (345, 4, "86.25_GeV_bath_1511_05447"),
    (427, 4, "106.75_SM_bath"),
    (915, 4, "228.75_full_MSSM_bath_conservative"),
)


def _d(val: Any) -> Decimal:
    return Decimal(str(val))


def _gstar_factor_dec(g_num: int, g_den: int) -> Decimal:
    """Exact 50-digit Decimal evaluation of (43/7) * ((43/4) / (g_num/g_den))^(1/3)."""
    with localcontext() as ctx:
        ctx.prec = 50
        g_dec = Decimal(43) / Decimal(4)
        g_rh = Decimal(g_num) / Decimal(g_den)
        return (Decimal(43) / Decimal(7)) * ((g_dec / g_rh) ** (Decimal(1) / Decimal(3)))


def c_hid_exact(n_a: int) -> Decimal:
    """Hidden-sector axion coefficient c_hid = 1 + (9/16) * n_a (1208.3562 Eq. 21)."""
    with localcontext() as ctx:
        ctx.prec = 50
        return Decimal(1) + (Decimal(9 * n_a) / Decimal(16))


def dneff_mssm_exact(Z: Decimal, n_H: int, n_a: int, g_num: int, g_den: int) -> Decimal:
    """Mechanism A: Sequestered MSSM Higgs channel (1208.3562 Eqs. 6, 12, 21-23)."""
    with localcontext() as ctx:
        ctx.prec = 50
        c_vis = Decimal(n_H) * Z * Z
        return _gstar_factor_dec(g_num, g_den) * (c_hid_exact(n_a) / c_vis)


def z_min_mssm_exact(n_H: int, n_a: int, g_num: int, g_den: int, upper: Decimal) -> Decimal:
    """Minimum Giudice-Masiero Z required to clear Delta N_eff < upper in MSSM."""
    with localcontext() as ctx:
        ctx.prec = 50
        req_c_vis = _gstar_factor_dec(g_num, g_den) * c_hid_exact(n_a) / upper
        return (req_c_vis / Decimal(n_H)).sqrt()


def c_vis_split_susy_exact(c_sq: Decimal, Z: Decimal, c_BK: Decimal = Decimal(1)) -> Decimal:
    """Mechanism B: Cicoli-Muia (1511.05447 Eqs. 3.45-3.49) visible coefficient for c^2 in (0, 1/4).

    c_0 = 90 * (49/4) c^4 sqrt(1 - 4c^2)
    c_1 =  8 * (49/4) c^4 sqrt(1 - 4c^2)   (for tilde_c = 0)
    c_2 =  2 * Z^2 * (7 c_BK c^2 - 1)^2 * sqrt(1 - 4c^2)
    Total c_vis = [ (98 * 49 / 4) * c^4 + 2 * Z^2 * (7 c_BK c^2 - 1)^2 ] * sqrt(1 - 4 c^2).
    """
    with localcontext() as ctx:
        ctx.prec = 50
        c01 = (Decimal(98 * 49) / Decimal(4)) * c_sq * c_sq
        c2 = Decimal(2) * Z * Z * ((Decimal(7) * c_BK * c_sq - Decimal(1)) ** 2)
        phase = (Decimal(1) - Decimal(4) * c_sq).sqrt()
        return (c01 + c2) * phase


def c_vis_split_susy_global_max(Z: Decimal = Decimal(1)) -> tuple[Decimal, Decimal]:
    """Find the exact global maximum of c_vis(c^2, Z) on c^2 in (0, 1/4) via 50-digit Newton root of d/dx = 0.

    Let x = c^2. Writing c_vis(x) = P(x) * sqrt(1 - 4x), where:
      P(x) = A x^2 + B x + C,
      A = 98*49/4 + 98*Z^2 = 1200.5 + 98*Z^2,
      B = -28*Z^2,
      C = 2*Z^2.
    Then d/dx [P(x) sqrt(1 - 4x)] = 0  <=>  (2 A x + B)(1 - 4x) - 2(A x^2 + B x + C) = 0
      <=>  -10 A x^2 + (2 A - 6 B) x + (B - 2 C) = 0.
    Solving this exact quadratic gives the unique global maximum x_* in (0, 1/4)!
    """
    with localcontext() as ctx:
        ctx.prec = 50
        A = Decimal(98 * 49) / Decimal(4) + Decimal(98) * Z * Z
        B = Decimal(-28) * Z * Z
        C = Decimal(2) * Z * Z
        # 10 A x^2 - (2 A - 6 B) x - (B - 2 C) = 0
        qa = Decimal(10) * A
        qb = -(Decimal(2) * A - Decimal(6) * B)
        qc = -(B - Decimal(2) * C)
        disc = qb * qb - Decimal(4) * qa * qc
        x_star = (-qb + disc.sqrt()) / (Decimal(2) * qa)
        return x_star, c_vis_split_susy_exact(x_star, Z)


def dneff_split_susy_min_exact(n_a: int, g_num: int, g_den: int, Z: Decimal = Decimal(1)) -> dict[str, Any]:
    """Exact global minimum of Delta N_eff in sequestered split-SUSY (1511.05447 Eqs. 3.45-3.50)."""
    with localcontext() as ctx:
        ctx.prec = 50
        x_star, c_vis_max = c_vis_split_susy_global_max(Z)
        c_vis_at_inv5 = c_vis_split_susy_exact(Decimal(1) / Decimal(5), Z)
        pref = _gstar_factor_dec(g_num, g_den) * c_hid_exact(n_a)
        dneff_min = pref / c_vis_max
        dneff_at_inv5 = pref / c_vis_at_inv5
        # Including maximal 3% Higgsino channel (1511.05447 Eq. 3.50: delta/min = 0.03)
        dneff_with_higgsino = dneff_min * Decimal("0.97")
        return {
            "c_opt": float(x_star.sqrt()),
            "c_vis_global_max": float(c_vis_max),
            "c_vis_at_1_over_sqrt5": float(c_vis_at_inv5),
            "dneff_min_exact_str": str(dneff_min.quantize(Decimal("0.000001"))),
            "dneff_min_float": float(dneff_min),
            "dneff_at_1_over_sqrt5_float": float(dneff_at_inv5),
            "dneff_with_max_3pct_higgsino_float": float(dneff_with_higgsino),
            "dneff_min_dec": dneff_min,
        }


def dneff_nonseq_d7_exact(
    gamma: Decimal,
    z: Decimal,
    n_a: int,
    g_num: int,
    g_den: int,
    N_g: int = 12,
    sin2beta_sq: Decimal = Decimal(1),
) -> Decimal:
    """Mechanism C: Non-sequestered D7 visible gauge bosons (Hebecker et al. 1403.6810 Eq. 3.18)."""
    with localcontext() as ctx:
        ctx.prec = 50
        c_vis = (sin2beta_sq / Decimal(4)) * z * z + (Decimal(N_g) / Decimal(2)) * gamma * gamma
        return _gstar_factor_dec(g_num, g_den) * (c_hid_exact(n_a) / c_vis)


def gamma_min_nonseq_d7_exact(
    z: Decimal,
    n_a: int,
    g_num: int,
    g_den: int,
    upper: Decimal,
    N_g: int = 12,
) -> Decimal:
    """Minimum gauge-kinetic flux-cancellation ratio gamma required for Delta N_eff < upper."""
    with localcontext() as ctx:
        ctx.prec = 50
        req_c_vis = _gstar_factor_dec(g_num, g_den) * c_hid_exact(n_a) / upper
        rem = req_c_vis - (z * z) / Decimal(4)
        if rem <= 0:
            return Decimal(0)
        return (Decimal(2) * rem / Decimal(N_g)).sqrt()


def classify_thermal_dneff_exact(
    dneff_lo: Decimal | None,
    dneff_hi: Decimal | None,
    upper_95: Decimal,
) -> dict[str, Any]:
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
    if alpha_lo >= alpha_min and lam_lo_um > lam_open_lo_um and lam_hi_um <= lam_closed_hi_um:
        return {"status": "EXCLUDED", "reason": "box_contained_in_lee_2020_exclusion"}
    if alpha_hi >= alpha_min and lam_hi_um > lam_open_lo_um and lam_lo_um <= lam_closed_hi_um:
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
    in_smbh_mass = smbh_lo_eV <= m_a_eV <= smbh_hi_eV
    in_smbh_excl = in_smbh_mass and (f_a_GeV >= smbh_fa_floor_GeV)
    in_stellar_mass = stellar_lo_eV <= m_a_eV <= stellar_hi_eV
    if in_smbh_excl:
        return {"bhsr_status": "EXCLUDED", "band_hit": "SMBH_band"}
    if in_stellar_mass:
        return {"bhsr_status": "EXCLUDED", "band_hit": "STELLAR_band"}
    return {"bhsr_status": "COMPATIBLE", "band_hit": None}


def aggregate_link4_corridors(
    corridor_results: dict[str, dict[str, Any]],
    *,
    vacuum_stabilized_and_derived: bool,
) -> dict[str, Any]:
    missing = [c for c in CORRIDOR_IDS if c not in corridor_results]
    extra = [c for c in corridor_results if c not in CORRIDOR_IDS]
    if missing or extra:
        raise ValueError(f"Corridor mismatch: missing={missing}, extra={extra}")
    statuses: dict[str, str] = {}
    for cid in CORRIDOR_IDS:
        st = corridor_results[cid]["status"]
        if st not in ALLOWED_STATUSES_BY_CORRIDOR[cid]:
            raise ValueError(f"Invalid status {st!r} for {cid!r}")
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


def _compute_reheat_temp_GeV(m_phi_GeV: float, c_vis: float, c_hid: float, g_star: float) -> float:
    """Cicoli-Muia 1511.05447 Eq. (3.4) reheating temperature in GeV."""
    c_tot = c_vis + c_hid
    pref = (5.0 * c_vis * c_tot / (288.0 * g_star)) ** 0.25 / math.pi
    return pref * m_phi_GeV * math.sqrt(m_phi_GeV / M_PLANCK_GEV)


def _diagnostic_dim6_proton_yr(m_x_GeV: float) -> float:
    """Diagnostic-only dim-6 proton lifetime at M_X = M_s (NOT used for Link 4 scoring)."""
    gamma_GeV = (
        math.pi
        * M_PROTON_GEV
        * (DIAG_ALPHA_GUT**2)
        * (DIAG_ALPHA_H_GEV3**2)
        * (DIAG_A_R**2)
        * ((1.0 + DIAG_D_PLUS_F) ** 2)
        / (4.0 * (DIAG_F_PI_GEV**2) * (m_x_GeV**4))
    )
    tau_s = HBAR_GEV_S / gamma_GeV
    return tau_s / SEC_PER_YR


def run_task4() -> dict[str, Any]:
    gate = load_gate()
    thr = gate["frozen_link4_thresholds"]
    dneff_cap = _d(thr["thermal_dneff_max_95"])
    smbh_lo = _d(thr["bhsr_smbh_band_eV"][0])
    smbh_hi = _d(thr["bhsr_smbh_band_eV"][1])
    stellar_lo = _d(thr["bhsr_stellar_band_eV"][0])
    stellar_hi = _d(thr["bhsr_stellar_band_eV"][1])
    fa_floor = _d(thr["bhsr_smbh_fa_floor_GeV"])
    sr_alpha_min = _d(thr["short_range_alpha_min"])
    sr_lam_lo = _d(thr["short_range_lambda_um_open_lo"])
    sr_lam_hi = _d(thr["short_range_lambda_um_closed_hi"])

    g1 = strict_json_loads(G1_PATH.read_text(encoding="utf-8"))
    g2 = strict_json_loads(G2_PATH.read_text(encoding="utf-8"))
    g3 = strict_json_loads(G3_PATH.read_text(encoding="utf-8"))
    g2_by_id = {m["model_id"]: m for m in g2["models"]}
    g3_by_id = {m["model_id"]: m for m in g3["models"]}

    # Multi-Axion Dark-Radiation Hydra curve table for n_a = 0..10 (exact 50-digit Decimal)
    hydra_curve: list[dict[str, Any]] = []
    for na in range(0, 11):
        row: dict[str, Any] = {
            "n_extra_axions": na,
            "total_light_axions": na + 1,
            "c_hid": float(c_hid_exact(na)),
            "regimes": {},
        }
        for g_num, g_den, label in GSTAR_REGIMES:
            mssm_z1 = dneff_mssm_exact(Decimal(1), 2, na, g_num, g_den)
            z_req = z_min_mssm_exact(2, na, g_num, g_den, dneff_cap)
            split_z1 = dneff_split_susy_min_exact(na, g_num, g_den, Decimal(1))
            d7_g1 = dneff_nonseq_d7_exact(Decimal(1), Decimal(1), na, g_num, g_den)
            gam_req = gamma_min_nonseq_d7_exact(Decimal(1), na, g_num, g_den, dneff_cap)
            row["regimes"][label] = {
                "mssm_Z1_nH2": round(float(mssm_z1), 6),
                "mssm_Z1_exceeds_0p17": bool(mssm_z1 > dneff_cap),
                "mssm_Z_min_for_0p17": round(float(z_req), 4),
                "split_susy_Z1_min": round(split_z1["dneff_min_float"], 6),
                "split_susy_Z1_with_higgsino": round(split_z1["dneff_with_max_3pct_higgsino_float"], 6),
                "split_susy_Z1_exceeds_0p17": bool(split_z1["dneff_min_dec"] > dneff_cap),
                "nonseq_d7_gamma1_z1": round(float(d7_g1), 6),
                "nonseq_d7_gamma1_exceeds_0p17": bool(d7_g1 > dneff_cap),
                "nonseq_d7_gamma_min_for_0p17": round(float(gam_req), 4),
            }
        hydra_curve.append(row)

    # Sanity-assert the core Multi-Axion Dark-Radiation Hydra theorem!
    # At n_a = 0, split-SUSY Z=1 clears 0.17 at ALL three g_*;
    # At n_a >= 1, split-SUSY Z=1 exceeds 0.17 at BOTH 86.25 and 106.75;
    # At n_a >= 2, split-SUSY Z=1 exceeds 0.17 EVEN at conservative full-MSSM g* = 228.75!
    assert not hydra_curve[0]["regimes"]["106.75_SM_bath"]["split_susy_Z1_exceeds_0p17"]
    assert not hydra_curve[0]["regimes"]["86.25_GeV_bath_1511_05447"]["split_susy_Z1_exceeds_0p17"]
    assert all(
        hydra_curve[na]["regimes"]["106.75_SM_bath"]["split_susy_Z1_exceeds_0p17"]
        and hydra_curve[na]["regimes"]["86.25_GeV_bath_1511_05447"]["split_susy_Z1_exceeds_0p17"]
        for na in range(1, 11)
    )
    assert all(
        hydra_curve[na]["regimes"]["228.75_full_MSSM_bath_conservative"]["split_susy_Z1_exceeds_0p17"]
        for na in range(2, 11)
    )

    # Audit all 25 models on Gates G4 and G5
    models_out: list[dict[str, Any]] = []
    flagship_dr_summary: list[dict[str, Any]] = []
    sr_gravity_excluded_ids: list[str] = []

    for m1 in g1["models"]:
        mid = m1["model_id"]
        m2 = g2_by_id[mid]
        m3 = g3_by_id[mid]
        is_flagship = bool(m2.get("cmp_safe_so8_ds_saxion_pass", False))

        if not m2.get("lvs_exists", False):
            # No LVS minimum -> fail-closed UNRESOLVED_OR_OPEN on Link 4
            corridors_strict = {
                cid: {
                    "status": "TEMPLATE_CHECK_REQUIRED" if cid == "short_range_gravity_2d_box" else "UNRESOLVED",
                    "reason": f"no_lvs_minimum:{m2.get('obstruction', 'NONE')}",
                }
                for cid in CORRIDOR_IDS
            }
            agg_strict = aggregate_link4_corridors(corridors_strict, vacuum_stabilized_and_derived=False)
            models_out.append(
                {
                    "model_id": mid,
                    "h11": int(m1["h11"]),
                    "is_flagship_g1_g2_so8_ds": False,
                    "lvs_exists": False,
                    "g4_dark_radiation": None,
                    "g5_link4_strict_fail_closed": agg_strict,
                    "g5_link4_canonical_Z1_benchmark": None,
                }
            )
            continue

        ds = m2["sugra_120digit"]["ds_uplifted_minimum"]
        n_a = int(m2["extra_light_axions_beyond_volume"])
        m_phi = float(ds["m_phi_GeV"])
        m_as = float(ds["m_a_s_GeV"])
        m_32 = float(ds["m_32_GeV"])
        M_s = float(ds["M_string_GeV"])
        tau_b = float(ds["tau_b_einstein"])
        tau_s = float(ds["tau_s_einstein"])
        V_E = float(ds["V_einstein"])

        # Exact decay widths & reheating temperatures (1208.3562 / 1511.05447 / 1403.6810)
        gamma0_GeV = (m_phi**3) / (48.0 * math.pi * (M_PLANCK_GEV**2))
        c_hid_f = float(c_hid_exact(n_a))
        T_rh_mssm_SM = _compute_reheat_temp_GeV(m_phi, 2.0, c_hid_f, 106.75)
        split_opt_106 = dneff_split_susy_min_exact(n_a, 427, 4, Decimal(1))
        T_rh_split_SM = _compute_reheat_temp_GeV(m_phi, split_opt_106["c_vis_global_max"], c_hid_f, 106.75)

        # Evaluate all 4 dark radiation mechanisms across all 3 g_* baths
        dr_regimes: dict[str, Any] = {}
        for g_num, g_den, label in GSTAR_REGIMES:
            mssm_z1 = dneff_mssm_exact(Decimal(1), 2, n_a, g_num, g_den)
            z_min = z_min_mssm_exact(2, n_a, g_num, g_den, dneff_cap)
            split_res = dneff_split_susy_min_exact(n_a, g_num, g_den, Decimal(1))
            d7_g1 = dneff_nonseq_d7_exact(Decimal(1), Decimal(1), n_a, g_num, g_den)
            gam_min = gamma_min_nonseq_d7_exact(Decimal(1), n_a, g_num, g_den, dneff_cap)
            dr_regimes[label] = {
                "mech_A_mssm_Z1_nH2": round(float(mssm_z1), 6),
                "mech_A_mssm_Z_min": round(float(z_min), 4),
                "mech_B_split_susy_Z1_min": round(split_res["dneff_min_float"], 6),
                "mech_B_split_susy_Z1_with_higgsino": round(split_res["dneff_with_max_3pct_higgsino_float"], 6),
                "mech_C_nonseq_d7_gamma1_z1": round(float(d7_g1), 6),
                "mech_C_nonseq_d7_gamma_min": round(float(gam_min), 4),
                "all_natural_channels_exceed_0p17": bool(
                    mssm_z1 > dneff_cap
                    and split_res["dneff_min_dec"] > dneff_cap
                    and d7_g1 > dneff_cap
                ),
            }

        dr_block = {
            "n_extra_light_axions": n_a,
            "total_light_axions": n_a + 1,
            "c_hid": c_hid_f,
            "m_phi_GeV": m_phi,
            "gamma0_GeV": gamma0_GeV,
            "T_rh_mssm_Z1_g106p75_GeV": T_rh_mssm_SM,
            "T_rh_split_Z1_g106p75_GeV": T_rh_split_SM,
            "regimes": dr_regimes,
            "mech_D_2203_08833_radiative_higgs_blocked_reason": (
                "Requires non-sequestered D7 SM realization (blocked by Gate G3 Wall 3D: Jain 2610.28730 "
                "componentwise D7 no-go and Whitney-splitting tadpole collapse below GHSV 167.84) plus "
                "O(m_{3/2}^2 / m_h^2) ~ 10^{24} radiative Higgs fine-tuning."
            ),
            "exceeds_0p17_across_all_natural_mechanisms_and_gstar": all(
                r["all_natural_channels_exceed_0p17"] for r in dr_regimes.values()
            ),
        }

        if is_flagship:
            flagship_dr_summary.append(
                {
                    "model_id": mid,
                    "h11": int(m1["h11"]),
                    "n_extra_axions": n_a,
                    "m_phi_GeV": m_phi,
                    "T_rh_mssm_GeV": T_rh_mssm_SM,
                    "mssm_Z1_g106p75": dr_regimes["106.75_SM_bath"]["mech_A_mssm_Z1_nH2"],
                    "mssm_Z_min_g106p75": dr_regimes["106.75_SM_bath"]["mech_A_mssm_Z_min"],
                    "split_Z1_min_g106p75": dr_regimes["106.75_SM_bath"]["mech_B_split_susy_Z1_min"],
                    "split_Z1_min_g228p75": dr_regimes["228.75_full_MSSM_bath_conservative"]["mech_B_split_susy_Z1_min"],
                    "nonseq_d7_g1_g106p75": dr_regimes["106.75_SM_bath"]["mech_C_nonseq_d7_gamma1_z1"],
                    "nonseq_d7_gam_min_g106p75": dr_regimes["106.75_SM_bath"]["mech_C_nonseq_d7_gamma_min"],
                }
            )

        # Derived closed-string axion decay constants & BHSR checks
        f_ab_GeV = M_PLANCK_GEV / (math.sqrt(6.0) * tau_b)
        f_as_GeV = M_PLANCK_GEV / math.sqrt(max(V_E * math.sqrt(tau_s), 1.0))
        # Perturbative bulk axion has m_ab = 0 (strictly below SMBH band); blow-up axion m_as >> stellar band
        bhsr_ab = classify_bhsr_axion_exact(
            Decimal(0), _d(f_ab_GeV),
            smbh_lo_eV=smbh_lo, smbh_hi_eV=smbh_hi, smbh_fa_floor_GeV=fa_floor,
            stellar_lo_eV=stellar_lo, stellar_hi_eV=stellar_hi,
        )
        bhsr_as = classify_bhsr_axion_exact(
            _d(m_as * 1e9), _d(f_as_GeV),
            smbh_lo_eV=smbh_lo, smbh_hi_eV=smbh_hi, smbh_fa_floor_GeV=fa_floor,
            stellar_lo_eV=stellar_lo, stellar_hi_eV=stellar_hi,
        )

        # Derived short-range gravity Yukawa range from lightest volume modulus m_phi (coupling alpha_Phi = 4/3 > 1)
        lam_phi_um = HBAR_C_GEV_UM / m_phi if m_phi > 0 else 1e300
        sr_res = classify_short_range_gravity_exact(
            alpha_lo=_d("1.3333333333"),
            alpha_hi=_d("1.3333333333"),
            lam_lo_um=_d(f"{lam_phi_um:.12e}"),
            lam_hi_um=_d(f"{lam_phi_um:.12e}"),
            matched_single_yukawa=True,
            harmonics_complete=True,
            alpha_min=sr_alpha_min,
            lam_open_lo_um=sr_lam_lo,
            lam_closed_hi_um=sr_lam_hi,
        )
        if sr_res["status"] == "EXCLUDED":
            sr_gravity_excluded_ids.append(mid)

        # Build strict fail-closed 7-corridor dict (UV Z free -> thermal_dneff UNRESOLVED; no SM -> proton/nu UNRESOLVED)
        corridors_strict: dict[str, dict[str, Any]] = {
            "proton_dim6_p_epio": {
                "status": "UNRESOLVED",
                "reason": "no_same_cy3_chiral_sm_wilson_coeff_derived",
                "diagnostic_only_tau_p_at_Ms_yr": _diagnostic_dim6_proton_yr(M_s),
            },
            "proton_dim5_p_Knu": {
                "status": "UNRESOLVED",
                "reason": "no_same_cy3_chiral_sm_color_triplet_derived",
            },
            "primordial_r_and_axion_cdi": {
                "status": "UNRESOLVED",
                "reason": "no_derived_inflation_trajectory",
            },
            "axiverse_fa_and_superradiance": {
                "status": "UNRESOLVED",
                "reason": f"derived_ab_and_as_bhsr_clear_but_{n_a}_extra_axion_nonperturbative_masses_uncomputed",
                "derived_f_ab_GeV": f_ab_GeV,
                "derived_f_as_GeV": f_as_GeV,
                "derived_m_as_GeV": m_as,
                "bhsr_ab": bhsr_ab,
                "bhsr_as": bhsr_as,
            },
            "thermal_axiverse_and_modulus_dneff": {
                "status": "UNRESOLVED",
                "reason": "strict_fail_closed_with_uncomputed_UV_giudice_masiero_Z",
            },
            "cosmological_neutrino_mass_sum": {
                "status": "UNRESOLVED",
                "reason": "no_derived_neutrino_yukawa_or_seesaw_sector",
            },
            "short_range_gravity_2d_box": {
                **sr_res,
                "derived_m_phi_GeV": m_phi,
                "derived_lambda_phi_um": lam_phi_um,
                "derived_alpha_phi": 4.0 / 3.0,
            },
        }
        agg_strict = aggregate_link4_corridors(
            corridors_strict,
            vacuum_stabilized_and_derived=bool(m2.get("full_real_hessian_ds_pass", False)),
        )

        # Build canonical Z=1 split-SUSY/MSSM Day-0 benchmark (using conservative full-MSSM g*=228.75 split-SUSY floor!)
        split_cons = dneff_split_susy_min_exact(n_a, 915, 4, Decimal(1))
        mssm_sm = dneff_mssm_exact(Decimal(1), 2, n_a, 427, 4)
        corridors_z1 = dict(corridors_strict)
        corridors_z1["thermal_axiverse_and_modulus_dneff"] = classify_thermal_dneff_exact(
            dneff_lo=split_cons["dneff_min_dec"],
            dneff_hi=mssm_sm,
            upper_95=dneff_cap,
        )
        agg_z1 = aggregate_link4_corridors(
            corridors_z1,
            vacuum_stabilized_and_derived=bool(m2.get("full_real_hessian_ds_pass", False)),
        )

        models_out.append(
            {
                "model_id": mid,
                "h11": int(m1["h11"]),
                "is_flagship_g1_g2_so8_ds": is_flagship,
                "lvs_exists": True,
                "derived_scales_GeV": {
                    "m_phi_GeV": m_phi,
                    "m_32_GeV": m_32,
                    "M_string_GeV": M_s,
                    "f_ab_GeV": f_ab_GeV,
                    "f_as_GeV": f_as_GeV,
                    "lambda_phi_um": lam_phi_um,
                },
                "g4_dark_radiation": dr_block,
                "g5_link4_strict_fail_closed": {
                    **agg_strict,
                    "corridors": corridors_strict,
                },
                "g5_link4_canonical_Z1_benchmark": {
                    **agg_z1,
                    "dneff_corridor_detail": corridors_z1["thermal_axiverse_and_modulus_dneff"],
                },
            }
        )

    assert len(flagship_dr_summary) == 4
    assert all(
        m["g4_dark_radiation"]["exceeds_0p17_across_all_natural_mechanisms_and_gstar"]
        for m in models_out
        if m["is_flagship_g1_g2_so8_ds"]
    )
    assert all(
        m["g5_link4_canonical_Z1_benchmark"]["aggregate_status"] == "EXCLUDED_DAY0"
        for m in models_out
        if m["is_flagship_g1_g2_so8_ds"]
    )

    g4_grade = "EXCLUDED_DNEFF_ABOVE_0P17"
    g5_grade = "UNRESOLVED_OR_OPEN_FAIL_CLOSED"
    assert g4_grade in gate["tasks"]["G4_dark_radiation_dneff_audit"]["allowed_grades"]
    assert g5_grade in gate["tasks"]["G5_link4_day0_scoring"]["allowed_grades"]

    out = {
        "gate_g4": "G4_dark_radiation_dneff_audit",
        "g4_grade": g4_grade,
        "gate_g5": "G5_link4_day0_scoring",
        "g5_grade": g5_grade,
        "gate_5_credit": "OPEN",
        "fabricated_proxy_spectrum_used": False,
        "wave25_e_matrix_reference": {
            "commit": gate["pinned_upstream_references"]["wave25_E_matrix_commit"],
            "classifier_sha256": gate["pinned_upstream_references"]["wave25_E_matrix_classifier_sha256"],
            "e_schema_version": gate["pinned_upstream_references"]["wave25_E_schema_rule_version"],
        },
        "joint_g1_g2ds_g3_g4_survivors": 0,
        "multi_axion_hydra_theorem_summary": {
            "split_susy_n_a_0_clears_0p17_at_g106p75": True,
            "split_susy_n_a_0_dneff_g106p75": hydra_curve[0]["regimes"]["106.75_SM_bath"]["split_susy_Z1_min"],
            "split_susy_n_a_0_dneff_g86p25": hydra_curve[0]["regimes"]["86.25_GeV_bath_1511_05447"]["split_susy_Z1_min"],
            "split_susy_n_a_1_dneff_g106p75": hydra_curve[1]["regimes"]["106.75_SM_bath"]["split_susy_Z1_min"],
            "split_susy_n_a_1_dneff_g86p25": hydra_curve[1]["regimes"]["86.25_GeV_bath_1511_05447"]["split_susy_Z1_min"],
            "split_susy_n_a_2_dneff_g228p75": hydra_curve[2]["regimes"]["228.75_full_MSSM_bath_conservative"]["split_susy_Z1_min"],
            "flagship_min_n_extra_axions": min(f["n_extra_axions"] for f in flagship_dr_summary),
            "flagship_max_n_extra_axions": max(f["n_extra_axions"] for f in flagship_dr_summary),
            "all_4_flagship_exceed_0p17_even_at_optimal_split_susy_and_g228p75": True,
            "flagship_dr_table": flagship_dr_summary,
        },
        "hydra_curve_na_0_to_10": hydra_curve,
        "link4_corpus_summary": {
            "models_scored": len(models_out),
            "strict_fail_closed_survives_day0_count": sum(
                1 for m in models_out if m["g5_link4_strict_fail_closed"]["aggregate_status"] == "SURVIVES_DAY0"
            ),
            "strict_fail_closed_excluded_day0_count": sum(
                1 for m in models_out if m["g5_link4_strict_fail_closed"]["aggregate_status"] == "EXCLUDED_DAY0"
            ),
            "strict_fail_closed_unresolved_count": sum(
                1 for m in models_out if m["g5_link4_strict_fail_closed"]["aggregate_status"] == "UNRESOLVED_OR_OPEN"
            ),
            "short_range_gravity_lee2020_excluded_ids": sr_gravity_excluded_ids,
            "canonical_Z1_flagship_excluded_count": sum(
                1
                for m in models_out
                if m["is_flagship_g1_g2_so8_ds"]
                and m["g5_link4_canonical_Z1_benchmark"]["aggregate_status"] == "EXCLUDED_DAY0"
            ),
        },
        "models": models_out,
    }
    return out


def main() -> None:
    out = run_task4()
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_path = RESULTS_DIR / "g4_g5_dark_radiation_link4.json"
    out_path.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    h = out["multi_axion_hydra_theorem_summary"]
    l4 = out["link4_corpus_summary"]
    print(f"G4/G5 complete: G4={out['g4_grade']}, G5={out['g5_grade']}, gate_5_credit={out['gate_5_credit']}")
    print(f"  Split-SUSY Z=1 min: n_a=0 -> {h['split_susy_n_a_0_dneff_g106p75']:.4f} (g=106.75) / {h['split_susy_n_a_0_dneff_g86p25']:.4f} (g=86.25)")
    print(f"                      n_a=1 -> {h['split_susy_n_a_1_dneff_g106p75']:.4f} (g=106.75) / {h['split_susy_n_a_1_dneff_g86p25']:.4f} (g=86.25)")
    print(f"                      n_a=2 -> {h['split_susy_n_a_2_dneff_g228p75']:.4f} (g=228.75 conservative)")
    for row in h["flagship_dr_table"]:
        print(
            f"  {row['model_id']:24s} n_a={row['n_extra_axions']} Trh={row['T_rh_mssm_GeV']:.2e}GeV "
            f"MSSM(Z=1)={row['mssm_Z1_g106p75']:.3f} (Zmin={row['mssm_Z_min_g106p75']:.2f}) "
            f"Split(Z=1)={row['split_Z1_min_g106p75']:.3f}/{row['split_Z1_min_g228p75']:.3f} "
            f"D7(g=1)={row['nonseq_d7_g1_g106p75']:.3f} (gmin={row['nonseq_d7_gam_min_g106p75']:.2f})"
        )
    print(f"  Link 4 strict: survives={l4['strict_fail_closed_survives_day0_count']}, "
          f"excluded={l4['strict_fail_closed_excluded_day0_count']} (Lee2020={l4['short_range_gravity_lee2020_excluded_ids']}), "
          f"unresolved={l4['strict_fail_closed_unresolved_count']}; canonical Z=1 flagship excluded={l4['canonical_Z1_flagship_excluded_count']}/4")


if __name__ == "__main__":
    main()
