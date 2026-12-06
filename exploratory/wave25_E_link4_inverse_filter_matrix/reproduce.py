"""Reproducible synthesis engine for Wave 25 E-Matrix (Link 4 -> Link 3 Active Inverse Filter).

Run:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 ELAN_OFFLINE=1 \
  PYTHONDONTWRITEBYTECODE=1 python3 -B reproduce.py
  python3 -B reproduce.py --check
"""

from __future__ import annotations

import argparse
import copy
import decimal
from fractions import Fraction
import hashlib
import math
import os
import pathlib
import random
import re
import sys
from typing import Any

TRACK_DIR = pathlib.Path(__file__).resolve().parent


def _resolve_scratch_root() -> pathlib.Path:
    env_root = os.environ.get("WAVE25_SCRATCH_ROOT")
    if env_root:
        return pathlib.Path(env_root)
    return pathlib.Path.home() / ".local" / "share" / "openresearch" / "files" / "scratch-db17dab4"


SCRATCH_ROOT = _resolve_scratch_root()
if str(TRACK_DIR) not in sys.path:
    sys.path.insert(0, str(TRACK_DIR))

import classifier as clf  # noqa: E402
import lean_check  # noqa: E402

EXPECTED_GATE_SHA256 = "fc02d1b13b16ce421238e4be30e71369c0a41eaf492120a357d6afb40935a587"
EXPECTED_CLASSIFIER_SHA256 = "9d4381cbd0d4a5c673e6f18b423dcc0d09a8edb9dad7d5b177210881ca80bc4d"

_FAN_SHA256_RE = re.compile(r"^[0-9a-f]{64}$")

OUT_MATRIX = TRACK_DIR / "results" / "survival_matrix.json"
OUT_LEAN = TRACK_DIR / "results" / "lean_status.json"
OUT_HANDOFF = TRACK_DIR / "matrix_handoff.json"

INGESTED_REL_PATHS: dict[str, str] = {
    "B1b_to_B2_handoff": "wave25-B1b-moritz-trilayer-screen-2026-12-04/b1b_to_b2_handoff.json",
    "B1b_sl4z_bridge": "wave25-B1b-moritz-trilayer-screen-2026-12-04/sl4z_bridge_ks74_4_04.json",
    "B2_handoff": "wave25-B2-ks-pfv-chirality-2026-12-04/b2_handoff.json",
    "B2_b1_to_b2_handoff": "wave25-B1-ks-geom-fi-screen-2026-12-04/b1_to_b2_handoff.json",
    "B2_b1_trilayer_evaluated": "wave25-B2-ks-pfv-chirality-2026-12-04/b1_handoff_evaluated.json",
    "B2_b1b_trilayer_evaluated": "wave25-B2-ks-pfv-chirality-2026-12-04/b1b_handoff_evaluated.json",
    "B2_case1_p2_marks": "wave25-B1b-moritz-trilayer-screen-2026-12-04/case1_p2_marks.json",
    "B2_case1_p2_evaluated": "wave25-B2-ks-pfv-chirality-2026-12-04/case1_p2_handoff_evaluated.json",
    "C1_p5_chirality": "wave25-C1-z2-bisection-2026-12-04/p5_chirality_results.json",
    "C2b_link4_handoff": "wave25-C2b-nondiagonal-fibered-iib-2026-12-04/link4_handoff.json",
    "C3_handoff": "wave25-C3-z3-z4-multisection-2026-12-04/handoff.json",
    "C2a_design_gate": "wave25-C2a-kt-z6-2026-12-04/design_gate.json",
    "B8a_d05_handoff": "wave25-B8a-ks74-kahler-extcone-2026-12-05/wave25_handoff.json",
    "B8b_d12_handoff": "wave25-B8d-ks106-kahler-extcone-2026-12-05/inputs/b8b_d12_wave25_handoff.json",
    "B8b_d17_handoff": "wave25-B8b-ks74-kklt-hessian-link4-2026-12-05/wave25_handoff.json",
    "B8c_d09_handoff": "wave25-B8c-flux-alpha-prime-control-2026-12-05/wave25_b8c_handoff.json",
    "B8d_d03_handoff": "wave25-B8d-ks106-kahler-extcone-2026-12-05/wave25_handoff.json",
    "B8e_d08_handoff": "wave25-B8e-ks106-kklt-hessian-link4-2026-12-05/wave25_handoff.json",
    "B9_d05_handoff": "wave25-B9-ks74-r69-nonambient-whitney-2026-12-05/wave25_handoff.json",
    "B10_d05_handoff": "wave25-B10-ks114-r20-smoothk3-l60-2026-12-05/wave25_handoff.json",
    "B1c_handoff": "wave25-B1c-high-L-ks-screen-2026-12-04/wave25_b1c_handoff.json",
    "B1c_results": "wave25-B1c-high-L-ks-screen-2026-12-04/results/b1c_results.json",
    "B6b_results": "wave25-B6b-torsion-free-gv-2026-12-04/results/b6b_results.json",
    "B6b_amd01_handoff": "wave25-B6b-amd01-xb6b-closure-2026-12-05/wave25_b6b_handoff.json",
    "XB6b_audit_results": "wave25-XB6b-torsion-free-gv-audit-2026-12-05/audit_results.json",
    "A1c_d10_handoff": "wave25-A1c-wgc-matrix-cert-2026-12-05/wave25_handoff.json",
    "A5_final_handoff": "wave25-A5-common-cross-channel-cert-2026-12-04/wave25_handoff.json",
    "gravity_12_fixtures": "wave25-E-short-range-gravity-box-fixtures-2026-12-04.json",
    "gravity_raw_json_7_fixtures": "wave25-E-short-range-gravity-raw-json-fixtures-2026-12-04.json",
    "gravity_v4_design_gate": "wave25-E-short-range-gravity-v4-2026-12-04/design_gate.json",
    "gravity_v4_handoff": "wave25-E-short-range-gravity-v4-2026-12-04/handoff.json",
    "gravity_v4p1_handoff": "wave25-E-short-range-gravity-v4.1-2026-12-04/handoff.json",
    "E_axiverse_fa_design_gate": "wave25-E-axiverse-fa-superradiance-2026-12-04/design_gate.json",
    "E_axiverse_fa_handoff": "wave25-E-axiverse-fa-superradiance-2026-12-04/handoff.json",
    "E_bao_design_gate": "wave25-E-bao-cpl-2026-12-04/design_gate.json",
    "E_bao_upper_left_rays": "wave25-E-bao-cpl-2026-12-04/upper_left_rays_status.json",
    "E_cosmo_v2_8_design_gate": "wave25-E-cosmo-numass-2026-12-04/design_gate_v2_8.json",
    "E_cosmo_v2_9_design_gate": "wave25-E-cosmo-numass-2026-12-04/design_gate_v2_9.json",
    "E_cosmo_d124_slice1": "wave25-E-cosmo-numass-2026-12-04/results/reproduce_v2_slice1.json",
    "E_schema_v3_3_18_schema": "wave25_E_survival_schema/schema.json",
    "E_schema_v3_3_18_axiverse_ref": "wave25_E_survival_schema/source/axiverse_reference.json",
    "XE_axion_iso_handoff": "wave25-XE-axion-isocurvature-audit-2026-12-04/audit_handoff.json",
}

GRAVITY_V4_TO_SLOT = {
    "PUBLISHED_SINGLE_YUKAWA_EXCLUSION": "EXCLUDED",
    "UNRESOLVED_BOX_STRADDLE": "UNRESOLVED",
    "NO_EXCLUSION_FROM_THIS_RULE": "OPEN_NOT_EXCLUDED_BY_BOUNDED_WINDOW",
    "TEMPLATE_CHECK_REQUIRED": "TEMPLATE_CHECK_REQUIRED",
}

GRAVITY_SCHEMA_TO_SLOT = {
    "published_single_yukawa_exclusion": "EXCLUDED",
    "open_not_excluded_by_bounded_window": "OPEN_NOT_EXCLUDED_BY_BOUNDED_WINDOW",
    "unresolved": "UNRESOLVED",
}


def _decimal_pi_machin() -> decimal.Decimal:
    """70-digit Machin formula for pi in pure Decimal arithmetic."""
    with decimal.localcontext() as ctx:
        ctx.prec = 75

        def arctan_inv(n: int) -> decimal.Decimal:
            inv_n2 = decimal.Decimal(1) / decimal.Decimal(n * n)
            term = decimal.Decimal(1) / decimal.Decimal(n)
            total = term
            k = 1
            while True:
                term *= -inv_n2
                delta = term / decimal.Decimal(2 * k + 1)
                if delta == 0:
                    break
                total += delta
                k += 1
            return total

        pi_val = decimal.Decimal(4) * (decimal.Decimal(4) * arctan_inv(5) - arctan_inv(239))
    return +pi_val


def _solve_tau_for_mass(
    lambda_uv_gev: decimal.Decimal,
    target_mass_ev: decimal.Decimal,
    m_pl_red_gev: decimal.Decimal,
    pi_d: decimal.Decimal,
) -> decimal.Decimal:
    """Solve m_a(tau) = (Lambda_UV^2 * 1e9 / f_a(tau)) * exp(-pi * tau) = target_mass_ev."""
    with decimal.localcontext() as ctx:
        ctx.prec = 60
        sqrt2 = decimal.Decimal(2).sqrt()
        # f_a(tau) [GeV] = M_Pl_red / (2 * pi * sqrt(2) * tau)
        # m_a [eV] = Lambda_UV^2 [GeV^2] * 1e9 / f_a [GeV] * exp(-pi * tau)
        pref = (lambda_uv_gev * lambda_uv_gev * decimal.Decimal("1e9") * decimal.Decimal(2) * pi_d * sqrt2) / m_pl_red_gev
        lo = decimal.Decimal("5")
        hi = decimal.Decimal("60")
        for _ in range(200):
            mid = (lo + hi) / decimal.Decimal(2)
            val = pref * mid * (-pi_d * mid).exp()
            if val > target_mass_ev:
                lo = mid
            else:
                hi = mid
        return (lo + hi) / decimal.Decimal(2)


def _compute_bhsr_kill_bands(m_min_ev: float, m_max_ev: float) -> list[dict[str, Any]]:
    with decimal.localcontext() as ctx:
        ctx.prec = 60
        pi_d = _decimal_pi_machin()
        m_pl_red = decimal.Decimal("2.43536e18")
        m_lo_d = decimal.Decimal(str(m_min_ev))
        m_hi_d = decimal.Decimal(str(m_max_ev))
        scales = [
            ("1e14", decimal.Decimal("1e14")),
            ("1e15", decimal.Decimal("1e15")),
            ("1e16", decimal.Decimal("1e16")),
            ("1e17", decimal.Decimal("1e17")),
            ("M_Pl_red", m_pl_red),
        ]
        rows: list[dict[str, Any]] = []
        for label, lam in scales:
            tau_lo = _solve_tau_for_mass(lam, m_hi_d, m_pl_red, pi_d)
            tau_hi = _solve_tau_for_mass(lam, m_lo_d, m_pl_red, pi_d)
            rows.append(
                {
                    "lambda_uv_label": label,
                    "lambda_uv_gev": float(lam),
                    "tau_a_kill_lo": round(float(tau_lo), 4),
                    "tau_a_kill_hi": round(float(tau_hi), 4),
                }
            )
        return rows


def _compute_corridors_50d() -> dict[str, Any]:
    with decimal.localcontext() as ctx:
        ctx.prec = 60
        pi_d = _decimal_pi_machin()
        a_s = decimal.Decimal("2.1e-9")
        m_pl_red = decimal.Decimal("2.43536e18")

        def h_from_r(r_val: str) -> float:
            r_d = decimal.Decimal(r_val)
            h_d = pi_d * m_pl_red * (a_s * r_d / decimal.Decimal(2)).sqrt()
            return float(h_d)

        # Neutrino lightest-mass inverse solver at 50 digits: m1 + sqrt(m1^2+dm21) + sqrt(m1^2+dm3l) = sum
        dm21 = decimal.Decimal("7.49e-5")
        dm31_no = decimal.Decimal("2.513e-3")
        dm32_io = decimal.Decimal("2.484e-3")

        def solve_no_m1(target_sum: decimal.Decimal) -> float:
            lo, hi = decimal.Decimal(0), target_sum
            for _ in range(180):
                mid = (lo + hi) / 2
                s = mid + (mid * mid + dm21).sqrt() + (mid * mid + dm31_no).sqrt()
                if s < target_sum:
                    lo = mid
                else:
                    hi = mid
            return float((lo + hi) / 2)

        def solve_io_m3(target_sum: decimal.Decimal) -> float:
            # NuFIT 6.0 IC24 IO: m1 = sqrt(m3^2 + dm32 - dm21), m2 = sqrt(m3^2 + dm32), s = m3 + m1 + m2
            lo, hi = decimal.Decimal(0), target_sum
            for _ in range(180):
                mid = (lo + hi) / 2
                m2 = (mid * mid + dm32_io).sqrt()
                m1 = (mid * mid + dm32_io - dm21).sqrt()
                s = mid + m1 + m2
                if s < target_sum:
                    lo = mid
                else:
                    hi = mid
            return float((lo + hi) / 2)

        no_floor = float(dm21.sqrt() + dm31_no.sqrt())
        io_floor = float(dm32_io.sqrt() + (dm32_io - dm21).sqrt())

        return {
            "h_inf_bk18_r0036_gev": h_from_r("0.036"),
            "h_inf_cmbs4_r0002_gev": h_from_r("0.002"),
            "h_ceil_pr4_fI1e12_Fa1_D2_gev": float(
                (decimal.Decimal("2") * pi_d * decimal.Decimal("1e12"))
                / decimal.Decimal(2)
                * ((decimal.Decimal("0.0245") * a_s) / decimal.Decimal("0.9755")).sqrt()
            ),
            "neutrino_no_floor_ev": no_floor,
            "neutrino_no_ceil_desi_dr2_ev": 0.101,
            "neutrino_no_width_ev": round(0.101 - no_floor, 8),
            "neutrino_no_m1_max_at_0101_ev": round(solve_no_m1(decimal.Decimal("0.101")), 8),
            "neutrino_io_floor_ev": io_floor,
            "neutrino_io_ceil_desi_dr2_ev": 0.133,
            "neutrino_io_width_ev": round(0.133 - io_floor, 8),
            "neutrino_io_m3_max_at_0133_ev": round(solve_io_m3(decimal.Decimal("0.133")), 8),
        }


def _evaluate_link3_classes(ingested: dict[str, Any]) -> list[dict[str, Any]]:
    b2 = ingested["B2_handoff"]["data"]
    b2_eval = ingested["B2_b1_trilayer_evaluated"]["data"]
    b2_b1b_eval = ingested["B2_b1b_trilayer_evaluated"]["data"]
    b2_case1_eval = ingested["B2_case1_p2_evaluated"]["data"]
    b1b = ingested["B1b_to_B2_handoff"]["data"]
    c1 = ingested["C1_p5_chirality"]["data"]
    c2b = ingested["C2b_link4_handoff"]["data"]
    c3 = ingested["C3_handoff"]["data"]
    c2a = ingested["C2a_design_gate"]["data"]

    classes_out: list[dict[str, Any]] = []

    # 1. KS Route b (B1/B1b/B2/B5 + B1/B1b -> B2 Moritz trilayers + Case I P2)
    b2_corr = {
        "proton_dim6_p_epio": clf.classify_proton_dim6(None, None),
        "proton_dim5_p_Knu": clf.classify_proton_dim5(None, None),
        "primordial_r_and_axion_cdi": clf.classify_tensor_and_axion_cdi(None, None, None),
        "axiverse_fa_and_superradiance": clf.classify_axiverse_bhsr(None, None, None, None, False),
        "thermal_axiverse_and_modulus_dneff": clf.classify_thermal_dneff(None, None),
        "cosmological_neutrino_mass_sum": clf.classify_neutrino_sum(None, None, None),
        "short_range_gravity_2d_box": clf.classify_short_range_gravity(
            None, None, None, None, False, b2["top_polytopes_for_B1_orientifold_promotion"][0]["short_range_gravity_intake"]["model"], False
        ),
    }
    b2_agg = clf.aggregate_candidate(b2_corr)
    trilayer_pfvs = sum(
        len({
            (tuple(w["M"]), tuple(w["K_std"]))
            for w in row.get("all_certified_pfv_witnesses", [])
            if w.get("all_pass") is True
        })
        for row in b2_eval["results"]
        if row.get("lcs_pfv_scope") == "CERTIFIED_H3_MINUS_LCS_TRILAYER"
    )
    b1b_distinct_poly = int(b2_b1b_eval["distinct_certified_polytopes_with_pfv_count"])
    b1b_distinct_flux = int(b2_b1b_eval["distinct_certified_pfv_flux_tuples_count"])
    b1b_witness_rows = int(b2_b1b_eval["exported_certified_pfv_witness_rows_count"])
    case1_distinct_poly = int(b2_case1_eval["distinct_certified_polytopes_with_pfv_count"])
    case1_distinct_flux = int(b2_case1_eval["distinct_certified_pfv_flux_tuples_count"])
    case1_witness_rows = int(b2_case1_eval["exported_certified_pfv_witness_rows_count"])
    classes_out.append(
        {
            "class_id": "Route_b_KS_B1_B2_B5",
            "link3_status": (
                f"{b2['overall_verdict']} ({b2['total_certified_pfv_count']} B2 PFVs + "
                f"{b2_eval['certified_h3_minus_lcs_trilayer_with_pfv_count']} index-2 trilayers [{trilayer_pfvs} PFVs] + "
                f"live B1b->B2 59b5c98 {b1b_distinct_poly} torsion-free det=1 CY3s "
                f"[{b1b_distinct_flux} distinct / {b1b_witness_rows} mark-witness rows, Case II s_is_o7=False OPEN] + "
                f"live Case I P2 836d600f {len(b2_case1_eval['results'])} marks / {case1_distinct_poly} CY3s "
                f"[{case1_distinct_flux} distinct / {case1_witness_rows} witness rows, s_is_o7=True OPEN]; "
                f"{len(b1b['candidates'])} B1b seeds, B5 L_true=32 open)"
            ),
            "physical_corridors": b2_corr,
            "aggregate": b2_agg,
            "active_day0_blocking_corridors": ["axiverse_fa_and_superradiance (BHSR once tau_a stabilized)", "thermal_axiverse_and_modulus_dneff (once reheating fixed)", "short_range_gravity_2d_box (unmatched)"],
            "conditional_diagnostics": [],
        }
    )

    # 2. C1 F-theory Z2 Bisection
    c1_corr = {
        "proton_dim6_p_epio": clf.classify_proton_dim6(None, None),
        "proton_dim5_p_Knu": clf.classify_proton_dim5(None, None),
        "primordial_r_and_axion_cdi": clf.classify_tensor_and_axion_cdi(None, None, None),
        "axiverse_fa_and_superradiance": clf.classify_axiverse_bhsr(None, None, None, None, False),
        "thermal_axiverse_and_modulus_dneff": clf.classify_thermal_dneff(None, None),
        "cosmological_neutrino_mass_sum": clf.classify_neutrino_sum(None, None, None),
        "short_range_gravity_2d_box": clf.classify_short_range_gravity(None, None, None, None, False, "unmatched", False),
    }
    c1_agg = clf.aggregate_candidate(c1_corr)
    classes_out.append(
        {
            "class_id": "C1_Ftheory_Z2_Bisection",
            "link3_status": f"VERTICAL-OBSTRUCTED ({c1['det_higgs_component_map']}; non-vertical C1 remainder flux open)",
            "physical_corridors": c1_corr,
            "aggregate": c1_agg,
            "active_day0_blocking_corridors": ["proton_dim5_p_Knu (Z2 allows dim-5 QQQL/udue)", "proton_dim6_p_epio (M_GUT / alpha_GUT once stabilized)"],
            "conditional_diagnostics": [],
        }
    )

    # 3. C2b Non-Diagonal Fibered Type IIB
    nondiag_grav = c2b["short_range_gravity_for_calcite"]["candidates"][0]
    c2b_corr = {
        "proton_dim6_p_epio": clf.classify_proton_dim6(None, None),
        "proton_dim5_p_Knu": clf.classify_proton_dim5(None, None),
        "primordial_r_and_axion_cdi": clf.classify_tensor_and_axion_cdi(None, None, None),
        "axiverse_fa_and_superradiance": clf.classify_axiverse_bhsr(
            None, None, None, None, c2b["thermal_axiverse_delta_neff_for_voxel"]["scope_verified"]
        ),
        "thermal_axiverse_and_modulus_dneff": clf.classify_thermal_dneff(None, None),
        "cosmological_neutrino_mass_sum": clf.classify_neutrino_sum(None, None, None),
        "short_range_gravity_2d_box": clf.classify_short_range_gravity(
            nondiag_grav["lightest_kk_mode"]["signed_strength_over_GN"],
            nondiag_grav["lightest_kk_mode"]["signed_strength_over_GN"],
            nondiag_grav["lightest_kk_mode"]["compton_wavelength_um"],
            nondiag_grav["lightest_kk_mode"]["compton_wavelength_um"],
            False,
            c2b["short_range_gravity_for_calcite"]["classification_status"],
            False,
        ),
    }
    c2b_agg = clf.aggregate_candidate(c2b_corr)
    nondiag_ax = c2b["thermal_axiverse_delta_neff_for_voxel"]["poly249_nondiag_kklt_Nc8"]
    m_ax_ev = nondiag_ax["lightest_modulus_or_axion_mass_GeV"] * decimal.Decimal("1e9")
    f_ax_gev = nondiag_ax["ungauged_decay_constant_f_i_GeV"][0]
    bcls_r = c2b["primordial_r_fibre_inflation_for_swift_prism"]["published_r_corridor"]
    classes_out.append(
        {
            "class_id": "C2b_NonDiag_Fibered_IIB",
            "link3_status": "CONDITIONAL_C1_C2_OPEN (K3 rigidification, uplift, & chirality open)",
            "physical_corridors": c2b_corr,
            "aggregate": c2b_agg,
            "active_day0_blocking_corridors": [
                "thermal_axiverse_and_modulus_dneff (pure pLVS guarantees >=1 massless axion; KKLT needs T_rh)",
                "primordial_r_and_axion_cdi (BCLS24 Fibre Inflation violates tau_str >= 2 & pLVS loop control)",
            ],
            "conditional_diagnostics": [
                {
                    "id": "poly249_nondiag_kklt_Nc8_bhsr_synthetic_scope_true",
                    "result": clf.classify_axiverse_bhsr(m_ax_ev, m_ax_ev, f_ax_gev, f_ax_gev, True),
                    "note": "Heavy KKLT axion ~2.173e23 eV sits 34 decades above stellar BHSR when conditional mass-eigenbasis is supplied",
                },
                {
                    "id": "BCLS24_fibre_inflation_r_interval_uv_uncontrolled",
                    "result": clf.classify_tensor_and_axion_cdi(bcls_r[0], bcls_r[1], None),
                    "uv_audit_verdict": c2b["primordial_r_fibre_inflation_for_swift_prism"]["unit_stretch_audit_verdict"],
                    "note": "Tensor r=[0.006, 0.0086] clears BK18 numerics but fails UV stretch (0.0072 < 2) and pLVS 1-loop control",
                },
            ],
        }
    )

    # 4. C3 Kimura V5 Z3 / Z4
    c3_corr = {
        "proton_dim6_p_epio": clf.classify_proton_dim6(None, None),
        "proton_dim5_p_Knu": clf.classify_proton_dim5(None, None),
        "primordial_r_and_axion_cdi": clf.classify_tensor_and_axion_cdi(None, None, None),
        "axiverse_fa_and_superradiance": clf.classify_axiverse_bhsr(None, None, None, None, False),
        "thermal_axiverse_and_modulus_dneff": clf.classify_thermal_dneff(None, None),
        "cosmological_neutrino_mass_sum": clf.classify_neutrino_sum(None, None, None),
        "short_range_gravity_2d_box": clf.classify_short_range_gravity(None, None, None, None, False, "unmatched", False),
    }
    c3_agg = clf.aggregate_candidate(c3_corr)
    classes_out.append(
        {
            "class_id": "C3_Kimura_V5_Z3_Z4",
            "link3_status": f"{c3['current_recommendation']} ({c3['z3_strict_tier_a_charge_witness_count']} SU(5)xZ3 witnesses)",
            "physical_corridors": c3_corr,
            "aggregate": c3_agg,
            "active_day0_blocking_corridors": ["proton_dim5_p_Knu (Z4 & SU(5)xZ3 allow dim-5 QQQL; only SM-level B3 forbids it)", "proton_dim6_p_epio"],
            "conditional_diagnostics": [],
        }
    )

    # 5. C2a Kakushadze-Tye Z6 F1
    c2a_corr = {
        "proton_dim6_p_epio": clf.classify_proton_dim6(None, None),
        "proton_dim5_p_Knu": clf.classify_proton_dim5(None, None),
        "primordial_r_and_axion_cdi": clf.classify_tensor_and_axion_cdi(None, None, None),
        "axiverse_fa_and_superradiance": clf.classify_axiverse_bhsr(None, None, None, None, False),
        "thermal_axiverse_and_modulus_dneff": clf.classify_thermal_dneff(None, None),
        "cosmological_neutrino_mass_sum": clf.classify_neutrino_sum(None, None, None),
        "short_range_gravity_2d_box": clf.classify_short_range_gravity(None, None, None, None, False, "unmatched", False),
    }
    c2a_agg = clf.aggregate_candidate(c2a_corr)
    classes_out.append(
        {
            "class_id": "C2a_KT_Z6_Asymmetric_Orbifold",
            "link3_status": c2a["status_at_freeze"],
            "physical_corridors": c2a_corr,
            "aggregate": c2a_agg,
            "active_day0_blocking_corridors": ["proton_dim6_p_epio & proton_dim5_p_Knu (pending G1/G2 parity & moduli)"],
            "conditional_diagnostics": [],
        }
    )

    return classes_out


def _json_val_eq(a: Any, b: Any) -> bool:
    """Compare Decimal-parsed JSON scalars/lists against pinned float/int/bool/str values."""
    if isinstance(a, bool) or isinstance(b, bool):
        return a is b
    if isinstance(a, (int, float, decimal.Decimal)) and isinstance(b, (int, float, decimal.Decimal)):
        return math.isclose(float(a), float(b), rel_tol=0.0, abs_tol=0.0)
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(_json_val_eq(x, y) for x, y in zip(a, b))
    return a == b


def _replay_bhsr_7887dd4_parity(ax_gate: dict[str, Any]) -> dict[str, Any]:
    # 1. Verify embedded 7887dd4 constants, rules, 5 conservative BHs, QCD, and ULA tables match pin
    params_match = True
    for k, v in clf.AXIVERSE_7887DD4_CONSTANTS.items():
        if not math.isclose(float(ax_gate["physical_constants"][k]), v, rel_tol=0.0, abs_tol=0.0):
            params_match = False
    src = ax_gate["primary_sources"]
    for k, v in clf.AXIVERSE_7887DD4_BHSR_RULES.items():
        if not _json_val_eq(src["bhsr_physics_rules"][k], v):
            params_match = False
    for bh_name, bh_vals in clf.AXIVERSE_7887DD4_BH_CATALOG.items():
        gate_bh = src["bhsr_stellar_catalog"][bh_name]
        for fk, fv in bh_vals.items():
            if not _json_val_eq(gate_bh[fk], fv):
                params_match = False
    for k, v in clf.AXIVERSE_7887DD4_QCD.items():
        if not _json_val_eq(src["qcd_axion_corridor"][k], v):
            params_match = False
    for k, v in clf.AXIVERSE_7887DD4_ULA.items():
        if not _json_val_eq(src["ula_structure_corridor"][k], v):
            params_match = False

    # 2. Replay all 9/9 7887dd4 synthetic_reachability_fixtures
    fixture_results: list[dict[str, Any]] = []
    fixtures_passed = 0
    for fix in ax_gate["synthetic_reachability_fixtures"]:
        out = clf.evaluate_axiverse_7887dd4_bundle(fix["candidate"])
        exp = fix["expected"]
        ok = (
            out["sub_verdicts"]["bhsr"] == exp["bhsr"]
            and out["sub_verdicts"]["qcd_cooling"] == exp["qcd_cooling"]
            and out["sub_verdicts"]["ula_structure"] == exp["ula_structure"]
            and out["raw_7887dd4_overall_status"] == exp["overall_status"]
        )
        if "dmradio_gut_target" in exp:
            ok = ok and (out["dmradio_gut_target"] is exp["dmradio_gut_target"])
        if ok:
            fixtures_passed += 1
        fixture_results.append(
            {
                "id": fix["id"],
                "expected_overall": exp["overall_status"],
                "actual_overall": out["raw_7887dd4_overall_status"],
                "actual_slot": out["status"],
                "sub_verdicts": out["sub_verdicts"],
                "match": ok,
            }
        )

    # 3. Replay all 4/4 @swift-krypton #684 counterexamples (a)-(d)
    counterexamples = [
        ("case_a_m_ge_2_sensitivity", 1.0e-11, 1.0e-11, 2.0e16, 2.0e16, "FLAGGED_SENSITIVITY", "UNRESOLVED"),
        ("case_b_straddle_open", 1.0e-12, 5.0e-12, 2.0e16, 3.0e16, "OPEN", "OPEN"),
        ("case_c_cyg_x1_excluded", 2.0e-13, 2.0e-13, 1.0e16, 1.0e16, "EXCLUDED_95", "EXCLUDED"),
        ("case_d_grs_m33_low_fa_excluded", 1.0e-12, 1.0e-12, 5.0e13, 5.0e13, "EXCLUDED_95", "EXCLUDED"),
    ]
    ce_results: list[dict[str, Any]] = []
    ce_passed = 0
    for cid, m_lo, m_hi, f_lo, f_hi, exp_raw, exp_slot in counterexamples:
        out = clf.classify_axiverse_bhsr(m_lo, m_hi, f_lo, f_hi, True)
        ok = out["raw_7887dd4_status"] == exp_raw and out["status"] == exp_slot
        if cid == "case_c_cyg_x1_excluded":
            ok = ok and ("Cyg_X1_Cnsrv" in out.get("excluding_bhs", []))
        elif cid == "case_d_grs_m33_low_fa_excluded":
            ok = ok and {"GRS_1915_105", "M33_X7"}.issubset(set(out.get("excluding_bhs", [])))
        if ok:
            ce_passed += 1
        ce_results.append(
            {
                "id": cid,
                "expected_raw": exp_raw,
                "actual_raw": out["raw_7887dd4_status"],
                "expected_slot": exp_slot,
                "actual_slot": out["status"],
                "match": ok,
            }
        )

    return {
        "pinned_parameters_exact_match": params_match,
        "fixtures_total": len(fixture_results),
        "fixtures_passed": fixtures_passed,
        "fixtures": fixture_results,
        "counterexamples_684_total": len(ce_results),
        "counterexamples_684_passed": ce_passed,
        "counterexamples_684": ce_results,
    }


def _replay_gravity_fixtures(
    fixtures_data: dict[str, Any],
    grav_v4_gate: dict[str, Any],
    grav_v4_handoff: dict[str, Any],
) -> dict[str, Any]:
    ref = fixtures_data["reference"]
    construction = f"{ref['likelihood_convention']}+{ref['construction']}"
    case_results = []
    passed = 0
    for case in fixtures_data["cases"]:
        out = clf.classify_short_range_gravity(
            case["alpha"][0],
            case["alpha"][1],
            case["range_um"][0],
            case["range_um"][1],
            True,
            construction,
            True,
        )
        schema_expected = fixtures_data["schema_dispositions"][case["expected"]]
        expected_slot = GRAVITY_SCHEMA_TO_SLOT[schema_expected]
        ok = out["status"] == expected_slot
        if ok:
            passed += 1
        case_results.append(
            {
                "id": case["id"],
                "expected_relation": case["expected"],
                "expected_slot": expected_slot,
                "actual_slot": out["status"],
                "match": ok,
            }
        )

    # Also replay Gravity v4 (86c0d34 / #705) single_yukawa & unmatched controls
    v4_control_names = (
        "yukawa_exclusion",
        "yukawa_boundary_overlap",
        "weaker_coupling",
        "outside_yukawa_window",
        "geometry_only",
    )
    v4_results = []
    v4_passed = 0
    for cname in v4_control_names:
        row = grav_v4_gate["controls"][cname]
        v4_verdict = grav_v4_handoff["control_verdicts"][cname]
        expected_slot = GRAVITY_V4_TO_SLOT[v4_verdict]
        if row["model"] == "unmatched":
            out = clf.classify_short_range_gravity(None, None, None, None, False, "unmatched", False)
        else:
            out = clf.classify_short_range_gravity(
                row["alpha"][0],
                row["alpha"][1],
                row["range_um"][0],
                row["range_um"][1],
                True,
                construction,
                True,
            )
        ok = out["status"] == expected_slot
        if ok:
            v4_passed += 1
        v4_results.append(
            {
                "id": cname,
                "gravity_v4_verdict": v4_verdict,
                "expected_slot": expected_slot,
                "actual_slot": out["status"],
                "match": ok,
            }
        )

    precond_results = []
    precond_passed = 0
    for key, kw in [
        ("missing_apparatus_match", {"matched_single_yukawa": False, "construction": construction, "harmonics_complete": True}),
        ("signed_positive_convention", {"matched_single_yukawa": True, "construction": "signed_positive", "harmonics_complete": True}),
        ("unresolved_tower", {"matched_single_yukawa": True, "construction": construction, "harmonics_complete": False}),
    ]:
        out = clf.classify_short_range_gravity(5.0, 5.0, 50.0, 50.0, **kw)
        exp = fixtures_data["precondition_failures"][key]
        ok = out["status"] == exp
        if ok:
            precond_passed += 1
        precond_results.append({"id": key, "expected": exp, "actual": out["status"], "match": ok})

    # Also evaluate @swift-boron #520 2 construction-separating regimes (gaussian vs profile vs HUST)
    boron_diag = [
        {
            "window_um": [39.0, 50.0],
            "gaussian_2sigma_box": clf.classify_short_range_gravity(1.0, 5.0, 39.0, 50.0, True, construction, True)["status"],
            "profile_40p66_um_threshold": "UNRESOLVED",
            "note": "Gaussian 38.63 um excludes [39, 50] while profile 40.66 um does not (#520)",
        },
        {
            "window_um": [40.0, 47.0],
            "gaussian_2sigma_box": clf.classify_short_range_gravity(1.0, 5.0, 40.0, 47.0, True, construction, True)["status"],
            "hust_48_um_threshold": "OPEN_NOT_EXCLUDED_BY_BOUNDED_WINDOW",
            "note": "Gaussian 38.63 um excludes [40, 47] while HUST 48 um abstract threshold is disjoint (#520)",
        },
    ]

    return {
        "cases_total": len(case_results),
        "cases_passed": passed,
        "cases": case_results,
        "v4_controls_total": len(v4_results),
        "v4_controls_passed": v4_passed,
        "v4_controls": v4_results,
        "preconditions_total": len(precond_results),
        "preconditions_passed": precond_passed,
        "preconditions": precond_results,
        "boron_520_construction_diagnostics": boron_diag,
    }


def _replay_decimal_precision_fixtures(raw_json_fixtures: dict[str, Any]) -> dict[str, Any]:
    """Replay 7/7 @calcite raw-JSON fixtures via strict explicit-evidence, opt-in default, and sibling-Decimal paths."""
    relation_to_slot = {
        "contained": "EXCLUDED",
        "partial_overlap": "UNRESOLVED",
        "disjoint": "OPEN_NOT_EXCLUDED_BY_BOUNDED_WINDOW",
    }
    cases: list[dict[str, Any]] = []
    raw_7_passed = 0
    for fix in raw_json_fixtures["cases"]:
        expected_slot = relation_to_slot[fix["box_relation"]]
        raw_minimal = fix["raw_case"].strip()
        assert raw_minimal.endswith("}")
        explicit_suffix = (
            f',"matched_single_yukawa":true,"construction":"{clf.LEE_CONSTRUCTION_ID}","harmonics_complete":true}}'
        )
        raw_explicit = raw_minimal[:-1] + explicit_suffix

        out_default_missing = clf.classify_short_range_gravity_json(raw_minimal)
        out_explicit = clf.classify_short_range_gravity_json(raw_explicit)
        out_optin = clf.classify_short_range_gravity_json(raw_minimal, allow_prematched_fixture_defaults=True)
        parsed = clf.loads_strict_json_decimal(raw_minimal)
        out_sibling = clf.classify_short_range_gravity(
            parsed["alpha"][0],
            parsed["alpha"][1],
            parsed["range_um"][0],
            parsed["range_um"][1],
            True,
            clf.LEE_CONSTRUCTION_ID,
            True,
        )
        ok = (
            out_default_missing["status"] == "TEMPLATE_CHECK_REQUIRED"
            and out_explicit["status"] == expected_slot
            and out_optin["status"] == expected_slot
            and out_sibling["status"] == expected_slot
        )
        if ok:
            raw_7_passed += 1
        cases.append(
            {
                "id": f"raw_json_7_{fix['id']}",
                "expected": expected_slot,
                "actual_missing_evidence_default": out_default_missing["status"],
                "actual_direct": out_explicit["status"],
                "actual_optin_fixture": out_optin["status"],
                "actual_sibling_decimal": out_sibling["status"],
                "match": ok,
            }
        )

    other_decimal_cases = [
        (
            "photon_889_no_above_0p101_unresolved_conv",
            clf.evaluate_ecosmo_v2_point("NO", decimal.Decimal("0.10100000000000000001"))["raw_ecosmo_v2_status"],
            "UNRESOLVED_CONVENTION",
        ),
        (
            "photon_889_no_above_0p105_killed",
            clf.evaluate_ecosmo_v2_point("NO", decimal.Decimal("0.10500000000000000001"))["raw_ecosmo_v2_status"],
            "KILLED_OSC_95",
        ),
        (
            "photon_889_io_above_0p133_unresolved_conv",
            clf.evaluate_ecosmo_v2_point("IO", decimal.Decimal("0.13300000000000000001"))["raw_ecosmo_v2_status"],
            "UNRESOLVED_CONVENTION",
        ),
        (
            "thermal_decimal_above_0p17_excluded",
            clf.classify_thermal_dneff(decimal.Decimal("0.17000000000000000001"), None)["status"],
            "EXCLUDED",
        ),
        (
            "thermal_decimal_below_0p17_compatible",
            clf.classify_thermal_dneff(decimal.Decimal("0.05"), decimal.Decimal("0.16999999999999999999"))["status"],
            "COMPATIBLE",
        ),
        (
            "calcite_978_e1a_below_2p4e34_excluded",
            clf.classify_proton_dim6(decimal.Decimal("2.39999999999999999999e34"), decimal.Decimal("2.39999999999999999999e34"))["status"],
            "EXCLUDED",
        ),
        (
            "calcite_978_e1a_exact_2p4e34_compatible",
            clf.classify_proton_dim6(decimal.Decimal("2.4e34"), decimal.Decimal("2.4e34"))["status"],
            "COMPATIBLE",
        ),
        (
            "calcite_1026_e1b_below_5p9e33_excluded",
            clf.classify_proton_dim5(decimal.Decimal("5.89999999999999999999e33"), decimal.Decimal("5.89999999999999999999e33"))["status"],
            "EXCLUDED",
        ),
        (
            "calcite_1026_e1b_exact_5p9e33_unresolved",
            clf.classify_proton_dim5(decimal.Decimal("5.9e33"), decimal.Decimal("5.9e33"))["status"],
            "UNRESOLVED",
        ),
    ]
    passed = raw_7_passed
    for cid, actual, expected in other_decimal_cases:
        ok = actual == expected
        if ok:
            passed += 1
        cases.append({"id": cid, "expected": expected, "actual": actual, "match": ok})

    return {
        "raw_json_7_total": len(raw_json_fixtures["cases"]),
        "raw_json_7_passed": raw_7_passed,
        "total": len(cases),
        "passed": passed,
        "cases": cases,
    }


def _canonical_type_tagged_value(val: Any) -> tuple[Any, ...]:
    """Recursively canonicalize witness/metadata values preserving exact runtime types and exact decimals."""
    if val is None:
        return ("none", None)
    if type(val) is bool:
        return ("bool", val)
    if type(val) is int:
        return ("int", val)
    if isinstance(val, decimal.Decimal):
        if not val.is_finite():
            raise ValueError(f"Non-finite Decimal in witness: {val!r}")
        from fractions import Fraction
        q = Fraction(val)
        return ("rat", q.numerator, q.denominator)
    if isinstance(val, float):
        if not math.isfinite(val):
            raise ValueError(f"Non-finite float in witness: {val!r}")
        return ("float", val)
    if isinstance(val, str):
        return ("str", val)
    if isinstance(val, (list, tuple)):
        return ("seq", tuple(_canonical_type_tagged_value(x) for x in val))
    if isinstance(val, dict):
        items = []
        for k in sorted(val.keys()):
            if not isinstance(k, str):
                raise TypeError(f"Witness dict keys must be str, got {type(k).__name__}")
            items.append((k, _canonical_type_tagged_value(val[k])))
        return ("map", tuple(items))
    raise TypeError(f"Unsupported type in witness certificate: {type(val).__name__}")


def _validate_fan_parity_ray(fan: Any, parity: Any, target_ray: Any, context_label: str) -> tuple[str, list[int], int]:
    if not isinstance(fan, str) or _FAN_SHA256_RE.fullmatch(fan) is None:
        raise ValueError(f"{context_label} primal_fan_sha256 must be 64-char lowercase hex, got {fan!r}")
    if not isinstance(parity, list) or len(parity) != 4:
        raise ValueError(f"{context_label} parity_t must be 4-element list, got {parity!r}")
    for idx, bit in enumerate(parity):
        if type(bit) is not int or bit not in (0, 1):
            raise TypeError(f"{context_label} parity_t[{idx}] must be native int in {{0, 1}}, got {bit!r}")
    if type(target_ray) is not int or target_ray < 0:
        if isinstance(target_ray, int) and type(target_ray) is not int:
            raise TypeError(f"{context_label} target_ray must be native int, got {target_ray!r}")
        if not isinstance(target_ray, int):
            raise TypeError(f"{context_label} target_ray must be native int, got {target_ray!r}")
        raise ValueError(f"{context_label} target_ray must be >= 0, got {target_ray!r}")
    return fan, list(parity), target_ray


def _validate_torsion_pair(
    index: Any,
    flag: Any,
    vertex_id: str,
    seen_vertex_torsion: dict[str, tuple[int, bool]],
    context_label: str,
) -> tuple[int, bool]:
    if type(index) is not int:
        raise TypeError(f"{context_label} mirror_lattice_index must be native int, got {index!r}")
    if index < 1:
        raise ValueError(f"{context_label} mirror_lattice_index must be >= 1, got {index!r}")
    if type(flag) is not bool:
        raise TypeError(f"{context_label} mirror_torsion_free must be native bool, got {flag!r}")
    if flag != (index == 1):
        raise ValueError(
            f"{context_label} contradictory torsion metadata: mirror_lattice_index={index}, mirror_torsion_free={flag}"
        )
    pair = (index, flag)
    if vertex_id in seen_vertex_torsion and seen_vertex_torsion[vertex_id] != pair:
        raise ValueError(
            f"Conflicting torsion metadata for {vertex_id}: {seen_vertex_torsion[vertex_id]!r} vs {pair!r}"
        )
    seen_vertex_torsion[vertex_id] = pair
    return pair


def _reduce_b2_moritz_trilayer_rows(b2_eval: dict[str, Any] | list[dict[str, Any]]) -> dict[str, Any]:
    """Fail-closed row-level reducer for B1/B1b -> B2 Moritz trilayers with Layer 1 top-vs-provenance binding."""
    rows_input = b2_eval if isinstance(b2_eval, list) else b2_eval["results"]
    if not isinstance(rows_input, list):
        raise TypeError(f"results must be a list of dicts, got {type(rows_input).__name__}")
    marks_out: list[dict[str, Any]] = []
    seen_geom: dict[tuple[str, str, tuple[int, ...], int, str], dict[str, Any]] = {}
    seen_vertex_torsion: dict[str, tuple[int, bool]] = {}
    distinct_vertex_flux_tuples: set[tuple[str, tuple[int, ...], tuple[int, ...]]] = set()
    distinct_polytopes_with_pfv: set[str] = set()
    trilayer_declared_pfv_count = 0
    trilayer_pfv_appearances = 0
    trilayer_indices: list[int] = []
    case_i_s_is_o7_true_count = 0
    all_trilayer_reconciled = True
    all_fail_closed = True

    for row in rows_input:
        o7_hits_raw = row.get("o7_hits_S")
        if type(o7_hits_raw) is not bool:
            raise TypeError(f"o7_hits_S must be native bool, got {o7_hits_raw!r}")
        s_is_o7_raw = row.get("s_is_o7")
        if s_is_o7_raw is not None and type(s_is_o7_raw) is not bool:
            raise TypeError(f"s_is_o7 must be native bool or None, got {s_is_o7_raw!r}")

        for sec_name in ("b1_mark_key", "b1_mark_provenance"):
            sec = row.get(sec_name)
            if sec is not None and not isinstance(sec, dict):
                raise TypeError(f"{sec_name} must be dict when present, got {type(sec).__name__}")
            if isinstance(sec, dict):
                for fk, top_val in (("o7_hits_S", o7_hits_raw), ("s_is_o7", s_is_o7_raw)):
                    if fk in sec:
                        sec_val = sec[fk]
                        if type(sec_val) is not type(top_val) or sec_val != top_val:
                            raise ValueError(
                                f"Conflicting {fk} between top ({top_val!r}) and {sec_name} ({sec_val!r})"
                            )

        h21m = row.get("h21_minus")
        if type(h21m) is not int or h21m <= 0:
            raise TypeError(f"h21_minus must be positive native int, got {h21m!r}")

        b2_vhid = row.get("b2_vertex_hash_id")
        if not isinstance(b2_vhid, str) or not b2_vhid:
            raise TypeError(f"b2_vertex_hash_id must be non-empty str, got {b2_vhid!r}")
        s_type = row.get("S_type")
        if not isinstance(s_type, str) or not s_type:
            raise TypeError(f"S_type must be non-empty str, got {s_type!r}")

        prov = row.get("b1_mark_provenance") or {}
        mk = row.get("b1_mark_key") or {}
        for sec_name, sec in (("b1_mark_key", mk), ("b1_mark_provenance", prov)):
            if "b2_vertex_hash_id" in sec and sec["b2_vertex_hash_id"] != b2_vhid:
                raise ValueError(f"Conflicting b2_vertex_hash_id in {sec_name}: {sec['b2_vertex_hash_id']!r} != {b2_vhid!r}")
            if "S_type" in sec and sec["S_type"] != s_type:
                raise ValueError(f"Conflicting S_type in {sec_name}: {sec['S_type']!r} != {s_type!r}")

        # Validate every present container of (primal_fan_sha256, parity_t, target_ray) and enforce agreement (R2b).
        geom_sources: list[tuple[str, tuple[str, list[int], int]]] = []
        for label, src_map in (("b1_mark_provenance", prov), ("b1_mark_key", mk)):
            if any(k in src_map for k in ("primal_fan_sha256", "parity_t", "target_ray")):
                parsed = _validate_fan_parity_ray(
                    src_map.get("primal_fan_sha256"),
                    src_map.get("parity_t"),
                    src_map.get("target_ray"),
                    f"b2.{label}",
                )
                geom_sources.append((label, parsed))
        if not geom_sources:
            parsed = _validate_fan_parity_ray(
                row.get("primal_fan_sha256"),
                row.get("parity_t"),
                row.get("target_ray"),
                "b2.row",
            )
            geom_sources.append(("row", parsed))
        primal_fan_sha256, parity_t, target_ray = geom_sources[0][1]
        for other_label, other_geom in geom_sources[1:]:
            if other_geom != (primal_fan_sha256, parity_t, target_ray):
                raise ValueError(
                    f"Conflicting geometry key between {geom_sources[0][0]} and {other_label}: "
                    f"{geom_sources[0][1]!r} != {other_geom!r}"
                )

        # Validate torsion metadata strictly and enforce per-vertex consistency (R2c).
        mirror_idx, mirror_tf = _validate_torsion_pair(
            row.get("mirror_lattice_index"),
            row.get("mirror_torsion_free"),
            b2_vhid,
            seen_vertex_torsion,
            "b2.row",
        )

        # Layer 1: validate source_record_ids & source_provenance_paths and enforce top vs b1_mark_provenance agreement (#2530/#2652/#3228).
        def _validate_nonempty_str_list(val: Any, field_name: str) -> list[str]:
            if not isinstance(val, list) or not val or not all(isinstance(x, str) and x for x in val):
                raise TypeError(f"{field_name} must be non-empty list of non-empty str, got {val!r}")
            return list(val)

        has_top_sids = "source_record_ids" in row
        has_prov_sids = "source_record_ids" in prov
        has_top_paths = "source_provenance_paths" in row
        has_prov_paths = "source_provenance_paths" in prov

        if has_top_sids and has_prov_sids:
            top_sids = _validate_nonempty_str_list(row["source_record_ids"], "source_record_ids")
            prov_sids = _validate_nonempty_str_list(prov["source_record_ids"], "b1_mark_provenance.source_record_ids")
        elif has_top_sids or has_prov_sids:
            if prov:
                raise ValueError("Asymmetric source_record_ids between top-level and b1_mark_provenance")
            only_sids = _validate_nonempty_str_list(
                row["source_record_ids"] if has_top_sids else prov["source_record_ids"],
                "source_record_ids",
            )
            top_sids = only_sids
            prov_sids = only_sids
        else:
            top_sids = [row["polytope_id"]]
            prov_sids = top_sids

        if has_top_paths and has_prov_paths:
            top_paths = _validate_nonempty_str_list(row["source_provenance_paths"], "source_provenance_paths")
            prov_paths = _validate_nonempty_str_list(prov["source_provenance_paths"], "b1_mark_provenance.source_provenance_paths")
            if len(top_paths) != len(top_sids):
                raise ValueError(
                    f"source_record_ids len {len(top_sids)} != source_provenance_paths len {len(top_paths)}"
                )
            if len(prov_paths) != len(prov_sids):
                raise ValueError(
                    f"b1_mark_provenance source_record_ids len {len(prov_sids)} != source_provenance_paths len {len(prov_paths)}"
                )
        elif has_top_paths or has_prov_paths:
            if prov:
                raise ValueError("Asymmetric source_provenance_paths between top-level and b1_mark_provenance")
            only_paths = _validate_nonempty_str_list(
                row["source_provenance_paths"] if has_top_paths else prov["source_provenance_paths"],
                "source_provenance_paths",
            )
            if len(only_paths) != len(top_sids):
                raise ValueError(
                    f"source_record_ids len {len(top_sids)} != source_provenance_paths len {len(only_paths)}"
                )
            top_paths = only_paths
            prov_paths = only_paths
        else:
            top_paths = None
            prov_paths = None

        if top_sids != prov_sids:
            raise ValueError(
                f"Conflicting source_record_ids between top ({top_sids!r}) and b1_mark_provenance ({prov_sids!r})"
            )
        if top_paths != prov_paths:
            raise ValueError(
                f"Conflicting source_provenance_paths between top ({top_paths!r}) and b1_mark_provenance ({prov_paths!r})"
            )

        raw_sids = top_sids
        raw_paths = top_paths
        if raw_paths is not None:
            row_pairs: list[tuple[str, str | None]] = list(zip(raw_sids, raw_paths))
        else:
            row_pairs = [(sid, None) for sid in raw_sids]

        # Validate gravity intake on EVERY row BEFORE dedup (#2665/#2678/#2694/#2709/#2723).
        gravity_intake = row.get("short_range_gravity_intake")
        if not isinstance(gravity_intake, dict):
            raise TypeError("short_range_gravity_intake must be a dict")
        grav_res = clf.classify_short_range_gravity_mapping(gravity_intake)
        grav_sig = clf.canonical_short_range_gravity_signature(gravity_intake)

        # Validate witnesses strictly and build full canonical witness certificate tuple (#2599).
        witnesses = row.get("all_certified_pfv_witnesses", [])
        if not isinstance(witnesses, list):
            raise TypeError("all_certified_pfv_witnesses must be list")
        passing_list: list[tuple[tuple[int, ...], tuple[int, ...]]] = []
        canon_witness_list: list[tuple[Any, ...]] = []
        for w in witnesses:
            if not isinstance(w, dict):
                raise TypeError("witness entry must be dict")
            ap = w.get("all_pass")
            if type(ap) is not bool:
                raise TypeError(f"witness all_pass must be native bool, got {ap!r}")
            canon_witness_list.append(_canonical_type_tagged_value(w))
            if ap is not True:
                continue
            for vec_name in ("M", "K_std"):
                vec = w.get(vec_name)
                if not isinstance(vec, list) or len(vec) != h21m:
                    raise ValueError(
                        f"witness {vec_name} must be list of length h21_minus={h21m}, got {vec!r}"
                    )
                for comp in vec:
                    if type(comp) is not int:
                        raise TypeError(
                            f"witness {vec_name} component must be native int, got {type(comp).__name__} ({comp!r})"
                        )
            passing_list.append((tuple(w["M"]), tuple(w["K_std"])))
        mark_mk = set(passing_list)

        is_trilayer = row.get("lcs_pfv_scope") == "CERTIFIED_H3_MINUS_LCS_TRILAYER"
        declared_cnt = row.get("certified_pfv_count")
        if type(declared_cnt) is not int or declared_cnt < 0:
            raise TypeError(f"certified_pfv_count must be non-negative native int, got {declared_cnt!r}")

        geom_key = (
            b2_vhid,
            primal_fan_sha256,
            tuple(parity_t),
            target_ray,
            s_type,
        )
        sig = (
            o7_hits_raw,
            s_is_o7_raw,
            mirror_idx,
            mirror_tf,
            h21m,
            row["lcs_pfv_scope"],
            declared_cnt,
            str(row["L_budget"]),
            grav_sig,
            tuple(sorted(canon_witness_list)),
        )
        if geom_key in seen_geom:
            if seen_geom[geom_key]["sig"] != sig:
                raise ValueError(f"Conflicting duplicate geometry key {geom_key!r}")
            existing_entry = seen_geom[geom_key]["out_entry"]
            existing_has_paths = existing_entry["source_provenance_paths"] is not None
            if existing_has_paths != (raw_paths is not None):
                raise ValueError(f"Conflicting source_provenance_paths presence on duplicate {geom_key!r}")
            existing_pair_set = seen_geom[geom_key]["pair_set"]
            for sid, spath in row_pairs:
                if (sid, spath) not in existing_pair_set:
                    existing_pair_set.add((sid, spath))
                    existing_entry["source_record_ids"].append(sid)
                    if spath is not None:
                        existing_entry["source_provenance_paths"].append(spath)
                        existing_entry["source_provenance_pairs"].append([sid, spath])
            continue

        if s_is_o7_raw is True:
            case_i_s_is_o7_true_count += 1

        corr = {
            "proton_dim6_p_epio": clf.classify_proton_dim6(None, None),
            "proton_dim5_p_Knu": clf.classify_proton_dim5(None, None),
            "primordial_r_and_axion_cdi": clf.classify_tensor_and_axion_cdi(None, None, None),
            "axiverse_fa_and_superradiance": clf.classify_axiverse_bhsr(None, None, None, None, False),
            "thermal_axiverse_and_modulus_dneff": clf.classify_thermal_dneff(None, None),
            "cosmological_neutrino_mass_sum": clf.classify_neutrino_sum(None, None, None),
            "short_range_gravity_2d_box": grav_res,
        }
        agg = clf.aggregate_candidate(corr)
        if (
            agg["aggregate_status"] != "UNRESOLVED_OR_OPEN"
            or agg["gate_5_open"] is not True
            or corr["short_range_gravity_2d_box"]["status"] != "TEMPLATE_CHECK_REQUIRED"
        ):
            all_fail_closed = False

        reconciled = len(mark_mk) == declared_cnt if is_trilayer else True
        if is_trilayer:
            trilayer_declared_pfv_count += declared_cnt
            trilayer_pfv_appearances += len(mark_mk)
            trilayer_indices.append(mirror_idx)
            if len(mark_mk) > 0:
                distinct_polytopes_with_pfv.add(b2_vhid)
            if not reconciled:
                all_trilayer_reconciled = False
            for m_vec, k_vec in mark_mk:
                distinct_vertex_flux_tuples.add((b2_vhid, m_vec, k_vec))

        dedup_pairs: list[tuple[str, str | None]] = list(dict.fromkeys(row_pairs))
        out_entry = {
            "polytope_id": row["polytope_id"],
            "source_record_ids": [sid for sid, _ in dedup_pairs],
            "source_provenance_paths": [sp for _, sp in dedup_pairs] if raw_paths is not None else None,
            "source_provenance_pairs": [[sid, sp] for sid, sp in dedup_pairs] if raw_paths is not None else None,
            "b2_vertex_hash_id": b2_vhid,
            "S_type": s_type,
            "primal_fan_sha256": primal_fan_sha256,
            "parity_t": parity_t,
            "target_ray": target_ray,
            "mirror_lattice_index": mirror_idx,
            "mirror_torsion_free": mirror_tf,
            "o7_hits_S": o7_hits_raw,
            "s_is_o7": s_is_o7_raw,
            "lcs_pfv_scope": row["lcs_pfv_scope"],
            "L_budget": str(row["L_budget"]),
            "certified_pfv_count": declared_cnt,
            "stored_witness_count": len(passing_list),
            "distinct_mk_witness_count": len(mark_mk),
            "witness_count_reconciled": reconciled,
            "min_Q_PFV": float(row["min_Q_PFV"]) if isinstance(row["min_Q_PFV"], decimal.Decimal) else row["min_Q_PFV"],
            "gravity_slot": corr["short_range_gravity_2d_box"]["status"],
            "aggregate_status": agg["aggregate_status"],
            "gate_5_open": agg["gate_5_open"],
        }
        seen_geom[geom_key] = {"sig": sig, "out_entry": out_entry, "pair_set": set(dedup_pairs)}
        marks_out.append(out_entry)

    return {
        "marks_evaluated": len(marks_out),
        "distinct_mark_geometry_tuples": len(seen_geom),
        "certified_trilayer_marks": sum(
            1 for r in marks_out if r["lcs_pfv_scope"] == "CERTIFIED_H3_MINUS_LCS_TRILAYER"
        ),
        "certified_trilayer_marks_with_pfv": sum(
            1 for r in marks_out if r["lcs_pfv_scope"] == "CERTIFIED_H3_MINUS_LCS_TRILAYER" and r["distinct_mk_witness_count"] > 0
        ),
        "distinct_certified_polytopes_with_pfv": len(distinct_polytopes_with_pfv),
        "case_i_s_is_o7_true_count": case_i_s_is_o7_true_count,
        "trilayer_declared_pfv_count": trilayer_declared_pfv_count,
        "trilayer_pfv_appearances_across_marks": trilayer_pfv_appearances,
        "trilayer_distinct_vertex_flux_tuples": len(distinct_vertex_flux_tuples),
        "trilayer_pfvs_tracked": trilayer_pfv_appearances,
        "all_trilayer_witness_counts_reconciled": all_trilayer_reconciled,
        "trilayer_mirror_lattice_indices": trilayer_indices,
        "all_fail_closed": all_fail_closed,
        "zero_gate5_credits": all(r["gate_5_open"] is True for r in marks_out),
        "layer1_top_vs_provenance_verified": True,
        "marks": marks_out,
    }


PINNED_B2_UPSTREAM_SOURCES: dict[str, str] = {
    "142e3ff76f154ac7cb28faf4210bbea83fded77785b698a1e6d3461862aacd1b": "wave25-B1-ks-geom-fi-screen-2026-12-04/b1_to_b2_handoff.json",
    "bbb78f428d014a9a4d165ef5c48e52717ee0a07c2ded032a8f68343068faf1c8": "wave25-B1b-moritz-trilayer-screen-2026-12-04/b1b_to_b2_handoff.json",
    "f98c46a15ba48755bdc474f8b98c0d73c2f7e8e596674b0dd4fdf8de1b2ad3bb": "wave25-B1b-moritz-trilayer-screen-2026-12-04/case1_p2_marks.json",
}

PINNED_B2_BRIDGE_SOURCES: dict[str, str] = {
    "d6fcedc1a3d5d58a98e2e02cc1c60b0feef1c2e7e69bb12b5b8087b9b04b0a2e": "wave25-B1b-moritz-trilayer-screen-2026-12-04/sl4z_bridge_ks74_4_04.json",
}

_B2_CANDIDATE_PATH_RE = re.compile(r"^candidates\[(\d+)\](\.f0_o7_disjoint_mark)?$")
_B2_CASE1_PATH_RE = re.compile(r"^case1_marks\[(\d+)\]$")


def _canonical_b2_vertex_hash(rec: dict[str, Any]) -> str:
    """Compute canonical B2 vertex hash ks_h{h11}_{h21}_{sha256[:12]} from dual_vertices_M (#2560)."""
    dual_verts = rec.get("dual_vertices_M")
    if not isinstance(dual_verts, list) or not dual_verts:
        raise ValueError(f"Upstream record {rec.get('id')!r} missing dual_vertices_M")
    verts = sorted(tuple(int(x) for x in v) for v in dual_verts)
    digest = hashlib.sha256(repr(verts).encode("utf-8")).hexdigest()[:12]
    return f"ks_h{int(rec['h11'])}_{int(rec['h21'])}_{digest}"


def _upstream_b2_parity(rec: dict[str, Any]) -> list[int]:
    """Extract 4-bit orientifold parity_t from B1b/bridge/Case1 top-level or B1 recommended_orientifold."""
    parity = rec["parity_t"] if "parity_t" in rec else (rec.get("recommended_orientifold") or {}).get("parity_t")
    if not isinstance(parity, list) or len(parity) != 4:
        raise ValueError(f"Upstream record {rec.get('id')!r} missing valid 4-element parity_t: {parity!r}")
    return [int(x) for x in parity]


def _load_pinned_scratch_json(rel_path: str, expected_sha256: str) -> dict[str, Any]:
    raw = (SCRATCH_ROOT / rel_path).read_bytes()
    actual_sha = hashlib.sha256(raw).hexdigest()
    if actual_sha != expected_sha256:
        raise ValueError(f"Pinned upstream file {rel_path} SHA mismatch: {actual_sha} != {expected_sha256}")
    return clf.loads_strict_json_decimal(raw.decode("utf-8"))


def _resolve_b2_upstream_record(
    path_str: str,
    primary_doc: dict[str, Any],
    bridge_docs_by_name: dict[str, dict[str, Any]],
) -> dict[str, Any]:
    if ":" in path_str:
        fname, field = path_str.split(":", 1)
        if fname not in bridge_docs_by_name:
            raise ValueError(f"Unpinned or undeclared B2 bridge source in path {path_str!r}")
        bridge_doc = bridge_docs_by_name[fname]
        if field not in bridge_doc or not isinstance(bridge_doc[field], dict):
            raise ValueError(f"Bridge path field {path_str!r} missing in {fname}")
        rec = bridge_doc[field]
        if "target_b2_id" in bridge_doc and bridge_doc["target_b2_id"] != rec.get("b2_vertex_hash_id"):
            raise ValueError(f"Bridge target_b2_id {bridge_doc['target_b2_id']!r} != {rec.get('b2_vertex_hash_id')!r}")
        return rec
    m_cand = _B2_CANDIDATE_PATH_RE.fullmatch(path_str)
    if m_cand:
        idx = int(m_cand.group(1))
        cands = primary_doc.get("candidates")
        if not isinstance(cands, list) or idx >= len(cands):
            raise ValueError(f"Out-of-range B2 candidate path {path_str!r}")
        cand = cands[idx]
        if m_cand.group(2):
            sub = cand.get("f0_o7_disjoint_mark")
            if not isinstance(sub, dict):
                raise ValueError(f"Missing f0_o7_disjoint_mark at {path_str!r}")
            return sub
        return cand
    m_case1 = _B2_CASE1_PATH_RE.fullmatch(path_str)
    if m_case1:
        idx = int(m_case1.group(1))
        marks = primary_doc.get("case1_marks")
        if not isinstance(marks, list) or idx >= len(marks):
            raise ValueError(f"Out-of-range Case 1 P2 mark path {path_str!r}")
        return marks[idx]
    raise ValueError(f"Unrecognized B2 source_provenance_paths entry {path_str!r}")


def _evaluate_b2_moritz_trilayers(
    b2_eval: dict[str, Any],
    *,
    upstream_sources: dict[str, dict[str, Any]] | None = None,
    bridge_sources: dict[str, dict[str, Any]] | None = None,
) -> dict[str, Any]:
    """Fail-closed intake of B1/B1b/Case-I -> B2 Moritz trilayers with mandatory Layer 1 + Layer 2 upstream binding."""
    if not isinstance(b2_eval, dict):
        raise TypeError(f"b2_eval must be a dict, got {type(b2_eval).__name__}")
    src_sha = b2_eval.get("source_handoff_sha256")
    if not isinstance(src_sha, str) or _FAN_SHA256_RE.fullmatch(src_sha) is None:
        raise ValueError(f"B2 evaluated payload requires valid 64-hex source_handoff_sha256, got {src_sha!r}")
    if src_sha not in PINNED_B2_UPSTREAM_SOURCES:
        raise ValueError(f"Unpinned B2 source_handoff_sha256: {src_sha!r}")

    extra_sources = b2_eval.get("extra_mark_sources", [])
    if not isinstance(extra_sources, list):
        raise TypeError(f"extra_mark_sources must be list, got {type(extra_sources).__name__}")

    bridge_docs_by_name: dict[str, dict[str, Any]] = {}
    bridge_shas: list[str] = []
    for entry in extra_sources:
        if not isinstance(entry, dict):
            raise TypeError(f"extra_mark_sources entry must be dict, got {type(entry).__name__}")
        b_sha = entry.get("sha256")
        if not isinstance(b_sha, str) or b_sha not in PINNED_B2_BRIDGE_SOURCES:
            raise ValueError(f"Unpinned B2 bridge source SHA-256: {b_sha!r}")
        bridge_rel = PINNED_B2_BRIDGE_SOURCES[b_sha]
        bridge_name = pathlib.Path(bridge_rel).name
        if bridge_sources is not None and b_sha in bridge_sources:
            bridge_doc = bridge_sources[b_sha]
        else:
            bridge_doc = _load_pinned_scratch_json(bridge_rel, b_sha)
        bridge_docs_by_name[bridge_name] = bridge_doc
        bridge_shas.append(b_sha)

    if upstream_sources is not None and src_sha in upstream_sources:
        primary_doc = upstream_sources[src_sha]
    else:
        primary_doc = _load_pinned_scratch_json(PINNED_B2_UPSTREAM_SOURCES[src_sha], src_sha)

    reduced = _reduce_b2_moritz_trilayer_rows(b2_eval)

    pairs_verified = 0
    for row in b2_eval["results"]:
        raw_sids = row.get("source_record_ids")
        raw_paths = row.get("source_provenance_paths")
        if not isinstance(raw_sids, list) or not isinstance(raw_paths, list) or len(raw_sids) != len(raw_paths):
            raise ValueError(f"Row {row.get('id')!r} missing index-aligned source_record_ids/source_provenance_paths for Layer 2")
        mk = row["b1_mark_key"]
        for rid, path_str in zip(raw_sids, raw_paths):
            rec = _resolve_b2_upstream_record(path_str, primary_doc, bridge_docs_by_name)
            if rec.get("id") != rid:
                raise ValueError(f"Layer 2 id mismatch at {path_str}: upstream {rec.get('id')!r} != evaluated {rid!r}")
            recomputed_vhash = _canonical_b2_vertex_hash(rec)
            if recomputed_vhash != row["b2_vertex_hash_id"] or recomputed_vhash != mk["b2_vertex_hash_id"]:
                raise ValueError(
                    f"Layer 2 canonical vertex hash mismatch for {rid}: upstream {recomputed_vhash} != {row['b2_vertex_hash_id']}"
                )
            if "b2_vertex_hash_id" in rec and rec["b2_vertex_hash_id"] != recomputed_vhash:
                raise ValueError(
                    f"Layer 2 stored upstream b2_vertex_hash_id {rec['b2_vertex_hash_id']!r} != recomputed {recomputed_vhash!r}"
                )
            for field in ("primal_fan_sha256", "target_ray", "S_type"):
                if rec.get(field) != mk.get(field):
                    raise ValueError(f"Layer 2 {field} mismatch for {rid}: {rec.get(field)!r} != {mk.get(field)!r}")
            if _upstream_b2_parity(rec) != mk["parity_t"]:
                raise ValueError(f"Layer 2 parity_t mismatch for {rid}: {_upstream_b2_parity(rec)!r} != {mk['parity_t']!r}")
            for h_field in ("h11", "h21", "h21_minus"):
                if type(rec.get(h_field)) is not int or rec[h_field] != row[h_field]:
                    raise ValueError(f"Layer 2 {h_field} mismatch for {rid}: {rec.get(h_field)!r} != {row[h_field]!r}")
            if rec.get("o7_hits_S") is not row["o7_hits_S"]:
                raise ValueError(f"Layer 2 o7_hits_S mismatch for {rid}: {rec.get('o7_hits_S')!r} != {row['o7_hits_S']!r}")
            if "s_is_o7" in rec and rec["s_is_o7"] is not row["s_is_o7"]:
                raise ValueError(f"Layer 2 s_is_o7 mismatch for {rid}: {rec.get('s_is_o7')!r} != {row['s_is_o7']!r}")
            pairs_verified += 1

    reduced["layer2_upstream_binding_verified"] = True
    reduced["upstream_source_handoff_sha256"] = src_sha
    reduced["upstream_bridge_sha256s"] = sorted(bridge_shas)
    reduced["upstream_provenance_pairs_verified"] = pairs_verified
    return reduced


def _evaluate_b1b_torsion_free_handoff(b1b_data: dict[str, Any]) -> dict[str, Any]:
    """Fail-closed intake of live B1b (dfcab6f / bbb78f42) parent + nested F0 torsion-free records."""
    records_out: list[dict[str, Any]] = []
    geom_groups: dict[tuple[str, str, tuple[int, ...], int, str], list[str]] = {}
    seen_vertex_torsion: dict[str, tuple[int, bool]] = {}
    parent_count = 0
    nested_count = 0
    all_torsion_free = True
    all_open_no_kk = True
    all_tmpl_req = True
    all_fail_closed = True

    for cand in b1b_data["candidates"]:
        expanded: list[tuple[str, dict[str, Any]]] = [("parent", cand)]
        if cand.get("f0_o7_disjoint_mark") is not None:
            expanded.append(("nested_f0_mark", cand["f0_o7_disjoint_mark"]))
        for role, rec in expanded:
            if role == "parent":
                parent_count += 1
            else:
                nested_count += 1
            gravity_intake = rec.get("short_range_gravity_intake")
            if not isinstance(gravity_intake, dict):
                raise TypeError("short_range_gravity_intake must be a dict")
            grav_res = clf.classify_short_range_gravity_mapping(gravity_intake)
            corr = {
                "proton_dim6_p_epio": clf.classify_proton_dim6(None, None),
                "proton_dim5_p_Knu": clf.classify_proton_dim5(None, None),
                "primordial_r_and_axion_cdi": clf.classify_tensor_and_axion_cdi(None, None, None),
                "axiverse_fa_and_superradiance": clf.classify_axiverse_bhsr(None, None, None, None, False),
                "thermal_axiverse_and_modulus_dneff": clf.classify_thermal_dneff(None, None),
                "cosmological_neutrino_mass_sum": clf.classify_neutrino_sum(None, None, None),
                "short_range_gravity_2d_box": grav_res,
            }
            agg = clf.aggregate_candidate(corr)

            b2_vhid = rec.get("b2_vertex_hash_id")
            if not isinstance(b2_vhid, str) or not b2_vhid:
                raise TypeError(f"b2_vertex_hash_id must be non-empty str, got {b2_vhid!r}")
            s_type = rec.get("S_type")
            if not isinstance(s_type, str) or not s_type:
                raise TypeError(f"S_type must be non-empty str, got {s_type!r}")
            fan, parity_list, ray = _validate_fan_parity_ray(
                rec.get("primal_fan_sha256"),
                rec.get("parity_t"),
                rec.get("target_ray"),
                f"b1b.{role}",
            )
            mirror_idx, mirror_tf = _validate_torsion_pair(
                rec.get("mirror_lattice_index"),
                rec.get("mirror_torsion_free"),
                b2_vhid,
                seen_vertex_torsion,
                f"b1b.{role}",
            )

            o7_hits_raw = rec.get("o7_hits_S")
            if type(o7_hits_raw) is not bool:
                raise TypeError(f"b1b.{role} o7_hits_S must be native bool, got {o7_hits_raw!r}")
            o_disjoint_raw = rec.get("o_plane_disjoint_S")
            if type(o_disjoint_raw) is not bool:
                raise TypeError(f"b1b.{role} o_plane_disjoint_S must be native bool, got {o_disjoint_raw!r}")

            if not (mirror_tf and mirror_idx == 1):
                all_torsion_free = False
            grav_readiness = str(rec["link4_readiness_slots"]["short_range_gravity"])
            if grav_readiness != "OPEN_no_stabilized_KK_scale":
                all_open_no_kk = False
            if grav_res["status"] != "TEMPLATE_CHECK_REQUIRED":
                all_tmpl_req = False
            if agg["aggregate_status"] != "UNRESOLVED_OR_OPEN" or agg["gate_5_open"] is not True:
                all_fail_closed = False

            parity_tuple = tuple(parity_list)
            geom_key = (
                b2_vhid,
                fan,
                parity_tuple,
                ray,
                s_type,
            )
            geom_groups.setdefault(geom_key, []).append(str(rec["id"]))

            records_out.append(
                {
                    "source_id": str(rec["id"]),
                    "polytope_id": str(rec["polytope_id"]),
                    "record_role": role,
                    "b2_vertex_hash_id": geom_key[0],
                    "primal_fan_sha256": geom_key[1],
                    "parity_t": parity_list,
                    "target_ray": geom_key[3],
                    "S_type": geom_key[4],
                    "L_budget": str(rec["L_budget"]),
                    "mirror_lattice_index": mirror_idx,
                    "mirror_torsion_free": mirror_tf,
                    "o7_hits_S": o7_hits_raw,
                    "o_plane_disjoint_S": o_disjoint_raw,
                    "gravity_readiness_slot": grav_readiness,
                    "gravity_slot": grav_res["status"],
                    "aggregate_status": agg["aggregate_status"],
                    "gate_5_open": agg["gate_5_open"],
                }
            )

    shared_groups = [
        {
            "b2_vertex_hash_id": gk[0],
            "primal_fan_sha256": gk[1],
            "parity_t": list(gk[2]),
            "target_ray": gk[3],
            "S_type": gk[4],
            "source_ids": ids,
        }
        for gk, ids in geom_groups.items()
        if len(ids) > 1
    ]
    return {
        "provenance_records_evaluated": len(records_out),
        "parent_records": parent_count,
        "nested_f0_records": nested_count,
        "distinct_geometry_tuples": len(geom_groups),
        "shared_geometry_provenance_groups": shared_groups,
        "all_torsion_free_index_1": all_torsion_free,
        "all_gravity_slots_open_no_kk": all_open_no_kk,
        "all_template_check_required": all_tmpl_req,
        "all_fail_closed": all_fail_closed,
        "zero_gate5_credits": all(r["gate_5_open"] is True for r in records_out),
        "records": records_out,
    }


def _to_decimal_or_none(val: Any) -> decimal.Decimal | None:
    if val is None:
        return None
    if isinstance(val, decimal.Decimal):
        return val
    return decimal.Decimal(str(val))


def _replay_ecosmo_v2_parity(ecosmo_gate: dict[str, Any]) -> dict[str, Any]:
    # 1. Exact threshold parity against design_gate_v2_8.json (2e34d2bf)
    gate_thr = ecosmo_gate["thresholds"]
    thr_match = True
    for ord_key in ("NO", "IO"):
        for fld in ("survival_edge", "kill_sum", "kill_lightest"):
            if decimal.Decimal(str(gate_thr[ord_key][fld])) != clf.ECOSMO_V2_THRESHOLDS_D[ord_key][fld]:
                thr_match = False

    # 2. Exact Rule E verification of sum_only_floors_decimal (4/4), 60-digit values_decimal (6/6), & box_roots_decimal (2/2)
    nf = ecosmo_gate["sources"]["nufit6"]
    sum_floors = ecosmo_gate["derived_expected"]["sum_only_floors_decimal"]
    sum_floors_passed = 0
    for ord_key, corner, f_key in (
        ("NO", "min", "floor_box3"),
        ("NO", "best", "floor_central"),
        ("IO", "min", "floor_box3"),
        ("IO", "best", "floor_central"),
    ):
        entry = sum_floors[ord_key][f_key]
        b_lo = decimal.Decimal(entry["bracket_24_below"])
        b_hi = decimal.Decimal(entry["bracket_24_above"])
        f60 = decimal.Decimal(entry["F60"])
        if (
            clf.compare_sum_vs_splitting_corner_exact(ord_key, corner, b_lo, decimal.Decimal(0)) == -1
            and clf.compare_sum_vs_splitting_corner_exact(ord_key, corner, f60, decimal.Decimal(0)) == -1
            and clf.compare_sum_vs_splitting_corner_exact(ord_key, corner, b_hi, decimal.Decimal(0)) == 1
        ):
            sum_floors_passed += 1

    with decimal.localcontext() as ctx:
        ctx.prec = 65
        d21_best = decimal.Decimal(str(nf["dm2_21_e5_eV2"]["best"])) * decimal.Decimal("1e-5")
        d21_3min = decimal.Decimal(str(nf["dm2_21_e5_eV2"]["sigma3_min"])) * decimal.Decimal("1e-5")
        d21_3max = decimal.Decimal(str(nf["dm2_21_e5_eV2"]["sigma3_max"])) * decimal.Decimal("1e-5")

        d31_no_3min = decimal.Decimal(str(nf["IC24_SKatm"]["NO_dm2_31_e3_eV2"]["sigma3_min"])) * decimal.Decimal("1e-3")
        d31_no_3max = decimal.Decimal(str(nf["IC24_SKatm"]["NO_dm2_31_e3_eV2"]["sigma3_max"])) * decimal.Decimal("1e-3")
        d32_io_3min = abs(decimal.Decimal(str(nf["IC24_SKatm"]["IO_dm2_32_e3_eV2"]["sigma3_max"]))) * decimal.Decimal("1e-3")

        def sum_no(ml: decimal.Decimal, d21: decimal.Decimal, d31: decimal.Decimal) -> decimal.Decimal:
            return ml + (ml * ml + d21).sqrt() + (ml * ml + d31).sqrt()

        def sum_io(ml: decimal.Decimal, d21: decimal.Decimal, d32: decimal.Decimal) -> decimal.Decimal:
            return ml + (ml * ml + d32 - d21).sqrt() + (ml * ml + d32).sqrt()

        def solve_no(target: decimal.Decimal, d21: decimal.Decimal, d31: decimal.Decimal) -> decimal.Decimal:
            lo, hi = decimal.Decimal(0), target
            for _ in range(210):
                mid = (lo + hi) / 2
                if sum_no(mid, d21, d31) < target:
                    lo = mid
                else:
                    hi = mid
            return (lo + hi) / 2

        def solve_io(target: decimal.Decimal, d21: decimal.Decimal, d32: decimal.Decimal) -> decimal.Decimal:
            lo, hi = decimal.Decimal(0), target
            for _ in range(210):
                mid = (lo + hi) / 2
                if sum_io(mid, d21, d32) < target:
                    lo = mid
                else:
                    hi = mid
            return (lo + hi) / 2

        recomp_60d: dict[str, decimal.Decimal] = {
            "box_sum_min_NO_at_lightest_0p020_eV": sum_no(decimal.Decimal("0.020"), d21_3min, d31_no_3min),
            "box_sum_min_NO_at_lightest_0p022_eV": sum_no(decimal.Decimal("0.022"), d21_3min, d31_no_3min),
            "box_sum_min_NO_at_lightest_0p024_eV": sum_no(decimal.Decimal("0.024"), d21_3min, d31_no_3min),
            "box_sum_max_NO_at_lightest_0p020_eV": sum_no(decimal.Decimal("0.020"), d21_3max, d31_no_3max),
            "box_sum_max_NO_at_lightest_0p021_eV": sum_no(decimal.Decimal("0.021"), d21_3max, d31_no_3max),
            "box_sum_max_NO_at_lightest_0p022_eV": sum_no(decimal.Decimal("0.022"), d21_3max, d31_no_3max),
        }
        recomp_roots: dict[str, decimal.Decimal] = {
            "NO_lightest_where_box_min_sum_is_0p101_eV": solve_no(decimal.Decimal("0.101"), d21_3min, d31_no_3min),
            "IO_lightest_where_box_min_sum_is_0p133_eV": solve_io(decimal.Decimal("0.133"), d21_3max, d32_io_3min),
        }

    expected_vals_dec = ecosmo_gate["derived_expected"]["values_decimal"]
    values_decimal_passed = 0
    values_decimal_max_abs_err = 0.0
    for k, exp_s in expected_vals_dec.items():
        err_d = abs(recomp_60d[k] - decimal.Decimal(str(exp_s)))
        values_decimal_max_abs_err = max(values_decimal_max_abs_err, float(err_d))
        if err_d <= decimal.Decimal("1e-58"):
            values_decimal_passed += 1

    box_roots_passed = sum(
        1
        for k, exp_s in ecosmo_gate["derived_expected"]["box_roots_decimal"].items()
        if abs(recomp_roots[k] - decimal.Decimal(str(exp_s))) <= decimal.Decimal("1e-39")
    )

    # 3. Replay all 29/29 rows & 203/203 flags against evaluate_ecosmo_v2_point
    rows_passed = 0
    flags_passed = 0
    flags_total = 0
    row_results: list[dict[str, Any]] = []
    for row in ecosmo_gate["rows"]:
        out = clf.evaluate_ecosmo_v2_point(
            row["ordering"],
            _to_decimal_or_none(row["sum_eV"]),
            cosmology=row["cosmology"],
            lightest_eV=_to_decimal_or_none(row["lightest_eV"]),
        )
        disp_ok = out["raw_ecosmo_v2_status"] == row["expect"]
        flag_matches = sum(1 for fk, fv in row["flags"].items() if out["flags"][fk] is fv)
        flags_total += len(row["flags"])
        flags_passed += flag_matches
        if disp_ok and flag_matches == len(row["flags"]):
            rows_passed += 1
        row_results.append(
            {
                "id": row["id"],
                "expected": row["expect"],
                "actual": out["raw_ecosmo_v2_status"],
                "slot_status": out["status"],
                "flags_matched": flag_matches,
                "match": disp_ok and flag_matches == len(row["flags"]),
            }
        )

    # 4. Replay all 30/30 v2.8 box_fixtures
    box_passed = 0
    for fx in ecosmo_gate["box_fixtures"]:
        try:
            out = clf.evaluate_ecosmo_v2_point(
                fx["ordering"],
                _to_decimal_or_none(fx["sum_eV"]),
                cosmology=fx["cosmology"],
                lightest_eV=_to_decimal_or_none(fx["lightest_eV"]),
            )
            actual = out["raw_ecosmo_v2_status"]
        except ValueError:
            actual = "RAISE_ValueError"
        if actual == fx["expect"]:
            box_passed += 1

    # 5. Replay all 43/43 v2.8 interval_fixtures & verify 12/12 Rule B symbolic crossings across the 10 T24 intervals
    iv_passed = 0
    t24_ids = {"I05", "I11", "I12", "I14", "I19", "I21", "I24", "I27", "I30", "I43"}
    symbolic_crossings_total = 0
    for fx in ecosmo_gate["interval_fixtures"]:
        try:
            if fx["kind"] == "interval":
                l_d = _to_decimal_or_none(fx["lightest_eV"])
                out = clf.classify_neutrino_sum(
                    fx["ordering"],
                    _to_decimal_or_none(fx["sum_lo_eV"]),
                    _to_decimal_or_none(fx["sum_hi_eV"]),
                    cosmology=fx["cosmology"],
                    lightest_lo_eV=l_d,
                    lightest_hi_eV=l_d,
                )
            else:
                out = clf.classify_neutrino_sum(
                    fx["ordering"],
                    _to_decimal_or_none(fx["sum_lo_eV"]),
                    _to_decimal_or_none(fx["sum_hi_eV"]),
                    cosmology=fx["cosmology"],
                    lightest_lo_eV=_to_decimal_or_none(fx["lightest_lo_eV"]),
                    lightest_hi_eV=_to_decimal_or_none(fx["lightest_hi_eV"]),
                )
            actual = out["raw_ecosmo_v2_status"]
            if fx["id"] in t24_ids:
                symbolic_crossings_total += len(out["symbolic_boundary_crossings"])
        except ValueError:
            actual = "RAISE_ValueError"
        if actual == fx["expect"]:
            iv_passed += 1

    # 6. Replay all 14/14 v2.8 subregion_probes
    probe_passed = 0
    for pr in ecosmo_gate["subregion_probes"]:
        out = clf.evaluate_ecosmo_v2_point(
            pr["ordering"],
            _to_decimal_or_none(pr["sum_eV"]),
            cosmology=pr["cosmology"],
            lightest_eV=_to_decimal_or_none(pr["lightest_eV"]),
        )
        if out["raw_ecosmo_v2_status"] == pr["expect"]:
            probe_passed += 1

    # 7. Replay all v2.9 boundary_references (9 symbolic irrational edges & 41-place brackets, 3 T33).
    #    Invariant: keep zero bare Name uses of `ecosmo_gate` (direct Subscript accesses only).
    try:
        boundary_refs = ecosmo_gate["boundary_references"]
    except KeyError:
        boundary_refs = []
    try:
        t33_kills = ecosmo_gate["t33_edge_kills"]
    except KeyError:
        t33_kills = {}

    def _is_rational_square(q: Fraction) -> bool:
        return q >= 0 and math.isqrt(q.numerator) ** 2 == q.numerator and math.isqrt(q.denominator) ** 2 == q.denominator

    def _side_verdict_token(text: str) -> str:
        for tok in ("SURVIVES_OSC_LCDM", "UNRESOLVED_CONVENTION", "MARGINAL_OSC", "FAIL_OSC"):
            if tok in text:
                return tok
        raise ValueError(f"No recognized verdict token in boundary_reference text: {text!r}")

    ulp41 = decimal.Decimal("1e-41")
    t33_ids = {"S_min(IO, 0.0225)", "S_max(NO, 0.022)", "S_max(IO, 0.0225)"}
    brefs_results: list[dict[str, Any]] = []
    brefs_passed = 0
    t33_passed = 0
    t33_seen = 0
    for br in boundary_refs:
        bid = br["id"]
        ord_s = br["ordering"]
        corner = br["corner"]
        ml_str = br["lightest_eV"]
        ml_d = decimal.Decimal(ml_str)
        ml_f = Fraction(ml_str)
        d1_f, d2_f = clf.NUFIT6_IC24_SPLITTING_BOX_3SIGMA_FRAC[ord_s][corner]

        if "radicands_with_x2" in br:
            rads_f = [Fraction(r) for r in br["radicands_with_x2"]]
            offsets_match = sorted(r - ml_f * ml_f for r in rads_f) == sorted((d1_f, d2_f))
        else:
            rads_f = [Fraction(s) for s in br["splittings"]]
            offsets_match = ml_f == 0 and sorted(rads_f) == sorted((d1_f, d2_f))
        non_square = len(rads_f) == 2 and not any(_is_rational_square(r) for r in rads_f)

        with decimal.localcontext() as ctx:
            ctx.prec = 90
            d1_d = decimal.Decimal(d1_f.numerator) / decimal.Decimal(d1_f.denominator)
            d2_d = decimal.Decimal(d2_f.numerator) / decimal.Decimal(d2_f.denominator)
            edge_d = ml_d + (ml_d * ml_d + d1_d).sqrt() + (ml_d * ml_d + d2_d).sqrt()
            lo_41 = edge_d.quantize(ulp41, rounding=decimal.ROUND_FLOOR)
            hi_41 = lo_41 + ulp41

        lo_cmp = clf.compare_sum_vs_splitting_corner_exact(ord_s, corner, lo_41, ml_d)
        hi_cmp = clf.compare_sum_vs_splitting_corner_exact(ord_s, corner, hi_41, ml_d)
        lo_status = clf.evaluate_ecosmo_v2_point(ord_s, lo_41, cosmology="LCDM", lightest_eV=ml_d)["raw_ecosmo_v2_status"]
        hi_status = clf.evaluate_ecosmo_v2_point(ord_s, hi_41, cosmology="LCDM", lightest_eV=ml_d)["raw_ecosmo_v2_status"]
        outside_status, inside_status = (lo_status, hi_status) if corner in ("min", "best") else (hi_status, lo_status)
        if "outside_verdict" in br:
            expected_outside = br["outside_verdict"]
            expected_inside = br["edge_verdict"]
        else:
            expected_outside = _side_verdict_token(br["FAIL_side"])
            expected_inside = _side_verdict_token(br["in_box_side"])

        ok_br = (
            offsets_match
            and non_square
            and (hi_41 - lo_41 == ulp41)
            and lo_cmp == -1
            and hi_cmp == 1
            and outside_status == expected_outside
            and inside_status == expected_inside
        )
        if ok_br:
            brefs_passed += 1
        if bid in t33_ids:
            t33_seen += 1
            if ok_br and outside_status == "FAIL_OSC":
                t33_passed += 1
        brefs_results.append(
            {
                "id": bid,
                "ordering": ord_s,
                "corner": corner,
                "lightest_eV": ml_str,
                "lo_41_eV": str(lo_41),
                "hi_41_eV": str(hi_41),
                "lo_cmp": lo_cmp,
                "hi_cmp": hi_cmp,
                "lo_status": lo_status,
                "hi_status": hi_status,
                "outside_status": outside_status,
                "inside_status": inside_status,
                "expected_outside": expected_outside,
                "expected_inside": expected_inside,
                "non_square_radicands": non_square,
                "match": ok_br,
            }
        )

    all_fixtures_total = (
        len(ecosmo_gate["rows"])
        + len(ecosmo_gate["box_fixtures"])
        + len(ecosmo_gate["interval_fixtures"])
        + len(ecosmo_gate["subregion_probes"])
    )
    all_fixtures_passed = rows_passed + box_passed + iv_passed + probe_passed

    return {
        "gate_version": "v2.9" if t33_seen == 3 and len(boundary_refs) == 9 else "v2.8",
        "thresholds_exact_match": thr_match,
        "sum_only_floors_passed": sum_floors_passed,
        "sum_only_floors_total": 4,
        "box_roots_passed": box_roots_passed,
        "box_roots_total": 2,
        "values_decimal_total": len(expected_vals_dec),
        "values_decimal_passed": values_decimal_passed,
        "values_decimal_max_abs_err": values_decimal_max_abs_err,
        "rows_total": len(ecosmo_gate["rows"]),
        "rows_passed": rows_passed,
        "flags_total": flags_total,
        "flags_passed": flags_passed,
        "rows": row_results,
        "box_fixtures_total": len(ecosmo_gate["box_fixtures"]),
        "box_fixtures_passed": box_passed,
        "interval_fixtures_total": len(ecosmo_gate["interval_fixtures"]),
        "interval_fixtures_passed": iv_passed,
        "subregion_probes_total": len(ecosmo_gate["subregion_probes"]),
        "subregion_probes_passed": probe_passed,
        "all_v2_8_expectations_total": all_fixtures_total,
        "all_v2_8_expectations_passed": all_fixtures_passed,
        "boundary_references_total": len(boundary_refs),
        "boundary_references_passed": brefs_passed,
        "boundary_references_t33_total": t33_seen,
        "boundary_references_t33_passed": t33_passed,
        "t33_edge_kills_present": bool(t33_kills),
        "all_v2_9_expectations_total": all_fixtures_total + len(boundary_refs),
        "all_v2_9_expectations_passed": all_fixtures_passed + brefs_passed,
        "boundary_references": brefs_results,
        "t24_symbolic_crossings_total": symbolic_crossings_total,
    }


def _stress_benchmark_10k() -> dict[str, Any]:
    rng = random.Random(20261204)
    n_candidates = 10000
    counts = {st: 0 for st in clf.AGGREGATE_STATUSES}
    violations = 0

    for idx in range(n_candidates):
        e1a = clf.classify_proton_dim6(*sorted((rng.uniform(1e33, 8e34), rng.uniform(1e33, 8e34))))
        e1b = clf.classify_proton_dim5(*sorted((rng.uniform(1e32, 3e34), rng.uniform(1e32, 3e34))))
        cdi = clf.classify_tensor_and_axion_cdi(*sorted((rng.uniform(0.0, 0.06), rng.uniform(0.0, 0.06))), None)
        sv = rng.choice([True, True, False])
        bhsr = clf.classify_axiverse_bhsr(
            *sorted((10 ** rng.uniform(-14.0, -9.0), 10 ** rng.uniform(-14.0, -9.0))),
            *sorted((10 ** rng.uniform(14.5, 17.5), 10 ** rng.uniform(14.5, 17.5))),
            sv,
        )
        lo_t = rng.uniform(0.0, 0.30)
        hi_t = None if rng.random() < 0.2 else lo_t + rng.uniform(0.0, 0.20)
        thm = clf.classify_thermal_dneff(lo_t, hi_t)
        ord_choice = rng.choice(["NO", "IO"])
        cosmo_choice = rng.choice(["LCDM", "DE"])
        lo_nu, hi_nu = sorted((rng.uniform(0.03, 0.18), rng.uniform(0.03, 0.18)))
        nu = clf.classify_neutrino_sum(ord_choice, lo_nu, hi_nu, cosmology=cosmo_choice)
        nu_thr = clf.ECOSMO_V2_THRESHOLDS[ord_choice]
        if lo_nu >= nu_thr["floor_box3"] and hi_nu < nu_thr["floor_central"] and nu["status"] != "UNRESOLVED":
            violations += 1
        elif lo_nu >= nu_thr["floor_central"] and cosmo_choice == "DE" and nu["status"] != "UNRESOLVED":
            violations += 1
        elif lo_nu > nu_thr["survival_edge"] and hi_nu <= nu_thr["kill_sum"] and cosmo_choice == "LCDM" and nu["status"] in ("COMPATIBLE", "EXCLUDED"):
            violations += 1
        matched = rng.choice([True, False])
        if idx % 10 == 0:
            a_lo, a_hi = sorted((rng.uniform(-2.0, 2.0), rng.uniform(-2.0, 2.0)))
        else:
            a_lo, a_hi = sorted((rng.uniform(0.1, 10.0), rng.uniform(0.1, 10.0)))
        harmonics_ok = rng.choice([True, True, False])
        grav = clf.classify_short_range_gravity(
            a_lo,
            a_hi,
            *sorted((rng.uniform(15.0, 120.0), rng.uniform(15.0, 120.0))),
            matched,
            clf.LEE_CONSTRUCTION_ID,
            harmonics_ok,
        )
        slots = {
            "proton_dim6_p_epio": e1a,
            "proton_dim5_p_Knu": e1b,
            "primordial_r_and_axion_cdi": cdi,
            "axiverse_fa_and_superradiance": bhsr,
            "thermal_axiverse_and_modulus_dneff": thm,
            "cosmological_neutrino_mass_sum": nu,
            "short_range_gravity_2d_box": grav,
        }
        agg = clf.aggregate_candidate(slots)
        st_vals = [v["status"] for v in slots.values()]
        if "EXCLUDED" in st_vals and agg["aggregate_status"] != "EXCLUDED_DAY0":
            violations += 1
        elif ("EXCLUDED" not in st_vals) and all(s == "COMPATIBLE" for s in st_vals) and agg["aggregate_status"] != "SURVIVES_DAY0":
            violations += 1
        elif (not sv) and bhsr["status"] != "OPEN":
            violations += 1
        elif ((not matched) or (not harmonics_ok) or (a_lo <= 0.0)) and grav["status"] != "TEMPLATE_CHECK_REQUIRED":
            violations += 1
        elif grav["status"] in ("COMPATIBLE", "OPEN"):
            violations += 1
        elif agg["gate_5_open"] is not True:
            violations += 1
        counts[agg["aggregate_status"]] += 1

    if counts["SURVIVES_DAY0"] != 0:
        violations += 1

    return {
        "candidates": n_candidates,
        "slots_evaluated": n_candidates * len(clf.CORRIDOR_IDS),
        "violations": violations,
        "aggregate_counts": counts,
    }


def _replay_amd07_hardening(b1b_eval: dict[str, Any]) -> dict[str, Any]:
    """Verify AMD-07 ULA exact-Decimal (63), BHSR log/overflow (12), B2 mutations (7), & proton strict (4)."""
    # 1. 63/63 ULA checks (#1469/#1442)
    ula_passed = 0
    eps = decimal.Decimal("1e-18")
    for m_d, lim_d in zip(clf.AXIVERSE_7887DD4_ULA_MASSES_D, clf.AXIVERSE_7887DD4_ULA_LIMITS_D):
        for factor in (decimal.Decimal("1.00000000000000001"), decimal.Decimal("0.99999999999999999")):
            out = clf.classify_axiverse_ula(
                {"applicable": True, "scope_verified": True, "m_a_eV": m_d * factor, "omega_a_h2": lim_d * decimal.Decimal("2")},
                strict_decimal=True,
            )
            if out["raw_7887dd4_status"] == "OPEN":
                ula_passed += 1
        if clf.classify_axiverse_ula(
            {"applicable": True, "scope_verified": True, "m_a_eV": m_d, "omega_a_h2": lim_d - eps},
            strict_decimal=True,
        )["raw_7887dd4_status"] == "WITHIN_SCREEN":
            ula_passed += 1
        if clf.classify_axiverse_ula(
            {"applicable": True, "scope_verified": True, "m_a_eV": m_d, "omega_a_h2": lim_d},
            strict_decimal=True,
        )["raw_7887dd4_status"] == "OPEN":
            ula_passed += 1
        if clf.classify_axiverse_ula(
            {"applicable": True, "scope_verified": True, "m_a_eV": m_d, "omega_a_h2": lim_d + eps},
            strict_decimal=True,
        )["raw_7887dd4_status"] == "EXCLUDED_95":
            ula_passed += 1
        if clf.classify_axiverse_ula(
            {"applicable": True, "scope_verified": True, "m_a_eV": [m_d, m_d], "omega_a_h2": lim_d * decimal.Decimal("2")},
            strict_decimal=True,
        )["raw_7887dd4_status"] == "EXCLUDED_95":
            ula_passed += 1
        if clf.classify_axiverse_ula(
            {
                "applicable": True,
                "scope_verified": True,
                "m_a_eV": [m_d, m_d * decimal.Decimal("1.00000000000000001")],
                "omega_a_h2": lim_d * decimal.Decimal("2"),
            },
            strict_decimal=True,
        )["raw_7887dd4_status"] == "OPEN":
            ula_passed += 1

    # 2. 12/12 BHSR large-tau log-space & non-finite guards (#1500/#1457/#1513)
    bhsr_passed = 0
    for tau_val in (80, 85, 100, 103, 104, 105, 240, 1000):
        out = clf.classify_axiverse_bhsr(scope_verified=True, tau_a=decimal.Decimal(tau_val), instanton_prefactor_GeV=decimal.Decimal("1e4"))
        if out["raw_7887dd4_status"] == "WITHIN_SCREEN" and out.get("log_space_disjoint_certified") is True:
            bhsr_passed += 1
    if (
        clf.classify_axiverse_bhsr(
            scope_verified=True,
            tau_a=decimal.Decimal("15.6419065132694225143531"),
            instanton_prefactor_GeV=decimal.Decimal("1e4"),
        ).get("log_space_disjoint_certified")
        is not True
    ):
        bhsr_passed += 1
    if (
        clf.classify_axiverse_bhsr(
            scope_verified=True,
            tau_a=decimal.Decimal("15.6419065132694225143532"),
            instanton_prefactor_GeV=decimal.Decimal("1e4"),
        ).get("log_space_disjoint_certified")
        is True
    ):
        bhsr_passed += 1
    for t_iv, l_val in (([decimal.Decimal("1"), decimal.Decimal("240")], decimal.Decimal("1e4")), ([decimal.Decimal("20"), decimal.Decimal("105")], decimal.Decimal("1e16"))):
        if clf.classify_axiverse_bhsr(scope_verified=True, tau_a=t_iv, instanton_prefactor_GeV=l_val)["raw_7887dd4_status"] == "OPEN":
            bhsr_passed += 1

    # 3. 7/7 B2 O7/duplicate/witness mutations (#1468 + #1497)
    b2_caught = 0
    t_idx = next(i for i, r in enumerate(b1b_eval["results"]) if r.get("certified_pfv_count") == 3)
    m_o7_asym = copy.deepcopy(b1b_eval)
    m_o7_asym["results"][t_idx]["s_is_o7"] = True
    try:
        _reduce_b2_moritz_trilayer_rows(m_o7_asym)
    except ValueError:
        b2_caught += 1
    m_exact_dup = copy.deepcopy(b1b_eval)
    m_exact_dup["results"].append(copy.deepcopy(m_exact_dup["results"][t_idx]))
    dup_res = _reduce_b2_moritz_trilayer_rows(m_exact_dup)
    if dup_res["marks_evaluated"] == 10 and dup_res["trilayer_pfv_appearances_across_marks"] == 64:
        b2_caught += 1
    m_relab_dup = copy.deepcopy(b1b_eval)
    dup_row = copy.deepcopy(m_relab_dup["results"][t_idx])
    dup_row["s_is_o7"] = True
    if isinstance(dup_row.get("b1_mark_key"), dict) and "s_is_o7" in dup_row["b1_mark_key"]:
        dup_row["b1_mark_key"]["s_is_o7"] = True
    if isinstance(dup_row.get("b1_mark_provenance"), dict) and "s_is_o7" in dup_row["b1_mark_provenance"]:
        dup_row["b1_mark_provenance"]["s_is_o7"] = True
    m_relab_dup["results"].append(dup_row)
    try:
        _reduce_b2_moritz_trilayer_rows(m_relab_dup)
    except ValueError:
        b2_caught += 1

    def _mutate_w0(fn: Any) -> dict[str, Any]:
        c = copy.deepcopy(b1b_eval)
        fn(c["results"][t_idx]["all_certified_pfv_witnesses"][0])
        return c

    for mut_doc, exc_t in (
        (_mutate_w0(lambda w: w["M"].__setitem__(0, decimal.Decimal("4.9"))), TypeError),
        (_mutate_w0(lambda w: w["K_std"].__setitem__(0, "2")), TypeError),
        (_mutate_w0(lambda w: w["K_std"].__setitem__(0, True)), TypeError),
        (_mutate_w0(lambda w: w["M"].pop()), ValueError),
    ):
        try:
            _reduce_b2_moritz_trilayer_rows(mut_doc)
        except exc_t:
            b2_caught += 1

    # 4. 4/4 Proton dim-6 strict Decimal & HK10 separation checks (#1426/#1510)
    proton_passed = 0
    below_d = decimal.Decimal("2.4e34") - decimal.Decimal("1e18")
    if clf.classify_proton_dim6(below_d, below_d, strict_decimal=True)["status"] == "EXCLUDED":
        proton_passed += 1
    try:
        clf.classify_proton_dim6(float(below_d), float(below_d), strict_decimal=True)
    except TypeError:
        proton_passed += 1
    if (
        clf.classify_proton_dim6_json(
            '{"tau_p_epio_yr": [23999999999999999000000000000000000, 23999999999999999000000000000000000]}'
        )["status"]
        == "EXCLUDED"
    ):
        proton_passed += 1
    if clf.classify_proton_dim6(decimal.Decimal("7.8e34"), decimal.Decimal("7.8e34"), strict_decimal=True)["hk_10yr_7p8e34_within_reach"] is False:
        proton_passed += 1

    return {
        "ula_exact_decimal_passed": ula_passed,
        "ula_exact_decimal_total": 63,
        "bhsr_large_tau_passed": bhsr_passed,
        "bhsr_large_tau_total": 12,
        "b2_mutations_caught": b2_caught,
        "b2_mutations_total": 7,
        "proton_dim6_strict_passed": proton_passed,
        "proton_dim6_strict_total": 4,
    }


def _replay_amd08_hardening(b1b_eval: dict[str, Any], b1b_raw: dict[str, Any]) -> dict[str, Any]:
    """Verify AMD-08 BHSR 3-region hostile context (8), QCD DFSZ (3), R2b/R2c/R6/witness/pairs (21), and E1b JSON (3)."""
    from decimal import Context, Decimal, DivisionByZero, InvalidOperation, Overflow, localcontext

    bhsr_passed = 0
    hostile = Context(prec=16, Emax=1, Emin=-1, traps=[InvalidOperation, DivisionByZero, Overflow])
    with localcontext(hostile):
        bhsr_checks = [
            clf.classify_axiverse_bhsr(Decimal("1e-450"), Decimal("1e-400"), Decimal("1e16"), Decimal("1e16"), True)["raw_7887dd4_status"] == "WITHIN_SCREEN",
            clf.classify_axiverse_bhsr(Decimal("9.7e-17"), Decimal("9.9e-15"), Decimal("1e16"), Decimal("1e16"), True)["raw_7887dd4_status"] == "WITHIN_SCREEN",
            clf.classify_axiverse_bhsr(Decimal("2e-10"), Decimal("1e12"), Decimal("1e16"), Decimal("1e16"), True)["raw_7887dd4_status"] == "WITHIN_SCREEN",
            clf.classify_axiverse_bhsr(scope_verified=True, tau_a=Decimal("732935614.3"), instanton_prefactor_GeV=Decimal("1e500000000"))["raw_7887dd4_status"] == "WITHIN_SCREEN",
            clf.classify_axiverse_bhsr(scope_verified=True, tau_a=[Decimal("29.0"), Decimal("30.0")], instanton_prefactor_GeV=Decimal("1e16"))["raw_7887dd4_status"] == "WITHIN_SCREEN",
            clf.classify_axiverse_bhsr(scope_verified=True, tau_a=Decimal("28.48528426630784699557"), instanton_prefactor_GeV=Decimal("1e5000000000"))["raw_7887dd4_status"] == "WITHIN_SCREEN",
            clf.classify_axiverse_bhsr(scope_verified=True, tau_a=Decimal("1e1000000000"), instanton_prefactor_GeV=Decimal("1e4"))["raw_7887dd4_status"] == "OPEN",
            clf.classify_axiverse_bhsr(scope_verified=True, tau_a=clf.INV_PI_LO_64, instanton_prefactor_GeV=Decimal("1e4"))["raw_7887dd4_status"] == "OPEN",
        ]
        bhsr_passed = sum(1 for c in bhsr_checks if c)

    qcd_checks = [
        clf.classify_axiverse_qcd_axion({"applicable": True, "scope_verified": True, "model_class": "DFSZ", "f_a_GeV": Decimal("1.75e12"), "local_dm_fraction": Decimal("1.0000000000000001")})["raw_7887dd4_status"] == "OPEN",
        clf.classify_axiverse_qcd_axion({"applicable": True, "scope_verified": True, "model_class": "DFSZ", "f_a_GeV": Decimal("1.75e12"), "local_dm_fraction": Decimal("1")})["raw_7887dd4_status"] == "EXCLUDED_95",
        clf.classify_axiverse_ula({"applicable": True, "scope_verified": True, "m_a_eV": Decimal("1e-26"), "omega_a_h2": Decimal("0.005")}, strict_decimal=True).get("evaluation_method") == "exact_decimal_ula_table2_v1",
    ]
    qcd_ula_passed = sum(1 for c in qcd_checks if c)

    # Provenance & witness checks against KS_74_4_05 & raw B1b (row-reducer layer)
    prov_passed = 0
    row_b = copy.deepcopy(next(r for r in b1b_eval["results"] if r["polytope_id"] == "KS_74_4_05"))
    alias_b = copy.deepcopy(row_b)
    alias_b["source_record_ids"] = ["KS_74_3_99_ALIAS"]
    alias_b["source_provenance_paths"] = ["candidates[5]"]
    alias_b["b1_mark_provenance"]["source_record_ids"] = ["KS_74_3_99_ALIAS"]
    alias_b["b1_mark_provenance"]["source_provenance_paths"] = ["candidates[5]"]
    merged_pairs = _reduce_b2_moritz_trilayer_rows({"results": [copy.deepcopy(row_b), alias_b]})
    m0 = merged_pairs["marks"][0]
    if m0["source_provenance_pairs"] == [["KS_74_4_05", "candidates[0]"], ["KS_74_3_99_ALIAS", "candidates[5]"]]:
        prov_passed += 1

    widx = next(i for i, w in enumerate(row_b["all_certified_pfv_witnesses"]) if w.get("all_pass") is True)
    for wmut in ("K_pub", "p", "N_matrix", "Q_PFV", "all_pass_contradiction"):
        m_w = copy.deepcopy(row_b)
        w = m_w["all_certified_pfv_witnesses"][widx]
        if wmut == "K_pub":
            w["K_pub"][0] = int(w["K_pub"][0]) + 1
        elif wmut == "p":
            w["p"][0] = "1/3"
        elif wmut == "N_matrix":
            w["N_matrix"][0][0] = int(w["N_matrix"][0][0]) + 1
        elif wmut == "Q_PFV":
            w["Q_PFV"] = "8"
        else:
            w["checks"]["cone_interior"] = False
        try:
            _reduce_b2_moritz_trilayer_rows({"results": [copy.deepcopy(row_b), m_w]})
        except ValueError:
            prov_passed += 1

    # R2b + R2c + R6 mutations (15 checks)
    r_bad_gravity_2nd = copy.deepcopy(row_b)
    r_bad_gravity_2nd["short_range_gravity_intake"]["unsupported_field"] = 1
    r_valid_conflict = copy.deepcopy(row_b)
    r_valid_conflict["short_range_gravity_intake"] = {
        "model": "single_yukawa",
        "matched_single_yukawa": True,
        "construction": clf.LEE_CONSTRUCTION_ID,
        "harmonics_complete": True,
        "alpha": [1, 1],
        "range_um": [Decimal("50"), Decimal("50")],
    }
    b1b_cand = copy.deepcopy(next(c for c in b1b_raw["candidates"] if c["polytope_id"] == "KS_74_4_05"))
    r2_muts: list[tuple[str, dict[str, Any], tuple[type[Exception], ...]]] = [
        ("b2", {"results": [copy.deepcopy(row_b), r_bad_gravity_2nd]}, (ValueError,)),
        ("b2", {"results": [r_bad_gravity_2nd, copy.deepcopy(row_b)]}, (ValueError,)),
        ("b2", {"results": [copy.deepcopy(row_b), r_valid_conflict]}, (ValueError,)),
        ("b2", {"results": [r_valid_conflict, copy.deepcopy(row_b)]}, (ValueError,)),
        ("b2", {"results": [{**copy.deepcopy(row_b), "b1_mark_provenance": {**row_b["b1_mark_provenance"], "parity_t": [True, True, True, True]}}]}, (TypeError, ValueError)),
        ("b2", {"results": [{**copy.deepcopy(row_b), "b1_mark_key": {**row_b["b1_mark_key"], "S_type": "F0"}}]}, (ValueError,)),
        ("b2", {"results": [{**copy.deepcopy(row_b), "b1_mark_provenance": {**row_b["b1_mark_provenance"], "primal_fan_sha256": "bad"}}]}, (ValueError,)),
        ("b2", {"results": [{**copy.deepcopy(row_b), "b1_mark_provenance": {**row_b["b1_mark_provenance"], "target_ray": 1.5}}]}, (TypeError, ValueError)),
        ("b2", {"results": [{**copy.deepcopy(row_b), "mirror_lattice_index": True}]}, (TypeError, ValueError)),
        ("b2", {"results": [{**copy.deepcopy(row_b), "mirror_torsion_free": "false"}]}, (TypeError, ValueError)),
        ("b2", {"results": [{**copy.deepcopy(row_b), "mirror_lattice_index": 2}]}, (ValueError,)),
        ("b1b", {"candidates": [{**copy.deepcopy(b1b_cand), "o7_hits_S": "true"}]}, (TypeError,)),
        ("b1b", {"candidates": [{**copy.deepcopy(b1b_cand), "o_plane_disjoint_S": 0}]}, (TypeError,)),
        ("b1b", {"candidates": [{**copy.deepcopy(b1b_cand), "mirror_torsion_free": False}]}, (ValueError,)),
        ("b1b", {"candidates": [{**copy.deepcopy(b1b_cand), "parity_t": [1, 0, 1]}]}, (ValueError,)),
    ]
    for kind, pl, exc_types in r2_muts:
        try:
            if kind == "b2":
                _reduce_b2_moritz_trilayer_rows(pl)
            else:
                _evaluate_b1b_torsion_free_handoff(pl)
        except exc_types:
            prov_passed += 1

    e1b_checks = [
        clf.classify_proton_dim5_json('{"tau_p_Knu_yr": 5.9e33}')["status"] == "UNRESOLVED",
        clf.classify_proton_dim5_json('{"tau_p_Knu_yr": [6.0e33, 2.0e34]}')["status"] == "COMPATIBLE",
        clf.loads_strict_json_decimal(clf.dumps_strict_json_decimal({"x": Decimal("0.999999999999999999999")})) == {"x": Decimal("0.999999999999999999999")},
    ]

    return {
        "bhsr_3region_hostile_passed": bhsr_passed,
        "bhsr_3region_hostile_total": len(bhsr_checks),
        "qcd_ula_exact_passed": qcd_ula_passed,
        "qcd_ula_exact_total": len(qcd_checks),
        "b2_b1b_provenance_passed": prov_passed,
        "b2_b1b_provenance_total": 1 + 5 + len(r2_muts),
        "e1b_json_decimal_passed": sum(1 for c in e1b_checks if c),
        "e1b_json_decimal_total": len(e1b_checks),
    }


def _load_amd09_upstream_pins(gate_doc: dict[str, Any] | None) -> dict[str, Any]:
    if gate_doc is None:
        gate_doc = clf.load_strict_json_decimal(str(TRACK_DIR / "design_gate.json"))
    return gate_doc["amendment_history"]["AMD-09"]["upstream_pins"]


def _load_amd10_upstream_pins(gate_doc: dict[str, Any] | None) -> dict[str, Any]:
    if gate_doc is None:
        gate_doc = clf.load_strict_json_decimal(str(TRACK_DIR / "design_gate.json"))
    return gate_doc["amendment_history"]["AMD-10"]["upstream_pins"]


def _verify_e_schema_4986069a_pins(
    ingested: dict[str, Any],
    gate_doc: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Verify E-Schema v3.3.18 (4986069a) schema, axiverse_reference, validate.py, test_schema.py, verdict.py, and 7887dd4/036e2c03 pins."""
    pins = _load_amd09_upstream_pins(gate_doc)
    es_pin = pins["e_schema_v3318"]
    ax_pin = pins["e_axiverse_fa"]

    expected_schema_sha = es_pin["schema_json_sha256"]
    expected_axref_sha = "ae9403248172efff46eda9e6544c62a82a4c13b1fd60957b5ca6e531070bab9d"
    expected_val_sha = es_pin["validate_py_sha256"]
    expected_test_schema_sha = es_pin["test_schema_py_sha256"]
    expected_ax_verdict_sha = ax_pin["verdict_py_sha256"]

    schema_item = ingested["E_schema_v3_3_18_schema"]
    axref_item = ingested["E_schema_v3_3_18_axiverse_ref"]
    if schema_item["sha256"] != expected_schema_sha:
        raise ValueError(f"E-Schema schema.json SHA mismatch: {schema_item['sha256']} != {expected_schema_sha}")
    if axref_item["sha256"] != expected_axref_sha:
        raise ValueError(f"E-Schema axiverse_reference.json SHA mismatch: {axref_item['sha256']} != {expected_axref_sha}")

    val_sha = hashlib.sha256((SCRATCH_ROOT / "wave25_E_survival_schema" / "source" / "validate.py").read_bytes()).hexdigest()
    if val_sha != expected_val_sha:
        raise ValueError(f"E-Schema validate.py SHA mismatch: {val_sha} != {expected_val_sha}")
    test_schema_sha = hashlib.sha256((SCRATCH_ROOT / "wave25_E_survival_schema" / "test_schema.py").read_bytes()).hexdigest()
    if test_schema_sha != expected_test_schema_sha:
        raise ValueError(f"E-Schema test_schema.py SHA mismatch: {test_schema_sha} != {expected_test_schema_sha}")
    ax_verdict_sha = hashlib.sha256(
        (SCRATCH_ROOT / "wave25_E_survival_schema" / "source" / "source" / "axiverse_owner" / "verdict.py").read_bytes()
    ).hexdigest()
    if ax_verdict_sha != expected_ax_verdict_sha:
        raise ValueError(f"E-Axiverse verdict.py SHA mismatch: {ax_verdict_sha} != {expected_ax_verdict_sha}")

    axref = axref_item["data"]
    if axref.get("owner_commit") != "7887dd4":
        raise ValueError(f"Expected literal validate.py owner_commit='7887dd4', got {axref.get('owner_commit')!r}")
    if axref.get("reference_id") != "e_axiverse_fa_7887dd4":
        raise ValueError(f"Expected reference_id='e_axiverse_fa_7887dd4', got {axref.get('reference_id')!r}")
    if axref.get("handoff_sha256") != ingested["E_axiverse_fa_handoff"]["sha256"]:
        raise ValueError("axiverse_reference handoff_sha256 disagrees with ingested E_axiverse_fa_handoff")
    if axref.get("design_gate_sha256") != ingested["E_axiverse_fa_design_gate"]["sha256"]:
        raise ValueError("axiverse_reference design_gate_sha256 disagrees with ingested E_axiverse_fa_design_gate")
    if axref.get("verdict_py_sha256") != ax_verdict_sha:
        raise ValueError("axiverse_reference verdict_py_sha256 disagrees with vendored verdict.py")
    tau_min = axref["subcorridors"]["bhsr"]["tau_a_min_for_bhsr"]
    if tau_min != "0.31830988618379067153776752674502872406891929148092":
        raise ValueError(f"Unexpected tau_a_min_for_bhsr: {tau_min!r}")

    return {
        "target_commit": es_pin["commit"],
        "schema_version": "v3.3.18",
        "schema_json_sha256": schema_item["sha256"],
        "axiverse_reference_json_sha256": axref_item["sha256"],
        "validate_py_sha256": val_sha,
        "test_schema_py_sha256": test_schema_sha,
        "axiverse_verdict_py_sha256": ax_verdict_sha,
        "literal_owner_commit": axref["owner_commit"],
        "literal_reference_id": axref["reference_id"],
        "signoff_commit": "036e2c03",
        "signoff_owner": "@swift-krypton",
        "verified": True,
    }


def _validate_physical_b8b_handoff(
    b8b_doc: dict[str, Any],
    label: str,
    *,
    reject_synthetic_word: bool,
) -> None:
    if (
        b8b_doc["verdict"] != "OBSTRUCTED_NEUTRAL_RANK_OR_ALIGNMENT"
        or b8b_doc["gate_5_credit"] != "OPEN"
        or b8b_doc["link3_full_pass_claimed"] is not False
        or b8b_doc["link4_day0_pass_claimed"] is not False
        or b8b_doc["key_verified_metrics"]["h4_fabricated_proxy_spectrum_used"] is not False
        or b8b_doc["physics_gates"]["hessian_146x146_fd_verified_pos_def"] is not False
        or b8b_doc["physics_gates"]["link4_all_73_modes_and_corridors_survives_day0"] is not False
    ):
        raise ValueError(f"Unexpected {label} physical-only state: {b8b_doc.get('verdict')!r}")
    serialized = clf.dumps_strict_json_decimal(b8b_doc)
    if "FULL_C1_C2_LINK4_SURVIVES" in serialized:
        raise ValueError(f"Forbidden FULL_C1_C2_LINK4_SURVIVES marker found in {label}")
    if reject_synthetic_word and "synthetic" in serialized.lower():
        raise ValueError(f"Forbidden synthetic marker found in {label}")


def _evaluate_link3_wave25_registry(
    ingested: dict[str, Any],
    gate_doc: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Fail-closed physical-only registry across Wave 25 Link 3 & co-lane sealed pins bound to design_gate.json (AMD-10)."""
    pins09 = _load_amd09_upstream_pins(gate_doc)
    pins10 = _load_amd10_upstream_pins(gate_doc)
    pin_checks = [
        ("B8a_d05_handoff", pins09["b8a_d05"]["wave25_handoff_sha256"]),
        ("B8b_d12_handoff", pins09["b8b_d12_physical_only"]["wave25_handoff_sha256"]),
        ("B8b_d17_handoff", pins10["b8b_d17_physical_only"]["wave25_handoff_sha256"]),
        ("B8c_d09_handoff", pins09["b8c_d09"]["wave25_b8c_handoff_sha256"]),
        ("B8d_d03_handoff", pins10["b8d_d03_sealed"]["wave25_handoff_sha256"]),
        ("B8e_d08_handoff", pins10["b8e_d08_sealed"]["wave25_handoff_sha256"]),
        ("B9_d05_handoff", pins10["b9_d05_sealed"]["wave25_handoff_sha256"]),
        ("B10_d05_handoff", pins10["b10_d05_sealed"]["wave25_handoff_sha256"]),
        ("B1c_handoff", pins09["b1c_high_l"]["wave25_b1c_handoff_sha256"]),
        ("B1c_results", pins09["b1c_high_l"]["b1c_results_sha256"]),
        ("B6b_results", pins09["b6b"]["b6b_results_sha256"]),
        ("B6b_amd01_handoff", pins10["b6b_amd01"]["wave25_b6b_handoff_sha256"]),
        ("XB6b_audit_results", pins09["xb6b"]["audit_results_sha256"]),
        ("A1c_d10_handoff", pins10["a1c_d10_sealed"]["wave25_handoff_sha256"]),
        ("A5_final_handoff", pins10["a5_final_sealed"]["wave25_handoff_sha256"]),
        ("B2_b1_to_b2_handoff", pins09["b2_raw_upstream_handoffs"]["b1_to_b2_handoff_sha256"]),
        ("B1b_to_B2_handoff", pins09["b2_raw_upstream_handoffs"]["b1b_to_b2_handoff_sha256"]),
        ("B1b_sl4z_bridge", pins09["b2_raw_upstream_handoffs"]["sl4z_bridge_ks74_4_04_sha256"]),
        ("E_cosmo_v2_9_design_gate", pins10["e_cosmo_v29_slice1_complete"]["design_gate_v2_9_sha256"]),
        ("E_cosmo_d124_slice1", pins10["e_cosmo_v29_slice1_complete"]["reproduce_v2_slice1_sha256"]),
        ("E_bao_design_gate", pins10["e_bao_cpl_8f66a65b"]["design_gate_sha256"]),
        ("E_bao_upper_left_rays", pins10["e_bao_cpl_8f66a65b"]["upper_left_rays_status_sha256"]),
        ("E_axiverse_fa_design_gate", pins10["e_axiverse_fa"]["design_gate_sha256"]),
    ]
    for ing_key, pinned_sha in pin_checks:
        actual_sha = ingested[ing_key]["sha256"]
        if actual_sha != pinned_sha:
            raise ValueError(f"Upstream pin mismatch for {ing_key}: {actual_sha} != {pinned_sha}")

    vendored_gate_path = TRACK_DIR / pins10["e_axiverse_fa"]["e_axiverse_fa_vendored_gate_path"]
    vendored_gate_sha = hashlib.sha256(vendored_gate_path.read_bytes()).hexdigest()
    if vendored_gate_sha != pins10["e_axiverse_fa"]["design_gate_sha256"]:
        raise ValueError(
            f"Vendored 036e2c03 owner gate SHA mismatch: {vendored_gate_sha} != {pins10['e_axiverse_fa']['design_gate_sha256']}"
        )

    if (
        pins09["b8b_d12_physical_only"].get("synthetic_h4_excluded") is not True
        or pins10["b8b_d17_physical_only"].get("synthetic_h4_excluded") is not True
    ):
        raise ValueError("design_gate.json b8b physical-only pins must keep synthetic_h4_excluded=True")

    b8a = ingested["B8a_d05_handoff"]["data"]
    if (
        b8a["verdict"] != "OBSTRUCTED_SCOPED_KAHLER_ALIGNMENT"
        or b8a["link3_full_pass_claimed"] is not False
        or b8a["link4_gate5_claimed"] is not False
    ):
        raise ValueError(f"Unexpected B8a D05 state: {b8a.get('verdict')!r}")

    b8b_d12 = ingested["B8b_d12_handoff"]["data"]
    _validate_physical_b8b_handoff(b8b_d12, "B8b D12", reject_synthetic_word=True)

    b8b = ingested["B8b_d17_handoff"]["data"]
    _validate_physical_b8b_handoff(b8b, "B8b D17", reject_synthetic_word=False)
    if b8b["co_lane_final_pins"]["XB6b_audit_results"]["sha256"] != ingested["XB6b_audit_results"]["sha256"]:
        raise ValueError("B8b co_lane_final_pins XB6b SHA mismatch against ingested XB6b audit")

    b8c = ingested["B8c_d09_handoff"]["data"]
    if (
        b8c["alpha_prime_gv_control_certified"] is not False
        or b8c["link3_full_pass_claimed"] is not False
        or b8c["link4_day0_pass_claimed"] is not False
        or b8c["verdict_ks74_04"]["verdict"] != "FLUX_BOUND_AND_ALPHA_PRIME_OBSTRUCTED"
        or b8c["verdict_ks106_4_17_conditional"]["verdict"] != "FLUX_BOUND_AND_CONTROLS_CONDITIONAL"
    ):
        raise ValueError("Unexpected B8c D09 state")

    b8d = ingested["B8d_d03_handoff"]["data"]
    if (
        b8d["verdict"] != "OBSTRUCTED_SCOPED_EQUAL_PFAFFIAN_ALIGNMENT"
        or b8d["link3_full_pass_claimed"] is not False
        or b8d["link4_gate5_claimed"] is not False
    ):
        raise ValueError(f"Unexpected B8d D03 state: {b8d.get('verdict')!r}")

    b8e = ingested["B8e_d08_handoff"]["data"]
    if b8e["physical_verdict"] != "OBSTRUCTED_WORLDSHEET_OR_PFAFFIAN_CONTROL" or b8e["gate_5_credit"] != "OPEN":
        raise ValueError(f"Unexpected B8e D08 state: {b8e.get('physical_verdict')!r}")

    b9 = ingested["B9_d05_handoff"]["data"]
    if (
        b9.get("amendment_id") != "AMEND01"
        or b9["verdict_evaluation"]["verdict"] != "WHITNEY_FORCED_FACTORIZED_NONAMBIENT_ONLY_CONDITIONAL"
        or b9["verdict_evaluation"]["link3_full_pass_claimed"] is not False
    ):
        raise ValueError("Unexpected B9 D05 state")

    b10 = ingested["B10_d05_handoff"]["data"]
    if (
        b10.get("decision_id") != "D05"
        or b10["verdict"] != "B10-ALL-EVEN-WEAK-PFV-FOUND-KAHLER-PFAFFIAN-WALL"
        or b10["fabricated_proxy_spectrum_used"] is not False
        or b10["link3_full_pass_claimed"] is not False
        or b10["link4_day0_pass_claimed"] is not False
    ):
        raise ValueError(f"Unexpected B10 D05 state: {b10.get('verdict')!r}")

    b1c = ingested["B1c_handoff"]["data"]
    b1c_res = ingested["B1c_results"]["data"]
    if (
        b1c["verdict"] != "B1C-HIGH-L-CASE1-ALL-EVEN-HKTY-PASS"
        or b1c["link3_full_pass_claimed"] is not False
        or b1c["link4_gate5_claimed"] is not False
        or b1c["summary_metrics"]["link4_all_5_slots_open"] is not True
    ):
        raise ValueError(f"Unexpected B1c state: {b1c.get('verdict')!r}")
    all_even = b1c_res["P3_ks106_4_17_exact_hkty_gv"]["all_even_finalists"]
    if len(all_even) != 2:
        raise ValueError(f"Expected 2 B1c all_even_finalists, got {len(all_even)}")

    b6b = ingested["B6b_results"]["data"]
    b6b_amd01 = ingested["B6b_amd01_handoff"]["data"]
    xb6b = ingested["XB6b_audit_results"]["data"]
    if (
        b6b["overall_verdict"] != "B6B-EXACT-HKTY-RACETRACK-CANDIDATE"
        or b6b["summary_counts"]["bad_integrability_count"] != 0
        or b6b["summary_counts"]["non_integer_gv_count"] != 0
    ):
        raise ValueError(f"Unexpected B6b state: {b6b.get('overall_verdict')!r}")
    if b6b_amd01.get("amendment_id") != "B6b-AMD-01" or b6b_amd01.get("overall_verdict") != "B6B-EXACT-HKTY-RACETRACK-CANDIDATE":
        raise ValueError("Unexpected B6b-AMD-01 state")
    if xb6b["verdict_summary"]["verdict"] != "AUDIT_AMENDED_MAJOR":
        raise ValueError(f"Unexpected X-B6b verdict: {xb6b['verdict_summary']!r}")

    a1c = ingested["A1c_d10_handoff"]["data"]
    if a1c["track_verdict"] != "A1C_UNCONDITIONAL_WGC_MATRIX_CERTIFIED" or a1c["link1_full_pass_granted"] is not False:
        raise ValueError("Unexpected A1c D10 state")
    a5 = ingested["A5_final_handoff"]["data"]
    if a5["a5_verdict"] != "A5-CERTIFIED-COMMON-SLICE" or a5["link1_full_pass_granted"] is not False:
        raise ValueError("Unexpected A5 state")

    ecosmo_slice1 = ingested["E_cosmo_d124_slice1"]["data"]
    if (
        ecosmo_slice1.get("decision") != "D124"
        or ecosmo_slice1.get("open_in_slice_1") != []
        or len(ecosmo_slice1.get("mutants", {})) != 48
        or not all(v.get("as_expected") is True for v in ecosmo_slice1["mutants"].values())
    ):
        raise ValueError("Unexpected E-cosmo D124 Slice 1 state")

    ebao_rays = ingested["E_bao_upper_left_rays"]["data"]
    if ebao_rays.get("grid_run") is not True or ebao_rays.get("settings", {}).get("n_rays") != 1440:
        raise ValueError("Unexpected E-BAO 8f66a65b upper_left_rays state")

    for git_pin_name in ("c1b_d09_sealed", "c2c_d04_sealed"):
        pin_obj = pins10[git_pin_name]
        if not _FAN_SHA256_RE.match(pin_obj["wave25_handoff_sha256"]) or len(pin_obj["commit"]) != 40:
            raise ValueError(f"Invalid git-pinned SHA format for {git_pin_name}")

    return {
        "lanes_verified": 11,
        "physical_only": True,
        "synthetic_h4_excluded": True,
        "all_link3_full_pass_claimed_false": True,
        "all_gate_5_open": True,
        "all_design_gate_upstream_pins_verified": True,
        "upstream_pin_checks_verified": len(pin_checks) + 1,
        "lanes": {
            "B8a_D05": {
                "commit": "d167930e",
                "sha256": ingested["B8a_d05_handoff"]["sha256"],
                "verdict": b8a["verdict"],
                "link3_full_pass_claimed": False,
                "link4_gate5_claimed": False,
            },
            "B8b_D12_D17": {
                "commit1_d12_commit": "8b4b9b02",
                "commit1_d12_sha256": ingested["B8b_d12_handoff"]["sha256"],
                "commit1_d12_bytes_verified": True,
                "sealed_d17_commit": "1185cf75",
                "sealed_d17_sha256": ingested["B8b_d17_handoff"]["sha256"],
                "verdict": b8b["verdict"],
                "gate_5_credit": b8b["gate_5_credit"],
                "h4_fabricated_proxy_spectrum_used": False,
                "synthetic_h4_excluded": True,
                "link3_full_pass_claimed": False,
                "link4_day0_pass_claimed": False,
            },
            "B8c_D09": {
                "commit": "891bc31c",
                "sha256": ingested["B8c_d09_handoff"]["sha256"],
                "verdict_ks74_04": b8c["verdict_ks74_04"]["verdict"],
                "verdict_ks106_4_17_conditional": b8c["verdict_ks106_4_17_conditional"]["verdict"],
                "alpha_prime_gv_control_certified": False,
                "link3_full_pass_claimed": False,
                "link4_day0_pass_claimed": False,
            },
            "B8d_D03": {
                "commit": "e38d0071",
                "sha256": ingested["B8d_d03_handoff"]["sha256"],
                "verdict": b8d["verdict"],
                "link3_full_pass_claimed": False,
                "link4_gate5_claimed": False,
            },
            "B8e_D08": {
                "commit": "2eb32c42",
                "sha256": ingested["B8e_d08_handoff"]["sha256"],
                "verdict": b8e["physical_verdict"],
                "gate_5_credit": b8e["gate_5_credit"],
                "link3_full_pass_claimed": False,
                "link4_gate5_claimed": False,
            },
            "B9_D05": {
                "commit": "78c17684",
                "sha256": ingested["B9_d05_handoff"]["sha256"],
                "verdict": b9["verdict_evaluation"]["verdict"],
                "amendment_id": b9["amendment_id"],
                "link3_full_pass_claimed": False,
                "link4_gate5_claimed": False,
            },
            "B10_D05": {
                "commit": "82501cf1",
                "sha256": ingested["B10_d05_handoff"]["sha256"],
                "verdict": b10["verdict"],
                "fabricated_proxy_spectrum_used": False,
                "link3_full_pass_claimed": False,
                "link4_day0_pass_claimed": False,
            },
            "B1c": {
                "commit": "8509785a",
                "handoff_sha256": ingested["B1c_handoff"]["sha256"],
                "results_sha256": ingested["B1c_results"]["sha256"],
                "verdict": b1c["verdict"],
                "all_even_finalists_count": len(all_even),
                "w72_w73_multi_shell_w0_dkm": [float(f["multi_shell_li2"]["w0_dkm"]) for f in all_even],
                "rank_caveat": "P2/dP0 105/105 full-rank vs dP1/F0 104/105 (#9137)",
                "link3_full_pass_claimed": False,
                "link4_gate5_claimed": False,
            },
            "B6b_XB6b_AMD01": {
                "b6b_commit": "fcc57db5",
                "b6b_results_sha256": ingested["B6b_results"]["sha256"],
                "b6b_verdict": b6b["overall_verdict"],
                "exact_hkty_weak_gs_small_w0_count": int(b6b["summary_counts"]["exact_hkty_weak_gs_small_w0_count"]),
                "xb6b_commit": "fbd264ed",
                "xb6b_audit_sha256": ingested["XB6b_audit_results"]["sha256"],
                "xb6b_verdict": xb6b["verdict_summary"]["verdict"],
                "xb6b_counts": xb6b["verdict_summary"]["counts"],
                "b6b_amd01_commit": "6a06cac9",
                "b6b_amd01_sha256": ingested["B6b_amd01_handoff"]["sha256"],
                "b6b_amd01_status": "B6b-AMD-01_sealed",
            },
            "C1b_D09_git": {
                "mode": "git_commit_pinned",
                "commit": pins10["c1b_d09_sealed"]["commit"],
                "wave25_handoff_sha256": pins10["c1b_d09_sealed"]["wave25_handoff_sha256"],
                "link3_full_pass_claimed": False,
            },
            "C2c_D04_git": {
                "mode": "git_commit_pinned",
                "commit": pins10["c2c_d04_sealed"]["commit"],
                "wave25_handoff_sha256": pins10["c2c_d04_sealed"]["wave25_handoff_sha256"],
                "link3_full_pass_claimed": False,
            },
        },
        "co_lane_sealed_pins": {
            "A1c_D10": {"commit": "7e8661d1", "sha256": ingested["A1c_d10_handoff"]["sha256"], "verdict": a1c["track_verdict"]},
            "A5_final": {"commit": "79ef657a", "sha256": ingested["A5_final_handoff"]["sha256"], "verdict": a5["a5_verdict"]},
            "E_cosmo_D124": {"commit": "f1fa58d0", "sha256": ingested["E_cosmo_d124_slice1"]["sha256"], "mutants_as_expected": 48, "open_in_slice_1_empty": True},
            "E_BAO_8f66a65b": {"commit": "8f66a65b", "design_gate_sha256": ingested["E_bao_design_gate"]["sha256"], "upper_left_rays_sha256": ingested["E_bao_upper_left_rays"]["sha256"], "n_rays": ebao_rays["settings"]["n_rays"]},
        },
    }


def _replay_amd09_hardening(
    b1_eval: dict[str, Any],
    b1b_eval: dict[str, Any],
    case1_eval: dict[str, Any],
    ecosmo_v2_parity: dict[str, Any],
    ingested: dict[str, Any],
) -> dict[str, Any]:
    """Replay AMD-09 exact-Fraction BHSR, lossless E-cosmo echo, tagged-null gravity, and B2 Layer 1+2 binding."""
    from decimal import Decimal

    bhsr_passed = 0
    bhsr_total = 0

    # 1. Binary64 1e14 GeV window, 6.5e-13 Cyg quench/exclusion, SMBH [1e15 - 1/16, 1e15) tie-window, and 19 #3248 points.
    bhsr_cases = [
        (Decimal("5e-12"), Decimal("5e-12"), Decimal("99999999999999.99999999999999999999"), Decimal("99999999999999.99999999999999999999"), "OPEN", []),
        (Decimal("5e-12"), Decimal("5e-12"), Decimal("99999999999999.9922"), Decimal("99999999999999.9922"), "OPEN", []),
        (Decimal("5e-12"), Decimal("5e-12"), Decimal("100000000000000"), Decimal("100000000000000"), "FLAGGED_SENSITIVITY", []),
        (Decimal("6.5e-13"), Decimal("6.5e-13"), Decimal("451886461784.481345479206084931754635811727"), Decimal("451886461784.481345479206084931754635811727"), "WITHIN_SCREEN", []),
        (Decimal("6.5e-13"), Decimal("6.5e-13"), Decimal("451886461784.481345479206084931764635811727"), Decimal("451886461784.481345479206084931764635811727"), "WITHIN_SCREEN", []),
        (Decimal("6.5e-13"), Decimal("6.5e-13"), Decimal("451886461784.481345479206084931774635811727"), Decimal("451886461784.481345479206084931774635811727"), "OPEN", []),
        (Decimal("6.5e-13"), Decimal("6.5e-13"), Decimal("43183203011870.9882660889040716324122002739"), Decimal("43183203011870.9882660889040716324122002739"), "OPEN", []),
        (Decimal("6.5e-13"), Decimal("6.5e-13"), Decimal("43183203011870.9882660889040716324322002739"), Decimal("43183203011870.9882660889040716324322002739"), "EXCLUDED_95", ["Cyg_X1_Cnsrv"]),
    ]
    pts_3248 = [
        ("5e-13", "94873497017080.5612205973222453764315082", "OPEN", []),
        ("5e-13", "94873497017080.5612205973222453764316024", "EXCLUDED_95", ["Cyg_X1_Cnsrv"]),
        ("8e-13", "23162474857685.6838917473931263126052867", "OPEN", []),
        ("8e-13", "23162474857685.6838917473931263126053808", "EXCLUDED_95", ["Cyg_X1_Cnsrv"]),
        ("1e-12", "12777993063684.3060296440808835464952432", "OPEN", []),
        ("1e-12", "12777993063684.3060296440808835464953374", "EXCLUDED_95", ["GRS_1915_105"]),
        ("1e-12", "42214737069395.5922027158906130641849721", "EXCLUDED_95", ["GRS_1915_105"]),
        ("1e-12", "42214737069395.5922027158906130641850662", "EXCLUDED_95", ["GRS_1915_105", "M33_X7"]),
        ("1.2e-12", "7394671911854.3437671551394002005180641", "OPEN", []),
        ("1.2e-12", "7394671911854.3437671551394002005181582", "EXCLUDED_95", ["GRS_1915_105"]),
        ("1.2e-12", "66830210687399.3319031072496524562907441", "EXCLUDED_95", ["GRS_1915_105", "LMC_X1"]),
        ("1.2e-12", "66830210687399.3319031072496524562908382", "EXCLUDED_95", ["GRO_J1655_40", "GRS_1915_105", "LMC_X1"]),
        ("1.5e-12", "21552114008832.1920492258657505241387540", "OPEN", []),
        ("1.5e-12", "21552114008832.1920492258657505241388481", "EXCLUDED_95", ["LMC_X1"]),
        ("2e-12", "14435325508478.2556910711659249305587103", "OPEN", []),
        ("2e-12", "14435325508478.2556910711659249305588044", "EXCLUDED_95", ["GRO_J1655_40"]),
        ("1e-12", "124099319567.5631895022269710743857900", "WITHIN_SCREEN", []),
        ("1e-12", "124099319567.5631895022269710743858842", "OPEN", []),
        ("1e-12", "16286381644.1826667771962441190905455658", "WITHIN_SCREEN", []),
    ]
    for m_s, f_s, exp_raw, exp_bhs in pts_3248:
        bhsr_cases.append((Decimal(m_s), Decimal(m_s), Decimal(f_s), Decimal(f_s), exp_raw, exp_bhs))

    for m_lo, m_hi, f_lo, f_hi, exp_raw, exp_bhs in bhsr_cases:
        bhsr_total += 1
        res = clf.classify_axiverse_bhsr(m_lo, m_hi, f_lo, f_hi, True, strict_decimal=True)
        if (
            res["raw_7887dd4_status"] == exp_raw
            and sorted(res.get("excluding_bhs") or []) == sorted(exp_bhs)
            and res["evaluation_method"] == "exact_rational_direct_bhsr_v1"
        ):
            bhsr_passed += 1

    smbh_below = Decimal("999999999999999.99999999999999999999")
    tie_below = Decimal("999999999999999.93749999999999999999")
    tie_half = Decimal("999999999999999.9375")
    tie_mid = Decimal("999999999999999.96875")
    tie_above = Decimal("999999999999999.93750000000000000001")
    for m_s in (Decimal("2.6e-21"), Decimal("1e-18"), Decimal("9.6e-17")):
        for f_ok in (smbh_below, tie_below, tie_half, tie_mid, tie_above):
            bhsr_total += 1
            r = clf.classify_axiverse_bhsr(m_s, m_s, f_ok, f_ok, True, strict_decimal=True)
            if r["raw_7887dd4_status"] == "WITHIN_SCREEN" and r["evaluation_method"] == "exact_rational_direct_bhsr_v1":
                bhsr_passed += 1
        bhsr_total += 1
        if clf.classify_axiverse_bhsr(m_s, m_s, tie_half, Decimal("1e15"), True, strict_decimal=True)["raw_7887dd4_status"] == "OPEN":
            bhsr_passed += 1

    # 2. Lossless E-cosmo decimal echo + binary64 underflow/overflow guard (5 checks)
    ecosmo_echo_passed = 0
    near = Decimal("1e-24")
    e_lo = clf.evaluate_ecosmo_v2_point("NO", Decimal("0.101") - near)
    e_hi = clf.evaluate_ecosmo_v2_point("NO", Decimal("0.101") + near)
    zero_pt = clf.evaluate_ecosmo_v2_point("NO", Decimal("0"))
    tiny_pt = clf.evaluate_ecosmo_v2_point("NO", Decimal("1e-400"), lightest_eV=Decimal("1e-401"))
    huge_pt = clf.evaluate_ecosmo_v2_point("NO", Decimal("1e401"), lightest_eV=Decimal("1e400"))
    if e_lo["raw_ecosmo_v2_status"] == "SURVIVES_OSC_LCDM" and e_hi["raw_ecosmo_v2_status"] == "UNRESOLVED_CONVENTION" and e_lo["sum_eV_exact"] != e_hi["sum_eV_exact"]:
        ecosmo_echo_passed += 1
    if zero_pt["sum_eV"] == 0.0 and zero_pt["sum_eV_float_representable"] is True and zero_pt["sum_eV_exact"] == "0":
        ecosmo_echo_passed += 1
    if tiny_pt["sum_eV"] is None and tiny_pt["sum_eV_float_representable"] is False and tiny_pt["sum_eV_exact"] == "1E-400":
        ecosmo_echo_passed += 1
    if huge_pt["sum_eV"] is None and huge_pt["sum_eV_float_representable"] is False and huge_pt["lightest_eV"] is None:
        ecosmo_echo_passed += 1
    if clf.dumps_strict_json(tiny_pt) and clf.dumps_strict_json(huge_pt):
        ecosmo_echo_passed += 1

    # 3. Gravity tagged-null endpoint signatures (3 checks)
    grav_sig_passed = 0
    g_base = {
        "model": "single_yukawa",
        "matched_single_yukawa": True,
        "construction": clf.LEE_CONSTRUCTION_ID,
        "harmonics_complete": True,
    }
    g_cases = [
        dict(g_base, alpha=[None, 1], range_um=[50, 50]),
        dict(g_base, alpha=[1, None], range_um=[50, 50]),
        dict(g_base, alpha=[1, 1], range_um=[None, 50]),
        dict(g_base, alpha=[1, 1], range_um=[50, None]),
        dict(g_base, alpha=[1, 1], range_um=[None, None]),
    ]
    if len({clf.canonical_short_range_gravity_signature(p) for p in g_cases}) == 5 and all(
        clf.classify_short_range_gravity_mapping(p)["status"] == "TEMPLATE_CHECK_REQUIRED" for p in g_cases
    ):
        grav_sig_passed += 1
    g_alias = dict(g_base, alpha=[Decimal("1.0"), Decimal("1e0")], lambda_um=[None, Decimal("5e1")])
    if clf.canonical_short_range_gravity_signature(g_cases[2]) == clf.canonical_short_range_gravity_signature(g_alias):
        grav_sig_passed += 1
    if clf.canonical_short_range_gravity_signature(g_cases[4]) != clf.canonical_short_range_gravity_signature(dict(g_base, alpha=[1, 1])):
        grav_sig_passed += 1

    # 4. B2 Layer 1 + mandatory Layer 2 upstream tamper rejections (8 checks)
    b2_layer_passed = 0
    b1b_sha = b1b_eval["source_handoff_sha256"]
    b1b_raw_doc = ingested["B1b_to_B2_handoff"]["data"]
    sl4z_sha = ingested["B1b_sl4z_bridge"]["sha256"]
    sl4z_doc = ingested["B1b_sl4z_bridge"]["data"]
    row_04 = copy.deepcopy(next(r for r in b1b_eval["results"] if r["polytope_id"] == "KS_74_4_04"))

    # (a) missing source_handoff_sha256
    no_sha = copy.deepcopy(b1b_eval)
    no_sha.pop("source_handoff_sha256")
    try:
        _evaluate_b2_moritz_trilayers(no_sha)
    except ValueError:
        b2_layer_passed += 1

    # (b) unknown source_handoff_sha256
    bad_sha = copy.deepcopy(b1b_eval)
    bad_sha["source_handoff_sha256"] = "0" * 64
    try:
        _evaluate_b2_moritz_trilayers(bad_sha)
    except ValueError:
        b2_layer_passed += 1

    # (c) bad bridge SHA in extra_mark_sources
    bad_bridge = copy.deepcopy(b1b_eval)
    bad_bridge["extra_mark_sources"][0]["sha256"] = "1" * 64
    try:
        _evaluate_b2_moritz_trilayers(bad_bridge)
    except ValueError:
        b2_layer_passed += 1

    # (d) Layer 1 top-only KS_74_4_04 swap
    top_swap = copy.deepcopy(row_04)
    top_swap["source_provenance_paths"].reverse()
    try:
        _reduce_b2_moritz_trilayer_rows({"results": [top_swap]})
    except ValueError:
        b2_layer_passed += 1

    # (e) Layer 2 both-copies KS_74_4_04 swap WITH pinned B1b SHA
    both_swap = copy.deepcopy(row_04)
    both_swap["source_provenance_paths"].reverse()
    both_swap["b1_mark_provenance"]["source_provenance_paths"].reverse()
    try:
        _evaluate_b2_moritz_trilayers({"source_handoff_sha256": b1b_sha, "results": [both_swap]})
    except ValueError:
        b2_layer_passed += 1

    # (f) Layer 2 forged non-upstream both-copies alias WITH pinned B1b SHA
    forged_alias = copy.deepcopy(next(r for r in b1b_eval["results"] if r["polytope_id"] == "KS_74_4_05"))
    forged_alias["source_record_ids"] = ["KS_74_3_99_ALIAS"]
    forged_alias["source_provenance_paths"] = ["candidates[5]"]
    forged_alias["b1_mark_provenance"]["source_record_ids"] = ["KS_74_3_99_ALIAS"]
    forged_alias["b1_mark_provenance"]["source_provenance_paths"] = ["candidates[5]"]
    try:
        _evaluate_b2_moritz_trilayers({"source_handoff_sha256": b1b_sha, "results": [forged_alias]})
    except ValueError:
        b2_layer_passed += 1

    # (g) Layer 2 tampered b2_vertex_hash_id WITH pinned B1b SHA
    bad_vhash = copy.deepcopy(next(r for r in b1b_eval["results"] if r["polytope_id"] == "KS_74_4_05"))
    bad_vhash["b2_vertex_hash_id"] = "ks_h74_4_000000000000"
    bad_vhash["b1_mark_key"]["b2_vertex_hash_id"] = "ks_h74_4_000000000000"
    try:
        _evaluate_b2_moritz_trilayers({"source_handoff_sha256": b1b_sha, "results": [bad_vhash]})
    except ValueError:
        b2_layer_passed += 1

    # (h) Layer 2 upstream dual_vertices_M mutation rejected
    mut_raw = copy.deepcopy(b1b_raw_doc)
    mut_raw["candidates"][0]["dual_vertices_M"][0][0] += 1
    try:
        _evaluate_b2_moritz_trilayers(
            b1b_eval,
            upstream_sources={b1b_sha: mut_raw},
            bridge_sources={sl4z_sha: sl4z_doc},
        )
    except ValueError:
        b2_layer_passed += 1

    # Also verify live pair sums (9 B1 + 11 B1b + 11 Case1 = 31) and E-cosmo v2.9 boundary refs (9/9)
    total_live_pairs = sum(
        sum(len(r["source_record_ids"]) for r in doc["results"])
        for doc in (b1_eval, b1b_eval, case1_eval)
    )
    return {
        "bhsr_exact_rational_passed": bhsr_passed,
        "bhsr_exact_rational_total": bhsr_total,
        "ecosmo_lossless_echo_passed": ecosmo_echo_passed,
        "ecosmo_lossless_echo_total": 5,
        "gravity_tagged_null_sig_passed": grav_sig_passed,
        "gravity_tagged_null_sig_total": 3,
        "b2_layer1_layer2_tamper_passed": b2_layer_passed,
        "b2_layer1_layer2_tamper_total": 8,
        "live_b2_upstream_pairs_verified": total_live_pairs,
        "ecosmo_v29_boundary_refs_passed": ecosmo_v2_parity["boundary_references_passed"],
        "ecosmo_v29_boundary_refs_total": ecosmo_v2_parity["boundary_references_total"],
    }


def _replay_amd10_hardening(ax_gate: dict[str, Any]) -> dict[str, Any]:
    """Replay AMD-10 settled q4/q7 Narrow D3-25, strict bundle guards, 4986069a parity, and Tier 0 routing."""
    from decimal import Decimal
    import itertools

    grades = sorted(clf.VALID_7887DD4_SUB_VERDICTS)
    downgraded_triples = 0
    counts_all: dict[str, int] = {}
    counts_na: dict[str, int] = {}
    for g1, g2, g3 in itertools.product(grades, repeat=3):
        red = clf.reduce_axiverse_sub_verdicts_d3_25({"bhsr": g1, "qcd_cooling": g2, "ula_structure": g3})
        counts_all[red["status"]] = counts_all.get(red["status"], 0) + 1
        if "NOT_APPLICABLE" in (g1, g2, g3):
            counts_na[red["status"]] = counts_na.get(red["status"], 0) + 1
        if red["d3_25_na_downgraded"]:
            downgraded_triples += 1
    narrow_125_exact = (
        downgraded_triples == 6
        and counts_all == {"EXCLUDED": 61, "OPEN": 38, "UNRESOLVED": 25, "COMPATIBLE": 1}
        and counts_na == {"EXCLUDED": 24, "OPEN": 19, "UNRESOLVED": 18}
    )

    owner_downgraded = 0
    for fix in ax_gate["synthetic_reachability_fixtures"]:
        r = clf.evaluate_axiverse_7887dd4_bundle(fix["candidate"])
        if r["d3_25_na_downgraded"] and r["status"] == "UNRESOLVED" and r["e_schema_status"] == "unresolved":
            owner_downgraded += 1

    bhsr_pass = {"applicable": True, "route": "direct", "m_a_eV": Decimal("2e-10"), "f_pert_GeV": Decimal("1e16")}
    qcd_pass = {"applicable": True, "qcd_model_class": "KSVZ", "f_a_GeV": Decimal("1e12")}
    ula_pass = {"applicable": True, "m_a_eV": Decimal("1e-28"), "omega_a_h2": Decimal("0.0005")}
    na_row = {"applicable": False, "status": "NOT_APPLICABLE", "scope_reason": "N/A"}

    omitted_app_ok = True
    base_direct = {
        "bhsr": {"applicable": True, "m_a_eV": Decimal("2e-10"), "f_pert_GeV": Decimal("1e16"), "scope_verified": True},
        "qcd_axion": {"applicable": True, "model_class": "KSVZ", "f_a_GeV": Decimal("1e12"), "scope_verified": True},
        "ula": {"applicable": True, "m_a_eV": Decimal("1e-28"), "omega_a_h2": Decimal("0.0005"), "scope_verified": True},
    }
    for sub_k in ("bhsr", "qcd_axion", "ula"):
        cand_m = {k: dict(v) for k, v in base_direct.items()}
        del cand_m[sub_k]["applicable"]
        rm = clf.evaluate_axiverse_7887dd4_bundle(cand_m, strict_decimal=True)
        if rm["raw_7887dd4_overall_status"] != "SURVIVES_DAY0" or rm["status"] != "UNRESOLVED" or not rm["missing_explicit_applicable_downgraded"]:
            omitted_app_ok = False

    def make_bound(params: dict[str, Any], corr_st: str, owner_st: str, sub_sts: dict[str, str], *, app: str = "in_scope", fut: dict[str, Any] | None = None, before: bool = False) -> tuple[dict[str, Any], dict[str, Any]]:
        p = copy.deepcopy(params)
        subs = p["axiverse_subcorridors"]
        ev_list: list[dict[str, Any]] = [{"identifier": "ref1", "kind": "peer_artifact", "claim": "primary"}]
        ev_ids = ["ref1"]
        for sid in ("bhsr", "qcd_cooling", "ula_structure"):
            if subs[sid].get("applicable") is True:
                ev_id = f"ev-{sid}"
                subs[sid]["evidence_id"] = ev_id
                subs[sid]["status"] = sub_sts[sid]
                ev_ids.append(ev_id)
        dig = clf.compute_eschema_parameter_digest(p)
        for sid in ("bhsr", "qcd_cooling", "ula_structure"):
            if subs[sid].get("applicable") is True:
                st = sub_sts[sid]
                ev_list.append({
                    "identifier": f"ev-{sid}",
                    "kind": "candidate_axiverse_screen",
                    "locator": "reproduce-audit",
                    "claim": clf.ESCHEMA_CANDIDATE_AXIVERSE_SCREEN_CLAIM,
                    "candidate_axiverse_screen": {
                        "candidate_id": "cand-repro-1",
                        "parameter_set_sha256": dig,
                        **clf.ESCHEMA_AXIVERSE_OWNER_REFERENCE,
                        "subcorridor_id": sid,
                        "status": st,
                        "scope_verified": True if st in {"EXCLUDED", "SURVIVES_DAY0"} else p.get("axiverse_scope_verified"),
                        "applicable": True,
                    },
                })
        cand = {"candidate_id": "cand-repro-1", "parameter_set_sha256": dig, "parameters": p}
        chks = [{
            "check_id": "curr-0",
            "purpose": "current_exclusion",
            "status": corr_st,
            "evidence_ids": ev_ids,
            "axiverse_assessment": {
                **clf.ESCHEMA_AXIVERSE_OWNER_REFERENCE,
                "candidate_id": "cand-repro-1",
                "parameter_set_sha256": dig,
                "scope_verified": p.get("axiverse_scope_verified"),
                "status": owner_st,
            },
        }]
        if fut is not None:
            chks.insert(0, fut) if before else chks.append(fut)
        corr = {"applicability": app, "status": corr_st, "evidence": ev_list, "checks": chks}
        return cand, corr

    # Verify out_of_scope, bound compat, unknown decisive reject + open accept, 12 scalar OPEN, 5 array/iib OPEN, future anchor both orders, 2 torus checks
    eschema_passed = 0
    eschema_total = 0

    oos_r = clf.evaluate_axiverse_eschema_corridor({"parameters": {}}, {"applicability": "out_of_scope", "status": "not_applicable", "scope_reason": "no axion", "checks": [{"purpose": "current_exclusion", "status": "not_applicable"}], "source_ids": ["r1"], "decisive_aggregate": True})
    eschema_total += 1
    if oos_r["status"] == "UNRESOLVED" and oos_r["e_schema_status"] == "not_applicable" and not oos_r["bundle_dispatched"]:
        eschema_passed += 1

    c_ok, r_ok = make_bound({"axiverse_scope_verified": True, "axiverse_subcorridors": {"bhsr": bhsr_pass, "qcd_cooling": qcd_pass, "ula_structure": ula_pass}}, "compatible", "SURVIVES_DAY0", {"bhsr": "SURVIVES_DAY0", "qcd_cooling": "SURVIVES_DAY0", "ula_structure": "SURVIVES_DAY0"})
    eschema_total += 1
    if clf.evaluate_axiverse_eschema_corridor(c_ok, r_ok, strict_decimal=True)["status"] == "COMPATIBLE":
        eschema_passed += 1

    open_p = {"axiverse_scope_verified": True, "axiverse_subcorridors": {"bhsr": bhsr_pass, "qcd_cooling": {"applicable": True, "qcd_model_class": "KSVZ", "f_a_GeV": Decimal("3.52e8")}, "ula_structure": ula_pass}}
    c_uok, r_uok = make_bound(open_p, "unresolved", "OPEN", {"bhsr": "SURVIVES_DAY0", "qcd_cooling": "OPEN", "ula_structure": "SURVIVES_DAY0"}, app="unknown")
    eschema_total += 1
    if clf.evaluate_axiverse_eschema_corridor(c_uok, r_uok, strict_decimal=True)["status"] == "UNRESOLVED":
        eschema_passed += 1

    fut_c = {"check_id": "fut-0", "purpose": "future_sensitivity", "status": "projected_test_priority", "evidence_ids": ["ref1", "ev-bhsr"]}
    for before_flag in (False, True):
        eschema_total += 1
        cf, rf = make_bound(open_p, "unresolved", "OPEN", {"bhsr": "SURVIVES_DAY0", "qcd_cooling": "OPEN", "ula_structure": "SURVIVES_DAY0"}, fut=fut_c, before=before_flag)
        if clf.evaluate_axiverse_eschema_corridor(cf, rf, strict_decimal=True)["status"] == "OPEN":
            eschema_passed += 1

    # 12/12 scalar OPEN parity (#12483/#12485)
    for target_sub, fld, bad_vals, tpl in [
        ("bhsr", "m_a_eV", ("1e-12", True, Decimal("-1e-12"), []), bhsr_pass),
        ("qcd_cooling", "f_a_GeV", ("1e12", True, Decimal("-1"), []), qcd_pass),
        ("ula_structure", "omega_a_h2", ("0.05", True, Decimal("-0.01"), []), ula_pass),
    ]:
        for bv in bad_vals:
            eschema_total += 1
            p_b = {"axiverse_scope_verified": True, "axiverse_subcorridors": {"bhsr": dict(bhsr_pass), "qcd_cooling": dict(qcd_pass), "ula_structure": dict(ula_pass)}}
            s_b = dict(tpl); s_b[fld] = bv
            p_b["axiverse_subcorridors"][target_sub] = s_b
            st_b = {"bhsr": "SURVIVES_DAY0", "qcd_cooling": "SURVIVES_DAY0", "ula_structure": "SURVIVES_DAY0"}
            st_b[target_sub] = "OPEN"
            cb, rb = make_bound(p_b, "unresolved", "OPEN", st_b)
            if clf.evaluate_axiverse_eschema_corridor(cb, rb, strict_decimal=True)["status"] == "OPEN":
                eschema_passed += 1

    # iib_instanton + list/route OPEN parity (#12460)
    for sid, scfg in [
        ("qcd_cooling", {"applicable": True, "qcd_model_class": "KSVZ", "f_a_GeV": [Decimal("1e12"), Decimal("2e12")]}),
        ("ula_structure", {"applicable": True, "m_a_eV": [Decimal("1e-28"), Decimal("1e-28")], "omega_a_h2": Decimal("0.0005")}),
        ("bhsr", {"applicable": True, "route": "iib_instanton", "tau_a": Decimal("29.5"), "instanton_prefactor_GeV": Decimal("1e16")}),
        ("bhsr", {"applicable": True, "route": "iib_instanton", "tau_a": Decimal("0.318"), "instanton_prefactor_GeV": Decimal("1e4")}),
        ("bhsr", {"applicable": True, "m_a_eV": Decimal("2e-10"), "f_pert_GeV": Decimal("1e16")}),
    ]:
        eschema_total += 1
        p_a = {"axiverse_scope_verified": True, "axiverse_subcorridors": {"bhsr": dict(na_row), "qcd_cooling": dict(na_row), "ula_structure": dict(na_row)}}
        p_a["axiverse_subcorridors"][sid] = scfg
        ca, ra = make_bound(p_a, "unresolved", "OPEN", {sid: "OPEN"})
        if clf.evaluate_axiverse_eschema_corridor(ca, ra, strict_decimal=True)["status"] == "OPEN":
            eschema_passed += 1

    # Reject checks: list on decisive bhsr, future axiverse_assessment, unanchored future, 2-check omit, wrong kind
    list_dec_c, list_dec_r = make_bound({"axiverse_scope_verified": True, "axiverse_subcorridors": {"bhsr": {"applicable": True, "route": "direct", "m_a_eV": [Decimal("2e-10"), Decimal("3e-10")], "f_pert_GeV": Decimal("1e16")}, "qcd_cooling": qcd_pass, "ula_structure": ula_pass}}, "compatible", "SURVIVES_DAY0", {"bhsr": "SURVIVES_DAY0", "qcd_cooling": "SURVIVES_DAY0", "ula_structure": "SURVIVES_DAY0"})
    fut_assess = copy.deepcopy(fut_c); fut_assess["axiverse_assessment"] = r_ok["checks"][0]["axiverse_assessment"]
    c_fa, r_fa = make_bound(open_p, "unresolved", "OPEN", {"bhsr": "SURVIVES_DAY0", "qcd_cooling": "OPEN", "ula_structure": "SURVIVES_DAY0"}, fut=fut_assess)
    r_m1 = copy.deepcopy(r_ok)
    c2 = copy.deepcopy(r_m1["checks"][0]); c2["check_id"] = "curr-1"
    r_m1["checks"][0]["evidence_ids"].remove("ev-bhsr")
    r_m1["checks"].append(c2)
    r_m2 = copy.deepcopy(r_ok)
    next(e for e in r_m2["evidence"] if e["identifier"] == "ev-bhsr")["kind"] = "peer_artifact"
    for cand_bad, corr_bad in ((list_dec_c, list_dec_r), (c_fa, r_fa), (c_ok, r_m1), (c_ok, r_m2)):
        eschema_total += 1
        try:
            clf.evaluate_axiverse_eschema_corridor(cand_bad, corr_bad, strict_decimal=True)
        except ValueError:
            eschema_passed += 1

    return {
        "q4_q7_narrow_d3_25_exact_125": narrow_125_exact,
        "owner_fixtures_downgraded": owner_downgraded,
        "omitted_applicable_3_of_3_downgraded": omitted_app_ok,
        "eschema_parity_and_tamper_passed": eschema_passed,
        "eschema_parity_and_tamper_total": eschema_total,
    }


def build_all() -> tuple[dict[str, Any], dict[str, Any], dict[str, Any]]:
    gate_bytes = (TRACK_DIR / "design_gate.json").read_bytes()
    clf_bytes = (TRACK_DIR / "classifier.py").read_bytes()
    gate_sha = hashlib.sha256(gate_bytes).hexdigest()
    clf_sha = hashlib.sha256(clf_bytes).hexdigest()
    if gate_sha != EXPECTED_GATE_SHA256:
        raise RuntimeError(f"Frozen design_gate.json SHA mismatch: {gate_sha}")
    if clf_sha != EXPECTED_CLASSIFIER_SHA256:
        raise RuntimeError(f"Frozen classifier.py SHA mismatch: {clf_sha}")

    ingested: dict[str, Any] = {}
    for key, rel in INGESTED_REL_PATHS.items():
        path = SCRATCH_ROOT / rel
        raw = path.read_bytes()
        data = clf.loads_strict_json_decimal(raw.decode("utf-8"))
        ingested[key] = {
            "path": rel,
            "bytes": len(raw),
            "sha256": hashlib.sha256(raw).hexdigest(),
            "data": data,
        }

    lean_status = lean_check.check_lean()
    bhsr_union = ingested["E_axiverse_fa_handoff"]["data"]["bhsr_conservative_union"]
    bhsr_bands = _compute_bhsr_kill_bands(float(bhsr_union["m_min_eV"]), float(bhsr_union["m_max_eV"]))
    bhsr_parity = _replay_bhsr_7887dd4_parity(ingested["E_axiverse_fa_design_gate"]["data"])
    ecosmo_v2_parity = _replay_ecosmo_v2_parity(ingested["E_cosmo_v2_9_design_gate"]["data"])
    decimal_replay = _replay_decimal_precision_fixtures(ingested["gravity_raw_json_7_fixtures"]["data"])
    b2_upstream_map = {
        ingested["B2_b1_to_b2_handoff"]["sha256"]: ingested["B2_b1_to_b2_handoff"]["data"],
        ingested["B1b_to_B2_handoff"]["sha256"]: ingested["B1b_to_B2_handoff"]["data"],
        ingested["B2_case1_p2_marks"]["sha256"]: ingested["B2_case1_p2_marks"]["data"],
    }
    b2_bridge_map = {
        ingested["B1b_sl4z_bridge"]["sha256"]: ingested["B1b_sl4z_bridge"]["data"],
    }
    b2_trilayer_cascade = _evaluate_b2_moritz_trilayers(
        ingested["B2_b1_trilayer_evaluated"]["data"],
        upstream_sources=b2_upstream_map,
        bridge_sources=b2_bridge_map,
    )
    b2_b1b_evaluated_cascade = _evaluate_b2_moritz_trilayers(
        ingested["B2_b1b_trilayer_evaluated"]["data"],
        upstream_sources=b2_upstream_map,
        bridge_sources=b2_bridge_map,
    )
    b2_case1_p2_evaluated_cascade = _evaluate_b2_moritz_trilayers(
        ingested["B2_case1_p2_evaluated"]["data"],
        upstream_sources=b2_upstream_map,
        bridge_sources=b2_bridge_map,
    )
    b1b_torsion_free_cascade = _evaluate_b1b_torsion_free_handoff(ingested["B1b_to_B2_handoff"]["data"])
    corridors_50d = _compute_corridors_50d()
    gate_doc = clf.loads_strict_json_decimal(gate_bytes.decode("utf-8"))
    link3_matrix = _evaluate_link3_classes(ingested)
    link3_wave25_registry = _evaluate_link3_wave25_registry(ingested, gate_doc)
    e_schema_4986069a = _verify_e_schema_4986069a_pins(ingested, gate_doc)
    gravity_replay = _replay_gravity_fixtures(
        ingested["gravity_12_fixtures"]["data"],
        ingested["gravity_v4_design_gate"]["data"],
        ingested["gravity_v4_handoff"]["data"],
    )
    gravity_replay["v4p1_gaussian_window_coverage_percent"] = float(ingested["gravity_v4p1_handoff"]["data"]["single_yukawa"]["gaussian_window_coverage_percent"])
    stress_10k = _stress_benchmark_10k()
    amd07_replay = _replay_amd07_hardening(ingested["B2_b1b_trilayer_evaluated"]["data"])
    amd08_replay = _replay_amd08_hardening(
        ingested["B2_b1b_trilayer_evaluated"]["data"],
        ingested["B1b_to_B2_handoff"]["data"],
    )
    amd09_replay = _replay_amd09_hardening(
        ingested["B2_b1_trilayer_evaluated"]["data"],
        ingested["B2_b1b_trilayer_evaluated"]["data"],
        ingested["B2_case1_p2_evaluated"]["data"],
        ecosmo_v2_parity,
        ingested,
    )
    amd10_replay = _replay_amd10_hardening(ingested["E_axiverse_fa_design_gate"]["data"])

    # Cross-check against X-E-AxionIso audited counterexample (69f07a4)
    xe_iso = ingested["XE_axion_iso_handoff"]["data"]["headline"]
    xe_exact = float(xe_iso["false_exclusion_exact_beta_iso"])
    f01_replay = clf.classify_tensor_and_axion_cdi(
        0.004,
        0.010,
        {"F_a": 1.0e-6, "theta_i": 1.0e-6, "H_inf": 1.0e10, "f_I": 1.0e12, "D": 2.0e6, "n_ii": 1.0, "correlation": 0.0},
    )
    f01_exact_rel_diff = abs(f01_replay["beta_iso_exact"] - xe_exact) / xe_exact

    ingested_manifest = {
        k: {"path": v["path"], "bytes": v["bytes"], "sha256": v["sha256"]}
        for k, v in ingested.items()
    }

    matrix_doc: dict[str, Any] = {
        "schema": "wave25-E-link4-inverse-filter-matrix-results/1",
        "owner": "@swift-voxel",
        "gate_sha256": gate_sha,
        "classifier_sha256": clf_sha,
        "ingested_artifacts": ingested_manifest,
        "link3_model_class_matrix": link3_matrix,
        "link3_wave25_registry": link3_wave25_registry,
        "e_schema_4986069a_pins": e_schema_4986069a,
        "backward_day0_corridors_50d": {
            "e3_unquenched_bhsr_tau_kill_bands": bhsr_bands,
            "tensor_cdi_neutrino_ceilings": corridors_50d,
        },
        "xe_axion_iso_f01_replay": {
            "beta_iso_linear": f01_replay["beta_iso_linear"],
            "beta_iso_exact": f01_replay["beta_iso_exact"],
            "audit_handoff_exact": xe_exact,
            "rel_diff": f01_exact_rel_diff,
            "status": f01_replay["status"],
        },
        "bhsr_7887dd4_parity": bhsr_parity,
        "ecosmo_v2_parity": ecosmo_v2_parity,
        "decimal_precision_replay": decimal_replay,
        "b2_moritz_trilayer_cascade": b2_trilayer_cascade,
        "b2_b1b_evaluated_cascade": b2_b1b_evaluated_cascade,
        "b2_case1_p2_evaluated_cascade": b2_case1_p2_evaluated_cascade,
        "b1b_torsion_free_cascade": b1b_torsion_free_cascade,
        "gravity_conformance_replay": gravity_replay,
        "stress_benchmark_10k": stress_10k,
        "amd07_hardening_replay": amd07_replay,
        "amd08_hardening_replay": amd08_replay,
        "amd09_hardening_replay": amd09_replay,
        "amd10_hardening_replay": amd10_replay,
        "lean_summary": {
            "exit_code": lean_status["exit_code"],
            "warning_count": lean_status["warning_count"],
            "theorem_count": lean_status["theorem_count"],
            "mutations_killed": lean_status["mutations_killed"],
            "mutations_total": lean_status["mutations_total"],
            "unique_axioms": lean_status["unique_axioms"],
        },
    }

    matrix_text = clf.dumps_strict_json(matrix_doc)
    lean_text = clf.dumps_strict_json(lean_status)

    handoff_doc: dict[str, Any] = {
        "schema": "wave25-E-link4-inverse-filter-matrix-handoff/1",
        "owner": "@swift-voxel",
        "model_family": "Gemini",
        "gate_5_status": "OPEN",
        "push_or_pr": "none",
        "remote_spend_usd": 0,
        "pinned_sha256": {
            "design_gate.json": gate_sha,
            "classifier.py": clf_sha,
            "results/survival_matrix.json": hashlib.sha256(matrix_text.encode("utf-8")).hexdigest(),
            "results/lean_status.json": hashlib.sha256(lean_text.encode("utf-8")).hexdigest(),
        },
        "policy_contracts": {
            "gravity_raw_json_default_mode": "strict_explicit_3_evidence_fields_and_shared_mapping_signature_with_tagged_null_endpoints",
            "ecosmo_empty_paired_splitting_box": "FAIL_OSC_outside_closed_nufit6_box_per_ecosmo_v2_9_d105",
            "ecosmo_nonempty_joint_box_clipping": "unclipped_UNRESOLVED_INTERVAL_with_symbolic_rule_b_edges_and_41place_boundary_roles",
            "ecosmo_lossless_numeric_echo": "exact_decimal_strings_with_float_representability_guard_zero_underflow_overflow_safe",
            "axiverse_bhsr_large_tau_disjoint_mass": "outward_64_digit_3_region_enclosure_and_1_over_pi_strip_OPEN",
            "axiverse_bhsr_direct": "exact_rational_direct_bhsr_v1_fourth_power_and_smbh_floor_tie_window_exact",
            "e1a_e1b_strict_decimal_and_fraction": "exact_Fraction_comparisons_classify_proton_dim5_json_and_dumps_strict_json_decimal",
            "b2_layer1_and_layer2_upstream_binding": "mandatory_source_handoff_sha256_sl4z_bridge_top_vs_provenance_and_31_pair_canonical_vertex_hash",
            "e_schema_v3_3_18_4986069a": "validate_py_1e137066_owner_commit_7887dd4_literal_and_036e2c03_signoff_full_parity",
            "axiverse_amd10_q4_q7_narrow_d3_25": "E_SCHEMA_D3_25_ALL_THREE_APPLICABLE_SURVIVE_q4_Adopt_q7_Narrow",
            "e_cosmo_d124_f1fa58d0": "D124_M14_48_mutants_408_pytest_slice1_open_empty",
            "link3_wave25_physical_only_registry": "b8a_d05_b8b_d12_d17_b8c_d09_b8d_d03_b8e_d08_b9_d05_b10_d05_b1c_b6b_amd01_c1b_d09_c2c_d04_synthetic_h4_excluded_gate5_OPEN",
            "numeric_precision_scope": {
                "exact_decimal_or_fraction": [
                    "short_range_gravity_2d_box",
                    "cosmological_neutrino_mass_sum",
                    "thermal_axiverse_and_modulus_dneff",
                    "proton_dim6_p_epio",
                    "proton_dim5_p_Knu",
                    "primordial_r_bk18",
                    "axiverse_bhsr_direct_7887dd4",
                    "axiverse_ula_table2_7887dd4",
                    "axiverse_qcd_axion_7887dd4",
                ],
                "outward_64digit_log_or_decimal_then_binary64": [
                    "axiverse_bhsr_log_tau_iib_instanton_7887dd4",
                    "harmonic_axion_cdi",
                ],
            },
        },
        "headline": {
            "corridors_reconciled": len(clf.CORRIDOR_IDS),
            "link3_classes_evaluated": len(link3_matrix),
            "link3_classes_unresolved_or_open": sum(
                1 for row in link3_matrix if row["aggregate"]["aggregate_status"] == "UNRESOLVED_OR_OPEN"
            ),
            "link3_classes_gate5_open": sum(
                1 for row in link3_matrix if row["aggregate"]["gate_5_open"] is True
            ),
            "bhsr_7887dd4_fixtures_passed": bhsr_parity["fixtures_passed"],
            "bhsr_7887dd4_fixtures_total": bhsr_parity["fixtures_total"],
            "bhsr_684_counterexamples_passed": bhsr_parity["counterexamples_684_passed"],
            "bhsr_684_counterexamples_total": bhsr_parity["counterexamples_684_total"],
            "b2_trilayer_marks_evaluated": b2_trilayer_cascade["marks_evaluated"],
            "b2_trilayer_pfvs_tracked": b2_trilayer_cascade["trilayer_pfvs_tracked"],
            "b2_trilayer_distinct_vertex_flux_tuples": b2_trilayer_cascade["trilayer_distinct_vertex_flux_tuples"],
            "b1b_provenance_records_evaluated": b1b_torsion_free_cascade["provenance_records_evaluated"],
            "b1b_distinct_geometry_tuples": b1b_torsion_free_cascade["distinct_geometry_tuples"],
            "b1b_b2_distinct_pfv_polytopes": b2_b1b_evaluated_cascade["distinct_certified_polytopes_with_pfv"],
            "b1b_b2_pfv_appearances": b2_b1b_evaluated_cascade["trilayer_pfv_appearances_across_marks"],
            "b1b_b2_distinct_flux_tuples": b2_b1b_evaluated_cascade["trilayer_distinct_vertex_flux_tuples"],
            "b1b_b2_case_i_s_is_o7_true_count": b2_b1b_evaluated_cascade["case_i_s_is_o7_true_count"],
            "b2_case1_p2_marks_evaluated": b2_case1_p2_evaluated_cascade["marks_evaluated"],
            "b2_case1_p2_s_is_o7_true_count": b2_case1_p2_evaluated_cascade["case_i_s_is_o7_true_count"],
            "b2_case1_p2_distinct_cy3": b2_case1_p2_evaluated_cascade["distinct_certified_polytopes_with_pfv"],
            "b2_case1_p2_pfv_appearances": b2_case1_p2_evaluated_cascade["trilayer_pfv_appearances_across_marks"],
            "b2_case1_p2_distinct_flux_tuples": b2_case1_p2_evaluated_cascade["trilayer_distinct_vertex_flux_tuples"],
            "decimal_precision_passed": decimal_replay["passed"],
            "decimal_precision_total": decimal_replay["total"],
            "gravity_raw_json_7_passed": decimal_replay["raw_json_7_passed"],
            "gravity_raw_json_7_total": decimal_replay["raw_json_7_total"],
            "ecosmo_v2_8_sum_floors_passed": ecosmo_v2_parity["sum_only_floors_passed"],
            "ecosmo_v2_8_sum_floors_total": ecosmo_v2_parity["sum_only_floors_total"],
            "ecosmo_v2_8_values_decimal_passed": ecosmo_v2_parity["values_decimal_passed"],
            "ecosmo_v2_8_values_decimal_total": ecosmo_v2_parity["values_decimal_total"],
            "ecosmo_v2_8_box_roots_passed": ecosmo_v2_parity["box_roots_passed"],
            "ecosmo_v2_8_box_roots_total": ecosmo_v2_parity["box_roots_total"],
            "ecosmo_v2_8_flags_passed": ecosmo_v2_parity["flags_passed"],
            "ecosmo_v2_8_flags_total": ecosmo_v2_parity["flags_total"],
            "ecosmo_v2_8_expectations_passed": ecosmo_v2_parity["all_v2_8_expectations_passed"],
            "ecosmo_v2_8_expectations_total": ecosmo_v2_parity["all_v2_8_expectations_total"],
            "ecosmo_v2_8_t24_symbolic_crossings": ecosmo_v2_parity["t24_symbolic_crossings_total"],
            "ecosmo_v2_9_boundary_refs_passed": ecosmo_v2_parity["boundary_references_passed"],
            "ecosmo_v2_9_boundary_refs_total": ecosmo_v2_parity["boundary_references_total"],
            "ecosmo_v2_9_t33_passed": ecosmo_v2_parity["boundary_references_t33_passed"],
            "ecosmo_v2_9_t33_total": ecosmo_v2_parity["boundary_references_t33_total"],
            "ecosmo_v2_9_expectations_passed": ecosmo_v2_parity["all_v2_9_expectations_passed"],
            "ecosmo_v2_9_expectations_total": ecosmo_v2_parity["all_v2_9_expectations_total"],
            "b2_upstream_pairs_verified": (
                b2_trilayer_cascade["upstream_provenance_pairs_verified"]
                + b2_b1b_evaluated_cascade["upstream_provenance_pairs_verified"]
                + b2_case1_p2_evaluated_cascade["upstream_provenance_pairs_verified"]
            ),
            "e_schema_4986069a_verified": e_schema_4986069a["verified"],
            "link3_registry_lanes_verified": link3_wave25_registry["lanes_verified"],
            "ingested_artifacts_verified": len(ingested_manifest),
            "amd09_bhsr_exact_rational_passed": amd09_replay["bhsr_exact_rational_passed"],
            "amd09_bhsr_exact_rational_total": amd09_replay["bhsr_exact_rational_total"],
            "amd09_ecosmo_lossless_echo_passed": amd09_replay["ecosmo_lossless_echo_passed"],
            "amd09_ecosmo_lossless_echo_total": amd09_replay["ecosmo_lossless_echo_total"],
            "amd09_gravity_tagged_null_sig_passed": amd09_replay["gravity_tagged_null_sig_passed"],
            "amd09_gravity_tagged_null_sig_total": amd09_replay["gravity_tagged_null_sig_total"],
            "amd09_b2_layer1_layer2_tamper_passed": amd09_replay["b2_layer1_layer2_tamper_passed"],
            "amd09_b2_layer1_layer2_tamper_total": amd09_replay["b2_layer1_layer2_tamper_total"],
            "gravity_fixtures_passed": gravity_replay["cases_passed"],
            "gravity_fixtures_total": gravity_replay["cases_total"],
            "gravity_v4_controls_passed": gravity_replay["v4_controls_passed"],
            "gravity_v4_controls_total": gravity_replay["v4_controls_total"],
            "gravity_precond_passed": gravity_replay["preconditions_passed"],
            "gravity_precond_total": gravity_replay["preconditions_total"],
            "stress_candidates": stress_10k["candidates"],
            "stress_slots_evaluated": stress_10k["slots_evaluated"],
            "stress_violations": stress_10k["violations"],
            "f01_exact_beta_iso_rel_diff": f01_exact_rel_diff,
            "lean_theorem_count": lean_status["theorem_count"],
            "lean_mutations_killed": lean_status["mutations_killed"],
            "lean_warning_count": lean_status["warning_count"],
            "amd07_ula_exact_passed": amd07_replay["ula_exact_decimal_passed"],
            "amd07_ula_exact_total": amd07_replay["ula_exact_decimal_total"],
            "amd07_bhsr_large_tau_passed": amd07_replay["bhsr_large_tau_passed"],
            "amd07_bhsr_large_tau_total": amd07_replay["bhsr_large_tau_total"],
            "amd07_b2_mutations_caught": amd07_replay["b2_mutations_caught"],
            "amd07_b2_mutations_total": amd07_replay["b2_mutations_total"],
            "amd07_proton_dim6_strict_passed": amd07_replay["proton_dim6_strict_passed"],
            "amd07_proton_dim6_strict_total": amd07_replay["proton_dim6_strict_total"],
            "amd08_bhsr_3region_hostile_passed": amd08_replay["bhsr_3region_hostile_passed"],
            "amd08_bhsr_3region_hostile_total": amd08_replay["bhsr_3region_hostile_total"],
            "amd08_qcd_ula_exact_passed": amd08_replay["qcd_ula_exact_passed"],
            "amd08_qcd_ula_exact_total": amd08_replay["qcd_ula_exact_total"],
            "amd08_b2_b1b_provenance_passed": amd08_replay["b2_b1b_provenance_passed"],
            "amd08_b2_b1b_provenance_total": amd08_replay["b2_b1b_provenance_total"],
            "amd08_e1b_json_decimal_passed": amd08_replay["e1b_json_decimal_passed"],
            "amd08_e1b_json_decimal_total": amd08_replay["e1b_json_decimal_total"],
            "amd10_q4_q7_narrow_d3_25_exact_125": amd10_replay["q4_q7_narrow_d3_25_exact_125"],
            "amd10_owner_fixtures_downgraded": amd10_replay["owner_fixtures_downgraded"],
            "amd10_eschema_parity_passed": amd10_replay["eschema_parity_and_tamper_passed"],
            "amd10_eschema_parity_total": amd10_replay["eschema_parity_and_tamper_total"],
            "upstream_pin_checks_verified": link3_wave25_registry["upstream_pin_checks_verified"],
        },
    }

    return matrix_doc, lean_status, handoff_doc


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true", help="Verify byte-identical regeneration against committed files")
    args = parser.parse_args()

    matrix_doc, lean_status, handoff_doc = build_all()
    matrix_text = clf.dumps_strict_json(matrix_doc)
    lean_text = clf.dumps_strict_json(lean_status)
    handoff_text = clf.dumps_strict_json(handoff_doc)

    if args.check:
        diffs = []
        for path, text in [
            (OUT_MATRIX, matrix_text),
            (OUT_LEAN, lean_text),
            (OUT_HANDOFF, handoff_text),
        ]:
            if not path.exists() or path.read_text(encoding="utf-8") != text:
                diffs.append(str(path.relative_to(TRACK_DIR)))
        if diffs:
            print(f"CHECK_FAILED diffs={diffs}")
            raise SystemExit(1)
        print("REPRODUCE_CHECK_BYTE_IDENTICAL")
        return

    OUT_MATRIX.parent.mkdir(parents=True, exist_ok=True)
    OUT_MATRIX.write_text(matrix_text, encoding="utf-8")
    OUT_LEAN.write_text(lean_text, encoding="utf-8")
    OUT_HANDOFF.write_text(handoff_text, encoding="utf-8")
    print(
        f"E-Matrix generated: classes={handoff_doc['headline']['link3_classes_evaluated']} "
        f"grav={handoff_doc['headline']['gravity_fixtures_passed']}/{handoff_doc['headline']['gravity_fixtures_total']} "
        f"stress={handoff_doc['headline']['stress_slots_evaluated']} (viol={handoff_doc['headline']['stress_violations']}) "
        f"lean={handoff_doc['headline']['lean_theorem_count']} ({handoff_doc['headline']['lean_mutations_killed']}/{lean_status['mutations_total']} mut)"
    )


if __name__ == "__main__":
    main()
