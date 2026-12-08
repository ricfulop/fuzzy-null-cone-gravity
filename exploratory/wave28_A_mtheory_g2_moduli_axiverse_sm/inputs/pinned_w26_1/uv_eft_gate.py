"""Turnkey Fail-Closed Link-3 UV-Matching Gate for Wave 26 Track W26-1.

Grades any candidate UV vacuum's Wilson coefficients and cutoff scales
(M_s, M_KK, g_2, f_2, g_3, beta, c_R2, c_hpsi) (+ optional c_R2F2, c_hh, c_4psi)
against BOTH:
  1. Single-channel Link-1 dispersive bounds (Wave 25 A5, A1c, and Wave 26 W1 h-gamma), and
  2. Coupled multi-channel (hh, hgamma, gamma_gamma, hpsi) block-PSD dispersive SDP bounds (W2).

Design guarantees:
  - Pure Python stdlib (zero third-party runtime dependencies); deterministic & fail-closed.
  - Loads certified exact rational coefficients directly from results/w1_hgamma_g2_g3_sm.json
    and results/w2_coupled_multichannel_sdp.json (never silently falls back on missing files).
  - Strictly distinguishes ADMISSIBLE, REJECT_COUPLED_SDP (Cartesian single-channel survivor
    excluded by coupled multi-channel SDP), REJECT_SINGLE_CHANNEL, and FAIL_CLOSED_INVALID.
  - Explicitly reports honest open assumptions (weak coupling M << M_P, tree-level Regge < s^2,
    flat-space m_IR cutoff scope, 4D Gauss-Bonnet c_R2 topological note, link1_full_pass_claimed=False).
"""
from __future__ import annotations

import math
from fractions import Fraction as Q
from pathlib import Path
from typing import Any

import verdict as V

LANE = Path(__file__).resolve().parent
RESULTS_DIR = LANE / "results"
INPUTS_DIR = LANE / "inputs"

REQUIRED_KEYS = ("M_s", "M_KK", "g_2", "f_2", "g_3", "beta", "c_R2", "c_hpsi")
OPTIONAL_NUMERIC_KEYS = ("c_R2F2", "c_hh", "c_4psi")

HONEST_OPEN_ASSUMPTIONS: dict[str, Any] = {
    "weak_coupling_M_ll_MP": True,
    "tree_level_regge_lt_s2": True,
    "flat_space_m_IR_cutoff": True,
    "metric_signature": "(-,+,+,+) MTW mostly-plus (Erratum E1 / HMRV 2203.08164v2)",
    "c_R2_4d_topological_note": (
        "In pure 4D gravity, the Gauss-Bonnet combination R^2 - 4 R_{mn}^2 + R_{mnrs}^2 is "
        "topological and does not enter 4-pt pure-graviton scattering; physical dispersive "
        "sensitivity enters via dilaton/modulus mixing or mixed curvature-photon operators (c_R2F2)."
    ),
    "open_items_outside_scope": [
        "L1-OPEN-03: 4-subtracted R^4 g_0 smeared continuum positivity beyond flat-space tree-level B_4^{(1)}",
        "Non-perturbative QCD hadronic light-by-light below mu_IR = 1 GeV",
        "Strong-coupling / Planckian (M ~ M_P) gravitational loop corrections",
    ],
    "link1_full_pass_claimed": False,
    "link1_full_pass_granted": False,
}


def _parse_finite_float(v: Any) -> tuple[bool, float]:
    """Strict numeric parser rejecting bools, None, NaN, Inf, and non-numeric types."""
    if type(v) is bool:
        return False, 0.0
    if type(v) in (int, float):
        fv = float(v)
        return math.isfinite(fv), fv
    if type(v) is str:
        s = v.strip()
        if not s:
            return False, 0.0
        try:
            if "/" in s and "e" not in s.lower():
                q = Q(s)
                fv = float(q)
            else:
                fv = float(s)
            return math.isfinite(fv), fv
        except Exception:
            return False, 0.0
    return False, 0.0


def load_certified_bounds(lane_dir: Path | None = None) -> dict[str, Any]:
    """Load certified exact rational bounds from Stage W1, Stage W2, and pinned Wave 25 handoffs."""
    base = LANE if lane_dir is None else Path(lane_dir)
    gate = V.load_strict_json(base / "design_gate.json")
    w1 = V.load_strict_json(base / "results" / "w1_hgamma_g2_g3_sm.json")
    w2 = V.load_strict_json(base / "results" / "w2_coupled_multichannel_sdp.json")
    a5 = V.load_strict_json(base / "inputs" / "a5_handoff.json")
    a1c = V.load_strict_json(base / "inputs" / "a1c_handoff.json")

    st1, r1 = V.grade_w1(w1, gate)
    st2, r2 = V.grade_w2(w2, gate)
    if st1 != "CERTIFIED":
        raise RuntimeError(f"Fail-closed: W1 artifact is not CERTIFIED ({st1}: {r1})")
    if st2 != "CERTIFIED":
        raise RuntimeError(f"Fail-closed: W2 artifact is not CERTIFIED ({st2}: {r2})")

    a1c_b = a1c["e2_summary"]["benchmarks"]
    w2_w = w2["dual_matrix_psd_witnesses"]
    w2_c = w2["companion_coupled_witnesses"]
    phi_u_c0 = Q(w2["universal_phi_univ_summary"]["c0_raw_exact_rational"])

    return {
        "M_P_GeV_default": float(Q(gate["conventions_and_constants"]["M_P_GeV_exact"])),
        "single_channel": {
            "a5_c1_g2": Q(a5["c3_common_corridor_summary"]["common_c1"]),  # 2801/100
            "a1c_pure_g2_c1": Q(a1c_b["pure_g2_sharp"]["c1_eff_exact_rational"]),  # 3243/125
            "a1c_pure_g2_c0": Q(a1c_b["pure_g2_sharp"]["c0_raw_exact_rational"]),
            "a1c_lin_beta_c1": Q(a1c_b["lin_beta_matrix"]["c1_eff_exact_rational"]),  # 18909/1000
            "a1c_lin_beta_c0": Q(a1c_b["lin_beta_matrix"]["c0_raw_exact_rational"]),
            "a1c_rn_wgc_c1": Q(a1c_b["full_rn_wgc_matrix"]["c1_eff_exact_rational"]),  # 19191/250
            "a1c_rn_wgc_c0": Q(a1c_b["full_rn_wgc_matrix"]["c0_raw_exact_rational"]),
            "a5_cartesian_rn_wgc_c1": Q(a5["c3_common_corridor_summary"]["common_c1"])
            + 4 * Q(a1c_b["lin_beta_matrix"]["c1_eff_exact_rational"]),  # 103646/1000
            "w1_hgamma_beta2_c1": Q(21),  # 84 / 4 from phi_84
            "w1_hgamma_beta2_c0": Q(w1["part1_a3b_cutoff_resolution"]["phi_84_moments_exact"]["c0_raw"]) / Q(4),
        },
        "coupled_multichannel": {
            "pure_g2_c1": Q(w2_c["coupled_gg_hgamma_pure_g2"]["c1_tot_exact_rational"]),
            "pure_g2_c0": Q(w2_c["coupled_gg_hgamma_pure_g2"]["c0_tot_exact_rational"]),
            "pure_g2_b2_pen": abs(Q(w2_c["coupled_gg_hgamma_pure_g2"]["net_beta2_coeff_exact_rational"])),
            "hgamma_univ_beta2_c1": Q(w2_c["pure_hgamma_phi_univ_beta2"]["beta2_M4_log_coeff_exact_rational"]),
            "hgamma_univ_beta2_c0": phi_u_c0 / Q(3),
            "w1": {
                "c1": Q(w2_w["coupled_gg_hgamma_beta2_g2"]["c1_tot_exact_rational"]),
                "c0": Q(w2_w["coupled_gg_hgamma_beta2_g2"]["c0_tot_exact_rational"]),
                "b2_pen": abs(Q(w2_w["coupled_gg_hgamma_beta2_g2"]["net_beta2_coeff_exact_rational"])),
                "flip_pm": Q(w2_w["coupled_gg_hgamma_beta2_g2"]["wilson_coupling_sensitivities_exact"]["beta_M2_hgamma_flip_pm"]),
            },
            "w2": {
                "c1": Q(w2_w["coupled_gg_hh_4x4_cross"]["c1_tot_exact_rational"]),
                "c0": Q(w2_w["coupled_gg_hh_4x4_cross"]["c0_tot_exact_rational"]),
                "b2_pen": abs(Q(w2_w["coupled_gg_hh_4x4_cross"]["net_beta2_coeff_exact_rational"])),
                "flip_pm": Q(w2_w["coupled_gg_hh_4x4_cross"]["wilson_coupling_sensitivities_exact"]["beta_M2_hgamma_flip_pm"]),
                "w_hh": Q(w2_w["coupled_gg_hh_4x4_cross"]["wilson_coupling_sensitivities_exact"]["c_hh_M2_MP2"]),
                "beta_g3h_pm": Q(w2_w["coupled_gg_hh_4x4_cross"]["wilson_coupling_sensitivities_exact"]["beta_g3h_M6_pm"]),
                "c_R2F2_pm": Q(w2_w["coupled_gg_hh_4x4_cross"]["wilson_coupling_sensitivities_exact"]["c_R2F2_M6_MP2_pm"]),
                "g3h_pm": Q(w2_w["coupled_gg_hh_4x4_cross"]["wilson_coupling_sensitivities_exact"]["g3h_M4_pm"]),
            },
            "w3": {
                "c1": Q(w2_w["coupled_4sector_hh_hgamma_gg_hpsi"]["c1_tot_exact_rational"]),
                "c0": Q(w2_w["coupled_4sector_hh_hgamma_gg_hpsi"]["c0_tot_exact_rational"]),
                "b2_pen": abs(Q(w2_w["coupled_4sector_hh_hgamma_gg_hpsi"]["net_beta2_coeff_exact_rational"])),
                "flip_pm": Q(w2_w["coupled_4sector_hh_hgamma_gg_hpsi"]["wilson_coupling_sensitivities_exact"]["beta_M2_hgamma_flip_pm"]),
                "w_hh": Q(w2_w["coupled_4sector_hh_hgamma_gg_hpsi"]["wilson_coupling_sensitivities_exact"]["c_hh_M2_MP2"]),
                "beta_g3h_pm": Q(w2_w["coupled_4sector_hh_hgamma_gg_hpsi"]["wilson_coupling_sensitivities_exact"]["beta_g3h_M6_pm"]),
                "c_R2F2_pm": Q(w2_w["coupled_4sector_hh_hgamma_gg_hpsi"]["wilson_coupling_sensitivities_exact"]["c_R2F2_M6_MP2_pm"]),
                "g3h_pm": Q(w2_w["coupled_4sector_hh_hgamma_gg_hpsi"]["wilson_coupling_sensitivities_exact"]["g3h_M4_pm"]),
                "w_psi": Q(w2_w["coupled_4sector_hh_hgamma_gg_hpsi"]["wilson_coupling_sensitivities_exact"]["c_4psi_M2_MP2"]),
                "c_hpsi_pm": Q(w2_w["coupled_4sector_hh_hgamma_gg_hpsi"]["wilson_coupling_sensitivities_exact"]["c_hpsi_M6_MP2_pm"]),
            },
        },
    }


def _invalid_response(reasons: list[str]) -> dict[str, Any]:
    return {
        "status": "FAIL_CLOSED_INVALID",
        "admissible": False,
        "single_channel_pass": False,
        "coupled_multichannel_pass": False,
        "excluded_only_by_coupled_sdp": False,
        "validation_errors": reasons,
        "single_channel_margins": {},
        "coupled_multichannel_margins": {},
        "failed_bounds": [],
        "honest_open_assumptions": dict(HONEST_OPEN_ASSUMPTIONS),
    }


def evaluate_uv_vacuum(
    params: Any,
    *,
    bounds: dict[str, Any] | None = None,
    lane_dir: Path | None = None,
) -> dict[str, Any]:
    """Fail-closed Link-3 UV-matching evaluator.

    Parameters
    ----------
    params : dict
        Required keys: M_s, M_KK, g_2, f_2, g_3, beta, c_R2, c_hpsi.
        Optional keys:
          - units: 'physical_GeV' (default) or 'dimensionless_M'
          - M_P_GeV: reduced Planck mass in GeV (default 2.43536e18)
          - m_IR_over_M: IR cutoff ratio m_IR / M_eff in (0, 1e-2] (default 1e-6)
          - c_R2F2, c_hh, c_4psi (default 0.0)
          - include_ir_const_c0: bool (default True; includes exact negative c0 offset)
    """
    if not isinstance(params, dict):
        return _invalid_response(["params_not_dict"])

    if bounds is None:
        bounds = load_certified_bounds(lane_dir)

    errors: list[str] = []
    parsed: dict[str, float] = {}
    for k in REQUIRED_KEYS:
        if k not in params:
            errors.append(f"missing_required_key:{k}")
            continue
        ok, fv = _parse_finite_float(params[k])
        if not ok:
            errors.append(f"invalid_numeric:{k}")
        else:
            parsed[k] = fv

    for k in OPTIONAL_NUMERIC_KEYS:
        if k in params:
            ok, fv = _parse_finite_float(params[k])
            if not ok:
                errors.append(f"invalid_numeric:{k}")
            else:
                parsed[k] = fv
        else:
            parsed[k] = 0.0

    units = params.get("units", "physical_GeV")
    if units not in ("physical_GeV", "dimensionless_M"):
        errors.append(f"invalid_units:{units!r}")

    ok_mp, M_P = _parse_finite_float(params.get("M_P_GeV", bounds["M_P_GeV_default"]))
    if not ok_mp or M_P <= 0.0:
        errors.append("invalid_M_P_GeV")

    ok_mir, eps_ir = _parse_finite_float(params.get("m_IR_over_M", 1e-6))
    if not ok_mir or not (0.0 < eps_ir <= 1e-2):
        errors.append("invalid_m_IR_over_M_must_be_in_(0,1e-2]")

    inc_c0 = params.get("include_ir_const_c0", True)
    if type(inc_c0) is not bool:
        errors.append("invalid_include_ir_const_c0_not_bool")

    if not errors:
        M_s, M_KK = parsed["M_s"], parsed["M_KK"]
        if M_s <= 0.0:
            errors.append("M_s_must_be_positive")
        if M_KK <= 0.0:
            errors.append("M_KK_must_be_positive")
        if not errors:
            M_eff = min(M_s, M_KK)
            if M_eff >= 0.5 * M_P:
                errors.append("weak_coupling_scope_violated:M_eff_ge_0.5_M_P")

    if errors:
        return _invalid_response(errors)

    M_eff = min(parsed["M_s"], parsed["M_KK"])
    L = math.log(1.0 / eps_ir)
    c0_mult = 1.0 if inc_c0 else 0.0

    # Convert to dimensionless EFT couplings at M_eff (units M_eff = 1, multiplied by M_eff^2 M_P^2)
    if units == "physical_GeV":
        M2 = M_eff * M_eff
        M4 = M2 * M2
        M6 = M4 * M2
        MP2 = M_P * M_P
        g2_hat = parsed["g_2"] * M2 * MP2
        f2_hat = parsed["f_2"] * M2 * MP2
        g3_hat = parsed["g_3"] * M4
        beta_hat = parsed["beta"] * M2
        c_hpsi_hat = parsed["c_hpsi"] * M6 * MP2
        c_R2F2_hat = parsed["c_R2F2"] * M6 * MP2
        c_hh_hat = parsed["c_hh"] * M2 * MP2
        c_4psi_hat = parsed["c_4psi"] * M2 * MP2
    else:
        g2_hat = parsed["g_2"]
        f2_hat = parsed["f_2"]
        g3_hat = parsed["g_3"]
        beta_hat = parsed["beta"]
        c_hpsi_hat = parsed["c_hpsi"]
        c_R2F2_hat = parsed["c_R2F2"]
        c_hh_hat = parsed["c_hh"]
        c_4psi_hat = parsed["c_4psi"]

    if not all(math.isfinite(x) for x in (g2_hat, f2_hat, g3_hat, beta_hat, c_hpsi_hat, c_R2F2_hat, c_hh_hat, c_4psi_hat)):
        return _invalid_response(["nonfinite_dimensionless_overflow"])

    sc = bounds["single_channel"]
    cm = bounds["coupled_multichannel"]

    # ---- Layer 1: Single-Channel Bounds (A5, A1c, W1) ----
    rn_worst = g2_hat - abs(f2_hat) - 4.0 * abs(beta_hat)
    sc_margins: dict[str, float] = {
        "A5_single_g2": g2_hat + float(sc["a5_c1_g2"]) * L,
        "A1c_pure_g2": g2_hat + float(sc["a1c_pure_g2_c1"]) * L + c0_mult * float(sc["a1c_pure_g2_c0"]),
        "A1c_lin_beta": -abs(beta_hat) + float(sc["a1c_lin_beta_c1"]) * L + c0_mult * float(sc["a1c_lin_beta_c0"]),
        "A5_cartesian_rn_wgc": rn_worst + float(sc["a5_cartesian_rn_wgc_c1"]) * L,
        "A1c_gg_2x2_rn_wgc": rn_worst + float(sc["a1c_rn_wgc_c1"]) * L + c0_mult * float(sc["a1c_rn_wgc_c0"]),
        "W1_hgamma_beta2_phi84": -(beta_hat * beta_hat) + float(sc["w1_hgamma_beta2_c1"]) * L + c0_mult * float(sc["w1_hgamma_beta2_c0"]),
    }

    # ---- Layer 2: Coupled Multi-Channel SDP Bounds (W2) ----
    w1b = cm["w1"]
    w2b = cm["w2"]
    w3b = cm["w3"]
    b_abs = abs(beta_hat)
    b2 = beta_hat * beta_hat
    bg3_abs = abs(beta_hat * g3_hat)
    g3_abs = abs(g3_hat)
    r2f2_abs = abs(c_R2F2_hat)
    hpsi_abs = abs(c_hpsi_hat)

    cm_margins: dict[str, float] = {
        "W2_coupled_pure_g2": (
            g2_hat
            - float(cm["pure_g2_b2_pen"]) * b2
            + float(cm["pure_g2_c1"]) * L
            + c0_mult * float(cm["pure_g2_c0"])
        ),
        "W2_pure_hgamma_beta2_univ": (
            -b2
            + float(cm["hgamma_univ_beta2_c1"]) * L
            + c0_mult * float(cm["hgamma_univ_beta2_c0"])
        ),
        "W2_witness1_gg_hgamma_2x2": (
            g2_hat - abs(f2_hat)
            - (4.0 + float(w1b["flip_pm"])) * b_abs
            - float(w1b["b2_pen"]) * b2
            + float(w1b["c1"]) * L
            + c0_mult * float(w1b["c0"])
        ),
        "W2_witness2_gg_hh_4x4": (
            g2_hat - abs(f2_hat)
            - (4.0 + float(w2b["flip_pm"])) * b_abs
            - float(w2b["b2_pen"]) * b2
            + float(w2b["w_hh"]) * c_hh_hat
            - float(w2b["beta_g3h_pm"]) * bg3_abs
            - float(w2b["c_R2F2_pm"]) * r2f2_abs
            - float(w2b["g3h_pm"]) * g3_abs
            + float(w2b["c1"]) * L
            + c0_mult * float(w2b["c0"])
        ),
        "W2_witness3_4sector_5x5": (
            g2_hat - abs(f2_hat)
            - (4.0 + float(w3b["flip_pm"])) * b_abs
            - float(w3b["b2_pen"]) * b2
            + float(w3b["w_hh"]) * c_hh_hat
            + float(w3b["w_psi"]) * c_4psi_hat
            - float(w3b["beta_g3h_pm"]) * bg3_abs
            - float(w3b["c_R2F2_pm"]) * r2f2_abs
            - float(w3b["g3h_pm"]) * g3_abs
            - float(w3b["c_hpsi_pm"]) * hpsi_abs
            + float(w3b["c1"]) * L
            + c0_mult * float(w3b["c0"])
        ),
    }

    sc_failed = [k for k, v in sc_margins.items() if v < 0.0]
    cm_failed = [k for k, v in cm_margins.items() if v < 0.0]
    sc_pass = len(sc_failed) == 0
    cm_pass = len(cm_failed) == 0

    if not sc_pass:
        status = "REJECT_SINGLE_CHANNEL"
    elif not cm_pass:
        status = "REJECT_COUPLED_SDP"
    else:
        status = "ADMISSIBLE"

    return {
        "status": status,
        "admissible": (status == "ADMISSIBLE"),
        "single_channel_pass": sc_pass,
        "coupled_multichannel_pass": cm_pass,
        "excluded_only_by_coupled_sdp": (sc_pass and not cm_pass),
        "validation_errors": [],
        "effective_scale_M_GeV": M_eff,
        "binding_uv_scale_source": "M_s" if parsed["M_s"] <= parsed["M_KK"] else "M_KK",
        "log_M_over_m_IR": L,
        "dimensionless_couplings": {
            "g2_M2_MP2": g2_hat,
            "f2_M2_MP2": f2_hat,
            "g3_M4": g3_hat,
            "beta_M2": beta_hat,
            "c_R2": parsed["c_R2"],
            "c_hpsi_M6_MP2": c_hpsi_hat,
            "c_R2F2_M6_MP2": c_R2F2_hat,
            "c_hh_M2_MP2": c_hh_hat,
            "c_4psi_M2_MP2": c_4psi_hat,
        },
        "single_channel_margins": sc_margins,
        "coupled_multichannel_margins": cm_margins,
        "failed_bounds": sc_failed + cm_failed,
        "min_single_channel_margin": min(sc_margins.values()),
        "min_coupled_margin": min(cm_margins.values()),
        "honest_open_assumptions": dict(HONEST_OPEN_ASSUMPTIONS),
    }
