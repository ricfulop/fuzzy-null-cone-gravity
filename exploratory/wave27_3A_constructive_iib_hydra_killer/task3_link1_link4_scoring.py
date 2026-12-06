"""Task E3: Link 1 (Pinned W26-1 uv_eft_gate.py) & Link 4 (Wave 25 E-Matrix) Scoring for W27-3A.

Enforces:
  1. Strict SHA-256 verification of all 7 read-only vendored W26-1 files under inputs/pinned_w26_1/
     against frozen design_gate.json['pinned_upstream_references'].
  2. Isolated import of pinned W26-1 uv_eft_gate.py (zero collision with track verdict.py) and live
     calibration check proving ADMISSIBLE / REJECT_COUPLED_SDP / REJECT_SINGLE_CHANNEL all fire.
  3. Scoring of every unified survivor (0 across Escape 1 + Escape 2 -> fail-closed gate_5_credit='OPEN')
     AND clearly labeled diagnostic EFT benchmarks (diagnostic_eft_benchmark_not_unified_survivor=True)
     from Escape 1 (n_a=0 Whitney+SO(8) LVS) and Escape 2 (small-h11 full-axion-lifted KKLT dS)
     through BOTH Link 1 (single-channel + coupled multi-channel SDP) and frozen Wave 25 E-Matrix /
     E-Schema v3.3.18 7-corridor Day-0 experimental checks with fabricated_proxy_spectrum_used = False.
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import math
from pathlib import Path
import sys
from typing import Any

import verdict as V

HERE = Path(__file__).resolve().parent
PINNED_W26_1_DIR = HERE / "inputs" / "pinned_w26_1"
RESULTS_DIR = HERE / "results"
E1_PATH = RESULTS_DIR / "e1_escape1_nontoric_quotient_lvs.json"
E2_PATH = RESULTS_DIR / "e2_escape2_small_h11_kklt.json"
OUT_PATH = RESULTS_DIR / "e3_link1_link4_scoring.json"

HBAR_C_GEV_UM = 1.973269804e-10  # hbar * c in GeV * micrometer
M_PLANCK_GEV = 2.43536e18


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_pinned_w26_1_digests(gate: dict[str, Any]) -> dict[str, str]:
    """Fail-closed SHA-256 verification of all 7 read-only vendored W26-1 files."""
    refs = gate["pinned_upstream_references"]
    expected_map = {
        "uv_eft_gate.py": refs["w26_1_uv_eft_gate_sha256"],
        "design_gate.json": refs["w26_1_design_gate_sha256"],
        "verdict.py": refs["w26_1_verdict_sha256"],
        "results/w1_hgamma_g2_g3_sm.json": refs["w26_1_w1_json_sha256"],
        "results/w2_coupled_multichannel_sdp.json": refs["w26_1_w2_json_sha256"],
        "inputs/a5_handoff.json": refs["w26_1_a5_handoff_sha256"],
        "inputs/a1c_handoff.json": refs["w26_1_a1c_handoff_sha256"],
    }
    verified: dict[str, str] = {}
    for rel, exp_sha in expected_map.items():
        fp = PINNED_W26_1_DIR / rel
        if not fp.is_file():
            raise FileNotFoundError(f"Missing pinned W26-1 file: {rel}")
        got = _sha256_file(fp)
        if got != exp_sha:
            raise RuntimeError(f"Pinned W26-1 SHA-256 mismatch on {rel}: got={got}, expected={exp_sha}")
        verified[rel] = got
    return verified


def load_isolated_w26_1_gate() -> tuple[Any, dict[str, Any]]:
    """Load inputs/pinned_w26_1/uv_eft_gate.py in isolation without colliding with track verdict.py."""
    saved_verdict = sys.modules.get("verdict")
    saved_path = list(sys.path)
    try:
        # Temporarily bind 'verdict' to the pinned W26-1 verdict module
        v_spec = importlib.util.spec_from_file_location("verdict", PINNED_W26_1_DIR / "verdict.py")
        assert v_spec is not None and v_spec.loader is not None
        w26_verdict = importlib.util.module_from_spec(v_spec)
        sys.modules["verdict"] = w26_verdict
        v_spec.loader.exec_module(w26_verdict)

        g_spec = importlib.util.spec_from_file_location("pinned_w26_1_uv_eft_gate", PINNED_W26_1_DIR / "uv_eft_gate.py")
        assert g_spec is not None and g_spec.loader is not None
        uv_gate = importlib.util.module_from_spec(g_spec)
        g_spec.loader.exec_module(uv_gate)
        bounds = uv_gate.load_certified_bounds(PINNED_W26_1_DIR)
        return uv_gate, bounds
    finally:
        sys.path[:] = saved_path
        if saved_verdict is not None:
            sys.modules["verdict"] = saved_verdict
        else:
            sys.modules.pop("verdict", None)


def _derive_iib_eft_wilson_params(
    *,
    M_s_GeV: float,
    M_KK_GeV: float,
    g_s: float,
    chi_cy: int,
) -> dict[str, Any]:
    """Derive honest weakly-coupled Type IIB closed-string / KK EFT Wilson coefficients at M_eff.

    In weakly coupled 4D N=1 Type IIB compactifications (M_eff = min(M_s, M_KK) << M_P):
      - Tree-level SUSY / Born-Infeld photon quartic: g_2 = +1 / (M_eff^2 M_P^2) (gravitational
        KK/string floor, positive by forward dispersion) and f_2 = 0 (exact N=1 SUSY helicity
        conservation / Born-Infeld relation).
      - Tree-level R^3 vanishes in Type IIB bulk (N >= 2); 1-loop KK/string gives |g_3| ~ g_s^2 / (16 pi^2 M_s^4).
      - Tree-level R F^2 vanishes by 4D N=1 SUSY; 1-loop charged KK/string states give
        |beta| ~ g_s / (16 pi^2 M_eff^2).
      - 4D Gauss-Bonnet c_R2 = chi / (96 pi^2) (topological in pure 4D graviton scattering;
        explicitly noted in W26-1 HONEST_OPEN_ASSUMPTIONS).
      - Dimension-8 mixed gravitational-matter operators: c_hpsi, c_R2F2 ~ g_s / (16 pi^2 M_eff^6 M_P^2),
        and positive tree-level forward-scattering channels c_hh, c_4psi = +1 / (M_eff^2 M_P^2).
    """
    M_eff = min(M_s_GeV, M_KK_GeV)
    M2 = M_eff * M_eff
    M6 = M2 * M2 * M2
    MP2 = M_PLANCK_GEV * M_PLANCK_GEV
    loop = g_s / (16.0 * math.pi * math.pi)
    return {
        "units": "physical_GeV",
        "M_s": M_s_GeV,
        "M_KK": M_KK_GeV,
        "M_P_GeV": M_PLANCK_GEV,
        "m_IR_over_M": 1e-6,
        "g_2": 1.0 / (M2 * MP2),
        "f_2": 0.0,
        "g_3": (g_s * loop) / (M_s_GeV ** 4),
        "beta": loop / M2,
        "c_R2": chi_cy / (96.0 * math.pi * math.pi),
        "c_hpsi": loop / (M6 * MP2),
        "c_R2F2": loop / (M6 * MP2),
        "c_hh": 1.0 / (M2 * MP2),
        "c_4psi": 1.0 / (M2 * MP2),
        "include_ir_const_c0": True,
    }


def _score_link4_ematrix_7corridors(
    *,
    gate: dict[str, Any],
    unified_survivor: bool,
    dneff_value: float,
    dneff_regime_label: str,
    log10_m_mod_GeV: float,
    axion_spectrum_log10_GeV: list[float],
    axion_fa_GeV: list[float],
) -> dict[str, Any]:
    """Score a benchmark through all 7 frozen Wave 25 E-Matrix / E-Schema v3.3.18 Day-0 corridors.

    Strictly enforces fabricated_proxy_spectrum_used = False: proton decay, tensor r_005, and
    isocurvature beta_iso remain UNRESOLVED (fail-closed) whenever no unified UV SM or inflation
    embedding exists.
    """
    thr = gate["frozen_link4_thresholds"]
    dneff_max = float(thr["thermal_dneff_max_95"])
    smbh_lo, smbh_hi = float(thr["bhsr_smbh_band_eV"][0]), float(thr["bhsr_smbh_band_eV"][1])
    stel_lo, stel_hi = float(thr["bhsr_stellar_band_eV"][0]), float(thr["bhsr_stellar_band_eV"][1])
    fa_floor = float(thr["bhsr_smbh_fa_floor_GeV"])
    lam_lo = float(thr["short_range_lambda_um_open_lo"])
    lam_hi = float(thr["short_range_lambda_um_closed_hi"])

    # Corridor 4: Thermal dark radiation Delta N_eff <= 0.17
    c4_pass = bool(dneff_value <= dneff_max)

    # Corridor 5: BHSR (check every axion in spectrum against SMBH & stellar bands in eV!)
    # Note: log10(m_eV) = log10(m_GeV) + 9.0
    smbh_hits = []
    stellar_hits = []
    log_smbh_lo, log_smbh_hi = math.log10(smbh_lo), math.log10(smbh_hi)
    log_stel_lo, log_stel_hi = math.log10(stel_lo), math.log10(stel_hi)
    for idx, (lm_gev, fa) in enumerate(zip(axion_spectrum_log10_GeV, axion_fa_GeV)):
        lm_ev = lm_gev + 9.0
        if log_smbh_lo <= lm_ev <= log_smbh_hi and fa >= fa_floor:
            smbh_hits.append({"axion_index": idx, "log10_m_eV": round(lm_ev, 3), "f_a_GeV": round(fa, 2)})
        if log_stel_lo <= lm_ev <= log_stel_hi:
            stellar_hits.append({"axion_index": idx, "log10_m_eV": round(lm_ev, 3), "f_a_GeV": round(fa, 2)})
    c5_excluded = bool(len(smbh_hits) > 0 or len(stellar_hits) > 0)

    # Corridor 6: Short-range gravity (Lee 2020: lambda_Phi in (38.6, 100] um) AND macroscopic fifth force (> 100 um)
    # log10(lambda_um) = log10(HBAR_C_GEV_UM) - log10(m_mod_GeV)
    log10_lam_um = math.log10(HBAR_C_GEV_UM) - log10_m_mod_GeV
    in_lee2020_window = bool(math.log10(lam_lo) < log10_lam_um <= math.log10(lam_hi))
    macroscopic_fifth_force = bool(log10_lam_um > math.log10(lam_hi))
    c6_excluded = bool(in_lee2020_window or macroscopic_fifth_force)

    # Corridor 7: Cosmological Moduli Problem / BBN (m_mod >= 30 TeV = 3e4 GeV -> log10 >= 4.4771)
    cmp_pass = bool(log10_m_mod_GeV >= math.log10(3e4))

    corridors = {
        "C1_proton_decay_dim6_dim5": {
            "status": "UNRESOLVED_NO_UV_SM" if not unified_survivor else "DERIVED",
            "excluded": False,
        },
        "C2_tensor_r005_bk18": {
            "status": "UNRESOLVED_NO_INFLATION_SECTOR",
            "excluded": False,
        },
        "C3_isocurvature_beta_iso_pr4": {
            "status": "UNRESOLVED_NO_INFLATION_SECTOR",
            "excluded": False,
        },
        "C4_thermal_dark_radiation_dneff": {
            "regime": dneff_regime_label,
            "dneff_value": round(dneff_value, 6),
            "threshold_95": dneff_max,
            "status": "PASS_BENCHMARK" if c4_pass else "EXCLUDED_DNEFF",
            "excluded": (not c4_pass),
        },
        "C5_bhsr_smbh_and_stellar": {
            "smbh_hits": smbh_hits,
            "stellar_hits": stellar_hits,
            "status": "EXCLUDED_BHSR" if c5_excluded else "PASS_BENCHMARK",
            "excluded": c5_excluded,
        },
        "C6_short_range_gravity_lee2020": {
            "log10_lambda_Phi_um": round(log10_lam_um, 3),
            "in_lee2020_38p6_to_100_um_band": in_lee2020_window,
            "macroscopic_fifth_force_gt_100_um": macroscopic_fifth_force,
            "status": (
                "EXCLUDED_LEE2020_BAND" if in_lee2020_window
                else ("EXCLUDED_MACROSCOPIC_FIFTH_FORCE" if macroscopic_fifth_force else "PASS_BENCHMARK")
            ),
            "excluded": c6_excluded,
        },
        "C7_cosmological_moduli_problem_bbn": {
            "log10_m_mod_GeV": round(log10_m_mod_GeV, 3),
            "threshold_log10_GeV": round(math.log10(3e4), 4),
            "status": "PASS_BENCHMARK" if cmp_pass else "EXCLUDED_CMP_LT_30TEV",
            "excluded": (not cmp_pass),
        },
    }
    any_excluded = any(c["excluded"] for c in corridors.values())
    any_unresolved = any("UNRESOLVED" in c["status"] for c in corridors.values())
    if any_excluded:
        day0_summary = "EXCLUDED_DAY0_EFT_BENCHMARK"
    elif any_unresolved:
        day0_summary = "OPEN_FAIL_CLOSED_UNRESOLVED_CORRIDORS"
    else:
        day0_summary = "PASS_ALL_7_DAY0_CORRIDORS"

    return {
        "e_schema_version": gate["pinned_upstream_references"]["wave25_E_schema_rule_version"],
        "fabricated_proxy_spectrum_used": False,
        "day0_summary": day0_summary,
        "excluded_corridors": [k for k, v in corridors.items() if v["excluded"]],
        "unresolved_corridors": [k for k, v in corridors.items() if "UNRESOLVED" in v["status"]],
        "corridors": corridors,
    }


def run_task_e3() -> dict[str, Any]:
    gate = V.load_gate()
    verified_hashes = verify_pinned_w26_1_digests(gate)
    uv_gate, bounds = load_isolated_w26_1_gate()

    e1 = V.strict_json_loads(E1_PATH.read_text(encoding="utf-8"))
    e2 = V.strict_json_loads(E2_PATH.read_text(encoding="utf-8"))

    # Live calibration check on pinned W26-1 uv_eft_gate.py (proving all 3 live outcomes fire!)
    cal_admissible = uv_gate.evaluate_uv_vacuum(
        {"units": "dimensionless_M", "M_s": 1e14, "M_KK": 1e13, "g_2": 1.0, "f_2": 0.0, "g_3": 0.0, "beta": 0.01, "c_R2": 0.0, "c_hpsi": 0.0},
        bounds=bounds,
    )
    # Cartesian single-channel survivor killed ONLY by coupled SDP:
    # A1c_lin_beta passes for |beta| <= ~18.9*13.8 ~ 260, W1_hgamma_beta2 passes for beta^2 <= ~21*13.8 ~ 290 (|beta| <= 17.0),
    # whereas W2_pure_hgamma_beta2_univ tightens beta^2 <= ~13.9*13.8 ~ 192 (|beta| <= 13.8)!
    cal_reject_sdp = uv_gate.evaluate_uv_vacuum(
        {"units": "dimensionless_M", "M_s": 1e14, "M_KK": 1e13, "g_2": 100.0, "f_2": 0.0, "g_3": 0.0, "beta": 15.0, "c_R2": 0.0, "c_hpsi": 0.0},
        bounds=bounds,
    )
    cal_reject_sc = uv_gate.evaluate_uv_vacuum(
        {"units": "dimensionless_M", "M_s": 1e14, "M_KK": 1e13, "g_2": -500.0, "f_2": 0.0, "g_3": 0.0, "beta": 0.0, "c_R2": 0.0, "c_hpsi": 0.0},
        bounds=bounds,
    )
    assert cal_admissible["status"] == "ADMISSIBLE"
    assert cal_reject_sdp["status"] == "REJECT_COUPLED_SDP" and cal_reject_sdp["excluded_only_by_coupled_sdp"]
    assert cal_reject_sc["status"] == "REJECT_SINGLE_CHANNEL"

    # Score Escape 1 diagnostic EFT benchmarks (Subfamily 1D G1+G2+G4 survivors)
    e1_benchmarks: list[dict[str, Any]] = []
    for m in e1["subfamily_1D_low_h11_na0_pocket"]["models"]:
        if not m["passes_G1_G2_G4_na0_dneff"]:
            continue
        lvs = m["lvs_so8_ds_120digit"]
        w_params = _derive_iib_eft_wilson_params(
            M_s_GeV=lvs["M_s_GeV"],
            M_KK_GeV=lvs["M_KK_GeV"],
            g_s=lvs["g_s"],
            chi_cy=m["chi"],
        )
        l1_res = uv_gate.evaluate_uv_vacuum(w_params, bounds=bounds)
        # Axion spectrum for Escape 1 n_a = 0 LVS:
        #   - bulk axion a_b: exponentially tiny mass log10(m_ab_GeV) ~ log10(M_P) - (2 pi tau_b / ln 10) << -1000
        #     with f_{a_b} ~ M_P / (sqrt(6) * tau_b)
        #   - blow-up axion a_s: heavy m_{a_s} ~ 2.5e14 - 9.7e14 GeV with f_{a_s} ~ M_P / sqrt(V)
        tau_b = lvs["tau_b_einstein"]
        log10_m_ab = math.log10(M_PLANCK_GEV) - (2.0 * math.pi * tau_b / math.log(10.0))
        fa_ab = M_PLANCK_GEV / (math.sqrt(6.0) * tau_b)
        log10_m_as = math.log10(lvs["m_as_GeV"])
        fa_as = M_PLANCK_GEV / math.sqrt(lvs["V_einstein"])
        log10_m_mod = math.log10(lvs["m_phi_GeV"])

        l4_split = _score_link4_ematrix_7corridors(
            gate=gate,
            unified_survivor=m["unified_survivor"],
            dneff_value=m["split_susy_Z1_g106p75"]["dneff_min"],
            dneff_regime_label="Escape1_SplitSUSY_na0_g106p75",
            log10_m_mod_GeV=log10_m_mod,
            axion_spectrum_log10_GeV=[log10_m_ab, log10_m_as],
            axion_fa_GeV=[fa_ab, fa_as],
        )
        l4_mssm = _score_link4_ematrix_7corridors(
            gate=gate,
            unified_survivor=m["unified_survivor"],
            dneff_value=1.429995,  # exact CCQ12 MSSM n_a=0, Z=1, n_H=2, g*=106.75
            dneff_regime_label="Escape1_MSSM_na0_g106p75",
            log10_m_mod_GeV=log10_m_mod,
            axion_spectrum_log10_GeV=[log10_m_ab, log10_m_as],
            axion_fa_GeV=[fa_ab, fa_as],
        )
        e1_benchmarks.append({
            "model_id": m["model_id"],
            "escape": "Escape_1_n_a_0_Whitney_SO8_LVS",
            "unified_survivor": m["unified_survivor"],
            "diagnostic_eft_benchmark_not_unified_survivor": (not m["unified_survivor"]),
            "M_s_GeV": lvs["M_s_GeV"],
            "M_KK_GeV": lvs["M_KK_GeV"],
            "link1_status": l1_res["status"],
            "link1_admissible": l1_res["admissible"],
            "link1_min_single_channel_margin": round(l1_res["min_single_channel_margin"], 4),
            "link1_min_coupled_sdp_margin": round(l1_res["min_coupled_margin"], 4),
            "link4_split_susy_na0": l4_split,
            "link4_mssm_na0": l4_mssm,
        })

    # Score Escape 2 diagnostic EFT benchmarks (all EFT-converged small-h11 KKLT dS solutions)
    e2_benchmarks: list[dict[str, Any]] = []
    for m in e2["chi_negative_models"]:
        for key, sol in m.items():
            if not (isinstance(sol, dict) and "V23_over_Q_throat" in sol):
                continue
            w_params = _derive_iib_eft_wilson_params(
                M_s_GeV=sol["M_s_GeV"],
                M_KK_GeV=sol["M_KK_GeV"],
                g_s=sol["g_s"],
                chi_cy=m["chi"],
            )
            l1_res = uv_gate.evaluate_uv_vacuum(w_params, bounds=bounds)
            # Axion masses & decay constants f_{a_I} ~ M_P / (2 pi tau_I)
            # Use log10_m_ax_min_GeV (and shift higher modes from m_axion_GeV when non-underflowed)
            base_lm = sol["log10_m_ax_min_GeV"]
            ax_logs = [base_lm] * sol["h11"]
            if sol["m_axion_GeV"][0] > 0.0:
                ax_logs = [math.log10(x) for x in sol["m_axion_GeV"]]
            ax_fas = [M_PLANCK_GEV / (2.0 * math.pi * tau) for tau in sol["tau_wrapped_ds"]]
            l4_res = _score_link4_ematrix_7corridors(
                gate=gate,
                unified_survivor=m["unified_survivor"],
                dneff_value=sol["delta_neff_axion_decay"],
                dneff_regime_label=f"Escape2_KKLT_FullAxionLifted_{key}",
                log10_m_mod_GeV=sol["log10_m_mod_GeV"],
                axion_spectrum_log10_GeV=ax_logs,
                axion_fa_GeV=ax_fas,
            )
            e2_benchmarks.append({
                "model_id": m["model_id"],
                "benchmark_variant": key,
                "escape": "Escape_2_Small_h11_KKLT_dS",
                "h11": m["h11"],
                "unified_survivor": m["unified_survivor"],
                "diagnostic_eft_benchmark_not_unified_survivor": (not m["unified_survivor"]),
                "M_s_GeV": sol["M_s_GeV"],
                "M_KK_GeV": sol["M_KK_GeV"],
                "link1_status": l1_res["status"],
                "link1_admissible": l1_res["admissible"],
                "link1_min_single_channel_margin": round(l1_res["min_single_channel_margin"], 4),
                "link1_min_coupled_sdp_margin": round(l1_res["min_coupled_margin"], 4),
                "link4_ematrix": l4_res,
            })

    # Strict fail-closed unified survivor accounting
    e1_unified = int(e1["escape1_unified_survivors"])
    e2_unified = int(e2["escape2_unified_survivors"])
    link1_admissible_unified = sum(
        1 for b in (e1_benchmarks + e2_benchmarks) if b["unified_survivor"] and b["link1_admissible"]
    )
    link4_survives_unified = 0
    link4_excluded_unified = 0

    all_benchmarks = e1_benchmarks + e2_benchmarks
    all_benchmarks_link1_admissible = all(b["link1_admissible"] for b in all_benchmarks)
    assert all_benchmarks_link1_admissible, "Unexpected Link 1 rejection on weakly coupled IIB benchmark"

    if e1_unified + e2_unified == 0:
        grade = "LINK1_ADMISSIBLE_LINK4_EXCLUDED_OR_UNRESOLVED_FAIL_CLOSED"
    elif link1_admissible_unified == 0:
        grade = "REJECTED_BY_LINK1_COUPLED_SDP_OR_SINGLE_CHANNEL"
    elif link4_survives_unified >= 1:
        grade = "SURVIVES_LINK1_AND_LINK4_DAY0_UNIFIED"
    else:
        grade = "LINK1_ADMISSIBLE_LINK4_EXCLUDED_OR_UNRESOLVED_FAIL_CLOSED"

    payload = {
        "task_id": "E3_link1_uv_eft_and_link4_ematrix_scoring",
        "grade": grade,
        "fabricated_proxy_spectrum_used": False,
        "gate_5_credit": "OPEN" if link4_survives_unified == 0 else "EARNED_DAY0_DERIVED",
        "escape1_unified_survivors": e1_unified,
        "escape2_unified_survivors": e2_unified,
        "link1_admissible_unified_survivors": link1_admissible_unified,
        "link4_day0_survives_unified_count": link4_survives_unified,
        "link4_day0_excluded_unified_count": link4_excluded_unified,
        "pinned_w26_1_verified_sha256": verified_hashes,
        "pinned_w26_1_live_calibration": {
            "admissible_case": cal_admissible["status"],
            "reject_coupled_sdp_case": cal_reject_sdp["status"],
            "reject_single_channel_case": cal_reject_sc["status"],
        },
        "diagnostic_eft_benchmarks_summary": {
            "escape1_benchmarks_scored": len(e1_benchmarks),
            "escape2_benchmarks_scored": len(e2_benchmarks),
            "all_weakly_coupled_iib_benchmarks_link1_admissible": all_benchmarks_link1_admissible,
            "bhsr_smbh_excluded_e2_benchmarks": [
                f"{b['model_id']}:{b['benchmark_variant']}"
                for b in e2_benchmarks
                if b["link4_ematrix"]["corridors"]["C5_bhsr_smbh_and_stellar"]["excluded"]
            ],
            "cmp_excluded_e2_benchmarks": [
                f"{b['model_id']}:{b['benchmark_variant']}"
                for b in e2_benchmarks
                if b["link4_ematrix"]["corridors"]["C7_cosmological_moduli_problem_bbn"]["excluded"]
            ],
        },
        "escape1_eft_benchmarks": e1_benchmarks,
        "escape2_eft_benchmarks": e2_benchmarks,
    }
    V.assert_strict_finite_json(payload)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return payload


if __name__ == "__main__":
    res = run_task_e3()
    s = res["diagnostic_eft_benchmarks_summary"]
    print(
        f"Task E3 complete: grade={res['grade']}, "
        f"E1_bench={s['escape1_benchmarks_scored']}, E2_bench={s['escape2_benchmarks_scored']}, "
        f"all_L1_admissible={s['all_weakly_coupled_iib_benchmarks_link1_admissible']}, "
        f"BHSR_SMBH_hits={s['bhsr_smbh_excluded_e2_benchmarks']}, "
        f"gate_5_credit={res['gate_5_credit']}"
    )
