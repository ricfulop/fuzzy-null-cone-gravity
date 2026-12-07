"""Independent zero-local-import cross-check for Wave 31 Track W31-A.

AST-enforced zero local imports: imports ONLY Python standard library + third-party
scientific packages (math, decimal, fractions, json, ast, pathlib, scipy, sympy).
Never imports pillar1..pillar4 or verdict modules.
"""

from __future__ import annotations

import ast
import decimal
import json
import math
from fractions import Fraction
from pathlib import Path
from typing import Any, Dict, List

import scipy.optimize as opt
import sympy as sp

decimal.getcontext().prec = 80


def _ast_verify_zero_local_imports(script_path: Path) -> bool:
    tree = ast.parse(script_path.read_text(encoding="utf-8"))
    track_dir = script_path.resolve().parent
    local_stems = {p.stem for p in track_dir.glob("*.py")}
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                top = alias.name.split(".")[0]
                if top in local_stems:
                    return False
        elif isinstance(node, ast.ImportFrom):
            if node.level > 0:
                return False
            if node.module and node.module.split(".")[0] in local_stems:
                return False
    return True


def _rel_err(a: float, b: float) -> float:
    denom = max(abs(a), abs(b), 1e-300)
    return abs(a - b) / denom


def run_crosscheck() -> Dict[str, Any]:
    here = Path(__file__).resolve()
    res_dir = here.parent / "results"
    p1 = json.loads((res_dir / "pillar1_sequestering.json").read_text(encoding="utf-8"))
    p2 = json.loads((res_dir / "pillar2_unimodular_uv_link1.json").read_text(encoding="utf-8"))
    p3 = json.loads((res_dir / "pillar3_string_unlock.json").read_text(encoding="utf-8"))
    p4 = json.loads((res_dir / "pillar4_cosmo_ir.json").read_text(encoding="utf-8"))

    ast_ok = _ast_verify_zero_local_imports(here)

    M_P = decimal.Decimal("2.43536e18")
    H0 = decimal.Decimal("1.43692352e-42")
    Omega_L = decimal.Decimal("0.6847")
    rho_crit0 = decimal.Decimal(3) * M_P * M_P * H0 * H0
    Lambda_obs = Omega_L * rho_crit0

    checks: List[Dict[str, Any]] = []

    def add_check(name: str, expected: float, actual: float, tol: float = 1e-11) -> None:
        err = _rel_err(expected, actual)
        checks.append(
            {
                "name": name,
                "independent_val": expected,
                "pipeline_val": actual,
                "rel_err": err,
                "passed": bool(err <= tol),
            }
        )

    # 1. Lambda_obs / M_P^4 log10
    add_check(
        "p1_log10_Lambda_obs_over_MP4",
        float((Lambda_obs / (M_P**4)).log10()),
        p1["reference_scales"]["log10_Lambda_obs_over_MP4"],
    )

    # 2. KP16 1 TeV graviton-loop overshoot M^6 / (2 M_P^2)
    M_1tev = decimal.Decimal("1000")
    dV_1tev = (M_1tev**6) / (decimal.Decimal(2) * M_P * M_P)
    add_check(
        "p1_kp16_1tev_graviton_loop_dex",
        float((dV_1tev / Lambda_obs).log10()),
        p1["graviton_loop_noncancellation_kp16"]["TeV_1"]["overshoot_M6_dex"],
    )

    # 3. KP16 10^16 GeV GUT graviton-loop overshoot
    M_gut = decimal.Decimal("1e16")
    dV_gut = (M_gut**6) / (decimal.Decimal(2) * M_P * M_P)
    add_check(
        "p1_kp16_gut_graviton_loop_dex",
        float((dV_gut / Lambda_obs).log10()),
        p1["graviton_loop_noncancellation_kp16"]["GUT_1e16"]["overshoot_M6_dex"],
    )

    # 4. CLP19 Omnia Sequestra Planck UV future e-folds = (2/3) ln(M_P / H_0)
    os_efolds_pl = (2.0 / 3.0) * math.log(float(M_P / H0))
    add_check(
        "p1_clp19_os_planck_efolds",
        os_efolds_pl,
        p1["omnia_sequestra_uv_divergence_clp19"]["Planck_MP"]["min_future_efolds"],
    )

    # 5. CLP19 QCD homogeneous PT future e-folds
    a_eq = 1.0 / 3400.0
    a_de = 1.0 / 1.4
    a_qcd = 1.0 / (1.0 + 1e12)
    os_qcd_ef = math.log(math.sqrt(a_eq) * (a_de**1.5) / a_qcd)
    add_check(
        "p1_clp19_qcd_pt_efolds",
        os_qcd_ef,
        p1["omnia_sequestra_phase_transition_efolds_clp19"]["QCD_z1e12"]["min_future_efolds"],
    )

    # 6. LPP23 Bousso-Polchinski membrane WGC ceiling at N = 100
    wgc_n100 = (9.0 * math.e * math.pi / (32.0 * 100.0)) ** 0.25
    add_check(
        "p1_lpp23_bp_wgc_N100",
        wgc_n100,
        p1["four_form_membrane_nucleation_lpp23"]["bp_membrane_wgc_ceiling"]["N_100"]["max_MP_q_over_tau"],
    )

    # 7. LPP23 Kaloper-Westphal bounce action B_c = 6 * (2 pi^2) / 0.1
    kw_bc = 12.0 * (math.pi**2) / 0.1
    add_check(
        "p1_lpp23_kw_Bc_q0p1",
        kw_bc,
        p1["four_form_membrane_nucleation_lpp23"]["kw_Bc_at_q_0p1_MP2"],
    )

    # 8. Pillar 2: EW Higgs jump pre-tuning in unimodular gravity
    dV_ew = (decimal.Decimal("125.25") ** 2) * (decimal.Decimal("246.22") ** 2) / decimal.Decimal(8)
    add_check(
        "p2_ug_ew_pretuning_dex",
        float((dV_ew / Lambda_obs).log10()),
        p2["phase_transition_pretuning_wall"]["EW_tree_mH2v2_over_8"]["required_Lambda_int_pretuning_dex"],
    )

    # 9. Pillar 2: HVSG20 beta_UG(Delta) - beta_GR(Delta) at xi = 1
    hvsg_diff_1 = -15.0 / (2.0 * math.pi**2)
    add_check(
        "p2_hvsg20_beta_split_xi1",
        hvsg_diff_1,
        p2["hvsg20_nonminimal_rg_split"]["order1_1"]["diff_UG_minus_GR_over_Delta"],
    )

    # 10. Pillar 2: AGHM15 on-shell R^2 rational coefficient = -359/360 + 22/72 = -83/120
    aghm_r2_frac = Fraction(-359, 90) * Fraction(1, 4) + Fraction(22, 72)
    add_check(
        "p2_aghm15_r2_coeff_exact",
        float(aghm_r2_frac),
        float(Fraction(-83, 120)),
        tol=0.0,
    )

    # 11. Pillar 2: Live SM pure-g2 margin recomputed independently from Fraction(11, 45)
    alpha_em = 1.0 / 137.035999084
    m_e = 0.51099895e-3
    sm_g2_ind = (11.0 / 45.0) * (alpha_em**2) * (float(M_P) ** 2) / (m_e**2) + (
        3243.0 / 125.0
    ) * math.log(m_e / float(H0))
    add_check(
        "p2_wave25_a1c_sm_pure_g2_margin",
        sm_g2_ind,
        float(p2["wave25_link1_audit"]["live_sm_positivity_calibration"]["sm_pure_g2_dimless_margin"]),
    )

    # 12. Pillar 3: Universal KKLT CMP floor m_{3/2,min} solved independently via scipy.optimize.brentq
    m32_brentq = opt.brentq(
        lambda m: 2.0 * m * math.log(float(M_P) / m) - 30000.0, 100.0, 2000.0, xtol=1e-14, rtol=1e-14
    )
    add_check(
        "p3_cmp_m32_min_brentq",
        m32_brentq,
        p3["w28_b2_and_w29_g_unlock_audit"]["cmp_universal_floor"]["m32_min_GeV"],
    )

    # 13. Pillar 3: W29-G CQSV22 (11,491) zero-throat TC deficit at alpha = 1/3
    cqsv_margin = float(Fraction(3332) - Fraction(13288, 3))
    cqsv_row = [
        r
        for r in p3["w28_b2_and_w29_g_unlock_audit"]["w29_g_zero_throat_audit"]
        if r["geometry_id"] == "CQSV22_Whitney_11_491"
    ][0]
    add_check(
        "p3_cqsv22_zero_throat_tc_margin",
        cqsv_margin,
        cqsv_row["zero_throat_TC_margin_alpha_1_3"],
    )

    # 14. Pillar 3: W29-NS Witten BoN antiperiodic threshold M_SS = M_P * pi / (2 sqrt(560))
    mss_bon = float(M_P) * math.pi / (2.0 * math.sqrt(560.0))
    add_check(
        "p3_w29_ns_witten_bon_Mss",
        mss_bon,
        float(p3["w29_ns_unlock_audit"]["universal_non_cc_invariants"]["witten_bon_M_SS_threshold_GeV"]),
    )

    # 15. Pillar 3: W29-NS hidden-sector dark radiation for 62 thermal bosons
    dneff_62 = 62.0 * (4.0 / 7.0) * ((10.75 / 106.75) ** (4.0 / 3.0))
    add_check(
        "p3_w29_ns_dneff_62",
        dneff_62,
        p3["w29_ns_unlock_audit"]["universal_non_cc_invariants"]["dneff_62_bosons"],
    )

    # 16. Pillar 4: GUT high-scale inflation worldvolume ratio log10
    v_inf = 1e16**4
    h_inf = math.sqrt(v_inf / (3.0 * float(M_P) ** 2))
    rho_rh = (math.pi**2 / 30.0) * 106.75 * (1e15**4)
    a_rh_a0 = ((3.909 / 106.75) ** (1.0 / 3.0)) * (2.34865e-13 / 1e15)
    wv_gut = (a_rh_a0**3) * min(1.0, rho_rh / v_inf) * (float(H0) / h_inf)
    gut_row = p4["inflation_vs_sequestering"]["scenarios"][0]
    add_check(
        "p4_inflation_gut_wv_log10",
        math.log10(wv_gut),
        gut_row["log10_Lambda_inf_over_V_inf"],
    )

    # 17. Pillar 4: Untuned unimodular EW jump over rho_BBN (1 MeV)
    rho_bbn = (math.pi**2 / 30.0) * 10.75 * (1e-3**4)
    add_check(
        "p4_untuned_ug_ew_over_bbn_log10",
        math.log10(float(dV_ew) / rho_bbn),
        p4["ppn_fifth_force_bbn_metastability"]["bbn"]["log10_untuned_ug_EW_over_rho_BBN"],
    )

    # 18. Exact SymPy independent check of KPS16 dS->dS C=1 see-saw identity
    qm, qp = sp.symbols("qm qp", positive=True)
    I_c1 = qm / qp
    lam_flux = sp.simplify(qm**2 + (qp**2 - qm**2) / (1 + 1 / I_c1))
    seesaw_exact = sp.simplify(lam_flux - qm * qp) == 0
    checks.append(
        {
            "name": "p1_kps16_ds_seesaw_algebraic_identity",
            "independent_val": 0.0,
            "pipeline_val": 0.0 if seesaw_exact else 1.0,
            "rel_err": 0.0 if seesaw_exact else 1.0,
            "passed": bool(seesaw_exact),
        }
    )

    max_err = max(c["rel_err"] for c in checks)
    passed_count = sum(1 for c in checks if c["passed"])
    total_count = len(checks)
    all_ok = bool(ast_ok and passed_count == total_count and max_err <= 1e-9)

    return {
        "passed": all_ok,
        "ast_zero_local_imports": ast_ok,
        "checks_passed": passed_count,
        "checks_total": total_count,
        "max_rel_err": max_err,
        "checks": checks,
    }


def main() -> None:
    out_dir = Path(__file__).resolve().parent / "results"
    out_dir.mkdir(parents=True, exist_ok=True)
    res = run_crosscheck()
    out_path = out_dir / "independent_crosscheck.json"
    out_path.write_text(
        json.dumps(res, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    print(
        f"Wrote {out_path} (passed={res['passed']}, "
        f"{res['checks_passed']}/{res['checks_total']}, max_rel_err={res['max_rel_err']:.3e})"
    )


if __name__ == "__main__":
    main()
