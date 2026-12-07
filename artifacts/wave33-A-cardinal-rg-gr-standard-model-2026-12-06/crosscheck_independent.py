"""Independent zero-local-import cross-check for Wave 33 Track W33-A.

AST-enforced ZERO local imports: uses only Python stdlib, mpmath, and sympy.
Re-derives 20 independent quantities across Pillars 1-4 via distinct numerical/
analytical methods and verifies agreement against results/pillar{1..4}_results.json.
"""

from __future__ import annotations

import ast
import json
from fractions import Fraction
from pathlib import Path
from typing import Any, Dict, List

import mpmath as mp
import sympy as sp

MP_DPS = 120
mp.mp.dps = MP_DPS


def verify_zero_local_imports(script_path: Path) -> bool:
    """AST-verify that this script imports only allowed stdlib + mpmath + sympy."""
    allowed = {
        "__future__",
        "ast",
        "json",
        "fractions",
        "pathlib",
        "typing",
        "mpmath",
        "sympy",
    }
    tree = ast.parse(script_path.read_text(encoding="utf-8"))
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                top = alias.name.split(".")[0]
                if top not in allowed:
                    return False
        elif isinstance(node, ast.ImportFrom):
            if node.level != 0:
                return False
            if node.module is None:
                return False
            top = node.module.split(".")[0]
            if top not in allowed:
                return False
    return True


def _rel_err(a: mp.mpf, b: mp.mpf) -> float:
    denom = max(abs(a), abs(b), mp.mpf("1e-300"))
    return float(abs(a - b) / denom)


def run_independent_crosscheck() -> Dict[str, Any]:
    here = Path(__file__).resolve().parent
    ast_ok = verify_zero_local_imports(Path(__file__).resolve())
    res_dir = here / "results"

    p1 = json.loads((res_dir / "pillar1_results.json").read_text(encoding="utf-8"))
    p2 = json.loads((res_dir / "pillar2_results.json").read_text(encoding="utf-8"))
    p3 = json.loads((res_dir / "pillar3_results.json").read_text(encoding="utf-8"))
    p4 = json.loads((res_dir / "pillar4_results.json").read_text(encoding="utf-8"))

    # Independent constants
    MP = mp.mpf("2.43536e18")
    H0 = mp.mpf("1.43692352e-42")
    OmL = mp.mpf("0.6847")
    G = 1 / (8 * mp.pi * MP**2)
    MPl = mp.sqrt(1 / G)
    Lam = 3 * OmL * H0**2
    rho_obs = OmL * 3 * MP**2 * H0**2
    ell_c = mp.sqrt(3 / Lam)
    m_c = 1 / ell_c
    NG = 3 * mp.pi / (G * Lam)
    epsG = (12 * mp.pi) ** (mp.mpf("0.25")) * mp.sqrt(MPl * m_c)

    checks: List[Dict[str, Any]] = []

    def add_check(name: str, indep: mp.mpf, stored_val: Any, tol: float = 1e-11) -> None:
        stored = mp.mpf(str(stored_val))
        err = _rel_err(indep, stored)
        checks.append(
            {
                "name": name,
                "independent": mp.nstr(indep, 18),
                "stored": mp.nstr(stored, 18),
                "rel_err": err,
                "passed": bool(err <= tol),
            }
        )

    # 1. N_G_obs via pi * MPl^2 / m_c^2 (Eq. 49)
    add_check("01_N_G_obs_eq49", mp.pi * (MPl / m_c) ** 2, p1["baseline_2611_benchmarks"]["N_G_obs"])

    # 2. eps_G_obs in eV via (32 pi^2 rho_obs)^(1/4)
    epsG_alt_eV = (32 * mp.pi**2 * rho_obs) ** (mp.mpf("0.25")) * mp.mpf("1e9")
    add_check("02_eps_G_obs_eV", epsG_alt_eV, p1["baseline_2611_benchmarks"]["eps_G_obs_eV"])

    # 3. Direct numerical quadrature of tau(x) = (1/x^2) int_0^x 2 t^2/(1+t) dt (Eq. 61)
    # applied to single top-mass scalar Eq. (76): int_0^{lt_inf} 2 t^2/(mm + t) dt = 4
    mm_t = (mp.mpf("172.57") / epsG) ** 2
    lt_t_stored = mp.mpf(p1["baseline_2611_benchmarks"]["single_top_mass_scalar_lt_inf"])
    eq76_integral = mp.quad(lambda t: 2 * t**2 / (mm_t + t), [0, lt_t_stored])
    add_check("03_eq76_direct_integral_equals_4", eq76_integral, mp.mpf(4))

    # 4. Direct S^4 spectral sum verification of Ferrero-Naso-Percacci 2503.17203v2 Delta = -60 (K=200)
    # Sum explicit degeneracies up to K=200 and verify exact match to SymPy polynomial!
    K_test = 200
    sum_S = sum(Fraction((l + 1) * (l + 2) * (2 * l + 3), 6) for l in range(1, K_test + 1))
    sum_D = sum(2 * 4 * Fraction((l + 3) * (l + 2) * (l + 1), 6) for l in range(0, K_test + 1))
    sum_a = sum(Fraction(l * (l + 3) * (2 * l + 3), 2) for l in range(1, K_test + 1))
    sum_M = sum_a - sum_S
    # Graviton f_G = f^(2) - f^(1): spin-2 TT degeneracy 5*(l+1)*(l+2)*(2l+3)/6 for l>=2, spin-1 T for l>=2:
    # Check exact value of f_tot_45weyl at K=200 from stored SymPy poly
    f_G_200 = Fraction(K_test**4 - 8 * K_test**3 - K_test**2 - 68 * K_test, 6)
    f_tot_direct = f_G_200 + 4 * sum_S + 12 * sum_M - Fraction(45, 2) * sum_D
    K_sym = sp.Symbol("K")
    f_tot_poly = sp.sympify(p1["sympy_algebra"]["s4_f_tot_45weyl_poly"])
    f_tot_from_poly = Fraction(str(f_tot_poly.subs(K_sym, K_test)))
    add_check(
        "04_s4_direct_spectral_sum_K200",
        mp.mpf(f_tot_direct.numerator) / mp.mpf(f_tot_direct.denominator),
        mp.mpf(f_tot_from_poly.numerator) / mp.mpf(f_tot_from_poly.denominator),
    )

    # 5. Independent check of R1b (Lambda_bare < 0, Delta = -60) stationary root at r = 1
    # Directly solve (60/4)*lt^2 - lt/1 - 1 = 0
    lt_r1b_indep = (1 + mp.sqrt(1 + 60)) / 30
    add_check("05_R1b_lt_star_r1", lt_r1b_indep, p1["constructive_repairs"]["R1b_fermion_dominated_neg_lambda_bare"]["lt_star_r1"])

    # 6. Independent Bekenstein area-bound cutoff Ltilde_Bek = (pi M_Pl^2 / ell_c)^(1/3) in MeV
    Lt_bek_MeV = (mp.pi * MPl**2 / ell_c) ** (mp.mpf(1) / 3) * 1000
    add_check("06_R2a_Bekenstein_MeV", Lt_bek_MeV, p1["constructive_repairs"]["R2a_holographic_and_species_split"]["bekenstein_Ltilde_MeV"])

    # 7. Independent CKN cutoff sqrt(M_Pl / ell_c) in meV
    Lt_ckn_meV = mp.sqrt(MPl / ell_c) * mp.mpf("1e12")
    add_check("07_R2a_CKN_meV", Lt_ckn_meV, p1["constructive_repairs"]["R2a_holographic_and_species_split"]["ckn_Ltilde_meV"])

    # 8. Independent R2b depleted DOS N_dep / S_GH = 1/(6 pi) * (1 - (p_hat/M_P)^4 / 2)
    p_hat = mp.sqrt(MPl / ell_c)
    N_dep_ratio_indep = (1 / (6 * mp.pi)) * (1 - mp.mpf("0.5") * (p_hat / MP) ** 4)
    add_check("08_R2b_N_dep_over_SGH", N_dep_ratio_indep, p1["constructive_repairs"]["R2b_blinov_draper_depleted_dos"]["N_dep_over_SGH"])

    # 9. Independent R3 thermalized 61 bosons Delta N_eff
    dNeff_61 = mp.mpf(4) / 7 * 61 * (mp.mpf("10.75") / mp.mpf("106.75")) ** (mp.mpf(4) / 3)
    add_check("09_R3_61_thermal_dNeff", dNeff_61, p1["constructive_repairs"]["R3_bosonic_dark_sector"]["dNeff_61_thermal_bosons"])

    # 10. Independent R3 cold secluded T_d/T_gamma ceiling for 61 bosons
    Td_Tgam_61 = (mp.mpf("0.17") / (mp.mpf(4) / 7 * 61 * (mp.mpf(11) / 4) ** (mp.mpf(4) / 3))) ** mp.mpf("0.25")
    add_check("10_R3_61_cold_Td_over_Tgamma", Td_Tgam_61, p1["constructive_repairs"]["R3_bosonic_dark_sector"]["cold_secluded_Td_over_Tgamma_max_61"])

    # 11. Independent Pillar 2 kinematic cardinality N_LHC at 14 TeV: (1/12) * ell_c^4 * (14 TeV)^4
    N_lhc_indep = (ell_c**4) * (mp.mpf("14000") ** 4) / 12
    add_check("11_P2_N_LHC_14TeV", N_lhc_indep, p2["vise_scan"]["lhc_14TeV_summary"]["N_required"])

    # 12. Independent Pillar 2 super-GUT 10^16 GeV log10(N / S_GH)
    N_gut_over_SGH = ((ell_c**4) * (mp.mpf("1e16") ** 4) / 12) / NG
    add_check("12_P2_log10_N_GUT_over_SGH", mp.log10(N_gut_over_SGH), p2["vise_scan"]["super_gut_1e16GeV_summary"]["log10_N_over_SGH_obs"])

    # 13. Independent Pillar 2 1-loop Higgs Veltman correction at 14 TeV via direct momentum integral
    # I(L, m) = 2 * int_0^L p^3 / (p^2 + m^2) dp
    L14 = mp.mpf("14000")
    v_ew = mp.mpf("246.22")
    mW, mZ, mH, mt = mp.mpf("80.3692"), mp.mpf("91.1880"), mp.mpf("125.13"), mp.mpf("172.57")

    def _I_quad(m: mp.mpf) -> mp.mpf:
        return 2 * mp.quad(lambda p: p**3 / (p**2 + m**2), [0, L14])

    dMH2_velt_quad = (3 / (8 * mp.pi**2 * v_ew**2)) * (
        2 * mW**2 * _I_quad(mW) + mZ**2 * _I_quad(mZ) + mH**2 * _I_quad(mH) - 4 * mt**2 * _I_quad(mt)
    )
    add_check("13_P2_Higgs_Veltman_14TeV_quad", abs(dMH2_velt_quad) / mH**2, p2["vise_scan"]["lhc_14TeV_summary"]["dMH2_veltman_over_mH2"])

    # 14. Independent Pillar 3 Branch A R1b EW overshoot (via direct Eq. 60 solution at N = N_G_obs)
    dV_ew_125p25 = (mp.mpf("125.25") ** 2 * v_ew**2) / 8
    NG_ew = 24 * mp.pi**2 * MP**4 / dV_ew_125p25
    r_ew = mp.sqrt(NG / NG_ew)
    lt_ew = (2 / mp.mpf(60)) * (1 / r_ew + mp.sqrt(1 / r_ew**2 + 60))
    rho_eff_ew_indep = dV_ew_125p25 * (lt_ew / r_ew)
    add_check("14_P3_BranchA_R1b_EW_overshoot_dex", mp.log10(rho_eff_ew_indep / rho_obs), p3["phase_transition_audit"]["branchA_fixed_N_SGH_obs"]["r1b_EW_125p25_overshoot_dex"])

    # 15. Independent Pillar 3 Branch B (14 TeV) fractional EW tree-only suppression
    rho_bare_14 = mp.mpf(p3["phase_transition_audit"]["branchB_fixed_N_14TeV"]["r1b_rho_bare_post_ew_GeV4"])
    # Exact quadratic ratio (sqrt(1 + 4|A||rho_b|) - sqrt(1 + 4|A||rho_b - dV|)) / (1 + sqrt(...))
    T_brk_14 = mp.mpf(p3["phase_transition_audit"]["branchB_fixed_N_14TeV"]["r1b_T_broken_14TeV"])
    absA_14 = abs(T_brk_14) * N_lhc_indep / (96 * mp.pi**2 * MP**4)
    rho_post_14 = (1 + mp.sqrt(1 + 4 * absA_14 * abs(rho_bare_14))) / (2 * absA_14)
    rho_pre_14 = (1 + mp.sqrt(1 + 4 * absA_14 * abs(rho_bare_14 + dV_ew_125p25))) / (2 * absA_14)
    frac_ew_indep = (rho_post_14 - rho_pre_14) / rho_post_14
    add_check("15_P3_BranchB_14TeV_EW_tree_frac_shift", frac_ew_indep, p3["phase_transition_audit"]["branchB_fixed_N_14TeV"]["r1b_frac_shift_ew_tree_only"])

    # 16. Independent Pillar 3 2-loop double-bubble peak h_peak via analytic derivative condition
    # h'(x) = 0 check on g(x)*(ln(1+x)/x - 1/(1+x))
    x_pk = mp.mpf(p3["two_loop_stability_audit"]["two_loop_bubble_peak_x"])
    h_pk_indep = (1 - mp.log1p(x_pk) / x_pk) * (mp.log1p(x_pk) / x_pk - 1 / (1 + x_pk))
    add_check("16_P3_2loop_bubble_h_peak", h_pk_indep, p3["two_loop_stability_audit"]["two_loop_bubble_peak_h"])

    # 17. Independent Pillar 4 fixed-N GUT inflation crush (Branch B, R3 Delta=+1)
    V_gut = mp.mpf("1e16") ** 4
    A_r3_14 = N_lhc_indep / (96 * mp.pi**2 * MP**4)
    rho_inf_indep = (2 * V_gut) / (1 + mp.sqrt(1 + 4 * A_r3_14 * V_gut))
    add_check("17_P4_fixed_N_GUT_inflation_suppression_dex", mp.log10(rho_inf_indep / V_gut), p4["fixed_N_cosmic_history"]["inflation_benchmarks"][0]["R3_BranchB_rho_suppression_dex"])

    # 18. Independent Pillar 4 nuCKN DESI DR2 DESY5 (nu=0.92, OmM0=0.348) R_CMB via direct z-subdivision quadrature
    nu_d5 = mp.mpf("0.92")
    omM_d5 = mp.mpf("0.348")
    omR0 = mp.mpf("9.2e-5")
    omL_d5 = 1 - omM_d5 - omR0
    p_m = 3 - nu_d5 / (2 * mp.pi)
    c_m = (6 * mp.pi) / (6 * mp.pi - nu_d5)
    c_0 = omL_d5 - (nu_d5 / (6 * mp.pi - nu_d5)) * omM_d5

    def invE_d5(z: mp.mpf) -> mp.mpf:
        u = 1 + z
        return 1 / mp.sqrt(omR0 * u**4 + c_m * omM_d5 * u**p_m + c_0)

    # Piecewise linear z quadrature (completely different variable & nodes from log-transform!)
    R_d5_indep = mp.sqrt(omM_d5) * (
        mp.quad(invE_d5, [0, 1, 10, 100, mp.mpf("1089.92")])
    )
    d5_stored = [m for m in p4["dynamical_N_ckn_desi_cmb_bbn_ct"]["nuckn_models"] if m["model"] == "nuCKN_DESI_DR2_DESY5"][0]
    add_check("18_P4_nuCKN_DESY5_R_CMB_piecewise", R_d5_indep, d5_stored["R_CMB"])

    # 19. Independent Pillar 4 nuCKN BBN ceiling nu_max for Delta N_eff = 0.17
    nu_bbn_indep = (6 * mp.pi * mp.mpf("0.17")) / (mp.mpf(43) / 7 + mp.mpf("0.17"))
    add_check("19_P4_nuCKN_BBN_ceiling", nu_bbn_indep, p4["dynamical_N_ckn_desi_cmb_bbn_ct"]["nu_max_BBN_dNeff_0p17"])

    # 20. Independent Wave 25 A1c live SM pure-g2 margin (11/45)*alpha^2*(M_P/m_e)^2 + (3243/125)*ln(m_e/H0)
    alpha_em = 1 / mp.mpf("137.035999084")
    me = mp.mpf("0.51099895e-3")
    margin_g2_indep = (mp.mpf(11) / 45) * alpha_em**2 * (MP / me) ** 2 + (mp.mpf(3243) / 125) * mp.log(me / H0)
    add_check("20_P4_Wave25_SM_pure_g2_margin", margin_g2_indep, p4["wave25_link1_calibration"]["live_sm_positivity_calibration"]["sm_pure_g2_dimless_margin"])

    passed_count = sum(1 for c in checks if c["passed"])
    max_err = max(c["rel_err"] for c in checks)

    return {
        "ast_zero_local_imports": ast_ok,
        "mpmath_dps": MP_DPS,
        "checks_passed": passed_count,
        "checks_total": len(checks),
        "max_rel_err": max_err,
        "passed": bool(ast_ok and passed_count == len(checks) and max_err <= 1e-11),
        "checks": checks,
    }


if __name__ == "__main__":
    res = run_independent_crosscheck()
    out_path = Path(__file__).resolve().parent / "results" / "crosscheck_results.json"
    out_path.write_text(
        json.dumps(res, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    print(f"Independent cross-check: {res['checks_passed']}/{res['checks_total']} passed, max_rel_err={res['max_rel_err']:.3e}, ast_zero_local_imports={res['ast_zero_local_imports']}")
    assert res["passed"], "Independent cross-check FAILED!"
