"""Task V1A: Zero-Local-Import Independent SymPy & 120-Digit mpmath Cross-Check for Wave 29 Track W29-G.

Strictly zero local module imports (verified by AST inspection in test suite):
only Python stdlib, sympy, and mpmath are imported. Independently re-derives every
load-bearing algebraic and numerical result from Pillars 1-4 from raw first principles
and verifies max_rel_err <= 1e-9.
"""

from __future__ import annotations

import ast
import json
from pathlib import Path
from typing import Any

import mpmath as mp
import sympy as sp

HERE = Path(__file__).resolve().parent
RESULTS_DIR = HERE / "results"
OUT_PATH = RESULTS_DIR / "v1a_independent_crosscheck.json"

mp.mp.dps = 120


def _rel_err(a: mp.mpf, b: mp.mpf) -> float:
    denom = max(mp.fabs(b), mp.mpf("1e-300"))
    return float(mp.nstr(mp.fabs(a - b) / denom, 8))


def _check_zero_local_imports() -> int:
    tree = ast.parse(Path(__file__).read_text(encoding="utf-8"))
    allowed = {"__future__", "ast", "json", "pathlib", "typing", "mpmath", "sympy"}
    local_count = 0
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name.split(".")[0] not in allowed:
                    local_count += 1
        elif isinstance(node, ast.ImportFrom):
            mod = (node.module or "").split(".")[0]
            if mod not in allowed:
                local_count += 1
    assert local_count == 0, f"Found {local_count} disallowed/local imports"
    return local_count


def run_crosscheck() -> dict[str, Any]:
    local_imports = _check_zero_local_imports()

    p1 = json.loads((RESULTS_DIR / "p1_global_tadpole_sm.json").read_text(encoding="utf-8"))
    p2 = json.loads((RESULTS_DIR / "p2_kklt_vise_theorem.json").read_text(encoding="utf-8"))
    p3 = json.loads((RESULTS_DIR / "p3_non_antid3_uplift.json").read_text(encoding="utf-8"))
    p4 = json.loads((RESULTS_DIR / "p4_wave25_link1_audit.json").read_text(encoding="utf-8"))

    checks: list[dict[str, Any]] = []

    def record(cid: str, ref_val: mp.mpf, got_val: mp.mpf, tol: float = 1e-9) -> None:
        err = _rel_err(ref_val, got_val)
        checks.append({
            "check_id": cid,
            "independent_val": float(mp.nstr(ref_val, 14)),
            "pipeline_val": float(mp.nstr(got_val, 14)),
            "rel_err": err,
            "pass": bool(err <= tol),
        })

    # C01: Exact SymPy CQSV22 (11,491) Whitney brane total D3 charge = 6664
    D3, chiD = sp.symbols("D3 chiD", integer=True)
    c2D = chiD - D3
    chi4D = 64 * D3 + 4 * c2D
    q_wd7_a = sp.Rational(1, 12) * chi4D + 9 * D3
    q_wd7_b = sp.Rational(1, 3) * (43 * D3 + c2D)
    assert sp.simplify(q_wd7_a - q_wd7_b) == 0
    q_cqsv_tot = sp.Rational(988 + 20, 6) + sp.Rational(20, 3) + q_wd7_a.subs({D3: 440, chiD: 988})
    assert q_cqsv_tot == 6664
    record("C01_cqsv22_whitney_total_cov", mp.mpf(int(q_cqsv_tot)), mp.mpf(p1["whitney_backfire_exact"]["CQSV22_11_491_exact"]["Q_tot_Whitney_cov"]), 1e-12)

    # C02: Exact SymPy CQV20 (2,132) Whitney brane total D3 charge = 292
    q_cqv_tot = sp.Integer(1) + sp.Rational(75 + 3, 6) + sp.Rational(3, 3) + q_wd7_a.subs({D3: 18, chiD: 75})
    assert q_cqv_tot == 292
    record("C02_cqv20_whitney_total_cov", mp.mpf(int(q_cqv_tot)), mp.mpf(p1["whitney_backfire_exact"]["CQV20_2_132_exact"]["Q_tot_Whitney_cov"]), 1e-12)

    # C03: Exact SymPy CY4 Hodge-Euler identity & CQSV22 Whitney Tadpole Conjecture deficit
    h11_s, h21_s, h31_s = sp.symbols("h11 h21 h31", integer=True)
    chi_y4_expr = 6 * (8 + h11_s + h31_s - h21_s)
    q_y4_expr = chi_y4_expr / 24
    # CQSV22 lift: h11=32, h21=0, Q=3332 => solve for h31
    h31_cqsv = sp.solve(sp.Eq(q_y4_expr.subs({h11_s: 32, h21_s: 0}), 3332), h31_s)[0]
    assert h31_cqsv == 13288
    tc_def_13 = sp.Rational(1, 3) * h31_cqsv - 3332
    record("C03_cqsv22_tc_deficit_alpha_1_3", mp.mpf(int(tc_def_13.p)) / mp.mpf(int(tc_def_13.q)), mp.mpf(str(p1["whitney_backfire_exact"]["CQSV22_11_491_exact"]["TC_deficit_quot_alpha_1_3"])), 1e-7)

    # C04: Exact SymPy TW15 M_max & WANG20 X_4^{max h11} Euler = 1,820,448 & Q_O = 75,852
    assert chi_y4_expr.subs({h11_s: 252, h21_s: 0, h31_s: 303148}) == 1820448
    assert chi_y4_expr.subs({h11_s: 303148, h21_s: 0, h31_s: 252}) == 1820448
    assert chi_y4_expr.subs({h11_s: 2, h21_s: 0, h31_s: 3878}) == 23328
    mmax_row = [r for r in p1["global_ftheory_cy4s"] if r["id"] == "TW15_M_max_h31"][0]
    record("C04_tw15_mmax_QO_quot", mp.mpf(75852), mp.mpf(str(mmax_row["Q_O_quot"])), 1e-12)

    # C05: Exact CMMNS26 Ex. 1 ED3 string-frame divisor volume tau_{s,min}^{ED3} = (g_s/(2*pi)) * S_min
    tau_s_ex1 = (mp.mpf("0.2653") / (2 * mp.pi)) * mp.mpf("5.540")
    ex1_row = [r for r in p1["published_pfv_anchors"] if r["id"] == "CMMNS26_Ex1"][0]
    record("C05_cmmns26_ex1_tau_s_min_ED3", tau_s_ex1, mp.mpf(str(ex1_row["ed3_control"]["tau_s_min_ED3"])), 1e-8)

    # C06: Independent Lambert-W solution of CMP gravitino floor 2*m_{3/2}*ln(M_P/m_{3/2}) = 30 TeV
    # Let y = m_{3/2}/M_P => -y*ln(y) = m_mod/(2*M_P) => (-ln y)*e^{-(-ln y)} = ...
    # Actually let x = -ln(y) > 0 => x * e^{-x} = target/2 => (-x)*e^{-x} = -target/2 => x = -W_{-1}(-target/2)!
    M_P = mp.mpf("2435360000000000000")
    m_mod = mp.mpf("30000")
    x_sol = -mp.lambertw(-m_mod / (2 * M_P), k=-1)
    y_sol = mp.exp(-x_sol)
    m32_ind = y_sol * M_P
    V_AdS_ind = 3 * (y_sol ** 2)
    log10_Nreq_ind = mp.log10(V_AdS_ind / mp.mpf("1e-120"))
    record("C06_cmp_floor_m32_GeV_lambertw", m32_ind, mp.mpf(str(p2["cmp_universal_floor"]["m32_min_GeV"])), 1e-9)
    record("C07_cmp_floor_log10_Nvac_req", log10_Nreq_ind, mp.mpf(str(p2["cmp_universal_floor"]["log10_Nvac_req_cmp_floor"])), 1e-9)

    # C08: Independent Denef-Douglas log10((2*pi*252)^24 / 24!) at maximal-KS (491, 11)
    dd_491_11 = (24 * mp.log(2 * mp.pi * 252) - mp.log(mp.factorial(24))) / mp.log(10)
    ks491_row = [r for r in p2["small_h21_lambda_obs_obstruction"] if r["case_id"] == "KS_491_11_h21_11_full_QO_252"][0]
    record("C08_dd_ks_491_11_full_QO", dd_491_11, mp.mpf(str(ks491_row["denef_douglas_log10_Nvac"])), 1e-6)

    # C09: Independent Mazo-Odlyzko saddle point via mp.jtheta(3, 0, q) + mp.findroot at (b=24, Q=252)
    def sp_mo(u: mp.mpf) -> mp.mpf:
        q = mp.exp(-u / 2)
        h = mp.mpf("1e-30")
        dln = (mp.log(mp.jtheta(3, 0, mp.exp(-(u + h) / 2))) - mp.log(mp.jtheta(3, 0, mp.exp(-(u - h) / 2)))) / (2 * h)
        return -1 / u + mp.mpf(252) + mp.mpf(24) * dln

    u_star = mp.findroot(sp_mo, (mp.mpf("0.01"), mp.mpf("0.25")), solver="ridder")
    mo_491_11 = (-mp.log(u_star) + 252 * u_star + 24 * mp.log(mp.jtheta(3, 0, mp.exp(-u_star / 2)))) / mp.log(10)
    record("C09_mazo_odlyzko_ks_491_11_jtheta", mo_491_11, mp.mpf(str(ks491_row["mazo_odlyzko_b3_log10_Nvac"])), 1e-6)

    # C10: Independent Plauschinn Eq. (4.20) LCS flux bound at h21=40, c=1, gamma=1
    pl_40 = (mp.power(40, mp.mpf("0.5")) * mp.power(10, mp.mpf("-2.6")) * mp.power(40, mp.mpf("2.7"))) / 2
    h40_row = [r for r in p2["h21_phase_curve"] if r["h21"] == 40][0]
    record("C10_plauschinn_lcs_h21_40", pl_40, mp.mpf(str(h40_row["Q_Plauschinn_c1_g1"])), 1e-6)

    # C11: Independent SymPy verification of Pillar 3 T-brane rational identities (Junghans 2609.35985)
    a_sym = sp.Symbol("alpha", positive=True)
    cV0 = sp.Rational(10, 9) / (a_sym - 1)
    cm2 = sp.Rational(55, 36) / (sp.Rational(9, 8) - a_sym)
    a_opt = sp.solve(sp.Eq(cV0, cm2), a_sym)[0]
    assert a_opt == sp.Rational(20, 19)
    assert cV0.subs(a_sym, a_opt) == sp.Rational(190, 9)
    ratio_tbrane = sp.Rational(2, 27) / (1 - sp.Rational(8, 9) * a_opt)
    assert ratio_tbrane == sp.Rational(38, 33)
    V_tbrane_min = mp.mpf(38) / 33 * ((m_mod / M_P) ** 2)
    record("C11_tbrane_cmp_log10_Nvac_req", mp.log10(V_tbrane_min / mp.mpf("1e-120")), mp.mpf(str(p3["lvs_and_tbrane_cmp_lambda_obs_floor"]["log10_Nvac_req_tbrane_dS_cmp"])), 1e-7)

    # C12: Independent T-brane string-frame volume bound V_s & lambda_W at N_c=6, N_D7=2, |Q_3|=360
    xi_h = (200 * mp.zeta(3)) / (2 * (2 * mp.pi) ** 3)
    a_s6 = (2 * mp.pi) / 6
    Vs6 = 729 * (mp.pi ** 3) * (mp.mpf(20) / 19) ** 3 * xi_h / (2 * (a_s6 ** 3) * (mp.mpf(2) ** 3))
    lam6 = (mp.power(3, mp.mpf(2) / 3) * 190 / 9) * a_s6 * mp.power(xi_h, mp.mpf(1) / 3) * 360 / mp.power(Vs6, mp.mpf(2) / 3)
    tb6 = [r for r in p3["tbrane_junghans_2609_35985_audit"]["representative_benchmarks"] if r["N_c"] == 6 and r["abs_Q3_cov"] == 360.0][0]
    record("C12_tbrane_Nc6_Vs_bound", Vs6, mp.mpf(str(tb6["V_s_upper_bound"])), 1e-8)
    record("C13_tbrane_Nc6_lambdaW_Q360", lam6, mp.mpf(str(tb6["lambda_W"])), 1e-8)

    # C14: Independent HLSS Eq. (5.67) KKLT control log10_Nvac at V_E=1e5, C=10
    W0_hlss = mp.mpf(10) / mp.power(mp.mpf(100000), mp.mpf(2) / 3)
    V_hlss = (3 * mp.mpf("0.10") / (4 * mp.pi)) * (W0_hlss ** 2) / (mp.mpf(100000) ** 2)
    hlss_row = [r for r in p3["fterm_hlss_2512_17995_kklt_audit"] if r["control_factor_C"] == 10.0 and r["V_E"] == 100000][0]
    record("C14_hlss_kklt_VE1e5_C10", mp.log10(V_hlss / mp.mpf("1e-120")), mp.mpf(str(hlss_row["log10_Nvac_req_Lambda_obs"])), 1e-7)

    # C15: Independent Wave 25 A1c pure_g2_sharp margin on audited SM electron benchmark
    m_e = mp.mpf("0.51099895e-3")
    H0 = mp.mpf("1.43692352e-42")
    g2_e = mp.mpf("190910932.74867544")
    c1_g2 = mp.mpf(3243) / 125
    c0_g2 = -mp.mpf(40386049) / 1008000
    margin_g2 = g2_e * (m_e ** 2) * (M_P ** 2) + (c1_g2 * mp.log(m_e / H0) - c0_g2)
    record("C15_wave25_a1c_pure_g2_margin", margin_g2, mp.mpf(str(p4["live_wave25_a1c_calibration"]["sm_positive_pure_g2_margin"])), 1e-8)

    # C16: Independent CY4 master inequality check at h31=100, alpha=1/2, Q_th=102, Q_sm=3
    h11_min_ind = (4 * mp.mpf("0.5") - 1) * 100 + 4 * (102 + 3) - 8
    r100 = [r for r in p2["cy4_master_inequality_table"] if r["h31_Y4"] == 100][0]
    record("C16_cy4_master_h31_100_alpha_half", h11_min_ind, mp.mpf(str(r100["modW0_ncf2_Qth102_Qsm3"]["alpha_1_2"]["h11_Y4_min_required"])), 1e-12)

    all_pass = all(c["pass"] for c in checks)
    max_rel = max(c["rel_err"] for c in checks)
    assert all_pass, f"Cross-check failed: {[c for c in checks if not c['pass']]}"
    assert max_rel <= 1e-9, f"max_rel_err {max_rel} exceeds frozen gate threshold 1e-9"

    payload = {
        "task_id": "V1A_independent_crosscheck",
        "grade": "PASS",
        "local_imports_count": local_imports,
        "checks_passed": sum(1 for c in checks if c["pass"]),
        "checks_total": len(checks),
        "max_rel_err": max_rel,
        "checks": checks,
    }
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return payload


if __name__ == "__main__":
    res = run_crosscheck()
    print(f"V1A crosscheck grade={res['grade']} passed={res['checks_passed']}/{res['checks_total']} max_rel_err={res['max_rel_err']:.2e}")
