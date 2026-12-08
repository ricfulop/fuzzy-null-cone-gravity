"""Independent zero-local-import cross-checker for Wave 38 Track W38-B.

AST-verified to import ONLY Python standard library modules (no local track imports,
no mpmath, no numpy, no scipy). Recomputes core physical and audited Wave 25
identities independently from first principles and compares against saved JSON results.
"""
from __future__ import annotations

import ast
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
import sys
from typing import Any

TRACK_DIR = Path(__file__).resolve().parent
REPO_ROOT = TRACK_DIR.parents[1]
RESULTS_DIR = TRACK_DIR / "results"


def verify_own_zero_local_imports() -> dict[str, Any]:
    """Parse this file's AST and certify that only stdlib modules are imported."""
    src = Path(__file__).read_text(encoding="utf-8")
    tree = ast.parse(src)
    imported: list[str] = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                imported.append(alias.name.split(".")[0])
        elif isinstance(node, ast.ImportFrom):
            if node.level != 0:
                raise AssertionError("Relative import forbidden in crosscheck_independent.py")
            if node.module:
                imported.append(node.module.split(".")[0])
    stdlib = set(sys.stdlib_module_names)
    non_stdlib = sorted(set(imported) - stdlib)
    if non_stdlib:
        raise AssertionError(f"Non-stdlib imports detected: {non_stdlib}")
    return {
        "imports_detected": sorted(set(imported)),
        "non_stdlib_imports": non_stdlib,
        "zero_local_imports_verified": len(non_stdlib) == 0,
    }


def _rel_err(a: float, b: float) -> float:
    denom = max(abs(a), abs(b), 1e-300)
    return abs(a - b) / denom


def run_independent_crosscheck() -> dict[str, Any]:
    """Recompute key quantities across Pillars 1-4 using pure Python stdlib and cross-check JSONs."""
    ast_audit = verify_own_zero_local_imports()

    p1 = json.loads((RESULTS_DIR / "p1_results.json").read_text(encoding="utf-8"))
    p2 = json.loads((RESULTS_DIR / "p2_results.json").read_text(encoding="utf-8"))
    p3 = json.loads((RESULTS_DIR / "p3_results.json").read_text(encoding="utf-8"))
    p4 = json.loads((RESULTS_DIR / "p4_results.json").read_text(encoding="utf-8"))

    checks: dict[str, dict[str, Any]] = {}

    def record(name: str, ok: bool, detail: Any) -> None:
        checks[name] = {"passed": bool(ok), "detail": detail}

    # --- Pillar 1 independent checks ---
    # 1a. Barvinsky-Kurov-Sibiryakov theta_1 and k_I, k_II from exact formula -3*(2*u_s - 3)/(40*pi^2*u_s)
    uA, bGA = 21.60, -0.1936
    uB, bGB = 440.4, 0.05822
    thA = -3.0 * (2.0 * uA - 3.0) / (40.0 * math.pi * math.pi * uA)
    thB = -3.0 * (2.0 * uB - 3.0) / (40.0 * math.pi * math.pi * uB)
    kI = bGA / (-thA)
    kII = bGB / (-thB)
    err_thA = _rel_err(thA, p1["projectable"]["barvinsky_fpA_verification"]["theta_1_computed"])
    err_kI = _rel_err(kI, p1["projectable"]["barvinsky_fpA_verification"]["k_I_computed"])
    err_thB = _rel_err(thB, p1["projectable"]["barvinsky_fpB_verification"]["theta_1_computed"])
    err_kII = _rel_err(kII, p1["projectable"]["barvinsky_fpB_verification"]["k_II_computed"])
    record(
        "p1_bks_fpA_fpB_exponents",
        max(err_thA, err_kI, err_thB, err_kII) < 1e-12,
        {"err_thA": err_thA, "err_kI": err_kI, "err_thB": err_thB, "err_kII": err_kII},
    )

    # 1b. Khronometric apex M_sc at beta=0, alpha=2.5e-5, gamma=alpha/(1-2*alpha), c_S=1
    mP = 2.435323e18
    a_apex = 2.5e-5
    g_apex = a_apex / (1.0 - 2.0 * a_apex)
    cS2_apex = (2.0 - a_apex) * g_apex / (a_apex * (2.0 + 3.0 * g_apex))
    m_ae = mP / math.sqrt(1.0 - 0.5 * a_apex)
    msc_apex = math.sqrt(a_apex) * m_ae * (cS2_apex ** (-0.25))
    err_msc = _rel_err(msc_apex, p1["khronometric"]["global_max_M_sc_post_gw170817_GeV"])
    record(
        "p1_khronometric_apex_Msc_and_Crab_exclusion",
        err_msc < 1e-12 and abs(cS2_apex - 1.0) < 1e-15 and msc_apex < 2.0e16,
        {"msc_apex_GeV": msc_apex, "cS2_apex": cS2_apex, "rel_err": err_msc},
    )

    # 1c. Exact rational BBN ceiling 2/21 and alpha=2*beta M_sc
    beta_pos = 1.4e-15
    a_zppn = 2.0 * beta_pos
    msc_zppn = math.sqrt(a_zppn) * (mP / math.sqrt(1.0 - 0.5 * a_zppn))
    err_zppn = _rel_err(msc_zppn, p1["khronometric"]["global_max_M_sc_alpha_eq_2beta_GeV"])
    record(
        "p1_zero_ppn_alpha_eq_2beta_Msc",
        err_zppn < 1e-6 and msc_zppn < 2.0e11,
        {"msc_zppn_GeV": msc_zppn, "rel_err": err_zppn},
    )

    # --- Pillar 2 independent checks ---
    # 2a. Shift-vector quadratic percolation constants & optimistic M_* ceiling for 10^-23
    ps_quad = -1.0 / (24.0 * math.pi * math.pi)
    coates_quad = 1.0 / (4.0 * math.pi * math.pi)
    err_ps = _rel_err(ps_quad, p2["radiative_percolation"]["nonproj_quad_div_at_MP_1010_5249"])
    err_coates = _rel_err(coates_quad, p2["radiative_percolation"]["proj_quad_div_at_MP_1805_10299"])
    # Independently solve (1/(24*pi^2))*x*ln(1/x) = 1e-23 via bisection
    pref = 1.0 / (24.0 * math.pi * math.pi)
    lo, hi = -100.0, -2.0
    for _ in range(120):
        mid = 0.5 * (lo + hi)
        val = math.log(pref) + mid + math.log(-mid) - math.log(1e-23)
        if val < 0:
            lo = mid
        else:
            hi = mid
    mstar_q23 = mP * math.exp(0.25 * (lo + hi))
    err_mstar = _rel_err(
        mstar_q23,
        p2["radiative_percolation"]["optimistic_log_suppressed_M_star_ceilings"]["sme_qgamma_1e_23"][
            "M_star_max_PS_eq59_log_GeV"
        ],
    )
    record(
        "p2_percolation_and_optimistic_Mstar_q23",
        max(err_ps, err_coates, err_mstar) < 1e-12,
        {"err_ps": err_ps, "err_coates": err_coates, "err_mstar": err_mstar, "mstar_q23_GeV": mstar_q23},
    )

    # 2b. Pure 6-flavor QCD exact analytic speed-RG ratio (alpha_s(M_P)/alpha_s(m_Z))^(68/63)
    # 1-loop QCD: 1/alpha_s(M_P) = 1/alpha_s(m_Z) + (7/(2*pi))*ln(M_P/m_Z)
    mZ = 91.1876
    alpha_s_mz = (1.2177**2) / (4.0 * math.pi)
    inv_as_mp = (1.0 / alpha_s_mz) + (7.0 / (2.0 * math.pi)) * math.log(mP / mZ)
    alpha_s_mp = 1.0 / inv_as_mp
    qcd_ratio_indep = (alpha_s_mp / alpha_s_mz) ** (68.0 / 63.0)
    err_qcd = _rel_err(
        qcd_ratio_indep,
        p2["sm48_speed_rg"]["rg_runs"]["M_UV_MP_2p44e18_GeV"]["pure_qcd_analytic_ratio_68_63"],
    )
    # Also check uninvited-guest instability timescale at submm extreme low alpha
    hbar_gev_s = 6.582119569e-25
    t_ins_submm = hbar_gev_s / (math.pi * 1e-12 * math.sqrt(1e-15))
    err_tins = _rel_err(
        t_ins_submm,
        p2["radiative_percolation"]["uninvited_guest_1604_04215"]["benchmarks"][0]["t_instability_s"],
    )
    record(
        "p2_qcd_speed_rg_and_uninvited_guest_timescale",
        err_qcd < 1e-10 and err_tins < 1e-12,
        {"qcd_ratio_indep": qcd_ratio_indep, "err_qcd": err_qcd, "err_tins": err_tins},
    )

    # --- Pillar 3 independent checks ---
    # 3a. Exact 48-Weyl SM anomaly sums and str[a_0]
    reps = [(3, 2, Fraction(1, 6)), (3, 1, Fraction(-2, 3)), (3, 1, Fraction(1, 3)), (1, 2, Fraction(-1, 2)), (1, 1, Fraction(1, 1)), (1, 1, Fraction(0, 1))]
    nW = 3 * sum(c * w for c, w, _ in reps)
    trY = 3 * sum(c * w * y for c, w, y in reps)
    trY3 = 3 * sum(c * w * (y**3) for c, w, y in reps)
    str_hl = (4 + 2 * 12 + 3) - 2 * nW
    record(
        "p3_sm48_anomalies_and_str_a0_HL",
        nW == 48 and trY == 0 and trY3 == 0 and str_hl == -65 and p3["vacuum_energy_cc_vise"]["supertrace_a0"]["str_a0_SM48_plus_HL"] == -65,
        {"nW": nW, "trY": str(trY), "trY3": str(trY3), "str_a0_HL": str_hl},
    )

    # 3b. Exact z=3 vacuum-energy closed-form ratio at Lambda/M_* = 1000 & EW/QCD dex
    X = 1000.0
    J_exact = ((1.0 + X**4) ** 1.5 - 1.0) / 6.0
    ratio_1000 = J_exact / (X**4 / 4.0)
    row_1000 = next(
        r for r in p3["vacuum_energy_cc_vise"]["vacuum_energy_scaling_table"] if abs(r["Lambda_over_Mstar"] - 1000.0) < 1e-9
    )
    err_vac = _rel_err(ratio_1000, row_1000["ratio_rho_vac_exact_to_z1"])
    dV_ew = 0.125 * (125.25**2) * (246.22**2)
    ew_dex = math.log10(dV_ew / 2.546e-47)
    qcd_dex = math.log10(1.6e-3 / 2.546e-47)
    err_ew = _rel_err(ew_dex, p3["vacuum_energy_cc_vise"]["ir_phase_transition_cc_vise"]["ew_overshoot_dex"])
    err_qcd_cc = _rel_err(qcd_dex, p3["vacuum_energy_cc_vise"]["ir_phase_transition_cc_vise"]["qcd_overshoot_dex"])
    # Group velocity at k = 10 M_*
    vg10 = (1.0 + 3.0 * (100.0**2)) / math.sqrt(1.0 + 100.0**2)
    err_vg10 = _rel_err(vg10, p3["a5_dispersion_audit"]["v_group_at_k_eq_10Mstar"])
    record(
        "p3_vac_energy_ew_qcd_dex_and_vg10",
        max(err_vac, err_ew, err_qcd_cc, err_vg10) < 1e-12,
        {"err_vac": err_vac, "err_ew": err_ew, "err_qcd_cc": err_qcd_cc, "err_vg10": err_vg10},
    )

    # --- Pillar 4 independent Wave 25 SHA-256 & Fraction check ---
    gate = json.loads((TRACK_DIR / "design_gate.json").read_text(encoding="utf-8"))
    pinned = gate["pillars"]["P4_wave25_link1_floor_crosscheck_and_lean"]["pinned_wave25_files"]
    w25_sha_ok = True
    for key, spec in pinned.items():
        actual = hashlib.sha256((REPO_ROOT / spec["path"]).read_bytes()).hexdigest()
        if actual != spec["sha256"]:
            w25_sha_ok = False
    c3_raw = json.loads((REPO_ROOT / pinned["A5_c3"]["path"]).read_text(encoding="utf-8"))
    s4_raw = json.loads((REPO_ROOT / pinned["A2d_s4"]["path"]).read_text(encoding="utf-8"))
    c4_raw = json.loads((REPO_ROOT / pinned["A5_c4"]["path"]).read_text(encoding="utf-8"))
    w25_frac_ok = (
        Fraction(c3_raw["common_M_primary_GeV"]) == Fraction(s4_raw["common_M_primary_GeV"])
        and Fraction(c4_raw["pumice_counterexample_det"]) == Fraction(-95, 256)
        and Fraction(c4_raw["pumice_3x3_counterexample_det"]) == Fraction(-49, 32)
        and c4_raw["erratum60_status"]["link1_global_verdict"] == "LINK1-CONDITIONAL"
        and c4_raw["erratum60_status"]["link1_full_pass_granted"] is False
    )
    record(
        "p4_wave25_independent_sha256_and_fractions",
        w25_sha_ok and w25_frac_ok and p4["wave25_replay"]["wave25_all_5_sha256_and_fractions_verified"],
        {"w25_sha_ok": w25_sha_ok, "w25_frac_ok": w25_frac_ok},
    )

    all_passed = ast_audit["zero_local_imports_verified"] and all(c["passed"] for c in checks.values())
    return {
        "ast_import_audit": ast_audit,
        "checks": checks,
        "checks_passed": sum(1 for c in checks.values() if c["passed"]),
        "checks_total": len(checks),
        "crosscheck_zero_local_imports_and_pass": all_passed,
    }


if __name__ == "__main__":
    out = run_independent_crosscheck()
    print(json.dumps(out, indent=2, sort_keys=True, allow_nan=False))
    if not out["crosscheck_zero_local_imports_and_pass"]:
        sys.exit(1)
