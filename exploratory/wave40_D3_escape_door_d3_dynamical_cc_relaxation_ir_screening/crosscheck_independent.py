"""Independent AST-verified zero-local-import cross-checker for Wave 40 Track W40-D3.

Imports ONLY Python standard library modules plus mpmath (dps = 90).
Independently recomputes all key ratios, timescales, e-fold budgets, bounce actions,
SOL/GKR ceilings, Weinberg/Cassini/Lee-2020/chameleon bounds, and Wave 25 Link-1
SHA-256 and exact Fraction replays without importing any local module.
"""

from __future__ import annotations

import ast
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path
from typing import Any

import mpmath as mp

ALLOWED_TOP_LEVEL_IMPORTS = frozenset(
    {
        "__future__",
        "ast",
        "fractions",
        "hashlib",
        "json",
        "mpmath",
        "pathlib",
        "sys",
        "typing",
    }
)


def verify_zero_local_imports(script_path: Path) -> dict[str, Any]:
    """Parse this file's AST and certify zero local module imports."""
    tree = ast.parse(script_path.read_text(encoding="utf-8"), filename=str(script_path))
    found: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                found.add(alias.name.split(".")[0])
        elif isinstance(node, ast.ImportFrom):
            if node.level != 0:
                raise RuntimeError("Relative import forbidden in independent cross-checker")
            if node.module:
                found.add(node.module.split(".")[0])
    disallowed = sorted(found - ALLOWED_TOP_LEVEL_IMPORTS)
    if disallowed:
        raise RuntimeError(f"Disallowed imports detected: {disallowed}")
    return {
        "ast_zero_local_imports": True,
        "imports_found": sorted(found),
        "disallowed_imports": disallowed,
    }


def _rel_err(ref: float, indep: mp.mpf) -> float:
    denom = abs(indep) if abs(indep) > mp.mpf("1e-300") else mp.mpf(1)
    return float(abs(mp.mpf(str(ref)) - indep) / denom)


def run_crosscheck() -> dict[str, Any]:
    mp.mp.dps = 90
    pi = mp.pi

    script_path = Path(__file__).resolve()
    track_dir = script_path.parent
    repo_root = track_dir.parent.parent
    results_dir = track_dir / "results"

    ast_audit = verify_zero_local_imports(script_path)

    p1 = json.loads((results_dir / "p1_results.json").read_text(encoding="utf-8"))
    p2 = json.loads((results_dir / "p2_results.json").read_text(encoding="utf-8"))
    p3 = json.loads((results_dir / "p3_results.json").read_text(encoding="utf-8"))
    gate = json.loads((track_dir / "design_gate.json").read_text(encoding="utf-8"))

    # Independent physical constants (reconstructed from scratch)
    hbar_s = mp.mpf("6.582119569e-25")
    c_ms = mp.mpf("2.99792458e8")
    hbar_c = hbar_s * c_ms
    Mpc_m = mp.mpf("3.0856775814913673e22")
    kB = mp.mpf("8.617333262e-14")
    M_Pl = mp.mpf("1.220890e19")
    M_P = M_Pl / mp.sqrt(8 * pi)
    G_N = mp.mpf(1) / (M_Pl * M_Pl)
    H0 = (mp.mpf("67.4e3") / Mpc_m) * hbar_s
    Om_L = mp.mpf("0.6847")
    rho_L = 3 * M_P * M_P * H0 * H0 * Om_L
    H_L = H0 * mp.sqrt(Om_L)
    S_dS_L = pi * M_Pl * M_Pl / (H_L * H_L)
    ell_L = hbar_c / H_L
    DeltaV_EW = (mp.mpf("125.11") ** 2) * (mp.mpf("246.22") ** 2) / 8
    DeltaV_QCD = mp.mpf("0.2") ** 4
    T_EW = mp.mpf("159.5")
    T_QCD = mp.mpf("0.155")
    T_0 = mp.mpf("2.7255") * kB

    checks: list[dict[str, Any]] = []

    def add_check(name: str, reported: float, independent: mp.mpf, tol: float = 1e-12) -> None:
        re = _rel_err(reported, independent)
        checks.append(
            {
                "name": name,
                "reported": reported,
                "independent": float(independent),
                "rel_err": re,
                "tol": tol,
                "passed": bool(re <= tol),
            }
        )

    # C01: FLRW horizon entropy growth dex (10^13 GeV -> late Lambda)
    S_inf = pi * M_Pl * M_Pl / (mp.mpf("1e13") ** 2)
    add_check(
        "C01_flrw_entropy_growth_dex",
        p1["flrw_entropy_growth"]["flrw_horizon_entropy_growth_dex"],
        mp.log10(S_dS_L / S_inf),
    )

    # C02: Inflation N_break = (S_inf / 8)^(1/3) & N_TW16 = S_inf / (3 pi)
    inf_row = next(r for r in p1["epoch_screening_table"] if r["epoch"] == "Inflation_Canonical_1e13GeV")
    N_break_inf = (S_inf / 8) ** (mp.mpf(1) / 3)
    N_tw16_inf = S_inf / (3 * pi)
    add_check("C02_inflation_N_break", inf_row["N_break_2611_02120"], N_break_inf)
    add_check("C03_inflation_dex_TW16_past_N_break", inf_row["dex_TW16_past_N_break"], mp.log10(N_tw16_inf / N_break_inf))

    # C04: TW96 screening at N_break = (1/12) S_inf^(-4/3)
    drho_nb_inf = (mp.mpf(1) / 12) * (S_inf ** (mp.mpf(-4) / 3))
    add_check("C04_tw96_drho_at_N_break_log10", inf_row["log10_TW96_drho_frac_at_N_break"], mp.log10(drho_nb_inf))

    # C05: Real FLRW e-folds EW -> today
    N_EW_today = mp.log((T_EW / T_0) * ((mp.mpf("106.75") / (mp.mpf(43) / 11)) ** (mp.mpf(1) / 3)))
    add_check("C05_flrw_N_EW_to_today", p1["flrw_efold_budgets"]["N_total_EW_to_today"], N_EW_today)

    # C06: Chu factor-2 horizon chaos timescale log10(H Delta T) at inflation
    add_check("C06_chu_log10_H_dT_inflation", inf_row["chu_log10_H_DeltaT_factor2"], 2 * S_inf / mp.log(10))

    # C07: Branchina v2 lambda_IR = 1/(2(pi-2)) & BBN Delta N_eff
    lam_IR = mp.mpf(1) / (2 * (pi - 2))
    om_b = lam_IR / 3
    dneff_b = (mp.mpf(43) / 7) * om_b / (1 - om_b)
    add_check("C07_branchina_lambda_IR", p1["branchina_2609_29979_audit"]["v2_lambda_IR"], lam_IR)
    add_check("C08_branchina_BBN_Delta_Neff", p1["branchina_2609_29979_audit"]["hypothetical_BBN_Delta_Neff"], dneff_b)

    # C09: Kaloper-Westphal no-stall T_RH_max & BBN deficit
    T_RH_kw = (4 * rho_L) ** mp.mpf("0.25")
    add_check("C09_kw_no_stall_T_RH_max", p2["kaloper_westphal_audit"]["no_stall_T_RH_max_GeV"], T_RH_kw)
    add_check("C10_kw_S_bounce_EW_log10", p2["kaloper_westphal_audit"]["log10_S_bounce_EW"], mp.log10(24 * pi * pi * M_P ** 4 / DeltaV_EW))

    # C11: SOL Eq. (6.7) H_I_max & T_RH_max & N_eq vs N_break
    H_I_sol = (rho_L / M_P) ** (mp.mpf(1) / 3)
    T_RH_sol_MeV = (((90 * M_P * M_P * H_I_sol * H_I_sol) / (pi * pi * mp.mpf("10.75"))) ** mp.mpf("0.25")) * mp.mpf("1e3")
    add_check("C11_sol_T_RH_max_MeV", p2["sol_2105_08617_audit"]["T_RH_max_MeV"], T_RH_sol_MeV)
    S_sol = pi * M_Pl * M_Pl / (H_I_sol * H_I_sol)
    N_eq_sol = (M_P / H_I_sol) ** 2
    N_br_sol = (S_sol / 8) ** (mp.mpf(1) / 3)
    add_check("C12_sol_dex_Neq_past_Nbreak", p2["sol_2105_08617_audit"]["dex_N_eq_past_N_break_at_f_eq_MP"], mp.log10(N_eq_sol / N_br_sol))

    # C13: GKR B10 & B11 UV ceilings
    lam_d = mp.mpf("1e-2")
    gkr_b10 = (lam_d ** (mp.mpf(7) / 9)) * (M_P ** (mp.mpf(2) / 9))
    gkr_b11 = (lam_d ** (mp.mpf(17) / 27)) * (M_P ** (mp.mpf(10) / 27)) * mp.mpf("1e-3")
    add_check("C13_gkr_B10_strict_GeV", p2["bounce_relaxation_audit"]["gkr_1902_06793"]["stage2_strict_B10_max_GeV"], gkr_b10)
    add_check("C14_gkr_B11_relaxed_TeV", p2["bounce_relaxation_audit"]["gkr_1902_06793"]["stage2_relaxed_B11_max_TeV"], gkr_b11)

    # C15: EW/QCD dex jumps & causal horizon shortfall & AdS crunch time
    add_check("C15_EW_jump_dex", p3["causal_timeline"]["EWSB_159p5GeV"]["dex_above_rhoLambda"], mp.log10(DeltaV_EW / rho_L))
    add_check("C16_QCD_jump_dex", p3["causal_timeline"]["QCD_155MeV"]["dex_above_rhoLambda"], mp.log10(DeltaV_QCD / rho_L))
    H_rad_EW = mp.sqrt((pi * pi / 30) * mp.mpf("106.75") * (T_EW ** 4) / (3 * M_P * M_P))
    add_check("C17_EW_ellH_over_ellL_log10", p3["causal_timeline"]["EWSB_159p5GeV"]["log10_ell_H_over_ell_Lambda"], mp.log10((hbar_c / H_rad_EW) / ell_L))
    H_EW_vac = mp.sqrt(DeltaV_EW / (3 * M_P * M_P))
    add_check("C18_EW_AdS_crunch_time_s", p3["causal_timeline"]["EWSB_159p5GeV"]["unscreened_AdS_crunch_time_s"], (pi / (2 * H_EW_vac)) * hbar_s)

    # C19: Cassini beta_max & Lee 2020 mass separation above H0 & Wang-Hui-Khoury chameleon ratio
    gb = mp.mpf("2.3e-5")
    beta_max = mp.sqrt(gb / (2 - gb))
    add_check("C19_cassini_beta_max", p3["fifth_force_ppn_exclusion_plane"]["cassini_beta_max_massless"], beta_max)
    m_lee_eV = (hbar_c / mp.mpf("38.6e-6")) * mp.mpf("1e9")
    add_check("C20_lee2020_dex_above_H0", p3["fifth_force_ppn_exclusion_plane"]["lee_2020_dex_above_H0"], mp.log10(m_lee_eV / (H0 * mp.mpf("1e9"))))
    cham_ratio = Mpc_m / (hbar_c / H0)
    add_check("C21_chameleon_horizon_ratio", p3["fifth_force_ppn_exclusion_plane"]["chameleon_1208_4612_max_lambda0_over_H0_inv"], cham_ratio)

    # C22: Independent live SHA-256 and exact Fraction replay of all 5 pinned Wave 25 files
    w25_sha_ok = True
    for _, spec in gate["pinned_wave25_files"].items():
        actual = hashlib.sha256((repo_root / spec["path"]).read_bytes()).hexdigest()
        w25_sha_ok = w25_sha_ok and (actual == spec["sha256"])
    c3 = json.loads((repo_root / gate["pinned_wave25_files"]["A5_c3"]["path"]).read_text(encoding="utf-8"))
    e3 = json.loads((repo_root / gate["pinned_wave25_files"]["A1c_e3"]["path"]).read_text(encoding="utf-8"))
    w25_ord_ok = True
    for label in ("1e-6", "1e-10", "H0_over_me"):
        b_a5 = Fraction(str(c3["per_mir_scheme"][label]["common_bmax_physical_GeV_inv"]))
        obj = e3["ir_impact_parameter_ceilings"][label]["b_phys_max_GeV_inv_lb"]
        b_a1c = Fraction(int(obj["man"]), 1 << (-int(obj["exp"])))
        b_a2d = Fraction(str(c3["per_mir_scheme"][label]["audited_a2d_hh_physical_GeV_inv"]))
        b_a3g = Fraction(str(c3["per_mir_scheme"][label]["audited_a3g_hpsi_physical_GeV_inv"]))
        w25_ord_ok = w25_ord_ok and (b_a5 < b_a1c < b_a2d < b_a3g)

    checks.append(
        {
            "name": "C22_wave25_5_sha256_and_exact_fraction_hierarchy",
            "reported": 1.0,
            "independent": 1.0 if (w25_sha_ok and w25_ord_ok) else 0.0,
            "rel_err": 0.0 if (w25_sha_ok and w25_ord_ok) else 1.0,
            "tol": 0.0,
            "passed": bool(w25_sha_ok and w25_ord_ok),
        }
    )

    max_rel_err = max(c["rel_err"] for c in checks)
    all_passed = all(c["passed"] for c in checks) and ast_audit["ast_zero_local_imports"]

    payload = {
        "schema_version": "w40d3-crosscheck-v1",
        "mpmath_dps": 90,
        "ast_audit": ast_audit,
        "checks_total": len(checks),
        "checks_passed": sum(1 for c in checks if c["passed"]),
        "max_rel_err": max_rel_err,
        "all_passed": all_passed,
        "checks": checks,
    }
    out_path = results_dir / "crosscheck_independent.json"
    out_path.write_text(
        json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    return payload


if __name__ == "__main__":
    res = run_crosscheck()
    print(
        f"CROSSCHECK: {res['checks_passed']}/{res['checks_total']} passed, "
        f"ast_zero_local_imports={res['ast_audit']['ast_zero_local_imports']}, "
        f"max_rel_err={res['max_rel_err']:.3e}"
    )
    sys.exit(0 if res["all_passed"] else 1)
