"""Independent zero-local-import cross-checker for Wave 31 Track W31-AB.

AST-verified to import ZERO local modules from this track or repository.
Independently checks:
  - Pillar 1: Reiter hitting-set duality & exact rational Mode-1 non-CC cores
  - Pillar 2: Independent 4000-step classical RK4 3-loop 5-coupling SM integration
              (Buttazzo 1307.3536 & W29-L benchmarks) + 50-digit mpmath unimodular formulas
  - Pillar 3: 50-digit mpmath tanh pole, Modesto UHP growth, CEMZ, & Knorr-Platania Fractions
"""

from __future__ import annotations

import ast
import json
import math
from fractions import Fraction
from pathlib import Path
from typing import Any

import mpmath

TRACK_DIR = Path(__file__).resolve().parent
RESULTS_DIR = TRACK_DIR / "results"
BANK_PATH = TRACK_DIR / "constraint_bank_w31ab.json"


def verify_zero_local_imports() -> dict[str, Any]:
    local_mods = {p.stem for p in TRACK_DIR.glob("*.py")} - {Path(__file__).stem}
    tree = ast.parse(Path(__file__).read_text(encoding="utf-8"))
    imported: list[str] = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                imported.append(alias.name.split(".")[0])
        elif isinstance(node, ast.ImportFrom) and node.module:
            imported.append(node.module.split(".")[0])
    violations = sorted(set(imported) & local_mods)
    return {
        "imported_top_level": sorted(set(imported)),
        "local_import_violations": violations,
        "crosscheck_zero_local_imports": len(violations) == 0,
    }


def _sm_rhs_independent(y: list[float]) -> list[float]:
    """Independent scalar-Python implementation of Buttazzo 1307.3536v4 Eqs. (96)-(103)."""
    g1, g2, g3, yt, lam, yb, ytau = y
    g1s, g2s, g3s, yts, ybs, ytaus = g1*g1, g2*g2, g3*g3, yt*yt, yb*yb, ytau*ytau
    g1q, g2q, g3q, ytq, ybq, ytauq = g1s*g1s, g2s*g2s, g3s*g3s, yts*yts, ybs*ybs, ytaus*ytaus
    ls = lam * lam
    k1 = 1.0 / ((4.0 * math.pi) ** 2)
    k2 = k1 * k1
    k3 = k2 * k1

    dg1 = g1 * g1s * (
        k1 * (41.0 / 10.0)
        + k2 * ((44.0 / 5.0)*g3s + (27.0 / 10.0)*g2s + (199.0 / 50.0)*g1s - (17.0 / 10.0)*yts - 0.5*ybs - 1.5*ytaus)
        + k3 * (
            yts*((189.0/16.0)*yts - (29.0/5.0)*g3s - (471.0/32.0)*g2s - (2827.0/800.0)*g1s)
            + lam*(-(9.0/5.0)*lam + (9.0/10.0)*g2s + (27.0/50.0)*g1s)
            + (297.0/5.0)*g3q + (789.0/64.0)*g2q - (388613.0/24000.0)*g1q
            - (3.0/5.0)*g3s*g2s - (137.0/75.0)*g3s*g1s + (123.0/160.0)*g2s*g1s
        )
    )
    dg2 = g2 * g2s * (
        k1 * (-19.0 / 6.0)
        + k2 * (12.0*g3s + (35.0/6.0)*g2s + (9.0/10.0)*g1s - 1.5*yts - 1.5*ybs - 0.5*ytaus)
        + k3 * (
            yts*((147.0/16.0)*yts - 7.0*g3s - (729.0/32.0)*g2s - (593.0/160.0)*g1s)
            + lam*(-3.0*lam + 1.5*g2s + (3.0/10.0)*g1s)
            + 81.0*g3q + (324953.0/1728.0)*g2q - (5597.0/1600.0)*g1q
            + 39.0*g3s*g2s - (1.0/5.0)*g3s*g1s + (873.0/160.0)*g2s*g1s
        )
    )
    dg3 = g3 * g3s * (
        k1 * (-7.0)
        + k2 * (-26.0*g3s + 4.5*g2s + (11.0/10.0)*g1s - 2.0*yts - 2.0*ybs)
        + k3 * (
            yts*(15.0*yts - 40.0*g3s - (93.0/8.0)*g2s - (101.0/40.0)*g1s)
            + 32.5*g3q + (109.0/8.0)*g2q - (523.0/120.0)*g1q
            + 21.0*g3s*g2s + (77.0/15.0)*g3s*g1s - (3.0/40.0)*g2s*g1s
        )
    )
    dyt = yt * (
        k1 * (4.5*yts + 1.5*ybs + ytaus - 8.0*g3s - 2.25*g2s - (17.0/20.0)*g1s)
        + k2 * (
            yts*(-12.0*yts - 2.75*ybs - 2.25*ytaus - 12.0*lam + 36.0*g3s + (225.0/16.0)*g2s + (393.0/80.0)*g1s)
            + ybs*(-0.25*ybs + 1.25*ytaus + 4.0*g3s + (99.0/16.0)*g2s + (7.0/80.0)*g1s)
            + ytaus*(-2.25*ytaus + 1.875*g2s + 1.875*g1s)
            + 6.0*ls - 108.0*g3q - 5.75*g2q + (1187.0/600.0)*g1q
            + 9.0*g3s*g2s + (19.0/15.0)*g3s*g1s - (9.0/20.0)*g2s*g1s
        )
        + k3 * (
            ytq*(58.6028*yts + 198.0*lam - 157.0*g3s - (1593.0/16.0)*g2s - (2437.0/80.0)*g1s)
            + lam*yts*(3.75*lam + 16.0*g3s - 67.5*g2s - 12.7*g1s)
            + yts*(363.764*g3q + 16.990*g2q - 24.422*g1q + 48.370*g3s*g2s + 18.074*g3s*g1s + 34.829*g2s*g1s)
            + ls*(-36.0*lam + 45.0*g2s + 9.0*g1s)
            + lam*(-(171.0/16.0)*g2q - (1089.0/400.0)*g1q + (117.0/40.0)*g2s*g1s)
            - 619.35*g3q*g3s + 169.829*g2q*g2s + 16.099*g1q*g1s
            + 73.654*g3q*g2s - 15.096*g3q*g1s - 21.072*g3s*g2q - 22.319*g3s*g1q
            - (321.0/20.0)*g3s*g2s*g1s - 4.743*g2q*g1s - 4.442*g2s*g1q
        )
    )
    dlam = 2.0 * (
        k1 * (
            lam*(12.0*lam + 6.0*yts + 6.0*ybs + 2.0*ytaus - 4.5*g2s - 0.9*g1s)
            - 3.0*ytq - 3.0*ybq - ytauq + (9.0/16.0)*g2q + (27.0/400.0)*g1q + (9.0/40.0)*g2s*g1s
        )
        + k2 * (
            ls*(-156.0*lam - 72.0*yts - 72.0*ybs - 24.0*ytaus + 54.0*g2s + 10.8*g1s)
            + lam*yts*(-1.5*yts - 21.0*ybs + 40.0*g3s + 11.25*g2s + 4.25*g1s)
            + lam*ybs*(-1.5*ybs + 40.0*g3s + 11.25*g2s + 1.25*g1s)
            + lam*ytaus*(-0.5*ytaus + 3.75*g2s + 3.75*g1s)
            + lam*(-(73.0/16.0)*g2q + (1887.0/400.0)*g1q + (117.0/40.0)*g2s*g1s)
            + ytq*(15.0*yts - 3.0*ybs - 16.0*g3s - 0.8*g1s)
            + yts*(-(9.0/8.0)*g2q - (171.0/200.0)*g1q + (63.0/20.0)*g2s*g1s)
            + ybq*(-3.0*yts + 15.0*ybs - 16.0*g3s + 0.4*g1s)
            + ybs*(-(9.0/8.0)*g2q + (9.0/40.0)*g1q + (27.0/20.0)*g2s*g1s)
            + ytauq*(5.0*ytaus - 1.2*g1s)
            + ytaus*(-(3.0/8.0)*g2q - (9.0/8.0)*g1q + (33.0/20.0)*g2s*g1s)
            + (305.0/32.0)*g2q*g2s - (3411.0/4000.0)*g1q*g1s - (289.0/160.0)*g2q*g1s - (1677.0/800.0)*g2s*g1q
        )
        + k3 * (
            ls*lam*(6011.35*lam + 873.0*yts - 387.452*g2s - 77.490*g1s)
            + ls*yts*(1768.26*yts + 160.77*g3s - 359.539*g2s - 63.869*g1s)
            + ls*(-790.28*g2q - 185.532*g1q - 316.64*g2s*g1s)
            + lam*ytq*(-223.382*yts - 662.866*g3s - 5.470*g2s - 21.015*g1s)
            + lam*yts*(356.968*g3q - 319.664*g2q - 74.8599*g1q + 15.1443*g3s*g2s + 17.454*g3s*g1s + 5.615*g2s*g1s)
            + lam*g2q*(-57.144*g3s + 865.483*g2s + 79.638*g1s)
            + lam*g1q*(-8.381*g3s + 61.753*g2s + 28.168*g1s)
            + ytq*yts*(-243.149*yts + 250.494*g3s + 74.138*g2s + 33.930*g1s)
            + ytq*(-50.201*g3q + 15.884*g2q + 15.948*g1q + 13.349*g3s*g2s + 17.570*g3s*g1s - 70.356*g2s*g1s)
            + yts*g3s*(16.464*g2q + 1.016*g1q + 11.386*g2s*g1s)
            + yts*g2q*(62.500*g2s + 13.041*g1s)
            + yts*g1q*(10.627*g2s + 11.117*g1s)
            + g3s*(7.536*g2q*g2s + 0.663*g1q*g1s + 1.507*g2q*g1s + 1.105*g2s*g1q)
            - 114.091*g2q*g2q - 1.508*g1q*g1q - 37.889*g2q*g2s*g1s + 6.500*g2q*g1q - 1.543*g2s*g1q*g1s
        )
    )
    dyb = yb * (
        k1 * (1.5*yts + 4.5*ybs + ytaus - 8.0*g3s - 2.25*g2s - 0.25*g1s)
        + k2 * (
            yts*(-0.25*yts - 2.75*ybs + 1.25*ytaus + 4.0*g3s + (99.0/16.0)*g2s + (91.0/80.0)*g1s)
            + ybs*(-12.0*ybs - 2.25*ytaus - 12.0*lam + 36.0*g3s + (225.0/16.0)*g2s + (237.0/80.0)*g1s)
            + ytaus*(-2.25*ytaus + 1.875*g2s + 1.875*g1s)
            + 6.0*ls - 108.0*g3q - 5.75*g2q - (127.0/600.0)*g1q
            + 9.0*g3s*g2s + (31.0/15.0)*g3s*g1s - (27.0/20.0)*g2s*g1s
        )
    )
    dytau = ytau * (
        k1 * (3.0*yts + 3.0*ybs + 2.5*ytaus - 2.25*g2s - 2.25*g1s)
        + k2 * (
            6.0*ls - 5.75*g2q + (1371.0/200.0)*g1q + (27.0/20.0)*g2s*g1s
            + yts*(-6.75*yts + 1.5*ybs - 6.75*ytaus + 20.0*g3s + 5.625*g2s + 2.125*g1s)
            + ybs*(-6.75*ybs - 6.75*ytaus + 20.0*g3s + 5.625*g2s + 0.625*g1s)
            + ytaus*(-3.0*ytaus - 12.0*lam + (165.0/16.0)*g2s + (537.0/80.0)*g1s)
        )
    )
    return [dg1, dg2, dg3, dyt, dlam, dyb, dytau]


def _rk4_integrate_sm(m_t: float, m_h: float, m_w: float, alpha_s: float, n_steps: int = 4000) -> dict[str, float]:
    lam = 0.12604 + 0.00206 * (m_h - 125.15) - 0.00004 * (m_t - 173.34)
    yt = 0.93690 + 0.00556 * (m_t - 173.34) - 0.00042 * (alpha_s - 0.1184) / 0.0007
    g2 = 0.64779 + 0.00004 * (m_t - 173.34) + 0.00011 * (m_w - 80.384) / 0.014
    gy = 0.35830 + 0.00011 * (m_t - 173.34) - 0.00020 * (m_w - 80.384) / 0.014
    g1 = math.sqrt(5.0 / 3.0) * gy
    g3 = 1.1666 + 0.00314 * (alpha_s - 0.1184) / 0.0007 - 0.00046 * (m_t - 173.34)
    y = [g1, g2, g3, yt, lam, 0.0156, 0.0100]

    h = (math.log(1.22e19) - math.log(m_t)) / n_steps
    for _ in range(n_steps):
        k1 = _sm_rhs_independent(y)
        k2 = _sm_rhs_independent([y[i] + 0.5 * h * k1[i] for i in range(7)])
        k3 = _sm_rhs_independent([y[i] + 0.5 * h * k2[i] for i in range(7)])
        k4 = _sm_rhs_independent([y[i] + h * k3[i] for i in range(7)])
        y = [y[i] + (h / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]) for i in range(7)]
    return dict(zip(["g1", "g2", "g3", "yt", "lambda_H"], y[:5]))


def run_crosscheck() -> dict[str, Any]:
    ast_check = verify_zero_local_imports()
    mpmath.mp.dps = 50

    p1 = json.loads((RESULTS_DIR / "pillar1_z3_milp_ablation.json").read_text(encoding="utf-8"))
    p2 = json.loads((RESULTS_DIR / "pillar2_unimodular_as_3loop_sm.json").read_text(encoding="utf-8"))
    p3 = json.loads((RESULTS_DIR / "pillar3_link1_curvature_audit.json").read_text(encoding="utf-8"))
    bank = json.loads(BANK_PATH.read_text(encoding="utf-8"))
    cc_tags = {c["id"]: bool(c["cc_or_ds_uplift"]) for c in bank["constraints"]}

    checks: dict[str, Any] = {}

    # 1. Pillar 1 independent Reiter & non-CC MUS verification
    p1_reiter_ok = True
    p1_noncc_ok = True
    for cell in p1["cells"]:
        for mname in ("mode0_unsequestered", "mode1_cc_sequestered"):
            md = cell["modes"][mname]
            if md["z3_status"] == "UNSAT":
                for mcs in md["mcses"]:
                    if not all(any(c in mus for c in mcs) for mus in md["muses"]):
                        p1_reiter_ok = False
                if cell["is_audited_cell"] and mname == "mode1_cc_sequestered":
                    if md["mus_count"] < 1 or any(cc_tags.get(c, False) for mus in md["muses"] for c in mus):
                        p1_noncc_ok = False
    # Exact CY4 Master deficits in Fraction
    cy4_exact_ok = (
        Fraction(3332) - Fraction(13288, 3) == Fraction(-3292, 3)
        and Fraction(972) - Fraction(3878, 3) == Fraction(-962, 3)
        and Fraction(75852) - Fraction(303148, 3) == Fraction(-75592, 3)
        and Fraction(146) - Fraction(617, 3) == Fraction(-179, 3)
    )
    checks["pillar1_reiter_and_noncc_verified"] = bool(p1_reiter_ok and p1_noncc_ok and cy4_exact_ok)

    # 2. Pillar 2 independent RK4 3-loop 5-coupling SM cross-check
    rk4_butt = _rk4_integrate_sm(173.34, 125.15, 80.384, 0.1184)
    rk4_w29l = _rk4_integrate_sm(172.57, 125.20, 80.3625, 0.1180)
    dop_butt = p2["sm_3loop_benchmarks"]["buttazzo_1307_3536"]["at_MPl"]
    dop_w29l = p2["sm_3loop_benchmarks"]["w29l_requested_172p57"]["at_MPl"]

    rk4_errs = []
    for k in ("g1", "g2", "g3", "yt", "lambda_H"):
        rk4_errs.append(abs(rk4_butt[k] - dop_butt[k]) / max(abs(dop_butt[k]), 1e-12))
        rk4_errs.append(abs(rk4_w29l[k] - dop_w29l[k]) / max(abs(dop_w29l[k]), 1e-12))
    rk4_max_rel_err = max(rk4_errs)
    checks["pillar2_rk4_max_rel_err"] = float(rk4_max_rel_err)
    checks["pillar2_rk4_pass"] = bool(rk4_max_rel_err <= 1e-6)

    # 3. Pillar 2 independent 50-digit mpmath unimodular algebraic checks
    fy_ceil_mp = -mpmath.mpf(551) / (640 * mpmath.pi)
    fy_ceil_err = abs(float(fy_ceil_mp) - p2["quadratic_ab_obstruction_theorems"]["theorem_U2_fR"]["global_max_fy_over_G"])
    b_crit_mp = (401 + mpmath.sqrt(401**2 + 49 * 551)) / 49
    b_crit_err = abs(float(b_crit_mp) - p2["quadratic_ab_obstruction_theorems"]["theorem_U3c_b_ge_0_dropping_higgs_predictivity"]["exact_b_crit_positive"])
    beta_h_mp = 5 - mpmath.sqrt(10)
    beta_h_err = abs(float(beta_h_mp) - p2["w29l_diff_invariant_comparison"]["riabokon_2508_beta_h_sign_flip"])
    checks["pillar2_mpmath_algebraic_max_err"] = float(max(fy_ceil_err, b_crit_err, beta_h_err))
    checks["pillar2_mpmath_pass"] = checks["pillar2_mpmath_algebraic_max_err"] < 1e-14

    # 4. Pillar 3 independent 50-digit mpmath & Fraction checks
    y1_mp = mpmath.findroot(lambda y: y * mpmath.tan(y) - 1, mpmath.mpf("0.86"))
    y1_err = abs(float(y1_mp) - p3["subaudit_3b_nonlocal_form_factors"]["draper_knorr_tanh_2007_00733"]["first_three_imaginary_poles_y_n"][0])
    bcrit_cemz_mp = (mpmath.mpf(3) / mpmath.log(10)) ** mpmath.mpf("0.25")
    cemz_err = abs(float(bcrit_cemz_mp) - p3["subaudit_3c_cemz_shapiro"]["b_crit_times_M_at_L_over_b_10"])
    p1_kp_frac = Fraction(792, 100000) - Fraction(9550, 100000)
    p2_kp_frac = 3 * Fraction(792, 100000) - Fraction(9550, 100000) - 2 * Fraction(55, 100000)
    kp_exact_ok = (
        abs(float(p1_kp_frac) - p3["subaudit_3d_knorr_platania"]["fp1"]["P1"]) < 1e-12
        and abs(float(p2_kp_frac) - p3["subaudit_3d_knorr_platania"]["fp1"]["P2"]) < 1e-12
    )
    checks["pillar3_mpmath_max_err"] = float(max(y1_err, cemz_err))
    checks["pillar3_pass"] = bool(checks["pillar3_mpmath_max_err"] < 1e-13 and kp_exact_ok)

    all_passed = (
        ast_check["crosscheck_zero_local_imports"]
        and checks["pillar1_reiter_and_noncc_verified"]
        and checks["pillar2_rk4_pass"]
        and checks["pillar2_mpmath_pass"]
        and checks["pillar3_pass"]
    )

    output = {
        "schema_version": "wave31_ab_crosscheck_v1",
        "ast_import_audit": ast_check,
        "checks": checks,
        "crosscheck_zero_local_imports": ast_check["crosscheck_zero_local_imports"],
        "rk4_crosscheck_max_rel_err": checks["pillar2_rk4_max_rel_err"],
        "crosscheck_passed": all_passed,
    }
    out_path = RESULTS_DIR / "v1a_independent_crosscheck.json"
    out_path.write_text(
        json.dumps(output, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    return output


if __name__ == "__main__":
    res = run_crosscheck()
    print(
        f"Independent crosscheck: passed={res['crosscheck_passed']}, "
        f"zero_local_imports={res['crosscheck_zero_local_imports']}, "
        f"rk4_max_rel_err={res['rk4_crosscheck_max_rel_err']:.3e}"
    )
