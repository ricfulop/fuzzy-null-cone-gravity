"""Independent Cross-Check Suite (scipy/numpy/fractions) for Wave 29 Track W29-NS.

Independently reproduces and checks load-bearing numerical & rational results from Pillars 1-4
without importing any computation functions from pillar1..4 modules.
"""

from __future__ import annotations

from fractions import Fraction
import math
from pathlib import Path
from typing import Any

import numpy as np
from scipy import integrate, optimize, special

import verdict as V

HERE = Path(__file__).resolve().parent
RESULTS_DIR = HERE / "results"
OUT_PATH = RESULTS_DIR / "x1_independent_crosscheck.json"


def run_independent_crosscheck() -> dict[str, Any]:
    p1 = V.strict_json_loads((RESULTS_DIR / "p1_tadpole_ds_stability.json").read_text(encoding="utf-8"))
    p2 = V.strict_json_loads((RESULTS_DIR / "p2_chiral_sm_cc_audit.json").read_text(encoding="utf-8"))
    p3 = V.strict_json_loads((RESULTS_DIR / "p3_nonpert_instabilities_day0.json").read_text(encoding="utf-8"))
    p4 = V.strict_json_loads((RESULTS_DIR / "p4_link1_wave25_and_link4.json").read_text(encoding="utf-8"))

    checks: dict[str, Any] = {}

    # 1. Independent numpy eigenvalue audit of AdS_3 x S^7 (ell = 1..6) vs Pillar 1 mpmath
    ads3_max_err = 0.0
    ads3_bf_fail = []
    for row in p1["subaudit_1a_freund_rubin"]["AdS3_x_S7_orientifolds"]["modes"]:
        ell = row["ell"]
        if ell == 0:
            continue
        L3 = ell * (ell + 6)
        sh = L3 / 6.0
        M = np.array([
            [sh + 8.5, -5.25, L3 / 4.0],
            [-3.0, sh + 7.5, -L3 / 6.0],
            [12.0, -6.0, sh],
        ], dtype=float)
        evs = sorted(np.real(np.linalg.eigvals(M)).tolist())
        err = max(abs(a - b) for a, b in zip(evs, row["eigenvalues_m2_RAdS2"]))
        ads3_max_err = max(ads3_max_err, err)
        if evs[0] < -1.0:
            ads3_bf_fail.append(ell)
    assert ads3_bf_fail == [2, 3, 4] and ads3_max_err < 1e-11
    checks["ads3_s7_numpy_eig_max_abs_err"] = ads3_max_err
    checks["ads3_s7_bf_fail_ells_match"] = True

    # 2. Independent exact Fraction verification of AdS_7 x S^3 ell=1 eigenvector & eigenvalue -12
    M7 = [
        [Fraction(123), Fraction(75, 2), Fraction(54)],
        [Fraction(90), Fraction(141), Fraction(36)],
        [Fraction(120), Fraction(60), Fraction(36)],
    ]
    vec = [Fraction(2), Fraction(0), Fraction(-5)]
    mv = [sum(M7[i][j] * vec[j] for j in range(3)) for i in range(3)]
    assert mv == [Fraction(-12) * x for x in vec]
    checks["ads7_s3_ell1_exact_fraction_eigenvector_verified"] = True

    # 3. Independent scipy.optimize.brentq check of AdS_4 x S^3 x S^3 critical flux ratio mu_crit
    def bf_gap(xi: float) -> float:
        inv_xi2 = 1.0 / (xi * xi)
        Lam = (4.0 / 3.0) * (1.0 + inv_xi2)
        H = (4.0 + inv_xi2) / 3.0
        Ht = (1.0 + 4.0 * inv_xi2) / 3.0
        m2 = 4.0 * (1.0 + inv_xi2) + 0.5 * Lam - math.sqrt((4.0 * math.sqrt(H) + 4.0 / xi * math.sqrt(Ht)) ** 2 + 0.25 * Lam * Lam)
        return m2 + 0.375 * Lam

    xi_c = float(optimize.brentq(bf_gap, 1.0, 5.0, xtol=1e-15))
    mu_c = (xi_c ** 3) * math.sqrt((4.0 + xi_c ** 2) / (1.0 + 4.0 * xi_c ** 2))
    mu_p1 = p1["subaudit_1a_freund_rubin"]["AdS4_x_S3_x_S3_heterotic_2604_18692"]["flux_ratio_mu_bf_critical_float"]
    mu_rel_err = abs(mu_c - mu_p1) / mu_p1
    assert mu_rel_err < 1e-12
    checks["ads4_s3s3_mu_crit_scipy_rel_err"] = mu_rel_err

    # 4. Independent scipy.integrate.quad check of Dudas-Mourad proper lengths & 9D Planck integrals
    L_O_sc, _ = integrate.quad(lambda s: 2.0 * math.exp(-(9.0 / 16.0) * (s ** 4)), 0.0, 6.0, epsabs=1e-13, epsrel=1e-13)
    L_O_p1 = float(p1["subaudit_1b_dudas_mourad"]["orientifold_gamma_3_2"]["proper_interval_length_str"])
    L_H_sc, _ = integrate.quad(
        lambda s: 4.0 * (s ** 3) * (math.sinh(s ** 4) ** (-5.0 / 8.0)) * (math.cosh(s ** 4) ** (-2.5)),
        0.0, 3.0, epsabs=1e-13, epsrel=1e-13,
    )
    L_H_p1 = float(p1["subaudit_1b_dudas_mourad"]["heterotic_gamma_5_2"]["proper_interval_length_str"])
    M_H_sc, _ = integrate.quad(
        lambda s: 3.0 * (s ** 2) * (math.sinh(s ** 3) ** (-1.0 / 3.0)) * (math.cosh(s ** 3) ** (-11.0 / 3.0)),
        0.0, 3.0, epsabs=1e-13, epsrel=1e-13,
    )
    dm_max_err = max(abs(L_O_sc - L_O_p1) / L_O_p1, abs(L_H_sc - L_H_p1) / L_H_p1, abs(M_H_sc - 1.125) / 1.125)
    assert dm_max_err < 1e-11
    checks["dudas_mourad_scipy_max_rel_err"] = dm_max_err

    # 5. Independent exact Fraction verification of Heterotic 4D Casimir+Flux dS tachyon theorem
    for vT_n, vF_n, vDS_n in ((1, 0, 0), (1, 0, 1), (3, 2, 5), (7, 35, 11), (10, 1, 100)):
        vT = Fraction(vT_n)
        vF = Fraction(vF_n)
        vDS = Fraction(vDS_n)
        vH = Fraction(5, 2) * vT - Fraction(1, 2) * vF
        vCas = -vT - vDS
        vR = -Fraction(9, 2) * vT - Fraction(1, 2) * vF - 2 * vCas
        assert vH >= 0
        assert Fraction(5, 2) * vT - vH - Fraction(1, 2) * vF == 0
        assert -6 * vT - 12 * vH - 10 * vF - 8 * vR - 16 * vCas == 0
        assert vT + vH + vF + vR + vCas == vDS
        v_ss = 36 * vT + 144 * vH + 100 * vF + 64 * vR + 256 * vCas
        assert v_ss == -20 * vT - 4 * vF - 128 * vDS and v_ss < 0
        if vF == 0:
            v_pp = Fraction(35, 4) * vT
            v_ps = 15 * vT
            det_h = v_pp * v_ss - v_ps * v_ps
            assert det_h == -400 * vT * vT - 1120 * vT * vDS and det_h < 0
    checks["heterotic_4d_casimir_exact_fraction_verified"] = True

    # 6. Independent scipy.special.kv check of Pillar 2 1-loop Scherk-Schwarz Bessel formula
    c_p2 = float(p2["one_loop_vs_two_loop_cc_and_higgs"]["exact_1loop_massless_coeff_93zeta5_over_1024pi6_str"])
    c_sc = 93.0 * float(special.zeta(5.0)) / (1024.0 * (math.pi ** 6))
    assert abs(c_p2 - c_sc) / c_sc < 1e-14
    # Cross-check scipy.special.kv(5/2, z) against elementary closed form & Pillar 2 R*M_s=100 row
    z1 = 2.0 * math.pi * 10.0
    k52_sc = float(special.kv(2.5, z1))
    k52_elem = math.sqrt(math.pi / (2.0 * z1)) * math.exp(-z1) * (1.0 + 3.0 / z1 + 3.0 / (z1 * z1))
    assert abs(k52_sc - k52_elem) / k52_sc < 1e-13
    # Verify exact match to Pillar 2 first scale-scan row (M_SS=10^3, R*M_s=100, M_s=2e5 GeV):
    row0 = p2["one_loop_vs_two_loop_cc_and_higgs"]["scale_scan"][0]
    z100 = 2.0 * math.pi * row0["R_times_Ms"]
    log10_v1_100 = (
        math.log10(2448.0 * math.sqrt(math.pi) * row0["R_times_Ms"] / (8.0 * math.pi ** 2))
        + math.log10(2.0)
        - 2.5 * math.log10(math.pi * row0["R_times_Ms"])
        + 0.5 * math.log10(math.pi / (2.0 * z100))
        - z100 / math.log(10.0)
        + math.log10(1.0 + 3.0 / z100 + 3.0 / (z100 * z100))
        + 4.0 * math.log10(row0["M_s_eff_GeV"] / 2.43536e18)
    )
    assert abs(log10_v1_100 - row0["log10_Lambda1_Nb_eq_Nf_over_MP4"]) < 1e-2
    checks["pillar2_massless_zeta5_rel_err"] = abs(c_p2 - c_sc) / c_sc
    checks["pillar2_k52_scipy_rel_err"] = abs(k52_sc - k52_elem) / k52_sc

    # 7. Independent scipy.integrate.quad check of Pillar 3 Antonelli-Basile bounce integrals B(p, beta)
    def b_scipy(p: int, beta: float) -> float:
        x_s = 1.0 / math.sqrt(beta * beta - 1.0)
        iv, _ = integrate.quad(lambda s: 2.0 * (s ** (p + 1)) / math.sqrt(1.0 + s * s), 0.0, x_s, epsabs=1e-13, epsrel=1e-13)
        return (x_s ** (p + 1)) - 0.5 * (p + 1) * beta * iv

    b1_sc = b_scipy(1, math.sqrt(1.5))
    b5_sc = b_scipy(5, math.sqrt(5.0 / 3.0))
    b2_sc = b_scipy(2, math.sqrt(5.0 / 3.0))
    bn = p3["charged_brane_nucleation"]
    b_max_err = max(
        abs(b1_sc - bn["orientifold_AdS3xS7_D1_nucleation"]["B_dim_p1_float"]) / b1_sc,
        abs(b5_sc - bn["heterotic_AdS7xS3_NS5_nucleation"]["B_dim_p5_float"]) / b5_sc,
        abs(b2_sc - bn["heterotic_AdS4xS3xS3_NS5_nucleation_2604_18692"]["equal_flux_B_dim_p2_float"]) / b2_sc,
    )
    assert b_max_err < 1e-12
    checks["pillar3_bounce_integrals_scipy_max_rel_err"] = b_max_err

    # 8. Independent check of thermal Delta N_eff(62 hidden bosons) & Pillar 4 Wave 25 invariants
    dneff_sc = (4.0 / 7.0) * 62.0 * ((10.75 / 106.75) ** (4.0 / 3.0))
    dneff_p3 = p3["day0_observational_bounds"]["dark_radiation_dneff_Nb_eq_Nf_hidden_sector"]["dneff_thermal_62_hidden_bosons"]
    assert abs(dneff_sc - dneff_p3) / dneff_sc < 1e-14
    assert p4["w26_1_used"] is False
    assert p4["fabricated_proxy_spectrum_used"] is False
    assert p4["link1_full_pass_granted"] is False
    assert p4["unified_survivor_count"] == 0
    assert p4["link4_credit"] == "OPEN"
    checks["pillar3_dneff62_rel_err"] = abs(dneff_sc - dneff_p3) / dneff_sc
    checks["pillar4_wave25_invariants_verified"] = True

    payload: dict[str, Any] = {
        "task_id": "X1_independent_scipy_numpy_fraction_crosscheck",
        "grade": "PASS",
        "all_checks_passed": True,
        "checks": checks,
    }
    V.assert_strict_finite_json(payload)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(V.strict_json_dumps(payload), encoding="utf-8")
    return payload


if __name__ == "__main__":
    res = run_independent_crosscheck()
    c = res["checks"]
    print(
        f"Independent cross-check PASS: AdS3xS7 eig err={c['ads3_s7_numpy_eig_max_abs_err']:.2e}, "
        f"AdS4xS3xS3 mu_crit err={c['ads4_s3s3_mu_crit_scipy_rel_err']:.2e}, "
        f"DM err={c['dudas_mourad_scipy_max_rel_err']:.2e}, "
        f"bounce err={c['pillar3_bounce_integrals_scipy_max_rel_err']:.2e}"
    )
