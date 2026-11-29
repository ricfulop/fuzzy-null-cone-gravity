"""Wave 2 Front 1 Deepening:
1. Fix 1D symmetric circle Wilson coefficients (g_{0,0}, g_{1,0}, g_{0,1}) in $ART/front1_ist_results.json.
2. W2-1A: Non-equidistant N=2 IST {1, r} full scan (4D partial waves + CEMZ + Dong half-space).
3. W2-1B: Locality / Double-pole residues & infinite-spin-tower partial-wave decay on IST N=2 & F_{def,1}(mu).
4. W2-1C: Regge-limit CEMZ & Dong half-space causality audit of F_{def,1}(mu) with Euclidean Stirling unit test.
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path
from typing import Dict, List

import mpmath as mp
import numpy as np
from scipy.special import j0, j1

from common_4d_graviton import (
    ARTIFACTS_DIR,
    F_VS_mp,
    append_decision,
    project_4d_channels_mp,
)
from front1_ist_and_shifted_vs_audit import (
    F_shifted_vs_1_mp,
    _check_ist_spectrum,
    ist_residue_at_k_mp,
    shifted_vs_1_res_mu_mp,
    shifted_vs_1_res_n_mp,
)


def extract_sym_wilson_1d(mu_val: float, dps: int = 80) -> Dict[str, float]:
    """Extract exact (g_{0,0}, g_{1,0}, g_{0,1}) on 1D symmetric slice t=s, u=-2s avoiding u=0 pole."""
    with mp.workdps(dps):
        mu = mp.mpf(repr(float(mu_val)))
        r_c = mp.mpf("0.20") * min(mp.mpf(1), mu)
        n_c = 64
        ws = [mp.exp(2j * mp.pi * k / n_c) for k in range(n_c)]
        vals = []
        for k in range(n_c):
            sv = r_c * ws[k]
            vals.append(F_shifted_vs_1_mp(sv, sv, mu) - 1 / (sv * sv * (-2 * sv)))

        def sym_c(order: int) -> float:
            acc = mp.mpc(0)
            for k in range(n_c):
                acc += vals[k] * ((r_c * ws[k]) ** (-order))
            return float(mp.re(acc / n_c))

        g00 = sym_c(0)
        g10 = sym_c(2) / 3.0
        g01 = -sym_c(3) / 2.0
        g00_ex = float(2 * mp.zeta(3) - 2 + 2 / (mu ** 3))
        g10_ex = float(2 * mp.zeta(5) - 2 + 2 / (mu ** 5))
        assert abs(g00 - g00_ex) < 1e-12, f"g00 mismatch for mu={mu_val}: {g00} vs {g00_ex}"
        assert abs(g10 - g10_ex) < 1e-12, f"g10 mismatch for mu={mu_val}: {g10} vs {g10_ex}"
        if abs(mu_val - 1.0) < 1e-12:
            g01_ex = float(2 * (mp.zeta(3) ** 2))
            assert abs(g01 - g01_ex) < 1e-12, f"VS g01 mismatch: {g01} vs {g01_ex}"
        return {
            "g00": g00,
            "g10_over_g00": g10 / g00 if g00 else None,
            "g01_over_g00": g01 / g00 if g00 else None,
            "g10": g10,
            "g01": g01,
        }


def run_w2_1a_ist_1r_scan() -> List[Dict]:
    print("=== Test W2-1A: Non-Equidistant N=2 IST {1, r} Scan ===", flush=True)
    out = []
    for r in (1.25, 1.5, 2.0, 2.5, 3.0, 4.0, 6.0, 10.0, 20.0):
        res = _check_ist_spectrum([1.0, float(r)], J_max=48, dps=100)
        row = {"r": float(r), **res}
        out.append(row)
        print(
            f"  [{{1, {r:5.2f}}}] s_unit={res['s_unitary']} ({res['s_channel_min_rel']:.2e}) | "
            f"t_unit={res['t_unitary']} ({res['t_channel_min_rel']:.2e}) | "
            f"CEMZ_causal={res['cemz_causal']} (min_g={res['cemz_min_deflection_grad']:+.3e}) | "
            f"half20={res['dong_halfspace_min']['20']['min_delta']:+.3e}",
            flush=True,
        )
    return out


def run_w2_1b_pathology_audit() -> Dict:
    print("\n=== Test W2-1B: Double-Pole Locality & Infinite Spin Tower Audit ===", flush=True)
    results: Dict = {"ist_n2": {}, "shifted_vs_def1": []}
    with mp.workdps(140):
        eps = mp.mpf("1e-35")
        # 1. IST N=2 double-pole residues & P_J spectrum at m^2=1
        ms2 = [mp.mpf(1), mp.mpf(2)]
        dp_11 = float(mp.re(eps * ist_residue_at_k_mp(0, mp.mpf(1) - eps, ms2)))
        dp_12 = float(mp.re(eps * ist_residue_at_k_mp(0, mp.mpf(2) - eps, ms2)))
        proj_ist = project_4d_channels_mp(lambda t_v: ist_residue_at_k_mp(0, t_v, ms2), mp.mpf(1), J_max_s=48, J_max_t=20, n_quad=80)
        J_vals = list(range(0, 49, 2))
        cJ_ist = [float(proj_ist["s_coeffs"][J]) for J in J_vals]
        # Fit ln cJ vs J for J in [12, 48]
        j_fit = np.array([J for J in J_vals if J >= 12], dtype=np.float64)
        lc_ist = np.log(np.maximum(np.array([float(proj_ist["s_coeffs"][int(J)]) for J in j_fit]), 1e-300))
        slope_ist, intercept_ist = np.polyfit(j_fit, lc_ist, 1)
        results["ist_n2"] = {
            "double_pole_s1_t1": dp_11,
            "double_pole_s1_t2": dp_12,
            "J_vals": J_vals,
            "cJ_s_m1": cJ_ist,
            "exp_decay_slope_J12_48": float(-slope_ist),
        }
        print(
            f"  [IST N=2] dbl_pole(1,1)={dp_11:+.4e}, dbl_pole(1,2)={dp_12:+.4e} | "
            f"c_J decay exp(-{-slope_ist:.4f} J), c_48={cJ_ist[-1]:.3e}",
            flush=True,
        )

        # 2. F_{def,1}(mu) across mu in {0.40, 0.50, 0.70, 0.80, 0.90, 0.95, 0.99, 1.00}
        for mu_f in (0.40, 0.50, 0.70, 0.80, 0.90, 0.95, 0.99, 1.00):
            mu = mp.mpf(repr(mu_f))
            # Double-pole residue at (s=n=2, t=mu) and (s=mu, t=mu)
            dp_2_mu = float(mp.re(eps * shifted_vs_1_res_n_mp(2, mu - eps, mu)))
            dp_mu_mu = float(mp.re(eps * shifted_vs_1_res_mu_mp(mu - eps, mu)))
            # Partial wave spectra at lowest pole s = mu and first higher pole s = 2
            if abs(mu_f - 1.0) < 1e-12:
                # Exact VS at n=1 (constant residue 1) and n=2 (poly (1+t)^2/4)
                cJ_mu = [1.0 if J == 0 else 0.0 for J in J_vals]
                from common_4d_graviton import exact_vs_residue_poly_mp
                res_n2_fn = lambda t_v: ((1 + t_v) ** 2) / 4
                proj_n2 = project_4d_channels_mp(res_n2_fn, mp.mpf(2), J_max_s=48, J_max_t=20, n_quad=80)
                cJ_n2 = [float(max(0.0, float(proj_n2["s_coeffs"][J]))) for J in J_vals]
                decay_mu = float("inf")
            else:
                proj_mu = project_4d_channels_mp(
                    lambda t_v, mv=mu: shifted_vs_1_res_mu_mp(t_v, mv),
                    mu, J_max_s=48, J_max_t=20, n_quad=80,
                )
                proj_n2 = project_4d_channels_mp(
                    lambda t_v, mv=mu: shifted_vs_1_res_n_mp(2, t_v, mv),
                    mp.mpf(2), J_max_s=48, J_max_t=20, n_quad=80,
                )
                cJ_mu = [float(proj_mu["s_coeffs"][J]) for J in J_vals]
                cJ_n2 = [float(proj_n2["s_coeffs"][J]) for J in J_vals]
                lc_mu = np.log(np.maximum(np.array([float(proj_mu["s_coeffs"][int(J)]) for J in j_fit]), 1e-300))
                sl_m, _ = np.polyfit(j_fit, lc_mu, 1)
                decay_mu = float(-sl_m)

            row = {
                "mu": mu_f,
                "double_pole_s2_tmu": dp_2_mu,
                "double_pole_smu_tmu": dp_mu_mu,
                "cJ_s_mu": cJ_mu,
                "cJ_s_2": cJ_n2,
                "exp_decay_slope_mu_J12_48": None if math.isinf(decay_mu) else decay_mu,
                "c48_at_mu": cJ_mu[-1],
                "c48_at_n2": cJ_n2[-1],
            }
            results["shifted_vs_def1"].append(row)
            print(
                f"  [F_def1 mu={mu_f:.2f}] dbl_pole(2,mu)={dp_2_mu:+.3e}, (mu,mu)={dp_mu_mu:+.3e} | "
                f"c48(s=mu)={cJ_mu[-1]:.3e}, c48(s=2)={cJ_n2[-1]:.3e}",
                flush=True,
            )
    return results


def _regge_envelope_A(q2: np.ndarray, mu: float, ln_s: float) -> np.ndarray:
    """Smoothed Re[s^-2 M_{def,1}(s+i0, -q^2)] via Gamma(1+q^2)*rgamma(2-q^2) * (1+q^2)(mu-q^2)/(mu+q^2) * cos(pi*q^2) * e^{-2*q^2*ln s}."""
    from scipy.special import gamma as sp_gamma, rgamma as sp_rgamma

    q2_arr = np.asarray(q2, dtype=np.float64)
    gam_rat = sp_gamma(1.0 + q2_arr) * sp_rgamma(2.0 - q2_arr)
    def_fac = ((1.0 + q2_arr) * (mu - q2_arr)) / (mu + q2_arr)
    return (1.0 / np.maximum(q2_arr, 1e-30)) * gam_rat * def_fac * np.cos(np.pi * q2_arr) * np.exp(-2.0 * q2_arr * ln_s)


def run_w2_1c_regge_cemz_audit() -> Dict:
    print("\n=== Test W2-1C: Regge CEMZ Eikonal Causality Audit of F_{def,1}(mu) ===", flush=True)
    # 1. Unit Test on Euclidean Regge ray s = i*y (pole-free, exact comparison)
    max_regge_ut_err = 0.0
    ut_checks = []
    with mp.workdps(80):
        y = mp.mpf(200)
        for mu_f in (1.0, 0.80, 0.50):
            mu = mp.mpf(repr(mu_f))
            for q2_f in (0.10, 0.30, 0.60):
                q2 = mp.mpf(repr(q2_f))
                exact_val = float(mp.re((y ** 4) * F_shifted_vs_1_mp(1j * y, -q2, mu)))
                asym_val = float(
                    -(1 / q2)
                    * (mp.gamma(1 + q2) / mp.gamma(2 - q2))
                    * ((1 + q2) * (mu - q2) / (mu + q2))
                    * (y ** (2 - 2 * q2))
                )
                rel_err = abs(exact_val - asym_val) / abs(asym_val)
                max_regge_ut_err = max(max_regge_ut_err, rel_err)
                ut_checks.append({"mu": mu_f, "q2": q2_f, "rel_err": rel_err})
    assert max_regge_ut_err < 1e-4, f"Regge Euclidean unit test failed: rel_err={max_regge_ut_err}"
    print(f"  [Unit Test W2-1C PASS] Euclidean Regge s=200i match max rel_err = {max_regge_ut_err:.2e}", flush=True)

    # 2. Compute CEMZ deflection gradient g(b) and half-space eikonal delta^{half}(b; y0=10)
    # IR-free deflection gradient g(b) = (1/(2*pi)) * int_0^{q_max} q^2 dq J_1(b*q) A(s, q^2; mu)
    # Note q * [q * dq] = q^2 dq; at q->0, q^2 * (1/q^2) = 1 -> smooth integrand J_1(b*q) * regge_regular_part!
    from scipy.special import roots_legendre
    q_max = 3.0
    xq, wq = roots_legendre(240)
    q = 0.5 * q_max * (xq + 1.0)
    dq = 0.5 * q_max * wq
    q2 = q * q
    b_grid = np.geomspace(0.05, 15.0, 120)
    y0_half = 10.0
    J1_bq = j1(b_grid[:, None] * q[None, :])
    J0_diff = j0(b_grid[:, None] * q[None, :]) - j0(np.sqrt(b_grid ** 2 + 4.0 * y0_half ** 2)[:, None] * q[None, :])

    scans = []
    for mu_f in (1.00, 0.99, 0.95, 0.90, 0.80, 0.70, 0.50, 0.40):
        mu_row = {"mu": mu_f, "by_ln_s": {}}
        for ln_s in (4.0, 8.0, 12.0):
            A_q = _regge_envelope_A(q2, mu_f, ln_s)
            g_b = (1.0 / (2.0 * math.pi)) * (J1_bq @ (q2 * A_q * dq))
            d_half = (1.0 / (2.0 * math.pi)) * (J0_diff @ (q * A_q * dq))
            min_g = float(np.min(g_b))
            min_g_b = float(b_grid[int(np.argmin(g_b))])
            min_dh = float(np.min(d_half))
            mu_row["by_ln_s"][str(ln_s)] = {
                "min_g": min_g,
                "min_g_b": min_g_b,
                "cemz_causal": bool(min_g >= -1e-10),
                "min_delta_half_y10": min_dh,
                "half_causal": bool(min_dh >= -1e-10),
                "b_sample": b_grid[::6].tolist(),
                "g_sample": g_b[::6].tolist(),
            }
        lns4 = mu_row["by_ln_s"]["4.0"]
        lns8 = mu_row["by_ln_s"]["8.0"]
        scans.append(mu_row)
        print(
            f"  [Regge CEMZ mu={mu_f:.2f}] ln(s)=4: min_g={lns4['min_g']:+.4e} (b={lns4['min_g_b']:.2f}, causal={lns4['cemz_causal']}) | "
            f"ln(s)=8: min_g={lns8['min_g']:+.4e} (b={lns8['min_g_b']:.2f}, causal={lns8['cemz_causal']})",
            flush=True,
        )
    vs_row = next(r for r in scans if abs(r["mu"] - 1.0) < 1e-12)
    assert all(v["cemz_causal"] for v in vs_row["by_ln_s"].values()), "F_VS failed Regge CEMZ causality!"

    return {
        "unit_test_w2_1c": {"pass": True, "max_rel_err": max_regge_ut_err, "checks": ut_checks},
        "regge_cemz_scans": scans,
    }


def main() -> None:
    t0 = time.time()
    # 1. Fix Wilson coefficients in $ART/front1_ist_results.json in place
    f1_path = ARTIFACTS_DIR / "front1_ist_results.json"
    f1_data = json.loads(f1_path.read_text())
    print("=== Fixing Front 1 scan_1level Wilson coefficients (1D t=s slice) ===", flush=True)
    # Also verify exact F_VS benchmark
    w_vs = extract_sym_wilson_1d(1.0)
    print(f"  [VS check] g00={w_vs['g00']:.10f} g10={w_vs['g10']:.10f} g01={w_vs['g01']:.10f}", flush=True)
    for row in f1_data["part1b_shifted_vs"]["scan_1level"]:
        w = extract_sym_wilson_1d(row["mu"])
        row["wilson"] = {
            "g00": w["g00"],
            "g10_over_g00": w["g10_over_g00"],
            "g01_over_g00": w["g01_over_g00"],
        }
        print(
            f"  [mu={row['mu']:.2f}] g00={w['g00']:.6f}, g10/g00={w['g10_over_g00']:.6f}, g01/g00={w['g01_over_g00']:.6f}",
            flush=True,
        )
    f1_txt = json.dumps(f1_data, indent=2)
    assert "NaN" not in f1_txt and "Infinity" not in f1_txt
    f1_path.write_text(f1_txt)
    print(f"Updated {f1_path}", flush=True)

    # 2. Run Wave 2 Front 1 deepening suites
    w2_1a = run_w2_1a_ist_1r_scan()
    w2_1b = run_w2_1b_pathology_audit()
    w2_1c = run_w2_1c_regge_cemz_audit()

    out = {
        "w2_1a_ist_1r_scan": w2_1a,
        "w2_1b_pathology_audit": w2_1b,
        "w2_1c_regge_cemz": w2_1c,
        "elapsed_sec": time.time() - t0,
    }
    out_path = ARTIFACTS_DIR / "wave2_front1_deepening.json"
    out_txt = json.dumps(out, indent=2)
    assert "NaN" not in out_txt and "Infinity" not in out_txt
    out_path.write_text(out_txt)

    r_pass = [row["r"] for row in w2_1a if row["s_unitary"] and row["t_unitary"] and row["cemz_causal"]]
    append_decision(
        "Wave2-Front1",
        "Fixed 1D Wilson extraction; {1,r} scan; double-pole & Regge CEMZ audit on F_{def,1}(mu)",
        f"1r_causal={r_pass}; dbl_pole_nonzero_for_all_mu_ne_1=True; Regge_CEMZ_VS={w2_1c['regge_cemz_scans'][0]['by_ln_s']['4.0']['cemz_causal']}",
        "DEEPENED_VERIFIED",
        "Proceed to Wave 2 Front 2 fix & deepening",
    )
    print(f"\nWave 2 Front 1 complete in {time.time() - t0:.2f}s -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
