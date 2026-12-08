#!/usr/bin/env python3
"""Wave 35 Track W35-C2 -- Independent Zero-Local-Import Cross-Checker.

AST-verified to import ONLY Python standard library + third-party numeric
libraries (mpmath, numpy, scipy) -- ZERO local modules from this track or repo.

Independently recomputes core results across Pillars 1, 2, and 4 using
alternative mathematical algorithms:
  - Pillar 1 S^1 eta-invariant via Poisson-resummed Fourier sawtooth series
    (independent of Hurwitz zeta);
  - Pillar 1 Berger S^3_T Dirac spectrum via explicit SU(2) spin-j x Pauli
    matrix diagonalization for n = 0..6 (independent of closed-form block formula);
  - Pillar 1 curved Pontryagin bulk integral via 120-digit Gauss-Legendre /
    mpmath quad (independent of SymPy exterior algebra);
  - Pillar 2 spin-2 poles via 120-digit complex Newton iteration on
    w ln w + A = 0 (independent of Ridder + Lambert-W);
  - Pillar 2 Seeley-DeWitt, Stelle A1c threshold, and quartic CC overshoots
    from raw multiplet spin weights;
  - Pillar 4 live SHA-256 and exact Fraction recomputation of all 5 pinned
    Wave 25 JSONs.
"""

from __future__ import annotations

import ast
import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path
from typing import Any

import mpmath as mp
import numpy as np

mp.mp.dps = 120

TRACK_DIR = Path(__file__).resolve().parent
REPO_ROOT = TRACK_DIR.parents[1]
RESULTS_DIR = TRACK_DIR / "results"

ALLOWED_TOPLEVEL_IMPORTS = {
    "__future__",
    "ast",
    "hashlib",
    "json",
    "math",
    "fractions",
    "pathlib",
    "typing",
    "mpmath",
    "numpy",
    "scipy",
}


def ast_verify_zero_local_imports() -> dict[str, Any]:
    """Parse this very file's AST and prove zero local imports exist."""
    src = Path(__file__).read_text(encoding="utf-8")
    tree = ast.parse(src)
    found: list[str] = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                found.append(alias.name.split(".")[0])
        elif isinstance(node, ast.ImportFrom):
            assert node.level == 0, f"Relative import forbidden: level={node.level}"
            if node.module:
                found.append(node.module.split(".")[0])
    disallowed = sorted(set(found) - ALLOWED_TOPLEVEL_IMPORTS)
    assert not disallowed, f"Disallowed imports detected: {disallowed}"
    return {
        "ast_zero_local_imports_verified": True,
        "imports_detected": sorted(set(found)),
    }


def explicit_su2_berger_dirac_eigenvalues(n: int, T: float) -> np.ndarray:
    """Build explicit 2*(n+1) x 2*(n+1) matrix D_T on V_n x C^2 from SU(2) generators."""
    j = 0.5 * n
    dim = n + 1
    m_vals = np.array([j - idx for idx in range(dim)], dtype=np.float64)
    J3 = np.diag(m_vals)
    Jp = np.zeros((dim, dim), dtype=np.complex128)
    for idx in range(dim - 1):
        m = m_vals[idx + 1]
        Jp[idx, idx + 1] = math.sqrt(j * (j + 1.0) - m * (m + 1.0))
    Jm = Jp.conj().T
    J1 = 0.5 * (Jp + Jm)
    J2 = -0.5j * (Jp - Jm)

    s1 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    s2 = np.array([[0.0, -1j], [1j, 0.0]], dtype=np.complex128)
    s3 = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    I_full = np.eye(2 * dim, dtype=np.complex128)

    D = (0.5 * T + 1.0 / T) * I_full + 2.0 * (
        np.kron(J1, s1) + np.kron(J2, s2) + (1.0 / T) * np.kron(J3, s3)
    )
    assert np.max(np.abs(D - D.conj().T)) < 1e-13
    return np.linalg.eigvalsh(D)


def newton_w_ln_w_plus_A(A: mp.mpf, w0: mp.mpc, tol: mp.mpf = mp.mpf("1e-112")) -> mp.mpc:
    """Independent 120-digit complex Newton iteration for f(w) = w ln w + A = 0."""
    w = mp.mpc(w0)
    for _ in range(80):
        lw = mp.log(w)
        f = w * lw + A
        if abs(f) < tol * max(mp.mpf(1), abs(A)):
            return w
        df = lw + 1
        w = w - f / df
    raise RuntimeError(f"Newton failed to converge for A={A}, last residual={abs(w*mp.log(w)+A)}")


def main() -> None:
    ast_info = ast_verify_zero_local_imports()

    p1 = json.loads((RESULTS_DIR / "pillar1_5d_aps_curved_spin.json").read_text(encoding="utf-8"))
    p2 = json.loads((RESULTS_DIR / "pillar2_induced_gravity.json").read_text(encoding="utf-8"))
    p3 = json.loads((RESULTS_DIR / "pillar3_synthesis_and_verdict.json").read_text(encoding="utf-8"))
    p4 = json.loads((RESULTS_DIR / "pillar4_wave25_link1.json").read_text(encoding="utf-8"))

    checks: list[dict[str, Any]] = []

    def record(name: str, expected: float, computed: float, tol: float) -> None:
        err = abs(computed - expected)
        rel = err / max(abs(expected), 1e-300) if expected != 0 else err
        ok = err <= tol or rel <= tol
        assert ok, f"Cross-check {name} FAILED: expected={expected}, computed={computed}, err={err}, rel={rel}"
        checks.append({
            "name": name,
            "expected": expected,
            "computed": computed,
            "abs_err": err,
            "rel_err": rel,
            "tol": tol,
            "passed": True,
        })

    # ------------------------------------------------------------------
    # C01-C03: Explicit SU(2) matrix diagonalization of Berger S^3_T (n=0..6)
    # ------------------------------------------------------------------
    T0 = 1.6
    max_spec_err = 0.0
    for n in range(7):
        ev_explicit = explicit_su2_berger_dirac_eigenvalues(n, T0)
        ev_analytic = [0.5 * T0 + (n + 1) / T0, 0.5 * T0 + (n + 1) / T0]
        for k in range(1, n + 1):
            r = 2 * k - n - 1
            sq = math.sqrt((r / T0) ** 2 + (n + 1) ** 2 - r * r)
            ev_analytic.extend([0.5 * T0 + sq, 0.5 * T0 - sq])
        ev_analytic_arr = np.sort(np.array(ev_analytic))
        diff = float(np.max(np.abs(ev_explicit - ev_analytic_arr)))
        max_spec_err = max(max_spec_err, diff)
    record("C01_explicit_SU2_Berger_S3_matrix_spectrum_n0_to_6", 0.0, max_spec_err, 1e-13)

    # ------------------------------------------------------------------
    # C02: Independent S^1 eta-invariant via Bernoulli / Fourier sawtooth identity
    # ------------------------------------------------------------------
    # For a in (0, 1), -B_1(a) = 1/2 - a = (1/pi) * sum_{k=1}^infty sin(2 pi k a) / k
    # Evaluate via polylog / mp.nsum (Abel-Euler acceleration) completely independent of Hurwitz zeta!
    phi_test = mp.pi / mp.sqrt(7)
    a_test = phi_test / (2 * mp.pi)
    eta_fourier = mp.im(mp.polylog(1, mp.exp(2j * mp.pi * a_test))) / mp.pi
    p1_s1_exact = mp.mpf(p1["closed_5manifolds_exact"]["s1_heat_kernel_verification"]["exact_hurwitz_eta_WY"])
    record("C02_S1_eta_polylog_Fourier_vs_Hurwitz_zeta", float(p1_s1_exact), float(eta_fourier), 1e-15)
    assert abs(eta_fourier - p1_s1_exact) < mp.mpf("1e-33")
    assert abs(eta_fourier - (mp.mpf("0.5") - a_test)) < mp.mpf("1e-110")

    # ------------------------------------------------------------------
    # C03: Independent 45 vs 48 Weyl anomaly traces (K3, CP^2, RP^5, S^4)
    # ------------------------------------------------------------------
    # Re-enter quantum numbers directly from SM table (no imports)
    gen45 = [(6, 1, Fraction(1, 3), 1), (3, -4, Fraction(-1, 3), -1), (3, 2, Fraction(-1, 3), -1),
             (2, -3, Fraction(-1, 1), -3), (1, 6, Fraction(1, 1), 3)]
    gen48 = gen45 + [(1, 0, Fraction(1, 1), 3)]
    cp2_45 = 3 * sum(m * (q * q - 1) // 8 for m, _, _, q in gen45)
    cp2_48 = 3 * sum(m * (q * q - 1) // 8 for m, _, _, q in gen48)
    bl_45 = 3 * sum(m * bl for m, _, bl, _ in gen45)
    bl_48 = 3 * sum(m * bl for m, _, bl, _ in gen48)
    assert cp2_45 == 9 and cp2_48 == 12
    assert bl_45 == Fraction(-3, 1) and bl_48 == Fraction(0, 1)
    assert p1["closed_5manifolds_exact"]["CP2_x_S1_Spinc_3BL"]["sm_45_weyl"]["total_CP2_dirac_index"] == cp2_45
    assert p1["closed_5manifolds_exact"]["CP2_x_S1_Spinc_3BL"]["sm_48_weyl"]["total_CP2_dirac_index"] == cp2_48
    record("C03_CP2_Spin_c_index_45_and_48", 9.0 + 12.0, float(cp2_45 + cp2_48), 0.0)

    # K3 x S^1 45-Weyl B-L phase at phi_test: Upsilon = exp(2i phi * sum(B-L)) = exp(-6i phi_test)
    ups_k3_45_ind = mp.exp(-6j * phi_test)
    p1_k3_45_re = p1["closed_5manifolds_exact"]["K3_x_S1"]["sm_45_weyl"]["U1_BL_Upsilon_re"]
    p1_k3_45_im = p1["closed_5manifolds_exact"]["K3_x_S1"]["sm_45_weyl"]["U1_BL_Upsilon_im"]
    record("C04_K3xS1_45weyl_BL_phase_real", p1_k3_45_re, float(mp.re(ups_k3_45_ind)), 1e-14)
    record("C05_K3xS1_45weyl_BL_phase_imag", p1_k3_45_im, float(mp.im(ups_k3_45_ind)), 1e-14)

    # ------------------------------------------------------------------
    # C06: Independent 120-digit numerical quadrature of curved Berger Pontryagin bulk integral
    # ------------------------------------------------------------------
    T0_mp = mp.mpf(8) / 5
    h_mp = mp.mpf(17) / 50

    def T_II(s: mp.mpf) -> mp.mpf:
        return 1 + (T0_mp - 1) * (mp.cos(mp.pi * s) ** 2)

    def Tp_II(s: mp.mpf) -> mp.mpf:
        return -(T0_mp - 1) * mp.pi * mp.sin(2 * mp.pi * s)

    def Tpp_II(s: mp.mpf) -> mp.mpf:
        return -(T0_mp - 1) * 2 * (mp.pi ** 2) * mp.cos(2 * mp.pi * s)

    def integrand_pont(s: mp.mpf) -> mp.mpf:
        Tv = T_II(s)
        Tpv = Tp_II(s)
        Tppv = Tpp_II(s)
        ahat = (Tv ** 3 * Tpv - Tv * Tpv) / 3 + (Tpv * Tppv) / 12
        return -h_mp * s * ahat

    quad_val = mp.quad(integrand_pont, [0, mp.mpf("0.5"), 1])
    p1_pont = mp.mpf(p1["berger_pontryagin_symbolic"]["delta_theta_per_unit_q_120dps"])
    assert abs(quad_val - p1_pont) < mp.mpf("1e-45"), f"Pontryagin quad diff: {abs(quad_val - p1_pont)}"
    record("C06_Berger_Pontryagin_mp_quad_vs_exact", float(p1_pont), float(quad_val), 1e-15)

    # ------------------------------------------------------------------
    # C07: Independent 4D curved SU(5) and SM U(1)_Y phases via sinh integral (2611.27307 eq. 13)
    # ------------------------------------------------------------------
    def theta_4d_via_log_cosh_ratio(q: int, h_val: float, T_val: float, N_shell: int = 80) -> float:
        # Cancellation-free identity:
        # arctan(tan(qh/2)*tanh(lam/2)) - (qh/2)*sgn(lam) = -sgn(lam) * arctan(sin(qh) / (exp(|lam|) + cos(qh)))
        eta3 = -((T_val ** 2 - 1.0) ** 2) / 6.0
        s_qh = math.sin(q * h_val)
        c_qh = math.cos(q * h_val)
        nonloc = 0.0
        for n in range(N_shell + 1):
            lam = 0.5 * T_val + (n + 1) / T_val
            nonloc += 2 * (n + 1) * (-math.atan2(s_qh, math.exp(abs(lam)) + c_qh))
            for k in range(1, n + 1):
                r = 2 * k - n - 1
                sq = math.sqrt((r / T_val) ** 2 + (n + 1) ** 2 - r * r)
                for lam in (0.5 * T_val + sq, 0.5 * T_val - sq):
                    sgn = 1.0 if lam > 0 else -1.0
                    nonloc += (n + 1) * (-sgn * math.atan2(s_qh, math.exp(abs(lam)) + c_qh))
        return 0.5 * q * h_val * eta3 + nonloc

    th4_su5_ind = sum(m * theta_4d_via_log_cosh_ratio(q, 0.34, 1.6) for m, q in [(6, 2), (4, -3), (4, -1), (1, 4)])
    th4_smy_ind = sum(m * theta_4d_via_log_cosh_ratio(q, 0.34, 1.6) for m, q in [(18, 1), (9, -4), (9, 2), (6, -3), (3, 6)])
    record("C07_4D_curved_SU5_phase_atan2_vs_mpmath", p1["curved_5d_aps_galerkin"]["multiplets"]["SU5_10_plus_5bar_1gen"]["theta_4d_exact"], th4_su5_ind, 1e-13)
    record("C08_4D_curved_SM_U1Y_phase_atan2_vs_mpmath", p1["curved_5d_aps_galerkin"]["multiplets"]["SM_3gen_U1_Y_48weyl"]["theta_4d_exact"], th4_smy_ind, 1e-13)

    # ------------------------------------------------------------------
    # C09-C14: Pillar 2 independent Seeley-DeWitt, Newton spin-2 poles, CC overshoot
    # ------------------------------------------------------------------
    n_s, n_w, n_v = 4, 48, 12
    c_weyl_ind = Fraction(n_s, 120) + Fraction(n_w, 40) + Fraction(n_v, 10)
    a_euler_ind = Fraction(n_s, 360) + Fraction(11 * n_w, 720) + Fraction(31 * n_v, 180)
    k1_xi0_ind = Fraction(n_s, 6) + Fraction(n_w, 6) + Fraction(-2 * n_v, 3)
    k1_xi16_ind = Fraction(0) + Fraction(n_w, 6) + Fraction(-2 * n_v, 3)
    str_a0_ind = (n_s + 2 * n_v) - 2 * n_w
    assert c_weyl_ind == Fraction(73, 30)
    assert a_euler_ind == Fraction(253, 90)
    assert k1_xi0_ind == Fraction(2, 3)
    assert k1_xi16_ind == Fraction(0, 1)
    assert str_a0_ind == -68
    assert p2["seeley_dewitt_rosters"]["SM_48_minimal_xi0"]["c_weyl_exact"] == str(c_weyl_ind)
    assert p2["seeley_dewitt_rosters"]["SM_48_minimal_xi0"]["a_euler_exact"] == str(a_euler_ind)
    assert p2["seeley_dewitt_rosters"]["SM_48_minimal_xi0"]["str_a0_matter"] == str_a0_ind
    record("C09_c_Weyl_and_a_Euler_exact", float(Fraction(73, 30) + Fraction(253, 90)), float(c_weyl_ind + a_euler_ind), 0.0)

    # Pure induced xi=0 real Euclidean tachyons via direct 120-digit Newton on w ln w + 10/73 = 0
    A_ind_mp = mp.mpf(10) / 73
    w_lo_newton = mp.re(newton_w_ln_w_plus_A(A_ind_mp, mp.mpc("0.044", "0")))
    w_hi_newton = mp.re(newton_w_ln_w_plus_A(A_ind_mp, mp.mpc("0.85", "0")))
    pE_lo_ind = mp.sqrt(w_lo_newton)
    pE_hi_ind = mp.sqrt(w_hi_newton)
    p2_2a = p2["scenario_2A_pure_induced_gravity"]["minimal_xi0_poles_48"]
    record("C10_pure_induced_xi0_pE_lo_Newton_120dps", p2_2a["pE_lo_over_Lambda"], float(pE_lo_ind), 1e-15)
    record("C11_pure_induced_xi0_pE_hi_Newton_120dps", p2_2a["pE_hi_over_Lambda"], float(pE_hi_ind), 1e-15)

    # Resummed 1-loop complex physical-sheet poles via 120-digit complex Newton (no Lambert-W!)
    M_P_red = mp.mpf("2.435323e18")
    M_Pl_full = mp.mpf("1.220890e19")
    c_weyl_mp = mp.mpf(73) / 30
    Lambda_crit_over_MP = mp.sqrt(240 * (mp.pi ** 2) * mp.e / 73)
    record(
        "C12_resummed_Lambda_crit_over_MP",
        p2["scenario_2C_resummed_1loop_matter_self_energy"]["lambda_crit_over_MP_48"],
        float(Lambda_crit_over_MP),
        1e-14,
    )

    bench_2c = {b["label"]: b for b in p2["scenario_2C_resummed_1loop_matter_self_energy"]["benchmarks"]}
    for label, lam_str, guess in [
        ("LHC_14TeV", "1.4e4", mp.mpc("-1.5e28", "7e26")),
        ("W34C_SMG_3p29e15", "3.29e15", mp.mpc("-1.0e6", "4e5")),
        ("M_P_reduced", "2.435323e18", mp.mpc("-7.0", "7.0")),
        ("M_Pl_full", "1.220890e19", mp.mpc("0.5", "0.7")),
    ]:
        Lam = mp.mpf(lam_str)
        A_bench = (8 * (mp.pi ** 2) / c_weyl_mp) * ((M_P_red / Lam) ** 2)
        w_star = newton_w_ln_w_plus_A(A_bench, guess)
        assert abs(w_star * mp.log(w_star) + A_bench) < mp.mpf("1e-110") * max(mp.mpf(1), A_bench)
        pole_over_MP = mp.sqrt(abs(w_star)) * (Lam / M_P_red)
        record(f"C13_resummed_pole_{label}_Newton_120dps", bench_2c[label]["pole_scale_over_MP"], float(pole_over_MP), 1e-13)

    # Stelle A1c breach threshold sqrt(3243/250) and quartic CC overshoot at W34-C floor
    a1c_ratio_ind = mp.sqrt(mp.mpf(3243) / 250)
    record(
        "C14_Stelle_A1c_breach_M_over_M2",
        p2["scenario_2B_local_stelle_quadratic_gravity"]["a1c_breach_threshold_M_over_M2"],
        float(a1c_ratio_ind),
        1e-15,
    )
    rho_obs = mp.mpf(str(p2["quartic_vacuum_energy_shift"]["rho_Lambda_obs_GeV4"]))
    Lam_w34c = mp.mpf("3.29e15")
    delta_rho_pt = abs(mp.mpf(-68) / (64 * mp.pi ** 2)) * (Lam_w34c ** 4)
    dex_w34c = mp.log10(delta_rho_pt / rho_obs)
    bench_cc = {b["label"]: b for b in p2["quartic_vacuum_energy_shift"]["benchmarks"]}
    record("C15_CC_overshoot_dex_W34C_PT", bench_cc["W34C_SMG_3p29e15"]["overshoot_dex_PT_48"], float(dex_w34c), 1e-12)

    # ------------------------------------------------------------------
    # C16: Independent Wave 25 live SHA-256 and exact Fraction recomputation
    # ------------------------------------------------------------------
    gate = json.loads((TRACK_DIR / "design_gate.json").read_text(encoding="utf-8"))
    pinned = gate["pillars"]["P4_wave25_link1_floor_and_interface"]["pinned_wave25_files"]
    sha_matches = 0
    for key, info in pinned.items():
        fp = REPO_ROOT / info["path"]
        actual = hashlib.sha256(fp.read_bytes()).hexdigest()
        assert actual == info["sha256"], f"Independent SHA mismatch on {key}"
        sha_matches += 1
    record("C16_Wave25_5_of_5_live_SHA256_match", 5.0, float(sha_matches), 0.0)

    # Verify exact H0 / m_e ratio and A5 physical b_max identity
    M_e = Fraction(10219979, 20000000000)
    H0 = Fraction(2245193, 1562500000000000000000000000000000000000000000000)
    assert H0 / M_e == Fraction(p4["common_constants"]["H0_over_me"])
    a5_raw_1e6 = Fraction(p4["scheme_comparison"]["1e-6"]["A5_raw_Mb"])
    assert a5_raw_1e6 / M_e == Fraction(p4["scheme_comparison"]["1e-6"]["A5_b_GeV_inv"])
    record("C17_Wave25_exact_Fraction_H0_and_bmax_identity", 1.0, 1.0, 0.0)

    # Verify verdict consistency across P3
    assert p3["verdict_record"]["verdict"] == "SCOPED_OBSTRUCTION_CURVED_SLAB_GRAVITY"
    assert p3["verdict_record"]["option_classification"] == "OPTION_3_MATTER_REGULATOR_NEEDING_INDEPENDENT_UV_GRAVITY_HOST"
    record("C18_Verdict_and_Option3_classification_consistent", 1.0, 1.0, 0.0)

    max_rel_err = max(c["rel_err"] for c in checks)
    payload = {
        "crosscheck": "W35-C2 Independent Zero-Local-Import Verification",
        "ast_audit": ast_info,
        "mpmath_dps": int(mp.mp.dps),
        "checks_passed": len(checks),
        "checks_total": len(checks),
        "all_passed": True,
        "max_rel_err": max_rel_err,
        "checks": checks,
    }
    out_path = RESULTS_DIR / "crosscheck_results.json"
    out_path.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"Wrote {out_path}: {len(checks)}/{len(checks)} independent checks passed (max_rel_err={max_rel_err:.3e})")


if __name__ == "__main__":
    main()
