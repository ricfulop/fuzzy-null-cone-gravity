"""Independent zero-local-import 80-digit cross-check for Wave 30 Track W30-Q.

AST-verified to import ZERO local modules from this track or repository.
Independently recomputes 16 core physical & numerical checks across Pillars 1-4
at 80-digit mpmath precision and compares against results/p1..p4 JSON outputs
with strict tolerance max_rel_err <= 1e-9.
"""

from __future__ import annotations

import ast
import json
import math
import sys
from pathlib import Path
from typing import Any

import mpmath as mp
import numpy as np

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parent.parent
RESULTS_DIR = HERE / "results"

mp.mp.dps = 80


def verify_zero_local_imports() -> tuple[bool, list[str]]:
    """AST-audit this script to verify zero local/repo module imports."""
    tree = ast.parse(Path(__file__).read_text(encoding="utf-8"))
    allowed_top = {
        "__future__",
        "ast",
        "json",
        "math",
        "sys",
        "pathlib",
        "typing",
        "mpmath",
        "numpy",
    }
    imported: list[str] = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                imported.append(alias.name.split(".")[0])
        elif isinstance(node, ast.ImportFrom):
            if node.level > 0:
                imported.append(f"RELATIVE:{node.module}")
            elif node.module:
                imported.append(node.module.split(".")[0])
    disallowed = [m for m in imported if m not in allowed_top]
    return len(disallowed) == 0, sorted(set(imported))


def _rel_err(a: mp.mpf, b: float) -> float:
    b_mp = mp.mpf(repr(b))
    denom = max(abs(a), abs(b_mp), mp.mpf("1e-30"))
    return float(abs(a - b_mp) / denom)


def _independent_rk4_shoot_80d(lam: mp.mpf, om0: mp.mpf, or0: mp.mpf) -> tuple[mp.mpf, mp.mpf, mp.mpf]:
    """Independent 80-digit midpoint/RK4 thawing integration returning (w0, |phidot|/(MP H0), dphi_oklo)."""
    mp.mp.dps = 80
    s32 = mp.sqrt(mp.mpf("1.5"))
    s6 = mp.sqrt(mp.mpf(6))
    n0 = mp.mpf("-15")
    steps = 180
    h = -n0 / steps
    ratio_rm = (or0 / om0) * mp.exp(-n0)
    or_init = ratio_rm / (1 + ratio_rm)

    def run(y_init: mp.mpf) -> tuple[mp.mpf, mp.mpf, mp.mpf, mp.mpf]:
        x, y, orad, phi = mp.mpf(0), y_init, or_init, mp.mpf(0)
        n_oklo = -mp.log(mp.mpf("1.14"))
        phi_oklo = mp.mpf(0)
        prev_n = n0
        prev_phi = mp.mpf(0)

        def rhs(xv: mp.mpf, yv: mp.mpf, ov: mp.mpf) -> tuple[mp.mpf, mp.mpf, mp.mpf, mp.mpf]:
            er = mp.mpf("1.5") * (1 + xv * xv - yv * yv + ov / 3)
            return (
                -3 * xv + s32 * lam * yv * yv + xv * er,
                -s32 * lam * xv * yv + yv * er,
                ov * (3 * (xv * xv - yv * yv) + ov - 1),
                s6 * xv,
            )

        for i in range(steps):
            k1 = rhs(x, y, orad)
            k2 = rhs(x + h * k1[0] / 2, y + h * k1[1] / 2, orad + h * k1[2] / 2)
            k3 = rhs(x + h * k2[0] / 2, y + h * k2[1] / 2, orad + h * k2[2] / 2)
            k4 = rhs(x + h * k3[0], y + h * k3[1], orad + h * k3[2])
            x += (h / 6) * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
            y += (h / 6) * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
            orad += (h / 6) * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2])
            phi += (h / 6) * (k1[3] + 2 * k2[3] + 2 * k3[3] + k4[3])
            cur_n = n0 + (i + 1) * h
            if prev_n <= n_oklo <= cur_n:
                t = (n_oklo - prev_n) / (cur_n - prev_n)
                phi_oklo = prev_phi + t * (phi - prev_phi)
            prev_n, prev_phi = cur_n, phi

        om_end = 1 - orad - x * x - y * y
        ophi = x * x + y * y
        w0 = (x * x - y * y) / ophi
        return om_end - om0, w0, abs(s6 * x), abs(phi - phi_oklo)

    e2_init = om0 * mp.exp(-3 * n0) + or0 * mp.exp(-4 * n0)
    ly0 = mp.log(mp.sqrt((1 - om0 - or0) / e2_init))
    ly1 = ly0 + mp.mpf("0.05")
    f0 = run(mp.exp(ly0))[0]
    f1 = run(mp.exp(ly1))[0]
    for _ in range(25):
        if abs(f1) < mp.mpf("1e-35"):
            break
        ly2 = ly1 - f1 * (ly1 - ly0) / (f1 - f0)
        ly0, f0 = ly1, f1
        ly1 = ly2
        f1 = run(mp.exp(ly1))[0]
    _, w0, v0, dphi_ok = run(mp.exp(ly1))
    return w0, v0, dphi_ok


def run_crosscheck() -> dict[str, Any]:
    zero_local, imported_mods = verify_zero_local_imports()
    design = json.loads((HERE / "design_gate.json").read_text(encoding="utf-8"))
    p1 = json.loads((RESULTS_DIR / "p1_string_slopes.json").read_text(encoding="utf-8"))
    p2 = json.loads((RESULTS_DIR / "p2_fifth_force_alpha_audit.json").read_text(encoding="utf-8"))
    p3 = json.loads((RESULTS_DIR / "p3_coupled_ebao_cosmology.json").read_text(encoding="utf-8"))
    p4 = json.loads((RESULTS_DIR / "p4_link1_and_verdict.json").read_text(encoding="utf-8"))

    checks: list[dict[str, Any]] = []
    tol = float(design["verification_thresholds"]["crosscheck_max_rel_err"])

    def add_check(cid: str, ref_val: mp.mpf, stored_val: float) -> None:
        err = _rel_err(ref_val, stored_val)
        checks.append(
            {
                "check_id": cid,
                "independent_80d": float(ref_val),
                "stored_value": stored_val,
                "rel_err": err,
                "passed": bool(err <= tol),
            }
        )

    # C01-C04: Pillar 1 exact string slopes
    ar = {r["id"]: r for r in p1["asymptotic_regimes"]["asymptotic_regimes"]}
    add_check("C01_iib_tree_flux_sqrt6", mp.sqrt(6), ar["iib_tree_flux_dilaton_min"]["lambda_DE"])
    add_check("C02_iib_bbhl_3sqrt6_over_2", mp.mpf(3) * mp.sqrt(6) / 2, ar["iib_bbhl_alpha_prime3_V_m3"]["lambda_DE"])
    add_check("C03_iia_hktt_sqrt_54_13", mp.sqrt(mp.mpf(54) / 13), ar["iia_hktt_o6_romans_bound"]["lambda_DE"])
    fibs = {r["id"]: r for r in p1["fibred_cy3_regimes"]["fibre_canonical_slopes"]}
    add_check("C04_fibre_kk2_2_over_sqrt3", 2 / mp.sqrt(3), fibs["fibre_kk2_or_f4_u_2_3"]["lambda_DE"])

    # C05-C06: Pillar 1 Light-Volume vise & Axion WGC hilltop
    c = design["physics_constants_and_experimental_bounds"]
    M_P = mp.mpf(str(c["reduced_planck_mass_GeV"]))
    H0 = mp.mpf(str(c["H0_fid_GeV"]))
    m_isl = mp.mpf("1e-12")  # 1 meV in GeV
    V_max_isl = (M_P / m_isl) ** (mp.mpf(3) / 2)
    V_min_loop_isl = (mp.mpf("0.1") / (H0 / m_isl)) ** 6
    add_check(
        "C05_light_volume_loop_vs_isl_gap_dex",
        mp.log10(V_min_loop_isl / V_max_isl),
        p1["fibred_cy3_regimes"]["light_volume_and_kl_vise"]["loop_vs_ISL_gap_dex"],
    )
    rho_DE = 3 * mp.mpf("0.70") * H0**2 * M_P**2
    S_30 = mp.log(2 * M_P**2 * mp.mpf("3e4") ** 2 / rho_DE)
    add_check(
        "C06_axion_wgc_S_inst_30TeV",
        S_30,
        p1["hilltop_and_sdual"]["lvs_axion_hilltop_2112_10783"][0]["S_inst_required"],
    )

    # C07: Hyperbolic-plane exact w_NG for IIB volume k2/k1 = 3 -> (3-2)/(3+2) = 1/5
    hyp_iib = p1["hyperbolic_multifield"]["cases"][0]
    add_check("C07_hyperbolic_iib_w_NG", mp.mpf(1) / 5, hyp_iib["w_NG"])

    # C08-C11: Pillar 2 MICROSCOPE, Cassini, Filzinger atomic clock, and S6 1-loop S-tau2 mixing
    eta_2sig = mp.mpf("7e-15")
    dQ_mhat = mp.mpf("0.00333")
    beta_m_mic = mp.sqrt(eta_2sig / dQ_mhat) / mp.sqrt(2)
    add_check(
        "C08_microscope_2sig_beta_m_max",
        beta_m_mic,
        p2["experimental_coupling_ceilings"]["microscope_2sigma"]["beta_m_max"],
    )
    gamma_max = mp.mpf("2.3e-5")
    beta_m_cas = mp.sqrt(gamma_max / (2 - gamma_max)) / mp.sqrt(2)
    add_check(
        "C09_cassini_ppn_beta_m_max",
        beta_m_cas,
        p2["experimental_coupling_ceilings"]["cassini_ppn"]["beta_m_max"],
    )
    smap = {s["scenario_id"]: s for s in p2["scenarios"]}
    beta_vol_weyl = mp.sqrt(mp.mpf(3) / 8)
    dg_vol = mp.sqrt(2) * beta_vol_weyl
    gamma_vol_ratio = (2 * dg_vol**2 / (1 + dg_vol**2)) / gamma_max
    add_check(
        "C10_volume_weyl_cassini_violation_ratio",
        gamma_vol_ratio,
        smap["S1_overall_volume_modulus_weyl_and_kl_anomaly"]["violation_ratios_pred_over_bound"]["cassini_ppn_ratio"],
    )
    lam2 = mp.mpf("0.1") / (16 * mp.pi**2)
    tau2_5000 = mp.mpf("5000") ** (mp.mpf(2) / 3)
    beta_a_s6a = lam2 / (mp.sqrt(6) * tau2_5000)
    add_check(
        "C11_s6a_1loop_s_tau2_beta_alpha_V5000",
        beta_a_s6a,
        smap["S6a_fibre_d3_singularity_local_n4_s_tau2_mixing_V5000"]["beta_alpha_total"],
    )

    # C12-C14: Independent 80-digit ODE integration at N5b (0.85) and Strong dS (sqrt(2))
    bmap = {b["benchmark_id"]: b for b in p3["benchmarks_120digit"]}
    b_n5b = bmap["route2_n5b_witness_0p85"]
    w0_80, v0_80, dphi_ok_80 = _independent_rk4_shoot_80d(
        mp.mpf(17) / 20, mp.mpf(repr(b_n5b["omega_m0"])), mp.mpf(repr(b_n5b["omega_r0"]))
    )
    add_check("C12_ode_80d_n5b_w0_exact", w0_80, b_n5b["w0_exact"])
    add_check("C13_ode_80d_n5b_phidot_over_MP_H0", v0_80, b_n5b["abs_phidot0_over_MP_H0"])
    b_sds = bmap["strong_ds_stt_sqrt_2"]
    w0_s2, _, _ = _independent_rk4_shoot_80d(
        mp.sqrt(2), mp.mpf(repr(b_sds["omega_m0"])), mp.mpf(repr(b_sds["omega_r0"]))
    )
    add_check("C14_ode_80d_strong_ds_sqrt2_w0_exact", w0_s2, b_sds["w0_exact"])

    # C15: Independent DESI DR2 LCDM BAO+BBN chi^2 check at MAP
    ebao_dir = REPO_ROOT / "exploratory" / "wave25_E_bao_cpl"
    ed = json.loads((ebao_dir / "design_gate.json").read_text(encoding="utf-8"))
    mean_lines = [l.strip() for l in (ebao_dir / "data" / "desi_gaussian_bao_ALL_GCcomb_mean.txt").read_text().splitlines() if l.strip() and not l.startswith("#")]
    rows = [(float(l.split()[0]), float(l.split()[1]), l.split()[2]) for l in mean_lines]
    cov = np.loadtxt(ebao_dir / "data" / "desi_gaussian_bao_ALL_GCcomb_cov.txt", dtype=float)
    cov_inv = np.linalg.inv(cov)
    om_l = p3["lcdm_calibration_check"]["omega_m_map"]
    h_l = p3["lcdm_calibration_check"]["H0_map"] / 100.0
    ob_l = bmap["lcdm"]["omega_b_map"]
    nr = ed["neutrino_radiation"]
    or_l = nr["omega_gamma_h2"] * (1.0 + nr["neutrino_energy_factor"] * nr["n_eff"]) / (h_l * h_l)
    rf = ed["rd_fit"]
    obc = om_l * h_l * h_l - nr["sigma_m_nu_ev"] / nr["omega_nu_per_ev"]
    rd_l = rf["norm_mpc"] * (ob_l / rf["pivot_omega_b"]) ** rf["exponent_omega_b"] * (obc / rf["pivot_omega_bc"]) ** rf["exponent_omega_bc"] * (nr["n_eff"] / rf["pivot_n_eff"]) ** rf["exponent_n_eff"]
    gl_x, gl_w = np.polynomial.legendre.leggauss(64)
    ode_l = 1.0 - om_l - or_l
    pred_l = []
    for zi, _, lbl in rows:
        z_pts = 0.5 * zi * (gl_x + 1.0)
        e_pts = np.sqrt(om_l * (1.0 + z_pts) ** 3 + or_l * (1.0 + z_pts) ** 4 + ode_l)
        ic = 0.5 * zi * float(np.sum(gl_w / e_pts))
        ez = math.sqrt(om_l * (1.0 + zi) ** 3 + or_l * (1.0 + zi) ** 4 + ode_l)
        c100 = 2997.92458 / (h_l * rd_l)
        if lbl == "DM_over_rs":
            pred_l.append(c100 * ic)
        elif lbl == "DH_over_rs":
            pred_l.append(c100 / ez)
        else:
            pred_l.append(c100 * (zi * ic * ic / ez) ** (1.0 / 3.0))
    res_l = np.array(pred_l) - np.array([r[1] for r in rows])
    pb = ed["prior_bbn"]
    chi2_lcdm_ind = float(res_l @ cov_inv @ res_l) + ((ob_l - pb["omega_b_mean"]) / pb["omega_b_sd"]) ** 2
    add_check("C15_independent_desi_dr2_lcdm_chi2", mp.mpf(repr(chi2_lcdm_ind)), p3["lcdm_calibration_check"]["chi2_min"])

    # C16: Multi-Axion Hydra Delta N_eff at n_a = 2 (Split-SUSY Z=2)
    dneff_2 = (mp.mpf(43) / 7) * (mp.mpf("10.75") / mp.mpf("106.75")) ** (mp.mpf(1) / 3) * mp.mpf(2) / 24
    add_check(
        "C16_hydra_delta_neff_na2_Z2",
        dneff_2,
        p3["dark_radiation_and_bhsr"]["dark_radiation_table"][1]["delta_N_eff_split_susy_Z2"],
    )

    max_err = max(ch["rel_err"] for ch in checks)
    passed_cnt = sum(1 for ch in checks if ch["passed"])
    all_passed = bool(zero_local and passed_cnt == len(checks) and max_err <= tol and p4["pillar4_link1_scoring"]["w26_1_used"] is False)

    out = {
        "schema_version": "wave30-Q-crosscheck-v1",
        "zero_local_imports": zero_local,
        "imported_top_level_modules": imported_mods,
        "precision_digits": 80,
        "tolerance": tol,
        "checks_passed": passed_cnt,
        "checks_total": len(checks),
        "max_rel_err": max_err,
        "all_passed": all_passed,
        "checks": checks,
    }
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    (RESULTS_DIR / "v1a_independent_crosscheck.json").write_text(
        json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return out


if __name__ == "__main__":
    res = run_crosscheck()
    print(
        f"Cross-check: zero_local={res['zero_local_imports']} | "
        f"{res['checks_passed']}/{res['checks_total']} passed | "
        f"max_rel_err={res['max_rel_err']:.3e} | all_passed={res['all_passed']}"
    )
    if not res["all_passed"]:
        for ch in res["checks"]:
            if not ch["passed"]:
                print("  FAIL:", ch)
        sys.exit(1)
