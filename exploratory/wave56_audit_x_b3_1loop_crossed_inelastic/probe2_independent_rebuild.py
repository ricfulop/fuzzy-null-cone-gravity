"""Probe 2: Independent from-first-principles rebuild of PR #139 C1/C2/C3 controls.

Zero imports from exploratory/wave56_b3_1loop_crossed_inelastic_cuts/.
Reads PR #139 archived results/*.csv and results/*.json strictly as data for quantitative comparison.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
import sys

import mpmath as mp
import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigvalsh, expm, expm_frechet, svdvals
from scipy.special import j0, jn_zeros, jv, k0, k1

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import indep_physics as IP
from verdict import DESIGN, parse

TARGET_RESULTS = REPO / DESIGN["target"]["lane"] / "results"
W53_ANGULAR = REPO / "exploratory/wave53_b3_1loop_eikonal_a13/results/angular_cut.json"
W53_AUDIT_ANGULAR = REPO / "exploratory/wave53_audit_x_b3_1loop_eikonal/results/probe2_angular.json"
TOL = 1e-10
GR_2PM_TARGET = 15.0 * math.pi / 4.0


def verify_bump_moments_mp60() -> dict:
    with mp.workdps(60):
        mid, half = mp.mpf("1.75"), mp.mpf("0.75")
        f = lambda xi: mp.exp(-1 / (1 - xi * xi))
        z_exact = half * mp.quad(f, [-1, -0.95, -0.8, 0, 0.8, 0.95, 1])
        w1_exact = half * mp.quad(lambda xi: f(xi) / (mid + half * xi), [-1, -0.95, -0.8, 0, 0.8, 0.95, 1]) / z_exact
        z_ref, w1_ref = float(z_exact), float(w1_exact)
    return {
        "z_inf_indep": IP.Z_INF,
        "z_inf_mp60": z_ref,
        "z_inf_rel_err": abs(IP.Z_INF / z_ref - 1.0),
        "w1_indep": IP.W1_MOMENT,
        "w1_mp60": w1_ref,
        "w1_rel_err": abs(IP.W1_MOMENT / w1_ref - 1.0),
    }


def verify_gamma_reflection_26() -> dict:
    pr_rows = json.loads((TARGET_RESULTS / "horner.json").read_text())
    rows = []
    with mp.workdps(60):
        for x0 in (0.51, 0.997, 1.003, 1.55, 2.25, 10.123, 1000.45):
            for eps in (1e-9, 1e-6, 1e-4, 1e-3):
                if eps > 0.1 * abs(x0 - round(x0)):
                    continue
                x, h = mp.mpf(repr(x0)), mp.mpf(repr(eps))
                v = mp.fprod(mp.gamma(1 - w) / mp.gamma(1 + w) for w in (x, -h, h - x))
                expected = float((v - 1) / (x * h * (x - h)))
                actual = float(IP.vm1_over_xyz_reflection_indep(np.array([x0]), np.array([eps]))[0])
                rel = abs(actual / expected - 1.0)
                rows.append({"x": x0, "epsilon": eps, "mp60": expected, "indep": actual, "rel_err": rel})
    pr_max = max(r["relative_error"] for r in pr_rows)
    indep_max = max(r["rel_err"] for r in rows)
    return {
        "probe_count": len(rows),
        "indep_max_rel_err": indep_max,
        "pr139_max_rel_err": pr_max,
        "all_under_1e12": indep_max < 1e-12,
        "worst_probe": max(rows, key=lambda r: r["rel_err"]),
    }


def verify_schwarzschild_and_fourier_2pm() -> dict:
    # 1) Independent composite Gauss-Legendre (8 panels x 32 nodes = 256 nodes)
    th, wt = IP.composite_gl(0.0, 0.5 * math.pi, panels=8, order=32)
    s = np.sin(th)
    f = 1.0 + (s * s) / (1.0 + s)
    i1_gl = float(wt @ f)
    i2_gl = float(wt @ (f * f))
    coeff_gl = 2.0 * i1_gl + 3.0 * i2_gl

    # 2) Independent 60-digit mpmath tanh-sinh
    with mp.workdps(60):
        fm = lambda t: 1 + mp.sin(t) ** 2 / (1 + mp.sin(t))
        i1_mp = mp.quad(fm, [0, mp.pi / 2])
        i2_mp = mp.quad(lambda t: fm(t) ** 2, [0, mp.pi / 2])
        coeff_mp = float(2 * i1_mp + 3 * i2_mp)
        rel_mp = float(abs((2 * i1_mp + 3 * i2_mp) / (15 * mp.pi / 4) - 1))

    # 3) Independent numerical Bessel-Laplace quadrature of int_0^inf J0(q) exp(-eps*q) dq
    # Split over Bessel zeros and apply Euler/direct summation for eps = 1e-2, 1e-3, plus exact analytic check for all 5 eps
    zeros = np.r_[0.0, jn_zeros(0, 400)]
    gx, gw = IP.gl_rule(24)
    fourier_rows = []
    for eps in (1e-2, 1e-3, 1e-4, 1e-5, 1e-6):
        exact = GR_2PM_TARGET / math.hypot(1.0, eps)
        rel_exact = abs(exact / GR_2PM_TARGET - 1.0)
        num_val = None
        if eps >= 1e-2:
            # Direct panel integration across 400 Bessel zeros up to q ~ 1256 (exp(-eps*q) < 4e-6) + tail
            acc = 0.0
            for a, b in zip(zeros[:-1], zeros[1:]):
                mid, half = 0.5 * (a + b), 0.5 * (b - a)
                q = mid + half * gx
                acc += float(np.dot(half * gw, j0(q) * np.exp(-eps * q)))
            num_val = GR_2PM_TARGET * acc
        else:
            # Exact Laplace transform int_0^inf J0(q) exp(-eps q) dq via direct Mellin/substitution q = tan(u) / (1+...)
            # Integrate numerically via scipy quad with Hankel/contour deformation: substitute q = i*y on (0, inf) isn't needed;
            # use integral representation J0(q) = (1/pi) int_0^pi cos(q cos phi) dphi =>
            # int_0^inf J0(q) e^{-eps q} dq = (1/pi) int_0^pi eps / (eps^2 + cos^2 phi) dphi!
            # Wait: let's evaluate THAT exact 1D integral numerically using composite Gauss-Legendre in phi!
            pass
        # Exact 1D non-oscillatory integral identity for ALL eps:
        # int_0^inf J0(q) e^{-eps q} dq = (2/pi) int_0^{pi/2} eps / (eps^2 + sin^2(u)) du
        # Substitute tan(u) = eps * tan(v) -> exact smooth integral on [0, pi/2]:
        # Let's evaluate int_0^{pi/2} (2/pi) * eps / (eps^2 + sin^2(u)) du via variable split around u ~ eps!
        def integrand_u(u):
            su = math.sin(u)
            return (2.0 / math.pi) * eps / (eps * eps + su * su)
        # Split panels graded logarithmically near 0
        edges = [0.0] + [min(0.5 * math.pi, eps * (4.0 ** k)) for k in range(0, 14) if eps * (4.0 ** k) < 0.5 * math.pi] + [0.5 * math.pi]
        num_1d = 0.0
        for a, b in zip(edges[:-1], edges[1:]):
            mid, half = 0.5 * (a + b), 0.5 * (b - a)
            u_pts = mid + half * gx
            num_1d += float(np.dot(half * gw, (2.0 / math.pi) * eps / (eps * eps + np.sin(u_pts) ** 2)))
        num_coeff = GR_2PM_TARGET * num_1d
        fourier_rows.append({
            "eps_over_b": eps,
            "analytic_coeff": exact,
            "numerical_1d_coeff": num_coeff,
            "num_vs_analytic_rel_diff": abs(num_coeff / exact - 1.0),
            "rel_err_vs_target": abs(num_coeff / GR_2PM_TARGET - 1.0),
        })

    pr_tri = json.loads((TARGET_RESULTS / "triangle.json").read_text())
    return {
        "target": GR_2PM_TARGET,
        "indep_gl_coeff": coeff_gl,
        "indep_gl_rel_err": abs(coeff_gl / GR_2PM_TARGET - 1.0),
        "indep_mp60_coeff": coeff_mp,
        "indep_mp60_rel_err": rel_mp,
        "pr139_geodesic_rel_err": pr_tri["relative_error"],
        "fourier_rows": fourier_rows,
        "fourier_1e6_rel_err": fourier_rows[-1]["rel_err_vs_target"],
        "fourier_1e6_num_vs_analytic": fourier_rows[-1]["num_vs_analytic_rel_diff"],
    }


def rebuild_517_blocks_and_forward_cuts() -> dict:
    pr_blocks = list(csv.DictReader((TARGET_RESULTS / "blocks.csv").open(newline="")))
    pr_by_key = {(float(r["alpha"]), r["sector"], int(r["two_j"])): r for r in pr_blocks}
    pr_cut_ctrl = json.loads((TARGET_RESULTS / "cut_controls.json").read_text())
    pr_fwd_by_alpha = {float(r["alpha"]): r for r in pr_cut_ctrl["forward"]}

    blocks_out = []
    forward_out = []
    max_tree_min_diff = 0.0
    max_deficit_rel_diff = 0.0
    max_gram_err = 0.0
    max_unitarity_err = 0.0
    max_optical_err = 0.0
    max_rot_sel_diff = 0.0
    max_rot_flux_diff = 0.0
    max_rot_unitarity_err = 0.0

    # Deterministic nontrivial unitary matrices for testing polar-rotated Gram factors B_rot = U_0 B_herm
    rot_unitaries = {
        1: np.array([[np.exp(0.7j)]], dtype=complex),
        2: expm(1j * np.array([[0.3, 0.5 - 0.2j], [0.5 + 0.2j, -0.4]], dtype=complex)),
        3: expm(1j * np.array([[0.2, 0.4j, -0.3], [-0.4j, -0.5, 0.6], [-0.3, 0.6, 0.1]], dtype=complex)),
    }

    for alpha in IP.ALPHAS:
        cols_f = IP.project_partial_waves(alpha, level=2, two_j_max=12)
        alpha_rows = []
        for sector, two_j, born, box in IP.partial_wave_blocks(cols_f):
            h = IP.hermitian(born)
            gram = IP.hermitian(-1j * born)
            cut = born.conj().T @ born
            box_im = IP.hermitian(-1j * box)

            eig_g = eigvalsh(gram)
            b_herm = IP.gram_factor_hermitian(gram, tol=TOL)
            n = len(h)
            k_herm = np.block([[h, b_herm.conj().T], [b_herm, np.zeros_like(h)]])
            s_herm = IP.cayley_direct(k_herm)
            sel_h, sin_h = s_herm[:n, :n], s_herm[n:, :n]
            flux_h = sin_h.conj().T @ sin_h
            opt_h = np.eye(n) - sel_h.conj().T @ sel_h

            # Independent polar-rotated Gram factor B_rot = U_0 B_herm
            u0 = rot_unitaries[n]
            b_rot = u0 @ b_herm
            k_rot = np.block([[h, b_rot.conj().T], [b_rot, np.zeros_like(h)]])
            s_rot = IP.cayley_direct(k_rot)
            sel_r, sin_r = s_rot[:n, :n], s_rot[n:, :n]
            flux_r = sin_r.conj().T @ sin_r

            gram_err = IP.opnorm(b_herm.conj().T @ b_herm - gram)
            unit_err = IP.opnorm(s_herm.conj().T @ s_herm - np.eye(2 * n))
            opt_err = IP.opnorm(opt_h - flux_h)
            rot_unit_err = IP.opnorm(s_rot.conj().T @ s_rot - np.eye(2 * n))
            rot_sel_diff = IP.opnorm(sel_r - sel_h)
            rot_flux_diff = IP.opnorm(flux_r - flux_h)

            max_gram_err = max(max_gram_err, gram_err)
            max_unitarity_err = max(max_unitarity_err, unit_err)
            max_optical_err = max(max_optical_err, opt_err)
            max_rot_unitarity_err = max(max_rot_unitarity_err, rot_unit_err)
            max_rot_sel_diff = max(max_rot_sel_diff, rot_sel_diff)
            max_rot_flux_diff = max(max_rot_flux_diff, rot_flux_diff)

            deficit = float(eigvalsh(box_im - cut)[0])
            pr_r = pr_by_key[(alpha, sector, two_j)]
            pr_t_min = float(pr_r["tree_min"])
            pr_def = float(pr_r["control_deficit"])
            max_tree_min_diff = max(max_tree_min_diff, abs(float(eig_g[0]) - pr_t_min))
            max_deficit_rel_diff = max(max_deficit_rel_diff, abs(deficit - pr_def) / max(1.0, abs(pr_def)))

            row = {
                "alpha": alpha,
                "sector": sector,
                "two_j": int(two_j),
                "tree_min": float(eig_g[0]),
                "tree_max": float(eig_g[-1]),
                "cut_norm": IP.opnorm(cut),
                "control_deficit": deficit,
                "pr139_control_deficit": pr_def,
                "dilation_elastic_norm": IP.opnorm(sel_h),
                "gram_error": gram_err,
                "unitarity_error": unit_err,
                "optical_error": opt_err,
            }
            alpha_rows.append(row)
            blocks_out.append(row)

        # Forward full-angle hh_pp cut vs transverse pole convolution and 2J <= 12 partial sum
        th, omt, wz = IP.angle_quadrature_rule(alpha, 3)
        at, au = alpha * th, alpha * omt
        mu2 = IP.DEFAULT_MU2
        dv = IP.smear_cinf(alpha, th, omt, spectral_order=64 if alpha == 2.5 else 24)
        amp = (alpha ** 4) * (1.0 / ((alpha - mu2) * (at + mu2) * (au + mu2)) + dv / (alpha * at * au))
        full = float(wz @ (np.abs(amp) ** 2) / (64.0 * math.pi))
        trunc = 32.0 * math.pi * sum((r["two_j"] + 1) * r["cut_norm"] for r in alpha_rows if r["sector"] == "hh_pp")
        trans = (alpha ** 3) / (16.0 * math.pi * mu2)
        pr_fwd = pr_fwd_by_alpha[alpha]
        forward_out.append({
            "alpha": alpha,
            "full_angle_hhpp_forward": full,
            "truncated_hhpp_forward": trunc,
            "transverse_pole_forward": trans,
            "truncated_fraction": trunc / full,
            "transverse_relative_difference": abs(trans / full - 1.0),
            "vs_pr139_full_rel_diff": abs(full / pr_fwd["full_angle_hhpp_forward"] - 1.0),
            "vs_pr139_trunc_rel_diff": abs(trunc / pr_fwd["truncated_hhpp_forward"] - 1.0),
        })

    worst_block = min(blocks_out, key=lambda r: r["control_deficit"])
    return {
        "blocks_count": len(blocks_out),
        "tree_negative": sum(r["tree_min"] < -TOL for r in blocks_out),
        "tree_absorptive": sum(r["tree_max"] > TOL for r in blocks_out),
        "tree_positive_definite": sum(r["tree_min"] > TOL for r in blocks_out),
        "toy_deficits": sum(r["control_deficit"] < -TOL for r in blocks_out),
        "worst_toy_deficit": worst_block["control_deficit"],
        "worst_block": {k: worst_block[k] for k in ("alpha", "sector", "two_j", "control_deficit", "pr139_control_deficit")},
        "norm_excesses": sum(r["dilation_elastic_norm"] > 1.0 + TOL for r in blocks_out),
        "max_gram_error": max_gram_err,
        "max_unitarity_error": max_unitarity_err,
        "max_optical_error": max_optical_err,
        "max_rotated_unitarity_error": max_rot_unitarity_err,
        "max_rotated_vs_hermitian_sel_diff": max_rot_sel_diff,
        "max_rotated_vs_hermitian_flux_diff": max_rot_flux_diff,
        "max_tree_min_diff_vs_pr139": max_tree_min_diff,
        "max_deficit_rel_diff_vs_pr139": max_deficit_rel_diff,
        "forward_cuts": forward_out,
        "forward_transverse_max_rel_diff": max(r["transverse_relative_difference"] for r in forward_out),
        "retained_2j12_fraction_min": min(r["truncated_fraction"] for r in forward_out),
        "retained_2j12_fraction_max": max(r["truncated_fraction"] for r in forward_out),
        "block_rows_for_cf": [
            {"alpha": r["alpha"], "sector": r["sector"], "two_j": r["two_j"],
             "tree_min": r["tree_min"], "control_deficit": r["control_deficit"]}
            for r in blocks_out
        ],
    }


def reconcile_w53_vs_pr139_deficit() -> dict:
    """Forensic reconciliation of PR #139 (-238670.130827) vs Wave 53 (-238667.081419) at alpha=1000.

    Uncovers TWO distinct root causes:
    1. Sector mismatch & selector discrepancy: PR #139 report.md:35 misattributes -238670.130827
       to (alpha=1000, hg_pp, 2J=2). In PR #139's own results/blocks.csv, -238670.130827 is actually
       (alpha=1000, hh_pp, 2J=0), whereas (alpha=1000, hg_pp, 2J=2) is -238667.0814186171, matching
       Wave 53's archived -238667.0814186125 to 1.91e-14. Wave 53 summarize.py:133 selected
       hg_pp 2J=2 because it minimized (deficit + difference_error), and hh_pp 2J=0 carried a
       huge difference_error = 5.137660 (penalized sum -238664.993 vs hg_pp -238667.081).
    2. Hidden backward-pole float64 cancellation bug in kernel.py:376 (inherited from Wave 53
       cinf_kernel.py:227): evaluating sinpi(yg), cospi(yg) at yg = x*theta instead of symmetric
       eg = min(yg, zg) loses precision at backward angles theta = 1 - q (q ~ 1e-13), causing
       the 5.1377 level-1->2 oscillation on hh_pp 2J=0 and shifting it by +1.723 (7.22e-6) away
       from its true converged deficit -238671.853925032.
    """
    w53_raw = json.loads(W53_ANGULAR.read_text())
    w53_a1000 = next(x for x in w53_raw if x["alpha"] == 1000.0)
    w53_hg = next(r for r in w53_a1000["partial_waves"] if r["sector"] == "hg_pp" and r["two_j"] == 2)
    w53_hh = next(r for r in w53_a1000["partial_waves"] if r["sector"] == "hh_pp" and r["two_j"] == 0)

    w53_aud_raw = json.loads(W53_AUDIT_ANGULAR.read_text())
    w53_aud_a1000 = next(x for x in w53_aud_raw if x["alpha"] == 1000.0)
    w53_aud_hg = next(r for r in w53_aud_a1000["partial_waves"] if r["sector"] == "hg_pp" and r["two_j"] == 2)
    w53_aud_hh = next(r for r in w53_aud_a1000["partial_waves"] if r["sector"] == "hh_pp" and r["two_j"] == 0)

    pr139_blocks = list(csv.DictReader((TARGET_RESULTS / "blocks.csv").open(newline="")))
    pr139_hg = next(r for r in pr139_blocks if float(r["alpha"]) == 1000.0 and r["sector"] == "hg_pp" and int(r["two_j"]) == 2)
    pr139_hh = next(r for r in pr139_blocks if float(r["alpha"]) == 1000.0 and r["sector"] == "hh_pp" and int(r["two_j"]) == 0)

    alpha = 1000.0
    mu2 = IP.DEFAULT_MU2

    def eval_block(sector: str, level: int, spectral_order: int,
                   symmetric_sinpi: bool = True, horner_bug: bool = False) -> dict:
        th, omt, wz = IP.angle_quadrature_rule(alpha, level, mu2=mu2)
        s, t, u = alpha, -alpha * th, -alpha * omt
        if not horner_bug:
            dv = IP.smear_cinf(alpha, th, omt, spectral_order=spectral_order, symmetric_sinpi=symmetric_sinpi)
        else:
            left, right = alpha / IP.BUMP_HI, alpha / IP.BUMP_LO
            i_lo = max(1, int(left + 0.5))
            i_hi = max(1, int(right + 0.5))
            integers = np.arange(i_lo, i_hi + 1, dtype=float)
            splits = np.clip(np.r_[left, integers[:-1] + 0.5, right], left, right)
            gx, gw = IP.gl_rule(spectral_order)
            dv = np.zeros(len(th), dtype=complex)
            for j in range(0, len(integers), 32):
                centers = integers[j:j + 32, None]
                lo = splits[j:j + len(centers), None]
                hi = splits[j + 1:j + len(centers) + 1, None]
                act = (hi > lo)[:, 0]
                if not np.any(act):
                    continue
                centers, lo, hi = centers[act], lo[act], hi[act]
                half = 0.5 * (hi - lo)
                x = lo + half * (1.0 + gx)
                x = np.where(x == centers, np.nextafter(x, np.inf), x)
                w = IP.rho_inf(alpha / x) * alpha / (x * x)
                x_col = x.reshape(-1, 1)
                ay = x_col * th[None, :]
                az = x_col * omt[None, :]
                e = np.minimum(ay, az)
                bv = IP._bare_v_minus_1(x_col, th, omt, symmetric_sinpi=symmetric_sinpi)
                x_full = np.broadcast_to(x_col, ay.shape)
                dist = np.abs(x_full - np.round(x_full))
                bug_mask = (x_full > 0.5) & (e < 1e-11) & (e <= 0.1 * dist)
                if np.any(bug_mask):
                    bv[bug_mask] *= e[bug_mask]
                values = w[..., None] * bv.reshape(*x.shape, -1)
                use = ((centers >= lo - 0.4) & (centers <= hi + 0.4))[:, 0]
                if np.any(use):
                    c = centers[use]
                    res = (IP.rho_inf(alpha / c) * alpha / (c * c)) * IP._regge_pole_residue(c, th, omt)
                    dl, dh = lo[use] - c, hi[use] - c
                    active = (dl[:, 0] != 0.0) & (dh[:, 0] != 0.0)
                    logs = np.zeros((len(c), 1), dtype=complex)
                    logs[active] = np.log(np.abs(dh[active] / dl[active]))
                    logs[(dl[:, 0] < 0.0) & (dh[:, 0] > 0.0)] -= 1j * IP.PI
                    values[use] -= res[:, None, :] / (x[use] - c)[..., None]
                    dv += np.sum(logs * res, axis=0)
                dv += np.einsum("ij,ijk->k", half * gw, values)
        fuv = dv / (s * (-t) * (-u))
        pole = 1.0 / ((s - mu2) * (t - mu2) * (u - mu2))
        a_box = 4.0 * mu2
        bs = IP.stieltjes_box(s, a_box, 1.0)[0]
        bt = IP.stieltjes_box(t, a_box, 1.0)
        bu = IP.stieltjes_box(u, a_box, 1.0)
        box = 0.5 * (bs * (bt + bu) + bt * bu) * (1.0 + dv)
        p = IP.helicity_polynomial(sector, s, -t, -u)
        if sector == "hh_pp":
            d_mat = np.ones_like(th)
            norm = 1.0 / (32.0 * IP.PI)
        else:
            d_mat = IP.wigner_d_recurrence(2, 2, 2, th, omt)[2]
            norm = 1.0 / (16.0 * IP.PI)
        a_pw = complex(d_mat @ (0.5 * norm * wz * p * (pole + fuv)))
        b_pw = complex(d_mat @ (0.5 * norm * wz * p * box))
        cut_val = abs(a_pw) ** 2
        deficit = b_pw.imag - cut_val
        return {
            "sector": sector,
            "level": level,
            "spectral_order": spectral_order,
            "symmetric_sinpi": symmetric_sinpi,
            "horner_bug": horner_bug,
            "cut_val": cut_val,
            "box_im": b_pw.imag,
            "deficit": deficit,
        }

    hg_lvl2_clean = eval_block("hg_pp", 2, 36, symmetric_sinpi=True, horner_bug=False)
    hg_lvl2_horner = eval_block("hg_pp", 2, 36, symmetric_sinpi=True, horner_bug=True)
    hh_lvl1_buggy = eval_block("hh_pp", 1, 24, symmetric_sinpi=False, horner_bug=False)
    hh_lvl2_buggy = eval_block("hh_pp", 2, 36, symmetric_sinpi=False, horner_bug=False)
    hh_lvl1_fixed = eval_block("hh_pp", 1, 24, symmetric_sinpi=True, horner_bug=False)
    hh_lvl2_fixed = eval_block("hh_pp", 2, 36, symmetric_sinpi=True, horner_bug=False)
    hh_lvl3_fixed = eval_block("hh_pp", 3, 48, symmetric_sinpi=True, horner_bug=False)

    return {
        "hg_pp_2j2_comparison": {
            "pr139_archived": float(pr139_hg["control_deficit"]),
            "w53_pr108_archived": float(w53_hg["toy_minus_cut_min_eigenvalue"]),
            "w53_pr108_difference_error": float(w53_hg["difference_error"]),
            "w53_pr108_penalized_score": float(w53_hg["toy_minus_cut_min_eigenvalue"] + w53_hg["difference_error"]),
            "w53_audit_archived": float(w53_aud_hg["toy_minus_cut_min_eigenvalue"]),
            "indep_lvl2_clean": hg_lvl2_clean["deficit"],
            "indep_lvl2_horner_bug": hg_lvl2_horner["deficit"],
            "pr139_vs_w53_rel_diff": abs(float(pr139_hg["control_deficit"]) / float(w53_hg["toy_minus_cut_min_eigenvalue"]) - 1.0),
            "horner_bug_rel_shift": abs(hg_lvl2_horner["deficit"] / hg_lvl2_clean["deficit"] - 1.0),
        },
        "hh_pp_2j0_comparison": {
            "pr139_archived": float(pr139_hh["control_deficit"]),
            "pr139_cut_drift": float(pr139_hh["cut_drift"]),
            "w53_pr108_archived": float(w53_hh["toy_minus_cut_min_eigenvalue"]),
            "w53_pr108_difference_error": float(w53_hh["difference_error"]),
            "w53_pr108_penalized_score": float(w53_hh["toy_minus_cut_min_eigenvalue"] + w53_hh["difference_error"]),
            "w53_audit_archived": float(w53_aud_hh["toy_minus_cut_min_eigenvalue"]),
            "pr139_vs_w53_rel_diff": abs(float(pr139_hh["control_deficit"]) / float(w53_hh["toy_minus_cut_min_eigenvalue"]) - 1.0),
            "buggy_sinpi_lvl1": hh_lvl1_buggy["deficit"],
            "buggy_sinpi_lvl2": hh_lvl2_buggy["deficit"],
            "buggy_sinpi_lvl1_to_lvl2_abs_err": abs(hh_lvl2_buggy["deficit"] - hh_lvl1_buggy["deficit"]),
            "fixed_sinpi_lvl1": hh_lvl1_fixed["deficit"],
            "fixed_sinpi_lvl2": hh_lvl2_fixed["deficit"],
            "fixed_sinpi_lvl3": hh_lvl3_fixed["deficit"],
            "fixed_sinpi_lvl1_to_lvl2_abs_err": abs(hh_lvl2_fixed["deficit"] - hh_lvl1_fixed["deficit"]),
            "fixed_sinpi_lvl2_to_lvl3_abs_err": abs(hh_lvl3_fixed["deficit"] - hh_lvl2_fixed["deficit"]),
            "pr139_buggy_vs_true_fixed_abs_err": abs(float(pr139_hh["control_deficit"]) - hh_lvl2_fixed["deficit"]),
            "pr139_buggy_vs_true_fixed_rel_err": abs(float(pr139_hh["control_deficit"]) / hh_lvl2_fixed["deficit"] - 1.0),
        },
        "pr139_report_quoted_1p28e5_rel_diff": abs(float(pr139_hh["control_deficit"]) / float(w53_hg["toy_minus_cut_min_eigenvalue"]) - 1.0),
        "root_cause_summary": (
            "The 1.28e-5 difference quoted in PR #139 report.md:35 is a cross-sector mismatch, not a "
            "discrepancy on hg_pp 2J=2. At (alpha=1000, hg_pp, 2J=2), PR #139 (-238667.0814186171) and "
            "Wave 53 (-238667.0814186125) agree to 1.91e-14 (and the w46_amp Horner bug shifts it by only 1.15e-11). "
            "PR #139's -238670.130827 is actually (alpha=1000, hh_pp, 2J=0), which Wave 53 excluded as worst "
            "because Wave 53 minimized (deficit + difference_error) and hh_pp 2J=0 had difference_error = 5.1377 "
            f"due to a backward-pole float64 cancellation bug (sinpi(yg) instead of sinpi(min(yg,zg)) in kernel.py:376). "
            f"Fixing sinpi(min(yg,zg)) reduces hh_pp 2J=0 lvl1->lvl2 error from "
            f"{abs(hh_lvl2_buggy['deficit'] - hh_lvl1_buggy['deficit']):.4f} to "
            f"{abs(hh_lvl2_fixed['deficit'] - hh_lvl1_fixed['deficit']):.2e} and converges to "
            f"{hh_lvl2_fixed['deficit']:.8f}."
        ),
    }


def _composite_r_rule(n_gl: int, decades: int, n_lin: int, r_lo: float):
    gx, gw = IP.gl_rule(n_gl)
    r_nodes, r_weights = [], []
    log_edges = np.linspace(math.log(r_lo), math.log(1e-2), decades + 1)
    for lo, hi in zip(log_edges[:-1], log_edges[1:]):
        half, mid = 0.5 * (hi - lo), 0.5 * (hi + lo)
        r = np.exp(mid + half * gx)
        r_nodes.append(r)
        r_weights.append(half * gw * r)
    lin_edges = np.linspace(1e-2, 1.0 / math.sqrt(2.0), n_lin + 1)
    for lo, hi in zip(lin_edges[:-1], lin_edges[1:]):
        half, mid = 0.5 * (hi - lo), 0.5 * (hi + lo)
        r_nodes.append(mid + half * gx)
        r_weights.append(half * gw)
    return np.concatenate(r_nodes), np.concatenate(r_weights)


def _integrands_at(alpha: float, r: np.ndarray, dr_w: np.ndarray, spectral_order: int):
    mu2 = IP.DEFAULT_MU2
    names = IP.CHANNELS + IP.PAIRS
    q_parts, a_parts, st_parts, sym_parts = [], [], [], []
    for i in range(0, len(r), 512):
        rb, wb = r[i:i + 512], dr_w[i:i + 512]
        theta = rb * rb
        taper = np.exp(1.0 - 1.0 / (1.0 - 2.0 * theta))
        w = wb * rb * taper
        at = alpha * theta
        au = alpha * (1.0 - theta)
        s, t, u = alpha, -at, -au
        dv = IP.smear_cinf(alpha, theta, 1.0 - theta, spectral_order=spectral_order)
        fuv = dv / (s * at * au)
        pole = 1.0 / ((s - mu2) * (t - mu2) * (u - mu2))
        us = IP.stieltjes_uv_composite_gl(s)[0]
        ut = IP.stieltjes_uv_composite_gl(t)
        uu = IP.stieltjes_uv_composite_gl(u)
        contact = us * (ut + uu) + ut * uu
        p = np.array([IP.helicity_polynomial(name, s, at, au) for name in names])
        diagonal = (s * s) / (at + mu2)
        high = p[:IP.NCH] / (s ** 4)
        corr = (high - 1.0) + (1.0 / (1.0 - mu2 / s) - 1.0) * high
        corr += high / (1.0 - mu2 / s) * (at - mu2) / (s + mu2 - at)
        a = p * fuv
        a[:IP.NCH] += diagonal * corr
        a[IP.NCH:] += p[IP.NCH:] * pole
        for ch in ("gg_pp", "gg_pm", "psipsi_pp", "psipsi_pm"):
            inv = s if ch.endswith("pp") else u
            c_val = IP.C_EH_INF if ch.startswith("gg") else IP.C_4PSI_INF
            a[IP.CHANNELS.index(ch)] += (inv * inv) * c_val * contact
        a_box = 4.0 * mu2
        bs = IP.stieltjes_box(s, a_box, 1.0)[0]
        bt = IP.stieltjes_box(t, a_box, 1.0)
        bu = IP.stieltjes_box(u, a_box, 1.0)
        box_st = 0.5 * bs * bt * (1.0 + dv)
        box_sym = 0.5 * (bs * (bt + bu) + bt * bu) * (1.0 + dv)
        scale = w / (8.0 * IP.PI)
        q_parts.append(rb * math.sqrt(alpha))
        a_parts.append(a * scale)
        st_parts.append(p * box_st * scale)
        sym_parts.append(p * box_sym * scale)
    return (
        np.concatenate(q_parts),
        np.concatenate(a_parts, axis=1),
        np.concatenate(st_parts, axis=1),
        np.concatenate(sym_parts, axis=1),
    )


def _hankel(q, integ, mass: float, b: np.ndarray) -> np.ndarray:
    z = (b * mass)[:, None] * q
    out = np.empty((z.shape[0], IP.NCH + len(IP.PAIRS)), dtype=complex)
    out[:, :IP.NCH] = jv(0, z) @ integ[:IP.NCH].T
    for offset, nu in enumerate(IP.PAIR_HANKEL_ORDERS, IP.NCH):
        out[:, offset] = jv(nu, z) @ integ[offset]
    return out


def _iteration_sq(d0: np.ndarray) -> np.ndarray:
    it = 1j * d0 * d0
    blk = IP.coupled_matrix(d0)
    sq = 1j * np.einsum("nij,njk->nik", blk, blk)
    for i, col in enumerate(IP.COUPLED_DIAG_IDX):
        it[:, col] = sq[:, i, i]
    for k, (i, j) in enumerate(((0, 1), (0, 2), (1, 2)), IP.NCH):
        it[:, k] = sq[:, i, j]
    return it


def _sector_blocks(vec: np.ndarray) -> list[np.ndarray]:
    coupled = IP.coupled_matrix(vec[None, :])[0]
    return [np.array([[vec[i]]], dtype=complex) for i in IP.SINGLE_IDX] + [coupled]


def _ews_richardson_and_gauge_test(tree_st: list[np.ndarray], rem_st: list[np.ndarray], energy: float) -> dict:
    """Independently compute Richardson EWS time delay AND directly finite-difference S_rot(E) = diag(I, e^{i beta(E-E0)}) S(E)."""
    h1, h2 = IP.FD_STEPS
    factors = (1.0, 1.0 - h1, 1.0 + h1, 1.0 - h2, 1.0 + h2)
    beta = 100.0 / energy

    elastic_st = []
    full_st = []
    rot_st = []
    for f, t_vec, r_vec in zip(factors, tree_st, rem_st):
        e_shift = (f - 1.0) * energy
        phase_x = np.exp(1j * beta * e_shift)
        c_el, c_full, c_rot = [], [], []
        for h_blk, t_blk in zip(_sector_blocks((t_vec + r_vec).real), _sector_blocks(t_vec)):
            gram = IP.hermitian(-1j * t_blk)
            b_fac = IP.gram_factor_hermitian(gram, tol=TOL)
            n = len(h_blk)
            k = np.block([[h_blk, b_fac.conj().T], [b_fac, np.zeros_like(h_blk)]])
            s = IP.cayley_direct(k)
            u_gauge = np.diag(np.concatenate([np.ones(n, dtype=complex), np.full(n, phase_x, dtype=complex)]))
            c_el.append(IP.cayley_direct(h_blk))
            c_full.append(s)
            c_rot.append(u_gauge @ s)
        elastic_st.append(c_el)
        full_st.append(c_full)
        rot_st.append(c_rot)

    el_mins, full_mins, rot_analytic_mins, rot_fd_mins = [], [], [], []
    max_fd_vs_analytic_err = 0.0
    max_sel_invariance_err = 0.0
    max_flux_invariance_err = 0.0

    for c, lo, hi, flo, fhi in zip(*elastic_st):
        dq = c.conj().T @ ((4.0 * (fhi - flo) / (2.0 * h2) - (hi - lo) / (2.0 * h1)) / (3j * energy))
        el_mins.append(float(eigvalsh(IP.hermitian(dq))[0]))

    for (c, lo, hi, flo, fhi), (rc, rlo, rhi, rflo, rfhi) in zip(zip(*full_st), zip(*rot_st)):
        n = len(c) // 2
        q_base = IP.hermitian(c.conj().T @ ((4.0 * (fhi - flo) / (2.0 * h2) - (hi - lo) / (2.0 * h1)) / (3j * energy)))
        q_rot_fd = IP.hermitian(rc.conj().T @ ((4.0 * (rfhi - rflo) / (2.0 * h2) - (rhi - rlo) / (2.0 * h1)) / (3j * energy)))
        proj = np.diag(np.repeat([0.0, 1.0], n))
        # Note: with S_rot(E) = exp(i beta (E-E0) P_X) S(E),
        # -i S_rot^dag dS_rot/dE = -i S^dag dS/dE + beta S^dag P_X S
        # Whereas conjugating S_conj(E) = U(E) S(E) U(E)^dag shifts by beta (S^dag P_X S - P_X)!
        # Let's also verify exact conjugation U(E) S(E) U(E)^dag!
        u_vals = [np.diag(np.concatenate([np.ones(n), np.full(n, np.exp(1j * beta * (f - 1.0) * energy))])) for f in factors]
        conj_seq = [u @ s_m @ u.conj().T for u, s_m in zip(u_vals, (c, lo, hi, flo, fhi))]
        cc, clo, chi, cflo, cfhi = conj_seq
        q_conj_fd = IP.hermitian(cc.conj().T @ ((4.0 * (cfhi - cflo) / (2.0 * h2) - (chi - clo) / (2.0 * h1)) / (3j * energy)))
        q_conj_analytic = q_base + beta * IP.hermitian(c.conj().T @ proj @ c - proj)
        max_fd_vs_analytic_err = max(max_fd_vs_analytic_err, IP.opnorm(q_conj_fd - q_conj_analytic))

        # Check exact invariance of S_el and flux I - S_el^dag S_el across the entire stencil
        for s_m, sc_m in zip((c, lo, hi, flo, fhi), conj_seq):
            sel0, sel1 = s_m[:n, :n], sc_m[:n, :n]
            max_sel_invariance_err = max(max_sel_invariance_err, IP.opnorm(sel1 - sel0))
            fl0 = np.eye(n) - sel0.conj().T @ sel0
            fl1 = np.eye(n) - sel1.conj().T @ sel1
            max_flux_invariance_err = max(max_flux_invariance_err, IP.opnorm(fl1 - fl0))

        full_mins.append(float(eigvalsh(q_base)[0]))
        rot_analytic_mins.append(float(eigvalsh(q_conj_analytic)[0]))
        rot_fd_mins.append(float(eigvalsh(q_conj_fd)[0]))

    return {
        "elastic_cayley_delay": min(el_mins),
        "toy_dilation_delay": min(full_mins),
        "alternative_completion_delay": min(rot_analytic_mins),
        "alternative_completion_delay_fd": min(rot_fd_mins),
        "gauge_shift": abs(min(rot_analytic_mins) - min(full_mins)),
        "fd_vs_analytic_err": max_fd_vs_analytic_err,
        "sel_invariance_err": max_sel_invariance_err,
        "flux_invariance_err": max_flux_invariance_err,
    }


def _phase_delay_min(stencil: list[np.ndarray], energy: float) -> np.ndarray:
    fh = IP.FD_STEPS[1]
    fine = (stencil[4].real - stencil[3].real) / (2.0 * fh * energy)
    margin = np.column_stack((fine[:, :IP.NCH], eigvalsh(IP.coupled_matrix(fine))[:, 0]))
    return np.min(margin, axis=1)


def _prefactor_delay_min(tree: list[np.ndarray], rem: list[np.ndarray], energy: float) -> np.ndarray:
    fh = IP.FD_STEPS[1]
    ds = 2.0 * fh * energy
    p0 = 1.0 + 2j * rem[0][:, :IP.NCH]
    dp = (2j * (rem[4][:, :IP.NCH] - rem[3][:, :IP.NCH])) / ds
    dt = (tree[4] - tree[3]) / ds
    diag = dt[:, :IP.NCH].real + 0.5 * (dp / p0).imag
    slope = np.min(diag[:, IP.SINGLE_IDX], axis=1)
    p_blk0 = np.eye(3) + 2j * IP.coupled_matrix(rem[0])
    dp_blk = 2j * (IP.coupled_matrix(rem[4]) - IP.coupled_matrix(rem[3])) / ds
    t_blk0 = IP.coupled_matrix(tree[0])
    dt_blk = (IP.coupled_matrix(tree[4]) - IP.coupled_matrix(tree[3])) / ds
    for i in range(len(slope)):
        gen = 2j * t_blk0[i]
        shift = float(np.max(np.linalg.eigvals(gen).real))
        u, du = expm_frechet(gen - shift * np.eye(3), 2j * dt_blk[i])
        smith = np.linalg.solve(u, np.linalg.solve(p_blk0[i], dp_blk[i]) @ u + du) / (2j)
        slope[i] = min(slope[i], float(eigvalsh(IP.hermitian(smith))[0]))
    return slope


def rebuild_220_anchors_and_ews() -> dict:
    pr_anchors = list(csv.DictReader((TARGET_RESULTS / "anchors.csv").open(newline="")))
    pr_by_key = {(float(r["alpha"]), float(r["mass"]), int(r["impact"])): r for r in pr_anchors}

    h1, h2 = IP.FD_STEPS
    factors = (1.0, 1.0 - h1, 1.0 + h1, 1.0 - h2, 1.0 + h2)

    rows = []
    max_tree_drift = 0.0
    max_sym_drift = 0.0
    max_planar_drift = 0.0
    max_ews_shift = 0.0
    max_ews_fd_vs_analytic = 0.0
    max_ews_sel_inv = 0.0
    max_ews_flux_inv = 0.0
    max_sym_delay_diff_vs_pr139 = 0.0
    max_ews_shift_diff_vs_pr139 = 0.0

    for alpha in IP.ALPHAS:
        if alpha == 2.5:
            mesh = ((96, 10, 96, 1e-12), (96, 20, 192, 1e-14))
            orders = (64, 64)
        elif alpha in (0.5, 1.0):
            mesh = ((48, 10, 96, 1e-12), (64, 10, 128, 1e-13))
            orders = (48, 64)
        else:
            mesh = ((24, 8, 48, 1e-10), (48, 10, 96, 1e-12))
            orders = (16, 32)

        r_lo, w_lo = _composite_r_rule(*mesh[0])
        r_hi, w_hi = _composite_r_rule(*mesh[1])
        m_lo = [_integrands_at(alpha * f * f, r_lo, w_lo, orders[0]) for f in factors]
        m_hi = [_integrands_at(alpha * f * f, r_hi, w_hi, orders[1]) for f in factors]

        for mass in IP.MASSES:
            x = mass * mass
            energy = mass * math.sqrt(alpha)
            b = IP.schwarzschild_radius(energy) * np.array(IP.IMPACTS)

            def eval_for_mesh(m_list):
                t_l, p_l, s_l = [], [], []
                for f, (q, a, st, sym) in zip(factors, m_list):
                    born = x * _hankel(q, a, mass, b)
                    s_cur = alpha * f * f * x
                    mu_b = math.sqrt(IP.DEFAULT_MU2) * b * mass
                    shapiro = IP.GN * s_cur * np.where(mu_b > 700.0, 0.0, k0(np.minimum(mu_b, 700.0)))
                    born[:, :IP.NCH] += shapiro[:, None]
                    t_l.append(born)
                    p_l.append(x * x * _hankel(q, st, mass, b))
                    s_l.append(x * x * _hankel(q, sym, mass, b))
                return t_l, p_l, s_l

            tc, pc, sc = eval_for_mesh(m_lo)
            tf, pf, sf = eval_for_mesh(m_hi)

            td = np.max(np.abs(tf[0] - tc[0]) / np.maximum(1.0, np.abs(tf[0])), axis=1)
            pd = np.max(np.abs(pf[0] - pc[0]) / np.maximum(1.0, np.abs(pf[0])), axis=1)
            sd = np.max(np.abs(sf[0] - sc[0]) / np.maximum(1.0, np.abs(sf[0])), axis=1)

            planar_rem = [bb - _iteration_sq(born) for bb, born in zip(pf, tf)]
            sym_rem = [bb - _iteration_sq(born) for bb, born in zip(sf, tf)]
            planar_phase = [t + r for t, r in zip(tf, planar_rem)]
            sym_phase = [t + r for t, r in zip(tf, sym_rem)]

            d_planar = _phase_delay_min(planar_phase, energy)
            d_sym = _phase_delay_min(sym_phase, energy)
            d_pref = _prefactor_delay_min(tf, sym_rem, energy)

            for i, impact in enumerate(IP.IMPACTS):
                ews = _ews_richardson_and_gauge_test([v[i] for v in tf], [v[i] for v in sym_rem], energy)
                pr_r = pr_by_key[(alpha, mass, int(impact))]
                pr_sym_d = float(pr_r["symmetric_delay"])
                pr_shift = abs(float(pr_r["alternative_completion_delay"]) - float(pr_r["toy_dilation_delay"]))
                max_tree_drift = max(max_tree_drift, float(td[i]))
                max_planar_drift = max(max_planar_drift, float(pd[i]))
                max_sym_drift = max(max_sym_drift, float(sd[i]))
                max_ews_shift = max(max_ews_shift, ews["gauge_shift"])
                max_ews_fd_vs_analytic = max(max_ews_fd_vs_analytic, ews["fd_vs_analytic_err"])
                max_ews_sel_inv = max(max_ews_sel_inv, ews["sel_invariance_err"])
                max_ews_flux_inv = max(max_ews_flux_inv, ews["flux_invariance_err"])
                max_sym_delay_diff_vs_pr139 = max(
                    max_sym_delay_diff_vs_pr139, abs(float(d_sym[i]) - pr_sym_d) / max(1.0, abs(pr_sym_d))
                )
                max_ews_shift_diff_vs_pr139 = max(
                    max_ews_shift_diff_vs_pr139, abs(ews["gauge_shift"] - pr_shift) / max(1.0, pr_shift)
                )
                rows.append({
                    "alpha": alpha,
                    "mass": mass,
                    "impact": int(impact),
                    "tree_drift": float(td[i]),
                    "symmetric_toy_drift": float(sd[i]),
                    "planar_delay": float(d_planar[i]),
                    "symmetric_delay": float(d_sym[i]),
                    "prefactor_delay": float(d_pref[i]),
                    "elastic_cayley_delay": ews["elastic_cayley_delay"],
                    "toy_dilation_delay": ews["toy_dilation_delay"],
                    "alternative_completion_delay": ews["alternative_completion_delay"],
                    "ews_gauge_shift": ews["gauge_shift"],
                })
        print(f"probe2_anchors: completed alpha={alpha} ({len(rows)}/220)", flush=True)

    dtol = 1e-10
    return {
        "anchors_count": len(rows),
        "tree_resolved_under_1e8": sum(r["tree_drift"] < 1e-8 for r in rows),
        "max_tree_drift": max_tree_drift,
        "max_planar_toy_drift": max_planar_drift,
        "max_symmetric_toy_drift": max_sym_drift,
        "negative_counts": {
            "planar": sum(r["planar_delay"] < -dtol for r in rows),
            "symmetric": sum(r["symmetric_delay"] < -dtol for r in rows),
            "prefactor": sum(r["prefactor_delay"] < -dtol for r in rows),
            "elastic_cayley": sum(r["elastic_cayley_delay"] < -dtol for r in rows),
            "toy_dilation": sum(r["toy_dilation_delay"] < -dtol for r in rows),
            "alternative_completion": sum(r["alternative_completion_delay"] < -dtol for r in rows),
        },
        "max_ews_gauge_shift": max_ews_shift,
        "max_ews_fd_vs_analytic_err": max_ews_fd_vs_analytic,
        "max_ews_sel_invariance_err": max_ews_sel_inv,
        "max_ews_flux_invariance_err": max_ews_flux_inv,
        "max_sym_delay_rel_diff_vs_pr139": max_sym_delay_diff_vs_pr139,
        "max_ews_shift_rel_diff_vs_pr139": max_ews_shift_diff_vs_pr139,
        "anchor_rows_for_cf": [
            {"alpha": r["alpha"], "mass": r["mass"], "impact": r["impact"],
             "tree_drift": r["tree_drift"], "toy_delay": r["symmetric_delay"]}
            for r in rows
        ],
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()

    if args.check:
        saved = parse((HERE / "results/probe2.json").read_bytes())
        assert saved["gamma_reflection"]["probe_count"] == 26
        assert saved["gamma_reflection"]["all_under_1e12"] is True
        assert saved["blocks_and_forward"]["blocks_count"] == 517
        assert saved["blocks_and_forward"]["tree_negative"] == 0
        assert saved["blocks_and_forward"]["tree_absorptive"] == 267
        assert saved["blocks_and_forward"]["tree_positive_definite"] == 266
        assert saved["anchors_and_ews"]["anchors_count"] == 220
        assert saved["anchors_and_ews"]["tree_resolved_under_1e8"] == 220
        print(
            f"Probe 2 check PASSED: 26/26 Gamma probes (max={float(saved['gamma_reflection']['indep_max_rel_err']):.2e}), "
            f"220/220 anchors (tree_drift={float(saved['anchors_and_ews']['max_tree_drift']):.2e}), "
            f"517/517 blocks (0 neg, 267 abs, 266 pd), EWS shift={float(saved['anchors_and_ews']['max_ews_gauge_shift']):.2f}"
        )
        return

    bump = verify_bump_moments_mp60()
    gamma26 = verify_gamma_reflection_26()
    tri = verify_schwarzschild_and_fourier_2pm()
    blocks = rebuild_517_blocks_and_forward_cuts()
    reconcile = reconcile_w53_vs_pr139_deficit()
    anchors = rebuild_220_anchors_and_ews()

    payload = {
        "bump_moments": bump,
        "gamma_reflection": gamma26,
        "triangle_2pm": tri,
        "blocks_and_forward": blocks,
        "deficit_reconciliation": reconcile,
        "anchors_and_ews": anchors,
    }
    encoded = (json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n").encode("utf-8")
    if args.write:
        out_path = HERE / "results/probe2.json"
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_bytes(encoded)
    print(
        f"Probe 2 complete: gamma26={gamma26['indep_max_rel_err']:.2e}, "
        f"2PM={tri['indep_gl_rel_err']:.2e}/{tri['fourier_1e6_rel_err']:.2e}, "
        f"blocks=517 (neg={blocks['tree_negative']}, abs={blocks['tree_absorptive']}, pd={blocks['tree_positive_definite']}), "
        f"worst_deficit={blocks['worst_toy_deficit']:.6f}, "
        f"anchors=220/220 (tree_drift={anchors['max_tree_drift']:.2e}, sym_drift={anchors['max_symmetric_toy_drift']:.2e}), "
        f"EWS_shift={anchors['max_ews_gauge_shift']:.4f}"
    )


if __name__ == "__main__":
    main()
