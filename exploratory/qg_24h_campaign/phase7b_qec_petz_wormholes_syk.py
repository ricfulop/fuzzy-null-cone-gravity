"""Phase 7B: Holographic QEC/RT/Petz Formalization, Exact PSSY Replica-Wormhole Resolvent,
Microscopic Petz Map Decoding, and Exact SYK (N=12,14,16,18) Chaos & Scrambling.

Implements:
  - Lean 4 standalone verification (`holographic_qec_petz_rt.lean`, 6 theorems).
  - Exp 1: PSSY Replica-Wormhole Schwinger-Dyson Resolvent (Microcanonical Page & Canonical JT Gravity).
  - Exp 2: Microscopic Finite-d_BH Petz Recovery Map Decoding (Haar Random-Isometry Ensemble).
  - Exp 3: Exact q=4 SYK ED (N=12, 14, 16, 18): 8-fold Bott periodicity, Dip-Ramp-Plateau SFF,
    thermal regulated OTOC vs MSS chaos bound 2*pi*T, and dynamic N=14 SYK scrambling Petz decoding.

Saves:
  /Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/qg-24h-campaign-2026-11-29/phase7b_qec_petz_syk_results.json
"""

from __future__ import annotations

import concurrent.futures
import itertools
import json
import math
import os
import re
import subprocess
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import scipy.linalg as la
from scipy.optimize import brentq

from phase2a_kholo_deepdive import ARTIFACTS_DIR

OUT_JSON = ARTIFACTS_DIR / "phase7b_qec_petz_syk_results.json"
LEAN_FILE = Path(__file__).resolve().parent / "holographic_qec_petz_rt.lean"
LEAN_BIN = Path("/Users/ricfulop/.elan/bin/lean")


def run_lean_qec_check() -> Dict:
    t0 = time.time()
    txt = LEAN_FILE.read_text()
    thms = re.findall(r"^theorem\s+([a-zA-Z0-9_']+)", txt, flags=re.MULTILINE)
    core_thms = [t for t in thms if not t.startswith("qec_")]
    forbidden = re.findall(r"(sorry|admit)", txt, flags=re.IGNORECASE)
    assert len(forbidden) == 0, f"Forbidden tokens found in {LEAN_FILE}: {forbidden}"
    proc = subprocess.run([str(LEAN_BIN), str(LEAN_FILE)], capture_output=True, text=True, check=False)
    assert proc.returncode == 0, f"Lean 4 failed: {proc.stdout}\n{proc.stderr}"
    return {
        "file": str(LEAN_FILE),
        "returncode": proc.returncode,
        "core_theorems": core_thms,
        "helper_lemmas": [t for t in thms if t.startswith("qec_")],
        "total_theorems": len(thms),
        "sorry_admit_count": len(forbidden),
        "elapsed_sec": time.time() - t0,
    }


# ---------------------------------------------------------------------------
# Exp 1: Exact PSSY Replica-Wormhole Resolvent (Microcanonical & JT Canonical)
# ---------------------------------------------------------------------------

def solve_pssy_microcanonical(d: int, k_vals: np.ndarray) -> Dict:
    """Solve lambda R^2 + (d - k - k d lambda) R + d k^2 = 0 exactly on Marchenko-Pastur cut [lam_-, lam_+]."""
    rows = []
    # Unit-test Gauss-Chebyshev nodes on [-1, 1]: int sqrt(1-u^2) f(u) du = sum w_j f(u_j) with u = cos(th_j)
    n_q = 192
    js = np.arange(1, n_q + 1, dtype=np.float64)
    th = js * math.pi / (n_q + 1.0)
    u_cheb = np.cos(th)
    # Weight for sqrt(1 - u^2) du: pi/(n_q+1) * sin^2(th_j)
    w_cheb = (math.pi / (n_q + 1.0)) * (np.sin(th) ** 2)

    max_norm_err = 0.0
    max_page_err = 0.0
    for k in k_vals:
        kf = float(k)
        df = float(d)
        r_d = 1.0 / math.sqrt(df)
        r_k = 1.0 / math.sqrt(kf)
        lam_m = (r_d - r_k) ** 2
        lam_p = (r_d + r_k) ** 2
        if lam_m < 1e-14:
            # At exact k == d, lam_- = 0: shift to regular u = 0..lam_+ via lam = lam_+ * sin^2(phi)
            phis = np.linspace(1e-7, 0.5 * math.pi - 1e-7, 400)
            lams = lam_p * (np.sin(phis) ** 2)
            dlams = lam_p * 2.0 * np.sin(phis) * np.cos(phis) * (phis[1] - phis[0])
            dens = (kf * df / (2.0 * math.pi * lams)) * np.sqrt(np.maximum(0.0, (lam_p - lams) * lams))
            norm_tr = float(np.sum(lams * dens * dlams))
            S_R = float(np.sum((-lams * np.log(np.maximum(lams, 1e-300))) * dens * dlams))
        else:
            mid = 0.5 * (lam_m + lam_p)
            hw = 0.5 * (lam_p - lam_m)
            lams = mid + hw * u_cheb
            # D(lam) = (k*d/(2*pi*lam)) * hw * sqrt(1 - u^2), dlam = hw * du
            pref = (kf * df / (2.0 * math.pi)) * (hw ** 2) / lams
            norm_tr = float(np.sum(w_cheb * pref * lams))
            S_R = float(np.sum(w_cheb * pref * (-lams * np.log(lams))))

        # Analytical continuous Marchenko-Pastur Page formula: ln(min(k, d)) - min(k, d) / (2 * max(k, d))
        S_mp = math.log(min(kf, df)) - min(kf, df) / (2.0 * max(kf, df))
        norm_err = abs(norm_tr - 1.0)
        page_err = abs(S_R - S_mp)
        max_norm_err = max(max_norm_err, norm_err)
        max_page_err = max(max_page_err, page_err)
        rows.append({
            "k": kf,
            "k_over_d": kf / df,
            "lam_minus": float(lam_m),
            "lam_plus": float(lam_p),
            "trace_rho": norm_tr,
            "S_resolvent": S_R,
            "S_marchenko_pastur": S_mp,
            "S_semiclassical": min(math.log(kf), math.log(df)),
        })
    return {
        "d": d,
        "S_BH": math.log(d),
        "max_norm_err": max_norm_err,
        "max_mp_page_err": max_page_err,
        "rows": rows,
    }


def solve_pssy_jt_canonical() -> Dict:
    """Solve canonical JT Schwinger-Dyson resolvent via exact u-space conformal map v = k/R = (x + i y)/Z1."""
    t0 = time.time()
    gl_t, gl_w = np.polynomial.legendre.leggauss(32)
    k_ratios = [0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0, 1.5, 2.5, 5.0, 10.0]

    results_jt = []
    for eS0, beta in ((20.0, 4.0), (100.0, 4.0), (100.0, 2.0), (500.0, 2.0), (100.0, 1.0)):
        Z1 = eS0 * math.exp(2.0 * (math.pi ** 2) / beta) / (2.0 * math.sqrt(2.0 * math.pi) * (beta ** 1.5))
        Z2 = eS0 * math.exp(2.0 * (math.pi ** 2) / (2.0 * beta)) / (2.0 * math.sqrt(2.0 * math.pi) * ((2.0 * beta) ** 1.5))
        E_exact = 1.5 / beta + 2.0 * (math.pi ** 2) / (beta ** 2)
        S_BH_jt = math.log(Z1) + beta * E_exact
        d_eff = (Z1 ** 2) / Z2

        log_c = math.log(eS0 / (8.0 * (math.pi ** 2) * Z2))
        u_pk = math.pi / beta
        sig_u = 1.0 / math.sqrt(2.0 * beta)
        u1_pk = 2.0 * math.pi / beta
        sig1 = 1.0 / math.sqrt(beta)
        u_max = u1_pk + 20.0 * sig1

        def mu_u(u: np.ndarray) -> np.ndarray:
            a = log_c + 2.0 * math.pi * u - beta * u * u
            fac = -np.expm1(-4.0 * math.pi * u)
            return u * np.exp(np.clip(a, -740.0, 700.0)) * fac

        u_base = sorted(set(
            [0.0, u_max]
            + [max(0.0, u_pk + m * sig_u) for m in (-6, -3, -1, 0, 1, 3, 6)]
            + [max(0.0, u1_pk + m * sig1) for m in (-4, -2, 0, 2, 4, 8, 12, 16)]
        ))

        def eval_I0_I1(x: float, y: float, delta_above_1: float = 0.0) -> Tuple[float, float]:
            pts = list(u_base)
            if delta_above_1 > 0.0:
                u0 = math.sqrt(2.0 * delta_above_1 / beta)
                for mult in (0.1, 0.3, 1.0, 3.0, 10.0, 30.0, 100.0, 1000.0, 1e4):
                    p = mult * u0
                    if 0.0 < p < u_max:
                        pts.append(p)
            elif 0.0 < x < 1.0:
                u_star = math.sqrt(-2.0 * math.log(x) / beta)
                if 0.0 < u_star < u_max:
                    pts.append(u_star)
                    du = max(1e-13 * u_star, y / max(1e-300, beta * u_star * x))
                    for mult in (0.25, 1.0, 3.0, 10.0, 30.0, 100.0, 300.0, 1000.0, 3000.0):
                        for sgn in (-1.0, 1.0):
                            p = u_star + sgn * mult * du
                            if 0.0 < p < u_max:
                                pts.append(p)
            elif x < 0.0:
                ax = -x
                if ax < 1.0:
                    u_c = math.sqrt(-2.0 * math.log(ax) / beta)
                    for m in (-4.0, -2.0, -1.0, -0.3, 0.0, 0.3, 1.0, 2.0, 4.0):
                        p = u_c + m / max(0.5, beta * u_c)
                        if 0.0 < p < u_max:
                            pts.append(p)
            pts = sorted(set(pts))
            I0 = 0.0
            I1 = 0.0
            for a, b in zip(pts[:-1], pts[1:]):
                if b - a <= 1e-14 * a + 1e-300:
                    continue
                u = 0.5 * (b - a) * gl_t + 0.5 * (b + a)
                du_w = 0.5 * (b - a) * gl_w
                mu = mu_u(u)
                if delta_above_1 > 0.0:
                    xm_w = delta_above_1 - np.expm1(-0.5 * beta * u * u)
                else:
                    xm_w = x - np.exp(-0.5 * beta * u * u)
                denom = xm_w * xm_w + y * y
                I0 += float(np.sum(mu * du_w / denom))
                I1 += float(np.sum(mu * xm_w * du_w / denom))
            return I0, I1

        I0_chk, _ = eval_I0_I1(0.0, 1e6)
        assert abs(1e12 * I0_chk - 1.0) < 1e-10, f"JT u-space quadrature check failed: {abs(1e12 * I0_chk - 1.0)}"

        curve = []
        max_jt_norm_err = 0.0
        for ratio in k_ratios:
            kf = float(ratio * math.exp(S_BH_jt))
            s2 = Z2 / kf
            s1 = Z1 / kf

            def f_right(ld: float) -> float:
                I0, _ = eval_I0_I1(1.0, 0.0, delta_above_1=math.exp(ld))
                return s2 * I0 - 1.0

            ld_lo, ld_hi = -30.0, 20.0
            while f_right(ld_lo) < 0 and ld_lo > -600:
                ld_lo -= 30.0
            while f_right(ld_hi) > 0 and ld_hi < 600:
                ld_hi += 30.0
            delta_max = math.exp(brentq(f_right, ld_lo, ld_hi, xtol=1e-12))

            def f_left(la: float) -> float:
                I0, _ = eval_I0_I1(-math.exp(la), 0.0)
                return s2 * I0 - 1.0

            la_lo, la_hi = -30.0, 20.0
            while f_left(la_lo) < 0 and la_lo > -600:
                la_lo -= 30.0
            while f_left(la_hi) > 0 and la_hi < 600:
                la_hi += 30.0
            x_min = -math.exp(brentq(f_left, la_lo, la_hi, xtol=1e-12))

            grid = []
            s_t = 0.5 * (1.0 - np.cos(np.linspace(0, math.pi, 35)))
            for xv in x_min * (1.0 - s_t):
                grid.append((float(xv), 0.0))
            for xv in -np.geomspace(abs(x_min), max(1e-300, abs(x_min) * 1e-8), 25):
                grid.append((float(xv), 0.0))
            u_lo_x = math.sqrt(-2.0 * math.log(max(1e-300, min(0.99, abs(x_min) * 1e-3))) / beta)
            u_grid_x = np.linspace(min(u_max * 0.95, max(u_lo_x, u1_pk + 7.0 * sig1)), 0.0, 220)
            for uv in u_grid_x:
                if uv > 0:
                    grid.append((math.exp(-0.5 * beta * uv * uv), 0.0))
            u0_end = math.sqrt(2.0 * delta_max / beta)
            for uv in np.geomspace(max(1e-100, u0_end * 0.05), min(2.0, max(1e-80, u0_end * 50.0)), 25):
                grid.append((math.exp(-0.5 * beta * uv * uv), 0.0))
            for dv in delta_max * (0.5 * (1.0 - np.cos(np.linspace(0, math.pi, 30)))):
                grid.append((1.0 + float(dv), float(dv)))

            grid.sort(key=lambda p: (1 if p[1] > 0 else 0, p[1] if p[1] > 0 else p[0]))
            clean_grid = [grid[0]]
            for p in grid[1:]:
                prev = clean_grid[-1]
                if p[1] > 0 and prev[1] > 0:
                    if abs(p[1] - prev[1]) > 1e-13 * max(delta_max, p[1]):
                        clean_grid.append(p)
                elif p[1] == 0 and prev[1] == 0:
                    if abs(p[0] - prev[0]) > 1e-13 * max(1e-300, abs(p[0])):
                        clean_grid.append(p)
                else:
                    clean_grid.append(p)

            n_pts = len(clean_grid)
            xs = np.zeros(n_pts)
            ys = np.zeros(n_pts)
            hlams = np.zeros(n_pts)
            for i, (xv, dv) in enumerate(clean_grid):
                xs[i] = xv
                if i == 0 or i == n_pts - 1:
                    ys[i] = 0.0
                    _, I1 = eval_I0_I1(xv, 0.0, delta_above_1=dv)
                    hlams[i] = (1.0 + dv if dv > 0 else xv) + s1 + s2 * I1
                    continue

                def fy(ly: float) -> float:
                    I0, _ = eval_I0_I1(xv, math.exp(ly), delta_above_1=dv)
                    return s2 * I0 - 1.0

                if dv == 0.0 and 0.0 < xv < 1.0:
                    us = math.sqrt(-2.0 * math.log(xv) / beta)
                    y_g = math.pi * s2 * float(mu_u(np.array([us]))[0]) / max(1e-300, beta * us * xv)
                    ly_g = math.log(max(1e-250, min(1e10, y_g)))
                else:
                    ly_g = math.log(max(1e-250, delta_max if dv > 0 else abs(x_min)))
                ly_lo, ly_hi = ly_g - 4.0, ly_g + 4.0
                while fy(ly_lo) < 0 and ly_lo > -680:
                    ly_lo -= 10.0
                while fy(ly_hi) > 0 and ly_hi < 680:
                    ly_hi += 10.0
                yv = math.exp(brentq(fy, ly_lo, ly_hi, xtol=1e-12)) if (fy(ly_lo) > 0 and fy(ly_hi) < 0) else 0.0
                ys[i] = yv
                _, I1 = eval_I0_I1(xv, yv, delta_above_1=dv)
                hlams[i] = (1.0 + dv if dv > 0 else xv) + s1 + s2 * I1

            pos = hlams > 0.0
            hp = hlams[pos]
            wp = (kf / (math.pi * Z1)) * (ys[pos] / np.maximum(xs[pos] ** 2 + ys[pos] ** 2, 1e-300))
            lhp = np.log(hp)
            norm_f = float(np.trapezoid((hp * hp) * wp, lhp))
            log_lam = lhp - math.log(Z1)
            S_jt = float(np.trapezoid((-(hp * hp) * log_lam) * wp, lhp))
            max_jt_norm_err = max(max_jt_norm_err, abs(norm_f - 1.0))
            S_semi = min(math.log(kf), S_BH_jt)
            curve.append({
                "k": kf,
                "k_over_eSBH": float(ratio),
                "log_k": math.log(kf),
                "trace_rho": norm_f,
                "S_JT": S_jt,
                "S_semiclassical": S_semi,
                "deficit_at_pt": S_semi - S_jt,
            })

        def_eq = next(r["deficit_at_pt"] for r in curve if abs(r["k_over_eSBH"] - 1.0) < 1e-12)
        results_jt.append({
            "eS0": eS0,
            "beta": beta,
            "S_BH_jt": S_BH_jt,
            "d_purity_eff": d_eff,
            "max_norm_err": max_jt_norm_err,
            "max_page_deficit": max(r["deficit_at_pt"] for r in curve),
            "deficit_at_k_eq_eSBH": def_eq,
            "canonical_sqrt_2pi_over_beta": math.sqrt(2.0 * math.pi / beta),
            "curve": curve,
        })
    dt = time.time() - t0
    return {"jt_curves": results_jt, "elapsed_sec": dt}


def run_exp1_pssy() -> Dict:
    t0 = time.time()
    mp_models = []
    for d in (16, 64, 256, 1024):
        k_vals = np.unique(np.round(np.geomspace(max(2, int(0.05 * d)), 16 * d, 25)).astype(int))
        res_d = solve_pssy_microcanonical(d, k_vals)
        assert res_d["max_norm_err"] < 1e-8 and res_d["max_mp_page_err"] < 1e-8, f"PSSY UT 7B-1 failed d={d}: {res_d['max_norm_err']}, {res_d['max_mp_page_err']}"
        mp_models.append(res_d)

    jt_res = solve_pssy_jt_canonical()
    max_jt_norm = max(m["max_norm_err"] for m in jt_res["jt_curves"])
    assert max_jt_norm < 1e-2, f"JT resolvent norm error too large: {max_jt_norm}"
    dt = time.time() - t0
    r256 = next(m for m in mp_models if m["d"] == 256)
    print(
        f"  [Exp 1 PSSY PASS ({dt:.2f}s)] MP d=256 norm_err={r256['max_norm_err']:.2e}, MP_err={r256['max_mp_page_err']:.2e} "
        f"| JT max_norm_err={max_jt_norm:.2e}"
    )
    return {"microcanonical": mp_models, "canonical_jt": jt_res, "elapsed_sec": dt}


# ---------------------------------------------------------------------------
# Exp 2: Microscopic Finite-d_BH Petz Recovery Map Decoding (Haar Random Isometries)
# ---------------------------------------------------------------------------

def _von_neumann_entropy(rho: np.ndarray) -> float:
    ev = np.linalg.eigvalsh(0.5 * (rho + rho.conj().T))
    ev = ev[ev > 1e-14]
    return float(-np.sum(ev * np.log(ev)))


def _petz_channel_metrics(V: np.ndarray, d_B: int, d_R: int) -> Tuple[float, float, float, float, float, float]:
    """Given isometry V: C^2 -> C^{d_B} x C^{d_R}, return (F_R, F_B, I_CR, I_CB, S_R, cptp_err_R)."""
    # V_{b, r, c} tensor shape (d_B, d_R, 2)
    Vt = V.reshape(d_B, d_R, 2)

    def _eval_side(Vt_ord: np.ndarray) -> Tuple[float, float, float, float]:
        # Vt_ord shape (d_out, d_env, 2) -> N(rho) = Tr_env(Vt_ord @ rho @ Vt_ord^dag)
        d_out = Vt_ord.shape[0]
        sigma = 0.5 * np.eye(2, dtype=np.complex128)
        nsig = np.einsum("oec,cd,ped->op", Vt_ord, sigma, Vt_ord.conj(), optimize=True)
        nsig = 0.5 * (nsig + nsig.conj().T)
        evs, U = np.linalg.eigh(nsig)
        inv_sqrt = np.where(evs > 1e-12, 1.0 / np.sqrt(np.maximum(evs, 1e-15)), 0.0)
        P_inv_half = (U * inv_sqrt[None, :]) @ U.conj().T
        Pi_supp = (U * (evs > 1e-12).astype(float)[None, :]) @ U.conj().T

        def petz(Y: np.ndarray) -> np.ndarray:
            Y_w = P_inv_half @ Y @ P_inv_half
            adj_Y = np.einsum("oec,op,ped->cd", Vt_ord.conj(), Y_w, Vt_ord, optimize=True)
            # sigma^{1/2} = I_2 / sqrt(2) -> * 0.5; plus orthogonal complement trace completion for global CPTP
            rem_tr = np.trace((np.eye(d_out) - Pi_supp) @ Y)
            return 0.5 * adj_Y + 0.5 * rem_tr * np.eye(2, dtype=np.complex128)

        # Compute CPTP trace-preservation error on random probe matrices & basis E_{rs}
        rng_tp = np.random.default_rng(7)
        Z = rng_tp.standard_normal((d_out, d_out)) + 1j * rng_tp.standard_normal((d_out, d_out))
        Z = Z @ Z.conj().T
        Z /= np.trace(Z)
        cptp_err = abs(float(np.real(np.trace(petz(Z)))) - 1.0)

        # Exact entanglement fidelity F_e = (1/4) sum_{c,d=0}^1 <c| R(N(|c><d|)) |d>
        fe_acc = 0.0 + 0.0j
        for c in range(2):
            for d in range(2):
                E_cd = np.zeros((2, 2), dtype=np.complex128)
                E_cd[c, d] = 1.0
                N_cd = np.einsum("oea,ab,peb->op", Vt_ord, E_cd, Vt_ord.conj(), optimize=True)
                rec_cd = petz(N_cd)
                fe_acc += rec_cd[c, d]
        F_e = float(np.real(fe_acc) / 4.0)

        # Mutual information I(C : out) = S(C) + S(out) - S(C, out) = ln(2) + S(N(sigma)) - S(env)
        S_out = _von_neumann_entropy(nsig)
        return F_e, S_out, cptp_err, 0.0

    Vt_R = np.transpose(Vt, (1, 0, 2)).copy()  # (d_R, d_B, 2)
    Vt_B = Vt                                   # (d_B, d_R, 2)
    FR, S_R, cptp_R, _ = _eval_side(Vt_R)
    FB, S_B, cptp_B, _ = _eval_side(Vt_B)
    # Full C+B+R pure state on dim 2*d_B*d_R means S(CR) = S(B) and S(CB) = S(R)! Wait: S(C) = ln 2!
    # Wait: S(B) = S(C, R) because C + B + R is pure! Thus I(C:R) = S(C) + S(R) - S(CR) = ln(2) + S(R) - S(B)!
    I_CR = math.log(2.0) + S_R - S_B
    I_CB = math.log(2.0) + S_B - S_R
    return FR, FB, I_CR, I_CB, S_R, max(cptp_R, cptp_B)


def run_exp2_petz_decoding() -> Dict:
    t0 = time.time()
    # Exact decodable-isometry unit check: C^2 -> |0>_B x C^8 recovers 100%
    V_id = np.zeros((4 * 8, 2), dtype=np.complex128)
    V_id.reshape(4, 8, 2)[0, 0, 0] = 1.0
    V_id.reshape(4, 8, 2)[0, 1, 1] = 1.0
    fr_id, _, _, _, _, cptp_id = _petz_channel_metrics(V_id, 4, 8)
    assert fr_id > 1.0 - 1e-12 and cptp_id < 1e-12, f"Exact decodable V_id failed: {fr_id}, {cptp_id}"

    rng = np.random.default_rng(702)
    configs = [(16, [2, 4, 8, 12, 16, 24, 32, 48, 64, 96, 128], 40),
               (32, [4, 8, 16, 24, 32, 48, 64, 96, 128, 256], 30),
               (64, [8, 16, 32, 48, 64, 96, 128, 256], 16)]
    ensembles = []
    max_cptp_err = 0.0
    for d_bh, k_list, n_draws in configs:
        rows = []
        for k in k_list:
            FRs, FBs, ICRs, ICBs, SRs = [], [], [], [], []
            for _ in range(n_draws):
                Z = rng.standard_normal((d_bh * k, 2)) + 1j * rng.standard_normal((d_bh * k, 2))
                Q, _ = np.linalg.qr(Z)
                V = Q[:, :2]
                fr, fb, icr, icb, sr, c_err = _petz_channel_metrics(V, d_bh, k)
                max_cptp_err = max(max_cptp_err, c_err)
                FRs.append(fr); FBs.append(fb); ICRs.append(icr); ICBs.append(icb); SRs.append(sr)
            rows.append({
                "k": k,
                "k_over_dBH": k / float(d_bh),
                "F_R_mean": float(np.mean(FRs)),
                "F_R_err": float(np.std(FRs, ddof=1) / math.sqrt(n_draws)),
                "F_B_mean": float(np.mean(FBs)),
                "F_B_err": float(np.std(FBs, ddof=1) / math.sqrt(n_draws)),
                "I_CR_mean": float(np.mean(ICRs)),
                "I_CB_mean": float(np.mean(ICBs)),
                "S_R_mean": float(np.mean(SRs)),
            })
        ensembles.append({"d_BH": d_bh, "n_draws": n_draws, "rows": rows})

    assert max_cptp_err < 1e-10, f"Petz CPTP failed: {max_cptp_err}"
    f_8d16 = next(r["F_R_mean"] for r in ensembles[0]["rows"] if r["k"] == 128)
    # Barnum-Knill / Hayden-Preskill Haar Petz fidelity scales as 1 - 3/8 * (d_BH / k) = 0.953125 at k = 8*d_BH
    assert abs(f_8d16 - (1.0 - 0.375 / 8.0)) < 0.015, f"Petz F_R at k=8*d_BH deviated from 1-3/8*(1/8)=0.9531: {f_8d16}"
    dt = time.time() - t0
    print(f"  [Exp 2 Petz Decoding PASS ({dt:.2f}s)] max_cptp_err={max_cptp_err:.2e} | d=16 F_R(k=128)={f_8d16:.5f}")
    return {"max_cptp_err": max_cptp_err, "exact_vid_FR": fr_id, "ensembles": ensembles, "elapsed_sec": dt}


# ---------------------------------------------------------------------------
# Exp 3: Exact Microscopic q=4 SYK Exact Diagonalization (N = 12, 14, 16, 18)
# ---------------------------------------------------------------------------

def _build_syk_quartic_terms(N: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Build exact Jordan-Wigner Majorana basis {psi_i, psi_j} = delta_{ij} (1/sqrt(2) Pauli strings)
    and fast sparse parity-split quartic term tables for all (i < j < k < l).
    Returns:
      - psi_mats: (N, D, D) complex128 Majorana matrices for unit checks & OTOC
      - even_idx, odd_idx: state indices in computational basis for +1 and -1 fermion parity
      - q_idx_even, q_val_even: (M4, D_half) complex128 action tables inside even sector
      - q_idx_odd, q_val_odd: (M4, D_half) complex128 action tables inside odd sector
    """
    M = N // 2
    D = 1 << M
    states = np.arange(D, dtype=np.int64)
    # Parity popcount (bit parity of state)
    pop = np.zeros(D, dtype=np.int64)
    for q in range(M):
        pop ^= (states >> q) & 1
    even_states = np.where(pop == 0)[0]
    odd_states = np.where(pop == 1)[0]
    inv_even = np.full(D, -1, dtype=np.int64)
    inv_odd = np.full(D, -1, dtype=np.int64)
    inv_even[even_states] = np.arange(len(even_states))
    inv_odd[odd_states] = np.arange(len(odd_states))

    # Build sparse action (flip_mask, phase_vec) for each psi_a (a=0..N-1) where psi_a = gamma_a / sqrt(2)
    # gamma_{2q} = (Z_0..Z_{q-1}) X_q ; gamma_{2q+1} = (Z_0..Z_{q-1}) Y_q
    #Wait check sign on basis |b>: X_q flips bit q (+1); Y_q |0> = i|1>, Y_q |1> = -i|0> => coeff i*(1 - 2*b_q); Z_m |b> = (-1)^{b_m} |b>!
    inv_sqrt2 = 1.0 / math.sqrt(2.0)
    psi_flip = []
    psi_phase = []
    for q in range(M):
        z_sgn = np.ones(D, dtype=np.complex128)
        for p in range(q):
            z_sgn *= np.where(((states >> p) & 1) == 1, -1.0, 1.0)
        bm_q = (states >> q) & 1
        # psi_{2q}: flips q, phase z_sgn * inv_sqrt2
        psi_flip.append(1 << q)
        psi_phase.append(z_sgn * inv_sqrt2)
        # psi_{2q+1}: flips q, phase z_sgn * i * (1 - 2*bm_q)? Check Y|0>=i|1>, Y|1>=-i|0>: on input ket |b>, coeff of |b^flip> is i*(1 - 2*b_q)!
        # Careful: in matrix P_{dst, src} where |out> = sum P_{dst, src} |dst>, acting on |src> has coeff on |src^mask> = i*(1 - 2*src_q)!
        # Let's verify P^\dagger = P & {psi_a, psi_b} = delta_ab explicitly in Unit Test 7B-3!
        psi_flip.append(1 << q)
        psi_phase.append(z_sgn * (1j * (1.0 - 2.0 * bm_q) * inv_sqrt2))

    # Build full dense psi_mats only for unit test & OTOC/dynamic Petz (N<=18: 18*512*512*16B = 75 MB, fast!)
    psi_mats = np.zeros((N, D, D), dtype=np.complex128)
    for a in range(N):
        dst = states ^ psi_flip[a]
        psi_mats[a, dst, states] = psi_phase[a]

    # Build quartic operator action on even & odd parity states:
    # (psi_i psi_j psi_k psi_l) |s> = ph_l(s) * ph_k(s1) * ph_j(s2) * ph_i(s3) |s ^ f_l ^ f_k ^ f_j ^ f_i>
    quads = list(itertools.combinations(range(N), 4))
    M4 = len(quads)
    D_half = D // 2
    q_idx_even = np.zeros((M4, D_half), dtype=np.int64)
    q_val_even = np.zeros((M4, D_half), dtype=np.float64)  # Wait: check if psi_i psi_j psi_k psi_l is strictly REAL for Y pairs or COMPLEX! Keep complex128 to be 100% general!
    q_val_even = np.zeros((M4, D_half), dtype=np.complex128)
    q_idx_odd = np.zeros((M4, D_half), dtype=np.int64)
    q_val_odd = np.zeros((M4, D_half), dtype=np.complex128)

    for q_id, (i, j, k, l) in enumerate(quads):
        # Apply l, then k, then j, then i on all states
        s1 = states ^ psi_flip[l]
        s2 = s1 ^ psi_flip[k]
        s3 = s2 ^ psi_flip[j]
        s4 = s3 ^ psi_flip[i]
        ph = psi_phase[l] * psi_phase[k][s1] * psi_phase[j][s2] * psi_phase[i][s3]
        q_idx_even[q_id] = inv_even[s4[even_states]]
        q_val_even[q_id] = ph[even_states]
        q_idx_odd[q_id] = inv_odd[s4[odd_states]]
        q_val_odd[q_id] = ph[odd_states]

    return psi_mats, even_states, odd_states, q_idx_even, q_val_even, q_idx_odd, q_val_odd


def _syk_worker_batch(args: Tuple) -> List[Dict]:
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["OMP_NUM_THREADS"] = "1"
    (N, seed_base, n_draws, even_states, odd_states, q_ie, q_ve, q_io, q_vo, psi_mats,
     betas_sff, t_sff, betas_otoc, t_otoc, do_otoc) = args
    rng = np.random.default_rng(seed_base)
    M4, D_h = q_ie.shape
    D = 2 * D_h
    J_std = math.sqrt(6.0 / (N ** 3))
    cols = np.arange(D_h, dtype=np.int64)[None, :]

    # Precompute off-diagonal parity blocks psi_1, psi_2 in computational basis (even -> odd and odd -> even)
    if do_otoc:
        psi1_eo = psi_mats[0][np.ix_(even_states, odd_states)]
        psi1_oe = psi_mats[0][np.ix_(odd_states, even_states)]
        psi2_eo = psi_mats[1][np.ix_(even_states, odd_states)]
        psi2_oe = psi_mats[1][np.ix_(odd_states, even_states)]

    out = []
    for _ in range(n_draws):
        J_vec = rng.normal(0.0, J_std, size=M4)
        # Assemble D_h x D_h H_even fast via np.add.at or flat bincount!
        # Flat index idx_flat = q_ie * D_h + cols[None,:]! Even faster: H_even.ravel() via np.bincount!
        flat_e = (q_ie * D_h + cols).ravel()
        vals_e = (J_vec[:, None] * q_ve).ravel()
        H_e_re = np.bincount(flat_e, weights=vals_e.real, minlength=D_h * D_h).reshape(D_h, D_h)
        H_e_im = np.bincount(flat_e, weights=vals_e.imag, minlength=D_h * D_h).reshape(D_h, D_h)
        H_e = H_e_re + 1j * H_e_im
        H_e = 0.5 * (H_e + H_e.conj().T)

        if do_otoc:
            ev_e, vec_e = la.eigh(H_e)
            flat_o = (q_io * D_h + cols).ravel()
            vals_o = (J_vec[:, None] * q_vo).ravel()
            H_o_re = np.bincount(flat_o, weights=vals_o.real, minlength=D_h * D_h).reshape(D_h, D_h)
            H_o_im = np.bincount(flat_o, weights=vals_o.imag, minlength=D_h * D_h).reshape(D_h, D_h)
            H_o = 0.5 * ((H_o_re + 1j * H_o_im) + (H_o_re + 1j * H_o_im).conj().T)
            ev_o, vec_o = la.eigh(H_o)
            evals_all = np.concatenate([ev_e, ev_o])
        else:
            ev_e = la.eigvalsh(H_e)
            evals_all = ev_e

        # Bulk level-spacing ratio <r> on middle 50% of even sector (deduplicating Kramers pairs for N=12!)
        spec_r = ev_e[::2] if (N % 8 == 4) else ev_e
        n_s = len(spec_r)
        mid = spec_r[n_s // 4: (3 * n_s) // 4]
        gaps = np.diff(mid)
        r_vals = np.minimum(gaps[1:], gaps[:-1]) / np.maximum(gaps[1:], gaps[:-1])
        r_mean = float(np.mean(r_vals))

        # SFF terms for even sector (and full shifted partition Z(beta + it))
        E0 = float(evals_all[0])
        # Shift evals relative to E0 to prevent overflow at beta=5
        de = evals_all - E0
        sff_res = {}
        for b in betas_sff:
            w_b = np.exp(-b * de)
            Z_b = float(np.sum(w_b))
            # Z(beta + i t) = sum w_b exp(-i t de)
            phases = np.exp(-1j * t_sff[:, None] * de[None, :])
            Z_bt = phases @ w_b
            sff_res[str(b)] = (Z_b, np.abs(Z_bt) ** 2, Z_bt.real, Z_bt.imag)

        otoc_res = {}
        if do_otoc:
            # Rotate psi_1, psi_2 into energy eigenbasis of both parity blocks!
            # Remember H_even, H_odd eigenbases: A_eo = vec_e^dag @ psi_eo @ vec_o, A_oe = A_eo^dag!
            P1_eo = vec_e.conj().T @ psi1_eo @ vec_o
            P1_oe = P1_eo.conj().T
            P2_eo = vec_e.conj().T @ psi2_eo @ vec_o
            P2_oe = P2_eo.conj().T
            de_e = ev_e - E0
            de_o = ev_o - E0
            for b in betas_otoc:
                ye = np.exp(-0.25 * b * de_e)
                yo = np.exp(-0.25 * b * de_o)
                Z_tot = float(np.sum(np.exp(-b * de_e)) + np.sum(np.exp(-b * de_o)))
                # Compute F(t) = (1/Z) [ Tr_even(y P1(t) y P2(0) y P1(t) y P2(0)) + Tr_odd(...) ]
                # Notice y_e P1_eo(t) y_o = (ye[:,None] * exp(+i t de_e)[:,None]) * P1_eo * (exp(-i t de_o)[None,:] * yo[None,:])!
                # Even simpler in blocks:
                # B2_eo = y_e * P2_eo * y_o, B2_oe = y_o * P2_oe * y_e
                B2_eo = (ye[:, None] * P2_eo) * yo[None, :]
                B2_oe = (yo[:, None] * P2_oe) * ye[None, :]
                f_vals = np.zeros(len(t_otoc), dtype=np.float64)
                exp_e = np.exp(1j * t_otoc[:, None] * ev_e[None, :])
                exp_o = np.exp(1j * t_otoc[:, None] * ev_o[None, :])
                for it in range(len(t_otoc)):
                    ee_t = exp_e[it]
                    eo_t = exp_o[it]
                    # A1_eo(t) = ye * (ee_t * P1_eo * eo_t.conj()) * yo
                    A1_eo = (ye * ee_t)[:, None] * P1_eo * (eo_t.conj() * yo)[None, :]
                    A1_oe = A1_eo.conj().T  #Wait careful: (e^{iHt} P1 e^{-iHt})^dag = e^{iHt} P1^dag e^{-iHt} = P1(t)!!
                    M_ee = A1_eo @ B2_oe
                    M_oo = A1_oe @ B2_eo
                    tr_val = np.sum(M_ee * M_ee.T) + np.sum(M_oo * M_oo.T)
                    f_vals[it] = float(-np.real(tr_val) / Z_tot)
                otoc_res[str(b)] = f_vals

        out.append({"r_mean": r_mean, "sff": sff_res, "otoc": otoc_res})
    return out


def _dynamic_syk_petz_decoding(psi_mats_14: np.ndarray, even_14: np.ndarray, odd_14: np.ndarray,
                               q_ie14, q_ve14, q_io14, q_vo14) -> Dict:
    """N=14 SYK dynamic Hayden-Preskill Petz interior decoding vs time t and emitted radiation qubits m_R."""
    rng = np.random.default_rng(714)
    N = 14
    M = 7
    D = 128
    D_h = 64
    J_std = math.sqrt(6.0 / (N ** 3))
    M4 = q_ie14.shape[0]
    cols = np.arange(D_h, dtype=np.int64)[None, :]

    t_grid = np.linspace(0.0, 28.0, 29)
    mR_list = [2, 3, 4, 5]
    n_draws = 12
    fe_acc = {mR: np.zeros(len(t_grid), dtype=np.float64) for mR in mR_list}

    for _ in range(n_draws):
        J_vec = rng.normal(0.0, J_std, size=M4)
        H_e_f = (J_vec[:, None] * q_ve14).ravel()
        H_e = np.bincount((q_ie14 * D_h + cols).ravel(), weights=H_e_f.real, minlength=D_h*D_h).reshape(D_h, D_h) + \
              1j * np.bincount((q_ie14 * D_h + cols).ravel(), weights=H_e_f.imag, minlength=D_h*D_h).reshape(D_h, D_h)
        H_e = 0.5 * (H_e + H_e.conj().T)
        H_o_f = (J_vec[:, None] * q_vo14).ravel()
        H_o = np.bincount((q_io14 * D_h + cols).ravel(), weights=H_o_f.real, minlength=D_h*D_h).reshape(D_h, D_h) + \
              1j * np.bincount((q_io14 * D_h + cols).ravel(), weights=H_o_f.imag, minlength=D_h*D_h).reshape(D_h, D_h)
        H_o = 0.5 * (H_o + H_o.conj().T)

        # Lift back to full 128 x 128 H_full and diagonalize once!
        H_full = np.zeros((D, D), dtype=np.complex128)
        H_full[np.ix_(even_14, even_14)] = H_e
        H_full[np.ix_(odd_14, odd_14)] = H_o
        evals, vecs = la.eigh(H_full)

        # Embed 1-qubit diary in qubit 0 (MSB, index bit 6 -> tensor C^2 x C^{64}), Haar-random state |psi_bh> on C^{64}!
        z_bh = rng.standard_normal(64) + 1j * rng.standard_normal(64)
        z_bh /= np.linalg.norm(z_bh)
        V0 = np.zeros((128, 2), dtype=np.complex128)
        V0[:64, 0] = z_bh
        V0[64:, 1] = z_bh
        V0_eig = vecs.conj().T @ V0

        for it, tv in enumerate(t_grid):
            Vt_vec = vecs @ (np.exp(-1j * tv * evals)[:, None] * V0_eig)
            for mR in mR_list:
                d_R = 1 << mR
                d_B = 128 // d_R  # Note qubit 0 (bit 6) is in B (first 7-mR bits, always >= 2)!
                # Compute Petz F_R cleanly (using only R side!)
                Vt_R = np.transpose(Vt_vec.reshape(d_B, d_R, 2), (1, 0, 2))
                nsig = np.einsum("rec,cd,sed->rs", Vt_R, 0.5 * np.eye(2), Vt_R.conj(), optimize=True)
                nsig = 0.5 * (nsig + nsig.conj().T)
                evs, U = np.linalg.eigh(nsig)
                inv_h = np.where(evs > 1e-12, 1.0 / np.sqrt(np.maximum(evs, 1e-15)), 0.0)
                P_ih = (U * inv_h[None, :]) @ U.conj().T
                # F_e = (1/4) * sum_{c,d} (0.5 * V^dag N(|c><d|)_w V)_{c,d} = 1/8 * sum_{c,d,r,s} |...|^2!
                fe_v = 0.0 + 0.0j
                for c in range(2):
                    for d in range(2):
                        E_cd = np.zeros((2, 2), dtype=np.complex128)
                        E_cd[c, d] = 1.0
                        N_cd = np.einsum("rea,ab,seb->rs", Vt_R, E_cd, Vt_R.conj(), optimize=True)
                        Yw = P_ih @ N_cd @ P_ih
                        adj = np.einsum("rec,rs,sed->cd", Vt_R.conj(), Yw, Vt_R, optimize=True)
                        fe_v += 0.5 * adj[c, d]
                fe_acc[mR][it] += float(np.real(fe_v) / 4.0)

    out_dyn = {
        "N": 14,
        "n_draws": n_draws,
        "t_grid": [float(v) for v in t_grid],
        "curves_by_mR": {str(mR): [float(v / n_draws) for v in fe_acc[mR]] for mR in mR_list},
    }
    return out_dyn


def run_exp3_syk_ed() -> Dict:
    t0 = time.time()
    # Unit Test 7B-3: Verify Clifford {psi_i, psi_j} = delta_ij, Hermiticity, tracelessness, parity block, & trace identity!
    ut_syk = {}
    psi14, ev14, od14, qie14, qve14, qio14, qvo14 = _build_syk_quartic_terms(14)
    # Check Clifford on N=14
    max_cliff_err = 0.0
    I14 = np.eye(psi14.shape[1], dtype=np.complex128)
    for i in range(14):
        for j in range(i, 14):
            anti = psi14[i] @ psi14[j] + psi14[j] @ psi14[i]
            target = I14 if (i == j) else 0.0 * I14
            max_cliff_err = max(max_cliff_err, float(np.max(np.abs(anti - target))))
    assert max_cliff_err < 1e-13, f"SYK Clifford error: {max_cliff_err}"

    # Deterministic H check for N=14
    rng_u = np.random.default_rng(1)
    M4_14 = qie14.shape[0]
    D14_h = len(ev14)
    J_test = rng_u.normal(0.0, math.sqrt(6.0 / (14 ** 3)), size=M4_14)
    cols14 = np.arange(D14_h, dtype=np.int64)[None, :]
    fe_u = (J_test[:, None] * qve14).ravel()
    He_u = np.bincount((qie14 * D14_h + cols14).ravel(), weights=fe_u.real, minlength=D14_h*D14_h).reshape(D14_h, D14_h) + \
           1j * np.bincount((qie14 * D14_h + cols14).ravel(), weights=fe_u.imag, minlength=D14_h*D14_h).reshape(D14_h, D14_h)
    fo_u = (J_test[:, None] * qvo14).ravel()
    Ho_u = np.bincount((qio14 * D14_h + cols14).ravel(), weights=fo_u.real, minlength=D14_h*D14_h).reshape(D14_h, D14_h) + \
           1j * np.bincount((qio14 * D14_h + cols14).ravel(), weights=fo_u.imag, minlength=D14_h*D14_h).reshape(D14_h, D14_h)
    herm_err = max(float(np.max(np.abs(He_u - He_u.conj().T))), float(np.max(np.abs(Ho_u - Ho_u.conj().T))))
    tr_err = float(abs(np.trace(He_u) + np.trace(Ho_u)))
    # Check deterministic trace variance Tr(H^2)/2^7 = (1/16) * sum J^2
    trH2_num = float(np.real(np.trace(He_u @ He_u) + np.trace(Ho_u @ Ho_u)) / 128.0)
    trH2_ex = float(np.sum(J_test ** 2) / 16.0)
    trH2_err = abs(trH2_num - trH2_ex) / trH2_ex
    assert herm_err < 1e-13 and tr_err < 1e-12 and trH2_err < 1e-13
    ut_syk = {
        "max_clifford_err": max_cliff_err,
        "hermiticity_err": herm_err,
        "trace_zero_err": tr_err,
        "det_trH2_rel_err": trH2_err,
    }

    t_sff = np.geomspace(0.1, 3000.0, 56)
    t_otoc = np.linspace(0.0, 18.0, 37)
    betas_sff = [0.0, 2.0, 5.0]
    betas_otoc = [1.0, 2.0, 4.0, 6.0, 8.0]

    # Parallel SYK ensembles for N = 12, 14, 16, 18
    specs = [(12, 180, False), (14, 160, True), (16, 96, True), (18, 40, True)]
    n_workers = min(10, os.cpu_count() or 8)
    by_N = {}
    for N, tot_draws, do_otoc in specs:
        if N == 14:
            psi_m, ev_s, od_s, qie, qve, qio, qvo = psi14, ev14, od14, qie14, qve14, qio14, qvo14
        else:
            psi_m, ev_s, od_s, qie, qve, qio, qvo = _build_syk_quartic_terms(N)
        batches = []
        per_w = math.ceil(tot_draws / n_workers)
        rem = tot_draws
        wid = 0
        while rem > 0:
            take = min(per_w, rem)
            batches.append((N, 10000 * N + wid * 97, take, ev_s, od_s, qie, qve, qio, qvo,
                            psi_m if do_otoc else None, betas_sff, t_sff, betas_otoc, t_otoc, do_otoc))
            rem -= take
            wid += 1

        all_draws = []
        with concurrent.futures.ProcessPoolExecutor(max_workers=n_workers) as pool:
            for bres in pool.map(_syk_worker_batch, batches):
                all_draws.extend(bres)

        r_list = [d["r_mean"] for d in all_draws]
        r_mean = float(np.mean(r_list))
        r_err = float(np.std(r_list, ddof=1) / math.sqrt(len(r_list)))
        rmt_class = {12: ("GSE", 0.6744), 14: ("GUE", 0.5996), 16: ("GOE", 0.5307), 18: ("GUE", 0.5996)}[N]

        # Aggregate SFF: g(t, beta) = <|Z|^2> / <Z>^2, g_c = (<|Z|^2> - |<Z>|^2) / <Z>^2
        sff_by_beta = {}
        for b in betas_sff:
            bk = str(b)
            Zs = np.array([d["sff"][bk][0] for d in all_draws])
            abs2 = np.mean([d["sff"][bk][1] for d in all_draws], axis=0)
            mean_re = np.mean([d["sff"][bk][2] for d in all_draws], axis=0)
            mean_im = np.mean([d["sff"][bk][3] for d in all_draws], axis=0)
            denom = float(np.mean(Zs)) ** 2
            g_tot = abs2 / denom
            g_conn = (abs2 - (mean_re ** 2 + mean_im ** 2)) / denom
            # Fit linear ramp slope on middle log-ramp window where g_conn rises
            i_dip = int(np.argmin(g_tot[:35]))
            t_ramp_mask = (t_sff > t_sff[min(i_dip + 2, 30)]) & (t_sff < t_sff[min(i_dip + 14, len(t_sff) - 6)])
            slope = float(np.polyfit(np.log(t_sff[t_ramp_mask]), np.log(np.maximum(g_conn[t_ramp_mask], 1e-12)), 1)[0]) if np.sum(t_ramp_mask) >= 3 else 0.0
            sff_by_beta[bk] = {
                "g_tot": [float(v) for v in g_tot],
                "g_conn": [float(v) for v in g_conn],
                "t_dip": float(t_sff[i_dip]),
                "ramp_slope": slope,
                "plateau": float(np.mean(g_tot[-8:])),
            }

        # Aggregate thermal OTOC and fit lambda_L / (2*pi*T)
        otoc_by_beta = {}
        if do_otoc:
            for b in betas_otoc:
                bk = str(b)
                f_mean = np.mean([d["otoc"][bk] for d in all_draws], axis=0)
                f0 = float(f_mean[0])
                finf = float(np.mean(f_mean[-5:]))
                norm_drop = (f0 - f_mean) / max(1e-12, f0 - finf)
                # Exponential growth window: 0.08 <= norm_drop <= 0.42
                win = (norm_drop >= 0.08) & (norm_drop <= 0.42)
                if np.sum(win) >= 3:
                    lam_L = max(0.0, float(np.polyfit(t_otoc[win], np.log(norm_drop[win]), 1)[0]))
                else:
                    # Fallback on early t in [0.5, 3.5]
                    win2 = (t_otoc >= 0.5) & (t_otoc <= 3.5) & (norm_drop > 1e-4)
                    lam_L = max(0.0, float(np.polyfit(t_otoc[win2], np.log(norm_drop[win2]), 1)[0])) if np.sum(win2) >= 2 else 0.0
                mss = 2.0 * math.pi / b
                ratio_mss = lam_L / mss
                assert f0 > 0.005 and f0 > finf, f"SYK OTOC F(0) check failed at N={N}, beta={b}: f0={f0}, finf={finf}"
                assert 0.0 < ratio_mss < 1.0, f"MSS bound/chaos check failed at N={N}, beta={b}: ratio={ratio_mss}"
                otoc_by_beta[bk] = {
                    "beta": b,
                    "F_t": [float(v) for v in f_mean],
                    "lambda_L": lam_L,
                    "mss_2piT": mss,
                    "lambda_over_mss": ratio_mss,
                }

        by_N[str(N)] = {
            "N": N,
            "n_draws": tot_draws,
            "rmt_class": rmt_class[0],
            "rmt_exact_r": rmt_class[1],
            "r_mean": r_mean,
            "r_err": r_err,
            "sff_by_beta": sff_by_beta,
            "otoc_by_beta": otoc_by_beta,
        }

    dyn_petz = _dynamic_syk_petz_decoding(psi14, ev14, od14, qie14, qve14, qio14, qvo14)
    dt = time.time() - t0
    r_str = ", ".join(f"N={k}:{by_N[k]['rmt_class']} {by_N[k]['r_mean']:.4f}" for k in ("12", "14", "16", "18"))
    b8 = by_N["18"]["otoc_by_beta"]["8.0"]
    print(
        f"  [Exp 3 SYK ED PASS ({dt:.2f}s)] {r_str} | N=18 b=8 lam/2piT={b8['lambda_over_mss']:.4f} "
        f"| DynPetz F(t=28,mR=5)={dyn_petz['curves_by_mR']['5'][-1]:.4f}"
    )
    return {
        "unit_test_7B_3": ut_syk,
        "t_sff": [float(v) for v in t_sff],
        "t_otoc": [float(v) for v in t_otoc],
        "by_N": by_N,
        "dynamic_syk14_petz": dyn_petz,
        "elapsed_sec": dt,
    }


def main() -> None:
    t0 = time.time()
    ARTIFACTS_DIR.mkdir(parents=True, exist_ok=True)
    print("=== [Phase 7B] Lean-4 QEC/RT/Petz, PSSY Replica Wormholes, Petz Decoding & SYK Chaos ===")

    lean_res = run_lean_qec_check()
    print(f"  [Lean 4 PASS] core_theorems={len(lean_res['core_theorems'])}, total={lean_res['total_theorems']}, sorry={lean_res['sorry_admit_count']}")

    e1 = run_exp1_pssy()
    e2 = run_exp2_petz_decoding()
    e3 = run_exp3_syk_ed()

    out = {
        "lean_qec_certificate": lean_res,
        "exp1_pssy_resolvent": e1,
        "exp2_petz_decoding": e2,
        "exp3_syk_ed_chaos": e3,
        "elapsed_sec": time.time() - t0,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"Saved {OUT_JSON} in {out['elapsed_sec']:.2f}s")


if __name__ == "__main__":
    main()
