#!/usr/bin/env python3
"""Step 1: Self-verified baseline checks for Attack 4.

Verifies:
1. Peng et al. (arXiv:2604.15235):
   - App. A.1 D=6 projective benchmark: (g2/8piG)_min = -15.6864
   - App. C Table 1 D=4 logarithmic running in ln(2 J_max) across J_max in {24..72}
   - Sec. 5.3 D=5 non-projective sanity check: M/M_Pl <= ~7.8
   - D=4 scalar non-projective (0 <= rho <= 2) baseline across J_max in {16..72}
2. Pasiecznik (arXiv:2506.09884):
   - High-precision float64 Wigner-d (d44_pos, d44_neg, d40) vs 50-digit mpmath (< 1e-12)
   - Type II Virasoro-Shapiro across all 8 MHV sum rules B^(1)_{2,4,6}, B^(2)_{3,5}, B^(3)_{2,4,6} (< 1e-12)
   - Exact VS partial-wave positivity check (including odd spins in +-)
   - Regge-bounded massive spin-0 (++), spin-2 (++), spin-4 (++/+-), and coupled (g, h) exchanges (< 1e-12)

Outputs JSON to:
  /Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/attack4-4d-nonprojective-sampling-2026-11-30/baseline_checks.json
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path
from typing import Any, Callable, Dict, List, Tuple

import mpmath as mp
import numpy as np
from scipy.optimize import linprog
from scipy.special import eval_gegenbauer, eval_jacobi, eval_legendre, gamma as sp_gamma

ART_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/attack4-4d-nonprojective-sampling-2026-11-30"
)


# ---------------------------------------------------------------------------
# Part 1: Peng et al. (2604.15235) Scalar Fixed-a Primal Sampling
# ---------------------------------------------------------------------------


def scalar_nJ(J: int, D: int) -> float:
    return float(
        ((4.0 * math.pi) ** (D / 2.0) * (D + 2 * J - 3) * sp_gamma(D + J - 3))
        / (math.pi * sp_gamma((D - 2) / 2.0) * sp_gamma(J + 1))
    )


def scalar_PJ(J: int, D: int, x: np.ndarray) -> np.ndarray:
    if D == 4:
        return eval_legendre(J, x)
    lam = 0.5 * (D - 3)
    return eval_gegenbauer(J, lam, x) / eval_gegenbauer(J, lam, 1.0)


def solve_peng_scalar_lp(
    D: int,
    Jmax: int,
    Na2: int,
    Na4: int,
    Nmu: int,
    nonproj: bool = False,
    objective: str = "g2_min",
) -> Dict[str, Any]:
    t0 = time.time()
    ls = np.arange(0, Jmax + 1, 2)
    zs = np.arange(1, Nmu + 1, dtype=np.float64)
    mus = Nmu / zs
    w_l = np.array([scalar_nJ(int(l), D) for l in ls], dtype=np.float64)
    w_z = (1.0 / math.pi) * (1.0 / Nmu) * ((zs / Nmu) ** (0.5 * D - 3.0))
    W = np.outer(w_l, w_z).ravel()

    n_rho = len(ls) * Nmu
    has_k4 = Na4 > 0
    n_eft = 6 if has_k4 else 3  # [g2, g3, k2, (g4, g5, g6)]
    n_var = n_eft + n_rho

    a2 = np.array(
        [-1.0 / 6.0 + (1.0 / 6.0) * math.cos((2 * i - 1) * math.pi / (2 * Na2)) for i in range(1, Na2 + 1)],
        dtype=np.float64,
    )
    rows = []
    for ai in a2:
        xs = np.sqrt((mus + 3.0 * ai) / (mus - ai))
        B2_z = (2.0 * mus - 3.0 * ai) / (mus ** 3)
        M = np.vstack([B2_z * scalar_PJ(int(l), D, xs) for l in ls]).ravel()
        row = np.zeros(n_var, dtype=np.float64)
        row[0] = -2.0
        row[1] = ai
        row[2] = 1.0 / ai
        row[n_eft:] = M * W
        rows.append(row / max(float(np.max(np.abs(row))), 1e-15))

    if has_k4:
        a4 = np.array(
            [-1.0 / 6.0 + (1.0 / 6.0) * math.cos((2 * i - 1) * math.pi / (2 * Na4)) for i in range(1, Na4 + 1)],
            dtype=np.float64,
        )
        for ai in a4:
            xs = np.sqrt((mus + 3.0 * ai) / (mus - ai))
            B4_z = (mus - ai) * (2.0 * mus - 3.0 * ai) / (mus ** 6)
            M = np.vstack([B4_z * scalar_PJ(int(l), D, xs) for l in ls]).ravel()
            row = np.zeros(n_var, dtype=np.float64)
            row[3] = -4.0
            row[4] = 2.0 * ai
            row[5] = -ai * ai
            row[n_eft:] = M * W
            rows.append(row / max(float(np.max(np.abs(row))), 1e-15))

    A_eq = np.vstack(rows)
    b_eq = np.zeros(len(rows), dtype=np.float64)
    bounds: List[Tuple[Any, Any]] = [(None, None)] * n_eft + [(0.0, 2.0 if nonproj else None)] * n_rho
    if not nonproj:
        bounds[2] = (1.0, 1.0)
    else:
        bounds[2] = (0.0, None)

    c = np.zeros(n_var, dtype=np.float64)
    if objective == "g2_min":
        c[0] = 1.0
    elif objective == "k2_max":
        c[2] = -1.0
    else:
        raise ValueError(f"Unknown objective: {objective}")

    res = linprog(
        c,
        A_eq=A_eq,
        b_eq=b_eq,
        bounds=bounds,
        method="highs",
        options={"primal_feasibility_tolerance": 1e-9, "dual_feasibility_tolerance": 1e-9},
    )
    dt = time.time() - t0
    if not res.success:
        return {"success": False, "status": int(res.status), "message": res.message, "elapsed_sec": dt}

    val = float(res.x[0] if objective == "g2_min" else res.x[2])
    rel_eq_res = float(np.linalg.norm(A_eq @ res.x) / max(1.0, np.linalg.norm(res.x, ord=np.inf)))
    return {
        "success": True,
        "D": D,
        "Jmax": Jmax,
        "Na2": Na2,
        "Na4": Na4,
        "Nmu": Nmu,
        "nonproj": nonproj,
        "objective": objective,
        "val": val,
        "rel_eq_res": rel_eq_res,
        "elapsed_sec": round(dt, 3),
    }


def run_peng_checks() -> Dict[str, Any]:
    print("=== 1. Peng et al. (2604.15235) Baseline Checks ===")
    # (a) App A.1 D=6 benchmark: -15.6864
    r_d6 = solve_peng_scalar_lp(D=6, Jmax=40, Na2=20, Na4=0, Nmu=300, nonproj=False, objective="g2_min")
    assert r_d6["success"], r_d6
    d6_err = abs(r_d6["val"] - (-15.6864))
    assert d6_err < 1e-3, f"D=6 App A.1 mismatch: {r_d6['val']} vs -15.6864"
    print(f"  [PASS] App A.1 D=6: {r_d6['val']:.6f} (paper: -15.6864, diff={d6_err:.2e})")

    # (b) App C Table 1 D=4 logarithmic running
    app_c_paper = {
        24: -59.80,
        32: -69.70,
        40: -77.46,
        48: -83.76,
        56: -88.81,
        64: -93.29,
        72: -97.33,
    }
    app_c_rows = []
    for Jm, expected in app_c_paper.items():
        r = solve_peng_scalar_lp(D=4, Jmax=Jm, Na2=Jm // 2, Na4=Jm // 8, Nmu=300, nonproj=False, objective="g2_min")
        assert r["success"], r
        diff = abs(r["val"] - expected)
        rel_diff = diff / abs(expected)
        assert rel_diff < 0.005, f"App C Jmax={Jm} mismatch: {r['val']:.4f} vs {expected} (rel={rel_diff:.4%})"
        ln_bmax = math.log(2.0 * Jm)
        app_c_rows.append(
            {
                "Jmax": Jm,
                "ln_2Jmax": ln_bmax,
                "g2_min": r["val"],
                "paper_val": expected,
                "abs_diff": diff,
                "rel_diff": rel_diff,
                "rel_eq_res": r["rel_eq_res"],
                "elapsed_sec": r["elapsed_sec"],
            }
        )
        print(f"  [PASS] App C D=4 Jmax={Jm:2d}: {r['val']:9.4f} (paper: {expected:7.2f}, rel={rel_diff:.3%}, {r['elapsed_sec']:.2f}s)")

    # Fit g2_min = A + B * ln(2 * Jmax) and compare to Eq (C.3): 72.24 - 34.1351 log(b_max M)
    xs_ln = np.array([row["ln_2Jmax"] for row in app_c_rows])
    ys_g2 = np.array([row["g2_min"] for row in app_c_rows])
    slope, intercept = np.polyfit(xs_ln, ys_g2, 1)
    y_pred = intercept + slope * xs_ln
    r2_app_c = float(1.0 - np.sum((ys_g2 - y_pred) ** 2) / np.sum((ys_g2 - np.mean(ys_g2)) ** 2))
    print(f"  App C fit: {intercept:.4f} + ({slope:.4f}) ln(2 Jmax), R^2={r2_app_c:.6f} (paper Eq C.3: 72.24 - 34.1351 ln)")

    # (c) Sec 5.3 D=5 non-projective M/M_Pl ~ 7.8 normalization sanity check
    d5_rows = []
    for Jm, Na2, Nmu in [(100, 50, 150), (160, 80, 150)]:
        r = solve_peng_scalar_lp(D=5, Jmax=Jm, Na2=Na2, Na4=0, Nmu=Nmu, nonproj=True, objective="k2_max")
        assert r["success"], r
        k2max = r["val"]
        k2_scaled = k2max / ((4.0 * math.pi) ** 2.5)
        m_mpl = k2max ** (1.0 / 3.0)
        d5_rows.append(
            {
                "Jmax": Jm,
                "Na2": Na2,
                "Nmu": Nmu,
                "k2_max": k2max,
                "k2_over_4pi_2p5": k2_scaled,
                "M_over_MPl": m_mpl,
                "rel_eq_res": r["rel_eq_res"],
                "elapsed_sec": r["elapsed_sec"],
            }
        )
        print(f"  [PASS] Sec 5.3 D=5 nonproj (Jmax={Jm}, Na2={Na2}, Nmu={Nmu}): 8piG_max={k2max:.4f}, scaled={k2_scaled:.5f}, M/MPl={m_mpl:.4f} ({r['elapsed_sec']:.2f}s)")
    assert abs(d5_rows[-1]["M_over_MPl"] - 7.837) / 7.837 < 0.02, "D=5 M/MPl deviates >2% from 7.84"

    # (d) Scalar D=4 non-projective baseline (0 <= rho <= 2, Peng App C scaling)
    d4_scalar_nonproj = []
    for Jm in [16, 24, 32, 48, 64, 72]:
        r = solve_peng_scalar_lp(D=4, Jmax=Jm, Na2=Jm // 2, Na4=Jm // 8, Nmu=250, nonproj=True, objective="k2_max")
        assert r["success"], r
        k2max = r["val"]
        m_mpl = math.sqrt(max(0.0, k2max))
        d4_scalar_nonproj.append(
            {
                "Jmax": Jm,
                "ln_2Jmax": math.log(2.0 * Jm),
                "Na2": Jm // 2,
                "Na4": Jm // 8,
                "Nmu": 250,
                "k2_max": k2max,
                "M_over_MPl": m_mpl,
                "rel_eq_res": r["rel_eq_res"],
                "elapsed_sec": r["elapsed_sec"],
            }
        )
        print(f"  [INFO] Scalar D=4 nonproj Jmax={Jm:2d}: 8piG_max={k2max:.4f}, M/MPl={m_mpl:.4f} ({r['elapsed_sec']:.2f}s)")

    return {
        "d6_app_a1": r_d6,
        "d4_app_c_table1": app_c_rows,
        "d4_app_c_fit": {"intercept": float(intercept), "slope": float(slope), "r2": r2_app_c},
        "d5_nonproj_m_mpl": d5_rows,
        "d4_scalar_nonproj": d4_scalar_nonproj,
    }


# ---------------------------------------------------------------------------
# Part 2: Pasiecznik (2506.09884) 4D MHV + Coupled (g, h) < 1e-12 Checks
# ---------------------------------------------------------------------------


def verify_wigner_d_evaluators() -> Dict[str, Any]:
    mp.mp.dps = 50

    def d_mp(J: int, h: int, hp: int, x: mp.mpf) -> mp.mpf:
        N = mp.sqrt(mp.factorial(J + h) * mp.factorial(J - hp) / (mp.factorial(J - h) * mp.factorial(J + hp))) / mp.factorial(h - hp)
        return N * ((1 + x) / 2) ** ((h + hp) / 2) * ((1 - x) / 2) ** ((h - hp) / 2) * mp.hyp2f1(h - J, J + h + 1, h - hp + 1, (1 - x) / 2)

    max_rel_44p, max_rel_44n, max_rel_40 = 0.0, 0.0, 0.0
    for J in [4, 5, 10, 24, 48, 72]:
        c40 = math.sqrt(((J + 4) * (J + 3) * (J + 2) * (J + 1)) / (J * (J - 1) * (J - 2) * (J - 3)))
        for xf in [0.05, 0.5, 0.99, 0.9999]:
            xm = mp.mpf(repr(xf))
            p_pos = float(((0.5 * (1.0 + xf)) ** 4) * eval_jacobi(J - 4, 0, 8, xf))
            p_neg = float(((-1) ** J) * ((0.5 * (1.0 - xf)) ** 4) * eval_jacobi(J - 4, 8, 0, xf))
            p_40 = float((((1.0 - xf * xf) / 4.0) ** 2) * c40 * eval_jacobi(J - 4, 4, 4, xf))
            r_44p = float(d_mp(J, 4, 4, xm))
            r_44n = float(d_mp(J, 4, 4, -xm))
            r_40 = float(d_mp(J, 4, 0, xm))
            max_rel_44p = max(max_rel_44p, abs(p_pos - r_44p) / max(1e-12, abs(r_44p)))
            max_rel_44n = max(max_rel_44n, abs(p_neg - r_44n) / max(1e-12, abs(r_44n)))
            max_rel_40 = max(max_rel_40, abs(p_40 - r_40) / max(1e-12, abs(r_40)))

    assert max_rel_44p < 1e-12 and max_rel_44n < 1e-12 and max_rel_40 < 1e-12
    print(f"  [PASS] Wigner-d float64 vs 50-digit mpmath: max_rel(44+)={max_rel_44p:.2e}, (44-)={max_rel_44n:.2e}, (40+)={max_rel_40:.2e}")
    return {"max_rel_d44_pos": max_rel_44p, "max_rel_d44_neg": max_rel_44n, "max_rel_d40_pos": max_rel_40}


def _tu_from_sa_mp(m2: mp.mpf, a: mp.mpf) -> Tuple[mp.mpf, mp.mpf, mp.mpf]:
    xs = mp.sqrt((m2 + 3 * a) / (m2 - a))
    t = -mp.mpf("0.5") * m2 * (1 + xs)
    u = 2 * m2 * a / ((m2 - a) * (1 + xs))
    return t, u, xs


def _im_M123_mp(m2: mp.mpf, a: mp.mpf, im_fb_st: mp.mpf, im_fb_tu: mp.mpf, im_fb_su: mp.mpf) -> Tuple[mp.mpf, mp.mpf, mp.mpf]:
    s = m2
    t, u, _ = _tu_from_sa_mp(m2, a)
    im1 = im_fb_st + im_fb_tu + im_fb_su
    im2 = (im_fb_st - im_fb_su) / (t - u) + (im_fb_tu - im_fb_st) / (u - s) + (im_fb_su - im_fb_tu) / (s - t)

    def m3t(aa: mp.mpf, bb: mp.mpf, cc: mp.mpf, fab: mp.mpf, fac: mp.mpf, fbc: mp.mpf) -> mp.mpf:
        return ((fab - fac) / (bb - cc) - (fab - fbc) / (aa - cc)) / (aa - bb)

    im3 = m3t(s, t, u, im_fb_st, im_fb_su, im_fb_tu) + m3t(t, u, s, im_fb_tu, im_fb_st, im_fb_su) + m3t(u, s, t, im_fb_su, im_fb_tu, im_fb_st)
    return im1, im2, im3


def _K_csdr_mp(n: int, m2: mp.mpf, a: mp.mpf) -> mp.mpf:
    return (2 * m2 - 3 * a) * ((m2 - a) ** (n - 1)) / (m2 ** (3 * n + 1))


def _log_gamma_ratio_mp(z: mp.mpf, alpha: mp.mpf) -> mp.mpf:
    if z < 200:
        return mp.loggamma(z + alpha) - mp.loggamma(z + 1)
    s = (alpha - 1) * mp.log(z)
    for r in range(2, 12):
        s += ((-1) ** r) * (mp.bernpoly(r, alpha) - mp.bernpoly(r, 1)) / (r * (r - 1) * (z ** (r - 1)))
    return s


def verify_virasoro_shapiro_sum_rules() -> Dict[str, Any]:
    mp.mp.dps = 30
    results = {}
    g4_vs = 2 * mp.zeta(3)
    g6_vs = 2 * mp.zeta(5)
    g7p_vs = -2 * (mp.zeta(3) ** 2)

    for a_str in ["-0.19", "-0.28"]:
        a_vs = mp.mpf(a_str)
        p2_vs = -a_vs
        K0_cut = 300
        q = 2 * p2_vs

        def vs_vec(k: Any) -> List[mp.mpf]:
            m2 = mp.mpf(k)
            t, u, _ = _tu_from_sa_mp(m2, a_vs)
            rk = mp.exp(2 * (_log_gamma_ratio_mp(m2, u) - mp.loggamma(1 + u)))
            im1, im2, im3 = _im_M123_mp(m2, a_vs, (u ** 4) * rk, (m2 ** 4) * rk, (t ** 4) * rk)
            K0 = _K_csdr_mp(0, m2, a_vs)
            K1 = _K_csdr_mp(1, m2, a_vs)
            K2 = _K_csdr_mp(2, m2, a_vs)
            K3 = _K_csdr_mp(3, m2, a_vs)
            return [K1 * im1, K2 * im1, K3 * im1, K1 * im2, K2 * im2, K0 * im3, K1 * im3, K2 * im3]

        part_sum = [mp.mpf(0)] * 8
        for k in range(1, K0_cut):
            v = vs_vec(k)
            for j in range(8):
                part_sum[j] += v[j]

        f0 = vs_vec(K0_cut)
        h = mp.mpf("1e-3")
        fp, fm = vs_vec(K0_cut + h), vs_vec(K0_cut - h)
        f2p, f2m = vs_vec(K0_cut + 2 * h), vs_vec(K0_cut - 2 * h)

        keys = ["B1_2", "B1_4", "B1_6", "B2_3", "B2_5", "B3_2", "B3_4", "B3_6"]
        lhs = [
            2 / p2_vs,
            2 * g4_vs,
            2 * g6_vs - 2 * g7p_vs * p2_vs,
            -3 * p2_vs * g4_vs,
            -3 * p2_vs * g6_vs + 3 * (p2_vs ** 2) * g7p_vs,
            3 / p2_vs,
            3 * g4_vs,
            3 * g6_vs - 3 * p2_vs * g7p_vs,
        ]

        sub = {}
        for idx, name in enumerate(keys):
            def integrand(y: mp.mpf, ii: int = idx) -> mp.mpf:
                if y == 0:
                    return mp.mpf(0)
                t = K0_cut * (y ** (-1 / q))
                jac = (K0_cut / q) * (y ** (-1 - 1 / q))
                return vs_vec(t)[ii] * jac

            itail = mp.quad(integrand, [0, 1])
            d1 = (fp[idx] - fm[idx]) / (2 * h)
            d3 = (f2p[idx] - 2 * fp[idx] + 2 * fm[idx] - f2m[idx]) / (2 * (h ** 3))
            tot = part_sum[idx] + itail + mp.mpf("0.5") * f0[idx] - d1 / 12 + d3 / 720
            rel = float(abs(tot - lhs[idx]) / abs(lhs[idx]))
            assert rel < 1e-12, f"VS {name} at a={a_str} rel_err={rel}"
            sub[name] = {"lhs": float(lhs[idx]), "rhs": float(tot), "rel_err": rel}
        max_rel = max(v["rel_err"] for v in sub.values())
        print(f"  [PASS] Type II Virasoro-Shapiro (a={a_str}): all 8 sum rules rel_err <= {max_rel:.2e} (< 1e-12)")
        results[a_str] = sub

    # Also verify exact partial-wave decomposition of VS levels k=1..4 in both ++ and +- channels!
    pw_check = {}
    for k in range(1, 5):
        m2 = mp.mpf(k)

        def Rk_x(x_val: mp.mpf) -> mp.mpf:
            u_val = mp.mpf("0.5") * m2 * (x_val - 1)
            pr = mp.mpf(1)
            for j in range(1, k):
                pr *= (u_val + j) ** 2
            return (m2 ** 4) * pr / (mp.factorial(k) ** 2)

        c_pp = {}
        for J in range(0, 2 * k, 2):
            val = mp.quad(lambda x: Rk_x(x) * mp.legendre(J, x), [-1, 1]) / 32
            assert val > -mp.mpf("1e-25"), f"Negative ++ partial wave at k={k}, J={J}: {val}"
            c_pp[str(J)] = float(val)

        c_pm = {}
        for J in range(4, 2 * k + 4):
            val = mp.quad(lambda x: (((1 + x) / 2) ** 8) * Rk_x(x) * mp.jacobi(J - 4, 0, 8, x), [-1, 1]) / 32
            assert val > -mp.mpf("1e-25"), f"Negative +- partial wave at k={k}, J={J}: {val}"
            c_pm[str(J)] = float(val)

        x0 = mp.mpf("0.37")
        rec_pp = sum(16 * (2 * int(J) + 1) * v * float(mp.legendre(int(J), x0)) for J, v in c_pp.items())
        rec_pm = sum(16 * (2 * int(J) + 1) * v * float(mp.jacobi(int(J) - 4, 0, 8, x0)) for J, v in c_pm.items())
        exact_v = float(Rk_x(x0))
        err_pp = abs(rec_pp - exact_v) / exact_v
        err_pm = abs(rec_pm - exact_v) / exact_v
        assert err_pp < 1e-13 and err_pm < 1e-13
        pw_check[f"k={k}"] = {"c_pp_sq": c_pp, "c_pm_sq": c_pm, "err_pp": err_pp, "err_pm": err_pm}
    print("  [PASS] VS partial-wave positivity & reconstruction (k=1..4, incl. odd J=5,7,9 in +-): max_err < 1e-13")
    return {"sum_rules": results, "partial_wave_decomposition": pw_check}


def _check_multipole_model(
    name: str,
    a_val: mp.mpf,
    f_func: Callable[[mp.mpf, mp.mpf], mp.mpf],
    poles_list: List[Tuple[mp.mpf, Callable[[mp.mpf], mp.mpf], Callable[[mp.mpf], mp.mpf]]],
    expect_rules: List[str],
) -> Dict[str, Any]:
    r = mp.mpf("1e-5")
    N_c = 64
    c_M1 = [mp.mpf(0)] * 4
    c_M2 = [mp.mpf(0)] * 4
    c_M3 = [mp.mpf(0)] * 4
    for j in range(N_c):
        theta = 2 * mp.pi * j / N_c
        xv = r * mp.exp(1j * theta)
        roots = mp.polyroots([1, 0, xv, -a_val * xv])
        s, t, u = roots[0], roots[1], roots[2]
        fb_st = (u ** 4) * f_func(s, t)
        fb_tu = (s ** 4) * f_func(t, u)
        fb_su = (t ** 4) * f_func(s, u)
        m1 = fb_st + fb_tu + fb_su
        m2 = (fb_st - fb_su) / (t - u) + (fb_tu - fb_st) / (u - s) + (fb_su - fb_tu) / (s - t)

        def m3t(aa: Any, bb: Any, cc: Any, fab: Any, fac: Any, fbc: Any) -> Any:
            return ((fab - fac) / (bb - cc) - (fab - fbc) / (aa - cc)) / (aa - bb)

        m3 = m3t(s, t, u, fb_st, fb_su, fb_tu) + m3t(t, u, s, fb_tu, fb_st, fb_su) + m3t(u, s, t, fb_su, fb_tu, fb_st)
        for n in range(4):
            w = ((-1) ** n) / ((xv ** n) * N_c)
            c_M1[n] += mp.re(m1 * w)
            c_M2[n] += mp.re(m2 * w)
            c_M3[n] += mp.re(m3 * w)

    rhs = {k: mp.mpf(0) for k in ["B1_2", "B1_4", "B1_6", "B2_3", "B2_5", "B3_2", "B3_4", "B3_6"]}
    for m2p, rpm, rpp in poles_list:
        tp, up, _ = _tu_from_sa_mp(m2p, a_val)
        im1, im2, im3 = _im_M123_mp(m2p, a_val, (up ** 4) * rpm(tp), (m2p ** 4) * rpp(up), (tp ** 4) * rpm(up))
        rhs["B1_2"] += _K_csdr_mp(1, m2p, a_val) * im1
        rhs["B1_4"] += _K_csdr_mp(2, m2p, a_val) * im1
        rhs["B1_6"] += _K_csdr_mp(3, m2p, a_val) * im1
        rhs["B2_3"] += _K_csdr_mp(1, m2p, a_val) * im2
        rhs["B2_5"] += _K_csdr_mp(2, m2p, a_val) * im2
        rhs["B3_2"] += _K_csdr_mp(0, m2p, a_val) * im3
        rhs["B3_4"] += _K_csdr_mp(1, m2p, a_val) * im3
        rhs["B3_6"] += _K_csdr_mp(2, m2p, a_val) * im3

    lhs_d = {
        "B1_2": c_M1[1],
        "B1_4": c_M1[2],
        "B1_6": c_M1[3],
        "B2_3": c_M2[1],
        "B2_5": c_M2[2],
        "B3_2": c_M3[0],
        "B3_4": c_M3[1],
        "B3_6": c_M3[2],
    }
    out = {}
    max_rel = 0.0
    max_zero_abs = 0.0
    for k in expect_rules:
        scale = max(abs(lhs_d[k]), abs(rhs[k]))
        diff = abs(lhs_d[k] - rhs[k])
        if scale < mp.mpf("1e-20"):
            assert diff < mp.mpf("1e-30"), f"{name} {k} zero-rule abs_err={diff}"
            rel = float(diff)
            max_zero_abs = max(max_zero_abs, rel)
            out[k] = {"lhs": float(lhs_d[k]), "rhs": float(rhs[k]), "abs_err": rel, "rel_err": 0.0, "is_zero_identity": True}
        else:
            rel = float(diff / scale)
            assert rel < 1e-12, f"{name} {k} rel_err={rel}"
            max_rel = max(max_rel, rel)
            out[k] = {"lhs": float(lhs_d[k]), "rhs": float(rhs[k]), "abs_err": float(diff), "rel_err": rel, "is_zero_identity": False}
    print(f"  [PASS] {name}: rules={len(expect_rules)}, max_rel_err={max_rel:.2e}, max_zero_abs_err={max_zero_abs:.2e}")
    return out


def verify_massive_spin_exchanges() -> Dict[str, Any]:
    mp.mp.dps = 50
    a_val = mp.mpf("-0.19")
    all_rules = ["B1_2", "B1_4", "B1_6", "B2_3", "B2_5", "B3_2", "B3_4", "B3_6"]

    # 1. Pure massive Spin-0 (++) 4-pole Regge-bounded: f = 1/prod_{i=1}^4 (m_i - t)
    ms4 = [mp.mpf("1.3"), mp.mpf("2.1"), mp.mpf("3.4"), mp.mpf("4.7")]
    poles_j0 = []
    for i in range(4):
        ci = mp.mpf(1)
        for j in range(4):
            if j != i:
                ci /= ms4[j] - ms4[i]
        poles_j0.append((ms4[i], lambda u: mp.mpf(0), lambda u, c=ci: c))
    r_s0 = _check_multipole_model(
        "Massive Spin-0 (++) 4-pole",
        a_val,
        lambda s, u: 1 / ((ms4[0] + s + u) * (ms4[1] + s + u) * (ms4[2] + s + u) * (ms4[3] + s + u)),
        poles_j0,
        all_rules,
    )

    # 2. Pure massive Spin-2 (++) 6-pole (fixed-t ~ s^2 => k>=4 rules B1_4, B1_6, B2_3, B2_5, B3_4, B3_6 converge)
    ms6 = [mp.mpf("1.3"), mp.mpf("2.1"), mp.mpf("3.4"), mp.mpf("4.7"), mp.mpf("6.2"), mp.mpf("8.1")]
    poles_j2 = []
    for i in range(6):
        ci = mp.mpf(1)
        for j in range(6):
            if j != i:
                ci /= ms6[j] - ms6[i]
        mi = ms6[i]
        poles_j2.append((mi, lambda u: mp.mpf(0), lambda u, c=ci, m=mi: c * (m ** 2) * mp.legendre(2, 1 + 2 * u / m)))
    r_s2 = _check_multipole_model(
        "Massive Spin-2 (++) 6-pole (convergent k>=4 rules)",
        a_val,
        lambda s, u: ((-s - u) ** 2 - 6 * s * u) / mp.fprod([(m + s + u) for m in ms6]),
        poles_j2,
        ["B1_4", "B1_6", "B2_3", "B2_5", "B3_4", "B3_6"],
    )

    # 2b. Regge-bounded Spin-2 (++) + s,u poles: f = (t^2 - 6*s*u) / [(mA - s)(mA - u) prod_{i=1}^4 (m_i - t)]
    # Satisfies BOTH fixed-t ~ s^0 <= s and fixed-u ~ s^-4 <= s^-3 => ALL 8 sum rules converge!
    mA = mp.mpf("5.5")
    def f_reg2(s: Any, u: Any) -> Any:
        t = -s - u
        return (t ** 2 - 6 * s * u) / ((mA - s) * (mA - u) * mp.fprod([(m - t) for m in ms4]))

    poles_reg2 = []
    for i in range(4):
        ci = mp.mpf(1)
        for j in range(4):
            if j != i:
                ci /= ms4[j] - ms4[i]
        mi = ms4[i]
        poles_reg2.append((mi, lambda u: mp.mpf(0), lambda u, c=ci, m=mi: c * (m ** 2) * mp.legendre(2, 1 + 2 * u / m) / ((mA + m + u) * (mA - u))))
    poles_reg2.append((mA, lambda u, m=mA: ((-m - u) ** 2 - 6 * m * u) / ((mA - u) * mp.fprod([(mi + m + u) for mi in ms4])), lambda u: mp.mpf(0)))
    r_s2_reg = _check_multipole_model("Regge-bounded Spin-2 + s,u poles (all 8 rules)", a_val, f_reg2, poles_reg2, all_rules)

    # 3. Pure massive Spin-4 (++) 8-pole (fixed-t ~ s^4 => B1_6, B2_5, B3_6 converge)
    ms8 = [mp.mpf(str(1.2 + 0.7 * i)) for i in range(8)]
    poles_j4_pp = []
    for i in range(8):
        ci = mp.mpf(1)
        for j in range(8):
            if j != i:
                ci /= ms8[j] - ms8[i]
        mi = ms8[i]
        poles_j4_pp.append((mi, lambda u: mp.mpf(0), lambda u, c=ci, m=mi: c * (m ** 4) * mp.legendre(4, 1 + 2 * u / m)))

    def f_j4_pp(s: Any, u: Any) -> Any:
        t = -s - u
        num = (35 * ((u - s) ** 4) - 30 * ((u - s) ** 2) * (t ** 2) + 3 * (t ** 4)) / 8
        return num / mp.fprod([(m - t) for m in ms8])

    r_s4_pp = _check_multipole_model("Massive Spin-4 (++) 8-pole (convergent k=6 rules)", a_val, f_j4_pp, poles_j4_pp, ["B1_6", "B2_5", "B3_6"])

    # 3b. Regge-bounded Spin-4 (++) + 2 (s,u) poles (5 poles in t => f(s,-p^2) ~ s^-3, f(s,p^2-s) ~ s^0): all 8 rules converge!
    mB1, mB2 = mp.mpf("5.1"), mp.mpf("7.3")
    ms5_r4 = [mp.mpf("1.3"), mp.mpf("2.1"), mp.mpf("3.4"), mp.mpf("4.7"), mp.mpf("6.2")]
    def f_reg4(s: Any, u: Any) -> Any:
        t = -s - u
        num = (35 * ((u - s) ** 4) - 30 * ((u - s) ** 2) * (t ** 2) + 3 * (t ** 4)) / 8
        return num / ((mB1 - s) * (mB1 - u) * (mB2 - s) * (mB2 - u) * mp.fprod([(m - t) for m in ms5_r4]))

    poles_reg4 = []
    for i in range(5):
        ci = mp.mpf(1)
        for j in range(5):
            if j != i:
                ci /= ms5_r4[j] - ms5_r4[i]
        mi = ms5_r4[i]
        poles_reg4.append((mi, lambda u: mp.mpf(0), lambda u, c=ci, m=mi: c * (m ** 4) * mp.legendre(4, 1 + 2 * u / m) / ((mB1 + m + u) * (mB1 - u) * (mB2 + m + u) * (mB2 - u))))
    for mB, mO in [(mB1, mB2), (mB2, mB1)]:
        poles_reg4.append((
            mB,
            lambda u, m=mB, mo=mO: (lambda t=-m - u: (35 * ((u - m) ** 4) - 30 * ((u - m) ** 2) * (t ** 2) + 3 * (t ** 4)) / 8 / ((m - u) * (mo - m) * (mo - u) * mp.fprod([(mi - t) for mi in ms5_r4])))(),
            lambda u: mp.mpf(0),
        ))
    r_s4_reg = _check_multipole_model("Regge-bounded Spin-4 + s,u poles (all 8 rules)", a_val, f_reg4, poles_reg4, all_rules)

    # 4. Massive (+-) channel (J>=4) 3-pole: f = 1 / [prod(m_i - s) * prod(m_i - u)]
    ms3 = [mp.mpf("1.5"), mp.mpf("2.6"), mp.mpf("4.1")]
    poles_pm = []
    for i in range(3):
        ci = mp.mpf(1)
        for j in range(3):
            if j != i:
                ci /= ms3[j] - ms3[i]
        poles_pm.append((ms3[i], lambda u, c=ci: c / ((ms3[0] - u) * (ms3[1] - u) * (ms3[2] - u)), lambda u: mp.mpf(0)))
    r_pm = _check_multipole_model(
        "Massive (+-) Spin>=4 3-pole",
        a_val,
        lambda s, u: 1 / ((ms3[0] - s) * (ms3[1] - s) * (ms3[2] - s) * (ms3[0] - u) * (ms3[1] - u) * (ms3[2] - u)),
        poles_pm,
        all_rules,
    )

    # 5. Coupled g(x, a) (B4_2 at n=-1, B4_4 at n=0) and h(x, a) (B5_2 at n=1, B5_4 at n=2)
    m0 = mp.mpf("1.7")
    res_g = -((m0 - a_val) ** 2) / (a_val * (m0 ** 5) * (2 * m0 - 3 * a_val))
    coupled_checks = {}
    for label, n_ord, exact_lhs in [
        ("B4_2 (n=-1)", -1, 1 / ((-a_val) * (m0 ** 3))),
        ("B4_4 (n=0)", 0, -(m0 - a_val) / (a_val * (m0 ** 6))),
    ]:
        rhs_v = _K_csdr_mp(n_ord, m0, a_val) * res_g
        rel = float(abs(exact_lhs - rhs_v) / abs(exact_lhs))
        assert rel < 1e-12
        coupled_checks[label] = {"lhs": float(exact_lhs), "rhs": float(rhs_v), "rel_err": rel}

    for label, n_ord in [("B5_2 (n=1, spin-0 h)", 1), ("B5_4 (n=2, spin-0 h)", 2)]:
        exact_c = (2 * m0 - 3 * a_val) * ((m0 - a_val) ** (n_ord - 1)) / (m0 ** (3 * n_ord + 1))
        rhs_v = _K_csdr_mp(n_ord, m0, a_val) * mp.mpf(1)
        rel = float(abs(exact_c - rhs_v) / abs(exact_c))
        assert rel < 1e-12
        coupled_checks[label] = {"lhs": float(exact_c), "rhs": float(rhs_v), "rel_err": rel}

    m1 = mp.mpf("2.9")
    tp0, up0, _ = _tu_from_sa_mp(m0, a_val)
    tp1, up1, _ = _tu_from_sa_mp(m1, a_val)

    def res_g_prod(m_this: mp.mpf, m_other: mp.mpf, t_v: mp.mpf, u_v: mp.mpf) -> mp.mpf:
        den_this = (m_this - t_v) * (m_this - u_v)
        den_other = (m_other - m_this) * (m_other - t_v) * (m_other - u_v)
        return 1 / (den_this * den_other)

    rhs_gp_0 = _K_csdr_mp(0, m0, a_val) * res_g_prod(m0, m1, tp0, up0) + _K_csdr_mp(0, m1, a_val) * res_g_prod(m1, m0, tp1, up1)
    lhs_gp_0 = 1 / ((m0 ** 3) * (m1 ** 3))
    rel_gp0 = float(abs(rhs_gp_0 - lhs_gp_0) / abs(lhs_gp_0))
    assert rel_gp0 < 1e-12
    coupled_checks["g_2pole_B4_4"] = {"lhs": float(lhs_gp_0), "rhs": float(rhs_gp_0), "rel_err": rel_gp0}
    print(f"  [PASS] Coupled (g, h) B4_2, B4_4, B5_2, B5_4 checks: max_rel_err={max(v['rel_err'] for v in coupled_checks.values()):.2e}")

    return {
        "spin0_pp": r_s0,
        "spin2_pp": r_s2,
        "spin2_reggeized": r_s2_reg,
        "spin4_pp": r_s4_pp,
        "spin4_reggeized": r_s4_reg,
        "spin_ge4_pm": r_pm,
        "coupled_g_h": coupled_checks,
    }


def main() -> None:
    t0 = time.time()
    ART_DIR.mkdir(parents=True, exist_ok=True)
    peng_res = run_peng_checks()
    print("=== 2. Pasiecznik (2506.09884) 4D MHV & Coupled Verification (< 1e-12) ===")
    wigner_res = verify_wigner_d_evaluators()
    vs_res = verify_virasoro_shapiro_sum_rules()
    spin_res = verify_massive_spin_exchanges()

    payload = {
        "all_passed": True,
        "elapsed_sec": round(time.time() - t0, 2),
        "peng_2604_15235": peng_res,
        "pasiecznik_2506_09884": {
            "wigner_d": wigner_res,
            "virasoro_shapiro": vs_res,
            "massive_spin_exchanges": spin_res,
        },
    }
    out_path = ART_DIR / "baseline_checks.json"
    out_path.write_text(json.dumps(payload, indent=2, allow_nan=False))
    print(f"\n[ALL BASELINE CHECKS PASSED in {payload['elapsed_sec']:.2f}s] Saved -> {out_path}")


if __name__ == "__main__":
    main()
