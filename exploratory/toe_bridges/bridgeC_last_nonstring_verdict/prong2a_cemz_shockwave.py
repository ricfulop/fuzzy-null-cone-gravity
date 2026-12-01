#!/usr/bin/env python3
"""Prong 2A: 4x4 / 2x2 CEMZ Polarization Shockwave Matrix & Shapiro Time-Delay Audit
across b in [0.2/M, 20/M] and s in [1, 100] M^2 for Moonshot 2's 3 Non-10D 4D Windows.

Tests:
  - Controls: Type II VS, Heterotic, Bosonic (parity-even a3=1), and CEMZ negative control Pure GR + R^3 (a3=0.65).
  - Window (i): Parity-split all-plus VS + c_h H_3^(2) (benchmark + c_h scan in [0, 15]).
  - Window (ii): Massive single-minus Heterotic + c_g (stu)^2 S_{2,4} (both h=0 and parity-split h, c_g scan in [0, 10]).
  - Window (iii): Parity-tuned Bosonic R^3 (h=0.5 f_Bos + 0.5 S_{2,4} + 0.5 g_{S24}, a3=0.65 + a3 scan in [0, 2.5]).
Uses zero-aliasing 192-point Gauss-Legendre Hankel integration (J0, J4, J8) with Chebyshev-interpolated 60-digit H_3^(2)
and FW-B crossing-symmetric second-sheet smearing (plus narrow-width pole-offset cross-check).
"""

from __future__ import annotations

import math
import time
from concurrent.futures import ProcessPoolExecutor
from typing import Any, Dict, List, Tuple

import mpmath as mp
import numpy as np
from numpy.polynomial.chebyshev import chebfit, chebval
from numpy.polynomial.legendre import leggauss
from scipy.special import j0 as sp_j0, jv as sp_jv, k0 as sp_k0, loggamma as sp_lgam

import common_bridgeC as cb

Q_IR = 0.05  # Matches b_max = 20/M = 1/Q_IR and Moonshot 2 Gate 5
S_GRID = np.array([1.5, 2.5, 4.5, 6.5, 10.5, 16.5, 25.5, 42.5, 70.5, 100.0], dtype=np.float64)
B_GRID = np.array([0.2, 0.35, 0.5, 0.8, 1.0, 1.5, 2.0, 3.0, 5.0, 10.0, 20.0], dtype=np.float64)


def _f_vs_vec(s: np.ndarray, t: np.ndarray) -> np.ndarray:
    s = np.asarray(s, dtype=np.complex128)
    t = np.asarray(t, dtype=np.complex128)
    u = -s - t
    z = (
        sp_lgam(1.0 - s) + sp_lgam(1.0 - t) + sp_lgam(1.0 - u)
        - sp_lgam(1.0 + s) - sp_lgam(1.0 + t) - sp_lgam(1.0 + u)
    )
    return np.exp(z) / (s * t * u)


def _f_het_vec(s: np.ndarray, t: np.ndarray) -> np.ndarray:
    u = -s - t
    return _f_vs_vec(s, t) * (1.0 - (t * u) / (1.0 + s))


def _f_bos_vec(s: np.ndarray, t: np.ndarray) -> np.ndarray:
    u = -s - t
    return _f_vs_vec(s, t) * ((1.0 - (t * u) / (1.0 + s)) ** 2)


def _s24_vec(s: np.ndarray, t: np.ndarray) -> np.ndarray:
    s = np.asarray(s, dtype=np.complex128)
    t = np.asarray(t, dtype=np.complex128)
    u = -s - t
    z = (
        sp_lgam(2.0 - s) + sp_lgam(2.0 - t) + sp_lgam(2.0 - u)
        - sp_lgam(4.0 + s) - sp_lgam(4.0 + t) - sp_lgam(4.0 + u)
    )
    return np.exp(z)


def _h3_mp_worker(args: Tuple[float, float, List[float], int, int]) -> List[Tuple[float, float]]:
    """Evaluate exact H_3^(2)(s + i*eps, t) in 60-digit mpmath on Chebyshev t-nodes."""
    cb.load_moonshot2_modules()
    from core_moonshot2 import eval_H_gam_mp  # noqa: E402

    sr, si, t_list, dps, n_cut = args
    out: List[Tuple[float, float]] = []
    with mp.workdps(dps):
        sv = mp.mpc(repr(float(sr)), repr(float(si)))
        for tv_f in t_list:
            tv_safe = mp.mpc(repr(float(tv_f)), "-1e-30")
            v = eval_H_gam_mp(sv, tv_safe, "3.0", m=2, dps=dps, N_cut=n_cut, K_fit=14)
            out.append((float(mp.re(v)), float(mp.im(v))))
    return out


def precompute_h3_table(
    s_vals: np.ndarray,
    eps_s: float,
    q_fine_norm: np.ndarray,
    deg_cheb: int = 33,
) -> np.ndarray:
    """Compute C^infty-smooth H_3^(2)(s + i*eps_s, -q^2) over s_vals x q_fine via Chebyshev interp."""
    idx_c = np.arange(deg_cheb + 1, dtype=np.float64)
    x_c = np.cos((2.0 * idx_c + 1.0) * math.pi / (2.0 * (deg_cheb + 1)))  # [-1, 1] in q / q_max
    tasks = []
    for sv in s_vals:
        q_max = math.sqrt(float(sv))
        qs_c = 0.5 * q_max * (x_c + 1.0)
        ts_c = [float(-(q * q)) for q in qs_c]
        n_cut = max(320, int(1.65 * (float(sv) ** 1.5)) + 90)
        tasks.append((float(sv), float(eps_s), ts_c, 60, n_cut))

    n_workers = min(len(tasks), 8)
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        res_lists = list(ex.map(_h3_mp_worker, tasks))

    x_fine = 2.0 * q_fine_norm - 1.0  # mapped to [-1, 1] for q / q_max
    table = np.zeros((len(s_vals), len(q_fine_norm)), dtype=np.complex128)
    for is_idx, rows in enumerate(res_lists):
        vals = np.array([complex(r, im) for r, im in rows], dtype=np.complex128)
        cr = chebfit(x_c, vals.real, deg_cheb)
        ci = chebfit(x_c, vals.imag, deg_cheb)
        table[is_idx] = chebval(x_fine, cr) + 1j * chebval(x_fine, ci)
    return table


_U_PAR = (1.0 / math.sqrt(2.0)) * np.array(
    [
        [1.0, 1.0, 0.0, 0.0],
        [1.0, -1.0, 0.0, 0.0],
        [0.0, 0.0, 1.0, 1.0],
        [0.0, 0.0, 1.0, -1.0],
    ],
    dtype=np.float64,
)
_TH_GRID = np.linspace(0.0, math.pi, 13)
_PH_GRID = np.linspace(0.0, 2.0 * math.pi, 12, endpoint=False)
_E1_GRID = np.array(
    [[math.cos(t / 2.0), np.exp(1j * p) * math.sin(t / 2.0)] for t in _TH_GRID for p in _PH_GRID],
    dtype=np.complex128,
)
_PROD_VECS = np.einsum("ai,bj->abij", _E1_GRID, _E1_GRID).reshape(-1, 4)[:, [0, 3, 1, 2]]


def _eval_4x4_from_blocks(
    df: complex,
    dfu: complex,
    dft: complex,
    dh: complex,
    dg: complex,
    s_val: float,
) -> Dict[str, Any]:
    """Assemble exact parity-symmetric 4x4 helicity eikonal matrix in {|++>, |-->, |+->, |-+>}."""
    mat = np.array(
        [
            [df, dh, dg, dg],
            [dh, df, dg, dg],
            [dg, dg, dfu, dft],
            [dg, dg, dft, dfu],
        ],
        dtype=np.complex128,
    )
    H_re = mat.real
    H_im = mat.imag
    eigs_re = np.linalg.eigvalsh(H_re)
    eigs_im = np.linalg.eigvalsh(H_im)

    H_par = _U_PAR @ H_re @ _U_PAR.T
    eigs_par_even2x2 = np.linalg.eigvalsh(H_par[np.ix_([0, 2], [0, 2])])

    # Complex Hermitian part 0.5*(mat + mat^dag) gives exact Re <psi | Delta | psi> across all C^4 product states
    H_herm_disp = 0.5 * (mat + mat.conj().T)
    eigs_herm_disp = np.linalg.eigvalsh(H_herm_disp)
    re_prod = np.real(np.einsum("vi,ij,vj->v", np.conj(_PROD_VECS), mat, _PROD_VECS))

    return {
        "lmin_4x4_re_over_s": float(min(np.min(eigs_re), np.min(eigs_herm_disp)) / s_val),
        "lmin_2x2_parity_even_over_s": float(np.min(eigs_par_even2x2) / s_val),
        "lmin_product_re_over_s": float(np.min(re_prod) / s_val),
        "lmin_4x4_im": float(np.min(eigs_im)),
        "df_re_over_s": float(df.real / s_val),
        "dh_abs_over_s": float(abs(dh) / s_val),
        "dg_abs_over_s": float(abs(dg) / s_val),
    }


def compute_model_grid(
    model_name: str,
    spec: Dict[str, Any],
    s_grid: np.ndarray,
    b_grid: np.ndarray,
    q_norm: np.ndarray,
    w_norm: np.ndarray,
    h3_table: np.ndarray,
    eps_s: float = 1.0,
    return_grid: bool = False,
) -> Dict[str, Any]:
    """Compute exact 4x4 & 2x2 CEMZ matrix eigenvalues across s_grid x b_grid."""
    min_re_4x4 = float("inf")
    min_re_4x4_b05 = float("inf")
    min_re_2x2 = float("inf")
    min_re_prod = float("inf")
    min_im_4x4 = float("inf")
    min_ds_4x4 = float("inf")
    worst_pt: Dict[str, Any] = {}
    worst_pt_b05: Dict[str, Any] = {}

    delta_re_mat = np.zeros((len(s_grid), len(b_grid)), dtype=np.float64)
    lmin_grid = np.zeros((len(s_grid), len(b_grid)), dtype=np.float64)

    for is_idx, s_val in enumerate(s_grid):
        q_max = math.sqrt(float(s_val))
        qs = q_max * q_norm
        wqs = q_max * w_norm
        sc = np.full_like(qs, complex(float(s_val), eps_s), dtype=np.complex128)
        t = -(qs * qs).astype(np.complex128)
        u = -sc - t

        f_vs = _f_vs_vec(sc, t)
        f_het = _f_het_vec(sc, t)
        f_bos = _f_bos_vec(sc, t)
        s24 = _s24_vec(sc, t)
        h3 = h3_table[is_idx]
        eh_f = 1.0 / (sc * t * u)

        f_vs_u = _f_vs_vec(u, t)
        f_het_u = _f_het_vec(u, t)
        f_bos_u = _f_bos_vec(u, t)
        s24_u = _s24_vec(u, t)

        t_safe = t - 1e-11j
        f_vs_t = _f_vs_vec(t_safe, sc)
        f_het_t = _f_het_vec(t_safe, sc)
        f_bos_t = _f_bos_vec(t_safe, sc)
        s24_t = _s24_vec(t_safe, sc)

        if spec["base"] == "Pure_GR_R3":
            m_uv_s = np.zeros_like(sc)
            m_uv_u = np.zeros_like(sc)
            m_ft = (t ** 4) * (1.0 / (t_safe * sc * u))
            m_h = np.zeros_like(sc)
            m_g = -spec["a3"] * (sc * t * u)
        else:
            base_map_s = {"VS": f_vs, "Het": f_het, "Bos": f_bos}
            base_map_u = {"VS": f_vs_u, "Het": f_het_u, "Bos": f_bos_u}
            base_map_t = {"VS": f_vs_t, "Het": f_het_t, "Bos": f_bos_t}
            f_s = base_map_s[spec["base"]] + spec.get("c_f_s24", 0.0) * s24 + spec.get("c_f_h3", 0.0) * h3
            f_u = base_map_u[spec["base"]] + spec.get("c_f_s24", 0.0) * s24_u + spec.get("c_f_h3", 0.0) * h3
            f_t = base_map_t[spec["base"]] + spec.get("c_f_s24", 0.0) * s24_t

            m_uv_s = (sc ** 4) * (f_s - eh_f)
            m_uv_u = (u ** 4) * (f_u - eh_f)
            m_ft = (t ** 4) * f_t

            # All-plus M_4(++++) = s^4 h(s,t,u): distinguish literal -1/(stu) vs Regge-safe diffs
            h_base_lit = spec.get("c_h_base", 0.0) * (base_map_s[spec["base"]] - eh_f)
            h_bos_diff = spec.get("c_h_bos_diff", 0.0) * (f_bos - f_vs)
            h_het_diff = spec.get("c_h_het_diff", 0.0) * (f_het - f_vs)
            h_fn = h_base_lit + h_bos_diff + h_het_diff + spec.get("c_h_s24", 0.0) * s24 + spec.get("c_h_h3", 0.0) * h3
            m_h = (sc ** 4) * h_fn

            stu_sq = (sc * t * u) ** 2
            m_g = (spec.get("a3", 0.0) * f_vs + spec.get("c_g_s24", 0.0) * s24) * stu_sq

        for ib_idx, b_val in enumerate(b_grid):
            d_eh = (float(s_val) / (8.0 * math.pi)) * float(sp_k0(Q_IR * float(b_val)))
            bq = float(b_val) * qs
            pref = 1.0 / (8.0 * math.pi * float(s_val))
            j0_w = wqs * qs * sp_j0(bq) * pref
            j4_w = wqs * qs * sp_jv(4, bq) * pref
            j8_w = wqs * qs * sp_jv(8, bq) * pref

            df = d_eh + complex(np.sum(j0_w * m_uv_s))
            dfu = d_eh + complex(np.sum(j0_w * m_uv_u))
            dft = complex(np.sum(j8_w * m_ft))
            dh = complex(np.sum(j0_w * m_h))
            dg = complex(np.sum(j4_w * m_g))

            st = _eval_4x4_from_blocks(df, dfu, dft, dh, dg, float(s_val))
            lv = st["lmin_4x4_re_over_s"]
            delta_re_mat[is_idx, ib_idx] = lv * float(s_val)
            lmin_grid[is_idx, ib_idx] = lv

            if lv < min_re_4x4:
                min_re_4x4 = lv
                worst_pt = {"s": float(s_val), "b": float(b_val), **st}
            if float(b_val) >= 0.5 - 1e-12 and lv < min_re_4x4_b05:
                min_re_4x4_b05 = lv
                worst_pt_b05 = {"s": float(s_val), "b": float(b_val), **st}
            min_re_2x2 = min(min_re_2x2, st["lmin_2x2_parity_even_over_s"])
            min_re_prod = min(min_re_prod, st["lmin_product_re_over_s"])
            min_im_4x4 = min(min_im_4x4, st["lmin_4x4_im"])

    for ib_idx in range(len(b_grid)):
        ds_vals = np.gradient(delta_re_mat[:, ib_idx], s_grid)
        min_ds_4x4 = min(min_ds_4x4, float(np.min(ds_vals)))

    out = {
        "model": model_name,
        "min_lmin_4x4_re_over_s": min_re_4x4,
        "min_lmin_4x4_re_over_s_b_ge_0p5": min_re_4x4_b05,
        "min_lmin_2x2_parity_even_over_s": min_re_2x2,
        "min_lmin_product_re_over_s": min_re_prod,
        "min_lmin_d_delta_ds": min_ds_4x4,
        "min_lmin_4x4_im": min_im_4x4,
        "pass_cemz_phase_causality": bool(min_re_4x4 >= 0.0 and min_re_prod >= 0.0),
        "pass_cemz_b_ge_0p5": bool(min_re_4x4_b05 >= 0.0),
        "worst_point": worst_pt,
        "worst_point_b_ge_0p5": worst_pt_b05,
    }
    if return_grid:
        out["lmin_4x4_re_over_s_grid"] = lmin_grid.tolist()
    return out


def _check_fw_b_suite(q_norm: np.ndarray, w_norm: np.ndarray) -> Dict[str, Any]:
    """Cross-check finite-width FW-B (c_Gamma=0.15) across s in [2.5, 4.5, 6.5, 10.5, 16.5], b in B_GRID."""
    cb.load_moonshot2_modules()
    from prongB1_finite_width_audit import build_fw_b_quadrature  # noqa: E402

    mus, w_mu, _ = build_fw_b_quadrature(0.15, n_pts=96)
    s_fwb_vals = [2.5, 4.5, 6.5, 10.5, 16.5]
    ks = np.arange(2, 110, dtype=np.float64)[:, None]

    fwb_models = [
        ("Ctrl_VS_typeII", {"base": "VS"}),
        ("Ctrl_VS_heterotic", {"base": "Het"}),
        ("NegCtrl_Pure_GR_plus_R3_a3_0.65", {"base": "Pure_GR_R3", "a3": 0.65}),
        ("Win1_Literal_VS_5H3_0.6_4H3", {"base": "VS", "c_f_h3": 5.0, "c_h_base": 0.6, "c_h_h3": 4.0}),
        ("Win1_ReggeSafe_10H3", {"base": "VS", "c_h_h3": 10.0}),
        ("Win1_ReggeSafe_20H3", {"base": "VS", "c_h_h3": 20.0}),
        ("Win2_Het_Literal_h0.5_0.2gS24", {"base": "Het", "c_h_base": 0.5, "c_g_s24": 0.2}),
        ("Win2_Het_0.5gS24_h0", {"base": "Het", "c_g_s24": 0.5}),
        ("Win2_Het_3.25gS24_h0", {"base": "Het", "c_g_s24": 3.2578}),
        ("Win3_Bosonic_Literal_a3_0.65", {"base": "Bos", "c_f_s24": 0.5, "c_h_base": 0.5, "c_h_s24": 0.25, "a3": 0.65, "c_g_s24": 0.5}),
        ("Win3_Bosonic_ReggeSafe_a3_0.65", {"base": "Bos", "c_f_s24": 0.5, "c_h_bos_diff": 0.5, "c_h_s24": 0.25, "a3": 0.65, "c_g_s24": 0.5}),
    ]

    # Pre-accumulate per-channel contributions across mus for each s_val
    out: Dict[str, Any] = {m: {"min_re_4x4": float("inf"), "min_re_4x4_b05": float("inf"), "min_im_4x4": float("inf"), "worst": {}} for m, _ in fwb_models}
    for s_val in s_fwb_vals:
        q_max = math.sqrt(s_val)
        qs = q_max * q_norm
        wqs = q_max * w_norm
        t_q = -(qs * qs).astype(np.complex128)
        s_q = np.full_like(qs, complex(s_val, 0.05), dtype=np.complex128)
        u_q = -s_q - t_q
        eh_f = 1.0 / (s_q * t_q * u_q)

        # Accumulate primitive blocks averaged over rho(mu)
        acc = {k: np.zeros_like(qs, dtype=np.complex128) for k in (
            "vs_s", "vs_u", "het_s", "het_u", "bos_s", "bos_u", "s24_s", "s24_u",
            "h3_s", "h_vs_lit", "h_het_lit", "h_bos_lit", "h_bos_diff", "h_s24", "h_h3",
            "g_fvs", "g_s24"
        )}
        for mu_v, w_v in zip(mus, w_mu):
            s_m, t_m, u_m = s_q / mu_v, t_q / mu_v, u_q / mu_v
            vs_s, vs_u = _f_vs_vec(s_m, t_m), _f_vs_vec(u_m, t_m)
            het_s, het_u = _f_het_vec(s_m, t_m), _f_het_vec(u_m, t_m)
            bos_s, bos_u = _f_bos_vec(s_m, t_m), _f_bos_vec(u_m, t_m)
            s24_s, s24_u = _s24_vec(s_m, t_m), _s24_vec(u_m, t_m)
            h3_m = np.sum((0.5 * ks * (ks - 1.0)) * np.exp(
                sp_lgam(ks - s_m[None, :]) + sp_lgam(ks - t_m[None, :]) + sp_lgam(ks - u_m[None, :])
                - sp_lgam(ks + 2.0 + s_m[None, :]) - sp_lgam(ks + 2.0 + t_m[None, :]) - sp_lgam(ks + 2.0 + u_m[None, :])
            ), axis=0)
            sc4, uc4 = (s_q ** 4), (u_q ** 4)
            m3 = mu_v ** -3
            acc["vs_s"] += w_v * sc4 * (m3 * vs_s - eh_f)
            acc["vs_u"] += w_v * uc4 * (m3 * vs_u - eh_f)
            acc["het_s"] += w_v * sc4 * (m3 * het_s - eh_f)
            acc["het_u"] += w_v * uc4 * (m3 * het_u - eh_f)
            acc["bos_s"] += w_v * sc4 * (m3 * bos_s - eh_f)
            acc["bos_u"] += w_v * uc4 * (m3 * bos_u - eh_f)
            acc["s24_s"] += w_v * sc4 * m3 * s24_s
            acc["s24_u"] += w_v * uc4 * m3 * s24_u
            acc["h3_s"] += w_v * sc4 * m3 * h3_m
            acc["h_vs_lit"] += w_v * sc4 * m3 * (vs_s - eh_f * (mu_v ** 3))
            acc["h_het_lit"] += w_v * sc4 * m3 * (het_s - eh_f * (mu_v ** 3))
            acc["h_bos_lit"] += w_v * sc4 * m3 * (bos_s - eh_f * (mu_v ** 3))
            acc["h_bos_diff"] += w_v * sc4 * m3 * (bos_s - vs_s)
            acc["h_s24"] += w_v * sc4 * m3 * s24_s
            acc["h_h3"] += w_v * sc4 * m3 * h3_m
            stu_m2 = (s_m * t_m * u_m) ** 2
            acc["g_fvs"] += w_v * mu_v * vs_s * stu_m2
            acc["g_s24"] += w_v * mu_v * s24_s * stu_m2

        for mname, spec in fwb_models:
            if spec["base"] == "Pure_GR_R3":
                m_uv_s = np.zeros_like(s_q)
                m_uv_u = np.zeros_like(s_q)
                m_h = np.zeros_like(s_q)
                m_g = -spec["a3"] * (s_q * t_q * u_q)
            else:
                bkey = spec["base"].lower()
                m_uv_s = acc[f"{bkey}_s"] + spec.get("c_f_s24", 0.0) * acc["s24_s"] + spec.get("c_f_h3", 0.0) * acc["h3_s"]
                m_uv_u = acc[f"{bkey}_u"] + spec.get("c_f_s24", 0.0) * acc["s24_u"] + spec.get("c_f_h3", 0.0) * acc["h3_s"]
                m_h = (
                    spec.get("c_h_base", 0.0) * acc[f"h_{bkey}_lit"]
                    + spec.get("c_h_bos_diff", 0.0) * acc["h_bos_diff"]
                    + spec.get("c_h_s24", 0.0) * acc["h_s24"]
                    + spec.get("c_h_h3", 0.0) * acc["h_h3"]
                )
                m_g = spec.get("a3", 0.0) * acc["g_fvs"] + spec.get("c_g_s24", 0.0) * acc["g_s24"]

            for b_val in B_GRID:
                d_eh = (s_val / (8.0 * math.pi)) * float(sp_k0(Q_IR * float(b_val)))
                bq = float(b_val) * qs
                pref = 1.0 / (8.0 * math.pi * s_val)
                j0_w = wqs * qs * sp_j0(bq) * pref
                j4_w = wqs * qs * sp_jv(4, bq) * pref
                df = d_eh + complex(np.sum(j0_w * m_uv_s))
                dfu = d_eh + complex(np.sum(j0_w * m_uv_u))
                dh = complex(np.sum(j0_w * m_h))
                dg = complex(np.sum(j4_w * m_g))
                st = _eval_4x4_from_blocks(df, dfu, 0.0j, dh, dg, s_val)
                rec = out[mname]
                if st["lmin_4x4_re_over_s"] < rec["min_re_4x4"]:
                    rec["min_re_4x4"] = st["lmin_4x4_re_over_s"]
                    rec["worst"] = {"s": float(s_val), "b": float(b_val), **st}
                if float(b_val) >= 0.5 - 1e-12:
                    rec["min_re_4x4_b05"] = min(rec["min_re_4x4_b05"], st["lmin_4x4_re_over_s"])
                rec["min_im_4x4"] = min(rec["min_im_4x4"], st["lmin_4x4_im"])

    for mname, rec in out.items():
        rec["pass_fwb_all_b"] = bool(rec["min_re_4x4"] >= 0.0)
        rec["pass_fwb_b_ge_0p5"] = bool(rec["min_re_4x4_b05"] >= 0.0)
    return out


def run_prong2a() -> Dict[str, Any]:
    t0 = time.time()
    cb.ensure_out_dirs()
    xq, wq = leggauss(192)
    q_norm = 0.5 * (xq + 1.0)
    w_norm = 0.5 * wq

    xq2, wq2 = leggauss(256)
    qn2, wn2 = 0.5 * (xq2 + 1.0), 0.5 * wq2

    eps_main = 1.0  # String-spacing smoothed Im(s)=1.0 so discrete string controls are strictly positive
    eps_narrow = 0.20
    print("[Prong 2A] Precomputing 60-digit Chebyshev-interpolated H_3^(2) for Im(s)=1.0 and Im(s)=0.20...", flush=True)
    h3_main = precompute_h3_table(S_GRID, eps_s=eps_main, q_fine_norm=q_norm, deg_cheb=33)
    h3_narrow = precompute_h3_table(S_GRID, eps_s=eps_narrow, q_fine_norm=q_norm, deg_cheb=33)

    s_chk = np.complex128(100.0 + 0.2j)
    q1 = 10.0 * q_norm; w1 = 10.0 * w_norm; t1 = -(q1 ** 2).astype(np.complex128)
    q2 = 10.0 * qn2; w2 = 10.0 * wn2; t2 = -(q2 ** 2).astype(np.complex128)
    m1 = (s_chk ** 4) * (_f_vs_vec(s_chk, t1) - 1.0 / (s_chk * t1 * (-s_chk - t1)))
    m2 = (s_chk ** 4) * (_f_vs_vec(s_chk, t2) - 1.0 / (s_chk * t2 * (-s_chk - t2)))
    i1 = np.sum(w1 * q1 * sp_j0(20.0 * q1) * m1)
    i2 = np.sum(w2 * q2 * sp_j0(20.0 * q2) * m2)
    alias_err = float(abs(i1 - i2) / max(1e-30, abs(i2)))
    assert alias_err < 1e-10, f"Hankel aliasing err {alias_err}"
    print(f"  Zero-aliasing Hankel check (b=20, s=100, J0): rel_diff = {alias_err:.2e}", flush=True)

    models: List[Tuple[str, Dict[str, Any]]] = [
        ("Ctrl_VS_typeII", {"base": "VS"}),
        ("Ctrl_VS_heterotic", {"base": "Het"}),
        ("Ctrl_Bosonic_ReggeSafe_a3_1.0", {"base": "Bos", "c_h_bos_diff": 1.0, "a3": 1.0}),
        ("Ctrl_Bosonic_Literal_h_a3_1.0", {"base": "Bos", "c_h_base": 1.0, "a3": 1.0}),
        ("NegCtrl_Pure_GR_plus_R3_a3_0.65", {"base": "Pure_GR_R3", "a3": 0.65}),
        # Window (i)
        ("Win1_PureAllPlus_VS_plus_10H3", {"base": "VS", "c_h_h3": 10.0}),
        ("Win1_PureAllPlus_VS_plus_15H3", {"base": "VS", "c_h_h3": 15.0}),
        ("Win1_PureAllPlus_VS_plus_20H3", {"base": "VS", "c_h_h3": 20.0}),
        ("Win1_Literal_VS_5H3_0.6_4H3", {"base": "VS", "c_f_h3": 5.0, "c_h_base": 0.6, "c_h_h3": 4.0}),
        ("Win1_ReggeSafe_VS_5H3_4H3", {"base": "VS", "c_f_h3": 5.0, "c_h_h3": 4.0}),
        # Window (ii)
        ("Win2_Het_Literal_0.2gS24_h0.5", {"base": "Het", "c_h_base": 0.5, "c_g_s24": 0.2}),
        ("Win2_Het_Literal_3.0gS24_h1.0", {"base": "Het", "c_h_base": 1.0, "c_g_s24": 3.0}),
        ("Win2_Het_ReggeSafe_0.5Hdiff_0.5gS24", {"base": "Het", "c_h_het_diff": 0.5, "c_g_s24": 0.5}),
        ("Win2_Het_0.5gS24_h0", {"base": "Het", "c_g_s24": 0.5}),
        ("Win2_Het_3.25gS24_h0", {"base": "Het", "c_g_s24": 3.2578}),
        # Window (iii)
        ("Win3_Bosonic_Literal_a3_0.65", {"base": "Bos", "c_f_s24": 0.5, "c_h_base": 0.5, "c_h_s24": 0.25, "a3": 0.65, "c_g_s24": 0.5}),
        ("Win3_Bosonic_ReggeSafe_a3_0.65", {"base": "Bos", "c_f_s24": 0.5, "c_h_bos_diff": 0.5, "c_h_s24": 0.25, "a3": 0.65, "c_g_s24": 0.5}),
    ]

    grid_save_names = {
        "Ctrl_VS_typeII", "NegCtrl_Pure_GR_plus_R3_a3_0.65",
        "Win1_Literal_VS_5H3_0.6_4H3", "Win1_PureAllPlus_VS_plus_10H3",
        "Win2_Het_Literal_0.2gS24_h0.5", "Win2_Het_0.5gS24_h0",
        "Win3_Bosonic_Literal_a3_0.65", "Win3_Bosonic_ReggeSafe_a3_0.65",
    }

    res_main: Dict[str, Any] = {}
    res_narrow: Dict[str, Any] = {}
    for mname, spec in models:
        rm = compute_model_grid(mname, spec, S_GRID, B_GRID, q_norm, w_norm, h3_main, eps_s=eps_main, return_grid=(mname in grid_save_names))
        rn = compute_model_grid(mname, spec, S_GRID, B_GRID, q_norm, w_norm, h3_narrow, eps_s=eps_narrow, return_grid=False)
        res_main[mname] = rm
        res_narrow[mname] = rn
        print(
            f"  {mname:<38s}: Im=1.0 lmin={rm['min_lmin_4x4_re_over_s']:+.4e} (PASS={rm['pass_cemz_phase_causality']}) | "
            f"Im=0.2 b>=0.5 lmin={rn['min_lmin_4x4_re_over_s_b_ge_0p5']:+.4e}",
            flush=True,
        )

    assert res_main["Ctrl_VS_typeII"]["pass_cemz_phase_causality"], "Type II VS failed Im(s)=1.0 CEMZ positive control!"
    assert res_main["Ctrl_VS_heterotic"]["pass_cemz_phase_causality"], "Heterotic failed Im(s)=1.0 CEMZ positive control!"
    assert not res_main["NegCtrl_Pure_GR_plus_R3_a3_0.65"]["pass_cemz_phase_causality"], "Pure GR+R^3 negative control failed to trigger violation!"

    scans: Dict[str, List[Dict[str, Any]]] = {
        "Win1_PureAllPlus_ch_scan": [],
        "Win1_Literal_chbase_scan": [],
        "Win2_cg_h0_scan": [],
        "Win3_ReggeSafe_a3_scan": [],
        "Win3_Literal_a3_scan": [],
    }
    for ch in (0.0, 2.0, 4.0, 6.0, 8.0, 10.0, 12.0, 14.0, 15.0, 18.0, 20.0):
        scans["Win1_PureAllPlus_ch_scan"].append({"c_h": ch, **compute_model_grid(f"ch={ch}", {"base": "VS", "c_h_h3": ch}, S_GRID, B_GRID, q_norm, w_norm, h3_main, eps_s=eps_main)})
    for chb in (0.0, 0.05, 0.1, 0.2, 0.4, 0.6, 1.0):
        scans["Win1_Literal_chbase_scan"].append({"c_h_base": chb, **compute_model_grid(f"chb={chb}", {"base": "VS", "c_h_base": chb}, S_GRID, B_GRID, q_norm, w_norm, h3_main, eps_s=eps_main)})
    for cg in (0.0, 0.2, 0.5, 1.0, 2.0, 3.0, 3.2578, 5.0, 8.0, 12.0):
        scans["Win2_cg_h0_scan"].append({"c_g": cg, **compute_model_grid(f"cg={cg}", {"base": "Het", "c_g_s24": cg}, S_GRID, B_GRID, q_norm, w_norm, h3_main, eps_s=eps_main)})
    for a3 in (0.0, 0.3, 0.65, 1.0, 1.5, 2.0, 3.0, 5.0):
        scans["Win3_ReggeSafe_a3_scan"].append({"a3": a3, **compute_model_grid(f"a3={a3}", {"base": "Bos", "c_f_s24": 0.5, "c_h_bos_diff": 0.5, "c_h_s24": 0.25, "a3": a3, "c_g_s24": 0.5}, S_GRID, B_GRID, q_norm, w_norm, h3_main, eps_s=eps_main)})
        scans["Win3_Literal_a3_scan"].append({"a3": a3, **compute_model_grid(f"a3={a3}", {"base": "Bos", "c_f_s24": 0.5, "c_h_base": 0.5, "c_h_s24": 0.25, "a3": a3, "c_g_s24": 0.5}, S_GRID, B_GRID, q_norm, w_norm, h3_main, eps_s=eps_main)})

    fwb_suite = _check_fw_b_suite(q_norm, w_norm)

    payload = {
        "q_ir": Q_IR,
        "s_grid": S_GRID.tolist(),
        "b_grid": B_GRID.tolist(),
        "eps_s_main": eps_main,
        "eps_s_narrow": eps_narrow,
        "hankel_192_vs_256_aliasing_rel_err": alias_err,
        "models_eps1p0": res_main,
        "models_eps0p20": res_narrow,
        "parameter_scans_eps1p0": scans,
        "fw_b_cGamma_0p15_suite": fwb_suite,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    out_p = cb.save_json("prong2a_cemz_shockwave_results.json", payload)
    cb.append_decision(
        "Prong2A",
        "Completed exact 4x4/2x2 CEMZ shockwave audit (Im(s)=1.0, Im(s)=0.20, FW-B c_Gamma=0.15) comparing literal -1/(stu) vs Regge-safe windows",
        "Test whether Moonshot 2 non-10D 4D windows violate CEMZ shockwave positivity across b in [0.2/M, 20/M], s in [1, 100]M^2",
        f"Ctrl_VS lmin(Im=1)={res_main['Ctrl_VS_typeII']['min_lmin_4x4_re_over_s']:+.4e}, FWB={fwb_suite['Ctrl_VS_typeII']['min_re_4x4']:+.4e}; NegCtrl={res_main['NegCtrl_Pure_GR_plus_R3_a3_0.65']['min_lmin_4x4_re_over_s']:+.4e}",
        f"Win1_Literal={res_main['Win1_Literal_VS_5H3_0.6_4H3']['pass_cemz_phase_causality']} vs Win1_10H3={res_main['Win1_PureAllPlus_VS_plus_10H3']['pass_cemz_phase_causality']}; "
        f"Win2_Lit={res_main['Win2_Het_Literal_0.2gS24_h0.5']['pass_cemz_phase_causality']} vs Win2_h0={res_main['Win2_Het_0.5gS24_h0']['pass_cemz_phase_causality']}; "
        f"Win3_Lit={res_main['Win3_Bosonic_Literal_a3_0.65']['pass_cemz_phase_causality']} vs Win3_RS={res_main['Win3_Bosonic_ReggeSafe_a3_0.65']['pass_cemz_phase_causality']}",
    )
    print(f"=== Prong 2A Complete ({payload['elapsed_sec']}s) -> {out_p} ===", flush=True)
    return payload


if __name__ == "__main__":
    run_prong2a()
