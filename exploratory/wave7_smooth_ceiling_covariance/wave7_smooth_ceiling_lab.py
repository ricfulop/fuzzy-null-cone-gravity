#!/usr/bin/env python3
"""Wave 7B: Smooth-Ceiling / Finite-Trace Lorentz Covariance & Bounded-GSL Pareto Lab.

Resolves the structural gap identified in our adversarial audit of ToE Bridge A:
how smoothly tapering a finite Type II_1 spectral ceiling W(Q_hat) across width Delta
mitigates near-ceiling Gel'fand-Naimark boost anomalies, satisfies the discrete
Cauchy-Schwarz smooth-ramp lower bound proved in `wave7_smooth_ceiling.lean`, and
traces the bounded Generalized Second Law (GSL) Pareto frontier.

100% local CPU (`scipy.sparse`), strictly read-only toward Papers I-IV and Bridges A-E.
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy import linalg as sp_linalg
from scipy import sparse

REPO_ROOT = Path(__file__).resolve().parents[2]
for _p in (
    str(REPO_ROOT / "paper2" / "verification"),
    str(REPO_ROOT / "paper2" / "verification" / "wave4_20261129"),
    str(REPO_ROOT / "paper2" / "verification" / "wave5_20261129" / "corner_action"),
    str(REPO_ROOT / "exploratory" / "observer_dressed_typeII1_prop3"),
    str(REPO_ROOT / "exploratory" / "unified_cavity_ii1"),
):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import bulk_corner_curated_lab as bc  # noqa: E402
import corner_action_derivation as cad  # noqa: E402
import observer_dressed_covariance as odc  # noqa: E402
import projection_and_constraint_defects as pcd  # noqa: E402
import unified_cavity_ii1_lab as u3  # noqa: E402

DEFAULT_OUT_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave7-smooth-ceiling-covariance-2026-12-01"
)


def out_dir_path() -> Path:
    return Path(os.environ.get("WAVE7_OUT_DIR", str(DEFAULT_OUT_DIR)))


def smooth_window(energies: np.ndarray, cap: float, width: float, kind: str) -> np.ndarray:
    """Evaluate finite-ceiling amplitude weight W(E) in [0, 1] for 5 regulators."""
    e = np.asarray(energies, dtype=np.float64)
    if kind == "sharp" or width <= 0.0:
        return (e <= cap + 1e-12).astype(np.float64)

    e_lo = cap - width
    t = np.clip((e - e_lo) / width, 0.0, 1.0)
    if kind == "linear":
        w = 1.0 - t
        w[e > cap + 1e-12] = 0.0
        return w
    if kind == "cosine_hann":
        w = 0.5 * (1.0 + np.cos(math.pi * t))
        w[e > cap + 1e-12] = 0.0
        return w
    if kind == "cinf_bump":
        w = np.ones_like(e)
        mid = (t > 0.0) & (t < 1.0)
        tm = t[mid]
        a = np.exp(-1.0 / tm)
        b = np.exp(-1.0 / (1.0 - tm))
        w[mid] = b / (a + b)
        w[t >= 1.0] = 0.0
        w[e > cap + 1e-12] = 0.0
        return w
    if kind == "fermi_dirac":
        # Centered at cap - 0.5*width with temperature T_w = width / 8.0 so W(cap) ~ 0.018
        temp = max(width / 8.0, 1e-8)
        arg = np.clip((e - (cap - 0.5 * width)) / temp, -80.0, 80.0)
        return 1.0 / (1.0 + np.exp(arg))
    if kind == "overshoot_tamper":
        # Non-monotone negative-control tamper exceeding 1 on the ramp
        w = 1.0 - t + 0.55 * np.sin(math.pi * t)
        w[e > cap + 1e-12] = 0.0
        return w
    raise ValueError(f"Unknown smooth ceiling regulator: {kind}")


def build_sparse_2body_gn(j_max: int) -> Dict[str, Any]:
    """Construct sparse CSR two-body spin-2 Gel'fand-Naimark generators and energy spectrum."""
    basis, _, (_, _, lz_s), (kx_s, ky_s, _) = pcd.build_spin2_gelfand_naimark_generators(j_max)
    d1 = len(basis)
    j_vals = np.array([j for (j, _) in basis], dtype=int)
    interior = j_vals <= max(j_max - 2, 2)
    comm_1 = kx_s @ ky_s - ky_s @ kx_s
    int_err = float(np.linalg.norm((comm_1 + 1j * lz_s)[np.ix_(interior, interior)]))

    kx1_sp = sparse.csr_matrix(kx_s)
    ky1_sp = sparse.csr_matrix(ky_s)
    eye1_sp = sparse.eye(d1, format="csr", dtype=np.complex128)
    kx2_sp = sparse.kron(kx1_sp, eye1_sp, format="csr") + sparse.kron(eye1_sp, kx1_sp, format="csr")
    ky2_sp = sparse.kron(ky1_sp, eye1_sp, format="csr") + sparse.kron(eye1_sp, ky1_sp, format="csr")

    om1 = np.array([1.0 + 0.5 * (j - 1) * (j + 2) for (j, _) in basis], dtype=np.float64)
    om2 = (om1[:, None] + om1[None, :]).ravel()
    j1_arr = np.array([j1 for (j1, _) in basis for _ in basis], dtype=int)
    j2_arr = np.array([j2 for _ in basis for (j2, _) in basis], dtype=int)

    return {
        "j_max": j_max,
        "dim_1": d1,
        "dim_2": d1 * d1,
        "interior_algebra_err": int_err,
        "kx2_sp": kx2_sp,
        "ky2_sp": ky2_sp,
        "om2": om2,
        "j1_arr": j1_arr,
        "j2_arr": j2_arr,
    }


def sparse_smooth_defect_vec(
    kx_sp: sparse.csr_matrix,
    ky_sp: sparse.csr_matrix,
    w_vec: np.ndarray,
    vec: np.ndarray,
) -> np.ndarray:
    """Apply D_xy^(W) = [W K_x W, W K_y W] - W^2 [K_x, K_y] W^2 to a state vector."""
    w = np.asarray(w_vec, dtype=np.float64)
    w2 = w * w
    wv = w * vec
    w2v = w2 * vec
    term_xy = w * (kx_sp @ (w2 * (ky_sp @ wv)))
    term_yx = w * (ky_sp @ (w2 * (kx_sp @ wv)))
    comm_kxky_w2v = (kx_sp @ (ky_sp @ w2v)) - (ky_sp @ (kx_sp @ w2v))
    return term_xy - term_yx - w2 * comm_kxky_w2v


def worst_pair_state(gen: Dict[str, Any], j1_t: int, j2_t: int) -> Tuple[np.ndarray, float]:
    """Find worst-case sharp-step defect eigenstate in degenerate pair (j1_t, j2_t)."""
    om2 = gen["om2"]
    kx2_sp = gen["kx2_sp"]
    ky2_sp = gen["ky2_sp"]
    idx = np.where((gen["j1_arr"] == j1_t) & (gen["j2_arr"] == j2_t))[0]
    om0 = float(om2[idx[0]])
    p = (om2 <= om0 + 1e-12).astype(np.float64)
    q = 1.0 - p
    p_idx = p[idx]
    ky_cols = ky2_sp[:, idx].toarray() * p_idx[None, :]
    kx_cols = kx2_sp[:, idx].toarray() * p_idx[None, :]
    kx_rows = kx2_sp[idx, :].toarray()
    ky_rows = ky2_sp[idx, :].toarray()
    d_blk = -(p_idx[:, None] * (kx_rows @ (q[:, None] * ky_cols))) + (
        p_idx[:, None] * (ky_rows @ (q[:, None] * kx_cols))
    )
    u_svd, _, _ = np.linalg.svd(d_blk)
    psi = np.zeros(len(om2), dtype=np.complex128)
    psi[idx] = u_svd[:, 0]
    return psi / np.linalg.norm(psi), om0


def build_bulk_to_ramp_wavepacket(
    gen: Dict[str, Any], pairs: Sequence[Tuple[int, int]], w_cap: float
) -> np.ndarray:
    """Superpose normalized pair eigenstates weighted equally across shells near ceiling."""
    psi = np.zeros(gen["dim_2"], dtype=np.complex128)
    for j1_t, j2_t in pairs:
        p_vec, om0 = worst_pair_state(gen, j1_t, j2_t)
        if om0 <= w_cap + 1e-12:
            psi += p_vec
    return psi / np.linalg.norm(psi)


def run_positive_controls() -> Dict[str, Any]:
    """Verify exact sparse-vs-dense parity, Lean factorization identity, and sharp limits on j_max=4."""
    b4, _, _, (kx4_s, ky4_s, _) = pcd.build_spin2_gelfand_naimark_generators(4)
    d4 = len(b4)
    i4_d = np.eye(d4, dtype=np.complex128)
    kx4_d = np.kron(kx4_s, i4_d) + np.kron(i4_d, kx4_s)
    ky4_d = np.kron(ky4_s, i4_d) + np.kron(i4_d, ky4_s)
    kx4_sp = sparse.csr_matrix(kx4_d)
    ky4_sp = sparse.csr_matrix(ky4_d)
    om4 = np.array(
        [
            1.0 + 0.5 * (j1 - 1) * (j1 + 2) + 1.0 + 0.5 * (j2 - 1) * (j2 + 2)
            for (j1, _) in b4
            for (j2, _) in b4
        ],
        dtype=np.float64,
    )
    rng = np.random.default_rng(20261201)
    psi_rand = rng.normal(size=len(om4)) + 1j * rng.normal(size=len(om4))
    psi_rand /= np.linalg.norm(psi_rand)

    # 1. Binary projector W = P matches odc.exact_discrete_defect
    in_p4 = om4 <= 12.0 + 1e-12
    w_sharp = in_p4.astype(np.float64)
    d_odc = odc.exact_discrete_defect(kx4_d, ky4_d, in_p4)
    v_sp_sharp = sparse_smooth_defect_vec(kx4_sp, ky4_sp, w_sharp, psi_rand)
    sharp_proj_err = float(np.linalg.norm(v_sp_sharp - (d_odc @ psi_rand)))

    # 2. Smooth W = cosine_hann matches dense D^(W) and Lean 4 smooth_filter_commutator_factorization
    w_smooth = smooth_window(om4, cap=18.0, width=8.0, kind="cosine_hann")
    w_mat = np.diag(w_smooth.astype(np.complex128))
    w2_mat = w_mat @ w_mat
    wkx = w_mat @ kx4_d @ w_mat
    wky = w_mat @ ky4_d @ w_mat
    comm_k = kx4_d @ ky4_d - ky4_d @ kx4_d
    d_dense_smooth = (wkx @ wky - wky @ wkx) - (w2_mat @ comm_k @ w2_mat)
    v_sp_smooth = sparse_smooth_defect_vec(kx4_sp, ky4_sp, w_smooth, psi_rand)
    smooth_dense_err = float(np.linalg.norm(v_sp_smooth - (d_dense_smooth @ psi_rand)))

    # Lean Theorem `smooth_filter_commutator_factorization` matrix identity check
    cw_x = w_mat @ kx4_d - kx4_d @ w_mat
    cw_y = w_mat @ ky4_d - ky4_d @ w_mat

    def _ramp_term(x_m: np.ndarray, y_m: np.ndarray, cwx: np.ndarray, cwy: np.ndarray) -> np.ndarray:
        return (
            w2_mat @ x_m @ cwy @ w_mat
            - w_mat @ cwx @ y_m @ w2_mat
            - w_mat @ cwx @ cwy @ w_mat
        )

    rhs_fact = _ramp_term(kx4_d, ky4_d, cw_x, cw_y) - _ramp_term(ky4_d, kx4_d, cw_y, cw_x)
    factorization_err = float(np.linalg.norm(d_dense_smooth - rhs_fact))

    # 3. Commuting constant filter control W = I gives exact zero defect
    v_comm_const = sparse_smooth_defect_vec(kx4_sp, ky4_sp, np.ones_like(om4), psi_rand)
    commuting_filter_err = float(np.linalg.norm(v_comm_const))

    return {
        "jmax4_dim": len(om4),
        "sharp_vs_odc_err": sharp_proj_err,
        "smooth_vs_dense_err": smooth_dense_err,
        "lean_factorization_matrix_err": factorization_err,
        "commuting_const_filter_err": commuting_filter_err,
    }


def run_smooth_ramp_experiments(gen8: Dict[str, Any], gen10: Dict[str, Any]) -> Dict[str, Any]:
    """Compare 5 finite-ceiling regulators across ramp widths Delta on j_max=8 and j_max=10."""
    cap = float(bc.H_BY_MAX)  # 16*pi = 50.26548245743669
    kx8, ky8, om8 = gen8["kx2_sp"], gen8["ky2_sp"], gen8["om2"]

    probe_defs = [
        ("ir_2_3", 2, 3),
        ("mid_4_6", 4, 6),
        ("near_ceil_5_7", 5, 7),
        ("near_ceil_4_8", 4, 8),
        ("at_ceil_6_7", 6, 7),
    ]
    probe_states = {lbl: worst_pair_state(gen8, j1, j2) for lbl, j1, j2 in probe_defs}
    # Near-ceiling broadband wavepacket on interior-to-ramp pairs (om0 in [40, 49])
    wp_pairs = [(5, 6), (4, 7), (5, 7), (4, 8), (6, 7)]
    psi_wp = build_bulk_to_ramp_wavepacket(gen8, wp_pairs, cap)

    kinds = ("sharp", "linear", "cosine_hann", "cinf_bump", "fermi_dirac")
    widths = (0.0, 2.0, 4.0, 8.0, 12.0, 16.0, 24.0)

    # Precompute COO edge lists for exact Frobenius norm ||[W, Kx]||_F^2 + ||[W, Ky]||_F^2
    kx8_coo, ky8_coo = kx8.tocoo(), ky8.tocoo()
    kx8_r, kx8_c, kx8_v2 = kx8_coo.row, kx8_coo.col, (np.abs(kx8_coo.data) ** 2)
    ky8_r, ky8_c, ky8_v2 = ky8_coo.row, ky8_coo.col, (np.abs(ky8_coo.data) ** 2)

    def _frob_comm_l2(w_arr: np.ndarray, r_x: np.ndarray, c_x: np.ndarray, vx: np.ndarray,
                       r_y: np.ndarray, c_y: np.ndarray, vy: np.ndarray) -> float:
        sx = float(np.sum(((w_arr[r_x] - w_arr[c_x]) ** 2) * vx))
        sy = float(np.sum(((w_arr[r_y] - w_arr[c_y]) ** 2) * vy))
        return math.sqrt(max(0.0, sx + sy))

    # Unique discrete energy levels on j_max=8 for discrete Cauchy-Schwarz bound verification
    uniq_om8 = np.unique(np.round(om8, 12))
    ramp_table: List[Dict[str, Any]] = []

    for kind in kinds:
        for width in widths:
            if kind == "sharp" and width > 0.0:
                continue
            if kind != "sharp" and width == 0.0:
                continue

            w_vec = smooth_window(om8, cap=cap, width=width, kind=kind)
            w_uniq = smooth_window(uniq_om8, cap=cap, width=width, kind=kind)
            frob_l2 = _frob_comm_l2(w_vec, kx8_r, kx8_c, kx8_v2, ky8_r, ky8_c, ky8_v2)

            # Cauchy-Schwarz check on active ramp shell window (where 0 < w < 1 or boundary step)
            if width == 0.0:
                cs_rows = {"n_steps_M": 1, "sum_sq_steps": 1.0, "max_sq_step": 1.0, "cs_lower_bound": 1.0, "cs_ratio": 1.0}
            else:
                e_lo = cap - width
                in_band = (uniq_om8 >= e_lo - 2.0) & (uniq_om8 <= cap + 4.0)
                idx_b = np.where(in_band)[0]
                if len(idx_b) < 2:
                    idx_b = np.where(uniq_om8 <= cap + 4.0)[0][-2:]
                w_band = w_uniq[idx_b]
                diffs = w_band[:-1] - w_band[1:]
                m_steps = max(len(diffs), 1)
                drop = float(w_band[0] - w_band[-1])
                sum_sq = float(np.sum(diffs * diffs))
                max_sq = float(np.max(diffs * diffs)) if len(diffs) > 0 else 0.0
                cs_lb = (drop * drop) / float(m_steps)
                cs_rows = {
                    "n_steps_M": int(m_steps),
                    "drop_D": drop,
                    "sum_sq_steps": sum_sq,
                    "max_sq_step": max_sq,
                    "cs_lower_bound": cs_lb,
                    "cs_ratio": sum_sq / max(cs_lb, 1e-30),
                }

            # Evaluate probe states: normalized surviving defect & relative w^4-normalized defect
            probe_out: Dict[str, Any] = {}
            for lbl, (psi_p, om0) in probe_states.items():
                w_psi = w_vec * psi_p
                surv_norm = float(np.linalg.norm(w_psi))
                if surv_norm < 1e-12:
                    probe_out[lbl] = {"w_om0": 0.0, "abs_defect_l2": None, "w4_rescaled_defect_l2": None, "comm_w_kx_norm": None}
                    continue
                psi_hat = w_psi / surv_norm
                w0_val = float(w_vec[np.where(np.abs(psi_p) > 1e-14)[0][0]])
                dv = sparse_smooth_defect_vec(kx8, ky8, w_vec, psi_hat)
                d_l2 = float(np.linalg.norm(dv))
                cx = w_vec * (kx8 @ psi_hat) - kx8 @ (w_vec * psi_hat)
                cy = w_vec * (ky8 @ psi_hat) - ky8 @ (w_vec * psi_hat)
                comm_norm = float(math.sqrt(np.vdot(cx, cx).real + np.vdot(cy, cy).real))
                probe_out[lbl] = {
                    "w_om0": w0_val,
                    "abs_defect_l2": d_l2,
                    "w4_rescaled_defect_l2": d_l2 / (w0_val**4) if w0_val > 0.05 else None,
                    "comm_w_k_l2": comm_norm,
                }

            # Evaluate broadband ceiling wavepacket
            wp_w = w_vec * psi_wp
            wp_surv = float(np.vdot(wp_w, wp_w).real)
            wp_hat = wp_w / math.sqrt(wp_surv)
            dv_wp = sparse_smooth_defect_vec(kx8, ky8, w_vec, wp_hat)
            cx_wp = w_vec * (kx8 @ wp_hat) - kx8 @ (w_vec * wp_hat)
            cy_wp = w_vec * (ky8 @ wp_hat) - ky8 @ (w_vec * wp_hat)
            wp_comm = float(math.sqrt(np.vdot(cx_wp, cx_wp).real + np.vdot(cy_wp, cy_wp).real))
            wp_d = float(np.linalg.norm(dv_wp))

            ramp_table.append(
                {
                    "kind": kind,
                    "width": width,
                    "cauchy_schwarz": cs_rows,
                    "frob_comm_l2": frob_l2,
                    "frob_comm_sq": frob_l2 * frob_l2,
                    "wavepacket_surv_prob": wp_surv,
                    "wavepacket_abs_defect_l2": wp_d,
                    "wavepacket_comm_w_k_l2": wp_comm,
                    "probes": probe_out,
                }
            )

    # Empirical scaling slope on j_max=10 (13,689 states) using all sub-Nariai ceiling pairs
    kx10, ky10, om10 = gen10["kx2_sp"], gen10["ky2_sp"], gen10["om2"]
    kx10_coo, ky10_coo = kx10.tocoo(), ky10.tocoo()
    kx10_r, kx10_c, kx10_v2 = kx10_coo.row, kx10_coo.col, (np.abs(kx10_coo.data) ** 2)
    ky10_r, ky10_c, ky10_v2 = ky10_coo.row, ky10_coo.col, (np.abs(ky10_coo.data) ** 2)
    wp10_pairs = [(3, 8), (6, 6), (5, 7), (4, 8), (2, 9), (6, 7)]
    psi_wp10 = build_bulk_to_ramp_wavepacket(gen10, wp10_pairs, cap)
    j10_scaling: List[Dict[str, Any]] = []
    for kind in ("sharp", "linear", "cosine_hann", "cinf_bump"):
        ws = (0.0,) if kind == "sharp" else (2.0, 4.0, 8.0, 12.0, 16.0, 24.0)
        for width in ws:
            w10 = smooth_window(om10, cap=cap, width=width, kind=kind)
            frob10 = _frob_comm_l2(w10, kx10_r, kx10_c, kx10_v2, ky10_r, ky10_c, ky10_v2)
            wp10_w = w10 * psi_wp10
            surv10 = float(np.vdot(wp10_w, wp10_w).real)
            wp10_hat = wp10_w / math.sqrt(surv10)
            dv10 = sparse_smooth_defect_vec(kx10, ky10, w10, wp10_hat)
            cx10 = w10 * (kx10 @ wp10_hat) - kx10 @ (w10 * wp10_hat)
            cy10 = w10 * (ky10 @ wp10_hat) - ky10 @ (w10 * wp10_hat)
            j10_scaling.append(
                {
                    "kind": kind,
                    "width": width,
                    "jmax10_frob_comm_l2": frob10,
                    "jmax10_surv_prob": surv10,
                    "jmax10_abs_defect_l2": float(np.linalg.norm(dv10)),
                    "jmax10_comm_w_k_l2": float(math.sqrt(np.vdot(cx10, cx10).real + np.vdot(cy10, cy10).real)),
                }
            )

    lin10 = [r for r in j10_scaling if r["kind"] == "linear" and r["width"] >= 8.0]
    slope_frob = float(
        np.polyfit(
            np.log([r["width"] for r in lin10]),
            np.log([r["jmax10_frob_comm_l2"] for r in lin10]),
            1,
        )[0]
    )
    slope_comm = float(
        np.polyfit(
            np.log([r["width"] for r in lin10]),
            np.log([r["jmax10_comm_w_k_l2"] for r in lin10]),
            1,
        )[0]
    )

    # Check non-monotone overshoot tamper increases Cauchy-Schwarz sum_sq above linear minimum
    w_lin8 = smooth_window(uniq_om8, cap=cap, width=8.0, kind="linear")
    w_tamp8 = smooth_window(uniq_om8, cap=cap, width=8.0, kind="overshoot_tamper")
    idx8 = np.where((uniq_om8 >= cap - 10.0) & (uniq_om8 <= cap + 4.0))[0]
    ss_lin8 = float(np.sum((w_lin8[idx8[:-1]] - w_lin8[idx8[1:]]) ** 2))
    ss_tamp8 = float(np.sum((w_tamp8[idx8[:-1]] - w_tamp8[idx8[1:]]) ** 2))

    # Undressed p_q -> 0 negative control on IR (2, 3) with Delta = 8 cosine_hann ceiling
    psi_ir, _ = probe_states["ir_2_3"]
    w_ir_cos = smooth_window(om8, cap=cap, width=8.0, kind="cosine_hann")
    # Undressed sharp projector at B=9 reproduces 7.399 O(1) IR breakdown
    undressed_ir_defect = float(np.linalg.norm(sparse_smooth_defect_vec(kx8, ky8, (om8 <= 9.0 + 1e-12).astype(float), psi_ir)))

    return {
        "E_Nariai_16pi": cap,
        "jmax8_ramp_scan": ramp_table,
        "jmax10_scaling": j10_scaling,
        "jmax10_linear_frob_loglog_slope": slope_frob,
        "jmax10_linear_comm_loglog_slope": slope_comm,
        "negative_controls": {
            "linear_band_sum_sq_w8": ss_lin8,
            "overshoot_tamper_sum_sq_w8": ss_tamp8,
            "overshoot_inflation_ratio": ss_tamp8 / ss_lin8,
            "undressed_ir_2_3_defect_l2": undressed_ir_defect,
        },
    }


def _smooth_grouped_crossed_product_entropy(
    sigma_act: np.ndarray,
    level_ints_act: np.ndarray,
    bath_mode_probs: List[np.ndarray],
    bath_mode_ints: List[np.ndarray],
    f_clock: np.ndarray,
    dq: float,
    beta: float,
    w_tot_fn: Callable[[np.ndarray], np.ndarray],
) -> Dict[str, float]:
    """Exact crossed-product Type II_1 entropy weighted by smooth spectral amplitude W(E_tot),
    renormalized to strictly preserve bounded trace Tr_{II_1, W}(1) = 1."""
    bath_p: Dict[int, float] = {0: 1.0}
    bath_h: Dict[int, float] = {0: 0.0}
    z_bath = 1.0
    for probs, ints in zip(bath_mode_probs, bath_mode_ints):
        z_bath *= float(np.sum(np.exp(-beta * dq * ints)))
        nxt_p: Dict[int, float] = {}
        nxt_h: Dict[int, float] = {}
        for nb, pb in bath_p.items():
            hb = bath_h[nb]
            for pr, ir in zip(probs, ints):
                if pr <= 1e-30:
                    continue
                n_new = int(nb + ir)
                p_new = pb * float(pr)
                h_new = float(pr) * hb - pb * (float(pr) * math.log(float(pr)))
                nxt_p[n_new] = nxt_p.get(n_new, 0.0) + p_new
                nxt_h[n_new] = nxt_h.get(n_new, 0.0) + h_new
        bath_p = nxt_p
        bath_h = nxt_h

    z_act = float(np.sum(np.exp(-beta * dq * level_ints_act)))
    z_tot = z_act * z_bath
    c_norm = (1.0 - math.exp(-beta * dq)) / z_tot
    ln_c_norm = math.log(c_norm)

    m_q = len(f_clock)
    max_n_act = int(np.max(level_ints_act))
    act_trace_m: Dict[int, float] = {}
    act_ent_m: Dict[int, float] = {}
    for m in range(max_n_act + m_q):
        valid = (level_ints_act <= m) & ((m - level_ints_act) < m_q)
        idx = np.where(valid)[0]
        if len(idx) == 0:
            continue
        f_v = f_clock[m - level_ints_act[idx]]
        rho_m = sigma_act[np.ix_(idx, idx)] * np.outer(f_v, np.conj(f_v))
        rho_m = 0.5 * (rho_m + rho_m.conj().T)
        ev = np.linalg.eigvalsh(rho_m)
        ev = ev[ev > 1e-16]
        if len(ev) == 0:
            continue
        act_trace_m[m] = float(np.sum(ev))
        act_ent_m[m] = float(-np.sum(ev * np.log(ev)))

    n_b_arr = np.array(sorted(bath_p.keys()), dtype=np.int64)
    p_b_arr = np.array([bath_p[int(nb)] for nb in n_b_arr], dtype=np.float64)
    h_b_arr = np.array([bath_h[int(nb)] for nb in n_b_arr], dtype=np.float64)

    trace_raw = 0.0
    ent_raw = 0.0
    for m, tr_m in act_trace_m.items():
        n_tot = n_b_arr + m
        e_tot = n_tot.astype(np.float64) * dq
        w_vals = w_tot_fn(e_tot)
        w_sq = w_vals * w_vals
        keep = w_sq > 1e-24
        if not np.any(keep):
            continue
        w2k = w_sq[keep]
        pb_w = p_b_arr[keep] * w2k
        hb_w = h_b_arr[keep] * w2k
        ent_m = act_ent_m[m]
        # Rescaled density eigenvalues p_i * W^2 yield entropy contributions:
        # -sum (p_i W^2) ln((p_i W^2)/w_k) = W^2 * S_raw - (W^2 ln(W^2)) * tr_raw
        ln_w2 = np.log(w2k)
        ln_weight = ln_c_norm - beta * e_tot[keep]
        trace_raw += float(np.sum(pb_w)) * tr_m
        ent_raw += float(np.sum(hb_w * tr_m + pb_w * (ent_m + tr_m * (ln_weight - ln_w2))))

    s_ii1_renorm = ent_raw / trace_raw + math.log(trace_raw)
    return {
        "raw_survival_trace": trace_raw,
        "S_II1_exact": s_ii1_renorm,
    }


def run_gsl_pareto_frontier() -> Dict[str, Any]:
    """Compute bounded Type II_1 GSL accuracy vs smooth ceiling kind/width on cooled dA < 0 pulse."""
    solver = bc.AxisymEB2CavitySolver(D_max=18, L_max=12, D_york=12, Qr=40, Qth=28)
    th_em = solver.find_ray_thresholds(-1.0, 0.0)["lam_crit"]
    th_ep = solver.find_ray_thresholds(+1.0, 0.0)["lam_crit"]
    tab_e = bc.build_1d_gr_table(solver, 0, -th_em, th_ep, n_q_pde=36, n_p_pde=36)
    qr_e = bc.quantize_1d_gr_cavity(
        tab_e, n_basis=36, hbar_eff=0.25, weyl_basis="orth_sine", m_orth=36,
        include_pD2_bracket=False, include_leg_crosscheck=False,
    )
    dq = 0.25
    beta = 1.25
    q_arr = dq * np.arange(256, dtype=np.float64)
    live_gap = float(qr_e["evals_weyl"][1] - qr_e["evals_weyl"][0])
    n0 = int(round(live_gap / dq))
    ns = [n0] + [2 + (r % 5) for r in range(1, 8)]
    om0 = ns[0] * dq

    a_op, ad_op, n_op0 = cad._single_mode_fock_ops(6)
    _, rho0_th, s0_b, e0_b, _ = cad._single_mode_displaced_squeezed_thermal(6, om0, beta, 0.0, 0.0)
    ints0 = ns[0] * np.arange(6, dtype=np.int64)
    bath_probs, bath_ints = [], []
    for r in range(1, 8):
        xr = beta * ns[r] * dq
        pr = np.exp(-xr * np.arange(6, dtype=np.float64))
        pr /= np.sum(pr)
        bath_probs.append(pr)
        bath_ints.append(ns[r] * np.arange(6, dtype=np.int64))

    u_cool = sp_linalg.expm(0.05 * (ad_op - a_op)) @ sp_linalg.expm(0.06 * (ad_op @ ad_op - a_op @ a_op))
    w_cool = np.exp(-2.6 * beta * om0 * np.arange(6, dtype=np.float64))
    w_cool /= np.sum(w_cool)
    sig_cool = u_cool @ np.diag(w_cool).astype(np.complex128) @ u_cool.conj().T
    sig_cool = 0.5 * (sig_cool + sig_cool.conj().T)
    s_cool = u3._vn_entropy_from_rho(sig_cool)
    e_cool = float(om0 * np.real(np.trace(sig_cool @ n_op0)))
    d_s_gen = beta * (e_cool - e0_b) + (s0_b - s_cool)

    cap = float(bc.H_BY_MAX)
    # Cross-check: Delta = 0 sharp limit matches u3._bounded_grouped_crossed_product_entropy
    f_chk = odc.make_clock_profile(q_arr, "gamma_thermal", beta=beta, k_shape=28.0).astype(np.complex128)
    ref_u3 = u3._bounded_grouped_crossed_product_entropy(
        sig_cool, ints0, bath_probs, bath_ints, f_chk, dq, beta, E_tot_cap=cap
    )
    ref_w7 = _smooth_grouped_crossed_product_entropy(
        sig_cool, ints0, bath_probs, bath_ints, f_chk, dq, beta,
        w_tot_fn=lambda e: smooth_window(e, cap=cap, width=0.0, kind="sharp"),
    )
    sharp_gsl_parity_err = max(
        abs(ref_u3["S_II1_exact"] - ref_w7["S_II1_exact"]),
        abs(ref_u3["raw_survival_trace"] - ref_w7["raw_survival_trace"]),
    )

    configs = [
        ("sharp", 0.0),
        ("linear", 4.0),
        ("linear", 8.0),
        ("linear", 16.0),
        ("cosine_hann", 8.0),
        ("cosine_hann", 16.0),
        ("cinf_bump", 8.0),
        ("cinf_bump", 16.0),
        ("fermi_dirac", 8.0),
        ("fermi_dirac", 16.0),
    ]
    k_clocks = (0.0, 8.0, 16.0, 28.0, 36.0, 44.0, 52.0, 60.0)
    curves: List[Dict[str, Any]] = []
    for kind, width in configs:
        rows = []
        w_fn = lambda e, knd=kind, wdt=width: smooth_window(e, cap=cap, width=wdt, kind=knd)
        for k_cl in k_clocks:
            f_clk = odc.make_clock_profile(q_arr, "gamma_thermal", beta=beta, k_shape=k_cl).astype(np.complex128)
            b_res = _smooth_grouped_crossed_product_entropy(
                rho0_th, ints0, bath_probs, bath_ints, f_clk, dq, beta, w_tot_fn=w_fn
            )
            c_res = _smooth_grouped_crossed_product_entropy(
                sig_cool, ints0, bath_probs, bath_ints, f_clk, dq, beta, w_tot_fn=w_fn
            )
            ds_ii1 = b_res["S_II1_exact"] - c_res["S_II1_exact"]
            rows.append(
                {
                    "k_clock": k_cl,
                    "Delta_S_II1": ds_ii1,
                    "abs_err": abs(d_s_gen - ds_ii1),
                    "gsl_preserved": bool(ds_ii1 > 0.0),
                    "cool_survival_trace": c_res["raw_survival_trace"],
                    "base_survival_trace": b_res["raw_survival_trace"],
                }
            )
        curves.append({"kind": kind, "width": width, "rows": rows})

    return {
        "E_Nariai_16pi": cap,
        "Delta_S_gen_exact": d_s_gen,
        "sharp_vs_u3_parity_err": sharp_gsl_parity_err,
        "curves": curves,
    }


def run_all() -> Dict[str, Any]:
    t0 = time.time()
    out_d = out_dir_path()
    out_d.mkdir(parents=True, exist_ok=True)

    pos = run_positive_controls()
    gen8 = build_sparse_2body_gn(8)
    gen10 = build_sparse_2body_gn(10)
    ramp_res = run_smooth_ramp_experiments(gen8, gen10)
    gsl_res = run_gsl_pareto_frontier()

    # Build combined Pareto summary matching each regulator at optimal k_clock=28 & 36 vs jmax8 wavepacket defect
    ramp_lookup = {(r["kind"], r["width"]): r for r in ramp_res["jmax8_ramp_scan"]}
    pareto_summary = []
    for c in gsl_res["curves"]:
        key = (c["kind"], c["width"])
        r_m = ramp_lookup[key]
        r28 = [x for x in c["rows"] if x["k_clock"] == 28.0][0]
        r36 = [x for x in c["rows"] if x["k_clock"] == 36.0][0]
        pareto_summary.append(
            {
                "kind": c["kind"],
                "width": c["width"],
                "frob_comm_l2": r_m["frob_comm_l2"],
                "wavepacket_abs_defect_l2": r_m["wavepacket_abs_defect_l2"],
                "wavepacket_comm_w_k_l2": r_m["wavepacket_comm_w_k_l2"],
                "sum_sq_steps": r_m["cauchy_schwarz"]["sum_sq_steps"],
                "gsl_err_k28": r28["abs_err"],
                "gsl_err_k36": r36["abs_err"],
                "surv_trace_k28": r28["cool_survival_trace"],
                "surv_trace_k36": r36["cool_survival_trace"],
            }
        )

    payload = {
        "meta": {
            "wave": "Wave 7B Smooth-Ceiling Finite-Trace Covariance & Bounded GSL Pareto",
            "compute": "100% local CPU (scipy.sparse)",
            "elapsed_sec": float(time.time() - t0),
            "jmax8_dim": gen8["dim_2"],
            "jmax8_interior_algebra_err": gen8["interior_algebra_err"],
            "jmax10_dim": gen10["dim_2"],
            "jmax10_interior_algebra_err": gen10["interior_algebra_err"],
        },
        "positive_controls": pos,
        "smooth_ramp_experiments": ramp_res,
        "gsl_pareto_frontier": gsl_res,
        "pareto_summary": pareto_summary,
    }
    out_path = out_d / "results_wave7_smooth_ceiling.json"
    out_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"Wave 7B completed in {payload['meta']['elapsed_sec']:.2f}s -> {out_path}")
    return payload


if __name__ == "__main__":
    run_all()
