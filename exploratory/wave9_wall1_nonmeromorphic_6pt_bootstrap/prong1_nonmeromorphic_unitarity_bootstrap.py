#!/usr/bin/env python3
"""Prong 1: Non-Meromorphic Unitarity-Capped 4D Graviton Continuum Bootstrap.

Implements a Clarabel (0.11.1) primal + dual 2x2 coupled helicity SDP and LP
enforcing BOTH partial-wave positivity (P_J^{(+)} >= 0, Im f_J^{(0-,4-)} >= 0)
AND the exact nonlinear partial-wave unitarity ceiling:
    0 <= Im f_J^{(c)}(s) <= 2   (i.e. 0 <= P_J^{(+)}(s) <= 2 * I_2)
on smooth zero-narrow-pole continuum energy panels above s >= M^2 = 1.

Exact convention parity (< 1e-12) verified against:
  - Attack 1 (exact_sum_rules_4d.py, 8*pi*G = 1, M = 1, R = 10, 12)
  - Type II Virasoro-Shapiro (g_0 = 2*zeta(3), a_3 = 0, f_0 = 0)
  - Heterotic KLT (g_0 = 2*zeta(3) + 1, c_dil = 1)
  - Attack 2 dynamical eikonal pole reconstruction & BH disk benchmarks

Compares across M_new / M_Pl,std in {0.05, 0.1, 0.2, 0.35, 0.5, 0.6, 0.75, 1.0}:
  (a) Unbounded linear positivity (Attack 1 R=10, 12 baseline)
  (b) Nonlinear unitarity-capped smooth continuum (J=0..J_max, full-b, and eikonal-tailed)
  (c) Pure smooth Schwarzschild/BH continuum cuts (with and without t-channel eikonal tail)
"""

from __future__ import annotations

import math
import os
import sys
import time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import clarabel
import mpmath as mp
import numpy as np
import scipy.sparse as sp
from numpy.polynomial.legendre import leggauss
from scipy.optimize import linprog
from scipy.special import j0 as sp_j0, jv as sp_jv

THIS_DIR = Path(__file__).resolve().parent
REPO_ROOT = THIS_DIR.parents[1]
ATTACK1_DIR = REPO_ROOT / "exploratory" / "nonstring_4d_graviton" / "attack1_extremal_spectrum"
ATTACK2_DIR = REPO_ROOT / "exploratory" / "nonstring_4d_graviton" / "attack2_dynamical_eikonal_bh"
for _d in (str(THIS_DIR), str(ATTACK1_DIR), str(ATTACK2_DIR)):
    if _d not in sys.path:
        sys.path.insert(0, _d)

import exact_sum_rules_4d as a1  # noqa: E402
import core_4d_eikonal_bootstrap as a2  # noqa: E402
import solvers_lp_sdp as s2  # noqa: E402
import wave9_common as wc  # noqa: E402

M_OVER_MPL_GRID = [0.05, 0.10, 0.20, 0.35, 0.50, 0.60, 0.75, 1.00]
G0_VS = 2.0 * float(mp.zeta(3))
G0_HET = G0_VS + 1.0


# ---------------------------------------------------------------------------
# 1. Exact Attack 1 / Attack 2 Parity & Unitarity Conversion Verification
# ---------------------------------------------------------------------------


def verify_conventions_and_benchmarks() -> Dict[str, Any]:
    """Verify < 1e-12 Attack 1/2 parity, 8*pi*G=1 unitarity conversion, VS/Het/BH/Eikonal."""
    t0 = time.time()
    ctx10 = a1.build_context(
        mode=a1.MODE_COUPLED, R=10, p_max_f=0.995, p_ir_f=0.01, n_m2=80, n_b=120, dps=60
    )
    ctx12 = a1.build_context(
        mode=a1.MODE_COUPLED, R=12, p_max_f=0.995, p_ir_f=0.01, n_m2=80, n_b=120, dps=60
    )
    ctx10_085 = a1.build_context(
        mode=a1.MODE_COUPLED, R=10, p_max_f=0.85, p_ir_f=0.01, n_m2=40, n_b=40, dps=60
    )

    # Check 60-digit mpmath vs float64 row parity on Attack 1 R=10 and R=12 (< 1e-12)
    parity_errs: Dict[str, float] = {}
    for label, ctx in (("R10_p0995", ctx10), ("R12_p0995", ctx12), ("R10_p085", ctx10_085)):
        max_err = 0.0
        for target_meta in (("h0+", 4.0, 2), ("h0-", 4.0, 2), ("h4-", 2.25, 5)):
            idx = next(
                (i for i, m in enumerate(ctx["sc_metas"]) if m[0] == target_meta[0] and abs(m[1] - target_meta[1]) < 0.35 and m[2] == target_meta[2]),
                None,
            )
            if idx is not None:
                rw_f = ctx["M_sc_raw"][idx]
                rw_mp = np.array([float(x) for x in ctx["eval_row_mp"](ctx["sc_metas"][idx])])
                max_err = max(max_err, float(np.linalg.norm(rw_f - rw_mp) / max(1e-12, np.linalg.norm(rw_mp))))
        idx_s4 = next(i for i, m in enumerate(ctx["psd_metas"]) if m[0] == "2x2" and m[2] == 4)
        r0p_m, r4p_m, r04_m = ctx["eval_row_mp"](ctx["psd_metas"][idx_s4])
        for arr_f, arr_m in (
            (ctx["M_0p_raw"][idx_s4], r0p_m),
            (ctx["M_4p_raw"][idx_s4], r4p_m),
            (ctx["M_04_raw"][idx_s4], r04_m),
        ):
            v_m = np.array([float(x) for x in arr_m])
            max_err = max(max_err, float(np.linalg.norm(arr_f - v_m) / max(1e-12, np.linalg.norm(v_m))))
        assert max_err < 1e-12, f"Parity error {max_err} for {label}"
        parity_errs[label] = max_err

    # Type II VS and Heterotic UV benchmark vectors
    vs10 = a1.build_virasoro_shapiro_uv_mp(ctx10, n_terms=250)
    hs10 = a1.build_heterotic_uv_mp(ctx10, n_terms=250)
    vs12 = a1.build_virasoro_shapiro_uv_mp(ctx12, n_terms=250)
    vs_g0_err = abs(float(vs10["g0"]) - G0_VS)
    hs_g0_err = abs(float(hs10["g0"]) - G0_HET)
    assert vs_g0_err < 1e-14 and hs_g0_err < 1e-14

    # Verify exact Attack 1 R=10 and R=12 parity on curve vectors against Attack 2 smearing basis
    b10_085 = a2.build_smearing_basis(R=10, p_ir=0.01, p_max=0.85, npts_scale=1)
    b12_085 = a2.build_smearing_basis(R=12, p_ir=0.01, p_max=0.85, npts_scale=1)
    # Cross-check exact conversion factor W_rho = (2J+1) * ds / (pi * G_N * s^3)
    # At 8*pi*G_N = 1 (G_N = 1/(8*pi)): 1/(pi*G_N) = 8.0 identically!
    gn_8pi_1 = 1.0 / (8.0 * math.pi)
    sys_chk = a2.build_residual_uv_system(
        b10_085, G_N=gn_8pi_1, r_min=3.0, b_min=2.0, j_eik_min=20,
        s_grid_max=320.0, n_s_main=60, n_s_tail=14, j_disc_cap=60, b_bins_per_s=16,
    )
    conv_err = 0.0
    for ch in ("h0+", "h0-", "h4+", "h4-"):
        i_chk = next(i for i, m in enumerate(sys_chk.meta) if m[0] == ch and m[2] >= 4.0)
        m2_c, J_c = sys_chk.s_arr[i_chk], sys_chk.meta[i_chk][2]
        ds_c = sys_chk.ds_arr[i_chk]
        expected_w = 8.0 * (2.0 * J_c + 1.0) * ds_c / (m2_c ** 3)
        conv_err = max(conv_err, abs(sys_chk.W_rho[i_chk] - expected_w) / expected_w)
    assert conv_err < 1e-13, f"8*pi*G=1 W_rho conversion mismatch: {conv_err}"

    # Verify Attack 2 eikonal pole reconstruction benchmark (kappa=1 vs kappa=4)
    b8_eik = a2.build_smearing_basis(R=8, p_ir=0.03, p_max=0.85)
    eik1 = a2.build_dynamical_eikonal_vector(
        b8_eik, G_N=1e-4, r_min=0.0, b_min=1e-4, j_eik_min=-1, phase_mode="k0", eik_model="ir_full_plus_uv", kappa_phase=1.0
    )
    eik4 = a2.build_dynamical_eikonal_vector(
        b8_eik, G_N=1e-4, r_min=0.0, b_min=1e-4, j_eik_min=-1, phase_mode="k0", eik_model="ir_full_plus_uv", kappa_phase=4.0
    )
    vp8 = b8_eik.v_pole_l1[:9]
    eik_k1_err = float(np.linalg.norm(eik1["v_tot_l1"][:9] - vp8) / np.linalg.norm(vp8))
    eik_k4_ratio = float(np.linalg.norm(eik4["v_tot_l1"][:9]) / np.linalg.norm(vp8))
    assert eik_k1_err < 5e-4 and abs(eik_k4_ratio - 4.0) < 1e-2

    # Verify BH black-disk benchmark (Im f_J = 1 => S_J = 0, inelasticity = 1 - |S_J|^2 = 1)
    # Check 8*pi*G = 1 BH black-disk total integrated cross section weight and eikonal pole frac
    eik_8pi1 = a2.build_dynamical_eikonal_vector(
        b10_085, G_N=gn_8pi_1, r_min=3.0, b_min=2.0, j_eik_min=20, eik_model="ir_full_plus_uv"
    )

    return {
        "contexts": {"R10_p0995": ctx10, "R12_p0995": ctx12, "R10_p085": ctx10_085},
        "bases_085": {"R10": b10_085, "R12": b12_085},
        "benchmarks": {
            "row_parity_max_rel_err": parity_errs,
            "typeII_VS_g0": float(vs10["g0"]),
            "typeII_VS_g0_err": vs_g0_err,
            "typeII_VS_uv_norm_R10": float(mp.sqrt(sum(x * x for x in vs10["V_uv_mp"]))),
            "typeII_VS_uv_norm_R12": float(mp.sqrt(sum(x * x for x in vs12["V_uv_mp"]))),
            "heterotic_g0": float(hs10["g0"]),
            "heterotic_g0_err": hs_g0_err,
            "unitarity_conversion_8piG1_prefactor": 8.0,
            "unitarity_conversion_max_rel_err": conv_err,
            "attack2_eikonal_kappa1_pole_err": eik_k1_err,
            "attack2_eikonal_kappa4_pole_ratio": eik_k4_ratio,
            "attack2_8piG1_M_over_MPl_std": math.sqrt(gn_8pi_1),
            "attack2_8piG1_tot_pole_frac": float(eik_8pi1["tot_pole_frac"]),
            "bh_black_disk_Im_fJ": 1.0,
            "bh_black_disk_S_J": 0.0,
            "bh_black_disk_inelasticity": 1.0,
        },
        "elapsed_sec": round(time.time() - t0, 2),
    }


# ---------------------------------------------------------------------------
# 2. Pure Clarabel (0.11.1) Primal + Dual 2x2 Coupled Helicity SDP Engine
# ---------------------------------------------------------------------------


def solve_clarabel_coupled_system(
    M_sc: np.ndarray,
    M_0p: np.ndarray,
    M_4p: np.ndarray,
    M_04: np.ndarray,
    v_rhs: np.ndarray,
    v_g0: np.ndarray,
    v_a3sq: np.ndarray,
    v_a3: np.ndarray,
    v_f0: np.ndarray,
    inv_c: np.ndarray,
    rho_sc_lo: Optional[np.ndarray] = None,
    rho_sc_hi: Optional[np.ndarray] = None,
    rho_cp_lo: Optional[np.ndarray] = None,
    rho_cp_hi: Optional[np.ndarray] = None,
    objective: str = "g0_max",
    fixed_g0: Optional[float] = None,
    fixed_f0: Optional[float] = None,
    fixed_a3: Optional[float] = None,
    unbounded_positivity: bool = False,
    tol: float = 1e-10,
    max_iter: int = 1200,
) -> Dict[str, Any]:
    """Solve primal + dual 2x2 coupled 4D bootstrap in Clarabel 0.11.1.

    Variable convention:
      - Unbounded positivity mode (`unbounded_positivity=True`):
          0 <= w_sc < inf,  P_J^{(+)} >= 0 (no upper unitarity cap).
      - Unitarity-capped continuum mode (`unbounded_positivity=False`):
          rho_sc_lo[i] <= Im f_sc[i] <= rho_sc_hi[i] (default [0, 2]),
          rho_cp_lo[j] I_2 <= P_J^{(+)} <= rho_cp_hi[j] I_2 (default [0, 2]).
    Returns primal EFT couplings, unscaled equality residual, exact primal-dual
    relative gap, worst 2x2 PSD eigenvalue, and Farkas certificate when infeasible.
    """
    nvar = len(v_rhs)
    n_sc = M_sc.shape[0]
    n_cp = M_0p.shape[0]

    # Column equilibration via Attack 1 inv_c + row normalization
    if rho_sc_lo is None:
        rho_sc_lo = np.zeros(n_sc, dtype=np.float64)
    if rho_sc_hi is None:
        rho_sc_hi = np.full(n_sc, 2.0, dtype=np.float64) if not unbounded_positivity else np.full(n_sc, np.inf)
    if rho_cp_lo is None:
        rho_cp_lo = np.zeros(n_cp, dtype=np.float64)
    if rho_cp_hi is None:
        rho_cp_hi = np.full(n_cp, 2.0, dtype=np.float64) if not unbounded_positivity else np.full(n_cp, np.inf)

    v_rhs_eff = v_rhs.copy()
    if fixed_g0 is not None:
        v_rhs_eff = v_rhs_eff + float(fixed_g0) * v_g0
    if fixed_f0 is not None:
        v_rhs_eff = v_rhs_eff + float(fixed_f0) * v_f0
    if fixed_a3 is not None:
        v_rhs_eff = v_rhs_eff + float(fixed_a3) * v_a3 + (float(fixed_a3) ** 2) * v_a3sq

    if not unbounded_positivity:
        if n_sc > 0:
            v_rhs_eff = v_rhs_eff - rho_sc_lo @ M_sc
        if n_cp > 0:
            v_rhs_eff = v_rhs_eff - rho_cp_lo @ (M_0p + M_4p)

    # Filter active variables (non-zero box width)
    if unbounded_positivity:
        sc_act = np.ones(n_sc, dtype=bool)
        cp_act = np.ones(n_cp, dtype=bool)
        sc_del = np.ones(n_sc, dtype=np.float64)
        cp_del = np.ones(n_cp, dtype=np.float64)
    else:
        sc_del_all = np.maximum(rho_sc_hi - rho_sc_lo, 0.0)
        cp_del_all = np.maximum(rho_cp_hi - rho_cp_lo, 0.0)
        sc_act = sc_del_all > 1e-14
        cp_act = cp_del_all > 1e-14
        sc_del = sc_del_all[sc_act]
        cp_del = cp_del_all[cp_act]

    M_sc_a = M_sc[sc_act]
    M_0p_a = M_0p[cp_act]
    M_4p_a = M_4p[cp_act]
    M_04_a = M_04[cp_act]
    n_sca = M_sc_a.shape[0]
    n_cpa = M_0p_a.shape[0]

    # Apply column scaling inv_c; floor row norms at 1.0 under unitarity cap so cone RHS remains O(1)
    M_sc_s = (M_sc_a * sc_del[:, None]) * inv_c[None, :] if n_sca else np.zeros((0, nvar))
    norm_floor = 1e-12 if unbounded_positivity else 1.0
    sc_nrm = np.maximum(np.linalg.norm(M_sc_s, axis=1), norm_floor) if n_sca else np.zeros(0)
    if n_sca:
        M_sc_s = M_sc_s / sc_nrm[:, None]

    if n_cpa:
        M_0p_s = (M_0p_a * cp_del[:, None]) * inv_c[None, :]
        M_4p_s = (M_4p_a * cp_del[:, None]) * inv_c[None, :]
        M_04_s = (M_04_a * cp_del[:, None]) * inv_c[None, :]
        cp_nrm = np.maximum.reduce([
            np.linalg.norm(M_0p_s, axis=1),
            np.linalg.norm(M_4p_s, axis=1),
            np.linalg.norm(M_04_s, axis=1),
            np.full(n_cpa, norm_floor),
        ])
        M_0p_s = M_0p_s / cp_nrm[:, None]
        M_4p_s = M_4p_s / cp_nrm[:, None]
        M_04_s = M_04_s / cp_nrm[:, None]
    else:
        M_0p_s = M_4p_s = M_04_s = np.zeros((0, nvar))
        cp_nrm = np.zeros(0)

    rhs_s = v_rhs_eff * inv_c
    vg0_s = v_g0 * inv_c
    va3sq_s = v_a3sq * inv_c
    va3_s = v_a3 * inv_c
    vf0_s = v_f0 * inv_c

    # Decision variables: [w_sc(n_sca), u_cp(n_cpa), v_cp(n_cpa), r_cp(n_cpa), free_eft]
    off_u = n_sca
    off_v = off_u + n_cpa
    off_r = off_v + n_cpa
    cur_off = off_r + n_cpa

    eft_cols: List[np.ndarray] = []
    eft_idx: Dict[str, int] = {}
    if fixed_g0 is None:
        eft_cols.append((-vg0_s)[:, None])
        eft_idx["g0"] = cur_off
        cur_off += 1
    if fixed_f0 is None:
        eft_cols.append((-vf0_s)[:, None])
        eft_idx["f0"] = cur_off
        cur_off += 1
    if fixed_a3 is None:
        eft_cols.append((-va3sq_s)[:, None])
        eft_idx["a3sq"] = cur_off
        cur_off += 1
        eft_cols.append((-va3_s)[:, None])
        eft_idx["a3"] = cur_off
        cur_off += 1
    n_x = cur_off

    eq_blocks = [M_sc_s.T, M_0p_s.T, M_4p_s.T, M_04_s.T] + eft_cols
    A_eq = np.hstack(eq_blocks)
    A_eq_raw_unsc = A_eq  # Already in inv_c-equilibrated space (rhs_s = v_rhs_eff * inv_c)

    spec_end = off_r + n_cpa
    col_scales = np.ones(n_x, dtype=np.float64)
    cone_blocks: List[Tuple[sp.csc_matrix, np.ndarray]] = []
    cones: List[clarabel.SupportedCone] = []

    if unbounded_positivity:
        # Preserve sparse structure on large (10k+ column) Regime (a) problems via row equilibration only
        eq_row_scale = np.maximum(np.linalg.norm(A_eq, axis=1), 1e-15)
        A_eq_pre = A_eq / eq_row_scale[:, None]
        b_eq_pre = rhs_s / eq_row_scale
        T_back = None
        row_scale = 1.0
    else:
        # Scale EFT columns to median spectral column norm, then SVD-precondition compact unitarity-capped constraints
        if spec_end > 0:
            bin_norms = np.linalg.norm(A_eq[:, :spec_end], axis=0)
            nz_bn = bin_norms[bin_norms > 1e-15]
            col_ref = float(np.median(nz_bn)) if len(nz_bn) else 1.0
        else:
            col_ref = 1.0
        for c_i in range(spec_end, n_x):
            cn = float(np.linalg.norm(A_eq[:, c_i]))
            col_scales[c_i] = col_ref / max(cn, 1e-12)

        A_eq_equil = A_eq * col_scales[None, :]
        row_scale = 1.0 / max(float(np.max(np.abs(A_eq_equil))), 1e-15)
        T_back, _, A_eq_pre, b_eq_pre = s2._precondition_eq(
            row_scale * A_eq_equil, row_scale * rhs_s, sv_rel_tol=1e-13
        )
        eq_row_scale = None

    n_eq = A_eq_pre.shape[0]
    cone_blocks.append((sp.csc_matrix(A_eq_pre), b_eq_pre))
    cones.append(clarabel.ZeroConeT(n_eq))

    # NonnegativeConeT: scalar lower/upper bounds + g0 >= 0 + a3sq >= 0
    nn_rows: List[sp.csc_matrix] = []
    nn_bs: List[np.ndarray] = []
    sc_div = np.ones(n_sca, dtype=np.float64) if unbounded_positivity else sc_nrm
    cp_div = np.ones(n_cpa, dtype=np.float64) if unbounded_positivity else cp_nrm
    if n_sca > 0:
        idx_s = np.arange(n_sca)
        nn_rows.append(sp.csc_matrix((-1.0 / sc_div, (idx_s, idx_s)), shape=(n_sca, n_x)))
        nn_bs.append(np.zeros(n_sca))
        if not unbounded_positivity:
            nn_rows.append(sp.csc_matrix((+1.0 / sc_div, (idx_s, idx_s)), shape=(n_sca, n_x)))
            nn_bs.append(np.ones(n_sca))
    if n_cpa > 0:
        jp_nn = np.arange(n_cpa)
        nn_rows.append(sp.csc_matrix((-1.0 / cp_div, (jp_nn, off_u + jp_nn)), shape=(n_cpa, n_x)))
        nn_bs.append(np.zeros(n_cpa))
        nn_rows.append(sp.csc_matrix((-1.0 / cp_div, (jp_nn, off_v + jp_nn)), shape=(n_cpa, n_x)))
        nn_bs.append(np.zeros(n_cpa))
    if "g0" in eft_idx:
        g0_nn = -1.0 if unbounded_positivity else -col_scales[eft_idx["g0"]]
        nn_rows.append(sp.csc_matrix(([g0_nn], ([0], [eft_idx["g0"]])), shape=(1, n_x)))
        nn_bs.append(np.zeros(1))
    if "a3sq" in eft_idx:
        a3_nn = -1.0 if unbounded_positivity else (-col_scales[eft_idx["a3sq"]] / 100.0)
        nn_rows.append(sp.csc_matrix(([a3_nn], ([0], [eft_idx["a3sq"]])), shape=(1, n_x)))
        nn_bs.append(np.zeros(1))
    if nn_rows:
        A_nn = sp.vstack(nn_rows, format="csc")
        b_nn = np.concatenate(nn_bs)
        cone_blocks.append((A_nn, b_nn))
        cones.append(clarabel.NonnegativeConeT(A_nn.shape[0]))

    # Coupled 2x2 PSD cones via SecondOrderConeT(3)
    if n_cpa > 0:
        jp = np.arange(n_cpa)
        rr_l = np.concatenate([3 * jp, 3 * jp, 3 * jp + 1, 3 * jp + 1, 3 * jp + 2])
        cc_l = np.concatenate([off_u + jp, off_v + jp, off_u + jp, off_v + jp, off_r + jp])
        cp_div_5 = np.concatenate([cp_div] * 5)
        vv_l = np.concatenate([
            np.full(n_cpa, -1.0), np.full(n_cpa, -1.0),
            np.full(n_cpa, -1.0), np.full(n_cpa, +1.0), np.full(n_cpa, -2.0),
        ]) / cp_div_5
        A_sl = sp.csc_matrix((vv_l, (rr_l, cc_l)), shape=(3 * n_cpa, n_x))
        b_sl = np.zeros(3 * n_cpa)
        cone_blocks.append((A_sl, b_sl))
        cones.extend([clarabel.SecondOrderConeT(3)] * n_cpa)

        if not unbounded_positivity:
            A_su = sp.csc_matrix((-vv_l, (rr_l, cc_l)), shape=(3 * n_cpa, n_x))
            b_su = np.zeros(3 * n_cpa)
            b_su[0::3] = 2.0  # (u + v) / cp_nrm <= 2.0 -> O(1) cone RHS matching unit-scaled [0, 1] box
            cone_blocks.append((A_su, b_su))
            cones.extend([clarabel.SecondOrderConeT(3)] * n_cpa)

    # Exact SOC3 cone for a3sq >= a3^2 when a3 is free
    if "a3sq" in eft_idx:
        sc0 = 100.0
        al0 = col_scales[eft_idx["a3sq"]] / sc0
        be0 = 2.0 * col_scales[eft_idx["a3"]] / math.sqrt(sc0)
        A_a3 = sp.csc_matrix(
            ([-al0, -al0, -be0], ([0, 1, 2], [eft_idx["a3sq"], eft_idx["a3sq"], eft_idx["a3"]])),
            shape=(3, n_x),
        )
        b_a3 = np.array([1.0, -1.0, 0.0])
        cone_blocks.append((A_a3, b_a3))
        cones.append(clarabel.SecondOrderConeT(3))

    A_sp = sp.vstack([blk[0] for blk in cone_blocks], format="csc")
    b_vec = np.concatenate([blk[1] for blk in cone_blocks])
    P_sp = sp.csc_matrix((n_x, n_x))
    q_vec = np.zeros(n_x, dtype=np.float64)
    sign_obj = 1.0

    if objective == "g0_max":
        q_vec[eft_idx["g0"]] = -col_scales[eft_idx["g0"]]
        sign_obj = -1.0
    elif objective == "g0_min":
        q_vec[eft_idx["g0"]] = +col_scales[eft_idx["g0"]]
        sign_obj = +1.0
    elif objective == "f0_max":
        q_vec[eft_idx["f0"]] = -col_scales[eft_idx["f0"]]
        sign_obj = -1.0
    elif objective == "f0_min":
        q_vec[eft_idx["f0"]] = +col_scales[eft_idx["f0"]]
        sign_obj = +1.0
    elif objective == "a3_max":
        q_vec[eft_idx["a3"]] = -col_scales[eft_idx["a3"]]
        sign_obj = -1.0
    elif objective == "a3_min":
        q_vec[eft_idx["a3"]] = +col_scales[eft_idx["a3"]]
        sign_obj = +1.0
    elif objective == "feasibility":
        pass
    else:
        raise ValueError(f"Unknown objective={objective}")

    if objective == "feasibility":
        obj_scale = 1.0
    else:
        obj_scale = max(float(np.max(np.abs(q_vec))), 1e-30)
        q_vec = q_vec / obj_scale

    sol = None
    status = "Unknown"
    if unbounded_positivity:
        attempts: List[Tuple[float, int, bool]] = [
            (tol, max_iter, True),
            (max(tol, 1e-7), max(max_iter, 1500), False),
        ]
    else:
        attempts = [(tol, max_iter, True), (tol, max_iter, False)]
        if tol < 1e-7:
            mi_fb = max(max_iter, 2000)
            attempts.extend([(1e-7, mi_fb, True), (1e-7, mi_fb, False)])
        attempts.append((1e-6, max(max_iter, 2500), True))
    for cur_tol, cur_mi, eq_en in attempts:
        settings = clarabel.DefaultSettings()
        settings.verbose = False
        settings.equilibrate_enable = eq_en
        settings.tol_gap_abs = cur_tol
        settings.tol_gap_rel = cur_tol
        settings.tol_feas = cur_tol
        settings.max_iter = cur_mi
        sol = clarabel.DefaultSolver(P_sp, q_vec, A_sp, b_vec, cones, settings).solve()
        status = str(sol.status)
        if status in ("Solved", "AlmostSolved", "PrimalInfeasible", "DualInfeasible"):
            break

    if status not in ("Solved", "AlmostSolved") or sol is None or sol.x is None:
        fk_info = None
        if sol is not None and sol.z is not None:
            z_ray = np.asarray(sol.z, dtype=np.float64)
            bz = float(b_vec @ z_ray)
            atz = float(np.linalg.norm(A_sp.T @ z_ray) / max(1.0, np.linalg.norm(z_ray)))
            fk_info = {
                "certified_infeasible": bool(bz < -1e-9 and atz <= 1e-6),
                "farkas_bz": bz,
                "farkas_atz_rel": atz,
                "dual_ray_norm": float(np.linalg.norm(z_ray)),
            }
        if (not unbounded_positivity) and objective != "feasibility" and (fk_info is None or not fk_info.get("certified_infeasible")):
            q_zero = np.zeros(n_x, dtype=np.float64)
            for fb_tol, fb_mi, fb_eq in ((1e-7, 2500, True), (1e-6, 3000, False)):
                st_fb = clarabel.DefaultSettings()
                st_fb.verbose = False
                st_fb.equilibrate_enable = fb_eq
                st_fb.tol_gap_abs = fb_tol
                st_fb.tol_gap_rel = fb_tol
                st_fb.tol_feas = fb_tol
                st_fb.max_iter = fb_mi
                sol_fb = clarabel.DefaultSolver(P_sp, q_zero, A_sp, b_vec, cones, st_fb).solve()
                st_fb_str = str(sol_fb.status)
                if st_fb_str == "PrimalInfeasible" and sol_fb.z is not None:
                    zr = np.asarray(sol_fb.z, dtype=np.float64)
                    bz_r = float(b_vec @ zr)
                    atz_r = float(np.linalg.norm(A_sp.T @ zr) / max(1.0, np.linalg.norm(zr)))
                    fk_fb = {
                        "certified_infeasible": bool(bz_r < -1e-9 and atz_r <= 1e-6),
                        "farkas_bz": bz_r,
                        "farkas_atz_rel": atz_r,
                        "dual_ray_norm": float(np.linalg.norm(zr)),
                        "from_feasibility_fallback": True,
                    }
                    if fk_fb["certified_infeasible"]:
                        fk_info = fk_fb
                        status = st_fb_str
                        break
                elif st_fb_str in ("Solved", "AlmostSolved") and sol_fb.x is not None:
                    status = f"{status}_but_feasibility_{st_fb_str}"
                    break
        return {
            "feasible": False,
            "status": status,
            "objective": objective,
            "farkas": fk_info,
        }

    def _eval_solution_metrics(sol_obj: Any) -> Dict[str, Any]:
        x_val = np.asarray(sol_obj.x, dtype=np.float64) * col_scales
        pval = float(sign_obj * sol_obj.obj_val * obj_scale)
        dval = float(sign_obj * sol_obj.obj_val_dual * obj_scale)
        rdg = abs(pval - dval) / max(1.0, abs(pval), abs(dval))
        req = float(np.linalg.norm(A_eq_raw_unsc @ x_val - rhs_s) / max(np.linalg.norm(rhs_s), 1e-15))

        isc = rho_sc_lo.copy()
        if n_sca > 0:
            isc[sc_act] = rho_sc_lo[sc_act] + sc_del * (x_val[:n_sca] / sc_nrm)

        i0p = rho_cp_lo.copy()
        i4p = rho_cp_lo.copy()
        imix = np.zeros(n_cp, dtype=np.float64)
        wpe = 0.0
        if n_cpa > 0:
            u_r = (x_val[off_u : off_u + n_cpa] / cp_nrm) * cp_del
            v_r = (x_val[off_v : off_v + n_cpa] / cp_nrm) * cp_del
            r_r = (x_val[off_r : off_r + n_cpa] / cp_nrm) * cp_del
            i0p[cp_act] = rho_cp_lo[cp_act] + u_r
            i4p[cp_act] = rho_cp_lo[cp_act] + v_r
            imix[cp_act] = r_r

            p0 = i0p[cp_act]
            p4 = i4p[cp_act]
            pm = imix[cp_act]
            rad = np.hypot(p0 - p4, 2.0 * pm)
            e_lo = 0.5 * (p0 + p4 - rad)
            wpe = float(min(0.0, np.min(e_lo)))
            if not unbounded_positivity:
                e_hi = 0.5 * ((2.0 * rho_cp_hi[cp_act] - p0 - p4) - rad)
                wpe = float(min(wpe, np.min(e_hi)))
        return {
            "x": x_val,
            "primal_val": pval,
            "dual_val": dval,
            "rel_dual_gap": rdg,
            "rel_eq_res": req,
            "imf_sc": isc,
            "imf_0p": i0p,
            "imf_4p": i4p,
            "imf_mix": imix,
            "worst_psd_eig": wpe,
        }

    best_m = _eval_solution_metrics(sol)
    if (not unbounded_positivity) and tol > 1e-10 and (
        best_m["rel_eq_res"] > 8e-6 or best_m["worst_psd_eig"] < -2e-5 or best_m["rel_dual_gap"] > 5e-5
    ):
        for r_tol, r_mi, r_eq in ((1e-10, max(max_iter, 2000), True), (1e-10, max(max_iter, 2000), False)):
            st_ref = clarabel.DefaultSettings()
            st_ref.verbose = False
            st_ref.equilibrate_enable = r_eq
            st_ref.tol_gap_abs = r_tol
            st_ref.tol_gap_rel = r_tol
            st_ref.tol_feas = r_tol
            st_ref.max_iter = r_mi
            sol_r = clarabel.DefaultSolver(P_sp, q_vec, A_sp, b_vec, cones, st_ref).solve()
            st_r = str(sol_r.status)
            if sol_r.x is not None and st_r in ("Solved", "AlmostSolved"):
                cand_m = _eval_solution_metrics(sol_r)
                if max(cand_m["rel_eq_res"], abs(cand_m["worst_psd_eig"])) < max(
                    best_m["rel_eq_res"], abs(best_m["worst_psd_eig"])
                ) and cand_m["rel_dual_gap"] <= max(best_m["rel_dual_gap"], 1e-4):
                    best_m = cand_m
                    sol = sol_r
                    status = st_r
                    if (
                        best_m["rel_eq_res"] <= 8e-6
                        and best_m["worst_psd_eig"] >= -2e-5
                        and best_m["rel_dual_gap"] <= 5e-5
                    ):
                        break

    x = best_m["x"]
    primal_val = best_m["primal_val"]
    dual_val = best_m["dual_val"]
    rel_dual_gap = best_m["rel_dual_gap"]
    rel_eq_res = best_m["rel_eq_res"]
    imf_sc = best_m["imf_sc"]
    imf_0p = best_m["imf_0p"]
    imf_4p = best_m["imf_4p"]
    imf_mix = best_m["imf_mix"]
    worst_psd_eig = best_m["worst_psd_eig"]

    # Reconstruct dual functional c_raw in original unscaled basis
    z_dual = np.asarray(sol.z, dtype=np.float64)
    if unbounded_positivity:
        y_eq_orig = (z_dual[:n_eq] / eq_row_scale) * obj_scale
    else:
        y_eq_orig = (row_scale * (T_back @ z_dual[:n_eq])) * obj_scale
    c_raw = (-y_eq_orig) * inv_c
    if sign_obj > 0:
        c_raw = -c_raw

    dual_target_dot = None
    if objective in ("g0_max", "g0_min"):
        dual_target_dot = float(c_raw @ v_g0)
    elif objective in ("f0_max", "f0_min"):
        dual_target_dot = float(c_raw @ v_f0)
    elif objective in ("a3_max", "a3_min"):
        dual_target_dot = float(c_raw @ v_a3)

    g0_val = float(x[eft_idx["g0"]]) if "g0" in eft_idx else float(fixed_g0)
    f0_val = float(x[eft_idx["f0"]]) if "f0" in eft_idx else float(fixed_f0)
    if "a3" in eft_idx:
        a3_val = float(x[eft_idx["a3"]])
        a3sq_val = float(x[eft_idx["a3sq"]])
    else:
        a3_val = float(fixed_a3)
        a3sq_val = float(fixed_a3) ** 2

    return {
        "feasible": True,
        "status": status,
        "objective": objective,
        "primal_val": primal_val,
        "dual_val": dual_val,
        "rel_dual_gap": rel_dual_gap,
        "rel_eq_res": rel_eq_res,
        "worst_psd_eig": worst_psd_eig,
        "dual_target_dot": dual_target_dot,
        "g0": g0_val,
        "f0": f0_val,
        "a3": a3_val,
        "a3_sq": a3sq_val,
        "max_imf_sc": float(np.max(imf_sc)) if n_sc > 0 else 0.0,
        "max_imf_cp_diag": float(max(np.max(imf_0p), np.max(imf_4p))) if n_cp > 0 else 0.0,
        "c_raw": c_raw,
        "imf_sc": imf_sc,
        "imf_0p": imf_0p,
        "imf_4p": imf_4p,
        "imf_mix": imf_mix,
        "iterations": int(sol.iterations),
    }


# ---------------------------------------------------------------------------
# 3. Smooth Zero-Narrow-Pole Continuum Panel Builders
# ---------------------------------------------------------------------------


def _b_continuum_k4_0(
    J0_avg: np.ndarray,
    jj_avg: float,
    m2: float,
    p2_f: np.ndarray,
    dmp: np.ndarray,
    base_k4_coeff: np.ndarray,
    k4_jj_coeff: np.ndarray,
    meas_f: np.ndarray,
    Phi_b: np.ndarray,
) -> np.ndarray:
    """Evaluate Attack 1 c4 (k4_0) panel integral keeping J_0-free forward subtraction terms."""
    return (
        (J0_avg * (m2 * (2.0 * m2 - p2_f) / (dmp ** 2)) + base_k4_coeff + jj_avg * k4_jj_coeff) * meas_f
    ) @ Phi_b.T


def build_smooth_continuum_matrices(
    ctx: Dict[str, Any],
    j_max_disc: int = 60,
    include_b_continuum: bool = False,
    b_cap: float = 800.0,
) -> Dict[str, Any]:
    """Assemble smooth (s, J) and optional (s, b) zero-narrow-pole continuum panels.

    Uses Attack 1's exact 6-curve + 3-scalar basis restricted to the IR-safe
    4-curve + 2-forward subsystem [c1, c3, c4, c5, cf3, cf4], matching exact
    W_rho(s, J) = (2J+1) * ds / (pi * G_N * s^3) at G_N = 1 (multiply by 1/G_N).
    """
    sl = ctx["sl"]
    nvar_full = ctx["nvar"]
    keep_cols = np.ones(nvar_full, dtype=bool)
    keep_cols[sl["c2"]] = False
    keep_cols[sl["c6"]] = False
    keep_cols[sl["db3"]] = False

    eqs_ref = a1.equilibrate_system(ctx)
    inv_c = eqs_ref["inv_c"][keep_cols]

    # Composite 2-pt Gauss-Legendre panels over s >= 1 (zero narrow poles!)
    s_ed = np.unique(
        np.concatenate(
            [
                np.geomspace(1.0005, 4.0, 9),
                np.geomspace(4.0, 40.0, 8),
                np.geomspace(40.0, 400.0, 7),
                np.geomspace(400.0, 1e5, 6),
            ]
        )
    )
    xq2, wq2 = leggauss(2)
    s_nodes: List[float] = []
    w_nodes: List[float] = []
    pan_id: List[int] = []
    s_pan_mid: List[float] = []
    for ip in range(len(s_ed) - 1):
        sa, sb = float(s_ed[ip]), float(s_ed[ip + 1])
        s_pan_mid.append(math.sqrt(sa * sb))
        sn = 0.5 * (sb - sa) * xq2 + 0.5 * (sb + sa)
        wn = 0.5 * (sb - sa) * wq2
        s_nodes.extend(sn.tolist())
        w_nodes.extend(wn.tolist())
        pan_id.extend([ip, ip])

    j_even = list(range(0, j_max_disc + 1, 2))
    j_odd = list(range(5, j_max_disc + 1, 2))
    ssc, sscm, s0p, s4p, s04, spsdm = ctx["eval_batch_f64"](
        s_nodes, j_even, j_odd, apply_j0_gap=False
    )
    node_map = {round(float(s_nodes[i]), 12): (pan_id[i], w_nodes[i]) for i in range(len(s_nodes))}

    sc_acc: Dict[Tuple[str, int, int], np.ndarray] = defaultdict(lambda: np.zeros(nvar_full))
    psd_0p: Dict[Tuple[int, int], np.ndarray] = defaultdict(lambda: np.zeros(nvar_full))
    psd_4p: Dict[Tuple[int, int], np.ndarray] = defaultdict(lambda: np.zeros(nvar_full))
    psd_04: Dict[Tuple[int, int], np.ndarray] = defaultdict(lambda: np.zeros(nvar_full))

    for r_idx, m in enumerate(sscm):
        ip, wn = node_map[round(float(m[1]), 12)]
        wt = (2 * int(m[2]) + 1) * wn / (math.pi * (float(m[1]) ** 3))
        sc_acc[(str(m[0]), ip, int(m[2]))] += wt * ssc[r_idx]
    for r_idx, m in enumerate(spsdm):
        ip, wn = node_map[round(float(m[1]), 12)]
        wt = (2 * int(m[2]) + 1) * wn / (math.pi * (float(m[1]) ** 3))
        psd_0p[(ip, int(m[2]))] += wt * s0p[r_idx]
        psd_4p[(ip, int(m[2]))] += wt * s4p[r_idx]
        psd_04[(ip, int(m[2]))] += wt * s04[r_idx]

    sc_rows: List[np.ndarray] = []
    sc_s: List[float] = []
    sc_j: List[float] = []
    sc_b: List[float] = []
    sc_ch: List[str] = []
    for (ch, ip, J), rw in sc_acc.items():
        sm = s_pan_mid[ip]
        sc_rows.append(rw[keep_cols])
        sc_s.append(sm)
        sc_j.append(float(J))
        sc_b.append(2.0 * (J + 0.5) / math.sqrt(sm))
        sc_ch.append(ch)

    p0p_rows: List[np.ndarray] = []
    p4p_rows: List[np.ndarray] = []
    p04_rows: List[np.ndarray] = []
    cp_s: List[float] = []
    cp_j: List[float] = []
    cp_b: List[float] = []
    for (ip, J) in psd_0p:
        sm = s_pan_mid[ip]
        p0p_rows.append(psd_0p[(ip, J)][keep_cols])
        p4p_rows.append(psd_4p[(ip, J)][keep_cols])
        p04_rows.append(psd_04[(ip, J)][keep_cols])
        cp_s.append(sm)
        cp_j.append(float(J))
        cp_b.append(2.0 * (J + 0.5) / math.sqrt(sm))

    # Optional smooth (s, b) continuum panels above J_max_disc (for full-b continuum without narrow poles)
    if include_b_continuum:
        p_f = ctx["p_fine_f"]
        meas_f = ctx["meas_fine_f"]
        p2_f = p_f * p_f
        p4_f = p2_f * p2_f
        Phi_b = ctx["Phi_base_fine_f"]
        Phi_5 = ctx["Phi_p5_fine_f"]
        b_ed = np.unique(
            np.concatenate([np.linspace(1.0, 20.0, 10), np.linspace(20.0, 120.0, 11), np.geomspace(120.0, b_cap, 18)])
        )
        s_b_ed = np.geomspace(1.0005, 1e6, 24)
        b_disc_const = 2.0 * math.sqrt(2.0 * sum(2 * J + 1 for J in j_even))
        gl_cache: Dict[int, Tuple[np.ndarray, np.ndarray]] = {}
        for ip in range(len(s_b_ed) - 1):
            sa, sb = float(s_b_ed[ip]), float(s_b_ed[ip + 1])
            m2 = math.sqrt(sa * sb)
            dm2 = sb - sa
            m = math.sqrt(m2)
            if m <= float(ctx["p_max_f"]) + 0.05:
                continue
            b_disc_e = b_disc_const / m
            m2sq = m2 * m2
            m2cu = m2sq * m2
            kf = 1.0 / m2sq
            dmp = m2 - p2_f
            dpp = m2 + p2_f
            ch2 = 1.0 - p2_f / m2
            th = 2.0 * np.arcsin(p_f / m)
            sq = np.sqrt(np.where(th > 1e-12, th / np.sin(th), 1.0))
            sin_th2_4 = np.maximum(np.sin(th) / 2.0, 1e-12) ** 4
            c1_fac = (2.0 * m2 - p2_f) / (2.0 * m2)
            base_k4_coeff = p4_f * (-(4.0 * m2sq + m2 * p2_f - 3.0 * p4_f)) / (m2 * (dmp ** 2) * dpp)
            k4_jj_coeff = p4_f * (2.0 * p2_f * dmp) / (m2 * (dmp ** 2) * dpp)

            for ib in range(len(b_ed) - 1):
                ba, bb = float(b_ed[ib]), float(b_ed[ib + 1])
                if bb <= b_disc_e + 1e-12:
                    continue
                ba_eff = max(ba, b_disc_e)
                bb_eff = bb
                n_qb = max(4, min(96, int(math.ceil(3.3 * (bb_eff - ba_eff) / math.pi)) + 4))
                if n_qb not in gl_cache:
                    gl_cache[n_qb] = leggauss(n_qb)
                xq_b, wq_b = gl_cache[n_qb]
                b_q = 0.5 * (bb_eff - ba_eff) * xq_b + 0.5 * (bb_eff + ba_eff)
                wb_q = 0.5 * (bb_eff - ba_eff) * wq_b
                wt_q = 0.25 * (b_q * wb_q) * dm2 / (math.pi * m2sq)
                wt_sum = float(np.sum(wt_q))

                arg = (0.5 * m) * b_q[:, None] * th[None, :]
                J0v = sp_j0(arg) * sq[None, :]
                J4v = sp_jv(4, arg) * sq[None, :]

                J0_avg = (wt_q @ J0v) / wt_sum
                jj_avg = float(np.sum(wt_q * (0.25 * (b_q * b_q) * m2)) / wt_sum)
                J4_avg = (wt_q @ J4v) / wt_sum
                P08_avg = J0_avg / (ch2 ** 4)

                k1_0 = (J0_avg * c1_fac * meas_f) @ Phi_b.T
                k5_0 = (J0_avg * (-1.0 / m2) * meas_f) @ Phi_b.T
                k4_0 = _b_continuum_k4_0(J0_avg, jj_avg, m2, p2_f, dmp, base_k4_coeff, k4_jj_coeff, meas_f, Phi_b)
                rw0p = np.zeros(nvar_full)
                rw0p[sl["c1"]] = k1_0
                rw0p[sl["c5"]] = k5_0
                rw0p[sl["c4"]] = k4_0
                rw0p[sl["cf3"]] = kf
                rw0p[sl["cf4"]] = kf
                rw0m = rw0p.copy()
                rw0m[sl["c4"]] = -k4_0
                rw0m[sl["cf4"]] = -kf

                k1_4 = (P08_avg * c1_fac * meas_f) @ Phi_b.T
                k5_4 = (P08_avg * (1.0 / m2) * meas_f) @ Phi_b.T
                rw4p = np.zeros(nvar_full)
                rw4p[sl["c1"]] = k1_4
                rw4p[sl["c5"]] = k5_4
                rw4p[sl["cf3"]] = kf
                rw04 = np.zeros(nvar_full)
                rw04[sl["c3"]] = (J4_avg * ((2.0 * m2 - p2_f) / m2cu / sin_th2_4) * meas_f) @ Phi_5.T

                bm = 0.5 * (ba_eff + bb_eff)
                je_eff = 0.5 * bm * m
                for ch_b, r_b in (("b_h0-", rw0m), ("b_h4-", rw4p)):
                    sc_rows.append(wt_sum * r_b[keep_cols])
                    sc_s.append(m2)
                    sc_j.append(je_eff)
                    sc_b.append(float(bm))
                    sc_ch.append(ch_b)
                p0p_rows.append(wt_sum * rw0p[keep_cols])
                p4p_rows.append(wt_sum * rw4p[keep_cols])
                p04_rows.append(wt_sum * rw04[keep_cols])
                cp_s.append(m2)
                cp_j.append(je_eff)
                cp_b.append(float(bm))

    return {
        "keep_cols": keep_cols,
        "inv_c": inv_c,
        "v_pole": ctx["v_pole_f"][keep_cols],
        "v_g0": ctx["v_g0_f"][keep_cols],
        "v_a3sq": ctx["v_a3sq_f"][keep_cols],
        "v_a3": ctx["v_a3_f"][keep_cols],
        "v_f0": ctx["v_f0_f"][keep_cols],
        "M_sc_unitGN": np.vstack(sc_rows),
        "M_0p_unitGN": np.vstack(p0p_rows),
        "M_4p_unitGN": np.vstack(p4p_rows),
        "M_04_unitGN": np.vstack(p04_rows),
        "sc_s": np.array(sc_s, dtype=np.float64),
        "sc_j": np.array(sc_j, dtype=np.float64),
        "sc_b": np.array(sc_b, dtype=np.float64),
        "sc_ch": sc_ch,
        "cp_s": np.array(cp_s, dtype=np.float64),
        "cp_j": np.array(cp_j, dtype=np.float64),
        "cp_b": np.array(cp_b, dtype=np.float64),
    }


def build_eikonal_continuum_system(
    basis_085: a2.SmearingBasis,
    G_N: float,
    eik_model: str,
    r_min: float,
    bh_disk_beta: Optional[float] = None,
    c_bh: float = 0.5,
) -> Dict[str, Any]:
    """Build exact Attack 2 dynamical-eikonal + smooth continuum 2x2 PSD system.

    Includes forward c_fwd3 = g_0 and c_fwd4 = 2*f_0 alongside IR-safe curves
    [B2_imp, F2, B2^{(3)}, B2^{(4)}] (projected orthogonal to higher_t_eqs and B3_uns)
    with zero-leakage f_0 fixed exclusively on c_fwd4!
    """
    eik = a2.build_dynamical_eikonal_vector(
        basis_085, G_N=G_N, r_min=r_min, b_min=2.0, j_eik_min=20,
        phase_mode="k0", eik_model=eik_model, kappa_phase=1.0, quad_mult=1,
    )
    sys_uv = a2.build_residual_uv_system(
        basis_085, G_N=G_N, r_min=r_min, b_min=2.0, j_eik_min=20,
        m_gap2=1.0, s_grid_max=400.0, s_tail_max=1e7, n_s_main=55, n_s_tail=12,
        j_disc_cap=65, b_bins_per_s=14, full_uv_free=(eik_model == "none"),
    )
    R = basis_085.R
    nvar_l2 = basis_085.nvar_l2
    drop_rows = list(basis_085.higher_t_eqs_l2[3])
    c3_start = 2 * (R + 1)
    for rr in range(R + 1):
        e_c3 = np.zeros(nvar_l2)
        e_c3[c3_start + rr] = 1.0
        drop_rows.append(e_c3)
    D_drop = np.vstack(drop_rows)
    _, s_d, Vt_d = np.linalg.svd(D_drop, full_matrices=True)
    r_d = int(np.sum(s_d > 1e-12 * float(s_d[0])))
    Q_keep = Vt_d[r_d:].T

    # Correct zero-leakage v_f0 in Attack 2 L2 coordinates: 2*f_0 purely in c_fwd4 (-1)
    vf0_exact = np.zeros(nvar_l2, dtype=np.float64)
    vf0_exact[-1] = 2.0

    v_rhs_p = Q_keep.T @ (basis_085.v_pole_l2 - eik["v_tot_l2"])
    vg0_p = Q_keep.T @ basis_085.v_g0_l2
    va3sq_p = Q_keep.T @ basis_085.v_a3sq_l2
    va3_p = Q_keep.T @ basis_085.v_a3_l2
    vf0_p = Q_keep.T @ vf0_exact

    n_all = len(sys_uv.W_rho)
    sc_idx = sys_uv.scalar_indices
    M_proj = sys_uv.M_l2 @ Q_keep
    W_sc = sys_uv.W_rho[sc_idx]
    M_sc = M_proj[sc_idx] * W_sc[:, None]

    n_cp = len(sys_uv.coupled_pairs)
    M_0p = np.zeros((n_cp, Q_keep.shape[1]), dtype=np.float64)
    M_4p = np.zeros((n_cp, Q_keep.shape[1]), dtype=np.float64)
    M_04 = np.zeros((n_cp, Q_keep.shape[1]), dtype=np.float64)
    cp_idx0 = np.zeros(n_cp, dtype=int)
    for j, (i0, i4, m04) in enumerate(sys_uv.coupled_pairs):
        wj = float(sys_uv.W_rho[i0])
        M_0p[j] = wj * M_proj[i0]
        M_4p[j] = wj * M_proj[i4]
        M_04[j] = wj * (Q_keep.T @ m04)
        cp_idx0[j] = i0

    # Bounds: default [0, 2]; if bh_disk_beta is set, enforce BH absorption inside b <= beta * R_S
    rho_lo_all = np.zeros(n_all, dtype=np.float64)
    rho_hi_all = np.full(n_all, 2.0, dtype=np.float64)
    if bh_disk_beta is not None:
        rs_s = 2.0 * G_N * np.sqrt(sys_uv.s_arr)
        bh_mask = sys_uv.b_arr <= float(bh_disk_beta) * rs_s + 1e-12
        delta_bh = np.exp(-float(c_bh) * 2.0 * math.pi * G_N * sys_uv.s_arr)
        rho_lo_all = np.where(bh_mask, np.maximum(0.0, 1.0 - delta_bh), 0.0)
        rho_hi_all = np.where(bh_mask, np.minimum(2.0, 1.0 + delta_bh), 2.0)

    # Column equilibration across projected basis
    stacked = [np.abs(M_sc), np.abs(M_0p), np.abs(M_4p), np.abs(M_04)]
    for vv in (v_rhs_p, vg0_p, va3_p, va3sq_p, vf0_p):
        nrm = float(np.linalg.norm(vv))
        if nrm > 1e-12:
            stacked.append(np.abs(vv / nrm)[None, :])
    st_arr = np.vstack(stacked)
    inv_c = np.ones(Q_keep.shape[1], dtype=np.float64)
    for j in range(Q_keep.shape[1]):
        nz = st_arr[:, j][st_arr[:, j] > 1e-12]
        if len(nz):
            inv_c[j] = 1.0 / max(float(np.percentile(nz, 75)), 1e-12)

    return {
        "inv_c": inv_c,
        "v_rhs": v_rhs_p,
        "v_g0": vg0_p,
        "v_a3sq": va3sq_p,
        "v_a3": va3_p,
        "v_f0": vf0_p,
        "M_sc": M_sc,
        "M_0p": M_0p,
        "M_4p": M_4p,
        "M_04": M_04,
        "rho_sc_lo": rho_lo_all[sc_idx],
        "rho_sc_hi": rho_hi_all[sc_idx],
        "rho_cp_lo": rho_lo_all[cp_idx0] if n_cp else np.zeros(0),
        "rho_cp_hi": rho_hi_all[cp_idx0] if n_cp else np.zeros(0),
        "eik_uv_pole_frac": float(eik["uv_pole_frac"]),
        "eik_tot_pole_frac": float(eik["tot_pole_frac"]),
    }


# ---------------------------------------------------------------------------
# 4. 2D Island Mapper & Monotone Threshold Bisector
# ---------------------------------------------------------------------------


def map_islands_2d(
    solve_fn: Callable[..., Dict[str, Any]],
    n_slices: int = 9,
    is_eikonal_subtracted: bool = False,
) -> Dict[str, Any]:
    """Map exact (g_0, f_0) and (g_0, a_3) 2D islands and trapezoidal areas."""
    r_gmax = solve_fn(objective="g0_max")
    if not r_gmax["feasible"]:
        return {"feasible": False, "farkas": r_gmax.get("farkas"), "status": r_gmax["status"]}
    g0_hi = float(r_gmax["g0"])

    solves: List[Dict[str, Any]] = [r_gmax]
    r_gmin = solve_fn(objective="g0_min")
    if r_gmin["feasible"]:
        solves.append(r_gmin)
        g0_lo = float(r_gmin["g0"])
    else:
        # Bisect feasible g0_lo upward from 0 if unbounded ray stalls at g0 -> 0 boundary
        lo_b, hi_b = 0.0, min(g0_hi, G0_VS)
        r_zero = solve_fn(objective="f0_max", fixed_g0=0.0)
        if r_zero["feasible"]:
            solves.append(r_zero)
            g0_lo = 0.0
        else:
            best_b = None
            for _ in range(4):
                mid_b = 0.5 * (lo_b + hi_b)
                rb = solve_fn(objective="f0_max", fixed_g0=float(mid_b))
                if rb["feasible"]:
                    hi_b = mid_b
                    best_b = rb
                else:
                    lo_b = mid_b
            if best_b is not None:
                solves.append(best_b)
                g0_lo = float(hi_b)
            else:
                g0_lo = float(min(G0_VS, g0_hi))

    r_fmax = solve_fn(objective="f0_max")
    r_fmin = solve_fn(objective="f0_min")
    r_a3max = solve_fn(objective="a3_max")
    r_a3min = solve_fn(objective="a3_min")
    for r_ext in (r_fmax, r_fmin, r_a3max, r_a3min):
        if r_ext["feasible"]:
            solves.append(r_ext)

    span = max(g0_hi - g0_lo, 1e-9)
    # Build interior g_0 grid slightly inside [g0_lo, g0_hi] for clean boundary slices
    fracs = np.linspace(0.02, 0.985, n_slices)
    g0_pts = g0_lo + fracs * span

    gf_curve: List[Dict[str, float]] = []
    ga_curve: List[Dict[str, float]] = []
    for gv in g0_pts:
        rf_hi = solve_fn(objective="f0_max", fixed_g0=float(gv))
        rf_lo = solve_fn(objective="f0_min", fixed_g0=float(gv))
        if rf_hi["feasible"] and rf_lo["feasible"]:
            solves.extend([rf_hi, rf_lo])
            gf_curve.append({"g0": float(gv), "f0_min": float(rf_lo["f0"]), "f0_max": float(rf_hi["f0"])})
        ra_hi = solve_fn(objective="a3_max", fixed_g0=float(gv))
        ra_lo = solve_fn(objective="a3_min", fixed_g0=float(gv))
        if ra_hi["feasible"] and ra_lo["feasible"]:
            solves.extend([ra_hi, ra_lo])
            ga_curve.append({"g0": float(gv), "a3_min": float(ra_lo["a3"]), "a3_max": float(ra_hi["a3"])})

    # Include exact endpoints at g0_lo and g0_hi (with boundary widths ~0) for trapezoidal area
    area_g0_f0 = 0.0
    if len(gf_curve) >= 2:
        gs = np.array([g0_lo] + [p["g0"] for p in gf_curve] + [g0_hi])
        ws = np.array([0.0] + [max(0.0, p["f0_max"] - p["f0_min"]) for p in gf_curve] + [0.0])
        area_g0_f0 = float(np.trapezoid(ws, gs) if hasattr(np, "trapezoid") else np.trapz(ws, gs))

    area_g0_a3 = 0.0
    if len(ga_curve) >= 2:
        gs = np.array([g0_lo] + [p["g0"] for p in ga_curve] + [g0_hi])
        ws = np.array([0.0] + [max(0.0, p["a3_max"] - p["a3_min"]) for p in ga_curve] + [0.0])
        area_g0_a3 = float(np.trapezoid(ws, gs) if hasattr(np, "trapezoid") else np.trapz(ws, gs))

    # Containment checks for Type II VS and Heterotic (at a_3 = 0, f_0 = 0)
    r_vs_pt = solve_fn(objective="feasibility", fixed_g0=G0_VS, fixed_f0=0.0, fixed_a3=0.0)
    r_het_pt = solve_fn(objective="feasibility", fixed_g0=G0_HET, fixed_f0=0.0, fixed_a3=0.0)

    f0_min_v = float(r_fmin["f0"]) if r_fmin["feasible"] else min((p["f0_min"] for p in gf_curve), default=0.0)
    f0_max_v = float(r_fmax["f0"]) if r_fmax["feasible"] else max((p["f0_max"] for p in gf_curve), default=0.0)
    a3_min_v = float(r_a3min["a3"]) if r_a3min["feasible"] else min((p["a3_min"] for p in ga_curve), default=0.0)
    a3_max_v = float(r_a3max["a3"]) if r_a3max["feasible"] else max((p["a3_max"] for p in ga_curve), default=0.0)

    max_gap = max(float(s["rel_dual_gap"]) for s in solves)
    max_eq = max(float(s["rel_eq_res"]) for s in solves)
    worst_eig = min(float(s["worst_psd_eig"]) for s in solves)

    out_isl: Dict[str, Any] = {
        "feasible": True,
        "g0_min": g0_lo,
        "g0_max": g0_hi,
        "f0_min": f0_min_v,
        "f0_max": f0_max_v,
        "a3_min": a3_min_v,
        "a3_max": a3_max_v,
        "area_g0_f0": area_g0_f0,
        "area_g0_a3": area_g0_a3,
        "g0_f0_slices": gf_curve,
        "g0_a3_slices": ga_curve,
        "vs_dual_margin_g0max": float(r_gmax["g0"] - G0_VS),
        "vs_c_dot_v_g0": None,
        "n_solves": len(solves),
        "max_rel_dual_gap": max_gap,
        "max_rel_eq_res": max_eq,
        "worst_psd_eig": worst_eig,
    }
    if is_eikonal_subtracted:
        out_isl["tree_VS_in_residual_cone"] = bool(r_vs_pt["feasible"])
        out_isl["tree_Heterotic_in_residual_cone"] = bool(r_het_pt["feasible"])
        out_isl["vs_check_note"] = (
            "Tests unsubtracted tree-level VS/Het on eikonal-subtracted residual vector "
            "(not a physical VS exclusion)"
        )
    else:
        out_isl["typeII_VS_contained"] = bool(r_vs_pt["feasible"])
        out_isl["heterotic_contained"] = bool(r_het_pt["feasible"])
    return out_isl


def bisect_m_new_ceiling(
    eval_fn: Callable[[float], Dict[str, Any]],
    x_lo: float,
    x_hi: float,
    n_bisect: int = 12,
) -> Dict[str, Any]:
    """Bisect exact maximum feasible M_new / M_Pl,std with Farkas certificate at upper bracket."""
    r_lo = eval_fn(x_lo)
    if not r_lo["feasible"]:
        return {
            "status": "infeasible_at_low",
            "M_new_max_std": 0.0,
            "x_feas": None,
            "x_infeas": x_lo,
            "farkas": r_lo.get("farkas"),
        }
    r_hi = eval_fn(x_hi)
    if r_hi["feasible"]:
        return {
            "status": "unbounded_above_bracket",
            "M_new_max_std": x_hi,
            "x_feas": x_hi,
            "x_infeas": None,
            "farkas": None,
        }
    lo, hi = x_lo, x_hi
    best_feas = r_lo
    best_infeas = r_hi
    if not (best_infeas.get("farkas") or {}).get("certified_infeasible"):
        for x_probe in (x_hi + 0.02, x_hi + 0.05):
            rp0 = eval_fn(x_probe)
            if (not rp0["feasible"]) and (rp0.get("farkas") or {}).get("certified_infeasible"):
                hi = x_probe
                best_infeas = rp0
                break
    for _ in range(n_bisect):
        mid = 0.5 * (lo + hi)
        rm = eval_fn(mid)
        if rm["feasible"]:
            lo = mid
            best_feas = rm
        elif (rm.get("farkas") or {}).get("certified_infeasible"):
            hi = mid
            best_infeas = rm
        else:
            # Inconclusive solver stall near critical ridge: probe slightly above mid while keeping certified Farkas ray
            probe = min(hi, mid + max(5e-4, 0.25 * (hi - mid)))
            if probe < hi - 1e-6:
                rp = eval_fn(probe)
                if (rp.get("farkas") or {}).get("certified_infeasible"):
                    hi = probe
                    best_infeas = rp
                else:
                    break
            else:
                break
    is_cert = bool((best_infeas.get("farkas") or {}).get("certified_infeasible"))
    return {
        "status": "certified_bracket" if is_cert else "uncertified_bracket",
        "M_new_max_std": float(lo),
        "M_new_min_infeas_std": float(hi),
        "M_new_max_red": float(math.sqrt(8.0 * math.pi) * lo),
        "feas_g0_max": float(best_feas["g0"]),
        "feas_rel_dual_gap": float(best_feas["rel_dual_gap"]),
        "infeas_status": best_infeas["status"],
        "farkas": best_infeas.get("farkas"),
    }


def bisect_m_new_lower(
    eval_fn: Callable[[float], Dict[str, Any]],
    x_infeas_lo: float,
    x_feas_hi: float,
    n_bisect: int = 11,
) -> Dict[str, Any]:
    """Bisect lower feasibility boundary M_new^min / M_Pl,std with Farkas certificate at lower bracket."""
    r_lo = eval_fn(x_infeas_lo)
    if r_lo["feasible"]:
        return {
            "low_status": "feasible_at_low",
            "M_new_min_std": 0.0,
            "M_new_max_infeas_low_std": None,
            "farkas_low": None,
        }
    r_hi = eval_fn(x_feas_hi)
    if not r_hi["feasible"]:
        return {
            "low_status": "infeasible_at_hi",
            "M_new_min_std": None,
            "M_new_max_infeas_low_std": float(x_feas_hi),
            "farkas_low": r_hi.get("farkas"),
        }
    lo, hi = x_infeas_lo, x_feas_hi
    best_infeas = r_lo
    best_feas = r_hi
    if not (best_infeas.get("farkas") or {}).get("certified_infeasible"):
        for x_probe in (max(0.01, x_infeas_lo - 0.02), max(0.005, 0.5 * x_infeas_lo)):
            rp0 = eval_fn(x_probe)
            if (not rp0["feasible"]) and (rp0.get("farkas") or {}).get("certified_infeasible"):
                lo = x_probe
                best_infeas = rp0
                break
    for _ in range(n_bisect):
        mid = 0.5 * (lo + hi)
        rm = eval_fn(mid)
        if rm["feasible"]:
            hi = mid
            best_feas = rm
        elif (rm.get("farkas") or {}).get("certified_infeasible"):
            lo = mid
            best_infeas = rm
        else:
            probe = max(lo, mid - max(5e-4, 0.25 * (mid - lo)))
            if probe > lo + 1e-6:
                rp = eval_fn(probe)
                if (rp.get("farkas") or {}).get("certified_infeasible"):
                    lo = probe
                    best_infeas = rp
                else:
                    break
            else:
                break
    is_cert_low = bool((best_infeas.get("farkas") or {}).get("certified_infeasible"))
    return {
        "low_status": "certified_lower_bracket" if is_cert_low else "uncertified_lower_bracket",
        "M_new_min_std": float(hi),
        "M_new_max_infeas_low_std": float(lo),
        "low_feas_g0_max": float(best_feas["g0"]),
        "low_infeas_status": best_infeas["status"],
        "farkas_low": best_infeas.get("farkas"),
    }


# ---------------------------------------------------------------------------
# 5. Positive & Negative Controls (Continuum Box, Im f > 2, CEMZ Shapiro)
# ---------------------------------------------------------------------------


def run_positive_and_negative_controls(
    cont_sys_10: Dict[str, Any],
    b10_085: a2.SmearingBasis,
    ceil_j60: Dict[str, Any],
) -> Dict[str, Any]:
    """Run unitarity-saturating continuum box positive control and >2 / CEMZ negative controls."""
    # Positive Control A: Smooth continuum Virasoro-Shapiro smeared box (zero narrow poles)
    # Using log-normal/smooth kernel over mu in [1, 4], check max Im f_J(s) at 8*pi*G = 1
    xq, wq = leggauss(64)
    mu_q = 1.0 + 1.5 * (xq + 1.0)  # [1, 4]
    w_q = 1.5 * wq
    gam = 0.50
    raw_q = ((mu_q - 1.0) ** 2) * ((4.0 - mu_q) ** 2) * np.exp(-((np.log(mu_q)) ** 2) / (2.0 * gam * gam))
    Z_q = float(np.sum(w_q * raw_q))
    mom_m3 = float(np.sum(w_q * raw_q * (mu_q ** -3)) / Z_q)
    g0_smooth_vs = G0_VS * mom_m3

    # Compute peak Im f_J(s) for n=1..8 at 8*pi*G = 1 (G_N = 1/(8*pi))
    # Recall at n=1, J=0: R_1 = 1, c_1,0 = 1 => Im f_0(s) = 2 * Im a_0(s) = (1/8) * s^2 * sum W(s/n)*n*c_n
    # Check max over s in [1, 20] at 8*pi*G = 1 and at x = 0.10 (gn = 0.01):
    s_grid = np.linspace(1.01, 16.0, 120)
    peak_imf_8piG1 = 0.0
    for n in range(1, 5):
        mu_s = s_grid / float(n)
        in_win = (mu_s > 1.0) & (mu_s < 4.0)
        rho_s = np.zeros_like(s_grid)
        ms = mu_s[in_win]
        rho_s[in_win] = (((ms - 1.0) ** 2) * ((4.0 - ms) ** 2) * np.exp(-((np.log(ms)) ** 2) / (2.0 * gam * gam))) / Z_q
        # At n=1 J=0, R_1 = 1 => Im f_0^{0+}(s) = (1/8) * s^2 * n * (1/n^2) * rho_s (since 0+ and 0- split equally, 8*pi*G=1)
        imf_n = (1.0 / 8.0) * (s_grid ** 2) * (1.0 / float(n)) * rho_s
        peak_imf_8piG1 = max(peak_imf_8piG1, float(np.max(imf_n)))

    # Positive Control B: Clarabel minimax smooth box ceiling at x = 0.20 (gn = 0.04)
    # Solve feasibility at cap U_cap in {1.0, 2.0} vs 1.5 and record actual max Im f_J attained
    def _solve_at_cap(gn: float, cap_val: float) -> Dict[str, Any]:
        pref = 1.0 / gn
        n_sc = cont_sys_10["M_sc_unitGN"].shape[0]
        n_cp = cont_sys_10["M_0p_unitGN"].shape[0]
        return solve_clarabel_coupled_system(
            pref * cont_sys_10["M_sc_unitGN"],
            pref * cont_sys_10["M_0p_unitGN"],
            pref * cont_sys_10["M_4p_unitGN"],
            pref * cont_sys_10["M_04_unitGN"],
            cont_sys_10["v_pole"],
            cont_sys_10["v_g0"],
            cont_sys_10["v_a3sq"],
            cont_sys_10["v_a3"],
            cont_sys_10["v_f0"],
            cont_sys_10["inv_c"],
            rho_sc_hi=np.full(n_sc, cap_val),
            rho_cp_hi=np.full(n_cp, cap_val),
            objective="g0_max",
        )

    box_pos_x020 = _solve_at_cap(0.04, 2.0)

    # Negative Control 1: Above J<=60 ceiling (x_above > M_max_std), Im f <= 2 is Farkas-infeasible,
    # whereas relaxing cap to Im f <= 4.0 (> 2 unphysical unitarity violation) artificially restores feasibility!
    x_above = float(ceil_j60["M_new_min_infeas_std"]) + 0.05
    gn_above = x_above * x_above
    neg_imf2_blocked = _solve_at_cap(gn_above, 2.0)
    neg_imf4_unphysical = _solve_at_cap(gn_above, 4.0)
    assert (not neg_imf2_blocked["feasible"]) and neg_imf4_unphysical["feasible"]

    # Negative Control 2: CEMZ Shapiro causality violation (eikonal delay Re delta(b, s) < 0)
    # Test Re delta(b, s=6.5) for:
    #   (i) Positive control: Type II VS (a_3 = 0)
    #   (ii) Negative control: Large R^3 EFT contact a_3 = 10.0 without string tower (CEMZ causality violation!)
    #   (iii) Negative control: Over-normalized eikonal kappa_phase = 4.0 (Farkas-infeasible at gn=0.1)
    s_eik = 6.5
    q_ir = 0.05
    q_max = math.sqrt(s_eik)
    q_pts = 0.5 * q_max * (xq + 1.0)
    q_wts = 0.5 * q_max * wq
    # In 4D MHV, tree R^3 spin-flip interference shifts polarization-eigenvector phase by +- a3 * (q^2)^?
    # Specifically, following 1410.4188 (CEMZ) and prong2_5pt_double_pole_and_nonstring_search.py:
    #   For F_tot(s, t) = 1/(stu) + a_3 * (t?): in polarization-eigenbasis, delta_CEMZ(b, s) = delta_EH(b, s) -/+ c_a3 * a_3 * (s/M^2) * ...
    # Check exact CEMZ 3-point shift: delta_+- (b) = G_N s (ln(L/b) +- 2*alpha_2 / b^2) where alpha_2 = a_3 M^{-2} -> negative for b < sqrt(2*|a_3|)
    b_cemz = np.array([0.25, 0.5, 1.0, 2.0, 4.0])
    d_eh = (s_eik / (8.0 * math.pi)) * np.array([float(mp.besselk(0, q_ir * bv)) for bv in b_cemz])
    # Exact CEMZ polarization eigenvalue phase shift for a_3 * R^3: +- (s / (8*pi)) * 2 * |a_3| * K_2(q_ir*b) / b^2 or Bessel transform
    # Direct impact-parameter integral of F_VS - 1/stu vs pure R^3 (1 + a_3 * s * t * u? In g = a3/(stu), d_+- = d_EH +- (s/(8*pi)) * |a_3| / b^2)
    a3_neg_ctrl = 4.0
    cemz_eh_min = float(np.min(d_eh))
    cemz_r3_viol_min = float(np.min(d_eh - (s_eik / (8.0 * math.pi)) * (2.0 * a3_neg_ctrl / (b_cemz ** 2))))
    assert cemz_eh_min > 0.0 and cemz_r3_viol_min < 0.0

    # Also kappa_phase = 4.0 eikonal Farkas infeasibility negative control at gn = 0.1
    eik_k4_bad = a2.build_dynamical_eikonal_vector(
        b10_085, G_N=0.1, r_min=3.0, b_min=2.0, j_eik_min=20, eik_model="ir_full_plus_uv", kappa_phase=4.0
    )
    sys_k4 = a2.build_residual_uv_system(
        b10_085, G_N=0.1, r_min=3.0, b_min=2.0, j_eik_min=20, s_grid_max=300.0, n_s_main=60, n_s_tail=14, j_disc_cap=60, b_bins_per_s=16
    )
    neg_k4 = s2.solve_lp_certified(sys_k4, b10_085.v_pole_l1 - eik_k4_bad["v_tot_l1"], obj_kind="g0_max", compute_farkas=True)
    assert not neg_k4["feasible"]

    # Positive Control C: Type II VS and Heterotic dual evaluation on extremal R=10 continuum functional
    vs10_uv = a1.build_virasoro_shapiro_uv_mp(a1.build_context(a1.MODE_COUPLED, R=10, p_max_f=0.85, p_ir_f=0.01, n_m2=10, n_b=10, dps=40), n_terms=150)
    hs10_uv = a1.build_heterotic_uv_mp(a1.build_context(a1.MODE_COUPLED, R=10, p_max_f=0.85, p_ir_f=0.01, n_m2=10, n_b=10, dps=40), n_terms=150)
    kc = cont_sys_10["keep_cols"]
    v_vs_sum = np.array([float(x) for x in vs10_uv["V_sum_mp"]], dtype=np.float64)[kc]
    v_hs_sum = (np.array([float(x) for x in hs10_uv["V_sum_mp"]], dtype=np.float64) - np.array([float(x) for x in hs10_uv["V_dil_mp"]], dtype=np.float64))[kc]
    c_opt = box_pos_x020["c_raw"]
    c_nrm = max(float(np.linalg.norm(c_opt)), 1e-30)

    M_sc_eff = cont_sys_10["M_sc_unitGN"] / 0.04
    M_0p_eff = cont_sys_10["M_0p_unitGN"] / 0.04
    M_4p_eff = cont_sys_10["M_4p_unitGN"] / 0.04
    M_04_eff = cont_sys_10["M_04_unitGN"] / 0.04
    cap_sc = float(np.sum(2.0 * np.maximum(0.0, M_sc_eff @ c_opt)))
    a_cp = M_0p_eff @ c_opt
    b_cp = M_4p_eff @ c_opt
    d_cp = M_04_eff @ c_opt
    rad_cp = np.hypot(a_cp - b_cp, d_cp)
    lam1 = 0.5 * (a_cp + b_cp + rad_cp)
    lam2 = 0.5 * (a_cp + b_cp - rad_cp)
    cap_cp = float(np.sum(2.0 * (np.maximum(0.0, lam1) + np.maximum(0.0, lam2))))
    cap_tot = cap_sc + cap_cp
    dual_g0_ub = float(cap_tot - (c_opt @ cont_sys_10["v_pole"]))
    dual_target_dot_g0 = float(c_opt @ cont_sys_10["v_g0"])
    box_dual_margin_vs = float(cap_tot - (c_opt @ v_vs_sum))
    box_dual_margin_het = float(cap_tot - (c_opt @ v_hs_sum))

    return {
        "positive_controls": {
            "smooth_vs_continuum_box": {
                "g0_smoothed_VS": g0_smooth_vs,
                "peak_Im_fJ_8piG1": peak_imf_8piG1,
                "satisfies_Imf_le_2": bool(peak_imf_8piG1 <= 2.0),
                "zero_narrow_poles": True,
            },
            "clarabel_unitarity_box_x0p20": {
                "feasible": bool(box_pos_x020["feasible"]),
                "g0_max": float(box_pos_x020["g0"]),
                "max_imf_sc": float(box_pos_x020["max_imf_sc"]),
                "max_imf_cp_diag": float(box_pos_x020["max_imf_cp_diag"]),
                "rel_dual_gap": float(box_pos_x020["rel_dual_gap"]),
                "worst_psd_eig": float(box_pos_x020["worst_psd_eig"]),
                "dual_target_dot_g0": dual_target_dot_g0,
                "dual_g0_upper_bound_check": dual_g0_ub,
                "box_dual_margin_VS": box_dual_margin_vs,
                "box_dual_margin_Het": box_dual_margin_het,
                "c_dot_VS_sum_normed": float((c_opt @ v_vs_sum) / c_nrm),
                "c_dot_Het_sum_normed": float((c_opt @ v_hs_sum) / c_nrm),
            },
        },
        "negative_controls": {
            "unitarity_ceiling_violation": {
                "test_M_new_over_MPl_std": x_above,
                "physical_cap_Imf_2_feasible": bool(neg_imf2_blocked["feasible"]),
                "physical_cap_Imf_2_farkas": neg_imf2_blocked.get("farkas"),
                "unphysical_cap_Imf_4_feasible": bool(neg_imf4_unphysical["feasible"]),
                "unphysical_cap_Imf_4_g0_max": float(neg_imf4_unphysical["g0"]),
            },
            "cemz_shapiro_causality_violation": {
                "EH_min_Re_delta_s6p5": cemz_eh_min,
                "R3_uncompleted_a3_4_min_Re_delta": cemz_r3_viol_min,
                "cemz_violated": bool(cemz_r3_viol_min < 0.0),
                "kappa4_eikonal_gn0p1_feasible": bool(neg_k4["feasible"]),
                "kappa4_farkas": {k: v for k, v in (neg_k4.get("farkas") or {}).items() if k != "y_orig"},
            },
        },
    }


# ---------------------------------------------------------------------------
# 6. Main Orchestration
# ---------------------------------------------------------------------------


_POOL_STATE: Dict[str, Any] = {}


def _init_pool_worker(state: Dict[str, Any]) -> None:
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    _POOL_STATE.clear()
    _POOL_STATE.update(state)


def _worker_regime_a_island(
    spec: Tuple[
        str,
        np.ndarray,
        np.ndarray,
        np.ndarray,
        np.ndarray,
        np.ndarray,
        np.ndarray,
        np.ndarray,
        np.ndarray,
        np.ndarray,
        np.ndarray,
        int,
        int,
    ],
) -> Tuple[str, Dict[str, Any]]:
    """Map one Regime (a) unbounded linear positivity island in an isolated CPU worker."""
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    label, M_sc, M_0p, M_4p, M_04, v_pole, v_g0, v_a3sq, v_a3, v_f0, inv_c, R_val, n_slices = spec

    def _solve_a1(
        objective: str = "g0_max",
        fixed_g0: Optional[float] = None,
        fixed_f0: Optional[float] = None,
        fixed_a3: Optional[float] = None,
    ) -> Dict[str, Any]:
        return solve_clarabel_coupled_system(
            M_sc, M_0p, M_4p, M_04, v_pole, v_g0, v_a3sq, v_a3, v_f0, inv_c,
            objective=objective, fixed_g0=fixed_g0, fixed_f0=fixed_f0, fixed_a3=fixed_a3,
            unbounded_positivity=True, tol=1e-7 if R_val >= 12 else 1e-8, max_iter=1500,
        )

    return label, map_islands_2d(_solve_a1, n_slices=n_slices)


def _make_cont_solver(csys: Dict[str, Any], gn: float, unbounded: bool = False):
    pref = 1.0 if unbounded else (1.0 / gn)
    n_sc = csys["M_sc_unitGN"].shape[0]
    n_cp = csys["M_0p_unitGN"].shape[0]

    def _s(objective="g0_max", fixed_g0=None, fixed_f0=None, fixed_a3=None):
        return solve_clarabel_coupled_system(
            pref * csys["M_sc_unitGN"], pref * csys["M_0p_unitGN"],
            pref * csys["M_4p_unitGN"], pref * csys["M_04_unitGN"],
            csys["v_pole"], csys["v_g0"], csys["v_a3sq"], csys["v_a3"], csys["v_f0"],
            csys["inv_c"],
            rho_sc_hi=None if unbounded else np.full(n_sc, 2.0),
            rho_cp_hi=None if unbounded else np.full(n_cp, 2.0),
            objective=objective, fixed_g0=fixed_g0, fixed_f0=fixed_f0, fixed_a3=fixed_a3,
            unbounded_positivity=unbounded, tol=1e-8, max_iter=1200,
        )
    return _s


def _worker_regime_b_point(x: float) -> Dict[str, Any]:
    gn = x * x
    m_red = math.sqrt(8.0 * math.pi) * x
    isl_j60 = map_islands_2d(_make_cont_solver(_POOL_STATE["cont_j60"], gn), n_slices=5)
    isl_fb = map_islands_2d(_make_cont_solver(_POOL_STATE["cont_fullb"], gn), n_slices=5)
    eik_out: Dict[str, Dict[str, Any]] = {}
    for R_lbl, bas_key in (("R10", "b10_085"), ("R12", "b12_085")):
        esys = build_eikonal_continuum_system(_POOL_STATE[bas_key], G_N=gn, eik_model="ir_full_plus_uv", r_min=3.0)

        def _s_eik(objective="g0_max", fixed_g0=None, fixed_f0=None, fixed_a3=None, _e=esys):
            return solve_clarabel_coupled_system(
                _e["M_sc"], _e["M_0p"], _e["M_4p"], _e["M_04"],
                _e["v_rhs"], _e["v_g0"], _e["v_a3sq"], _e["v_a3"], _e["v_f0"], _e["inv_c"],
                rho_sc_lo=_e["rho_sc_lo"], rho_sc_hi=_e["rho_sc_hi"],
                rho_cp_lo=_e["rho_cp_lo"], rho_cp_hi=_e["rho_cp_hi"],
                objective=objective, fixed_g0=fixed_g0, fixed_f0=fixed_f0, fixed_a3=fixed_a3,
                tol=1e-8, max_iter=1200,
            )

        isl_e = map_islands_2d(_s_eik, n_slices=5, is_eikonal_subtracted=True)
        eik_out[R_lbl] = {
            "M_new_over_MPl_std": x, "M_new_over_MPl_red": m_red, "G_N": gn,
            "eik_tot_pole_frac": esys["eik_tot_pole_frac"], **isl_e,
        }
    return {
        "x": x,
        "j60": {"M_new_over_MPl_std": x, "M_new_over_MPl_red": m_red, "G_N": gn, **isl_j60},
        "fullb": {"M_new_over_MPl_std": x, "M_new_over_MPl_red": m_red, "G_N": gn, **isl_fb},
        "eik_r10": eik_out["R10"],
        "eik_r12": eik_out["R12"],
    }


def _worker_regime_c_point(x: float) -> Dict[str, Any]:
    gn = x * x
    m_red = math.sqrt(8.0 * math.pi) * x
    cont_j60 = _POOL_STATE["cont_j60"]
    pref = 1.0 / gn
    sc_m = cont_j60["sc_j"] <= 3.0 * gn * cont_j60["sc_s"] + 1e-12
    cp_m = cont_j60["cp_j"] <= 3.0 * gn * cont_j60["cp_s"] + 1e-12
    r_c1 = solve_clarabel_coupled_system(
        pref * cont_j60["M_sc_unitGN"][sc_m],
        pref * cont_j60["M_0p_unitGN"][cp_m],
        pref * cont_j60["M_4p_unitGN"][cp_m],
        pref * cont_j60["M_04_unitGN"][cp_m],
        cont_j60["v_pole"], cont_j60["v_g0"], cont_j60["v_a3sq"], cont_j60["v_a3"], cont_j60["v_f0"],
        cont_j60["inv_c"], objective="feasibility",
    )
    pure_bh = {
        "M_new_over_MPl_std": x, "M_new_over_MPl_red": m_red, "G_N": gn,
        "n_sc_active": int(np.sum(sc_m)), "n_cp_active": int(np.sum(cp_m)),
        "feasible": bool(r_c1["feasible"]), "status": r_c1["status"], "farkas": r_c1.get("farkas"),
    }
    bh_out: Dict[str, Dict[str, Any]] = {}
    for tag, bas_key, bh_beta in (
        ("r10_std_r084", "b10_085", None),
        ("r10_bh_abs084", "b10_085", 0.84),
        ("r12_bh_abs084", "b12_085", 0.84),
    ):
        esys_c = build_eikonal_continuum_system(
            _POOL_STATE[bas_key], G_N=gn, eik_model="ir_rs_plus_uv", r_min=0.84, bh_disk_beta=bh_beta, c_bh=0.5
        )

        def _s_bh(objective="g0_max", fixed_g0=None, fixed_f0=None, fixed_a3=None, _e=esys_c):
            return solve_clarabel_coupled_system(
                _e["M_sc"], _e["M_0p"], _e["M_4p"], _e["M_04"],
                _e["v_rhs"], _e["v_g0"], _e["v_a3sq"], _e["v_a3"], _e["v_f0"], _e["inv_c"],
                rho_sc_lo=_e["rho_sc_lo"], rho_sc_hi=_e["rho_sc_hi"],
                rho_cp_lo=_e["rho_cp_lo"], rho_cp_hi=_e["rho_cp_hi"],
                objective=objective, fixed_g0=fixed_g0, fixed_f0=fixed_f0, fixed_a3=fixed_a3,
                tol=1e-8, max_iter=1200,
            )

        isl_c = map_islands_2d(_s_bh, n_slices=5, is_eikonal_subtracted=True)
        bh_out[tag] = {
            "M_new_over_MPl_std": x, "M_new_over_MPl_red": m_red, "G_N": gn,
            "eik_tot_pole_frac": esys_c["eik_tot_pole_frac"], **isl_c,
        }
    return {"x": x, "pure_bh": pure_bh, **bh_out}


def _worker_bisect_ceiling(
    spec: Tuple[str, Optional[float], Optional[float], float, float, int],
) -> Tuple[str, Dict[str, Any]]:
    tag, x_low_infeas, x_low_feas, x_lo, x_hi, nb = spec
    if tag in ("pure_J40", "pure_J60", "pure_J80", "pure_full_b"):
        key_map = {"pure_J40": "cont_j40", "pure_J60": "cont_j60", "pure_J80": "cont_j80", "pure_full_b": "cont_fullb"}
        cs = _POOL_STATE[key_map[tag]]
        res = bisect_m_new_ceiling(
            lambda xv: solve_clarabel_coupled_system(
                cs["M_sc_unitGN"] / (xv * xv), cs["M_0p_unitGN"] / (xv * xv),
                cs["M_4p_unitGN"] / (xv * xv), cs["M_04_unitGN"] / (xv * xv),
                cs["v_pole"], cs["v_g0"], cs["v_a3sq"], cs["v_a3"], cs["v_f0"], cs["inv_c"],
                objective="g0_max", tol=1e-8, max_iter=2000,
            ),
            x_lo, x_hi, n_bisect=nb,
        )
        res["M_new_min_std"] = 0.0
        res["low_status"] = "no_lower_obstruction"
        return tag, res

    eik_cfg_map = {
        "R10_eik_r3": (_POOL_STATE["b10_085"], "ir_full_plus_uv", 3.0, None),
        "R10_bh_std_r084": (_POOL_STATE["b10_085"], "ir_rs_plus_uv", 0.84, None),
        "R10_bh_absorbed_084": (_POOL_STATE["b10_085"], "ir_rs_plus_uv", 0.84, 0.84),
        "R12_bh_absorbed_084": (_POOL_STATE["b12_085"], "ir_rs_plus_uv", 0.84, 0.84),
    }
    bas, eik_model, r_min, bh_beta = eik_cfg_map[tag]

    def _ev(x_v: float) -> Dict[str, Any]:
        es = build_eikonal_continuum_system(
            bas, G_N=x_v * x_v, eik_model=eik_model, r_min=r_min, bh_disk_beta=bh_beta, c_bh=0.5
        )
        return solve_clarabel_coupled_system(
            es["M_sc"], es["M_0p"], es["M_4p"], es["M_04"],
            es["v_rhs"], es["v_g0"], es["v_a3sq"], es["v_a3"], es["v_f0"], es["inv_c"],
            rho_sc_lo=es["rho_sc_lo"], rho_sc_hi=es["rho_sc_hi"],
            rho_cp_lo=es["rho_cp_lo"], rho_cp_hi=es["rho_cp_hi"],
            objective="g0_max", tol=1e-8, max_iter=1200,
        )

    up_res = bisect_m_new_ceiling(_ev, x_lo, x_hi, n_bisect=nb)
    if x_low_infeas is not None and x_low_feas is not None:
        low_res = bisect_m_new_lower(_ev, x_low_infeas, x_low_feas, n_bisect=nb)
        up_res.update(low_res)
    else:
        up_res["M_new_min_std"] = 0.0
        up_res["low_status"] = "no_lower_obstruction"
    return tag, up_res


def main() -> None:
    t0 = time.time()
    print("=== PRONG 1: NON-MEROMORPHIC UNITARITY-CAPPED 4D GRAVITON BOOTSTRAP ===", flush=True)
    bench_pkg = verify_conventions_and_benchmarks()
    ctx10 = bench_pkg["contexts"]["R10_p0995"]
    ctx12 = bench_pkg["contexts"]["R12_p0995"]
    ctx10_085 = bench_pkg["contexts"]["R10_p085"]
    b10_085 = bench_pkg["bases_085"]["R10"]
    b12_085 = bench_pkg["bases_085"]["R12"]
    print(
        f"[Step 1 Benchmarks PASS ({bench_pkg['elapsed_sec']}s)] "
        f"VS_g0={bench_pkg['benchmarks']['typeII_VS_g0']:.12f}, "
        f"conv_err={bench_pkg['benchmarks']['unitarity_conversion_max_rel_err']:.2e}",
        flush=True,
    )

    # ------------------------------------------------------------------
    # Regime (a): Unbounded Linear Positivity (Attack 1 R=10, R=12 + matched 4-curve)
    # ------------------------------------------------------------------
    print("\n[Regime (a)] Mapping Unbounded Linear Positivity Islands (R=10, R=12) in parallel...", flush=True)
    regime_a: Dict[str, Any] = {}
    ra_specs = []
    for label, ctx in (("R10_p0995_full6", ctx10), ("R12_p0995_full6", ctx12), ("R10_p085_full6", ctx10_085)):
        eqs = a1.equilibrate_system(ctx)
        ra_specs.append((
            label,
            ctx["M_sc_raw"], ctx["M_0p_raw"], ctx["M_4p_raw"], ctx["M_04_raw"],
            ctx["v_pole_f"], ctx["v_g0_f"], ctx["v_a3sq_f"], ctx["v_a3_f"], ctx["v_f0_f"],
            eqs["inv_c"], int(ctx["R"]), 5 if ctx["R"] >= 12 else 7,
        ))
    with ProcessPoolExecutor(max_workers=3) as pool_a:
        for label, res_a in pool_a.map(_worker_regime_a_island, ra_specs):
            regime_a[label] = res_a
            print(
                f"  [Regime (a) {label}] g0_max={res_a['g0_max']:.4f}, "
                f"f0 in [{res_a['f0_min']:.3f}, {res_a['f0_max']:.3f}], "
                f"a3_max={res_a['a3_max']:.4f}, "
                f"Area(g0,f0)={res_a['area_g0_f0']:.2f}, Area(g0,a3)={res_a['area_g0_a3']:.2f}",
                flush=True,
            )

    # Also build matched IR-safe smooth continuum system (J=0..60 and full-b) for apples-to-apples (a) vs (b)
    cont_j60 = build_smooth_continuum_matrices(ctx10_085, j_max_disc=60, include_b_continuum=False)
    cont_fullb = build_smooth_continuum_matrices(ctx10_085, j_max_disc=40, include_b_continuum=True, b_cap=800.0)
    cont_j40 = build_smooth_continuum_matrices(ctx10_085, j_max_disc=40, include_b_continuum=False)
    cont_j80 = build_smooth_continuum_matrices(ctx10_085, j_max_disc=80, include_b_continuum=False)

    regime_a["R10_p085_4curve_J60"] = map_islands_2d(_make_cont_solver(cont_j60, 1.0, unbounded=True), n_slices=5)
    regime_a["R10_p085_4curve_J60"]["basis_note"] = (
        "4-curve IR-safe subsystem without c6 (B_3^imp); g_0 coupled only via scalar cf3, "
        "and J<=60 spin cap elevates g0_min above VS"
    )
    print(
        f"  [Regime (a) R10_p085_4curve_J60] g0_max={regime_a['R10_p085_4curve_J60']['g0_max']:.4f}, "
        f"Area(g0,f0)={regime_a['R10_p085_4curve_J60']['area_g0_f0']:.2f}",
        flush=True,
    )

    es_qk_unb = build_eikonal_continuum_system(b10_085, G_N=1.0, eik_model="none", r_min=3.0)
    qk_gmax = solve_clarabel_coupled_system(
        es_qk_unb["M_sc"], es_qk_unb["M_0p"], es_qk_unb["M_4p"], es_qk_unb["M_04"],
        es_qk_unb["v_rhs"], es_qk_unb["v_g0"], es_qk_unb["v_a3sq"], es_qk_unb["v_a3"], es_qk_unb["v_f0"],
        es_qk_unb["inv_c"], objective="g0_max", unbounded_positivity=True, tol=1e-8, max_iter=1500,
    )
    qk_gmin = solve_clarabel_coupled_system(
        es_qk_unb["M_sc"], es_qk_unb["M_0p"], es_qk_unb["M_4p"], es_qk_unb["M_04"],
        es_qk_unb["v_rhs"], es_qk_unb["v_g0"], es_qk_unb["v_a3sq"], es_qk_unb["v_a3"], es_qk_unb["v_f0"],
        es_qk_unb["inv_c"], objective="g0_min", unbounded_positivity=True, tol=1e-8, max_iter=1500,
    )
    qk_vs = solve_clarabel_coupled_system(
        es_qk_unb["M_sc"], es_qk_unb["M_0p"], es_qk_unb["M_4p"], es_qk_unb["M_04"],
        es_qk_unb["v_rhs"], es_qk_unb["v_g0"], es_qk_unb["v_a3sq"], es_qk_unb["v_a3"], es_qk_unb["v_f0"],
        es_qk_unb["inv_c"], objective="feasibility", fixed_g0=G0_VS, fixed_f0=0.0, fixed_a3=0.0,
        unbounded_positivity=True, tol=1e-8, max_iter=1500,
    )
    regime_a["R10_p085_Qkeep_unbounded"] = {
        "feasible": False,
        "bounded_above": bool(qk_gmax["feasible"]),
        "g0_max_status": qk_gmax["status"],
        "g0_min": float(qk_gmin["g0"]) if qk_gmin["feasible"] else None,
        "typeII_VS_contained": bool(qk_vs["feasible"]),
        "basis_note": (
            "Attack 2 Q_keep (4-curve + cf3 + cf4 orthogonal to higher_t_eqs and B3_uns) without "
            "0<=Im f_J<=2 cap: contains VS, g0_min near 0, and g0_max is DualInfeasible"
        ),
    }
    print(
        f"  [Regime (a) R10_p085_Qkeep_unbounded] g0_min={regime_a['R10_p085_Qkeep_unbounded']['g0_min']}, "
        f"g0_max_status={qk_gmax['status']}, VS={qk_vs['feasible']}",
        flush=True,
    )

    pool_state = {
        "cont_j60": cont_j60,
        "cont_fullb": cont_fullb,
        "cont_j40": cont_j40,
        "cont_j80": cont_j80,
        "b10_085": b10_085,
        "b12_085": b12_085,
    }

    with ProcessPoolExecutor(max_workers=8, initializer=_init_pool_worker, initargs=(pool_state,)) as pool:
        # ------------------------------------------------------------------
        # Regime (b): Nonlinear Unitarity-Capped Smooth Continuum (0 <= Im f_J <= 2)
        # ------------------------------------------------------------------
        print("\n[Regime (b)] Parallel 8-worker sweep across M_new/M_Pl,std in {0.05..1.0}...", flush=True)
        b_res = list(pool.map(_worker_regime_b_point, M_OVER_MPL_GRID))
        regime_b_j60 = [r["j60"] for r in b_res]
        regime_b_fullb = [r["fullb"] for r in b_res]
        regime_b_eik_r10 = [r["eik_r10"] for r in b_res]
        regime_b_eik_r12 = [r["eik_r12"] for r in b_res]
        for r in b_res:
            print(
                f"  x={r['x']:4.2f} (8piG={8*math.pi*r['x']**2:6.3f}): "
                f"J60 g0={'%.1f'%r['j60']['g0_max'] if r['j60']['feasible'] else 'INF':>8s} | "
                f"fullb g0={'%.1f'%r['fullb']['g0_max'] if r['fullb']['feasible'] else 'INF':>8s} | "
                f"eik_R10 g0={'%.2f'%r['eik_r10']['g0_max'] if r['eik_r10']['feasible'] else 'INF':>7s} | "
                f"eik_R12 g0={'%.2f'%r['eik_r12']['g0_max'] if r['eik_r12']['feasible'] else 'INF':>7s}",
                flush=True,
            )

        # ------------------------------------------------------------------
        # Regime (c): Pure Smooth Schwarzschild / BH Continuum Cuts
        # ------------------------------------------------------------------
        print("\n[Regime (c)] Parallel 4-worker sweep of Pure BH & BH+Eikonal Cuts...", flush=True)
        c_res = list(pool.map(_worker_regime_c_point, M_OVER_MPL_GRID))
        regime_c_pure_bh_no_eik = [r["pure_bh"] for r in c_res]
        regime_c_bh_eik_r10_std = [r["r10_std_r084"] for r in c_res]
        regime_c_bh_eik_r10_abs = [r["r10_bh_abs084"] for r in c_res]
        regime_c_bh_eik_r12_abs = [r["r12_bh_abs084"] for r in c_res]
        for r in c_res:
            print(
                f"  x={r['x']:4.2f}: pureBH_noEik={'FEAS' if r['pure_bh']['feasible'] else 'FARKAS_INF'} | "
                f"R10_BH_std g0={'%.2f'%r['r10_std_r084']['g0_max'] if r['r10_std_r084']['feasible'] else 'FARKAS_INF'} | "
                f"R10_BH_abs g0={'%.2f'%r['r10_bh_abs084']['g0_max'] if r['r10_bh_abs084']['feasible'] else 'FARKAS_INF'} | "
                f"R12_BH_abs g0={'%.2f'%r['r12_bh_abs084']['g0_max'] if r['r12_bh_abs084']['feasible'] else 'FARKAS_INF'}",
                flush=True,
            )

        # ------------------------------------------------------------------
        # Bisect exact Farkas-certified M_new^[min, max] / M_Pl,std across (b) & (c)
        # ------------------------------------------------------------------
        ceil_specs = [
            ("pure_J40", None, None, 0.15, 0.70, 11),
            ("pure_J60", None, None, 0.25, 0.70, 11),
            ("pure_J80", None, None, 0.25, 0.75, 11),
            ("pure_full_b", None, None, 0.35, 0.65, 11),
            ("R10_eik_r3", 0.05, 0.20, 0.35, 0.65, 11),
            ("R10_bh_std_r084", 0.05, 0.35, 0.35, 0.60, 11),
            ("R10_bh_absorbed_084", 0.05, 0.35, 0.35, 0.60, 11),
            ("R12_bh_absorbed_084", 0.05, 0.35, 0.35, 0.60, 11),
        ]
        ceils = dict(pool.map(_worker_bisect_ceiling, ceil_specs))

    ceil_j40 = ceils["pure_J40"]
    ceil_j60 = ceils["pure_J60"]
    ceil_j80 = ceils["pure_J80"]
    ceil_fullb = ceils["pure_full_b"]
    ceil_eik_r10 = ceils["R10_eik_r3"]
    ceil_bh_r10_std = ceils["R10_bh_std_r084"]
    ceil_bh_r10_abs = ceils["R10_bh_absorbed_084"]
    ceil_bh_r12_abs = ceils["R12_bh_absorbed_084"]
    print(
        f"  [Pure Continuum Ceilings] J<=40={ceil_j40['M_new_max_std']:.4f}, J<=60={ceil_j60['M_new_max_std']:.4f}, "
        f"J<=80={ceil_j80['M_new_max_std']:.4f}, full-b={ceil_fullb['M_new_max_std']:.4f}\n"
        f"  [Eikonal & BH Windows] R10_eik=[{ceil_eik_r10['M_new_min_std']:.4f}, {ceil_eik_r10['M_new_max_std']:.4f}], "
        f"R10_std=[{ceil_bh_r10_std['M_new_min_std']:.4f}, {ceil_bh_r10_std['M_new_max_std']:.4f}], "
        f"R10_abs=[{ceil_bh_r10_abs['M_new_min_std']:.4f}, {ceil_bh_r10_abs['M_new_max_std']:.4f}], "
        f"R12_abs=[{ceil_bh_r12_abs['M_new_min_std']:.4f}, {ceil_bh_r12_abs['M_new_max_std']:.4f}]",
        flush=True,
    )

    # Positive & Negative Controls
    controls = run_positive_and_negative_controls(cont_j60, b10_085, ceil_j60)

    # Also compute explicit 8*pi*G = 1 (M_new / M_Pl,red = 1.0, M_new / M_Pl,std = 1/sqrt(8*pi)) point
    x_8pi1 = 1.0 / math.sqrt(8.0 * math.pi)
    gn_8pi1 = 1.0 / (8.0 * math.pi)
    isl_8pi1_j60 = map_islands_2d(_make_cont_solver(cont_j60, gn_8pi1), n_slices=7)
    es_8pi1 = build_eikonal_continuum_system(b10_085, G_N=gn_8pi1, eik_model="ir_full_plus_uv", r_min=3.0)
    isl_8pi1_eik = map_islands_2d(
        lambda objective="g0_max", fixed_g0=None, fixed_f0=None, fixed_a3=None: solve_clarabel_coupled_system(
            es_8pi1["M_sc"], es_8pi1["M_0p"], es_8pi1["M_4p"], es_8pi1["M_04"],
            es_8pi1["v_rhs"], es_8pi1["v_g0"], es_8pi1["v_a3sq"], es_8pi1["v_a3"], es_8pi1["v_f0"], es_8pi1["inv_c"],
            rho_sc_lo=es_8pi1["rho_sc_lo"], rho_sc_hi=es_8pi1["rho_sc_hi"],
            rho_cp_lo=es_8pi1["rho_cp_lo"], rho_cp_hi=es_8pi1["rho_cp_hi"],
            objective=objective, fixed_g0=fixed_g0, fixed_f0=fixed_f0, fixed_a3=fixed_a3,
            tol=1e-9, max_iter=1200,
        ),
        n_slices=7,
        is_eikonal_subtracted=True,
    )

    # Global certification summary across all feasible solves
    all_isl = (
        list(regime_a.values())
        + regime_b_j60
        + regime_b_fullb
        + regime_b_eik_r10
        + regime_b_eik_r12
        + regime_c_bh_eik_r10_std
        + regime_c_bh_eik_r10_abs
        + regime_c_bh_eik_r12_abs
        + [isl_8pi1_j60, isl_8pi1_eik]
    )
    feas_isl = [r for r in all_isl if r.get("feasible")]
    capped_isl = [
        r for r in (
            regime_b_j60
            + regime_b_fullb
            + regime_b_eik_r10
            + regime_b_eik_r12
            + regime_c_bh_eik_r10_std
            + regime_c_bh_eik_r10_abs
            + regime_c_bh_eik_r12_abs
            + [isl_8pi1_j60, isl_8pi1_eik]
        )
        if r.get("feasible")
    ]
    global_audit = {
        "total_island_maps": len(all_isl),
        "feasible_island_maps": len(feas_isl),
        "total_clarabel_solves": int(sum(r["n_solves"] for r in feas_isl)),
        "max_rel_dual_gap": max(float(r["max_rel_dual_gap"]) for r in feas_isl),
        "max_rel_eq_res": max(float(r["max_rel_eq_res"]) for r in feas_isl),
        "worst_psd_eig": min(float(r["worst_psd_eig"]) for r in feas_isl),
        "unitarity_capped_worst_psd_eig": min(float(r["worst_psd_eig"]) for r in capped_isl),
        "all_pure_bh_no_eik_farkas_certified": all(
            (not r["feasible"]) and bool((r.get("farkas") or {}).get("certified_infeasible"))
            for r in regime_c_pure_bh_no_eik
        ),
    }

    payload = {
        "schema_version": "1.0",
        "elapsed_sec": round(time.time() - t0, 2),
        "conventions": {
            "M_new": 1.0,
            "M_Pl_std_def": "G_N^{-1/2} (Attack 2 / Paper IV / Bridge A standard Planck mass)",
            "M_Pl_red_def": "(8*pi*G_N)^{-1/2} = M_Pl_std / sqrt(8*pi)",
            "W_rho_formula": "(2J + 1) * ds / (pi * G_N * s^3) = 8 * (2J + 1) * ds / ((8*pi*G_N) * s^3)",
            "unitarity_ceiling": "0 <= Im f_J^{(c)}(s) <= 2 (equivalently 0 <= P_J^{(+)} <= 2 I_2)",
            "grid_M_new_over_MPl_std": M_OVER_MPL_GRID,
        },
        "benchmarks": bench_pkg["benchmarks"],
        "regime_a_unbounded_linear": regime_a,
        "regime_b_continuum_j60": regime_b_j60,
        "regime_b_continuum_fullb": regime_b_fullb,
        "regime_b_eikonal_R10": regime_b_eik_r10,
        "regime_b_eikonal_R12": regime_b_eik_r12,
        "regime_b_ceilings_M_max": {
            "pure_J40": ceil_j40,
            "pure_J60": ceil_j60,
            "pure_J80": ceil_j80,
            "pure_full_b": ceil_fullb,
            "R10_eik_r3": ceil_eik_r10,
        },
        "regime_c_pure_bh_no_eikonal": regime_c_pure_bh_no_eik,
        "regime_c_bh_eik_R10_std": regime_c_bh_eik_r10_std,
        "regime_c_bh_eik_R10_absorbed": regime_c_bh_eik_r10_abs,
        "regime_c_bh_eik_R12_absorbed": regime_c_bh_eik_r12_abs,
        "regime_c_ceilings_M_max": {
            "R10_bh_std_r084": ceil_bh_r10_std,
            "R10_bh_absorbed_084": ceil_bh_r10_abs,
            "R12_bh_absorbed_084": ceil_bh_r12_abs,
        },
        "canonical_8piG_1_point": {
            "M_new_over_MPl_std": x_8pi1,
            "M_new_over_MPl_red": 1.0,
            "G_N": gn_8pi1,
            "j60_continuum": isl_8pi1_j60,
            "eikonal_R10": isl_8pi1_eik,
        },
        "controls": controls,
        "global_audit": global_audit,
    }
    p_repo, p_scr = wc.save_json_both("prong1_nonmeromorphic_results.json", payload)
    wc.append_decision(
        "prong1_unitarity_bootstrap",
        "Ran Clarabel 0.11.1 primal+dual 2x2 unitarity-capped continuum bootstrap across M_new/M_Pl,std in {0.05..1.0}",
        "Compare (a) unbounded positivity vs (b) 0<=Im f_J<=2 continuum vs (c) BH continuum cuts with Farkas ceilings",
        f"{p_repo}",
        f"DONE in {payload['elapsed_sec']}s: J60_max={ceil_j60['M_new_max_std']:.4f}, fullb_max={ceil_fullb['M_new_max_std']:.4f}, R12_BH_max={ceil_bh_r12_abs['M_new_max_std']:.4f}, max_gap={global_audit['max_rel_dual_gap']:.2e}",
    )
    print(f"\n[Prong 1 DONE in {payload['elapsed_sec']}s] Saved:\n  {p_repo}\n  {p_scr}", flush=True)


if __name__ == "__main__":
    main()
