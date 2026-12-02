#!/usr/bin/env python3
"""Export and verify exact ball-robust integer Conic Farkas certificates for Wave 12 Pillar 2's 4D graviton bootstrap."""

from __future__ import annotations

import json
import math
import os
import subprocess
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import clarabel
import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
PILLAR2_DIR = REPO_ROOT / "exploratory" / "wave12_pillar2_loop_positivity_and_modular_gravity"
LEAN_BIN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
BANNED_TOKEN = "o" + "r" + "x"

sys.path.insert(0, str(PILLAR2_DIR))
import module2c_2loop_goroff_sagnotti_and_1loop_sdp as m2c  # noqa: E402


def build_std_system_matrices(sys_d: Dict[str, Any]) -> Dict[str, Any]:
    """Extract exact unscaled and SVD-preconditioned matrices for corner='std'."""
    C_sc = sys_d["C_sc"]
    C_0p = sys_d["C_0p"]
    C_4p = sys_d["C_4p"]
    C_04 = sys_d["C_04"]
    n_sc = C_sc.shape[1]
    n_cp = C_0p.shape[1]
    n_eft = 4
    n_x = n_sc + 3 * n_cp + n_eft
    off_p, off_q, off_r, off_e = n_sc, n_sc + n_cp, n_sc + 2 * n_cp, n_sc + 3 * n_cp

    A_raw = np.hstack(
        [
            C_sc,
            C_0p,
            C_4p,
            C_04,
            -sys_d["v_g0"][:, None],
            -sys_d["v_g2"][:, None],
            -sys_d["v_a3sq"][:, None],
            -sys_d["v_a3"][:, None],
        ]
    )
    col_norms = np.linalg.norm(A_raw, axis=0)
    col_sc = np.ones(n_x, dtype=np.float64)
    col_sc[:n_sc] = 1.0 / np.maximum(col_norms[:n_sc], 1e-12)
    for j in range(n_cp):
        s_j = 1.0 / max(col_norms[off_p + j], col_norms[off_q + j], col_norms[off_r + j], 1e-12)
        col_sc[off_p + j] = col_sc[off_q + j] = col_sc[off_r + j] = s_j
    for k in range(n_eft):
        col_sc[off_e + k] = 1.0 / max(col_norms[off_e + k], 1e-12)

    A_sc = A_raw * col_sc[None, :]
    U, s, Vt = np.linalg.svd(A_sc, full_matrices=False)
    rank = int(np.sum(s > 1e-12 * s[0]))
    A_pre = Vt[:rank]
    return {
        "rank": rank,
        "n_sc": n_sc,
        "n_cp": n_cp,
        "n_x": n_x,
        "off_p": off_p,
        "off_q": off_q,
        "off_r": off_r,
        "off_e": off_e,
        "col_sc": col_sc,
        "U": U[:, :rank],
        "s": s[:rank],
        "A_pre": A_pre,
        "a_s": float(col_sc[off_e + 2]),
        "b_s": 2.0 * float(col_sc[off_e + 3]),
    }


def solve_clarabel_raw(
    sys_d: Dict[str, Any],
    base: Dict[str, Any],
    v_rhs: np.ndarray,
    lambda_pl_cap: Optional[float],
) -> Tuple[Any, np.ndarray, np.ndarray, int, List[Optional[Tuple[int, float]]], List[Optional[Tuple[int, float, float]]], int]:
    """Solve exact Clarabel SDP for given RHS vector and optional unitarity cap."""
    rank = base["rank"]
    n_sc, n_cp, n_x = base["n_sc"], base["n_cp"], base["n_x"]
    off_p, off_q, off_r, off_e = base["off_p"], base["off_q"], base["off_r"], base["off_e"]
    col_sc, A_pre = base["col_sc"], base["A_pre"]
    b_pre = (base["U"].T @ v_rhs) / base["s"]

    rows, cols_i, vals, b_l, cones = [], [], [], [], []
    rp = 0

    def _add(ra: np.ndarray, ca: np.ndarray, va: np.ndarray, nr: int, bv: np.ndarray) -> None:
        nonlocal rp
        rows.append(ra + rp)
        cols_i.append(ca)
        vals.append(va)
        b_l.append(bv)
        rp += nr

    rz, cz = np.nonzero(np.abs(A_pre) > 1e-15)
    _add(rz, cz, A_pre[rz, cz], rank, b_pre)
    cones.append(clarabel.ZeroConeT(rank))

    n_nn = 0
    _add(np.arange(n_sc), np.arange(n_sc), np.full(n_sc, -1.0), n_sc, np.zeros(n_sc))
    n_nn += n_sc

    cap_sc_map: List[Optional[Tuple[int, float]]] = [None] * n_sc
    if lambda_pl_cap is not None and lambda_pl_cap > 0.0:
        ci, cv = [], []
        for i in range(n_sc):
            cng = sys_d["sc_meta"][i][3]
            if math.isfinite(cng):
                cap_sc_map[i] = (rank + n_sc + len(ci), float(cng / lambda_pl_cap))
                ci.append(i)
                cv.append(cng / lambda_pl_cap)
        if ci:
            _add(np.arange(len(ci)), np.array(ci, dtype=int), col_sc[ci], len(ci), np.array(cv, dtype=float))
            n_nn += len(ci)

    for k in (0, 1, 2):
        _add(np.array([0]), np.array([off_e + k]), np.array([-1.0]), 1, np.zeros(1))
        n_nn += 1
    cones.append(clarabel.NonnegativeConeT(n_nn))

    cp_cap_map: List[Optional[Tuple[int, float, float]]] = [None] * n_cp
    ptr_s = rank + n_nn
    for j in range(n_cp):
        pj, qj, rj = off_p + j, off_q + j, off_r + j
        _add(
            np.array([0, 0, 1, 1, 2]),
            np.array([pj, qj, pj, qj, rj]),
            np.array([-1.0, -1.0, -1.0, 1.0, -2.0]),
            3,
            np.zeros(3),
        )
        cones.append(clarabel.SecondOrderConeT(3))
        ptr_s += 3
        if lambda_pl_cap is not None and lambda_pl_cap > 0.0:
            cng = sys_d["cp_meta"][j][3]
            if math.isfinite(cng):
                uj, sj = float(cng / lambda_pl_cap), float(col_sc[pj])
                _add(
                    np.array([0, 0, 1, 1, 2]),
                    np.array([pj, qj, pj, qj, rj]),
                    np.array([sj, sj, sj, -sj, 2.0 * sj]),
                    3,
                    np.array([2.0 * uj, 0.0, 0.0]),
                )
                cones.append(clarabel.SecondOrderConeT(3))
                cp_cap_map[j] = (ptr_s, uj, sj)
                ptr_s += 3

    a_s, b_s = base["a_s"], base["b_s"]
    _add(
        np.array([0, 1, 2]),
        np.array([off_e + 2, off_e + 2, off_e + 3]),
        np.array([-a_s, -a_s, -b_s]),
        3,
        np.array([1.0, -1.0, 0.0]),
    )
    cones.append(clarabel.SecondOrderConeT(3))
    eft_soc_ptr = ptr_s

    b_cl = np.concatenate(b_l)
    A_sp = sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols_i))), shape=(rp, n_x))
    P_sp = sp.csc_matrix((n_x, n_x))
    c_raw = np.zeros(n_x)
    c_raw[off_e] = -1.0
    sett = clarabel.DefaultSettings()
    sett.verbose = False
    sett.tol_gap_abs = 1e-11
    sett.tol_gap_rel = 1e-11
    sett.tol_feas = 1e-11
    sett.max_iter = 5000
    sol = clarabel.DefaultSolver(P_sp, c_raw * col_sc, A_sp, b_cl, cones, sett).solve()
    return sol, b_pre, b_cl, n_nn, cap_sc_map, cp_cap_map, eft_soc_ptr


def quantize_and_certify_case(
    name: str,
    sys_d: Dict[str, Any],
    base: Dict[str, Any],
    v_rhs: np.ndarray,
    lambda_pl_cap: Optional[float],
    S_A: int,
    S_y: int,
    A_Z: List[List[int]],
    col_sc_Z: List[int],
    as_Z: int,
    bs_Z: int,
) -> Dict[str, Any]:
    """Construct exact integer dual certificate with A_sp^T z == 0 identically and verify ball-robustness."""
    sol, b_pre, b_cl, n_nn, cap_sc_map, cp_cap_map, eft_soc_ptr = solve_clarabel_raw(
        sys_d, base, v_rhs, lambda_pl_cap
    )
    assert str(sol.status) == "PrimalInfeasible", f"Expected PrimalInfeasible for {name}, got {sol.status}"
    rank, n_sc, n_cp = base["rank"], base["n_sc"], base["n_cp"]
    off_p, off_q, off_r, off_e = base["off_p"], base["off_q"], base["off_r"], base["off_e"]

    z_f = np.asarray(sol.z, dtype=np.float64)
    z_f = z_f / abs(float(b_cl @ z_f))
    y_Z = [int(round(float(z_f[r]) * S_y)) for r in range(rank)]
    b_Z = [int(round(float(b_pre[r]) * S_A)) for r in range(rank)]
    y_l1 = sum(abs(v) for v in y_Z)

    # Exact integer product g_Z[c] = sum_r A_Z[r][c] * y_Z[r] (units S_A * S_y)
    g_Z = [sum(A_Z[r][c] * y_Z[r] for r in range(rank)) for c in range(base["n_x"])]

    # Factor-of-2 integer certificate: every matrix entry in 2*S_A*S_y units so 2x2 PSD elimination is division-free.
    # Start accumulating b^T z * 2 * S_A * S_y:
    b_dot_z_2 = 2 * sum(b_Z[r] * y_Z[r] for r in range(rank))
    du_1 = 2 * y_l1  # worst-case 2 * |delta_A| <= 2 / S_A perturbation across S_A rounding ball (+ b_s/col_sc rounding)

    sc_duals: List[int] = []
    sc_caps: List[Tuple[int, int, int, int]] = []  # (i, zhi_Z, cv_Z, col_i_Z)
    min_sc_safety = float("inf")
    for i in range(n_sc):
        cap_info = cap_sc_map[i]
        if cap_info is not None:
            idx_hi, cv_f = cap_info
            zhi_Z = max(0, int(round(float(z_f[idx_hi]) * S_y)))
            cv_Z = int(round(cv_f * S_A))
            col_i_Z = col_sc_Z[i]
            zlo_2 = 2 * (g_Z[i] + col_i_Z * zhi_Z)
            b_dot_z_2 += 2 * cv_Z * zhi_Z
            delta_sc = 2 * (y_l1 + zhi_Z)
            sc_caps.append((i, zhi_Z, cv_Z, col_i_Z))
        else:
            zlo_2 = 2 * g_Z[i]
            delta_sc = 2 * y_l1
        assert zlo_2 > delta_sc, f"{name} scalar {i} failed ball margin: {zlo_2} <= {delta_sc}"
        sc_duals.append(zlo_2)
        min_sc_safety = min(min_sc_safety, zlo_2 / max(delta_sc, 1))

    # 2x2 PSD blocks:
    # Lower block (p, q, r): A_sp = [[-1,-1,0],[-1,1,0],[0,0,-2]], dual u_lo=(gp_eff+gq_eff), v_lo=(gp_eff-gq_eff), w_lo=gr_eff
    # satisfies (u_lo+v_lo, u_lo-v_lo, 2*w_lo) = (2*gp_eff, 2*gq_eff, 2*gr_eff), eliminating (p,q,r) identically!
    psd_up_list: List[Tuple[int, int, int, int, int, int, int]] = []  # (j, u_up, v_up, w_up, uj_Z, sj_Z, du_up)
    min_psd_safety = float("inf")
    for j in range(n_cp):
        pj, qj, rj = off_p + j, off_q + j, off_r + j
        gp, gq, gr = g_Z[pj], g_Z[qj], g_Z[rj]
        cap_cp = cp_cap_map[j]
        if cap_cp is not None:
            idx_up, uj_f, sj_f = cap_cp
            u_up = int(round(float(z_f[idx_up]) * S_y))
            v_up = int(round(float(z_f[idx_up + 1]) * S_y))
            w_up = int(round(float(z_f[idx_up + 2]) * S_y))
            sj_Z = col_sc_Z[pj]
            uj_Z = int(round(uj_f * S_A))
            assert u_up > 0 and u_up * u_up > v_up * v_up + w_up * w_up, f"{name} upper PSD {j} failed SOC3"
            gp_eff = gp + sj_Z * (u_up + v_up)
            gq_eff = gq + sj_Z * (u_up - v_up)
            gr_eff = gr + sj_Z * (2 * w_up)
            b_dot_z_2 += 2 * (2 * uj_Z) * u_up
            delta_g = y_l1 + (abs(u_up) + abs(v_up) + 2 * abs(w_up))
            psd_up_list.append((j, u_up, v_up, w_up, uj_Z, sj_Z, 0))
        else:
            gp_eff, gq_eff, gr_eff = gp, gq, gr
            delta_g = y_l1
        u_lo = gp_eff + gq_eff
        v_lo = gp_eff - gq_eff
        w_lo = gr_eff
        du, dv, dw = 2 * delta_g, 2 * delta_g, delta_g
        u_rob = u_lo - du
        v_rob = abs(v_lo) + dv
        w_rob = abs(w_lo) + dw
        assert u_rob > 0 and u_rob * u_rob > v_rob * v_rob + w_rob * w_rob, (
            f"{name} lower PSD {j} failed ball margin: u_rob={u_rob}, rad2={v_rob**2 + w_rob**2}"
        )
        margin_est = (u_rob - math.hypot(v_rob, w_rob)) / max(du, 1)
        min_psd_safety = min(min_psd_safety, margin_est)

    # EFT variables [g0, g2, a3sq, a3]:
    # Exact signs from module2c:591-597:
    #   z_e0 = g_Z[off_e] (nonneg >= 0)
    #   z_e1 = g_Z[off_e+1] (nonneg >= 0)
    #   z_e2 = g_Z[off_e+2] - as_Z * (u_e + v_e) (nonneg >= 0)
    #   and for a3: g_Z[off_e+3] - bs_Z * w_e = 0 identically by clearing factor bs_Z!
    ue_Z = int(round(float(z_f[eft_soc_ptr]) * S_y))
    ve_Z = int(round(float(z_f[eft_soc_ptr + 1]) * S_y))
    # Clear bs_Z on a3 so we_tilde := g_Z[off_e + 3] gives bs_Z * g_e3 - bs_Z * we_tilde = 0 identically!
    ue_tilde = bs_Z * ue_Z
    ve_tilde = bs_Z * ve_Z
    we_tilde = g_Z[off_e + 3]
    ze0 = 2 * g_Z[off_e]
    ze1 = 2 * g_Z[off_e + 1]
    ze2 = 2 * (g_Z[off_e + 2] - as_Z * (ue_Z + ve_Z))
    assert ze0 > 2 * y_l1 and ze1 > 2 * y_l1 and ze2 > 2 * (y_l1 + abs(ue_Z + ve_Z)), (
        f"{name} EFT nn dual failed: ze0={ze0}, ze1={ze1}, ze2={ze2}"
    )
    # Check EFT SOC3 with ball margin on we_tilde (+- y_l1) and ue_tilde/ve_tilde:
    # ue_tilde > 0, (ue_tilde)^2 > (ve_tilde)^2 + (|we_tilde| + y_l1)^2
    w_eft_rob = abs(we_tilde) + y_l1
    assert ue_tilde > 0 and ue_tilde * ue_tilde > ve_tilde * ve_tilde + w_eft_rob * w_eft_rob, (
        f"{name} EFT SOC3 failed: ue={ue_tilde}, ve={ve_tilde}, w_rob={w_eft_rob}"
    )
    # Full LHS of RHS contribution scaled by 2 * S_A * S_y (and bs_Z for EFT exact a3 match):
    # b_dot_z_2_total_times_bsZ = bs_Z * b_dot_z_2 + 2 * S_A * (ue_tilde - ve_tilde)
    # (Wait: note RHS of EFT SOC3 row 0,1 is [+1, -1] in unscaled solver units, i.e. [+S_A, -S_A] at S_A scale!)
    b_total_non_eft_2 = b_dot_z_2
    b_eft_2_times_bs = 2 * S_A * (ue_tilde - ve_tilde)
    full_b_times_bs = bs_Z * b_total_non_eft_2 + b_eft_2_times_bs
    # Perturbation on b^T y from rounding b_pre (y_l1) + z_hi_cv + uj_Z*u_up + S_A:
    b_ball_margin_times_bs = bs_Z * (2 * y_l1 + sum(2 * zhi for _, zhi, _, _ in sc_caps) + sum(4 * abs(u) for _, u, _, _, _, _, _ in psd_up_list))
    assert full_b_times_bs < -b_ball_margin_times_bs, (
        f"{name} b^T z not robustly negative: {full_b_times_bs} vs -{b_ball_margin_times_bs}"
    )

    return {
        "name": name,
        "S_A": S_A,
        "S_y": S_y,
        "y_Z": y_Z,
        "b_Z": b_Z,
        "y_l1": y_l1,
        "g_Z": g_Z,
        "sc_caps": sc_caps,
        "psd_up_list": psd_up_list,
        "ue_Z": ue_Z,
        "ve_Z": ve_Z,
        "ue_tilde": ue_tilde,
        "ve_tilde": ve_tilde,
        "we_tilde": we_tilde,
        "ze0": ze0,
        "ze1": ze1,
        "ze2": ze2,
        "b_total_non_eft_2": b_total_non_eft_2,
        "full_b_times_bs": full_b_times_bs,
        "b_ball_margin_times_bs": b_ball_margin_times_bs,
        "min_scalar_ball_safety": min_sc_safety,
        "min_psd_ball_safety": min_psd_safety,
        "clarabel_b_dot_z": float(b_cl @ z_f),
        "n_scalars_checked": n_sc,
        "n_sc_upper_caps": len(sc_caps),
        "n_psd2_lower": n_cp,
        "n_psd2_upper_caps": len(psd_up_list),
    }


def generate_and_verify() -> Dict[str, Any]:
    """Run Clarabel negative controls, positive feasible control, emit Lean 4 certs, and compile offline."""
    t0 = time.time()
    sys_d = m2c._build_ir_smeared_system(R=8, p_max=0.995, p_ir=0.01)
    base = build_std_system_matrices(sys_d)

    # Common matrix quantization S_A = 10^16 so both neg1 (-v_pole) and neg2 (overshoot) share A_Z to <= 1 float64 ULP
    S_A = 10 ** 16
    S_y = 10 ** 14
    rank, n_x = base["rank"], base["n_x"]
    A_Z = [[int(round(float(base["A_pre"][r, c]) * S_A)) for c in range(n_x)] for r in range(rank)]
    col_sc_Z = [int(round(float(base["col_sc"][c]) * S_A)) for c in range(n_x)]
    as_Z = int(round(base["a_s"] * S_A))
    bs_Z = int(round(base["b_s"] * S_A))

    ir_neg = m2c._compute_1loop_ir_cut_vector(sys_d, 0.25, 0.05, include_sm=True)
    cert1 = quantize_and_certify_case(
        "neg_im_m", sys_d, base, -sys_d["v_pole"], None, S_A, S_y, A_Z, col_sc_Z, as_Z, bs_Z
    )
    cert2 = quantize_and_certify_case(
        "neg_overshoot", sys_d, base, sys_d["v_pole"] + 60.0 * ir_neg["v_ir"], 0.25, S_A, S_y, A_Z, col_sc_Z, as_Z, bs_Z
    )

    # Positive control: feasible tree baseline (+v_pole) must NOT return PrimalInfeasible
    sol_pos, _, _, _, _, _, _ = solve_clarabel_raw(sys_d, base, sys_d["v_pole"], None)
    assert str(sol_pos.status) in ("Solved", "AlmostSolved"), f"Expected feasible +v_pole control, got {sol_pos.status}"

    # Build clean self-contained Lean file
    n_sc, n_cp = base["n_sc"], base["n_cp"]
    off_p, off_q, off_r, off_e = base["off_p"], base["off_q"], base["off_r"], base["off_e"]
    lines: List[str] = [
        "/-",
        "Auto-generated by export_farkas_certificates.py (Wave 13 Gate 0).",
        "Machine-checks exact 38-row x 2,112-column integer Conic Farkas certificates",
        "for Wave 12 Pillar 2's Clarabel 4D graviton bootstrap PrimalInfeasible controls",
        "using pure core `Init` Lean 4.36.0 kernel `decide` (zero `sorry`, zero `native_decide`).",
        "-/",
        "",
        "namespace Wave13FarkasCerts",
        "",
        "structure Vec38 where",
        *[f"  x{i} : Int" for i in range(rank)],
        "",
        "def dot38 (a b : Vec38) : Int :=",
        "  " + " + ".join(f"a.x{i} * b.x{i}" for i in range(rank)),
        "",
        "def absBnd (v : Int) : Int := if 0 ≤ v then v else -v",
        "",
        "def scalarBallOk (yv : Vec38) (colScZ zhi delta yL1 : Int) (col : Vec38) : Bool :=",
        "  let g := dot38 col yv",
        "  let zlo := 2 * (g + colScZ * zhi)",
        "  decide (0 ≤ zhi) && decide (delta < zlo) && decide (2 * yL1 ≤ delta)",
        "",
        "structure PsdCheck where",
        "  colP : Vec38",
        "  colQ : Vec38",
        "  colR : Vec38",
        "  sjZ : Int",
        "  uUp : Int",
        "  vUp : Int",
        "  wUp : Int",
        "  du : Int",
        "  dv : Int",
        "  dw : Int",
        "  hasUp : Bool",
        "",
        "def psdBallOk (yv : Vec38) (yL1 : Int) (p : PsdCheck) : Bool :=",
        "  let gp := dot38 p.colP yv",
        "  let gq := dot38 p.colQ yv",
        "  let gr := dot38 p.colR yv",
        "  let upOk := if p.hasUp then",
        "      decide (0 < p.uUp) && decide (p.vUp * p.vUp + p.wUp * p.wUp < p.uUp * p.uUp)",
        "    else true",
        "  let gpEff := if p.hasUp then gp + p.sjZ * (p.uUp + p.vUp) else gp",
        "  let gqEff := if p.hasUp then gq + p.sjZ * (p.uUp - p.vUp) else gq",
        "  let grEff := if p.hasUp then gr + p.sjZ * (2 * p.wUp) else gr",
        "  let uLo := gpEff + gqEff",
        "  let vLo := gpEff - gqEff",
        "  let wLo := grEff",
        "  let deltaG := yL1 + (if p.hasUp then absBnd p.uUp + absBnd p.vUp + 2 * absBnd p.wUp else 0)",
        "  let uRob := uLo - p.du",
        "  let vRob := absBnd vLo + p.dv",
        "  let wRob := absBnd wLo + p.dw",
        "  upOk &&",
        "    decide (2 * deltaG ≤ p.du) && decide (2 * deltaG ≤ p.dv) && decide (deltaG ≤ p.dw) &&",
        "    decide (0 < uRob) && decide (vRob * vRob + wRob * wRob < uRob * uRob)",
        "",
    ]
    for c in range(n_x):
        lines.append(f"def col_{c} : Vec38 := {{ " + ", ".join(f"x{r} := {A_Z[r][c]}" for r in range(rank)) + " }")
    lines.append("")

    summary_thms: List[str] = []
    for cinfo in (cert1, cert2):
        nm = cinfo["name"]
        y_l1 = cinfo["y_l1"]
        lines.append(f"def y_{nm} : Vec38 := {{ " + ", ".join(f"x{r} := {cinfo['y_Z'][r]}" for r in range(rank)) + " }")
        lines.append(f"def b_{nm} : Vec38 := {{ " + ", ".join(f"x{r} := {cinfo['b_Z'][r]}" for r in range(rank)) + " }")

        sc_cap_dict = {i: (zhi, cv, col_i) for i, zhi, cv, col_i in cinfo["sc_caps"]}
        sc_chunk_sz = 64
        chunk_props: List[str] = []
        chunk_thms: List[str] = []
        for s0 in range(0, n_sc, sc_chunk_sz):
            s1 = min(n_sc, s0 + sc_chunk_sz)
            items = []
            for i in range(s0, s1):
                if i in sc_cap_dict:
                    zhi, _cv, col_i = sc_cap_dict[i]
                    items.append(f"({col_i}, {zhi}, {2 * (y_l1 + zhi)}, col_{i})")
                else:
                    items.append(f"(0, 0, {2 * y_l1}, col_{i})")
            dname = f"scChunk_{nm}_{s0}"
            tname = f"{nm}_scalars_{s0}_to_{s1 - 1}_ok"
            prop = f"{dname}.all (fun (cs, zhi, d, c) => scalarBallOk y_{nm} cs zhi d {y_l1} c) = true"
            lines.append(f"def {dname} : List (Int × Int × Int × Vec38) := [{', '.join(items)}]")
            lines.append(f"theorem {tname} : {prop} := by decide")
            chunk_props.append(prop)
            chunk_thms.append(tname)

        up_dict = {j: (u_up, v_up, w_up, uj_Z, sj_Z) for j, u_up, v_up, w_up, uj_Z, sj_Z, _ in cinfo["psd_up_list"]}
        psd_chunk_sz = 48
        for p0 in range(0, n_cp, psd_chunk_sz):
            p1 = min(n_cp, p0 + psd_chunk_sz)
            items = []
            for j in range(p0, p1):
                pj, qj, rj = off_p + j, off_q + j, off_r + j
                if j in up_dict:
                    u_up, v_up, w_up, _uj, sj_Z = up_dict[j]
                    dg = y_l1 + (abs(u_up) + abs(v_up) + 2 * abs(w_up))
                    items.append(
                        f"{{ colP := col_{pj}, colQ := col_{qj}, colR := col_{rj}, sjZ := {sj_Z}, uUp := {u_up}, vUp := {v_up}, wUp := {w_up}, du := {2*dg}, dv := {2*dg}, dw := {dg}, hasUp := true }}"
                    )
                else:
                    dg = y_l1
                    items.append(
                        f"{{ colP := col_{pj}, colQ := col_{qj}, colR := col_{rj}, sjZ := 0, uUp := 0, vUp := 0, wUp := 0, du := {2*dg}, dv := {2*dg}, dw := {dg}, hasUp := false }}"
                    )
            dname = f"psdChunk_{nm}_{p0}"
            tname = f"{nm}_psd_{p0}_to_{p1 - 1}_ok"
            prop = f"{dname}.all (psdBallOk y_{nm} {y_l1}) = true"
            lines.append(f"def {dname} : List PsdCheck := [{', '.join(items)}]")
            lines.append(f"theorem {tname} : {prop} := by decide")
            chunk_props.append(prop)
            chunk_thms.append(tname)

        extra_b_caps_sum = sum(2 * cv * zhi for _, zhi, cv, _ in cinfo["sc_caps"]) + sum(
            4 * uj_Z * u_up for _, u_up, _, _, uj_Z, _, _ in cinfo["psd_up_list"]
        )
        ue_Z, ve_Z = cinfo["ue_Z"], cinfo["ve_Z"]
        b_margin = cinfo["b_ball_margin_times_bs"]
        lines.extend(
            [
                f"def {nm}_eftAndRhsCheck : Bool :=",
                f"  let ge0 := dot38 col_{off_e} y_{nm}",
                f"  let ge1 := dot38 col_{off_e + 1} y_{nm}",
                f"  let ge2 := dot38 col_{off_e + 2} y_{nm}",
                f"  let ge3 := dot38 col_{off_e + 3} y_{nm}",
                f"  let ze0 := 2 * ge0",
                f"  let ze1 := 2 * ge1",
                f"  let ze2 := 2 * (ge2 - {as_Z} * ({ue_Z} + {ve_Z}))",
                f"  let ueT := {bs_Z} * {ue_Z}",
                f"  let veT := {bs_Z} * {ve_Z}",
                f"  let wRob := absBnd ge3 + {y_l1}",
                f"  let bTotal := {bs_Z} * (2 * dot38 b_{nm} y_{nm} + {extra_b_caps_sum}) + 2 * {S_A} * (ueT - veT)",
                f"  decide ({2 * y_l1} < ze0) && decide ({2 * y_l1} < ze1) &&",
                f"    decide ({2 * (y_l1 + abs(ue_Z + ve_Z))} < ze2) &&",
                f"    decide (0 < ueT) && decide (veT * veT + wRob * wRob < ueT * ueT) &&",
                f"    decide (bTotal < -{b_margin})",
                f"theorem {nm}_eft_and_rhs_ok : {nm}_eftAndRhsCheck = true := by decide",
            ]
        )
        chunk_props.append(f"{nm}_eftAndRhsCheck = true")
        chunk_thms.append(f"{nm}_eft_and_rhs_ok")

        rhs_proof = chunk_thms[-1]
        for th in reversed(chunk_thms[:-1]):
            rhs_proof = f"⟨{th}, {rhs_proof}⟩"
        full_thm = f"{nm}_full_certificate_verified"
        lines.append(f"theorem {full_thm} :")
        lines.append("    " + " ∧\n    ".join(chunk_props) + f" :=\n  {rhs_proof}")
        lines.append("")
        summary_thms.append(full_thm)

    lines.append("end Wave13FarkasCerts")
    lines.append("")
    for full_thm in summary_thms:
        lines.append(f"#print axioms Wave13FarkasCerts.{full_thm}")

    lean_text = "\n".join(lines) + "\n"
    assert BANNED_TOKEN not in lean_text.lower(), "Banned token in generated Lean!"
    out_lean = HERE / "wave13_farkas_4d_graviton_certificates.lean"
    out_lean.write_text(lean_text, encoding="utf-8")

    # Compile generated Lean file offline cleanly & measure wall time
    t_lean0 = time.time()
    proc = subprocess.run(
        [str(LEAN_BIN), str(out_lean)],
        capture_output=True,
        text=True,
        env=dict(os.environ, ELAN_OFFLINE="1"),
        check=False,
    )
    lean_dt = time.time() - t_lean0
    combined = proc.stdout + "\n" + proc.stderr
    assert proc.returncode == 0, f"Generated Lean compile failed ({lean_dt:.2f}s):\n{combined[:1200]}"
    assert "warning:" not in combined.lower(), f"Lean warnings:\n{combined[:800]}"
    assert "sorryax" not in combined.lower() and "ofreducebool" not in combined.lower(), f"Bad axioms:\n{combined}"

    payload = {
        "module": "export_farkas_certificates",
        "elapsed_sec": time.time() - t0,
        "lean_compile_sec": lean_dt,
        "S_A": S_A,
        "S_y": S_y,
        "system_dims": {"rank": rank, "n_sc": n_sc, "n_cp": n_cp, "n_x": n_x},
        "positive_feasible_control": {
            "status": str(sol_pos.status),
            "primal_infeasible_certificate_exists": False,
        },
        "certificates": {
            c["name"]: {
                "clarabel_b_dot_z": c["clarabel_b_dot_z"],
                "n_scalars_checked": c["n_scalars_checked"],
                "n_sc_upper_caps": c["n_sc_upper_caps"],
                "n_psd2_lower": c["n_psd2_lower"],
                "n_psd2_upper_caps": c["n_psd2_upper_caps"],
                "min_scalar_ball_safety": c["min_scalar_ball_safety"],
                "min_psd_ball_safety": c["min_psd_ball_safety"],
                "full_b_times_bs_str": str(c["full_b_times_bs"]),
                "b_ball_margin_times_bs_str": str(c["b_ball_margin_times_bs"]),
                "y_l1_str": str(c["y_l1"]),
                "lean_theorem": f"Wave13FarkasCerts.{c['name']}_full_certificate_verified",
            }
            for c in (cert1, cert2)
        },
        "lean_axioms_stdout": proc.stdout.strip(),
    }
    raw_json = json.dumps(payload, indent=2, allow_nan=False)
    assert BANNED_TOKEN not in raw_json.lower()
    (HERE / "farkas_certificates_results.json").write_text(raw_json + "\n", encoding="utf-8")
    return payload


if __name__ == "__main__":
    res = generate_and_verify()
    print(f"[Farkas Lean4 Export PASS] total={res['elapsed_sec']:.2f}s, lean_compile={res['lean_compile_sec']:.2f}s")
    for k, v in res["certificates"].items():
        print(
            f"  {k}: sc={v['n_scalars_checked']} (up={v['n_sc_upper_caps']}), "
            f"psd={v['n_psd2_lower']} (up={v['n_psd2_upper_caps']}), "
            f"min_sc_safety={v['min_scalar_ball_safety']:.2e}, min_psd_safety={v['min_psd_ball_safety']:.2e}"
        )
    print(res["lean_axioms_stdout"])
