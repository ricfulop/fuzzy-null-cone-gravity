#!/usr/bin/env python3
"""Wave 12 Pillar 2 Stage 2: SM vs MSSM vs Pure GR 1-loop Clarabel SDP (R=8 & R=10),
L=36 (T^2)^3 moduli/anisotropy convergence, and FW-flat vs FW-B broadening comparison.
"""

from __future__ import annotations

import math
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import clarabel
import numpy as np
import scipy.sparse as sp

import pillar2_common as pc
import module2a_vs_1loop_widths_herglotz as m2a
import module2b_genus1_modular_graph_integral as m2b
import module2c_2loop_goroff_sagnotti_and_1loop_sdp as m2c

OUT_JSON = pc.PKG_DIR / "module2d_results.json"

M_SUSY_GEV = 2000.0
H0_COSMIC_GEV = 1.44e-42
V6_LARGE_AREA = 6.0
G_S_LARGE_AREA = 0.7430

# SM (N_sp=118: 4 scalars, 45 Weyl, 12 vectors) + GR (2) -> N_eff = -60
# MSSM (N_sp=244: 98 scalars, 61 Weyl, 12 vectors) + N=1 SUGRA (2 graviton + 2 gravitino) -> N_eff = 0
N_S_MSSM = 98
N_F_MSSM = 61
N_V_MSSM = 12
N_SP_MSSM = N_S_MSSM + 2 * N_F_MSSM + 2 * N_V_MSSM  # 98 + 122 + 24 = 244

C_SM_G0 = (4 * 16.0 + 45 * 58.0 + 12 * 232.0) / 1575.0
C_MSSM_G0 = (N_S_MSSM * 16.0 + N_F_MSSM * 58.0 + N_V_MSSM * 232.0) / 1575.0
C_GR_LOWJ = (261.0 / 30.0) / 120.0


def _compute_split_rg_shifts(
    theory: str,
    m_new_gev: float,
    mu_gev: float,
    lambda_pl: float,
) -> Dict[str, float]:
    """Compute 1-loop leading-log dg0 (dg2=0, C_GR_LOWJ rational low-spin GR proxy) and 2-loop delta_a3 RG shifts."""
    assert m_new_gev > mu_gev > 0.0
    ln_full = math.log(m_new_gev / mu_gev)
    if theory == "Pure_GR":
        c_tot = C_GR_LOWJ
        dg0 = (lambda_pl / (8.0 * math.pi)) * c_tot * (2.0 * ln_full)
        dg2 = 0.0
        da3 = -(2.0 / (160.0 * (math.pi ** 2))) * (lambda_pl ** 2) * ln_full
        return {"dg0": dg0, "dg2": dg2, "delta_a3_2loop": da3, "ln_total": ln_full, "n_eff_uv": 2}

    if theory == "SM_plus_GR":
        c_tot = C_SM_G0 + C_GR_LOWJ
        dg0 = (lambda_pl / (8.0 * math.pi)) * c_tot * (2.0 * ln_full)
        dg2 = 0.0
        da3 = -(-60.0 / (160.0 * (math.pi ** 2))) * (lambda_pl ** 2) * ln_full
        return {"dg0": dg0, "dg2": dg2, "delta_a3_2loop": da3, "ln_total": ln_full, "n_eff_uv": -60}

    if theory == "MSSM_plus_GR":
        # Above M_SUSY = 2 TeV: N_eff = 0 (exact 2-loop C^3 RG cancellation), full MSSM 1-loop g0 coefficient
        # Below M_SUSY = 2 TeV (when mu < M_SUSY): SM + GR runs over ln(M_SUSY / mu) with N_eff = -60
        m_split = min(max(M_SUSY_GEV, mu_gev), m_new_gev)
        ln_susy = math.log(m_new_gev / m_split)
        ln_sm = math.log(m_split / mu_gev)
        c_hi = C_MSSM_G0 + C_GR_LOWJ
        c_lo = C_SM_G0 + C_GR_LOWJ
        dg0 = (lambda_pl / (8.0 * math.pi)) * (c_hi * 2.0 * ln_susy + c_lo * 2.0 * ln_sm)
        dg2 = 0.0
        da3 = -(-60.0 / (160.0 * (math.pi ** 2))) * (lambda_pl ** 2) * ln_sm
        return {
            "dg0": dg0,
            "dg2": dg2,
            "delta_a3_2loop": da3,
            "ln_susy": ln_susy,
            "ln_sm": ln_sm,
            "n_eff_uv": 0,
        }

    raise ValueError(f"Unknown theory: {theory}")


def _solve_rescaled_sdp(
    sys_d: Dict[str, Any],
    v_rhs: np.ndarray,
    obj_idx: int,
    maximize: bool = True,
    lambda_pl_cap: Optional[float] = None,
    corner: str = "std",
    eft_floors: Tuple[float, float] = (0.0, 0.0),
    svd_tol: float = 1e-12,
    balanced_soc: bool = True,
    eq_p_exp: Optional[float] = None,
) -> Dict[str, Any]:
    """Solve Clarabel 1-loop 4D SDP with row-normalized upper bounds and SOC3 variable rescaling."""
    sc_keep = []
    for i, (ch, m2, J_or_b, _) in enumerate(sys_d["sc_meta"]):
        if corner == "pg_gap4" and ch in ("h0+", "h0-") and J_or_b == 0 and m2 < 4.0 - 1e-9:
            continue
        if corner == "no_j0" and ch in ("h0+", "h0-") and J_or_b == 0:
            continue
        sc_keep.append(i)
    sc_idx = np.array(sc_keep, dtype=int)

    C_sc = sys_d["C_sc"][:, sc_idx]
    C_0p = sys_d["C_0p"]
    C_4p = sys_d["C_4p"]
    C_04 = sys_d["C_04"]
    n_sc = C_sc.shape[1]
    n_cp = C_0p.shape[1]

    g0_fl, g2_fl = eft_floors
    b_raw = v_rhs.copy() + g0_fl * sys_d["v_g0"] + g2_fl * sys_d["v_g2"]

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
    n_x = n_sc + 3 * n_cp + 4
    off_p, off_q, off_r, off_e = n_sc, n_sc + n_cp, n_sc + 2 * n_cp, n_sc + 3 * n_cp

    col_norms = np.linalg.norm(A_raw, axis=0)
    col_sc = np.ones(n_x)
    col_sc[:n_sc] = 1.0 / np.maximum(col_norms[:n_sc], 1e-12)
    for j in range(n_cp):
        sj = 1.0 / max(col_norms[off_p + j], col_norms[off_q + j], col_norms[off_r + j], 1e-12)
        col_sc[off_p + j] = col_sc[off_q + j] = col_sc[off_r + j] = sj
    for k in range(4):
        col_sc[off_e + k] = 1.0 / max(col_norms[off_e + k], 1e-12)

    A_sc = A_raw * col_sc[None, :]
    U, s, Vt = np.linalg.svd(A_sc, full_matrices=False)
    rank = int(np.sum(s > svd_tol * s[0]))
    p_exp = (0.0 if svd_tol >= 1e-6 else 1.0) if eq_p_exp is None else eq_p_exp
    A_pre = (s[:rank, None] ** (1.0 - p_exp)) * Vt[:rank]
    b_pre = (U[:, :rank].T @ b_raw) / (s[:rank] ** p_exp)

    rows, cols_i, vals, b_l, cones = [], [], [], [], []
    rp = 0

    def _add(r_a: np.ndarray, c_a: np.ndarray, v_a: np.ndarray, n_r: int, bv: np.ndarray) -> None:
        nonlocal rp
        rows.append(r_a + rp)
        cols_i.append(c_a)
        vals.append(v_a)
        b_l.append(bv)
        rp += n_r

    rz, cz = np.nonzero(np.abs(A_pre) > 1e-15)
    _add(rz, cz, A_pre[rz, cz], rank, b_pre)
    cones.append(clarabel.ZeroConeT(rank))

    n_nn = 0
    _add(np.arange(n_sc), np.arange(n_sc), np.full(n_sc, -1.0), n_sc, np.zeros(n_sc))
    n_nn += n_sc
    if lambda_pl_cap is not None and lambda_pl_cap > 0.0:
        cap_idx, cap_vals = [], []
        for k_i, orig_i in enumerate(sc_idx):
            cg = sys_d["sc_meta"][int(orig_i)][3]
            if math.isfinite(cg):
                cap_idx.append(k_i)
                cap_vals.append(cg / lambda_pl_cap)
        if cap_idx:
            ci = np.array(cap_idx, dtype=int)
            cv = np.array(cap_vals, dtype=np.float64)
            rs = 1.0 / np.maximum(col_sc[ci], np.maximum(cv, 1e-6))
            _add(np.arange(len(ci)), ci, col_sc[ci] * rs, len(ci), cv * rs)
            n_nn += len(ci)

    for k in (0, 1, 2):
        _add(np.array([0]), np.array([off_e + k]), np.array([-1.0]), 1, np.zeros(1))
        n_nn += 1
    cones.append(clarabel.NonnegativeConeT(n_nn))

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
        if lambda_pl_cap is not None and lambda_pl_cap > 0.0:
            cg = sys_d["cp_meta"][j][3]
            if math.isfinite(cg):
                u_j = cg / lambda_pl_cap
                sj = float(col_sc[pj])
                rs_j = 1.0 / max(sj, u_j, 1e-6)
                _add(
                    np.array([0, 0, 1, 1, 2]),
                    np.array([pj, qj, pj, qj, rj]),
                    np.array([sj, sj, sj, -sj, 2.0 * sj]) * rs_j,
                    3,
                    np.array([2.0 * u_j, 0.0, 0.0]) * rs_j,
                )
                cones.append(clarabel.SecondOrderConeT(3))

    # Rescaled SOC3 cone: s_a3 = scale * a3, s_a3sq = scale^2 * a3sq => s_a3sq >= s_a3^2
    if balanced_soc:
        scale = math.sqrt(2.0 * float(col_sc[off_e + 3]) / float(col_sc[off_e + 2]))
        c0 = 0.05
        r_soc = 20.0
    else:
        scale = 1.0
        c0 = 1.0
        r_soc = 1.0
    a_s = r_soc * (scale ** 2) * float(col_sc[off_e + 2]) / c0
    b_s = r_soc * 2.0 * scale * float(col_sc[off_e + 3])
    _add(
        np.array([0, 1, 2]),
        np.array([off_e + 2, off_e + 2, off_e + 3]),
        np.array([-a_s, -a_s, -b_s]),
        3,
        r_soc * np.array([c0, -c0, 0.0]),
    )
    cones.append(clarabel.SecondOrderConeT(3))

    b_cl = np.concatenate(b_l)
    A_sp = sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols_i))), shape=(rp, n_x))
    c_raw = np.zeros(n_x)
    c_raw[off_e + obj_idx] = -1.0 if maximize else +1.0
    c_pre = c_raw * col_sc

    sett = clarabel.DefaultSettings()
    sett.verbose = False
    sett.tol_gap_abs = 1e-10
    sett.tol_gap_rel = 1e-10
    sett.tol_feas = 1e-10
    sett.max_iter = 8000
    sett.equilibrate_max_scaling = 1e6
    sett.equilibrate_min_scaling = 1e-6

    sol = clarabel.DefaultSolver(sp.csc_matrix((n_x, n_x)), c_pre, A_sp, b_cl, cones, sett).solve()
    st = str(sol.status)
    assert st in ("Solved", "AlmostSolved"), f"SDP failed ({st}) at obj={obj_idx}, corner={corner}"
    xp = np.asarray(sol.x, dtype=np.float64) * col_sc
    res_eq = A_raw @ xp - b_raw
    rel_eq = float(np.linalg.norm(res_eq) / max(float(np.linalg.norm(b_raw)), 1e-15))
    p_val = float(c_raw @ xp)
    d_val = float(sol.obj_val_dual)
    rel_gap = abs(p_val - d_val) / max(1.0, abs(p_val), abs(d_val))
    eft_vals = xp[off_e:].copy()
    eft_vals[0] += g0_fl
    eft_vals[1] += g2_fl
    return {
        "status": st,
        "obj_phys": float(eft_vals[obj_idx]),
        "rel_eq_res": rel_eq,
        "rel_dual_gap": rel_gap,
        "g0": float(eft_vals[0]),
        "g2": float(eft_vals[1]),
        "a3sq": float(eft_vals[2]),
        "a3": float(eft_vals[3]),
        "soc3_scale": scale,
        "svd_rows_kept": rank,
        "svd_rows_total": int(A_raw.shape[0]),
    }


def _build_ir_rhs_and_floors(
    sys_d: Dict[str, Any],
    theory: str,
    m_new_gev: float,
    mu_gev: float,
    lambda_pl: float,
) -> Tuple[np.ndarray, Tuple[float, float], Dict[str, Any], float]:
    """Build 1-loop IR-subtracted crossing RHS vector and (dg0, dg2) RG floors."""
    mu_over_m = mu_gev / m_new_gev
    v_eik_pure = np.zeros_like(sys_d["v_pole"])
    from scipy.special import j0 as sp_j0, k0 as sp_k0
    b_edges = np.unique(np.concatenate([np.geomspace(1e-3, 1.0, 20), np.linspace(1.0, 40.0, 35), np.geomspace(40.0, 350.0, 25)]))
    b_mids = 0.5 * (b_edges[:-1] + b_edges[1:])
    db_arr = np.diff(b_edges)
    k0_b = sp_k0(sys_d["p_ir"] * b_mids)
    J0_bp = sp_j0(b_mids[:, None] * sys_d["p"][None, :])
    B1_b = (J0_bp * sys_d["meas"][None, :]) @ sys_d["Phi"].T
    s_ir_lo = max(mu_over_m ** 2, 1e-4)
    s_panels = np.geomspace(s_ir_lo, 1.0, 26)
    smids = np.sqrt(s_panels[:-1] * s_panels[1:])
    ds_arr = np.diff(s_panels)
    for sv, dv in zip(smids, ds_arr):
        arg = lambda_pl * float(sv) * k0_b
        w_b = (2.0 / (math.pi * lambda_pl)) * b_mids * db_arr * (np.sin(arg) ** 2) * float(dv) / (float(sv) ** 2)
        v_eik_pure[: sys_d["R"] + 1] += w_b @ B1_b

    rg = _compute_split_rg_shifts(theory, m_new_gev, mu_gev, lambda_pl)
    v_ir = v_eik_pure + rg["dg0"] * sys_d["v_g0"] + rg["dg2"] * sys_d["v_g2"]
    v_rhs = sys_d["v_pole"] - v_ir
    fl = (rg["dg0"], rg["dg2"])
    return v_rhs, fl, rg, mu_over_m


def _solve_bundle(
    sys_d: Dict[str, Any],
    theory: str,
    m_new_gev: float,
    mu_gev: float,
    lambda_pl: float,
    corner: str = "std",
    svd_tol: float = 1e-12,
    balanced_soc: bool = True,
) -> Dict[str, Any]:
    """Run (g0_min, g0_max, g2_min, g2_max, a3sq_max, a3_max) for a fixed theory & scale."""
    v_rhs, fl, rg, mu_over_m = _build_ir_rhs_and_floors(sys_d, theory, m_new_gev, mu_gev, lambda_pl)

    r0_hi = _solve_rescaled_sdp(sys_d, v_rhs, 0, True, lambda_pl, corner, fl, svd_tol, balanced_soc)
    r0_lo = _solve_rescaled_sdp(sys_d, v_rhs, 0, False, lambda_pl, corner, fl, svd_tol, balanced_soc)
    r2_hi = _solve_rescaled_sdp(sys_d, v_rhs, 1, True, lambda_pl, corner, fl, svd_tol, balanced_soc)
    r2_lo = _solve_rescaled_sdp(sys_d, v_rhs, 1, False, lambda_pl, corner, fl, svd_tol, balanced_soc)
    ra3sq = _solve_rescaled_sdp(sys_d, v_rhs, 2, True, lambda_pl, corner, fl, svd_tol, balanced_soc)
    ra3 = _solve_rescaled_sdp(sys_d, v_rhs, 3, True, lambda_pl, corner, fl, svd_tol, balanced_soc)

    sq_max = math.sqrt(max(ra3sq["obj_phys"], 0.0))
    sq_in = math.sqrt(max(ra3["a3sq"], 0.0))
    in_soc3_err = abs(ra3["obj_phys"] - sq_in)
    in_soc3_viol = ra3["obj_phys"] - sq_in
    cross_diff = ra3["obj_phys"] - sq_max
    assert in_soc3_viol < 1e-5 and in_soc3_err < 1e-5, f"In-solve SOC3 residual {in_soc3_err} >= 1e-5"
    if balanced_soc:
        assert cross_diff < 1e-4, f"Unphysical a3 > sqrt(a3sq) inversion {cross_diff} at {theory}, mu={mu_gev}"
        if sys_d["R"] >= 10:
            assert cross_diff <= 0.0, f"Expected zero cross-solve inversion at R=10, got {cross_diff}"

    return {
        "theory": theory,
        "M_new_GeV": m_new_gev,
        "mu_GeV": mu_gev,
        "mu_over_M_new": mu_over_m,
        "lambda_Pl": lambda_pl,
        "corner": corner,
        "R": sys_d["R"],
        "dg0_ir": rg["dg0"],
        "dg2_ir": rg["dg2"],
        "delta_a3_2loop": rg["delta_a3_2loop"],
        "g0_min": r0_lo["obj_phys"],
        "g0_max": r0_hi["obj_phys"],
        "g2_min": r2_lo["obj_phys"],
        "g2_max": r2_hi["obj_phys"],
        "a3sq_max": ra3sq["obj_phys"],
        "sqrt_a3sq_max": sq_max,
        "a3_max_soc": ra3["obj_phys"],
        "in_solve_soc3_err": in_soc3_err,
        "cross_solve_a3_minus_sqrt_a3sq": cross_diff,
        "statuses": [r0_hi["status"], r0_lo["status"], r2_hi["status"], r2_lo["status"], ra3sq["status"], ra3["status"]],
        "max_rel_dual_gap": max(r["rel_dual_gap"] for r in (r0_hi, r0_lo, r2_hi, r2_lo, ra3sq, ra3)),
        "max_rel_eq_res": max(r["rel_eq_res"] for r in (r0_hi, r0_lo, r2_hi, r2_lo, ra3sq, ra3)),
        "svd_rows_kept": int(r0_hi["svd_rows_kept"]),
        "svd_rows_total": int(r0_hi["svd_rows_total"]),
    }


def _fw_moments_kernel(gamma_eff: float, kernel: str) -> Dict[str, float]:
    """Compare FW-B (O(sqrt(gamma))) vs FW-flat threshold step (O(gamma*ln(1/gamma))) vs FW-flat-sym."""
    if gamma_eff <= 0.0:
        return {"E_mu_m3": 1.0, "E_mu_m5": 1.0, "E_mu_m6": 1.0}
    from numpy.polynomial.legendre import leggauss

    xq, wq = leggauss(12)
    if kernel in ("FW-B", "FW-flat"):
        # mu = 1 + x, x in [0, inf)
        edges = np.unique(
            np.concatenate(
                [
                    np.geomspace(1e-12, max(1e-7, 0.2 * gamma_eff), 26),
                    np.linspace(max(1e-7, 0.2 * gamma_eff), min(3.0, 25.0 * gamma_eff + 0.4), 40),
                    np.geomspace(min(3.0, 25.0 * gamma_eff + 0.4), 40.0, 24),
                ]
            )
        )
        xs_l = [0.5 * (a + b) + 0.5 * (b - a) * xq for a, b in zip(edges[:-1], edges[1:])]
        ws_l = [0.5 * (b - a) * wq for a, b in zip(edges[:-1], edges[1:])]
        x = np.concatenate(xs_l)
        wx = np.concatenate(ws_l)
        mu = 1.0 + x
        if kernel == "FW-B":
            dens = np.sqrt(x) * np.exp(-0.25 * x) / ((x - 0.25 * gamma_eff) ** 2 + gamma_eff ** 2)
        else:
            # Causal flat-width step threshold: theta(mu-1) * exp(-0.25*x) / (x^2 + gamma^2)
            dens = np.exp(-0.25 * x) / (x ** 2 + gamma_eff ** 2)
    elif kernel == "FW-flat-sym":
        # Two-sided Breit-Wigner supported on [0.5, inf) with narrow peak around mu=1
        edges_l = np.unique(
            np.concatenate(
                [
                    np.linspace(0.5, max(0.55, 1.0 - 20.0 * gamma_eff), 20),
                    np.linspace(max(0.55, 1.0 - 20.0 * gamma_eff), 1.0, 32),
                ]
            )
        )
        edges_r = np.unique(
            np.concatenate(
                [
                    np.linspace(1.0, min(2.0, 1.0 + 20.0 * gamma_eff), 32),
                    np.linspace(min(2.0, 1.0 + 20.0 * gamma_eff), 4.0, 20),
                    np.geomspace(4.0, 40.0, 20),
                ]
            )
        )
        edges = np.unique(np.concatenate([edges_l, edges_r]))
        mu_l = [0.5 * (a + b) + 0.5 * (b - a) * xq for a, b in zip(edges[:-1], edges[1:])]
        w_l = [0.5 * (b - a) * wq for a, b in zip(edges[:-1], edges[1:])]
        mu = np.concatenate(mu_l)
        wx = np.concatenate(w_l)
        dens = np.exp(-0.25 * np.maximum(mu - 1.0, 0.0)) / ((mu - 1.0) ** 2 + gamma_eff ** 2)
    else:
        raise ValueError(f"Unknown kernel: {kernel}")

    norm = float(np.sum(wx * dens))
    return {
        "E_mu_m3": float(np.sum(wx * dens * (mu ** (-3))) / norm),
        "E_mu_m5": float(np.sum(wx * dens * (mu ** (-5))) / norm),
        "E_mu_m6": float(np.sum(wx * dens * (mu ** (-6))) / norm),
    }


def run_genus1_moduli_and_l36(g2_noj0_r8: float, g2_noj0_r10: float) -> Dict[str, Any]:
    """Extend (T^2)^3 L-convergence to L=36 across anisotropic/isotropic v6=3 and v6=6 geometries."""
    l_list = [4.0, 6.0, 8.0, 12.0, 18.0, 24.0, 30.0, 36.0]
    a3_iso = 3.0 ** (1.0 / 3.0)
    a6_iso = 6.0 ** (1.0 / 3.0)
    configs = [
        ("Wave10_aniso_v6_3", pc.A_BENCHMARK, pc.V6_BENCHMARK, pc.G_S_BENCHMARK),
        ("Isotropic_v6_3", (a3_iso, a3_iso, a3_iso), 3.0, pc.G_S_BENCHMARK),
        ("Wave10_aniso_v6_6", (1.5, 2.0, 2.0), V6_LARGE_AREA, G_S_LARGE_AREA),
        ("Isotropic_v6_6", (a6_iso, a6_iso, a6_iso), V6_LARGE_AREA, G_S_LARGE_AREA),
    ]

    geom_rows: List[Dict[str, Any]] = []
    for cname, A_tup, v6_val, gs_bm in configs:
        l_trace: List[Dict[str, float]] = []
        for l_val in l_list:
            t1, t2, wt_full = m2b._fundamental_domain_grid(l_val, n_t1=28, n_y=18)
            z6 = m2b.z_t6_norm_vec_f64(A_tup, t1, t2)
            e2 = m2b.eisenstein_vec_f64(2, t1, t2)
            e3 = m2b.eisenstein_vec_f64(3, t1, t2)
            c111 = e3 + pc.ZETA3

            f4_0_asym = (l_val ** 2) / (2.0 * v6_val)
            f4_e2_asym = ((math.pi ** 2 / 180.0) * (l_val ** 4) + (pc.ZETA3 / math.pi) * l_val) / v6_val
            f4_e3_asym = ((2.0 * math.pi ** 3 / 4725.0) * (l_val ** 5) + (3.0 * pc.ZETA5 / (4.0 * math.pi ** 2)) * math.log(l_val)) / v6_val
            f4_c111_asym = f4_e3_asym + pc.ZETA3 * f4_0_asym

            i_0 = float(np.sum(wt_full * z6)) - f4_0_asym
            i_e2 = float(np.sum(wt_full * z6 * e2)) - f4_e2_asym
            i_e3 = float(np.sum(wt_full * z6 * e3)) - f4_e3_asym
            i_c111 = float(np.sum(wt_full * z6 * c111)) - f4_c111_asym
            i_d6r4 = i_c111 + 4.0 * i_e3
            l_trace.append(
                {
                    "L": l_val,
                    "I_0": i_0,
                    "I_E2": i_e2,
                    "I_E3": i_e3,
                    "I_C111": i_c111,
                    "I_D6R4_total": i_d6r4,
                }
            )
        ref24 = next(r for r in l_trace if r["L"] == 24.0)
        ref36 = l_trace[-1]
        conv_diff = max(abs(ref36[k] - ref24[k]) for k in ("I_0", "I_E2", "I_E3", "I_D6R4_total"))

        pref_g0 = 2.0 * math.pi * ref36["I_0"]
        pref_g2 = 2.0 * math.pi * ref36["I_E2"]
        pref_g3 = 2.0 * math.pi * ref36["I_D6R4_total"]

        g0_bm = pc.VS_TREE_G0 + pref_g0 * (gs_bm ** 2)
        g2_bm = pc.VS_TREE_G2 + pref_g2 * (gs_bm ** 2)
        g3_bm = pc.VS_TREE_G3 + pref_g3 * (gs_bm ** 2)

        gs_cross_g2_noj0_r8 = math.sqrt((g2_noj0_r8 - pc.VS_TREE_G2) / max(pref_g2, 1e-15))
        gs_cross_g2_noj0_r10 = math.sqrt((g2_noj0_r10 - pc.VS_TREE_G2) / max(pref_g2, 1e-15))
        gs_cross_g0_noj0 = math.sqrt((pc.ATTACK1_BENCHMARKS["no_j0"]["g0_max"] - pc.VS_TREE_G0) / pref_g0)
        gs_cross_g0_gap4 = math.sqrt((pc.ATTACK1_BENCHMARKS["pg_gap4"]["g0_max"] - pc.VS_TREE_G0) / pref_g0)
        gs_cross_g0_std = math.sqrt((pc.ATTACK1_BENCHMARKS["std"]["g0_max"] - pc.VS_TREE_G0) / pref_g0)

        geom_rows.append(
            {
                "config": cname,
                "A": list(A_tup),
                "v_6": v6_val,
                "benchmark_g_s": gs_bm,
                "l_trace": l_trace,
                "converged_L36": ref36,
                "max_diff_L36_vs_L24": conv_diff,
                "benchmark_eft_4d": {
                    "g0_total": g0_bm,
                    "g2_total": g2_bm,
                    "g3_total": g3_bm,
                    "inside_attack1_no_j0_g0": bool(g0_bm <= pc.ATTACK1_BENCHMARKS["no_j0"]["g0_max"]),
                    "inside_no_j0_g2_R8": bool(g2_bm <= g2_noj0_r8),
                    "inside_no_j0_g2_R10": bool(g2_bm <= g2_noj0_r10),
                    "inside_attack1_pg_gap4_g0": bool(g0_bm <= pc.ATTACK1_BENCHMARKS["pg_gap4"]["g0_max"]),
                    "inside_attack1_std_g0": bool(g0_bm <= pc.ATTACK1_BENCHMARKS["std"]["g0_max"]),
                },
                "g_s_exit_thresholds": {
                    "g_s_cross_no_j0_g2_R8": gs_cross_g2_noj0_r8,
                    "g_s_cross_no_j0_g2_R10": gs_cross_g2_noj0_r10,
                    "g_s_cross_no_j0_g0": gs_cross_g0_noj0,
                    "g_s_cross_pg_gap4_g0": gs_cross_g0_gap4,
                    "g_s_cross_std_g0": gs_cross_g0_std,
                },
            }
        )

    return {"L_grid": l_list, "geometries": geom_rows}


def _eval_fw_rows_for_point(g_s: float, v6: float) -> List[Dict[str, Any]]:
    """Evaluate causal FW-B vs FW-flat broadening shifts at fixed (g_s, v_6)."""
    gn_mgap2 = pc.gn_mgap2_4d(g_s, v6)
    gamma_hh = (11.0 / 36.0) * gn_mgap2
    gamma_ot = (1.0 / (4.0 * math.pi * v6)) * (g_s ** 2)
    out: List[Dict[str, Any]] = []
    for br_name, gam in (("4d_optical_hh", gamma_hh), ("4d_ot_inclusive", gamma_ot)):
        k_res = {}
        for kname in ("FW-B", "FW-flat", "FW-flat-sym"):
            moms = _fw_moments_kernel(gam, kname)
            dg0_pct = 100.0 * (moms["E_mu_m3"] - 1.0)
            dg2_pct = 100.0 * (moms["E_mu_m5"] - 1.0)
            dg3_pct = 100.0 * (moms["E_mu_m6"] - 1.0)
            k_res[kname] = {
                "g0": pc.VS_TREE_G0 * moms["E_mu_m3"],
                "g2": pc.VS_TREE_G2 * moms["E_mu_m5"],
                "g3": pc.VS_TREE_G3 * moms["E_mu_m6"],
                "delta_g0_pct": dg0_pct,
                "delta_g2_pct": dg2_pct,
                "delta_g3_pct": dg3_pct,
            }
        out.append(
            {
                "g_s": float(g_s),
                "v_6": float(v6),
                "branch": br_name,
                "gamma_1_over_M1": gam,
                "analytic_flat_g0_pct_est": -100.0 * (6.0 / math.pi) * gam * math.log(1.0 / max(gam, 1e-12)),
                "kernels": k_res,
            }
        )
    return out


def run_fw_flat_vs_fw_b_comparison() -> Dict[str, Any]:
    """Compare FW-B (O(sqrt(gamma))) vs FW-flat (O(gamma*ln(1/gamma))) at fixed v_6=3.0 plus separate v_6=6.0 point."""
    gs_list = [0.05, 0.10, 0.25, pc.G_S_BENCHMARK, 0.65, 0.80]
    rows: List[Dict[str, Any]] = []
    for g_s in gs_list:
        rows.extend(_eval_fw_rows_for_point(float(g_s), pc.V6_BENCHMARK))
    return {
        "rows": rows,
        "large_area_v6_6_point": _eval_fw_rows_for_point(G_S_LARGE_AREA, V6_LARGE_AREA),
    }


def main() -> None:
    t0 = time.time()
    print("[Module 2d] Building R=8 and R=10 4D IR-smeared SDP systems...")
    sys8 = m2c._build_ir_smeared_system(R=8, p_max=0.995, p_ir=0.01)
    sys10 = m2c._build_ir_smeared_system(R=10, p_max=0.995, p_ir=0.01)

    # First check R=8 and R=10 no_j0 tree g2 baselines for Stage 2 genus-1 comparisons
    noj0_r8 = _solve_rescaled_sdp(sys8, sys8["v_pole"], 1, True, None, "no_j0", (0.0, 0.0), 1e-12, True)["obj_phys"]
    noj0_r10 = _solve_rescaled_sdp(sys10, sys10["v_pole"], 1, True, None, "no_j0", (0.0, 0.0), 3e-5, True)["obj_phys"]

    print("[Module 2d] Running SM vs MSSM (N_sp=244, M_SUSY=2TeV) vs Pure GR Clarabel bakeoff (R=8 & R=10)...")
    bakeoff_rows: List[Dict[str, Any]] = []
    m_bb = 1.80e18
    lam_bb = (m_bb / pc.M_PL_GEV) ** 2
    for theory in ("Pure_GR", "SM_plus_GR", "MSSM_plus_GR"):
        for mu_label, mu_val in (("0.1_M_new", 0.1 * m_bb), ("M_Z", pc.M_Z_GEV), ("H_0", H0_COSMIC_GEV)):
            row = _solve_bundle(sys8, theory, m_bb, mu_val, lam_bb, "std", 1e-12, True)
            row["benchmark"] = "BridgeB_1p80e18"
            row["mu_label"] = mu_label
            bakeoff_rows.append(row)

    # R=10 grid refinement check across Pure GR, SM, and MSSM at Bridge B mu in {0.1*M_new, M_Z, H_0}
    r10_refinement: List[Dict[str, Any]] = []
    for theory in ("Pure_GR", "SM_plus_GR", "MSSM_plus_GR"):
        for mu_label, mu_val in (("0.1_M_new", 0.1 * m_bb), ("M_Z", pc.M_Z_GEV), ("H_0", H0_COSMIC_GEV)):
            row = _solve_bundle(sys10, theory, m_bb, mu_val, lam_bb, "std", 3e-5, True)
            row["benchmark"] = "BridgeB_1p80e18_R10"
            row["mu_label"] = mu_label
            r10_refinement.append(row)

    # Wave 10 Pillar 2 benchmarks (M_s and M_gap)
    wave10_rows: List[Dict[str, Any]] = []
    for m_lbl, m_val in (("Wave10_Ms", pc.M_S_BENCHMARK_GEV), ("Wave10_Mgap", pc.M_GAP_BENCHMARK_GEV)):
        lam_w = (m_val / pc.M_PL_GEV) ** 2
        for theory in ("SM_plus_GR", "MSSM_plus_GR"):
            for mu_label, mu_v in (("0.1_M_new", 0.1 * m_val), ("H_0", H0_COSMIC_GEV)):
                row = _solve_bundle(sys8, theory, m_val, mu_v, lam_w, "std", 1e-12, True)
                row["benchmark"] = m_lbl
                row["mu_label"] = mu_label
                wave10_rows.append(row)

    # Also test SOC3 unscaled vs balanced_soc parity at Bridge B R=8 & R=10
    soc3_check_r8_k1 = _solve_bundle(sys8, "SM_plus_GR", m_bb, 0.1 * m_bb, lam_bb, "std", 1e-12, False)
    soc3_check_r10_k1 = _solve_bundle(sys10, "SM_plus_GR", m_bb, 0.1 * m_bb, lam_bb, "std", 3e-5, False)

    # Sensitivity check at R=10 (Bridge B, SM_plus_GR, mu=M_Z): svd_tol=3e-5 (42/46 rows) vs svd_tol=1e-8 (45/46 rows)
    v_rhs_sens, fl_sens, _, _ = _build_ir_rhs_and_floors(sys10, "SM_plus_GR", m_bb, pc.M_Z_GEV, lam_bb)
    r10_1e8_g0 = _solve_rescaled_sdp(sys10, v_rhs_sens, 0, True, lam_bb, "std", fl_sens, 1e-8, True)
    r10_1e8_g2 = _solve_rescaled_sdp(sys10, v_rhs_sens, 1, True, lam_bb, "std", fl_sens, 1e-8, True)
    r10_sm_mz_ref = next(r for r in r10_refinement if r["theory"] == "SM_plus_GR" and r["mu_label"] == "M_Z")
    r10_svd_sens = {
        "theory": "SM_plus_GR",
        "mu_label": "M_Z",
        "svd_tol_3e5": 3e-5,
        "svd_tol_3e5_rows_kept": r10_sm_mz_ref["svd_rows_kept"],
        "svd_rows_total": r10_sm_mz_ref["svd_rows_total"],
        "g0_max_3e5": r10_sm_mz_ref["g0_max"],
        "g2_max_3e5": r10_sm_mz_ref["g2_max"],
        "rel_eq_res_3e5": r10_sm_mz_ref["max_rel_eq_res"],
        "svd_tol_1e8": 1e-8,
        "svd_tol_1e8_rows_kept": r10_1e8_g0["svd_rows_kept"],
        "g0_max_1e8": r10_1e8_g0["obj_phys"],
        "g2_max_1e8": r10_1e8_g2["obj_phys"],
        "status_1e8": [r10_1e8_g0["status"], r10_1e8_g2["status"]],
        "rel_eq_res_1e8": max(r10_1e8_g0["rel_eq_res"], r10_1e8_g2["rel_eq_res"]),
    }

    print("[Module 2d] Running L=36 (T^2)^3 moduli/anisotropy scan & FW-flat vs FW-B broadening...")
    genus1_conv = run_genus1_moduli_and_l36(noj0_r8, noj0_r10)
    fw_comp = run_fw_flat_vs_fw_b_comparison()

    # Check loop-shifted Wave 10 Type II string point (tree + 4D genus-1 + 1-loop width shift) vs live 1-loop SDP bounds
    w10_mgap_lam = pc.gn_mgap2_4d(pc.G_S_BENCHMARK, pc.V6_BENCHMARK)
    sdp_w10_std_r8 = _solve_bundle(sys8, "SM_plus_GR", pc.M_GAP_BENCHMARK_GEV, pc.M_Z_GEV, w10_mgap_lam, "std", 1e-12, True)
    sdp_w10_noj0_r8 = _solve_bundle(sys8, "SM_plus_GR", pc.M_GAP_BENCHMARK_GEV, pc.M_Z_GEV, w10_mgap_lam, "no_j0", 1e-12, True)
    sdp_w10_std_r10 = _solve_bundle(sys10, "SM_plus_GR", pc.M_GAP_BENCHMARK_GEV, pc.M_Z_GEV, w10_mgap_lam, "std", 3e-5, True)
    sdp_w10_noj0_r10 = _solve_bundle(sys10, "SM_plus_GR", pc.M_GAP_BENCHMARK_GEV, pc.M_Z_GEV, w10_mgap_lam, "no_j0", 3e-5, True)

    g1_bm = next(r for r in genus1_conv["geometries"] if r["config"] == "Wave10_aniso_v6_3")["converged_L36"]
    dg0_g1 = 2.0 * math.pi * g1_bm["I_0"] * (pc.G_S_BENCHMARK ** 2)
    dg2_g1 = 2.0 * math.pi * g1_bm["I_E2"] * (pc.G_S_BENCHMARK ** 2)
    dg3_g1 = 2.0 * math.pi * g1_bm["I_D6R4_total"] * (pc.G_S_BENCHMARK ** 2)

    string_checks: List[Dict[str, Any]] = []
    fw_bm_rows = [r for r in fw_comp["rows"] if abs(r["g_s"] - pc.G_S_BENCHMARK) < 1e-6]
    for br_row in fw_bm_rows:
        for kname in ("FW-B", "FW-flat"):
            kd = br_row["kernels"][kname]
            g0_loop = kd["g0"] + dg0_g1
            g2_loop = kd["g2"] + dg2_g1
            g3_loop = kd["g3"] + dg3_g1
            a3_loop = abs(sdp_w10_std_r8["delta_a3_2loop"])
            in_r8_std = (
                sdp_w10_std_r8["g0_min"] <= g0_loop <= sdp_w10_std_r8["g0_max"]
                and sdp_w10_std_r8["g2_min"] <= g2_loop <= sdp_w10_std_r8["g2_max"]
                and a3_loop <= sdp_w10_std_r8["a3_max_soc"]
            )
            in_r8_noj0 = (
                sdp_w10_noj0_r8["g0_min"] <= g0_loop <= sdp_w10_noj0_r8["g0_max"]
                and sdp_w10_noj0_r8["g2_min"] <= g2_loop <= sdp_w10_noj0_r8["g2_max"]
                and a3_loop <= sdp_w10_noj0_r8["a3_max_soc"]
            )
            in_r10_noj0 = (
                sdp_w10_noj0_r10["g0_min"] <= g0_loop <= sdp_w10_noj0_r10["g0_max"]
                and sdp_w10_noj0_r10["g2_min"] <= g2_loop <= sdp_w10_noj0_r10["g2_max"]
                and a3_loop <= sdp_w10_noj0_r10["a3_max_soc"]
            )
            assert in_r8_std and in_r8_noj0 and in_r10_noj0
            string_checks.append(
                {
                    "branch": br_row["branch"],
                    "kernel": kname,
                    "g0_total": g0_loop,
                    "g2_total": g2_loop,
                    "g3_total": g3_loop,
                    "a3_2loop_abs": a3_loop,
                    "inside_R8_std_1loop": in_r8_std,
                    "inside_R8_noj0_1loop": in_r8_noj0,
                    "inside_R10_noj0_1loop": in_r10_noj0,
                }
            )

    elapsed = time.time() - t0
    payload = {
        "module": "module2d_sm_vs_mssm_1loop_sdp_and_genus1_convergence",
        "elapsed_sec": elapsed,
        "parameters": {
            "M_SUSY_GeV": M_SUSY_GEV,
            "H0_GeV": H0_COSMIC_GEV,
            "N_sp_MSSM": N_SP_MSSM,
            "C_SM_G0": C_SM_G0,
            "C_MSSM_G0": C_MSSM_G0,
            "noj0_tree_g2_R8": noj0_r8,
            "noj0_tree_g2_R10": noj0_r10,
        },
        "sm_vs_mssm_vs_pure_gr_sdp": {
            "bridgeB_R8_bakeoff": bakeoff_rows,
            "bridgeB_R10_refinement": r10_refinement,
            "wave10_pillar2_R8": wave10_rows,
            "soc3_k1_check_R8": soc3_check_r8_k1,
            "soc3_k1_check_R10": soc3_check_r10_k1,
            "r10_svd_tol_sensitivity": r10_svd_sens,
        },
        "loop_shifted_string_compatibility": {
            "bounds_R8_std": sdp_w10_std_r8,
            "bounds_R8_noj0": sdp_w10_noj0_r8,
            "bounds_R10_std": sdp_w10_std_r10,
            "bounds_R10_noj0": sdp_w10_noj0_r10,
            "evaluated_points": string_checks,
        },
        "genus1_moduli_and_L36": genus1_conv,
        "fw_flat_vs_fw_b_broadening": fw_comp,
    }
    out = pc.save_json_strict(OUT_JSON, payload)

    g_bm = next(r for r in genus1_conv["geometries"] if r["config"] == "Wave10_aniso_v6_3")
    g_v6_6 = next(r for r in genus1_conv["geometries"] if r["config"] == "Wave10_aniso_v6_6")
    sm_mz = next(r for r in bakeoff_rows if r["theory"] == "SM_plus_GR" and r["mu_label"] == "M_Z")
    mssm_mz = next(r for r in bakeoff_rows if r["theory"] == "MSSM_plus_GR" and r["mu_label"] == "M_Z")
    r10_sm_mz = next(r for r in r10_refinement if r["theory"] == "SM_plus_GR" and r["mu_label"] == "M_Z")
    max_r8_cross = max(r["cross_solve_a3_minus_sqrt_a3sq"] for r in bakeoff_rows)
    max_r10_cross = max(r["cross_solve_a3_minus_sqrt_a3sq"] for r in r10_refinement)
    fw_hh = next(r for r in fw_comp["rows"] if abs(r["g_s"] - pc.G_S_BENCHMARK) < 1e-6 and r["branch"] == "4d_optical_hh")
    pc.append_decision(
        "audit_fix",
        "Re-run Module 2d with leading-log dg2=0.0, fixed v_6=3.0 FW-flat sweep, and R=10 svd_tol sensitivity check",
        "Cross-pillar pro audit (07d1928c) flagged ungrounded dg2 proxy, mid-sweep v_6=3->6->3 jump, and 42/46 SVD row disclosure",
        f"max_R8_cross={max_r8_cross:.2e}, max_R10_cross={max_r10_cross:.2e}, SM_da3_MZ={sm_mz['delta_a3_2loop']:.3e}, MSSM_da3_MZ={mssm_mz['delta_a3_2loop']:.3e}, R10_1e8_g0={r10_svd_sens['g0_max_1e8']:.3f} ({r10_svd_sens['svd_tol_1e8_rows_kept']}/{r10_svd_sens['svd_rows_total']}), L36_diff={g_bm['max_diff_L36_vs_L24']:.2e}",
        f"PASS ({elapsed:.2f}s) -> {out.name}",
    )
    print(
        f"[Module 2d PASS ({elapsed:.2f}s)] "
        f"R8 max_cross={max_r8_cross:+.2e} vs K1={soc3_check_r8_k1['cross_solve_a3_minus_sqrt_a3sq']:+.2e} | "
        f"R10 max_cross={max_r10_cross:+.2e} | "
        f"R10 BridgeB SM_MZ g0={r10_sm_mz['g0_max']:.3f} vs R8={sm_mz['g0_max']:.3f} | "
        f"MSSM/SM da3(M_Z)={mssm_mz['delta_a3_2loop']:.2e}/{sm_mz['delta_a3_2loop']:.2e} | "
        f"L36-L24 max={g_bm['max_diff_L36_vs_L24']:.2e} | "
        f"v6=6 gs=0.7430 inside noj0_g2={g_v6_6['benchmark_eft_4d']['inside_no_j0_g2_R8']} | "
        f"FW-flat hh dg0={fw_hh['kernels']['FW-flat']['delta_g0_pct']:.3f}% vs FW-B={fw_hh['kernels']['FW-B']['delta_g0_pct']:.3f}%"
    )


if __name__ == "__main__":
    main()
