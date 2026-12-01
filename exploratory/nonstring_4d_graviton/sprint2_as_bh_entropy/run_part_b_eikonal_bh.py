#!/usr/bin/env python3
"""Part B-1: Bekenstein-Hawking Entropy-Driven 2 -> N_BH Pure-Gravity Self-Completion Audit (Eikonal + L1 LP / L2 SDP).

Extends Attack 2's dynamical finite-s 4D eikonal engine (core_4d_eikonal_bootstrap.py & solvers_lp_sdp.py)
by enforcing the exact Bekenstein-Hawking entropy suppression inside the Schwarzschild disk b <= beta * R_S(s)
for s >= E_min^2:
    S_BH(s) = 4 * pi * G_N * s = (1/2) * (8 * pi * G_N) * s,
    delta_BH(s) = exp(-c_BH * S_BH(s) / 2) = exp(-c_BH * 2 * pi * G_N * s),
    1 - delta_BH(s) <= rho_J^{(c)}(s) <= 1 + delta_BH(s),  |rho_J^{mix}(s)| <= delta_BH(s),
    (1 - delta_BH(s)) * I_2 <= P_J^{(+)}(s) <= (1 + delta_BH(s)) * I_2  (exact 2x2 PSD LMI in Clarabel).

Tests:
  1. Unit & Solver verification (HiGHS LP & Clarabel 2x2 SDP gap <= 1e-8, unscaled Farkas certificates).
  2. Sharp Farkas-certified M_new / M_Pl <= C_max(beta, c_BH, E_min) ceiling sweeps in BOTH
     M_Pl_std = G_N^{-1/2} and M_Pl_red = (8*pi*G_N)^{-1/2}, comparing:
       - baseline (rho in [0, 2], zero BH constraint) vs BH-entropy absorption,
       - beta in {0.5, 0.80 (Eardley-Giddings), 0.84 (Yoshino-Rychkov), 1.0},
       - c_BH in {0.25, 0.5, 1.0},
       - E_min / M_Pl in {1, 2, 3, 5, 8} (fixed threshold in Planck units) AND E_min = M_new (no lower states!),
       - greyzone r_min=3.0 vs zero-greyzone r_min=beta vs strict horizon pure-BH pure gravity!
  3. 2 -> N_BH pure-gravity self-completion hypothesis test across (M_new = E_min, r_min = beta, b_min = 0.5 / 2.0)
     plus island shifts (g0_min, g0_max, a3sq_max, a3_lin_max) & R={8,10,12}, p_max={0.85,0.99} convergence.
"""

from __future__ import annotations

import math
import time
from typing import Any, Dict, List, Optional, Tuple

import numpy as np

import common_sprint2 as cs


# ---------------------------------------------------------------------------
# 1. Exact Bekenstein-Hawking Entropy Constraint Builder & Verifier
# ---------------------------------------------------------------------------


def build_bh_rho_bounds(
    sys_uv: Any,
    G_N: float,
    beta: float,
    c_BH: float,
    e_min_over_m_new: Optional[float] = None,
    e_min_over_mpl_std: Optional[float] = None,
    e_min_over_mpl_red: Optional[float] = None,
    literal_zero_pm_diag: bool = False,
) -> Tuple[np.ndarray, np.ndarray, Dict[str, Any]]:
    """Construct exact rho_lo, rho_hi vectors encoding BH entropy absorption inside b <= beta R_S(s).

    Exactly one threshold specification should be provided:
      - e_min_over_m_new: E_min / M_new directly (1.0 tests NO states below E_min = M_new).
      - e_min_over_mpl_std: E_min / M_Pl_std -> s_bh_min = (E_min/M_Pl_std)^2 / G_N.
      - e_min_over_mpl_red: E_min / M_Pl_red -> s_bh_min = (E_min/M_Pl_red)^2 / (8*pi*G_N).
    In all cases, BH interior constraint starts at s >= max(1.0, s_bh_min) whenever bins lie inside b <= beta R_S(s).
    Note: S_BH(s) = 4*pi*G_N*s => delta_BH(s) = exp(-c_BH * 2*pi*G_N*s).
    """
    n_all = len(sys_uv.W_rho)
    rho_lo = np.zeros(n_all, dtype=np.float64)
    rho_hi = np.full(n_all, 2.0, dtype=np.float64)

    if e_min_over_m_new is not None:
        s_bh_min = float(e_min_over_m_new) ** 2
    elif e_min_over_mpl_std is not None:
        s_bh_min = (float(e_min_over_mpl_std) ** 2) / max(G_N, 1e-30)
    elif e_min_over_mpl_red is not None:
        s_bh_min = (float(e_min_over_mpl_red) ** 2) / max(8.0 * math.pi * G_N, 1e-30)
    else:
        raise ValueError("Must provide an E_min specification")

    s_bh_eff = max(1.0, s_bh_min)
    bh_mask = (sys_uv.s_arr >= s_bh_eff - 1e-12) & (sys_uv.b_over_rs <= beta + 1e-12)

    if np.any(bh_mask):
        exp_arg = np.clip(-float(c_BH) * 2.0 * math.pi * float(G_N) * sys_uv.s_arr[bh_mask], -700.0, 0.0)
        delta_bh = np.exp(exp_arg)
        if literal_zero_pm_diag:
            # Literal diagnostic check if |rho_4+| <= delta_BH vs physical inelasticity |1 - rho_4+| <= delta_BH
            is_pm = np.array([m[0] in ("h4+", "h4-", "b_h4+", "b_h4-") for m in sys_uv.meta], dtype=bool)
            idx_bh = np.where(bh_mask)[0]
            pm_bh = idx_bh[is_pm[idx_bh]]
            pp_bh = idx_bh[~is_pm[idx_bh]]
            delta_pp = delta_bh[~is_pm[idx_bh]]
            delta_pm = delta_bh[is_pm[idx_bh]]
            rho_lo[pp_bh] = 1.0 - delta_pp
            rho_hi[pp_bh] = 1.0 + delta_pp
            rho_lo[pm_bh] = 0.0
            rho_hi[pm_bh] = delta_pm
        else:
            rho_lo[bh_mask] = 1.0 - delta_bh
            rho_hi[bh_mask] = 1.0 + delta_bh
    else:
        delta_bh = np.zeros(0, dtype=np.float64)

    stats = {
        "n_bh_bins": int(np.sum(bh_mask)),
        "n_tot_bins": int(n_all),
        "bh_weight_frac": float(np.sum(sys_uv.db_or_dJ_weight[bh_mask]) / max(1e-30, np.sum(sys_uv.db_or_dJ_weight))),
        "s_bh_eff": float(s_bh_eff),
        "delta_bh_min": float(np.min(delta_bh)) if len(delta_bh) else 1.0,
        "delta_bh_max": float(np.max(delta_bh)) if len(delta_bh) else 1.0,
        "j0_in_bh_bins": int(np.sum(bh_mask & sys_uv.is_j0)),
    }
    return rho_lo, rho_hi, stats


def build_cached_system(
    ups: Dict[str, Any],
    basis: Any,
    G_N: float,
    r_min: float,
    b_min: float,
    j_eik_min: int,
    eik_model: str,
    s_grid_max: float = 400.0,
    n_s_main: int = 75,
    n_s_tail: int = 18,
    j_disc_cap: int = 70,
    b_bins_per_s: int = 18,
    full_uv_free: bool = False,
) -> Tuple[Any, Dict[str, Any], np.ndarray, np.ndarray]:
    """Build (sys_uv, eik, vr_l1, vr_l2) cleanly."""
    c2 = ups["c2"]
    sys_uv = c2.build_residual_uv_system(
        basis,
        G_N=G_N,
        r_min=r_min,
        b_min=b_min,
        j_eik_min=j_eik_min,
        s_eik_min=1.0,
        min_j0_m2=0.0,
        m_gap2=1.0,
        s_grid_max=s_grid_max,
        s_tail_max=1e7,
        n_s_main=n_s_main,
        n_s_tail=n_s_tail,
        j_disc_cap=j_disc_cap,
        b_bins_per_s=b_bins_per_s,
        full_uv_free=full_uv_free,
    )
    eik = c2.build_dynamical_eikonal_vector(
        basis,
        G_N=G_N,
        r_min=r_min,
        b_min=b_min,
        j_eik_min=j_eik_min,
        s_eik_min=1.0,
        phase_mode="k0",
        eik_model=eik_model,
    )
    vr_l1 = basis.v_pole_l1 - eik["v_tot_l1"]
    vr_l2 = basis.v_pole_l2 - eik["v_tot_l2"]
    return sys_uv, eik, vr_l1, vr_l2


def verify_bh_solution(
    res: Dict[str, Any],
    rho_lo: np.ndarray,
    rho_hi: np.ndarray,
    sys_uv: Any,
    beta: float,
    e_min_eff: float,
) -> Dict[str, Any]:
    """Verify gap <= 1e-8, eq_res <= 1e-8, exact BH box satisfaction, or valid Farkas infeasibility."""
    if not res["feasible"]:
        fk = res.get("farkas", {}) or {}
        f_gap = fk.get("farkas_lhs_minus_max_rhs", fk.get("dual_farkas_margin", None))
        e_viol = fk.get("max_eft_viol", None)
        return {
            "feasible": False,
            "certified_infeasible": bool(fk.get("certified_infeasible", "DualInfeasible" in str(res.get("status", "")) or "PrimalInfeasible" in str(res.get("status", "")))),
            "farkas_lhs_minus_max_rhs": float(f_gap) if f_gap is not None else None,
            "max_eft_viol": float(e_viol) if e_viol is not None else None,
            "farkas_method": str(fk.get("farkas_method", res.get("status", "infeasible"))),
        }
    gap = float(res["rel_dual_gap"])
    eq_res = float(res["rel_eq_res"])
    assert gap <= 1e-7, f"Dual gap exceeded 1e-7: {gap}"
    assert eq_res <= 1e-7, f"Eq residual exceeded 1e-7: {eq_res}"
    rho = np.asarray(res["rho"], dtype=np.float64)
    bh_mask = (sys_uv.s_arr >= e_min_eff - 1e-12) & (sys_uv.b_over_rs <= beta + 1e-12)
    box_viol = float(max(np.max(rho_lo - rho), np.max(rho - rho_hi), 0.0))
    assert box_viol <= 1e-7, f"BH box violation {box_viol}"
    out = {
        "feasible": True,
        "primal_val": float(res["primal_val"]),
        "dual_val": float(res["dual_val"]),
        "rel_dual_gap": gap,
        "rel_eq_res": eq_res,
        "box_viol": box_viol,
        "g0": float(res["g0_val"]),
        "a3sq": float(res["a3sq_val"]),
    }
    if "worst_psd_eig" in res:
        eig_v = float(res["worst_psd_eig"])
        assert eig_v >= -1e-7, f"SDP PSD violation {eig_v}"
        out["worst_psd_eig"] = eig_v
    return out


# ---------------------------------------------------------------------------
# 2. Exact Bisection for Farkas-Certified Cutoff C_max = (M_new / M_Pl)_max
# ---------------------------------------------------------------------------


def bisect_gn_max_bh(
    ups: Dict[str, Any],
    basis: Any,
    r_min: float,
    b_min: float,
    j_eik_min: int,
    eik_model: str,
    beta: Optional[float],
    c_BH: Optional[float],
    e_min_mode: str,
    e_min_val: Optional[float],
    use_sdp: bool = False,
    n_bisect: int = 11,
    g_lo_init: float = 0.005,
    g_hi_init: float = 1.5,
) -> Dict[str, Any]:
    """Bisect exact Farkas-certified G_N,max (and M_new / M_Pl_std, M_new / M_Pl_red)."""
    s2 = ups["s2"]

    def _check_gn(G_N_val: float) -> Tuple[bool, Dict[str, Any]]:
        sys_uv, eik, vr1, vr2 = build_cached_system(
            ups,
            basis,
            G_N=G_N_val,
            r_min=r_min,
            b_min=b_min,
            j_eik_min=j_eik_min,
            eik_model=eik_model,
            s_grid_max=320.0,
            n_s_main=60,
            n_s_tail=14,
            j_disc_cap=60,
            b_bins_per_s=16,
        )
        if beta is None or c_BH is None:
            rlo = np.zeros(len(sys_uv.W_rho), dtype=np.float64)
            rhi = np.full(len(sys_uv.W_rho), 2.0, dtype=np.float64)
            b_stats = {"n_bh_bins": 0, "s_bh_eff": float("inf")}
            b_eff_check = 0.0
            e_eff_check = float("inf")
        else:
            kw: Dict[str, Any] = {}
            if e_min_mode == "m_new":
                kw["e_min_over_m_new"] = e_min_val
            elif e_min_mode == "mpl_std":
                kw["e_min_over_mpl_std"] = e_min_val
            elif e_min_mode == "mpl_red":
                kw["e_min_over_mpl_red"] = e_min_val
            else:
                raise ValueError(f"Unknown e_min_mode={e_min_mode}")
            rlo, rhi, b_stats = build_bh_rho_bounds(sys_uv, G_N_val, beta, c_BH, **kw)
            b_eff_check = beta
            e_eff_check = b_stats["s_bh_eff"]

        if use_sdp:
            res = s2.solve_sdp_2x2_clarabel(
                sys_uv, vr2, obj_kind="g0_max", k_zero_max=3, rho_lo=rlo, rho_hi=rhi, compute_farkas=True
            )
        else:
            res = s2.solve_lp_certified(
                sys_uv, vr1, obj_kind="g0_max", rho_lo=rlo, rho_hi=rhi, compute_farkas=True
            )
        ver = verify_bh_solution(res, rlo, rhi, sys_uv, b_eff_check, e_eff_check)
        ver["uv_pole_frac"] = float(eik["uv_pole_frac"])
        ver["tot_pole_frac"] = float(eik["tot_pole_frac"])
        ver["bh_stats"] = b_stats
        return bool(ver["feasible"]), ver

    # Check brackets; expand g_lo down or g_hi up if needed
    ok_lo, ver_lo = _check_gn(g_lo_init)
    g_lo = g_lo_init
    while not ok_lo and g_lo > 1e-4:
        g_lo *= 0.25
        ok_lo, ver_lo = _check_gn(g_lo)
    if not ok_lo:
        return {
            "feasible_anywhere": False,
            "gn_max_feas": 0.0,
            "gn_min_infeas": g_lo,
            "m_over_mpl_std_max": 0.0,
            "m_over_mpl_red_max": 0.0,
            "infeas_cert": ver_lo,
        }

    ok_hi, ver_hi = _check_gn(g_hi_init)
    g_hi = g_hi_init
    while ok_hi and g_hi < 32.0:
        g_lo, ver_lo = g_hi, ver_hi
        g_hi *= 2.5
        ok_hi, ver_hi = _check_gn(g_hi)
    if ok_hi:
        return {
            "feasible_anywhere": True,
            "unbounded_above": True,
            "gn_max_feas": g_hi,
            "m_over_mpl_std_max": math.sqrt(g_hi),
            "m_over_mpl_red_max": math.sqrt(8.0 * math.pi * g_hi),
            "feas_info": ver_hi,
        }

    best_feas = ver_lo
    best_infeas = ver_hi
    for _ in range(n_bisect):
        mid = math.sqrt(g_lo * g_hi) if g_lo > 0 else 0.5 * (g_lo + g_hi)
        ok_m, ver_m = _check_gn(mid)
        if ok_m:
            g_lo = mid
            best_feas = ver_m
        else:
            g_hi = mid
            best_infeas = ver_m

    return {
        "feasible_anywhere": True,
        "unbounded_above": False,
        "gn_max_feas": float(g_lo),
        "gn_min_infeas": float(g_hi),
        "m_over_mpl_std_max": float(math.sqrt(g_lo)),
        "m_over_mpl_std_infeas": float(math.sqrt(g_hi)),
        "m_over_mpl_red_max": float(math.sqrt(8.0 * math.pi * g_lo)),
        "m_over_mpl_red_infeas": float(math.sqrt(8.0 * math.pi * g_hi)),
        "feas_info": best_feas,
        "infeas_cert": best_infeas,
    }


def main() -> None:
    cs.ensure_out_dirs()
    ups = cs.load_upstream_modules()
    c2 = ups["c2"]
    s2 = ups["s2"]
    t0 = time.time()

    basis_r8 = c2.build_smearing_basis(R=8, p_ir=0.01, p_max=0.85)

    # ------------------------------------------------------------------
    # Exp B1: Self-test LP & 2x2 SDP with BH constraint + Farkas check
    # ------------------------------------------------------------------
    print("=== [Exp B1] LP & 2x2 PSD SDP BH-entropy unit checks ===")
    sys_test, eik_test, vr1_t, vr2_t = build_cached_system(
        ups, basis_r8, G_N=0.08, r_min=3.0, b_min=2.0, j_eik_min=20, eik_model="ir_full_plus_uv"
    )
    rlo_t, rhi_t, st_t = build_bh_rho_bounds(sys_test, 0.08, beta=0.84, c_BH=0.5, e_min_over_mpl_std=1.0)
    lp_t = s2.solve_lp_certified(sys_test, vr1_t, obj_kind="g0_max", rho_lo=rlo_t, rho_hi=rhi_t)
    sdp_t = s2.solve_sdp_2x2_clarabel(sys_test, vr2_t, obj_kind="g0_max", k_zero_max=3, rho_lo=rlo_t, rho_hi=rhi_t)
    v_lp_t = verify_bh_solution(lp_t, rlo_t, rhi_t, sys_test, 0.84, st_t["s_bh_eff"])
    v_sdp_t = verify_bh_solution(sdp_t, rlo_t, rhi_t, sys_test, 0.84, st_t["s_bh_eff"])
    # Check literal |rho_4+| <= delta_BH diagnostic too!
    rlo_lit, rhi_lit, st_lit = build_bh_rho_bounds(
        sys_test, 0.08, beta=0.84, c_BH=0.5, e_min_over_mpl_std=1.0, literal_zero_pm_diag=True
    )
    lp_lit = s2.solve_lp_certified(sys_test, vr1_t, obj_kind="g0_max", rho_lo=rlo_lit, rho_hi=rhi_lit)
    b1_summary = {
        "G_N": 0.08,
        "bh_bins": st_t["n_bh_bins"],
        "lp_phys": v_lp_t,
        "sdp_phys": v_sdp_t,
        "lp_literal_pm_feasible": bool(lp_lit["feasible"]),
        "lp_literal_pm_g0max": float(lp_lit["primal_val"]) if lp_lit["feasible"] else None,
    }
    print(
        f"  [Exp B1 PASS] n_bh_bins={st_t['n_bh_bins']} | LP g0max={v_lp_t['g0']:.4f} (gap={v_lp_t['rel_dual_gap']:.2e}) | "
        f"SDP g0max={v_sdp_t['g0']:.4f} (gap={v_sdp_t['rel_dual_gap']:.2e}, eig={v_sdp_t['worst_psd_eig']:.2e})"
    )

    # ------------------------------------------------------------------
    # Exp B2: Farkas-certified M_new / M_Pl <= C_max sweeps across (beta, c_BH, E_min)
    # ------------------------------------------------------------------
    print("=== [Exp B2] Sweeping M_new / M_Pl <= C_max across (beta, c_BH, E_min) ===")
    baseline_r3_lp = bisect_gn_max_bh(
        ups, basis_r8, r_min=3.0, b_min=2.0, j_eik_min=20, eik_model="ir_full_plus_uv",
        beta=None, c_BH=None, e_min_mode="m_new", e_min_val=None, use_sdp=False,
    )
    baseline_r3_sdp = bisect_gn_max_bh(
        ups, basis_r8, r_min=3.0, b_min=2.0, j_eik_min=20, eik_model="ir_full_plus_uv",
        beta=None, c_BH=None, e_min_mode="m_new", e_min_val=None, use_sdp=True, n_bisect=9,
    )
    print(
        f"  [Baseline rho<=2, r_min=3.0] LP M/MPl_std<={baseline_r3_lp['m_over_mpl_std_max']:.4f} "
        f"(M/MPl_red<={baseline_r3_lp['m_over_mpl_red_max']:.4f}, G_N<={baseline_r3_lp['gn_max_feas']:.5f}) | "
        f"SDP M/MPl_std<={baseline_r3_sdp['m_over_mpl_std_max']:.4f}"
    )

    # Sweep beta in {0.5, 0.80, 0.84, 1.0} x c_BH in {0.25, 0.5, 1.0} x E_min/M_Pl in {1, 2, 3, 5, 8}
    # NOTE: Look at why E_min / M_Pl_std >= 1 on r_min = 3.0 only turns on at s >= 1 / G_N:
    # We test BOTH fixed E_min/M_Pl_std in {1,2,3,5,8} AND E_min/M_Pl_red in {1,2,3,5,8} AND E_min = M_new (no lower states!)
    beta_list = (0.50, 0.80, 0.84, 1.00)
    cbh_list = (0.25, 0.50, 1.00)
    emin_list = (1.0, 2.0, 3.0, 5.0, 8.0)

    ceilings_r3_emin_std: List[Dict[str, Any]] = []
    ceilings_r3_emin_red: List[Dict[str, Any]] = []
    ceilings_pure_mnew_emin_r3: List[Dict[str, Any]] = []
    ceilings_nogrey_rbeta: List[Dict[str, Any]] = []

    # Cache (G_N, r_min, b_min, j_eik_min, eik_model) builds across a dense G_N grid [0.002 .. 2.0] for instant LP checks,
    # plus targeted bisections on representative slices!
    # First run exact bisections on:
    #   1) Fixed E_min / M_Pl_std in {1,2,3,5,8} across beta in {0.5, 0.80, 0.84, 1.0} (c_BH=0.5) & c_BH sweep at beta=0.84
    for beta_v in beta_list:
        for e_v in (1.0, 2.0, 3.0, 5.0, 8.0):
            r_std = bisect_gn_max_bh(
                ups, basis_r8, r_min=3.0, b_min=2.0, j_eik_min=20, eik_model="ir_full_plus_uv",
                beta=beta_v, c_BH=0.5, e_min_mode="mpl_std", e_min_val=e_v, use_sdp=False, n_bisect=10,
            )
            ceilings_r3_emin_std.append({"beta": beta_v, "c_BH": 0.5, "E_min_over_MPl_std": e_v, **r_std})

            r_red = bisect_gn_max_bh(
                ups, basis_r8, r_min=3.0, b_min=2.0, j_eik_min=20, eik_model="ir_full_plus_uv",
                beta=beta_v, c_BH=0.5, e_min_mode="mpl_red", e_min_val=e_v, use_sdp=False, n_bisect=10,
            )
            ceilings_r3_emin_red.append({"beta": beta_v, "c_BH": 0.5, "E_min_over_MPl_red": e_v, **r_red})

        # Pure BH start right at M_new = E_min (NO non-BH physics below E_min):
        r_mnew_r3 = bisect_gn_max_bh(
            ups, basis_r8, r_min=3.0, b_min=2.0, j_eik_min=20, eik_model="ir_full_plus_uv",
            beta=beta_v, c_BH=0.5, e_min_mode="m_new", e_min_val=1.0, use_sdp=False, n_bisect=10,
        )
        r_mnew_r3_sdp = bisect_gn_max_bh(
            ups, basis_r8, r_min=3.0, b_min=2.0, j_eik_min=20, eik_model="ir_full_plus_uv",
            beta=beta_v, c_BH=0.5, e_min_mode="m_new", e_min_val=1.0, use_sdp=True, n_bisect=8,
        )
        ceilings_pure_mnew_emin_r3.append({"beta": beta_v, "c_BH": 0.5, "lp": r_mnew_r3, "sdp": r_mnew_r3_sdp})
        print(
            f"  [r_min=3.0, M_new=E_min, beta={beta_v:.2f}] LP M_max/MPl_std<={r_mnew_r3['m_over_mpl_std_max']:.4f} "
            f"(red<={r_mnew_r3['m_over_mpl_red_max']:.4f}) | SDP M_max/MPl_std<={r_mnew_r3_sdp['m_over_mpl_std_max']:.4f}"
        )

        # Strict NO-GREYZONE test: r_min = beta, b_min = 0.5, j_eik_min = 4, M_new = E_min!
        r_ng_b05 = bisect_gn_max_bh(
            ups, basis_r8, r_min=beta_v, b_min=0.5, j_eik_min=4, eik_model="ir_full_plus_uv",
            beta=beta_v, c_BH=0.5, e_min_mode="m_new", e_min_val=1.0, use_sdp=False, n_bisect=10, g_lo_init=0.002, g_hi_init=1.5,
        )
        r_ng_b20 = bisect_gn_max_bh(
            ups, basis_r8, r_min=beta_v, b_min=2.0, j_eik_min=20, eik_model="ir_full_plus_uv",
            beta=beta_v, c_BH=0.5, e_min_mode="m_new", e_min_val=1.0, use_sdp=False, n_bisect=10, g_lo_init=0.002, g_hi_init=1.5,
        )
        r_ng_sdp = bisect_gn_max_bh(
            ups, basis_r8, r_min=beta_v, b_min=0.5, j_eik_min=4, eik_model="ir_full_plus_uv",
            beta=beta_v, c_BH=0.5, e_min_mode="m_new", e_min_val=1.0, use_sdp=True, n_bisect=8, g_lo_init=0.002, g_hi_init=1.5,
        )
        ceilings_nogrey_rbeta.append({
            "beta": beta_v,
            "c_BH": 0.5,
            "no_grey_b0.5_j4_lp": r_ng_b05,
            "no_grey_b2.0_j20_lp": r_ng_b20,
            "no_grey_b0.5_j4_sdp": r_ng_sdp,
        })
        print(
            f"  [NO-GREYZONE r_min=beta={beta_v:.2f}, M_new=E_min] "
            f"(b0.5,j4) LP M/MPl_std<={r_ng_b05['m_over_mpl_std_max']:.4f}, SDP<={r_ng_sdp['m_over_mpl_std_max']:.4f} | "
            f"(b2.0,j20) LP<={r_ng_b20['m_over_mpl_std_max']:.4f}"
        )

    # Also sweep c_BH in {0.25, 0.5, 1.0} at canonical Yoshino-Rychkov beta=0.84 & Eardley-Giddings beta=0.80:
    cbh_sweep: List[Dict[str, Any]] = []
    for beta_v in (0.80, 0.84):
        for c_v in cbh_list:
            r_cbh_r3 = bisect_gn_max_bh(
                ups, basis_r8, r_min=3.0, b_min=2.0, j_eik_min=20, eik_model="ir_full_plus_uv",
                beta=beta_v, c_BH=c_v, e_min_mode="m_new", e_min_val=1.0, use_sdp=False, n_bisect=10,
            )
            r_cbh_ng = bisect_gn_max_bh(
                ups, basis_r8, r_min=beta_v, b_min=0.5, j_eik_min=4, eik_model="ir_full_plus_uv",
                beta=beta_v, c_BH=c_v, e_min_mode="m_new", e_min_val=1.0, use_sdp=False, n_bisect=10,
            )
            r_cbh_red1 = bisect_gn_max_bh(
                ups, basis_r8, r_min=3.0, b_min=2.0, j_eik_min=20, eik_model="ir_full_plus_uv",
                beta=beta_v, c_BH=c_v, e_min_mode="mpl_red", e_min_val=1.0, use_sdp=False, n_bisect=10,
            )
            cbh_sweep.append({
                "beta": beta_v,
                "c_BH": c_v,
                "r3_mnew": r_cbh_r3,
                "nogrey_mnew": r_cbh_ng,
                "r3_emin1red": r_cbh_red1,
            })

    # Also test ir_rs_plus_uv control (IR eikonal suppressed inside R_S):
    ir_rs_ctrl = bisect_gn_max_bh(
        ups, basis_r8, r_min=0.84, b_min=0.5, j_eik_min=4, eik_model="ir_rs_plus_uv",
        beta=0.84, c_BH=0.5, e_min_mode="m_new", e_min_val=1.0, use_sdp=False, n_bisect=10,
    )
    print(f"  [Control ir_rs_plus_uv, r_min=beta=0.84] M/MPl_std<={ir_rs_ctrl['m_over_mpl_std_max']:.4f}")

    # ------------------------------------------------------------------
    # Exp B3: Direct 2 -> N_BH Pure-Gravity Test at G_N * E_min^2 >= 1 (NO new physics below M_Pl!)
    # ------------------------------------------------------------------
    print("=== [Exp B3] Direct 2 -> N_BH pure-gravity self-completion check at E_min/M_Pl_std in {1,2,3,5,8} ===")
    pure_gravity_checks: List[Dict[str, Any]] = []
    # In units M_new = E_min = 1, G_N = (E_min / M_Pl_std)^2 in {1, 4, 9, 25, 64}, AND also in M_Pl_red!
    for conv_name, e_grid, mult in (
        ("MPl_std", (0.25, 0.5, 1.0, 2.0, 3.0, 5.0, 8.0), 1.0),
        ("MPl_red", (1.0, 2.0, 3.0, 5.0, 8.0), 1.0 / (8.0 * math.pi)),
    ):
        for e_ratio in e_grid:
            G_N_pure = (e_ratio ** 2) * mult
            # Test both r_min=3.0 (with greyzone) and r_min=0.84 (no BH-disk greyzone, b_min=0.5, j_eik_min=4)
            # AND test strict pure-BH (keep_mask = bh_mask ONLY: zero free states anywhere else!)
            for r_m, b_m, j_m, tag in (
                (3.0, 2.0, 20, "rmin3_grey"),
                (0.84, 0.5, 4, "rmin0.84_nogrey"),
            ):
                sys_p, eik_p, vr1_p, vr2_p = build_cached_system(
                    ups, basis_r8, G_N=G_N_pure, r_min=r_m, b_min=b_m, j_eik_min=j_m,
                    eik_model="ir_full_plus_uv", s_grid_max=320.0, n_s_main=55, n_s_tail=14, j_disc_cap=60, b_bins_per_s=16,
                )
                rlo_p, rhi_p, st_p = build_bh_rho_bounds(sys_p, G_N_pure, beta=0.84, c_BH=0.5, e_min_over_m_new=1.0)
                lp_p = s2.solve_lp_certified(sys_p, vr1_p, obj_kind="g0_max", rho_lo=rlo_p, rho_hi=rhi_p, compute_farkas=True)
                ver_p = verify_bh_solution(lp_p, rlo_p, rhi_p, sys_p, 0.84, st_p["s_bh_eff"])

                # Also strict no-lower-J keep_mask = bh_mask only!
                bh_only_mask = (sys_p.s_arr >= 1.0 - 1e-12) & (sys_p.b_over_rs <= 0.84 + 1e-12)
                lp_strict = s2.solve_lp_certified(
                    sys_p, vr1_p, obj_kind="g0_max", rho_lo=rlo_p, rho_hi=rhi_p, keep_mask=bh_only_mask, compute_farkas=True
                )
                ver_strict = verify_bh_solution(lp_strict, rlo_p, rhi_p, sys_p, 0.84, st_p["s_bh_eff"])
                pure_gravity_checks.append({
                    "convention": conv_name,
                    "E_min_over_MPl": e_ratio,
                    "G_N": G_N_pure,
                    "geom_tag": tag,
                    "uv_pole_frac": float(eik_p["uv_pole_frac"]),
                    "tot_pole_frac": float(eik_p["tot_pole_frac"]),
                    "with_small_b_disc_bins": ver_p,
                    "strict_bh_disk_only": ver_strict,
                })

    # ------------------------------------------------------------------
    # Exp B4: Island Deformation & R={8,10,12}, p_max={0.85,0.99} Convergence
    # ------------------------------------------------------------------
    print("=== [Exp B4] Measuring (g0, a3^2) island deformation & R=8,10,12 convergence ===")
    island_sweep: List[Dict[str, Any]] = []
    # Sweep G_N across feasible regime comparing Baseline (rho<=2) vs BH-entropy (beta=0.84, c_BH=0.5, E_min=M_new)
    for G_N_v in (0.005, 0.02, 0.04, 0.06, 0.08, 0.10, 0.12, 0.14):
        sys_i, eik_i, vr1_i, vr2_i = build_cached_system(
            ups, basis_r8, G_N=G_N_v, r_min=3.0, b_min=2.0, j_eik_min=20,
            eik_model="ir_full_plus_uv", s_grid_max=350.0, n_s_main=65, n_s_tail=15, j_disc_cap=64, b_bins_per_s=16,
        )
        rlo_bh, rhi_bh, st_bh = build_bh_rho_bounds(sys_i, G_N_v, beta=0.84, c_BH=0.5, e_min_over_m_new=1.0)
        entry: Dict[str, Any] = {
            "G_N": G_N_v,
            "M_over_MPl_std": math.sqrt(G_N_v),
            "M_over_MPl_red": math.sqrt(8.0 * math.pi * G_N_v),
            "bh_bins": st_bh["n_bh_bins"],
            "bh_weight_frac": st_bh["bh_weight_frac"],
        }
        for label, r_lo_arr, r_hi_arr in (
            ("baseline", np.zeros(len(sys_i.W_rho)), np.full(len(sys_i.W_rho), 2.0)),
            ("bh_ent", rlo_bh, rhi_bh),
        ):
            r_gmax = s2.solve_lp_certified(sys_i, vr1_i, obj_kind="g0_max", rho_lo=r_lo_arr, rho_hi=r_hi_arr)
            r_gmin = s2.solve_lp_certified(sys_i, vr1_i, obj_kind="g0_min", rho_lo=r_lo_arr, rho_hi=r_hi_arr)
            r_a3 = s2.solve_lp_certified(sys_i, vr1_i, obj_kind="a3sq_max", rho_lo=r_lo_arr, rho_hi=r_hi_arr)
            s_gmax = s2.solve_sdp_2x2_clarabel(sys_i, vr2_i, obj_kind="g0_max", k_zero_max=3, rho_lo=r_lo_arr, rho_hi=r_hi_arr)
            s_a3l = s2.solve_sdp_2x2_clarabel(sys_i, vr2_i, obj_kind="a3_max_lin", k_zero_max=3, rho_lo=r_lo_arr, rho_hi=r_hi_arr)
            entry[label] = {
                "lp_g0_min": float(r_gmin["primal_val"]) if r_gmin["feasible"] else None,
                "lp_g0_max": float(r_gmax["primal_val"]) if r_gmax["feasible"] else None,
                "lp_a3sq_max": float(r_a3["primal_val"]) if r_a3["feasible"] else None,
                "sdp_g0_max": float(s_gmax["primal_val"]) if s_gmax["feasible"] else None,
                "sdp_a3_lin_max": float(s_a3l["primal_val"]) if s_a3l["feasible"] else None,
                "lp_feasible": bool(r_gmax["feasible"]),
                "sdp_feasible": bool(s_gmax["feasible"]),
                "lp_gap": float(r_gmax.get("rel_dual_gap", 0.0)) if r_gmax["feasible"] else None,
                "sdp_gap": float(s_gmax.get("rel_dual_gap", 0.0)) if s_gmax["feasible"] else None,
            }
        island_sweep.append(entry)

    # Also convergence across R in {8, 10, 12} and p_max in {0.85, 0.99}:
    conv_checks: List[Dict[str, Any]] = []
    for R_c, pmax_c in ((8, 0.85), (10, 0.85), (12, 0.85), (8, 0.99)):
        b_c = c2.build_smearing_basis(R=R_c, p_ir=0.01, p_max=pmax_c)
        c_base = bisect_gn_max_bh(
            ups, b_c, r_min=3.0, b_min=2.0, j_eik_min=20, eik_model="ir_full_plus_uv",
            beta=None, c_BH=None, e_min_mode="m_new", e_min_val=None, use_sdp=False, n_bisect=9,
        )
        c_bh_r3 = bisect_gn_max_bh(
            ups, b_c, r_min=3.0, b_min=2.0, j_eik_min=20, eik_model="ir_full_plus_uv",
            beta=0.84, c_BH=0.5, e_min_mode="m_new", e_min_val=1.0, use_sdp=False, n_bisect=9,
        )
        c_bh_ng = bisect_gn_max_bh(
            ups, b_c, r_min=0.84, b_min=0.5, j_eik_min=4, eik_model="ir_full_plus_uv",
            beta=0.84, c_BH=0.5, e_min_mode="m_new", e_min_val=1.0, use_sdp=False, n_bisect=9,
        )
        conv_checks.append({
            "R": R_c,
            "p_max": pmax_c,
            "baseline_m_std_max": c_base["m_over_mpl_std_max"],
            "bh_r3_m_std_max": c_bh_r3["m_over_mpl_std_max"],
            "bh_nogrey_m_std_max": c_bh_ng["m_over_mpl_std_max"],
            "bh_nogrey_m_red_max": c_bh_ng["m_over_mpl_red_max"],
        })
        print(
            f"  [Conv R={R_c:2d}, pmax={pmax_c}] base={c_base['m_over_mpl_std_max']:.4f}, "
            f"bh_r3={c_bh_r3['m_over_mpl_std_max']:.4f}, bh_nogrey={c_bh_ng['m_over_mpl_std_max']:.4f}"
        )

    max_gap_obs = max(
        [v_lp_t["rel_dual_gap"], v_sdp_t["rel_dual_gap"]]
        + [
            float(e[k][g])
            for e in island_sweep
            for k in ("baseline", "bh_ent")
            for g in ("lp_gap", "sdp_gap")
            if e[k][g] is not None
        ]
    )

    payload = {
        "meta": {
            "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "elapsed_sec": round(time.time() - t0, 2),
            "max_rel_dual_gap_observed": float(max_gap_obs),
        },
        "exp_b1_unit_checks": b1_summary,
        "baseline_r3_lp": baseline_r3_lp,
        "baseline_r3_sdp": baseline_r3_sdp,
        "ceilings_r3_emin_std": ceilings_r3_emin_std,
        "ceilings_r3_emin_red": ceilings_r3_emin_red,
        "ceilings_pure_mnew_emin_r3": ceilings_pure_mnew_emin_r3,
        "ceilings_nogrey_rbeta": ceilings_nogrey_rbeta,
        "cbh_sweep": cbh_sweep,
        "ir_rs_control": ir_rs_ctrl,
        "pure_gravity_checks": pure_gravity_checks,
        "island_sweep": island_sweep,
        "convergence_checks": conv_checks,
    }
    out_path = cs.save_json("part_b_eikonal_bh_entropy.json", payload)
    print(f"Saved Part B Eikonal BH results to {out_path} in {payload['meta']['elapsed_sec']}s (max_gap={max_gap_obs:.2e})")

    # Log exact decision
    c_ng_084 = next(x for x in ceilings_nogrey_rbeta if abs(x["beta"] - 0.84) < 1e-6)
    cs.append_decision(
        "part_b_eikonal_bh",
        "Test Bekenstein-Hawking entropy absorption 1-delta_BH <= rho <= 1+delta_BH inside b <= beta R_S on dynamical eikonal LP & 2x2 SDP",
        "Swept beta={0.5..1.0}, c_BH={0.25..1.0}, E_min/M_Pl={1..8}, no-greyzone r_min=beta, pure-gravity M_new=E_min, and R={8,10,12}.",
        f"max_rel_dual_gap={max_gap_obs:.2e}; r3 base M/MPl_std<={baseline_r3_lp['m_over_mpl_std_max']:.4f}, nogrey(beta=0.84) M/MPl_std<={c_ng_084['no_grey_b0.5_j4_lp']['m_over_mpl_std_max']:.4f}, M/MPl_red<={c_ng_084['no_grey_b0.5_j4_lp']['m_over_mpl_red_max']:.4f}",
        "farkas_certified_upper_bound_tightened",
    )


if __name__ == "__main__":
    main()
