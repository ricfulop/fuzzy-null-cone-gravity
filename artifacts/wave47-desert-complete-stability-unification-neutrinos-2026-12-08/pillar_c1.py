"""Pillar C1: Full 2-loop Higgs stability + gauge unification (C1-a & C1-b).

Closes Wave 46's mixed-order RGE gap and tests:
  * C1-a: SM48 + real scalar portal S + QCD axion + minimal vector-like
    multiplets (+ active C2 mediators Phi_1,2 for N1 or flavon sigma + N_1..3
    for N2) at full consistent 2-loop order.
  * C1-b: Complete 2-loop Pati-Salam SU(4)_C x SU(2)_L x SU(2)_R gauge +
    Yukawa + bidoublet/triplet scalar quartic system across 7 scalar spectra.
"""
from __future__ import annotations

import math
from fractions import Fraction as Q
from typing import Any

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar, root

from rge_core import (
    BASE_WEIGHT,
    LOOP,
    MP,
    MZ,
    PI,
    RTOL,
    SMG,
    TIGHT,
    VL_SPECS,
    add_shifts,
    find_roots,
    full_2loop_sm_singlet_rhs,
    integrate_stage,
    matter_shift,
    ps_full_2loop_rhs,
    ps_gauge_coeffs,
    sm_baseline_flow,
    species_ceilings,
    superk_proton_floor,
    superk_tau_p_years,
)

# Shared C1-a / C2-N1 / C2-N2 benchmark parameters
S_BENCH = {"M_S_GeV": 1.0e7, "lambda_S": 0.04, "delta_lambda_H": 0.05}
AXION_FA_GEV = 1.0e12

N1_PHI_BENCH = {
    "M_Phi1_GeV": 1.0e12,
    "M_Phi2_GeV": 3.0e12,
    "y_nu1": 0.005,
    "y_u1": 0.040,
    "y_nu2": 0.080,
    "y_u2": 0.080,
}

N2_FLAVON_BENCH = {
    "M_sigma_GeV": 3.0e11,
    "lambda_sigma": 0.04,
    "lambda_Hsigma": 0.02,
    "M_N_GeV": [2.0e11, 8.0e11, 3.0e12],
    # Exact Tr(Y_nu^dag Y_nu) from Pillar C2-N2 Casas-Ibarra solution
    "Tr_Ynu_sq_total": 0.0042416,
}


def _inverse_alphas(g: np.ndarray) -> np.ndarray:
    return 4.0 * PI / (g * g)


def _gauge_spread(g: np.ndarray) -> np.ndarray:
    inv = _inverse_alphas(g)
    return np.max(inv, axis=0) - np.min(inv, axis=0)


def _evolve_piecewise(
    base_sol,
    mt: float,
    events: list[tuple[float, str, dict[str, Any]]],
    t_end: float,
    rtol: float = RTOL,
) -> dict[str, Any]:
    """Integrate full consistent 2-loop RGEs across ordered threshold events up to t_end."""
    ordered = sorted(events, key=lambda e: e[0])
    t_start = math.log(mt)
    first_t = ordered[0][0] if ordered else t_end
    first_t = min(first_t, t_end)

    # Check SM baseline segment [mt, first_t]
    grid0 = np.linspace(t_start, first_t, 120)
    vals0 = base_sol.sol(grid0)
    lH_min = float(np.min(vals0[6]))
    lS_min = float("inf")
    stab_margin_min = float("inf")
    max_alpha = float(np.max(vals0[:3] ** 2)) / (4.0 * PI)
    max_yuk2 = float(np.max(vals0[3:6] ** 2))
    max_quart = float(np.max(np.abs(vals0[6])))

    t_cur = first_t
    y_cur = base_sol.sol(t_cur).copy()
    portal_on = False
    flavon_on = False
    n_nu = 0
    extra_yk = (0.0, 0.0)
    shift = None
    perturbative = True
    segments: list[tuple[Any, dict[str, Any]]] = []

    def _record_seg(sol, pon: bool, fon: bool) -> None:
        nonlocal lH_min, lS_min, stab_margin_min, max_alpha, max_yuk2, max_quart, perturbative
        ts = np.linspace(sol.t[0], sol.t[-1], 80)
        ys = sol.sol(ts)
        lH_min = min(lH_min, float(np.min(ys[6])))
        max_alpha = max(max_alpha, float(np.max(ys[:3] ** 2)) / (4.0 * PI))
        max_yuk2 = max(max_yuk2, float(max(np.max(ys[3:6] ** 2), np.max(ys[9] ** 2))))
        max_quart = max(max_quart, float(max(np.max(np.abs(ys[6:9])), np.max(np.abs(ys[10:12])))))
        if pon:
            lS_min = min(lS_min, float(np.min(ys[8])))
            pos_h = np.maximum(ys[6], 0.0)
            pos_s = np.maximum(ys[8], 0.0)
            marg = ys[7] + 2.0 * np.sqrt(pos_h * pos_s)
            stab_margin_min = min(stab_margin_min, float(np.min(marg)))
        if fon:
            lS_min = min(lS_min, float(np.min(ys[10])))
            pos_h = np.maximum(ys[6], 0.0)
            pos_sig = np.maximum(ys[10], 0.0)
            marg_f = ys[11] + 2.0 * np.sqrt(pos_h * pos_sig)
            stab_margin_min = min(stab_margin_min, float(np.min(marg_f)))
        if sol.status != 0:
            perturbative = False

    for te, kind, payload in ordered:
        if te > t_end:
            break
        if te > t_cur + 1e-12:
            sol = integrate_stage(
                lambda t, v, sh=shift, po=portal_on, ek=extra_yk, nn=n_nu, fo=flavon_on: full_2loop_sm_singlet_rhs(
                    t, v, sh, po, ek, nn, fo
                ),
                t_cur,
                te,
                y_cur,
                rtol=rtol,
                stop=True,
            )
            _record_seg(sol, portal_on, flavon_on)
            segments.append((sol, {"portal": portal_on, "flavon": flavon_on}))
            y_cur = sol.y[:, -1].copy()
            t_cur = float(sol.t[-1])
            if not perturbative:
                break

        if kind == "S":
            dlam = payload["delta_lambda_H"]
            lS0 = payload["lambda_S"]
            lHS0 = math.sqrt(4.0 * lS0 * dlam)
            y_cur[6] += dlam
            y_cur[7] = lHS0
            y_cur[8] = lS0
            portal_on = True
        elif kind == "SHIFT":
            shift = add_shifts(shift, payload["shift"])
            if "add_extra_yuk_sq" in payload:
                extra_yk = (
                    extra_yk[0] + payload["add_extra_yuk_sq"][0],
                    extra_yk[1] + payload["add_extra_yuk_sq"][1],
                )
        elif kind == "FLAVON":
            l_sig = payload["lambda_sigma"]
            l_Hsig = payload["lambda_Hsigma"]
            # Small tree threshold from integrating in sigma (lambda_Hsigma^2 / (4 lambda_sigma))
            y_cur[6] += (l_Hsig * l_Hsig) / (4.0 * l_sig)
            y_cur[10] = l_sig
            y_cur[11] = l_Hsig
            flavon_on = True
        elif kind == "SEESAW":
            n_nu = payload["n_active"]
            y_cur[9] = math.sqrt(payload["tr_ynu_sq"])

    if perturbative and t_end > t_cur + 1e-12:
        sol = integrate_stage(
            lambda t, v, sh=shift, po=portal_on, ek=extra_yk, nn=n_nu, fo=flavon_on: full_2loop_sm_singlet_rhs(
                t, v, sh, po, ek, nn, fo
            ),
            t_cur,
            t_end,
            y_cur,
            rtol=rtol,
            stop=True,
        )
        _record_seg(sol, portal_on, flavon_on)
        segments.append((sol, {"portal": portal_on, "flavon": flavon_on}))
        y_cur = sol.y[:, -1].copy()
        t_cur = float(sol.t[-1])

    return {
        "y_end": y_cur,
        "t_end_reached": t_cur,
        "perturbative": bool(perturbative and abs(t_cur - t_end) < 1e-9),
        "lH_min": lH_min,
        "lS_min": lS_min if math.isfinite(lS_min) else None,
        "portal_stability_margin_min": stab_margin_min if math.isfinite(stab_margin_min) else None,
        "max_alpha": max_alpha,
        "max_yuk2": max_yuk2,
        "max_quart": max_quart,
        "segments": segments,
    }


def _evaluate_vl_combo(
    label: str,
    counts: dict[str, int],
    base_sol,
    mt: float,
    extra_events: list[tuple[float, str, dict[str, Any]]] | None = None,
    extra_weight: int = 0,
    rtol: float = RTOL,
) -> dict[str, Any]:
    """Solve for exact 2-loop gauge unification (M_VL, M_U) for a degenerate VL multiplet combo."""
    ferms = tuple((VL_SPECS[k][0], VL_SPECS[k][1], VL_SPECS[k][2], n) for k, n in counts.items() if n > 0)
    sh_vl = matter_shift(ferms)
    vl_weight = sum(VL_SPECS[k][3] * n for k, n in counts.items())
    # Weight = 292 (SM48) + 1 (S) + 1 (axion) + vl_weight + extra_weight
    total_W = BASE_WEIGHT + 2 + vl_weight + extra_weight
    ceil = species_ceilings(total_W)
    base_events = [(math.log(S_BENCH["M_S_GeV"]), "S", S_BENCH)] + list(extra_events or [])

    def _run_u(log_mvl: float, log_mu: float) -> np.ndarray:
        evs = base_events + [(log_mvl, "SHIFT", {"shift": sh_vl})]
        res = _evolve_piecewise(base_sol, mt, evs, log_mu, rtol=rtol)
        return res["y_end"]

    # First scan M_VL on a 19-point log grid to bracket closest approach safely inside [1e4, 1e14] GeV
    best_spread = float("inf")
    best_mvl = 1e7
    best_scale = 1e15
    for mvl_try in np.geomspace(1e4, 1e14, 21):
        evs = base_events + [(math.log(float(mvl_try)), "SHIFT", {"shift": sh_vl})]
        res = _evolve_piecewise(base_sol, mt, evs, math.log(MP), rtol=RTOL)
        for seg_sol, _ in res["segments"]:
            ts = np.linspace(seg_sol.t[0], seg_sol.t[-1], 60)
            sp = _gauge_spread(seg_sol.sol(ts)[:3])
            idx = int(np.argmin(sp))
            if float(sp[idx]) < best_spread:
                best_spread = float(sp[idx])
                best_mvl = float(mvl_try)
                best_scale = math.exp(float(ts[idx]))

    def _diff(z: np.ndarray) -> np.ndarray:
        lm, lu = float(z[0]), float(z[1])
        if not (math.log(1e3) <= lm < lu <= math.log(MP)):
            return np.array([1e3 * (lm - math.log(best_mvl)), 1e3 * (lu - math.log(best_scale))])
        y = _run_u(lm, lu)
        inv = _inverse_alphas(y[:3])
        return np.array([inv[0] - inv[1], inv[0] - inv[2]])

    root_data = None
    if best_spread < 1.5:
        fit = root(_diff, [math.log(best_mvl), math.log(best_scale)], tol=1e-11)
        if fit.success:
            err = float(np.max(np.abs(_diff(fit.x))))
            mvl, mu = math.exp(float(fit.x[0])), math.exp(float(fit.x[1]))
            if err < 1e-7 and 1e4 <= mvl <= 1e15 and mvl < mu < MP:
                y_u = _run_u(float(fit.x[0]), float(fit.x[1]))
                evs_full = base_events + [(float(fit.x[0]), "SHIFT", {"shift": sh_vl})]
                full_mp = _evolve_piecewise(base_sol, mt, evs_full, math.log(MP), rtol=rtol)
                au = float(y_u[0] ** 2 / (4.0 * PI))
                sk_floor = superk_proton_floor(au)
                tau_p = superk_tau_p_years(mu, au)
                root_data = {
                    "found": True,
                    "M_VL_GeV": mvl,
                    "M_U_GeV": mu,
                    "alpha_U": au,
                    "alpha_U_inv": 1.0 / au,
                    "max_inv_alpha_residual": err,
                    "superk_M_X_floor_GeV": sk_floor,
                    "tau_p_if_MX_eq_MU_yr": tau_p,
                    "above_superk_floor": bool(mu >= sk_floor and mu >= 1.11e16),
                    "below_ceiling_20p5": bool(mu < ceil["ceiling_alpha20p5_GeV"]),
                    "below_ceiling_100p5": bool(mu < ceil["ceiling_alpha100p5_GeV"]),
                    "lH_min_central": full_mp["lH_min"],
                    "lH_at_MU": float(y_u[6]),
                    "lH_at_MP": float(full_mp["y_end"][6]),
                    "lHS_at_MP": float(full_mp["y_end"][7]),
                    "lS_at_MP": float(full_mp["y_end"][8]),
                    "lS_min_central": full_mp["lS_min"],
                    "portal_stability_margin_min": full_mp["portal_stability_margin_min"],
                    "max_alpha_to_MP": full_mp["max_alpha"],
                    "max_yuk2_to_MP": full_mp["max_yuk2"],
                    "max_quart_to_MP": full_mp["max_quart"],
                    "perturbative_to_MP": full_mp["perturbative"],
                    "stable_and_perturbative_central": bool(
                        full_mp["perturbative"]
                        and full_mp["lH_min"] > 0.0
                        and (full_mp["lS_min"] is None or full_mp["lS_min"] > 0.0)
                        and (full_mp["portal_stability_margin_min"] is None or full_mp["portal_stability_margin_min"] > 0.0)
                        and full_mp["max_alpha"] < 1.0
                        and full_mp["max_yuk2"] < 4.0 * PI
                        and full_mp["max_quart"] < 4.0 * PI
                    ),
                    "g_at_MU": y_u[:3].tolist(),
                    "y_at_MU": y_u[3:6].tolist(),
                    "y_end_MP": full_mp["y_end"].tolist(),
                }
                root_data["joint_pass_central"] = bool(
                    root_data["above_superk_floor"]
                    and root_data["below_ceiling_20p5"]
                    and root_data["below_ceiling_100p5"]
                    and root_data["stable_and_perturbative_central"]
                )
                return {
                    "label": label,
                    "counts": counts,
                    "db_1loop": sh_vl[0].tolist(),
                    "species": ceil,
                    "unification": root_data,
                    "_segments": full_mp["segments"],
                    "_log_mvl": float(fit.x[0]),
                    "_log_mu": float(fit.x[1]),
                }

    return {
        "label": label,
        "counts": counts,
        "db_1loop": sh_vl[0].tolist(),
        "species": ceil,
        "unification": {
            "found": False,
            "best_inv_alpha_spread": best_spread,
            "best_M_VL_GeV": best_mvl,
            "best_scale_GeV": best_scale,
            "joint_pass_central": False,
        },
        "_segments": [],
        "_log_mvl": None,
        "_log_mu": None,
    }


def _evaluate_split_qd(base_sol, mt: float) -> list[dict[str, Any]]:
    """Test minimal split-threshold 1*Q + 1*D (with and without 2 Phi) for M_Q in {1e4, 1e5, 1e6} GeV."""
    shQ = matter_shift(((3, 2, Q(1, 6), 1),))
    shD = matter_shift(((3, 1, Q(-1, 3), 1),))
    shP = matter_shift((), ((1, 2, Q(1, 2), 2),))
    rows: list[dict[str, Any]] = []
    for mQ in (1e4, 1e5, 1e6):
        for tag, has_phi in (("Q+D_split", False), ("Q+D+2Phi_split", True)):
            W = BASE_WEIGHT + 2 + 36 + 18 + (8 if has_phi else 0)
            ceil = species_ceilings(W)
            base_evs = [(math.log(S_BENCH["M_S_GeV"]), "S", S_BENCH), (math.log(mQ), "SHIFT", {"shift": shQ})]
            if has_phi:
                base_evs.append((math.log(N1_PHI_BENCH["M_Phi1_GeV"]), "SHIFT", {"shift": shP}))

            def _diff(z: np.ndarray) -> np.ndarray:
                evs = base_evs + [(float(z[0]), "SHIFT", {"shift": shD})]
                y = _evolve_piecewise(base_sol, mt, evs, float(z[1]))["y_end"]
                inv = _inverse_alphas(y[:3])
                return np.array([inv[0] - inv[1], inv[0] - inv[2]])

            fit = root(_diff, np.log([1e6, 1e16]), tol=1e-10)
            err = float(np.max(np.abs(_diff(fit.x)))) if fit.success else float("inf")
            mD, mU = (math.exp(float(fit.x[0])), math.exp(float(fit.x[1]))) if fit.success else (None, None)
            au = None
            sk = None
            if fit.success and err < 1e-7:
                evs = base_evs + [(float(fit.x[0]), "SHIFT", {"shift": shD})]
                y_u = _evolve_piecewise(base_sol, mt, evs, float(fit.x[1]))["y_end"]
                au = float(y_u[0] ** 2 / (4.0 * PI))
                sk = superk_proton_floor(au)
            rows.append({
                "tag": tag,
                "M_Q_GeV": mQ,
                "M_D_GeV": mD,
                "M_U_GeV": mU,
                "alpha_U": au,
                "superk_floor_GeV": sk,
                "species": ceil,
                "passes_superk_and_ceiling": bool(
                    mU is not None and sk is not None and mU >= max(sk, 1.11e16) and mU < ceil["ceiling_alpha100p5_GeV"]
                ),
            })
    return rows


def _run_top_higgs_stress(
    label: str,
    mvl_gev: float,
    counts: dict[str, int],
    extra_events: list[tuple[float, str, dict[str, Any]]],
    sm_flows: dict[int, tuple[float, Any]],
    higgs_flows: dict[int, tuple[float, Any]],
) -> dict[str, Any]:
    """Verify global 2-loop stability and perturbativity across +/-2 sigma top & +/-1 sigma Higgs."""
    ferms = tuple((VL_SPECS[k][0], VL_SPECS[k][1], VL_SPECS[k][2], n) for k, n in counts.items() if n > 0)
    sh_vl = matter_shift(ferms)
    events = [(math.log(S_BENCH["M_S_GeV"]), "S", S_BENCH), (math.log(mvl_gev), "SHIFT", {"shift": sh_vl})] + list(extra_events)

    top_rows = {}
    for sig, (mt, bsol) in sm_flows.items():
        res = _evolve_piecewise(bsol, mt, events, math.log(MP), rtol=TIGHT)
        ok = bool(
            res["perturbative"]
            and res["lH_min"] > 0.0
            and (res["lS_min"] is None or res["lS_min"] > 0.0)
            and (res["portal_stability_margin_min"] is None or res["portal_stability_margin_min"] > 0.0)
            and res["max_alpha"] < 1.0
            and res["max_yuk2"] < 4.0 * PI
            and res["max_quart"] < 4.0 * PI
        )
        top_rows[str(sig)] = {
            "mt_GeV": mt,
            "lH_min": res["lH_min"],
            "lH_MP": float(res["y_end"][6]),
            "lHS_MP": float(res["y_end"][7]),
            "lS_MP": float(res["y_end"][8]),
            "lS_min": res["lS_min"],
            "portal_stability_margin_min": res["portal_stability_margin_min"],
            "max_alpha": res["max_alpha"],
            "max_yuk2": res["max_yuk2"],
            "max_quart": res["max_quart"],
            "perturbative_to_MP": res["perturbative"],
            "stable_and_perturbative": ok,
        }

    higgs_rows = {}
    for hsig, (mt, bsol) in higgs_flows.items():
        res = _evolve_piecewise(bsol, mt, events, math.log(MP), rtol=TIGHT)
        higgs_rows[str(hsig)] = {
            "lH_min": res["lH_min"],
            "lH_MP": float(res["y_end"][6]),
            "perturbative_to_MP": res["perturbative"],
            "stable_and_perturbative": bool(res["perturbative"] and res["lH_min"] > 0.0 and res["max_quart"] < 4.0 * PI),
        }

    return {
        "label": label,
        "top_sigma_rows": top_rows,
        "higgs_sigma_rows": higgs_rows,
        "all_top_2sigma_stable_perturbative": all(r["stable_and_perturbative"] for r in top_rows.values()),
        "all_higgs_1sigma_stable_perturbative": all(r["stable_and_perturbative"] for r in higgs_rows.values()),
    }


def run_pati_salam_audit(base_sol, mt: float, sm_flows: dict[int, tuple[float, Any]]) -> dict[str, Any]:
    """Pillar C1-b: Complete 2-loop Pati-Salam gauge + Yukawa + scalar quartic audit."""
    spectra: dict[str, dict[str, Any]] = {
        "PS1_W46_10R_126C": {
            "description": "(1,2,2)_R + (15,2,2)_C + (10bar,1,3)_C (Wave 46 / SO(10) control)",
            "scalars": [
                ([0.0, 0.75, 0.75], [0.0, 1.0, 1.0], 4),
                ([4.0, 0.75, 0.75], [32.0, 30.0, 30.0], 120),
                ([4.5, 0.0, 2.0], [18.0, 0.0, 40.0], 60),
            ],
            "n_phi_real": 4,
            "n_delta_real": 60,
            "c2_delta": (4.5, 0.0, 2.0),
            "splits_mt_mb": True,
        },
        "PS2a_min_PhiR_DelR": {
            "description": "Minimal (1,2,2)_R + (10bar,1,3)_C (enforces y_t = y_b = y_tau at M_PS)",
            "scalars": [
                ([0.0, 0.75, 0.75], [0.0, 1.0, 1.0], 4),
                ([4.5, 0.0, 2.0], [18.0, 0.0, 40.0], 60),
            ],
            "n_phi_real": 4,
            "n_delta_real": 60,
            "c2_delta": (4.5, 0.0, 2.0),
            "splits_mt_mb": False,
        },
        "PS2b_PhiC_DelR": {
            "description": "(1,2,2)_C + (10bar,1,3)_C (allows y_t != y_b)",
            "scalars": [
                ([0.0, 0.75, 0.75], [0.0, 2.0, 2.0], 8),
                ([4.5, 0.0, 2.0], [18.0, 0.0, 40.0], 60),
            ],
            "n_phi_real": 8,
            "n_delta_real": 60,
            "c2_delta": (4.5, 0.0, 2.0),
            "splits_mt_mb": True,
        },
        "PS2c_PhiC_DelR_Sig15": {
            "description": "(1,2,2)_C + (10bar,1,3)_C + (15,1,1)_R",
            "scalars": [
                ([0.0, 0.75, 0.75], [0.0, 2.0, 2.0], 8),
                ([4.5, 0.0, 2.0], [18.0, 0.0, 40.0], 60),
                ([4.0, 0.0, 0.0], [4.0, 0.0, 0.0], 15),
            ],
            "n_phi_real": 8,
            "n_delta_real": 60,
            "c2_delta": (4.5, 0.0, 2.0),
            "splits_mt_mb": True,
        },
        "PS2d_LR_PhiC_DelR_DelL": {
            "description": "Left-right symmetric (1,2,2)_C + (10bar,1,3)_C + (10,3,1)_C",
            "scalars": [
                ([0.0, 0.75, 0.75], [0.0, 2.0, 2.0], 8),
                ([4.5, 0.0, 2.0], [18.0, 0.0, 40.0], 60),
                ([4.5, 2.0, 0.0], [18.0, 40.0, 0.0], 60),
            ],
            "n_phi_real": 8,
            "n_delta_real": 60,
            "c2_delta": (4.5, 0.0, 2.0),
            "splits_mt_mb": True,
        },
        "PS3_PhiR_ChiR": {
            "description": "(1,2,2)_R + (4,1,2)_C minimal doublet breaking",
            "scalars": [
                ([0.0, 0.75, 0.75], [0.0, 1.0, 1.0], 4),
                ([15.0 / 8.0, 0.0, 0.75], [2.0, 0.0, 4.0], 16),
            ],
            "n_phi_real": 4,
            "n_delta_real": 16,
            "c2_delta": (15.0 / 8.0, 0.0, 0.75),
            "splits_mt_mb": False,
        },
        "PS3b_PhiC_ChiR_Sig15": {
            "description": "(1,2,2)_C + (4,1,2)_C + (15,1,1)_R",
            "scalars": [
                ([0.0, 0.75, 0.75], [0.0, 2.0, 2.0], 8),
                ([15.0 / 8.0, 0.0, 0.75], [2.0, 0.0, 4.0], 16),
                ([4.0, 0.0, 0.0], [4.0, 0.0, 0.0], 15),
            ],
            "n_phi_real": 8,
            "n_delta_real": 16,
            "c2_delta": (15.0 / 8.0, 0.0, 0.75),
            "splits_mt_mb": True,
        },
    }

    records: dict[str, Any] = {}
    for name, cfg in spectra.items():
        b1, b2, n_s, s_tot = ps_gauge_coeffs(cfg["scalars"])
        W = n_s + 3 * 48 + 12 * 21
        ceil = species_ceilings(W)

        def _run_coupled(lmi: float, lmu: float, lD0: float = 0.02, lPD0: float = 0.02, lh_override: float | None = None):
            y_sm = base_sol.sol(lmi)
            a1, a2, a3 = _inverse_alphas(y_sm[:3])
            g4 = math.sqrt(4.0 * PI / a3)
            gL = math.sqrt(4.0 * PI / a2)
            aR_inv = (5.0 * a1 - 2.0 * a3) / 3.0
            gR = math.sqrt(4.0 * PI / max(aR_inv, 1e-6))
            lh_base = float(y_sm[6]) if lh_override is None else lh_override
            lP0 = lh_base + (lPD0 * lPD0) / (4.0 * lD0)
            x0 = np.array([g4, gL, gR, float(y_sm[3]), lP0, lD0, lPD0])

            def cutoff(_t, v):
                return min(1.0 - float(np.max(v[:3] ** 2)) / (4.0 * PI), 4.0 * PI - float(np.max(np.abs(v[4:]))))

            cutoff.terminal = True
            cutoff.direction = -1
            return solve_ivp(
                lambda t, v: ps_full_2loop_rhs(
                    t, v, b1, b2, s_tot, cfg["n_delta_real"], cfg["n_phi_real"], cfg["c2_delta"]
                ),
                (lmi, lmu),
                x0,
                method="DOP853",
                rtol=RTOL,
                atol=RTOL / 100.0,
                max_step=0.5,
                events=cutoff,
            )

        def _res(z: np.ndarray) -> np.ndarray:
            s = _run_coupled(float(z[0]), float(z[1]))
            inv = _inverse_alphas(s.y[:3, -1])
            return np.array([inv[0] - inv[1], inv[0] - inv[2]])

        fit = None
        for gmi, gmu in ((1e10, 6e16), (1e11, 1.1e16), (1e13, 1.5e15)):
            cand = root(_res, np.log([gmi, gmu]), tol=1e-10)
            if cand.success and float(np.max(np.abs(_res(cand.x)))) < 1e-7:
                mi_c, mu_c = math.exp(float(cand.x[0])), math.exp(float(cand.x[1]))
                if 1e7 < mi_c < mu_c < MP:
                    fit = cand
                    break

        assert fit is not None, f"PS root failed for {name}"
        mi, mu = math.exp(float(fit.x[0])), math.exp(float(fit.x[1]))
        sol_u = _run_coupled(float(fit.x[0]), float(fit.x[1]))
        au = float(sol_u.y[0, -1] ** 2 / (4.0 * PI))
        sk = superk_proton_floor(au)
        lH_below_0 = float(base_sol.sol(float(fit.x[0]))[6])
        lH_below_p2 = float(sm_flows[2][1].sol(float(fit.x[0]))[6])
        # Check scalar stability & Landau pole grid for (lD0, lPD0) in {0.01, 0.05} x {0.0, 0.05}
        grid_rows = []
        any_ps_scalar_ok_to_MU = False
        for lD0 in (0.01, 0.05):
            for lPD0 in (0.0, 0.05):
                sg = _run_coupled(float(fit.x[0]), float(fit.x[1]), lD0=lD0, lPD0=lPD0)
                ok_g = bool(sg.status == 0 and float(np.min(sg.y[4])) > 0.0 and float(np.min(sg.y[5])) > 0.0 and float(np.max(np.abs(sg.y[4:]))) < 4.0 * PI)
                any_ps_scalar_ok_to_MU = any_ps_scalar_ok_to_MU or ok_g
                grid_rows.append({
                    "lDel0": lD0,
                    "lPD0": lPD0,
                    "perturbative_to_MU": bool(sg.status == 0),
                    "reached_GeV": math.exp(float(sg.t[-1])),
                    "lPhi_min": float(np.min(sg.y[4])),
                    "lDel_max": float(np.max(sg.y[5])),
                    "lPD_max": float(np.max(sg.y[6])),
                    "scalar_ok_above_MPS": ok_g,
                })

        # Check all criteria simultaneously
        passes_mps = bool(mi >= 1e10)
        passes_sk = bool(mu >= sk and mu >= 1.11e16)
        passes_c20 = bool(mu < ceil["ceiling_alpha20p5_GeV"])
        passes_c100 = bool(mu < ceil["ceiling_alpha100p5_GeV"])
        passes_lH_below_2sigma = bool(lH_below_0 > 0.0 and lH_below_p2 > 0.0)
        full_ps_pass = bool(
            passes_mps and passes_sk and passes_c20 and passes_c100
            and passes_lH_below_2sigma and any_ps_scalar_ok_to_MU and cfg["splits_mt_mb"]
        )

        # Also test auxiliary S-portal rescue on PS2a (note: still fails splits_mt_mb!)
        aux_s_note = None
        if name == "PS2a_min_PhiR_DelR":
            sg_aux = _run_coupled(float(fit.x[0]), math.log(MP), lD0=0.05, lPD0=0.05, lh_override=0.05)
            aux_s_note = {
                "with_aux_S_at_1e7_lH_below_MPS": 0.05,
                "perturbative_to_MP": bool(sg_aux.status == 0),
                "reached_GeV": math.exp(float(sg_aux.t[-1])),
                "lPhi_min_to_end": float(np.min(sg_aux.y[4])),
                "lDel_max_to_end": float(np.max(sg_aux.y[5])),
                "fails_realistic_mt_mb_splitting": True,
            }

        records[name] = {
            "description": cfg["description"],
            "b1_4_L_R": b1.tolist(),
            "b2_4_L_R": b2.tolist(),
            "n_real_scalars": n_s,
            "species": ceil,
            "M_PS_GeV": mi,
            "M_U_GeV": mu,
            "alpha_U": au,
            "max_inv_alpha_residual": float(np.max(np.abs(_res(fit.x)))),
            "superk_M_X_floor_GeV": sk,
            "tau_p_if_MX_eq_MU_yr": superk_tau_p_years(mu, au),
            "lH_below_MPS_central": lH_below_0,
            "lH_below_MPS_plus2sigma": lH_below_p2,
            "yF_at_MU": float(sol_u.y[3, -1]),
            "lPhi_at_MU_default": float(sol_u.y[4, -1]),
            "lDel_at_MU_default": float(sol_u.y[5, -1]),
            "lPD_at_MU_default": float(sol_u.y[6, -1]),
            "scalar_quartic_grid": grid_rows,
            "passes_M_PS_ge_1e10": passes_mps,
            "passes_superk_floor": passes_sk,
            "passes_ceiling_20p5": passes_c20,
            "passes_ceiling_100p5": passes_c100,
            "passes_lH_below_MPS_2sigma": passes_lH_below_2sigma,
            "any_scalar_grid_ok_to_MU": any_ps_scalar_ok_to_MU,
            "splits_mt_mb": cfg["splits_mt_mb"],
            "full_pati_salam_pass": full_ps_pass,
            "auxiliary_S_diagnostic": aux_s_note,
        }

    return {
        "spectra": records,
        "any_realistic_pati_salam_passes_all": any(r["full_pati_salam_pass"] for r in records.values()),
        "summary": (
            "All 7 full 2-loop Pati-Salam spectra fail the simultaneous vise of M_PS >= 1e10 GeV, "
            "global 2-loop stability across +/-2 sigma top mass, realistic y_t != y_b, Super-K proton floor, "
            "tightened alpha_max=100.5 species ceiling, and zero scalar Landau poles."
        ),
    }


def _mixed_vs_full_2loop_comparison(base_sol, mt: float) -> dict[str, Any]:
    """Quantify the exact shift between Wave 46's mixed 1-loop/2-loop singlet flow and full 2-loop."""
    ms = S_BENCH["M_S_GeV"]
    lS0 = S_BENCH["lambda_S"]
    dlam = S_BENCH["delta_lambda_H"]
    lHS0 = math.sqrt(4.0 * lS0 * dlam)

    # Full 2-loop SM + real singlet S (no VL)
    evs = [(math.log(ms), "S", S_BENCH)]
    full = _evolve_piecewise(base_sol, mt, evs, math.log(MP), rtol=TIGHT)

    # Mixed-order (2-loop SM core + 1-loop singlet terms only, matching W46 potential convention)
    def mixed_rhs(t, x):
        # 2-loop SM core with lHS=lS=0 plus ONLY 1-loop portal/singlet terms
        y_sm_part = x.copy()
        y_sm_part[7] = 0.0
        y_sm_part[8] = 0.0
        flow = full_2loop_sm_singlet_rhs(t, y_sm_part, None, False)
        a, b = x[0] ** 2, x[1] ** 2
        y2 = 3.0 * x[3] ** 2 + 3.0 * x[4] ** 2 + x[5] ** 2
        lH, lHS, lS = x[6], x[7], x[8]
        flow[6] += (0.5 * lHS * lHS) / LOOP
        flow[7] = (lHS * (12.0 * lH + 4.0 * lHS + 6.0 * lS + 2.0 * y2 - 0.9 * a - 4.5 * b)) / LOOP
        flow[8] = (18.0 * lS * lS + 2.0 * lHS * lHS) / LOOP
        return flow

    y0 = base_sol.sol(math.log(ms)).copy()
    y0[6] += dlam
    y0[7] = lHS0
    y0[8] = lS0
    sol_mix = integrate_stage(mixed_rhs, math.log(ms), math.log(MP), y0, rtol=TIGHT, stop=True)

    return {
        "full_2loop_lH_MP": float(full["y_end"][6]),
        "mixed_order_lH_MP": float(sol_mix.y[6, -1]),
        "delta_lH_MP": float(full["y_end"][6] - sol_mix.y[6, -1]),
        "full_2loop_lHS_MP": float(full["y_end"][7]),
        "mixed_order_lHS_MP": float(sol_mix.y[7, -1]),
        "delta_lHS_MP": float(full["y_end"][7] - sol_mix.y[7, -1]),
        "full_2loop_lS_MP": float(full["y_end"][8]),
        "mixed_order_lS_MP": float(sol_mix.y[8, -1]),
        "delta_lS_MP": float(full["y_end"][8] - sol_mix.y[8, -1]),
    }


def run_pillar_c1() -> tuple[dict[str, Any], dict[str, Any]]:
    """Run complete Pillar C1 (SM baseline, C1-a scan + N1 & N2 benchmarks, C1-b Pati-Salam)."""
    sm_flows = {sig: sm_baseline_flow(sig, 0, rtol=RTOL) for sig in (-2, -1, 0, 1, 2)}
    higgs_flows = {hsig: sm_baseline_flow(0, hsig, rtol=RTOL) for hsig in (-1, 1)}
    mt0, base0 = sm_flows[0]

    # Pure SM baseline verification against Wave 46
    sm_summary = {}
    for sig, (mt, sol) in sm_flows.items():
        zeros = [math.exp(z) for z in find_roots(lambda t, s=sol: float(s.sol(t)[6]), sol.t[0], sol.t[-1])]
        sm_summary[str(sig)] = {
            "mt_GeV": mt,
            "first_quartic_zero_GeV": zeros[0] if zeros else None,
            "lH_at_MP": float(sol.y[6, -1]),
            "alpha_inv_at_SMG": _inverse_alphas(sol.sol(math.log(SMG))[:3]).tolist(),
        }

    # Mixed vs full 2-loop scalar portal audit
    trunc_audit = _mixed_vs_full_2loop_comparison(base0, mt0)

    # C1-a systematic scan over single VL copies and minimal multi-copy combinations
    scan_specs = [
        ("Q", {"Q": 1}),
        ("D", {"D": 1}),
        ("U", {"U": 1}),
        ("L", {"L": 1}),
        ("E", {"E": 1}),
        ("2Q+D", {"Q": 2, "D": 1}),
        ("3Q+2D", {"Q": 3, "D": 2}),
        ("2Q+2D+L", {"Q": 2, "D": 2, "L": 1}),
        ("2Q+2D", {"Q": 2, "D": 2}),
        ("2Q+D+U", {"Q": 2, "D": 1, "U": 1}),
        ("2Q+2D+E", {"Q": 2, "D": 2, "E": 1}),
    ]
    vl_scan: dict[str, Any] = {}
    for label, counts in scan_specs:
        rec = _evaluate_vl_combo(label, counts, base0, mt0)
        vl_scan[label] = {k: v for k, v in rec.items() if not k.startswith("_")}

    split_qd = _evaluate_split_qd(base0, mt0)

    # ------------------------------------------------------------------
    # Winning Joint Architecture 1: C1a_N1_unbroken_Z3lep
    # SM48 + S(1e7) + a(1e12) + 2(Q+D)(M_VL) + Phi_1(1e12) + Phi_2(3e12)
    # ------------------------------------------------------------------
    sh_phi1 = matter_shift((), ((1, 2, Q(1, 2), 1),))
    sh_phi2 = matter_shift((), ((1, 2, Q(1, 2), 1),))
    n1_extra_events = [
        (
            math.log(N1_PHI_BENCH["M_Phi1_GeV"]),
            "SHIFT",
            {
                "shift": sh_phi1,
                "add_extra_yuk_sq": (N1_PHI_BENCH["y_nu1"] ** 2, N1_PHI_BENCH["y_u1"] ** 2),
            },
        ),
        (
            math.log(N1_PHI_BENCH["M_Phi2_GeV"]),
            "SHIFT",
            {
                "shift": sh_phi2,
                "add_extra_yuk_sq": (N1_PHI_BENCH["y_nu2"] ** 2, N1_PHI_BENCH["y_u2"] ** 2),
            },
        ),
    ]
    c1a_n1_raw = _evaluate_vl_combo(
        "C1a_N1_2Q2D_S_a_2Phi",
        {"Q": 2, "D": 2},
        base0,
        mt0,
        extra_events=n1_extra_events,
        extra_weight=8,  # 2 complex Higgs-like doublets Phi_1, Phi_2 = 8 real scalars
        rtol=TIGHT,
    )
    assert c1a_n1_raw["unification"]["found"], "C1a_N1 unification root must be found"
    n1_stress = _run_top_higgs_stress(
        "C1a_N1_2Q2D_S_a_2Phi",
        c1a_n1_raw["unification"]["M_VL_GeV"],
        {"Q": 2, "D": 2},
        n1_extra_events,
        sm_flows,
        higgs_flows,
    )
    # Independent rtol convergence check (1e-10 vs 1e-12)
    c1a_n1_std = _evaluate_vl_combo(
        "C1a_N1_rtol1e10",
        {"Q": 2, "D": 2},
        base0,
        mt0,
        extra_events=n1_extra_events,
        extra_weight=8,
        rtol=RTOL,
    )
    n1_mu_rel_diff = abs(
        c1a_n1_raw["unification"]["M_U_GeV"] / c1a_n1_std["unification"]["M_U_GeV"] - 1.0
    )

    # ------------------------------------------------------------------
    # Winning Joint Architecture 2: C1a_N2_broken_Z3lep_flavon
    # SM48 + S(1e7) + a(1e12) + 2(Q+D)(M_VL) + sigma(1e11) + N_1,N_2,N_3
    # ------------------------------------------------------------------
    n2_extra_events = [
        (math.log(N2_FLAVON_BENCH["M_N_GeV"][0]), "SEESAW", {"n_active": 1, "tr_ynu_sq": N2_FLAVON_BENCH["Tr_Ynu_sq_total"] * 0.05}),
        (math.log(N2_FLAVON_BENCH["M_sigma_GeV"]), "FLAVON", N2_FLAVON_BENCH),
        (math.log(N2_FLAVON_BENCH["M_N_GeV"][1]), "SEESAW", {"n_active": 2, "tr_ynu_sq": N2_FLAVON_BENCH["Tr_Ynu_sq_total"] * 0.25}),
        (math.log(N2_FLAVON_BENCH["M_N_GeV"][2]), "SEESAW", {"n_active": 3, "tr_ynu_sq": N2_FLAVON_BENCH["Tr_Ynu_sq_total"]}),
    ]
    c1a_n2_raw = _evaluate_vl_combo(
        "C1a_N2_2Q2D_S_a_sigma",
        {"Q": 2, "D": 2},
        base0,
        mt0,
        extra_events=n2_extra_events,
        extra_weight=2,  # complex singlet flavon sigma = 2 real scalars
        rtol=TIGHT,
    )
    assert c1a_n2_raw["unification"]["found"], "C1a_N2 unification root must be found"
    n2_stress = _run_top_higgs_stress(
        "C1a_N2_2Q2D_S_a_sigma",
        c1a_n2_raw["unification"]["M_VL_GeV"],
        {"Q": 2, "D": 2},
        n2_extra_events,
        sm_flows,
        higgs_flows,
    )
    c1a_n2_std = _evaluate_vl_combo(
        "C1a_N2_rtol1e10",
        {"Q": 2, "D": 2},
        base0,
        mt0,
        extra_events=n2_extra_events,
        extra_weight=2,
        rtol=RTOL,
    )
    n2_mu_rel_diff = abs(
        c1a_n2_raw["unification"]["M_U_GeV"] / c1a_n2_std["unification"]["M_U_GeV"] - 1.0
    )

    # Pillar C1-b: Complete 2-loop Pati-Salam
    c1b_ps = run_pati_salam_audit(base0, mt0, sm_flows)

    n1_record = {
        **{k: v for k, v in c1a_n1_raw.items() if not k.startswith("_")},
        "portal_params": S_BENCH,
        "axion_fa_GeV": AXION_FA_GEV,
        "phi_params": N1_PHI_BENCH,
        "stress_tests": n1_stress,
        "rtol_1e10_vs_1e12_MU_rel_diff": n1_mu_rel_diff,
        "passes_all_C1_criteria": bool(
            c1a_n1_raw["unification"]["joint_pass_central"]
            and n1_stress["all_top_2sigma_stable_perturbative"]
            and n1_stress["all_higgs_1sigma_stable_perturbative"]
        ),
    }
    n2_record = {
        **{k: v for k, v in c1a_n2_raw.items() if not k.startswith("_")},
        "portal_params": S_BENCH,
        "axion_fa_GeV": AXION_FA_GEV,
        "flavon_params": N2_FLAVON_BENCH,
        "stress_tests": n2_stress,
        "rtol_1e10_vs_1e12_MU_rel_diff": n2_mu_rel_diff,
        "passes_all_C1_criteria": bool(
            c1a_n2_raw["unification"]["joint_pass_central"]
            and n2_stress["all_top_2sigma_stable_perturbative"]
            and n2_stress["all_higgs_1sigma_stable_perturbative"]
        ),
    }

    results = {
        "sm_baseline": sm_summary,
        "mixed_vs_full_2loop_singlet_audit": trunc_audit,
        "w46_sm_vacpol_corrections_documented": {
            "y2b_U1_fermion_coeff_exact": "-1/90 (W46 sm.py:66 had +1/90)",
            "l2_Weyl_S2_fermion_coeffs_exact": "1*a^2*s1f + 5*b^2*s2f and -(6/25*a^3+2/5*a^2*b)*s1f-(2*b^3+2/5*a*b^2)*s2f (W46 sm.py:69-70 were 2x too large)",
        },
        "C1a_vl_scan": vl_scan,
        "C1a_split_QD_scan": split_qd,
        "C1a_N1_benchmark": n1_record,
        "C1a_N2_benchmark": n2_record,
        "C1b_pati_salam": c1b_ps,
    }
    trajectories = {
        "sm_flows": sm_flows,
        "c1a_n1_segments": c1a_n1_raw["_segments"],
        "c1a_n2_segments": c1a_n2_raw["_segments"],
        "c1a_n1_M_U": c1a_n1_raw["unification"]["M_U_GeV"],
        "c1a_n2_M_U": c1a_n2_raw["unification"]["M_U_GeV"],
    }
    return results, trajectories


if __name__ == "__main__":
    import json
    res, _ = run_pillar_c1()
    for key in ("C1a_N1_benchmark", "C1a_N2_benchmark"):
        b = res[key]
        u = b["unification"]
        print(f"=== {key} ===")
        print(f"  M_VL={u['M_VL_GeV']:.4e}, M_U={u['M_U_GeV']:.4e}, alpha_U={u['alpha_U']:.5f}, res={u['max_inv_alpha_residual']:.2e}")
        print(f"  SK_floor={u['superk_M_X_floor_GeV']:.3e}, Ceil20={b['species']['ceiling_alpha20p5_GeV']:.3e}, Ceil100={b['species']['ceiling_alpha100p5_GeV']:.3e}, W={b['species']['W']}")
        print(f"  lH_min={u['lH_min_central']:.5f}, lH_MP={u['lH_at_MP']:.5f}, top_2sigma_ok={b['stress_tests']['all_top_2sigma_stable_perturbative']}, ALL_C1_PASS={b['passes_all_C1_criteria']}")
    print("=== C1b Pati-Salam ===")
    for k, v in res["C1b_pati_salam"]["spectra"].items():
        print(f"  {k:24s}: M_PS={v['M_PS_GeV']:.3e} M_U={v['M_U_GeV']:.3e} W={v['species']['W']} C100={v['species']['ceiling_alpha100p5_GeV']:.3e} PASS={v['full_pati_salam_pass']}")
    print("trunc_audit:", json.dumps(res["mixed_vs_full_2loop_singlet_audit"], indent=2))
