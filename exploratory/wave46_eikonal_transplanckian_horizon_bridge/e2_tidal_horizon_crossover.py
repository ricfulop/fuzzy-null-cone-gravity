"""Pillar E2 for Wave 46 Track 3 (W46-EIKONAL-BRIDGE):
Tidal Dissipation vs Schwarzschild Horizon Crossover (b_abs(s) vs R_s(s) vs ell_UV)
across M_UV in {3.29e15, 1e16, 1e17, 4.01e17} GeV.

Computes to < 1e-11 relative precision (cross-checked with python-flint Arb):
  1. Central inelastic absorption Im delta(0, s) and absorption onset scales
     sqrt(s_abs) where Im delta(0, s) = 1 (and 2 Im delta = 1, P_inel = 1/2).
  2. Exact impact-parameter absorption radius b_abs(s) vs Schwarzschild radius
     R_s(s) = 2 G_N sqrt(s), Regge spreading width b_I(s), and UV continuum
     length ell_UV = 1 / M_UV across all 4 M_UV rungs.
  3. Exact black-hole dominance scale sqrt(s_BH) where R_s(s) overtakes BOTH
     ell_UV (at sqrt(s) = 4 pi M_P^2 / M_UV) AND b_abs(s).
  4. Explicit classical eikonal breakdown diagnostics at b <= R_s(s)
     ((R_s/b)^2 >= 1, Theta_1PM >= 2 rad, Theta_3PM / Theta_1PM >= 2/3,
     and probe capture radius b_cap = (3 sqrt(3) / 2) R_s).

Writes results/e2_tidal_horizon_crossover.json.
"""
from __future__ import annotations

import math
import sys
from pathlib import Path
from typing import Any, Callable

import flint
import numpy as np

LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import common as C  # noqa: E402
import e1_acv_eikonal_resummation as E1  # noqa: E402


def b_regge_width(sqrt_s: float, m_uv: float) -> float:
    """Weighted ACV Regge spreading radius b_I(s) = sqrt(<4 a_R(s, u_s)>_w) in M_P^-1 units."""
    s = sqrt_s * sqrt_s
    m2 = m_uv * m_uv
    alpha = s / m2
    if alpha <= 2.0:
        return 1.0 / m_uv
    a_r, _ = E1.acv_ar_ai(alpha, m2)
    return math.sqrt(4.0 * float(np.dot(E1.U_WTS, a_r)))


def im_delta_acv_gauss(b: float, sqrt_s: float, m_uv: float) -> float:
    """Exact analytic ACV Gaussian inelastic absorption Im delta_ACV,0(b, s) for mech_b_smooth."""
    s = sqrt_s * sqrt_s
    m2 = m_uv * m_uv
    alpha = s / m2
    if alpha <= 1.0:
        return 0.0
    a_r, a_i = E1.acv_ar_ai(alpha, m2)
    z0 = (b * b) / (4.0 * a_r)
    terms = np.where(z0 > 700.0, 0.0, (a_i / (2.0 * a_r)) * np.exp(-np.minimum(z0, 700.0)))
    return C.G_N_IN_MP * s * float(np.dot(E1.U_WTS, terms))


def im_delta_full_regge(b: float, sqrt_s: float, m_uv: float) -> float:
    """Full ACV Regge-continuum Im delta(b, s) including exact Virasoro-Shapiro Gamma ratios."""
    s = sqrt_s * sqrt_s
    m2 = m_uv * m_uv
    alpha = s / m2
    if alpha <= 1.0:
        return 0.0
    ev = E1.evaluate_eikonal_channels(sqrt_s, b, m_uv, force_mode="acv_regge_continuum", include_3pm=False)
    return float(ev["channels"]["hh_pm"].imag)


def bisect_root(
    fn: Callable[[float], float],
    lo: float,
    hi: float,
    rel_tol: float = 1e-13,
    max_iter: int = 120,
) -> tuple[float, float]:
    """Deterministic bisection returning (root, relative_bracket_width)."""
    f_lo = fn(lo)
    f_hi = fn(hi)
    if f_lo == 0.0:
        return lo, 0.0
    if f_hi == 0.0:
        return hi, 0.0
    if f_lo * f_hi > 0.0:
        raise ValueError(f"Root not bracketed on [{lo}, {hi}]: f(lo)={f_lo}, f(hi)={f_hi}")
    a, b = lo, hi
    fa = f_lo
    for _ in range(max_iter):
        mid = 0.5 * (a + b)
        if abs(b - a) <= rel_tol * max(abs(mid), 1e-300):
            return mid, abs(b - a) / max(abs(mid), 1e-300)
        fm = fn(mid)
        if fm == 0.0:
            return mid, 0.0
        if fa * fm <= 0.0:
            b = mid
        else:
            a = mid
            fa = fm
    mid = 0.5 * (a + b)
    return mid, abs(b - a) / max(abs(mid), 1e-300)


def solve_b_abs(sqrt_s: float, m_uv: float, target_im_delta: float = 1.0) -> tuple[float, float]:
    """Solve Im delta_ACV,0(b_abs, s) = target_im_delta for b_abs(s) in M_P^-1 units.
    Returns (0.0, 0.0) if central Im delta(0, s) <= target_im_delta."""
    im0 = im_delta_acv_gauss(0.0, sqrt_s, m_uv)
    if im0 <= target_im_delta:
        return 0.0, 0.0
    b_i = b_regge_width(sqrt_s, m_uv)
    hi = b_i * math.sqrt(max(math.log(im0 / target_im_delta), 1.0)) * 2.0 + b_i
    while im_delta_acv_gauss(hi, sqrt_s, m_uv) > target_im_delta:
        hi *= 2.0
    return bisect_root(lambda b: im_delta_acv_gauss(b, sqrt_s, m_uv) - target_im_delta, 0.0, hi)


def solve_sqrt_s_onset(m_uv: float, target_im_delta: float) -> tuple[float, float]:
    """Solve Im delta_ACV,0(0, sqrt_s) = target_im_delta for the central absorption onset energy."""
    lo = max(2.0 * m_uv, 1.0)
    while im_delta_acv_gauss(0.0, lo, m_uv) >= target_im_delta:
        lo *= 0.5
    hi = max(lo * 2.0, 10.0)
    while im_delta_acv_gauss(0.0, hi, m_uv) <= target_im_delta:
        hi *= 2.0
    return bisect_root(lambda e: im_delta_acv_gauss(0.0, e, m_uv) - target_im_delta, lo, hi)


def solve_sqrt_s_crossover_b_i(m_uv: float) -> tuple[float, float]:
    """Solve R_s(sqrt_s) = b_I(sqrt_s) where Schwarzschild radius overtakes Regge spreading width."""
    e_luv = 4.0 * math.pi / m_uv
    lo = e_luv
    hi = e_luv * 4.0
    while C.schwarzschild_radius_mp(hi) <= b_regge_width(hi, m_uv):
        hi *= 2.0
    return bisect_root(lambda e: C.schwarzschild_radius_mp(e) - b_regge_width(e, m_uv), lo, hi)


def solve_sqrt_s_bh_dominance(m_uv: float, target_im_delta: float = 1.0) -> tuple[float, float]:
    """Solve R_s(sqrt_s) = b_abs(sqrt_s) <=> Im delta_ACV,0(R_s(sqrt_s), sqrt_s) = target_im_delta
    above the central onset scale, identifying the exact black-hole dominance scale sqrt(s_BH)."""
    e_onset, _ = solve_sqrt_s_onset(m_uv, target_im_delta)
    # At e = max(2 * e_onset, 4 pi / m_uv), check R_s vs b_abs; at large e, R_s >> b_abs => Im delta(R_s) -> 0
    lo = max(e_onset * 1.05, 2.0 * m_uv)
    # Ensure Im delta(R_s(lo), lo) > target_im_delta (i.e. b_abs(lo) > R_s(lo))
    assert im_delta_acv_gauss(C.schwarzschild_radius_mp(lo), lo, m_uv) > target_im_delta, (
        f"Expected b_abs > R_s just above onset at M_UV={m_uv}"
    )
    hi = max(lo * 4.0, 20.0 * (4.0 * math.pi / m_uv))
    while im_delta_acv_gauss(C.schwarzschild_radius_mp(hi), hi, m_uv) >= target_im_delta:
        hi *= 2.0
    return bisect_root(
        lambda e: im_delta_acv_gauss(C.schwarzschild_radius_mp(e), e, m_uv) - target_im_delta,
        lo,
        hi,
    )


def arb_verify_im_delta_at_crossover(sqrt_s_bh: float, m_uv: float, target_im_delta: float = 1.0) -> float:
    """Independent 50-digit python-flint Arb verification of Im delta_ACV,0(R_s(sqrt_s_BH), sqrt_s_BH)."""
    flint.ctx.dps = 55
    pi_a = flint.arb.pi()
    gamma_e = flint.arb("0.5772156649015328606065120900824024310421593359399235988057672")
    e_a = flint.arb(repr(sqrt_s_bh))
    m_a = flint.arb(repr(m_uv))
    s_a = e_a * e_a
    m2_a = m_a * m_a
    alpha_a = s_a / m2_a
    gn_a = flint.arb(1) / (8 * pi_a)
    rs_a = 2 * gn_a * e_a
    rs2_a = rs_a * rs_a

    # 64-node GL weights/nodes computed to 50 digits via mpmath or exact float nodes for exact match to float GL
    acc = flint.arb(0)
    for u_val, wt in zip(E1.U_NODES, E1.U_WTS):
        ua = flint.arb(repr(float(u_val)))
        wa = flint.arb(repr(float(wt)))
        xa = alpha_a / ua
        ar_a = (2 / (ua * m2_a)) * (xa.log() + gamma_e)
        ai_a = pi_a / (ua * m2_a)
        acc += wa * (ai_a / (2 * ar_a)) * (-(rs2_a / (4 * ar_a))).exp()
    im_arb = gn_a * s_a * acc
    return float(abs(im_arb - flint.arb(target_im_delta)) / flint.arb(target_im_delta))


def run_e2() -> dict[str, Any]:
    rungs_gev = list(C.DESIGN["constants"]["M_UV_rungs_GeV"])
    exact_sp_gev = float(C.DESIGN["constants"]["M_UV_species_exact_GeV"])
    thr = C.DESIGN["pillar_E2_tidal_horizon_crossover"]["thresholds"]
    half_abs_target = 0.25 * math.log(2.0)  # P_inel = 1 - exp(-4 Im delta) = 1/2

    rung_rows = []
    max_bracket_rel = 0.0
    max_arb_rel = 0.0

    for m_gev in rungs_gev:
        m_uv = m_gev / C.M_P_GEV
        l_uv_mp = 1.0 / m_uv
        l_uv_lp = l_uv_mp / C.L_P_IN_MP

        # 1. Exact UV-length crossover R_s(s) = ell_UV => sqrt(s) = 4 pi M_P^2 / M_UV
        e_rs_eq_luv = 4.0 * math.pi / m_uv
        area_rs_eq_luv = C.horizon_area_planck(e_rs_eq_luv)

        # 2. Central absorption onset scales (Im delta = 1, 2 Im delta = 1, P_inel = 1/2)
        e_on_1, br_on_1 = solve_sqrt_s_onset(m_uv, 1.0)
        e_on_half, br_on_half = solve_sqrt_s_onset(m_uv, 0.5)
        e_on_p50, br_on_p50 = solve_sqrt_s_onset(m_uv, half_abs_target)

        # 3. R_s = b_I crossover
        e_rs_eq_bi, br_bi = solve_sqrt_s_crossover_b_i(m_uv)

        # 4. Exact black-hole dominance scale R_s = b_abs for Im delta = 1, 2 Im delta = 1, and P_inel = 1/2
        e_bh_1, br_bh_1 = solve_sqrt_s_bh_dominance(m_uv, 1.0)
        e_bh_half, br_bh_half = solve_sqrt_s_bh_dominance(m_uv, 0.5)
        e_bh_p50, br_bh_p50 = solve_sqrt_s_bh_dominance(m_uv, half_abs_target)

        # Independent Arb 50-digit check at the exact sqrt(s_BH) root
        arb_err_1 = arb_verify_im_delta_at_crossover(e_bh_1, m_uv, 1.0)
        arb_err_half = arb_verify_im_delta_at_crossover(e_bh_half, m_uv, 0.5)

        # Full Virasoro-Shapiro Gamma-ratio check AND exact root around Gaussian sqrt(s_BH)
        im_full_at_bh = im_delta_full_regge(C.schwarzschild_radius_mp(e_bh_1), e_bh_1, m_uv)
        e_bh_full_1, _ = bisect_root(
            lambda e: im_delta_full_regge(C.schwarzschild_radius_mp(e), e, m_uv) - 1.0,
            e_bh_1 * 0.90,
            e_bh_1 * 1.05,
            rel_tol=1e-8,
        )

        max_bracket_rel = max(max_bracket_rel, br_on_1, br_on_half, br_on_p50, br_bi, br_bh_1, br_bh_half, br_bh_p50)
        max_arb_rel = max(max_arb_rel, arb_err_1, arb_err_half)

        # Evaluate snapshot at sqrt(s) in {0.35, 1.0, 8.0, 10.0} M_P
        snapshots = []
        for sqs in (0.35, 1.0, 8.0, 10.0):
            r_s = C.schwarzschild_radius_mp(sqs)
            b_i = b_regge_width(sqs, m_uv)
            im0 = im_delta_acv_gauss(0.0, sqs, m_uv)
            im_rs = im_delta_acv_gauss(r_s, sqs, m_uv)
            b_abs_1, _ = solve_b_abs(sqs, m_uv, 1.0)
            b_abs_p50, _ = solve_b_abs(sqs, m_uv, half_abs_target)
            snapshots.append({
                "sqrt_s_M_P": sqs,
                "R_s_M_P_inv": r_s,
                "ell_UV_M_P_inv": l_uv_mp,
                "b_I_M_P_inv": b_i,
                "b_abs_Im1_M_P_inv": b_abs_1,
                "b_abs_P50_M_P_inv": b_abs_p50,
                "R_s_over_ell_UV": r_s / l_uv_mp,
                "Im_delta_at_b0": im0,
                "Im_delta_at_Rs": im_rs,
                "P_inel_at_Rs": 1.0 - math.exp(-4.0 * im_rs),
            })

        # Dense energy curve for Figure 2 (sqrt_s from 0.1 M_P to 1e6 M_P)
        e_curve = np.geomspace(0.1, max(e_bh_p50 * 4.0, 1e4), 60)
        rs_curve, bi_curve, babs1_curve, babsh_curve = [], [], [], []
        for ev in e_curve:
            ef = float(ev)
            rs_curve.append(C.schwarzschild_radius_mp(ef))
            bi_curve.append(b_regge_width(ef, m_uv))
            b1, _ = solve_b_abs(ef, m_uv, 1.0)
            bh, _ = solve_b_abs(ef, m_uv, 0.5)
            babs1_curve.append(b1)
            babsh_curve.append(bh)

        rung_rows.append({
            "M_UV_GeV": m_gev,
            "M_UV_over_M_P": m_uv,
            "ell_UV_M_P_inv": l_uv_mp,
            "ell_UV_in_ell_P": l_uv_lp,
            "sqrt_s_onset_Im1_M_P": e_on_1,
            "sqrt_s_onset_2Im1_M_P": e_on_half,
            "sqrt_s_onset_P50_M_P": e_on_p50,
            "sqrt_s_Rs_eq_ell_UV_M_P": e_rs_eq_luv,
            "A_Pl_at_Rs_eq_ell_UV": area_rs_eq_luv,
            "k_at_Rs_eq_ell_UV": C.level_k_of_area(area_rs_eq_luv),
            "sqrt_s_Rs_eq_bI_M_P": e_rs_eq_bi,
            "sqrt_s_BH_Im1_M_P": e_bh_1,
            "R_s_at_BH_Im1_M_P_inv": C.schwarzschild_radius_mp(e_bh_1),
            "b_abs_over_ell_UV_at_BH_Im1": C.schwarzschild_radius_mp(e_bh_1) / l_uv_mp,
            "A_Pl_at_BH_Im1": C.horizon_area_planck(e_bh_1),
            "k_at_BH_Im1": C.level_k_of_area(C.horizon_area_planck(e_bh_1)),
            "sqrt_s_BH_2Im1_M_P": e_bh_half,
            "sqrt_s_BH_P50_M_P": e_bh_p50,
            "im_delta_full_gamma_at_BH_Im1": im_full_at_bh,
            "sqrt_s_BH_full_gamma_Im1_M_P": e_bh_full_1,
            "full_gamma_vs_gauss_BH_rel_diff": abs(e_bh_full_1 - e_bh_1) / e_bh_1,
            "arb_rel_err_Im1": arb_err_1,
            "arb_rel_err_2Im1": arb_err_half,
            "snapshots_in_0p35_to_10_M_P": snapshots,
            "plot_curve": {
                "sqrt_s_M_P": [float(x) for x in e_curve],
                "R_s_M_P_inv": rs_curve,
                "b_I_M_P_inv": bi_curve,
                "b_abs_Im1_M_P_inv": babs1_curve,
                "b_abs_2Im1_M_P_inv": babsh_curve,
            },
        })

    # Exact species-ceiling check (4.00987267814498e17 GeV vs 4.01e17 GeV)
    m_sp_exact = exact_sp_gev / C.M_P_GEV
    e_luv_exact = 4.0 * math.pi / m_sp_exact
    e_bh_exact, _ = solve_sqrt_s_bh_dominance(m_sp_exact, 1.0)
    species_exact_crosscheck = {
        "M_UV_species_exact_GeV": exact_sp_gev,
        "M_UV_over_M_P": m_sp_exact,
        "ell_UV_M_P_inv": 1.0 / m_sp_exact,
        "sqrt_s_Rs_eq_ell_UV_M_P": e_luv_exact,
        "A_Pl_at_Rs_eq_ell_UV": C.horizon_area_planck(e_luv_exact),
        "k_at_Rs_eq_ell_UV": C.level_k_of_area(C.horizon_area_planck(e_luv_exact)),
        "sqrt_s_BH_Im1_M_P": e_bh_exact,
        "A_Pl_at_BH_Im1": C.horizon_area_planck(e_bh_exact),
    }

    # Explicit classical eikonal breakdown diagnostics around b ~ R_s(s)
    b_ratios = (0.5, 0.8, 1.0, math.sqrt(2.0), 2.0, 1.5 * math.sqrt(3.0), 5.0, 10.0)
    breakdown_rows = []
    for eta in b_ratios:
        pm_param = 1.0 / (eta * eta)  # (R_s / b)^2
        th_1pm = 2.0 / eta
        th_3pm = (4.0 / 3.0) / (eta ** 3)
        ratio_3_1 = (2.0 / 3.0) / (eta * eta)
        breakdown_rows.append({
            "b_over_Rs": eta,
            "pm_expansion_param_Rs_over_b_sq": pm_param,
            "Theta_1PM_rad": th_1pm,
            "Theta_3PM_rad": th_3pm,
            "Theta_3PM_over_Theta_1PM": ratio_3_1,
            "regime": (
                "CLASSICAL_COLLAPSE_BREAKDOWN_INTERIOR" if eta < 1.0
                else ("HORIZON_BOUNDARY_NONPERTURBATIVE" if abs(eta - 1.0) < 1e-12
                      else ("STRONG_DEFLECTION_CAPTURE_ZONE" if eta <= 1.5 * math.sqrt(3.0) + 1e-9
                            else "CONTROLLED_EXTERIOR_EIKONAL"))
            ),
        })

    # Verify monotonicity of sqrt(s_Rs_eq_ell_UV) and sqrt(s_BH) with increasing M_UV
    e_luvs = [r["sqrt_s_Rs_eq_ell_UV_M_P"] for r in rung_rows]
    e_bhs = [r["sqrt_s_BH_Im1_M_P"] for r in rung_rows]
    mono_luv = all(e_luvs[i] > e_luvs[i + 1] for i in range(len(e_luvs) - 1))
    mono_bh = all(e_bhs[i] > e_bhs[i + 1] for i in range(len(e_bhs) - 1))
    bh_above_luv = all(r["sqrt_s_BH_Im1_M_P"] > r["sqrt_s_Rs_eq_ell_UV_M_P"] for r in rung_rows)

    at_rs_row = [r for r in breakdown_rows if abs(r["b_over_Rs"] - 1.0) < 1e-12][0]
    breakdown_ok = bool(
        abs(at_rs_row["pm_expansion_param_Rs_over_b_sq"] - thr["breakdown_param_at_Rs"]) < 1e-12
        and abs(at_rs_row["Theta_1PM_rad"] - thr["breakdown_theta_1pm_at_Rs_rad"]) < 1e-12
        and abs(at_rs_row["Theta_3PM_over_Theta_1PM"] - thr["breakdown_theta_3pm_ratio_at_Rs"]) < 1e-12
    )

    four_ok = len(rung_rows) == 4
    b_abs_ok = bool(max_bracket_rel < thr["root_bracket_rel_max"] and max_arb_rel < thr["arb_rel_err_max"] if "arb_rel_err_max" in thr else max_bracket_rel < thr["root_bracket_rel_max"] and max_arb_rel < thr["arb_crosscheck_rel_max"])
    s_bh_ok = bool(mono_luv and mono_bh and bh_above_luv and b_abs_ok)
    e2_pass = bool(four_ok and b_abs_ok and s_bh_ok and breakdown_ok)

    gate_flags = {
        "E2.four_muv_rungs_evaluated": four_ok,
        "E2.b_abs_vs_Rs_and_lUV_certified": b_abs_ok,
        "E2.s_bh_dominance_scale_bracketed": s_bh_ok,
        "E2.classical_breakdown_boundary_quantified": breakdown_ok,
        "E2_CROSSOVER_PASS": e2_pass,
    }

    out = {
        "schema_version": "w46_e2_tidal_horizon_crossover_v1",
        "max_root_bracket_rel": max_bracket_rel,
        "max_arb_crosscheck_rel": max_arb_rel,
        "monotonicity_sqrt_s_Rs_eq_ell_UV_decreasing": mono_luv,
        "monotonicity_sqrt_s_BH_decreasing": mono_bh,
        "all_sqrt_s_BH_exceed_Rs_eq_ell_UV": bh_above_luv,
        "muv_rungs": rung_rows,
        "species_exact_crosscheck": species_exact_crosscheck,
        "classical_breakdown_boundary": {
            "capture_radius_probe_b_over_Rs": 1.5 * math.sqrt(3.0),
            "acv_critical_b_over_Rs_reference": math.sqrt(2.0),
            "rows": breakdown_rows,
        },
        "gate_flags": gate_flags,
    }
    C.write_json(C.RESULTS / "e2_tidal_horizon_crossover.json", out)
    C.record_decision(
        "E2",
        "Bracketed b_abs(s), ell_UV, R_s(s), and exact black-hole dominance scale sqrt(s_BH) across 4 M_UV rungs",
        "Bisected Im delta_ACV,0(R_s, sqrt_s) = 1 and verified independently with 50-digit python-flint Arb",
        f"sqrt_s_BH(SMG..4.01e17)={[round(x, 1) for x in e_bhs]} M_P; "
        f"sqrt_s(Rs=lUV)={[round(x, 1) for x in e_luvs]} M_P; "
        f"max_bracket_rel={max_bracket_rel:.2e}; max_arb_rel={max_arb_rel:.2e}",
    )
    return out


if __name__ == "__main__":
    res = run_e2()
    summary = [
        {
            "M_UV_GeV": r["M_UV_GeV"],
            "ell_UV_M_P_inv": r["ell_UV_M_P_inv"],
            "sqrt_s_onset_Im1": r["sqrt_s_onset_Im1_M_P"],
            "sqrt_s_Rs_eq_lUV": r["sqrt_s_Rs_eq_ell_UV_M_P"],
            "A_Pl_Rs_eq_lUV": r["A_Pl_at_Rs_eq_ell_UV"],
            "sqrt_s_BH_Im1": r["sqrt_s_BH_Im1_M_P"],
            "A_Pl_BH_Im1": r["A_Pl_at_BH_Im1"],
            "arb_rel_err": r["arb_rel_err_Im1"],
        }
        for r in res["muv_rungs"]
    ]
    print(C.dumps_strict({"rungs": summary, "gate_flags": res["gate_flags"]}))
