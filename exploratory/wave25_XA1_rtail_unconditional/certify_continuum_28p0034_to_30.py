"""Addendum to Wave 25 X-A1-Rtail-Unconditional:
Certify the minimal repair endpoint c1 = 28.0034 unconditionally across ALL spins and ALL masses
for BOTH Ig1 and Ig2 via exact quadratic-in-(1/nu^2) discriminant completion (4*A*D > B^2),
thereby extending unconditional all-spin, all-mass R_tail positivity by exact affine convexity
across the ENTIRE real continuum c1 in [28.0034, 30] (within 8.55e-5 of c1_crit = 28.0033145!).
"""
from __future__ import annotations

import json
import math
import time
from fractions import Fraction as Q
from pathlib import Path
from typing import Any

import mpmath as mp
from flint import arb, ctx

import certify_rtail_unconditional as base

HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results"
RESULTS.mkdir(parents=True, exist_ok=True)

ctx.dps = 50
mp.mp.dps = 35


def certify_analytical_tail_quadratic_ge_Bcut(
    phi_q: list[Q], W_q: list[Q], a0: arb, K4: arb, B_cut: int
) -> dict[str, Any]:
    """Certify A(b) + B(b)*lam + D(b)*lam^2 > 0 for ALL b >= B_cut and ALL lam >= 0 analytically.

    On [B_cut, inf):
      A(b) = C_inf(b) >= c0_lb / b^3          (from exact DLMF 11.5.2 / Watson tail on b^3 C_inf)
      D(b) = a0*b^4 - K4*b^{3/2} >= d0_lb * b^4   where d0_lb = a0 - K4 / B_cut^{5/2} > 0
      |B(b)| = |tilde_C2(b)| <= M_W_ub / b    (from exact I_k reduction of b * tilde_C2(b))
    Therefore for EVERY b >= B_cut:
      4 * A(b) * D(b) >= 4 * c0_lb * d0_lb * b
      B(b)^2          <= M_W_ub^2 / b^2
    so 4*A*D - B^2 >= 4*c0_lb*d0_lb*B_cut - M_W_ub^2 / B_cut^2 > 0 guarantees positivity for ALL lam >= 0!
    """
    B = arb(B_cut)
    tail_cinf = base.certify_analytical_tail_ge_Bcut(phi_q, B_cut, power_p=3)
    c0_lb = arb(str(tail_cinf["certified_margin_lb"])) if tail_cinf["certified_positive_all_b_ge_Bcut"] else arb(0)
    # Recompute c0_lb in full Arb precision (without float truncation)
    cJ0_p, cJ1_p, cI0_p = base.exact_tail_coeffs_in_J0_J1_I0(phi_q)
    c_J0_bd = (arb(2) / arb.pi()).sqrt()
    M1_B = (B.bessel_j(1) ** 2 + B.bessel_y(1) ** 2).sqrt()
    c_J1_bd = B.sqrt() * M1_B

    def _bound_b_pow_F(coeffs_q: list[Q], power_p: int) -> tuple[arb, arb]:
        """Return rigorous (lb, ub_abs) for b^power_p * int_0^1 P(t) J_0(b t) dt on ALL b >= B_cut."""
        cJ0, cJ1, cI0 = base.exact_tail_coeffs_in_J0_J1_I0(coeffs_q)
        lead_m = power_p - 1
        assert all(m >= lead_m for m in cI0)
        non_osc_lb = base._arb_q(cI0.get(lead_m, Q(0)))
        non_osc_abs_ub = abs(base._arb_q(cI0.get(lead_m, Q(0))))
        for m, v in cI0.items():
            if m == lead_m:
                continue
            va = base._arb_q(v)
            non_osc_abs_ub += abs(va) / (B ** (m - lead_m))
            if va < arb(0):
                non_osc_lb += va / (B ** (m - lead_m))
        osc_ub = arb(0)
        for m, v in cJ0.items():
            osc_ub += abs(base._arb_q(v)) * c_J0_bd / (B ** (m - power_p + arb("0.5")))
        for m, v in cJ1.items():
            osc_ub += abs(base._arb_q(v)) * c_J1_bd / (B ** (m - power_p + arb("0.5")))
        for m, v in cI0.items():
            va = abs(base._arb_q(v))
            osc_ub += va * (c_J1_bd / (B ** (m - power_p + arb("1.5"))) + c_J0_bd / (B ** (m - power_p + arb("2.5"))))
        return (non_osc_lb - osc_ub).lower(), (non_osc_abs_ub + osc_ub).upper()

    c0_lb, _ = _bound_b_pow_F(phi_q, power_p=3)
    w_lb, M_W_ub = _bound_b_pow_F(W_q, power_p=1)

    d0_lb = (a0 - K4 / (B ** arb("2.5"))).lower()
    assert c0_lb > arb(0) and d0_lb > arb(0)

    lhs_4AD_lb = (arb(4) * c0_lb * d0_lb * B).lower()
    rhs_B2_ub = ((M_W_ub * M_W_ub) / (B * B)).upper()
    disc_margin = (lhs_4AD_lb - rhs_B2_ub).lower()

    return {
        "B_cut": B_cut,
        "c0_b3_Cinf_lb": float(c0_lb),
        "d0_b4_excess_lb": float(d0_lb),
        "M_W_b_abs_ub": float(M_W_ub),
        "w_b_direct_lb": float(w_lb),
        "lhs_4AD_min_at_Bcut": float(lhs_4AD_lb),
        "rhs_B2_max_at_Bcut": float(rhs_B2_ub),
        "discriminant_ratio_4AD_over_B2": float((lhs_4AD_lb / rhs_B2_ub).lower()),
        "certified_positive_all_b_ge_Bcut_all_lam": bool(disc_margin > arb(0)),
    }


def certify_1D_quadratic_on_interval(
    phi_q: list[Q],
    W_q: list[Q],
    nu_min: arb,
    K_tot: arb,
    a0: arb,
    bt_star: arb,
    b_lo: arb,
    b_hi: arb,
    max_depth: int = 24,
) -> dict[str, Any]:
    """Certify A(b) + B(b)*lam + (a0*b^4 - K_tot*b^{3/2})*lam^2 > 0 for ALL b in [b_lo, b_hi]
    and ALL lam in (0, 1/nu_min^2].

    - Where a >= bt_star: D(b) = a0*b^4 - K_tot*b^{3/2} > 0, so a panel passes whenever A > 0 AND EITHER:
        (i)  A + B/nu_min^2 > 0  (linear convexity on [0, 1/nu_min^2]), OR
        (ii) 4 * A * D > B^2     (exact global quadratic discriminant positivity for ALL lam >= 0!).
    - Where a < bt_star: uses the conservative linear test with net deficit <= max(0, K_tot*b^{3/2} - a0*a^4)/nu_min^4.
    """
    inv_nu2 = arb(1) / (nu_min * nu_min)
    inv_nu4 = inv_nu2 * inv_nu2
    is_small = bool(b_hi <= arb(18))
    if is_small:
        dc_global = base._int_t_abs_poly_ub(phi_q)
        dw_global = base._int_t_abs_poly_ub(W_q)
    else:
        cJ0_p, cJ1_p, cI0_p = base.exact_tail_coeffs_in_J0_J1_I0(phi_q)
        dJ0_p, dJ1_p, dI0_p = base._exact_deriv_tail_coeffs(phi_q)
        cJ0_w, cJ1_w, cI0_w = base.exact_tail_coeffs_in_J0_J1_I0(W_q)
        dJ0_w, dJ1_w, dI0_w = base._exact_deriv_tail_coeffs(W_q)

    span = float((b_hi - b_lo).upper())
    step = 0.25 if is_small else 0.5
    n_init = max(8, int(math.ceil(span / step)))
    stack: list[tuple[arb, arb, int]] = []
    for k in range(n_init - 1, -1, -1):
        a = b_lo + (b_hi - b_lo) * arb(k) / arb(n_init)
        b = b_lo + (b_hi - b_lo) * arb(k + 1) / arb(n_init)
        stack.append((a, b, 0))

    panels = 0
    quad_panels = 0
    min_disc_ratio = arb("1e30")
    min_cinf_lb = arb("1e9")
    min_full_expr_lb = arb("1e9")

    while stack:
        a, b, depth = stack.pop()
        mid = (a + b) / arb(2)
        rad = ((b - a) / arb(2)).upper()

        if is_small:
            c_mid = base._eval_poly_J0_point_small_b(phi_q, mid)
            w_mid = base._eval_poly_J0_point_small_b(W_q, mid)
            c_enc = c_mid + arb(0, (dc_global * rad).upper())
            w_enc = w_mid + arb(0, (dw_global * rad).upper())
        else:
            b_ball = mid + arb(0, rad)
            J0_m, J1_m = mid.bessel_j(0), mid.bessel_j(1)
            I0_m, _ = base.arb_I0_and_deriv(mid)
            J0_b, J1_b = b_ball.bessel_j(0), b_ball.bessel_j(1)
            I0_b, _ = base.arb_I0_and_deriv(b_ball)
            c_mid = base._eval_reduced_at_b(cJ0_p, cJ1_p, cI0_p, mid, J0_m, J1_m, I0_m)
            dc_ball = base._eval_reduced_at_b(dJ0_p, dJ1_p, dI0_p, b_ball, J0_b, J1_b, I0_b)
            w_mid = base._eval_reduced_at_b(cJ0_w, cJ1_w, cI0_w, mid, J0_m, J1_m, I0_m)
            dw_ball = base._eval_reduced_at_b(dJ0_w, dJ1_w, dI0_w, b_ball, J0_b, J1_b, I0_b)
            c_enc = c_mid + dc_ball * arb(0, rad)
            w_enc = w_mid + dw_ball * arb(0, rad)

        if a < bt_star:
            b_rem_hi = b if b <= bt_star else bt_star
            net_def = (K_tot * (b_rem_hi ** arb("1.5")) - a0 * (a ** 4)).upper()
            rem_ub = (net_def * inv_nu4).upper() if net_def > arb(0) else arb(0)
            f1_lb = (c_enc - rem_ub).lower()
            f2_lb = (c_enc + w_enc * inv_nu2 - rem_ub).lower()
            if f1_lb > arb(0) and f2_lb > arb(0):
                panels += 1
                if f1_lb < min_cinf_lb:
                    min_cinf_lb = f1_lb
                panel_full = f1_lb if f1_lb < f2_lb else f2_lb
                if panel_full < min_full_expr_lb:
                    min_full_expr_lb = panel_full
                continue
        else:
            A_lb = c_enc.lower()
            if A_lb > arb(0):
                # Path (i): linear convexity on [0, 1/nu_min^2] (since D(b) > 0 on a >= bt_star)
                f_end_lb = (c_enc + w_enc * inv_nu2).lower()
                if f_end_lb > arb(0):
                    panels += 1
                    if A_lb < min_cinf_lb:
                        min_cinf_lb = A_lb
                    panel_full = A_lb if A_lb < f_end_lb else f_end_lb
                    if panel_full < min_full_expr_lb:
                        min_full_expr_lb = panel_full
                    continue
                # Path (ii): exact quadratic discriminant 4 * A_lb * D_lb > B_abs_ub^2!
                # Global minimum of A_lb - B_abs_ub*lam + D_lb*lam^2 over all lam >= 0 is A_lb - B_abs_ub^2/(4*D_lb) > 0.
                D_lb = (a0 * (a ** 4) - K_tot * (b ** arb("1.5"))).lower()
                B_abs_ub = abs(w_enc).upper()
                if D_lb > arb(0):
                    lhs_4AD = (arb(4) * A_lb * D_lb).lower()
                    rhs_B2 = (B_abs_ub * B_abs_ub).upper()
                    if lhs_4AD > rhs_B2:
                        quad_min_lb = (A_lb - rhs_B2 / (arb(4) * D_lb)).lower()
                        if quad_min_lb > arb(0):
                            panels += 1
                            quad_panels += 1
                            ratio = (lhs_4AD / rhs_B2).lower()
                            if ratio < min_disc_ratio:
                                min_disc_ratio = ratio
                            if A_lb < min_cinf_lb:
                                min_cinf_lb = A_lb
                            if quad_min_lb < min_full_expr_lb:
                                min_full_expr_lb = quad_min_lb
                            continue

        if depth >= max_depth:
            return {
                "certified": False,
                "panels": panels,
                "quad_panels": quad_panels,
                "failed_interval": [float(a), float(b)],
            }
        stack.append((mid, b, depth + 1))
        stack.append((a, mid, depth + 1))

    return {
        "certified": True,
        "panels": panels,
        "quad_panels": quad_panels,
        "min_cinf_lb": float(min_cinf_lb),
        "min_full_expr_lb": float(min_full_expr_lb),
        "min_disc_ratio_4AD_over_B2": float(min_disc_ratio) if quad_panels > 0 else None,
    }


def main() -> None:
    t0 = time.perf_counter()
    c1_q = Q(140017, 5000)  # 28.0034
    C_J1 = base.certify_sup_sqrt_z_J1()
    phi_q, W_dict = base.get_W_polys(c1_q)

    print("Certifying minimal repair endpoint c1 = 28.0034 (Ig1 & Ig2, ALL l & ALL m >= M)...", flush=True)
    t1 = base.certify_T1_low_l_large_m(c1_q)
    t2 = base.certify_T2_high_l_large_x(c1_q)

    B_cut = 1500
    t3_channels: dict[str, Any] = {}
    for s_idx, name, ell_min, x0 in ((1, "ig1", 202, Q(1, 8)), (2, "ig2", 201, Q(3, 40))):
        k4 = base.compute_rigorous_K4(c1_q, s_idx, x0, ell_min, C_J1)
        nu_min = arb(ell_min) + arb("0.5")
        res_lo = certify_1D_quadratic_on_interval(
            phi_q, W_dict[s_idx], nu_min, k4["_K_tot_arb"], k4["_a0_arb"], k4["_bt_star_arb"], arb(0), arb(18)
        )
        res_hi = certify_1D_quadratic_on_interval(
            phi_q, W_dict[s_idx], nu_min, k4["_K_tot_arb"], k4["_a0_arb"], k4["_bt_star_arb"], arb(18), arb(B_cut)
        )
        tail_q = certify_analytical_tail_quadratic_ge_Bcut(phi_q, W_dict[s_idx], k4["_a0_arb"], k4["_K_tot_arb"], B_cut)
        ok = bool(res_lo["certified"] and res_hi["certified"] and tail_q["certified_positive_all_b_ge_Bcut_all_lam"])
        k4_clean = {k: v for k, v in k4.items() if not k.startswith("_")}
        t3_channels[name] = {
            "K4_jet_enclosure": k4_clean,
            "finite_0_18": res_lo,
            "finite_18_Bcut": res_hi,
            "tail_quadratic_ge_Bcut": tail_q,
            "certified": ok,
        }
        print(
            f"  28.0034 {name}: cert={ok} panels=({res_lo['panels']},{res_hi['panels']}) "
            f"quad_panels={res_hi['quad_panels']} min_4AD/B2={res_hi['min_disc_ratio_4AD_over_B2']} "
            f"tail_4AD/B2={tail_q['discriminant_ratio_4AD_over_B2']:.2e}",
            flush=True,
        )

    # Direct 35-digit mpmath finite-l quadrature spot-checks at c1 = 28.0034 (near trough b=296, 308.6!)
    c1_mp = mp.mpf("28.0034")
    a1, a2, a3 = c1_mp, (2100 - 51 * c1_mp) / 8, 63 * (c1_mp - 60) / 8
    phi_mp = lambda p: (1 - p) ** 3 * (a1 * p + a2 * p**2 + a3 * p**3)
    spots_280034 = []
    for ch, l_val, b_target in (
        ("ig1", 202, 296.0),
        ("ig2", 201, 296.0),
        ("ig1", 500, 308.61),
        ("ig2", 501, 308.61),
        ("ig1", 2000, 308.61),
        ("ig2", 2001, 308.61),
    ):
        nu = l_val + 0.5
        x_val = mp.sin(mp.mpf(str(b_target)) / (2 * nu)) ** 2
        if ch == "ig1":
            val = float(mp.quad(lambda p: phi_mp(p) * (mp.legendre(l_val, 1 - 2 * x_val * p**2) - x_val * p**2) / (1 - x_val * p**2), [0, 1]))
        else:
            val = float(mp.quad(lambda p: phi_mp(p) * (mp.jacobi(l_val - 2, 0, 4, 1 - 2 * x_val * p**2) + x_val * p**2 / (1 + x_val * p**2)), [0, 1]))
        spots_280034.append({
            "channel": ch,
            "l": l_val,
            "b_tilde_target": b_target,
            "x": float(x_val),
            "exact_quadrature": val,
            "strictly_positive": val > 0.0,
        })

    # Verify continuum closure [28.0034, 30] via exact affinity using our certified endpoints 28.0034 and 30!
    main_res = json.loads((RESULTS / "rtail_unconditional_results.json").read_text(encoding="utf-8"))
    r30 = main_res["ladder_rungs"]["30"]
    ep_30_ok = bool(
        r30["t1_low_l_large_m_ig1_certified"]
        and r30["t1_low_l_large_m_ig2_certified"]
        and r30["t2_high_l_large_x_ig1_certified"]
        and r30["t2_high_l_large_x_ig2_certified"]
        and r30["t3_high_l_small_x_ig1_certified"]
        and r30["t3_high_l_small_x_ig2_certified"]
    )
    ep_280034_ok = bool(
        t1["t1_ig1_certified"]
        and t1["t1_ig2_certified"]
        and t2["t2_ig1_certified"]
        and t2["t2_ig2_certified"]
        and t3_channels["ig1"]["certified"]
        and t3_channels["ig2"]["certified"]
    )
    continuum_ok = ep_280034_ok and ep_30_ok and all(s["strictly_positive"] for s in spots_280034)

    out = {
        "addendum": "Continuum [28.0034, 30] Unconditional All-Spin All-Mass R_tail Certification via Quadratic Discriminant Completion (4*A*D > B^2) + Affine Convexity",
        "c1_lower_endpoint": "140017/5000",
        "c1_upper_endpoint": "30",
        "c1_crit_refuted": 28.0033144647,
        "gap_above_c1_crit": round(28.0034 - 28.0033144647, 10),
        "endpoint_28p0034_unconditional_certified": ep_280034_ok,
        "endpoint_30_unconditional_certified": ep_30_ok,
        "continuum_28p0034_to_30_certified_all_l_all_m": continuum_ok,
        "endpoint_28p0034_details": {
            "T1": t1,
            "T2": t2,
            "T3": t3_channels,
        },
        "direct_quadrature_spotchecks_28p0034": spots_280034,
        "elapsed_sec": round(time.perf_counter() - t0, 2),
    }
    out_path = RESULTS / "continuum_28p0034_to_30.json"
    out_path.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"CONTINUUM [28.0034, 30] CERTIFIED={continuum_ok} in {out['elapsed_sec']}s -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
