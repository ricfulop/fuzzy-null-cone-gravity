"""Stage E3: SHA-pinned SM G3 (beta_SM^2 & charged-species bound) upgrade, sharper pi-ray g2 bound,
and outward-rounded route-specific G1c IR cutoff ceilings at m_IR/M = H0/m_e across all 5 certified rays.

Consumes:
  - design_gate.json (frozen constants & SHA-256 pins)
  - inputs/{g2_g3_results, sm_light_spectrum_v1, beta_g2_handoff, w_sector_v1}.json (vendored byte-identical)
  - results/e2_allspin_certification.json (Stage E2 exact-rational certified functionals & T2/T3 bounds)

Produces:
  - results/e3_g3_sm_upgrade.json
"""
from __future__ import annotations

import hashlib
import json
import math
import time
from fractions import Fraction as Q
from pathlib import Path
from typing import Any

from flint import arb, ctx, fmpq

HERE = Path(__file__).resolve().parent
INPUTS = HERE / "inputs"
RESULTS = HERE / "results"
RESULTS.mkdir(parents=True, exist_ok=True)

ctx.dps = 50


def _arb_q(q: Q) -> arb:
    return arb(fmpq(q.numerator, q.denominator))


def _dyadic_to_fraction(man: int, exp: int) -> Q:
    if exp >= 0:
        return Q(man) * (Q(2) ** exp)
    return Q(man, 1 << (-exp))


def _dyadic_to_arb(d: dict[str, Any], expected_dir: str) -> arb:
    """Reconstruct exact lossless Arb value from an exported directed dyadic (closes F06)."""
    if d.get("direction") != expected_dir:
        raise ValueError(f"Expected dyadic direction {expected_dir!r}, got {d.get('direction')!r}")
    man = int(d["man"])
    exp = int(d["exp"])
    if str(man) != d["man"] or type(d["exp"]) is not int:
        raise ValueError(f"Malformed dyadic: {d}")
    q = _dyadic_to_fraction(man, exp)
    return _arb_q(q)


def _outward_float_from_fraction(q: Q, direction: str) -> float:
    """Return IEEE-754 float f such that BOTH Fraction(f) AND Fraction(repr(f)) lie strictly outward of q."""
    f = float(q)
    if not math.isfinite(f):
        raise ValueError(f"Non-finite outward float for {q}")
    if direction == "up":
        while Q(f) < q or Q(repr(f)) < q:
            f = math.nextafter(f, math.inf)
    elif direction == "down":
        while Q(f) > q or Q(repr(f)) > q:
            f = math.nextafter(f, -math.inf)
    else:
        raise ValueError(f"Unknown direction {direction!r}")
    return f


def _arb_to_dyadic(x: arb, direction: str) -> dict[str, Any]:
    """Export lossless exact directed dyadic from an Arb enclosure (closes F06)."""
    if direction == "up":
        ep = x.upper()
    elif direction == "down":
        ep = x.lower()
    else:
        raise ValueError(f"Unknown direction {direction!r}")
    assert ep.rad() == arb(0), f"Non-zero endpoint radius: {ep}"
    if ep == arb(0):
        man, exp = 0, 0
    else:
        m_f, e_f = ep.man_exp()
        man, exp = int(m_f), int(e_f)
    q = _dyadic_to_fraction(man, exp)
    ep_check = _arb_q(q)
    if direction == "up":
        assert ep_check >= x.upper(), f"Dyadic upper check failed: {ep_check} < {x.upper()}"
    else:
        assert ep_check <= x.lower(), f"Dyadic lower check failed: {ep_check} > {x.lower()}"
    f_out = _outward_float_from_fraction(q, direction)
    return {
        "man": str(man),
        "exp": exp,
        "direction": direction,
        "float_outward": f_out,
    }


def _outward_up(x: arb) -> float:
    """Strictly outward-rounded IEEE-754 upper bound >= x.upper() (both binary64 and repr)."""
    return _arb_to_dyadic(x, "up")["float_outward"]


def _outward_down(x: arb) -> float:
    """Strictly outward-rounded IEEE-754 lower bound <= x.lower() (both binary64 and repr)."""
    return _arb_to_dyadic(x, "down")["float_outward"]


def _expand_phi_deg4(cs: list[Q]) -> list[Q]:
    """Expand (1 - p)^3 * sum_{k=1}^4 c_k p^k into [p^0..p^7]."""
    assert len(cs) == 4
    poly_a = [Q(1), Q(-3), Q(3), Q(-1)]
    poly_b = [Q(0)] + list(cs)
    out = [Q(0)] * (len(poly_a) + len(poly_b) - 1)
    for i, a in enumerate(poly_a):
        for j, b in enumerate(poly_b):
            out[i + j] += a * b
    return out


def verify_pins(gate: dict[str, Any]) -> tuple[bool, dict[str, Any], dict[str, dict[str, Any]]]:
    """Verify SHA-256 of all 4 vendored SM input JSONs against frozen design_gate.json."""
    pins = gate["pinned_sm_inputs"]
    pin_report: dict[str, Any] = {}
    loaded: dict[str, dict[str, Any]] = {}
    all_ok = True
    for fname, meta in pins.items():
        fpath = INPUTS / fname
        if not fpath.exists():
            raise FileNotFoundError(f"Vendored pinned input missing: {fpath}")
        raw = fpath.read_bytes()
        got_sha = hashlib.sha256(raw).hexdigest()
        exp_sha = meta["sha256"]
        ok = got_sha == exp_sha
        all_ok = all_ok and ok
        pin_report[fname] = {
            "expected_sha256": exp_sha,
            "actual_sha256": got_sha,
            "match": ok,
            "bytes": len(raw),
        }
        loaded[fname] = json.loads(raw.decode("utf-8"))
    return all_ok, pin_report, loaded


def eval_exact_finite_eps_low_energy(
    phig_q: list[Q], eps: arb
) -> tuple[arb, arb, arb]:
    """Exact 50-digit Arb low-energy coefficients on [eps, 1] with zero O(eps) truncation!

    Returns (mu0_eps, four_mu1_eps, pole_int_eps) where:
      mu0_eps       = int_eps^1 phi_g(p) dp
      four_mu1_eps  = 4 * int_eps^1 p^2 phi_g(p) dp
      pole_int_eps  = int_eps^1 phi_g(p) / p^2 dp = c1 * log(1/eps) + c0 - sum_{k>=2} a_k/(k-1) eps^{k-1}
    """
    assert phig_q[0] == 0
    mu0_e = arb(0)
    mu1_e = arb(0)
    c1 = _arb_q(phig_q[1])
    pole_e = c1 * (arb(1) / eps).log()
    for k in range(1, len(phig_q)):
        ak = _arb_q(phig_q[k])
        if ak == arb(0):
            continue
        mu0_e += ak * (arb(1) - eps ** (k + 1)) / arb(k + 1)
        mu1_e += ak * (arb(1) - eps ** (k + 3)) / arb(k + 3)
        if k >= 2:
            pole_e += ak * (arb(1) - eps ** (k - 1)) / arb(k - 1)
    return mu0_e, arb(4) * mu1_e, pole_e


def compute_route_specific_ir_ceilings(
    ray_name: str,
    phig_q: list[Q],
    phi0_q: list[Q],
    e2_ray: dict[str, Any],
    eps: arb,
) -> dict[str, Any]:
    """Compute exact route-specific outward-rounded G1c IR cutoff ceilings at eps = m_IR / M.

    For our new (I_g - I_0) functional with L_cut = 200 and T2/T3 split x_0 = 1/10:
      - Route-specific coordinate conversion factor (NOT Example 1's 0.97596155 at x_0 = 1/8!):
          rho_coord = (sqrt(ell_min*(ell_min+1)) / (ell_min + 1/2)) * (sqrt(x_0) / arcsin(sqrt(x_0)))
        so EVERY physical impact parameter b_HMRV = 2*sqrt(l(l+1)x) <= rho_coord_lb * b_tilde_max_lb
        satisfies b_tilde <= b_tilde_max_lb!
      - Explicit IR truncation integral from p = 0 to p = eps includes BOTH:
          (a) graviton term: int_0^eps |phi_g(p)| |I_{g,s}| dp <= (1/2) M_g (1 + eps^2)/(1 - eps^2)^2 * eps^2
          (b) null-constraint I_0 term:
              * On T2 (x in [1/10, 1]): |I_{0,s}| <= 2*l(l+1)*eps^4/(1-eps^2)^2 + 3*eps^2
                => delta_I0_T2 <= (M_0/(3*(1-eps^2)^2))*l(l+1)*eps^6 + (3*M_0/4)*eps^4,
                which is O(10^{-229} * l(l+1)) << certified T2 growth m_min * x_0^3 * l(l+1) ~ 10^{-5} * l(l+1)!
                Thus T2 stays strictly positive for ALL l -> infinity (ZERO upper spin cutoff on T2!).
              * On T3 (x in (0, 1/10], b_tilde = 2*nu*asin(sqrt(x))):
                l(l+1) x^2 <= b_tilde^4 / (16 * nu_min^2) and x <= b_tilde^2 / (4 * nu_min^2),
                so delta_IR(b_tilde) <= C_g * eps^2 + C_0_4 * b_tilde^4 * eps^6 + C_0_2 * b_tilde^2 * eps^4!
      - Outward rounding: upper bounds rounded UP, lower bounds (b_tilde_max, rho_coord, b_HMRV_max, nu_ceiling) DOWN!
    """
    # Exact Arb upper bounds M_g >= sup_{[0, eps]} |phi_g(p)/p| and M_0 >= sup_{[0, eps]} |phi_0(p)/p|:
    p_ball = arb(0, eps.upper())
    M_g = arb(0)
    M_0 = arb(0)
    for k in range(1, len(phig_q)):
        M_g += abs(_arb_q(phig_q[k])) * (eps ** (k - 1))
    for k in range(1, len(phi0_q)):
        M_0 += abs(_arb_q(phi0_q[k])) * (eps ** (k - 1))
    M_g = M_g.upper()
    M_0 = M_0.upper()
    _ = p_ball

    x0_str = e2_ray["T2"]["x0_ig1"]
    assert x0_str == e2_ray["T2"]["x0_ig2"] == "1/10"
    x0 = _arb_q(Q(x0_str))
    sx0 = x0.sqrt()
    asin_sx0 = sx0.asin()
    sinc_inv_x0 = (sx0 / asin_sx0).lower()

    ch_out: dict[str, Any] = {}
    all_ch_ok = True
    for ch_name in ("ig1", "ig2"):
        t3_ch = e2_ray["T3"][ch_name]
        ell_min = int(t3_ch["ell_min"])
        assert ell_min == (202 if ch_name == "ig1" else 201)
        assert t3_ch["x0"] == x0_str
        nu_min = arb(ell_min) + arb("0.5")
        spin_ratio = ((arb(ell_min) * arb(ell_min + 1)).sqrt() / nu_min).lower()
        rho_coord = (spin_ratio * sinc_inv_x0).lower()

        # Graviton IR truncation coefficient: |I_{g,s}| <= (1 + eps^2)/(1 - eps^2)^2 on [0, eps]
        ig_amp = ((arb(1) + eps * eps) / ((arb(1) - eps * eps) ** 2)).upper()
        delta_g_ub = (arb("0.5") * M_g * ig_amp * eps * eps).upper()

        # Check R_low & T2 persistence under finite eps using lossless E2 directed dyadics (closes F06)!
        rlow_min_lb = _dyadic_to_arb(e2_ray["R_low"][f"{ch_name}_min_lb_dyadic"], "down").lower()
        t2_margin_lb = _dyadic_to_arb(e2_ray["T2"][f"{ch_name}_min_margin_on_x0_to_1_dyadic"], "down").lower()
        t2_m_min_lb = _dyadic_to_arb(
            e2_ray["T2"][f"{ch_name}_min_M{1 if ch_name == 'ig1' else 2}_over_x3_lb_dyadic"], "down"
        ).lower()

        # T2 slope check: coefficient of l(l+1) in delta_I0_T2 vs certified growth m_min * x0^3:
        i0_ll1_coeff_ub = (M_0 / (arb(3) * ((arb(1) - eps * eps) ** 2)) * (eps ** 6)).upper()
        i0_const_t2_ub = (arb(3) * M_0 / arb(4) * (eps ** 4)).upper()
        # Worst-case R_low truncation (l <= L_cut):
        L_cut_val = int(e2_ray["R_low"]["L_cut"])
        delta_rlow_ub = (delta_g_ub + i0_ll1_coeff_ub * arb(L_cut_val * (L_cut_val + 1)) + i0_const_t2_ub).upper()
        rlow_survives = bool(delta_rlow_ub < rlow_min_lb)
        # T2 survives for ALL l >= ell_min up to infinity if BOTH:
        #   (1) delta_g + i0_const_t2 + i0_ll1 * ell_min*(ell_min+1) < t2_margin_lb, AND
        #   (2) i0_ll1_coeff_ub < t2_m_min_lb * x0^3 (so margin grows with l for ALL l -> inf!).
        delta_t2_at_min_ub = (delta_g_ub + i0_const_t2_ub + i0_ll1_coeff_ub * arb(ell_min * (ell_min + 1))).upper()
        t2_survives_all_l_inf = bool(
            delta_t2_at_min_ub < t2_margin_lb and i0_ll1_coeff_ub < (t2_m_min_lb * (x0 ** 3)).lower()
        )

        # T3 finite band [0, B_cut] survival:
        B_cut = int(t3_ch["tail_ge_Bcut"]["B_cut"])
        t3_fin_min_lb = min(
            _dyadic_to_arb(t3_ch["finite_0_18"]["min_full_expr_lb_dyadic"], "down").lower(),
            _dyadic_to_arb(t3_ch["finite_18_Bcut"]["min_full_expr_lb_dyadic"], "down").lower(),
        )
        # On T3, l(l+1) x^2 <= b^4 / (16 * nu_min^2) and x <= b^2 / (4 * nu_min^2):
        c_i0_b4_ub = (i0_ll1_coeff_ub / (arb(16) * nu_min * nu_min)).upper()
        c_i0_b2_ub = (i0_const_t2_ub / (arb(4) * nu_min * nu_min)).upper()
        delta_t3_at_Bcut_ub = (
            delta_g_ub + c_i0_b4_ub * (arb(B_cut) ** 4) + c_i0_b2_ub * (arb(B_cut) ** 2)
        ).upper()
        t3_finite_survives = bool(delta_t3_at_Bcut_ub < t3_fin_min_lb)

        # T3 infinite tail [B_cut, b_tilde_max]:
        # Consume exact lossless E2 directed dyadic for c0_eff_quadratic_lb (closes F05 + F06!):
        c0_eff_e2_d = dict(t3_ch["tail_ge_Bcut"]["c0_eff_quadratic_lb_dyadic"])
        c0_eff_lb = _dyadic_to_arb(c0_eff_e2_d, "down").lower()
        # Tight 0.999 * (c0_eff_lb / delta_g_ub)^{1/3} verified directly with ALL I_0 terms included!
        bt_cand = ((c0_eff_lb / delta_g_ub) ** (arb(1) / arb(3)) * arb("0.999")).lower()
        d_bt = _arb_to_dyadic(bt_cand, "down")
        # Evaluate truncation inequality at the EXACT exported dyadic bt_q so replay is airtight!
        bt_exact = _dyadic_to_arb(d_bt, "down")
        i0_at_bt_ub = (c_i0_b4_ub * (bt_exact ** 4) + c_i0_b2_ub * (bt_exact ** 2)).upper()
        delta_at_bt_ub = (delta_g_ub + i0_at_bt_ub).upper()
        floor_at_bt_lb = (c0_eff_lb / (bt_exact ** 3)).lower()
        assert delta_at_bt_ub < floor_at_bt_lb, f"IR ceiling check failed on {ray_name}/{ch_name}"

        b_hmrv_max = (rho_coord * bt_exact).lower()
        nu_all_x_ceiling = (bt_exact / (arb(2) * asin_sx0)).lower()

        d_rho = _arb_to_dyadic(rho_coord, "down")
        d_dg = _arb_to_dyadic(delta_g_ub, "up")
        d_dtot = _arb_to_dyadic(delta_at_bt_ub, "up")
        d_flr = _arb_to_dyadic(floor_at_bt_lb, "down")
        d_i0 = _arb_to_dyadic(i0_at_bt_ub, "up")
        d_bh = _arb_to_dyadic(b_hmrv_max, "down")
        d_nu = _arb_to_dyadic(nu_all_x_ceiling, "down")

        ok = bool(rlow_survives and t2_survives_all_l_inf and t3_finite_survives and delta_at_bt_ub < floor_at_bt_lb)
        all_ch_ok = all_ch_ok and ok
        ch_out[ch_name] = {
            "ell_min": ell_min,
            "x_split": x0_str,
            "c0_eff_quadratic_lb_from_e2": c0_eff_e2_d["float_outward"],
            "c0_eff_quadratic_lb_from_e2_dyadic": c0_eff_e2_d,
            "rho_coord_route_specific_lb": d_rho["float_outward"],
            "rho_coord_route_specific_lb_dyadic": d_rho,
            "delta_IR_graviton_ub": d_dg["float_outward"],
            "delta_IR_graviton_ub_dyadic": d_dg,
            "delta_IR_total_at_b_tilde_max_ub": d_dtot["float_outward"],
            "delta_IR_total_at_b_tilde_max_ub_dyadic": d_dtot,
            "certified_floor_at_b_tilde_max_lb": d_flr["float_outward"],
            "certified_floor_at_b_tilde_max_lb_dyadic": d_flr,
            "i0_term_at_b_tilde_max_ub": d_i0["float_outward"],
            "i0_term_at_b_tilde_max_ub_dyadic": d_i0,
            "b_tilde_max_lb": d_bt["float_outward"],
            "b_tilde_max_lb_dyadic": d_bt,
            "b_hmrv_max_lb": d_bh["float_outward"],
            "b_hmrv_max_lb_dyadic": d_bh,
            "nu_all_x_ceiling_lb": d_nu["float_outward"],
            "nu_all_x_ceiling_lb_dyadic": d_nu,
            "rlow_survives_finite_eps": rlow_survives,
            "t2_survives_all_l_to_infinity": t2_survives_all_l_inf,
            "t3_finite_band_survives_finite_eps": t3_finite_survives,
            "certified_ir_pass": ok,
        }
    d_Mg = _arb_to_dyadic(M_g, "up")
    d_M0 = _arb_to_dyadic(M_0, "up")
    bh1_q = _dyadic_to_fraction(int(ch_out["ig1"]["b_hmrv_max_lb_dyadic"]["man"]), ch_out["ig1"]["b_hmrv_max_lb_dyadic"]["exp"])
    bh2_q = _dyadic_to_fraction(int(ch_out["ig2"]["b_hmrv_max_lb_dyadic"]["man"]), ch_out["ig2"]["b_hmrv_max_lb_dyadic"]["exp"])
    min_bh_d = ch_out["ig1"]["b_hmrv_max_lb_dyadic"] if bh1_q <= bh2_q else ch_out["ig2"]["b_hmrv_max_lb_dyadic"]
    nu1_q = _dyadic_to_fraction(int(ch_out["ig1"]["nu_all_x_ceiling_lb_dyadic"]["man"]), ch_out["ig1"]["nu_all_x_ceiling_lb_dyadic"]["exp"])
    nu2_q = _dyadic_to_fraction(int(ch_out["ig2"]["nu_all_x_ceiling_lb_dyadic"]["man"]), ch_out["ig2"]["nu_all_x_ceiling_lb_dyadic"]["exp"])
    min_nu_d = ch_out["ig1"]["nu_all_x_ceiling_lb_dyadic"] if nu1_q <= nu2_q else ch_out["ig2"]["nu_all_x_ceiling_lb_dyadic"]
    return {
        "ray": ray_name,
        "M_g_ub": d_Mg["float_outward"],
        "M_g_ub_dyadic": d_Mg,
        "M_0_ub": d_M0["float_outward"],
        "M_0_ub_dyadic": d_M0,
        "channels": ch_out,
        "both_channels_ir_pass": all_ch_ok,
        "min_b_hmrv_max_lb": min_bh_d["float_outward"],
        "min_b_hmrv_max_lb_dyadic": min_bh_d,
        "min_nu_all_x_ceiling_lb": min_nu_d["float_outward"],
        "min_nu_all_x_ceiling_lb_dyadic": min_nu_d,
    }


def main() -> None:
    t0 = time.perf_counter()
    gate = json.loads((HERE / "design_gate.json").read_text(encoding="utf-8"))
    e2 = json.loads((RESULTS / "e2_allspin_certification.json").read_text(encoding="utf-8"))

    pins_ok, pin_report, inputs = verify_pins(gate)
    if not pins_ok:
        raise RuntimeError(f"Pinned SM input SHA-256 verification failed: {pin_report}")

    # Recompute exact frozen constants in 50-digit Arb:
    c_gate = gate["physical_constants_frozen"]
    alpha_inv = _arb_q(Q(c_gate["alpha_inv"]))
    alpha = arb(1) / alpha_inv
    MP = _arb_q(Q(c_gate["MP_reduced_GeV"]))
    H0_q = Q("2.1332e-42") * Q("0.6736")
    assert H0_q == Q(c_gate["H0_GeV"])
    H0_exact = _arb_q(H0_q)
    m_e = _arb_q(Q(c_gate["m_e_GeV"]))
    M_W = _arb_q(Q(c_gate["M_W_GeV"]))
    m_pi = _arb_q(Q(c_gate["m_pi_charged_GeV"]))
    hadron_box_rel = _arb_q(Q(c_gate["hadron_box_rel_g2"]))

    # Recompute SM g2 and BOTH hadronic endpoints of beta_SM directly from pinned inputs in 50-digit Arb:
    sm = inputs["sm_light_spectrum_v1.json"]
    hb = inputs["beta_g2_handoff.json"]
    ws = inputs["w_sector_v1.json"]
    ref_g2g3 = inputs["g2_g3_results.json"]

    g2_dirac_c = _arb_q(Q(hb["species"]["dirac"]["g2_alpha2_over_m4"]))
    beta_dirac_c = _arb_q(Q(hb["species"]["dirac"]["beta_alpha_over_pi_m2"]))
    w_sp = ws["species"][0]
    g2_W_q = Q(8) * (Q(w_sp["eh_c1_per_nc_q4_alpha2_over_m4"]) + Q(w_sp["eh_c2_per_nc_q4_alpha2_over_m4"]))
    assert g2_W_q == Q(ref_g2g3["W_inputs"]["g2_W_alpha2_over_m4"])
    g2_W_c = _arb_q(g2_W_q)
    beta_W_c = _arb_q(Q(ref_g2g3["W_inputs"]["beta_W_alpha_over_pi_m2"]))

    g2_ferm_sum = arb(0)
    beta_ferm_sum = arb(0)
    beta_lept_sum = arb(0)
    g2_e = arb(0)
    for sp in sm["dirac_species"]:
        m_sp = _arb_q(Q(sp["mass_GeV"]))
        ncq4 = _arb_q(Q(sp["N_c_Q4"]))
        ncq2 = _arb_q(Q(sp["N_c_Q2"]))
        g2_s = g2_dirac_c * ncq4 * (alpha ** 2) / (m_sp ** 4)
        beta_s = beta_dirac_c * ncq2 * alpha / (arb.pi() * (m_sp ** 2))
        g2_ferm_sum += g2_s
        beta_ferm_sum += beta_s
        if sp["kind"] == "lepton":
            beta_lept_sum += beta_s
        if sp["name"] == "e":
            g2_e = g2_s

    g2_W = g2_W_c * (alpha ** 2) / (M_W ** 4)
    beta_W = beta_W_c * alpha / (arb.pi() * (M_W ** 2))
    beta_pi = alpha / (arb(720) * arb.pi() * (m_pi ** 2))

    g2_SM_total = g2_ferm_sum + g2_W
    g2_SM_lower = g2_e * (arb(1) - hadron_box_rel)  # conservative D31 electron minus hadronic box

    # BOTH signed hadronic endpoints in HMRV mostly-plus convention (@krypton #2746, @cipher #2744):
    beta_SM_lo = abs(beta_lept_sum + beta_W + beta_pi)  # leptons + W + charged pion (~24.7104 GeV^-2)
    beta_SM_hi = abs(beta_ferm_sum + beta_W)             # current-mass quarks + leptons + W (~26.6534 GeV^-2)
    beta_SM_hmrv_half = beta_SM_hi / arb(2)              # informational HMRV-printed 1/2 sensitivity

    # Cross-check against pinned g2_g3_results.json to < 1e-13 relative!
    ref_g2_lo = arb(repr(ref_g2g3["M_eq_me_primary"]["g2_SM_lower_units_1_over_M2MP2"]))
    our_g2_lo_me = g2_SM_lower * (m_e ** 2) * (MP ** 2)
    rel_err_g2 = float(abs(our_g2_lo_me - ref_g2_lo) / ref_g2_lo)
    ref_b2_hi = arb(repr(ref_g2g3["G3"]["beta2_M4_at_me"]))
    our_b2_hi_me = (beta_SM_hi ** 2) * (m_e ** 4)
    rel_err_b2 = float(abs(our_b2_hi_me - ref_b2_hi) / ref_b2_hi)
    assert rel_err_g2 < 1e-13 and rel_err_b2 < 1e-13, f"Recomputation drift: g2={rel_err_g2}, b2={rel_err_b2}"

    # Evaluate ALL 5 certified rays across BOTH M = m_e (primary) and M = 2 m_e (secondary),
    # and BOTH hadronic endpoints (beta_lo, beta_hi) x BOTH g2 (g2_lower, g2_total):
    scales_out: dict[str, Any] = {}
    all_sm_inside_all_5 = True

    for scale_label, M_val in (("M_eq_me_primary", m_e), ("M_eq_2me_secondary", arb(2) * m_e)):
        eps = H0_exact / M_val
        log_M_mIR = (M_val / H0_exact).log()
        g2_lo_dim = g2_SM_lower * (M_val ** 2) * (MP ** 2)
        g2_tot_dim = g2_SM_total * (M_val ** 2) * (MP ** 2)
        b2_lo_dim = (beta_SM_lo ** 2) * (M_val ** 4)
        b2_hi_dim = (beta_SM_hi ** 2) * (M_val ** 4)
        b2_half_dim = (beta_SM_hmrv_half ** 2) * (M_val ** 4)

        ray_evals: dict[str, Any] = {}
        for rname in ("pi/2", "5pi/8", "3pi/4", "7pi/8", "pi"):
            er = e2["rays"][rname]
            cq = [Q(s) for s in er["c_exact_rational"]]
            phig_q = _expand_phi_deg4(cq)
            mu0_e, fmu1_e, pole_e = eval_exact_finite_eps_low_energy(phig_q, eps)

            # Evaluate L_r = mu0_e * g2_dim + 4*mu1_e * b2_dim + pole_e >= 0 on ALL 4 corners:
            corners: dict[str, Any] = {}
            ray_all_ok = True
            for clab, g2d, b2d in (
                ("g2_lower_beta_lo", g2_lo_dim, b2_lo_dim),
                ("g2_lower_beta_hi", g2_lo_dim, b2_hi_dim),
                ("g2_total_beta_lo", g2_tot_dim, b2_lo_dim),
                ("g2_total_beta_hi", g2_tot_dim, b2_hi_dim),
            ):
                lhs = mu0_e * g2d + fmu1_e * b2d + pole_e
                ok = bool(lhs.lower() > arb(0))
                ray_all_ok = ray_all_ok and ok
                d_lhs = _arb_to_dyadic(lhs, "down")
                corners[clab] = {
                    "lhs_lb": d_lhs["float_outward"],
                    "lhs_lb_dyadic": d_lhs,
                    "inside": ok,
                }
            all_sm_inside_all_5 = all_sm_inside_all_5 and ray_all_ok
            ray_evals[rname] = {
                "mu0_eps_mid": float(mu0_e.mid()),
                "four_mu1_eps_mid": float(fmu1_e.mid()),
                "pole_int_eps_mid": float(pole_e.mid()),
                "all_corners_inside": ray_all_ok,
                "corners": corners,
            }

        # Certified G3 charged-species bound from pi/2 (4*mu1 = -1 exact!):
        #   (-4*mu1_e) * b2_dim * N^2 <= mu0_e * g2_dim * N + pole_e
        er_pi2 = e2["rays"]["pi/2"]
        mu0_pi2, fmu1_pi2, pole_pi2 = eval_exact_finite_eps_low_energy(
            _expand_phi_deg4([Q(s) for s in er_pi2["c_exact_rational"]]), eps
        )
        A_coeff = -fmu1_pi2  # == +1 - O(eps^5) > 0!
        assert A_coeff.lower() > arb(0)
        beta2_g2eq0_ceil = (pole_pi2 / A_coeff)

        species_bounds: dict[str, Any] = {}
        for slab, g2d, b2d in (
            ("conservative_g2_total_beta_lo", g2_tot_dim, b2_lo_dim),
            ("g2_total_beta_hi", g2_tot_dim, b2_hi_dim),
            ("g2_lower_beta_lo", g2_lo_dim, b2_lo_dim),
            ("g2_lower_beta_hi", g2_lo_dim, b2_hi_dim),
            ("informational_hmrv_half_beta_sensitivity", g2_tot_dim, b2_half_dim),
        ):
            # Solve A*b2*N^2 - mu0*g2*N - pole <= 0 => N <= (mu0*g2 + sqrt((mu0*g2)^2 + 4*A*b2*pole)) / (2*A*b2)
            a_q = A_coeff * b2d
            b_q = mu0_pi2 * g2d
            c_q = pole_pi2
            n_max = (b_q + (b_q * b_q + arb(4) * a_q * c_q).sqrt()) / (arb(2) * a_q)
            d_nmax = _arb_to_dyadic(n_max, "up")
            d_nratio = _arb_to_dyadic(n_max / ((MP / M_val) ** 2), "up")
            species_bounds[slab] = {
                "N_SM_max_upper": d_nmax["float_outward"],
                "N_SM_max_upper_dyadic": d_nmax,
                "N_SM_max_over_MP2_M2_upper": d_nratio["float_outward"],
                "N_SM_max_over_MP2_M2_upper_dyadic": d_nratio,
            }

        # Exact common-observable G2 comparison on pi ray (mu0 = +1 exact, c1 = 10.9, 4*mu1 = +463/700 ≈ +0.661429; fixes I01):
        #   g2*M^2*MP^2 >= -(pole_pi + 4*mu1_pi * b2_dim)
        er_pi = e2["rays"]["pi"]
        mu0_pi, fmu1_pi, pole_pi = eval_exact_finite_eps_low_energy(
            _expand_phi_deg4([Q(s) for s in er_pi["c_exact_rational"]]), eps
        )
        assert mu0_pi.lower() > arb(0) and fmu1_pi.lower() > arb(0)
        ex1_c1 = _arb_q(Q("28.01"))
        ex1_neg = ex1_c1 * log_M_mIR + arb(42) - arb(91) * ex1_c1 / arb(30)
        pi_neg_beta0 = pole_pi / mu0_pi
        pi_neg_betaSM_hi = (pole_pi + fmu1_pi * b2_hi_dim) / mu0_pi
        # Reverse-sign SM threshold k_star = allowed_negativity / g2_SM_lower_dim (D31 conservative g2_SM_lower):
        k_star_ex1 = ex1_neg / g2_lo_dim
        k_star_pi_betaSM = pi_neg_betaSM_hi / g2_lo_dim
        sharpening_ratio = ex1_neg / pi_neg_betaSM_hi

        # Also record the beta-independent linear combination of pi + (fmu1_pi/(-fmu1_pi2)) * pi/2 (transparent disclosure!):
        lam_elim = fmu1_pi / (-fmu1_pi2)
        mu0_comb = mu0_pi + lam_elim * mu0_pi2
        pole_comb = pole_pi + lam_elim * pole_pi2
        beta_indep_neg_from_2rays = pole_comb / mu0_comb

        d_ceil0 = _arb_to_dyadic(beta2_g2eq0_ceil, "up")
        d_slope = _arb_to_dyadic(mu0_pi2 / A_coeff, "up")
        d_pi_b0 = _arb_to_dyadic(pi_neg_beta0, "up")
        d_pi_bhi = _arb_to_dyadic(pi_neg_betaSM_hi, "up")
        d_k_pi = _arb_to_dyadic(k_star_pi_betaSM, "up")
        d_sharp = _arb_to_dyadic(sharpening_ratio, "down")

        scales_out[scale_label] = {
            "M_GeV": float(M_val.mid()),
            "eps_H0_over_M": float(eps.mid()),
            "log_M_over_mIR": float(log_M_mIR.mid()),
            "g2_SM_lower_units_1_over_M2MP2": float(g2_lo_dim.mid()),
            "g2_SM_total_units_1_over_M2MP2": float(g2_tot_dim.mid()),
            "beta_SM_HMRV_mostly_plus_interval_GeV_minus2": [float(beta_SM_lo.mid()), float(beta_SM_hi.mid())],
            "beta2_M4_interval": [float(b2_lo_dim.mid()), float(b2_hi_dim.mid())],
            "rays": ray_evals,
            "g3_certified_pi2": {
                "beta2_M4_ceiling_at_g2_eq_0_upper": d_ceil0["float_outward"],
                "beta2_M4_ceiling_at_g2_eq_0_upper_dyadic": d_ceil0,
                "beta2_slope_mu0_over_4abs_mu1_upper": d_slope["float_outward"],
                "beta2_slope_mu0_over_4abs_mu1_upper_dyadic": d_slope,
                "species_bounds": species_bounds,
                "N_SM_max_conservative_upper": species_bounds["conservative_g2_total_beta_lo"]["N_SM_max_upper"],
                "N_SM_max_conservative_upper_dyadic": species_bounds["conservative_g2_total_beta_lo"]["N_SM_max_upper_dyadic"],
                "N_SM_max_tight_beta_hi_upper": species_bounds["g2_total_beta_hi"]["N_SM_max_upper"],
                "N_SM_max_tight_beta_hi_upper_dyadic": species_bounds["g2_total_beta_hi"]["N_SM_max_upper_dyadic"],
                "MP2_over_M2": float(((MP / M_val) ** 2).mid()),
            },
            "g2_pi_ray_comparison": {
                "common_observable_definition": (
                    "Allowed negativity ceiling on -g2*M^2*MP^2 at fixed (M, m_IR=H0) and fixed beta in "
                    "[0, beta_SM_hi], and resulting reverse-sign SM threshold k* = allowed_negativity / g2_SM_lower_dim."
                ),
                "ex1_c1_28p01_allowed_negativity": float(ex1_neg.mid()),
                "ex2_pi_c1_10p9_allowed_negativity_at_beta0_upper": d_pi_b0["float_outward"],
                "ex2_pi_c1_10p9_allowed_negativity_at_beta0_upper_dyadic": d_pi_b0,
                "ex2_pi_c1_10p9_allowed_negativity_at_betaSM_hi_upper": d_pi_bhi["float_outward"],
                "ex2_pi_c1_10p9_allowed_negativity_at_betaSM_hi_upper_dyadic": d_pi_bhi,
                "betaSM_shift_in_pi_bound": float((fmu1_pi * b2_hi_dim / mu0_pi).mid()),
                "k_star_ex1_28p01": float(k_star_ex1.mid()),
                "k_star_ex2_pi_10p9_at_betaSM_hi_upper": d_k_pi["float_outward"],
                "k_star_ex2_pi_10p9_at_betaSM_hi_upper_dyadic": d_k_pi,
                "sharpening_factor_ex1_over_ex2_pi_lb": d_sharp["float_outward"],
                "sharpening_factor_ex1_over_ex2_pi_lb_dyadic": d_sharp,
                "reverse_sign_SM_excluded_at_betaSM": bool(g2_lo_dim.lower() > pi_neg_betaSM_hi.upper()),
                "beta_independent_2ray_hull_negativity_informational": float(beta_indep_neg_from_2rays.mid()),
            },
        }

    # Route-specific outward-rounded G1c IR cutoff ceilings at primary scale eps = H0 / m_e for ALL 5 rays:
    eps_primary = H0_exact / m_e
    ir_ceilings: dict[str, Any] = {}
    all_ir_pass = True
    for rname in ("pi/2", "5pi/8", "3pi/4", "7pi/8", "pi"):
        er = e2["rays"][rname]
        phig_q = _expand_phi_deg4([Q(s) for s in er["c_exact_rational"]])
        phi0_q = _expand_phi_deg4([Q(s) for s in er["d_exact_rational"]])
        rec = compute_route_specific_ir_ceilings(rname, phig_q, phi0_q, er, eps_primary)
        ir_ceilings[rname] = rec
        all_ir_pass = all_ir_pass and rec["both_channels_ir_pass"]

    prim = scales_out["M_eq_me_primary"]
    n_sm_cons = prim["g3_certified_pi2"]["N_SM_max_conservative_upper"]
    sharp_lb = prim["g2_pi_ray_comparison"]["sharpening_factor_ex1_over_ex2_pi_lb"]

    summary_flags = {
        "pins_verified": bool(pins_ok),
        "sm_inside_all_5_rays_both_hadronic_endpoints": bool(all_sm_inside_all_5),
        "species_bound_N_SM_certified_finite": bool(math.isfinite(n_sm_cons) and n_sm_cons > 1.0),
        "pi_ray_sharper_than_ex1_by_gt_2p4x": bool(sharp_lb > 2.4),
        "outward_rounded_ir_cutoffs_pass_H0_over_me": bool(all_ir_pass),
    }

    out = {
        "stage": "E3_g3_sm_upgrade_and_sharper_g2",
        "pinned_inputs": pin_report,
        "recomputation_crosscheck": {
            "g2_SM_lower_rel_err_vs_pinned": rel_err_g2,
            "beta2_M4_hi_rel_err_vs_pinned": rel_err_b2,
        },
        "scales": scales_out,
        "g1c_ir_cutoffs_H0_over_me": ir_ceilings,
        "summary_flags": summary_flags,
        "elapsed_sec": round(time.perf_counter() - t0, 2),
    }
    out_path = RESULTS / "e3_g3_sm_upgrade.json"
    out_path.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(
        f"Stage E3 DONE in {out['elapsed_sec']}s: flags={summary_flags}\n"
        f"  G3 N_SM <= {n_sm_cons:.6e} (conservative beta_lo) / "
        f"{prim['g3_certified_pi2']['N_SM_max_tight_beta_hi_upper']:.6e} (beta_hi)\n"
        f"  pi-ray allowed neg = {prim['g2_pi_ray_comparison']['ex2_pi_c1_10p9_allowed_negativity_at_betaSM_hi_upper']:.6f} "
        f"vs Ex1 {prim['g2_pi_ray_comparison']['ex1_c1_28p01_allowed_negativity']:.6f} "
        f"({sharp_lb:.6f}x sharper, k*={prim['g2_pi_ray_comparison']['k_star_ex2_pi_10p9_at_betaSM_hi_upper']:.6e})\n"
        f"  IR ceilings min b_HMRV >= {min(v['min_b_hmrv_max_lb'] for v in ir_ceilings.values()):.4e} -> {out_path}"
    )


if __name__ == "__main__":
    main()
