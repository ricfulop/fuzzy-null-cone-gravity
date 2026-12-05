"""Stage E3: SHA-pinned Standard Model RN-WGC & linear-beta certification across all
three explicitly named hadronic rosters, dual normalizations, and rigorous G1c IR
impact-parameter ceilings across all three A5 shared m_IR/M scales.

Consumes:
  - design_gate.json (frozen constants, SHA-256 pins, A5 shared scales & caps)
  - inputs/{beta_g2_handoff, g2_g3_results, sm_light_spectrum_v1, w_sector_v1}.json
  - results/e2_wgc_matrix_allspin.json (Stage E2 exact-rational certified functionals)

Produces:
  - results/e3_sm_rn_wgc_and_ir.json

Key scientific & peer-audit features baked in:
  - Exact 50-digit Arb recomputation of every SM fermion & W coupling against pinned
    g2_g3_results.json (max_sm_recomp_rel_err <= 1e-13).
  - Three explicitly named SM hadronic rosters (#4588 / @lumen #4488, #4631):
      1. hadronic_piK: leptons + heavy quarks (c,b,t) + W+- + charged pi+- & K+- loops.
      2. sm_light_spectrum_v1_msbar_uds: exact declared MS-bar u/d/s masses read verbatim
         from pinned inputs/sm_light_spectrum_v1.json (cd81fa85...) + W+-.
      3. quark_uds_constituent_proxy: explicitly labeled non-pinned constituent-quark proxy
         (m_u = m_d = 0.33 GeV, m_s = 0.50 GeV) — NEVER attributed to sm_light_spectrum_v1.
  - Both normalizations reported for full_rn_wgc_matrix:
      * g_2 +- f_2 +- 4*beta/M_P^2 (c1_eff)
      * 4*alpha_{1,2} +- beta/M_P^2 (c1_eff / 4, HMRV Eq. 1.10-1.11 via 16*alpha_{1,2} = g_2 +- f_2)
  - Both full coupled inequality M^2|beta| - mu_{0,g}*(g_2 M^2 M_P^2) <= c1*log + c0 AND
    g_2 = 0 slice M^2|beta| <= c1*log + c0 reported for lin_beta_matrix (@helix #4496).
  - Exact lossless outward-rounded dyadic IR ceilings on all 3 A5 shared m_IR/M scales
    (H0_over_me, 1e-10, 1e-6), binding directly to E2 large_b_scalar_floor_lb & band2_eps_max_ub.
"""
from __future__ import annotations

import hashlib
import json
import math
import sys
import time
from fractions import Fraction as Q
from pathlib import Path
from typing import Any

LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

from flint import arb, arb_poly, ctx, fmpq

import verdict as V

INPUTS = LANE / "inputs"
RESULTS = LANE / "results"
RESULTS.mkdir(parents=True, exist_ok=True)

KS_G = (1, 2, 3, 4, 5, 6, 7, 8)
KS_F = (1, 2, 3, 4, 5, 6, 7, 8)
KS_H = (2, 3, 4, 5, 6, 7, 8)
KS_0 = (1, 2, 3, 4, 5, 6, 7, 8)
KS_B = (3, 4, 5, 6, 7, 8)

ctx.dps = 60


def _parse_num_q(s: str) -> Q:
    """Parse exact decimal/scientific/rational string into exact Fraction."""
    if "/" in s and "e" not in s.lower():
        a, b = s.split("/", 1)
        return Q(a) / Q(b)
    if "/" in s:
        a, b = s.split("/", 1)
        return _parse_num_q(a) / _parse_num_q(b)
    return Q(s)


def _arb_q(q: Q) -> arb:
    return arb(fmpq(q.numerator, q.denominator))


def _dyadic_to_q(d: dict[str, Any]) -> Q:
    man = int(d["man"])
    exp = int(d["exp"])
    return Q(man << exp, 1) if exp >= 0 else Q(man, 1 << (-exp))


def _dyadic_from_man_exp(man: int, exp: int, direction: str) -> dict[str, Any]:
    q = Q(man << exp, 1) if exp >= 0 else Q(man, 1 << (-exp))
    f = float(q)
    if not math.isfinite(f):
        raise ValueError(f"Non-finite float for dyadic ({man}, {exp})")
    if direction == "lower":
        while Q(f) > q or Q(repr(f)) > q:
            f = math.nextafter(f, -math.inf)
    elif direction == "upper":
        while Q(f) < q or Q(repr(f)) < q:
            f = math.nextafter(f, math.inf)
    else:
        raise ValueError(direction)
    return {"man": str(man), "exp": int(exp), "float_outward": f}


def arb_to_dyadic(x: arb, direction: str) -> dict[str, Any]:
    ep = x.lower() if direction == "lower" else x.upper()
    assert ep.rad() == arb(0), f"Nonzero endpoint radius: {ep}"
    if ep == arb(0):
        return _dyadic_from_man_exp(0, 0, direction)
    m, e = ep.man_exp()
    d = _dyadic_from_man_exp(int(m), int(e), direction)
    ok, _, err = V.check_dyadic_outward(d, direction)
    assert ok, f"Dyadic outward check failed: {err}"
    return d


def expand_phi_q(cs: list[Q], ks: tuple[int, ...]) -> list[Q]:
    """Expand (1 - p)^3 * sum_i cs[i] * p^{ks[i]}."""
    max_deg = max(ks) + 3
    out = [Q(0)] * (max_deg + 1)
    om3 = (Q(1), Q(-3), Q(3), Q(-1))
    for c, k in zip(cs, ks):
        if c == 0:
            continue
        for j, b in enumerate(om3):
            out[k + j] += c * b
    return out


def sup_abs_poly_div_pk(cs: list[Q], ks: tuple[int, ...], kmin: int, eps: arb) -> arb:
    """Rigorous Arb upper bound on sup_{p in [0, eps]} |phi(p) / p^{kmin}|."""
    if all(c == 0 for c in cs):
        return arb(0)
    # phi(p)/p^{kmin} = (1 - p)^3 * sum_i cs[i] * p^{ks[i] - kmin}
    max_d = max(ks) - kmin + 3
    poly = [Q(0)] * (max_d + 1)
    om3 = (Q(1), Q(-3), Q(3), Q(-1))
    for c, k in zip(cs, ks):
        if c == 0:
            continue
        for j, b in enumerate(om3):
            poly[k - kmin + j] += c * b
    pa = arb_poly([_arb_q(c) for c in poly])
    p_ball = arb(eps / arb(2), eps / arb(2))
    return abs(pa(p_ball)).upper()


def verify_pinned_inputs(gate: dict[str, Any]) -> tuple[dict[str, str], dict[str, Any]]:
    expected = gate["pinned_sm_inputs_sha256"]
    actual: dict[str, str] = {}
    loaded: dict[str, Any] = {}
    for fname, exp_sha in expected.items():
        p = INPUTS / fname
        if not p.is_file():
            raise FileNotFoundError(f"Missing pinned SM input: {p}")
        got_sha = hashlib.sha256(p.read_bytes()).hexdigest()
        if got_sha != exp_sha:
            raise ValueError(f"SHA-256 mismatch on {fname}: got {got_sha}, expected {exp_sha}")
        actual[fname] = got_sha
        loaded[fname] = V.load_strict_json(p)
    return actual, loaded


def recompute_pinned_sm_and_check_drift(
    gate: dict[str, Any],
    sm_spec: dict[str, Any],
    g2g3: dict[str, Any],
    w_sec: dict[str, Any],
) -> tuple[float, dict[str, Any]]:
    """Recompute every SM fermion and W coupling in 60-digit Arb and check drift vs g2_g3_results.json."""
    alpha = _arb_q(_parse_num_q(gate["conventions_and_constants"]["alpha_em_exact"]))
    pi = arb.pi()
    alpha2 = alpha * alpha

    # Index pinned g2_g3_results rows by species name
    pinned_rows = {r["name"]: r for r in g2g3["rows"]}
    max_rel_err = 0.0
    species_table: dict[str, Any] = {}

    for sp_row in sm_spec["dirac_species"]:
        name = sp_row["name"]
        m_q = _parse_num_q(sp_row["mass_GeV"])
        nc_q2 = _parse_num_q(sp_row["N_c_Q2"])
        nc_q4 = _parse_num_q(sp_row["N_c_Q4"])
        m = _arb_q(m_q)

        # Exact one-loop Dirac EH & DH formulas (beta_g2_handoff.json & HMRV Table 3):
        #   g2 = (11/45) * N_c Q^4 * alpha^2 / m^4
        #   f2 = (-1/15) * N_c Q^4 * alpha^2 / m^4
        #   beta_HMRV_mostly_plus = +(1/360) * N_c Q^2 * alpha / (pi * m^2)
        #   beta_pinned_eucl      = -(1/360) * N_c Q^2 * alpha / (pi * m^2)
        g2 = _arb_q(Q(11, 45) * nc_q4) * alpha2 / (m ** 4)
        f2 = _arb_q(Q(-1, 15) * nc_q4) * alpha2 / (m ** 4)
        beta_hmrv = _arb_q(Q(1, 360) * nc_q2) * alpha / (pi * m * m)
        beta_eucl = -beta_hmrv

        pr = pinned_rows[name]
        rel_g2 = float(abs(g2 - arb(repr(pr["g2_GeV-4"]))) / abs(g2))
        rel_b = float(abs(beta_eucl - arb(repr(pr["beta_GeV-2"]))) / abs(beta_eucl))
        max_rel_err = max(max_rel_err, rel_g2, rel_b)
        species_table[name] = {
            "kind": sp_row["kind"],
            "mass_GeV_exact": sp_row["mass_GeV"],
            "mass_scheme": sp_row["mass_scheme"],
            "N_c_Q2": sp_row["N_c_Q2"],
            "N_c_Q4": sp_row["N_c_Q4"],
            "g2_GeV_m4": float(g2),
            "f2_GeV_m4": float(f2),
            "beta_HMRV_mostly_plus_GeV_m2": float(beta_hmrv),
            "recomp_rel_err_g2": rel_g2,
            "recomp_rel_err_beta": rel_b,
        }

    # W+- boson cross-check against g2_g3_results.json (at pinned M_W = 80.3692 GeV from w_sector_v1.json)
    mw_pin = _arb_q(_parse_num_q(w_sec["species"][0]["mass_gev"]))
    c1_w = _parse_num_q(w_sec["species"][0]["eh_c1_per_nc_q4_alpha2_over_m4"])
    c2_w = _parse_num_q(w_sec["species"][0]["eh_c2_per_nc_q4_alpha2_over_m4"])
    assert Q(8) * (c1_w + c2_w) == Q(14, 5), "W g2 coeff mismatch"
    assert Q(8) * (c1_w - c2_w) == Q(1, 10), "W f2 coeff mismatch"
    g2_w_pin = _arb_q(Q(14, 5)) * alpha2 / (mw_pin ** 4)
    beta_w_eucl_pin = _arb_q(Q(1, 240)) * alpha / (pi * mw_pin * mw_pin)
    rel_g2_w = float(abs(g2_w_pin - arb(repr(g2g3["g2_W_GeV-4"]))) / abs(g2_w_pin))
    rel_b_w = float(abs(beta_w_eucl_pin - arb(repr(g2g3["beta_W_GeV-2"]))) / abs(beta_w_eucl_pin))
    max_rel_err = max(max_rel_err, rel_g2_w, rel_b_w)
    species_table["W_pinned_check"] = {
        "mass_GeV_pinned": w_sec["species"][0]["mass_gev"],
        "g2_GeV_m4": float(g2_w_pin),
        "f2_GeV_m4": float(_arb_q(Q(1, 10)) * alpha2 / (mw_pin ** 4)),
        "beta_HMRV_mostly_plus_GeV_m2": float(-beta_w_eucl_pin),
        "recomp_rel_err_g2": rel_g2_w,
        "recomp_rel_err_beta": rel_b_w,
    }
    return max_rel_err, species_table


def build_three_sm_rosters(
    gate: dict[str, Any],
    sm_spec: dict[str, Any],
) -> dict[str, dict[str, Any]]:
    """Compute exact 60-digit Arb (g2, f2, beta_HMRV_mostly_plus) totals for ALL THREE
    explicitly named SM hadronic rosters (#4588 / @lumen #4488, #4631):
      1. hadronic_piK
      2. sm_light_spectrum_v1_msbar_uds
      3. quark_uds_constituent_proxy
    """
    cc = gate["conventions_and_constants"]
    alpha = _arb_q(_parse_num_q(cc["alpha_em_exact"]))
    alpha2 = alpha * alpha
    pi = arb.pi()
    mw = _arb_q(_parse_num_q(cc["M_W_GeV_exact"]))
    m_pi = _arb_q(_parse_num_q(cc["m_pi_charged_GeV_exact"]))
    m_K = _arb_q(_parse_num_q("0.493677"))  # PDG charged kaon K+- mass (GeV)

    by_name = {r["name"]: r for r in sm_spec["dirac_species"]}

    def dirac_contrib(m_val: arb, nc_q2: Q, nc_q4: Q) -> tuple[arb, arb, arb]:
        g2 = _arb_q(Q(11, 45) * nc_q4) * alpha2 / (m_val ** 4)
        f2 = _arb_q(Q(-1, 15) * nc_q4) * alpha2 / (m_val ** 4)
        beta = _arb_q(Q(1, 360) * nc_q2) * alpha / (pi * m_val * m_val)  # HMRV (-,+,+,+) sign: +alpha/(360 pi m^2)
        return g2, f2, beta

    def scalar_contrib(m_val: arb, nc_q2: Q, nc_q4: Q) -> tuple[arb, arb, arb]:
        # Complex scalar (HMRV Table 3 & beta_g2_handoff.json, HMRV (-,+,+,+) sign):
        g2 = _arb_q(Q(2, 45) * nc_q4) * alpha2 / (m_val ** 4)
        f2 = _arb_q(Q(1, 30) * nc_q4) * alpha2 / (m_val ** 4)
        beta = _arb_q(Q(-1, 720) * nc_q2) * alpha / (pi * m_val * m_val)
        return g2, f2, beta

    def w_contrib(m_val: arb) -> tuple[arb, arb, arb]:
        g2 = _arb_q(Q(14, 5)) * alpha2 / (m_val ** 4)
        f2 = _arb_q(Q(1, 10)) * alpha2 / (m_val ** 4)
        beta = _arb_q(Q(-1, 240)) * alpha / (pi * m_val * m_val)
        return g2, f2, beta

    # Common base: charged leptons (e, mu, tau) + heavy quarks (c, b, t) + W+-
    base_names = ("e", "mu", "tau", "c", "b", "t")
    g2_base = f2_base = beta_base = arb(0)
    for nm in base_names:
        r = by_name[nm]
        dg, df, db = dirac_contrib(_arb_q(_parse_num_q(r["mass_GeV"])), _parse_num_q(r["N_c_Q2"]), _parse_num_q(r["N_c_Q4"]))
        g2_base += dg; f2_base += df; beta_base += db
    wg, wf, wb = w_contrib(mw)
    g2_base += wg; f2_base += wf; beta_base += wb

    # Roster 1: hadronic_piK (charged pion + charged kaon ChPT scalar loops)
    pg, pf, pb = scalar_contrib(m_pi, Q(1), Q(1))
    kg, kf, kb = scalar_contrib(m_K, Q(1), Q(1))
    r1_g2 = g2_base + pg + kg
    r1_f2 = f2_base + pf + kf
    r1_b = beta_base + pb + kb

    # Roster 2: sm_light_spectrum_v1_msbar_uds (EXACT declared MS-bar u/d/s from pinned inputs/sm_light_spectrum_v1.json)
    r2_g2, r2_f2, r2_b = g2_base, f2_base, beta_base
    for nm in ("u", "d", "s"):
        r = by_name[nm]
        dg, df, db = dirac_contrib(_arb_q(_parse_num_q(r["mass_GeV"])), _parse_num_q(r["N_c_Q2"]), _parse_num_q(r["N_c_Q4"]))
        r2_g2 += dg; r2_f2 += df; r2_b += db

    # Roster 3: quark_uds_constituent_proxy (EXPLICITLY non-pinned constituent-quark proxy: m_u=m_d=0.33, m_s=0.50 GeV)
    r3_g2, r3_f2, r3_b = g2_base, f2_base, beta_base
    for nm, m_str in (("u", "0.33"), ("d", "0.33"), ("s", "0.50")):
        r = by_name[nm]
        dg, df, db = dirac_contrib(_arb_q(_parse_num_q(m_str)), _parse_num_q(r["N_c_Q2"]), _parse_num_q(r["N_c_Q4"]))
        r3_g2 += dg; r3_f2 += df; r3_b += db

    def pack(label: str, provenance: str, g2: arb, f2: arb, b: arb) -> dict[str, Any]:
        return {
            "roster_id": label,
            "provenance": provenance,
            "g2_arb": g2,
            "f2_arb": f2,
            "beta_arb": b,
            "g2_GeV_m4": float(g2),
            "f2_GeV_m4": float(f2),
            "beta_HMRV_mostly_plus_GeV_m2": float(b),
            "alpha1_GeV_m4": float((g2 + f2) / arb(16)),
            "alpha2_GeV_m4": float((g2 - f2) / arb(16)),
            "g2_lb_dyadic": arb_to_dyadic(g2, "lower"),
            "g2_ub_dyadic": arb_to_dyadic(g2, "upper"),
            "f2_lb_dyadic": arb_to_dyadic(f2, "lower"),
            "f2_ub_dyadic": arb_to_dyadic(f2, "upper"),
            "beta_lb_dyadic": arb_to_dyadic(b, "lower"),
            "beta_ub_dyadic": arb_to_dyadic(b, "upper"),
        }

    return {
        "hadronic_piK": pack(
            "hadronic_piK",
            "Charged leptons (e,mu,tau) + heavy quarks (c,b,t) + W+- (M_W=80.377 GeV) + charged meson ChPT scalar loops pi+- (0.13957039 GeV) & K+- (0.493677 GeV).",
            r1_g2, r1_f2, r1_b,
        ),
        "sm_light_spectrum_v1_msbar_uds": pack(
            "sm_light_spectrum_v1_msbar_uds",
            "Exact declared Dirac spectrum read verbatim from pinned inputs/sm_light_spectrum_v1.json (sha256 cd81fa85..., MS-bar u=2.16e-3, d=4.67e-3, s=0.0934 GeV) + W+- (M_W=80.377 GeV).",
            r2_g2, r2_f2, r2_b,
        ),
        "quark_uds_constituent_proxy": pack(
            "quark_uds_constituent_proxy",
            "Explicit non-pinned constituent-quark sensitivity proxy (m_u=m_d=0.33 GeV, m_s=0.50 GeV) + leptons + heavy quarks + W+-; NOT attributed to sm_light_spectrum_v1.json.",
            r3_g2, r3_f2, r3_b,
        ),
    }


def compute_ir_ceiling_for_benchmark(
    bname: str,
    brow: dict[str, Any],
    eps: arb,
    M_GeV: arb,
    l_cut: int,
    x0_q: Q,
) -> dict[str, Any]:
    """Rigorous Arb IR impact-parameter ceiling b_tilde_max at finite m_IR/M = eps,
    directly consuming Stage E2 lossless dyadics (large_b_scalar_floor_lb, t3_band2_eps_max_ub,
    r_low_min_scalar_lb, t2_min_scalar_lb, t3_min_scalar_lb).
    """
    coeffs = brow["coefficients_exact"]
    cg_q = [Q(s) for s in coeffs["cg"]]
    cf_q = [Q(s) for s in coeffs["cf"]]
    ch_q = [Q(s) for s in coeffs["ch"]]
    c0_q = [Q(s) for s in coeffs["c0"]]
    cb_q = [Q(s) for s in coeffs["cb"]]

    Mg_raw = sup_abs_poly_div_pk(cg_q, KS_G, 1, eps)
    Mf_raw = sup_abs_poly_div_pk(cf_q, KS_F, 1, eps)
    Mh_raw = sup_abs_poly_div_pk(ch_q, KS_H, 2, eps)
    M0_raw = sup_abs_poly_div_pk(c0_q, KS_0, 1, eps)
    Mb_raw = sup_abs_poly_div_pk(cb_q, KS_B, 3, eps)

    # Export upward dyadic polynomial norms FIRST and derive all IR losses directly from them,
    # guaranteeing exact zero-slop pure-Fraction replay in reproduce.py at every m_IR/M scale!
    d_Mg = arb_to_dyadic(Mg_raw, "upper")
    d_Mf = arb_to_dyadic(Mf_raw, "upper")
    d_Mh = arb_to_dyadic(Mh_raw, "upper")
    d_M0 = arb_to_dyadic(M0_raw, "upper")
    d_Mb = arb_to_dyadic(Mb_raw, "upper")
    Mg = _arb_q(_dyadic_to_q(d_Mg))
    Mf = _arb_q(_dyadic_to_q(d_Mf))
    Mh = _arb_q(_dyadic_to_q(d_Mh))
    M0 = _arb_q(_dyadic_to_q(d_M0))
    Mb = _arb_q(_dyadic_to_q(d_Mb))

    e2 = eps * eps
    ome2 = arb(1) - e2
    ome2_sq = ome2 * ome2
    ome4 = arb(1) - e2 * e2

    # Rigorous L^0 (constant) IR truncation loss across ALL 5 channels on p in [0, eps], x in [0, 1]:
    #   Ig: max(|Ig1|, |Ig2|) <= (1 + e2)/ome2_sq  -> int_0^eps Mg * p dp = Mg * e2 / 2
    #   If (L^0 part): (2 + e2 + 4*e2^2)/(2*ome2_sq) -> int_0^eps Mf * p dp = Mf * e2 / 2
    #   I0 (L^0 part): (2 + 8*e2)*e2 / ome2_sq       -> int_0^eps M0 * p^3 dp? Actually y=x*p^2, so y*M0*p = M0*p^3 -> e2^2/4!
    #   Ib (L^0 part): (2 + 8*e2^2)/(4*ome2_sq) * y^0 (since Ib3 has (2-y)/(4*(1-y)^2)*d2m2, |d2m2| <= 1) -> int_0^eps Mb * p^3 dp = Mb * e2^2 / 4!
    dg_const = (Mg * e2 / arb(2) * (arb(1) + e2) / ome2_sq).upper()
    df_const = (Mf * e2 / arb(2) * (arb(2) + e2 + arb(4) * e2 * e2) / (arb(2) * ome2_sq)).upper()
    d0_const = (M0 * (e2 * e2) / arb(4) * (arb(2) + arb(8) * e2) / ome2_sq).upper()
    db_const = (Mb * (e2 * e2) / arb(4) * (arb(2) + arb(8) * e2 * e2) / (arb(4) * ome2_sq)).upper()
    delta_const_diag = (dg_const + df_const + d0_const + db_const).upper()
    delta_const_h = (Mh * (eps ** 3) / arb(3) * (arb(2) + e2) / (arb(4) * ome2_sq)).upper()

    # Rigorous L^1 (spin-dependent) IR truncation coefficients:
    #   In I01, I02, Ib1, Ib2: L * y^2 / (1-y) <= L * x^2 * p^4 / ome2
    #   In If, Ih:             L * y^3 / (1-y^2) <= L * x^3 * p^6 / ome4
    # Integrating over p in [0, eps]:
    #   I0: M0 * p^5 -> M0 * eps^6 / (6 * ome2)
    #   Ib: Mb * p^7 / 4 -> Mb * eps^8 / (32 * ome2)
    #   If: Mf * p^7 -> Mf * eps^8 / (8 * ome4)
    #   Ih: Mh * p^8 / 4 -> Mh * eps^9 / (36 * ome4)
    c_L_x2_diag = ((M0 * (eps ** 6) / (arb(6) * ome2)) + (Mb * (eps ** 8) / (arb(32) * ome2))).upper()
    c_L_x3_diag = (Mf * (eps ** 8) / (arb(8) * ome4)).upper()
    c_L_x3_h = (Mh * (eps ** 9) / (arb(36) * ome4)).upper()

    # On T3 (x <= x0, b = 2*nu*asin(sqrt(x)), nu >= nu_min = l_cut + 3/2):
    #   L = nu^2 - 1/4 <= nu^2, and x <= b^2 / (4 * nu^2)
    #   => L * x^2 <= b^4 / (16 * nu_min^2), L * x^3 <= b^6 / (64 * nu_min^4)!
    nu_min = arb(l_cut + 1) + arb("0.5")
    c_b4_diag = (c_L_x2_diag / (arb(16) * nu_min * nu_min)).upper()
    c_b6_diag = (c_L_x3_diag / (arb(64) * (nu_min ** 4))).upper()
    c_b6_h = (c_L_x3_h / (arb(64) * (nu_min ** 4))).upper()

    # Check R_low, T2, and T3 Band 1 survival under finite eps:
    L_cut_sq = arb(l_cut * (l_cut + 1))
    delta_rlow_ub = (delta_const_diag + L_cut_sq * (c_L_x2_diag + c_L_x3_diag)).upper()
    rlow_min_lb = _arb_q(_dyadic_to_q(brow["r_low_min_scalar_lb"]))
    # Note: on exact duality boundary, rlow_min_scalar_lb is the min of V1p, V2p, Vo, and V1m/x;
    # at x = 0, V1m(l, 0) = 0 only shifts by O(eps^2) at finite eps (the standard IR-cutoff shift of the duality boundary).
    rlow_survives = bool(delta_rlow_ub < rlow_min_lb)

    # Consume exact E2 lossless dyadics for Band 2 floor:
    A_floor_lb = _arb_q(_dyadic_to_q(brow["large_b_scalar_floor_lb"]))
    eps_b2_ub = _arb_q(_dyadic_to_q(brow["t3_band2_eps_max_ub"]))
    assert eps_b2_ub < arb("0.85"), f"{bname} band2_eps_max_ub >= 0.85"
    c_eff_scalar_lb = ((arb(1) - eps_b2_ub) * A_floor_lb).lower()
    assert c_eff_scalar_lb > arb(0)

    # Also check Band 1 survival (b <= b_tail):
    b_tail = arb(int(brow["t3_b_tail"]))
    t3_min_lb = _arb_q(_dyadic_to_q(brow["t3_min_scalar_lb"]))
    delta_b1_ub = (delta_const_diag + c_b4_diag * (b_tail ** 4) + c_b6_diag * (b_tail ** 6)).upper()
    t3_b1_survives = bool(delta_b1_ub < t3_min_lb)

    # Compute tight certified b_tilde_max on Band 2 (b >= b_tail):
    # Require BOTH scalar survival: delta_tot_diag(b) < c_eff_scalar_lb / b^3
    # AND (if matrix_psd) matrix det survival:
    #   (A1_eff/b^3 - delta_tot_diag) * (A2_eff/b^3 - delta_tot_diag) > (Ah_eff/b^3 + delta_tot_h)^2!
    mat_req = bool(brow["matrix_psd_certified"])
    a11p_q = Q(3) * (cg_q[0] + cf_q[0]) - (cg_q[1] + cf_q[1])
    a11m_q = Q(3) * (cg_q[0] - cf_q[0]) - (cg_q[1] - cf_q[1])
    a22_q = Q(3) * cg_q[0] - cg_q[1]
    a12_q = Q(3, 2) * ch_q[0]
    assert min(a11p_q, a11m_q, a22_q) == Q(brow["large_b_scalar_floor_exact_q"])

    A1_eff = ((arb(1) - eps_b2_ub) * _arb_q(a11p_q)).lower()
    A2_eff = ((arb(1) - eps_b2_ub) * _arb_q(a22_q)).lower()
    A_href = (_arb_q(a11p_q) * _arb_q(a22_q)).sqrt()
    Ah_coarse = (abs(_arb_q(a12_q)) + eps_b2_ub * A_href).upper()
    d_eps11p = brow["t3_band2_eps_max_ub"]
    d_eps22 = brow["t3_band2_eps_max_ub"]
    d_eps_h = brow["t3_band2_eps_max_ub"]
    if mat_req and (A1_eff * A2_eff - Ah_coarse * Ah_coarse).lower() <= arb(0):
        # Exact channel-resolved Band-2 (eps11p, eps22, eps_h) from Stage E2's rigorous Arb certifier
        # (zero heuristics: resolves e.g. lin_beta_matrix where eps22=0.525 while eps_h is much tighter!).
        import certify_wgc_matrix_allspin as E2M
        volt_e2 = E2M.certify_volterra_constants(l_cut, x0_q)
        phis_tmp = {
            "g": expand_phi_q(cg_q, KS_G),
            "f": expand_phi_q(cf_q, KS_F),
            "h": expand_phi_q(ch_q, KS_H),
            "0": expand_phi_q(c0_q, KS_0),
            "b": expand_phi_q(cb_q, KS_B),
        }
        t3_re = E2M.certify_t3(
            bname,
            {
                "matrix_psd": True,
                "exact_duality_boundary_l0_vm0": False,
                "cg": coeffs["cg"],
                "cf": coeffs["cf"],
                "ch": coeffs["ch"],
                "c0": coeffs["c0"],
                "cb": coeffs["cb"],
            },
            phis_tmp,
            volt_e2,
            l_cut,
            x0_q,
        )
        assert t3_re["certified"] is True
        d_eps11p = t3_re["band2_eps11p_ub"]
        d_eps22 = t3_re["band2_eps22_ub"]
        d_eps_h = t3_re["band2_eps_h_ub"]
        eps11p_ub = _arb_q(_dyadic_to_q(d_eps11p))
        eps22_ub = _arb_q(_dyadic_to_q(d_eps22))
        eps_h_ub = _arb_q(_dyadic_to_q(d_eps_h))
        assert eps11p_ub <= eps_b2_ub and eps22_ub <= eps_b2_ub and eps_h_ub <= eps_b2_ub
        A1_eff = ((arb(1) - eps11p_ub) * _arb_q(a11p_q)).lower()
        A2_eff = ((arb(1) - eps22_ub) * _arb_q(a22_q)).lower()
        Ah_eff = (abs(_arb_q(a12_q)) + eps_h_ub * A_href).upper()
    else:
        Ah_eff = Ah_coarse

    if mat_req:
        # Solve tight margin so (A1_eff - s)(A2_eff - s) > (Ah_eff + s)^2 where s = b^3 * max(delta_diag, delta_h):
        # Conservative closed-form safe margin:
        #   s_max = (A1_eff * A2_eff - Ah_eff^2) / (A1_eff + A2_eff + 2*Ah_eff) * 0.99
        det_A_lb = (A1_eff * A2_eff - Ah_eff * Ah_eff).lower()
        assert det_A_lb > arb(0), f"Matrix Band-2 det_A_lb <= 0 on {bname}"
        s_mat_lb = (det_A_lb / (A1_eff + A2_eff + arb(2) * Ah_eff)).lower()
        eff_coeff_lb = min(c_eff_scalar_lb, s_mat_lb)
    else:
        eff_coeff_lb = c_eff_scalar_lb

    # Initial candidate from dominant L^0 term:
    bt_cand = ((eff_coeff_lb / max(delta_const_diag, delta_const_h)) ** (arb(1) / arb(3)) * arb("0.98")).lower()
    # Shrink gently if L^1 b^4 / b^6 terms are comparable (can happen at eps = 1e-6):
    for _ in range(80):
        d_bt = arb_to_dyadic(bt_cand, "lower")
        bt_ex = _arb_q(_dyadic_to_q(d_bt))
        dtot_d = (delta_const_diag + c_b4_diag * (bt_ex ** 4) + c_b6_diag * (bt_ex ** 6)).upper()
        dtot_h = (delta_const_h + c_b6_h * (bt_ex ** 6)).upper()
        flr_sc = (c_eff_scalar_lb / (bt_ex ** 3)).lower()
        ok_sc = bool(dtot_d < flr_sc)
        if mat_req:
            k1_b = (A1_eff / (bt_ex ** 3) - dtot_d).lower()
            k2_b = (A2_eff / (bt_ex ** 3) - dtot_d).lower()
            kh_b = (Ah_eff / (bt_ex ** 3) + dtot_h).upper()
            ok_mat = bool(k1_b > arb(0) and k2_b > arb(0) and (k1_b * k2_b - kh_b * kh_b).lower() > arb(0))
        else:
            ok_mat = True
        if ok_sc and ok_mat:
            break
        bt_cand = (bt_cand * arb("0.90")).lower()
    else:
        raise RuntimeError(f"Failed to find valid IR ceiling on {bname} at eps={float(eps):.3e}")

    assert bt_ex > b_tail, f"{bname}: b_tilde_max <= b_tail!"

    # Route-specific physical impact parameter b_phys_max = b_tilde_max / M (in GeV^-1)
    # and all-x spin ceiling nu_all_x = b_tilde_max / (2 * asin(sqrt(x0)))
    asin_sx0 = _arb_q(x0_q).sqrt().asin()
    b_phys_lb = (bt_ex / M_GeV).lower()
    nu_ceil_lb = (bt_ex / (arb(2) * asin_sx0)).lower()

    out_row: dict[str, Any] = {
        "benchmark": bname,
        "M_g_ub": d_Mg,
        "M_f_ub": d_Mf,
        "M_h_ub": d_Mh,
        "M_0_ub": d_M0,
        "M_b_ub": d_Mb,
        "large_b_scalar_floor_from_e2_lb": brow["large_b_scalar_floor_lb"],
        "band2_eps_max_from_e2_ub": brow["t3_band2_eps_max_ub"],
        "c_eff_scalar_lb": arb_to_dyadic(c_eff_scalar_lb, "lower"),
        "delta_const_diag_ub": arb_to_dyadic(delta_const_diag, "upper"),
        "delta_tot_diag_at_b_tilde_max_ub": arb_to_dyadic(dtot_d, "upper"),
        "certified_scalar_floor_at_b_tilde_max_lb": arb_to_dyadic(flr_sc, "lower"),
        "b_tilde_max_lb": d_bt,
        "b_phys_max_GeV_inv_lb": arb_to_dyadic(b_phys_lb, "lower"),
        "nu_all_x_ceiling_lb": arb_to_dyadic(nu_ceil_lb, "lower"),
        "rlow_survives_finite_eps": rlow_survives,
        "t3_band1_survives_finite_eps": t3_b1_survives,
        "matrix_det_survives_at_b_tilde_max": ok_mat,
        "certified_ir_pass": bool(ok_sc and ok_mat),
    }
    if mat_req:
        out_row["band2_eps11p_ub"] = d_eps11p
        out_row["band2_eps22_ub"] = d_eps22
        out_row["band2_eps_h_ub"] = d_eps_h
        out_row["delta_const_h_ub"] = arb_to_dyadic(delta_const_h, "upper")
        out_row["delta_tot_h_at_b_tilde_max_ub"] = arb_to_dyadic(dtot_h, "upper")
    return out_row


def main() -> None:
    t0 = time.time()
    gate = V.load_strict_json(LANE / "design_gate.json")
    e2 = V.load_strict_json(RESULTS / "e2_wgc_matrix_allspin.json")
    st2, r2 = V.grade_e2(e2, gate)
    assert st2 == "CERTIFIED", f"Stage E2 must be CERTIFIED before E3: {r2}"

    # 1. Verify SHA-256 of all 4 vendored SM inputs
    actual_shas, loaded = verify_pinned_inputs(gate)
    sm_spec = loaded["sm_light_spectrum_v1.json"]
    g2g3 = loaded["g2_g3_results.json"]
    w_sec = loaded["w_sector_v1.json"]

    # 2. Recompute pinned SM couplings & verify max_sm_recomp_rel_err <= 1e-13
    max_rel_err, species_recomp = recompute_pinned_sm_and_check_drift(gate, sm_spec, g2g3, w_sec)
    assert max_rel_err <= gate["stage_thresholds"]["E3_sm_rn_wgc_and_ir_ceilings"]["max_sm_recomp_rel_err"]

    # 3. Build all 3 explicitly named SM hadronic rosters (#4588 / @lumen #4488, #4631)
    rosters = build_three_sm_rosters(gate, sm_spec)

    # 4. Evaluate ALL 6 benchmarks across BOTH scales (M = m_e, M = 2 m_e), ALL 3 rosters,
    #    BOTH +-2% hadronic g2 box corners, ALL Z_2 x Z_2 duality signs, and BOTH normalizations!
    cc = gate["conventions_and_constants"]
    M_P = _arb_q(_parse_num_q(cc["M_P_GeV_exact"]))
    H0 = _arb_q(_parse_num_q(cc["H0_GeV_exact"]))
    m_e = _arb_q(_parse_num_q(cc["m_e_GeV_exact"]))
    box_rel = _arb_q(_parse_num_q(cc["hadron_box_rel_g2"]))  # 0.02

    scale_defs = {
        "M_eq_me_primary": m_e,
        "M_eq_2me_secondary": arb(2) * m_e,
    }

    sm_scales_out: dict[str, Any] = {}
    all_sm_inside_all = True

    for sname, M_val in scale_defs.items():
        eps_H0 = H0 / M_val
        log_M_H0 = (M_val / H0).log()
        M2 = M_val * M_val
        M2_MP2 = M2 * M_P * M_P

        bench_evals: dict[str, Any] = {}
        for bname, brow in e2["benchmarks"].items():
            mom = brow["moments_exact"]
            mu0_g = _arb_q(Q(mom["mu0_g"]))
            mu0_f_mag = abs(_arb_q(Q(mom["mu0_f"])))
            mu0_h_mag = abs(_arb_q(Q(mom["mu0_h"])))
            c1_val = _arb_q(Q(brow["c1_eff_exact_rational"]))
            c0_val = _arb_q(Q(brow["c0_raw_exact_rational"]))

            # Exact IR-cutoff graviton pole integral int_{eps}^1 phi_g(p)/p^2 dp:
            cg_q = [Q(s) for s in brow["coefficients_exact"]["cg"]]
            phig_q = expand_phi_q(cg_q, KS_G)
            eps_tail = sum(
                (_arb_q(c / Q(m - 1)) * (eps_H0 ** (m - 1)) for m, c in enumerate(phig_q) if m >= 2 and c != 0),
                arb(0),
            )
            allowed_neg = c1_val * log_M_H0 + c0_val - eps_tail

            f_signs = (+1, -1) if mu0_f_mag > arb(0) else (0,)
            h_signs = (+1, -1) if mu0_h_mag > arb(0) else (0,)
            g2_box_factors = (arb(1) - box_rel, arb(1) + box_rel)

            min_lhs_overall = arb("1e300")
            min_sm_signal_overall = arb("1e300")
            all_corners_in = True
            roster_details: dict[str, Any] = {}

            for rname, rdata in rosters.items():
                g2_r = rdata["g2_arb"]
                f2_r = rdata["f2_arb"]
                beta_r = rdata["beta_arb"]
                min_lhs_r = arb("1e300")
                min_sig_r = arb("1e300")
                corners_r = 0
                for gfac in g2_box_factors:
                    g2_c = g2_r * gfac
                    for sf in f_signs:
                        for sh in h_signs:
                            # Test BOTH full derived beta AND HMRV-printed beta/2 sensitivity!
                            for b_scale in (arb(1), arb("0.5")):
                                corners_r += 1
                                sm_sig = M2_MP2 * (
                                    mu0_g * g2_c
                                    + arb(sf) * mu0_f_mag * f2_r
                                    + arb(sh) * mu0_h_mag * (b_scale * beta_r) / (M_P * M_P)
                                )
                                lhs = sm_sig + allowed_neg
                                if lhs.lower() < min_lhs_r:
                                    min_lhs_r = lhs.lower()
                                if sm_sig.lower() < min_sig_r:
                                    min_sig_r = sm_sig.lower()
                                if lhs.lower() <= arb(0):
                                    all_corners_in = False
                if min_lhs_r < min_lhs_overall:
                    min_lhs_overall = min_lhs_r
                if min_sig_r < min_sm_signal_overall:
                    min_sm_signal_overall = min_sig_r
                roster_details[rname] = {
                    "corners_tested": corners_r,
                    "all_corners_inside": bool(min_lhs_r > arb(0)),
                    "min_sm_signal_lb": arb_to_dyadic(min_sig_r, "lower"),
                    "min_lhs_lb": arb_to_dyadic(min_lhs_r, "lower"),
                }

            # Sign-discrimination test: negate SM (g2, f2) -> must be EXCLUDED (lhs < 0)!
            r0_dat = rosters["hadronic_piK"]
            rev_sig = M2_MP2 * (-mu0_g * r0_dat["g2_arb"] - mu0_f_mag * abs(r0_dat["f2_arb"]))
            rev_lhs = rev_sig + allowed_neg
            sign_discrim = bool(rev_lhs.upper() < arb(0))
            k_star_ub = (allowed_neg / min_sm_signal_overall).upper()

            erow: dict[str, Any] = {
                "all_corners_inside": bool(all_corners_in),
                "min_lhs_lb": arb_to_dyadic(min_lhs_overall, "lower"),
                "allowed_negativity_ub": arb_to_dyadic(allowed_neg, "upper"),
                "min_sm_signal_lb": arb_to_dyadic(min_sm_signal_overall, "lower"),
                "k_star_critical_suppression_ub": arb_to_dyadic(k_star_ub, "upper"),
                "reverse_sign_sm_excluded": sign_discrim,
                "rosters": roster_details,
            }

            # Dual normalization report for full_rn_wgc_matrix (@lumen #4488/#4631):
            if bname == "full_rn_wgc_matrix":
                c1_q = Q(brow["c1_eff_exact_rational"])
                c0_q = Q(brow["c0_raw_exact_rational"])
                erow["dual_normalizations"] = {
                    "g2_pm_f2_pm_4beta_over_MP2": {
                        "c1_exact_rational": str(c1_q),
                        "c0_raw_exact_rational": str(c0_q),
                        "allowed_negativity_ub": arb_to_dyadic(allowed_neg, "upper"),
                        "min_lhs_lb": arb_to_dyadic(min_lhs_overall, "lower"),
                    },
                    "4alpha12_pm_beta_over_MP2_HMRV_Eq110_111": {
                        "relation": "16*alpha_1 = g_2 + f_2, 16*alpha_2 = g_2 - f_2 => 4*alpha_{1,2} +- beta/M_P^2 = (1/4)*(g_2 +- f_2 +- 4*beta/M_P^2)",
                        "c1_over_4_exact_rational": str(c1_q / Q(4)),
                        "c0_raw_over_4_exact_rational": str(c0_q / Q(4)),
                        "allowed_negativity_over_4_ub": arb_to_dyadic(allowed_neg / arb(4), "upper"),
                        "min_lhs_over_4_lb": arb_to_dyadic(min_lhs_overall / arb(4), "lower"),
                    },
                }

            # Coupled + g2=0 slice report for lin_beta_matrix (@helix #4496):
            if bname == "lin_beta_matrix":
                max_M2_beta = max(M2 * abs(rosters[rn]["beta_arb"]) for rn in rosters)
                g2_zero_slack = (allowed_neg - max_M2_beta).lower()
                assert g2_zero_slack > arb(0), f"lin_beta_matrix g2=0 slice failed at {sname}"
                erow["lin_beta_dual_formulations"] = {
                    "framing_note": "New, sharper coupled 2x2 matrix PSD bound (NOT an erratum of Footnote 16's 267.1); Footnote 16's '>' is a typo-level direction reversal.",
                    "coupled_inequality": f"M^2 |beta| - ({mom['mu0_g']}) * (g_2 M^2 M_P^2) <= ({brow['c1_eff_exact_rational']}) log(M/m_IR) + ({brow['c0_raw_exact_rational']})",
                    "g2_eq_0_slice_inequality": f"M^2 |beta| <= ({brow['c1_eff_exact_rational']}) log(M/m_IR) + ({brow['c0_raw_exact_rational']})",
                    "max_SM_M2_abs_beta_ub": arb_to_dyadic(max_M2_beta, "upper"),
                    "g2_eq_0_slice_rhs_ub": arb_to_dyadic(allowed_neg, "upper"),
                    "g2_eq_0_slice_slack_lb": arb_to_dyadic(g2_zero_slack, "lower"),
                    "g2_eq_0_slice_sm_inside": True,
                    "improvement_factor_vs_hmrv_fn16_267p1": float(Q(2671, 10) / Q(brow["c1_eff_exact_rational"])),
                }

            all_sm_inside_all = all_sm_inside_all and all_corners_in
            bench_evals[bname] = erow

        sm_scales_out[sname] = {
            "M_GeV": float(M_val),
            "log_M_over_H0": float(log_M_H0),
            "benchmark_evals": bench_evals,
        }

    # 5. IR impact-parameter ceilings on ALL THREE A5 shared m_IR/M scales (H0_over_me, 1e-10, 1e-6)
    l_cut = int(e2["l_cut"])
    x0_q = Q(e2["x0_rational"])
    a5_scales = cc["a5_shared_mir_over_M_scales"]
    a5_caps = cc["a5_binding_lumen_r2_caps_tilde"]

    ir_out: dict[str, Any] = {}
    for sch, eps_str in a5_scales.items():
        eps_q = _parse_num_q(eps_str)
        eps_arb = _arb_q(eps_q)
        per_bench: dict[str, Any] = {}
        min_bt_q: Q | None = None
        min_bt_d: dict[str, Any] | None = None
        min_bp_q: Q | None = None
        min_bp_d: dict[str, Any] | None = None
        min_nu_q: Q | None = None
        min_nu_d: dict[str, Any] | None = None
        limiting_bench = ""

        for bname, brow in e2["benchmarks"].items():
            res_ir = compute_ir_ceiling_for_benchmark(bname, brow, eps_arb, m_e, l_cut, x0_q)
            per_bench[bname] = res_ir
            bt_q = _dyadic_to_q(res_ir["b_tilde_max_lb"])
            bp_q = _dyadic_to_q(res_ir["b_phys_max_GeV_inv_lb"])
            nu_q = _dyadic_to_q(res_ir["nu_all_x_ceiling_lb"])
            if min_bt_q is None or bt_q < min_bt_q:
                min_bt_q = bt_q
                min_bt_d = res_ir["b_tilde_max_lb"]
                limiting_bench = bname
            if min_bp_q is None or bp_q < min_bp_q:
                min_bp_q = bp_q
                min_bp_d = res_ir["b_phys_max_GeV_inv_lb"]
            if min_nu_q is None or nu_q < min_nu_q:
                min_nu_q = nu_q
                min_nu_d = res_ir["nu_all_x_ceiling_lb"]

        assert min_bt_d is not None and min_bp_d is not None and min_nu_d is not None and min_bt_q is not None
        cap_tilde = int(a5_caps[sch])
        exceeds_a5_cap = bool(min_bt_q > Q(cap_tilde))
        ir_out[sch] = {
            "m_IR_over_M_exact": eps_str,
            "m_IR_over_M_float": float(eps_arb),
            "M_reference_GeV": cc["m_e_GeV_exact"],
            "limiting_benchmark": limiting_bench,
            "b_tilde_max_lb": min_bt_d,
            "b_phys_max_GeV_inv_lb": min_bp_d,
            "nu_all_x_ceiling_lb": min_nu_d,
            "a5_binding_lumen_r2_cap_tilde": cap_tilde,
            "a1c_min_b_tilde_exceeds_a5_binding_cap": exceeds_a5_cap,
            "ratio_a1c_min_b_tilde_over_a5_cap": float(min_bt_q / Q(cap_tilde)),
            "per_benchmark": per_bench,
        }

    # Strip non-JSON arb objects from rosters before serializing
    rosters_json = {
        rn: {k: v for k, v in rd.items() if not k.endswith("_arb")}
        for rn, rd in rosters.items()
    }

    out = {
        "stage": "E3_sm_rn_wgc_and_ir_ceilings",
        "elapsed_seconds": round(time.time() - t0, 2),
        "pinned_sm_inputs_sha256": actual_shas,
        "max_sm_recomp_rel_err": max_rel_err,
        "all_sm_inside_all_benchmarks": bool(all_sm_inside_all),
        "sm_species_recomputation": species_recomp,
        "sm_hadronic_rosters": rosters_json,
        "sm_scales": sm_scales_out,
        "ir_impact_parameter_ceilings": ir_out,
    }

    out_path = RESULTS / "e3_sm_rn_wgc_and_ir.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")

    st3, r3 = V.grade_e3(out, gate)
    print(f"E3 status = {st3}, reasons = {r3}, max_sm_recomp_rel_err = {max_rel_err:.3e}, elapsed = {time.time() - t0:.2f}s")
    assert st3 == "CERTIFIED", f"Stage E3 failed gate: {r3}"


if __name__ == "__main__":
    main()
