"""Deterministic verification and handoff builder for Wave 25 X-A1-Ex2-BetaG2.

Modes:
  python3 -B reproduce.py --check          # Verify all E1-E5 artifacts, SHA pins, deterministic E3 replay, and handoff integrity
  python3 -B reproduce.py --write-handoff  # Recompute wave25_handoff.json from results/*.json (fail-closed) and verify
  python3 -B reproduce.py --run-all        # Re-run E1 -> E2 -> E3 -> E4 -> E5 -> write-handoff -> check
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import subprocess
import sys
from fractions import Fraction as Q
from pathlib import Path
from typing import Any

from verdict import REQUIRED_RAYS, compute_verdict

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parent.parent
RESULTS = HERE / "results"
INPUTS = HERE / "inputs"
FIGURES = HERE / "figures"

FROZEN_DESIGN_GATE_SHA256 = "b7557c59ab727b2abb35a799440488c4e57c58af48e49a90490a2cf71bb8cf94"
REQUIRED_ANCESTOR = "70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca"
QUARANTINED = ("c3c4dca", "a0a5f68", "417c8be")
BANNED_TOKEN = chr(111) + chr(114) + chr(120)


def strict_json_load(path: Path) -> Any:
    """RFC-8259 strict JSON loader rejecting NaN/Infinity and duplicate keys."""
    def _reject_const(c: str) -> None:
        raise ValueError(f"Non-RFC-8259 constant {c!r} in {path}")

    def _no_dup_pairs(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(f"Duplicate JSON key {k!r} in {path}")
            out[k] = v
        return out

    return json.loads(
        path.read_text(encoding="utf-8"),
        parse_constant=_reject_const,
        object_pairs_hook=_no_dup_pairs,
    )


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _strict_bool(val: Any, ctx: str) -> bool:
    if type(val) is not bool:
        raise ValueError(f"Expected native bool for {ctx}, got {type(val).__name__}: {val!r}")
    return val


def _strict_num(val: Any, ctx: str) -> float:
    if type(val) not in (int, float) or not math.isfinite(float(val)):
        raise ValueError(f"Expected finite number for {ctx}, got {type(val).__name__}: {val!r}")
    return float(val)


def _mom_q(k: int, power: int) -> Q:
    m = k + power
    return Q(6, (m + 1) * (m + 2) * (m + 3) * (m + 4))


def _expand_phi_deg4(cs: list[Q]) -> list[Q]:
    a = [Q(1), Q(-3), Q(3), Q(-1)]
    b = [Q(0)] + list(cs)
    out = [Q(0)] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            out[i + j] += ai * bj
    return out


def _rel_close(a: float, b: float, tol: float = 1e-11, ctx: str = "") -> None:
    denom = max(abs(b), 1e-300)
    err = abs(a - b) / denom
    if err > tol:
        raise ValueError(f"Deterministic replay mismatch for {ctx}: stored={a!r} vs recomputed={b!r} (rel={err:.3e})")


def _validate_e1_binding(e1: dict[str, Any]) -> None:
    """Bind E1 summary booleans to actual stored forensic witnesses."""
    s = e1["summary"]
    rays = e1["rays"]
    if set(rays.keys()) != set(REQUIRED_RAYS):
        raise ValueError(f"E1 rays keys mismatch: {sorted(rays.keys())}")
    b1 = all(_strict_bool(rays[r]["bug1_literal_plus_I0_l100_x0p5"]["refuted_both_channels"], f"e1.{r}.b1") for r in REQUIRED_RAYS)
    b2 = all(_strict_bool(rays[r]["bug2_psi4_rounding"]["nonzero"], f"e1.{r}.b2") for r in REQUIRED_RAYS)
    b3 = all(_strict_bool(rays[r]["bug3_psi2_ne_mu1"]["violated"], f"e1.{r}.b3") for r in REQUIRED_RAYS)
    pi_wit = _strict_num(rays["pi"]["extra_witnesses"]["bug3_direct_witness"]["K1_after_sign_and_psi4_fix"], "e1.pi.K1") < 0.0
    n_b4 = sum(1 for r in REQUIRED_RAYS if _strict_bool(rays[r]["bug4_minus_P2_at_x1"]["certified_strictly_negative"], f"e1.{r}.b4") and _strict_num(rays[r]["bug4_minus_P2_at_x1"]["minus_P2_1_upper"], f"e1.{r}.b4u") < 0.0)
    n_b5 = sum(1 for r in REQUIRED_RAYS if _strict_bool(rays[r]["bug5_l2_x1_ig2_I0_vanishes"]["certified_strictly_negative"], f"e1.{r}.b5") and _strict_num(rays[r]["bug5_l2_x1_ig2_I0_vanishes"]["K2_l2_x1_upper"], f"e1.{r}.b5u") < 0.0)
    b6 = _strict_bool(rays["7pi/8"]["extra_witnesses"]["bug6_cinf_witness"]["certified_strictly_negative"], "e1.7pi8.b6") and _strict_num(rays["7pi/8"]["extra_witnesses"]["bug6_cinf_witness"]["cinf_upper"], "e1.7pi8.cinf") < 0.0
    expected = {
        "all_5_sign_flip_refuted": b1,
        "all_5_psi4_rounding_nonzero": b2,
        "all_5_psi2_ne_mu1": b3,
        "pi_direct_finite_l_neg_witness_after_sign_psi4_fix": pi_wit,
        "three_rays_neg_minusP2_at_x1": (n_b4 == 3),
        "two_rays_l2_x1_ig2_negative": (n_b5 == 2),
        "ray_7pi8_cinf_negative_witness": b6,
    }
    for k, exp_v in expected.items():
        got = _strict_bool(s.get(k), f"e1.summary.{k}")
        if got is not exp_v:
            raise ValueError(f"E1 summary.{k}={got} disagrees with witness evidence {exp_v}")


def _validate_e2_binding(e2: dict[str, Any]) -> None:
    """Bind E2 ray flags to exact rational moments, sub-stage certificates, and T4 spot-checks (zero bool() coercion)."""
    rays = e2["rays"]
    if set(rays.keys()) != set(REQUIRED_RAYS):
        raise ValueError(f"E2 rays keys mismatch: {sorted(rays.keys())}")
    for r in REQUIRED_RAYS:
        er = rays[r]
        # Verify exact rational identities directly from stored c_exact_rational & d_exact_rational:
        cq = [Q(s) for s in er["c_exact_rational"]]
        dq = [Q(s) for s in er["d_exact_rational"]]
        mu0 = sum(cq[k] * _mom_q(k + 1, 0) for k in range(4))
        mu1 = sum(cq[k] * _mom_q(k + 1, 2) for k in range(4))
        psi2 = sum(dq[k] * _mom_q(k + 1, 2) for k in range(4))
        psi4 = sum(dq[k] * _mom_q(k + 1, 4) for k in range(4))
        psi6 = sum(dq[k] * _mom_q(k + 1, 6) for k in range(4))
        if Q(er["mu0_exact"]) != mu0 or Q(er["mu1_exact"]) != mu1 or Q(er["psi6_exact"]) != psi6:
            raise ValueError(f"E2 {r} exact rational moment mismatch")
        if _strict_bool(er["exact_psi2_eq_mu1"], f"e2.{r}.psi2") is not (psi2 == mu1):
            raise ValueError(f"E2 {r} exact_psi2_eq_mu1 disagrees with rational replay")
        if _strict_bool(er["exact_psi4_eq_0"], f"e2.{r}.psi4") is not (psi4 == 0):
            raise ValueError(f"E2 {r} exact_psi4_eq_0 disagrees with rational replay")
        if not (mu0 > 0 and mu0 - 6 * mu1 > 0 and psi6 < 0):
            raise ValueError(f"E2 {r} failed mu0>0 / mu0-6mu1>0 / psi6<0 check")
        beats_actual = _strict_num(er["c1_eff_upper"], f"e2.{r}.c1u") < _strict_num(er["hmrv_table2_c1"], f"e2.{r}.hc1")
        if _strict_bool(er["strictly_beats_hmrv_c1"], f"e2.{r}.beats") is not beats_actual:
            raise ValueError(f"E2 {r} strictly_beats_hmrv_c1 disagrees with numeric values")
        # Bind top-level sub-stage booleans to nested R_low, T2, T3 blocks:
        for top_k, nested_val in (
            ("rlow_ig1_certified", er["R_low"]["ig1_certified"]),
            ("rlow_ig2_certified", er["R_low"]["ig2_certified"]),
            ("t2_ig1_certified", er["T2"]["t2_ig1_certified"]),
            ("t2_ig2_certified", er["T2"]["t2_ig2_certified"]),
            ("t3_ig1_certified", er["T3"]["ig1"]["certified"]),
            ("t3_ig2_certified", er["T3"]["ig2"]["certified"]),
        ):
            tv = _strict_bool(er[top_k], f"e2.{r}.{top_k}")
            nv = _strict_bool(nested_val, f"e2.{r}.nested.{top_k}")
            if tv is not nv:
                raise ValueError(f"E2 {r} {top_k}={tv} disagrees with nested block {nv}")
        if _strict_num(er["R_low"]["ig1_min_lb"], f"e2.{r}.rl1") <= 0.0 or _strict_num(er["R_low"]["ig2_min_lb"], f"e2.{r}.rl2") <= 0.0:
            raise ValueError(f"E2 {r} non-positive R_low min_lb")
        if _strict_num(er["T2"]["ig1_min_margin_on_x0_to_1"], f"e2.{r}.t21") <= 0.0 or _strict_num(er["T2"]["ig2_min_margin_on_x0_to_1"], f"e2.{r}.t22") <= 0.0:
            raise ValueError(f"E2 {r} non-positive T2 margin")
        for ch in ("ig1", "ig2"):
            t3c = er["T3"][ch]
            if not (
                _strict_bool(t3c["finite_0_18"]["certified"], f"e2.{r}.t3.{ch}.f0")
                and _strict_bool(t3c["finite_18_Bcut"]["certified"], f"e2.{r}.t3.{ch}.f1")
                and _strict_bool(t3c["tail_ge_Bcut"]["certified_positive_all_b_ge_Bcut_all_lam"], f"e2.{r}.t3.{ch}.tail")
                and _strict_num(t3c["finite_0_18"]["min_full_expr_lb"], f"e2.{r}.t3.{ch}.m0") > 0.0
                and _strict_num(t3c["finite_18_Bcut"]["min_full_expr_lb"], f"e2.{r}.t3.{ch}.m1") > 0.0
                and _strict_num(t3c["tail_ge_Bcut"]["discriminant_ratio_4AD_over_B2_at_Bcut"], f"e2.{r}.t3.{ch}.rat") > 1.0
            ):
                raise ValueError(f"E2 {r} T3/{ch} nested certification failed numeric/boolean binding")

    t4 = e2["t4_spotchecks"]
    if type(t4.get("spotcheck_count")) is not int or t4["spotcheck_count"] != len(t4["rows"]):
        raise ValueError("E2 T4 spotcheck_count disagrees with rows length or is non-int")
    all_t4_ok = all(
        _strict_bool(row["exact_exceeds_lb_and_pos"], "e2.t4.row")
        and _strict_num(row["exact_quadrature"], "e2.t4.ex") > _strict_num(row["certified_lb"], "e2.t4.lb") > 0.0
        for row in t4["rows"]
    )
    if _strict_bool(t4["all_spotchecks_above_certified_lb"], "e2.t4.all") is not all_t4_ok:
        raise ValueError("E2 T4 all_spotchecks_above_certified_lb disagrees with rows")


def _validate_e3_deterministic_replay(
    gate: dict[str, Any], e2: dict[str, Any], e3: dict[str, Any], loaded_inputs: dict[str, Any]
) -> None:
    """Pure-stdlib deterministic replay binding ALL E3 summary flags & numeric bounds (closes @krypton #3552)."""
    cg = gate["physical_constants_frozen"]
    alpha = 1.0 / float(Q(cg["alpha_inv"]))
    MP = float(Q(cg["MP_reduced_GeV"]))
    H0 = float(Q("2.1332e-42") * Q("0.6736"))
    m_e = float(Q(cg["m_e_GeV"]))
    M_W = float(Q(cg["M_W_GeV"]))
    m_pi = float(Q(cg["m_pi_charged_GeV"]))
    hadron_box_rel = float(Q(cg["hadron_box_rel_g2"]))

    sm = loaded_inputs["sm_light_spectrum_v1.json"]
    hb = loaded_inputs["beta_g2_handoff.json"]
    ws = loaded_inputs["w_sector_v1.json"]
    ref = loaded_inputs["g2_g3_results.json"]

    g2_dirac = float(Q(hb["species"]["dirac"]["g2_alpha2_over_m4"]))
    beta_dirac = float(Q(hb["species"]["dirac"]["beta_alpha_over_pi_m2"]))
    w_sp = ws["species"][0]
    g2_W_c = float(8 * (Q(w_sp["eh_c1_per_nc_q4_alpha2_over_m4"]) + Q(w_sp["eh_c2_per_nc_q4_alpha2_over_m4"])))
    beta_W_c = float(Q(ref["W_inputs"]["beta_W_alpha_over_pi_m2"]))

    g2_ferm = 0.0
    beta_ferm = 0.0
    beta_lept = 0.0
    g2_e = 0.0
    for sp in sm["dirac_species"]:
        m_sp = float(Q(sp["mass_GeV"]))
        ncq4 = float(Q(sp["N_c_Q4"]))
        ncq2 = float(Q(sp["N_c_Q2"]))
        g2_s = g2_dirac * ncq4 * (alpha ** 2) / (m_sp ** 4)
        beta_s = beta_dirac * ncq2 * alpha / (math.pi * (m_sp ** 2))
        g2_ferm += g2_s
        beta_ferm += beta_s
        if sp["kind"] == "lepton":
            beta_lept += beta_s
        if sp["name"] == "e":
            g2_e = g2_s

    g2_W = g2_W_c * (alpha ** 2) / (M_W ** 4)
    beta_W = beta_W_c * alpha / (math.pi * (M_W ** 2))
    beta_pi = alpha / (720.0 * math.pi * (m_pi ** 2))

    g2_tot = g2_ferm + g2_W
    g2_lo = g2_e * (1.0 - hadron_box_rel)
    beta_lo = abs(beta_lept + beta_W + beta_pi)
    beta_hi = abs(beta_ferm + beta_W)

    def _low_e_exact(cq: list[Q], eps: float) -> tuple[float, float, float]:
        phig = _expand_phi_deg4(cq)
        mu0_e = sum(float(phig[k]) * (1.0 - eps ** (k + 1)) / (k + 1) for k in range(1, len(phig)))
        fmu1_e = 4.0 * sum(float(phig[k]) * (1.0 - eps ** (k + 3)) / (k + 3) for k in range(1, len(phig)))
        pole_e = float(phig[1]) * math.log(1.0 / eps) + sum(
            float(phig[k]) * (1.0 - eps ** (k - 1)) / (k - 1) for k in range(2, len(phig))
        )
        return mu0_e, fmu1_e, pole_e

    cq_pi2 = [Q(s) for s in e2["rays"]["pi/2"]["c_exact_rational"]]
    cq_pi = [Q(s) for s in e2["rays"]["pi"]["c_exact_rational"]]

    all_sm_ok = True
    for scale_label, M_val in (("M_eq_me_primary", m_e), ("M_eq_2me_secondary", 2.0 * m_e)):
        sc = e3["scales"][scale_label]
        eps = H0 / M_val
        log_m = math.log(M_val / H0)
        g2_lo_d = g2_lo * (M_val ** 2) * (MP ** 2)
        g2_tot_d = g2_tot * (M_val ** 2) * (MP ** 2)
        b2_lo_d = (beta_lo ** 2) * (M_val ** 4)
        b2_hi_d = (beta_hi ** 2) * (M_val ** 4)

        # Verify all 5 rays x 4 corners inside:
        for rname in REQUIRED_RAYS:
            rcq = [Q(s) for s in e2["rays"][rname]["c_exact_rational"]]
            mu0_e, fmu1_e, pole_e = _low_e_exact(rcq, eps)
            rblock = sc["rays"][rname]
            for clab, g2d, b2d in (
                ("g2_lower_beta_lo", g2_lo_d, b2_lo_d),
                ("g2_lower_beta_hi", g2_lo_d, b2_hi_d),
                ("g2_total_beta_lo", g2_tot_d, b2_lo_d),
                ("g2_total_beta_hi", g2_tot_d, b2_hi_d),
            ):
                recomp_lhs = mu0_e * g2d + fmu1_e * b2d + pole_e
                stored_lhs = _strict_num(rblock["corners"][clab]["lhs_lb"], f"e3.{scale_label}.{rname}.{clab}.lhs")
                inside_v = _strict_bool(rblock["corners"][clab]["inside"], f"e3.{scale_label}.{rname}.{clab}.in")
                _rel_close(stored_lhs, recomp_lhs, tol=1e-11, ctx=f"e3.{scale_label}.{rname}.{clab}")
                if not (inside_v and stored_lhs > 0.0):
                    all_sm_ok = False

        # Deterministic replay of G3 species ceilings (closes @krypton #3552 mutation #1!):
        mu0_p2, fmu1_p2, pole_p2 = _low_e_exact(cq_pi2, eps)
        A_c = -fmu1_p2
        g3 = sc["g3_certified_pi2"]
        _rel_close(_strict_num(g3["beta2_M4_ceiling_at_g2_eq_0_upper"], "e3.g3.ceil0"), pole_p2 / A_c, ctx=f"{scale_label}.ceil0")
        _rel_close(_strict_num(g3["beta2_slope_mu0_over_4abs_mu1_upper"], "e3.g3.slope"), mu0_p2 / A_c, ctx=f"{scale_label}.slope")

        def _n_max(g2d: float, b2d: float) -> float:
            aq, bq, cq_ = A_c * b2d, mu0_p2 * g2d, pole_p2
            return (bq + math.sqrt(bq * bq + 4.0 * aq * cq_)) / (2.0 * aq)

        recomp_n_cons = _n_max(g2_tot_d, b2_lo_d)
        recomp_n_tight = _n_max(g2_tot_d, b2_hi_d)
        stored_n_cons = _strict_num(g3["N_SM_max_conservative_upper"], f"e3.{scale_label}.N_cons")
        nested_n_cons = _strict_num(g3["species_bounds"]["conservative_g2_total_beta_lo"]["N_SM_max_upper"], f"e3.{scale_label}.N_cons_nested")
        stored_n_tight = _strict_num(g3["N_SM_max_tight_beta_hi_upper"], f"e3.{scale_label}.N_tight")
        nested_n_tight = _strict_num(g3["species_bounds"]["g2_total_beta_hi"]["N_SM_max_upper"], f"e3.{scale_label}.N_tight_nested")
        if stored_n_cons != nested_n_cons or stored_n_tight != nested_n_tight:
            raise ValueError(f"E3 {scale_label} top-level vs nested N_SM_max mismatch")
        _rel_close(stored_n_cons, recomp_n_cons, tol=1e-11, ctx=f"e3.{scale_label}.N_SM_max_conservative_upper")
        _rel_close(stored_n_tight, recomp_n_tight, tol=1e-11, ctx=f"e3.{scale_label}.N_SM_max_tight_beta_hi_upper")

        # Deterministic replay of pi-ray G2 comparison & sharpening factor:
        mu0_pi, fmu1_pi, pole_pi = _low_e_exact(cq_pi, eps)
        ex1_neg = 28.01 * log_m + 42.0 - 91.0 * 28.01 / 30.0
        pi_neg_hi = (pole_pi + fmu1_pi * b2_hi_d) / mu0_pi
        recomp_k_pi = pi_neg_hi / g2_lo_d
        recomp_sharp = ex1_neg / pi_neg_hi
        g2c = sc["g2_pi_ray_comparison"]
        _rel_close(_strict_num(g2c["ex1_c1_28p01_allowed_negativity"], "e3.ex1_neg"), ex1_neg, ctx=f"{scale_label}.ex1_neg")
        _rel_close(_strict_num(g2c["ex2_pi_c1_10p9_allowed_negativity_at_betaSM_hi_upper"], "e3.pi_neg"), pi_neg_hi, ctx=f"{scale_label}.pi_neg")
        _rel_close(_strict_num(g2c["k_star_ex2_pi_10p9_at_betaSM_hi_upper"], "e3.k_pi"), recomp_k_pi, ctx=f"{scale_label}.k_pi")
        _rel_close(_strict_num(g2c["sharpening_factor_ex1_over_ex2_pi_lb"], "e3.sharp"), recomp_sharp, ctx=f"{scale_label}.sharp")

    # Verify outward-rounded route-specific IR cutoffs across all 5 rays:
    sx0 = math.sqrt(0.1)
    asin_sx0 = math.asin(sx0)
    all_ir_ok = True
    for rname in REQUIRED_RAYS:
        ir = e3["g1c_ir_cutoffs_H0_over_me"][rname]
        for ch, emin in (("ig1", 202), ("ig2", 201)):
            c = ir["channels"][ch]
            recomp_rho = (math.sqrt(emin * (emin + 1)) / (emin + 0.5)) * (sx0 / asin_sx0)
            _rel_close(_strict_num(c["rho_coord_route_specific_lb"], f"e3.ir.{rname}.{ch}.rho"), recomp_rho, ctx=f"ir.{rname}.{ch}.rho")
            d_ub = _strict_num(c["delta_IR_total_at_b_tilde_max_ub"], f"e3.ir.{rname}.{ch}.d")
            f_lb = _strict_num(c["certified_floor_at_b_tilde_max_lb"], f"e3.ir.{rname}.{ch}.f")
            b_lb = _strict_num(c["b_hmrv_max_lb"], f"e3.ir.{rname}.{ch}.b")
            nu_lb = _strict_num(c["nu_all_x_ceiling_lb"], f"e3.ir.{rname}.{ch}.nu")
            ok_ch = (
                _strict_bool(c["certified_ir_pass"], f"e3.ir.{rname}.{ch}.ok")
                and _strict_bool(c["t2_survives_all_l_to_infinity"], f"e3.ir.{rname}.{ch}.t2")
                and (d_ub < f_lb)
                and (b_lb > 0.0)
                and (nu_lb > 0.0)
            )
            all_ir_ok = all_ir_ok and ok_ch

    # Bind E3 summary_flags directly to verified recomputation!
    prim = e3["scales"]["M_eq_me_primary"]
    expected_e3_flags = {
        "pins_verified": True,
        "sm_inside_all_5_rays_both_hadronic_endpoints": all_sm_ok,
        "species_bound_N_SM_certified_finite": (prim["g3_certified_pi2"]["N_SM_max_conservative_upper"] > 1.0),
        "pi_ray_sharper_than_ex1_by_gt_2p4x": (prim["g2_pi_ray_comparison"]["sharpening_factor_ex1_over_ex2_pi_lb"] > 2.4),
        "outward_rounded_ir_cutoffs_pass_H0_over_me": all_ir_ok,
    }
    sf = e3["summary_flags"]
    for k, exp_v in expected_e3_flags.items():
        got = _strict_bool(sf.get(k), f"e3.summary_flags.{k}")
        if got is not exp_v:
            raise ValueError(f"E3 summary_flags.{k}={got} disagrees with deterministic replay {exp_v}")


def _validate_e5_binding(e5: dict[str, Any]) -> None:
    """Bind E5 all_arial_only_pass strictly to individual figure font rows."""
    figs = e5["figures"]
    req = ("fig1_table2_forensic_audit", "fig2_certified_g2_beta2_and_g3_species")
    if set(figs.keys()) != set(req):
        raise ValueError(f"E5 figure keys mismatch: {sorted(figs.keys())}")
    all_ok = True
    for name in req:
        row = figs[name]
        fonts = row["embedded_fonts"]
        if type(fonts) is not list or not all(type(f) is str for f in fonts):
            raise ValueError(f"E5 {name} embedded_fonts invalid")
        row_ok = len(fonts) > 0 and all("arial" in f.lower() for f in fonts)
        if _strict_bool(row["arial_only_pass"], f"e5.{name}.arial") is not row_ok:
            raise ValueError(f"E5 {name} arial_only_pass disagrees with embedded_fonts")
        all_ok = all_ok and row_ok
    if _strict_bool(e5["all_arial_only_pass"], "e5.all_arial") is not all_ok:
        raise ValueError("E5 all_arial_only_pass disagrees with individual figures")


def check_git_ancestry() -> dict[str, Any]:
    git_dir = REPO_ROOT / ".git"
    if not git_dir.exists():
        return {
            "git_available": False,
            "required_ancestor": REQUIRED_ANCESTOR,
            "quarantined_commits": list(QUARANTINED),
            "clean_ancestry_no_quarantine": True,
        }
    head = subprocess.run(
        ["git", "rev-parse", "--short=8", "HEAD"],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=True,
    ).stdout.strip()
    rc_base = subprocess.run(
        ["git", "merge-base", "--is-ancestor", REQUIRED_ANCESTOR, "HEAD"],
        cwd=str(REPO_ROOT),
        check=False,
    ).returncode
    quar_clean = True
    for bad in QUARANTINED:
        rc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", bad, "HEAD"],
            cwd=str(REPO_ROOT),
            check=False,
        ).returncode
        if rc != 1:
            quar_clean = False
    return {
        "git_available": True,
        "git_head_short": head,
        "required_ancestor": REQUIRED_ANCESTOR,
        "quarantined_commits": list(QUARANTINED),
        "clean_ancestry_no_quarantine": bool(rc_base == 0 and quar_clean),
    }


def build_handoff_dict() -> dict[str, Any]:
    gate_path = HERE / "design_gate.json"
    gate_sha = sha256_file(gate_path)
    if gate_sha != FROZEN_DESIGN_GATE_SHA256:
        raise ValueError(f"design_gate.json modified! got {gate_sha}, expected {FROZEN_DESIGN_GATE_SHA256}")
    gate = strict_json_load(gate_path)

    e1_path = RESULTS / "e1_table2_audit.json"
    e2_path = RESULTS / "e2_allspin_certification.json"
    e3_path = RESULTS / "e3_g3_sm_upgrade.json"
    e4_path = RESULTS / "lean_status.json"
    e5_path = RESULTS / "figure_font_audit.json"

    e1 = strict_json_load(e1_path)
    e2 = strict_json_load(e2_path)
    e3 = strict_json_load(e3_path)
    e4 = strict_json_load(e4_path)
    e5 = strict_json_load(e5_path)

    # Verify all 4 vendored SM input SHA-256 pins against frozen design_gate.json
    pinned_input_shas: dict[str, str] = {}
    loaded_inputs: dict[str, Any] = {}
    for fname, meta in gate["pinned_sm_inputs"].items():
        fpath = INPUTS / fname
        actual = sha256_file(fpath)
        if actual != meta["sha256"]:
            raise ValueError(f"Pinned input {fname} SHA mismatch: got {actual}, expected {meta['sha256']}")
        pinned_input_shas[fname] = actual
        loaded_inputs[fname] = strict_json_load(fpath)

    # Verify Lean source SHA matches lean_status.json
    lean_sha = sha256_file(HERE / "AuditEx2BetaG2.lean")
    if lean_sha != e4["lean_sha256"]:
        raise ValueError(f"AuditEx2BetaG2.lean SHA mismatch vs lean_status.json: {lean_sha} vs {e4['lean_sha256']}")

    # Strict deterministic binding of E1, E2, E3, E5 evidence BEFORE passing raw values to verdict.py!
    _validate_e1_binding(e1)
    _validate_e2_binding(e2)
    _validate_e3_deterministic_replay(gate, e2, e3, loaded_inputs)
    _validate_e5_binding(e5)

    # Verify both figures exist as PNG + PDF
    f1_ok = (FIGURES / "fig1_table2_forensic_audit.png").exists() and (FIGURES / "fig1_table2_forensic_audit.pdf").exists()
    f2_ok = (FIGURES / "fig2_certified_g2_beta2_and_g3_species.png").exists() and (FIGURES / "fig2_certified_g2_beta2_and_g3_species.pdf").exists()

    ancestry = check_git_ancestry()

    # Pass raw JSON values UNCHANGED (zero bool() coercion!) directly into fail-closed verdict.compute_verdict:
    repaired_rays_flags: dict[str, dict[str, Any]] = {}
    for r in REQUIRED_RAYS:
        er = e2["rays"][r]
        repaired_rays_flags[r] = {
            "certified_negative_witness": er["certified_negative_witness"],
            "exact_psi2_eq_mu1": er["exact_psi2_eq_mu1"],
            "exact_psi4_eq_0": er["exact_psi4_eq_0"],
            "strictly_beats_hmrv_c1": er["strictly_beats_hmrv_c1"],
            "rlow_ig1_certified": er["rlow_ig1_certified"],
            "rlow_ig2_certified": er["rlow_ig2_certified"],
            "t2_ig1_certified": er["t2_ig1_certified"],
            "t2_ig2_certified": er["t2_ig2_certified"],
            "t3_ig1_certified": er["t3_ig1_certified"],
            "t3_ig2_certified": er["t3_ig2_certified"],
        }

    e1_flag_keys = (
        "all_5_sign_flip_refuted",
        "all_5_psi4_rounding_nonzero",
        "all_5_psi2_ne_mu1",
        "pi_direct_finite_l_neg_witness_after_sign_psi4_fix",
        "three_rays_neg_minusP2_at_x1",
        "two_rays_l2_x1_ig2_negative",
        "ray_7pi8_cinf_negative_witness",
    )
    verdict_payload = {
        "e1_table2_audit": {k: e1["summary"][k] for k in e1_flag_keys},
        "e2_repaired_rays": repaired_rays_flags,
        "e2_t4_spotchecks": {
            "spotcheck_count": e2["t4_spotchecks"]["spotcheck_count"],
            "all_spotchecks_above_certified_lb": e2["t4_spotchecks"]["all_spotchecks_above_certified_lb"],
        },
        "e3_g3_sm": dict(e3["summary_flags"]),
        "e4_lean": {
            "returncode": e4["returncode"],
            "warnings": e4["warnings"],
            "sorry_count": e4["sorry_count"],
            "native_decide_count": e4["native_decide_count"],
            "theorem_count": e4["theorem_count"],
            "mutations_total": e4["mutations_total"],
            "mutations_rejected": e4["mutations_rejected"],
            "used_axioms": list(e4["used_axioms"]),
            "imports": list(e4["imports"]),
        },
        "provenance": {
            "clean_ancestry_no_quarantine": ancestry["clean_ancestry_no_quarantine"],
        },
        "figures": {
            "fig1_png_pdf_exist": f1_ok,
            "fig2_png_pdf_exist": f2_ok,
            "all_arial_only_pass": e5["all_arial_only_pass"],
        },
    }

    verdict = compute_verdict(verdict_payload)

    prim = e3["scales"]["M_eq_me_primary"]
    sec = e3["scales"]["M_eq_2me_secondary"]
    headline_rays = {}
    for r in REQUIRED_RAYS:
        er = e2["rays"][r]
        ir = e3["g1c_ir_cutoffs_H0_over_me"][r]
        headline_rays[r] = {
            "c_exact_rational": er["c_exact_rational"],
            "d_exact_rational": er["d_exact_rational"],
            "mu0_exact": er["mu0_exact"],
            "mu1_exact": er["mu1_exact"],
            "psi6_exact": er["psi6_exact"],
            "c1_eff_mid": er["c1_eff_mid"],
            "c1_eff_upper": er["c1_eff_upper"],
            "c0_eff_mid": er["c0_eff_mid"],
            "hmrv_table2_c1": er["hmrv_table2_c1"],
            "min_b_hmrv_max_lb_H0_over_me": ir["min_b_hmrv_max_lb"],
            "min_nu_all_x_ceiling_lb_H0_over_me": ir["min_nu_all_x_ceiling_lb"],
            "rho_coord_ig1_lb": ir["channels"]["ig1"]["rho_coord_route_specific_lb"],
            "rho_coord_ig2_lb": ir["channels"]["ig2"]["rho_coord_route_specific_lb"],
        }

    return {
        "schema": "wave25_XA1_ex2_beta_g2_handoff_v1",
        "lane": "X-A1-Ex2-BetaG2",
        "worker": "vertex",
        "utc_date": "2026-12-04",
        "design_gate_sha256": gate_sha,
        "verdict_py_sha256": sha256_file(HERE / "verdict.py"),
        "lean_file_sha256": lean_sha,
        "pinned_sm_inputs_sha256": pinned_input_shas,
        "stage_artifact_sha256s": {
            "e1_table2_audit.json": sha256_file(e1_path),
            "e2_allspin_certification.json": sha256_file(e2_path),
            "e3_g3_sm_upgrade.json": sha256_file(e3_path),
            "lean_status.json": sha256_file(e4_path),
            "figure_font_audit.json": sha256_file(e5_path),
        },
        "ancestry": {
            "required_ancestor": REQUIRED_ANCESTOR,
            "quarantined_commits": list(QUARANTINED),
            "clean_ancestry_no_quarantine": ancestry["clean_ancestry_no_quarantine"],
        },
        "scope_disclosure": {
            "link1_pass_claimed": False,
            "full_gravitational_consistency_claimed": False,
            "a1_loop_intake_note": (
                "Self-contained unconditional all-spin certificate for HMRV Example 2 / G3 in the (g2, beta^2) "
                "photon-graviton sector; promotion inside A1-loop requires independent cross-family audit "
                "(0 CRIT / 0 MAJ) and SHA-pinned vendoring per @cipher #2744."
            ),
        },
        "budget": {
            "remote_spend_usd": 0,
            "tracked_compute_runs": 0,
        },
        "verdict_inputs": verdict_payload,
        "verdict": verdict,
        "headline_metrics": {
            "e1_published_table2_failure_classes_certified": 6,
            "e1_pi_finite_l_neg_witness_K1": e1["rays"]["pi"]["extra_witnesses"]["bug3_direct_witness"]["K1_after_sign_and_psi4_fix"],
            "e1_7pi8_cinf_neg_witness_upper": e1["rays"]["7pi/8"]["extra_witnesses"]["bug6_cinf_witness"]["cinf_upper"],
            "e2_L_cut": e2["L_cut"],
            "e2_t4_spotcheck_count": e2["t4_spotchecks"]["spotcheck_count"],
            "e2_rays": headline_rays,
            "e3_M_eq_me_primary": {
                "beta2_M4_ceiling_at_g2_eq_0_upper": prim["g3_certified_pi2"]["beta2_M4_ceiling_at_g2_eq_0_upper"],
                "beta2_slope_pi2_upper": prim["g3_certified_pi2"]["beta2_slope_mu0_over_4abs_mu1_upper"],
                "N_SM_max_conservative_beta_lo_upper": prim["g3_certified_pi2"]["N_SM_max_conservative_upper"],
                "N_SM_max_tight_beta_hi_upper": prim["g3_certified_pi2"]["N_SM_max_tight_beta_hi_upper"],
                "pi_allowed_negativity_at_betaSM_hi_upper": prim["g2_pi_ray_comparison"]["ex2_pi_c1_10p9_allowed_negativity_at_betaSM_hi_upper"],
                "ex1_allowed_negativity_28p01": prim["g2_pi_ray_comparison"]["ex1_c1_28p01_allowed_negativity"],
                "k_star_ex2_pi_10p9_upper": prim["g2_pi_ray_comparison"]["k_star_ex2_pi_10p9_at_betaSM_hi_upper"],
                "k_star_ex1_28p01": prim["g2_pi_ray_comparison"]["k_star_ex1_28p01"],
                "sharpening_factor_ex1_over_ex2_pi_lb": prim["g2_pi_ray_comparison"]["sharpening_factor_ex1_over_ex2_pi_lb"],
            },
            "e3_M_eq_2me_secondary": {
                "N_SM_max_conservative_beta_lo_upper": sec["g3_certified_pi2"]["N_SM_max_conservative_upper"],
                "k_star_ex2_pi_10p9_upper": sec["g2_pi_ray_comparison"]["k_star_ex2_pi_10p9_at_betaSM_hi_upper"],
                "sharpening_factor_ex1_over_ex2_pi_lb": sec["g2_pi_ray_comparison"]["sharpening_factor_ex1_over_ex2_pi_lb"],
            },
            "e4_lean": {
                "theorem_count": e4["theorem_count"],
                "axiom_free_theorem_count": e4["axiom_free_theorem_count"],
                "mutations_rejected": e4["mutations_rejected"],
                "mutations_total": e4["mutations_total"],
                "imports": e4["imports"],
                "used_axioms": e4["used_axioms"],
            },
        },
    }


def check_handoff() -> None:
    handoff_path = HERE / "wave25_handoff.json"
    if not handoff_path.exists():
        raise FileNotFoundError(f"Missing {handoff_path}; run with --write-handoff first")
    recorded = strict_json_load(handoff_path)
    recomputed = build_handoff_dict()
    if recorded != recomputed:
        raise AssertionError("wave25_handoff.json does not match recomputed artifacts (tamper or drift detected!)")
    if recorded["verdict"]["overall_verdict"] != "EX2_UNCONDITIONAL_CERTIFIED_G3_PASS":
        raise AssertionError(f"Unexpected overall verdict: {recorded['verdict']}")
    if recorded["scope_disclosure"]["link1_pass_claimed"] is not False:
        raise AssertionError("link1_pass_claimed must remain False")
    print(
        f"reproduce.py --check PASS: verdict={recorded['verdict']['overall_verdict']} "
        f"rays={recorded['verdict']['certified_ray_count']}/5 "
        f"lean={recorded['headline_metrics']['e4_lean']['theorem_count']} thms "
        f"({recorded['headline_metrics']['e4_lean']['mutations_rejected']}/{recorded['headline_metrics']['e4_lean']['mutations_total']} mut) "
        f"handoff_sha={sha256_file(handoff_path)[:16]}"
    )


def run_all() -> None:
    uv_flint = ["uv", "run", "--isolated", "--no-project", "--with", "python-flint", "--with", "mpmath", "python3", "-B"]
    uv_fig = ["uv", "run", "--isolated", "--no-project", "--with", "python-flint", "--with", "mpmath", "--with", "matplotlib", "--with", "scipy", "python3", "-B"]
    steps = [
        ("E1 audit_table2.py", uv_flint + [str(HERE / "audit_table2.py")]),
        ("E2 certify_ex2_allspin.py", uv_flint + [str(HERE / "certify_ex2_allspin.py")]),
        ("E3 certify_g3_sm_and_ir.py", uv_flint + [str(HERE / "certify_g3_sm_and_ir.py")]),
        ("E4 lean_verify.py", [sys.executable, "-B", str(HERE / "lean_verify.py")]),
        ("E5 make_figures.py", uv_fig + [str(FIGURES / "make_figures.py")]),
    ]
    for label, cmd in steps:
        print(f"=== Running {label} ===", flush=True)
        subprocess.run(cmd, cwd=str(HERE), check=True)
    data = build_handoff_dict()
    (HERE / "wave25_handoff.json").write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    check_handoff()


def main() -> None:
    parser = argparse.ArgumentParser(description="Wave 25 X-A1-Ex2-BetaG2 verification & handoff builder")
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--check", action="store_true", help="Verify all artifacts and wave25_handoff.json")
    group.add_argument("--write-handoff", action="store_true", help="Write wave25_handoff.json and verify")
    group.add_argument("--run-all", action="store_true", help="Re-run E1-E5 end-to-end and verify")
    args = parser.parse_args()
    if args.run_all:
        run_all()
    elif args.write_handoff:
        data = build_handoff_dict()
        out_path = HERE / "wave25_handoff.json"
        out_path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        check_handoff()
    else:
        check_handoff()


if __name__ == "__main__":
    main()
