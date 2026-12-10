"""Task-0 frozen tests for Wave 51 Track 11 (R5) fail-closed reducer and tamper resistance.

Covers:
  - All 4 Track-7 tamper vectors (T1..T4)
  - All 18 escalated tamper vectors from PR #99 (E01..E18), explicitly closing all 9 former survivors:
    E02, E03, E04, E09, E11, E12, E14, E15, E17 (both in-memory and on-disk ledger binding)
  - All new R5 scientific gates:
    * Rank-2 VL quark non-degeneracy (zero Q_perp, zero D_perp)
    * Full Phi_1 + Phi_2 washout, massive Q/D/Phi_2 thresholds, g*_rho in H, physical T_dec
    * Exact single-chirality c_hpsi kernels (D -> t_L 1/6400, Q -> t_R 7/38400)
    * LL QCD C_1 + V_cs^2 + C_4 charm FCNC recomputation
    * Accurate Bose & oscillation quadrature error caps
    * Physical G_22 kinematic closure (0 when omega_S <= m_H)
    * Domain-wall T_c consistency & T_form > T_ann (coherent + fragmented, convention + physical g*)
    * 2 <-> 2 T_frag sensitivity grid (24 variants + no-2to2 control + baryon survival)
  - Automated hygiene self-check (char-code constructed, zero literal forbidden fragments).
"""
from __future__ import annotations

from copy import deepcopy
from decimal import Decimal, localcontext
from fractions import Fraction as Q
import hashlib
from itertools import product
import json
from math import exp, expm1, log, pi, sqrt, tanh
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import verdict as vd
from verdict import (
    AMD_STATUS_MAP,
    C_QUARTIC_OMEGA,
    FULL,
    GATE,
    INVALID,
    OBSTRUCTED,
    PARTIAL,
    Y4K_WEIGHTS,
    _ibose_pure,
    _k1e_pure,
    _load_pinned_amd01_gate,
    _phase_gauge_tables,
    _recompute_charm_box_ll,
    _vll_qcd_factor,
    canonical_digest,
    canonical_payload_bytes,
    check_five_field_copositivity,
    reduce,
)


def _sync_spark_manifest(ev: dict) -> None:
    model_hash = ev["parameter_sha256"]
    boxes_raw = canonical_payload_bytes(
        {"parameter_sha256": model_hash, "2": ev["rge"]["grids"]["2"], "3": ev["rge"]["grids"]["3"]}
    )
    ctrl_raw = canonical_payload_bytes(ev["rge"]["controls"])
    ev["spark_manifest"]["parameter_sha256"] = model_hash
    ev["spark_manifest"]["files"]["spark_boxes.json"].update(
        sha256=hashlib.sha256(boxes_raw).hexdigest(),
        bytes=len(boxes_raw),
    )
    ev["spark_manifest"]["files"]["spark_controls.json"].update(
        sha256=hashlib.sha256(ctrl_raw).hexdigest(),
        bytes=len(ctrl_raw),
    )


def _dec(q: Q) -> str:
    with localcontext() as ctx:
        ctx.prec = 37
        return str(Decimal(q.numerator) / Decimal(q.denominator))


def _dec_nudge_ulp(text: str) -> str:
    with localcontext() as ctx:
        ctx.prec = 37
        return str(Decimal(text) * (Decimal(1) + Decimal(2) ** -52))


def _dim_factors(m: Q) -> dict[str, Q]:
    mp = Q(int(GATE["MP_GeV"]))
    low = m * m * mp * mp
    high = (m ** 4) * low
    return {
        "g_2": low, "f_2": low, "beta": m * m, "g_3": m ** 4,
        "c_R2F2": high, "c_4psi": low, "c_hpsi": high, "c_hh": low, "c_R2": Q(1),
    }


def _make_live_payload(
    scale: float,
    dimless_at_anchor: dict[str, Q],
    anchor: float,
    unit: str,
    extra_phys: dict[str, Q] | None = None,
) -> dict[str, str]:
    m = Q(str(scale))
    norm_a = _dim_factors(Q(str(anchor)))
    phys = {k: v / norm_a[k] for k, v in dimless_at_anchor.items()}
    if extra_phys:
        for k, v in extra_phys.items():
            phys[k] = phys.get(k, Q(0)) + v
    fac = _dim_factors(m)
    out = {k: _dec(v * fac[k] if unit == "dimensionless_M" else v) for k, v in phys.items()}
    mass_s = _dec(m)
    return out | {
        "M_s": mass_s,
        "M_KK": mass_s,
        "M_P_GeV": str(int(GATE["MP_GeV"])),
        "m_IR_over_M": "1/1000000",
        "units": unit,
    }


def _phase_coupling_names(flags: tuple[bool, int, int, bool, bool, bool]) -> list[str]:
    has_s, n_d, n_q, has_pq, has_p1, has_p2 = flags
    names = ["g1", "g2", "g3", "yt"]
    if n_q >= 2:
        names += ["yQ1", "yQ2"]
    names += ["d11"]
    if n_d >= 2:
        names += ["d12"]
    if n_q >= 2:
        names += ["d21", "d22"]
    if n_d >= 2:
        names += ["yD2"]
    names += ["ytau"]
    if has_pq and n_d >= 2:
        names += ["yPQ", "yPQd"]
    if has_p1:
        names += ["yu1_r", "yu1_i"]
    if has_p2:
        names += ["yu2_r", "yu2_i"]
    if has_p1:
        names += ["yn1_r", "yn1_i"]
    if has_p2:
        names += ["yn2_r", "yn2_i"]
    names += ["lH"]
    if has_s:
        names += ["lHS", "lS"]
    if has_pq:
        names += ["lPQ", "lHPQ"]
        if has_s:
            names += ["lSPQ"]
    if has_p1:
        names += ["lP1", "lHP1_3", "lHP1_4"]
        if has_s:
            names += ["lSP1"]
        if has_pq:
            names += ["lPQP1"]
    if has_p2:
        names += ["lP2", "lHP2_3", "lHP2_4"]
        if has_s:
            names += ["lSP2"]
        if has_pq:
            names += ["lPQP2"]
    if has_p1 and has_p2:
        names += [
            "lP12_3", "lP12_4", "lP12_5r", "lP12_5i",
            "lP12_6r", "lP12_6i", "lP12_7r", "lP12_7i",
            "lHP12_3r", "lHP12_3i", "lHP12_4r", "lHP12_4i",
        ]
        if has_s:
            names += ["lSP12_r", "lSP12_i"]
        if has_pq:
            names += ["lPQP12_r", "lPQP12_i"]
    # Relevant operators
    if has_s:
        names += ["mu3", "muHS"]
        if has_pq:
            names += ["muSPQ"]
        if has_p1:
            names += ["muSP1"]
        if has_p2:
            names += ["muSP2"]
        if has_p1 and has_p2:
            names += ["muSP12_r", "muSP12_i"]
    names += ["mH2"]
    if has_s:
        names += ["mS2"]
    if has_pq:
        names += ["mP2"]
    if has_p1:
        names += ["mP12"]
    if has_p2:
        names += ["mP22"]
    if has_p1 and has_p2:
        names += ["m12_r", "m12_i"]
    if has_s:
        names += ["tS"]
    return names


def _build_oracle_record(phase: str, flags: tuple[bool, int, int, bool, bool, bool]) -> dict:
    has_s, n_d, _n_q, has_pq, has_p1, has_p2 = flags
    names = _phase_coupling_names(flags)
    test_state = {}
    for i, nm in enumerate(names):
        if nm == "g1":
            test_state[nm] = 0.47
        elif nm == "g2":
            test_state[nm] = 0.61
        elif nm == "g3":
            test_state[nm] = 0.85
        elif nm == "yt":
            test_state[nm] = 0.82
        elif nm == "ytau":
            test_state[nm] = 0.015
        elif nm == "d11":
            test_state[nm] = 0.020
        elif nm == "lH":
            test_state[nm] = 0.11
        elif nm == "lS":
            test_state[nm] = 0.04
        elif nm == "lHS":
            test_state[nm] = 0.025
        else:
            test_state[nm] = 0.012 + 0.0017 * (i + 1)

    b1_tbl, b2_tbl = _phase_gauge_tables(flags)
    g = [test_state["g1"], test_state["g2"], test_state["g3"]]
    g2 = [v * v for v in g]
    y4k = [0.0, 0.0, 0.0]
    for yn, wts in Y4K_WEIGHTS.items():
        if yn in test_state:
            y2 = test_state[yn] ** 2
            for k in range(3):
                y4k[k] += float(wts[k]) * y2

    t_h = 3.0 * sum(
        test_state.get(yn, 0.0) ** 2 for yn in ("yt", "yQ1", "yQ2", "d11", "d12", "d21", "d22", "yD2")
    ) + test_state["ytau"] ** 2

    orc1 = [0.15 + 0.013 * i for i in range(len(names))]
    orc2 = [0.09 + 0.007 * i for i in range(len(names))]
    for k in range(3):
        orc1[k] = (g[k] ** 3) * b1_tbl[k]
        orc2[k] = (g[k] ** 3) * (b2_tbl[k][0] * g2[0] + b2_tbl[k][1] * g2[1] + b2_tbl[k][2] * g2[2] - y4k[k])

    idx_of = {nm: i for i, nm in enumerate(names)}
    ytau_v = test_state["ytau"]
    orc1[idx_of["ytau"]] = ytau_v * (1.5 * ytau_v ** 2 + t_h - 2.25 * g2[0] - 2.25 * g2[1])
    if n_d >= 2:
        yd2_v = test_state["yD2"]
        orc1[idx_of["yD2"]] = yd2_v * (1.5 * yd2_v ** 2 + t_h - 0.25 * g2[0] - 2.25 * g2[1] - 8.0 * g2[2])
    if has_s:
        b1_ls = 18.0 * test_state["lS"] ** 2 + 2.0 * test_state["lHS"] ** 2
        if has_pq:
            b1_ls += test_state["lSPQ"] ** 2
        if has_p1:
            b1_ls += 2.0 * test_state["lSP1"] ** 2
        if has_p2:
            b1_ls += 2.0 * test_state["lSP2"] ** 2
        if has_p1 and has_p2:
            b1_ls += 4.0 * (test_state["lSP12_r"] ** 2 + test_state["lSP12_i"] ** 2)
        orc1[idx_of["lS"]] = b1_ls
    if phase == "SM":
        gps = 0.6 * g2[0]
        lh = test_state["lH"]
        orc1[idx_of["lH"]] = (
            24.0 * lh * lh + 4.0 * lh * t_h
            - 6.0 * (test_state["yt"] ** 4 + test_state["d11"] ** 4) - 2.0 * (ytau_v ** 4)
            - 3.0 * lh * (3.0 * g2[1] + gps)
            + 0.375 * (2.0 * g2[1] * g2[1] + (g2[1] + gps) ** 2)
        )

    eng1 = [v + (1.0e-14 if i == 0 else 0.0) for i, v in enumerate(orc1)]
    eng2 = [v - (1.2e-14 if i == 0 else 0.0) for i, v in enumerate(orc2)]
    return {
        "active_coupling_names": names,
        "test_state": test_state,
        "engine_beta_1loop": eng1,
        "oracle_beta_1loop": orc1,
        "engine_beta_2loop": eng2,
        "oracle_beta_2loop": orc2,
        "closure_s1": 2.0e-15,
        "closure_s2": 3.0e-15,
        "reported_max_err": max(
            max(abs(a - b) for a, b in zip(eng1, orc1, strict=True)),
            max(abs(a - b) for a, b in zip(eng2, orc2, strict=True)),
            2.0e-15,
            3.0e-15,
        ),
    }


def _make_regime_record(
    t_reh: float,
    g_rho: float,
    g_s: float,
    m_s: float,
    m_phi1: float,
    ls: float,
    lhs: float,
    m0_sq: float,
    *,
    n_eq: float,
    t_max: float,
    g_pre: float,
    g_ld_coh: float,
    g_bulk: float,
    gamma_h_over_t: float = 0.030,
) -> dict:
    rho_r = (pi * pi / 30.0) * g_rho * (t_reh ** 4)
    rho_s = rho_r
    h_eq = sqrt((rho_s + rho_r) / (3.0 * GATE["MP_GeV"] ** 2))
    m_h = 0.42 * t_reh
    gamma_h = gamma_h_over_t * t_reh

    therm_s = ls / 4.0 + lhs / 6.0
    mt2 = therm_s * t_reh * t_reh
    if mt2 >= m0_sq:
        mu2 = mt2 - m0_sq
        a2 = 4.0 * rho_s / (sqrt(mu2 * mu2 + 4.0 * ls * rho_s) + mu2)
        s0 = sqrt(max(a2, 0.0))
        qfrac = 0.25 * ls * a2 * a2 / rho_s
        w_s = qfrac / 3.0
        omega_s = sqrt(mu2 + C_QUARTIC_OMEGA * C_QUARTIC_OMEGA * ls * a2)
        g_ld_brk = 0.0
    else:
        m_neg2 = m0_sq - mt2
        v_bar = m_neg2 * m_neg2 / (4.0 * ls)
        arg = (rho_s / v_bar - 1.0) / 0.05
        bw = 0.5 * (1.0 - tanh(max(-30.0, min(30.0, arg))))
        m_b = sqrt(2.0 * m_neg2)
        v_t = sqrt(m_neg2 / ls)
        aq = sqrt(max(0.0, (m_neg2 + sqrt(m_neg2 * m_neg2 + 4.0 * ls * max(0.0, rho_s - v_bar))) / ls))
        ab = sqrt(2.0 * rho_s) / m_b
        s0 = (1.0 - bw) * aq + bw * ab
        w_s = (1.0 - bw) / 3.0
        omega_s = (1.0 - bw) * C_QUARTIC_OMEGA * sqrt(ls) * aq + bw * m_b
        kap = bw * lhs * v_t
        if bw > 1e-6 and m_b > 0.0:
            xw = m_b / t_reh
            bf = -expm1(-xw) / m_b if xw > 1e-6 else 1.0 / t_reh
            g_ld_brk = (
                bw * (kap * kap / (pi * pi)) * bf * t_reh * _ibose_pure(m_h / t_reh)
                * gamma_h / (m_b * m_b + 4.0 * gamma_h * gamma_h)
            )
        else:
            g_ld_brk = 0.0

    # Physical G_22 kinematic closure
    if omega_s > m_h:
        g22 = (lhs * lhs / (64.0 * pi ** 3)) * t_reh * sqrt(1.0 - (m_h / omega_s) ** 2)
    else:
        g22 = 0.0

    gtot = g_pre + g_ld_coh + g_ld_brk + g_bulk + g22
    return {
        "T_reh_GeV": t_reh,
        "T_max_GeV": t_max,
        "N_eq_efolds": n_eq,
        "z_reheat": m_phi1 / t_reh,
        "rho_S_eq_GeV4": rho_s,
        "rho_R_eq_GeV4": rho_r,
        "H_eq_GeV": h_eq,
        "gstar_rho_at_Treh": g_rho,
        "gstar_s_at_Treh": g_s,
        "S0_at_Treh_GeV": s0,
        "omega_S_at_Treh_GeV": omega_s,
        "w_S_at_Treh": w_s,
        "m_H_thermal_at_Treh_GeV": m_h,
        "gamma_H_thermal_at_Treh_GeV": gamma_h,
        "two_mH_over_MS_at_Treh": 2.0 * m_h / m_s,
        "on_shell_1to2_blocked_at_Treh": True,
        "G_12_eq_GeV": 0.0,
        "G_pre_eq_GeV": g_pre,
        "G_LD_coherent_eq_GeV": g_ld_coh,
        "G_LD_broken_eq_GeV": g_ld_brk,
        "G_bulk_eq_GeV": g_bulk,
        "G_22_eq_GeV": g22,
        "Gamma_total_eq_GeV": gtot,
    }


def _solve_tdec(phi1: dict, gr_dec: float) -> float:
    """Bisection root for Gamma_nuR(T_dec) == H(T_dec) matching verdict.py."""
    lo, hi = log(1e5), log(float(phi1["m1"]))

    def f(lt: float) -> float:
        t = exp(lt)
        n_eq = (t ** 3) / (pi * pi)
        tot = 0.0
        for mass, ynu, yu in (
            (float(phi1["m1"]), float(phi1["y_nu1"]), float(phi1["y_u1"])),
            (float(phi1["m2"]), float(phi1["y_nu2"]), float(phi1["y_u2"])),
        ):
            g_nu = ynu * yu / (mass * mass)
            g_nn = ynu * ynu / (mass * mass)
            gam_c = (15.0 * g_nu * g_nu + 5.0 * g_nn * g_nn) * (t ** 8) / (pi ** 5)
            z = mass / t
            gamma_nu = ynu * ynu * mass / (16.0 * pi)
            id_term = (z * z * _k1e_pure(z) * exp(-z) * gamma_nu) if z < 600.0 else 0.0
            tot += gam_c / n_eq + id_term
        hub = sqrt(pi * pi * (gr_dec + 5.25) / 90.0) * (t * t) / float(GATE["MP_GeV"])
        return log(tot / hub)

    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0.0:
            hi = mid
        else:
            lo = mid
    return exp(0.5 * (lo + hi))


@pytest.fixture
def evidence():
    gate_mod, bounds = _load_pinned_amd01_gate()

    params = {
        "model": "C1a-N1",
        "schema": 3,
        "PQ_charges": {"P": 1, "D1L": 1, "D1R": 0},
        "f_a": 190160000000.0,
        "lambda_PQ": 0.1,
        "M_S": 1.0e8,
        "lambda_S": 5.0e-7,
        "delta_lambda_H_reference": 0.05,
        "mu_3": 1.0e-4,
        "mu_HS": 1.0e-4,
        "r_QD": 12.0,
        "y_mix": 1.0e-7,
        "vl_texture": "rank2_Q1tR_Q2cR_D1qL3_D2qL1",
        "M_Phi1": 2.0e8,
        "M_Phi2": 8.0e8,
        "y_nu_Phi": [1.5e-4, 0.020],
        "y_u_Phi": [4.5e-4, 0.50],
        "lambda_Phi_init": [0.05, 0.08],
        "cp_phase_sin_delta_seed": 0.63515,
        "xi_H": 1.0,
        "xi_S": 34.3,
        "V_cb_CKM": 0.041,
        "SMG": 3.29e15,
    }
    fingerprint = canonical_digest(params)

    anchors = GATE["Lambda_sp_anchors"]
    sp_w48 = anchors["W48"] * sqrt(anchors["base_W"] / GATE["W"])
    sp_cinf = anchors["W49_CINF"] * sqrt(anchors["base_W"] / GATE["W"])
    m_s = params["M_S"]
    m_d = 2.30237e8
    m_q = 12.0 * m_d
    m_pq = sqrt(2.0 * params["lambda_PQ"]) * params["f_a"]
    m_phi1 = params["M_Phi1"]
    m_phi2 = params["M_Phi2"]
    m_u = 1.67887e16
    ls = params["lambda_S"]
    lhs = sqrt(4.0 * ls * params["delta_lambda_H_reference"])
    v_true = (-params["mu_3"] / 2.0 - sqrt((params["mu_3"] / 2.0) ** 2 + 8.0 * ls * m_s ** 2)) / (4.0 * ls)
    m0_sq = ls * v_true * v_true + 0.5 * params["mu_3"] * v_true
    tc_exact = sqrt(m0_sq / (ls / 4.0 + lhs / 6.0))
    kap_h = lhs * v_true + params["mu_HS"]
    gamma_vac = kap_h ** 2 / (8.0 * pi * m_s)

    phi1_state = {
        "scale_GeV": m_phi1,
        "m1": m_phi1,
        "m2": m_phi2,
        "g1": 0.49,
        "g2": 0.59,
        "g3": 0.72,
        "gY": sqrt(3.0 / 5.0) * 0.49,
        "y_nu1": 1.5e-4,
        "y_u1": 4.5e-4,
        "y_nu2": 0.020,
        "y_u2": 0.50,
        "lH": 0.04,
        "lP1": 0.05,
        "lP2": 0.08,
    }
    phi1_sha = canonical_digest(phi1_state)

    beta_orders = {key: 2 for key in GATE["required_two_loop_sectors"]}
    oracle_vecs = {
        ph: _build_oracle_record(ph, tuple(GATE["phase_field_flags"][ph]))
        for ph in GATE["required_oracle_phases"]
    }
    cov_manifest = {
        "beta_orders": beta_orders,
        "state_count": 69,
        "dim4_count": 54,
        "quartic_count": 32,
        "oracle_phases_checked": list(GATE["required_oracle_phases"]),
        "oracle_phase_vectors": oracle_vecs,
        "oracle_max_err": max(v["reported_max_err"] for v in oracle_vecs.values()),
    }
    cov_sha = canonical_digest(cov_manifest)

    portals_safe = {
        "H_S": 3.16e-4,
        "H_PQ": -1.6e-9,
        "S_PQ": 0.0,
        "H_Phi1": 1.0e-3,
        "S_Phi1": 1.0e-6,
        "PQ_Phi1": -1.5e-9,
        "H_Phi2": 1.0e-3,
        "S_Phi2": 1.0e-6,
        "PQ_Phi2": -1.5e-9,
        "Phi1_Phi2": 1.0e-3,
    }
    diag_safe = [0.0144, 5.0e-7, 0.1, 0.05, 0.0789]
    cert = check_five_field_copositivity(diag_safe, portals_safe)

    def _row(offsets):
        return dict(
            offsets=list(offsets),
            M_U=m_u,
            M_D=m_d,
            M_Q=m_q,
            min_lambda_H=diag_safe[0],
            min_lambda_S=diag_safe[1],
            min_lambda_PQ=diag_safe[2],
            min_lambda_Phi1=diag_safe[3],
            min_lambda_Phi2=diag_safe[4],
            min_portals_10=deepcopy(portals_safe),
            worst_knot_diagonal_5=list(diag_safe),
            worst_knot_portals_10=deepcopy(portals_safe),
            min_copositivity_margin=cert["copositivity_margin"],
            min_gershgorin_ratio=cert["gershgorin_ratio"],
            min_sylvester_minor=cert["min_sylvester_minor"],
            min_unit_sphere_V4_lower_bound=cert["unit_sphere_V4_lower_bound"],
            min_unit_sphere_V4_upper_bound=cert["unit_sphere_V4_upper_bound"],
            max_alpha=0.05,
            max_yukawa_squared=0.88,
            max_abs_lambda=0.13,
            inverse_alpha_residual=1e-13,
        )

    deg_mu_central = 7.1553e15
    deg_cube = [
        dict(offsets=list(o), M_U=deg_mu_central, M_D=1.06e10, M_Q=1.06e10, r_QD=1.0)
        for o in product((-3, 0, 3), repeat=3)
    ]
    deg_summary = {
        "central_M_U_GeV": deg_mu_central,
        "min_M_U_GeV": deg_mu_central,
        "max_M_U_GeV": deg_mu_central,
        "pass_count": 0,
    }

    # Exact rank-2 VL decay + recomputed LL QCD charm FCNC
    hbar = float(GATE["charm_fcnc_constants"]["hbar_GeV_s"])
    ymix = params["y_mix"]
    gam_d = ymix * ymix * m_d / (16.0 * pi)
    gam_q = ymix * ymix * m_q / (32.0 * pi)
    tau_d = hbar / gam_d
    tau_q = hbar / gam_q

    ch1 = _recompute_charm_box_ll(params["y_u_Phi"][0], m_phi1)
    ch2 = _recompute_charm_box_ll(params["y_u_Phi"][1], m_phi2)
    vus, vcs = float(GATE["charm_fcnc_constants"]["V_us"]), float(GATE["charm_fcnc_constants"]["V_cs"])
    c_mix_hi = 2.0 * (params["y_u_Phi"][0] * params["y_u_Phi"][1] * vus * vcs) ** 2 / (
        128.0 * pi * pi * (m_phi2 ** 2 - m_phi1 ** 2)
    ) * log((m_phi2 ** 2) / (m_phi1 ** 2))
    eta_mix = _vll_qcd_factor(sqrt(m_phi1 * m_phi2), 3.0, float(GATE["charm_fcnc_constants"]["m_t_2sigma"]))
    c_mix_r = (c_mix_hi * eta_mix) / ch1["C1_at_3GeV_GeV_m2"] * ch1["ratio_vs_x12"]
    tot_x12 = ch1["ratio_vs_x12"] + ch2["ratio_vs_x12"] + c_mix_r
    tot_c4 = ch1["ratio_vs_C4_bound"] + ch2["ratio_vs_C4_bound"] + (c_mix_hi * eta_mix) / float(GATE["charm_fcnc_constants"]["C4_bound_GeV_m2"])

    rge = {
        key: GATE[key]
        for key in ("W", "gstar_UV", "supertrace_UV", "fa_GeV", "PQ", "E_over_N", "N_DW")
    }
    rge.update(
        Lambda_sp_W48=sp_w48,
        Lambda_sp_Cinf=sp_cinf,
        M_S=m_s,
        M_D=m_d,
        M_Q=m_q,
        M_PQ_radial=m_pq,
        M_Phi1=m_phi1,
        M_Phi2=m_phi2,
        M_U=m_u,
        degenerate_rQD1_central_M_U_GeV=deg_mu_central,
        additional_colored_multiplets=0,
        phi_quark_yukawa_flavor="charm_gen2",
        phi1_state=phi1_state,
        phi1_state_sha256=phi1_sha,
        two_loop_coverage_manifest=cov_manifest,
        two_loop_coverage_sha256=cov_sha,
        beta_orders=beta_orders,
        backward_sm_mz_extension={
            "scale_min_GeV": 91.1876,
            "scale_max_GeV": 173.34,
            "knots": 32,
            "min_lambda_H_MZ_to_mt": 0.126,
        },
        generated_portal={
            "beta_lambda_HPQ_fermion_det": -1.7e-21,
            "expected_minus_12_ypq2_yd12_over_16pi2": -1.7e-21,
        },
        finite_threshold_matching={
            "delta_lambda_H_tree": 0.05,
            "delta_lambda_H_1loop": 1.0e-4,
            "delta_mH2_1loop": 6.3e12,
            "delta_mS2_1loop": -2.5e13,
            "delta_tS_1loop": -9.5e18,
        },
        grids={
            str(n): [_row(o) for o in product(range(-n, n + 1), repeat=3)]
            for n in (2, 3)
        },
        controls={
            "parameter_sha256": fingerprint,
            "degenerate_rQD1_cube": deg_cube,
            "degenerate_rQD1_summary": deg_summary,
        },
        decay=dict(
            y_mix=ymix,
            y_lo=0.2596,
            y_hi=0.259602,
            margin_lo=1e-6,
            margin_hi=-1e-6,
            q_yukawa_rank=2,
            d_yukawa_rank=2,
            n_stable_Q=0,
            n_stable_D=0,
            q_singular_values=[ymix, ymix],
            d_singular_values=[ymix, ymix],
            q_width_matrix_eigenvalues_GeV=[gam_q, gam_q],
            d_width_matrix_eigenvalues_GeV=[gam_d, gam_d],
            q_width_min_eigenvalue_GeV=gam_q,
            d_width_min_eigenvalue_GeV=gam_d,
            tau_D_s=tau_d,
            tau_Q_s=tau_q,
            tau_max_s=max(tau_d, tau_q),
            fcnc_ratio=2.9e-24,
            charm_phi1_fcnc_ratio=ch1["ratio_vs_x12"],
            charm_phi2_fcnc_ratio=ch2["ratio_vs_x12"],
            charm_total_fcnc_ratio=tot_x12,
            charm_C4_bound_ratio=tot_c4,
            charm_phi12_fcnc_details={
                "charm_phi1_fcnc_ratio": ch1["ratio_vs_x12"],
                "charm_phi2_fcnc_ratio": ch2["ratio_vs_x12"],
                "charm_total_fcnc_ratio": tot_x12,
                "charm_C4_bound_ratio": tot_c4,
                "includes_V_cs_squared": True,
                "includes_LL_QCD_running": True,
                "phi1": ch1,
                "phi2": ch2,
            },
        ),
    )

    t_coh = 1.6226e12
    t_frag = 6.1274e8
    g_rho_coh, g_s_coh = 180.75, 180.75
    g_rho_frag, g_s_frag = 144.4, 144.4
    h_coh = sqrt((2.0 * (pi * pi / 30.0) * g_rho_coh * t_coh ** 4) / (3.0 * GATE["MP_GeV"] ** 2))
    t_reh_vac = sqrt(gamma_vac * GATE["MP_GeV"] / sqrt(pi * pi * g_rho_coh / 90.0))

    regimes = {
        "coupled_oscillating_condensate": _make_regime_record(
            t_coh, g_rho_coh, g_s_coh, m_s, m_phi1, ls, lhs, m0_sq,
            n_eq=5.52, t_max=4.59e13, g_pre=0.003 * h_coh, g_ld_coh=3.5 * h_coh, g_bulk=90.0,
        ),
        "perturbative_coherent_only": _make_regime_record(
            2.76e10, 180.4, 180.4, m_s, m_phi1, ls, lhs, m0_sq,
            n_eq=9.54, t_max=9.06e11, g_pre=0.0, g_ld_coh=4.26e5, g_bulk=1.0,
        ),
        "coherent_cutoff_N2": _make_regime_record(
            6.129e8, g_rho_frag, g_s_frag, m_s, m_phi1, ls, lhs, m0_sq,
            n_eq=13.45, t_max=4.83e13, g_pre=0.0, g_ld_coh=0.0, g_bulk=0.0,
        ),
        "coherent_cutoff_N4": _make_regime_record(
            6.174e8, g_rho_frag, g_s_frag, m_s, m_phi1, ls, lhs, m0_sq,
            n_eq=13.44, t_max=4.83e13, g_pre=0.0, g_ld_coh=0.0, g_bulk=0.0,
        ),
        "incoherent_fragmented": _make_regime_record(
            t_frag, g_rho_frag, g_s_frag, m_s, m_phi1, ls, lhs, m0_sq,
            n_eq=13.45, t_max=9.72e11, g_pre=0.0, g_ld_coh=0.0, g_bulk=0.0,
        ),
        "half_gamma_H": _make_regime_record(
            1.023e12, g_rho_coh, g_s_coh, m_s, m_phi1, ls, lhs, m0_sq,
            n_eq=5.98, t_max=4.59e13, g_pre=1e3, g_ld_coh=7.92e6, g_bulk=40.0, gamma_h_over_t=0.015,
        ),
        "double_gamma_H": _make_regime_record(
            2.541e12, g_rho_coh, g_s_coh, m_s, m_phi1, ls, lhs, m0_sq,
            n_eq=5.07, t_max=4.59e13, g_pre=1e4, g_ld_coh=6.43e7, g_bulk=200.0, gamma_h_over_t=0.060,
        ),
        "half_coherent_prefactor": _make_regime_record(
            1.014e12, g_rho_coh, g_s_coh, m_s, m_phi1, ls, lhs, m0_sq,
            n_eq=5.99, t_max=4.59e13, g_pre=1e3, g_ld_coh=7.53e6, g_bulk=40.0,
        ),
        "detailed_balance_omega_eff": _make_regime_record(
            1.478e12, g_rho_coh, g_s_coh, m_s, m_phi1, ls, lhs, m0_sq,
            n_eq=5.61, t_max=4.59e13, g_pre=5e3, g_ld_coh=2.10e7, g_bulk=80.0,
        ),
    }
    prim = regimes["coupled_oscillating_condensate"]
    sg = GATE["tfrag_stress_grid"]
    stress_rows = [
        {
            "rate_normalization": float(norm),
            "phase_space": ps,
            "statistics": stat,
            "solved": True,
            "T_frag_GeV": t_frag * (1.0 + 0.001 * norm),
            "T_over_MPhi1": t_frag * (1.0 + 0.001 * norm) / m_phi1,
        }
        for norm in sg["rate_normalization_2to2"]
        for ps in sg["phase_space_2to2"]
        for stat in sg["statistics_2to2"]
    ]
    vac_cut = GATE["MP_GeV"] / params["xi_S"]
    cosmology = dict(
        axion=dict(
            angle_min=0,
            angle_max=GATE["perturbative_limit"] / 4.0,
            Omega_h2=0.120,
            H_star_over_2pi_GeV=2.34e12,
            scan=[dict(fa_GeV=fa, Omega_h2=0.12) for fa in (1e11, 1.9016e11, 2.5e11)],
        ),
        wall=dict(
            T_c_unbiased=tc_exact,
            Delta_V=3.3e28,
            T_ann=1.052e8,
            T_dom=2.061e5,
            T_ann_over_T_dom=1.052e8 / 2.061e5,
            T_reh=t_coh,
            tau_S=1.65e-30,
            pta_ratio_max=2.27e-30,
            cmb_ratio=6.7e-16,
            physical_gstar={
                "T_ann_GeV": 1.045e8,
                "T_dom_GeV": 2.125e5,
                "T_ann_over_T_dom": 1.045e8 / 2.125e5,
            },
            histories={
                "coherent": {"T_form_GeV": tc_exact, "forms_before_annihilation": True},
                "fragmented": {"T_form_GeV": 5.10e8, "forms_before_annihilation": True},
            },
        ),
        reheating=dict(
            method="coupled_finite_T_all_regimes_unconditional_g22_closed",
            g22_kinematic_closure_enforced=True,
            T_reh_GeV=prim["T_reh_GeV"],
            T_max_GeV=prim["T_max_GeV"],
            T_c_Z2_GeV=tc_exact,
            T_unblock_1to2_GeV=1.17e8,
            T_reh_naive_vacuum_1to2_GeV=t_reh_vac,
            m_H_thermal_at_Treh_GeV=prim["m_H_thermal_at_Treh_GeV"],
            two_mH_over_MS_at_Treh=prim["two_mH_over_MS_at_Treh"],
            on_shell_1to2_blocked_at_Treh=prim["on_shell_1to2_blocked_at_Treh"],
            on_shell_1to2_rate_at_Treh_GeV=prim["G_12_eq_GeV"],
            landau_damping_rate_at_Treh_GeV=prim["G_LD_coherent_eq_GeV"] + prim["G_LD_broken_eq_GeV"] + prim["G_bulk_eq_GeV"],
            preheating_rate_at_Treh_GeV=prim["G_pre_eq_GeV"],
            scattering_2to2_rate_at_Treh_GeV=prim["G_22_eq_GeV"],
            Gamma_total_eq_GeV=prim["Gamma_total_eq_GeV"],
            H_at_Treh_GeV=prim["H_eq_GeV"],
            rho_R_eq_GeV4=prim["rho_R_eq_GeV4"],
            rho_S_eq_GeV4=prim["rho_S_eq_GeV4"],
            gstar_rho_at_Treh=prim["gstar_rho_at_Treh"],
            gstar_s_at_Treh=prim["gstar_s_at_Treh"],
            regimes=regimes,
            quadrature_verification={
                "bose_max_rel_err": 1.5e-10,
                "osc_max_rel_err": 2.0e-12,
                "bose_grid_points": 900,
                "osc_jacobi_nodes": 40,
            },
            tfrag_2to2_sensitivity={
                "rows": stress_rows,
                "no_2to2_control": {"solved": True, "T_frag_GeV": t_frag * 0.997, "T_over_MPhi1": t_frag * 0.997 / m_phi1},
                "baryon_survival_max_eta_B_rel_shift": 1.0e-12,
            },
            M_S_scan=[
                {"M_S_GeV": ms_v, "min_lambda_H_3sigma": (0.01 if ms_v < 3.31e8 else -0.002)}
                for ms_v in (1e7, 5e7, 1e8, 2e8, 5e8, 1e9)
            ],
        ),
        inflation=dict(
            N_star=55,
            ns=0.9649,
            r=0.00357,
            As=2.078e-9,
            beta_iso=2.8e-29,
            s_star_MP=1.486,
            Lambda_uni_vac_GeV=vac_cut,
            Lambda_uni_bg_GeV=1.27e20,
            mu_3_at_pivot_GeV=1.0e-4,
            mu_HS_at_pivot_GeV=1.05e-4,
        ),
    )

    sin_can = 0.63515
    z_coh = m_phi1 / t_coh
    z_frag = m_phi1 / t_frag
    sol_ce = dict(eta_B=6.120001e-10, Delta_N_eff=0.04540)
    sol_cm = dict(eta_B=6.120001e-10, Delta_N_eff=0.04540)
    sol_fe = dict(eta_B=6.120002e-10, Delta_N_eff=0.04540)
    sol_fm = dict(eta_B=6.119999e-10, Delta_N_eff=0.04540)
    gr_dec, gs_dec = 107.94, 107.94
    t_dec = _solve_tdec(phi1_state, gr_dec)
    gs_nu = float(GATE["gstar_s_nu_dec"])
    gs_sm = float(GATE["gstar_s_sm_axion"])

    kinetics = dict(
        phi1_state=deepcopy(phi1_state),
        phi1_state_sha256=phi1_sha,
        phi2_washout_included=True,
        vl_massive_thresholds_included=True,
        gstar_rho_used_in_H=True,
        annihilation_table_max_rel_err=2.0e-9,
        canonical_sin_delta=sin_can,
        gstar_rho_coh=g_rho_coh,
        gstar_s_coh=g_s_coh,
        gstar_rho_frag=g_rho_frag,
        gstar_s_frag=g_s_frag,
        T_dec_nuR_GeV=t_dec,
        gstar_rho_at_T_dec=gr_dec,
        gstar_s_at_T_dec=gs_dec,
        phi1_gauge_relaxation_over_H_rad_coh=160.0,
        phi1_gauge_relaxation_over_H_total_coh=160.0 / sqrt(2.0),
        phi1_gauge_relaxation_over_H_rad_frag=1.5e5,
        phi1_gauge_relaxation_over_H_total_frag=1.5e5 / sqrt(2.0),
        Delta_N_eff_1gen_frag=0.04540,
        Delta_N_eff_3gen_distributed_frag=0.13610,
        Delta_N_eff_3gen_full_FD_coh=3.0 * (gs_nu / g_s_coh) ** (4.0 / 3.0),
        Delta_N_eff_3gen_full_FD_frag=3.0 * (gs_nu / g_s_frag) ** (4.0 / 3.0),
        Delta_N_eff_3gen_full_FD_Tdec=3.0 * (gs_nu / gs_dec) ** (4.0 / 3.0),
        Delta_N_eff_3gen_full_FD_SM_axion=3.0 * (gs_nu / gs_sm) ** (4.0 / 3.0),
        coherent_equilibrium_Phi1=dict(
            Radau=deepcopy(sol_ce), LSODA=deepcopy(sol_ce),
            z_initial=z_coh, initial_doublet_fraction=1.0, sin_delta=sin_can,
        ),
        coherent_empty_Phi1=dict(
            Radau=deepcopy(sol_cm), LSODA=deepcopy(sol_cm),
            z_initial=z_coh, initial_doublet_fraction=0.0, sin_delta=sin_can,
        ),
        fragmented_equilibrium_Phi1=dict(
            Radau=deepcopy(sol_fe), LSODA=deepcopy(sol_fe),
            z_initial=z_frag, initial_doublet_fraction=1.0, sin_delta=sin_can,
        ),
        fragmented_empty_Phi1=dict(
            Radau=deepcopy(sol_fm), LSODA=deepcopy(sol_fm),
            z_initial=z_frag, initial_doublet_fraction=0.0, sin_delta=sin_can,
        ),
        symmetry="Z3_lep",
        majorana_operator_charge_mod3=2,
        m_beta_beta=0,
    )

    masses = {"S": m_s, "D": m_d, "Q": m_q, "PQ_radial": m_pq, "Phi1": m_phi1, "Phi2": m_phi2}
    mp_val = float(GATE["MP_GeV"])
    k_sl = float(Q(GATE["c_hpsi_exact_kernels_1x"]["heavy_scalar_PL"]))
    k_sr = float(Q(GATE["c_hpsi_exact_kernels_1x"]["heavy_scalar_PR"]))
    k_vl = float(Q(GATE["c_hpsi_exact_kernels_1x"]["heavy_vl_PL"]))
    k_vr = float(Q(GATE["c_hpsi_exact_kernels_1x"]["heavy_vl_PR"]))

    matching = {}
    for ch in GATE["wilson_channels"]:
        terms = []
        for f in GATE["heavy_fields"]:
            mf = masses[f]
            if ch == "c_hpsi":
                denom = (pi * pi) * (mf ** 6) * (mp_val * mp_val)
                if f == "S":
                    lk, rk, y2l, y2r = k_sl, k_sr, 1.0e-18, 1.0e-18
                elif f == "D":
                    lk, rk, y2l, y2r = k_vl, 0.0, ymix * ymix, 0.0
                elif f == "Q":
                    lk, rk, y2l, y2r = 0.0, k_vr, 0.0, 2.0 * ymix * ymix
                else:
                    lk, rk, y2l, y2r = 0.0, 0.0, 0.0, 0.0
                lsh = y2l * lk / denom
                rsh = y2r * rk / denom
                sh = lsh + rsh
                terms.append(dict(
                    field=f, mass_GeV=mf, shift=sh,
                    L_kernel=lk, R_kernel=rk, y2_L=y2l, y2_R=y2r,
                    L_shift=lsh, R_shift=rsh, unaveraged_2x_shift=2.0 * sh,
                ))
            else:
                if ch in ("g_2", "c_4psi") and f == "Phi1":
                    sh = 1.0e-38
                elif ch == "c_R2F2" and f == "Phi1":
                    sh = 1.0e-94
                elif f == "S" and ch == "g_3":
                    sh = 1.0e-59
                elif f == "Phi1" and ch in ("f_2", "beta"):
                    sh = 1.0e-40 if ch == "f_2" else -1.0e-22
                else:
                    sh = 0.0
                terms.append(dict(field=f, mass_GeV=mf, shift=sh))
        tot_sh = sum(t["shift"] for t in terms)
        rec = dict(
            shift=tot_sh,
            unit=GATE["wilson_physical_units"][ch],
            source="test fixture first-principles exact chirality derivation",
            mass_terms=terms,
        )
        if ch in ("c_R2F2", "c_hpsi"):
            rec["unaveraged_2x_shift"] = 2.0 * tot_sh
        matching[ch] = rec

    rung_scales = {
        "sub_S": 0.5 * m_s,
        "S": m_s,
        "Phi1": m_phi1,
        "2D": m_d,
        "Phi2": m_phi2,
        "2Q": m_q,
        "PQ_radial": m_pq,
        "SMG": float(params["SMG"]),
        "MU": m_u,
    }
    base_dimless = {
        "g_2": Q(12), "f_2": Q(0), "beta": Q(0), "g_3": Q(0),
        "c_R2F2": Q(0), "c_4psi": Q(1), "c_hpsi": Q(0), "c_hh": Q(0), "c_R2": Q(0),
    }

    def _build_scores(mult_mixed: int) -> list[dict]:
        rows = []
        for r, b, u in product(GATE["rungs"], GATE["wilson_bases"], GATE["units"]):
            sc = rung_scales[r]
            anchor = sc if r in ("SMG", "MU") else m_u
            integ = [{"field": f, "mass_GeV": mv} for f, mv in masses.items() if mv > sc * (1.0 + 1e-12)]
            extra: dict[str, Q] = {}
            for ch in GATE["wilson_channels"]:
                delta = sum(t["shift"] for t in matching[ch]["mass_terms"] if t["mass_GeV"] > sc * (1.0 + 1e-12))
                if delta != 0.0:
                    fac_m = mult_mixed if ch in ("c_R2F2", "c_hpsi") else 1
                    extra[ch] = Q(repr(fac_m * delta))
            pl = _make_live_payload(sc, base_dimless, anchor, u, extra_phys=extra)
            res = gate_mod.evaluate_uv_vacuum(pl, bounds=bounds)
            rows.append(dict(
                rung=r,
                scale_GeV=sc,
                baseline=b,
                unit=u,
                status=AMD_STATUS_MAP[res["status"]],
                native_status=res["status"],
                coupled_margin=res["min_coupled_margin"],
                single_channel_margin=res["min_single_channel_margin"],
                coefficient_payload=pl,
                integrated_masses=integ,
            ))
        return rows

    ctrl_rows = []
    for c_name in GATE["controls"]:
        for u in GATE["units"]:
            m_ctl = GATE["MP_GeV"] / 2.0 if c_name == "M_eff" else float(params["SMG"])
            var = dict(base_dimless)
            if c_name == "g_3":
                var["g_3"] = Q(10 ** 7)
            elif c_name == "coupled_wall":
                var["c_hpsi"] = Q(25_000_000)
            elif c_name == "missing_coefficient":
                del var["g_2"]
            pl = _make_live_payload(m_ctl, var, m_ctl, u)
            res = gate_mod.evaluate_uv_vacuum(pl, bounds=bounds)
            ctrl_rows.append(dict(
                control=c_name,
                unit=u,
                status=AMD_STATUS_MAP[res["status"]],
                native_status=res["status"],
                coefficient_payload=pl,
            ))

    eft = dict(
        probe_fermion_flavor="top_gen3",
        phi_quark_yukawa_flavor="charm_gen2",
        c_hpsi_chirality_exact=True,
        exact_ward_and_amplitude_checks={k: True for k in GATE["required_ward_checks"]},
        crossing_average_convention={
            "summed_forward_moment_over_crossing_avg": 2,
            "c_R2F2_summed_over_avg": 2,
            "c_hpsi_summed_over_avg": 2,
            "unaveraged_2x_live_gate_all_admissible": True,
        },
        matching=matching,
        live_scores=_build_scores(1),
        live_scores_2x=_build_scores(2),
        controls=ctrl_rows,
        bounds_sha256=GATE["amd_bounds_sha256"],
        c_hh=0.0,
        c_R2=0.0,
    )

    spark_manifest = {
        "parameter_sha256": fingerprint,
        "host": "spark-0808",
        "paid_usd": 0,
        "workers": 3,
        "peak_sampled_tree_RSS_KiB": 380000,
        "MemAvailable_KiB": 120_000_000,
        "gzip_archive_bytes": 120_000,
        "files": {
            "spark_boxes.json": {"sha256": "0" * 64, "bytes": 1, "chunks": 2},
            "spark_controls.json": {"sha256": "0" * 64, "bytes": 1, "chunks": 1},
        },
    }

    result = dict(
        schema=3,
        model=GATE["model"],
        parameter_sha256=fingerprint,
        parameters=params,
        spark_manifest=spark_manifest,
        rge=rge,
        cosmology=cosmology,
        kinetics=kinetics,
        eft=eft,
    )
    for block in (rge, cosmology, kinetics, eft):
        block["parameter_sha256"] = fingerprint
    _sync_spark_manifest(result)
    return result


def _rehash_cov(ev: dict) -> None:
    ev["rge"]["two_loop_coverage_sha256"] = canonical_digest(ev["rge"]["two_loop_coverage_manifest"])


def _rescore_rows(rows: list[dict]) -> None:
    gate_mod, bounds = _load_pinned_amd01_gate()
    for row in rows:
        res = gate_mod.evaluate_uv_vacuum(row["coefficient_payload"], bounds=bounds)
        row["native_status"] = res["status"]
        row["status"] = AMD_STATUS_MAP[res["status"]]
        row["coupled_margin"] = res["min_coupled_margin"]


def _channel_sum(reg: dict) -> float:
    keys = ("G_12_eq_GeV", "G_pre_eq_GeV", "G_LD_coherent_eq_GeV", "G_LD_broken_eq_GeV", "G_bulk_eq_GeV", "G_22_eq_GeV")
    return sum(float(reg[k]) for k in keys)


# =============================================================================
# BASELINE CLOSURE TEST
# =============================================================================

def test_unconditional_closure(evidence):
    res = reduce(evidence)
    assert res["verdict"] == FULL, res
    assert res["pillars"] == {"R1": True, "R2": True, "R3": True, "R4": True}
    assert res["box_pass_counts"] == {2: 125, 3: 343}
    assert res["degenerate_rQD1_pass_count"] == 0
    assert res["recomputed_oracle_max_err"] <= 1e-12


# =============================================================================
# ALL 4 TRACK-7 TAMPER VECTORS (T1..T4)
# =============================================================================

def test_t1_altered_amd_payload_with_stale_scores(evidence):
    ev = deepcopy(evidence)
    row = next(r for r in ev["eft"]["live_scores"] if r["rung"] == "sub_S" and r["baseline"] == "W49-CINF" and r["unit"] == "dimensionless_M")
    row["coefficient_payload"]["g_2"] = "-100000000"
    assert reduce(ev)["verdict"] == INVALID


def test_t2_zero_H_and_zero_dissipation_at_equality(evidence):
    ev = deepcopy(evidence)
    frag = ev["cosmology"]["reheating"]["regimes"]["incoherent_fragmented"]
    for k in ("H_eq_GeV", "G_LD_broken_eq_GeV", "G_22_eq_GeV", "Gamma_total_eq_GeV"):
        frag[k] = 0.0
    assert reduce(ev)["verdict"] == INVALID


def test_t3_kinetic_embedded_state_differs_from_hash(evidence):
    ev = deepcopy(evidence)
    ev["kinetics"]["phi1_state"]["y_nu1"] *= 1.01
    assert reduce(ev)["verdict"] == INVALID


def test_t4_self_consistent_invented_oracle_residual(evidence):
    ev = deepcopy(evidence)
    man = ev["rge"]["two_loop_coverage_manifest"]
    for rec in man["oracle_phase_vectors"].values():
        rec["reported_max_err"] = 0.0
        rec["closure_s1"] = 0.0
        rec["closure_s2"] = 0.0
    man["oracle_max_err"] = 0.0
    _rehash_cov(ev)
    assert reduce(ev)["verdict"] == INVALID


# =============================================================================
# ALL 18 ESCALATED TAMPER VECTORS FROM PR #99 (E01..E18) — ZERO SURVIVORS
# =============================================================================

def test_e01_oracle_vector_single_entry_perturbed(evidence):
    ev = deepcopy(evidence)
    rec = ev["rge"]["two_loop_coverage_manifest"]["oracle_phase_vectors"]["FULL_UV"]
    rec["oracle_beta_2loop"][0] += 1e-6
    _rehash_cov(ev)
    assert reduce(ev)["verdict"] == INVALID


def test_e02_oracle_and_engine_same_entry_shifted(evidence):
    """Former PR #99 survivor #1: shifting BOTH engine & oracle beta_2[0] together must fail closed."""
    ev = deepcopy(evidence)
    rec = ev["rge"]["two_loop_coverage_manifest"]["oracle_phase_vectors"]["FULL_UV"]
    rec["oracle_beta_2loop"][0] += 1e-3
    rec["engine_beta_2loop"][0] += 1e-3
    _rehash_cov(ev)
    assert reduce(ev)["verdict"] == INVALID


def test_e03_oracle_and_engine_replaced_by_constant(evidence):
    """Former PR #99 survivor #2: replacing all vectors with constant 1.0 must fail closed."""
    ev = deepcopy(evidence)
    man = ev["rge"]["two_loop_coverage_manifest"]
    for rec in man["oracle_phase_vectors"].values():
        for key in ("engine_beta_1loop", "oracle_beta_1loop", "engine_beta_2loop", "oracle_beta_2loop"):
            rec[key] = [1.0] * len(rec[key])
        rec["closure_s1"] = 0.0
        rec["closure_s2"] = 0.0
        rec["reported_max_err"] = 0.0
    man["oracle_max_err"] = 0.0
    _rehash_cov(ev)
    assert reduce(ev)["verdict"] == INVALID


def test_e04_twox_payloads_undoubled_with_ulp_nudge(evidence):
    """Former PR #99 survivor #3: undoubling 2x payloads + 1-ULP nudge + rescore must fail closed."""
    ev = deepcopy(evidence)
    by1 = {(r["rung"], r["baseline"], r["unit"]): r for r in ev["eft"]["live_scores"]}
    for row2 in ev["eft"]["live_scores_2x"]:
        row1 = by1[(row2["rung"], row2["baseline"], row2["unit"])]
        for key in ("c_R2F2", "c_hpsi"):
            row2["coefficient_payload"][key] = row1["coefficient_payload"][key]
        if row2["rung"] == "sub_S":
            row2["coefficient_payload"]["c_hpsi"] = _dec_nudge_ulp(row2["coefficient_payload"]["c_hpsi"])
    _rescore_rows(ev["eft"]["live_scores_2x"])
    assert reduce(ev)["verdict"] == INVALID


def test_e05_twox_inadmissible_stale_status(evidence):
    ev = deepcopy(evidence)
    row = next(r for r in ev["eft"]["live_scores_2x"] if r["rung"] == "MU" and r["baseline"] == "W49-CINF" and r["unit"] == "dimensionless_M")
    row["coefficient_payload"]["g_2"] = "-100000000"
    assert reduce(ev)["verdict"] == INVALID


def test_e06_twox_inadmissible_live_status(evidence):
    ev = deepcopy(evidence)
    row = next(r for r in ev["eft"]["live_scores_2x"] if r["rung"] == "MU" and r["baseline"] == "W49-CINF" and r["unit"] == "dimensionless_M")
    row["coefficient_payload"]["g_2"] = "-100000000"
    _rescore_rows([row])
    res = reduce(ev)
    assert res["verdict"] != FULL
    assert res["verdict"] in (OBSTRUCTED, INVALID)


def test_e07_frag_open_rates_zeroed(evidence):
    ev = deepcopy(evidence)
    frag = ev["cosmology"]["reheating"]["regimes"]["incoherent_fragmented"]
    for k in ("G_LD_broken_eq_GeV", "G_22_eq_GeV", "Gamma_total_eq_GeV"):
        frag[k] = 0.0
    assert reduce(ev)["verdict"] == INVALID


def test_e08_frag_dominant_rate_zeroed_consistent(evidence):
    ev = deepcopy(evidence)
    frag = ev["cosmology"]["reheating"]["regimes"]["incoherent_fragmented"]
    frag["G_LD_broken_eq_GeV"] = 0.0
    frag["Gamma_total_eq_GeV"] = _channel_sum(frag)
    assert reduce(ev)["verdict"] != FULL


def test_e09_frag_dominant_rate_rescaled(evidence):
    """Former PR #99 survivor #4: rescaling G_LD_broken by 1e-4 must fail closed via exact recomputation."""
    ev = deepcopy(evidence)
    frag = ev["cosmology"]["reheating"]["regimes"]["incoherent_fragmented"]
    frag["G_LD_broken_eq_GeV"] *= 1e-4
    frag["Gamma_total_eq_GeV"] = _channel_sum(frag)
    assert reduce(ev)["verdict"] == INVALID


def test_e10_neff_3gen_raised_above_cap(evidence):
    ev = deepcopy(evidence)
    ev["kinetics"]["Delta_N_eff_3gen_full_FD_frag"] = 0.5
    assert reduce(ev)["verdict"] != FULL


def test_e11_neff_3gen_below_1gen(evidence):
    """Former PR #99 survivor #5: setting 3-gen Delta N_eff below 1-gen must fail closed."""
    ev = deepcopy(evidence)
    ev["kinetics"]["Delta_N_eff_3gen_full_FD_frag"] = 1e-3
    ev["kinetics"]["Delta_N_eff_3gen_distributed_frag"] = 1e-3
    assert reduce(ev)["verdict"] == INVALID


def test_e12_charm_fcnc_inflated_below_unity(evidence):
    """Former PR #99 survivor #6: inflating charm_phi1_fcnc_ratio to 0.5 must fail closed via recomputation."""
    ev = deepcopy(evidence)
    ev["rge"]["decay"]["charm_phi1_fcnc_ratio"] = 0.5
    assert reduce(ev)["verdict"] == INVALID


def test_e13_charm_fcnc_above_unity(evidence):
    ev = deepcopy(evidence)
    ev["rge"]["decay"]["charm_phi1_fcnc_ratio"] = 2.0
    assert reduce(ev)["verdict"] != FULL


def test_e14_subS_scale_shifted_stale_scores(evidence):
    """Former PR #99 survivor #7: shifting sub_S scale_GeV & M_s to 9e7 while keeping M_KK=5e7 must fail closed."""
    ev = deepcopy(evidence)
    for tbl in ("live_scores", "live_scores_2x"):
        for row in ev["eft"][tbl]:
            if row["rung"] == "sub_S":
                row["scale_GeV"] = 9.0e7
                row["coefficient_payload"]["M_s"] = "90000000"
    assert reduce(ev)["verdict"] == INVALID


def test_e15_subS_scale_shifted_rescored(evidence):
    """Former PR #99 survivor #8: same as E14 plus live rescoring must still fail closed."""
    ev = deepcopy(evidence)
    rows_sub = []
    for tbl in ("live_scores", "live_scores_2x"):
        for row in ev["eft"][tbl]:
            if row["rung"] == "sub_S":
                row["scale_GeV"] = 9.0e7
                row["coefficient_payload"]["M_s"] = "90000000"
                rows_sub.append(row)
    _rescore_rows(rows_sub)
    assert reduce(ev)["verdict"] == INVALID


def test_e16_subS_without_S_integrated(evidence):
    ev = deepcopy(evidence)
    for tbl in ("live_scores", "live_scores_2x"):
        for row in ev["eft"][tbl]:
            if row["rung"] == "sub_S":
                row["integrated_masses"] = [m for m in row["integrated_masses"] if m["field"] != "S"]
    assert reduce(ev)["verdict"] == INVALID


def test_e17_rQD1_control_MU_doubled_rehashed(evidence, tmp_path):
    """Former PR #99 survivor #9: doubling r_QD=1 M_U & rehashing spark_manifest must fail BOTH in-memory AND on disk."""
    ev = deepcopy(evidence)
    for row in ev["rge"]["controls"]["degenerate_rQD1_cube"]:
        row["M_U"] *= 2.0
    raw = canonical_payload_bytes(ev["rge"]["controls"])
    ev["spark_manifest"]["files"]["spark_controls.json"]["sha256"] = hashlib.sha256(raw).hexdigest()
    ev["spark_manifest"]["files"]["spark_controls.json"]["bytes"] = len(raw)
    assert reduce(ev)["verdict"] == INVALID

    # Even if an attacker also edits degenerate_rQD1_summary AND degenerate_rQD1_central_M_U_GeV:
    ev2 = deepcopy(ev)
    new_mu = ev2["rge"]["controls"]["degenerate_rQD1_cube"][0]["M_U"]
    ev2["rge"]["degenerate_rQD1_central_M_U_GeV"] = new_mu
    ev2["rge"]["controls"]["degenerate_rQD1_summary"].update(
        central_M_U_GeV=new_mu, min_M_U_GeV=new_mu, max_M_U_GeV=new_mu, pass_count=27
    )
    _sync_spark_manifest(ev2)
    assert reduce(ev2)["verdict"] == INVALID

    # On-disk ledger check: even a tiny 1% tamper in spark_controls rehashed in evidence.json fails against spark_ledger.json
    res_dir = tmp_path / "results"
    res_dir.mkdir()
    (res_dir / "spark_ledger.json").write_text(json.dumps({"files": evidence["spark_manifest"]["files"]}))
    (res_dir / "spark_boxes.json").write_text(canonical_payload_bytes(
        {"parameter_sha256": evidence["parameter_sha256"], "2": evidence["rge"]["grids"]["2"], "3": evidence["rge"]["grids"]["3"]}
    ).decode())
    (res_dir / "spark_controls.json").write_text(canonical_payload_bytes(evidence["rge"]["controls"]).decode())
    assert reduce(evidence, lane_dir=tmp_path)["verdict"] == FULL

    ev3 = deepcopy(evidence)
    for row in ev3["rge"]["controls"]["degenerate_rQD1_cube"]:
        row["M_U"] *= 1.01
    new_mu3 = ev3["rge"]["controls"]["degenerate_rQD1_cube"][0]["M_U"]
    ev3["rge"]["degenerate_rQD1_central_M_U_GeV"] = new_mu3
    ev3["rge"]["controls"]["degenerate_rQD1_summary"].update(
        central_M_U_GeV=new_mu3, min_M_U_GeV=new_mu3, max_M_U_GeV=new_mu3, pass_count=0
    )
    _sync_spark_manifest(ev3)
    assert reduce(ev3, lane_dir=tmp_path)["verdict"] == INVALID


def test_e18_rQD1_control_MU_doubled_stale_digest(evidence):
    ev = deepcopy(evidence)
    for row in ev["rge"]["controls"]["degenerate_rQD1_cube"]:
        row["M_U"] *= 2.0
    assert reduce(ev)["verdict"] == INVALID


# =============================================================================
# NEW R5-SPECIFIC SCIENTIFIC & DIAGNOSTIC GATE TESTS
# =============================================================================

def test_r5_rank1_Qperp_or_Dperp_rejected(evidence):
    # Rank-1 Q_perp (exact PR #99 core failure!)
    ev_q = deepcopy(evidence)
    ev_q["rge"]["decay"]["q_yukawa_rank"] = 1
    ev_q["rge"]["decay"]["n_stable_Q"] = 1
    ev_q["rge"]["decay"]["q_singular_values"] = [sqrt(2.0) * 1e-7, 0.0]
    ev_q["rge"]["decay"]["q_width_matrix_eigenvalues_GeV"] = [2.0 * ev_q["rge"]["decay"]["q_width_min_eigenvalue_GeV"], 0.0]
    ev_q["rge"]["decay"]["q_width_min_eigenvalue_GeV"] = 0.0
    ev_q["rge"]["decay"]["tau_Q_s"] = 1.0e300
    ev_q["rge"]["decay"]["tau_max_s"] = 1.0e300
    res_q = reduce(ev_q)
    assert res_q["verdict"] == OBSTRUCTED
    assert res_q["pillars"]["R1"] is False
    assert res_q["diagnostics"]["VL_rank2_nondegenerate"] is False

    # Rank-1 D_perp
    ev_d = deepcopy(evidence)
    ev_d["rge"]["decay"]["d_yukawa_rank"] = 1
    ev_d["rge"]["decay"]["n_stable_D"] = 1
    ev_d["rge"]["decay"]["d_singular_values"] = [sqrt(2.0) * 1e-7, 0.0]
    res_d = reduce(ev_d)
    assert res_d["verdict"] == OBSTRUCTED
    assert res_d["pillars"]["R1"] is False


def test_r5_kinetics_phi2_washout_and_vl_thresholds_required(evidence):
    for flag in ("phi2_washout_included", "vl_massive_thresholds_included", "gstar_rho_used_in_H"):
        ev = deepcopy(evidence)
        ev["kinetics"][flag] = False
        assert reduce(ev)["verdict"] == INVALID

    ev_tdec = deepcopy(evidence)
    ev_tdec["kinetics"]["T_dec_nuR_GeV"] *= 1.5
    assert reduce(ev_tdec)["verdict"] == INVALID


def test_r5_unphysical_open_G22_while_closed_rejected(evidence):
    ev = deepcopy(evidence)
    frag = ev["cosmology"]["reheating"]["regimes"]["incoherent_fragmented"]
    lhs = sqrt(4.0 * ev["parameters"]["lambda_S"] * ev["parameters"]["delta_lambda_H_reference"])
    frag["G_22_eq_GeV"] = (lhs * lhs / (64.0 * pi ** 3)) * frag["T_reh_GeV"]
    frag["Gamma_total_eq_GeV"] = _channel_sum(frag)
    assert reduce(ev)["verdict"] == INVALID


def test_r5_coarse_bose_quadrature_obstructs(evidence):
    ev = deepcopy(evidence)
    ev["cosmology"]["reheating"]["quadrature_verification"]["bose_max_rel_err"] = 5.0e-3
    res = reduce(ev)
    assert res["verdict"] == OBSTRUCTED
    assert res["pillars"]["R2"] is False
    assert res["diagnostics"]["bose_and_osc_quadrature"] is False


def test_r5_c_hpsi_chirality_mismatch_rejected(evidence):
    # Inject R4's old double-chirality 13/38400 error on D
    ev = deepcopy(evidence)
    d_term = next(t for t in ev["eft"]["matching"]["c_hpsi"]["mass_terms"] if t["field"] == "D")
    d_term["R_kernel"] = float(Q(7, 38400))
    d_term["y2_R"] = d_term["y2_L"]
    assert reduce(ev)["verdict"] == INVALID


def test_r5_domain_wall_Tc_and_history_gates(evidence):
    ev_tc = deepcopy(evidence)
    ev_tc["cosmology"]["wall"]["T_c_unbiased"] *= 1.2
    assert reduce(ev_tc)["verdict"] == INVALID

    ev_form = deepcopy(evidence)
    ev_form["cosmology"]["wall"]["histories"]["fragmented"]["T_form_GeV"] = 1.0e7
    ev_form["cosmology"]["wall"]["histories"]["fragmented"]["forms_before_annihilation"] = False
    res = reduce(ev_form)
    assert res["verdict"] == OBSTRUCTED
    assert res["diagnostics"]["wall"] is False


def test_r5_tfrag_2to2_sensitivity_gate(evidence):
    ev = deepcopy(evidence)
    ev["cosmology"]["reheating"]["tfrag_2to2_sensitivity"]["rows"][0]["T_frag_GeV"] = 1.5e8
    res = reduce(ev)
    assert res["verdict"] == OBSTRUCTED
    assert res["diagnostics"]["tfrag_2to2_sensitivity"] is False


def test_r5_fragmentation_below_MPhi1_obstructs(evidence):
    ev = deepcopy(evidence)
    p = ev["parameters"]
    ls = p["lambda_S"]
    lhs = sqrt(4.0 * ls * p["delta_lambda_H_reference"])
    v_true = (-p["mu_3"] / 2.0 - sqrt((p["mu_3"] / 2.0) ** 2 + 8.0 * ls * p["M_S"] ** 2)) / (4.0 * ls)
    m0_sq = ls * v_true * v_true + 0.5 * p["mu_3"] * v_true
    cold_frag = _make_regime_record(
        1.5e8, 130.0, 130.0, p["M_S"], p["M_Phi1"], ls, lhs, m0_sq,
        n_eq=15.0, t_max=1.5e8, g_pre=0.0, g_ld_coh=0.0, g_bulk=0.0,
    )
    ev["cosmology"]["reheating"]["regimes"]["incoherent_fragmented"] = cold_frag
    res = reduce(ev)
    assert res["verdict"] == OBSTRUCTED
    assert res["pillars"]["R1"] is False
    assert res["pillars"]["R2"] is False


def test_r5_non_copositive_five_field_matrix_obstructs(evidence):
    bad_portals = {k: 0.0 for k in GATE["quartic_portal_pairs"]}
    bad_portals["H_PQ"] = -0.07
    cert = check_five_field_copositivity([0.0143, 5e-7, 0.05, 0.05, 0.08], bad_portals)
    assert cert["copositive"] is False
    row = evidence["rge"]["grids"]["3"][0]
    row["min_lambda_H"] = 0.0143
    row["min_lambda_PQ"] = 0.05
    row["min_portals_10"]["H_PQ"] = -0.07
    row["worst_knot_diagonal_5"][0] = 0.0143
    row["worst_knot_diagonal_5"][2] = 0.05
    row["worst_knot_portals_10"]["H_PQ"] = -0.07
    _sync_spark_manifest(evidence)
    res = reduce(evidence)
    assert res["verdict"] == OBSTRUCTED
    assert res["box_pass_counts"][3] == 342


def test_task0_hygiene_self_scan():
    """Verify frozen Task-0 files contain zero banned internal tokens (constructed from char codes)."""
    banned = (
        "".join(chr(c) for c in (97, 110, 116, 105, 103, 114, 97, 118, 105, 116, 121)),
        "".join(chr(c) for c in (111, 112, 101, 110, 114, 101, 115, 101, 97, 114, 99, 104)),
        "".join(chr(c) for c in (111, 114, 120)),
        "".join(chr(c) for c in (47, 85, 115, 101, 114, 115, 47)),
        "".join(chr(c) for c in (49, 48, 48, 46, 55, 54, 46, 49, 48, 55, 46, 52, 50)),
    )
    lane = Path(__file__).resolve().parents[1]
    for rel in ("design_gate.json", "verdict.py", "tests/test_gate.py"):
        text = (lane / rel).read_text().lower()
        for tok in banned:
            assert tok.lower() not in text, f"banned token detected in {rel}"
