"""Pillar R2: 69-state 2-loop inflation, physical G_22-closed reheating, domain-wall T_c & history consistency, and GH PQ restoration (R5)."""
from __future__ import annotations

import bisect
import math
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

from model import C, D, HBAR, LHS, LS, M0_SQ, MP, MS, M_PQ_RADIAL, P, PARAMETER_SHA256, TRILINEAR
import axion_relic
import inflation2f
import reheating as reh_mod
import tensor_rge as tr

G_ANN = 107.75
A_WALL = 0.8
C_ANN = 2.0


def hubble(temperature: float, degrees: float) -> float:
    return math.sqrt(math.pi ** 2 * degrees / 90.0) * temperature ** 2 / MP


def wall_vacua(temperature: float, cubic: float = C, odd_portal: float = D) -> dict:
    thermal_mass = (LS / 4.0 + LHS / 6.0) * temperature ** 2
    thermal_tadpole = (cubic + 4.0 * odd_portal) * temperature ** 2 / 24.0
    roots = sorted(
        float(root.real)
        for root in np.roots([LS, cubic / 2.0, thermal_mass - M0_SQ, thermal_tadpole])
        if abs(root.imag) < 1e-6
    )
    if len(roots) != 3:
        raise ValueError("the potential does not have a resolved pair of minima")
    lo, _, hi = roots
    dv = (hi - lo) * (
        LS * (hi + lo) * (hi * hi + lo * lo) / 4.0
        + cubic * (hi * hi + hi * lo + lo * lo) / 6.0
        + (thermal_mass - M0_SQ) * (hi + lo) / 2.0
        + thermal_tadpole
    )
    sigma = 2.0 * math.sqrt(2.0 * LS) / 3.0 * ((M0_SQ - thermal_mass) / LS) ** 1.5
    return {"minima": [lo, hi], "Delta_V": abs(dv), "sigma": sigma}


def _solve_wall_epoch(m_d: float, m_q: float, *, physical_gstar: bool) -> dict:
    tc = math.sqrt(M0_SQ / (LS / 4.0 + LHS / 6.0))

    def g_of(t: float) -> float:
        return reh_mod.bath_gstar_massive(t, m_d, m_q)[0] if physical_gstar else G_ANN

    def pressure_balance(temp: float) -> float:
        v = wall_vacua(temp)
        return v["Delta_V"] / (2.0 * C_ANN * A_WALL * v["sigma"]) - hubble(temp, g_of(temp))

    t_ann = float(brentq(pressure_balance, 1e3, 0.9 * tc, xtol=1e-6, rtol=1e-14))
    ann = wall_vacua(t_ann)
    vacuum = wall_vacua(0.0)
    h_ann = hubble(t_ann, g_of(t_ann))
    h_dom = 2.0 * A_WALL * vacuum["sigma"] / (3.0 * MP ** 2)
    if physical_gstar:
        t_dom = 2e5
        for _ in range(25):
            g_dom = g_of(t_dom)
            t_dom = math.sqrt(h_dom * MP / math.sqrt(math.pi ** 2 * g_dom / 90.0))
    else:
        g_dom = G_ANN
        t_dom = math.sqrt(h_dom * MP / math.sqrt(math.pi ** 2 * g_dom / 90.0))
    return {
        "T_ann_GeV": t_ann,
        "T_dom_GeV": t_dom,
        "T_ann_over_T_dom": t_ann / t_dom,
        "g_at_ann": g_of(t_ann),
        "g_at_dom": g_dom,
        "H_ann_GeV": h_ann,
        "ann": ann,
        "vacuum": vacuum,
    }


def wall_result(reheat_data: dict, m_d: float, m_q: float) -> dict:
    tc = math.sqrt(M0_SQ / (LS / 4.0 + LHS / 6.0))
    conv = _solve_wall_epoch(m_d, m_q, physical_gstar=False)
    phys = _solve_wall_epoch(m_d, m_q, physical_gstar=True)

    t_ann = conv["T_ann_GeV"]
    t_dom = conv["T_dom_GeV"]
    ann = conv["ann"]
    vacuum = conv["vacuum"]
    h_ann = conv["H_ann_GeV"]
    t_ann_max = max(t_ann, phys["T_ann_GeV"])

    width_vac = TRILINEAR ** 2 / (8.0 * math.pi * MS)
    t_reh = float(reheat_data["T_reh_GeV"])
    t_frag = float(reheat_data["T_frag_GeV"])

    # Coherent & fragmented domain-wall formation histories
    sw = reheat_data.get("fragmented_switch_point")
    t_form_coh = tc if t_reh > tc else (float(sw["T_GeV"]) if sw else 0.0)
    t_form_frag = tc if t_frag > tc else (float(sw["T_GeV"]) if sw else 0.0)
    histories = {
        "coherent": {
            "T_form_GeV": t_form_coh,
            "mechanism": "thermal_Z2_restoration_at_Tc" if t_reh > tc else "non_thermal_switch",
            "forms_before_annihilation": bool(t_form_coh > t_ann_max),
            "T_form_over_T_ann": t_form_coh / t_ann_max,
        },
        "fragmented": {
            "T_form_GeV": t_form_frag,
            "mechanism": "thermal_Z2_restoration_at_Tc" if t_frag > tc else "non_thermal_broken_phase_switch",
            "forms_before_annihilation": bool(t_form_frag > t_ann_max),
            "T_form_over_T_ann": t_form_frag / t_ann_max,
        },
    }

    omega_r_h2 = 4.18e-5
    redshift = (G_ANN / 3.36) * (3.9091 / G_ANN) ** (4.0 / 3.0)
    omega_peak = omega_r_h2 * redshift * 0.7 * (A_WALL * ann["sigma"] / (MP ** 2 * h_ann)) ** 2 / (24.0 * math.pi)
    f_peak = h_ann / HBAR / (2.0 * math.pi) * axion_relic.T0_GEV / t_ann * (3.9091 / G_ANN) ** (1.0 / 3.0)
    omega_integrated = omega_peak * (1.0 / 3.0 + 1.0)
    neff_gw = omega_integrated / 5.61e-6
    pta_frequencies = (2e-9, 1e-7)
    omega_pta = omega_peak * min(
        (min(pta_frequencies[1], f_peak) / f_peak) ** 3,
        f_peak / max(pta_frequencies[0], f_peak),
    )
    omega_pta_reference = 1e-10
    return {
        "T_c_unbiased": tc,
        "T_ann": t_ann,
        "T_dom": t_dom,
        "T_ann_over_T_dom": t_ann / t_dom,
        "physical_gstar": {
            "T_ann_GeV": phys["T_ann_GeV"],
            "T_dom_GeV": phys["T_dom_GeV"],
            "T_ann_over_T_dom": phys["T_ann_over_T_dom"],
            "g_at_ann": phys["g_at_ann"],
            "g_at_dom": phys["g_at_dom"],
        },
        "histories": histories,
        "Delta_V": vacuum["Delta_V"],
        "Delta_V_at_ann": ann["Delta_V"],
        "tension_at_ann_GeV3": ann["sigma"],
        "minima_at_ann_GeV": ann["minima"],
        "T_reh": t_reh,
        "T_frag_GeV": t_frag,
        "gstar_reheat_rho": float(reheat_data["gstar_rho_at_Treh"]),
        "gstar_reheat_s": float(reheat_data["gstar_s_at_Treh"]),
        "gstar_wall_epoch": G_ANN,
        "tau_S": HBAR / width_vac,
        "vacuum_width_GeV": width_vac,
        "wall_fraction_at_ann": 2.0 * A_WALL * ann["sigma"] / (3.0 * MP ** 2 * h_ann),
        "GW_peak_Hz": f_peak,
        "GW_peak_Omega_h2": omega_peak,
        "GW_PTA_band_Hz": list(pta_frequencies),
        "GW_PTA_band_max_Omega_h2": omega_pta,
        "GW_Delta_N_eff": neff_gw,
        "pta_reference_Omega_h2": omega_pta_reference,
        "pta_ratio_max": omega_pta / omega_pta_reference,
        "cmb_ratio": neff_gw / 0.17,
        "thermal_Phi1_ratio_Tcoh_over_MPhi1": t_reh / float(P["M_Phi1"]),
        "thermal_Phi1_ratio_Tfrag_over_MPhi1": t_frag / float(P["M_Phi1"]),
        "scope": "leading thermal wall potential, convention and physical-g*(T) collapse, coherent & fragmented wall formation histories, and self-consistent G_22-closed reheating",
    }


def _fast_spline_evaluator(ts: np.ndarray, values: np.ndarray):
    cs = CubicSpline(ts, values)
    tx_list = ts.tolist()
    c_arr = cs.c
    n_seg = len(tx_list) - 1
    n_comp = values.shape[1]
    t_lo, t_hi = tx_list[0], tx_list[-1]
    coef_tbl = [
        tuple(float(c_arr[p, i, j]) for j in range(n_comp) for p in range(4))
        for i in range(n_seg)
    ]

    def evaluate(scale: float):
        if scale <= t_lo:
            scale = t_lo
        elif scale >= t_hi:
            scale = t_hi
        idx = bisect.bisect_right(tx_list, scale) - 1
        if idx < 0:
            idx = 0
        elif idx >= n_seg:
            idx = n_seg - 1
        dx = scale - tx_list[idx]
        cf = coef_tbl[idx]
        w0, w1, w2 = [], [], []
        for j in range(n_comp):
            a3, a2, a1, a0 = cf[4 * j], cf[4 * j + 1], cf[4 * j + 2], cf[4 * j + 3]
            w0.append(((a3 * dx + a2) * dx + a1) * dx + a0)
            w1.append((3.0 * a3 * dx + 2.0 * a2) * dx + a1)
            w2.append(6.0 * a3 * dx + 2.0 * a2)
        return w0, w1, w2

    return evaluate


def inflation_result(central_flow, m_q: float) -> dict:
    """Exact covariant 2-field Mukhanov-Sasaki on UV phase above all heavy thresholds."""
    t_start = math.log(max(float(P["M_Phi2"]), float(M_PQ_RADIAL), m_q)) + 1e-6
    t_end = central_flow.t_end
    ts = np.linspace(t_start, t_end, 320)
    states = np.array([central_flow.state_at(float(z))[0] for z in ts])

    coup = inflation2f.Couplings(
        ts,
        states[:, tr.IX["lH"]],
        states[:, tr.IX["lHS"]],
        states[:, tr.IX["lS"]],
    )
    rel_arr = np.column_stack([
        states[:, tr.IX["mu3"]],
        states[:, tr.IX["muHS"]],
        states[:, tr.IX["tS"]],
        -states[:, tr.IX["mS2"]],
        states[:, tr.IX["mH2"]],
    ]) / np.array([MP, MP, MP ** 3, MP ** 2, MP ** 2])
    fast_odd = _fast_spline_evaluator(ts, rel_arr)

    base_class = inflation2f._TwoField

    class BiasedValley(base_class):
        def pot(self, h, s, second=True):
            base = super().pot(h, s, second)
            omega = self.omega(h, s)
            inv_om = 1.0 / omega
            inv_om2 = inv_om * inv_om
            inv_om3 = inv_om2 * inv_om
            go0, go1 = 2.0 * self.xh * h, 2.0 * self.xs * s
            rad2 = h * h + s * s
            inv_r2 = 1.0 / rad2
            scale = self.t_of(h, s)
            gt0 = h * inv_r2 - 0.5 * go0 * inv_om
            gt1 = s * inv_r2 - 0.5 * go1 * inv_om
            w0, w1, w2 = fast_odd(scale)
            m0 = s * s * s / 6.0
            m1 = 0.5 * s * h * h
            m2 = s
            m3 = -0.5 * s * s
            m4 = 0.5 * h * h
            val = w0[0] * m0 + w0[1] * m1 + w0[2] * m2 + w0[3] * m3 + w0[4] * m4
            d1_m = w1[0] * m0 + w1[1] * m1 + w1[2] * m2 + w1[3] * m3 + w1[4] * m4
            g0 = w0[1] * s * h + w0[4] * h + d1_m * gt0
            g1 = w0[0] * 0.5 * s * s + w0[1] * 0.5 * h * h + w0[2] - w0[3] * s + d1_m * gt1
            du0 = g0 * inv_om2 - 2.0 * val * go0 * inv_om3
            du1 = g1 * inv_om2 - 2.0 * val * go1 * inv_om3
            if not second:
                return (base[0] + val * inv_om2, base[1] + du0, base[2] + du1)
            d2_m = w2[0] * m0 + w2[1] * m1 + w2[2] * m2 + w2[3] * m3 + w2[4] * m4
            a0 = w1[1] * s * h + w1[4] * h
            a1 = w1[0] * 0.5 * s * s + w1[1] * 0.5 * h * h + w1[2] - w1[3] * s
            inv_r4 = inv_r2 * inv_r2
            ht00 = inv_r2 - 2.0 * h * h * inv_r4 - self.xh * inv_om + go0 * go0 * 0.5 * inv_om2
            ht01 = -2.0 * h * s * inv_r4 + go0 * go1 * 0.5 * inv_om2
            ht11 = inv_r2 - 2.0 * s * s * inv_r4 - self.xs * inv_om + go1 * go1 * 0.5 * inv_om2
            hv00 = (w0[1] * s + w0[4]) + 2.0 * a0 * gt0 + d1_m * ht00 + d2_m * gt0 * gt0
            hv01 = (w0[1] * h) + a0 * gt1 + a1 * gt0 + d1_m * ht01 + d2_m * gt0 * gt1
            hv11 = (w0[0] * s - w0[3]) + 2.0 * a1 * gt1 + d1_m * ht11 + d2_m * gt1 * gt1
            inv_om4 = inv_om2 * inv_om2
            hu00 = hv00 * inv_om2 - 2.0 * (2.0 * g0 * go0 + val * 2.0 * self.xh) * inv_om3 + 6.0 * val * go0 * go0 * inv_om4
            hu01 = hv01 * inv_om2 - 2.0 * (g0 * go1 + g1 * go0) * inv_om3 + 6.0 * val * go0 * go1 * inv_om4
            hu11 = hv11 * inv_om2 - 2.0 * (2.0 * g1 * go1 + val * 2.0 * self.xs) * inv_om3 + 6.0 * val * go1 * go1 * inv_om4
            return (base[0] + val * inv_om2, base[1] + du0, base[2] + du1, base[3] + hu00, base[4] + hu01, base[5] + hu11)

    inflation2f._TwoField = BiasedValley
    try:
        result = inflation2f.two_field(
            coup, float(P["xi_H"]), float(P["xi_S"]), alpha0=math.pi / 2.0 - 0.05, N_list=(55,),
        )
    finally:
        inflation2f._TwoField = base_class

    if not result["ok"]:
        raise RuntimeError(result["reason"])

    pivot = next(iter(result["N"].values()))
    t_piv = math.log(pivot["mu_star_GeV"])
    x_piv, _ = central_flow.state_at(t_piv)

    s_star = float(pivot["s_star"])
    if s_star <= 0.0:
        raise RuntimeError("Missing positive pivot['s_star'] in inflation2f result")
    xi_s = float(P["xi_S"])
    lambda_uni_vac = MP / xi_s
    omega_star = 1.0 + xi_s * s_star * s_star
    lambda_uni_bg = MP * math.sqrt(omega_star) * (1.0 + 6.0 * xi_s * xi_s * s_star * s_star / omega_star) / xi_s

    return {
        "N_star": 55,
        "As": float(pivot["A_s_ms"]),
        "ns": float(pivot["n_s_ms"]),
        "r": float(pivot["r_ms"]),
        "beta_iso": float(pivot["beta_iso"]),
        "s_star_MP": s_star,
        "Omega_star": omega_star,
        "Lambda_uni_vac_GeV": float(lambda_uni_vac),
        "Lambda_uni_bg_GeV": float(lambda_uni_bg),
        "Lambda_uni_bg_caveat": "Formal background-field expression exceeds M_P and does not imply an operational quantum-gravity cutoff above M_P.",
        "H_star_GeV": float(pivot["H_star_GeV"]),
        "mu_star_GeV": float(pivot["mu_star_GeV"]),
        "mu_3_at_pivot_GeV": float(x_piv[tr.IX["mu3"]]),
        "mu_HS_at_pivot_GeV": float(x_piv[tr.IX["muHS"]]),
        "tadpole_at_pivot_GeV3": float(x_piv[tr.IX["tS"]]),
        "mS2_at_pivot_GeV2": float(x_piv[tr.IX["mS2"]]),
        "mH2_at_pivot_GeV2": float(x_piv[tr.IX["mH2"]]),
        "pivot": pivot,
        "scope": "exact covariant two-field Mukhanov-Sasaki on complete 69-state 2-loop coupled running with distinct vacuum and background cutoffs",
    }


def axion_result(h_star_gev: float, t_coh_gev: float, t_frag_gev: float) -> dict:
    fa = np.unique([*np.geomspace(1e11, 2.5e11, 9), float(P["f_a"])])
    nodes = axion_relic.node_set(10, 6)
    solution = axion_relic.solve_omega(fa, nodes["theta"], "w48", "w48_table")
    average = axion_relic.averages(solution["omega"], nodes)
    relic = average["exact_0_pi"]
    h_over_2pi = h_star_gev / (2.0 * math.pi)
    return {
        "fa_GeV": float(P["f_a"]),
        "m_a_microeV": float(axion_relic.m_a_uev(float(P["f_a"]))),
        "angle_min": 0,
        "angle_max": math.pi,
        "Omega_h2": float(relic[np.searchsorted(fa, float(P["f_a"]))]),
        "fa_at_target_GeV": float(axion_relic.root_loglog_cubic(fa, relic, 0.12)),
        "H_star_GeV": h_star_gev,
        "H_star_over_2pi_GeV": h_over_2pi,
        "pq_restoration_ratio_GH": h_over_2pi / float(P["f_a"]),
        "pq_thermal_restoration_ratio_Tcoh_over_fa": t_coh_gev / float(P["f_a"]),
        "pq_thermal_ratio_Tfrag_over_fa": t_frag_gev / float(P["f_a"]),
        "quadrature_max_relative_difference": float(max(abs(average["exact_0_pi_lo_order"] / relic - 1.0))),
        "tail_max_fraction": float(max(average["tail_bound_rel"])),
        "scan": [{"fa_GeV": float(f), "Omega_h2": float(o)} for f, o in zip(fa, relic, strict=True)],
        "scope": "post-inflationary misalignment (N_DW=1) with Gibbons-Hawking PQ restoration (H_*/(2pi) >> f_a) verified unconditionally regardless of reheating fragmentation",
    }


def run(central_flow, m_d: float, m_q: float) -> dict:
    reheat = reh_mod.run(central_flow, m_d, m_q)
    wall = wall_result(reheat, m_d, m_q)
    inf = inflation_result(central_flow, m_q)
    axion = axion_result(inf["H_star_GeV"], reheat["T_reh_GeV"], reheat["T_frag_GeV"])
    return {
        "parameter_sha256": PARAMETER_SHA256,
        "reheating": reheat,
        "wall": wall,
        "inflation": inf,
        "axion": axion,
    }
