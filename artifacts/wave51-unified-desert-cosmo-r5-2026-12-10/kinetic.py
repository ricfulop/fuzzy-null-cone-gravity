"""Pillar R3: 4-way single-phase Dirac leptogenesis with full Phi_1+Phi_2 washout, massive Q/D/Phi_2 thresholds, and physical nu_R decoupling (R5)."""
from __future__ import annotations

import math
import numpy as np
from scipy import integrate, interpolate, optimize, special
from scipy.special import kve

from model import GATE, MP, MS, M_PQ_RADIAL, P, PARAMETER_SHA256

PI = math.pi
ZETA3 = float(special.zeta(3.0, 1.0))
G_LIGHT = 107.75  # SM (106.75) + massless axion (1.0); nu_R tracked kinetically
GS_NU_DEC = float(GATE["gstar_s_nu_dec"])
GS0 = 3.9091
Y_W0 = 45.0 / (2.0 * PI ** 4 * G_LIGHT)
S0_OVER_NGAMMA = PI ** 4 * GS0 / (45.0 * ZETA3)
YIELD_TO_ETA = (28.0 / 79.0) * S0_OVER_NGAMMA
ETA_TARGET = float(GATE["eta_B"])
EPS_SCALE = 1.0e-6

_GL_C, _GL_W = np.polynomial.legendre.leggauss(48)


def _species_thermo(z: float, stat: int) -> tuple[float, float, float]:
    """Exact (rho/T^4, p/T^4, c_V/T^3) per internal dof for mass/T = z (stat=+1 boson, -1 fermion)."""
    if z == 0.0:
        b = PI * PI / 30.0
        f = 1.0 if stat > 0 else 0.875
        return f * b, f * b / 3.0, f * 4.0 * b
    if z > 600.0:
        return 0.0, 0.0, 0.0
    ez = math.exp(-z)

    def occ(e: float) -> tuple[float, float]:
        w = math.exp(-(e - z))
        den = 1.0 - stat * ez * w
        return w / den, w / (den * den)

    x_max = math.sqrt((z + 80.0) ** 2 - z * z)
    r = math.sqrt(max(z, 1.0))
    pts = sorted({0.0, min(x_max, 1.0), min(x_max, 3.0 * r), min(x_max, 12.0 * r), x_max})
    out = []
    for fn in (
        lambda x: x * x * math.hypot(x, z) * occ(math.hypot(x, z))[0],
        lambda x: (x ** 4) / (3.0 * math.hypot(x, z)) * occ(math.hypot(x, z))[0],
        lambda x: x * x * (x * x + z * z) * occ(math.hypot(x, z))[1],
    ):
        v = sum(
            integrate.quad(fn, a, b, epsabs=0.0, epsrel=1e-11, limit=120)[0]
            for a, b in zip(pts[:-1], pts[1:]) if b > a
        )
        out.append(ez * v / (2.0 * PI * PI))
    return out[0], out[1], out[2]


def _build_gstar_splines(m1: float, m2: float, m_d: float, m_q: float):
    heavy = (
        ("S", MS, 1.0, +1),
        ("PQ", M_PQ_RADIAL, 1.0, +1),
        ("P1", m1, 4.0, +1),
        ("P2", m2, 4.0, +1),
        ("D", m_d, 24.0, -1),
        ("Q", m_q, 48.0, -1),
    )
    lts = np.linspace(math.log(1e5), math.log(1e14), 320)
    gr, gs, dgs = [], [], []
    for lt in lts:
        temp = math.exp(float(lt))
        r_tot = G_LIGHT
        s_tot = G_LIGHT
        d_tot = 0.0
        for _, m, dof, st in heavy:
            r, p, c = _species_thermo(m / temp, st)
            r_tot += dof * 30.0 * r / (PI * PI)
            s_tot += dof * 45.0 * (r + p) / (2.0 * PI * PI)
            d_tot += dof * 45.0 * (c - 3.0 * (r + p)) / (2.0 * PI * PI)
        gr.append(r_tot)
        gs.append(s_tot)
        dgs.append(d_tot)
    return (
        interpolate.CubicSpline(lts, gr),
        interpolate.CubicSpline(lts, gs),
        interpolate.CubicSpline(lts, dgs),
    )


def _b_moments(beta: float) -> tuple[float, float]:
    w = 1.0 - beta * beta
    if beta < 0.3:
        q = 1.0 - beta * beta * _GL_C * _GL_C
        bb = 1.0 - 2.0 * w / q + 2.0 * w * w / (q * q)
        return float(bb @ _GL_W), float((bb * _GL_C * _GL_C) @ _GL_W)
    lg = math.log((1.0 + beta) / (1.0 - beta)) if beta < 1.0 else 0.0
    i0 = 2.0 - 2.0 * w * lg / beta + 2.0 * w * w * (1.0 / w + lg / (2.0 * beta)) if w > 0.0 else 2.0
    i2 = 2.0 / 3.0 + (6.0 * w - w * lg * (2.0 + w) / beta) / (beta * beta)
    return i0, i2


def sigma_hat_massive(
    x: float,
    g2: float,
    gy: float,
    m1: float,
    m_d: float,
    m_q: float,
    m2: float,
    *,
    massive_thresholds: bool = True,
) -> float:
    """Exact Phi_1 Phi_1bar -> SM + massive Q, D, Phi_2 reduced annihilation cross section."""
    if x <= 4.0:
        return 0.0
    s = x * m1 * m1
    beta = math.sqrt(1.0 - 4.0 / x)
    i0, i2 = _b_moments(beta)
    g24, gy4, mix = g2 ** 4, gy ** 4, g2 * g2 * gy * gy
    ww = 0.5 * g24 * (3.0 / 8.0 * i0 + 3.0 / 4.0 * beta * beta * i2)
    bbos = 0.5 * gy4 * (1.0 / 8.0) * i0
    wb = mix * (3.0 / 8.0) * i0
    s_vv = beta / (16.0 * PI) * 8.0 * (ww + bbos + wb)

    # Massless SM + H: N_D = 12.5, sum Y^2 = 10.25
    nd_eff = 12.5
    sy2_eff = 10.25
    if massive_thresholds:
        # Massive 2 Dirac D: (N_D=0, sum Y^2 = 4/3), fermion threshold beta_D (3 - beta_D^2)/2
        if s > 4.0 * m_d * m_d:
            bd = math.sqrt(1.0 - 4.0 * m_d * m_d / s)
            sy2_eff += (4.0 / 3.0) * bd * (3.0 - bd * bd) / 2.0
        # Massive 2 Dirac Q: (N_D=12, sum Y^2 = 2/3), fermion threshold beta_Q (3 - beta_Q^2)/2
        if s > 4.0 * m_q * m_q:
            bq = math.sqrt(1.0 - 4.0 * m_q * m_q / s)
            fq = bq * (3.0 - bq * bq) / 2.0
            nd_eff += 12.0 * fq
            sy2_eff += (2.0 / 3.0) * fq
        # Massive complex scalar Phi_2: (N_D=0.5, sum Y^2 = 0.25), scalar p-wave threshold beta_2^3
        if s > 4.0 * m2 * m2:
            b2 = math.sqrt(1.0 - 4.0 * m2 * m2 / s)
            f2 = b2 ** 3
            nd_eff += 0.5 * f2
            sy2_eff += 0.25 * f2
    else:
        nd_eff += 12.5
        sy2_eff += 2.25

    s_ff = (beta ** 3) * (0.75 * g24 * nd_eff + 0.5 * gy4 * sy2_eff) / (12.0 * PI)
    return s_vv + s_ff


def _gamma_ann_direct(
    z: float,
    g2: float,
    gy: float,
    m1: float,
    m_d: float,
    m_q: float,
    m2: float,
    *,
    massive_thresholds: bool = True,
) -> float:
    """Direct adaptive quadrature of scaled gauge annihilation rate exp(+2z) * Gamma_A(z) / m1^4."""
    def f(u: float) -> float:
        return (
            u * u
            * sigma_hat_massive(u * u / (z * z), g2, gy, m1, m_d, m_q, m2, massive_thresholds=massive_thresholds)
            * float(kve(1, u))
            * math.exp(-(u - 2.0 * z))
        )

    lo = 2.0 * z
    pts = [lo, lo * 1.001, lo * 1.02, lo * 1.25, lo + 1.0, lo + 6.0, lo + 25.0, lo + 80.0]
    if massive_thresholds:
        for mt_thr in (2.0 * m_d * z / m1, 2.0 * m_q * z / m1, 2.0 * m2 * z / m1):
            if lo < mt_thr < lo + 80.0:
                pts.append(mt_thr)
    pts = sorted(set(pts))
    tot = sum(
        integrate.quad(f, a, b, epsabs=0.0, epsrel=1e-10, limit=120)[0]
        for a, b in zip(pts[:-1], pts[1:]) if b > a
    )
    return 2.0 / (64.0 * PI ** 4 * (z ** 4)) * tot


def _build_gamma_spline(g2: float, gy: float, m1: float, m_d: float, m_q: float, m2: float, *, massive_thresholds: bool = True):
    lzs = np.linspace(math.log(1e-5), math.log(60.0), 320)
    vals = [math.log(_gamma_ann_direct(math.exp(float(lz)), g2, gy, m1, m_d, m_q, m2, massive_thresholds=massive_thresholds)) for lz in lzs]
    spl = interpolate.CubicSpline(lzs, vals)

    def gamma_fn(z: float) -> float:
        return math.exp(float(spl(math.log(z))) - 2.0 * z)

    # Verify off-grid spline accuracy against direct adaptive quadrature
    test_zs = np.geomspace(2e-5, 30.0, 16) * 1.031
    errs = [
        abs(math.exp(float(spl(math.log(float(zt))))) / _gamma_ann_direct(float(zt), g2, gy, m1, m_d, m_q, m2, massive_thresholds=massive_thresholds) - 1.0)
        for zt in test_zs
    ]
    return gamma_fn, float(max(errs))


def _solve_nu_r_decoupling(phi1_state: dict, c_gr, c_gs) -> dict[str, float]:
    """Exact physical nu_R decoupling temperature T_dec where Gamma_nuR(T_dec) = H(T_dec)."""
    m1, m2 = float(phi1_state["m1"]), float(phi1_state["m2"])
    yn1, yu1 = float(phi1_state["y_nu1"]), float(phi1_state["y_u1"])
    yn2, yu2 = float(phi1_state["y_nu2"]), float(phi1_state["y_u2"])

    def rate_over_h(lt: float) -> float:
        temp = math.exp(lt)
        n_eq = (temp ** 3) / (PI * PI)
        tot = 0.0
        for mass, ynu, yu in ((m1, yn1, yu1), (m2, yn2, yu2)):
            g_nu = ynu * yu / (mass * mass)
            g_nn = ynu * ynu / (mass * mass)
            gam_c = (15.0 * g_nu * g_nu + 5.0 * g_nn * g_nn) * (temp ** 8) / (PI ** 5)
            z = mass / temp
            gamma_nu = ynu * ynu * mass / (16.0 * PI)
            id_term = (z * z * float(kve(1, z)) * math.exp(-z) * gamma_nu) if z < 600.0 else 0.0
            tot += gam_c / n_eq + id_term
        gr_t = float(c_gr(lt))
        hub = math.sqrt(PI * PI * (gr_t + 5.25) / 90.0) * (temp * temp) / MP
        return math.log(tot / hub)

    lt_dec = float(optimize.brentq(rate_over_h, math.log(1e5), math.log(m1), xtol=1e-13, rtol=1e-14))
    t_dec = math.exp(lt_dec)
    return {
        "T_dec_nuR_GeV": t_dec,
        "gstar_rho_at_T_dec": float(c_gr(lt_dec)),
        "gstar_s_at_T_dec": float(c_gs(lt_dec)),
    }


def _make_boltzmann_runner(
    phi1_state: dict,
    c_gr,
    c_gs,
    c_dgs,
    gam_fn,
    *,
    include_phi2_washout: bool = True,
):
    m1, m2 = float(phi1_state["m1"]), float(phi1_state["m2"])
    yn1, yu1 = float(phi1_state["y_nu1"]), float(phi1_state["y_u1"])
    yn2, yu2 = float(phi1_state["y_nu2"]), float(phi1_state["y_u2"])

    weight = yn1 * yn1 + 3.0 * yu1 * yu1
    width1 = m1 * weight / (16.0 * PI)
    branch1 = (yn1 * yn1) / weight
    eps_unit = 3.0 * yn1 * yn2 * yu1 * yu2 * m1 * m1 / (8.0 * PI * weight * (m2 * m2 - m1 * m1))
    contact1 = 15.0 * (yn1 * yu1) ** 2 / (PI ** 5 * (m1 ** 4))
    contact2 = 15.0 * (yn2 * yu2) ** 2 / (PI ** 5 * (m2 ** 4))
    width2_nu = yn2 * yn2 * m2 / (16.0 * PI)

    def solve_case(
        sin_delta: float,
        z_init: float,
        init_frac: float,
        *,
        method: str = "Radau",
        n_gen: int = 1,
        include_phi2_nu_prod: bool = True,
    ) -> dict[str, float]:
        eps = eps_unit * sin_delta

        def rates(z: float):
            temp = m1 / z
            lt = math.log(temp)
            gr = float(c_gr(lt))
            gs = float(c_gs(lt))
            dgs = float(c_dgs(lt))
            jac = 1.0 + dgs / (3.0 * gs)
            hub = math.sqrt(PI * PI * gr / 90.0) * (temp * temp) / MP
            ent = 2.0 * PI * PI / 45.0 * gs * (temp ** 3)
            grat = G_LIGHT / gs
            k2e, k1e = float(kve(2, z)), float(kve(1, z))
            neq = 4.0 * (0.5 * z * z * k2e * math.exp(-z)) * grat
            d_rate = jac * width1 * (k1e / k2e) / (hub * z)
            norm = ent * hub * z * Y_W0
            a_rate = jac * gam_fn(z) * (m1 ** 4) / norm
            gam_s1 = contact1 * (temp ** 8) / (1.0 + (15.0 * 64.0 / 9.0) * (z ** -4))
            s1 = jac * gam_s1 / norm
            z2 = m2 / temp
            gam_id2 = (
                4.0 * m2 * m2 * temp * float(kve(1, z2)) * math.exp(-z2) / (2.0 * PI * PI) * width2_nu
                if z2 < 600.0 else 0.0
            )
            gam_s2 = contact2 * (temp ** 8) / (1.0 + (15.0 * 64.0 / 9.0) * (z2 ** -4))
            s2 = jac * gam_s2 / norm
            id2 = jac * gam_id2 / norm
            nu_eq = 2.0 * n_gen * grat
            if include_phi2_washout:
                wash = (0.75 * branch1 * d_rate * neq + 1.5 * s1 + 0.75 * id2 + 1.5 * s2) / grat
            else:
                wash = (0.75 * branch1 * d_rate * neq + 1.5 * s1) / grat
            s_nu = s1 + (s2 + 0.5 * id2 if include_phi2_nu_prod else 0.0)
            return neq, d_rate, a_rate, s_nu, wash, nu_eq

        def rhs(x: float, y: np.ndarray) -> np.ndarray:
            z = math.exp(x)
            n_val, asym, nu_val = float(y[0]), float(y[1]), float(y[2])
            neq, d_r, a_r, s_nu, w_r, nu_eq = rates(z)
            return z * np.array([
                -d_r * (n_val - neq) - 2.0 * a_r * ((n_val / neq) ** 2 - 1.0),
                (eps / EPS_SCALE) * d_r * (n_val - neq) - w_r * asym,
                branch1 * d_r * (n_val - neq * nu_val / nu_eq) + 2.0 * s_nu * (1.0 - nu_val / nu_eq),
            ])

        gs0 = float(c_gs(math.log(m1 / z_init)))
        neq0 = 4.0 * (0.5 * z_init * z_init * float(kve(2, z_init)) * math.exp(-z_init)) * (G_LIGHT / gs0)
        y0 = np.array([init_frac * neq0, 0.0, 0.0], dtype=float)
        sol = integrate.solve_ivp(
            rhs, (math.log(z_init), math.log(35.0)), y0,
            method=method, rtol=1e-10, atol=[1e-16, 1e-14, 1e-14],
        )
        if not sol.success:
            raise RuntimeError(f"Boltzmann solver ({method}) failed: {sol.message}")
        yf = sol.y[:, -1]
        eta_b = YIELD_TO_ETA * Y_W0 * EPS_SCALE * float(yf[1])
        dneff = (float(yf[2]) / 2.0) * (GS_NU_DEC / G_LIGHT) ** (4.0 / 3.0)
        return {
            "eta_B": eta_b,
            "Delta_N_eff": dneff,
            "Y_Phi1_final": float(yf[0]) * Y_W0,
            "Y_nuR_final": float(yf[2]) * Y_W0,
        }

    return solve_case, eps_unit, width1, branch1


def run(
    phi1_state: dict,
    phi1_state_sha256: str,
    reheat_data: dict,
    m_d: float,
    m_q: float,
) -> dict:
    """Solve 4-way single-phase Dirac leptogenesis with full Phi_1+Phi_2 washout & massive Q/D/Phi_2 thresholds."""
    m1 = float(phi1_state["m1"])
    m2 = float(phi1_state["m2"])
    g2 = float(phi1_state["g2"])
    gy = float(phi1_state["gY"])

    c_gr, c_gs, c_dgs = _build_gstar_splines(m1, m2, m_d, m_q)
    gam_fn, ann_err = _build_gamma_spline(g2, gy, m1, m_d, m_q, m2, massive_thresholds=True)
    solve_case, eps_unit, width1, branch1 = _make_boltzmann_runner(
        phi1_state, c_gr, c_gs, c_dgs, gam_fn, include_phi2_washout=True
    )

    t_coh = float(reheat_data["regimes"]["coupled_oscillating_condensate"]["T_reh_GeV"])
    t_frag = float(reheat_data["regimes"]["incoherent_fragmented"]["T_reh_GeV"])
    z_coh = m1 / t_coh
    z_frag = m1 / t_frag

    # Fit ONE canonical CP phase sin_delta across all 4 (history x initial_fraction) scenarios
    unit_etas = [
        solve_case(1.0, zi, fr, method="Radau")["eta_B"]
        for zi in (z_coh, z_frag) for fr in (1.0, 0.0)
    ]
    eta_mid = 0.5 * (min(unit_etas) + max(unit_etas))
    sin_delta = ETA_TARGET / eta_mid
    four_way_spread = (max(unit_etas) - min(unit_etas)) / eta_mid

    scenarios = {}
    for label, zi, fr in (
        ("coherent_equilibrium_Phi1", z_coh, 1.0),
        ("coherent_empty_Phi1", z_coh, 0.0),
        ("fragmented_equilibrium_Phi1", z_frag, 1.0),
        ("fragmented_empty_Phi1", z_frag, 0.0),
    ):
        scenarios[label] = {
            "z_initial": zi,
            "initial_doublet_fraction": fr,
            "sin_delta": sin_delta,
            "Radau": solve_case(sin_delta, zi, fr, method="Radau", n_gen=1, include_phi2_nu_prod=True),
            "LSODA": solve_case(sin_delta, zi, fr, method="LSODA", n_gen=1, include_phi2_nu_prod=True),
        }

    # Physical nu_R decoupling T_dec and monotone Delta N_eff hierarchy
    tdec_info = _solve_nu_r_decoupling(phi1_state, c_gr, c_gs)
    g_rho_coh, g_s_coh = float(c_gr(math.log(t_coh))), float(c_gs(math.log(t_coh)))
    g_rho_frag, g_s_frag = float(c_gr(math.log(t_frag))), float(c_gs(math.log(t_frag)))
    gs_dec = tdec_info["gstar_s_at_T_dec"]

    dneff_1gen = float(scenarios["fragmented_equilibrium_Phi1"]["Radau"]["Delta_N_eff"])
    dneff_3gen_dist = float(
        solve_case(sin_delta, z_frag, 1.0, method="Radau", n_gen=3, include_phi2_nu_prod=True)["Delta_N_eff"]
    )
    dneff_3fd_coh = 3.0 * (GS_NU_DEC / g_s_coh) ** (4.0 / 3.0)
    dneff_3fd_frag = 3.0 * (GS_NU_DEC / g_s_frag) ** (4.0 / 3.0)
    dneff_3fd_tdec = 3.0 * (GS_NU_DEC / gs_dec) ** (4.0 / 3.0)
    dneff_3fd_sm = 3.0 * (GS_NU_DEC / G_LIGHT) ** (4.0 / 3.0)

    # Gauge thermalization rates using exact g*_rho(T) in H!
    def _gauge_relax_over_h(temp: float, g_rho_val: float) -> tuple[float, float]:
        z = m1 / temp
        n_eq_phi1 = 4.0 * (m1 * m1 * temp / (2.0 * PI * PI)) * float(kve(2, z)) * math.exp(-z)
        gam_ann = gam_fn(z) * (m1 ** 4)
        gamma_gauge = 2.0 * gam_ann / n_eq_phi1
        h_rad = math.sqrt(PI * PI * g_rho_val / 90.0) * (temp * temp) / MP
        h_tot = math.sqrt(2.0) * h_rad
        return float(gamma_gauge / h_rad), float(gamma_gauge / h_tot)

    gr_coh, gt_coh = _gauge_relax_over_h(t_coh, g_rho_coh)
    gr_frag, gt_frag = _gauge_relax_over_h(t_frag, g_rho_frag)

    # Baryon survival check across entire 24-variant + no-2to2 T_frag stress grid
    tfrag_min = float(reheat_data["tfrag_2to2_sensitivity"]["T_frag_min_GeV"])
    tfrag_max = float(reheat_data["tfrag_2to2_sensitivity"]["T_frag_max_GeV"])
    eta_base = float(scenarios["fragmented_equilibrium_Phi1"]["Radau"]["eta_B"])
    eta_lo = solve_case(sin_delta, m1 / tfrag_min, 1.0, method="Radau")["eta_B"]
    eta_hi = solve_case(sin_delta, m1 / tfrag_max, 1.0, method="Radau")["eta_B"]
    stress_eta_shift = max(abs(eta_lo / eta_base - 1.0), abs(eta_hi / eta_base - 1.0))

    # Diagnostic ablations (phi2_washout=False and massless VL thresholds)
    solve_no_p2, _, _, _ = _make_boltzmann_runner(phi1_state, c_gr, c_gs, c_dgs, gam_fn, include_phi2_washout=False)
    eta_no_p2 = solve_no_p2(sin_delta, z_frag, 1.0, method="Radau")["eta_B"]
    gam_massless, _ = _build_gamma_spline(g2, gy, m1, m_d, m_q, m2, massive_thresholds=False)
    solve_massless, _, _, _ = _make_boltzmann_runner(phi1_state, c_gr, c_gs, c_dgs, gam_massless, include_phi2_washout=True)
    eta_massless_vl = solve_massless(sin_delta, z_frag, 1.0, method="Radau")["eta_B"]

    return {
        "parameter_sha256": PARAMETER_SHA256,
        "phi1_state": phi1_state,
        "phi1_state_sha256": phi1_state_sha256,
        "phi2_washout_included": True,
        "vl_massive_thresholds_included": True,
        "gstar_rho_used_in_H": True,
        "annihilation_table_max_rel_err": ann_err,
        "canonical_sin_delta": sin_delta,
        "four_way_relative_spread": four_way_spread,
        "eps_CP_unit_sin_delta": eps_unit,
        "eps_CP_canonical": eps_unit * sin_delta,
        "Gamma_Phi1_total_GeV": width1,
        "BR_Phi1_to_L_nuR": branch1,
        "gstar_rho_coh": g_rho_coh,
        "gstar_s_coh": g_s_coh,
        "gstar_rho_frag": g_rho_frag,
        "gstar_s_frag": g_s_frag,
        "T_dec_nuR_GeV": tdec_info["T_dec_nuR_GeV"],
        "gstar_rho_at_T_dec": tdec_info["gstar_rho_at_T_dec"],
        "gstar_s_at_T_dec": tdec_info["gstar_s_at_T_dec"],
        "phi1_gauge_relaxation_over_H_rad_coh": gr_coh,
        "phi1_gauge_relaxation_over_H_total_coh": gt_coh,
        "phi1_gauge_relaxation_over_H_rad_frag": gr_frag,
        "phi1_gauge_relaxation_over_H_total_frag": gt_frag,
        "Delta_N_eff_1gen_frag": dneff_1gen,
        "Delta_N_eff_3gen_distributed_frag": dneff_3gen_dist,
        "Delta_N_eff_3gen_full_FD_coh": dneff_3fd_coh,
        "Delta_N_eff_3gen_full_FD_frag": dneff_3fd_frag,
        "Delta_N_eff_3gen_full_FD_Tdec": dneff_3fd_tdec,
        "Delta_N_eff_3gen_full_FD_SM_axion": dneff_3fd_sm,
        "tfrag_stress_baryon_survival_max_rel_shift": stress_eta_shift,
        "ablation_diagnostics": {
            "eta_B_without_phi2_washout": eta_no_p2,
            "phi2_washout_suppression_factor": eta_base / eta_no_p2,
            "eta_B_with_massless_VL_thresholds": eta_massless_vl,
            "massive_VL_threshold_rel_shift": abs(eta_base / eta_massless_vl - 1.0),
        },
        **scenarios,
        "symmetry": "Z3_lep",
        "majorana_operator_charge_mod3": 2,
        "m_beta_beta": 0,
        "scope": (
            "full Phi_1 + Phi_2 washout and massive Q/D/Phi_2 gauge-annihilation thresholds, "
            "g*_rho(T) in H, high-order spline over z in [1e-5, 60], 4-way (coh/frag)x(eq/empty) "
            "Radau+LSODA cross-checked, and physical nu_R decoupling T_dec"
        ),
    }
