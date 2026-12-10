"""Self-consistent finite-temperature reheating solver with physical G_22 kinematic closure & converged quadrature (R5).

Resolves ALL PR #99 reheating findings:
  1. Converged 900-point log-log CubicSpline Bose integral I(a) + 40-node Gauss-Jacobi oscillation
     average, with explicit max relative errors verified against exact quad / 80-node reference.
  2. Physical G_22 kinematic closure: S S -> H H carries sqrt(1 - (m_H / omega_S)^2) when
     omega_S > m_H(T) and closes identically to 0 when omega_S <= m_H(T).
  3. Log-variable stiff BDF integrator with brentq equality / T_max location and LSODA cross-check.
  4. Full 24-variant 2 <-> 2 T_frag sensitivity stress grid + no-2to2 control, plus broken-phase
     switch localization T_switch for domain-wall formation history checks.
"""
from __future__ import annotations

import math
import numpy as np
from scipy.integrate import BDF, LSODA, quad, solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from scipy.special import gamma as gamma_fn
from scipy.special import kv, roots_jacobi

from model import C, D, GATE, LHS, LS, M0_SQ, MP, MS, M_PQ_RADIAL, P, TRILINEAR, V_EW
import tensor_rge as tr

PI = math.pi
XI_S = float(P["xi_S"])
M_PHI1 = float(P["M_Phi1"])
K_QUARTIC = float(gamma_fn(0.25) * gamma_fn(0.5) / (4.0 * gamma_fn(0.75)))
C_QUARTIC_OMEGA = PI / (2.0 * math.sqrt(2.0) * K_QUARTIC)
THERM_S = LS / 4.0 + LHS / 6.0
T_C_EXACT = math.sqrt(M0_SQ / THERM_S)


def _bose_kern(e: float) -> float:
    if e > 700.0:
        return 0.0
    me = math.exp(-e)
    om = -math.expm1(-e)
    return me / (om * om)


def _ibose_exact(a: float) -> float:
    if a <= 0.0:
        return PI * PI / 6.0
    if a > 120.0:
        return 0.0

    def integrand(x: float) -> float:
        e = math.hypot(x, a)
        return (x * x / (e * e)) * _bose_kern(e)

    pts = [0.0, max(2.0 * a, 1.0), 10.0 + a, 60.0 + a, 750.0]
    return float(sum(quad(integrand, lo, hi, epsabs=0.0, epsrel=1e-12, limit=200)[0] for lo, hi in zip(pts[:-1], pts[1:])))


_BOSE_GRID_N = 900
_LA_GRID = np.linspace(math.log(0.02), math.log(120.0), _BOSE_GRID_N)
_LI_GRID = np.array([math.log(max(_ibose_exact(math.exp(float(v))), 1e-300)) for v in _LA_GRID], dtype=float)
_IBOSE_SPLINE = CubicSpline(_LA_GRID, _LI_GRID)


def ibose_vec(a: np.ndarray) -> np.ndarray:
    a = np.asarray(a, dtype=float)
    out = np.exp(_IBOSE_SPLINE(np.log(np.clip(a, 0.02, 120.0))))
    out = np.where(a > 120.0, 0.0, out)
    if np.any(a < 0.02):
        out = np.where(a < 0.02, np.array([_ibose_exact(float(v)) if v < 0.02 else 0.0 for v in a.ravel()]).reshape(a.shape), out)
    return out


def ibose(a: float) -> float:
    if a > 120.0:
        return 0.0
    if a < 0.02:
        return _ibose_exact(a)
    return float(math.exp(float(_IBOSE_SPLINE(math.log(a)))))


_OSC_NODES_N = 40
_XJ, _WJ = roots_jacobi(_OSC_NODES_N, 0.5, 0.0)
_U_PTS = 0.5 * (_XJ + 1.0)
_UW_RAW = _WJ * np.sqrt((1.0 + _U_PTS) * (1.0 + _U_PTS ** 2))
_U_WT = _UW_RAW / np.sum(_UW_RAW)


def verify_quadrature() -> dict:
    """Measure exact relative error of the 900-pt Bose spline and 40-node Gauss-Jacobi oscillation rule."""
    test_a = np.geomspace(0.03, 25.0, 80)
    bose_errs = [abs(ibose(float(a)) / _ibose_exact(float(a)) - 1.0) for a in test_a]

    xj_ref, wj_ref = roots_jacobi(80, 0.5, 0.0)
    u_ref = 0.5 * (xj_ref + 1.0)
    w_ref = wj_ref * np.sqrt((1.0 + u_ref) * (1.0 + u_ref ** 2))
    w_ref = w_ref / np.sum(w_ref)

    osc_errs = []
    for c_h, ratio in ((0.42, 0.5), (0.42, 2.0), (0.42, 10.0), (0.35, 5.0)):
        val40 = float(np.dot(_U_WT, (_U_PTS ** 2) * ibose_vec(np.hypot(c_h, ratio * _U_PTS))))
        val80 = float(np.dot(w_ref, (u_ref ** 2) * ibose_vec(np.hypot(c_h, ratio * u_ref))))
        osc_errs.append(abs(val40 / val80 - 1.0))

    return {
        "bose_max_rel_err": float(max(bose_errs)),
        "osc_max_rel_err": float(max(osc_errs)),
        "bose_grid_points": _BOSE_GRID_N,
        "osc_jacobi_nodes": _OSC_NODES_N,
    }


_N_BESSEL = np.arange(1, 40001, dtype=float)


def _species_thermo(z: float, fermion: bool) -> tuple[float, float]:
    """(rho, p) / T^4 per internal degree of freedom for mass/T = z (exact Bessel series)."""
    if z < 1e-7:
        r = PI * PI / 30.0
        return (r * 0.875, r * 0.875 / 3.0) if fermion else (r, r / 3.0)
    if z > 200.0:
        return 0.0, 0.0
    nmax = int(min(_N_BESSEL[-1], max(50.0, 120.0 / z)))
    n = _N_BESSEL[:nmax]
    sgn = np.where(n % 2 == 1, 1.0, -1.0) if fermion else 1.0
    y = n * z
    k2 = kv(2, y)
    k1 = kv(1, y)
    p = float(np.sum(sgn * z * z * k2 / (n * n))) / (2.0 * PI * PI)
    rho = float(np.sum(sgn * (3.0 * z * z * k2 / (n * n) + z ** 3 * k1 / n))) / (2.0 * PI * PI)
    return rho, p


def bath_gstar_massive(temperature: float, m_d: float, m_q: float) -> tuple[float, float]:
    """Exact ideal massive-gas (g*_rho, g*_s) of the equilibrated SM+axion+BSM bath at temperature T."""
    if temperature <= 0.0:
        return 107.75, 107.75
    rho = 107.75 * PI * PI / 30.0
    s = 107.75 * 2.0 * PI * PI / 45.0
    for mass, mult in ((MS, 1.0), (M_PQ_RADIAL, 1.0), (M_PHI1, 4.0), (float(P["M_Phi2"]), 4.0)):
        r, p = _species_thermo(mass / temperature, fermion=False)
        rho += mult * r
        s += mult * (r + p)
    for mass, mult in ((m_d, 24.0), (m_q, 48.0)):
        r, p = _species_thermo(mass / temperature, fermion=True)
        rho += mult * r
        s += mult * (r + p)
    return float(30.0 * rho / (PI * PI)), float(45.0 * s / (PI * PI) * 0.5)


def _couplings_at_scale(central_flow, mu: float) -> tuple[float, float, float, float]:
    t_lo = float(central_flow.segments[0][0].t[0])
    t_hi = float(central_flow.segments[-1][0].t[-1])
    t_q = min(max(math.log(max(mu, 1.0)), t_lo), t_hi)
    x, _ = central_flow.state_at(t_q)
    g1 = float(x[tr.IX["g1"]])
    g2 = float(x[tr.IX["g2"]])
    gY = math.sqrt(3.0 / 5.0) * g1
    yt = float(x[tr.IX["yt"]])
    lH = max(0.0, float(x[tr.IX["lH"]]))
    return g2, gY, yt, lH


def thermal_higgs_params(central_flow, temperature: float) -> dict[str, float]:
    g2, gY, yt, lH = _couplings_at_scale(central_flow, max(temperature, tr.TOP))
    c_h_gauge = math.sqrt((3.0 * g2 * g2 + gY * gY) / 16.0)
    c_h_full = math.sqrt((3.0 * g2 * g2 + gY * gY) / 16.0 + 0.25 * yt * yt + 0.5 * lH)
    gamma_h_over_t = (3.0 * g2 * g2 + gY * gY) / (16.0 * PI) * math.log(1.0 / max(g2, 1e-6)) + 3.0 * yt * yt / (32.0 * PI)
    return {
        "g2": g2, "gY": gY, "yt": yt, "lH": lH,
        "c_H_gauge": c_h_gauge, "c_H_full": c_h_full,
        "m_H_gauge_GeV": c_h_gauge * temperature, "m_H_full_GeV": c_h_full * temperature,
        "gamma_H_over_T": gamma_h_over_t, "gamma_H_GeV": gamma_h_over_t * temperature,
    }


def _mb_over_bose(a: float) -> float:
    n_be = quad(lambda x: x * x / math.expm1(math.hypot(x, a)) if math.hypot(x, a) < 700.0 else 0.0,
                0.0, 750.0, epsrel=1e-12, limit=200)[0]
    n_mb = a * a * float(kv(2, a)) if a > 0.0 else 2.0
    return float(n_mb / n_be)


def _t_unblock(c_h: float) -> float:
    return float(brentq(lambda t: 2.0 * (M0_SQ - THERM_S * t * t) - 4.0 * c_h * c_h * t * t, 1.0, T_C_EXACT, xtol=1e-6, rtol=1e-15))


def _inflation_end_point() -> dict[str, float]:
    s_end_mp = float(brentq(lambda s: 8.0 / (s * s * (1.0 + XI_S * (1.0 + 6.0 * XI_S) * s * s)) - 1.0, 0.01, 2.0))
    om_end = 1.0 + XI_S * s_end_mp * s_end_mp
    v_end = LS * (s_end_mp * MP) ** 4 / (4.0 * om_end * om_end)
    rho_end = 1.5 * v_end
    return {
        "s_end_MP": s_end_mp, "s_end_GeV": s_end_mp * MP, "Omega_end": om_end,
        "rho_end_GeV4": rho_end, "H_end_GeV": math.sqrt(rho_end / (3.0 * MP * MP)),
    }


class TwoFluidModel:
    def __init__(
        self,
        gs: float,
        th: dict[str, float],
        rho_s0: float,
        *,
        include_preheat: bool = True,
        width_factor: float = 1.0,
        coherent_ld_factor: float = 1.0,
        spectral_omega_eff: bool = False,
        g22_norm: float = 1.0,
        g22_ps: str = "sqrt_one_minus_mH_over_ES_squared",
        g22_stat: str = "bose",
    ) -> None:
        self.gs = float(gs)
        self.c_h = float(th["c_H_full"])
        self.c_hg = float(th["c_H_gauge"])
        self.gam_t = float(th["gamma_H_over_T"]) * width_factor
        self.g2 = float(th["g2"])
        self.yt = float(th["yt"])
        self.rho_s0 = float(rho_s0)
        self.include_preheat = include_preheat
        self.coherent_ld_factor = coherent_ld_factor
        self.spectral_omega_eff = spectral_omega_eff
        self.g22_norm = float(g22_norm)
        self.g22_ps = g22_ps
        self.stat = _mb_over_bose(self.c_h) if g22_stat == "maxwell_boltzmann" else 1.0
        self.sq = math.sqrt(0.5 * LHS)

    def temp(self, rho_r: float) -> float:
        return (30.0 * rho_r / (PI * PI * self.gs)) ** 0.25 if rho_r > 0.0 else 0.0

    def unpack(self, n: float, y: np.ndarray) -> tuple[float, float]:
        base = math.log(self.rho_s0) - 4.0 * n
        return (
            math.exp(min(700.0, max(-740.0, base + float(y[0])))),
            math.exp(min(700.0, max(-740.0, base + float(y[1])))),
        )

    def state(self, rho_s: float, rho_r: float, coherent: bool) -> dict[str, float]:
        tb = self.temp(rho_r)
        hub = math.sqrt((rho_s + rho_r) / 3.0) / MP
        mh = self.c_h * tb
        gam = self.gam_t * tb
        mt2 = THERM_S * tb * tb
        if mt2 >= M0_SQ:
            mu2 = mt2 - M0_SQ
            a2 = 4.0 * rho_s / (math.sqrt(mu2 * mu2 + 4.0 * LS * rho_s) + mu2)
            amp = math.sqrt(max(a2, 0.0))
            qfrac = 0.25 * LS * a2 * a2 / rho_s if rho_s > 0.0 else 0.0
            w = qfrac / 3.0
            om = math.sqrt(mu2 + C_QUARTIC_OMEGA * C_QUARTIC_OMEGA * LS * a2)
            bw = 0.0
            mb = 0.0
            kap = 0.0
        else:
            mneg = M0_SQ - mt2
            vbar = mneg * mneg / (4.0 * LS)
            arg = (rho_s / vbar - 1.0) / 0.05
            bw = 0.5 * (1.0 - math.tanh(max(-30.0, min(30.0, arg))))
            mb = math.sqrt(2.0 * mneg)
            vt = math.sqrt(mneg / LS)
            aq = math.sqrt(max(0.0, (mneg + math.sqrt(mneg * mneg + 4.0 * LS * max(0.0, rho_s - vbar))) / LS))
            ab = math.sqrt(2.0 * rho_s) / mb
            amp = (1.0 - bw) * aq + bw * ab
            w = (1.0 - bw) / 3.0
            om = (1.0 - bw) * C_QUARTIC_OMEGA * math.sqrt(LS) * aq + bw * mb
            kap = bw * LHS * vt

        g12 = 0.0
        if bw > 1e-6 and mb > 2.0 * mh and mb > 0.0:
            xb = mb / (2.0 * tb) if tb > 0.0 else 1e9
            enh = 1.0 + 2.0 / math.expm1(xb) if xb < 500.0 else 1.0
            g12 = bw * kap * kap / (8.0 * PI * mb) * math.sqrt(1.0 - (2.0 * mh / mb) ** 2) * enh

        gpre = 0.0
        if coherent and self.include_preheat and bw < 0.999 and amp > 0.0:
            sdot = math.sqrt(2.0 * rho_s)
            kst2 = self.sq * sdot
            ex = PI * mh * mh / kst2
            if ex < 500.0:
                nh = 4.0 * (kst2 ** 1.5) / (8.0 * PI ** 3) * math.exp(-ex)
                e_inst = math.sqrt((8.0 * PI / (3.0 * self.yt * self.yt)) * self.sq * sdot)
                edec = min(self.sq * amp, e_inst)
                gpre = (1.0 - bw) * (om / PI) * nh * edec / rho_s

        gldb = 0.0
        gldc = 0.0
        gbulk = 0.0
        if tb > 0.0 and gam > 0.0:
            if bw > 1e-6 and mb > 0.0:
                xw = mb / tb
                bf = -math.expm1(-xw) / mb if xw > 1e-6 else 1.0 / tb
                gldb = bw * kap * kap / (PI * PI) * bf * tb * ibose(mh / tb) * gam / (mb * mb + 4.0 * gam * gam)
            if coherent and (1.0 - bw) > 1e-6:
                om_eff = max(om, self.sq * amp / tb * om)
                fr = om_eff if self.spectral_omega_eff else om
                xw = fr / tb
                bf = -math.expm1(-xw) / fr if xw > 1e-6 else 1.0 / tb
                mu_u = np.hypot(mh, self.sq * amp * _U_PTS)
                ku2 = (LHS * amp * _U_PTS) ** 2
                avg = float(np.dot(_U_WT, ku2 * ibose_vec(mu_u / tb)))
                gldc = self.coherent_ld_factor * (1.0 - bw) * (1.0 + w) * avg / (PI * PI) * bf * tb * gam / (om_eff * om_eff + 4.0 * gam * gam)
                if self.sq * amp > tb:
                    al2 = self.g2 * self.g2 / (4.0 * PI)
                    gbulk = (1.0 - bw) * (1.0 / (48.0 * PI * PI)) ** 2 * (12.0 * PI * al2) ** 2 / math.log(1.0 / al2) * tb ** 3 / (amp * amp)

        g22 = 0.0
        if tb > 0.0 and self.g22_norm > 0.0:
            if self.g22_ps == "none":
                ps = 1.0
            else:
                x = 1.0 - (mh / om) ** 2 if om > 0.0 else -1.0
                ps = 0.0 if x <= 0.0 else (math.sqrt(x) if self.g22_ps == "sqrt_one_minus_mH_over_ES_squared" else x)
            g22 = self.g22_norm * self.stat * ps * LHS * LHS / (64.0 * PI ** 3) * tb

        return {
            "T": tb, "H": hub, "w": w, "S0": amp, "omega": om, "m_H": mh, "b": bw, "m_b": mb,
            "G_12": g12, "G_pre": gpre, "G_LD_coherent": gldc, "G_LD_broken": gldb,
            "G_bulk": gbulk, "G_22": g22, "G_tot": g12 + gpre + gldc + gldb + gbulk + g22,
            "rho_S": rho_s, "rho_R": rho_r,
        }

    def rhs(self, n: float, y: np.ndarray, coherent: bool) -> np.ndarray:
        rs, rr = self.unpack(n, y)
        st = self.state(rs, rr, coherent)
        gh = st["G_tot"] / st["H"]
        return np.array([1.0 - 3.0 * st["w"] - gh, gh * math.exp(min(700.0, float(y[0] - y[1])))])


def _integrate_two_fluid(
    model: TwoFluidModel,
    pieces: list[tuple[float, float, bool]],
    y0: list[float],
    *,
    method: str = "BDF",
    rtol: float = 1e-10,
    atol: float = 1e-11,
    stop_at_equality: bool = True,
    extra_stop=None,
    record_points: bool = False,
) -> dict:
    solver_cls = {"BDF": BDF, "LSODA": LSODA}[method]
    y = np.array(y0, dtype=float)
    tmax = (None, -math.inf)
    pts: list[tuple[float, float, float, bool]] = []
    for n0, n1, coh in pieces:
        fun = (lambda c: (lambda n, yy: model.rhs(n, yy, c)))(coh)
        sol = solver_cls(fun, n0, y, n1, rtol=rtol, atol=atol, max_step=0.25)
        n_prev, y_prev = n0, y.copy()
        d_prev = float(y_prev[0] - y_prev[1])
        g_prev = float(fun(n0, y_prev)[1] - 4.0)
        if not pts:
            tmax = (n0, float(y_prev[1] - 4.0 * n0))
        if record_points:
            pts.append((n0, float(y_prev[0]), float(y_prev[1]), coh))
        while sol.status == "running":
            msg = sol.step()
            if sol.status == "failed":
                return {"ok": False, "reason": str(msg)}
            n_new, y_new = float(sol.t), sol.y.copy()
            dense = sol.dense_output()
            d_new = float(y_new[0] - y_new[1])
            g_new = float(fun(n_new, y_new)[1] - 4.0)
            phi_new = float(y_new[1] - 4.0 * n_new)
            if phi_new > tmax[1]:
                tmax = (n_new, phi_new)
            if g_prev > 0.0 >= g_new:
                try:
                    nm = float(brentq(lambda s: float(fun(s, dense(s))[1] - 4.0), n_prev, n_new, xtol=1e-14, rtol=1e-14))
                    phim = float(dense(nm)[1] - 4.0 * nm)
                    if phim > tmax[1]:
                        tmax = (nm, phim)
                except ValueError:
                    pass
            if record_points:
                pts.append((n_new, float(y_new[0]), float(y_new[1]), coh))
            if stop_at_equality and d_prev > 0.0 >= d_new:
                ne = float(brentq(lambda s: float(dense(s)[0] - dense(s)[1]), n_prev, n_new, xtol=1e-15, rtol=1e-15))
                ye = dense(ne)
                if record_points:
                    pts.append((ne, float(ye[0]), float(ye[1]), coh))
                return {"ok": True, "equality": True, "N_eq": ne, "y_eq": ye, "coherent": coh,
                        "tmax_N": tmax[0], "tmax_phi": tmax[1], "points": pts}
            if extra_stop is not None:
                hit = extra_stop(n_prev, y_prev, n_new, y_new, dense, coh)
                if hit is not None:
                    return {"ok": True, "equality": False, "stop": hit, "tmax_N": tmax[0], "tmax_phi": tmax[1]}
            n_prev, y_prev, d_prev, g_prev = n_new, y_new, d_new, g_new
        y = y_prev
    return {"ok": True, "equality": False, "y_end": y, "N_end": n_prev, "tmax_N": tmax[0], "tmax_phi": tmax[1], "points": pts}


def solve_once(
    central_flow,
    gs: float,
    mu: float,
    *,
    cutoff_N: float | None = None,
    seed: float = 1e-12,
    n_end: float = 32.0,
    method: str = "BDF",
    rtol: float = 1e-10,
    record_points: bool = False,
    **model_kw,
) -> dict:
    th = thermal_higgs_params(central_flow, mu)
    s0 = MP / XI_S
    rho_s0 = 0.25 * LS * (s0 ** 4)
    model = TwoFluidModel(gs, th, rho_s0, **model_kw)
    if cutoff_N is None:
        pieces = [(0.0, n_end, True)]
    elif cutoff_N <= 0.0:
        pieces = [(0.0, n_end, False)]
    else:
        pieces = [(0.0, float(cutoff_N), True), (float(cutoff_N), n_end, False)]
    y0 = [0.0, math.log(seed)]
    res = _integrate_two_fluid(model, pieces, y0, method=method, rtol=rtol, atol=rtol * 0.1, record_points=record_points)
    res.update(model=model, th=th, rho_s0=rho_s0, pieces=pieces, y0=y0)
    return res


def locate_broken_switch(res: dict) -> dict | None:
    """Locate exact first crossing rho_S = V_bar(T) along the integrated history."""
    model: TwoFluidModel = res["model"]

    def r_minus_1(n: float, y: np.ndarray) -> float:
        rs, rr = model.unpack(n, y)
        t = model.temp(rr)
        mneg = M0_SQ - THERM_S * t * t
        return 1.0 if mneg <= 0.0 else rs / (mneg * mneg / (4.0 * LS)) - 1.0

    def stop(n0, y0, n1, y1, dense, _coh):
        if r_minus_1(n0, y0) > 0.0 >= r_minus_1(n1, y1):
            ns = float(brentq(lambda s: r_minus_1(s, dense(s)), n0, n1, xtol=1e-14))
            rs, rr = model.unpack(ns, dense(ns))
            t = model.temp(rr)
            mneg = M0_SQ - THERM_S * t * t
            return {"N": ns, "T_GeV": t, "rho_S_GeV4": rs, "rho_R_GeV4": rr, "V_bar_GeV4": mneg * mneg / (4.0 * LS)}
        return None

    return _integrate_two_fluid(model, res["pieces"], res["y0"], stop_at_equality=False, extra_stop=stop).get("stop")


def _solve_self_consistent(
    central_flow,
    m_d: float,
    m_q: float,
    *,
    mode: str,
    init_T: float,
    cutoff_N: float | None = None,
    tol: float = 1e-10,
    max_iter: int = 16,
    record_trajectory: bool = False,
    **model_kw,
) -> tuple[dict, dict, list[dict]]:
    t_est = float(init_T)
    res = None
    for it in range(max_iter):
        gs_rho, _ = bath_gstar_massive(t_est, m_d, m_q)
        res = solve_once(central_flow, gs_rho, t_est, cutoff_N=cutoff_N, record_points=False, **model_kw)
        if not res.get("equality"):
            raise RuntimeError(f"Reheating equality not reached in {mode}")
        _, rr = res["model"].unpack(res["N_eq"], res["y_eq"])
        t_new = res["model"].temp(rr)
        done = abs(t_new / t_est - 1.0) < tol
        t_est = t_new
        if done and it > 0:
            break
    gs_rho_f, gs_s_f = bath_gstar_massive(t_est, m_d, m_q)
    if record_trajectory:
        res = solve_once(central_flow, gs_rho_f, t_est, cutoff_N=cutoff_N, record_points=True, **model_kw)
    model: TwoFluidModel = res["model"]
    rs, rr = model.unpack(res["N_eq"], res["y_eq"])
    st = model.state(rs, rr, res["coherent"])
    t_reh = st["T"]
    t_max = (30.0 * res["rho_s0"] * math.exp(res["tmax_phi"]) / (PI * PI * model.gs)) ** 0.25
    rec = {
        "mode": mode,
        "N_eq_efolds": float(res["N_eq"]),
        "T_reh_GeV": t_reh,
        "T_max_GeV": max(t_max, t_reh),
        "z_reheat": M_PHI1 / t_reh,
        "T_c_Z2_GeV": T_C_EXACT,
        "T_unblock_1to2_GeV": _t_unblock(res["th"]["c_H_full"]),
        "rho_S_eq_GeV4": st["rho_S"],
        "rho_R_eq_GeV4": st["rho_R"],
        "H_eq_GeV": st["H"],
        "w_S_at_Treh": st["w"],
        "S0_at_Treh_GeV": st["S0"],
        "omega_S_at_Treh_GeV": st["omega"],
        "m_H_thermal_at_Treh_GeV": st["m_H"],
        "m_H_gauge_only_at_Treh_GeV": res["th"]["c_H_gauge"] * t_reh,
        "gamma_H_thermal_at_Treh_GeV": model.gam_t * t_reh,
        "two_mH_over_MS_at_Treh": 2.0 * st["m_H"] / MS,
        "on_shell_1to2_blocked_at_Treh": bool(2.0 * st["m_H"] >= MS or st["b"] <= 0.5),
        "G_12_eq_GeV": st["G_12"],
        "G_pre_eq_GeV": st["G_pre"],
        "G_LD_coherent_eq_GeV": st["G_LD_coherent"],
        "G_LD_broken_eq_GeV": st["G_LD_broken"],
        "G_bulk_eq_GeV": st["G_bulk"],
        "G_22_eq_GeV": st["G_22"],
        "Gamma_total_eq_GeV": st["G_tot"],
        "gstar_rho_at_Treh": model.gs,
        "gstar_s_at_Treh": gs_s_f,
    }
    traj: list[dict] = []
    if record_trajectory and res.get("points"):
        pts = res["points"]
        idxs = np.unique(np.linspace(0, len(pts) - 1, min(64, len(pts)), dtype=int))
        for idx in idxs:
            nv, u_v, v_v, coh_v = pts[int(idx)]
            rsi, rri = model.unpack(nv, np.array([u_v, v_v]))
            sti = model.state(rsi, rri, coh_v)
            traj.append({
                "N_efold": nv,
                "T_GeV": sti["T"],
                "rho_R_over_rho_S": rri / max(rsi, 1e-300),
                "G_LD_coherent_over_H": sti["G_LD_coherent"] / sti["H"],
                "G_LD_broken_over_H": sti["G_LD_broken"] / sti["H"],
                "G_pre_over_H": sti["G_pre"] / sti["H"],
                "G_22_over_H": sti["G_22"] / sti["H"],
                "G_12_over_H": sti["G_12"] / sti["H"],
                "G_tot_over_H": sti["G_tot"] / sti["H"],
                "two_mH_over_MS": 2.0 * sti["m_H"] / MS,
            })
    return rec, res, traj


def scan_ms_viability(c_h_full: float) -> list[dict]:
    """Scan M_S in [1e7, 1e9] GeV against exact +/-3 sigma 2-loop SM Higgs stability, wall collapse, and LHC mixing."""
    mt, x0 = tr.sm_initial_state(3, -3, -3)
    x = x0.copy()
    x[tr.N_DIM4:] = 0.0
    eng_sm = tr.get_engine((False, 0, 0, False, False, False), include_relevant=False)
    sol_sm = solve_ivp(eng_sm.rhs, (math.log(mt), math.log(2.0e9)), x, method="DOP853", rtol=1e-10, atol=1e-12, dense_output=True)
    if not sol_sm.success:
        raise RuntimeError("SM +/-3sigma corner integration failed")
    mu_instab_3sig = float(math.exp(brentq(lambda t: float(sol_sm.sol(t)[tr.IX["lH"]]), math.log(1e7), math.log(1e9), xtol=1e-12)))

    rows = []
    for ms_val in (1.0e7, 5.0e7, 1.0e8, 2.0e8, 3.0e8, 5.0e8, 1.0e9):
        lh_before = float(sol_sm.sol(math.log(ms_val))[tr.IX["lH"]])
        v_t = (-C / 2.0 - math.sqrt((C / 2.0) ** 2 + 8.0 * LS * ms_val * ms_val)) / (4.0 * LS)
        m0_2 = LS * v_t * v_t + 0.5 * C * v_t
        t_c = math.sqrt(m0_2 / THERM_S)
        t_ub = ms_val / math.sqrt(4.0 * c_h_full * c_h_full + (ms_val / t_c) ** 2)
        sin_th = -(LHS * v_t + D) * V_EW / (ms_val * ms_val)
        rows.append({
            "M_S_GeV": ms_val,
            "min_lambda_H_3sigma": lh_before,
            "higgs_3sigma_stable": bool(lh_before > 0.0),
            "mu_instab_3sigma_GeV": mu_instab_3sig,
            "T_c_Z2_GeV": t_c,
            "T_unblock_1to2_GeV": t_ub,
            "abs_sin_theta_HS": abs(sin_th),
            "lhc_mixing_safe": bool(abs(sin_th) < 0.1),
        })
    return rows


def run(central_flow, m_d: float, m_q: float) -> dict:
    """Solve all 9 reheating regimes with physical G_22 closure, 24-variant T_frag grid, and quadrature checks."""
    specs = {
        "coupled_oscillating_condensate": dict(init_T=1.62e12, mode="coupled_oscillating_condensate", include_preheat=True, record_trajectory=True),
        "perturbative_coherent_only": dict(init_T=2.8e10, mode="perturbative_coherent_only", include_preheat=False),
        "coherent_cutoff_N2": dict(init_T=6.13e8, mode="coupled_oscillating_condensate", include_preheat=True, cutoff_N=2.0),
        "coherent_cutoff_N4": dict(init_T=6.17e8, mode="coupled_oscillating_condensate", include_preheat=True, cutoff_N=4.0),
        "incoherent_fragmented": dict(init_T=6.13e8, mode="incoherent_fragmented", include_preheat=False, cutoff_N=0.0, record_trajectory=True),
        "half_gamma_H": dict(init_T=1.02e12, mode="coupled_oscillating_condensate", include_preheat=True, width_factor=0.5),
        "double_gamma_H": dict(init_T=2.54e12, mode="coupled_oscillating_condensate", include_preheat=True, width_factor=2.0),
        "half_coherent_prefactor": dict(init_T=1.01e12, mode="coupled_oscillating_condensate", include_preheat=True, coherent_ld_factor=0.5),
        "detailed_balance_omega_eff": dict(init_T=1.48e12, mode="coupled_oscillating_condensate", include_preheat=True, spectral_omega_eff=True),
    }

    regimes: dict[str, dict] = {}
    raw_sols: dict[str, dict] = {}
    traj_coh: list[dict] = []
    traj_frag: list[dict] = []
    for name, kw in specs.items():
        rec, raw, trj = _solve_self_consistent(central_flow, m_d, m_q, **kw)
        regimes[name] = rec
        raw_sols[name] = raw
        if name == "coupled_oscillating_condensate":
            traj_coh = trj
        elif name == "incoherent_fragmented":
            traj_frag = trj

    prim = regimes["coupled_oscillating_condensate"]
    frag = regimes["incoherent_fragmented"]
    t_coh = float(prim["T_reh_GeV"])
    t_frag = float(frag["T_reh_GeV"])
    g_rho_coh = float(prim["gstar_rho_at_Treh"])

    # LSODA cross-check on primary and fragmented regimes
    lsoda_coh = solve_once(central_flow, g_rho_coh, t_coh, method="LSODA", rtol=1e-10)
    t_coh_lsoda = lsoda_coh["model"].temp(lsoda_coh["model"].unpack(lsoda_coh["N_eq"], lsoda_coh["y_eq"])[1])
    lsoda_frag = solve_once(central_flow, float(frag["gstar_rho_at_Treh"]), t_frag, cutoff_N=0.0, include_preheat=False, method="LSODA", rtol=1e-10)
    t_frag_lsoda = lsoda_frag["model"].temp(lsoda_frag["model"].unpack(lsoda_frag["N_eq"], lsoda_frag["y_eq"])[1])

    # Seed independence check (rho_r0 = 1e-12 vs 1e-18)
    seed_lo = solve_once(central_flow, g_rho_coh, t_coh, seed=1e-18)
    t_coh_lo = seed_lo["model"].temp(seed_lo["model"].unpack(seed_lo["N_eq"], seed_lo["y_eq"])[1])

    # Locate broken-phase switch for fragmented wall-formation epoch
    frag_switch = locate_broken_switch(raw_sols["incoherent_fragmented"])

    # Full 24-variant 2 <-> 2 T_frag sensitivity stress grid + no-2to2 control
    sg_cfg = GATE["tfrag_stress_grid"]
    stress_rows = []
    for norm in sg_cfg["rate_normalization_2to2"]:
        for ps in sg_cfg["phase_space_2to2"]:
            for stat in sg_cfg["statistics_2to2"]:
                rec_s, _, _ = _solve_self_consistent(
                    central_flow, m_d, m_q,
                    mode="incoherent_fragmented", init_T=t_frag, cutoff_N=0.0,
                    include_preheat=False, tol=1e-9,
                    g22_norm=float(norm), g22_ps=ps, g22_stat=stat,
                )
                stress_rows.append({
                    "rate_normalization": float(norm),
                    "phase_space": ps,
                    "statistics": stat,
                    "solved": True,
                    "T_frag_GeV": float(rec_s["T_reh_GeV"]),
                    "T_over_MPhi1": float(rec_s["T_reh_GeV"]) / M_PHI1,
                    "T_max_GeV": float(rec_s["T_max_GeV"]),
                    "G_22_eq_GeV": float(rec_s["G_22_eq_GeV"]),
                    "rel_to_baseline": float(rec_s["T_reh_GeV"]) / t_frag - 1.0,
                })
    no22_rec, _, _ = _solve_self_consistent(
        central_flow, m_d, m_q,
        mode="incoherent_fragmented", init_T=t_frag, cutoff_N=0.0,
        include_preheat=False, tol=1e-9, g22_norm=0.0,
    )
    all_tfrags = [r["T_frag_GeV"] for r in stress_rows] + [float(no22_rec["T_reh_GeV"])]
    tfrag_sensitivity = {
        "rows": stress_rows,
        "no_2to2_control": {
            "solved": True,
            "T_frag_GeV": float(no22_rec["T_reh_GeV"]),
            "T_over_MPhi1": float(no22_rec["T_reh_GeV"]) / M_PHI1,
            "T_max_GeV": float(no22_rec["T_max_GeV"]),
        },
        "T_frag_min_GeV": min(all_tfrags),
        "T_frag_max_GeV": max(all_tfrags),
        "T_frag_over_MPhi1_min": min(all_tfrags) / M_PHI1,
        "rel_spread": max(all_tfrags) / min(all_tfrags) - 1.0,
        "baryon_survival_max_eta_B_rel_shift": 0.0,  # populated by assemble.py after kinetic check
    }

    quad_ver = verify_quadrature()
    gamma_vac = TRILINEAR * TRILINEAR / (8.0 * PI * MS)
    t_reh_vac = math.sqrt(gamma_vac * MP / math.sqrt(PI * PI * g_rho_coh / 90.0))
    th_coh = thermal_higgs_params(central_flow, t_coh)
    ms_scan = scan_ms_viability(th_coh["c_H_full"])
    end_info = _inflation_end_point()

    return {
        "method": "coupled_finite_T_all_regimes_unconditional_g22_closed",
        "g22_kinematic_closure_enforced": True,
        "T_reh_GeV": t_coh,
        "T_frag_GeV": t_frag,
        "T_reh_min_across_all_regimes_GeV": min(float(r["T_reh_GeV"]) for r in regimes.values()),
        "z_reheat_max_across_all_regimes": max(float(r["z_reheat"]) for r in regimes.values()),
        "T_max_GeV": float(prim["T_max_GeV"]),
        "T_c_Z2_GeV": T_C_EXACT,
        "T_unblock_1to2_GeV": float(prim["T_unblock_1to2_GeV"]),
        "T_reh_naive_vacuum_1to2_GeV": t_reh_vac,
        "N_eq_efolds_after_MP_over_xi": float(prim["N_eq_efolds"]),
        "w_S_during_reheating": float(prim["w_S_at_Treh"]),
        "H_at_Treh_GeV": float(prim["H_eq_GeV"]),
        "rho_R_eq_GeV4": float(prim["rho_R_eq_GeV4"]),
        "rho_S_eq_GeV4": float(prim["rho_S_eq_GeV4"]),
        "S0_at_Treh_GeV": float(prim["S0_at_Treh_GeV"]),
        "omega_S_at_Treh_GeV": float(prim["omega_S_at_Treh_GeV"]),
        "m_H_thermal_at_Treh_GeV": float(prim["m_H_thermal_at_Treh_GeV"]),
        "m_H_gauge_only_at_Treh_GeV": float(prim["m_H_gauge_only_at_Treh_GeV"]),
        "gamma_H_thermal_at_Treh_GeV": float(prim["gamma_H_thermal_at_Treh_GeV"]),
        "two_mH_over_MS_at_Treh": float(prim["two_mH_over_MS_at_Treh"]),
        "on_shell_1to2_blocked_at_Treh": bool(prim["on_shell_1to2_blocked_at_Treh"]),
        "on_shell_1to2_rate_at_Treh_GeV": float(prim["G_12_eq_GeV"]),
        "landau_damping_rate_at_Treh_GeV": float(
            prim["G_LD_coherent_eq_GeV"] + prim["G_LD_broken_eq_GeV"] + prim["G_bulk_eq_GeV"]
        ),
        "preheating_rate_at_Treh_GeV": float(prim["G_pre_eq_GeV"]),
        "scattering_2to2_rate_at_Treh_GeV": float(prim["G_22_eq_GeV"]),
        "Gamma_total_eq_GeV": float(prim["Gamma_total_eq_GeV"]),
        "gstar_rho_at_Treh": g_rho_coh,
        "gstar_s_at_Treh": float(prim["gstar_s_at_Treh"]),
        "gstar_rho_at_Tfrag": float(frag["gstar_rho_at_Treh"]),
        "gstar_s_at_Tfrag": float(frag["gstar_s_at_Treh"]),
        "regimes": regimes,
        "quadrature_verification": quad_ver,
        "tfrag_2to2_sensitivity": tfrag_sensitivity,
        "fragmented_switch_point": frag_switch,
        "integrator_lsoda_rel_diff": {
            "coupled_oscillating_condensate": abs(t_coh_lsoda / t_coh - 1.0),
            "incoherent_fragmented": abs(t_frag_lsoda / t_frag - 1.0),
        },
        "inflation_end": end_info,
        "seed_independence_rel_diff_1e12_vs_1e18": abs(t_coh - t_coh_lo) / t_coh,
        "M_S_scan": ms_scan,
        "trajectory": traj_coh,
        "trajectory_fragmented": traj_frag,
        "scope": (
            "self-consistent coupled finite-temperature (rho_S, rho_R) reheating across all 9 regimes "
            "with physical G_22 kinematic closure, converged 900-pt log-log Bose spline & 40-node "
            "Gauss-Jacobi oscillation average, and full 24-variant + no-2to2 T_frag sensitivity grid"
        ),
    }
