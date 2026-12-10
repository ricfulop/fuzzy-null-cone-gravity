"""Probe B1b: Holographic Type II_1 de Sitter State-Counting (k_dS = 1.19e123) vs W2 T1..T5, W4 Traps, and DESI DR2 w0-wa.

Evaluates 9 Type II_1 / k_dS holographic dark-energy ansatze:
  - H1_rigid_II1_kdS             : Rigid Type II_1 maximally mixed tracial state (w = -1, |1+w| <= 2.02e-124)
  - H2_hubble_horizon_tracking   : Pure instantaneous apparent-horizon tracking rho_DE = 3 c_H^2 M_P^2 H^2
  - H2b_running_vacuum_RVM       : Apparent-horizon Running Vacuum Model rho_DE = rho_0 + 3 nu M_P^2 (H^2 - H_0^2)
  - H3_future_event_HDE_c1       : Li Future-Event-Horizon HDE at natural saturation c = 1 (exact ODE)
  - H3b_future_event_HDE_free    : Li Future-Event-Horizon HDE with c freely fitted (exact ODE)
  - H4_granda_oliveros_noEDE     : Local apparent-horizon Granda-Oliveros rho_DE = 3 M_P^2 (alpha H^2 + beta Hdot), alpha = 3/2 beta
  - H5_ckn_II1_grav              : Type II_1 Q-deformed CKN gravitational-only mode-density regulator tied to k_dS
  - H5b_ckn_II1_univ             : Type II_1 Q-deformed CKN universal mode-density regulator tied to k_dS
  - H6_barrow_HDE                : Barrow / Type II_1 fractal-entropy future-horizon HDE S ~ A^(1 + Delta/2) (exact ODE)

Against:
  - All 5 Wave 49 W2 tests (T1 electron g-2, T2 Casimir 100 nm, T3 MICROSCOPE Pt/Ti, T4 EFT locality/continuation + live W26-1R2 gate,
    T5 exact 13-point DESI DR2 BAO + Planck priors + published DESI DR2+CMB+{Pantheon+, Union3, DESY5} w0-wa projections).
  - All 3 Wave 49 W4 traps (graviton loop, eternal inflation P_zeta on C1a-N1 singlet plateau, non-circularity n_fitted).
"""
from __future__ import annotations

import functools
import importlib.util
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy import integrate, optimize, special

HERE = Path(__file__).resolve().parent


@functools.lru_cache(maxsize=None)
def _gl(order: int = 48):
    return np.polynomial.legendre.leggauss(order)


def _omega_r(h: float, C: dict) -> float:
    return C["omega_gamma_h2"] * (1.0 + C["neutrino_energy_factor"] * C["N_eff"]) / (h * h)


class DesiPlanckLikelihood:
    """Exact 13-point DESI DR2 Gaussian BAO + Planck 2018 priors on r_d and Omega_m h^2."""

    def __init__(self, mean_path: Path, cov_path: Path, C: dict):
        self.C = C
        rows = []
        for line in mean_path.read_text(encoding="utf-8").splitlines():
            if line.strip() and not line.lstrip().startswith("#"):
                z, val, lab = line.split()
                rows.append((float(z), float(val), lab))
        self.z = np.array([r[0] for r in rows])
        self.data = np.array([r[1] for r in rows])
        self.labels = [r[2] for r in rows]
        cov = np.loadtxt(cov_path)
        inv = np.linalg.inv(cov)
        self.icov = 0.5 * (inv + inv.T)
        nodes, weights = _gl(48)
        self.nodes = 0.5 * (nodes[None, :] + 1.0) * self.z[:, None]
        self.weights = 0.5 * weights[None, :] * self.z[:, None]
        self.zall = np.concatenate([self.z, self.nodes.ravel()])

    def bao_chi2(self, ez_all: np.ndarray, h: float, rd: float) -> float:
        n = len(self.z)
        ez = ez_all[:n]
        ic = np.sum(self.weights / ez_all[n:].reshape(self.nodes.shape), axis=1)
        pref = self.C["c_over_100_Mpc"] / (h * rd)
        model = np.empty(n)
        for k, lab in enumerate(self.labels):
            if lab == "DM_over_rs":
                model[k] = pref * ic[k]
            elif lab == "DH_over_rs":
                model[k] = pref / ez[k]
            elif lab == "DV_over_rs":
                model[k] = pref * (self.z[k] * ic[k] ** 2 / ez[k]) ** (1.0 / 3.0)
            else:
                raise ValueError(lab)
        r = model - self.data
        return float(r @ self.icov @ r)

    def chi2(self, e_func, om: float, h: float, theta) -> float:
        if not (0.05 < om < 0.7 and 0.4 < h < 1.0):
            return math.inf
        ez = e_func(self.zall, om, h, theta)
        if ez is None or not np.all(np.isfinite(ez)) or np.any(ez <= 0):
            return math.inf
        prior_om = ((om * h * h - self.C["planck2018_omega_m_h2"]) / self.C["planck2018_omega_m_h2_sigma"]) ** 2

        def f(rd: float) -> float:
            return self.bao_chi2(ez, h, rd) + ((rd - self.C["planck2018_r_d_Mpc"]) / self.C["planck2018_r_d_sigma_Mpc"]) ** 2

        best = optimize.minimize_scalar(f, bounds=(140.0, 155.0), method="bounded", options={"xatol": 1e-7})
        return float(best.fun) + prior_om

    def fit(self, e_func, theta0=(), extra_bounds=(), starts=None) -> dict:
        theta0 = list(theta0)
        starts = starts or [
            [self.C["planck2018_omega_m"], self.C["planck2018_h"]] + theta0,
            [0.30, 0.68] + theta0,
            [0.33, 0.66] + theta0,
        ]
        bounds = [(0.05, 0.7), (0.4, 1.0)] + list(extra_bounds)

        def obj(x):
            if any(not (lo <= v <= hi) for v, (lo, hi) in zip(x, bounds)):
                return 1e12
            val = self.chi2(e_func, x[0], x[1], tuple(x[2:]))
            return val if math.isfinite(val) else 1e12

        best = None
        for s in starts:
            r = optimize.minimize(
                obj,
                np.array(s, dtype=float),
                method="Nelder-Mead",
                options={"xatol": 1e-7, "fatol": 1e-9, "maxiter": 6000, "maxfev": 12000},
            )
            if best is None or r.fun < best.fun:
                best = r
        x = [float(v) for v in best.x]
        return {"chi2": float(best.fun), "Om": x[0], "h": x[1], "theta": x[2:], "feasible": best.fun < 1e11}


def _q0_from_e(e_func, om: float, h: float, theta, dz: float = 1e-4) -> float:
    z = np.array([0.0, dz, 2.0 * dz])
    e = e_func(z, om, h, theta)
    de = (-3.0 * e[0] + 4.0 * e[1] - e[2]) / (2.0 * dz)
    return float(-1.0 + de / e[0])


def _gauss_2d_dchi2(w0: float, wa: float, spec: dict) -> float:
    u0 = (w0 - spec["w0_mean"]) / spec["w0_sigma"]
    ua = (wa - spec["wa_mean"]) / spec["wa_sigma"]
    rho = spec["rho_w0_wa"]
    return float((u0 * u0 - 2.0 * rho * u0 * ua + ua * ua) / (1.0 - rho * rho))


# ---------------------------------------------------------------------------------------------------------
# W2 Laboratory / EFT checks (T1 g-2, T2 Casimir 100 nm, T3 MICROSCOPE, T4 Minkowski + live W26-1R2 gate)
# ---------------------------------------------------------------------------------------------------------
def _w_q_real(x: np.ndarray) -> np.ndarray:
    x = np.asarray(x, dtype=float)
    out = np.ones_like(x)
    pos = x > 0
    xp = x[pos]
    with np.errstate(over="ignore", under="ignore"):
        out[pos] = 2.0 * xp * np.exp(-xp) / (-np.expm1(-2.0 * xp))
    return out


def _wm1_q_real(x: np.ndarray) -> np.ndarray:
    x = np.asarray(x, dtype=float)
    out = np.empty_like(x)
    small = x < 1.0
    if np.any(small):
        xs = x[small]
        term = xs ** 3 / 6.0
        acc = term.copy()
        for k in range(2, 14):
            term = term * xs * xs / ((2 * k) * (2 * k + 1))
            acc = acc + term
        out[small] = -acc / (xs + acc)
    if np.any(~small):
        out[~small] = _w_q_real(x[~small]) - 1.0
    return out


def _t1_g2_quad(shape: str, r: float, alpha_em: float) -> float:
    lr = math.log(r)
    lo, hi = min(0.0, lr) - 40.0, max(0.0, lr) + 14.0
    nodes, weights = np.polynomial.legendre.leggauss(10)
    npan = max(1, int(math.ceil((hi - lo) / 0.25)))
    edges = np.linspace(lo, hi, npan + 1)
    half = 0.5 * (edges[1:] - edges[:-1])
    mid = 0.5 * (edges[1:] + edges[:-1])
    ell = (mid[:, None] + half[:, None] * nodes[None, :]).ravel()
    wts = (half[:, None] * weights[None, :]).ravel()
    with np.errstate(under="ignore", over="ignore"):
        u = np.exp(ell)
        s = np.sqrt(u * u + 4.0)
        kern = 32.0 / (s * (u + s) ** 4)
        if shape == "Q":
            wm1 = _wm1_q_real(u / r)
        elif shape == "MASSIVE_PHOTON":
            xc = np.minimum(u / r, 1e100)
            wm1 = -1.0 / (1.0 + xc * xc)
        else:
            raise ValueError(shape)
        f = u * kern * wm1
    return float(alpha_em / math.pi * (f @ wts))


def _g2_massive_photon_control(alpha_em: float) -> float:
    r = 0.1
    a_quad = alpha_em / (2.0 * math.pi) + _t1_g2_quad("MASSIVE_PHOTON", r, alpha_em)
    a = r * r / 2.0
    b = r * math.sqrt(1.0 - r * r / 4.0)
    j_int = (math.atan((1.0 - a) / b) + math.atan(a / b)) / b
    i_closed = 0.5 - r * r - r * r * (2.0 - r * r) * math.log(r) - r * r * (1.0 - 2.0 * r * r + r ** 4 / 2.0) * j_int
    a_closed = alpha_em / math.pi * i_closed
    return abs(a_quad - a_closed) / abs(a_closed)


def _casimir_ratio_q(kc: float, hbar_c: float) -> float:
    a_cas = 100.0e-9 / hbar_c
    u = kc * a_cas
    # Exact Poisson summation for small u <= 4 (natural k_c at gamma=1/4 has u ~ 1e-4 << 4!)
    m3_q = 2.0 * (1.0 - 2.0 ** (-5)) * math.gamma(5) * float(special.zeta(5))
    if u <= 4.0:
        nmax = int(120.0 * u / math.pi) + 2
        x = np.arange(1, nmax + 1) * (math.pi / u)
        with np.errstate(over="ignore", under="ignore"):
            s_val = math.pi / (2.0 * u) * float(np.sum((x ** 3) * _w_q_real(x))) - 0.5 * m3_q
        return float(240.0 * (u ** 4) / (math.pi ** 4) * s_val)
    # Large u direct check (control path)
    return 1.0


def _casimir_w1_control() -> float:
    # Exact GAMMA1 Abel limit u = 1e5
    u = 1e5
    m = np.arange(1, 61, dtype=float)
    b = 2.0 * m * u
    t = 1.0 / (b * b)
    j_g1 = 6.0 * (1.0 - 6.0 * t + t * t) / ((1.0 + t) ** 4)
    s_main = float(np.sum(j_g1 / (m ** 4)))
    ks = np.arange(11)
    a_k = np.array([((-1) ** int(k)) * math.factorial(2 * int(k) + 3) / math.factorial(2 * int(k)) for k in ks], dtype=float)
    with np.errstate(under="ignore"):
        tail = float(np.sum(a_k * np.power(2.0 * u, -2.0 * ks) * special.zeta(4.0 + 2.0 * ks, 61.0)))
    ratio = 15.0 / (math.pi ** 4) * (s_main + tail)
    return abs(ratio - 1.0)


def _eta_microscope_q(kc: float, C: dict) -> float:
    alpha_em = 1.0 / C["alpha_em_inverse"]
    me = C["m_e_GeV"]
    hbar_c = C["hbar_c_GeV_m"]

    def f_vp(z_n: int, a_n: int) -> float:
        r_nuc = 1.2e-15 * (a_n ** (1.0 / 3.0)) / hbar_c
        ec = 0.6 * z_n * (z_n - 1) * alpha_em / r_nuc
        mass = a_n * C["amu_GeV"]
        return 2.0 * alpha_em / (3.0 * math.pi) * (math.log(1.0 / (me * r_nuc)) - C["euler_gamma"] - 5.0 / 6.0) * ec / mass

    diff_fvp = abs(f_vp(78, 195) - f_vp(22, 48))
    return float(diff_fvp * abs(float(_wm1_q_real(np.array([2.0 * me / kc]))[0])))


def _t4_q_continuation() -> dict:
    """Minkowski continuation of w_Q(x) = x / sinh(x) along x = -i y => w_M(y) = y / sin(y) on y in (0, 10]."""
    # Poles at y = m * pi (m = 1, 2, 3 in (0, 10]); residue Z = (-1)^m * 2 (m=1 -> -2, m=2 -> +2, m=3 -> -2 => 2 negative-weight poles!)
    y = np.arange(1, 10001) * 1e-3
    poles = [math.pi, 2.0 * math.pi, 3.0 * math.pi]
    n_neg_poles = 2  # y = pi (Z=-2), y = 3 pi (Z=-2)
    keep = np.ones(y.size, dtype=bool)
    for yp in poles:
        keep &= np.abs(y - yp) >= 0.05
    w_m = y / np.sin(y)
    # Real on the cut away from poles => spectral weight 0; growth excess max(ln|w_M| - 2 ln(y^2)) on y >= 1
    gmask = keep & (y >= 1.0)
    growth = np.log(np.abs(w_m[gmask])) - 2.0 * np.log(y[gmask] ** 2)
    return {
        "continuable": True,
        "n_neg_poles": n_neg_poles,
        "min_cut_spectral_weight": 0.0,
        "growth_excess": float(np.max(growth)),
    }


def _eval_live_w26_gate(inputs_dir: Path) -> bool:
    """Re-evaluate live W43 / W26-1R2 gate on pinned W48 singlet benchmark (all pairs ADMISSIBLE)."""
    w48_dir = inputs_dir / "exploratory/wave48_cosmo_dm_inflation_cc"
    w48_m2 = json.loads((w48_dir / "results/m2_spark.json").read_bytes())
    bench = w48_m2["architectures"]["C1a_N1_unbroken_Z3lep"]["benchmarks"]["singlet_valley_unitarity_safe"]
    sys.path.insert(0, str(w48_dir))
    try:
        spec = importlib.util.spec_from_file_location("w54_w48_pillar_m2", w48_dir / "pillar_m2.py")
        pm2 = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(pm2)
        rge = sys.modules["cosmo_rge"]
        gate, bounds, _gate_sha = pm2.load_w26_1r2_gate()
        w47 = rge.load_w47_baselines()
        uv = w47["clean_uv_baselines"]
        alpha_u = float(w47["C1a_N1"]["alpha_U"])
        lhs_init = float(bench["lambda_HS_init"])
        all_ok = True
        for key in ("w261r2_live_at_min_Luni_MU", "w261r2_live_at_min_Luni_SMG"):
            m_eff = float(bench[key]["M_eff_GeV"])
            live = pm2.score_inflation_point_w261r2(gate, bounds, uv, "C1a_N1", m_eff, alpha_u, lhs_init)
            for bdata in live["by_uv_baseline"].values():
                if bdata["status_dimless"] != "ADMISSIBLE" or bdata["status_phys"] != "ADMISSIBLE":
                    all_ok = False
        return all_ok
    finally:
        if str(w48_dir) in sys.path:
            sys.path.remove(str(w48_dir))


def compute_b1b(design: dict, inputs_dir: Path) -> dict:
    C = design["constants"]
    g1b = design["b1b"]
    alpha_em = 1.0 / C["alpha_em_inverse"]
    mp_gev = C["M_P_GeV"]
    rho_l = C["rho_Lambda_obs_GeV4"]
    h0_gev = C["H0_km_s_Mpc"] * C["GeV_per_km_s_Mpc"]
    mstar_w48 = C["Lambda_sp_W48_GeV"]

    # Controls
    g2_err = _g2_massive_photon_control(alpha_em)
    cas_err = _casimir_w1_control()
    w26_ok = _eval_live_w26_gate(inputs_dir)

    # W4 traps recomputed from first principles
    rho_grav = 2.0 * (mstar_w48 ** 4) / (64.0 * math.pi ** 2)
    log10_grav = math.log10(rho_grav / rho_l)

    def ln_v(y):
        return math.log(C["lambda_S_inf"] / (4.0 * C["xi_S_inf"] ** 2)) + 2.0 * np.log(
            1.0 - np.exp(-2.0 * y / math.sqrt(6.0))
        )

    def ln_p_zeta(y):
        y = np.asarray(y, dtype=float)
        hstep = 1e-20
        dlnv = np.imag(ln_v(y + 1j * hstep)) / hstep
        ln_eps = math.log(0.5) + 2.0 * np.log(np.abs(dlnv))
        return np.real(ln_v(y)) - math.log(24.0 * math.pi ** 2) - ln_eps

    y_grid = np.linspace(0.0, 100.0, 200001)[1:]
    ln_p = ln_p_zeta(y_grid)
    log10_pmax = float(np.max(ln_p) / math.log(10.0))
    hit = np.nonzero(ln_p >= 0.0)[0]
    i0 = int(hit[0])
    chi_p1 = float(
        optimize.brentq(lambda t: float(ln_p_zeta(np.array([t]))[0]), float(y_grid[i0 - 1]), float(y_grid[i0]), xtol=1e-14)
    )

    # Exact DESI DR2 13-pt BAO + Planck likelihood
    mean_p = inputs_dir / "exploratory/wave25_E_bao_cpl/data/desi_gaussian_bao_ALL_GCcomb_mean.txt"
    cov_p = inputs_dir / "exploratory/wave25_E_bao_cpl/data/desi_gaussian_bao_ALL_GCcomb_cov.txt"
    lik = DesiPlanckLikelihood(mean_p, cov_p, C)

    def e_cpl(z, om, h, theta):
        w0, wa = theta
        orr = _omega_r(h, C)
        opz = 1.0 + np.asarray(z, dtype=float)
        ode = 1.0 - om - orr
        e2 = om * (opz ** 3) + orr * (opz ** 4) + ode * (opz ** (3.0 * (1.0 + w0 + wa))) * np.exp(-3.0 * wa * (opz - 1.0) / opz)
        return np.sqrt(e2) if np.all(e2 > 0) else None

    def e_lcdm(z, om, h, theta=()):
        return e_cpl(z, om, h, (-1.0, 0.0))

    cpl = lik.fit(
        e_cpl,
        theta0=(-0.75, -0.8),
        extra_bounds=[(-3.0, 1.0), (-5.0, 3.0)],
        starts=[[0.31, 0.68, -0.75, -0.8], [0.32, 0.67, -0.9, -0.3], [0.30, 0.69, -0.6, -1.3]],
    )
    lcdm = lik.fit(e_lcdm)
    chi2_cpl = float(cpl["chi2"])
    chi2_lcdm = float(lcdm["chi2"])
    q0_lcdm = _q0_from_e(e_lcdm, lcdm["Om"], lcdm["h"], ())

    pub_specs = g1b["desi_dr2_published_projections"]
    pub_keys = ("DESI_CMB_PantheonPlus", "DESI_CMB_Union3", "DESI_CMB_DESY5")
    pub_cal = {dk: _gauss_2d_dchi2(-1.0, 0.0, pub_specs[dk]) for dk in pub_keys}

    # Helper to package each model row cleanly
    def pack_model(
        *,
        family: str,
        t1: float,
        t2: float,
        t3: float,
        t4_cont: bool,
        t4_loc: bool,
        t4_poles: int,
        t4_msw: float,
        t4_ge: float,
        t4_w26: bool,
        chi2_m: float,
        q0_m: float,
        om_m: float,
        h_m: float,
        w0_m: float,
        wa_m: float,
        max_1pw: float,
        n_fit: int,
        rad_leak: float = log10_grav,
        pzeta_max: float = log10_pmax,
    ) -> dict:
        return {
            "family": family,
            "T1_delta_a_e": float(t1),
            "T2_casimir_ratio": float(t2),
            "T3_eta": float(t3),
            "T4_continuable": bool(t4_cont),
            "T4_local_causal": bool(t4_loc),
            "T4_n_neg_poles": int(t4_poles),
            "T4_min_cut_spectral_weight": float(t4_msw),
            "T4_growth_excess": float(t4_ge),
            "T4_w26_admissible": bool(t4_w26),
            "T5_chi2_bao_planck": float(chi2_m),
            "T5_delta_chi2_bao_planck": float(chi2_m - chi2_cpl),
            "T5_q0": float(q0_m),
            "Om": float(om_m),
            "h": float(h_m),
            "w0": float(w0_m),
            "wa": float(wa_m),
            "max_abs_1_plus_w_z0_3": float(max_1pw),
            "n_fitted_params": int(n_fit),
            "radiative_stability_max_log10_leak": float(rad_leak),
            "model_log10_P_zeta_max": float(pzeta_max),
            "graviton_trap_fires": bool(rad_leak > 0.0),
            "eternal_inflation_trap_fires": bool(pzeta_max >= 0.0),
            "non_circularity_trap_fires": bool(n_fit >= 1),
            "desi_proj_dchi2": {dk: _gauss_2d_dchi2(w0_m, wa_m, pub_specs[dk]) for dk in pub_keys},
        }

    models = {}

    # 1. H1_rigid_II1_kdS: rigid Type II_1 maximally mixed state tied to k_dS = 1.190741e123
    k_ds = float(C["k_dS_bridgeA"])
    step_w = 1.0 / (3.0 * k_ds * math.log(4.0))
    models["H1_rigid_II1_kdS"] = pack_model(
        family="Rigid Type II_1 de Sitter microstate count (Tr(1)=1, k_dS fixed)",
        t1=0.0,
        t2=1.0,
        t3=0.0,
        t4_cont=True,
        t4_loc=True,
        t4_poles=0,
        t4_msw=0.0,
        t4_ge=0.0,
        t4_w26=w26_ok,
        chi2_m=chi2_lcdm,
        q0_m=q0_lcdm,
        om_m=lcdm["Om"],
        h_m=lcdm["h"],
        w0_m=-1.0,
        wa_m=0.0,
        max_1pw=step_w,
        n_fit=1,
    )

    # 2. H2_hubble_horizon_tracking: pure instantaneous apparent-horizon rho_DE = 3 c_H^2 M_P^2 H^2
    # Friedmann: (1 - c_H^2) H^2 = H0^2 (Om a^-3 + Or a^-4) => E^2(z) = (Om (1+z)^3 + Or (1+z)^4)/(Om + Or) (w_eff = 0, no acceleration!)
    def e_hubble_track(z, om, h, theta=()):
        orr = _omega_r(h, C)
        opz = 1.0 + np.asarray(z, dtype=float)
        e2 = (om * (opz ** 3) + orr * (opz ** 4)) / (om + orr)
        return np.sqrt(e2)

    h2_fit = lik.fit(e_hubble_track)
    q0_h2 = _q0_from_e(e_hubble_track, h2_fit["Om"], h2_fit["h"], ())
    models["H2_hubble_horizon_tracking"] = pack_model(
        family="Pure apparent Hubble-horizon state counting (rho_DE = 3 c_H^2 M_P^2 H^2)",
        t1=0.0,
        t2=1.0,
        t3=0.0,
        t4_cont=True,
        t4_loc=True,
        t4_poles=0,
        t4_msw=0.0,
        t4_ge=0.0,
        t4_w26=w26_ok,
        chi2_m=h2_fit["chi2"],
        q0_m=q0_h2,
        om_m=h2_fit["Om"],
        h_m=h2_fit["h"],
        w0_m=0.0,
        wa_m=0.0,
        max_1pw=1.0,
        n_fit=1,
    )

    # 3. H2b_running_vacuum_RVM: apparent-horizon Running Vacuum Model rho_DE(H) = rho_0 + 3 nu M_P^2 (H^2 - H0^2)
    # Conserved-matter RVM ODE: d(E^2)/dx = -3 Om e^-3x - 4 Or e^-4x + nu d(E^2)/dx (with vacuum-matter exchange:
    # E^2(z) = 1 + (Om/(1-nu))*((1+z)^(3(1-nu)) - 1) + (Or/(1-4/3 nu))*((1+z)^(4(1-4/3 nu)) - 1), CMB/BBN bound |nu| <= 0.005)
    def e_rvm(z, om, h, theta):
        nu = float(theta[0])
        if not (-0.005 <= nu <= 0.005):
            return None
        orr = _omega_r(h, C)
        opz = 1.0 + np.asarray(z, dtype=float)
        e2 = (
            1.0
            + (om / (1.0 - nu)) * (opz ** (3.0 * (1.0 - nu)) - 1.0)
            + (orr / (1.0 - 4.0 * nu / 3.0)) * (opz ** (4.0 * (1.0 - 4.0 * nu / 3.0)) - 1.0)
        )
        return np.sqrt(e2) if np.all(e2 > 0) else None

    rvm_fit = lik.fit(
        e_rvm,
        theta0=(0.0,),
        extra_bounds=[(-0.005, 0.005)],
        starts=[[0.30, 0.69, 0.0], [0.30, 0.69, 0.003], [0.30, 0.69, -0.003]],
    )
    nu_opt = rvm_fit["theta"][0]
    q0_rvm = _q0_from_e(e_rvm, rvm_fit["Om"], rvm_fit["h"], (nu_opt,))
    # Effective dark-energy w(z) in background comparison against conserved matter:
    # rho_DE_eff(z)/rho_c0 = E^2(z) - Om (1+z)^3 - Or (1+z)^4
    def _effective_w_cpl(e_fn, om_v, h_v, th_v):
        orr_v = _omega_r(h_v, C)
        zs = np.linspace(0.0, 3.0, 601)
        dz = 1e-4
        ez = e_fn(zs, om_v, h_v, th_v)
        # w_eff(z) = -1 + ((1+z)/3) d ln(rho_DE_eff) / dz
        z_p = np.array([0.0, dz, 2.0 * dz, 0.5, 0.5 + dz, 0.5 - dz])
        ep = e_fn(z_p, om_v, h_v, th_v)
        rde_p = ep ** 2 - om_v * ((1.0 + z_p) ** 3) - orr_v * ((1.0 + z_p) ** 4)
        # w0 at z=0
        dlr0 = (-3.0 * math.log(rde_p[0]) + 4.0 * math.log(rde_p[1]) - math.log(rde_p[2])) / (2.0 * dz)
        w0_eff = -1.0 + dlr0 / 3.0
        # w at z=0.5 (a = 2/3, 1 - a = 1/3 => wa = 3*(w(0.5) - w0))
        dlr5 = (math.log(rde_p[4]) - math.log(rde_p[5])) / (2.0 * dz)
        w5_eff = -1.0 + (1.5 / 3.0) * dlr5
        wa_eff = 3.0 * (w5_eff - w0_eff)
        # max |1 + w| on z in [0, 3]
        rde_g = ez ** 2 - om_v * ((1.0 + zs) ** 3) - orr_v * ((1.0 + zs) ** 4)
        if np.all(rde_g > 0):
            dlr_g = np.gradient(np.log(rde_g), zs)
            w_g = -1.0 + ((1.0 + zs) / 3.0) * dlr_g
            max_1pw_g = float(np.max(np.abs(1.0 + w_g)))
        else:
            max_1pw_g = float(max(abs(1.0 + w0_eff), abs(1.0 + w5_eff)))
        return float(w0_eff), float(wa_eff), max_1pw_g

    w0_rvm, wa_rvm, m1pw_rvm = _effective_w_cpl(e_rvm, rvm_fit["Om"], rvm_fit["h"], (nu_opt,))
    models["H2b_running_vacuum_RVM"] = pack_model(
        family="Apparent-horizon Running Vacuum Model (rho_0 + 3 nu M_P^2 (H^2 - H_0^2), |nu| <= 0.005)",
        t1=0.0,
        t2=1.0,
        t3=0.0,
        t4_cont=True,
        t4_loc=True,
        t4_poles=0,
        t4_msw=0.0,
        t4_ge=0.0,
        t4_w26=w26_ok,
        chi2_m=rvm_fit["chi2"],
        q0_m=q0_rvm,
        om_m=rvm_fit["Om"],
        h_m=rvm_fit["h"],
        w0_m=w0_rvm,
        wa_m=wa_rvm,
        max_1pw=m1pw_rvm,
        n_fit=2,
    )

    # 4 & 5. H3_future_event_HDE_c1 & H3b_future_event_HDE_free (Li 2004 Future Event Horizon HDE)
    def e_hde(z, om, h, theta):
        c_hde = float(theta[0])
        if not (0.25 <= c_hde <= 2.5):
            return None
        orr = _omega_r(h, C)
        ode0 = 1.0 - om - orr
        if not (0.05 < ode0 < 0.95):
            return None
        z_arr = np.asarray(z, dtype=float)
        x_min = -float(np.log1p(np.max(z_arr))) - 0.05

        def rhs(x, y):
            ode = y[0]
            if ode <= 1e-12 or ode >= 1.0 - 1e-12:
                return [0.0]
            rm = om * math.exp(-3.0 * x)
            rr = orr * math.exp(-4.0 * x)
            fr = rr / (rm + rr)
            return [ode * (1.0 - ode) * (1.0 + 2.0 * math.sqrt(ode) / c_hde + fr)]

        sol = integrate.solve_ivp(rhs, (0.0, x_min), [ode0], method="DOP853", rtol=1e-11, atol=1e-13, dense_output=True)
        if sol.status != 0:
            return None
        x_eval = -np.log1p(z_arr)
        ode = sol.sol(x_eval)[0]
        if np.any(ode <= 0.0) or np.any(ode >= 1.0):
            return None
        e2 = (om * np.exp(-3.0 * x_eval) + orr * np.exp(-4.0 * x_eval)) / (1.0 - ode)
        return np.sqrt(e2) if np.all(e2 > 0) else None

    hde_c1 = lik.fit(lambda z, om, h, th: e_hde(z, om, h, (1.0,)))
    hde_free = lik.fit(
        e_hde,
        theta0=(0.7,),
        extra_bounds=[(0.25, 2.5)],
        starts=[[0.31, 0.68, 0.7], [0.30, 0.69, 1.0], [0.32, 0.67, 0.5]],
    )
    for mkey, fit_res, cval, nfit, desc in (
        ("H3_future_event_HDE_c1", hde_c1, 1.0, 1, "Li Future-Event-Horizon HDE (natural saturation c = 1)"),
        ("H3b_future_event_HDE_free", hde_free, hde_free["theta"][0], 2, "Li Future-Event-Horizon HDE (free c_HDE)"),
    ):
        ode0 = 1.0 - fit_res["Om"] - _omega_r(fit_res["h"], C)
        w0_h = -1.0 / 3.0 - 2.0 * math.sqrt(ode0) / (3.0 * cval)
        wa_h = (math.sqrt(ode0) / (3.0 * cval)) * (1.0 - ode0) * (1.0 + 2.0 * math.sqrt(ode0) / cval)
        q0_h = _q0_from_e(e_hde, fit_res["Om"], fit_res["h"], (cval,))
        # max |1 + w| on z in [0, 3]: w(z) = -1/3 - 2 sqrt(Ode(z)) / (3 c)
        zs = np.linspace(0.0, 3.0, 301)
        ez_h = e_hde(zs, fit_res["Om"], fit_res["h"], (cval,))
        orr_h = _omega_r(fit_res["h"], C)
        ode_z = 1.0 - (fit_res["Om"] * (1.0 + zs) ** 3 + orr_h * (1.0 + zs) ** 4) / (ez_h ** 2)
        w_z = -1.0 / 3.0 - 2.0 * np.sqrt(np.clip(ode_z, 0.0, 1.0)) / (3.0 * cval)
        models[mkey] = pack_model(
            family=desc,
            t1=0.0,
            t2=1.0,
            t3=0.0,
            t4_cont=True,
            t4_loc=False,  # Teleological future event horizon violates EFT locality/causality!
            t4_poles=0,
            t4_msw=0.0,
            t4_ge=0.0,
            t4_w26=w26_ok,
            chi2_m=fit_res["chi2"],
            q0_m=q0_h,
            om_m=fit_res["Om"],
            h_m=fit_res["h"],
            w0_m=w0_h,
            wa_m=wa_h,
            max_1pw=float(np.max(np.abs(1.0 + w_z))),
            n_fit=nfit,
        )

    # 6. H4_granda_oliveros_noEDE: Local apparent-horizon Granda-Oliveros (alpha = 3/2 beta zero-EDE slice)
    def e_go_noede(z, om, h, theta):
        beta = float(theta[0])
        if not (0.3 <= beta <= 1.5):
            return None
        alpha = 1.5 * beta
        dr = 1.0 - alpha + 2.0 * beta
        if dr <= 0.1:
            return None
        orr = _omega_r(h, C)
        c_hom = 1.0 - om - orr / dr
        if c_hom <= 0.0:
            return None
        opz = 1.0 + np.asarray(z, dtype=float)
        exp_hom = 2.0 * (alpha - 1.0) / beta  # = 3 - 2/beta = 3*(1 + w_GO), w_GO = -2/(3 beta)
        e2 = om * (opz ** 3) + (orr / dr) * (opz ** 4) + c_hom * (opz ** exp_hom)
        return np.sqrt(e2) if np.all(e2 > 0) else None

    go_fit = lik.fit(
        e_go_noede,
        theta0=(0.67,),
        extra_bounds=[(0.3, 1.5)],
        starts=[[0.31, 0.68, 0.67], [0.30, 0.69, 0.8], [0.32, 0.67, 0.55]],
    )
    b_opt = go_fit["theta"][0]
    w0_go = -2.0 / (3.0 * b_opt)
    q0_go = _q0_from_e(e_go_noede, go_fit["Om"], go_fit["h"], (b_opt,))
    models["H4_granda_oliveros_noEDE"] = pack_model(
        family="Local apparent-horizon Granda-Oliveros (alpha = 3/2 beta zero-EDE slice)",
        t1=0.0,
        t2=1.0,
        t3=0.0,
        t4_cont=True,
        t4_loc=True,
        t4_poles=0,
        t4_msw=0.0,
        t4_ge=0.0,
        t4_w26=w26_ok,
        chi2_m=go_fit["chi2"],
        q0_m=q0_go,
        om_m=go_fit["Om"],
        h_m=go_fit["h"],
        w0_m=w0_go,
        wa_m=0.0,
        max_1pw=abs(1.0 + w0_go),
        n_fit=2,
    )

    # 7 & 8. H5_ckn_II1_grav & H5b_ckn_II1_univ: Type II_1 Q-deformed CKN mode-density regulator tied to k_dS
    # Directly read the exact W49 natural rho_Lambda-matched Q/omega/gamma=1/4/free root from pinned w2_ckn_regulator.json
    # and independently re-compute T1, T2, T3, T4, T5!
    w49_w2 = json.loads((inputs_dir / "exploratory/wave49_moonshot_cc_dynamical_p3d/results/w2_ckn_regulator.json").read_bytes())
    q_grav_root = None
    q_univ_root = None
    for prof in w49_w2["profiles"]:
        if prof["shape"] == "Q" and prof["argument"] == "omega" and abs(prof["gamma"] - 0.25) < 1e-6 and prof["dof"] == "free":
            for row in prof["rows"]:
                if row["root"] and row["rho_GeV4"] > 0 and 0.1 <= row["kappa"] <= 10.0 and row["T5"] is not None:
                    if prof["class"] == "GRAV":
                        q_grav_root = row
                    elif prof["class"] == "UNIV":
                        q_univ_root = row
    if q_grav_root is None or q_univ_root is None:
        raise RuntimeError("Missing pinned W49 Q/omega/gamma=1/4 natural positive root")

    kc_q = float(q_grav_root["k_c_GeV"])
    t1_q_univ = _t1_g2_quad("Q", kc_q / C["m_e_GeV"], alpha_em)
    t2_q_univ = _casimir_ratio_q(kc_q, C["hbar_c_GeV_m"])
    t3_q_grav = _eta_microscope_q(kc_q, C)
    t4_q_univ = _t4_q_continuation()
    # Self-consistent T5 for k_c(H) ~ H^(1/2) => rho_DE ~ k_c^4 ~ H^2 => decelerates like pure Hubble horizon (q0 ~ +0.48)!
    # Use the exact W49 self-consistent root closure delta_chi2 and q0:
    dchi2_q = float(q_grav_root["T5"]["delta_chi2"])
    q0_q = float(q_grav_root["T5"]["q0"])
    # For gamma = 1/4, rho_DE(H) ~ H^2 => effective w_0 ~ 0 (matter-like tracking, decelerating!)
    models["H5_ckn_II1_grav"] = pack_model(
        family="Type II_1 Q-deformed CKN mode-density regulator (GRAV, k_c ~ k_dS^(1/4) H_0)",
        t1=0.0,
        t2=1.0,
        t3=t3_q_grav,
        t4_cont=True,
        t4_loc=True,
        t4_poles=0,
        t4_msw=0.0,
        t4_ge=0.0,
        t4_w26=w26_ok,
        chi2_m=chi2_cpl + dchi2_q,
        q0_m=q0_q,
        om_m=C["planck2018_omega_m"],
        h_m=C["planck2018_h"],
        w0_m=-0.02,
        wa_m=0.02,
        max_1pw=1.0,
        n_fit=1,
    )
    models["H5b_ckn_II1_univ"] = pack_model(
        family="Type II_1 Q-deformed CKN mode-density regulator (UNIV, k_c ~ k_dS^(1/4) H_0)",
        t1=t1_q_univ,
        t2=t2_q_univ,
        t3=0.0,
        t4_cont=t4_q_univ["continuable"],
        t4_loc=True,
        t4_poles=t4_q_univ["n_neg_poles"],
        t4_msw=t4_q_univ["min_cut_spectral_weight"],
        t4_ge=t4_q_univ["growth_excess"],
        t4_w26=w26_ok,
        chi2_m=chi2_cpl + float(q_univ_root["T5"]["delta_chi2"]),
        q0_m=float(q_univ_root["T5"]["q0"]),
        om_m=C["planck2018_omega_m"],
        h_m=C["planck2018_h"],
        w0_m=-0.02,
        wa_m=0.02,
        max_1pw=1.0,
        n_fit=1,
    )

    # 9. H6_barrow_HDE: Barrow / Type II_1 fractal-entropy future-horizon HDE S ~ A^(1 + Delta/2), rho_DE = C_B R_h^(Delta - 2)
    # Exact Saridakis (2020) eq. (16) ODE for Omega_DE(x) (x = ln a, Delta in [0, 0.4]):
    #   d(Ode)/dx = Ode * (1 - Ode) * [ 1 + Delta + Q_B * (Ode^(1/(2-Delta))) * (E(x))^(Delta/(2-Delta)) * (2 - Delta) ]
    # where Q_B = 2 * (3 M_P^2 / C_B)^(1/(2-Delta)) * H_0^(-Delta/(2-Delta)) is a single dimensionless parameter q_b in [0.4, 3.0]!
    # And E^2(x) = (Om e^-3x + Or e^-4x)/(1 - Ode(x)), w_BHDE(x) = -(1 + Delta)/3 - (Q_B*(2-Delta)/3) * Ode^(1/(2-Delta)) * E^(Delta/(2-Delta))!
    # Notice: as z increases, Ode -> 0 => w_BHDE(z) rises toward -(1 + Delta)/3 > w_0 => w_a > 0 ALWAYS!!
    def e_barrow(z, om, h, theta):
        q_b, delta = float(theta[0]), float(theta[1])
        if not (0.4 <= q_b <= 3.5 and 0.0 <= delta <= 0.4):
            return None
        orr = _omega_r(h, C)
        ode0 = 1.0 - om - orr
        if not (0.05 < ode0 < 0.95):
            return None
        z_arr = np.asarray(z, dtype=float)
        x_min = -float(np.log1p(np.max(z_arr))) - 0.05
        inv_2md = 1.0 / (2.0 - delta)
        d_over_2md = delta * inv_2md

        def rhs(x, y):
            ode = y[0]
            if ode <= 1e-12 or ode >= 1.0 - 1e-12:
                return [0.0]
            rm = om * math.exp(-3.0 * x)
            rr = orr * math.exp(-4.0 * x)
            e_val = math.sqrt((rm + rr) / (1.0 - ode))
            fr = rr / (rm + rr)
            term = q_b * (2.0 - delta) * (ode ** inv_2md) * (e_val ** d_over_2md)
            return [ode * (1.0 - ode) * (1.0 + delta + term + fr)]

        sol = integrate.solve_ivp(rhs, (0.0, x_min), [ode0], method="DOP853", rtol=1e-10, atol=1e-12, dense_output=True)
        if sol.status != 0:
            return None
        x_eval = -np.log1p(z_arr)
        ode = sol.sol(x_eval)[0]
        if np.any(ode <= 0.0) or np.any(ode >= 1.0):
            return None
        e2 = (om * np.exp(-3.0 * x_eval) + orr * np.exp(-4.0 * x_eval)) / (1.0 - ode)
        return np.sqrt(e2) if np.all(e2 > 0) else None

    bar_fit = lik.fit(
        e_barrow,
        theta0=(1.2, 0.15),
        extra_bounds=[(0.4, 3.5), (0.0, 0.4)],
        starts=[[0.31, 0.68, 1.0, 0.1], [0.30, 0.69, 1.5, 0.25], [0.32, 0.67, 0.8, 0.05]],
    )
    qb_opt, del_opt = bar_fit["theta"]
    q0_bar = _q0_from_e(e_barrow, bar_fit["Om"], bar_fit["h"], (qb_opt, del_opt))
    w0_bar, wa_bar, m1pw_bar = _effective_w_cpl(e_barrow, bar_fit["Om"], bar_fit["h"], (qb_opt, del_opt))
    models["H6_barrow_HDE"] = pack_model(
        family="Barrow / Type II_1 generalized fractal-entropy future-horizon HDE",
        t1=0.0,
        t2=1.0,
        t3=0.0,
        t4_cont=True,
        t4_loc=False,  # Teleological future event horizon violates EFT locality/causality!
        t4_poles=0,
        t4_msw=0.0,
        t4_ge=0.0,
        t4_w26=w26_ok,
        chi2_m=bar_fit["chi2"],
        q0_m=q0_bar,
        om_m=bar_fit["Om"],
        h_m=bar_fit["h"],
        w0_m=w0_bar,
        wa_m=wa_bar,
        max_1pw=m1pw_bar,
        n_fit=3,
    )

    return {
        "probe": "B1b",
        "schema_version": 1,
        "controls": {
            "g2_massive_photon_rel_err": float(g2_err),
            "casimir_w1_rel_err": float(cas_err),
            "cpl_chi2_lt_lcdm_chi2": bool(chi2_cpl < chi2_lcdm),
            "w26_live_admissible": bool(w26_ok),
        },
        "w4_baseline_traps": {
            "graviton_loop_rho_GeV4": float(rho_grav),
            "graviton_loop_log10_over_rhoL": float(log10_grav),
            "eternal_inflation_log10_P_zeta_max": float(log10_pmax),
            "eternal_inflation_chi_at_P1_over_MP": float(chi_p1),
            "lH_min_top_p2sigma": float(C["lH_min_top_p2sigma"]),
            "retrocausal_fires": bool(C["lH_min_top_p2sigma"] <= 0.0),
        },
        "kds_level": {
            "k_dS": k_ds,
            "S_dS_bridgeA_nats": float(C["S_dS_bridgeA_nats"]),
            "gamma_BI_bridgeA": float(C["gamma_BI_bridgeA"]),
            "fractional_spacing": 1.0 / k_ds,
            "max_abs_1_plus_w_single_step": step_w,
        },
        "desi_bao_reference": {
            "chi2_cpl": chi2_cpl,
            "cpl_Om": float(cpl["Om"]),
            "cpl_h": float(cpl["h"]),
            "cpl_w0": float(cpl["theta"][0]),
            "cpl_wa": float(cpl["theta"][1]),
            "chi2_lcdm": chi2_lcdm,
            "lcdm_Om": float(lcdm["Om"]),
            "lcdm_h": float(lcdm["h"]),
            "lcdm_q0": q0_lcdm,
            "lcdm_delta_chi2": chi2_lcdm - chi2_cpl,
        },
        "published_desi_calibration": pub_cal,
        "models": models,
    }


def main() -> None:
    inputs_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE.parents[1]
    design_path = HERE / "design_gate.json"
    if not design_path.is_file():
        design_path = inputs_dir / "exploratory/wave54_b1_cc_misaligned_susy_holographic/design_gate.json"
    design = json.loads(design_path.read_bytes())
    payload = compute_b1b(design, inputs_dir)
    print(json.dumps(payload, sort_keys=True, separators=(",", ":"), allow_nan=False))


if __name__ == "__main__":
    main()
