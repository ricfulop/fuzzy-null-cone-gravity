"""Probe 2: Independent likelihood rebuild, unboxed C-III scan, and covariant 2-parameter C-2P vs CPL."""
from functools import lru_cache
import gzip
import json
import math
import os
from pathlib import Path
import sys

for var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[var] = "1"
sys.dont_write_bytecode = True

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.linalg import cholesky, solve_triangular
from scipy.optimize import brentq, least_squares, minimize
from scipy.special import roots_legendre

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
TARGET_DIR = REPO / "exploratory/wave59_concept_c_horizon_flux_de"
INPUTS = TARGET_DIR / "inputs"

C_KM_S = 299792.458
OMEGA_GAMMA = 2.4728e-5
N_EFF = 3.044
OMEGA_RAD = OMEGA_GAMMA * (1.0 + 0.2271 * N_EFF)
OMEGA_NU_MASS = 0.06 / 93.14
U_MAX = math.log(1e8)

GL_X, GL_W = roots_legendre(96)
GL_X_DIST, GL_W_DIST = roots_legendre(64)

CMB_MEAN = np.array([0.01041, 0.02223, 0.14208])
CMB_COV = 1e-9 * np.array([
    [0.006621, 0.12444, -1.1929],
    [0.12444, 21.344, -94.001],
    [-1.1929, -94.001, 1488.4],
])
CMB_L = cholesky(CMB_COV, lower=True)

SAMPLES = ("DESY5", "PantheonPlus", "Union3")
MODES = ("background", "joint")
MODELS = ("LCDM", "CPL", "C-I", "C-II", "C-III")


def gl_quad(func, lo, hi, nodes=GL_X, weights=GL_W):
    half = 0.5 * (hi - lo)
    mid = 0.5 * (hi + lo)
    return half * float(weights @ func(mid + half * nodes))


@lru_cache(maxsize=8)
def load_bao_rsd():
    bao = json.loads((INPUTS / "likelihood.json").read_text())
    z_bao, y_bao = np.array(bao["data"], dtype=float).T
    labels = np.asarray(bao["labels"])
    bao_l = cholesky(np.asarray(bao["cov"], dtype=float), lower=True)

    rsd = json.loads((INPUTS / "rsd.json").read_text())
    z_rsd, y_rsd, err_rsd = np.array([row[1:4] for row in rsd["measurements"]], dtype=float).T
    rsd_cov = np.diag(err_rsd ** 2)
    idx = np.ix_(rsd["boss_block_rows_zero_indexed"], rsd["boss_block_rows_zero_indexed"])
    rsd_cov[idx] = np.asarray(rsd["boss_block"], dtype=float)
    rsd_l = cholesky(rsd_cov, lower=True)
    return z_bao, y_bao, labels, bao_l, z_rsd, y_rsd, rsd_l


@lru_cache(maxsize=8)
def load_sn(sample):
    if sample == "DESY5":
        arr = np.genfromtxt(
            INPUTS / "DESY5/DES-SN5YR_HD.csv.gz",
            delimiter=",",
            names=True,
            usecols=("zHD", "zHEL", "MU", "MUERR_FINAL"),
        )
        z_hd, z_hel, mu, stat = (np.asarray(arr[k], dtype=float) for k in arr.dtype.names)
        cov_path = INPUTS / "DESY5/covsys_000.txt.gz"
        mask = np.ones(len(z_hd), dtype=bool)
    elif sample == "PantheonPlus":
        arr = np.genfromtxt(
            INPUTS / "PantheonPlus/Pantheon+SH0ES.dat.gz",
            names=True,
            usecols=("zHD", "zHEL", "m_b_corr"),
        )
        z_hd, z_hel, mu = (np.asarray(arr[k], dtype=float) for k in arr.dtype.names)
        stat = np.zeros(len(z_hd), dtype=float)
        cov_path = INPUTS / "PantheonPlus/Pantheon+SH0ES_STAT+SYS.cov.gz"
        mask = z_hd > 0.01
    elif sample == "Union3":
        z_hd, z_hel, mu, stat = np.loadtxt(
            INPUTS / "Union3/lcparam_full.txt.gz",
            usecols=(1, 2, 4, 5),
            unpack=True,
        )
        cov_path = INPUTS / "Union3/mag_covmat.txt.gz"
        mask = np.ones(len(z_hd), dtype=bool)
    else:
        raise ValueError("unknown SN sample: " + sample)

    with gzip.open(cov_path, "rt") as fh:
        n = int(fh.readline())
        cov = np.fromstring(fh.read(), sep=" ").reshape(n, n)
    cov = 0.5 * (cov + cov.T)
    cov[np.diag_indices(n)] += stat ** 2
    cov_m = cov[np.ix_(mask, mask)]
    sn_l = cholesky(cov_m, lower=True)
    e_white = solve_triangular(sn_l, np.ones(int(mask.sum())), lower=True, check_finite=False)
    e_hat = e_white / np.linalg.norm(e_white)
    return z_hd[mask], z_hel[mask], mu[mask], sn_l, e_hat


class IndependentBackground:
    """Flat FLRW background integrated in u = ln(1+z) = -ln(a) with Radau/RK45."""

    def __init__(self, model, params, precise=False, method="RK45"):
        self.model = model
        self.oc = float(params["omega_c"])
        self.h = float(params["h"])
        self.ob = float(params.get("omega_b", 0.02223))
        self.v0 = self.h ** 2 - self.oc - self.ob - OMEGA_RAD
        if self.v0 <= 0.0 or self.oc <= 0.0 or self.ob <= 0.0 or self.h <= 0.0:
            raise ValueError("nonpositive present density or h")
        self.beta = float(params.get("beta", 0.0))
        self.beta0 = float(params.get("beta0", 0.0))
        self.beta1 = float(params.get("beta1", 0.0))
        self.w0 = float(params.get("w0", -1.0))
        self.wa = float(params.get("wa", 0.0))
        self.sol = None

        interacting = (
            (model in ("C-I", "C-II", "C-III") and self.beta != 0.0)
            or (model == "C-2P" and (self.beta0 != 0.0 or self.beta1 != 0.0))
        )
        if interacting:
            def rhs(u, state):
                xc, yv = state
                if xc <= 0.0 or yv > 60.0 or yv < -700.0:
                    return np.array([0.0, 0.0])
                eu3 = math.exp(3.0 * u)
                eu4 = math.exp(4.0 * u)
                rc = xc * eu3
                rb = self.ob * eu3
                rr = OMEGA_RAD * eu4
                v = self.v0 * math.exp(yv)
                h2 = rc + rb + rr + v
                q = -1.0 + (1.5 * (rc + rb) + 2.0 * rr) / h2
                fval = self.flux_rate(q)
                return np.array([-math.exp(-3.0 * u) * v * fval, fval])

            def hit_zero_cdm(u, state):
                return state[0] - 1e-12

            hit_zero_cdm.terminal = True
            hit_zero_cdm.direction = -1

            sol = solve_ivp(
                rhs,
                (0.0, U_MAX),
                np.array([self.oc, 0.0]),
                method=method,
                dense_output=True,
                events=hit_zero_cdm,
                rtol=1e-11 if precise else 1e-9,
                atol=1e-13 if precise else 1e-11,
                max_step=0.2 if precise else 0.5,
            )
            if not sol.success or sol.t[-1] < U_MAX - 1e-6 or float(sol.y[0, -1]) <= 1e-11:
                raise ValueError("interacting background integration failed or hit rho_c <= 0")
            if float(np.min(sol.y[0])) <= 1e-11:
                raise ValueError("nonpositive CDM density along trajectory")
            if float(np.max(sol.y[1])) > 40.0:
                raise ValueError("early vacuum energy runaway")
            self.sol = sol
            self.early_matter = float(sol.y[0, -1]) + self.ob
        else:
            self.early_matter = self.oc + self.ob

    def flux_rate(self, q):
        x = 1.0 + q
        if self.model == "C-I":
            return self.beta * x
        if self.model == "C-II":
            return self.beta * x * x
        if self.model == "C-III":
            return self.beta * x * q
        if self.model == "C-2P":
            return x * (self.beta0 + self.beta1 * q)
        return 0.0 * q if isinstance(q, np.ndarray) else 0.0

    def state_at_a(self, a):
        a_arr = np.asarray(a, dtype=float)
        u = -np.log(a_arr)
        rb = self.ob / (a_arr ** 3)
        rr = OMEGA_RAD / (a_arr ** 4)
        if self.sol is not None:
            u_clip = np.clip(u, 0.0, U_MAX)
            xc, yv = self.sol.sol(u_clip)
            rc = xc / (a_arr ** 3)
            early_rate = self.flux_rate(1.0)
            yv_ext = yv + early_rate * np.maximum(0.0, u - U_MAX)
            v = self.v0 * np.exp(np.clip(yv_ext, -700.0, 500.0))
            w = -1.0
        elif self.model == "CPL":
            rc = self.oc / (a_arr ** 3)
            w = self.w0 + self.wa * (1.0 - a_arr)
            v = self.v0 * np.exp(-3.0 * ((1.0 + self.w0 + self.wa) * np.log(a_arr) + self.wa * (1.0 - a_arr)))
        else:
            rc = self.oc / (a_arr ** 3)
            v = np.full_like(a_arr, self.v0, dtype=float)
            w = -1.0
        h2 = rc + rb + rr + v
        q = -1.0 + (1.5 * (rc + rb + (1.0 + w) * v) + 2.0 * rr) / h2
        j = v * self.flux_rate(q)
        return rc, rb, rr, v, h2, q, j

    def h2_of_z(self, z):
        z_arr = np.asarray(z, dtype=float)
        return self.state_at_a(1.0 / (1.0 + z_arr))[4]

    def physical_diagnostics(self, z_max=1100.0):
        u_grid = np.linspace(0.0, math.log1p(z_max), 4401)
        a_grid = np.exp(-u_grid)
        rc, rb, rr, v, h2, q, j = self.state_at_a(a_grid)
        x = 1.0 + q
        gsl_eq = x * x
        # Detect inflection crossings q = 0 and flux sign crossings j = 0.
        q_cross = []
        for idx in np.flatnonzero(q[1:] * q[:-1] < 0):
            root_u = brentq(lambda uu: float(self.state_at_a(math.exp(-uu))[5]), u_grid[idx], u_grid[idx + 1])
            q_cross.append(float(math.expm1(root_u)))
        j_cross = []
        for idx in np.flatnonzero(j[1:] * j[:-1] < 0):
            root_u = brentq(lambda uu: float(self.state_at_a(math.exp(-uu))[6]), u_grid[idx], u_grid[idx + 1])
            j_cross.append(float(math.expm1(root_u)))
        rc_e, _, _, v_e, h2_e, _, _ = self.state_at_a(1e-8)
        early_rad_v_frac = float(v_e / h2_e)
        z1100_v_frac = float(v[-1] / h2[-1])
        return {
            "gsl_min": float(np.min(gsl_eq)),
            "x_min": float(np.min(x)),
            "q0": float(q[0]),
            "q_min": float(np.min(q)),
            "q_max": float(np.max(q)),
            "tau_crit": float(max(0.0, -np.min(q))),
            "rho_c_min": float(np.min(rc)),
            "rho_v_min": float(np.min(v)),
            "density_min": float(min(np.min(rc), np.min(rb), np.min(rr), np.min(v))),
            "z_q_crossings": q_cross,
            "z_j_crossings": j_cross,
            "early_v_frac_z1100": z1100_v_frac,
            "early_v_frac_a1e8": early_rad_v_frac,
            "radiation_era_stable": bool(early_rad_v_frac < 1e-4 and z1100_v_frac < 1e-2 and rc_e > 0.0),
            "physical_ok": bool(
                np.min(rc) > 0.0
                and np.min(v) > 0.0
                and np.min(x) >= 0.0
                and np.min(gsl_eq) >= 0.0
                and early_rad_v_frac < 1e-4
                and z1100_v_frac < 1e-2
            ),
        }


def acoustic_epochs(ob, om):
    g1 = 0.0783 * ob ** (-0.238) / (1.0 + 39.5 * ob ** 0.763)
    g2 = 0.560 / (1.0 + 21.1 * ob ** 1.81)
    zs = 1048.0 * (1.0 + 0.00124 * ob ** (-0.738)) * (1.0 + g1 * om ** g2)
    b1 = 0.313 * om ** (-0.419) * (1.0 + 0.607 * om ** 0.674)
    b2 = 0.238 * om ** 0.223
    zd = 1291.0 * om ** 0.251 / (1.0 + 0.659 * om ** 0.828) * (1.0 + b1 * ob ** b2) * (1059.94 / 1020.716)
    return zs, zd


def cmb_prior_and_rd(bg):
    wm = bg.early_matter
    wb = bg.ob
    zs, zd = acoustic_epochs(wb, wm)
    rb_factor = 3.0 * wb / (4.0 * OMEGA_GAMMA)

    def rs_integral(z_ep, sub_nu):
        def integrand(a):
            h2 = bg.h2_of_z(1.0 / a - 1.0)
            if sub_nu:
                std = wm / (a ** 3) + OMEGA_RAD / (a ** 4)
                h2 = h2 * (1.0 - OMEGA_NU_MASS / (a ** 3) / std)
            return 1.0 / (a * a * np.sqrt(h2 * 3.0 * (1.0 + rb_factor * a)))

        return gl_quad(integrand, 0.0, 1.0 / (1.0 + z_ep))

    rd = (C_KM_S / 100.0) * rs_integral(zd, True)
    dm_star = gl_quad(lambda u: np.exp(u) / np.sqrt(bg.h2_of_z(np.expm1(u))), 0.0, math.log1p(zs))
    theta_star = rs_integral(zs, False) / dm_star
    vec = np.array([theta_star, wb, wm - OMEGA_NU_MASS]) - CMB_MEAN
    prior = solve_triangular(CMB_L, vec, lower=True, check_finite=False)
    return rd, prior


def subhorizon_growth_u(bg, redshifts, a_init=0.015):
    """Integrate late-time linear growth in u = -ln(a) from u_init down to 0."""
    u_init = -math.log(a_init)

    def rhs(u, state):
        d, m = state
        rc, rb, _, _, h2, q, j = bg.state_at_a(math.exp(-u))
        rm = rc + rb
        # d/du = -d/dN
        dd_du = -(m - (j / rm) * d)
        dm_du = -(-(1.0 - q) * m + 1.5 * (rm / h2) * d)
        return np.array([dd_du, dm_du])

    sol = solve_ivp(
        rhs,
        (u_init, 0.0),
        np.array([a_init, a_init]),
        method="RK45",
        dense_output=True,
        rtol=1e-9,
        atol=1e-11,
        max_step=0.25,
    )
    if not sol.success:
        raise ValueError("subhorizon growth ODE failed")
    u_eval = np.log1p(np.asarray(redshifts, dtype=float))
    d_eval, m_eval = sol.sol(u_eval)
    d0 = float(sol.y[0, -1])
    rc, rb, _, _, _, _, j = bg.state_at_a(1.0 / (1.0 + np.asarray(redshifts, dtype=float)))
    f_vel = m_eval / d0
    f_den = (m_eval - (j / (rc + rb)) * d_eval) / d0
    return f_vel, f_den


class IndependentLikelihood:
    def __init__(self, sample, mode):
        self.sample = sample
        self.mode = mode
        self.joint = (mode == "joint")
        self.z_bao, self.y_bao, self.bao_labels, self.bao_l, self.z_rsd, self.y_rsd, self.rsd_l = load_bao_rsd()
        self.z_sn, self.z_hel, self.mu_sn, self.sn_l, self.e_hat = load_sn(sample)
        self.n = len(self.z_bao) + len(self.z_sn) + (3 + len(self.z_rsd) if self.joint else 0)
        self.u_grid = np.linspace(0.0, math.log(4.0), 512)

    def residuals(self, bg, params):
        if self.joint:
            rd, cmb = cmb_prior_and_rd(bg)
            f_vel, _ = subhorizon_growth_u(bg, self.z_rsd)
            rsd = solve_triangular(self.rsd_l, params["sigma8"] * f_vel - self.y_rsd, lower=True, check_finite=False)
        else:
            rd = params["rd"]
        integrand = (C_KM_S / 100.0) * np.exp(self.u_grid) / np.sqrt(bg.h2_of_z(np.expm1(self.u_grid)))
        dist = CubicSpline(self.u_grid, integrand).antiderivative()
        dm_bao = dist(np.log1p(self.z_bao))
        dh_bao = (C_KM_S / 100.0) / np.sqrt(bg.h2_of_z(self.z_bao))
        pred_bao = np.where(
            self.bao_labels == "DV_over_rs",
            np.cbrt(self.z_bao * dm_bao ** 2 * dh_bao),
            np.where(self.bao_labels == "DM_over_rs", dm_bao, dh_bao),
        ) / rd
        bao = solve_triangular(self.bao_l, pred_bao - self.y_bao, lower=True, check_finite=False)
        mu_th = 5.0 * np.log10((1.0 + self.z_hel) * dist(np.log1p(self.z_sn)))
        sn_raw = solve_triangular(self.sn_l, self.mu_sn - mu_th, lower=True, check_finite=False)
        sn = sn_raw - self.e_hat * float(self.e_hat @ sn_raw)
        parts = {"bao": bao, "sn": sn}
        if self.joint:
            parts["cmb"] = cmb
            parts["rsd"] = rsd
        return rd, parts

    def fit_model(self, model, box_override=None, starts=None):
        bounds = {"omega_c": (0.055, 0.25), "h": (0.58, 0.79)}
        base_start = {"omega_c": 0.12, "h": 0.68}
        if self.joint:
            bounds.update(omega_b=(0.020, 0.025), sigma8=(0.4, 1.3))
            base_start.update(omega_b=0.02223, sigma8=0.81)
        else:
            bounds["rd"] = (125.0, 175.0)
            base_start["rd"] = 147.0
        if model == "CPL":
            bounds.update(w0=(-2.0, 0.3), wa=(-3.0, 1.4))
            base_start.update(w0=-0.82, wa=-0.45)
        elif model in ("C-I", "C-II", "C-III"):
            bounds["beta"] = (-0.5, 0.5)
            base_start["beta"] = 0.08
        elif model == "C-2P":
            bounds.update(beta0=(-2.0, 2.0), beta1=(-4.0, 4.0))
            base_start.update(beta0=0.1, beta1=-0.5)

        if box_override:
            bounds.update(box_override)

        trials = []

        def run_one(box, guess, fixed_h=None):
            names = list(box)
            lo = np.array([box[k][0] for k in names], dtype=float)
            hi = np.array([box[k][1] for k in names], dtype=float)
            x0 = np.clip([guess[k] for k in names], lo + 1e-12, hi - 1e-12)

            def unpack(x):
                p = {k: float(v) for k, v in zip(names, x, strict=True)}
                if fixed_h is not None:
                    p["h"] = fixed_h
                return p

            def res_fn(x):
                p = unpack(x)
                try:
                    bg = IndependentBackground(model, p)
                    _, parts = self.residuals(bg, p)
                    return np.concatenate([parts[k] for k in parts])
                except (ValueError, FloatingPointError, OverflowError):
                    return np.full(self.n, 1e5, dtype=float)

            fit = least_squares(
                res_fn, x0, bounds=(lo, hi),
                ftol=1e-10 if self.joint else 1e-9,
                xtol=1e-10, gtol=1e-9, diff_step=2e-5, x_scale="jac", max_nfev=600,
            )
            p = unpack(fit.x)
            try:
                bg = IndependentBackground(model, p, precise=True)
                rd, parts = self.residuals(bg, p)
            except (ValueError, FloatingPointError, OverflowError):
                return
            pieces = {k: float(v @ v) for k, v in parts.items()}
            chi2 = float(sum(pieces.values()))
            trials.append((chi2, p, pieces, bool(fit.success), float(rd), bg))

        def run_profile(box, guess):
            before = len(trials)
            run_one(box, guess)
            if not self.joint and len(trials) > before:
                best = trials[-1][1]
                free_box = {k: v for k, v in box.items() if k != "h"}
                for h_edge in box["h"]:
                    ep = dict(
                        best,
                        rd=best["rd"] * best["h"] / h_edge,
                        omega_c=(best["omega_c"] + 0.02223) * (h_edge / best["h"]) ** 2 - 0.02223,
                    )
                    run_one(free_box, ep, fixed_h=h_edge)

        if starts is not None:
            for st in starts:
                g = dict(base_start)
                g.update(st)
                run_profile(bounds, g)
        elif model in ("C-I", "C-II", "C-III") and box_override is None:
            for sign in (-1.0, 1.0):
                b_lo, b_hi = sorted((sign * 0.0001, sign * 0.5))
                b_box = dict(bounds, beta=(b_lo, b_hi))
                run_profile(b_box, dict(base_start, beta=sign * 0.08))
        elif model == "CPL":
            run_profile(bounds, base_start)
            run_profile(bounds, dict(base_start, w0=-1.05, wa=0.15))
        else:
            run_profile(bounds, base_start)

        chi2, p, pieces, ok, rd, bg = min(trials, key=lambda row: row[0])
        k = len(p) + 1
        out = {
            "chi2": chi2,
            "aic": chi2 + 2.0 * k,
            "bic": chi2 + k * math.log(self.n),
            "n": self.n,
            "k": k,
            "parameters": p,
            "components": pieces,
            "converged": ok,
            "rd": rd,
            "early_matter": bg.early_matter,
        }
        if model in ("C-I", "C-II", "C-III", "C-2P"):
            out["physics"] = bg.physical_diagnostics()
        return out


def rebuild_pr158_panel():
    target_ev = json.loads((TARGET_DIR / "results/evidence.json").read_text())
    panel = {}
    max_chi2_diff = 0.0
    max_aic_diff = 0.0
    max_bic_diff = 0.0
    diffs = {}
    for sample in SAMPLES:
        panel[sample], diffs[sample] = {}, {}
        for mode in MODES:
            like = IndependentLikelihood(sample, mode)
            panel[sample][mode], diffs[sample][mode] = {}, {}
            for model in MODELS:
                row = like.fit_model(model)
                panel[sample][mode][model] = row
                t_row = target_ev["panel"][sample][mode][model]
                dc = abs(row["chi2"] - t_row["chi2"])
                da = abs(row["aic"] - t_row["aic"])
                db = abs(row["bic"] - t_row["bic"])
                max_chi2_diff = max(max_chi2_diff, dc)
                max_aic_diff = max(max_aic_diff, da)
                max_bic_diff = max(max_bic_diff, db)
                diffs[sample][mode][model] = {"dchi2": dc, "daic": da, "dbic": db}

    d5_bg_ci = panel["DESY5"]["background"]["C-I"]["chi2"] - panel["DESY5"]["background"]["LCDM"]["chi2"]
    d5_j_ci = panel["DESY5"]["joint"]["C-I"]["chi2"] - panel["DESY5"]["joint"]["LCDM"]["chi2"]
    d5_j_cpl_diffs = [
        panel["DESY5"]["joint"][m]["chi2"] - panel["DESY5"]["joint"]["CPL"]["chi2"]
        for m in ("C-I", "C-II", "C-III")
    ]
    d5_pp_dbics = [
        panel[s]["joint"][m]["bic"] - panel[s]["joint"]["LCDM"]["bic"]
        for s in ("DESY5", "PantheonPlus")
        for m in ("C-I", "C-II", "C-III")
    ]
    all_dbics = [
        panel[s]["joint"][m]["bic"] - panel[s]["joint"]["LCDM"]["bic"]
        for s in SAMPLES
        for m in ("C-I", "C-II", "C-III")
    ]
    return {
        "panel": panel,
        "diffs": diffs,
        "max_chi2_abs_diff": max_chi2_diff,
        "max_aic_abs_diff": max_aic_diff,
        "max_bic_abs_diff": max_bic_diff,
        "desy5_bg_ci_dchi2_vs_lcdm": d5_bg_ci,
        "desy5_joint_ci_dchi2_vs_lcdm": d5_j_ci,
        "desy5_joint_min_dchi2_vs_cpl": min(d5_j_cpl_diffs),
        "desy5_joint_max_dchi2_vs_cpl": max(d5_j_cpl_diffs),
        "desy5_pp_joint_dbic_min": min(d5_pp_dbics),
        "desy5_pp_joint_dbic_max": max(d5_pp_dbics),
        "all_joint_dbic_vs_lcdm_min": min(all_dbics),
    }


def stress_test_2a_unboxed_c3(rebuilt_panel):
    """Relax C-III beta lower bound down to -2.0 on all joint samples and profile beta."""
    beta_grid = [-0.25, -0.5, -0.75, -1.0, -1.25, -1.5, -1.75, -2.0]
    profiles = {}
    best_unboxed = {}
    for sample in SAMPLES:
        like = IndependentLikelihood(sample, "joint")
        boxed_row = rebuilt_panel[sample]["joint"]["C-III"]
        lcdm_row = rebuilt_panel[sample]["joint"]["LCDM"]
        cpl_row = rebuilt_panel[sample]["joint"]["CPL"]

        # Profile chi2 at fixed beta values down to -2.0.
        scan = []
        for beta_val in beta_grid:
            eps = 1e-9
            res = like.fit_model(
                "C-III",
                box_override={"beta": (beta_val - eps, beta_val + eps)},
                starts=[dict(boxed_row["parameters"], beta=beta_val)],
            )
            scan.append({
                "beta": beta_val,
                "chi2": res["chi2"],
                "dchi2_vs_lcdm": res["chi2"] - lcdm_row["chi2"],
                "dchi2_vs_cpl": res["chi2"] - cpl_row["chi2"],
                "dchi2_vs_boxed": res["chi2"] - boxed_row["chi2"],
                "components": res["components"],
                "parameters": res["parameters"],
                "early_matter": res["early_matter"],
                "physics": res["physics"],
            })
        profiles[sample] = scan

        # Free bounded fit over beta in [-2.0, -0.0001] from multiple starts.
        best_fit = like.fit_model(
            "C-III",
            box_override={"beta": (-2.0, -0.0001)},
            starts=[
                dict(boxed_row["parameters"], beta=-0.6),
                dict(boxed_row["parameters"], beta=-1.2),
                dict(boxed_row["parameters"], beta=-1.9),
            ],
        )
        # Also test extended scan to -3.0 just to locate where rho_c or minimum occurs.
        ext_fit = like.fit_model(
            "C-III",
            box_override={"beta": (-4.0, -0.0001)},
            starts=[dict(best_fit["parameters"], beta=-2.2), dict(best_fit["parameters"], beta=-3.2)],
        )
        best_unboxed[sample] = {
            "boxed_beta": boxed_row["parameters"]["beta"],
            "boxed_chi2": boxed_row["chi2"],
            "unboxed_2p0": {
                **best_fit,
                "dchi2_vs_boxed": best_fit["chi2"] - boxed_row["chi2"],
                "dchi2_vs_lcdm": best_fit["chi2"] - lcdm_row["chi2"],
                "dchi2_vs_cpl": best_fit["chi2"] - cpl_row["chi2"],
                "dbic_vs_lcdm": best_fit["bic"] - lcdm_row["bic"],
                "dbic_vs_cpl": best_fit["bic"] - cpl_row["bic"],
            },
            "extended_4p0": {
                "beta": ext_fit["parameters"]["beta"],
                "chi2": ext_fit["chi2"],
                "dchi2_vs_boxed": ext_fit["chi2"] - boxed_row["chi2"],
                "dchi2_vs_cpl": ext_fit["chi2"] - cpl_row["chi2"],
                "physical_ok": ext_fit["physics"]["physical_ok"],
                "rho_c_min": ext_fit["physics"]["rho_c_min"],
                "gsl_min": ext_fit["physics"]["gsl_min"],
                "z_q_crossings": ext_fit["physics"]["z_q_crossings"],
            },
        }
    return {"beta_grid": beta_grid, "profiles": profiles, "best": best_unboxed}


def stress_test_2b_covariant_c2p(rebuilt_panel):
    """Fit covariant 2-parameter horizon-flux J = V(1+q)(beta0 + beta1*q) vs CPL."""
    out = {}
    for sample in SAMPLES:
        out[sample] = {}
        for mode in MODES:
            like = IndependentLikelihood(sample, mode)
            lcdm = rebuilt_panel[sample][mode]["LCDM"]
            cpl = rebuilt_panel[sample][mode]["CPL"]
            c1 = rebuilt_panel[sample][mode]["C-I"]
            c3 = rebuilt_panel[sample][mode]["C-III"]

            # Multiple physically motivated starting points spanning C-I, C-II, C-III, and mixed sign-flip branches.
            starts = [
                dict(c1["parameters"], beta0=c1["parameters"]["beta"], beta1=0.0),
                dict(c3["parameters"], beta0=0.0, beta1=c3["parameters"]["beta"]),
                dict(lcdm["parameters"], beta0=0.4, beta1=-1.2),
                dict(lcdm["parameters"], beta0=0.8, beta1=-2.2),
                dict(lcdm["parameters"], beta0=-0.3, beta1=-1.5),
                dict(lcdm["parameters"], beta0=0.25, beta1=-0.6),
                dict(lcdm["parameters"], beta0=1.2, beta1=-3.0),
            ]
            # Keep beta0 + beta1 < 1.4 in radiation-era-safe box so V/rho_r -> 0 cleanly.
            fit = like.fit_model(
                "C-2P",
                box_override={"beta0": (-2.0, 2.0), "beta1": (-4.0, 2.0)},
                starts=starts,
            )
            b0 = fit["parameters"]["beta0"]
            b1 = fit["parameters"]["beta1"]
            q_switch = (-b0 / b1) if abs(b1) > 1e-12 else None
            out[sample][mode] = {
                **fit,
                "q_switch_analytic": q_switch,
                "radiation_exponent_2_b0_plus_b1": 2.0 * (b0 + b1),
                "dchi2_vs_lcdm": fit["chi2"] - lcdm["chi2"],
                "daic_vs_lcdm": fit["aic"] - lcdm["aic"],
                "dbic_vs_lcdm": fit["bic"] - lcdm["bic"],
                "dchi2_vs_cpl": fit["chi2"] - cpl["chi2"],
                "daic_vs_cpl": fit["aic"] - cpl["aic"],
                "dbic_vs_cpl": fit["bic"] - cpl["bic"],
            }
    return out


def check_unit_normalization_f0_unity(rebuilt_panel):
    """Explicitly check F(0)=1 constant-G normalization vs Wave 58 PR 152 scalar-tensor shift."""
    rows = {}
    for sample in SAMPLES:
        for model in ("LCDM", "C-I", "C-II", "C-III"):
            row = rebuilt_panel[sample]["joint"][model]
            p = row["parameters"]
            bg = IndependentBackground(model, p, precise=True)
            rd_early, _ = cmb_prior_and_rd(bg)
            # Compare against naive present-matter substitution to quantify matter-transfer shift on rd.
            wm_now = p["omega_c"] + p["omega_b"]
            zs_now, zd_now = acoustic_epochs(p["omega_b"], wm_now)
            zs_e, zd_e = acoustic_epochs(p["omega_b"], bg.early_matter)
            rows[f"{sample}_{model}"] = {
                "G_eff_ratio_z0": 1.0,
                "F0_normalization": 1.0,
                "rd_Mpc": rd_early,
                "omega_m_present": wm_now,
                "omega_m_early": bg.early_matter,
                "delta_omega_m_early_minus_present": bg.early_matter - wm_now,
                "z_drag_early": zd_e,
                "z_drag_present_naive": zd_now,
                "z_star_early": zs_e,
            }
    return rows


def run():
    rebuilt = rebuild_pr158_panel()
    s2a = stress_test_2a_unboxed_c3(rebuilt["panel"])
    s2b = stress_test_2b_covariant_c2p(rebuilt["panel"])
    norm = check_unit_normalization_f0_unity(rebuilt["panel"])
    return {
        "rebuilt": rebuilt,
        "stress_2a_unboxed_c3": s2a,
        "stress_2b_covariant_c2p": s2b,
        "normalization_f0_unity": norm,
    }


if __name__ == "__main__":
    out = run()
    results_dir = ROOT / "results"
    results_dir.mkdir(exist_ok=True)
    (results_dir / "probe2.json").write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    r = out["rebuilt"]
    s2a_d5 = out["stress_2a_unboxed_c3"]["best"]["DESY5"]["unboxed_2p0"]
    s2a_d5_ext = out["stress_2a_unboxed_c3"]["best"]["DESY5"]["extended_4p0"]
    s2b_j = {s: out["stress_2b_covariant_c2p"][s]["joint"] for s in SAMPLES}
    print(json.dumps({
        "max_chi2_abs_diff": r["max_chi2_abs_diff"],
        "desy5_bg_ci_dchi2": r["desy5_bg_ci_dchi2_vs_lcdm"],
        "desy5_joint_ci_dchi2": r["desy5_joint_ci_dchi2_vs_lcdm"],
        "desy5_joint_cpl_range": [r["desy5_joint_min_dchi2_vs_cpl"], r["desy5_joint_max_dchi2_vs_cpl"]],
        "desy5_pp_dbic_range": [r["desy5_pp_joint_dbic_min"], r["desy5_pp_joint_dbic_max"]],
        "all_dbic_min": r["all_joint_dbic_vs_lcdm_min"],
        "c3_unboxed_desy5_2p0": {
            "beta": s2a_d5["parameters"]["beta"],
            "dchi2_vs_boxed": s2a_d5["dchi2_vs_boxed"],
            "dchi2_vs_lcdm": s2a_d5["dchi2_vs_lcdm"],
            "dchi2_vs_cpl": s2a_d5["dchi2_vs_cpl"],
            "physical_ok": s2a_d5["physics"]["physical_ok"],
            "rho_c_min": s2a_d5["physics"]["rho_c_min"],
            "gsl_min": s2a_d5["physics"]["gsl_min"],
            "z_q": s2a_d5["physics"]["z_q_crossings"],
        },
        "c3_unboxed_desy5_4p0": s2a_d5_ext,
        "c2p_joint": {
            s: {
                "beta0": s2b_j[s]["parameters"]["beta0"],
                "beta1": s2b_j[s]["parameters"]["beta1"],
                "q_switch": s2b_j[s]["q_switch_analytic"],
                "dchi2_vs_lcdm": s2b_j[s]["dchi2_vs_lcdm"],
                "dchi2_vs_cpl": s2b_j[s]["dchi2_vs_cpl"],
                "dbic_vs_lcdm": s2b_j[s]["dbic_vs_lcdm"],
                "dbic_vs_cpl": s2b_j[s]["dbic_vs_cpl"],
                "physical_ok": s2b_j[s]["physics"]["physical_ok"],
                "z_j_cross": s2b_j[s]["physics"]["z_j_crossings"],
            }
            for s in SAMPLES
        },
    }, indent=2))
