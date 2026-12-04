"""Independent background, growth and likelihood code for the X15E cosmology audit.

Written from the model definitions only (no Gate 6 or Track 15E code is imported).
Data enter only through the Gate 0 SHA-256 loader and manifest.

Definitions matched to the audited likelihood (they are model inputs, not code):
  * flat background, omega_r = 2.469e-5 (1 + 0.2271073 * 3.044), omega_nu = 0.06/93.14 counted in Omega_m;
  * r_d from the Aubourg et al. (2015) Eq. 16 fit; z_* from Hu-Sugiyama (1996) with Gate 6's -1.93 offset;
  * compressed Planck 2018 distance prior (R, l_A, omega_b) of Chen, Huang & Wang (2019);
  * DESI DR2 BAO (13 points), SDSS DR12 f sigma_8 marginal 3x3 block, one SN sample with the
    additive magnitude intercept profiled analytically;
  * smooth-dark-energy linear growth in ln a with Meszaros initial data.
"""

from __future__ import annotations

import csv
import math
from dataclasses import dataclass, field

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import cho_factor, cho_solve, cholesky, solve_triangular
from scipy.special import roots_legendre

from audit_common import GATE0_MIRROR, load_module, read_json, sha256

C_KMS = 299792.458
OMEGA_R_H2 = 2.469e-5 * (1 + 0.2271073 * 3.044)
OMEGA_NU_H2 = 0.06 / 93.14
CMB_MEAN = np.array([1.7502, 301.471, 0.02236])
CMB_SIG = np.array([0.0046, 0.090, 0.00015])
CMB_CORR = np.array([[1.0, 0.46, -0.66], [0.46, 1.0, -0.33], [-0.66, -0.33, 1.0]])
CMB_COV = np.outer(CMB_SIG, CMB_SIG) * CMB_CORR
EARLY_DE_CAP = 1e-3

BASE_BOUNDS = [(0.18, 0.48), (52.0, 84.0), (0.020, 0.025), (0.4, 1.3)]
EXTRA_BOUNDS = {"LCDM": [], "CPL": [(-2.0, -0.35), (-3.0, 1.5)], "CPL_np": [(-2.0, -0.35), (-3.0, 1.5)],
                "thawing": [(0.0, 1.0)], "freezing": [(0.0, 0.5), (0.5, 8.0)],
                "relaxation_free": [(0.0, 0.95), (0.01, 60.0)]}

_GL10 = roots_legendre(10)
_GL6 = roots_legendre(6)


def _gl(a, b, rule):
    x, w = rule
    return (b - a) / 2 * x + (b + a) / 2, (b - a) / 2 * w


# ---------------------------------------------------------------------------
# Background models
# ---------------------------------------------------------------------------


@dataclass
class Background:
    model: str
    om: float
    h0: float
    ob: float
    extra: tuple
    orad: float = field(init=False)
    ode: float = field(init=False)
    gamma: float = field(init=False, default=0.0)
    _ysol: object = field(init=False, default=None)

    def __post_init__(self):
        h = self.h0 / 100
        self.orad = OMEGA_R_H2 / h ** 2
        self.ode = 1 - self.om - self.orad
        if self.model in ("freezing", "relaxation_free"):
            f, q = self.extra
            self.gamma = q * math.sqrt(self.ode * (1 - f))       # Gamma_r / H0
            xend = math.log1p(1200.0) + 0.05

            def rhs(x, y):
                tot = self.om * np.exp(3 * x) + self.orad * np.exp(4 * x) + self.ode * (1 - f + f * np.exp(y[0]))
                return [self.gamma / np.sqrt(tot)]

            self._ysol = solve_ivp(rhs, (0.0, xend), [0.0], method="DOP853", rtol=1e-12, atol=1e-14,
                                   dense_output=True)

    # dark-energy density ratio rho/rho0 and equation of state at x = ln(1+z)
    def de(self, x):
        x = np.asarray(x, dtype=float)
        a = np.exp(-x)
        if self.model == "LCDM":
            return np.ones_like(x), -np.ones_like(x)
        if self.model in ("CPL", "CPL_np"):
            w0, wa = self.extra
            rho = np.exp(3 * ((1 + w0 + wa) * x - wa * (1 - a)))
            return rho, w0 + wa * (1 - a)
        if self.model == "thawing":
            (amp,) = self.extra
            t = self.orad / self.om
            integral = (1 - a ** 3) / 3 - t * (1 - a ** 2) / 2 + t * t * (1 - a) - t ** 3 * np.log((1 + t) / (a + t))
            rho = np.exp(3 * amp * (1 + t) * integral)
            return rho, -1 + amp * (1 + t) * a ** 4 / (a + t)
        f, _ = self.extra
        y = self._ysol.sol(x.ravel())[0].reshape(x.shape)
        rho = 1 - f + f * np.exp(y)
        e = np.sqrt(self.om * np.exp(3 * x) + self.orad * np.exp(4 * x) + self.ode * rho)
        return rho, -1 + self.gamma * f * np.exp(y) / (3 * rho * e)

    def e2(self, x):
        rho, _ = self.de(x)
        return self.om * np.exp(3 * x) + self.orad * np.exp(4 * x) + self.ode * rho

    def comoving(self, x):
        """D_M H0 / c at arbitrary x = ln(1+z) <= 1.26 via a Hermite-interpolated cumulative table."""
        return self._table()(np.asarray(x, dtype=float))

    def _table(self):
        if getattr(self, "_tab", None) is None:
            h = 1 / 256
            grid = np.arange(0, 1.27 + h, h)
            xs, ws = [], []
            for a, b in zip(grid[:-1], grid[1:]):
                xx, ww = _gl(a, b, _GL6)
                xs.append(xx)
                ws.append(ww)
            xs, ws = np.concatenate(xs), np.concatenate(ws)
            vals = np.exp(xs) / np.sqrt(self.e2(xs))
            inc = (vals * ws).reshape(len(grid) - 1, -1).sum(axis=1)
            dvals = np.concatenate([[0.0], np.cumsum(inc)])
            deriv = np.exp(grid) / np.sqrt(self.e2(grid))

            def interp(x):
                i = np.clip((x / h).astype(int), 0, len(grid) - 2)
                u = x / h - i
                h00 = (1 + 2 * u) * (1 - u) ** 2
                h10 = u * (1 - u) ** 2
                h01 = u * u * (3 - 2 * u)
                h11 = u * u * (u - 1)
                return h00 * dvals[i] + h10 * h * deriv[i] + h01 * dvals[i + 1] + h11 * h * deriv[i + 1]

            self._tab = interp
        return self._tab

    def comoving_far(self, x):
        edges = np.linspace(0, x, 41)
        tot = 0.0
        for a, b in zip(edges[:-1], edges[1:]):
            xx, ww = _gl(a, b, _GL10)
            tot += float(np.sum(ww * np.exp(xx) / np.sqrt(self.e2(xx))))
        return tot

    def early(self):
        h = self.h0 / 100
        ocb = self.om * h * h - OMEGA_NU_H2
        ob = self.ob
        g1 = 0.0783 * ob ** -0.238 / (1 + 39.5 * ob ** 0.763)
        g2 = 0.560 / (1 + 21.1 * ob ** 1.81)
        zstar = 1048 * (1 + 0.00124 * ob ** -0.738) * (1 + g1 * ocb ** g2) - 1.93
        astar = 1 / (1 + zstar)
        rb = 31500 * ob * (2.7255 / 2.7) ** -4
        # r_s(z_*) = (c/100) int_0^a* da / sqrt(3 (1 + R a) (ocb a + omega_r)) with a = v^2
        v, w = _gl(0.0, math.sqrt(astar), roots_legendre(64))
        a = v * v
        rs = (C_KMS / 100) * float(np.sum(w * 2 * v / np.sqrt(3 * (1 + rb * a) * (ocb * a + OMEGA_R_H2))))
        rd = 55.154 * math.exp(-72.3 * (OMEGA_NU_H2 + 0.0006) ** 2) / (ocb ** 0.25351 * ob ** 0.12807)
        return zstar, rs, rd

    def growth_rate(self, z):
        """f D / D(z=0) at the requested redshifts (sigma_8 multiplies this)."""
        aeq = self.orad / self.om
        ai = 1e-3

        def rhs(n, y):
            x = -n
            rho, w = self.de(np.array([x]))
            dm = self.om * math.exp(3 * x)
            dr = self.orad * math.exp(4 * x)
            dd = self.ode * rho[0]
            tot = dm + dr + dd
            weff = (dr / 3 + w[0] * dd) / tot
            return [y[1], -(0.5 - 1.5 * weff) * y[1] + 1.5 * dm / tot * y[0]]

        ns = np.sort(np.concatenate([-np.log1p(np.asarray(z, dtype=float)), [0.0]]))
        sol = solve_ivp(rhs, (math.log(ai), 0.0), [ai + 2 * aeq / 3, ai], method="DOP853",
                        rtol=1e-10, atol=1e-14, t_eval=ns)
        d0 = sol.y[0][-1]
        lookup = dict(zip(np.round(sol.t, 12), sol.y[1]))
        return np.array([lookup[round(-math.log1p(zz), 12)] for zz in z]) / d0

    def early_de_fraction(self, zstar):
        x = np.array([math.log1p(zstar)])
        rho, _ = self.de(x)
        return float(self.ode * rho[0] / self.e2(x)[0])


# ---------------------------------------------------------------------------
# Data and likelihood
# ---------------------------------------------------------------------------


class Data:
    def __init__(self, sn_name: str, use_rsd: bool = True, use_cmb: bool = True):
        loader = load_module(GATE0_MIRROR / "dataset_loaders.py", "gate0_dataset_loaders")
        manifest = loader.load_manifest()["files"]
        self.manifest_count = len(manifest)
        self.loader_sha256 = sha256(GATE0_MIRROR / "dataset_loaders.py")
        self.manifest_sha256 = sha256(GATE0_MIRROR / "datasets_manifest.json")
        verified = {}
        for key in manifest:
            p = loader.verified_path(key)
            verified[key] = sha256(p) == manifest[key]["sha256"]
        self.all_verified = all(verified.values()) and len(verified) == 27
        bao = loader.load_desi_dr2_bao()
        self.bao_z = bao["z"]
        self.bao_tag = np.array(bao["quantities"])
        self.bao_mean = bao["mean"]
        self.bao_L = cholesky(bao["cov"], lower=True)
        rsd = loader.load_sdss_dr12_fs8()
        mask = np.array(rsd["tags"]) == "f_sigma8"
        self.rsd_full = rsd
        self.rsd_z = rsd["z"][mask]
        self.rsd_mean = rsd["mean"][mask]
        self.rsd_L = cholesky(rsd["cov"][np.ix_(mask, mask)], lower=True)
        self.use_rsd, self.use_cmb = use_rsd, use_cmb
        self.cmb_mean = CMB_MEAN.copy()
        self.cmb_L = cholesky(CMB_COV, lower=True)
        self.sn_name = sn_name
        if sn_name == "DES-SN5YR":
            sn = loader.load_desy5_sn()
            with open(loader.verified_path("desy5_hd"), encoding="utf-8", newline="") as fh:
                zhel = np.array([float(r["zHEL"]) for r in csv.DictReader(fh)])
            z, mu, cov = sn["zHD"], sn["MU"], sn["cov_tot"]
        elif sn_name == "Pantheon+":
            sn = loader.load_pantheon_plus_sn()
            with open(loader.verified_path("pantheon_dat"), encoding="utf-8") as fh:
                header = fh.readline().split()
                rows = [line.split() for line in fh if line.strip()]
            zhel = np.array([float(r[header.index("zHEL")]) for r in rows])
            calib = np.array([int(r[header.index("IS_CALIBRATOR")]) for r in rows])
            mask = sn["zHD"] > 0.01
            self.pantheon_calibrators_kept = int(calib[mask].sum())
            z, zhel, mu = sn["zHD"][mask], zhel[mask], sn["m_b_corr"][mask]
            cov = sn["cov"][np.ix_(mask, mask)]
        else:
            raise ValueError(sn_name)
        self.sn_z, self.sn_zhel, self.sn_mu = z, zhel, mu
        self.sn_x = np.log1p(z)
        self.sn_L = cholesky(cov, lower=True)
        ones = solve_triangular(self.sn_L, np.ones(len(z)), lower=True)
        self.sn_u = ones / np.linalg.norm(ones)
        self.n_sn = len(z)

    def n_data(self):
        return len(self.bao_z) + (len(self.rsd_z) if self.use_rsd else 0) + self.n_sn + (3 if self.use_cmb else 0)


def unpack(model, theta):
    om, h0, ob, s8 = theta[:4]
    extra = tuple(theta[4:])
    if model == "CPL_np":       # theta[4:] = (alpha, beta): w0 = -1 + alpha^2, w0 + wa = -1 + beta^2
        al, be = extra
        w0 = -1 + al * al
        extra = (w0, -1 + be * be - w0)
    return om, h0, ob, s8, extra


def predictions(model, theta, data: Data):
    om, h0, ob, s8, extra = unpack(model, theta)
    bg = Background("CPL" if model == "CPL_np" else model, om, h0, ob, extra)
    zstar, rs, rd = bg.early()
    dh = C_KMS / h0
    xb = np.log1p(data.bao_z)
    dm = dh * bg.comoving(xb)
    dhz = dh / np.sqrt(bg.e2(xb))
    dv = np.cbrt(data.bao_z * dm * dm * dhz)
    bao = np.where(data.bao_tag == "DM_over_rs", dm, np.where(data.bao_tag == "DH_over_rs", dhz, dv)) / rd
    rsd = s8 * bg.growth_rate(data.rsd_z) if data.use_rsd else np.zeros(0)
    dsn = bg.comoving(data.sn_x)
    sn = 5 * np.log10((1 + data.sn_zhel) * dsn)
    dstar = bg.comoving_far(math.log1p(zstar))
    cmb = np.array([math.sqrt(om) * dstar, math.pi * dh * dstar / rs, ob])
    return {"bao": bao, "rsd": rsd, "sn": sn, "cmb": cmb, "early_de": bg.early_de_fraction(zstar),
            "background": bg, "extra": extra}


def whitened(model, theta, data: Data, pred=None):
    p = predictions(model, theta, data) if pred is None else pred
    r_bao = solve_triangular(data.bao_L, p["bao"] - data.bao_mean, lower=True)
    parts = [r_bao]
    if data.use_rsd:
        parts.append(solve_triangular(data.rsd_L, p["rsd"] - data.rsd_mean, lower=True))
    w = solve_triangular(data.sn_L, p["sn"] - data.sn_mu, lower=True)
    parts.append(w - data.sn_u * (data.sn_u @ w))
    if data.use_cmb:
        parts.append(solve_triangular(data.cmb_L, p["cmb"] - data.cmb_mean, lower=True))
    return np.concatenate(parts), p


def chi2_components(model, theta, data: Data):
    p = predictions(model, theta, data)
    out = {}
    out["bao"] = float(np.sum(solve_triangular(data.bao_L, p["bao"] - data.bao_mean, lower=True) ** 2))
    if data.use_rsd:
        out["rsd"] = float(np.sum(solve_triangular(data.rsd_L, p["rsd"] - data.rsd_mean, lower=True) ** 2))
    w = solve_triangular(data.sn_L, p["sn"] - data.sn_mu, lower=True)
    out["sn"] = float(w @ w - (data.sn_u @ w) ** 2)
    if data.use_cmb:
        out["cmb"] = float(np.sum(solve_triangular(data.cmb_L, p["cmb"] - data.cmb_mean, lower=True) ** 2))
    out["total"] = float(sum(out.values()))
    out["early_de_fraction"] = p["early_de"]
    return out


def freezing_margin(theta):
    """Local freezing condition w_a = (dw/dx)_0 >= 0 written as gamma(1-f) - 1.5 Om - 2 Or - gamma Ode f/2."""
    om, h0, ob, s8, (f, q) = theta[0], theta[1], theta[2], theta[3], tuple(theta[4:])
    orad = OMEGA_R_H2 / (h0 / 100) ** 2
    ode = 1 - om - orad
    gam = q * math.sqrt(ode * (1 - f))
    return gam * (1 - f) - 1.5 * om - 2 * orad - gam * ode * f / 2


def freezing_boundary_q(om, h0, f):
    orad = OMEGA_R_H2 / (h0 / 100) ** 2
    ode = 1 - om - orad
    denom = 1 - f - ode * f / 2
    gam = (1.5 * om + 2 * orad) / denom
    return gam / math.sqrt(ode * (1 - f))


def cpl_w0wa(theta, model):
    if model == "CPL_np":
        return unpack(model, theta)[4]
    return tuple(theta[4:6])
