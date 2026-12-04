"""CAMB-free background cosmology for Audit X19F (written independently of Track 19F's code).

Provides
- flat LCDM / CPL expansion rate with photons, massless and one massive neutrino eigenstate
  (Fermi-Dirac integral evaluated here, not taken from CAMB);
- comoving distances D_M, D_H, D_V on the DESI DR2 13-entry data-vector layout;
- the CosmoMC theta_MC approximation (Hu-Sugiyama z_*, approximate baryon loading R = 3e4 a omega_b)
  and its inversion to H0;
- r_d from the Aubourg et al. 2015 (arXiv:1411.1074, Eq. 16) fitting formula, and an exact
  sound-horizon integral to a supplied z_drag for validation against Planck chain r_drag.
"""
from functools import lru_cache
from math import exp, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parent
C_KMS = 299792.458
T_CMB = 2.7255
OMEGA_GAMMA = 2.47282e-5 * (T_CMB / 2.7255) ** 4  # photon omega_gamma h^2 at T_CMB
NU_FAC = 7.0 / 8.0 * (4.0 / 11.0) ** (4.0 / 3.0)  # one massless neutrino species relative to photons
Z_TARGET = 0.934


# ----------------------------------------------------------------------------- neutrinos
def _fd_energy(y):
    """I(y) = int_0^inf q^2 sqrt(q^2+y^2)/(e^q+1) dq."""
    f = lambda q: q * q * sqrt(q * q + y * y) / (exp(q) + 1.0) if q < 700 else 0.0
    val, _ = quad(f, 0.0, 60.0 + 2.0 * sqrt(y) if y < 1e3 else 60.0, limit=400, epsabs=0, epsrel=1e-12)
    return val


I0 = 7.0 * pi**4 / 120.0


@lru_cache(maxsize=1)
def _fd_spline():
    ys = np.logspace(-4, 6, 801)
    vals = np.array([_fd_energy(y) / I0 for y in ys])
    return CubicSpline(np.log(ys), np.log(vals))


def fd_ratio(y):
    """F(y) = I(y)/I(0): massive-to-massless energy density ratio at fixed temperature."""
    y = np.asarray(y, dtype=float)
    return np.exp(_fd_spline()(np.log(np.clip(y, 1e-4, 1e6))))


@lru_cache(maxsize=64)
def massive_y0(omnuh2, degeneracy):
    """Mass-to-temperature ratio y0 with g * NU_FAC * omega_gamma * F(y0) = omega_nu today."""
    target = omnuh2 / (degeneracy * NU_FAC * OMEGA_GAMMA)
    return brentq(lambda ly: float(fd_ratio(exp(ly))) - target, np.log(1.0), np.log(1e6), xtol=1e-14)


# ----------------------------------------------------------------------------- background
class Background:
    """Flat background; omegam includes massive neutrinos (CAMB/CosmoMC convention)."""

    def __init__(self, H0, ombh2, omch2, omnuh2=6.44827e-4, nnu=3.044, w0=-1.0, wa=0.0):
        self.H0, self.h = H0, H0 / 100.0
        self.ombh2, self.omch2, self.omnuh2, self.nnu = ombh2, omch2, omnuh2, nnu
        self.w0, self.wa = w0, wa
        self.g = nnu / 3.0  # one massive eigenstate carrying degeneracy nnu/3 (CAMB 'degenerate')
        self.n_massless = nnu - self.g
        h2 = self.h ** 2
        self.Ocb = (ombh2 + omch2) / h2
        self.Og = OMEGA_GAMMA / h2
        self.Onl = self.n_massless * NU_FAC * OMEGA_GAMMA / h2
        self.y0 = exp(massive_y0(round(omnuh2, 14), round(self.g, 14))) if omnuh2 > 0 else 0.0
        self.Onu_rel = self.g * NU_FAC * OMEGA_GAMMA / h2
        self.Onu0 = omnuh2 / h2
        self.Ode = 1.0 - self.Ocb - self.Og - self.Onl - self.Onu0

    @property
    def omegam(self):
        return self.Ocb + self.Onu0

    def E2(self, a):
        a = np.asarray(a, dtype=float)
        nu = self.Onu_rel * fd_ratio(self.y0 * a) / a**4 if self.omnuh2 > 0 else 0.0
        de = self.Ode * a ** (-3.0 * (1.0 + self.w0 + self.wa)) * np.exp(-3.0 * self.wa * (1.0 - a))
        return self.Ocb / a**3 + (self.Og + self.Onl) / a**4 + nu + de

    def H(self, z):
        return self.H0 * np.sqrt(self.E2(1.0 / (1.0 + np.asarray(z, dtype=float))))

    def DM(self, z, nodes=96):
        """Comoving distance by Gauss-Legendre on [0, z] (smooth integrand)."""
        x, w = np.polynomial.legendre.leggauss(nodes)
        z = np.atleast_1d(np.asarray(z, dtype=float))
        out = []
        for zz in z:
            t = 0.5 * zz * (x + 1.0)
            out.append(0.5 * zz * np.sum(w * C_KMS / self.H(t)))
        return np.array(out)

    def DM_quad(self, z):
        return quad(lambda t: C_KMS / float(self.H(t)), 0.0, z, epsabs=0, epsrel=1e-12, limit=200)[0]

    def theta_mc(self):
        """CosmoMC theta_MC approximation: Hu-Sugiyama z_*, R = 3e4 a omega_b, omdm includes nu."""
        ob, odm = self.ombh2, self.omch2 + self.omnuh2
        g1 = 0.0783 * ob ** (-0.238) / (1.0 + 39.5 * ob ** 0.763)
        g2 = 0.560 / (1.0 + 21.1 * ob ** 1.81)
        zstar = 1048.0 * (1.0 + 0.00124 * ob ** (-0.738)) * (1.0 + g1 * (odm + ob) ** g2)
        astar = 1.0 / (1.0 + zstar)
        hub = lambda a: self.H0 * sqrt(float(self.E2(a)))
        dsound = lambda a: C_KMS / (a * a * hub(a)) / sqrt(3.0 * (1.0 + 3.0e4 * a * ob))
        rs = quad(dsound, 1e-8, astar, epsabs=0, epsrel=1e-11, limit=400)[0]
        dm = quad(lambda a: C_KMS / (a * a * hub(a)), astar, 1.0, epsabs=0, epsrel=1e-11, limit=400)[0]
        return rs / dm

    def sound_horizon_to(self, zdrag):
        """Exact r_s(z_drag) with R = 3 rho_b / (4 rho_gamma)."""
        rfac = 3.0 * self.ombh2 / (4.0 * OMEGA_GAMMA)
        hub = lambda a: self.H0 * sqrt(float(self.E2(a)))
        integrand = lambda a: C_KMS / (a * a * hub(a)) / sqrt(3.0 * (1.0 + rfac * a))
        return quad(integrand, 1e-9, 1.0 / (1.0 + zdrag), epsabs=0, epsrel=1e-11, limit=400)[0]


def rd_aubourg(ombh2, omch2, omnuh2):
    """Aubourg et al. 2015 Eq. (16), calibrated to CAMB for N_eff = 3.046 (0.021% quoted accuracy)."""
    ocb = ombh2 + omch2
    return 55.154 * exp(-72.3 * (omnuh2 + 0.0006) ** 2) / (ocb ** 0.25351 * ombh2 ** 0.12807)


def h0_from_theta(theta100, ombh2, omch2, omnuh2=6.44827e-4, nnu=3.044, w0=-1.0, wa=0.0):
    f = lambda H0: Background(H0, ombh2, omch2, omnuh2, nnu, w0, wa).theta_mc() * 100.0 - theta100
    return brentq(f, 40.0, 100.0, xtol=1e-10)


# ----------------------------------------------------------------------------- DESI DR2 layout
def load_dr2():
    rows = [ln.split() for ln in (ROOT / "inputs/desi_dr2_bao_mean.txt").read_text().splitlines()
            if ln.strip() and not ln.startswith("#")]
    z = np.array([float(r[0]) for r in rows])
    y = np.array([float(r[1]) for r in rows])
    kind = [r[2] for r in rows]
    cov = np.loadtxt(ROOT / "inputs/desi_dr2_bao_cov.txt")
    return z, y, kind, cov


def target_index(z, kind):
    (i,) = [k for k, (zz, kk) in enumerate(zip(z, kind)) if abs(zz - Z_TARGET) < 1e-9 and kk == "DM_over_rs"]
    return i


def data_vector(bg, rd, z, kind):
    out = []
    for zz, kk in zip(z, kind):
        dm = float(bg.DM(zz)[0])
        dh = C_KMS / float(bg.H(zz))
        if kk == "DM_over_rs":
            out.append(dm / rd)
        elif kk == "DH_over_rs":
            out.append(dh / rd)
        elif kk == "DV_over_rs":
            out.append((zz * dm * dm * dh) ** (1.0 / 3.0) / rd)
        else:
            raise ValueError(kk)
    return np.array(out)


def analytic_point(params, z, kind, omnuh2=6.44827e-4, nnu=3.044):
    """Full CAMB-free prediction: theta_MC -> H0, Aubourg r_d, own distances."""
    w0, wa = params.get("w0", -1.0), params.get("wa", 0.0)
    H0 = h0_from_theta(params["theta100"], params["ombh2"], params["omch2"], omnuh2, nnu, w0, wa)
    bg = Background(H0, params["ombh2"], params["omch2"], omnuh2, nnu, w0, wa)
    rd = rd_aubourg(params["ombh2"], params["omch2"], omnuh2)
    return {"H0": H0, "rd": rd, "omegam": bg.omegam, "vector": data_vector(bg, rd, z, kind)}


# ----------------------------------------------------------------------------- Planck inputs
PLANCK_TABLE2_MEANS = {"ombh2": 0.02237, "omch2": 0.1200, "theta100": 1.04092}  # TT,TE,EE+lowE+lensing


def planck_covmat():
    path = ROOT / "inputs/planck2018_plikHM_TTTEEE_lowl_lowE_lensing.covmat"
    names = path.read_text().splitlines()[0].lstrip("#").split()
    full = np.loadtxt(path)
    ix = [names.index(k) for k in ("omegabh2", "omegach2", "theta")]
    return full[np.ix_(ix, ix)]


def load_chain():
    path = ROOT / "inputs/planck2018_lensing_chain_extract.tsv"
    header = path.read_text().splitlines()[0].split("\t")
    data = np.loadtxt(path, skiprows=1)
    return {name: data[:, k] for k, name in enumerate(header)}


def chain_dm_over_rd(chain, z=Z_TARGET, nodes=96, nnu=3.046):
    """Per-sample D_M(z)/r_drag from chain H0, omegam, omeganuh2 and CAMB r_drag (vectorised)."""
    x, w = np.polynomial.legendre.leggauss(nodes)
    t = 0.5 * z * (x + 1.0)
    a = 1.0 / (1.0 + t)
    H0 = chain["H0"]
    h2 = (H0 / 100.0) ** 2
    omnu = float(chain["omeganuh2"][0])
    assert np.all(chain["omeganuh2"] == omnu)
    g = nnu / 3.0
    y0 = exp(massive_y0(round(omnu, 14), round(g, 14)))
    Onu0 = omnu / h2
    Ocb = chain["omegam"] - Onu0
    Og = OMEGA_GAMMA / h2
    Onl = (nnu - g) * NU_FAC * OMEGA_GAMMA / h2
    Onurel = g * NU_FAC * OMEGA_GAMMA / h2
    Ode = 1.0 - Ocb - Og - Onl - Onu0
    F = fd_ratio(y0 * a)
    E2 = (Ocb[:, None] / a**3 + (Og + Onl)[:, None] / a**4 + Onurel[:, None] * F / a**4 + Ode[:, None])
    dm = 0.5 * z * np.sum(w * C_KMS / (H0[:, None] * np.sqrt(E2)), axis=1)
    return dm


def weighted_stats(x, w):
    m = np.average(x, weights=w)
    return m, sqrt(np.average((x - m) ** 2, weights=w))
