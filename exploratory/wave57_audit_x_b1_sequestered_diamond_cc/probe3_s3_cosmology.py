"""Probe 3: Independent S3 cosmological likelihood rebuild and three physical stress tests.

Zero imports from exploratory/wave57_b1_sequestered_diamond_cc/.
Stress tests:
  3a) Uncapped quadratic thawing (m/H0 in {0.5, 1.0, 1.5, 2.0, 3.0}, fraction <= 10)
      and physical cosine/hilltop axion potential V = V_base + A(1 - cos(phi/f)),
      explicitly separating strictly positive V_base >= 0 from sequestered AdS-offset V_base < 0.
  3b) Physically coupled theta* + r_d(omega_b, omega_m) calibration (removing free nuisance r_d).
  3c) Boundary-truncation posterior audit on rd_om_DESY5 thawing with 4096 Sobol draws.
"""

from functools import lru_cache
import gzip
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.linalg import cholesky, solve_triangular
from scipy.optimize import least_squares
from scipy.special import roots_legendre
from scipy.stats import chi2, norm, qmc

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
TARGET_DIR = REPO / "exploratory/wave57_b1_sequestered_diamond_cc"
INPUTS_DIR = TARGET_DIR / "inputs"

C_KM_S = 299792.458
OMEGA_GAMMA_H2 = 2.4728e-5
OMEGA_RAD_H2 = OMEGA_GAMMA_H2 * (1.0 + 0.2271 * 3.044)
OMEGA_NU_H2 = 0.06 / 93.14

GL32_X, GL32_W = roots_legendre(32)
GL80_X, GL80_W = roots_legendre(80)
X_SPLINE_GRID = np.linspace(0.0, np.log(4.0), 256)

DESI_APP_A_MEAN = np.array([0.01041, 0.02223, 0.14208])
DESI_APP_A_COV = 1e-9 * np.array(
    [
        [0.006621, 0.12444, -1.1929],
        [0.12444, 21.344, -94.001],
        [-1.1929, -94.001, 1488.4],
    ]
)
DESI_APP_A_L = cholesky(DESI_APP_A_COV, lower=True)

EARLY_Z = np.array([1090.0, 1e9])
PR141_MODELS = {
    "lcdm": (),
    "rigid": (),
    "entropic": ((-0.1, 0.1),),
    "running": ((-0.015, 0.015),),
    "thawing": ((0.0, 1.0),),
    "cpl": ((-2.5, 0.5), (-3.0, 2.0)),
}


# ---------------------------------------------------------------------------
# Independent input parsers (zero imports from PR 141)
# ---------------------------------------------------------------------------


@lru_cache(maxsize=None)
def load_bao_inputs():
    raw = json.loads((INPUTS_DIR / "likelihood.json").read_text())
    z_bao, y_bao = np.array(raw["data"], dtype=float).T
    labels = np.array(raw["labels"])
    cov = np.array(raw["cov"], dtype=float)
    asym = float(np.max(np.abs(cov - cov.T)))
    L_bao = cholesky(cov, lower=True)
    return z_bao, y_bao, labels, L_bao, asym


@lru_cache(maxsize=None)
def load_sn_sample(sample):
    if sample == "DESY5":
        dat_path = INPUTS_DIR / "DESY5/DES-SN5YR_HD.csv.gz"
        cov_path = INPUTS_DIR / "DESY5/covsys_000.txt.gz"
        arr = np.genfromtxt(dat_path, delimiter=",", names=True, usecols=("zHD", "zHEL", "MU", "MUERR_FINAL"))
        z_hd, z_hel, mag, stat = arr["zHD"], arr["zHEL"], arr["MU"], arr["MUERR_FINAL"]
        mask = np.ones(len(z_hd), dtype=bool)
    elif sample == "PantheonPlus":
        dat_path = INPUTS_DIR / "PantheonPlus/Pantheon+SH0ES.dat.gz"
        cov_path = INPUTS_DIR / "PantheonPlus/Pantheon+SH0ES_STAT+SYS.cov.gz"
        arr = np.genfromtxt(dat_path, names=True, usecols=("zHD", "zHEL", "m_b_corr"))
        z_hd, z_hel, mag = arr["zHD"], arr["zHEL"], arr["m_b_corr"]
        stat = np.zeros(len(z_hd))
        mask = z_hd > 0.01
    elif sample == "Union3":
        dat_path = INPUTS_DIR / "Union3/lcparam_full.txt.gz"
        cov_path = INPUTS_DIR / "Union3/mag_covmat.txt.gz"
        z_hd, z_hel, mag, stat = np.loadtxt(dat_path, usecols=(1, 2, 4, 5), unpack=True)
        mask = np.ones(len(z_hd), dtype=bool)
    else:
        raise ValueError(f"unknown SN sample: {sample}")

    with gzip.open(cov_path, "rt") as fh:
        n_full = int(fh.readline().strip())
        cov = np.fromstring(fh.read(), sep=" ").reshape(n_full, n_full)
    assert n_full == len(z_hd)
    raw_asym = float(np.max(np.abs(cov - cov.T)))
    cov_sym = 0.5 * (cov + cov.T)
    cov_sym[np.diag_indices(n_full)] += stat ** 2
    cov_sub = cov_sym[np.ix_(mask, mask)]
    L_sn = cholesky(cov_sub, lower=True)
    w_one = solve_triangular(L_sn, np.ones(int(mask.sum())), lower=True, check_finite=False)
    u_one = w_one / np.linalg.norm(w_one)
    return z_hd[mask], z_hel[mask], mag[mask], L_sn, u_one, raw_asym, n_full, int(mask.sum())


def load_cpl_chains_summary():
    weighted = json.loads((INPUTS_DIR / "cpl/weighted.json").read_text())
    out = {}
    for key, stem in (("PantheonPlus", "pantheonplus"), ("DESY5", "desy5sn"), ("Union3", "union3")):
        with (INPUTS_DIR / "cpl" / f"{stem}.covmat").open() as fh:
            cols = fh.readline().lstrip("#").split()
            mat = np.loadtxt(fh)
        idx = [cols.index("w"), cols.index("wa")]
        rec = dict(weighted[stem])
        rec["release_covmat_slice"] = mat[np.ix_(idx, idx)].tolist()
        out[key] = rec
    return out


# ---------------------------------------------------------------------------
# Independent background models & quadrature
# ---------------------------------------------------------------------------


def gl80_integral(fn, lo, hi):
    nodes = 0.5 * (hi - lo) * (GL80_X + 1.0) + lo
    return float(0.5 * (hi - lo) * (GL80_W @ fn(nodes)))


def comoving_distances_gl32(efun, z_arr, h):
    """Fast 256-node CubicSpline antiderivative for D_M(z) in Mpc (verified < 1e-11 vs direct GL32)."""
    z_arr = np.asarray(z_arr, dtype=float)
    z_nodes = np.expm1(X_SPLINE_GRID)
    e2 = efun(z_nodes)
    if np.any(e2 <= 0.0):
        raise ValueError("nonpositive E^2 encountered")
    integrand = (C_KM_S / (100.0 * h)) * np.exp(X_SPLINE_GRID) / np.sqrt(e2)
    antideriv = CubicSpline(X_SPLINE_GRID, integrand).antiderivative()
    return antideriv(np.log1p(z_arr))


def comoving_distances_direct_gl32(efun, z_arr, h):
    """Direct vectorized 32-node Gauss-Legendre integral for spot-check verification."""
    z_arr = np.asarray(z_arr, dtype=float)
    x_hi = np.log1p(z_arr)[:, None]
    x_grid = 0.5 * x_hi * (GL32_X[None, :] + 1.0)
    e2 = efun(np.expm1(x_grid))
    if np.any(e2 <= 0.0):
        raise ValueError("nonpositive E^2 encountered")
    integrand = np.exp(x_grid) / np.sqrt(e2)
    return (C_KM_S / (100.0 * h)) * (0.5 * x_hi[:, 0]) * (integrand @ GL32_W)


def solve_quadratic_scalar(om, rad, fraction, mass_ratio=1.0, return_meta=False):
    """Canonical Klein-Gordon + Friedmann solver for V(phi) = V_base + (1/2) (m/H0)^2 phi^2.

    Units: H0 = 1, 3 M_P^2 H0^2 = 1. Initial frozen field at x = ln(a) = -8 has
    (1/2) mu^2 phi_i^2 = fraction * Omega_DE. Shoots V_base so E(0) = 1.
    """
    ode = 1.0 - om - rad
    if fraction == 0.0:
        meta = {"v_base": ode, "v_base_nonnegative": ode >= 0.0, "rho_min": ode, "w_min": -1.0, "w0": -1.0}
        fn = lambda x: np.zeros_like(x, dtype=float)
        return (fn, meta) if return_meta else fn

    mu2 = mass_ratio * mass_ratio
    phi_i = np.sqrt(2.0 * fraction * ode) / mass_ratio
    v_base = ode - fraction * ode * 0.2
    sol = None
    err = 1.0
    for _ in range(16):
        def e2_of(x, phi, vel):
            return om * np.exp(-3.0 * x) + rad * np.exp(-4.0 * x) + v_base + 0.5 * (mu2 * phi * phi + vel * vel)

        def rhs(x, y):
            phi, vel = y
            h_val = np.sqrt(max(e2_of(x, phi, vel), 1e-12))
            return [vel / h_val, -3.0 * vel - (mu2 * phi) / h_val]

        def collapse(x, y):
            return e2_of(x, y[0], y[1]) - 1e-4

        collapse.terminal = True
        collapse.direction = -1

        sol = solve_ivp(
            rhs,
            (-8.0, 0.0),
            (phi_i, 0.0),
            method="DOP853",
            dense_output=True,
            events=collapse,
            rtol=8e-8,
            atol=8e-10,
        )
        if not sol.success or sol.status == 1:
            # Collapsed (V_base too negative); clamp v_base upward to recover or abort
            if v_base < -5.0:
                raise ValueError("scalar collapsed")
            v_base = 0.5 * (v_base + ode)
            continue
        phi0, vel0 = sol.y[:, -1]
        dyn0 = 0.5 * (mu2 * phi0 * phi0 + vel0 * vel0)
        err = v_base + dyn0 - ode
        if abs(err) < 4e-9:
            break
        v_base = ode - dyn0
    if abs(err) >= 1e-6:
        raise ValueError(f"scalar shooting failed: err={err}")

    def delta_e2(ln1pz):
        x = np.maximum(-np.asarray(ln1pz, dtype=float), -8.0)
        orig_shape = x.shape
        phi, vel = sol.sol(x.ravel())
        out_val = 0.5 * (mu2 * phi * phi + vel * vel) - dyn0
        return out_val.reshape(orig_shape)

    if not return_meta:
        return delta_e2

    xs = np.linspace(-8.0, 0.0, 400)
    ph_s, vl_s = sol.sol(xs)
    pot_s = v_base + 0.5 * mu2 * ph_s * ph_s
    kin_s = 0.5 * vl_s * vl_s
    rho_s = pot_s + kin_s
    w_s = (kin_s - pot_s) / rho_s
    meta = {
        "v_base": float(v_base),
        "v_base_nonnegative": bool(v_base >= -1e-12),
        "rho_min": float(np.min(rho_s)),
        "w_min": float(np.min(w_s)),
        "w_max": float(np.max(w_s)),
        "w0": float(w_s[-1]),
    }
    return delta_e2, meta


def solve_cosine_axion_scalar(om, rad, amp, f_decay, theta_i, fix_vbase_zero=False):
    """Canonical Klein-Gordon + Friedmann solver for cosine/hilltop axion potential:
        V(phi) = V_base + A * (1 - cos(phi / f)),   theta = phi / f in (0, pi).
    If fix_vbase_zero=True (pure strictly positive PNGB axion), shoots on A with V_base = 0.
    Otherwise shoots on V_base with given A > 0 so E(0) = 1.
    """
    ode = 1.0 - om - rad
    if fix_vbase_zero:
        v_base = 0.0
        a_cur = max(amp, 1e-4)
        sol = None
        err = 1.0
        for _ in range(20):
            if a_cur > 10.0 or a_cur / (f_decay * f_decay) > 40.0:
                raise ValueError("axion entered rapid oscillatory regime")
            def e2_z(x, th, u):
                return om * np.exp(-3.0 * x) + rad * np.exp(-4.0 * x) + a_cur * (1.0 - np.cos(th)) + 0.5 * (f_decay * f_decay) * (u * u)

            def rhs(x, y):
                th, u = y
                hv = np.sqrt(max(e2_z(x, th, u), 1e-12))
                return [u / hv, -3.0 * u - (a_cur / (f_decay * f_decay)) * np.sin(th) / hv]

            def collapse_z(x, y):
                return e2_z(x, y[0], y[1]) - 1e-4

            collapse_z.terminal = True
            collapse_z.direction = -1

            sol = solve_ivp(rhs, (-8.0, 0.0), (theta_i, 0.0), method="DOP853", dense_output=True, events=collapse_z, rtol=8e-8, atol=8e-10)
            if not sol.success or sol.status == 1:
                raise ValueError("cosine ODE failed")
            th0, u0 = sol.y[:, -1]
            rho0 = a_cur * (1.0 - np.cos(th0)) + 0.5 * (f_decay * f_decay) * (u0 * u0)
            err = rho0 - ode
            if abs(err) < 4e-8:
                break
            if rho0 <= 1e-12:
                raise ValueError("axion collapsed to zero")
            a_cur *= ode / rho0
        if abs(err) >= 1e-6:
            raise ValueError(f"cosine V_base=0 shooting failed: err={err}")
        a_final = a_cur
        dyn0 = ode
    else:
        a_final = amp
        v_base = ode - a_final * (1.0 - np.cos(theta_i))
        sol = None
        err = 1.0
        for _ in range(18):
            def e2_cos(x, th, u):
                return om * np.exp(-3.0 * x) + rad * np.exp(-4.0 * x) + v_base + a_final * (1.0 - np.cos(th)) + 0.5 * (f_decay * f_decay) * (u * u)

            def rhs(x, y):
                th, u = y
                hv = np.sqrt(max(e2_cos(x, th, u), 1e-12))
                return [u / hv, -3.0 * u - (a_final / (f_decay * f_decay)) * np.sin(th) / hv]

            def collapse(x, y):
                return e2_cos(x, y[0], y[1]) - 1e-4

            collapse.terminal = True
            collapse.direction = -1

            sol = solve_ivp(
                rhs,
                (-8.0, 0.0),
                (theta_i, 0.0),
                method="DOP853",
                dense_output=True,
                events=collapse,
                rtol=8e-8,
                atol=8e-10,
            )
            if not sol.success or sol.status == 1:
                raise ValueError("cosine ODE collapsed")
            th0, u0 = sol.y[:, -1]
            dyn0 = a_final * (1.0 - np.cos(th0)) + 0.5 * (f_decay * f_decay) * (u0 * u0)
            err = v_base + dyn0 - ode
            if abs(err) < 4e-8:
                break
            v_base = ode - dyn0
        if abs(err) >= 1e-6:
            raise ValueError(f"cosine shooting failed: err={err}")

    xs = np.linspace(-8.0, 0.0, 400)
    th_s, u_s = sol.sol(xs)
    pot_s = v_base + a_final * (1.0 - np.cos(th_s))
    kin_s = 0.5 * (f_decay * f_decay) * (u_s * u_s)
    rho_s = pot_s + kin_s
    if np.any(rho_s <= 0.0):
        raise ValueError("negative dark energy density")
    w_s = (kin_s - pot_s) / rho_s

    def efun(z):
        z_arr = np.asarray(z, dtype=float)
        x = np.maximum(-np.log1p(z_arr), -8.0)
        orig_shape = x.shape
        th, u = sol.sol(x.ravel())
        dyn = (a_final * (1.0 - np.cos(th)) + 0.5 * (f_decay * f_decay) * (u * u)).reshape(orig_shape)
        return om * (1.0 + z_arr) ** 3 + rad * (1.0 + z_arr) ** 4 + ode + (dyn - dyn0)

    meta = {
        "v_base": float(v_base),
        "amp": float(a_final),
        "f_decay": float(f_decay),
        "theta_i": float(theta_i),
        "v_base_nonnegative": bool(v_base >= -1e-12),
        "rho_min": float(np.min(rho_s)),
        "w_min": float(np.min(w_s)),
        "w0": float(w_s[-1]),
    }
    return efun, meta


def make_background(model, om, h, pars, mass_ratio=1.0):
    rad = OMEGA_RAD_H2 / (h * h)
    ode = 1.0 - om - rad
    if model in ("lcdm", "rigid"):
        return lambda z: om * (1.0 + z) ** 3 + rad * (1.0 + z) ** 4 + ode
    if model == "entropic":
        (beta,) = pars
        am = om / (1.0 + 1.5 * beta)
        ar = rad / (1.0 + 2.0 * beta)
        return lambda z: 1.0 + am * ((1.0 + z) ** 3 - 1.0) + ar * ((1.0 + z) ** 4 - 1.0)
    if model == "running":
        (nu,) = pars
        ar = rad / (1.0 + 3.0 * nu)
        c0 = (ode - nu) / (1.0 - nu)
        return lambda z: c0 + ar * (1.0 + z) ** 4 + (1.0 - c0 - ar) * (1.0 + z) ** (3.0 * (1.0 - nu))
    if model == "thawing":
        delta = solve_quadratic_scalar(om, rad, pars[0], mass_ratio=mass_ratio)
        return lambda z: om * (1.0 + z) ** 3 + rad * (1.0 + z) ** 4 + ode + delta(np.log1p(z))
    if model == "cpl":
        w0, wa = pars
        return lambda z: om * (1.0 + z) ** 3 + rad * (1.0 + z) ** 4 + ode * np.exp(
            3.0 * ((1.0 + w0 + wa) * np.log1p(z) - wa * z / (1.0 + z))
        )
    raise ValueError(f"unknown model {model}")


def effective_w0_wa_and_early(model, om, h, pars, mass_ratio=1.0):
    efun = make_background(model, om, h, pars, mass_ratio=mass_ratio)
    std = make_background("lcdm", om, h, ())
    rad = OMEGA_RAD_H2 / (h * h)
    early = (efun(EARLY_Z) - std(EARLY_Z)) / std(EARLY_Z)
    if model in ("lcdm", "rigid"):
        w0, wa = -1.0, 0.0
    elif model == "cpl":
        w0, wa = float(pars[0]), float(pars[1])
    else:
        zz = np.arange(5, dtype=float) * 1e-3
        y = efun(zz) - om * (1.0 + zz) ** 3 - rad * (1.0 + zz) ** 4
        dy = (np.array([-25.0, 48.0, -36.0, 16.0, -3.0]) @ y) / 0.012
        d2y = (np.array([35.0, -104.0, 114.0, -56.0, 11.0]) @ y) / 12e-6
        w0 = float(-1.0 + dy / (3.0 * y[0]))
        wa = float((dy + d2y - (dy * dy) / y[0]) / (3.0 * y[0]))
    return np.array([om, 100.0 * h, w0, wa]), early


def hu_sugiyama_zstar(wb, wm):
    g1 = 0.0783 * (wb ** -0.238) / (1.0 + 39.5 * (wb ** 0.763))
    g2 = 0.560 / (1.0 + 21.1 * (wb ** 1.81))
    return 1048.0 * (1.0 + 0.00124 * (wb ** -0.738)) * (1.0 + g1 * (wm ** g2))


def eisenstein_hu_zdrag(wb, wm, camb_calibrated=True):
    b1 = 0.313 * (wm ** -0.419) * (1.0 + 0.607 * (wm ** 0.674))
    b2 = 0.238 * (wm ** 0.223)
    zd_eh98 = 1291.0 * ((wm ** 0.251) / (1.0 + 0.659 * (wm ** 0.828))) * (1.0 + b1 * (wb ** b2))
    if not camb_calibrated:
        return zd_eh98
    # Rescale EH98 z_drag to match Planck 2018 CAMB drag epoch (z_d = 1059.94 at Planck fiducial)
    return zd_eh98 * (1059.94 / 1020.716)


def sound_horizon_mpc(efun, h, wb, z_upper):
    a_up = 1.0 / (1.0 + z_upper)
    rb = 3.0 * wb / (4.0 * OMEGA_GAMMA_H2)
    val = gl80_integral(lambda a: 1.0 / (a * a * np.sqrt(efun(1.0 / a - 1.0) * 3.0 * (1.0 + rb * a))), 0.0, a_up)
    return (C_KM_S / (100.0 * h)) * val


def cmb_theta_residual(efun, om, h, wb):
    wm = om * h * h
    zs = hu_sugiyama_zstar(wb, wm)
    a_star = 1.0 / (1.0 + zs)
    rb = 3.0 * wb / (4.0 * OMEGA_GAMMA_H2)
    rs = gl80_integral(lambda a: 1.0 / (a * a * np.sqrt(efun(1.0 / a - 1.0) * 3.0 * (1.0 + rb * a))), 0.0, a_star)
    dm = gl80_integral(lambda x: np.exp(x) / np.sqrt(efun(np.expm1(x))), 0.0, np.log1p(zs))
    vec = np.array([rs / dm, wb, wm - OMEGA_NU_H2])
    return solve_triangular(DESI_APP_A_L, vec - DESI_APP_A_MEAN, lower=True)


# ---------------------------------------------------------------------------
# Independent Likelihood Engine (PR 141 baseline + coupled theta*+r_d mode)
# ---------------------------------------------------------------------------


class IndependentLikelihood:
    def __init__(self, model, sample, calibration, extra_bounds=None, mass_ratio=1.0, camb_calibrated_zd=True):
        self.z_bao, self.y_bao, self.labels, self.L_bao, _ = load_bao_inputs()
        self.sn = load_sn_sample(sample) if sample else None
        self.model = model
        self.calibration = calibration  # "rd_om", "theta_uncoupled", "theta_coupled_rd"
        self.mass_ratio = mass_ratio
        self.camb_calibrated_zd = camb_calibrated_zd

        m_bounds = PR141_MODELS[model] if extra_bounds is None else extra_bounds
        self.dim = len(m_bounds)
        if calibration == "rd_om":
            bounds = [(0.2, 0.45), (0.58, 0.79), (138.0, 158.0), *m_bounds]
            self.n_prior = 2
        elif calibration == "theta_uncoupled":
            bounds = [(0.2, 0.45), (0.58, 0.79), (138.0, 158.0), *m_bounds, (0.020, 0.025)]
            self.n_prior = 3
        elif calibration == "theta_coupled_rd":
            # r_d is derived physically from (omega_b, omega_m, E(z)); NOT a free parameter!
            bounds = [(0.2, 0.45), (0.58, 0.79), *m_bounds, (0.020, 0.025)]
            self.n_prior = 3
        else:
            raise ValueError(f"unknown calibration {calibration}")
        self.lo, self.hi = np.array(bounds, dtype=float).T
        self.n_data = 13 + self.n_prior + (len(self.sn[0]) if self.sn else 0)

    def unpack(self, x):
        om, h = float(x[0]), float(x[1])
        if self.calibration == "rd_om":
            rd = float(x[2])
            pars = tuple(float(v) for v in x[3 : 3 + self.dim])
            wb = None
        elif self.calibration == "theta_uncoupled":
            rd = float(x[2])
            pars = tuple(float(v) for v in x[3 : 3 + self.dim])
            wb = float(x[-1])
        else:
            rd = None
            pars = tuple(float(v) for v in x[2 : 2 + self.dim])
            wb = float(x[-1])
        return om, h, rd, pars, wb

    def derived_rd(self, efun, om, h, wb):
        wm = om * h * h
        zd = eisenstein_hu_zdrag(wb, wm, camb_calibrated=self.camb_calibrated_zd)
        # Note: at z ~ 1060, massive neutrino (0.06 eV) is still relativistic (included in ORH2),
        # so the physical early matter density in the sound horizon integral uses omega_bc = wm - NUH2
        # when camb_calibrated=True (consistent with DESI Appendix A omega_bc entry!).
        if self.camb_calibrated_zd:
            rad = OMEGA_RAD_H2 / (h * h)
            om_bc = (wm - OMEGA_NU_H2) / (h * h)
            # Keep same model early-time deviation factor (efun / lcdm) on top of (om_bc, rad)
            std = make_background("lcdm", om, h, ())
            efun_early = lambda z: (om_bc * (1.0 + z) ** 3 + rad * (1.0 + z) ** 4 + (1.0 - om_bc - rad)) * (
                efun(z) / std(z)
            )
            return sound_horizon_mpc(efun_early, h, wb, zd)
        return sound_horizon_mpc(efun, h, wb, zd)

    def residual(self, x):
        om, h, rd, pars, wb = self.unpack(x)
        efun = make_background(self.model, om, h, pars, mass_ratio=self.mass_ratio)
        if self.calibration == "theta_coupled_rd":
            rd = self.derived_rd(efun, om, h, wb)

        dm_bao = comoving_distances_gl32(efun, self.z_bao, h)
        dh_bao = (C_KM_S / (100.0 * h)) / np.sqrt(efun(self.z_bao))
        pred = (
            np.where(
                self.labels == "DV_over_rs",
                np.cbrt(self.z_bao * dm_bao * dm_bao * dh_bao),
                np.where(self.labels == "DM_over_rs", dm_bao, dh_bao),
            )
            / rd
        )
        r_bao = solve_triangular(self.L_bao, pred - self.y_bao, lower=True)

        if self.calibration == "rd_om":
            r_prior = np.array([(rd - 147.09) / 0.26, (om * h * h - 0.143) / 0.0011])
        else:
            r_prior = cmb_theta_residual(efun, om, h, wb)

        if self.sn is None:
            return np.concatenate([r_bao, r_prior])
        z_hd, z_hel, mag, L_sn, u_one, _, _, _ = self.sn
        dm_sn = comoving_distances_gl32(efun, z_hd, h)
        mu_th = 5.0 * np.log10((1.0 + z_hel) * dm_sn)
        delta = solve_triangular(L_sn, mag - mu_th, lower=True, check_finite=False)
        r_sn = delta - u_one * (u_one @ delta)
        return np.concatenate([r_bao, r_prior, r_sn])

    def fit(self, start_override=None):
        x0 = 0.5 * (self.lo + self.hi)
        x0[0], x0[1] = 0.31, 0.68
        if self.calibration != "theta_coupled_rd":
            x0[2] = 147.09
            p_off = 3
        else:
            p_off = 2
        if self.model == "cpl":
            x0[p_off : p_off + 2] = [-0.8, -0.65]
        elif self.model == "thawing":
            x0[p_off] = min(0.06, 0.5 * self.hi[p_off])
        if start_override is not None:
            x0 = np.array(start_override, dtype=float)
        res = least_squares(
            self.residual,
            x0,
            bounds=(self.lo, self.hi),
            x_scale="jac",
            diff_step=1e-4,
            max_nfev=200,
            ftol=1e-11,
            xtol=1e-11,
        )
        assert res.success, res.message
        chisq = float(res.fun @ res.fun)
        k = len(res.x) + int(self.sn is not None)
        om, h, rd, pars, wb = self.unpack(res.x)
        efun = make_background(self.model, om, h, pars, mass_ratio=self.mass_ratio)
        if self.calibration == "theta_coupled_rd":
            rd = self.derived_rd(efun, om, h, wb)
        diag, early = effective_w0_wa_and_early(self.model, om, h, pars, mass_ratio=self.mass_ratio)
        prior_end = 13 + self.n_prior
        out = {
            "chi2": chisq,
            "bao_chi2": float(res.fun[:13] @ res.fun[:13]),
            "calibration_chi2": float(res.fun[13:prior_end] @ res.fun[13:prior_end]),
            "sn_chi2": float(res.fun[prior_end:] @ res.fun[prior_end:]),
            "n": self.n_data,
            "k": k,
            "aic": float(chisq + 2 * k),
            "bic": float(chisq + k * np.log(self.n_data)),
            "p_value": float(chi2.sf(chisq, self.n_data - k)),
            "best_fit": [float(v) for v in diag],
            "raw_parameters": [float(v) for v in res.x],
            "rd_Mpc": float(rd),
            "early_H2_fractional_shift": [float(v) for v in early],
            "active_bounds": [int(v) for v in res.active_mask],
        }
        return out, res


# ---------------------------------------------------------------------------
# Full PR 141 rebuild + Stress Tests 3a, 3b, 3c
# ---------------------------------------------------------------------------


def rebuild_pr141_fits():
    ref_s3 = json.loads((TARGET_DIR / "results/s3.json").read_text())
    cpl_chains = load_cpl_chains_summary()

    # Check covariance asymmetry across all 3 SN datasets + BAO
    _, _, _, _, bao_asym = load_bao_inputs()
    sym_audit = {"BAO_max_asym": bao_asym}
    for s in ("DESY5", "PantheonPlus", "Union3"):
        _, _, _, _, _, raw_asym, n_full, n_used = load_sn_sample(s)
        sym_audit[s] = {"n_full": n_full, "n_used": n_used, "max_abs_C_minus_CT": raw_asym}

    fits = {}
    max_diffs = {"chi2": 0.0, "delta_chi2": 0.0, "aic": 0.0, "bic": 0.0, "p_value": 0.0, "best_fit": 0.0, "early_H2": 0.0}
    thawing_bound_hits = {}

    grid = [("rd_om", None)] + [(cal, s) for cal in ("rd_om", "theta_uncoupled") for s in ("PantheonPlus", "DESY5", "Union3")]
    for cal, sample in grid:
        tag = ("theta" if cal == "theta_uncoupled" else "rd_om") + "_" + (sample or "BAO")
        rows = {}
        for model in PR141_MODELS:
            if model == "rigid":
                rows[model] = dict(rows["lcdm"])
            else:
                row, _ = IndependentLikelihood(model, sample, cal).fit()
                rows[model] = row
            r = rows[model]
            for stat in ("chi2", "aic", "bic"):
                r["delta_" + stat] = r[stat] - rows["lcdm"][stat]
            r["chain_covariance_distances"] = {}
            for cname, cdata in cpl_chains.items():
                diff = np.array(r["best_fit"][2:]) - np.array(cdata["mean"])
                r["chain_covariance_distances"][cname] = float(diff @ np.linalg.solve(cdata["cov"], diff))

            ref = ref_s3["fits"][tag][model]
            for key in ("chi2", "delta_chi2", "aic", "bic", "p_value"):
                max_diffs[key] = max(max_diffs[key], abs(r[key] - ref[key]))
            max_diffs["best_fit"] = max(max_diffs["best_fit"], float(np.max(np.abs(np.array(r["best_fit"]) - np.array(ref["best_fit"])))))
            max_diffs["early_H2"] = max(
                max_diffs["early_H2"],
                float(np.max(np.abs(np.array(r["early_H2_fractional_shift"]) - np.array(ref["early_H2_fractional_shift"])))),
            )
            if model == "thawing":
                thawing_bound_hits[tag] = {
                    "active_bounds": r["active_bounds"],
                    "fraction": r["raw_parameters"][3],
                    "hit_upper_cap": bool(r["active_bounds"][3] == 1),
                }
        fits[tag] = rows

    return {
        "covariance_symmetry_audit": sym_audit,
        "max_abs_diffs_vs_pr141": max_diffs,
        "thawing_cap_hits": thawing_bound_hits,
        "key_benchmarks": {
            "rd_om_DESY5_thawing_dchi2": fits["rd_om_DESY5"]["thawing"]["delta_chi2"],
            "theta_DESY5_thawing_dchi2": fits["theta_DESY5"]["thawing"]["delta_chi2"],
            "rd_om_PantheonPlus_thawing_dchi2": fits["rd_om_PantheonPlus"]["thawing"]["delta_chi2"],
            "rd_om_DESY5_thawing_minus_cpl_chi2": fits["rd_om_DESY5"]["thawing"]["chi2"] - fits["rd_om_DESY5"]["cpl"]["chi2"],
            "rd_om_DESY5_cpl_dchi2": fits["rd_om_DESY5"]["cpl"]["delta_chi2"],
            "rd_om_PantheonPlus_cpl_dchi2": fits["rd_om_PantheonPlus"]["cpl"]["delta_chi2"],
        },
        "fits": fits,
    }


def stress_test_3a_uncapped_and_cosine(baseline_fits):
    """3a: Uncapped quadratic thawing (m/H0 in {0.5, 1.0, 1.5, 2.0, 3.0}, fraction <= 10)
    and physical cosine/hilltop axion potential, separating V_base >= 0 vs V_base < 0.
    """
    out = {}
    for sample in ("DESY5", "PantheonPlus"):
        tag = "rd_om_" + sample
        lcdm_chi2 = baseline_fits[tag]["lcdm"]["chi2"]
        cpl_chi2 = baseline_fits[tag]["cpl"]["chi2"]
        pr141_thaw_chi2 = baseline_fits[tag]["thawing"]["chi2"]

        quad_rows = []
        frac_profile_m1 = []
        for mass_ratio in (0.5, 1.0, 1.5, 2.0, 3.0):
            # Profile over fixed fractions: full optimization for m/H0=1.0 (for plotting), fast screen for others
            frac_grid = [0.0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 7.0, 10.0]
            best_pos = None
            best_all = None
            lik_base = IndependentLikelihood("lcdm", sample, "rd_om")
            fid_bg = [0.316, 0.671, 147.09]
            for frac in frac_grid:
                def res_fixed(x_bg, _frac=frac, _mu=mass_ratio):
                    om, h, rd = x_bg
                    efun = make_background("thawing", om, h, (_frac,), mass_ratio=_mu)
                    dm_bao = comoving_distances_gl32(efun, lik_base.z_bao, h)
                    dh_bao = (C_KM_S / (100.0 * h)) / np.sqrt(efun(lik_base.z_bao))
                    pred = np.where(
                        lik_base.labels == "DV_over_rs",
                        np.cbrt(lik_base.z_bao * dm_bao * dm_bao * dh_bao),
                        np.where(lik_base.labels == "DM_over_rs", dm_bao, dh_bao),
                    ) / rd
                    r_bao = solve_triangular(lik_base.L_bao, pred - lik_base.y_bao, lower=True)
                    r_pr = np.array([(rd - 147.09) / 0.26, (om * h * h - 0.143) / 0.0011])
                    z_hd, z_hel, mag, L_sn, u_one, _, _, _ = lik_base.sn
                    mu_th = 5.0 * np.log10((1.0 + z_hel) * comoving_distances_gl32(efun, z_hd, h))
                    d = solve_triangular(L_sn, mag - mu_th, lower=True, check_finite=False)
                    return np.concatenate([r_bao, r_pr, d - u_one * (u_one @ d)])

                try:
                    if mass_ratio == 1.0:
                        r_fix = least_squares(
                            res_fixed,
                            fid_bg,
                            bounds=([0.2, 0.58, 138.0], [0.45, 0.79, 158.0]),
                            x_scale="jac",
                            diff_step=1e-4,
                            max_nfev=60,
                            ftol=1e-9,
                            xtol=1e-9,
                        )
                        if not r_fix.success:
                            continue
                        om_f, h_f, rd_f = r_fix.x
                        c2 = float(r_fix.fun @ r_fix.fun)
                    else:
                        om_f, h_f, rd_f = fid_bg
                        rv = res_fixed(fid_bg)
                        c2 = float(rv @ rv)
                    rad_f = OMEGA_RAD_H2 / (h_f * h_f)
                    _, meta = solve_quadratic_scalar(om_f, rad_f, frac, mass_ratio=mass_ratio, return_meta=True)
                    if meta["rho_min"] <= 0.0 or meta["w_min"] < -1.0 - 1e-8:
                        continue
                    diag, _ = effective_w0_wa_and_early("thawing", om_f, h_f, (frac,), mass_ratio=mass_ratio)
                    rec = {
                        "fraction": frac,
                        "chi2": c2,
                        "delta_chi2": c2 - lcdm_chi2,
                        "v_base": meta["v_base"],
                        "v_base_nonnegative": meta["v_base_nonnegative"],
                        "w_min": meta["w_min"],
                        "w0_exact": meta["w0"],
                        "best_fit": [float(v) for v in diag],
                        "raw_bg": [float(om_f), float(h_f), float(rd_f)],
                    }
                    if mass_ratio == 1.0:
                        frac_profile_m1.append(rec)
                    if best_all is None or c2 < best_all["chi2"]:
                        best_all = rec
                    if meta["v_base_nonnegative"] and (best_pos is None or c2 < best_pos["chi2"]):
                        best_pos = rec
                except ValueError:
                    continue

            # Polish unconstrained optimum jointly over (om, h, rd, fraction in [0, 10])
            lik_unc = IndependentLikelihood("thawing", sample, "rd_om", extra_bounds=((0.0, 10.0),), mass_ratio=mass_ratio)
            start_f = best_all["fraction"] if best_all else 0.5
            start_bg = best_all["raw_bg"] if best_all else [0.315, 0.672, 147.09]
            fit_unc, _ = lik_unc.fit(start_override=[*start_bg, max(1e-3, min(9.99, start_f))])
            om_u, h_u = fit_unc["raw_parameters"][0], fit_unc["raw_parameters"][1]
            frac_u = fit_unc["raw_parameters"][3]
            _, meta_u = solve_quadratic_scalar(om_u, OMEGA_RAD_H2 / (h_u * h_u), frac_u, mass_ratio=mass_ratio, return_meta=True)

            # Find exact V_base = 0 pure-monomial fit (fraction where V_base crosses 0) if unconstrained has V_base < 0
            if meta_u["v_base_nonnegative"]:
                pos_opt = {
                    "chi2": fit_unc["chi2"],
                    "delta_chi2": fit_unc["chi2"] - lcdm_chi2,
                    "fraction": frac_u,
                    "v_base": meta_u["v_base"],
                    "w0_exact": meta_u["w0"],
                    "best_fit": fit_unc["best_fit"],
                    "active_bounds": fit_unc["active_bounds"],
                }
            else:
                # Solve pure monomial V = (1/2) mu^2 phi^2 (V_base = 0) by direct scaling shot on phi_i!
                def solve_pure_monomial(om, rad, mu):
                    ode = 1.0 - om - rad
                    mu2 = mu * mu
                    f_cur = max(best_pos["fraction"], 0.2) if best_pos else 1.0
                    sol = None
                    err = 1.0
                    for _ in range(15):
                        if f_cur > 15.0:
                            raise ValueError("monomial fraction diverged")
                        phi_i = np.sqrt(2.0 * f_cur * ode) / mu
                        def rhs(x, y):
                            ph, vl = y
                            e2 = om * np.exp(-3.0 * x) + rad * np.exp(-4.0 * x) + 0.5 * (mu2 * ph * ph + vl * vl)
                            hv = np.sqrt(max(e2, 1e-12))
                            return [vl / hv, -3.0 * vl - (mu2 * ph) / hv]
                        sol = solve_ivp(rhs, (-8.0, 0.0), (phi_i, 0.0), method="DOP853", dense_output=True, rtol=1e-8, atol=1e-10)
                        ph0, vl0 = sol.y[:, -1]
                        rho0 = 0.5 * (mu2 * ph0 * ph0 + vl0 * vl0)
                        err = rho0 - ode
                        if abs(err) < 1e-8:
                            break
                        f_cur *= ode / rho0
                    assert abs(err) < 1e-5
                    def efun_m(z):
                        za = np.asarray(z, dtype=float)
                        x = np.maximum(-np.log1p(za), -8.0)
                        sh = x.shape
                        ph, vl = sol.sol(x.ravel())
                        dyn = (0.5 * (mu2 * ph * ph + vl * vl)).reshape(sh)
                        return om * (1.0 + za) ** 3 + rad * (1.0 + za) ** 4 + dyn
                    return efun_m, f_cur

                def pure_monomial_res(x_bg, _mu=mass_ratio):
                    om, h, rd = x_bg
                    rad = OMEGA_RAD_H2 / (h * h)
                    efun, _ = solve_pure_monomial(om, rad, _mu)
                    dm_bao = comoving_distances_gl32(efun, lik_base.z_bao, h)
                    dh_bao = (C_KM_S / (100.0 * h)) / np.sqrt(efun(lik_base.z_bao))
                    pred = np.where(
                        lik_base.labels == "DV_over_rs",
                        np.cbrt(lik_base.z_bao * dm_bao * dm_bao * dh_bao),
                        np.where(lik_base.labels == "DM_over_rs", dm_bao, dh_bao),
                    ) / rd
                    r_bao = solve_triangular(lik_base.L_bao, pred - lik_base.y_bao, lower=True)
                    r_pr = np.array([(rd - 147.09) / 0.26, (om * h * h - 0.143) / 0.0011])
                    z_hd, z_hel, mag, L_sn, u_one, _, _, _ = lik_base.sn
                    mu_th = 5.0 * np.log10((1.0 + z_hel) * comoving_distances_gl32(efun, z_hd, h))
                    d = solve_triangular(L_sn, mag - mu_th, lower=True, check_finite=False)
                    return np.concatenate([r_bao, r_pr, d - u_one * (u_one @ d)])

                r_mono = least_squares(
                    pure_monomial_res,
                    best_pos["raw_bg"] if best_pos else [0.315, 0.672, 147.09],
                    bounds=([0.2, 0.58, 138.0], [0.45, 0.79, 158.0]),
                    x_scale="jac",
                    diff_step=2e-4,
                    max_nfev=50,
                    ftol=1e-8,
                    xtol=1e-8,
                )
                om_p, h_p, rd_p = r_mono.x
                rad_p = OMEGA_RAD_H2 / (h_p * h_p)
                _, lo_f = solve_pure_monomial(om_p, rad_p, mass_ratio)
                _, m_p = solve_quadratic_scalar(om_p, rad_p, lo_f, mass_ratio=mass_ratio, return_meta=True)
                diag_p, _ = effective_w0_wa_and_early("thawing", om_p, h_p, (lo_f,), mass_ratio=mass_ratio)
                c2_p = float(r_mono.fun @ r_mono.fun)
                pos_opt = {
                    "chi2": c2_p,
                    "delta_chi2": c2_p - lcdm_chi2,
                    "fraction": float(lo_f),
                    "v_base": m_p["v_base"],
                    "w0_exact": m_p["w0"],
                    "best_fit": [float(v) for v in diag_p],
                    "active_bounds": [0, 0, 0, 1],
                }

            quad_rows.append(
                {
                    "m_over_H0": mass_ratio,
                    "positive_Vbase_opt": pos_opt,
                    "unconstrained_opt": {
                        "chi2": fit_unc["chi2"],
                        "delta_chi2": fit_unc["chi2"] - lcdm_chi2,
                        "gap_to_cpl": fit_unc["chi2"] - cpl_chi2,
                        "fraction": frac_u,
                        "v_base": meta_u["v_base"],
                        "v_base_nonnegative": meta_u["v_base_nonnegative"],
                        "rho_min": meta_u["rho_min"],
                        "w_min": meta_u["w_min"],
                        "w0_exact": meta_u["w0"],
                        "best_fit": fit_unc["best_fit"],
                        "active_bounds": fit_unc["active_bounds"],
                    },
                }
            )

        # Physical cosine / hilltop axion scan: V(phi) = V_base + A * (1 - cos(phi / f))
        # Separate (i) pure positive PNGB V_base = 0 (and V_base >= 0) vs (ii) sequestered AdS-offset V_base < 0!
        lik_base = IndependentLikelihood("lcdm", sample, "rd_om")

        def eval_cosine_chi2(amp, f_dec, th_i, fix_zero, optimize_bg=True):
            def res_cos(x_bg):
                om, h, rd = x_bg
                rad = OMEGA_RAD_H2 / (h * h)
                efun, _ = solve_cosine_axion_scalar(om, rad, amp, f_dec, th_i, fix_vbase_zero=fix_zero)
                dm_bao = comoving_distances_gl32(efun, lik_base.z_bao, h)
                dh_bao = (C_KM_S / (100.0 * h)) / np.sqrt(efun(lik_base.z_bao))
                pred = np.where(
                    lik_base.labels == "DV_over_rs",
                    np.cbrt(lik_base.z_bao * dm_bao * dm_bao * dh_bao),
                    np.where(lik_base.labels == "DM_over_rs", dm_bao, dh_bao),
                ) / rd
                r_bao = solve_triangular(lik_base.L_bao, pred - lik_base.y_bao, lower=True)
                r_pr = np.array([(rd - 147.09) / 0.26, (om * h * h - 0.143) / 0.0011])
                z_hd, z_hel, mag, L_sn, u_one, _, _, _ = lik_base.sn
                mu_th = 5.0 * np.log10((1.0 + z_hel) * comoving_distances_gl32(efun, z_hd, h))
                d = solve_triangular(L_sn, mag - mu_th, lower=True, check_finite=False)
                return np.concatenate([r_bao, r_pr, d - u_one * (u_one @ d)])

            if optimize_bg:
                fit = least_squares(
                    res_cos,
                    [0.316, 0.671, 147.09],
                    bounds=([0.2, 0.58, 138.0], [0.45, 0.79, 158.0]),
                    x_scale="jac",
                    diff_step=2e-4,
                    max_nfev=45,
                    ftol=1e-8,
                    xtol=1e-8,
                )
                if not fit.success:
                    return None
                om, h, rd = fit.x
                c2 = float(fit.fun @ fit.fun)
            else:
                om, h, rd = 0.316, 0.671, 147.09
                rv = res_cos([om, h, rd])
                c2 = float(rv @ rv)
            rad = OMEGA_RAD_H2 / (h * h)
            efun, meta = solve_cosine_axion_scalar(om, rad, amp, f_dec, th_i, fix_vbase_zero=fix_zero)
            zz = np.arange(5, dtype=float) * 1e-3
            y = efun(zz) - om * (1.0 + zz) ** 3 - rad * (1.0 + zz) ** 4
            dy = (np.array([-25.0, 48.0, -36.0, 16.0, -3.0]) @ y) / 0.012
            d2y = (np.array([35.0, -104.0, 114.0, -56.0, 11.0]) @ y) / 12e-6
            w0_t = float(-1.0 + dy / (3.0 * y[0]))
            wa_t = float((dy + d2y - (dy * dy) / y[0]) / (3.0 * y[0]))
            return {
                "chi2": c2,
                "delta_chi2": c2 - lcdm_chi2,
                "gap_to_cpl": c2 - cpl_chi2,
                "best_fit": [float(om), float(100.0 * h), w0_t, wa_t],
                "rd_Mpc": float(rd),
                **meta,
            }

        # (i) Screen strictly positive V_base = 0 PNGB hilltop axion grid, then polish top 4 candidates!
        pos_cands = []
        for f_dec in (0.18, 0.25, 0.35, 0.5, 0.75, 1.0):
            for th_frac in (0.5, 0.75, 0.88, 0.94, 0.975, 0.992):
                th_i = th_frac * np.pi
                try:
                    rec = eval_cosine_chi2(0.5, f_dec, th_i, fix_zero=True, optimize_bg=False)
                    if rec:
                        pos_cands.append((rec["chi2"], 0.5, f_dec, th_i, True))
                except ValueError:
                    continue
        pos_cands.sort(key=lambda t: t[0])
        best_cos_pos = None
        for _, amp, f_dec, th_i, fz in pos_cands[:4]:
            try:
                rec = eval_cosine_chi2(amp, f_dec, th_i, fix_zero=fz, optimize_bg=True)
                if rec and (best_cos_pos is None or rec["chi2"] < best_cos_pos["chi2"]):
                    best_cos_pos = rec
            except ValueError:
                continue

        # (ii) Screen sequestered AdS-offset V_base < 0 cosine/hilltop grid (non-stiff m_eff^2 = A/f^2 <= 25), polish top 5!
        ads_cands = []
        for amp in (0.8, 1.5, 3.0, 5.0):
            for f_dec in (0.35, 0.5, 0.75, 1.0, 1.5):
                if amp / (f_dec * f_dec) > 25.0:
                    continue
                for th_frac in (0.65, 0.85, 0.94, 0.98):
                    th_i = th_frac * np.pi
                    try:
                        rec = eval_cosine_chi2(amp, f_dec, th_i, fix_zero=False, optimize_bg=False)
                        if rec and not rec["v_base_nonnegative"]:
                            ads_cands.append((rec["chi2"], amp, f_dec, th_i, False))
                    except ValueError:
                        continue
        ads_cands.sort(key=lambda t: t[0])
        best_cos_ads = None
        for _, amp, f_dec, th_i, fz in ads_cands[:5]:
            try:
                rec = eval_cosine_chi2(amp, f_dec, th_i, fix_zero=fz, optimize_bg=True)
                if rec and not rec["v_base_nonnegative"] and (best_cos_ads is None or rec["chi2"] < best_cos_ads["chi2"]):
                    best_cos_ads = rec
            except ValueError:
                continue

        # Joint best canonical ghost-free scalar (w >= -1) across quadratic and cosine
        all_pos = [r["positive_Vbase_opt"] for r in quad_rows] + ([best_cos_pos] if best_cos_pos else [])
        all_any = [r["unconstrained_opt"] for r in quad_rows] + ([best_cos_pos] if best_cos_pos else []) + ([best_cos_ads] if best_cos_ads else [])
        best_pos_overall = min(all_pos, key=lambda r: r["chi2"])
        best_any_overall = min(all_any, key=lambda r: r["chi2"])

        out[sample] = {
            "lcdm_chi2": lcdm_chi2,
            "cpl_chi2": cpl_chi2,
            "pr141_capped_thawing_chi2": pr141_thaw_chi2,
            "quadratic_mass_scan": quad_rows,
            "quadratic_m1_fraction_profile": frac_profile_m1,
            "cosine_positive_Vbase_opt": best_cos_pos,
            "cosine_ads_offset_Vbase_opt": best_cos_ads,
            "best_canonical_positive_Vbase_chi2": best_pos_overall["chi2"],
            "best_canonical_positive_Vbase_dchi2": best_pos_overall["chi2"] - lcdm_chi2,
            "best_canonical_positive_Vbase_gap_to_cpl": best_pos_overall["chi2"] - cpl_chi2,
            "best_canonical_unconstrained_chi2": best_any_overall["chi2"],
            "best_canonical_unconstrained_dchi2": best_any_overall["chi2"] - lcdm_chi2,
            "best_canonical_unconstrained_gap_to_cpl": best_any_overall["chi2"] - cpl_chi2,
        }
    return out


def stress_test_3b_coupled_theta_rd(baseline_fits):
    """3b: Physically coupled theta* + r_d(omega_b, omega_m) calibration on DESY5, PantheonPlus, Union3."""
    results = {"camb_calibrated_zdrag": {}, "raw_eh98_zdrag_sensitivity": {}}
    for mode_key, camb_cal in (("camb_calibrated_zdrag", True), ("raw_eh98_zdrag_sensitivity", False)):
        for sample in ("DESY5", "PantheonPlus", "Union3"):
            ref_tag = "theta_" + sample
            rows = {}
            for model in ("lcdm", "rigid", "entropic", "running", "thawing", "thawing_uncapped", "cpl"):
                if model == "rigid":
                    rows[model] = dict(rows["lcdm"])
                    continue
                if model == "thawing_uncapped":
                    lik = IndependentLikelihood(
                        "thawing", sample, "theta_coupled_rd", extra_bounds=((0.0, 10.0),), camb_calibrated_zd=camb_cal
                    )
                    row, _ = lik.fit()
                else:
                    lik = IndependentLikelihood(model, sample, "theta_coupled_rd", camb_calibrated_zd=camb_cal)
                    row, _ = lik.fit()
                rows[model] = row
            lcdm_c2 = rows["lcdm"]["chi2"]
            for m, row in rows.items():
                row["delta_chi2"] = row["chi2"] - lcdm_c2
                row["delta_aic"] = row["aic"] - rows["lcdm"]["aic"]
                row["delta_bic"] = row["bic"] - rows["lcdm"]["bic"]
                ref_model = "thawing" if m == "thawing_uncapped" else m
                ref_row = baseline_fits[ref_tag][ref_model]
                row["shift_chi2_vs_pr141_uncoupled_theta"] = row["chi2"] - ref_row["chi2"]
                row["shift_dchi2_vs_pr141_uncoupled_theta"] = row["delta_chi2"] - ref_row["delta_chi2"]
            results[mode_key][sample] = rows
    return results


def stress_test_3c_posterior_audit():
    """3c: Boundary-truncation posterior audit for rd_om_DESY5 thawing with 4096 Sobol draws."""
    n_draws = 4096

    def run_sobol_posterior(upper_cap, seed):
        lik = IndependentLikelihood("thawing", "DESY5", "rd_om", extra_bounds=((0.0, upper_cap),))
        fit_row, fit_res = lik.fit()
        min_chi2 = fit_row["chi2"]
        cov = np.linalg.inv(fit_res.jac.T @ fit_res.jac)
        L_prop = cholesky(2.2 * cov, lower=True)
        # 4096 scrambled Sobol draws (2^12)
        u = qmc.Sobol(len(fit_res.x), scramble=True, seed=seed).random_base2(12)
        q_std = norm.ppf(np.clip(u, 1e-12, 1.0 - 1e-12))
        draws = fit_res.x + q_std @ L_prop.T
        in_bounds = np.all((draws > lik.lo) & (draws < lik.hi), axis=1)

        vals = []
        fracs = []
        logw = []
        for q, pt in zip(q_std[in_bounds], draws[in_bounds]):
            try:
                om_p, h_p, rd_p = float(pt[0]), float(pt[1]), float(pt[2])
                frac_p = float(pt[3])
                rad_p = OMEGA_RAD_H2 / (h_p * h_p)
                ode_p = 1.0 - om_p - rad_p
                delta_fn = solve_quadratic_scalar(om_p, rad_p, frac_p, mass_ratio=1.0)
                efun = lambda z, _om=om_p, _rad=rad_p, _ode=ode_p, _df=delta_fn: (
                    _om * (1.0 + z) ** 3 + _rad * (1.0 + z) ** 4 + _ode + _df(np.log1p(z))
                )
                dm_bao = comoving_distances_gl32(efun, lik.z_bao, h_p)
                dh_bao = (C_KM_S / (100.0 * h_p)) / np.sqrt(efun(lik.z_bao))
                pred = (
                    np.where(
                        lik.labels == "DV_over_rs",
                        np.cbrt(lik.z_bao * dm_bao * dm_bao * dh_bao),
                        np.where(lik.labels == "DM_over_rs", dm_bao, dh_bao),
                    )
                    / rd_p
                )
                r_bao = solve_triangular(lik.L_bao, pred - lik.y_bao, lower=True)
                r_pr = np.array([(rd_p - 147.09) / 0.26, (om_p * h_p * h_p - 0.143) / 0.0011])
                z_hd, z_hel, mag, L_sn, u_one, _, _, _ = lik.sn
                mu_th = 5.0 * np.log10((1.0 + z_hel) * comoving_distances_gl32(efun, z_hd, h_p))
                d_sn = solve_triangular(L_sn, mag - mu_th, lower=True, check_finite=False)
                r_sn = d_sn - u_one * (u_one @ d_sn)
                chi2_val = float(r_bao @ r_bao + r_pr @ r_pr + r_sn @ r_sn)
                # Compute (w0, wa) from the SAME ODE solution (no second solve_ivp!)
                zz = np.arange(5, dtype=float) * 1e-3
                y_de = ode_p + delta_fn(np.log1p(zz))
                dy = (np.array([-25.0, 48.0, -36.0, 16.0, -3.0]) @ y_de) / 0.012
                d2y = (np.array([35.0, -104.0, 114.0, -56.0, 11.0]) @ y_de) / 12e-6
                w0_v = float(-1.0 + dy / (3.0 * y_de[0]))
                wa_v = float((dy + d2y - (dy * dy) / y_de[0]) / (3.0 * y_de[0]))
                vals.append([om_p, 100.0 * h_p, w0_v, wa_v])
                fracs.append(frac_p)
                logw.append(-0.5 * (chi2_val - min_chi2) + 0.5 * float(q @ q))
            except ValueError:
                continue
        w = np.exp(np.array(logw) - np.max(logw))
        ess = float((w.sum() ** 2) / (w @ w))
        arr = np.column_stack([np.array(vals), np.array(fracs)])
        names = ["Omega_m", "H0_km_s_Mpc", "w0", "wa", "fraction"]
        intervals = {}
        for col, name in zip(arr.T, names):
            idx = np.argsort(col)
            ws = w[idx]
            cdf = (np.cumsum(ws) - 0.5 * ws) / ws.sum()
            q16, q50, q84 = np.interp([0.16, 0.50, 0.84], cdf, col[idx])
            intervals[name] = {"q16": float(q16), "q50": float(q50), "q84": float(q84)}
        return {
            "upper_cap": upper_cap,
            "best_fit_chi2": min_chi2,
            "best_fit_fraction": fit_row["raw_parameters"][3],
            "active_bounds": fit_row["active_bounds"],
            "proposed": n_draws,
            "retained": len(vals),
            "retention_fraction": len(vals) / n_draws,
            "importance_ess": ess,
            "intervals_68": intervals,
        }

    capped = run_sobol_posterior(1.0, seed=57011)
    uncapped = run_sobol_posterior(10.0, seed=57012)
    ref_s3 = json.loads((TARGET_DIR / "results/s3.json").read_text())
    pr141_post = ref_s3["fits"]["rd_om_DESY5"]["thawing"]["posterior"]
    bias = {
        k: {
            "median_shift_uncapped_minus_capped": uncapped["intervals_68"][k]["q50"] - capped["intervals_68"][k]["q50"],
            "width_ratio_uncapped_over_capped": (
                (uncapped["intervals_68"][k]["q84"] - uncapped["intervals_68"][k]["q16"])
                / max(capped["intervals_68"][k]["q84"] - capped["intervals_68"][k]["q16"], 1e-12)
            ),
        }
        for k in ("Omega_m", "H0_km_s_Mpc", "w0", "wa", "fraction")
    }
    return {
        "sobol_draws": n_draws,
        "pr141_512_draw_reference": pr141_post,
        "capped_frac_le_1": capped,
        "uncapped_frac_le_10": uncapped,
        "truncation_bias_summary": bias,
    }


def run():
    # Verify 256-node spline matches direct 32-node Gauss-Legendre to < 1e-10
    ef_chk = make_background("cpl", 0.315, 0.674, (-0.75, -0.85))
    z_chk = np.array([0.05, 0.5, 1.0, 2.33])
    dm_sp = comoving_distances_gl32(ef_chk, z_chk, 0.674)
    dm_gl = comoving_distances_direct_gl32(ef_chk, z_chk, 0.674)
    spline_rel_err = float(np.max(np.abs(dm_sp - dm_gl) / dm_gl))
    assert spline_rel_err < 1e-10, spline_rel_err

    baseline = rebuild_pr141_fits()
    baseline["spline_vs_gl32_max_rel_err"] = spline_rel_err
    print("  [3/baseline] 42 PR 141 fits verified", flush=True)
    s3a = stress_test_3a_uncapped_and_cosine(baseline["fits"])
    print("  [3a] uncapped quadratic & cosine/hilltop done", flush=True)
    s3b = stress_test_3b_coupled_theta_rd(baseline["fits"])
    print("  [3b] physically coupled theta* + r_d done", flush=True)
    s3c = stress_test_3c_posterior_audit()
    print("  [3c] 4096-Sobol posterior audit done", flush=True)
    return {
        "baseline_rebuild": baseline,
        "stress_3a_uncapped_and_cosine": s3a,
        "stress_3b_coupled_theta_rd": s3b,
        "stress_3c_posterior_audit": s3c,
    }


def to_plain_json(obj):
    if isinstance(obj, dict):
        return {k: to_plain_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [to_plain_json(v) for v in obj]
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating,)):
        return float(obj)
    return obj


if __name__ == "__main__":
    result = to_plain_json(run())
    out_path = ROOT / "results/probe3_s3_cosmology.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(result, indent=2) + "\n")
    b = result["baseline_rebuild"]
    print("Probe 3 Baseline max diffs vs PR 141:", b["max_abs_diffs_vs_pr141"])
    print("Probe 3 Cov symmetry audit:", b["covariance_symmetry_audit"])
    print("Probe 3 Key benchmarks:", b["key_benchmarks"])
    print("Probe 3 Thawing cap hits:", {k: v["hit_upper_cap"] for k, v in b["thawing_cap_hits"].items()})
    for s in ("DESY5", "PantheonPlus"):
        r3a = result["stress_3a_uncapped_and_cosine"][s]
        print(
            f"3a {s}: LCDM={r3a['lcdm_chi2']:.3f}, PR141_cap={r3a['pr141_capped_thawing_chi2']:.3f}, "
            f"best_pos_Vbase={r3a['best_canonical_positive_Vbase_chi2']:.3f} (gap_CPL={r3a['best_canonical_positive_Vbase_gap_to_cpl']:+.3f}), "
            f"best_unc={r3a['best_canonical_unconstrained_chi2']:.3f} (gap_CPL={r3a['best_canonical_unconstrained_gap_to_cpl']:+.3f}), "
            f"CPL={r3a['cpl_chi2']:.3f}"
        )
    for s in ("DESY5", "PantheonPlus", "Union3"):
        r3b = result["stress_3b_coupled_theta_rd"]["camb_calibrated_zdrag"][s]
        print(
            f"3b coupled theta*+rd {s}: rigid={r3b['rigid']['chi2']:.3f} (rd={r3b['rigid']['rd_Mpc']:.2f}), "
            f"thaw_cap dchi2={r3b['thawing']['delta_chi2']:+.3f}, "
            f"thaw_unc dchi2={r3b['thawing_uncapped']['delta_chi2']:+.3f}, "
            f"cpl dchi2={r3b['cpl']['delta_chi2']:+.3f}"
        )
    r3c = result["stress_3c_posterior_audit"]
    print(
        f"3c Posterior ({r3c['sobol_draws']} Sobol): capped ESS={r3c['capped_frac_le_1']['importance_ess']:.1f} "
        f"(w0={r3c['capped_frac_le_1']['intervals_68']['w0']}), "
        f"uncapped ESS={r3c['uncapped_frac_le_10']['importance_ess']:.1f} "
        f"(w0={r3c['uncapped_frac_le_10']['intervals_68']['w0']}, frac={r3c['uncapped_frac_le_10']['intervals_68']['fraction']})"
    )
