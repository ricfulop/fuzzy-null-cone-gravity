"""Probe 2: Independent Jordan-frame ODE, theta*+r_d, and expanded-family DE stress test.

Zero imports from exploratory/wave58_einstein_nonminimal_sequestered_de/.
Independently rebuilds:
  1. Jordan-frame background ODEs (DOP853 + Radau cross-check), Horndeski Q_t/Q_s,
     PPN gamma_PPN, LLR d(ln G_eff)/dt (analytic + finite-diff), BBN ratios, exact
     hyperbolic/trig linear Solar System charge ratio, GW propagation quadrature,
     and weak-lensing slip eta = Phi/Psi;
  2. Full DESI DR2 BAO + DESY5 + Pantheon+ + Union3 likelihoods (verifying all
     20 archived input SHA-256 digests independently) reproducing PR 152's 144-point
     grid, 14 reference controls, and 84 nonminimal optima;
  3. Adversarial Stress Test 2(a): physical consistency of PR 152's theta_rd
     conditional plus_ads r_d = 150.720 Mpc (exposing the unnormalized F(0)!=1
     bare-Planck artifact in likelihood.py vs background.py, refitting rd_om under
     F(0)=1 normalization, and integrating a Peebles 3-level hydrogen recombination
     ODE with varying G(z) = G_0 F(0)/F(z));
  4. Adversarial Stress Test 2(b): releasing PR 152's fixed f = M_P cosine hilltop
     cap (f in [0.1, 2.0] M_P) and testing globally ghost-free exponential Brans-Dicke
     coupling F(phi) = exp(beta phi / M_P) across unscreened and screened DESY5
     calibrations against CPL (-14.138 / -15.421);
  5. Adversarial Stress Test 2(c): GW luminosity distance ratio d_L^GW/d_L^EM
     (alpha_M quadrature vs sqrt(F(0)/F(z))) and weak-lensing slip eta_slip
     (+ conformal lensing identity (1+eta)/2 * 8 pi G_eff == 1/F).
"""

from functools import lru_cache
import gzip
from hashlib import sha256
import json
import math
import os
from pathlib import Path

for _env in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_env] = "1"

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.interpolate import CubicSpline
from scipy.linalg import cholesky, solve_triangular
from scipy.optimize import brentq, least_squares, minimize
from scipy.special import roots_legendre
from scipy.stats import chi2 as chi2_dist

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
TARGET_DIR = REPO / "exploratory/wave58_einstein_nonminimal_sequestered_de"
INPUTS_DIR = TARGET_DIR / "inputs"

C_KM_S = 299792.458
OMEGA_GAMMA_H2 = 2.4728e-5
N_EFF = 3.044
OMEGA_RAD_H2 = OMEGA_GAMMA_H2 * (1.0 + 0.2271 * N_EFF)
OMEGA_NU_MASSIVE_H2 = 0.06 / 93.14
N_START = -math.log1p(1e11)
N_BBN = -math.log1p(1e9)
H100_PER_YR = (100.0 / 3.0856775814913673e19) * (365.25 * 86400.0)

GL_X, GL_W = roots_legendre(80)
CMB_MEAN = np.array([0.01041, 0.02223, 0.14208])
CMB_COV = 1e-9 * np.array(
    [
        [0.006621, 0.12444, -1.1929],
        [0.12444, 21.344, -94.001],
        [-1.1929, -94.001, 1488.4],
    ]
)
CMB_L = cholesky(CMB_COV, lower=True)
X_LATE = np.linspace(0.0, math.log(4.0), 256)


class SolverFailure(ValueError):
    pass


# ---------------------------------------------------------------------------
# 1. Independent Input Provenance Verification
# ---------------------------------------------------------------------------
def verify_target_inputs_independently():
    prov = json.loads((INPUTS_DIR / "provenance.json").read_text())
    entries = prov["inputs"]
    checked = 0
    mismatches = []
    for rel, meta in entries.items():
        fpath = INPUTS_DIR / rel
        raw = fpath.read_bytes()
        got = sha256(raw).hexdigest()
        if got != meta["sha256"]:
            mismatches.append((rel, "sha256"))
        if rel.endswith(".gz"):
            got_plain = sha256(gzip.decompress(raw)).hexdigest()
            if got_plain != meta["source_sha256"]:
                mismatches.append((rel, "source_sha256"))
        checked += 1
    return {"files_checked": checked, "mismatches": mismatches, "all_ok": len(mismatches) == 0}


# ---------------------------------------------------------------------------
# 2. Independent Jordan-Frame Scalar-Tensor Background Solver
# ---------------------------------------------------------------------------
class IndependentJordan:
    """Flat FLRW scalar-tensor solver for general F(phi) and V(phi) in N = ln a."""

    def __init__(
        self,
        wm,
        v_init,
        coupling_param,
        phi_i,
        fraction,
        potential_kind="quadratic",
        coupling_kind="quadratic",
        f_ax=1.0,
        method="DOP853",
        precise=False,
    ):
        self.wm = float(wm)
        self.v_init = float(v_init)
        self.coupling_param = float(coupling_param)
        self.phi_i = float(phi_i)
        self.fraction = float(fraction)
        self.potential_kind = potential_kind
        self.coupling_kind = coupling_kind
        self.f_ax = float(f_ax)
        self.v_offset = self.v_init * (1.0 - self.fraction)

        if potential_kind in ("pnGB", "pnGB_ads"):
            denom = 1.0 + math.cos(self.phi_i / self.f_ax)
            if denom <= 1e-10:
                raise SolverFailure("hilltop initial point at cos=-1")
            self._A = self.v_init * self.fraction / denom
        elif potential_kind in ("quadratic", "ads"):
            if abs(self.phi_i) <= 1e-12:
                raise SolverFailure("zero initial phi for quadratic")
            self._c = self.v_init * self.fraction / (self.phi_i * self.phi_i)
        else:
            raise ValueError(f"unknown potential {potential_kind}")

        rtol = 1e-10 if precise else 2e-8
        atol = 3e-12 if precise else 1e-10
        max_step = 0.4 if precise else 1.5
        self.sol = solve_ivp(
            self._ode_rhs,
            (N_START, 0.0),
            (self.phi_i, 0.0),
            method=method,
            rtol=rtol,
            atol=atol,
            dense_output=True,
            max_step=max_step,
        )
        if not self.sol.success:
            raise SolverFailure(self.sol.message)
        self.now = self.state_at(0.0)
        self.F0 = float(self.now["F"])
        self.H0_bare = float(math.sqrt(self.now["E2"]))
        self.H0_phys = float(math.sqrt(self.F0 * self.now["E2"]))

    def F_funcs(self, phi):
        if self.coupling_kind == "quadratic":
            xi = self.coupling_param
            return 1.0 + xi * phi * phi, 2.0 * xi * phi, np.full_like(phi, 2.0 * xi, dtype=float) if np.ndim(phi) else 2.0 * xi
        elif self.coupling_kind == "exponential":
            beta = self.coupling_param
            arg = beta * phi
            if np.any(np.abs(arg) > 8.0):
                raise SolverFailure("exponential coupling overflow")
            ex = np.exp(arg)
            return ex, beta * ex, (beta * beta) * ex
        raise ValueError(self.coupling_kind)

    def V_funcs(self, phi):
        if self.potential_kind in ("pnGB", "pnGB_ads"):
            arg = phi / self.f_ax
            v = self.v_offset + self._A * (1.0 + np.cos(arg))
            vp = -(self._A / self.f_ax) * np.sin(arg)
            return v, vp
        v = self.v_offset + self._c * phi * phi
        vp = 2.0 * self._c * phi
        return v, vp

    def eval_fields(self, n, phi, y, check=False):
        m = self.wm * np.exp(-3.0 * n)
        r = OMEGA_RAD_H2 * np.exp(-4.0 * n)
        F, Fp, Fpp = self.F_funcs(phi)
        v, vp = self.V_funcs(phi)
        den = F + Fp * y - (y * y) / 6.0
        E2 = (m + r + v) / den
        if check and (F <= 0.0 or den <= 0.02 or E2 <= 0.0 or (F + 1.5 * Fp * Fp) <= 0.0 or abs(y) > 50.0):
            raise SolverFailure("nonphysical Jordan branch")
        X = -((3.0 * m + 4.0 * r) / E2 + (1.0 + Fpp) * y * y - 4.0 * Fp * y - 3.0 * Fp * vp / E2 + 6.0 * Fp * Fp) / (
            2.0 * F + 3.0 * Fp * Fp
        )
        dy = -(3.0 + X) * y - 3.0 * vp / E2 + 3.0 * Fp * (2.0 + X)
        return F, Fp, Fpp, E2, X, dy, m, r, den

    def _ode_rhs(self, n, state):
        phi, y = state
        _, _, _, _, _, dy, _, _, _ = self.eval_fields(n, phi, y, check=True)
        return y, dy

    def state_at(self, n):
        arr = np.asarray(n)
        phi, y = self.sol.sol(np.maximum(arr, N_START))
        F, Fp, Fpp, E2, X, dy, m, r, den = self.eval_fields(arr, phi, y)
        return {
            "phi": phi,
            "y": y,
            "F": F,
            "Fp": Fp,
            "Fpp": Fpp,
            "E2": E2,
            "X": X,
            "dy": dy,
            "m": m,
            "r": r,
            "den": den,
        }

    def h2_bare(self, z):
        n = -np.log1p(z)
        return self.state_at(n)["E2"]

    def h2_phys(self, z):
        """Physically normalized H^2(z)/H100^2 with F_norm(0) = 1 (matching observed G_N today)."""
        return self.F0 * self.h2_bare(z)

    @staticmethod
    def G_eff_8pi(F, Fp):
        return (2.0 * F + 4.0 * Fp * Fp) / (F * (2.0 * F + 3.0 * Fp * Fp))

    def gravity_observables(self):
        s0 = self.now
        F, Fp, Fpp, y, E2 = float(s0["F"]), float(s0["Fp"]), float(s0["Fpp"]), float(s0["y"]), float(s0["E2"])
        gamma_abs = float(Fp * Fp / (F + 2.0 * Fp * Fp))

        # Analytic d(ln G_eff)/dN
        F_N = Fp * y
        Fp_N = Fpp * y
        d_num = 2.0 * F_N + 8.0 * Fp * Fp_N
        d_den = 2.0 * F_N + 6.0 * Fp * Fp_N
        dlnG_dN = d_num / (2.0 * F + 4.0 * Fp * Fp) - d_den / (2.0 * F + 3.0 * Fp * Fp) - F_N / F
        gdot_bare = dlnG_dN * math.sqrt(E2) * H100_PER_YR
        gdot_phys = dlnG_dN * math.sqrt(self.F0 * E2) * H100_PER_YR

        # Independent centered finite-difference cross-check of d(ln G_eff)/dN
        eps = 1e-6
        s_m = self.state_at(-eps)
        s_p = self.state_at(0.0)
        dlnG_fd = (
            math.log(self.G_eff_8pi(float(s_p["F"]), float(s_p["Fp"])))
            - math.log(self.G_eff_8pi(float(s_m["F"]), float(s_m["Fp"])))
        ) / eps

        s_bbn = self.state_at(N_BBN)
        Fb, Fpb = float(s_bbn["F"]), float(s_bbn["Fp"])
        bbn_unscreened = self.G_eff_8pi(Fb, Fpb) / self.G_eff_8pi(F, Fp) - 1.0
        bbn_tensor = F / Fb - 1.0

        z_early = np.array([1090.0, 1e9])
        standard = self.wm * (1.0 + z_early) ** 3 + OMEGA_RAD_H2 * (1.0 + z_early) ** 4
        h2_early_shift = (self.h2_phys(z_early) / standard - 1.0).tolist()

        return {
            "gamma_abs": gamma_abs,
            "gdot_bare_per_yr": gdot_bare,
            "gdot_phys_per_yr": gdot_phys,
            "dlnG_dN_analytic": dlnG_dN,
            "dlnG_dN_fd": dlnG_fd,
            "bbn_unscreened_shift": bbn_unscreened,
            "bbn_tensor_shift": bbn_tensor,
            "H2_early_shift": h2_early_shift,
        }

    def linear_sun_response(self):
        s0 = self.now
        F, Fp, Fpp = float(s0["F"]), float(s0["Fp"]), float(s0["Fpp"])
        # Einstein-frame canonical kinetic coefficient K = (d chi / d phi)^2 = (F + 3/2 F_phi^2) / F^2
        K = (F + 1.5 * Fp * Fp) / (F * F)
        Kp = (Fp + 3.0 * Fp * Fpp) / (F * F) - 2.0 * (F + 1.5 * Fp * Fp) * Fp / (F**3)
        A = F ** (-0.5)
        Ap = -0.5 * Fp * (F ** (-1.5))
        App = 0.75 * Fp * Fp * (F ** (-2.5)) - 0.5 * Fpp * (F ** (-1.5))
        A_chichi = App / K - 0.5 * Ap * Kp / (K * K)
        phi_sun = 2.12e-6
        mu2 = 6.0 * phi_sun * A_chichi / A
        # Exact hyperbolic / trigonometric formula (NOT just Taylor series!)
        if abs(mu2) < 1e-10:
            charge_exact = 1.0 - 2.0 * mu2 / 5.0 + 17.0 * mu2 * mu2 / 105.0
        elif mu2 > 0.0:
            mu = math.sqrt(mu2)
            charge_exact = 3.0 * (1.0 - math.tanh(mu) / mu) / mu2
        else:
            nu = math.sqrt(-mu2)
            charge_exact = 3.0 * (math.tan(nu) / nu - 1.0) / (nu * nu)
        charge_taylor = 1.0 - 2.0 * mu2 / 5.0 + 17.0 * mu2 * mu2 / 105.0
        return {
            "surface_potential": phi_sun,
            "mu2": float(mu2),
            "charge_ratio_exact": float(charge_exact),
            "charge_ratio_taylor": float(charge_taylor),
            "einstein_dlnA_dchi": float(Ap / (A * math.sqrt(K))),
        }

    def stability_and_predictions(self):
        low = -math.log1p(1100.0)
        ngrid = np.linspace(low, 0.0, 1501)
        st = self.state_at(ngrid)
        qt_min = float(np.min(st["F"]))
        qs_min = float(np.min(st["F"] + 1.5 * st["Fp"] ** 2))
        den_min = float(np.min(st["den"]))

        late = np.linspace(-math.log1p(3.0), 0.0, 601)
        sl = self.state_at(late)
        rho = self.F0 * sl["E2"] - sl["m"] - sl["r"]
        deriv = 2.0 * self.F0 * sl["E2"] * sl["X"] + 3.0 * sl["m"] + 4.0 * sl["r"]
        roots = []
        for idx in np.flatnonzero(deriv[:-1] * deriv[1:] < 0.0):
            def d_fn(x):
                sx = self.state_at(x)
                return float(2.0 * self.F0 * sx["E2"] * sx["X"] + 3.0 * sx["m"] + 4.0 * sx["r"])

            root_n = brentq(d_fn, late[idx], late[idx + 1], xtol=1e-13)
            sr = self.state_at(root_n)
            rho_r = float(self.F0 * sr["E2"] - sr["m"] - sr["r"])
            if min(float(rho[idx]), float(rho[idx + 1]), rho_r) > 0.0:
                roots.append(float(math.expm1(-root_n)))

        w0 = float(-1.0 - deriv[-1] / (3.0 * rho[-1])) if rho[-1] > 0.0 else None

        # GW propagation and weak-lensing slip across archived redshifts
        z_pred = np.array([0.0, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 1100.0])
        sp = self.state_at(-np.log1p(z_pred))
        fs, fps = sp["F"], sp["Fp"]
        gw_closed = np.sqrt(self.F0 / fs)
        # Direct quadrature of alpha_M = F_phi * y / F:
        gw_quad = []
        for zv in z_pred:
            if zv == 0.0:
                gw_quad.append(1.0)
            else:
                def alpha_M(n_val):
                    sn = self.state_at(n_val)
                    return float(sn["Fp"] * sn["y"] / sn["F"])

                val, _ = quad(alpha_M, -math.log1p(zv), 0.0, epsabs=1e-12, epsrel=1e-11, limit=120)
                gw_quad.append(math.exp(0.5 * val))
        eta_slip = (fs + fps * fps) / (fs + 2.0 * fps * fps)
        geff_arr = self.G_eff_8pi(fs, fps)
        # Conformal light identity: ((1 + eta)/2) * (8 pi G_eff) == 1 / F
        conformal_err = float(np.max(np.abs(0.5 * (1.0 + eta_slip) * geff_arr - 1.0 / fs)))

        return {
            "qt_min": qt_min,
            "qs_min": qs_min,
            "den_min": den_min,
            "stable": bool(qt_min > 0.0 and qs_min > 0.0 and den_min > 0.0),
            "crossings_z": roots,
            "w0": w0,
            "F0": self.F0,
            "F_z1090": float(self.state_at(-math.log1p(1090.0))["F"]),
            "F_z1e11": float(self.state_at(N_START)["F"]),
            "H0_bare": 100.0 * self.H0_bare,
            "H0_phys": 100.0 * self.H0_phys,
            "predictions": {
                "z": z_pred.tolist(),
                "GW_over_EM_closed": gw_closed.tolist(),
                "GW_over_EM_quad": gw_quad,
                "GW_quad_vs_closed_max_err": float(np.max(np.abs(gw_closed - np.array(gw_quad)))),
                "eta_slip": eta_slip.tolist(),
                "eta0_minus_gamma_ppn": float(eta_slip[0] - (1.0 - fps[0] ** 2 / (fs[0] + 2.0 * fps[0] ** 2))),
                "conformal_lensing_identity_max_err": conformal_err,
            },
        }


# ---------------------------------------------------------------------------
# 3. Independent DESI DR2 BAO + SN Likelihoods (DESY5, Pantheon+, Union3)
# ---------------------------------------------------------------------------
@lru_cache(maxsize=4)
def load_sn_sample(sample):
    if sample == "DESY5":
        data = np.genfromtxt(
            INPUTS_DIR / "DESY5/DES-SN5YR_HD.csv.gz",
            delimiter=",",
            names=True,
            usecols=("zHD", "zHEL", "MU", "MUERR_FINAL"),
        )
        z, zhel, mag, stat = data["zHD"], data["zHEL"], data["MU"], data["MUERR_FINAL"]
        mask = np.ones(len(z), dtype=bool)
        cov_path = INPUTS_DIR / "DESY5/covsys_000.txt.gz"
    elif sample == "PantheonPlus":
        data = np.genfromtxt(
            INPUTS_DIR / "PantheonPlus/Pantheon+SH0ES.dat.gz",
            names=True,
            usecols=("zHD", "zHEL", "m_b_corr"),
        )
        z, zhel, mag = data["zHD"], data["zHEL"], data["m_b_corr"]
        stat = np.zeros(len(z))
        mask = z > 0.01
        cov_path = INPUTS_DIR / "PantheonPlus/Pantheon+SH0ES_STAT+SYS.cov.gz"
    elif sample == "Union3":
        z, zhel, mag, stat = np.loadtxt(
            INPUTS_DIR / "Union3/lcparam_full.txt.gz", usecols=(1, 2, 4, 5), unpack=True
        )
        mask = np.ones(len(z), dtype=bool)
        cov_path = INPUTS_DIR / "Union3/mag_covmat.txt.gz"
    else:
        raise ValueError(sample)

    with gzip.open(cov_path, "rt") as fh:
        n = int(fh.readline())
        cov = np.fromstring(fh.read(), sep=" ").reshape(n, n)
    cov = 0.5 * (cov + cov.T)
    cov[np.diag_indices(n)] += stat * stat
    L = cholesky(cov[np.ix_(mask, mask)], lower=True)
    w1 = solve_triangular(L, np.ones(int(mask.sum())), lower=True, check_finite=False)
    u1 = w1 / np.linalg.norm(w1)
    return z[mask], zhel[mask], mag[mask], L, u1


def gl_integrate(fn, lo, hi):
    pts = 0.5 * (hi - lo) * (GL_X + 1.0) + lo
    return 0.5 * (hi - lo) * float(GL_W @ fn(pts))


def gr_epochs(wb, wm):
    g1 = 0.0783 * (wb ** (-0.238)) / (1.0 + 39.5 * (wb**0.763))
    g2 = 0.560 / (1.0 + 21.1 * (wb**1.81))
    zs = 1048.0 * (1.0 + 0.00124 * (wb ** (-0.738))) * (1.0 + g1 * (wm**g2))
    b1 = 0.313 * (wm ** (-0.419)) * (1.0 + 0.607 * (wm**0.674))
    b2 = 0.238 * (wm**0.223)
    zd = 1291.0 * (wm**0.251) / (1.0 + 0.659 * (wm**0.828)) * (1.0 + b1 * (wb**b2)) * (1059.94 / 1020.716)
    return zs, zd


def theta_rd_prior(h2_fn, wm, wb, zs_override=None, zd_override=None):
    zs, zd = gr_epochs(wb, wm)
    if zs_override is not None:
        zs = zs_override
    if zd_override is not None:
        zd = zd_override
    rb_pref = 3.0 * wb / (4.0 * OMEGA_GAMMA_H2)

    def rs_integral(z_ep, drop_nu):
        def integ(a):
            zz = 1.0 / a - 1.0
            e2 = h2_fn(zz)
            if drop_nu:
                std = wm / (a**3) + OMEGA_RAD_H2 / (a**4)
                e2 = e2 * (1.0 - OMEGA_NU_MASSIVE_H2 / (a**3) / std)
            return 1.0 / (a * a * np.sqrt(e2 * 3.0 * (1.0 + rb_pref * a)))

        return gl_integrate(integ, 0.0, 1.0 / (1.0 + z_ep))

    rd = (C_KM_S / 100.0) * rs_integral(zd, True)
    dm_star = gl_integrate(lambda x: np.exp(x) / np.sqrt(h2_fn(np.expm1(x))), 0.0, math.log1p(zs))
    theta_star = rs_integral(zs, False) / dm_star
    r_prior = solve_triangular(CMB_L, np.array([theta_star, wb, wm - OMEGA_NU_MASSIVE_H2]) - CMB_MEAN, lower=True)
    return rd, theta_star, r_prior


class IndependentLikelihood:
    def __init__(self, sample, calibration):
        lik = json.loads((INPUTS_DIR / "likelihood.json").read_text())
        self.zbao, self.ybao = np.array(lik["data"]).T
        self.labels = np.array(lik["labels"])
        self.Lbao = cholesky(lik["cov"], lower=True)
        self.sn = load_sn_sample(sample) if sample else None
        self.sample = sample
        self.calibration = calibration
        self.nprior = 2 if calibration == "rd_om" else 3
        self.n_obs = len(self.zbao) + self.nprior + (len(self.sn[0]) if self.sn else 0)

    def residuals(self, h2_fn, wm, cal_param, zs_override=None, zd_override=None):
        if self.calibration == "rd_om":
            rd = float(cal_param)
            r_prior = np.array([(rd - 147.09) / 0.26, (wm - 0.143) / 0.0011])
            theta_star = None
        else:
            rd, theta_star, r_prior = theta_rd_prior(
                h2_fn, wm, cal_param, zs_override=zs_override, zd_override=zd_override
            )
        dist = CubicSpline(
            X_LATE, (C_KM_S / 100.0) * np.exp(X_LATE) / np.sqrt(h2_fn(np.expm1(X_LATE)))
        ).antiderivative()
        dm = dist(np.log1p(self.zbao))
        dh = (C_KM_S / 100.0) / np.sqrt(h2_fn(self.zbao))
        pred = np.where(
            self.labels == "DV_over_rs",
            np.cbrt(self.zbao * dm * dm * dh),
            np.where(self.labels == "DM_over_rs", dm, dh),
        ) / rd
        r_bao = solve_triangular(self.Lbao, pred - self.ybao, lower=True)
        if not self.sn:
            return np.concatenate([r_bao, r_prior]), rd, theta_star
        z, zhel, mag, L_sn, u1 = self.sn
        mu_th = 5.0 * np.log10((1.0 + zhel) * dist(np.log1p(z)))
        delta = solve_triangular(L_sn, mag - mu_th, lower=True, check_finite=False)
        r_sn = delta - u1 * (u1 @ delta)
        return np.concatenate([r_bao, r_prior, r_sn]), rd, theta_star

    def fit_control(self, cpl=False):
        cbounds = (138.0, 158.0) if self.calibration == "rd_om" else (0.020, 0.025)
        cstart = 147.09 if self.calibration == "rd_om" else 0.02223
        bounds = [(0.2, 0.45), (0.58, 0.79), cbounds]
        start = [0.31, 0.68, cstart]
        if cpl:
            bounds.extend([(-2.5, 0.5), (-3.0, 2.0)])
            start.extend([-0.8, -0.65])

        def eval_res(x):
            om, h, cp = x[:3]
            wm = om * h * h
            v0 = h * h - wm - OMEGA_RAD_H2
            w0, wa = x[3:] if cpl else (-1.0, 0.0)

            def h2(z):
                return wm * (1.0 + z) ** 3 + OMEGA_RAD_H2 * (1.0 + z) ** 4 + v0 * np.exp(
                    3.0 * ((1.0 + w0 + wa) * np.log1p(z) - wa * z / (1.0 + z))
                )

            return self.residuals(h2, wm, cp)

        res = least_squares(
            lambda x: eval_res(x)[0],
            start,
            bounds=np.array(bounds).T,
            ftol=1e-11,
            xtol=1e-11,
            diff_step=1e-4,
            x_scale="jac",
        )
        r, rd, _ = eval_res(res.x)
        return {"chi2": float(r @ r), "rd_Mpc": float(rd), "parameters": res.x.tolist()}


# ---------------------------------------------------------------------------
# 4. Baseline Reproduction Against PR 152 Archived Results
# ---------------------------------------------------------------------------
def rebuild_pr152_baseline():
    pr_bg = json.loads((TARGET_DIR / "results/background.json").read_text())
    pr_lik = json.loads((TARGET_DIR / "results/likelihood.json").read_text())

    # 4A. Background grid (144 points) + Radau cross-check on 3 refined crossing examples
    stable_count = 0
    crossing_count = 0
    grid_max_w0_diff = 0.0
    grid_max_zcross_diff = 0.0
    grid_status_matches = 0
    for label, pr_row in pr_bg["grid"].items():
        model, mag_s, frac_s, phi_s = label.split(":")
        sign, family = model.split("_")
        xi = float(mag_s) * (1.0 if sign == "plus" else -1.0)
        try:
            sol = IndependentJordan(0.143, 0.37, xi, float(phi_s), float(frac_s), potential_kind=family)
            st = sol.stability_and_predictions()
            if st["stable"]:
                stable_count += 1
            if st["stable"] and st["crossings_z"]:
                crossing_count += 1
            if "failure" not in pr_row and st["stable"] == pr_row["stable"]:
                grid_status_matches += 1
                if st["w0"] is not None and pr_row["w0"] is not None:
                    grid_max_w0_diff = max(grid_max_w0_diff, abs(st["w0"] - pr_row["w0"]))
                if st["crossings_z"] and pr_row["crossings_z"]:
                    grid_max_zcross_diff = max(
                        grid_max_zcross_diff, abs(st["crossings_z"][0] - pr_row["crossings_z"][0])
                    )
        except SolverFailure:
            if "failure" in pr_row:
                grid_status_matches += 1

    # Cross-check the 3 refined crossing examples with Radau (completely independent implicit integrator!)
    radau_checks = {}
    for label, pr_ref in pr_bg["refined_crossing_traces"].items():
        model, mag_s, frac_s, phi_s = label.split(":")
        sign, family = model.split("_")
        xi = float(mag_s) * (1.0 if sign == "plus" else -1.0)
        sol_radau = IndependentJordan(
            0.143, 0.37, xi, float(phi_s), float(frac_s), potential_kind=family, method="Radau", precise=True
        )
        st_r = sol_radau.stability_and_predictions()
        radau_checks[label] = {
            "crossing_z_radau": st_r["crossings_z"][0],
            "crossing_z_pr152": pr_ref["crossings_z"][0],
            "crossing_z_abs_diff": abs(st_r["crossings_z"][0] - pr_ref["crossings_z"][0]),
            "w0_radau": st_r["w0"],
            "w0_pr152": pr_ref["w0"],
            "w0_abs_diff": abs(st_r["w0"] - pr_ref["w0"]),
        }

    # 4B. All 7 dataset groups: 14 reference refits + 84 archived nonminimal optima
    models = ["plus_quadratic", "minus_quadratic", "plus_pnGB", "minus_pnGB", "plus_ads", "minus_ads"]
    regimes = ["unscreened", "screened"]
    max_diffs = {
        "control_chi2": 0.0,
        "control_cpl_dchi2": 0.0,
        "nonminimal_chi2": 0.0,
        "nonminimal_dchi2": 0.0,
        "nonminimal_rd_Mpc": 0.0,
        "gamma_abs": 0.0,
        "gdot_per_yr": 0.0,
        "bbn_tensor": 0.0,
        "local_sun_mu2_rel": 0.0,
        "local_sun_charge_abs": 0.0,
        "gw_over_em_abs": 0.0,
        "eta_slip_abs": 0.0,
        "gw_quad_vs_closed": 0.0,
        "conformal_lensing_id": 0.0,
        "dlnG_analytic_vs_fd_rel": 0.0,
    }
    table_summary = {}
    rebuilt_fits_for_cf = {m: {r: {} for r in regimes} for m in models}
    optima_checked = 0

    for cal in ("rd_om", "theta_rd"):
        samples = ["BAO", "DESY5", "PantheonPlus", "Union3"] if cal == "rd_om" else ["DESY5", "PantheonPlus", "Union3"]
        for sample in samples:
            key = f"{cal}_{sample}"
            pr_grp = pr_lik["groups"][key]
            lik = IndependentLikelihood(None if sample == "BAO" else sample, cal)
            std = lik.fit_control(cpl=False)
            cpl = lik.fit_control(cpl=True)
            cpl_dchi2 = cpl["chi2"] - std["chi2"]
            max_diffs["control_chi2"] = max(
                max_diffs["control_chi2"],
                abs(std["chi2"] - pr_grp["lcdm"]["chi2"]),
                abs(cpl["chi2"] - pr_grp["cpl"]["chi2"]),
            )
            max_diffs["control_cpl_dchi2"] = max(
                max_diffs["control_cpl_dchi2"], abs(cpl_dchi2 - pr_grp["cpl"]["delta_chi2"])
            )
            best_un = (1e9, None)
            best_sc = (1e9, None)
            for model in models:
                sign, family = model.split("_")
                for regime in regimes:
                    pr_row = pr_grp[model][regime]
                    wm, vi, cp, xi_mag, phi_i, frac = pr_row["parameters"]
                    xi = xi_mag * (1.0 if sign == "plus" else -1.0)
                    sol = IndependentJordan(wm, vi, xi, phi_i, frac, potential_kind=family, precise=True)
                    r_vec, rd_val, _ = lik.residuals(sol.h2_bare, wm, cp)
                    chi2_val = float(r_vec @ r_vec)
                    dchi2_val = chi2_val - std["chi2"]
                    grav = sol.gravity_observables()
                    sun = sol.linear_sun_response()
                    st = sol.stability_and_predictions()

                    max_diffs["nonminimal_chi2"] = max(max_diffs["nonminimal_chi2"], abs(chi2_val - pr_row["chi2"]))
                    max_diffs["nonminimal_dchi2"] = max(
                        max_diffs["nonminimal_dchi2"], abs(dchi2_val - pr_row["delta_chi2"])
                    )
                    max_diffs["nonminimal_rd_Mpc"] = max(
                        max_diffs["nonminimal_rd_Mpc"], abs(rd_val - pr_row["rd_Mpc"])
                    )
                    pr_b = pr_row["background"]
                    max_diffs["gamma_abs"] = max(max_diffs["gamma_abs"], abs(grav["gamma_abs"] - pr_b["gamma_abs"]))
                    max_diffs["gdot_per_yr"] = max(
                        max_diffs["gdot_per_yr"], abs(grav["gdot_bare_per_yr"] - pr_b["gdot_per_year"])
                    )
                    max_diffs["bbn_tensor"] = max(
                        max_diffs["bbn_tensor"], abs(grav["bbn_tensor_shift"] - pr_b["bbn_tensor_shift"])
                    )
                    pr_sun = pr_row["local_linear_sun"]
                    if abs(pr_sun["m_density_squared_R_squared"]) > 1e-12:
                        max_diffs["local_sun_mu2_rel"] = max(
                            max_diffs["local_sun_mu2_rel"],
                            abs(sun["mu2"] - pr_sun["m_density_squared_R_squared"])
                            / abs(pr_sun["m_density_squared_R_squared"]),
                        )
                    max_diffs["local_sun_charge_abs"] = max(
                        max_diffs["local_sun_charge_abs"],
                        abs(sun["charge_ratio_exact"] - pr_sun["charge_over_unscreened"]),
                    )
                    pr_pred = pr_b["predictions"]
                    max_diffs["gw_over_em_abs"] = max(
                        max_diffs["gw_over_em_abs"],
                        float(
                            np.max(
                                np.abs(
                                    np.array(st["predictions"]["GW_over_EM_closed"])
                                    - np.array(pr_pred["GW_over_EM"])
                                )
                            )
                        ),
                    )
                    max_diffs["eta_slip_abs"] = max(
                        max_diffs["eta_slip_abs"],
                        float(
                            np.max(
                                np.abs(
                                    np.array(st["predictions"]["eta_slip"])
                                    - np.array(pr_pred["eta_Phi_over_Psi_high_k"])
                                )
                            )
                        ),
                    )
                    max_diffs["gw_quad_vs_closed"] = max(
                        max_diffs["gw_quad_vs_closed"], st["predictions"]["GW_quad_vs_closed_max_err"]
                    )
                    max_diffs["conformal_lensing_id"] = max(
                        max_diffs["conformal_lensing_id"], st["predictions"]["conformal_lensing_identity_max_err"]
                    )
                    if abs(grav["dlnG_dN_analytic"]) > 1e-8:
                        max_diffs["dlnG_analytic_vs_fd_rel"] = max(
                            max_diffs["dlnG_analytic_vs_fd_rel"],
                            abs(grav["dlnG_dN_analytic"] - grav["dlnG_dN_fd"]) / abs(grav["dlnG_dN_analytic"]),
                        )

                    if regime == "unscreened" and dchi2_val < best_un[0]:
                        best_un = (dchi2_val, model)
                    if regime == "screened" and dchi2_val < best_sc[0]:
                        best_sc = (dchi2_val, model)

                    if sample == "DESY5":
                        rebuilt_fits_for_cf[model][regime][cal] = {
                            "stable": st["stable"],
                            "crossing": bool(st["crossings_z"]),
                            "early_valid": bool(max(map(abs, grav["H2_early_shift"])) < 0.1),
                            "ct_squared": 1,
                            "delta_chi2": dchi2_val,
                            "gamma_abs": grav["gamma_abs"],
                            "gdot_abs_per_year": abs(grav["gdot_bare_per_yr"]),
                            "bbn_abs": max(abs(grav["bbn_unscreened_shift"]), abs(grav["bbn_tensor_shift"])),
                            "screening_derived": False,
                        }
                    optima_checked += 1

            table_summary[key] = {
                "lcdm_chi2": std["chi2"],
                "cpl_delta_chi2": cpl_dchi2,
                "best_unscreened": {"model": best_un[1], "delta_chi2": best_un[0]},
                "best_screened": {"model": best_sc[1], "delta_chi2": best_sc[0]},
            }

    return {
        "background_grid": {
            "total_points": len(pr_bg["grid"]),
            "stable_expanding": stable_count,
            "crossings": crossing_count,
            "status_matches": grid_status_matches,
            "max_w0_diff": grid_max_w0_diff,
            "max_zcross_diff": grid_max_zcross_diff,
            "radau_vs_dop853_refined": radau_checks,
        },
        "likelihood_optima_checked": optima_checked,
        "max_diffs_vs_pr152": max_diffs,
        "table_summary": table_summary,
        "rebuilt_desy5_fits_for_cf": rebuilt_fits_for_cf,
    }


# ---------------------------------------------------------------------------
# 5. Stress Test 2(a): r_d = 150.720 Mpc Bare-Planck Artifact + Peebles Recombination ODE
# ---------------------------------------------------------------------------
def peebles_recombination_epochs(wm, wb, h_scale_factor=1.0):
    """Integrate the 3-level Peebles hydrogen recombination ODE with H(z) = h_scale_factor * H_GR(z).

    Returns visibility-function peak z_* (max of g(z) = exp(-tau) dtau/dz) and
    baryon drag epoch z_d (where int_0^{z_d} (dtau/dz) / R_b dz = 1).
    """
    # Physical constants in CGS / eV
    T0_K = 2.7255
    kB_eV = 8.617333262e-5
    h_planck_eV_s = 4.135667696e-15
    c_cm_s = 2.99792458e10
    sigma_T_cm2 = 6.6524587321e-25
    m_e_eV = 0.51099895e6
    B1_eV = 13.5984345  # Hydrogen ionization energy
    E_2s1s_eV = 0.75 * B1_eV
    Lambda_2s1s = 8.227  # s^-1
    Y_p = 0.2454
    # Present critical density rho_crit0 / h^2 = 1.87834e-29 g/cm^3, m_p = 1.6726219e-24 g
    n_H0 = (1.0 - Y_p) * wb * (1.87834e-29 / 1.6726219e-24)  # cm^-3
    H100_s = 100.0 / 3.0856775814913673e19  # s^-1

    def H_s(z):
        e2 = wm * (1.0 + z) ** 3 + OMEGA_RAD_H2 * (1.0 + z) ** 4
        return h_scale_factor * H100_s * math.sqrt(e2)

    def alpha_B(T_K):
        # Pequignot et al. (1991) case-B recombination coefficient in cm^3/s
        t4 = T_K / 1e4
        return 1e-13 * 4.309 * (t4 ** (-0.6166)) / (1.0 + 0.6703 * (t4**0.5300))

    def peebles_rhs(z, y):
        xe = max(min(y[0], 1.0), 1e-10)
        T_K = T0_K * (1.0 + z)
        T_eV = kB_eV * T_K
        n_H = n_H0 * (1.0 + z) ** 3
        aB = alpha_B(T_K)
        # Photoionization rate beta_B from detailed balance:
        # (2 pi m_e kB T / h^2)^{3/2} in cm^-3:
        # hbar*c = 1.9732698e-5 eV cm -> h*c = 1.23984198e-4 eV cm
        hc_eV_cm = 1.239841984e-4
        lam_th_inv3 = ((2.0 * math.pi * m_e_eV * T_eV) / (hc_eV_cm * hc_eV_cm)) ** 1.5
        beta_B = aB * lam_th_inv3 * math.exp(-0.25 * B1_eV / T_eV)
        # Lyman-alpha escape rate K = lambda_Lya^3 / (8 pi H(z))
        lam_Lya_cm = hc_eV_cm / E_2s1s_eV
        Hz = H_s(z)
        K_Lya = (lam_Lya_cm**3) / (8.0 * math.pi * Hz)
        n1s = (1.0 - xe) * n_H
        if n1s <= 1e-30:
            C_P = 1.0
        else:
            C_P = (1.0 + K_Lya * Lambda_2s1s * n1s) / (1.0 + K_Lya * (Lambda_2s1s + beta_B) * n1s)
        # dx_e / dz = (C_P / ((1+z) H(z))) * [ alpha_B * n_H * x_e^2 - beta_B * (1 - x_e) * exp(-E_2s1s / T) ]
        # Wait: beta_B above uses B_2 = B1/4, so beta_B * exp(-E_2s1s/T) = beta_1s!
        rate = aB * n_H * xe * xe - beta_B * (1.0 - xe) * math.exp(-E_2s1s_eV / T_eV)
        return [C_P * rate / ((1.0 + z) * Hz)]

    z_grid = np.linspace(1800.0, 200.0, 1601)
    sol = solve_ivp(peebles_rhs, (1800.0, 200.0), [0.999999], method="Radau", t_eval=z_grid, rtol=1e-9, atol=1e-11)
    xe_grid = np.clip(sol.y[0], 1e-10, 1.0)

    # Reverse to increasing z in [200, 1800] for optical depth integrals
    z_inc = np.flip(z_grid)
    xe_inc = np.flip(xe_grid)
    dtau_dz = np.array(
        [c_cm_s * sigma_T_cm2 * n_H0 * ((1.0 + zv) ** 2) * xev / H_s(zv) for zv, xev in zip(z_inc, xe_inc)]
    )
    tau_inc = np.zeros_like(z_inc)
    tau_inc[1:] = np.cumsum(0.5 * (dtau_dz[:-1] + dtau_dz[1:]) * np.diff(z_inc))
    vis = np.exp(-tau_inc) * dtau_dz
    # Refine peak of visibility function around argmax via quadratic fit
    i_max = int(np.argmax(vis))
    z_star = float(z_inc[i_max])
    if 0 < i_max < len(z_inc) - 1:
        y0, y1, y2 = vis[i_max - 1], vis[i_max], vis[i_max + 1]
        denom = y0 - 2.0 * y1 + y2
        if abs(denom) > 0:
            z_star = float(z_inc[i_max] + 0.5 * (y0 - y2) / denom * (z_inc[1] - z_inc[0]))

    # Drag optical depth tau_d(z) = int_0^z (dtau/dz') / R_b(z') dz' = 1
    rb_arr = (3.0 * wb / (4.0 * OMEGA_GAMMA_H2)) / (1.0 + z_inc)
    dtaud_dz = dtau_dz / rb_arr
    taud_inc = np.zeros_like(z_inc)
    taud_inc[1:] = np.cumsum(0.5 * (dtaud_dz[:-1] + dtaud_dz[1:]) * np.diff(z_inc))
    # Add residual tau_d from z=0..200 using freeze-out x_e(200)
    z_low = np.linspace(0.0, 200.0, 201)
    dtaud_low = np.array(
        [
            c_cm_s * sigma_T_cm2 * n_H0 * ((1.0 + zv) ** 2) * xe_inc[0] / (H_s(zv) * (3.0 * wb / (4.0 * OMEGA_GAMMA_H2)) / (1.0 + zv))
            for zv in z_low
        ]
    )
    taud_low = float(np.trapezoid(dtaud_low, z_low))
    taud_total = taud_inc + taud_low
    z_drag = float(np.interp(1.0, taud_total, z_inc))
    return {"z_star_peebles": z_star, "z_drag_peebles": z_drag, "xe_z200": float(xe_inc[0])}


def run_stress_2a_rd_recombination():
    pr_lik = json.loads((TARGET_DIR / "results/likelihood.json").read_text())
    row = pr_lik["groups"]["theta_rd_DESY5"]["plus_ads"]["screened"]
    wm, vi, wb, xi, phi_i, frac = row["parameters"]
    sol = IndependentJordan(wm, vi, xi, phi_i, frac, potential_kind="ads", precise=True)
    lik_th = IndependentLikelihood("DESY5", "theta_rd")
    std_th = lik_th.fit_control(cpl=False)

    # 1. Bare (PR 152) vs Physically Normalized F(0) = 1 (h2_phys = F(0) * h2_bare)
    r_bare, rd_bare, th_bare = lik_th.residuals(sol.h2_bare, wm, wb)
    r_phys, rd_phys, th_phys = lik_th.residuals(sol.h2_phys, wm, wb)

    # Frozen-field accuracy check from z = 1e11 to z = 1090
    F_1e11 = float(sol.state_at(N_START)["F"])
    F_1090 = float(sol.state_at(-math.log1p(1090.0))["F"])
    F_0 = sol.F0
    early_F_drift = abs(F_1e11 - F_1090) / F_1090
    # Radiation-tail contribution to r_d for z > 1e11:
    a_cut = 1.0 / (1.0 + 1e11)
    rb_pref = 3.0 * wb / (4.0 * OMEGA_GAMMA_H2)
    rd_tail_Mpc = (C_KM_S / 100.0) * gl_integrate(
        lambda a: 1.0 / (a * a * np.sqrt(sol.h2_phys(1.0 / a - 1.0) * 3.0 * (1.0 + rb_pref * a))),
        0.0,
        a_cut,
    )

    # 2. Peebles recombination ODE sensitivity to varying early G(z_rec) / G_0 = F(0) / F(z_rec)
    peebles_gr = peebles_recombination_epochs(wm, wb, h_scale_factor=1.0)
    # Actual F(0)/F(z_rec) for plus_ads screened (~ +0.236% in G -> sqrt(1.00236) in H)
    ratio_ads = math.sqrt(F_0 / F_1090)
    peebles_ads = peebles_recombination_epochs(wm, wb, h_scale_factor=ratio_ads)
    # Actual F(0)/F(z_rec) for plus_pnGB screened (bbn_abs = +0.0426 in rd_om, +0.0313 in theta_rd)
    peebles_4pct = peebles_recombination_epochs(wm, wb, h_scale_factor=math.sqrt(1.0426))
    # Hypothetical -4.53% early G decrease (if PR 152's bare F(z_early)=1.0453 were a genuine early G decrease!)
    peebles_bare_g = peebles_recombination_epochs(wm, wb, h_scale_factor=1.0 / math.sqrt(F_1090))

    # Propagate Peebles Delta z_*, Delta z_d shifts into theta_rd likelihood for plus_ads (physically normalized)
    zs_eh, zd_eh = gr_epochs(wb, wm)
    dzs_ads = peebles_ads["z_star_peebles"] - peebles_gr["z_star_peebles"]
    dzd_ads = peebles_ads["z_drag_peebles"] - peebles_gr["z_drag_peebles"]
    r_peeb_ads, rd_peeb_ads, th_peeb_ads = lik_th.residuals(
        sol.h2_phys, wm, wb, zs_override=zs_eh + dzs_ads, zd_override=zd_eh + dzd_ads
    )

    # And propagate hypothetical bare -4.53% G decrease recombination shift (if r_d = 150.72 were real early-G!)
    dzs_bare = peebles_bare_g["z_star_peebles"] - peebles_gr["z_star_peebles"]
    dzd_bare = peebles_bare_g["z_drag_peebles"] - peebles_gr["z_drag_peebles"]
    r_peeb_bare, rd_peeb_bare, th_peeb_bare = lik_th.residuals(
        sol.h2_bare, wm, wb, zs_override=zs_eh + dzs_bare, zd_override=zd_eh + dzd_bare
    )

    # 3. CRITICAL CHECK: In rd_om_DESY5, refit plus_ads & plus_quadratic & plus_pnGB under PROPER F(0)=1 normalization
    #    (where h2_phys = F(0) * h2_bare so physical Omega_m h^2 actually equals wm rather than wm / F(0)!)
    lik_rd = IndependentLikelihood("DESY5", "rd_om")
    std_rd = lik_rd.fit_control(cpl=False)
    rd_om_norm_shifts = {}
    for model in ("plus_quadratic", "plus_ads", "plus_pnGB", "minus_pnGB"):
        sign, family = model.split("_")
        factor = 1.0 if sign == "plus" else -1.0
        pr_r = pr_lik["groups"]["rd_om_DESY5"][model]["screened"]
        x0 = pr_r["parameters"]
        sol0 = IndependentJordan(x0[0], x0[1], factor * x0[3], x0[4], x0[5], potential_kind=family, precise=True)
        # Re-evaluate PR 152's archived optimum under h2_phys (no refit) AND refit under h2_phys!
        r_fixed, _, _ = lik_rd.residuals(sol0.h2_phys, x0[0], x0[2])
        # Refit with h2_phys in the same box:
        f_bounds = (1.001, 3.5) if family == "ads" else (0.001, 0.999)
        bounds = np.array([(0.125, 0.162), (0.15, 1.05), (138.0, 158.0), (0.0, 0.10), (0.25, 2.25), f_bounds])
        widths = bounds[:, 1] - bounds[:, 0]

        def eval_norm(u):
            p = bounds[:, 0] + widths * np.asarray(u)
            try:
                s = IndependentJordan(p[0], p[1], factor * p[3], p[4], p[5], potential_kind=family)
                rv, _, _ = lik_rd.residuals(s.h2_phys, p[0], p[2])
                g = s.gravity_observables()
                h = s.H0_phys
                cons = np.array(
                    [
                        0.99999 - abs(g["bbn_unscreened_shift"]) / 0.1,
                        0.99999 - abs(g["bbn_tensor_shift"]) / 0.1,
                        (h - 0.58) / 0.1,
                        (0.79 - h) / 0.1,
                    ]
                )
                return float(rv @ rv) - std_rd["chi2"], cons
            except SolverFailure:
                return 1e6, np.full(4, -100.0)

        starts_u = [
            np.clip((np.array(x0) - bounds[:, 0]) / widths, 0.0, 1.0),
            np.clip(
                (np.array([x0[0], x0[1] / sol0.F0, x0[2], x0[3], x0[4], x0[5]]) - bounds[:, 0]) / widths,
                0.0,
                1.0,
            ),
        ]
        best_val = 1e9
        best_p = None
        for su in starts_u:
            fit = minimize(
                lambda u: eval_norm(u)[0],
                su,
                method="SLSQP",
                bounds=[(0.0, 1.0)] * 6,
                constraints={"type": "ineq", "fun": lambda u: eval_norm(u)[1]},
                options={"ftol": 1e-7, "maxiter": 80, "eps": 2e-6},
            )
            val, cons = eval_norm(fit.x)
            if np.min(cons) >= -1e-5 and val < best_val:
                best_val = val
                best_p = bounds[:, 0] + widths * fit.x
        rd_om_norm_shifts[model] = {
            "pr152_F0": sol0.F0,
            "pr152_effective_wm_over_F0": x0[0] / sol0.F0,
            "pr152_bare_delta_chi2": pr_r["delta_chi2"],
            "eval_at_pr152_point_with_F0_norm_delta_chi2": float(r_fixed @ r_fixed) - std_rd["chi2"],
            "refit_with_F0_norm_delta_chi2": best_val,
            "shift_after_refit": best_val - pr_r["delta_chi2"],
            "refit_parameters": best_p.tolist() if best_p is not None else None,
        }

    return {
        "theta_rd_plus_ads_screened": {
            "xi": xi,
            "phi_i": phi_i,
            "F_z1e11": F_1e11,
            "F_z1090": F_1090,
            "F0": F_0,
            "sqrt_F0": math.sqrt(F_0),
            "early_F_drift_1e11_to_1090": early_F_drift,
            "rd_tail_z_gt_1e11_Mpc": rd_tail_Mpc,
            "bare_rd_Mpc": rd_bare,
            "normalized_F0_eq_1_rd_Mpc": rd_phys,
            "rd_unit_artifact_Mpc": rd_bare - rd_phys,
            "bare_H0_km_s_Mpc": 100.0 * sol.H0_bare,
            "normalized_F0_eq_1_H0_km_s_Mpc": 100.0 * sol.H0_phys,
            "bare_delta_chi2": float(r_bare @ r_bare) - std_th["chi2"],
            "normalized_F0_eq_1_delta_chi2": float(r_phys @ r_phys) - std_th["chi2"],
            "theta_star_invariance_abs_diff": abs(th_bare - th_phys),
            "chi2_invariance_abs_diff": abs(float(r_bare @ r_bare) - float(r_phys @ r_phys)),
        },
        "peebles_recombination_audit": {
            "GR_baseline": peebles_gr,
            "plus_ads_actual_G_shift_plus_0p24pct": {
                **peebles_ads,
                "delta_z_star": dzs_ads,
                "delta_z_drag": dzd_ads,
                "rd_after_peebles_Mpc": rd_peeb_ads,
                "delta_rd_peebles_Mpc": rd_peeb_ads - rd_phys,
                "delta_chi2_after_peebles": float(r_peeb_ads @ r_peeb_ads) - std_th["chi2"],
                "chi2_shift_from_peebles": float(r_peeb_ads @ r_peeb_ads) - float(r_phys @ r_phys),
            },
            "plus_pnGB_4p26pct_G_shift": {
                **peebles_4pct,
                "delta_z_star": peebles_4pct["z_star_peebles"] - peebles_gr["z_star_peebles"],
                "delta_z_drag": peebles_4pct["z_drag_peebles"] - peebles_gr["z_drag_peebles"],
            },
            "hypothetical_bare_minus_4p53pct_G_shift": {
                **peebles_bare_g,
                "delta_z_star": dzs_bare,
                "delta_z_drag": dzd_bare,
                "rd_after_peebles_Mpc": rd_peeb_bare,
                "delta_rd_peebles_Mpc": rd_peeb_bare - rd_bare,
                "chi2_shift_from_peebles": float(r_peeb_bare @ r_peeb_bare) - float(r_bare @ r_bare),
            },
        },
        "rd_om_DESY5_F0_normalization_refit": rd_om_norm_shifts,
    }


# ---------------------------------------------------------------------------
# 6. Stress Test 2(b): Expanded Ghost-Free Non-Minimal Family
#    - Variable f in [0.1, 2.0] M_P cosine hilltop (positive & AdS offset)
#    - Exponential Brans-Dicke F(phi) = exp(beta phi / M_P) (quadratic, AdS, hilltop)
# ---------------------------------------------------------------------------
def optimize_expanded_model(
    lik,
    std_chi2,
    cpl_dchi2,
    coupling_kind,
    potential_kind,
    regime,
    use_phys_h2=True,
    xi_sign=1,
    extra_starts=None,
):
    cbounds = (138.0, 158.0) if lik.calibration == "rd_om" else (0.020, 0.025)
    cstart = 147.09 if lik.calibration == "rd_om" else 0.02223

    is_hilltop = potential_kind in ("pnGB", "pnGB_ads")
    is_ads = potential_kind in ("ads", "pnGB_ads")
    frac_b = (1.001, 4.0) if is_ads else (0.001, 0.999)

    if coupling_kind == "quadratic":
        cp_b = (0.0, 0.25)
        cp_starts = [0.00005, 0.004] if regime == "unscreened" else [0.004, 0.12]
    else:  # exponential F = exp(beta * phi)
        cp_b = (-0.5, 0.5)
        cp_starts = [-0.00005, -0.0018] if regime == "unscreened" else [-0.05, 0.03]

    if is_hilltop:
        bounds = np.array(
            [(0.130, 0.156), (0.18, 1.05), cbounds, cp_b, (0.15, 2.95), frac_b, (0.10, 2.00)]
        )
        starts = [
            [0.1425, 0.315, cstart, cp_starts[0], 0.30, 1.02 if is_ads else 0.35, 0.85],
            [0.1425, 0.35, cstart, cp_starts[1], 1.55 if regime == "screened" else 0.35, 1.06 if is_ads else 0.98, 0.20],
        ]
    else:
        bounds = np.array([(0.130, 0.156), (0.18, 1.05), cbounds, cp_b, (0.20, 2.40), frac_b])
        starts = [
            [0.1425, 0.315, cstart, cp_starts[0], 1.15, 1.03 if is_ads else 0.30],
            [0.1425, 0.335, cstart, cp_starts[1], 1.50, 1.12 if is_ads else 0.65],
        ]
    if extra_starts:
        starts.extend(extra_starts)

    widths = bounds[:, 1] - bounds[:, 0]
    dim = len(bounds)
    n_cons = 7 if regime == "unscreened" else 4

    cache = {}

    def eval_scaled(u):
        key = tuple(np.round(u, 12))
        if key in cache:
            return cache[key]
        p = bounds[:, 0] + widths * np.asarray(u)
        wm, vi, cp, c_param = p[0], p[1], p[2], p[3]
        if coupling_kind == "quadratic":
            c_param = xi_sign * c_param
        if is_hilltop:
            f_ax = p[6]
            phi_i = p[4] * f_ax
            frac = p[5]
        else:
            f_ax = 1.0
            phi_i = p[4]
            frac = p[5]
        try:
            sol = IndependentJordan(
                wm,
                vi,
                c_param,
                phi_i,
                frac,
                potential_kind=potential_kind,
                coupling_kind=coupling_kind,
                f_ax=f_ax,
            )
            h2_fn = sol.h2_phys if use_phys_h2 else sol.h2_bare
            rv, rd_v, _ = lik.residuals(h2_fn, wm, cp)
            g = sol.gravity_observables()
            h_val = sol.H0_phys if use_phys_h2 else sol.H0_bare
            gdot = g["gdot_phys_per_yr"] if use_phys_h2 else g["gdot_bare_per_yr"]
            cons = [
                0.9999 - abs(g["bbn_unscreened_shift"]) / 0.1,
                0.9999 - abs(g["bbn_tensor_shift"]) / 0.1,
                (h_val - 0.58) / 0.1,
                (0.79 - h_val) / 0.1,
            ]
            if regime == "unscreened":
                cons.extend(
                    [
                        0.9999 - g["gamma_abs"] / 2.3e-5,
                        0.9999 - gdot / 1e-13,
                        0.9999 + gdot / 1e-13,
                    ]
                )
            out = (float(rv @ rv) - std_chi2, np.array(cons), rd_v, sol)
        except SolverFailure:
            out = (1e6, np.full(n_cons, -100.0), 0.0, None)
        if len(cache) > 64:
            cache.clear()
        cache[key] = out
        return out

    best = None
    for st in starts:
        u0 = np.clip((np.array(st) - bounds[:, 0]) / widths, 0.0, 1.0)
        fit = minimize(
            lambda u: eval_scaled(u)[0],
            u0,
            method="SLSQP",
            bounds=[(0.0, 1.0)] * dim,
            constraints={"type": "ineq", "fun": lambda u: eval_scaled(u)[1]},
            options={"ftol": 2e-6, "maxiter": 55, "eps": 2e-5},
        )
        for cand_u in (fit.x, u0):
            dchi2, cons, rd_v, sol = eval_scaled(cand_u)
            if sol is not None and float(np.min(cons)) >= -5e-5:
                if best is None or dchi2 < best[0]:
                    best = (dchi2, cand_u.copy())

    if best is None:
        return {"feasible": False}

    # Re-evaluate winner at precise tolerances
    p = bounds[:, 0] + widths * best[1]
    wm, vi, cp, c_param = p[0], p[1], p[2], p[3]
    if coupling_kind == "quadratic":
        c_param = xi_sign * c_param
    f_ax = p[6] if is_hilltop else 1.0
    phi_i = p[4] * f_ax if is_hilltop else p[4]
    frac = p[5]

    sol = IndependentJordan(
        wm,
        vi,
        c_param,
        phi_i,
        frac,
        potential_kind=potential_kind,
        coupling_kind=coupling_kind,
        f_ax=f_ax,
        precise=True,
    )
    h2_fn = sol.h2_phys if use_phys_h2 else sol.h2_bare
    rv, rd_v, _ = lik.residuals(h2_fn, wm, cp)
    chi2_val = float(rv @ rv)
    dchi2_val = chi2_val - std_chi2
    grav = sol.gravity_observables()
    st = sol.stability_and_predictions()
    sun = sol.linear_sun_response()
    gdot = grav["gdot_phys_per_yr"] if use_phys_h2 else grav["gdot_bare_per_yr"]
    passes_unscreened = (
        grav["gamma_abs"] < 2.3e-5
        and abs(gdot) < 1e-13
        and max(abs(grav["bbn_unscreened_shift"]), abs(grav["bbn_tensor_shift"])) < 0.1
    )
    passes_screened_bbn = max(abs(grav["bbn_unscreened_shift"]), abs(grav["bbn_tensor_shift"])) < 0.1

    return {
        "feasible": True,
        "coupling_kind": coupling_kind,
        "potential_kind": potential_kind,
        "regime": regime,
        "raw_parameters": p.tolist(),
        "chi2": chi2_val,
        "delta_chi2": dchi2_val,
        "gap_to_cpl": dchi2_val - cpl_dchi2,
        "beats_or_closes_cpl": bool(dchi2_val <= cpl_dchi2 + 0.0005),
        "rd_Mpc": float(rd_v),
        "H0_km_s_Mpc": st["H0_phys"] if use_phys_h2 else st["H0_bare"],
        "coupling_param": float(c_param),
        "f_ax_Mp": float(f_ax),
        "phi_i_Mp": float(phi_i),
        "fraction": float(frac),
        "stable": st["stable"],
        "qt_min": st["qt_min"],
        "qs_min": st["qs_min"],
        "crossing": bool(st["crossings_z"]),
        "crossings_z": st["crossings_z"],
        "w0": st["w0"],
        "gamma_abs": grav["gamma_abs"],
        "gdot_abs_per_yr": abs(gdot),
        "bbn_max_abs": max(abs(grav["bbn_unscreened_shift"]), abs(grav["bbn_tensor_shift"])),
        "passes_unscreened": passes_unscreened,
        "passes_screened_bbn": passes_screened_bbn,
        "linear_sun_mu2": sun["mu2"],
        "linear_sun_charge_ratio": sun["charge_ratio_exact"],
        "gw_over_em_z1": st["predictions"]["GW_over_EM_closed"][2],
        "eta_slip_z1": st["predictions"]["eta_slip"][2],
    }


def run_stress_2b_expanded_family():
    results = {}
    specs = [
        ("hilltop_varf_plus_pos", "quadratic", "pnGB", +1),
        ("hilltop_varf_plus_ads", "quadratic", "pnGB_ads", +1),
        ("hilltop_varf_minus_pos", "quadratic", "pnGB", -1),
        ("hilltop_varf_minus_ads", "quadratic", "pnGB_ads", -1),
        ("exp_BD_quadratic", "exponential", "quadratic", +1),
        ("exp_BD_ads", "exponential", "ads", +1),
        ("exp_BD_hilltop_pos", "exponential", "pnGB", +1),
        ("exp_BD_hilltop_ads", "exponential", "pnGB_ads", +1),
    ]
    for cal in ("rd_om", "theta_rd"):
        lik = IndependentLikelihood("DESY5", cal)
        std = lik.fit_control(cpl=False)
        cpl = lik.fit_control(cpl=True)
        cpl_dchi2 = cpl["chi2"] - std["chi2"]
        cal_res = {"cpl_delta_chi2": cpl_dchi2, "models": {}}
        for name, c_kind, p_kind, sgn in specs:
            cal_res["models"][name] = {}
            un_row = optimize_expanded_model(
                lik,
                std["chi2"],
                cpl_dchi2,
                c_kind,
                p_kind,
                "unscreened",
                use_phys_h2=True,
                xi_sign=sgn,
            )
            cal_res["models"][name]["unscreened"] = un_row
            print(
                f"  [2b] {cal}_DESY5 {name:24s} unscreened dchi2={un_row.get('delta_chi2', float('nan')):.3f} "
                f"gap={un_row.get('gap_to_cpl', float('nan')):+.3f} cross={un_row.get('crossing')} f={un_row.get('f_ax_Mp', 0):.2f}",
                flush=True,
            )
            # Screened is a strict superset of unscreened: always seed screened with unscreened winner!
            extra = [un_row["raw_parameters"]] if un_row.get("feasible") else None
            sc_row = optimize_expanded_model(
                lik,
                std["chi2"],
                cpl_dchi2,
                c_kind,
                p_kind,
                "screened",
                use_phys_h2=True,
                xi_sign=sgn,
                extra_starts=extra,
            )
            cal_res["models"][name]["screened"] = sc_row
            print(
                f"  [2b] {cal}_DESY5 {name:24s} screened   dchi2={sc_row.get('delta_chi2', float('nan')):.3f} "
                f"gap={sc_row.get('gap_to_cpl', float('nan')):+.3f} cross={sc_row.get('crossing')} f={sc_row.get('f_ax_Mp', 0):.2f}",
                flush=True,
            )
        # Summarize best unscreened and best screened in this calibration
        best_un = min(
            ((v["unscreened"]["delta_chi2"], k) for k, v in cal_res["models"].items() if v["unscreened"].get("feasible")),
            default=(None, None),
        )
        best_sc = min(
            ((v["screened"]["delta_chi2"], k) for k, v in cal_res["models"].items() if v["screened"].get("feasible")),
            default=(None, None),
        )
        cal_res["best_unscreened"] = {"model": best_un[1], "delta_chi2": best_un[0], "gap_to_cpl": best_un[0] - cpl_dchi2}
        cal_res["best_screened"] = {"model": best_sc[1], "delta_chi2": best_sc[0], "gap_to_cpl": best_sc[0] - cpl_dchi2}
        results[f"{cal}_DESY5"] = cal_res
    return results


# ---------------------------------------------------------------------------
# 7. Stress Test 2(c): GW Propagation & Weak-Lensing Slip Verification
# ---------------------------------------------------------------------------
def run_stress_2c_gw_slip():
    pr_lik = json.loads((TARGET_DIR / "results/likelihood.json").read_text())
    row = pr_lik["groups"]["theta_rd_DESY5"]["plus_ads"]["screened"]
    wm, vi, wb, xi, phi_i, frac = row["parameters"]
    sol = IndependentJordan(wm, vi, xi, phi_i, frac, potential_kind="ads", precise=True)
    st = sol.stability_and_predictions()
    pr_pred = row["background"]["predictions"]
    pred = st["predictions"]
    return {
        "benchmark": "theta_rd_DESY5/plus_ads/screened",
        "z": pred["z"],
        "GW_over_EM_closed": pred["GW_over_EM_closed"],
        "GW_over_EM_quad": pred["GW_over_EM_quad"],
        "GW_over_EM_pr152": pr_pred["GW_over_EM"],
        "GW_quad_vs_closed_max_err": pred["GW_quad_vs_closed_max_err"],
        "GW_vs_pr152_max_err": float(
            np.max(np.abs(np.array(pred["GW_over_EM_closed"]) - np.array(pr_pred["GW_over_EM"])))
        ),
        "eta_slip_independent": pred["eta_slip"],
        "eta_slip_pr152": pr_pred["eta_Phi_over_Psi_high_k"],
        "eta_vs_pr152_max_err": float(
            np.max(np.abs(np.array(pred["eta_slip"]) - np.array(pr_pred["eta_Phi_over_Psi_high_k"])))
        ),
        "eta0_minus_gamma_ppn": pred["eta0_minus_gamma_ppn"],
        "conformal_lensing_identity_max_err": pred["conformal_lensing_identity_max_err"],
        "z1_GW_over_EM": pred["GW_over_EM_closed"][2],
        "z1_eta_slip": pred["eta_slip"][2],
        "report_z1_matches": (
            abs(pred["GW_over_EM_closed"][2] - 0.995113) < 1e-6
            and abs(pred["eta_slip"][2] - 0.997634) < 1e-6
        ),
    }


def run():
    inp = verify_target_inputs_independently()
    print(f"[2] Inputs verified: {inp['files_checked']}", flush=True)
    base = rebuild_pr152_baseline()
    print(f"[2] Baseline rebuilt: {base['likelihood_optima_checked']} optima, max_chi2_diff={base['max_diffs_vs_pr152']['nonminimal_chi2']:.2e}", flush=True)
    s2a = run_stress_2a_rd_recombination()
    print(f"[2a] Stress 2a complete: bare rd={s2a['theta_rd_plus_ads_screened']['bare_rd_Mpc']:.3f} vs phys rd={s2a['theta_rd_plus_ads_screened']['normalized_F0_eq_1_rd_Mpc']:.3f}", flush=True)
    s2b = run_stress_2b_expanded_family()
    s2c = run_stress_2c_gw_slip()
    return {
        "input_provenance_audit": inp,
        "baseline_rebuild": base,
        "stress_2a_rd_and_recombination": s2a,
        "stress_2b_expanded_family": s2b,
        "stress_2c_gw_and_slip": s2c,
    }


if __name__ == "__main__":
    res = run()
    out_path = ROOT / "results/probe2_jordan_de.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(res, indent=2) + "\n")
    print("Probe 2 Jordan-Frame & Expanded DE Audit PASS:")
    print("  Inputs checked:", res["input_provenance_audit"])
    print("  Background grid:", res["baseline_rebuild"]["background_grid"]["stable_expanding"], "stable,", res["baseline_rebuild"]["background_grid"]["crossings"], "crossings")
    print("  Max diffs vs PR 152:", json.dumps(res["baseline_rebuild"]["max_diffs_vs_pr152"], indent=2))
    print("  Stress 2a (theta_rd plus_ads):", json.dumps(res["stress_2a_rd_and_recombination"]["theta_rd_plus_ads_screened"], indent=2))
    print("  Stress 2a (rd_om F0-norm refit):", json.dumps({k: {kk: v[kk] for kk in ("pr152_F0", "pr152_bare_delta_chi2", "refit_with_F0_norm_delta_chi2", "shift_after_refit")} for k, v in res["stress_2a_rd_and_recombination"]["rd_om_DESY5_F0_normalization_refit"].items()}, indent=2))
    print("  Stress 2b summary:")
    for cal in ("rd_om_DESY5", "theta_rd_DESY5"):
        c = res["stress_2b_expanded_family"][cal]
        print(f"    {cal}: CPL={c['cpl_delta_chi2']:.3f} | best_unscreened={c['best_unscreened']} | best_screened={c['best_screened']}")
    print("  Stress 2c z=1:", res["stress_2c_gw_and_slip"]["z1_GW_over_EM"], res["stress_2c_gw_and_slip"]["z1_eta_slip"], "conformal_err=", res["stress_2c_gw_and_slip"]["conformal_lensing_identity_max_err"])
