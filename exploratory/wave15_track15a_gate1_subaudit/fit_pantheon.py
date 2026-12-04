"""Independent joint Model C profile and local Gaussian nuisance integration."""

import argparse
import csv
import hashlib
import json
import os
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_trapezoid, solve_ivp
from scipy.linalg import cholesky, cho_solve, solve_triangular
from scipy.optimize import brentq, least_squares, minimize_scalar
from scipy.special import log_ndtr, ndtr


DEFAULT_CACHE = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/observational_datasets_cache")
LIGHT = 299792.458
RAD = 2.469e-5 * (1 + 0.2271073 * 3.044)
NEUTRINO = 0.06 / 93.14
NODES, WEIGHTS = np.polynomial.legendre.leggauss(32)
NODES, WEIGHTS = (1 + NODES) / 2, WEIGHTS / 2
PLANCK = np.array([1.7502, 301.471, 0.02236])
ERROR = np.array([.0046, .090, .00015])
PLANCK_L = cholesky(np.outer(ERROR, ERROR) *
                    [[1, .46, -.66], [.46, 1, -.33], [-.66, -.33, 1]], lower=True)


def hashes(paths):
    return {name: hashlib.sha256(path.read_bytes()).hexdigest() for name, path in paths.items()}


def column_table(path):
    rows = (line.split("#", 1)[0].split() for line in path.read_text().splitlines())
    table = np.array([row for row in rows if row])
    return table[:, 0].astype(float), table[:, 1].astype(float), table[:, 2]


def sym(matrix):
    return (matrix + matrix.T) / 2


def covariance_stream(path):
    data = np.fromfile(path, sep=" ")
    size = int(data[0])
    return data[1:].reshape(size, size)


class Supernova:
    def __init__(self, z, zhel, mag, cov):
        self.z, self.zhel, self.mag = z, zhel, mag
        self.lower = cholesky(cov, lower=True)
        self.unit = solve_triangular(self.lower, np.ones_like(z), lower=True)
        self.info = self.unit @ self.unit

    def residuals(self, distance, magnitude_prior=None):
        mod = 5 * np.log10(distance * (1 + self.zhel)) + 25
        raw = solve_triangular(self.lower, self.mag - mod, lower=True, check_finite=False)
        mean = (raw @ self.unit) / self.info
        residuals = raw - mean * self.unit
        if magnitude_prior is not None:
            center, sigma = magnitude_prior
            residuals = np.append(residuals, (mean - center) / np.sqrt(sigma**2 + 1/self.info))
        return residuals


def load(cache):
    paths = {name: cache / rel for name, rel in {
        "sn": "sn/Pantheon+SH0ES.dat", "cov": "sn/Pantheon+SH0ES_STAT+SYS.cov",
        "bao": "bao/desi_dr2_bao_mean.txt", "bao_cov": "bao/desi_dr2_bao_cov.txt",
        "rsd": "bao/sdss_dr12_fs_mean.dat", "rsd_cov": "bao/sdss_dr12_fs_cov.txt",
        "des_sn": "sn/DES-SN5YR_HD.csv", "des_cov": "sn/DES-SN5YR_covsys_000.txt",
    }.items()}
    with paths["sn"].open() as fh:
        names = fh.readline().split()
    idx = [names.index(name) for name in ("zHD", "zHEL", "m_b_corr", "IS_CALIBRATOR")]
    z, zhel, mag, calibrator = np.loadtxt(paths["sn"], usecols=idx, skiprows=1).T
    mask = z > .01
    raw_cov = covariance_stream(paths["cov"])
    cov = sym(raw_cov[np.ix_(mask, mask)])
    pantheon = Supernova(z[mask], zhel[mask], mag[mask], cov)
    diagonal = Supernova(z[mask], zhel[mask], mag[mask], np.diag(np.diag(cov)))
    bz, by, btag = column_table(paths["bao"])
    bl = cholesky(sym(np.loadtxt(paths["bao_cov"])), lower=True)
    rz, ry, rtag = column_table(paths["rsd"])
    rs = rtag == "f_sigma8"
    rl = cholesky(sym(np.loadtxt(paths["rsd_cov"])[np.ix_(rs, rs)]), lower=True)
    with paths["des_sn"].open() as fh:
        des_rows = list(csv.DictReader(fh))
    dz, dh, dm, de = np.array([[float(row[n]) for n in ("zHD", "zHEL", "MU", "MUERR_FINAL")]
                               for row in des_rows]).T
    des_sys = covariance_stream(paths["des_cov"])
    des = Supernova(dz, dh, dm, sym(des_sys) + np.diag(de**2))
    meta = {"hashes": hashes(paths), "pantheon_rows": len(z), "pantheon_selected": int(mask.sum()),
            "calibrators_selected": int(calibrator[mask].sum()), "des_rows": len(dz),
            "pantheon_raw_max_asymmetry": float(np.max(np.abs(raw_cov - raw_cov.T)))}
    return pantheon, diagonal, des, (bz, by, btag, bl), (rz[rs], ry[rs], rl), meta


class Cosmology:
    def __init__(self, early_m, h0, micro_w, beta):
        self.m = early_m
        self.r = RAD / (h0 / 100)**2
        self.de = 1 - self.m - self.r
        self.g = 3 * (1 + micro_w) + beta
        self.w = micro_w
        self.beta = beta
        self.scale = LIGHT / h0
        self.micro_de = self.de / (1 - beta / (self.g - 3))

    def expansion(self, u):
        return self.m*u**3 + self.r*u**4 + self.de*u**self.g

    def distance(self, z):
        z = np.asarray(z)
        # A logarithmic variable resolves both low-redshift SN and high-redshift CMB distances.
        span = np.log1p(z)[..., None]
        u = np.exp(span * NODES)
        return self.scale * span[..., 0] * np.sum(WEIGHTS*u/np.sqrt(self.expansion(u)), axis=-1)

    def growth(self, z):
        def equation(n, state):
            u = np.exp(-n)
            radiation = self.r * u**4
            dark_energy = self.micro_de * u**self.g
            matter = self.m*u**3 - self.beta/(self.g - 3)*dark_energy
            total = matter + radiation + dark_energy
            a = 0.5 - 1.5*(radiation/3 + self.w*dark_energy)/total
            coupling = self.beta*dark_energy/matter
            density, slope = state
            return [slope, -(a+coupling)*slope +
                    (1.5*matter/total-coupling*(3-self.g-coupling+a))*density]

        sol = solve_ivp(equation, (np.log(.01), 0), (.01, .01), method="DOP853",
                        dense_output=True, rtol=2e-8, atol=2e-10)
        if not sol.success:
            raise RuntimeError(sol.message)
        return sol.sol(-np.log1p(z))


def distances_legacy(model, z):
    """Secondary control using the survey implementation's numerical convention."""
    grid = np.linspace(0, np.max(z), 241)
    integral = cumulative_trapezoid(model.expansion(1 + grid)**-.5, grid, initial=0)
    return model.scale * np.interp(z, grid, integral)


class JointFit:
    def __init__(self, sn, bao, rsd, legacy=False, anchor=True, mag_prior=None):
        self.sn, self.bao, self.rsd = sn, bao, rsd
        self.legacy, self.anchor, self.mag_prior = legacy, anchor, mag_prior
        self.normal_growth = Cosmology(.3153, 67.36, -1., 0.).growth(0.)[0]

    def evaluate(self, params, beta, get_info=False):
        m, h, wb = np.array([.31, 68., .0224]) + np.array([.02, 2., .0003])*params[:3]
        micro_w = -1. + .04*params[3]
        model = Cosmology(m, h, micro_w, beta)
        cb = m*(h/100)**2 - NEUTRINO
        g1 = .0783 * wb**(-.238) / (1 + 39.5*wb**.763)
        g2 = .560 / (1 + 21.1*wb**1.81)
        zstar = 1048*(1 + .00124*wb**(-.738))*(1 + g1*cb**g2) - 1.93
        ast = 1 / (1 + zstar)
        a = ast*NODES
        baryon_load = 31500*wb*(2.7/2.7255)**4
        rs = (LIGHT/100)*ast*np.sum(WEIGHTS/np.sqrt(3*(1 + baryon_load*a)*(RAD+cb*a)))
        dmstar = model.distance(zstar)
        cmb = solve_triangular(PLANCK_L,
                               [np.sqrt(m)*dmstar/model.scale-PLANCK[0],
                                np.pi*dmstar/rs-PLANCK[1], wb-PLANCK[2]], lower=True)
        rd = 55.154*np.exp(-72.3*(NEUTRINO+.0006)**2)/(cb**.25351*wb**.12807)
        bz, by, bt, bl = self.bao
        distance = (lambda z: distances_legacy(model, z)) if self.legacy else model.distance
        dm, dh = distance(bz), model.scale/np.sqrt(model.expansion(1+bz))
        bao_pred = np.select([bt == "DM_over_rs", bt == "DH_over_rs"],
                             [dm, dh], default=np.cbrt(bz*dm**2*dh))/rd
        bao = solve_triangular(bl, by - bao_pred, lower=True)
        rz, ry, rl = self.rsd
        slope = model.growth(rz)[1]/self.normal_growth
        x = solve_triangular(rl, slope, lower=True)
        y = solve_triangular(rl, ry, lower=True)
        if self.anchor:
            x, y = np.append(x, 1/.006), np.append(y, .8111/.006)
        info = x @ x
        amplitude = np.clip((x @ y)/info, .65, .98)
        sn = self.sn.residuals(distance(self.sn.z), self.mag_prior)
        residuals = np.concatenate([cmb, bao, y-amplitude*x, sn])
        if get_info:
            # Gaussian integration across the finite original amplitude prior.
            center = (x @ y)/info
            width = 1/np.sqrt(info)
            prob = ndtr((.98-center)/width) - ndtr((.65-center)/width)
            log_width = np.log(max(prob, 1e-300)*width) + .5*info*(center-amplitude)**2
            # Flat prior in today's matter fraction uses this Jacobian, not a flat early-matter prior.
            jac = 1/(1 - beta/(3*micro_w+beta))
            return float(log_width+np.log(jac))
        return residuals

    def at(self, beta):
        def jacobian(params, beta):
            shifts = np.eye(len(params))*1e-4
            return np.column_stack([(self.evaluate(params + dx, beta) -
                                     self.evaluate(params - dx, beta))/2e-4
                                    for dx in shifts])

        fit = least_squares(self.evaluate, np.array([0., 0., 0., .18]), args=(beta,),
                            bounds=([-5., -6.5, -6.33, 0.], [6.5, 7., 7., 15.]),
                            jac=jacobian, ftol=2e-10, xtol=2e-10, gtol=2e-8)
        if not fit.success:
            raise RuntimeError(fit.message)
        return fit


def profile(fit):
    @lru_cache(maxsize=None)
    def objective(beta):
        return 2*fit.at(beta).cost

    opt = minimize_scalar(objective, bounds=(0., .45), method="bounded",
                          options={"xatol": 1e-7})
    base = min([(0., objective(0.)), (opt.x, opt.fun), (.45, objective(.45))],
               key=lambda opt: opt[1])

    def upper(hit):
        if objective(.45)-base[1] < hit:
            return None
        return brentq(lambda b: objective(b)-base[1]-hit, base[0], .45, xtol=1e-6)

    return {"beta_best": base[0], "chi2_min": base[1], "delta_chi2_at_0p10": objective(.1)-base[1],
            "profile_95": upper(2.705543454), "profile_95_chi2_3p84": upper(3.841459)}


def marginal_fit(fit, step):
    grid = np.linspace(0., .45, round(.45/step)+1)
    log_density = []
    for beta in grid:
        result = fit.at(beta)
        # Local Gaussian in geometry and micro-w. Shift its mean using the boundary score,
        # then integrate the Gaussian over micro-w >= -1. The other priors are broad here.
        precision = result.jac.T @ result.jac
        gradient = result.jac.T @ result.fun
        cov = np.linalg.inv(precision)
        shift = -cov @ gradient
        var_w = cov[3, 3]
        log_density.append(-result.cost + .5*gradient@cov@gradient -
                           .5*np.linalg.slogdet(precision)[1] +
                           log_ndtr((result.x[3]+shift[3])/np.sqrt(var_w)) +
                           fit.evaluate(result.x, beta, get_info=True))
    density = np.exp(log_density - np.max(log_density))
    values = {}
    for end in (.08, .15, .30, .45):
        keep = grid <= end + 1e-12
        b = grid[keep]
        cdf = cumulative_trapezoid(density[keep], b, initial=0.)
        values[str(end)] = float(np.interp(.95*cdf[-1], cdf, b))
    return values


def sn_only(sn, legacy=False):
    def objective(om):
        model = Cosmology(om, 70, -1, 0)
        distance = distances_legacy(model, sn.z) if legacy else model.distance(sn.z)
        residuals = sn.residuals(distance)
        return residuals @ residuals

    optimum = minimize_scalar(objective, bounds=(.15, .5), method="bounded",
                              options={"xatol": 1e-9})
    return {"omega_m": optimum.x, "chi2": optimum.fun}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=os.environ.get("QG_DATA_CACHE", DEFAULT_CACHE))
    parser.add_argument("--output", type=Path, default=Path(__file__).with_name("pantheon_results.json"))
    args = parser.parse_args()
    sn, diagonal, des, bao, rsd, meta = load(args.cache)
    cases = {"full": JointFit(sn, bao, rsd), "legacy_distance": JointFit(sn, bao, rsd, legacy=True),
             "diagonal": JointFit(diagonal, bao, rsd),
             "fixed_m_minus19p25": JointFit(sn, bao, rsd, mag_prior=(-19.25, 0.)),
             "gaussian_m_minus19p25_sd0p05": JointFit(sn, bao, rsd, mag_prior=(-19.25, .05)),
             "free_sigma8": JointFit(sn, bao, rsd, anchor=False)}
    result = {"input": meta, "numpy": np.__version__, "cases": {},
              "sn_only": {key: sn_only(subject, legacy)
                          for key, subject, legacy in (("pantheon", sn, False),
                                                       ("pantheon_legacy", sn, True),
                                                       ("des_legacy", des, True))}}
    for name, fit in cases.items():
        result["cases"][name] = profile(fit)
        print(name, result["cases"][name], flush=True)
        args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    result["cases"]["full"]["laplace_q95_beta_prior_upper"] = marginal_fit(cases["full"], .005)
    result["cases"]["full"]["laplace_refinement_q95_beta_prior_upper"] = marginal_fit(cases["full"], .0025)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
