"""Gaussian BAO and supernova distance likelihoods with two CMB calibrations."""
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
C = 299792.458
OG = 2.4728e-5
ORH2 = OG * (1+.2271*3.044)
NUH2 = .06/93.14
XCMB, WCMB = roots_legendre(80)
MEANCMB = np.array([.01041, .02223, .14208])
LCMB = cholesky(1e-9*np.array([[.006621,.12444,-1.1929],
                              [.12444,21.344,-94.001],[-1.1929,-94.001,1488.4]]), lower=True)
MODELS = {"lcdm": (), "rigid": (), "entropic": ((-.1,.1),),
          "running": ((-.015,.015),), "thawing": ((0.,1.),),
          "cpl": ((-2.5,.5),(-3.,2.))}
EARLY = np.array([1090., 1e9])
XLATE = np.linspace(0, np.log(4), 170)


@lru_cache
def supernova(sample):
    if sample == "DESY5":
        folder, datafile, covfile = sample, "DES-SN5YR_HD.csv", "covsys_000.txt"
        data = np.genfromtxt(ROOT/"inputs"/folder/(datafile+".gz"), delimiter=",", names=True,
                             usecols=("zHD", "zHEL", "MU", "MUERR_FINAL"))
        z, hel, mag, stat = (data[n] for n in data.dtype.names)
        mask = np.ones(len(z), dtype=bool)
    elif sample == "PantheonPlus":
        folder, datafile, covfile = sample, "Pantheon+SH0ES.dat", "Pantheon+SH0ES_STAT+SYS.cov"
        data = np.genfromtxt(ROOT/"inputs"/folder/(datafile+".gz"), names=True,
                             usecols=("zHD", "zHEL", "m_b_corr"))
        z, hel, mag = (data[n] for n in data.dtype.names)
        stat, mask = np.zeros(len(z)), z > .01
    else:
        folder, datafile, covfile = "Union3", "lcparam_full.txt", "mag_covmat.txt"
        z, hel, mag, stat = np.loadtxt(ROOT/"inputs"/folder/(datafile+".gz"),
                                      usecols=(1,2,4,5), unpack=True)
        mask = np.ones(len(z), dtype=bool)
    with gzip.open(ROOT/"inputs"/folder/(covfile+".gz"), "rt") as f:
        size = int(f.readline())
        cov = np.fromstring(f.read(), sep=" ").reshape(size, size)
    assert size == len(z) and np.max(abs(cov-cov.T)) < 4e-8
    cov = (cov+cov.T)/2
    cov.flat[::size+1] += stat**2
    lower = cholesky(cov[np.ix_(mask, mask)], lower=True)
    whitened_one = solve_triangular(lower, np.ones(mask.sum()), lower=True, check_finite=False)
    return z[mask], hel[mask], mag[mask], lower, whitened_one/np.linalg.norm(whitened_one)


def thaw_solution(om, rad, fraction):
    # Canonical V=Vbase+phi^2/2 with m/H0=1 and frozen initial field.
    # Shoot on the initial potential offset so E(0)=1.
    if fraction == 0:
        return lambda x: np.zeros_like(x)
    ode = 1-om-rad
    initial_phi = np.sqrt(2*fraction*ode)
    offset = ode
    for _ in range(8):
        def rhs(x, y):
            phi, velocity = y
            hubble = np.sqrt(om*np.exp(-3*x)+rad*np.exp(-4*x)+offset+(phi*phi+velocity*velocity)/2)
            return [velocity/hubble, -3*velocity-phi/hubble]
        sol = solve_ivp(rhs, (-8.,0.), (initial_phi,0.), dense_output=True,
                        rtol=8e-8, atol=8e-10, method="DOP853")
        phi, velocity = sol.y[:, -1]
        present = (phi*phi+velocity*velocity)/2
        error = offset+present-ode
        if abs(error) < 4e-9:
            break
        offset = ode-present
    assert sol.success and abs(error) < 4e-7
    def delta(x):
        phi, vel = sol.sol(np.maximum(-x, -8.))
        return (phi*phi+vel*vel)/2-present
    return delta


def background(model, om, h, pars):
    rad = ORH2/h**2
    ode = 1-om-rad
    if model in ("lcdm", "rigid"):
        return lambda z: om*(1+z)**3+rad*(1+z)**4+ode
    if model == "entropic":
        beta, = pars
        am, ar = om/(1+1.5*beta), rad/(1+2*beta)
        return lambda z: 1+am*((1+z)**3-1)+ar*((1+z)**4-1)
    if model == "running":
        nu, = pars
        ar, c0 = rad/(1+3*nu), (ode-nu)/(1-nu)
        return lambda z: c0+ar*(1+z)**4+(1-c0-ar)*(1+z)**(3*(1-nu))
    if model == "thawing":
        delta = thaw_solution(om, rad, pars[0])
        return lambda z: om*(1+z)**3+rad*(1+z)**4+ode+delta(np.log1p(z))
    w0, wa = pars
    return lambda z: (om*(1+z)**3+rad*(1+z)**4+
                      ode*np.exp(3*((1+w0+wa)*np.log1p(z)-wa*z/(1+z))))


def integrate(fn, lo, hi):
    y = (XCMB+1)*(hi-lo)/2 + lo
    return (hi-lo)/2 * (WCMB @ fn(y))


def cmb_terms(efun, om, h, wb, model, pars):
    wm = om*h*h
    # Hu-Sugiyama z* with constant physical-density inputs. This is a
    # compressed background check, with no Boltzmann or recombination fit.
    g1 = .0783*wb**(-.238)/(1+39.5*wb**.763)
    g2 = .560/(1+21.1*wb**1.81)
    zs = 1048*(1+.00124*wb**(-.738))*(1+g1*wm**g2)
    a_star = 1/(1+zs)
    baryon_loading = 3*wb/(4*OG)
    rs = integrate(lambda a: 1/(a*a*np.sqrt(efun(1/a-1)*3*(1+baryon_loading*a))), 0., a_star)
    dm = integrate(lambda x: np.exp(x)/np.sqrt(efun(np.expm1(x))), 0., np.log1p(zs))
    # The density entry is a standard scaling proxy; reject any promotion to
    # a CMB likelihood for interacting matter. Report early drift separately.
    thesis = np.array([rs/dm, wb, wm-NUH2])
    return solve_triangular(LCMB, thesis-MEANCMB, lower=True)


def diagnostics(model, x):
    om, h, _ = x[:3]
    pars = x[3:3+len(MODELS[model])]
    f = background(model, om, h, pars)
    standard = background("lcdm", om, h, [])
    rad = ORH2/h**2
    early = (f(EARLY)-standard(EARLY))/standard(EARLY)
    if model in ("lcdm", "rigid"):
        w0, wa = -1., 0.
    elif model == "cpl":
        w0, wa = pars
    else:
        # Fourth-order derivatives of the effective separately conserved
        # component, with a one-sided derivative at the present endpoint.
        zz = np.arange(5)*.001
        y = f(zz)-om*(1+zz)**3-rad*(1+zz)**4
        first = np.array([-25,48,-36,16,-3])@y/.012
        second = np.array([35,-104,114,-56,11])@y/(12e-6)
        w0 = -1+first/(3*y[0])
        wa = (first+second-first**2/y[0])/(3*y[0])
    return np.array([om, 100*h, w0, wa]), early


class Likelihood:
    def __init__(self, model, sample, calibration):
        inputs = json.loads((ROOT/"inputs/likelihood.json").read_text())
        self.zbao, self.ybao = np.array(inputs["data"]).T
        self.labels = np.array(inputs["labels"])
        self.lbao = cholesky(inputs["cov"], lower=True)
        self.sn = supernova(sample) if sample else None
        self.model = model
        self.calibration = calibration
        self.dim = len(MODELS[model])
        bounds = [(0.2,.45),(.58,.79),(138,158), *MODELS[model]]
        if calibration == "theta":
            bounds.append((.020,.025))
        self.lo, self.hi = np.array(bounds).T
        self.n = 13+(2 if calibration == "rd_om" else 3)+(len(self.sn[0]) if self.sn else 0)

    def residual(self, x):
        om, h, rd = x[:3]
        pars = x[3:3+self.dim]
        efun = background(self.model, om, h, pars)
        d = C/(100*h)
        dist = CubicSpline(XLATE, d*np.exp(XLATE)/np.sqrt(efun(np.expm1(XLATE)))).antiderivative()
        dm = dist(np.log1p(self.zbao))
        dh = d/np.sqrt(efun(self.zbao))
        theoretic = np.where(self.labels == "DV_over_rs", np.cbrt(self.zbao*dm**2*dh),
                             np.where(self.labels == "DM_over_rs", dm, dh))/rd
        rbao = solve_triangular(self.lbao, theoretic-self.ybao, lower=True)
        if self.calibration == "rd_om":
            prior = [(rd-147.09)/.26, (om*h*h-.143)/.0011]
        else:
            # r_d remains a nuisance with a stated broad uniform prior in
            # this alternate calibration, independent of the Planck r_d prior.
            prior = cmb_terms(efun, om, h, x[-1], self.model, pars)
        if not self.sn:
            return np.concatenate([rbao,prior])
        z, hel, mag, lower, one = self.sn
        mod = 5*np.log10((1+hel)*dist(np.log1p(z)))
        delta = solve_triangular(lower, mag-mod, lower=True, check_finite=False)
        return np.concatenate([rbao, prior, delta-one*(one@delta)])

    def fit(self, posterior):
        starts = [(self.lo+self.hi)/2]
        starts[0][0:3] = [.31,.68,147.09]
        if self.model == "cpl":
            starts[0][3:5] = [-.8,-.65]
        if self.model == "thawing":
            starts[0][3] = .06
        fit = least_squares(self.residual, starts[0], bounds=(self.lo,self.hi),
                            x_scale="jac", diff_step=1e-4, max_nfev=100, ftol=1e-10, xtol=2e-10)
        assert fit.success
        chisq = float(fit.fun@fit.fun)
        k = len(fit.x) + int(self.sn is not None)
        diag, early = diagnostics(self.model, fit.x)
        prior_end = 15 if self.calibration == "rd_om" else 16
        out = {"chi2": chisq, "bao_chi2": float(fit.fun[:13]@fit.fun[:13]),
               "calibration_chi2": float(fit.fun[13:prior_end]@fit.fun[13:prior_end]),
               "sn_chi2": float(fit.fun[prior_end:]@fit.fun[prior_end:]), "n": self.n, "k": k,
               "aic": chisq+2*k, "bic": chisq+k*np.log(self.n),
               "p_value": float(chi2.sf(chisq, self.n-k)), "best_fit": list(diag),
               "raw_parameters": list(fit.x), "early_H2_fractional_shift": list(early),
               "active_bounds": list(map(int,fit.active_mask))}
        if posterior:
            out["posterior"] = self.intervals(fit, chisq)
        return out

    def intervals(self, fit, minimum):
        cov = np.linalg.inv(fit.jac.T@fit.jac)
        # Broaden the Laplace proposal and evaluate exact residual at Sobol
        # points. Reweight to a uniform prior in raw fit parameters.
        samples = norm.ppf(qmc.Sobol(len(fit.x), scramble=True, seed=5701).random_base2(9))
        draws = fit.x+samples@cholesky(1.8*cov, lower=True).T
        mask = np.all((draws > self.lo)&(draws < self.hi), axis=1)
        vals, logw = [], []
        for q, point in zip(samples[mask], draws[mask]):
            if self.model == "cpl" and point[3]+point[4] >= 0:
                continue
            res = self.residual(point)
            vals.append(diagnostics(self.model, point)[0])
            logw.append(-.5*(res@res-minimum-q@q))
        w = np.exp(logw-np.max(logw))
        out = []
        for col in np.array(vals).T:
            idx = np.argsort(col)
            wsort = w[idx]
            out.append(list(np.interp([.16,.5,.84], (np.cumsum(wsort)-wsort/2)/sum(wsort), col[idx])))
        return {"q16_q50_q84": out, "retained": len(vals), "proposed": len(samples),
                "importance_ess": float(w.sum()**2/(w@w))}


def published_covariances():
    weighted = json.loads((ROOT/"inputs/cpl/weighted.json").read_text())
    result = {}
    for key, file in (("PantheonPlus","pantheonplus"), ("DESY5","desy5sn"), ("Union3","union3")):
        base = ROOT/"inputs/cpl"/file
        with base.with_suffix(".covmat").open() as f:
            names = f.readline().removeprefix("#").split()
            cov = np.loadtxt(f)
        idx = [names.index(p) for p in ("w","wa")]
        weighted_slice = dict(weighted[file])
        weighted_slice["release_covmat_slice"] = cov[np.ix_(idx,idx)].tolist()
        result[key] = weighted_slice
    return result


def run(posterior=True):
    projected = published_covariances()
    result = {}
    for calibration, sample in [("rd_om", None), *[(p,s) for p in ("rd_om","theta")
                                                  for s in ("PantheonPlus","DESY5","Union3")]]:
        tag = calibration+"_"+(sample or "BAO")
        rows = {}
        for model in MODELS:
            if model == "rigid":
                rows[model] = rows["lcdm"].copy()
            else:
                rows[model] = Likelihood(model,sample,calibration).fit(
                    posterior and calibration == "rd_om" and sample in ("PantheonPlus","DESY5"))
            row = rows[model]
            for stat in ("chi2","aic","bic"):
                row["delta_"+stat] = row[stat]-rows["lcdm"][stat]
            row["chain_covariance_distances"] = {}
            for name, matrix in projected.items():
                delta = row["best_fit"][2:]-np.array(matrix["mean"])
                row["chain_covariance_distances"][name] = float(delta @ np.linalg.solve(matrix["cov"],delta))
        assert rows["cpl"]["raw_parameters"][3]+rows["cpl"]["raw_parameters"][4] < 0
        result[tag] = rows
    return {"parameter_order": ["Omega_m","H0_km_s_Mpc","w0","wa"],
            "cpl_chain_covariances": projected, "fits": result}


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
