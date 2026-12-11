"""Archived BAO and SN likelihood with Jordan-frame background integration."""
from functools import lru_cache
import gzip
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.linalg import cholesky, solve_triangular
from scipy.optimize import least_squares
from scipy.special import roots_legendre
from scipy.stats import chi2

ROOT = Path(__file__).resolve().parent
C = 299792.458
OG = 2.4728e-5
ORH2 = OG * (1+.2271*3.044)
NUH2 = .06/93.14
XCMB, WCMB = roots_legendre(80)
MEANCMB = np.array([.01041, .02223, .14208])
LCMB = cholesky(1e-9*np.array([[.006621,.12444,-1.1929],
                              [.12444,21.344,-94.001],[-1.1929,-94.001,1488.4]]), lower=True)

XLATE = np.linspace(0, np.log(4), 256)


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


from background import Background, EvolutionError
from verdict import load
from scipy.optimize import minimize


def integrate(fn, lo, hi):
    y = (XCMB+1)*(hi-lo)/2 + lo
    return (hi-lo)/2 * (WCMB @ fn(y))


def epochs(wb, wm):
    g1 = .0783*wb**(-.238)/(1+39.5*wb**.763)
    g2 = .560/(1+21.1*wb**1.81)
    zs = 1048*(1+.00124*wb**(-.738))*(1+g1*wm**g2)
    b1 = .313*wm**(-.419)*(1+.607*wm**.674)
    b2 = .238*wm**.223
    zd = 1291*wm**.251/(1+.659*wm**.828)*(1+b1*wb**b2)*(1059.94/1020.716)
    return zs, zd


def calibration_values(h2, wm, wb):
    zs, zd = epochs(wb, wm)
    baryon = 3*wb/(4*OG)

    def sound(z, subtract_neutrino):
        def integrand(a):
            zz = 1/a-1
            early = h2(zz)
            if subtract_neutrino:
                standard = wm/a**3+ORH2/a**4
                early = early*(1-NUH2/a**3/standard)
            return 1/(a*a*np.sqrt(early*3*(1+baryon*a)))
        return integrate(integrand, 0., 1/(1+z))

    # Exact same drag-vs-recombination neutrino bookkeeping as the
    # PR 146 calibration branch. Its approximations are documented.
    rd = (C/100)*sound(zd, True)
    dm = integrate(lambda x: np.exp(x)/np.sqrt(h2(np.expm1(x))), 0., np.log1p(zs))
    theta = sound(zs, False)/dm
    prior = solve_triangular(LCMB, np.array([theta, wb, wm-NUH2])-MEANCMB, lower=True)
    return rd, prior


class Likelihood:
    def __init__(self, sample, calibration):
        inputs = load(ROOT/"inputs/likelihood.json")
        self.zbao, self.ybao = np.array(inputs["data"]).T
        self.labels = np.array(inputs["labels"])
        self.lbao = cholesky(inputs["cov"], lower=True)
        self.sn = supernova(sample) if sample else None
        self.calibration = calibration
        self.nprior = 2 if calibration == "rd_om" else 3
        self.size = len(self.zbao)+self.nprior+(len(self.sn[0]) if self.sn else 0)
        self.cbounds = (138, 158) if self.nprior == 2 else (.020, .025)
        self.cstart = 147.09 if self.nprior == 2 else .02223

    def residual(self, h2, wm, calibration_parameter):
        if self.nprior == 2:
            rd = calibration_parameter
            prior = np.array([(rd-147.09)/.26, (wm-.143)/.0011])
        else:
            rd, prior = calibration_values(h2, wm, calibration_parameter)
        dist = CubicSpline(XLATE, (C/100)*np.exp(XLATE)/np.sqrt(h2(np.expm1(XLATE)))).antiderivative()
        dm = dist(np.log1p(self.zbao))
        dh = (C/100)/np.sqrt(h2(self.zbao))
        theory = np.where(self.labels == "DV_over_rs", np.cbrt(self.zbao*dm**2*dh),
                          np.where(self.labels == "DM_over_rs", dm, dh))/rd
        rbao = solve_triangular(self.lbao, theory-self.ybao, lower=True)
        if not self.sn:
            return np.concatenate([rbao,prior]), rd
        z, hel, mag, lower, one = self.sn
        mod = 5*np.log10((1+hel)*dist(np.log1p(z)))
        delta = solve_triangular(lower, mag-mod, lower=True, check_finite=False)
        return np.concatenate([rbao, prior, delta-one*(one@delta)]), rd

    def row(self, result, rd, x):
        n = self.size
        k = len(x)+int(self.sn is not None)
        p = len(self.zbao)
        pieces = [result[:p], result[p:p+self.nprior], result[p+self.nprior:]]
        value = float(result@result)
        return {"chi2": value, "chi2_components_BAO_prior_SN": [float(r@r) for r in pieces],
                "n": n, "k": k, "aic": value+2*k, "bic": value+k*np.log(n),
                "p_value": float(chi2.sf(value, n-k)), "parameters": list(x), "rd_Mpc": rd}

    def control(self, cpl):
        bounds = [(0.2,.45),(.58,.79), self.cbounds]
        start = [.31,.68,self.cstart]
        if cpl:
            bounds.extend([(-2.5,.5),(-3.,2.)])
            start.extend([-.8,-.65])

        def evaluate(x):
            om, h, cp = x[:3]
            wm = om*h*h
            v = h*h-wm-ORH2
            w0, wa = x[3:] if cpl else (-1., 0.)
            def h2(z):
                return wm*(1+z)**3+ORH2*(1+z)**4+v*np.exp(3*((1+w0+wa)*np.log1p(z)-wa*z/(1+z)))
            return self.residual(h2, wm, cp)

        fit = least_squares(lambda x: evaluate(x)[0], start, bounds=np.array(bounds).T,
                            ftol=2e-11, xtol=2e-11, diff_step=1e-4, x_scale="jac")
        if not fit.success:
            raise RuntimeError(fit.message)
        return self.row(*evaluate(fit.x), fit.x)

    def nonminimal(self, model, regime, control):
        sign, family = model.split("_")
        factor = 1 if sign == "plus" else -1
        f_bounds = (1.001, 3.5) if family == "ads" else (.001, .999)
        bounds = np.array([(.125,.162), (.15,1.05), self.cbounds, (0.,.10),
                           (.25, 2.25), f_bounds])
        widths = bounds[:,1]-bounds[:,0]

        @lru_cache(maxsize=1)
        def evaluate(key):
            wm, vi, cp, xi, phi, fraction = bounds[:,0]+widths*np.array(key)
            try:
                sol = Background(wm, vi, factor*xi, phi, fraction, family)
                residual, rd = self.residual(sol.h2, wm, cp)
                g = sol.constraints()
                h = sol.H0
                constraints = [.99999-g[2]/.1, .99999+g[2]/.1,
                               .99999-g[3]/.1, .99999+g[3]/.1,
                               (h-.58)/.1, (.79-h)/.1]
                if regime == "unscreened":
                    constraints.extend([.99999 - g[0]/2.3e-5,
                                        .99999 - g[1]/1e-13, .99999 + g[1]/1e-13])
                return residual, rd, np.array(constraints), sol
            except EvolutionError:
                return np.full(self.size, 300.), 0., np.full(9 if regime=="unscreened" else 6, -100.), None

        def objective(x):
            r = evaluate(tuple(x))[0]
            return float(r@r)-control["chi2"]

        def constraint(x):
            return evaluate(tuple(x))[2]

        om, h, cp = control["parameters"][:3]
        wm, vi = om*h*h, h*h-om*h*h-ORH2
        starts = [
            [wm, max(.34, vi), cp, .0001, 1.9, 1.02 if family=="ads" else .25],
            [wm, .43 if family=="ads" else .34, cp, .003 if regime=="unscreened" else .018,
             2.15 if family=="ads" else .85, 1.08 if family=="ads" else .65],
        ]
        trials = []

        def collect_fit(start_scaled, iterations):
            fit = minimize(objective, start_scaled, method="SLSQP", bounds=[(0.,1.)]*len(bounds),
                           constraints={"type":"ineq", "fun":constraint},
                           options={"ftol":2e-7, "maxiter":iterations, "eps":2e-6})
            for x, tag in ((fit.x, str(fit.message)), (start_scaled, "start")):
                if min(constraint(x)) >= -3e-6:
                    trials.append((objective(x), x.copy(), tag, bool(fit.success and tag != "start")))

        for start in starts:
            collect_fit(np.clip((start-bounds[:,0])/widths, 0., 1.), 68)
        if not trials:
            raise RuntimeError(f"No feasible {model} {regime} {self.calibration} candidate")
        best = min(trials, key=lambda trial: trial[0])
        if not best[3]:
            collect_fit(best[1], 120)
            # A converged retry indistinguishable at this integrator
            # resolution supersedes an unfinished iterate.
            tied = [trial for trial in trials if trial[0] <= best[0]+2e-4 and trial[3]]
            best = min(tied or trials, key=lambda trial: trial[0])
        _, x, status, converged = best
        physical = bounds[:,0]+widths*x
        residual, rd, _, sol = evaluate(tuple(x))
        row = self.row(residual, rd, physical)
        refined = Background(physical[0], physical[1], factor*physical[3], physical[4],
                             physical[5], family, precise=True)
        r, rd_ref = self.residual(refined.h2, physical[0], physical[2])
        row["refined_chi2_shift"] = float(r@r)-row["chi2"]
        row["refined_rd_shift_Mpc"] = float(rd_ref-rd)
        row.update(background=refined.stability(), local_linear_sun=refined.local_response(),
                   optimizer_status=status, converged=converged,
                   feasible_trials=len(trials), parameter_bounds=bounds.tolist(), screening_derived=False)
        return row


def run():
    design = load(ROOT/"design_gate.json")
    groups = {}
    for calibration in design["calibrations"]:
        samples = [None, "DESY5", "PantheonPlus", "Union3"] if calibration=="rd_om" else [
            "DESY5", "PantheonPlus", "Union3"]
        for sample in samples:
            lik = Likelihood(sample, calibration)
            std = lik.control(False)
            group = {"lcdm": std, "cpl": lik.control(True)}
            for model in design["models"]:
                group[model] = {regime: lik.nonminimal(model, regime, std)
                                for regime in design["regimes"]}
            rows = [group["cpl"]]+[r for m in design["models"] for r in group[m].values()]
            for row in rows:
                row["delta_chi2"] = row["chi2"]-std["chi2"]
            key = calibration+"_"+(sample or "BAO")
            groups[key] = group
            print("finished "+key, flush=True)
    return {"groups": groups, "nonminimal_parameter_order":
            ["omega_m", "initial_V_over_3Mp2H1002", "rd_or_omega_b", "xi_magnitude",
             "initial_phi_over_Mp", "initial_potential_fraction"]}
