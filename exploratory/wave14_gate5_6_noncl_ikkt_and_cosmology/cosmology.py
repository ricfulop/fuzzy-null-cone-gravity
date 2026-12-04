"""Flat GR background and subhorizon smooth-DE growth with verified survey inputs."""

import csv
import json
from pathlib import Path

import emcee
import numpy as np
from numba import njit
from scipy.fft import dct
from scipy.linalg import cholesky, solve_triangular
from scipy.optimize import minimize
from scipy.special import roots_legendre

import dataset_loaders as data

C = 299792.458
RADIATION = 2.469e-5 * (1 + 0.2271073 * 3.044)
NU_MATTER = 0.06 / 93.14
PLANCK_MEAN = np.array([1.7502, 301.471, 0.02236])
PLANCK_SIGMA = np.array([0.0046, 0.090, 0.00015])
PLANCK_INV = np.linalg.inv(np.outer(PLANCK_SIGMA, PLANCK_SIGMA) * np.array(
    [[1., .46, -.66], [.46, 1., -.33], [-.66, -.33, 1.]]))
MODELS = {"LambdaCDM": 0, "CPL": 1, "thawing": 2}
COMMON_BOUNDS = [(0.18, 0.48), (52., 84.), (0.020, 0.025), (0.4, 1.3)]
BOUNDS = {
    "LambdaCDM": COMMON_BOUNDS,
    "CPL": COMMON_BOUNDS + [(-2., -.35), (-3., 1.5)],
    "thawing": COMMON_BOUNDS + [(0., 1.)],
}
NAMES = ["Omega_m", "H0", "omega_b", "sigma8"]
GL_X, GL_W = roots_legendre(48)
GL_U, GL_V = (1 + GL_X) / 2, GL_W / 2


@njit
def primitive(a, t):
    return a**3 / 3 - t*a*a / 2 + t*t*a - t**3 * np.log1p(a/t)


@njit
def dark_energy(a, t, model, p, q):
    if model == 1:
        return p + q * (1-a), np.exp(-3*((1+p+q)*np.log(a) + q*(1-a)))
    if model == 2:
        return -1 + p*(1+t)*a**4/(a+t), np.exp(3*p*(1+t)*(primitive(1., t)-primitive(a, t)))
    return -1.+0.*a, 1.+0.*a


@njit
def expansion(a, matter, radiation, model, p, q):
    w, f = dark_energy(a, radiation/matter, model, p, q)
    rm = matter / a**3
    rr = radiation / a**4
    rd = (1-matter-radiation) * f
    return rm + rr + rd, (rr/3 + w*rd) / (rm+rr+rd), rm / (rm+rr+rd), rd / (rm+rr+rd)


@njit
def growth(z, matter, radiation, model, p, q, steps):
    # Heath/Meszaros growing-mode initial condition in the smooth-radiation approximation.
    start = np.log(0.01)
    step = -start / steps
    grid = np.linspace(start, 0., steps+1)
    norm = (2/3)*(radiation/matter)
    d, v = .01 + norm, .01
    ds, vs = np.empty(steps+1), np.empty(steps+1)
    ds[0], vs[0] = d, v
    for i in range(steps):
        n = grid[i]
        _, w0, m0, _ = expansion(np.exp(n), matter, radiation, model, p, q)
        _, wh, mh, _ = expansion(np.exp(n+step/2), matter, radiation, model, p, q)
        _, w1, m1, _ = expansion(np.exp(n+step), matter, radiation, model, p, q)
        s0, sh, s1 = .5-1.5*w0, .5-1.5*wh, .5-1.5*w1
        k0 = 1.5*m0*d-s0*v
        h0 = v + (step/2)*k0
        k1 = 1.5*mh*(d+(step/2)*v)-sh*h0
        h1 = v + (step/2)*k1
        k2 = 1.5*mh*(d+(step/2)*h0)-sh*h1
        h2 = v + step*k2
        k3 = 1.5*m1*(d+step*h1)-s1*h2
        d += (step/6)*(v+2*h0+2*h1+h2)
        v += (step/6)*(k0+2*k1+2*k2+k3)
        ds[i+1], vs[i+1] = d, v
    x = -np.log1p(z)
    j = np.minimum(((x-start)/step).astype(np.int64), steps-1)
    u = (x-grid[j])/step
    # Derivative of the cubic Hermite interpolant for D.
    return ((6*u*u-6*u)*(ds[j]-ds[j+1])/step
            +(3*u*u-4*u+1)*vs[j]+(3*u*u-2*u)*vs[j+1]) / ds[-1]


def comoving_distance(z, matter, radiation, model, p, q):
    """Comoving distance in units of c/H0, integrated in log(1+z)."""
    logz = np.log1p(np.asarray(z))
    a = np.exp(-logz[..., None] * GL_U)
    e2 = expansion(a, matter, radiation, model, p, q)[0]
    return logz * np.sum(GL_V / (a*np.sqrt(e2)), axis=-1)


def early_distances(h, matter, baryon):
    """Track 4 drag/decoupling approximations with fixed relativistic neutrinos."""
    cb = matter*h*h - NU_MATTER
    g1 = .0783*baryon**(-.238)/(1+39.5*baryon**.763)
    g2 = .560/(1+21.1*baryon**1.81)
    zstar = 1048*(1+.00124*baryon**(-.738))*(1+g1*cb**g2)-1.93
    upper = np.sqrt(1/(1+zstar))
    u = upper*GL_U
    rb = 31500*baryon*(2.7/2.7255)**4
    rs = (C/100)*upper*np.dot(GL_V, 2*u/np.sqrt(3*(1+rb*u*u)*(cb*u*u+RADIATION)))
    rd = 55.154*np.exp(-72.3*(NU_MATTER+.0006)**2)/(cb**.25351*baryon**.12807)
    return zstar, rs, rd


class Gaussian:
    def __init__(self, mean, cov):
        self.mean = mean
        self.lower = cholesky(cov, lower=True)

    def whiten(self, values):
        return solve_triangular(self.lower, values, lower=True, check_finite=False)

    def chi2(self, predicted):
        r = self.whiten(self.mean - predicted)
        return float(r @ r)


class Supernovae:
    """Cholesky whiten and project out the fitted additive magnitude intercept."""

    def __init__(self, name, order=32):
        if name == "DES-SN5YR":
            sn = data.load_desy5_sn()
            with data.verified_path("desy5_hd").open(newline="") as stream:
                self.zhel = np.array([float(row["zHEL"]) for row in csv.DictReader(stream)])
            self.z, mean, cov = sn["zHD"], sn["MU"], sn["cov_tot"]
        elif name == "Pantheon+":
            sn = data.load_pantheon_plus_sn()
            with data.verified_path("pantheon_dat").open() as stream:
                column = stream.readline().split().index("zHEL")
                zhel = np.array([float(line.split()[column]) for line in stream if line.strip()])
            mask = sn["zHD"] > .01
            self.z, self.zhel = sn["zHD"][mask], zhel[mask]
            mean, cov = sn["m_b_corr"][mask], sn["cov"][np.ix_(mask, mask)]
        else:
            raise ValueError(name)
        self.gaussian = Gaussian(mean - 5*np.log10(self.z*(1+self.zhel)), cov)
        ones = self.gaussian.whiten(np.ones(len(self.z)))
        self.unit = ones / np.linalg.norm(ones)
        self.whitened_mean = self.project(self.gaussian.mean)
        self.max_u = np.max(np.log1p(self.z))
        theta = np.pi*(np.arange(order)+.5)/order
        self.nodes = np.expm1(self.max_u*(1+np.cos(theta))/2)
        basis = np.polynomial.chebyshev.chebvander(2*np.log1p(self.z)/self.max_u-1, order-1)
        columns = self.project(basis)
        self.gram = columns.T @ columns
        self.cross = columns.T @ self.whitened_mean
        self.constant = self.whitened_mean @ self.whitened_mean

    def project(self, values):
        whitened = self.gaussian.whiten(values)
        return whitened - np.multiply.outer(self.unit, self.unit @ whitened)

    def chi2(self, dist, exact=False):
        if exact:
            r = self.whitened_mean - self.project(5*np.log10(dist(self.z)/self.z))
            return float(r @ r)
        coefficients = dct(5*np.log10(dist(self.nodes)/self.nodes), type=2)/len(self.nodes)
        coefficients[0] /= 2
        return float(self.constant - 2*self.cross@coefficients + coefficients@self.gram@coefficients)


class Likelihood:
    def __init__(self, bao, rsd, supernova, model, full_shape=False):
        self.bao = Gaussian(bao["mean"], bao["cov"])
        self.bao_z, self.bao_tags = bao["z"], np.asarray(bao["quantities"])
        tags = np.asarray(rsd["tags"])
        mask = np.ones(len(tags), bool) if full_shape else tags == "f_sigma8"
        self.rsd = Gaussian(rsd["mean"][mask], rsd["cov"][np.ix_(mask, mask)])
        self.rsd_z, self.rsd_tags = rsd["z"][mask], tags[mask]
        self.sn = supernova
        self.model = MODELS[model]
        self.bounds = np.asarray(BOUNDS[model])

    def components(self, theta, exact_sn=False, steps=192):
        matter, h0, baryon, sigma8 = theta[:4]
        p = theta[4] if len(theta) > 4 else 0.
        q = theta[5] if len(theta) > 5 else 0.
        h = h0 / 100
        rad = RADIATION / h**2
        params = matter, rad, self.model, p, q
        zstar, rs, rd = early_distances(h, matter, baryon)
        early_fraction = expansion(1/(1+zstar), *params)[3]
        if early_fraction > 1e-3:
            return None

        def dist(z):
            return comoving_distance(z, *params)

        def dh(z):
            return (C/h0) / np.sqrt(expansion(1/(1+z), *params)[0])

        dm_bao, dh_bao = (C/h0)*dist(self.bao_z), dh(self.bao_z)
        all_bao = {"DM_over_rs": dm_bao/rd, "DH_over_rs": dh_bao/rd,
                   "DV_over_rs": np.cbrt(self.bao_z*dm_bao**2*dh_bao)/rd}
        prediction = np.empty(len(self.bao_z))
        for tag, values in all_bao.items():
            mask = self.bao_tags == tag
            prediction[mask] = values[mask]
        fs_mask = self.rsd_tags == "f_sigma8"
        rsd_prediction = np.empty(len(fs_mask))
        rsd_prediction[fs_mask] = sigma8*growth(self.rsd_z[fs_mask], *params, steps)
        dm_mask, hz_mask = self.rsd_tags == "DM_over_rs", self.rsd_tags == "bao_Hz_rs"
        if dm_mask.any():
            rsd_prediction[dm_mask] = (C/h0)*dist(self.rsd_z[dm_mask])*147.78/rd
            rsd_prediction[hz_mask] = (C/dh(self.rsd_z[hz_mask]))*rd/147.78
        ds = dist(zstar)
        delta = np.asarray([np.sqrt(matter)*ds, np.pi*(C/h0)*ds/rs, baryon]) - PLANCK_MEAN
        return {
            "bao": self.bao.chi2(prediction),
            "sdss": self.rsd.chi2(rsd_prediction),
            "sn": self.sn.chi2(dist, exact_sn),
            "planck_compressed": float(delta @ PLANCK_INV @ delta),
        }

    def log_probability(self, theta):
        if np.any(theta < self.bounds[:, 0]) or np.any(theta > self.bounds[:, 1]):
            return -np.inf
        components = self.components(theta)
        return -.5*sum(components.values()) if components is not None else -np.inf


def split_rhat(ensembles):
    # Two independent ensembles, each split in time. Walker means retain
    # ensemble dependence, so this diagnostic does not treat walkers as chains.
    chains = np.asarray([half.mean(axis=1) for chain in ensembles for half in np.split(chain, 2)])
    n = chains.shape[1]
    within = np.var(chains, axis=1, ddof=1).mean(axis=0)
    between = n*np.var(chains.mean(axis=1), axis=0, ddof=1)
    return np.sqrt(((n-1)*within+between)/(n*within))


def fit(like, model, seed, output, key, warm=600, steps=3200):
    baseline = np.array([.31, 68, .02236, .8])
    starts = {"LambdaCDM": [baseline], "CPL": [np.r_[baseline, p, q] for p, q in
              [(-1., 0.), (-.8, -.8), (-1.1, .1)]], "thawing": [np.r_[baseline, p] for p in [.02, .3, .75]]}
    start = starts[model][0]
    low, high = like.bounds.T
    span = high-low

    def objective(unit):
        value = like.log_probability(low + span*unit)
        return -2*value if np.isfinite(value) else 1e20

    attempts = [minimize(objective, (point-low)/span, method="Nelder-Mead",
                         bounds=[(0, 1)]*len(start), options={"maxiter": 1600, "xatol": 2e-8})
                for point in starts[model]]
    best = min(attempts, key=lambda res: res.fun)
    walkers = 32
    rng = np.random.default_rng(seed)
    chains, lnprobs, acc, taus = [], [], [], []
    for ensemble in range(2):
        offsets = rng.normal(0., .025 if ensemble == 0 else .065, size=(walkers, len(low)))
        initial = low + span*np.clip(best.x + offsets, .0001, .9999)
        sampler = emcee.EnsembleSampler(walkers, len(low), like.log_probability)
        sampler.random_state = np.random.RandomState(seed + ensemble).get_state()
        state = sampler.run_mcmc(initial, warm)
        sampler.reset()
        sampler.run_mcmc(state, steps)
        chains.append(sampler.get_chain())
        lnprobs.append(sampler.get_log_prob())
        acc.append(float(sampler.acceptance_fraction.mean()))
        taus.append(sampler.get_autocorr_time(tol=0))

    samples = np.concatenate([c.reshape(-1, len(low)) for c in chains])
    best_sample = samples[np.argmax(np.concatenate([p.ravel() for p in lnprobs]))]
    if -2*like.log_probability(best_sample) < best.fun:
        candidate = minimize(objective, (best_sample-low)/span, method="Nelder-Mead",
                             bounds=[(0, 1)]*len(low), options={"maxiter": 1600})
        if candidate.fun < best.fun:
            best = candidate
    theta = low + span*best.x
    components = like.components(theta, True, 384)
    if components is None:
        raise ValueError("No valid maximum")
    checks = np.vstack((theta, samples[rng.choice(len(samples), 16, replace=False)]))
    max_delta = max(abs(like.components(v, True, 384)["sn"]-like.components(v)["sn"]) for v in checks)
    max_growth_delta = max(abs(like.components(v, True, 384)["sdss"]-like.components(v)["sdss"]) for v in checks)
    if max_delta > 1e-4 or max_growth_delta > 1e-4:
        raise ValueError(f"Likelihood convergence check failed: {max_delta}, {max_growth_delta}")
    n = len(like.bao_z)+len(like.rsd_z)+len(like.sn.z)+3
    k = len(theta)+1  # one profiled SN intercept
    chi2 = sum(components.values())
    np.savez_compressed(output/f"{key}.npz", chains=chains, log_probability=lnprobs)
    names = NAMES + (["w0", "wa"] if model == "CPL" else ["A"] if model == "thawing" else [])
    intervals = dict(zip(names, np.percentile(samples, [2.5, 16, 50, 84, 97.5], axis=0).T.tolist()))
    z_forecast = np.array([.5, .7, 1., 1.5, 2.])
    predictions = []
    for v in samples[::64]:
        matter, h0, _, s8 = v[:4]
        p, q = np.pad(v[4:], (0, 6-len(v)))
        rad = RADIATION/(h0/100)**2
        pars = (matter, rad, MODELS[model], p, q)
        predictions.append(np.stack([
            (C/h0)*comoving_distance(z_forecast, *pars),
            h0*np.sqrt(expansion(1/(1+z_forecast), *pars)[0]),
            s8*growth(z_forecast, *pars, 192),
            dark_energy(1/(1+z_forecast), rad/matter, MODELS[model], p, q)[0] + np.zeros(5),
        ]))
    max_tau = np.max(taus, axis=0)
    return {
        "n_data": n, "n_parameters_including_sn_intercept": k,
        "chi2": chi2, "aic": chi2+2*k, "bic": chi2+k*np.log(n),
        "best_fit": dict(zip(names, theta.tolist())), "components": components,
        "profile_optimizer_success": bool(best.success),
        "posterior_percentiles_2_5_16_50_84_97_5": intervals,
        "ensembles": 2, "walkers": walkers, "warmup": warm, "steps": steps,
        "acceptance": acc, "tau_per_ensemble": np.asarray(taus).tolist(),
        "est_effective_samples_ignoring_walker_dependence": (2*steps*walkers/max_tau).tolist(),
        "split_ensemble_mean_rhat": split_rhat(chains).tolist(),
        "min_steps_over_tau": float(steps/max(max_tau)),
        "max_sn_delta_chi2": float(max_delta), "max_growth_delta_chi2": float(max_growth_delta),
        "euclid_inputs": {"z": z_forecast.tolist(), "rows": ["D_M_Mpc", "H_km_s_Mpc", "f_sigma8", "w"],
                          "percentiles_2_5_50_97_5": np.percentile(predictions, [2.5, 50, 97.5], axis=0).tolist()},
    }


def run(output, progress, warm=600, steps=3200):
    bao_sets = {"DR2": data.load_desi_dr2_bao(), "DR1": data.load_desi_dr1_bao()}
    rsd = data.load_sdss_dr12_fs8()
    spectra = data.load_planck_pr3_spectra()
    files = data.load_manifest()["files"]
    for key in files:
        data.verified_path(key)
    groups = {}
    results = {
        "manifest_files_verified": len(files),
        "planck": {k: {"bins": len(a), "diagonal_fiducial_chi2":
                      float(np.sum(((a[:, 1]-a[:, 4])/(.5*(a[:, 2]+a[:, 3])))**2))}
                   for k, a in spectra.items()},
        "groups": groups,
    }
    index = 0
    for sn_name in ("DES-SN5YR", "Pantheon+"):
        sn = Supernovae(sn_name)
        for release, bao in bao_sets.items():
            fits = groups[f"{release} {sn_name}"] = {}
            for model in MODELS:
                key = f"{release}_{sn_name.replace('+', 'Plus')}_{model}"
                like = Likelihood(bao, rsd, sn, model)
                fits[model] = fit(like, model, 20261460+4*index, output, key, warm, steps)
                index += 1
                progress(index, fits[model]["chi2"], key)
            for model, result in fits.items():
                result["delta_vs"] = {ref: {m: result[m]-fits[ref][m] for m in ("chi2", "aic", "bic")}
                                      for ref in ("LambdaCDM", "CPL")}
                # Correlation-blind 9x9 diagnostic at the same fit. Main results use 3x3 fσ8.
                full = Likelihood(bao, rsd, sn, model, full_shape=True)
                v = np.array(list(result["best_fit"].values()))
                result["sdss_9x9_at_primary_fit"] = full.components(v)["sdss"]
                if model == "thawing":
                    om, h0, ob, _, amp = v
                    zstar, _, _ = early_distances(h0/100, om, ob)
                    result["Omega_DE_at_recombination"] = float(
                        expansion(1/(1+zstar), om, RADIATION/(h0/100)**2, 2, amp, 0.)[3])
            (output/"cosmology_results.json").write_text(json.dumps(results, indent=2, allow_nan=False)+"\n")
    return results
