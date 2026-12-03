"""Matched Gate 6 likelihood, constant-rate freezing, and independent ensembles."""

import argparse
from pathlib import Path

import emcee
from emcee.autocorr import integrated_time
from emcee.moves import MHMove, StretchMove
from numba import njit
import numpy as np
from scipy.fft import dct
from scipy.linalg.lapack import dpotrf, dtrtrs
from scipy.optimize import minimize
from scipy.special import logsumexp, ndtri, roots_legendre
from scipy.stats import multivariate_t, qmc, rankdata

from common import GATE0, GATE56, HERE, digest, dump, load_sources, prior_json, repo

MODELS = {"LambdaCDM": 0, "CPL": 1, "thawing": 2, "freezing": 3, "CPL_nonphantom": 4}
EXTRA = [[], [(-2., -.35), (-3., 1.5)], [(0., 1.)],
         [(0., .5), (.5, 8.)], [(-2., -.35), (-3., 1.5)]]
NAMES = [[], ["w0", "wa"], ["A"], ["excess_fraction_today", "Gamma_over_Hinf"], ["w0", "wa"]]
BASE = [(0.18, 0.48), (52., 84.), (0.020, 0.025), (0.4, 1.3)]
RADIATION = 2.469e-5 * (1 + 0.2271073 * 3.044)
C = 299792.458
U, V = roots_legendre(48)
U, V = (U+1)/2, V/2
GX = np.linspace(0., np.log(100.), 193)
DX = GX[1]
ZF = np.array([.9, 1.1, 1.3, 1.5, 1.7])
SPACING = 1/32
SIZE = 257


@njit
def freezing_rhs(x, log_ratio, matter, rad, f, gamma):
    de = 1-matter-rad
    total = matter*np.exp(3*x)+rad*np.exp(4*x)+de*(1-f+f*np.exp(log_ratio))
    return gamma / np.sqrt(total)


@njit
def freezing_table(matter, rad, f, gamma):
    table = np.zeros(2*SIZE)
    for i in range(SIZE-1):
        x, y = i*SPACING, table[i]
        k1 = freezing_rhs(x,y,matter,rad,f,gamma)
        table[SIZE+i] = SPACING*k1
        k2 = freezing_rhs(x+SPACING/2,y+SPACING*k1/2,matter,rad,f,gamma)
        k3 = freezing_rhs(x+SPACING/2,y+SPACING*k2/2,matter,rad,f,gamma)
        k4 = freezing_rhs(x+SPACING,y+SPACING*k3,matter,rad,f,gamma)
        table[i+1] = y+(SPACING/6)*(k1+2*k2+2*k3+k4)
    table[-1] = SPACING*freezing_rhs((SIZE-1)*SPACING,table[SIZE-1],matter,rad,f,gamma)
    return table


@njit
def bg(x, matter, rad, model, p, q, gamma, table):
    a = np.exp(-x)
    dm = matter*np.exp(3*x)
    dr = rad*np.exp(4*x)
    w, rho = -1., 1.
    if model == 1 or model == 4:
        w = p+q*(1-a)
        rho = np.exp(3*((1+p+q)*x-q*(1-a)))
    elif model == 2:
        t = rad/matter
        w += p*(1+t)*a**4/(a+t)
        diff = (1-a**3)/3-t*(1-a*a)/2+t*t*(1-a)-t**3*(np.log1p(1/t)-np.log1p(a/t))
        rho = np.exp(3*p*(1+t)*diff)
    elif model == 3:
        i = min(int(x/SPACING), SIZE-2)
        u = x/SPACING-i
        y0, y1 = table[i], table[i+1]
        d0 = table[SIZE+i]
        d1 = table[SIZE+i+1]
        log_ratio = (1+2*u)*(1-u)**2*y0 + u*(1-u)**2*d0 + u*u*(3-2*u)*y1 + u*u*(u-1)*d1
        excess = p*np.exp(log_ratio)
        rho = 1-p+excess
        w += gamma*excess/(3*rho*np.sqrt(dm+dr+(1-matter-rad)*rho))
    de = (1-matter-rad)*rho
    total = dm+dr+de
    return total, (dr/3+w*de)/total, dm/total, de/total


@njit
def distance(x, args):
    value = 0.
    for i in range(len(U)):
        node = x*U[i]
        value += V[i]*np.exp(node)/np.sqrt(bg(node,*args)[0])
    return x*value


@njit
def growth(z, args):
    matter, rad = args[:2]
    d, v = .01+(2/3)*(rad/matter), .01
    ds, vs = np.empty(len(GX)), np.empty(len(GX))
    ds[-1], vs[-1] = d, v
    _, w, m, _ = bg(GX[-1], *args)
    for i in range(len(GX)-2, -1, -1):
        _, wh, mh, _ = bg(GX[i]+DX/2,*args)
        _, w1, m1, _ = bg(GX[i],*args)
        s, sh, s1 = .5-1.5*w, .5-1.5*wh, .5-1.5*w1
        k0 = 1.5*m*d-s*v
        h0 = v+DX*k0/2
        k1 = 1.5*mh*(d+DX*v/2)-sh*h0
        h1 = v+DX*k1/2
        k2 = 1.5*mh*(d+DX*h0/2)-sh*h1
        h2 = v+DX*k2
        k3 = 1.5*m1*(d+DX*h1)-s1*h2
        d += DX*(v+2*h0+2*h1+h2)/6
        v += DX*(k0+2*k1+2*k2+k3)/6
        ds[i], vs[i] = d, v
        w, m = w1, m1
    out = np.empty(len(z))
    for j in range(len(z)):
        x = np.log1p(z[j])
        i = min(int(x/DX), len(GX)-2)
        u = (GX[i+1]-x)/DX
        out[j] = ((6*u*u-6*u)*(ds[i+1]-ds[i])/DX
                  +(3*u*u-4*u+1)*vs[i+1]+(3*u*u-2*u)*vs[i])/ds[0]
    return out


@njit
def background_args(theta, model):
    matter, h0 = theta[:2]
    rad = RADIATION/(h0/100)**2
    p = theta[4] if len(theta)>4 else 0.
    q = theta[5] if len(theta)>5 else 0.
    gamma = q*np.sqrt((1-matter-rad)*(1-p)) if model == 3 else 0.
    table = freezing_table(matter,rad,p,gamma) if model == 3 else np.empty(0)
    return matter, rad, model, p, q, gamma, table


@njit
def early(h, matter, baryon):
    nu = .06/93.14
    cb = matter*h*h-nu
    g1 = .0783*baryon**(-.238)/(1+39.5*baryon**.763)
    g2 = .560/(1+21.1*baryon**1.81)
    zs = 1048*(1+.00124*baryon**(-.738))*(1+g1*cb**g2)-1.93
    upper = np.sqrt(1/(1+zs))
    u = upper*U
    rb = 31500*baryon*(2.7/2.7255)**4
    rs = (C/100)*upper*np.dot(V, 2*u/np.sqrt(3*(1+rb*u*u)*(cb*u*u+RADIATION)))
    rd = 55.154*np.exp(-72.3*(nu+.0006)**2)/(cb**.25351*baryon**.12807)
    return zs, rs, rd


@njit
def allowed_background(theta,model,args):
    if model == 4 and (theta[4] < -1 or theta[4]+theta[5] < -1):
        return False
    matter, rad, _, p, _, gamma, _ = args
    if model == 3 and gamma*(1-p) < 1.5*matter+2*rad+gamma*(1-matter-rad)*p/2:
        # Local freezing condition at a=1, including radiation.
        return False
    zs = early(theta[1]/100, matter, theta[2])[0]
    return bg(np.log1p(zs), *args)[3] <= .001


@njit
def allowed(theta, model):
    return allowed_background(theta,model,background_args(theta,model))


@njit
def predictions(theta, model, z):
    args = background_args(theta, model)
    rd = early(theta[1]/100,theta[0],theta[2])[2]
    x = np.log1p(z)
    scale = C/(theta[1]*rd)
    dm = np.array([scale*distance(node,args) for node in x])
    dh = np.array([scale/np.sqrt(bg(node,*args)[0]) for node in x])
    return dm, dh, theta[3]*growth(z,args)


@njit
def components(theta, model, bao_x, bao_tag, bao_mean, bao_inv, rsd_z, rsd_mean,
               rsd_inv, sn_x, sn_transform, sn_gram, sn_cross, sn_constant,
               cmb_mean, cmb_inv, args=None):
    matter,h0,baryon,sigma = theta[:4]
    if args is None:
        args = background_args(theta,model)
    zstar, rs, rd = early(h0/100,matter,baryon)
    xstar = np.log1p(zstar)
    scale = C/h0
    ds = distance(xstar,args)
    d_cmb = np.array([np.sqrt(matter)*ds, np.pi*scale*ds/rs, baryon])-cmb_mean
    d_bao = np.empty(len(bao_x))
    for i in range(len(bao_x)):
        x = bao_x[i]
        dh = scale/np.sqrt(bg(x,*args)[0])
        dm = scale*distance(x,args)
        v = dm if bao_tag[i]==0 else dh if bao_tag[i]==1 else np.cbrt(np.expm1(x)*dm*dm*dh)
        d_bao[i] = v/rd-bao_mean[i]
    d_rsd = sigma*growth(rsd_z,args)-rsd_mean
    values = np.array([5*np.log10(distance(x,args)/np.expm1(x)) for x in sn_x])
    c = sn_transform@values
    return np.array([d_bao@bao_inv@d_bao,d_rsd@rsd_inv@d_rsd,
        sn_constant-2*sn_cross@c+c@sn_gram@c,d_cmb@cmb_inv@d_cmb])


@njit
def prior_flags(unit, low, span, model):
    return np.array([allowed(low+span*row,model) for row in unit])


@njit
def batch(unit, low, span, model, data):
    out = np.full((len(unit),4),np.inf)
    for i in range(len(unit)):
        if np.all(unit[i]>=0) and np.all(unit[i]<=1):
            p = low+span*unit[i]
            if model==3:
                args = background_args(p,model)
                if allowed_background(p,model,args):
                    out[i] = components(p,model,*data,args)
            elif allowed(p,model):
                out[i] = components(p,model,*data)
    return out


def likelihood_data(base, bao, rsd, sn):
    mask = np.asarray(rsd["tags"]) == "f_sigma8"
    tag_map = {"DM_over_rs":0,"DH_over_rs":1,"DV_over_rs":2}
    tf = dct(np.eye(len(sn.nodes)),type=2,axis=0)/len(sn.nodes)
    tf[0] /= 2
    return (np.log1p(bao["z"]), np.array([tag_map[x] for x in bao["quantities"]]),
            bao["mean"], np.linalg.inv(bao["cov"]), rsd["z"][mask], rsd["mean"][mask],
            np.linalg.inv(rsd["cov"][np.ix_(mask,mask)]),np.log1p(sn.nodes),tf,
            np.ascontiguousarray(sn.gram),sn.cross,sn.constant,base.PLANCK_MEAN,base.PLANCK_INV)


def supernovae(base,name):
    """Use explicit LAPACK routines for the pinned loader's real covariances."""
    def cholesky(a,lower):
        value,info = dpotrf(a,lower=lower)
        if info:
            raise ArithmeticError(f"Supernova Cholesky failed with LAPACK code {info}")
        return value
    def solve(a,b,lower,check_finite):
        value,info = dtrtrs(a,b,lower=lower)
        if info:
            raise ArithmeticError(f"Supernova triangular solve failed with LAPACK code {info}")
        return value
    base.cholesky = cholesky
    base.solve_triangular = solve
    return base.Supernovae(name)


def rhat(values):
    halves = np.asarray([piece for row in values for piece in np.split(row,2)])
    def transformed(x):
        ranks = rankdata(x.ravel()).reshape(x.shape)
        z = ndtri((ranks-.375)/(ranks.size+.25))
        n = z.shape[1]
        within = z.var(axis=1,ddof=1).mean(axis=0)
        between = n*z.mean(axis=1).var(axis=0,ddof=1)
        return np.sqrt((n-1)/n+between/(n*within))
    return np.maximum(transformed(halves),transformed(np.abs(halves-np.median(halves,axis=(0,1)))))


def diagnostic(chains):
    # Ensemble averages preserve within-ensemble walker dependence.
    values = np.asarray(chains).mean(axis=2)
    ranked = [rhat(values[:,:,j]) for j in range(values.shape[-1])]
    tau = np.asarray([np.maximum(integrated_time(c,quiet=True),
                                 integrated_time(c.mean(axis=1),has_walkers=False,quiet=True))
                      for c in chains])
    lengths = len(chains[0])/tau
    return {"rank_folded_split_rhat": np.asarray(ranked).tolist(), "tau_per_ensemble":tau.tolist(),
            "steps_over_tau_per_ensemble":lengths.tolist(),
            "min_steps_over_tau_per_ensemble":lengths.min(axis=1).tolist(),
            "rhat_max":float(max(ranked)), "min_steps_over_tau":float(lengths.min()),
            "converged":bool(max(ranked)<=1.02 and lengths.min()>=50)}


def proposals(center, cov, rng):
    chol = np.linalg.cholesky(cov)
    def draw(current, random):
        n, k = current.shape
        proposed = center + (random.normal(size=(n,k)) @ chol.T)/np.sqrt(random.chisquare(6,size=(n,1))/6)
        return proposed, multivariate_t.logpdf(current,center,cov,df=6)-multivariate_t.logpdf(proposed,center,cov,df=6)
    return draw


def bridge(posterior, proposal, log_prob, center, cov, prior_mass, proposal_logpdf=None):
    if proposal_logpdf is None:
        proposal_logpdf = lambda x:multivariate_t.logpdf(x,center,cov,df=6)
    lp = log_prob(posterior)
    lq = proposal_logpdf(posterior)
    gp = log_prob(proposal)
    gq = proposal_logpdf(proposal)
    a, b = gp-gq, lp-lq
    s = len(b)/(len(a)+len(b))
    value = np.median(b)
    for _ in range(100):
        d1 = np.logaddexp(np.log(s)+a,np.log1p(-s)+value)
        d2 = np.logaddexp(np.log(s)+b,np.log1p(-s)+value)
        new = (logsumexp(a-d1)-np.log(len(a))) - (logsumexp(-d2)-np.log(len(b)))
        if abs(new-value)<1e-10:
            return float(new-np.log(prior_mass))
        value = new
    raise RuntimeError("Bridge iteration failed to converge")


def freezing_coordinates(unit, inverse=False):
    z = np.array(unit,copy=True)
    if inverse:
        rate = .5*16**z[...,5]
        z[...,4] *= 2/rate
        z[...,5] = (rate-.5)/7.5
    else:
        rate = .5+7.5*z[...,5]
        z[...,4] *= rate/2
        z[...,5] = np.log(rate/.5)/np.log(16)
    return z


class Mixture:
    def __init__(self, pilot):
        lo,hi = np.quantile(pilot[:,5],[1/3,2/3])
        groups = [pilot,*np.split(pilot[pilot[:,5].argsort()],
                                  [np.sum(pilot[:,5]<lo),np.sum(pilot[:,5]<hi)])]
        self.centers = [p.mean(axis=0) for p in groups]
        self.covariances = [np.cov(p,rowvar=False)*1.45+np.eye(p.shape[1])*1e-7 for p in groups]
        self.weights = [.22,.26,.26,.26]

    def logpdf(self,points):
        return logsumexp([np.log(w)+multivariate_t.logpdf(points,m,c,df=5) for w,m,c in
                          zip(self.weights,self.centers,self.covariances)],axis=0)

    def rvs(self,n,random):
        k = random.choice(len(self.weights),size=n,p=self.weights)
        draws = np.empty((n,len(self.centers[0])))
        for index,(m,c) in enumerate(zip(self.centers,self.covariances)):
            mask = k==index
            if mask.any():
                draws[mask] = multivariate_t.rvs(m,c,df=5,size=int(mask.sum()),random_state=random)
        return draws

    def move(self,current,random):
        candidate = self.rvs(len(current),random)
        return candidate,self.logpdf(current)-self.logpdf(candidate)


def fit(base, numbers, model_name, baseline, seed, steps):
    model = MODELS[model_name]
    bounds = np.asarray(BASE+EXTRA[model])
    low, span = bounds[:,0], np.diff(bounds,axis=1)[:,0]
    dim = len(low)
    rng = np.random.default_rng(seed)
    def convert(samples):
        return freezing_coordinates(samples,inverse=True) if model==3 else samples
    def chis(theta):
        return batch(np.atleast_2d(convert(theta)),low,span,model,numbers)
    def log_prob(theta):
        return -.5*chis(theta).sum(axis=1)
    def cost(unit):
        p = low+span*unit
        return components(p,model,*numbers).sum()
    x0 = (baseline-low)/span
    constraints = [{"type":"ineq","fun":lambda u: np.array([
        .001-bg(np.log1p(early((low+span*u)[1]/100,(low+span*u)[0],(low+span*u)[2])[0]),
                 *background_args(low+span*u,model))[3]])*1000}]
    if model == 4:
        constraints.append({"type":"ineq","fun":lambda u: np.array([
            1+(low+span*u)[4],1+(low+span*u)[4]+(low+span*u)[5]])})
    if model == 3:
        def freezing_constraint(u):
            om, rad, _, f, _, g, _ = background_args(low+span*u,model)
            return g*(1-f)-1.5*om-2*rad-g*(1-om-rad)*f/2
        constraints.append({"type":"ineq","fun":freezing_constraint})
    starts = [x0]
    if model == 3:
        starts += [np.r_[x0[:4],0.01,(rate-.5)/7.5] for rate in (1.,3.,7.)]
    options = {"ftol":1e-10,"maxiter":250}
    candidates = [minimize(cost,x,bounds=[(0.,1.)]*dim,constraints=constraints,
                           method="SLSQP",options=options) for x in starts]
    feasible = [r for r in candidates if all(np.min(c["fun"](r.x))>-1e-8 for c in constraints)]
    best = min(feasible,key=lambda r:r.fun)
    accepted = []
    while len(accepted)<20:
        point = np.clip(best.x+rng.normal(0,.02,(64,dim)),0,1)
        shaped = freezing_coordinates(point) if model==3 else point
        accepted.extend(shaped[np.isfinite(log_prob(shaped))])
    state = np.array(accepted[:20])
    pilot = emcee.EnsembleSampler(20,dim,log_prob,vectorize=True)
    pilot.random_state = np.random.RandomState(seed).get_state()
    pilot.run_mcmc(state,3500 if model==3 else 1900,skip_initial_state_check=True)
    p = pilot.get_chain(discard=800 if model==3 else 500,flat=True)
    center, cov = p.mean(axis=0), np.cov(p,rowvar=False)*1.65+np.eye(dim)*1e-8
    mixture = Mixture(p) if model==3 else None
    independent = mixture.move if mixture is not None else proposals(center,cov,rng)
    samplers = []
    for i in range(4):
        sam = emcee.EnsembleSampler(20,dim,log_prob,vectorize=True,moves=[
            (StretchMove(),.25),(MHMove(independent),.75)])
        sam.random_state = np.random.RandomState(seed+i+1).get_state()
        warm = sam.run_mcmc(p[rng.choice(len(p),20,replace=False)],700)
        sam.reset()
        sam.run_mcmc(warm,steps)
        samplers.append(sam)
    while True:
        chains = [sam.get_chain() for sam in samplers]
        log_values = [sam.get_log_prob() for sam in samplers]
        fractions = [float(sam.acceptance_fraction.mean()) for sam in samplers]
        if model!=3:
            break
        checks = [diagnostic([convert(c) for c in chains]),diagnostic(chains),
                  diagnostic([c[:,:,None] for c in log_values])]
        print("Freezing convergence after",len(chains[0]),"steps:",
              [(x["rhat_max"],x["min_steps_over_tau"]) for x in checks],flush=True)
        if all(x["converged"] for x in checks) or len(chains[0])>=4*steps:
            break
        for sam in samplers:
            sam.run_mcmc(None,steps)
    diagnostics = diagnostic(chains)
    diagnostics["acceptance_per_ensemble"] = fractions
    diagnostics["log_likelihood"] = diagnostic([c[:,:,None] for c in log_values])
    diagnostics["converged"] &= diagnostics["log_likelihood"]["converged"]
    draws = np.concatenate([c[::16].reshape(-1,dim) for c in chains])
    prior_masses = [float(prior_flags(qmc.Sobol(dim,scramble=True,seed=seed+100+i).random_base2(15),
                                     low,span,model).mean()) for i in range(4)]
    evidence = []
    for i,c in enumerate(chains):
        if mixture is None:
            proposal = multivariate_t.rvs(center,cov,df=6,size=6144,random_state=rng)
            evidence.append(bridge(c[::12].reshape(-1,dim),proposal,log_prob,center,cov,prior_masses[i]))
        else:
            proposal = mixture.rvs(8192,rng)
            support = prior_masses[i]/(2*np.log(16)/7.5)
            evidence.append(bridge(c[::12].reshape(-1,dim),proposal,log_prob,center,cov,
                                   support,mixture.logpdf))
    ll = -.5*chis(draws)
    lppd = logsumexp(ll,axis=0)-np.log(len(ll))
    waic = -2*np.sum(lppd-np.var(ll,axis=0,ddof=1))
    names = base.NAMES + NAMES[model]
    phys = low+span*convert(draws)
    best_phys = low+span*best.x
    result = {"chi2_profile":float(best.fun),"optimizer_status":str(best.message),
              "best_fit":dict(zip(names,best_phys)),"parameters":names,
              "posterior_quantiles":dict(zip(names,np.quantile(phys,[.025,.5,.975],axis=0).T.tolist())),
              "steps":len(chains[0]),"prior_bounds":bounds.tolist(),"prior_feasible_fraction":prior_masses,
              "diagnostics":diagnostics,"log_evidence_relative_normalization":float(np.mean(evidence)),
              "log_evidence_per_ensemble":evidence,"waic_four_correlated_blocks":float(waic),
              "waic_block_p_eff":np.var(ll,axis=0,ddof=1).tolist()}
    if model==3:
        dm = diagnostic([convert(c) for c in chains])
        dm["coordinate_system"] = "Physical f0, rate (unit transformed)"
        dm["acceptance_per_ensemble"] = fractions
        dm["log_likelihood"] = diagnostics["log_likelihood"]
        dm["proposal_coordinates"] = diagnostics
        dm["converged"] &= diagnostics["converged"]
        result["diagnostics"] = diagnostics = dm
    if model == 1:
        w0,wa = phys[:,4],phys[:,5]
        result["phantom"] = {
            "crossing_between_z0_and_z2_5":float(np.mean((w0+1)*(w0+1+wa*2.5/3.5)<0)),
            "any_phantom_between_z0_and_z2_5":float(np.mean(np.minimum(w0,w0+wa*2.5/3.5)<-1)),
            "any_phantom_for_z_ge_0":float(np.mean(np.minimum(w0,w0+wa)<-1)),
            "posterior_P_w_below_minus_one_by_z":dict((str(z),float(np.mean(w0+wa*z/(1+z)<-1)))
                                                         for z in [.25,.5,.75,1.,1.5,2.,2.5]),
        }
    predicted = np.asarray([predictions(x,model,ZF) for x in phys[::3]]).reshape(-1,3*len(ZF))
    forecast = {"draws":len(predicted),"mean":predicted.mean(axis=0).tolist(),
                "covariance":np.cov(predicted,rowvar=False).tolist(),
                "percentiles_2_5_50_97_5":np.percentile(predicted,[2.5,50,97.5],axis=0).tolist(),
                "convergence_gate_passed":diagnostics["converged"]}
    return result, forecast


def summarize(group):
    for result in group.values():
        for anchor in ("LambdaCDM","CPL"):
            result["delta_vs_"+anchor] = {k:result[k]-group[anchor][k] for k in
                ("chi2","aic","bic","log_evidence_relative_normalization","waic_four_correlated_blocks")}
    cpl = group["CPL"]
    cpl["phantom"]["nested_delta_chi2"] = group["CPL_nonphantom"]["chi2"]-cpl["chi2"]
    cpl["phantom"]["log_BF_unrestricted_vs_nonphantom"] = (
        cpl["log_evidence_relative_normalization"]-group["CPL_nonphantom"]["log_evidence_relative_normalization"])


def forecast_comparisons(forecasts):
    cases = forecasts["likelihood_cases"]
    contrasts = {}
    for case in ("DR2 DES-SN5YR","DR2 Pantheon+"):
        if case+" LambdaCDM" not in cases:
            continue
        anchor = np.asarray(cases[case+" LambdaCDM"]["mean"])
        contrasts[case] = {
            model:(np.asarray(cases[case+" "+model]["mean"])-anchor).tolist()
            for model in MODELS if case+" "+model in cases and model!="LambdaCDM"}
    forecasts["mean_shifts_from_LambdaCDM"] = contrasts
    forecasts["validation_rule"] = (
        "Test all frozen vectors on the same Euclid redshift/observable ordering "
        "with the released covariance and the survey's cross-covariance to fitted inputs where applicable.")


def run(root, out, steps, only_sn=None, only_model=None):
    files = {GATE0:["dataset_loaders.py","datasets_manifest.json"],GATE56:["cosmology.py"]}
    with load_sources(root,files,["dataset_loaders","cosmology"]) as (data,base):
        manifest = data.load_manifest()["files"]
        if len(manifest)!=27:
            raise ValueError("Unexpected manifest size")
        for key in manifest:
            data.verified_path(key)
        bao, rsd = data.load_desi_dr2_bao(), data.load_sdss_dr12_fs8()
        previous = prior_json(root,GATE56,"cosmology_results.json")["groups"]
        results = {"manifest_count":len(manifest),"manifest_sha256":digest(data.MANIFEST_PATH),
                   "loader_sha256":digest(Path(data.__file__)),
                   "likelihood":"DESI DR2 BAO, SDSS DR12 f_sigma8 marginal, chosen SN and Gate 6 compressed CMB",
                   "interaction":"Unfitted. The NEC inequality leaves Q(a), perturbations and priors undetermined.",
                   "groups":{}}
        forecasts = {"z":ZF.tolist(),"layout":["D_M_over_rd","D_H_over_rd","f_sigma8"],
                     "order":"observable-major, redshift-minor",
                     "scope":"Same Gate 6 grid; posterior predictive theory only. No held-out Euclid likelihood.",
                     "likelihood_cases":{}}
        for s, name in enumerate(("DES-SN5YR","Pantheon+")):
            if only_sn is not None and only_sn != name:
                continue
            key = "DR2 "+name
            results["groups"][key] = group = {}
            sn = supernovae(base,name)
            data_vector = likelihood_data(base,bao,rsd,sn)
            count = len(sn.z)+len(bao["z"])+len(data_vector[4])+3
            for model, code in MODELS.items():
                if only_model is not None and only_model != model:
                    continue
                anchor = "CPL" if model=="CPL_nonphantom" else "LambdaCDM" if model=="freezing" else model
                start = list(previous[key][anchor]["best_fit"].values())
                if model == "CPL_nonphantom":
                    start[4:] = [-.925,0.]
                if model == "freezing":
                    start += [.01,2.]
                result,forecast = fit(base,data_vector,model,np.asarray(start),20261500+100*s+code,steps)
                dimension = len(start)+1  # profiled SN intercept
                result["n_data"] = count
                result["aic"] = result["chi2_profile"]+2*dimension
                result["bic"] = result["chi2_profile"]+np.log(count)*dimension
                physical = np.array(list(result["best_fit"].values()))
                args = background_args(physical,code)
                sn_exact = sn.chi2(lambda z: np.array([distance(x,args) for x in np.log1p(np.asarray(z))]),exact=True)
                dense = components(physical,code,*data_vector)
                result["dense_SN_chi2_correction"] = float(sn_exact-dense[2])
                result["chi2"] = result["chi2_profile"] + result["dense_SN_chi2_correction"]
                result["aic"] += result["dense_SN_chi2_correction"]
                result["bic"] += result["dense_SN_chi2_correction"]
                group[model] = result
                forecasts["likelihood_cases"][key+" "+model] = forecast
                print(key,model,result["chi2"],result["diagnostics"]["rhat_max"],
                      result["diagnostics"]["min_steps_over_tau"],flush=True)
                dump(out/"cosmology_results.json",results)
                dump(out/"euclid_forecast.json",forecasts)
            if only_model is None:
                summarize(group)
                forecast_comparisons(forecasts)
                dump(out/"cosmology_results.json",results)
                dump(out/"euclid_forecast.json",forecasts)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root",type=Path,default=None)
    parser.add_argument("--out",type=Path,default=HERE)
    parser.add_argument("--steps",type=int,default=4800)
    parser.add_argument("--sn",choices=["DES-SN5YR","Pantheon+"])
    parser.add_argument("--model",choices=MODELS)
    options = parser.parse_args()
    run(options.root or repo(),options.out,options.steps,options.sn,options.model)
