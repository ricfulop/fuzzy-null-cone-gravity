"""Parametric null calibration of the constrained-vs-unrestricted CPL likelihood ratio."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.optimize import minimize
from scipy.stats import beta

import cosmology15 as cos
from common import GATE0,GATE56,HERE,dump,load_sources,repo


def null_means(theta,data):
    matter,h0,baryon,sigma = theta[:4]
    args = cos.background_args(theta,1)
    zstar,rs,rd = cos.early(h0/100,matter,baryon)
    def dist(x):
        return cos.distance(x,args)
    bao_x,tags = data[:2]
    dm = cos.C/h0*np.array([dist(x) for x in bao_x])
    dh = cos.C/h0/np.sqrt([cos.bg(x,*args)[0] for x in bao_x])
    bao = np.choose(tags,[dm,dh,np.cbrt(np.expm1(bao_x)*dm*dm*dh)])/rd
    sdss = sigma*cos.growth(data[4],args)
    mu = np.array([5*np.log10(dist(x)/np.expm1(x)) for x in data[7]])
    sn = data[8]@mu
    dstar = dist(np.log1p(zstar))
    cmb = np.array([np.sqrt(matter)*dstar,np.pi*cos.C*dstar/(h0*rs),baryon])
    return bao,sdss,sn,cmb


def trial(data, nu, seeds, n):
    rng = np.random.default_rng(seeds)
    bounds = np.asarray(cos.BASE+cos.EXTRA[1])
    lo,span = bounds[:,0],bounds[:,1]-bounds[:,0]
    initial = (nu-lo)/span
    bao,sdss,sn,cmb = null_means(nu,data)
    gb = np.linalg.cholesky(np.linalg.inv(data[3]))
    gr = np.linalg.cholesky(np.linalg.inv(data[6]))
    gc = np.linalg.cholesky(np.linalg.inv(data[13]))
    gram = data[9]
    ew,V = eigh(gram)
    if ew[0]<-1e-10*ew[-1]:
        raise ArithmeticError("SN Gram unexpectedly indefinite")
    gsn = V*np.sqrt(np.maximum(ew,0.))
    def cap(u):
        t = lo+span*u
        z = cos.early(t[1]/100,t[0],t[2])[0]
        return 1000*(.001-cos.bg(np.log1p(z),*cos.background_args(t,1))[3])
    def nonphantom(u):
        w0,wa = (lo+span*u)[4:]
        return np.array([1+w0,1+w0+wa])
    early_constraint = {"type":"ineq","fun":cap}
    face = {"type":"ineq","fun":nonphantom}
    losses,failures = [],0
    for _ in range(n):
        q = list(data)
        q[2] = bao+gb@rng.normal(size=len(bao))
        q[5] = sdss+gr@rng.normal(size=len(sdss))
        q[10] = gram@sn+gsn@rng.normal(size=len(sn))
        q[11] = 0.
        q[12] = cmb+gc@rng.normal(size=len(cmb))
        q = tuple(q)
        def objective(u):
            return cos.components(lo+span*u,1,*q).sum()
        opts = {"maxiter":150,"ftol":1e-8}
        box = [(0.,1.)]*6
        con = minimize(objective,initial,bounds=box,constraints=[early_constraint,face],
                       method="SLSQP",options=opts)
        alt = minimize(objective,con.x,bounds=box,constraints=[early_constraint],
                       method="SLSQP",options=opts)
        delta = float(con.fun-alt.fun)
        if (not con.success or not alt.success or delta < -1e-5
                or cap(con.x)<-1e-6 or cap(alt.x)<-1e-6 or min(nonphantom(con.x)) < -1e-7):
            failures += 1
            continue
        losses.append(max(delta,0.))
    return np.asarray(losses),failures


def run(root,out,n=384):
    cfg = json.loads((out/"cosmology_results.json").read_text())
    files = {GATE0:["dataset_loaders.py","datasets_manifest.json"],GATE56:["cosmology.py"]}
    with load_sources(root,files,["dataset_loaders","cosmology"]) as (data,base):
        bao,rsd = data.load_desi_dr2_bao(),data.load_sdss_dr12_fs8()
        results = {}
        for i,(key,group) in enumerate(cfg["groups"].items()):
            name = key.removeprefix("DR2 ")
            try:
                null,alt = group["CPL_nonphantom"],group["CPL"]
            except KeyError:
                continue
            sn = cos.supernovae(base,name)
            numbers = cos.likelihood_data(base,bao,rsd,sn)
            theta = np.array(list(null["best_fit"].values()))
            distribution,failed = trial(numbers,theta,20261570+i,n)
            obs = null["chi2"]-alt["chi2"]
            count = int((distribution>=obs).sum())
            k = len(distribution)
            results[key] = {"observed_delta_chi2":obs,"at_or_above":count,
                            "replicates_completed":k,"optimizer_failures":failed,
                            "p_plus_one":(count+1)/(k+1),
                            "binomial_interval_95":[0 if count==0 else float(beta.ppf(.025,count,k-count+1)),
                                 1 if count==k else float(beta.ppf(.975,count+1,k-count))],
                            "upper_if_all_failed_exceed":(count+failed+1)/(n+1),
                            "null_parameters":null["best_fit"],"reference_distribution":distribution.tolist()}
            print("CPL plug-in null:",key,k,count,failed,flush=True)
        dump(out/"phantom_calibration.json",{"method":"Parametric plug-in bootstrap at the constrained best fit. "
             "The p value conditions on the Gaussian Gate 6 block model and fixed, independent survey cases. "
             "Finite Monte Carlo precision and composite-null plug-in calibration apply.","groups":results})


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root",type=Path)
    parser.add_argument("--out",type=Path,default=HERE)
    parser.add_argument("--replicates",type=int,default=384)
    options = parser.parse_args()
    run(options.root or repo(),options.out,options.replicates)
