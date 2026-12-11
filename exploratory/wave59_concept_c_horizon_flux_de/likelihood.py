"""Profiled SN, BAO, Wave 58 CMB compression, and marginal RSD."""
from functools import lru_cache
import json
import math
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.linalg import cholesky, solve_triangular
from scipy.optimize import least_squares

from background import Background, C, CONCEPTS
from calibration import calibration_values, supernova
from perturbations import late_growth
from verdict import MODELS, MODES, SAMPLES

ROOT = Path(__file__).resolve().parent
XLATE = np.linspace(0, np.log(4), 384)


@lru_cache
def data():
    bao = json.loads((ROOT/"inputs/likelihood.json").read_text())
    z, y = np.array(bao["data"]).T
    rsd = json.loads((ROOT/"inputs/rsd.json").read_text())
    zr, yr, err = np.array([row[1:4] for row in rsd["measurements"]]).T
    cov = np.diag(err**2)
    idx = np.ix_(rsd["boss_block_rows_zero_indexed"], rsd["boss_block_rows_zero_indexed"])
    cov[idx] = rsd["boss_block"]
    return z, y, np.asarray(bao["labels"]), cholesky(bao["cov"], lower=True), zr, yr, cov


class Likelihood:
    def __init__(self, sample, mode, rsd_mask=None):
        self.z, self.y, self.labels, self.bao_l, zr, yr, cov = data()
        self.zsn, self.hel, self.mag, self.sn_l, self.one = supernova(sample)
        self.joint = mode == "joint"
        keep = np.ones(len(zr), dtype=bool) if rsd_mask is None else np.asarray(rsd_mask)
        self.zr, self.yr = zr[keep], yr[keep]
        self.rsd_l = cholesky(cov[np.ix_(keep,keep)], lower=True)
        self.n = len(self.z)+len(self.zsn)+(3+len(self.zr) if self.joint else 0)

    def evaluate(self, bg, p, fine=False):
        if bg.early_matter <= bg.ob or bg.v0 <= 0:
            raise ValueError("nonpositive early CDM or vacuum")
        if self.joint:
            rd, cmb = calibration_values(bg.h2, bg.early_matter, bg.ob)
            vt, _ = late_growth(bg, self.zr, initial_a=.012 if fine else .02)
            rsd = solve_triangular(self.rsd_l, p["sigma8"]*vt-self.yr, lower=True)
        else:
            rd = p["rd"]
        grid = np.linspace(0, np.log(4), 1024) if fine else XLATE
        dist = CubicSpline(grid, (C/100)*np.exp(grid)/np.sqrt(
            bg.h2(np.expm1(grid)))).antiderivative()
        dm = dist(np.log1p(self.z))
        dh = (C/100)/np.sqrt(bg.h2(self.z))
        pred = np.where(self.labels == "DV_over_rs", np.cbrt(self.z*dm**2*dh),
                        np.where(self.labels == "DM_over_rs", dm, dh))/rd
        bao = solve_triangular(self.bao_l, pred-self.y, lower=True)
        mag = 5*np.log10((1+self.hel)*dist(np.log1p(self.zsn)))
        sn = solve_triangular(self.sn_l, self.mag-mag, lower=True, check_finite=False)
        parts = {"bao": bao, "sn": sn-self.one*(self.one@sn)}
        if self.joint:
            parts.update(cmb=cmb, rsd=rsd)
        return rd, parts

    def fit(self, model, prior_start=None, zero=False):
        bounds = {"omega_c": (.055,.25), "h": (.58,.79)}
        start = {"omega_c": .12, "h": .68}
        if self.joint:
            bounds.update(omega_b=(.020,.025), sigma8=(.4,1.3))
            start.update(omega_b=.02223, sigma8=.8)
        else:
            bounds["rd"] = (125.,175.)
            start["rd"] = 147.
        if model == "CPL":
            bounds.update(w0=(-2.,.3), wa=(-3.,1.4))
            start.update(w0=-.85, wa=-.35)
        if prior_start is not None:
            start.update({k: prior_start[k] for k in start if k in prior_start})
        trial_list = []

        def trial(box, guess, fixed_h=None):
            names = list(box)
            lo, hi = np.array(list(box.values())).T

            def unpack(x):
                p = dict(zip(names, x, strict=True))
                if fixed_h is not None:
                    p["h"] = fixed_h
                return p

            def residual(x):
                p = unpack(x)
                try:
                    _, parts = self.evaluate(Background(model, p), p)
                    return np.concatenate(list(parts.values()))
                except ValueError:
                    return np.full(self.n, 1e5)

            fit = least_squares(residual, np.clip([guess[k] for k in names], lo, hi),
                                bounds=(lo,hi), ftol=8e-10 if self.joint else 2e-8, xtol=8e-10, gtol=8e-9,
                                diff_step=2e-5, x_scale="jac", max_nfev=550)
            p = unpack(fit.x)
            rd, parts = self.evaluate(Background(model,p),p)
            pieces = {key: float(x@x) for key,x in parts.items()}
            score = sum(pieces.values())
            trial_list.append((score, p, pieces, fit.success, rd, str(fit.message), int(fit.nfev)))

        def profile(box, guess):
            trial(box, guess)
            if not self.joint:
                best = trial_list[-1][1]
                free = {name: limits for name,limits in box.items() if name != "h"}
                for h in box["h"]:
                    endpoint = dict(best, rd=best["rd"]*best["h"]/h,
                                    omega_c=(best["omega_c"]+.02223)*(h/best["h"])**2-.02223)
                    trial(free, endpoint, fixed_h=h)

        if model in CONCEPTS and not zero:
            for sign in (-1,1):
                low, high = sorted((sign*.0001, sign*.5))
                profile(dict(bounds, beta=(low,high)), dict(start, beta=sign*.07))
        else:
            profile(bounds,start)
            if model == "CPL":
                profile(bounds, dict(start,w0=-1.05,wa=.14))
        score,p,parts,success,rd,message,nfev = min(trial_list, key=lambda t: t[0])
        k = len(p)+1
        pure = dict(chi2=score,aic=score+2*k,bic=score+k*math.log(self.n),n=self.n,k=k,
                    parameters={key:float(x) for key,x in p.items()},converged=bool(success),
                    components=parts)
        bg = Background(model,p,precise=True)
        rd_precise, pieces = self.evaluate(bg,p,fine=True)
        extra = dict(rd=float(rd),rd_precision_shift=float(rd_precise-rd),
                     chi2_precision_shift=float(sum(x@x for x in pieces.values())-score),
                     message=message,nfev=nfev,trial_chi2=[x[0] for x in trial_list],
                     early_matter=float(bg.early_matter))
        return pure, extra


def fit_panel():
    panel, details = {}, {}
    for sample in SAMPLES:
        panel[sample], details[sample] = {}, {}
        for mode in MODES:
            likelihood = Likelihood(sample,mode)
            rows, extra = {}, {}
            for model in MODELS:
                init = rows["LCDM"]["parameters"] if rows else None
                rows[model], extra[model] = likelihood.fit(model, init)
            panel[sample][mode], details[sample][mode] = rows, extra
    return panel, details
