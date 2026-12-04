#!/usr/bin/env python3
"""Probe 3: independent re-evaluation of the Wave 14 Gate 6 dark-energy fits.

Own parsers for the SHA-verified Gate 0 cache, own background integrals
(scipy quad / cumulative Simpson on a dense grid instead of 48-node
Gauss-Legendre), own growth ODE (DOP853 from a = 1e-3), analytic SN
intercept marginalisation via Cholesky solves, analytic sigma8 profiling, the
compressed Planck PR3 prior with the values stated in the audited report
(Chen, Huang & Wang 2018, Table I), and the same stated early-universe fitting
formulae (Hu-Sugiyama z*, Aubourg et al. r_d). No audited module is imported.

Usage (each job is one process; about 25 min of CPU in total, run 6 at a time):
  for s in fits nofs8 profile; do python3 p3_cosmology_independent.py list $s; done | \
      xargs -P 6 -L 1 python3 p3_cosmology_independent.py one
  python3 p3_cosmology_independent.py merge      # -> p3_cosmology_results.json
Stages: fits = 12 best fits + chi2 at the audited best fits; nofs8 = 12 fits without SDSS f sigma8 plus an
assumed DESI-BOSS cross-covariance stress; profile = profile likelihood of the thawing amplitude A.
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
import os
import sys
import time
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_simpson, quad, solve_ivp
from scipy.interpolate import CubicSpline
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
OUT = HERE / "p3_cosmology_results.json"
CACHE = Path(os.environ.get("QG_DATA_CACHE", "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/observational_datasets_cache"))
AUDITED_RESULTS = Path(os.environ.get(
    "W15_AUDITED_COSMO_JSON",
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate5-6-ikkt-cosmology-2026-12-02/cosmology_results.json"))

C_KMS = 299792.458
OMEGA_R_H2 = 2.469e-5 * (1 + 0.2271073 * 3.044)     # photons + 3.044 massless-equivalent neutrinos
OMEGA_NU_H2 = 0.06 / 93.14
# Compressed Planck 2018 TT,TE,EE+lowE prior as stated in the audited report (Chen, Huang & Wang 2018, Table I).
PL_MEAN = np.array([1.7502, 301.471, 0.02236])
PL_SIG = np.array([0.0046, 0.090, 0.00015])
PL_CORR = np.array([[1.0, 0.46, -0.66], [0.46, 1.0, -0.33], [-0.66, -0.33, 1.0]])
PL_ICOV = np.linalg.inv(np.outer(PL_SIG, PL_SIG) * PL_CORR)

SHA = {  # Gate 0 manifest digests of the files read here
    "bao/desi_dr2_bao_mean.txt": "9ac154ab583c", "bao/desi_dr2_bao_cov.txt": "252a143274c8",
    "bao/desi_dr1_bao_mean.txt": "dd2873a0b884", "bao/desi_dr1_bao_cov.txt": "bbafa9074b51",
    "bao/sdss_dr12_fs_mean.dat": "16c28eb4cee0", "bao/sdss_dr12_fs_cov.txt": "a7e5d4a757b3",
    "sn/DES-SN5YR_HD.csv": "95ab1e9f5460", "sn/DES-SN5YR_covsys_000.txt": "a9e8deeb2193",
    "sn/Pantheon+SH0ES.dat": "1cb0fc379ef0", "sn/Pantheon+SH0ES_STAT+SYS.cov": "abf806d96648",
}


def checked(rel):
    p = CACHE / rel
    h = hashlib.sha256(p.read_bytes()).hexdigest()
    if not h.startswith(SHA[rel]):
        raise ValueError(f"digest mismatch {rel}")
    return p


# ------------------------------------------------------------------ data
def read_vec(rel):
    z, v, tag = [], [], []
    for line in checked(rel).read_text().splitlines():
        s = line.strip()
        if s and not s.startswith("#"):
            p = s.split(); z.append(float(p[0])); v.append(float(p[1])); tag.append(p[2])
    return np.array(z), np.array(v), np.array(tag)


def bao(release):
    z, v, tag = read_vec(f"bao/desi_{release.lower()}_bao_mean.txt")
    C = np.loadtxt(checked(f"bao/desi_{release.lower()}_bao_cov.txt"))
    return {"z": z, "y": v, "tag": tag, "cov": 0.5 * (C + C.T)}


def sdss():
    z, v, tag = read_vec("bao/sdss_dr12_fs_mean.dat")
    C = np.loadtxt(checked("bao/sdss_dr12_fs_cov.txt"))
    return {"z": z, "y": v, "tag": tag, "cov": 0.5 * (C + C.T)}


def supernovae(name):
    if name == "DES-SN5YR":
        with open(checked("sn/DES-SN5YR_HD.csv"), newline="") as fh:
            rows = list(csv.DictReader(fh))
        zhd = np.array([float(r["zHD"]) for r in rows]); zhel = np.array([float(r["zHEL"]) for r in rows])
        mu = np.array([float(r["MU"]) for r in rows]); err = np.array([float(r["MUERR_FINAL"]) for r in rows])
        raw = checked("sn/DES-SN5YR_covsys_000.txt").read_text().split()
        n = int(raw[0]); cs = np.array(raw[1:], dtype=float).reshape(n, n)
        cov = 0.5 * (cs + cs.T) + np.diag(err ** 2)
        return {"zhd": zhd, "zhel": zhel, "m": mu, "cov": cov}
    lines = checked("sn/Pantheon+SH0ES.dat").read_text().split("\n")
    hdr = lines[0].split(); body = [l.split() for l in lines[1:] if l.strip()]
    col = {k: hdr.index(k) for k in ("zHD", "zHEL", "m_b_corr")}
    zhd = np.array([float(b[col["zHD"]]) for b in body]); zhel = np.array([float(b[col["zHEL"]]) for b in body])
    m = np.array([float(b[col["m_b_corr"]]) for b in body])
    raw = checked("sn/Pantheon+SH0ES_STAT+SYS.cov").read_text().split()
    n = int(raw[0]); C = np.array(raw[1:], dtype=float).reshape(n, n)
    mask = zhd > 0.01
    return {"zhd": zhd[mask], "zhel": zhel[mask], "m": m[mask], "cov": 0.5 * (C + C.T)[np.ix_(mask, mask)]}


# ------------------------------------------------------------------ physics
def F_thaw(a, t):
    return a ** 3 / 3 - t * a * a / 2 + t * t * a - t ** 3 * np.log1p(a / t)


def de_density(a, model, p, om, orad):
    if model == "LambdaCDM":
        return np.ones_like(a)
    if model == "CPL":
        w0, wa = p
        return a ** (-3 * (1 + w0 + wa)) * np.exp(-3 * wa * (1 - a))
    A, = p
    t = orad / om
    return np.exp(3 * A * (1 + t) * (F_thaw(1.0, t) - F_thaw(a, t)))


def de_w(a, model, p, om, orad):
    if model == "LambdaCDM":
        return -np.ones_like(a)
    if model == "CPL":
        return p[0] + p[1] * (1 - a)
    t = orad / om
    return -1 + p[0] * (1 + t) * a ** 4 / (a + t)


def E2(a, om, orad, model, p):
    ode = 1 - om - orad
    return om / a ** 3 + orad / a ** 4 + ode * de_density(a, model, p, om, orad)


class Cosmo:
    def __init__(self, om, h0, ob, model, p):
        self.om, self.h0, self.ob, self.model, self.p = om, h0, ob, model, tuple(p)
        self.h = h0 / 100
        self.orad = OMEGA_R_H2 / self.h ** 2
        self.dh0 = C_KMS / h0
        # dense comoving-distance table in x = ln(1+z) up to z = 2.5
        x = np.linspace(0, math.log(3.5), 3001)
        a = np.exp(-x)
        integrand = np.exp(x) / np.sqrt(E2(a, om, self.orad, model, self.p))
        self.chi = CubicSpline(x, cumulative_simpson(integrand, x=x, initial=0.0))

    def E(self, z):
        return np.sqrt(E2(1 / (1 + np.asarray(z)), self.om, self.orad, self.model, self.p))

    def DM(self, z):
        return self.dh0 * self.chi(np.log1p(np.asarray(z)))

    def DM_quad(self, z):
        f = lambda x: math.exp(x) / math.sqrt(E2(math.exp(-x), self.om, self.orad, self.model, self.p))
        return self.dh0 * quad(f, 0, math.log1p(z), epsabs=0, epsrel=1e-12, limit=400)[0]

    def DH(self, z):
        return self.dh0 / self.E(z)

    def early(self):
        ocb = self.om * self.h ** 2 - OMEGA_NU_H2
        ob = self.ob
        g1 = 0.0783 * ob ** -0.238 / (1 + 39.5 * ob ** 0.763)
        g2 = 0.560 / (1 + 21.1 * ob ** 1.81)
        zs = 1048 * (1 + 0.00124 * ob ** -0.738) * (1 + g1 * ocb ** g2) - 1.93
        Rb = 31500 * ob * (2.7255 / 2.7) ** -4
        f = lambda a: C_KMS / (100 * math.sqrt(3 * (1 + Rb * a)) * math.sqrt(ocb * a + OMEGA_R_H2))
        rs = quad(f, 0, 1 / (1 + zs), epsabs=0, epsrel=1e-12, limit=200)[0]
        rd = 55.154 * math.exp(-72.3 * (OMEGA_NU_H2 + 0.0006) ** 2) / (ocb ** 0.25351 * ob ** 0.12807)
        return zs, rs, rd

    def growth_fD(self, zs):
        """f*D/D0 at redshifts zs; D'' + (2 + dlnH/dlna) D' = 1.5 Om(a) D with Meszaros initial mode at a=1e-3."""
        om, orad, model, p = self.om, self.orad, self.model, self.p
        def rhs(n, y):
            a = math.exp(n)
            e2 = E2(a, om, orad, model, p)
            rm, rr = om / a ** 3, orad / a ** 4
            rd = e2 - rm - rr
            w = de_w(a, model, p, om, orad)
            weff = (rr / 3 + w * rd) / e2
            return [y[1], 1.5 * rm / e2 * y[0] - (0.5 - 1.5 * weff) * y[1]]
        a0 = 1e-3
        y0 = [a0 + (2 / 3) * orad / om, a0]
        sol = solve_ivp(rhs, (math.log(a0), 0.0), y0, method="DOP853", rtol=1e-10, atol=1e-13, dense_output=True)
        D0 = sol.y[0, -1]
        return np.array([sol.sol(-math.log1p(z))[1] for z in zs]) / D0


class Likelihood:
    def __init__(self, release, sn_name, model, use_fs8=True, cross_rho=0.0):
        self.b = bao(release); self.s = sdss(); self.sn = supernovae(sn_name)
        self.model = model; self.use_fs8 = use_fs8
        fsm = self.s["tag"] == "f_sigma8"
        self.fz, self.fy = self.s["z"][fsm], self.s["y"][fsm]
        self.fcov = self.s["cov"][np.ix_(fsm, fsm)]
        # optional joint BAO + f sigma8 covariance with an assumed correlation between overlapping DESI/BOSS bins
        nb = len(self.b["y"])
        J = np.zeros((nb + 3, nb + 3))
        J[:nb, :nb] = self.b["cov"]; J[nb:, nb:] = self.fcov
        if cross_rho:
            for i in range(nb):
                for j in range(3):
                    zb, zf = self.b["z"][i], self.fz[j]
                    if (abs(zb - 0.51) < 1e-6 and abs(zf - 0.51) < 1e-6) or (abs(zb - 0.706) < 1e-6 and abs(zf - 0.61) < 1e-6):
                        if self.b["tag"][i] in ("DM_over_rs", "DH_over_rs"):
                            J[i, nb + j] = J[nb + j, i] = cross_rho * math.sqrt(J[i, i] * J[nb + j, nb + j])
        self.joint = cho_factor(J)
        self.cross_rho = cross_rho
        self.nb = nb
        self.sncho = cho_factor(self.sn["cov"])
        one = np.ones(len(self.sn["m"]))
        self.Cinv1 = cho_solve(self.sncho, one)
        self.oneCone = one @ self.Cinv1
        self.pl = True

    def components(self, theta):
        om, h0, ob = theta[:3]
        p = theta[3:]
        cm = Cosmo(om, h0, ob, self.model, p)
        zs, rs, rd = cm.early()
        # early dark-energy fraction rule used by the audited fits
        a = 1 / (1 + zs)
        e2 = E2(a, om, cm.orad, self.model, cm.p)
        if (1 - om - cm.orad) * de_density(a, self.model, cm.p, om, cm.orad) / e2 > 1e-3:
            return None
        zb = self.b["z"]
        dm, dh = cm.DM(zb), cm.DH(zb)
        pred = np.where(self.b["tag"] == "DM_over_rs", dm / rd,
                        np.where(self.b["tag"] == "DH_over_rs", dh / rd, np.cbrt(zb * dm * dm * dh) / rd))
        rb = self.b["y"] - pred
        # SN with analytic intercept marginalisation
        mu = 5 * np.log10((1 + self.sn["zhel"]) * cm.DM(self.sn["zhd"]))
        r = self.sn["m"] - mu
        Cr = cho_solve(self.sncho, r)
        chi_sn = r @ Cr - (self.Cinv1 @ r) ** 2 / self.oneCone
        # Planck compressed
        dmz = cm.DM_quad(zs)
        d = np.array([math.sqrt(om) * dmz / cm.dh0, math.pi * dmz / rs, ob]) - PL_MEAN
        chi_pl = float(d @ PL_ICOV @ d)
        out = {"sn": float(chi_sn), "planck_compressed": chi_pl}
        if self.use_fs8:
            g = cm.growth_fD(self.fz)
            # profile sigma8 analytically with the joint (optionally cross-correlated) covariance
            nb = self.nb
            def joint_chi(s8):
                v = np.concatenate([rb, self.fy - s8 * g])
                return float(v @ cho_solve(self.joint, v))
            # quadratic in s8: chi(s8) = A - 2 B s8 + Cq s8^2
            c0, c1, c2 = joint_chi(0.0), joint_chi(1.0), joint_chi(2.0)
            Cq = (c2 - 2 * c1 + c0) / 2; B = -(c1 - c0 - Cq) / 2
            s8 = min(max(B / Cq, 0.4), 1.3)
            tot = joint_chi(s8)
            bao_only = float(rb @ np.linalg.solve(self.b["cov"], rb))
            out.update({"bao": bao_only, "sdss": tot - bao_only, "sigma8": s8})
        else:
            out.update({"bao": float(rb @ np.linalg.solve(self.b["cov"], rb)), "sdss": 0.0, "sigma8": None})
        out["chi2"] = out["bao"] + out["sdss"] + out["sn"] + out["planck_compressed"]
        return out

    def chi2(self, theta):
        c = self.components(theta)
        return 1e10 if c is None else c["chi2"]


BOUNDS = {"LambdaCDM": [(0.18, 0.48), (52, 84), (0.020, 0.025)],
          "CPL": [(0.18, 0.48), (52, 84), (0.020, 0.025), (-2.0, -0.35), (-3.0, 1.5)],
          "thawing": [(0.18, 0.48), (52, 84), (0.020, 0.025), (0.0, 1.0)]}
STARTS = {"LambdaCDM": [[0.31, 68.0, 0.02236], [0.29, 69.5, 0.0225]],
          "CPL": [[0.31, 68.0, 0.02236, -1.0, 0.0], [0.32, 66.5, 0.0224, -0.75, -0.8], [0.31, 67.5, 0.0224, -0.85, -0.5]],
          "thawing": [[0.31, 68.0, 0.02236, 0.02], [0.315, 66.8, 0.0225, 0.15], [0.31, 67.4, 0.0225, 0.4]]}


def best_fit(like, model, starts=None, fixed=None):
    bnds = BOUNDS[model]
    lo = np.array([b[0] for b in bnds]); hi = np.array([b[1] for b in bnds])
    free = [i for i in range(len(bnds)) if not fixed or i not in fixed]
    def full(u):
        th = np.empty(len(bnds))
        th[free] = lo[free] + (hi[free] - lo[free]) * np.asarray(u)
        if fixed:
            for i, v in fixed.items():
                th[i] = v
        return th
    def obj(u):
        if np.any(np.asarray(u) < 0) or np.any(np.asarray(u) > 1):
            return 1e10
        return like.chi2(full(u))
    best = None
    for s in (starts or STARTS[model]):
        s = np.asarray(s, float)
        u0 = ((s - lo) / (hi - lo))[free]
        r = minimize(obj, np.clip(u0, 1e-4, 1 - 1e-4), method="Nelder-Mead", bounds=[(0, 1)] * len(free),
                     options={"maxiter": 4000, "xatol": 1e-9, "fatol": 1e-9, "adaptive": True})
        r2 = minimize(obj, r.x, method="Powell", bounds=[(0, 1)] * len(free), options={"xtol": 1e-10, "ftol": 1e-12, "maxiter": 20000})
        r3 = minimize(obj, r2.x, method="Nelder-Mead", bounds=[(0, 1)] * len(free),
                      options={"maxiter": 4000, "xatol": 1e-10, "fatol": 1e-11, "adaptive": True})
        for cand in (r, r2, r3):
            if best is None or cand.fun < best.fun:
                best = cand
    th = full(best.x)
    return th, like.components(th)


def audited():
    return json.loads(AUDITED_RESULTS.read_text())


def job_fit(args):
    release, sn, model = args
    t0 = time.time()
    like = Likelihood(release, sn, model)
    aud = audited()["groups"][f"{release} {sn}"][model]
    names = list(aud["best_fit"].keys())
    th_aud = np.array([aud["best_fit"][k] for k in names if k != "sigma8"])
    at_aud = like.components(th_aud)
    # also at the audited sigma8 (not profiled): recompute the f sigma8 part with their sigma8
    cm = Cosmo(*th_aud[:3], model, th_aud[3:])
    g = cm.growth_fD(like.fz)
    v = like.fy - aud["best_fit"]["sigma8"] * g
    sdss_at_their_s8 = float(v @ np.linalg.solve(like.fcov, v))
    starts = STARTS[model] + [list(th_aud)]
    th, comp = best_fit(like, model, starts)
    return {"key": f"{release} {sn} {model}", "release": release, "sn": sn, "model": model,
            "mine_at_audited_bestfit": at_aud, "sdss_at_audited_sigma8": sdss_at_their_s8,
            "audited_components": aud["components"], "audited_chi2": aud["chi2"],
            "my_bestfit_theta": th.tolist(), "my_bestfit": comp, "seconds": time.time() - t0}


def job_nofs8(args):
    release, sn, model, rho = args
    like = Likelihood(release, sn, model, use_fs8=(rho is not None), cross_rho=(rho or 0.0))
    th, comp = best_fit(like, model)
    return {"key": f"{release} {sn} {model} rho={rho}", "release": release, "sn": sn, "model": model, "rho": rho,
            "theta": th.tolist(), "components": comp}


def job_profile(args):
    release, sn, A = args
    like = Likelihood(release, sn, "thawing")
    th, comp = best_fit(like, "thawing", starts=[[0.31, 67.0, 0.0225, A], [0.32, 66.4, 0.02255, A]], fixed={3: A})
    return {"release": release, "sn": sn, "A": A, "chi2": comp["chi2"], "theta": th.tolist()}


def merge(update):
    cur = json.loads(OUT.read_text()) if OUT.exists() else {}
    cur.update(update)
    OUT.write_text(json.dumps(cur, indent=2, allow_nan=False) + "\n")


def checks():
    """Numerical self-checks of this implementation."""
    cm = Cosmo(0.31, 67.5, 0.0224, "thawing", (0.3,))
    dz = max(abs(cm.DM(z) - cm.DM_quad(z)) / cm.DM_quad(z) for z in (0.01, 0.3, 1.0, 2.33))
    # continuity equation for the thawing density
    a = np.geomspace(1e-3, 1, 50); h = 1e-6
    t = cm.orad / cm.om
    dl = (np.log(de_density(a * math.exp(h), "thawing", (0.3,), cm.om, cm.orad)) -
          np.log(de_density(a * math.exp(-h), "thawing", (0.3,), cm.om, cm.orad))) / (2 * h)
    cont = float(np.max(abs(dl + 3 * (1 + de_w(a, "thawing", (0.3,), cm.om, cm.orad)))))
    # growth: LCDM f(z=0) vs Om^0.55 approximation (loose sanity) and EdS-like limit
    g = Cosmo(0.999, 67.5, 0.0224, "LambdaCDM", ()).growth_fD([0.0])[0]
    return {"spline_vs_quad_DM_max_rel": float(dz), "thawing_continuity_max_abs": cont,
            "growth_f_near_EdS": float(g), "thawing_t_eq": float(t)}


JOBDIR = Path(os.environ.get("W15_JOBDIR", str(HERE / "_p3_jobs")))


def job_list(stage):
    combos = [(r, s) for s in ("DES-SN5YR", "Pantheon+") for r in ("DR2", "DR1")]
    if stage == "fits":
        return [("fits", r, s, m) for (r, s) in combos for m in ("LambdaCDM", "CPL", "thawing")]
    if stage == "nofs8":
        jobs = [("nofs8", r, s, m, "none") for (r, s) in combos for m in ("LambdaCDM", "CPL", "thawing")]
        jobs += [("nofs8", r, s, m, str(rho)) for (r, s) in (combos[0], combos[2]) for m in ("LambdaCDM", "thawing")
                 for rho in (0.3, -0.3)]
        return jobs
    if stage == "profile":
        grid = [0.0, 0.02, 0.04, 0.06, 0.08, 0.10, 0.12, 0.14, 0.16, 0.18, 0.20, 0.22, 0.25, 0.28]
        return [("profile", r, s, str(A)) for (r, s) in (("DR2", "DES-SN5YR"), ("DR1", "Pantheon+")) for A in grid]
    raise ValueError(stage)


def run_one(job):
    kind = job[0]
    t0 = time.time()
    if kind == "fits":
        row = job_fit(job[1:4])
    elif kind == "nofs8":
        rho = None if job[4] == "none" else float(job[4])
        row = job_nofs8((job[1], job[2], job[3], rho))
    else:
        row = job_profile((job[1], job[2], float(job[3])))
    row["seconds"] = time.time() - t0
    JOBDIR.mkdir(exist_ok=True)
    (JOBDIR / ("__".join(job).replace("+", "Plus") + ".json")).write_text(json.dumps(row, allow_nan=False))


def main():
    """`list STAGE` prints one job per line; `one KIND ...` runs a job; `merge` collects job files."""
    cmd = sys.argv[1]
    if cmd == "list":
        for j in job_list(sys.argv[2]):
            print(" ".join(j))
        return
    if cmd == "one":
        run_one(tuple(sys.argv[2:]))
        return
    if cmd == "merge":
        rows = {k: [] for k in ("fits", "nofs8", "profile")}
        for f in sorted(JOBDIR.glob("*.json")):
            rows[f.name.split("__")[0]].append(json.loads(f.read_text()))
        merge({"self_checks": checks(), "imports_from_audited_code": 0, "fits": rows["fits"],
               "no_fs8_and_cross_cov": rows["nofs8"], "thawing_profile": rows["profile"]})
        print({k: len(v) for k, v in rows.items()})


if __name__ == "__main__":
    main()
