"""X16F probe 2: where does Q come from once the full Planck spectra are used?

Three late-time-only refits of LCDM / non-phantom CPL / CPL, each with DESI DR2 BAO + one SN sample:
  none        no CMB information at all, BBN prior on omega_b (0.02218 +- 0.00055);
  compressed  a Gaussian prior on (omega_b, omega_c, 100 theta_MC) obtained by Fisher-compressing THIS
              audit's own plik-lite TTTEEE + low-l likelihood at its CMB-only LCDM best fit
              (tau, A_s, n_s and A_planck marginalized);
  diag_only   the same prior with the off-diagonal correlations removed (sensitivity check).
If Q(compressed) is close to the full-spectrum Q, the spectra contribute through the same early-universe
distance information as a compressed block; the remainder is information beyond it (lensing, ISW, ...).
Background quantities come from CAMB (theta_MC -> H0, r_drag); no CMB spectra are needed for the fits.
"""
import time

import camb
import numpy as np
from scipy.optimize import least_squares

from audit_common import load, save
from cosmo_fit import BOXES
from cosmo_like import BAO, NUIS_BOUNDS, NUIS_CENTER, NUIS_STEP, Likelihood, Supernovae

BBN = (0.02218, 0.00055)
SNS = ("DES-SN5YR", "Pantheon+")


def cmb_only_compression():
    like = Likelihood(sn_names=())
    def resid(nu):
        b = like.blocks(nu, None)
        return np.concatenate([b["highl_TTTEEE"], b["lowTT"], b["lowEE"], b["cal"]])
    def jac(nu):
        r0 = resid(nu)
        out = np.empty((len(r0), 7))
        for i in range(7):
            x = nu.copy()
            x[i] += NUIS_STEP[i]
            out[:, i] = (resid(x) - r0) / NUIS_STEP[i]
        return out
    sol = least_squares(resid, NUIS_CENTER.copy(), jac=jac, bounds=NUIS_BOUNDS, method="trf",
                        x_scale=NUIS_STEP * 10, ftol=1e-10, xtol=1e-10, gtol=1e-10, max_nfev=40)
    j = jac(sol.x)
    cov = np.linalg.inv(j.T @ j)
    return {"best_fit": sol.x.tolist(), "chi2": float(sol.fun @ sol.fun), "nfev": int(sol.nfev),
            "mean3": sol.x[:3].tolist(), "cov3": cov[:3, :3].tolist(),
            "sigma3": np.sqrt(np.diag(cov[:3, :3])).tolist(),
            "corr3": (cov[:3, :3] / np.outer(np.sqrt(np.diag(cov[:3, :3])), np.sqrt(np.diag(cov[:3, :3])))).tolist(),
            "camb_calls": like.calls}


class LateTime:
    def __init__(self):
        self.bao = BAO()
        self.sn = {s: Supernovae(s) for s in SNS}
        self.cache = {}

    def blocks(self, p3, de):
        key = (tuple(np.round(p3, 12)), None if de is None else tuple(np.round(de, 12)))
        if key not in self.cache:
            pars = camb.CAMBparams()
            w = (-1.0, 0.0) if de is None else de
            pars.set_dark_energy(w=float(w[0]), wa=float(w[1]), dark_energy_model="ppf")  # before theta -> H0
            pars.set_cosmology(cosmomc_theta=p3[2] / 100.0, ombh2=p3[0], omch2=p3[1], mnu=0.06, nnu=3.044,
                               theta_H0_range=[20, 150])
            res = camb.get_background(pars)
            self.cache[key] = {"BAO": self.bao.residual(res), **{s: self.sn[s].residual(res) for s in SNS},
                               "H0": res.Params.H0, "rdrag": res.get_derived_params()["rdrag"]}
        return self.cache[key]


def fit(lt, sn, prior, model, box="wave15"):
    (w0lo, w0hi), (walo, wahi) = BOXES[box]
    lo = [0.017, 0.07, 1.00]
    hi = [0.028, 0.18, 1.08]
    if model == "CPL":
        lo, hi = lo + [w0lo, walo], hi + [w0hi, wahi]
    elif model == "nonphantom":
        lo, hi = lo + [0.0, 0.0], hi + [w0hi + 1.0, wahi + w0hi + 1.0]
    lo, hi = np.array(lo), np.array(hi)

    def split(x):
        if model == "LCDM":
            return x[:3], None
        if model == "CPL":
            return x[:3], (x[3], x[4])
        return x[:3], (-1.0 + x[3], -x[3] + x[4])

    nres = None

    def resid(x):
        nonlocal nres
        p3, de = split(x)
        if de is not None and de[0] + de[1] > -0.02:      # CAMB rejects w > 0 at high redshift
            return np.full(nres, 1e3)
        b = lt.blocks(p3, de)
        r = np.concatenate([prior(p3), b["BAO"], b[sn]])
        nres = len(r)
        return r

    base = [0.02240, 0.1195, 1.0410]
    starts = {"LCDM": [base], "CPL": [base + [-0.8, -0.7], base + [-0.9, -0.3], base + [-0.6, -1.4]],
              "nonphantom": [base + [0.06, 0.0], base + [0.0, 0.1], base + [0.2, 0.05]]}[model]
    best = None
    resid(np.array(base[:3] + ([] if model == "LCDM" else ([-0.9, -0.1] if model == "CPL" else [0.05, 0.0])))
          [: len(lo)].clip(lo, hi))
    for x0 in starts:
        x0 = np.clip(np.array(x0), lo + 1e-9, hi - 1e-9)
        s = least_squares(resid, x0, bounds=(lo, hi), method="trf", diff_step=1e-6, ftol=1e-12, xtol=1e-12,
                          gtol=1e-12, max_nfev=400)
        c = float(s.fun @ s.fun)
        if best is None or c < best[0]:
            best = (c, s)
    c, s = best
    p3, de = split(s.x)
    b = lt.blocks(p3, de)
    return {"chi2": c, "p3": p3.tolist(), "w0_wa": None if de is None else [float(de[0]), float(de[1])],
            "H0": b["H0"], "rdrag": b["rdrag"], "prior_chi2": float(np.sum(prior(p3) ** 2)),
            "BAO_chi2": float(b["BAO"] @ b["BAO"]), "SN_chi2": float(b[sn] @ b[sn])}


def main():
    t0 = time.time()
    out = load("cosmo_compressed_results.json") if (__import__("pathlib").Path(__file__).parent /
                                                    "cosmo_compressed_results.json").exists() else {}
    if "compression" not in out:
        out["compression"] = cmb_only_compression()
        save("cosmo_compressed_results.json", out)
    comp = out["compression"]
    mean = np.array(comp["mean3"])
    cov = np.array(comp["cov3"])
    lfull = np.linalg.cholesky(cov)
    ldiag = np.diag(np.sqrt(np.diag(cov)))
    priors = {
        "none_BBN": lambda p: np.array([(p[0] - BBN[0]) / BBN[1]]),
        "compressed": lambda p: np.linalg.solve(lfull, p - mean),
        "compressed_diag_only": lambda p: np.linalg.solve(ldiag, p - mean),
    }
    lt = LateTime()
    for sn in SNS:
        for name, prior in priors.items():
            key = f"{sn}|{name}"
            r = {m: fit(lt, sn, prior, m) for m in ("LCDM", "nonphantom", "CPL")}
            r["Q"] = r["nonphantom"]["chi2"] - r["CPL"]["chi2"]
            r["dchi2_vs_LCDM"] = {m: r[m]["chi2"] - r["LCDM"]["chi2"] for m in ("nonphantom", "CPL")}
            out[key] = r
            print(key, "Q", round(r["Q"], 3), "CPL", r["CPL"]["w0_wa"], "NP", r["nonphantom"]["w0_wa"],
                  "t", round(time.time() - t0), flush=True)
            save("cosmo_compressed_results.json", out)


if __name__ == "__main__":
    main()
