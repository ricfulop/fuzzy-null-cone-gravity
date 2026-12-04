"""X16F probe 2/3: independent profile fits of LCDM, nonphantom CPL and unrestricted CPL.

Data: Planck 2018 plik-lite TTTEEE (or TT) + two low-l TT bins + SimAll low-l EE,
DESI DR2 BAO, and one SN Hubble diagram (DES-SN5YR or Pantheon+). No SDSS growth.
Variants: TT-only high-l (polarization removed), A_L free (lensing amplitude), tight w box,
and 1.4x CAMB accuracy for the primary DES-SN5YR pair.
"""
import sys
import time

import numpy as np
from scipy.optimize import least_squares

from audit_common import HERE, load, save
from cosmo_like import NUIS, NUIS_BOUNDS, NUIS_CENTER, NUIS_STEP, Likelihood, chi2_parts, stack

BOXES = {"wave15": ((-2.0, -0.35), (-3.0, 1.5)), "tight": ((-1.2, -0.65), (-1.15, 0.55))}


class Problem:
    """Maps a free-parameter vector to (nuisances, w0/wa, A_L) and to a whitened residual."""

    def __init__(self, like, model, sn, cmb="TTTEEE", alens_free=False, box="wave15", accuracy=1.0,
                 fixed_de=None):
        self.like, self.model, self.sn, self.cmb = like, model, sn, cmb
        self.alens_free, self.accuracy, self.fixed_de = alens_free, accuracy, fixed_de
        lo, hi = list(NUIS_BOUNDS[0]), list(NUIS_BOUNDS[1])
        step = list(NUIS_STEP)
        if alens_free:
            lo.append(0.6), hi.append(1.8), step.append(0.01)
        (w0lo, w0hi), (walo, wahi) = BOXES[box]
        if model == "CPL":
            lo += [w0lo, walo]
            hi += [w0hi, wahi]
            step += [0.01, 0.04]
        elif model == "nonphantom":
            # hinge coordinates: w0 = -1 + s, wa = -s + t, s >= 0, t >= 0  <=>  w0 >= -1, w0 + wa >= -1
            lo += [0.0, 0.0]
            hi += [w0hi + 1.0, wahi + w0hi + 1.0]
            step += [0.01, 0.02]
        self.lo, self.hi, self.step = np.array(lo), np.array(hi), np.array(step)
        self.box = BOXES[box]
        ref = like.blocks(NUIS_CENTER, None, 1.0, accuracy)
        self.nres = len(stack(ref, sn, cmb))

    def split(self, x):
        nuis = x[:7]
        alens = x[7] if self.alens_free else 1.0
        k = 8 if self.alens_free else 7
        if self.model == "LCDM":
            de = self.fixed_de
        elif self.model == "CPL":
            de = (x[k], x[k + 1])
        else:
            s, t = x[k], x[k + 1]
            de = (-1.0 + s, -s + t)
        return nuis, de, alens

    def residual(self, x):
        nuis, de, alens = self.split(x)
        if de is not None and de[0] + de[1] > -0.02:      # CAMB rejects w > 0 at high redshift
            return np.full(self.nres, 1e3)
        b = self.like.blocks(nuis, de, alens, self.accuracy)
        r = stack(b, self.sn, self.cmb)
        if not np.all(np.isfinite(r)):
            return np.full_like(r, 1e3)
        return r

    def jacobian(self, x):
        r0 = self.residual(x)
        jac = np.empty((len(r0), len(x)))
        for i in range(len(x)):
            h = self.step[i] if x[i] + self.step[i] <= self.hi[i] else -self.step[i]
            xp = x.copy()
            xp[i] += h
            jac[:, i] = (self.residual(xp) - r0) / h
        return jac

    def in_box(self, de):
        if de is None:
            return True
        (w0lo, w0hi), (walo, wahi) = self.box
        return w0lo <= de[0] <= w0hi and walo <= de[1] <= wahi


def run_fit(prob, x0):
    x0 = np.clip(np.asarray(x0, float), prob.lo + 1e-12, prob.hi - 1e-12)
    sol = least_squares(prob.residual, x0, jac=prob.jacobian, bounds=(prob.lo, prob.hi), method="trf",
                        x_scale=prob.step * 10, ftol=1e-9, xtol=1e-10, gtol=1e-9, max_nfev=60)
    return sol


def best_of(prob, starts):
    best = None
    trials = []
    for x0 in starts:
        sol = run_fit(prob, x0)
        chi2 = float(sol.fun @ sol.fun)
        trials.append({"start": list(map(float, x0)), "chi2": chi2, "nfev": int(sol.nfev), "status": int(sol.status)})
        if best is None or chi2 < best[0]:
            best = (chi2, sol)
    chi2, sol = best
    nuis, de, alens = prob.split(sol.x)
    blocks = prob.like.blocks(nuis, de, alens, prob.accuracy)
    return {"chi2": chi2, "x": sol.x.tolist(), "nuisance": dict(zip(NUIS, map(float, nuis))),
            "w0_wa": None if de is None else [float(de[0]), float(de[1])], "A_L": float(alens),
            "components": chi2_parts(blocks, prob.sn, prob.cmb), "derived": blocks["_derived"],
            "starts": trials, "grad_norm": float(np.linalg.norm(sol.grad)),
            "in_box": prob.in_box(de)}


def fit_set(like, sn, cmb="TTTEEE", alens_free=False, box="wave15", accuracy=1.0, lcdm_seed=None):
    out = {}
    base = list(NUIS_CENTER) + ([1.0] if alens_free else [])
    lcdm = Problem(like, "LCDM", sn, cmb, alens_free, box, accuracy)
    starts = [base] if lcdm_seed is None else [lcdm_seed]
    out["LCDM"] = best_of(lcdm, starts)
    seed = out["LCDM"]["x"]
    cpl = Problem(like, "CPL", sn, cmb, alens_free, box, accuracy)
    out["CPL"] = best_of(cpl, [seed + [-0.78, -0.75], seed + [-0.9, -0.3]])
    npb = Problem(like, "nonphantom", sn, cmb, alens_free, box, accuracy)
    out["nonphantom"] = best_of(npb, [seed + [0.06, 0.0], seed + [0.0, 0.05]])
    out["Q"] = out["nonphantom"]["chi2"] - out["CPL"]["chi2"]
    out["dchi2_vs_LCDM"] = {m: out[m]["chi2"] - out["LCDM"]["chi2"] for m in ("nonphantom", "CPL")}
    out["Q_by_component"] = {k: out["nonphantom"]["components"][k] - out["CPL"]["components"][k]
                             for k in out["CPL"]["components"]}
    return out


def main(stages):
    path = HERE / "cosmo_fit_results.json"
    results = load("cosmo_fit_results.json") if path.exists() else {}
    like = Likelihood()
    t0 = time.time()
    if "reference" in stages:
        ref = like.lowtt.ref
        dl = np.zeros((2509, 4))
        dl[2:, 0], dl[2:, 3], dl[2:, 1] = ref[:2507, 1], ref[:2507, 2], ref[:2507, 3]
        full, tt = like.plik.check_reference(dl)
        low = like.lowtt.residual(dl, 1.0)
        results["reference_loglikes"] = {"TTTEEE": full, "TT": tt, "TTTEEE_plus_lowTT": full - 0.5 * float(low @ low),
                                         "planck_lite_py_published": [-291.33481235418, -101.581230687226, -293.955865017951]}
        print("reference", results["reference_loglikes"], flush=True)
        save("cosmo_fit_results.json", results)
    jobs = []
    if "primary" in stages:
        jobs += [("DES-SN5YR", "TTTEEE", False, "wave15", 1.0), ("Pantheon+", "TTTEEE", False, "wave15", 1.0)]
    if "variants" in stages:
        jobs += [("DES-SN5YR", "TT", False, "wave15", 1.0), ("DES-SN5YR", "TTTEEE", True, "wave15", 1.0),
                 ("DES-SN5YR", "TTTEEE", False, "tight", 1.0), ("Pantheon+", "TT", False, "wave15", 1.0),
                 ("Pantheon+", "TTTEEE", True, "wave15", 1.0)]
    if "accuracy" in stages:
        jobs += [("DES-SN5YR", "TTTEEE", False, "wave15", 1.4)]
    for sn, cmb, alens, box, acc in jobs:
        key = f"{sn}|{cmb}|AL_free={alens}|{box}|acc={acc}"
        seed = None
        prim = results.get(f"{sn}|TTTEEE|AL_free=False|wave15|acc=1.0")
        if prim is not None:
            seed = prim["LCDM"]["x"] + ([1.0] if alens else [])
        results[key] = fit_set(like, sn, cmb, alens, box, acc, seed)
        r = results[key]
        print(key, "Q", round(r["Q"], 3), "dchi2", {k: round(v, 3) for k, v in r["dchi2_vs_LCDM"].items()},
              "CPL w", r["CPL"]["w0_wa"], "NP w", r["nonphantom"]["w0_wa"], "calls", like.calls,
              "t", round(time.time() - t0), flush=True)
        save("cosmo_fit_results.json", results)


if __name__ == "__main__":
    main(set(sys.argv[1:]) or {"reference", "primary"})
