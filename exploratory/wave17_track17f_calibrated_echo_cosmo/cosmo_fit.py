"""A_L-free profile fits for the registered combinations C1-C6 x {DES-SN5YR, Pantheon+, Union3}.

Adapted from the X16F audit (commit 847b6f4, exploratory/wave16_audit_x16f_cosmo_echo/cosmo_fit.py): hinge
coordinates for the non-phantom region, scipy least_squares (trust-region reflective) with forward-difference
Jacobians. Changes: A_L is always free (flat, 0.6-1.8) unless a run is labelled A_L = 1; likelihood
nuisances are fast parameters whose Jacobian columns reuse the cached CAMB output; freezing and thawing
regions are added.

Models (CPL w(a) = w0 + wa (1 - a)):
  LCDM        w0 = -1, wa = 0
  CPL         unrestricted in the box w0 in [-2, -0.35], wa in [-3, 1.5]
  nonphantom  w0 >= -1 and w0 + wa >= -1:  w0 = -1 + s, wa = -s + t (s, t >= 0)
  freezing    w0 >= -1 and wa >= 0:        w0 = -1 + s, wa = t
  thawing     w0 >= -1, w0 + wa >= -1, wa <= 0:  w0 = -1 + s, wa = -s f (0 <= f <= 1)
Q = chi2_min(nonphantom) - chi2_min(CPL) (falsifier_dossier_v2.json).

usage: python -s cosmo_fit.py <stage> [combos] [sn]    stages: lcdm, de
DE fits start from the emulator minima in cosmo_seeds.json when present (cosmo_grid.py seeds).
"""
import sys
import time

import numpy as np
from scipy.optimize import least_squares

from common import HERE, load, save
from cosmo_like import COMBOS, FAST, SLOW, SLOW_BOUNDS, SLOW_CENTER, SLOW_STEP, SN_SAMPLES, Likelihood

BOX = ((-2.0, -0.35), (-3.0, 1.5))
WSUM_MAX = -0.02                         # CAMB rejects w > 0 at high redshift (X16F margin)
DE_MODELS = ("CPL", "nonphantom", "freezing", "thawing")
RESULTS = "cosmo_fit_results.json"


class Problem:
    """Maps x = [slow (6 + A_L), fast nuisances, dark-energy coordinates] to a whitened residual."""

    def __init__(self, like, combo, sn, model, alens_free=True, fixed_de=None):
        self.like, self.combo, self.sn, self.model = like, combo, sn, model
        self.alens_free, self.fixed_de = alens_free, fixed_de
        nslow = 7 if alens_free else 6
        self.fast = COMBOS[combo]["fast"]
        lo = list(SLOW_BOUNDS[0][:nslow]) + [FAST[k][2] for k in self.fast]
        hi = list(SLOW_BOUNDS[1][:nslow]) + [FAST[k][3] for k in self.fast]
        step = list(SLOW_STEP[:nslow]) + [FAST[k][1] for k in self.fast]
        (w0lo, w0hi), (walo, wahi) = BOX
        de = {"LCDM": ([], [], []), "CPL": ([w0lo, walo], [w0hi, wahi], [0.01, 0.04]),
              "nonphantom": ([0.0, 0.0], [w0hi + 1.0, wahi + w0hi + 1.0], [0.01, 0.02]),
              "freezing": ([0.0, 0.0], [w0hi + 1.0, wahi], [0.01, 0.02]),
              "thawing": ([0.0, 0.0], [w0hi + 1.0, 1.0], [0.01, 0.02])}[model]
        self.lo, self.hi = np.array(lo + de[0]), np.array(hi + de[1])
        self.step = np.array(step + de[2])
        self.nslow, self.nfast = nslow, len(self.fast)
        self.nres = None
        self.labels = list(SLOW[:nslow]) + list(self.fast) + {"LCDM": [], "CPL": ["w0", "wa"],
                                                              "nonphantom": ["s", "t"], "freezing": ["s", "t"],
                                                              "thawing": ["s", "f"]}[model]

    def split(self, x):
        slow = np.ones(7)
        slow[: self.nslow] = x[: self.nslow]
        nu = dict(zip(self.fast, x[self.nslow:self.nslow + self.nfast]))
        k = self.nslow + self.nfast
        if self.model == "LCDM":
            de = self.fixed_de
        elif self.model == "CPL":
            de = (x[k], x[k + 1])
        elif self.model == "nonphantom":
            de = (-1.0 + x[k], -x[k] + x[k + 1])
        elif self.model == "freezing":
            de = (-1.0 + x[k], x[k + 1])
        else:
            de = (-1.0 + x[k], -x[k] * x[k + 1])
        return slow, nu, de

    def residual(self, x):
        slow, nu, de = self.split(x)
        if de is not None and de[0] + de[1] > WSUM_MAX:
            return np.full(self.nres, 1e3)
        r = self.like.residual(self.combo, self.sn, slow, de, nu)
        if self.nres is None:
            self.nres = r.size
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


def run_fit(prob, x0, max_nfev=40):
    x0 = np.clip(np.asarray(x0, float), prob.lo + 1e-12, prob.hi - 1e-12)
    prob.residual(x0)
    return least_squares(prob.residual, x0, jac=prob.jacobian, bounds=(prob.lo, prob.hi), method="trf",
                         x_scale=prob.step * 10, ftol=1e-9, xtol=1e-10, gtol=1e-9, max_nfev=max_nfev)


def best_of(prob, starts, max_nfev=40):
    best, trials = None, []
    for x0 in starts:
        sol = run_fit(prob, x0, max_nfev)
        chi2 = float(sol.fun @ sol.fun)
        trials.append({"start": [float(v) for v in x0], "chi2": chi2, "nfev": int(sol.nfev), "status": int(sol.status)})
        if best is None or chi2 < best[0]:
            best = (chi2, sol)
    chi2, sol = best
    slow, nu, de = prob.split(sol.x)
    parts, th = prob.like.parts(prob.combo, prob.sn, slow, de, nu)
    return {"chi2": chi2, "x": sol.x.tolist(), "labels": prob.labels,
            "slow": dict(zip(SLOW, map(float, slow))), "fast": {k: float(v) for k, v in nu.items()},
            "w0_wa": None if de is None else [float(de[0]), float(de[1])], "A_L": float(slow[6]),
            "components": {k: float(v @ v) for k, v in parts.items()}, "derived": th["derived"],
            "starts": trials, "grad_norm": float(np.linalg.norm(sol.grad)),
            "active_bounds": [prob.labels[i] for i in np.flatnonzero(sol.active_mask)]}


def lcdm_start(combo, alens_free=True):
    x = list(SLOW_CENTER[: 7 if alens_free else 6]) + [FAST[k][0] for k in COMBOS[combo]["fast"]]
    if alens_free:
        x[6] = 1.1
    return x


def fit_lcdm(like, combo, sn, alens_free=True, seed=None):
    prob = Problem(like, combo, sn, "LCDM", alens_free)
    return best_of(prob, [seed if seed is not None else lcdm_start(combo, alens_free)], max_nfev=60)


def de_starts(model, base):
    return {"CPL": [base + [-0.78, -0.75], base + [-0.9, -0.3]],
            "nonphantom": [base + [0.06, 0.0], base + [0.0, 0.05]],
            "freezing": [base + [0.05, 0.05], base + [0.0, 0.02]],
            "thawing": [base + [0.1, 0.5], base + [0.02, 0.2]]}[model]


def seed_start(combo, model, seed):
    """Start vector from an emulator minimum (cosmo_grid.py seeds): slow, fast and model coordinates."""
    w0, wa = seed["w0_wa"]
    s = max(w0 + 1.0, 0.0)
    coords = {"CPL": [w0, wa], "nonphantom": [s, max(w0 + wa + 1.0, 0.0)], "freezing": [s, max(wa, 0.0)],
              "thawing": [s, min(max(-wa / s, 0.0), 1.0) if s > 0 else 0.0]}[model]
    return list(seed["slow"]) + [seed["fast"][k] for k in COMBOS[combo]["fast"]] + coords


def fit_de(like, combo, sn, model, lcdm_x, alens_free=True, extra_starts=(), seeded=False):
    """Seeded fits start from the emulator minimum (plus extra_starts); otherwise from the X16F start set."""
    prob = Problem(like, combo, sn, model, alens_free)
    starts = [] if seeded else de_starts(model, list(lcdm_x))
    return best_of(prob, starts + [list(s) for s in extra_starts])


def key(combo, sn, alens_free=True):
    return f"{combo}|{sn}|AL_free={alens_free}"


def summarize(rec):
    out = {"Q": rec["nonphantom"]["chi2"] - rec["CPL"]["chi2"]}
    out["dchi2_vs_LCDM"] = {m: rec[m]["chi2"] - rec["LCDM"]["chi2"] for m in DE_MODELS if m in rec}
    out["dchi2_vs_CPL"] = {m: rec[m]["chi2"] - rec["CPL"]["chi2"] for m in ("freezing", "thawing", "nonphantom", "LCDM")
                           if m in rec}
    out["Q_by_component"] = {k: rec["nonphantom"]["components"][k] - rec["CPL"]["components"][k]
                             for k in rec["CPL"]["components"]}
    return out


def main(stage, combos, sns):
    path = HERE / RESULTS
    results = load(RESULTS) if path.exists() else {}
    need = {b for c in combos for b in COMBOS[c]["cmb"]}
    like = Likelihood(sn_names=sns, cmb=need)
    t0 = time.time()
    seeds = load("cosmo_seeds.json") if (HERE / "cosmo_seeds.json").exists() else {}
    for combo in combos:
        for sn in sns:
            k = key(combo, sn)
            rec = results.setdefault(k, {"combo": combo, "combo_label": COMBOS[combo]["label"], "sn": sn,
                                         "A_L": "free, flat 0.6-1.8"})
            if stage == "lcdm" and "LCDM" not in rec:
                seed = None
                for other in sns:                       # reuse a converged LCDM point of the same combination
                    o = results.get(key(combo, other), {}).get("LCDM")
                    if o is not None:
                        seed = o["x"]
                        break
                rec["LCDM"] = fit_lcdm(like, combo, sn, seed=seed)
                print(k, "LCDM chi2", round(rec["LCDM"]["chi2"], 3), "A_L", round(rec["LCDM"]["A_L"], 4), "calls",
                      like.calls, "t", round(time.time() - t0), flush=True)
            if stage == "de":
                for model in DE_MODELS:
                    if model in rec:
                        continue
                    seed = seeds.get(f"{combo}|{sn}", {}).get(model)
                    extra = [seed_start(combo, model, seed)] if seed is not None else []
                    if model == "nonphantom" and "CPL" in rec:
                        w0, wa = rec["CPL"]["w0_wa"]
                        base = rec["CPL"]["x"][:-2]
                        extra += [base + [max(w0 + 1, 0.0) + 0.01, max(w0 + 1, 0.0) + max(w0 + wa + 1, 0.0) + 0.01]]
                    rec[model] = fit_de(like, combo, sn, model, rec["LCDM"]["x"], extra_starts=extra,
                                        seeded=seed is not None)
                    if seed is not None:
                        rec[model]["emulator_seed"] = seed
                    print(k, model, "chi2", round(rec[model]["chi2"], 3), "w", np.round(rec[model]["w0_wa"], 4).tolist(),
                          "A_L", round(rec[model]["A_L"], 4), "calls", like.calls, "t", round(time.time() - t0), flush=True)
                    save(RESULTS, results)
                rec["summary"] = summarize(rec)
                print(k, "Q", round(rec["summary"]["Q"], 3), flush=True)
            save(RESULTS, results)


if __name__ == "__main__":
    stage = sys.argv[1]
    combos = sys.argv[2].split(",") if len(sys.argv) > 2 and sys.argv[2] else list(COMBOS)
    sns = sys.argv[3].split(",") if len(sys.argv) > 3 and sys.argv[3] else list(SN_SAMPLES)
    main(stage, combos, sns)
