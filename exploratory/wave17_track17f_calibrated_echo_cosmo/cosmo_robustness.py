"""First-order sensitivity of Q to the CAMB settings that the package reference tests needed.

At the exact CPL and non-phantom best fits (parameters held fixed, no re-profiling) the total chi^2 is
re-evaluated with alternative CAMB settings; dQ = [chi2_alt(np) - chi2_alt(CPL)] - [chi2_fit(np) - chi2_fit(CPL)].
  C1-C5: AccuracyBoost 2 (CAMB 2.0.5 prints 'mismatch in integrated times' at most w != -1 grid nodes), and
         recombination recfast_planck (needed by the CamSpec PR4 reference test) instead of the CAMB 2.0.5 default.
  C6: the ACT DR6 lite package accuracy (lmax 9000, lens_potential_accuracy 8, min_l_logl_sampling 6000), with and
      without recfast_planck, instead of the fit settings (lmax 6400, lens_potential_accuracy 1).
Every SN sample is evaluated (keys 'combo|sn').
usage: uv run ... --with camb==2.0.5 python -s cosmo_robustness.py [combos]
"""
import sys

import camb
import numpy as np
from camb import recombination

import cosmo_like
from common import HERE, load, save
from cosmo_like import SLOW, SN_SAMPLES, Likelihood

BASE = cosmo_like.camb_params
PLANCK = {"accuracy_boost_2": {"boost": 2.0}, "recfast_planck": {"recfast": True}}
VARIANTS = {
    **{c: PLANCK for c in ("C1", "C2", "C3", "C4", "C5")},
    "C6": {"act_package_accuracy_recfast_planck": {"recfast": True, "lmax": 9000, "lpa": 8, "minlog": 6000},
           "act_package_accuracy_default_recombination": {"lmax": 9000, "lpa": 8, "minlog": 6000}},
}


def patched(opts):
    def make(slow, de, lmax):
        p = BASE(slow, de, lmax)
        if "boost" in opts:
            p.set_accuracy(AccuracyBoost=opts["boost"])
        if opts.get("recfast"):
            p.Recomb.set_params(recfast_approx_model=recombination.recfast_planck)
        if "lmax" in opts:
            p.set_for_lmax(opts["lmax"], lens_potential_accuracy=opts["lpa"])
            p.min_l_logl_sampling = opts["minlog"]
        return p
    return make


def chi2_at(like, combo, sn, rec):
    slow = np.array([rec["slow"][k] for k in SLOW])
    parts, _ = like.parts(combo, sn, slow, tuple(rec["w0_wa"]), rec["fast"])
    return {k: float(v @ v) for k, v in parts.items()}


def main(combos):
    fits = load("cosmo_fit_results.json")
    path = HERE / "cosmo_robustness_results.json"
    out = load("cosmo_robustness_results.json") if path.exists() else {}
    out["_note"] = ("first-order: parameters fixed at the exact best fits; dQ is not re-profiled; Q is a chi^2 difference "
                    "at fixed CAMB settings, so a constant offset cancels")
    for combo in combos:
        out.pop(combo, None)                     # earlier layout (DES-SN5YR only, keyed by combination)
        need = cosmo_like.COMBOS[combo]["cmb"]
        for sn in SN_SAMPLES:
            f = fits[f"{combo}|{sn}|AL_free=True"]
            cosmo_like.camb_params = BASE
            like = Likelihood(sn_names=[sn], cmb=need)
            base = {m: chi2_at(like, combo, sn, f[m]) for m in ("CPL", "nonphantom")}
            res = {"fit_settings": {m: sum(v.values()) for m, v in base.items()}, "variants": {}}
            for name, opts in VARIANTS[combo].items():
                cosmo_like.camb_params = patched(opts)
                like = Likelihood(sn_names=[sn], cmb=need)
                alt = {m: chi2_at(like, combo, sn, f[m]) for m in ("CPL", "nonphantom")}
                dq = (sum(alt["nonphantom"].values()) - sum(alt["CPL"].values())) - \
                     (sum(base["nonphantom"].values()) - sum(base["CPL"].values()))
                res["variants"][name] = {"chi2": {m: sum(v.values()) for m, v in alt.items()}, "dQ_first_order": dq,
                                         "dchi2_by_block_CPL": {k: alt["CPL"][k] - base["CPL"][k] for k in alt["CPL"]}}
                print(combo, sn, name, "dQ", round(dq, 4), flush=True)
            cosmo_like.camb_params = BASE
            out[f"{combo}|{sn}"] = res
            save("cosmo_robustness_results.json", out)


if __name__ == "__main__":
    print("camb", camb.__version__)
    main(sys.argv[1].split(",") if len(sys.argv) > 1 else ["C1", "C2", "C3", "C4", "C5", "C6"])
