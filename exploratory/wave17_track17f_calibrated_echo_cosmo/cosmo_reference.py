"""Runnability checks: every Track 17F likelihood block against its package's published reference value.

Runs in the CAMB environment (README). Each check rebuilds the package's own reference cosmology with CAMB
and compares -2 ln L to the value and tolerance in the package's test (sources in data_manifest.json).
The registered runnable rule (falsifier_dossier_v2.json): a likelihood is runnable if it installs at $0
from public sources and reproduces its package's reference value to the package's stated tolerance.
Writes cosmo_reference.json.
"""
import time
from io import BytesIO
from zipfile import ZipFile

import camb
import numpy as np
from camb import recombination

from common import pinned, save
from cosmo_like import (ACTLensing, ACTLite, CamSpecPR4, PlikLite, PR4Lensing, Supernovae, LowTTBins)

T0 = time.time()


def cmb(pars, lmax, pp_lmax=None):
    res = camb.get_results(pars)
    dl = res.get_total_cls(lmax, CMB_unit="muK")
    pp = res.get_lens_potential_cls(lmax=pp_lmax or lmax)[:, 0]
    pp_muk = res.get_lens_potential_cls(lmax=pp_lmax or lmax, CMB_unit="muK")[:, 0]
    if not np.allclose(pp, pp_muk, rtol=0, atol=0):
        raise ValueError("lensing-potential column depends on CMB_unit")
    return res, dl, pp


def entry(name, value, ref, tol, rule, settings, note=""):
    diff = value - ref
    ok = abs(diff) < tol if rule == "abs" else round(diff, 1) == 0
    print(f"{name}: {value:.4f} vs {ref} (diff {diff:+.4f}) pass={ok}  t={time.time() - T0:.0f}s", flush=True)
    return {"value": value, "reference": ref, "difference": diff, "tolerance": tol,
            "tolerance_rule": "|diff| < tolerance" if rule == "abs" else "round(diff, 1) == 0 (assertAlmostEqual places=1)",
            "pass": bool(ok), "camb_settings": settings, "note": note}


def plik_reference():
    """planck-lite-py published log-likelihoods for its bundled Planck 2015 best-fit spectrum (X16F check)."""
    root = "planck-lite-py-2c0d0f67e59ce781654cf62dd7fb10757b0e60be/data/"
    with ZipFile(pinned("plik_lite_prince")) as z:
        ref = np.loadtxt(BytesIO(z.read(root + "Dl_planck2015fit.dat")))
    dl = np.zeros((2509, 4))
    dl[2:, 0], dl[2:, 3], dl[2:, 1] = ref[:2507, 1], ref[:2507, 2], ref[:2507, 3]
    plik, low = PlikLite(), LowTTBins()
    r = plik.residual(dl, 1.0)
    lo = low.residual(dl, 1.0)
    return {"TTTEEE": entry("plik-lite TTTEEE lnL", -0.5 * float(r @ r), -291.33481235418, 1e-3, "abs", "spectrum file",
                            "planck-lite-py README value"),
            "TTTEEE_plus_lowTT": entry("plik-lite TTTEEE + low TT lnL", -0.5 * float(r @ r + lo @ lo),
                                       -293.955865017951, 1e-3, "abs", "spectrum file", "planck-lite-py README value")}


def pr4_reference():
    """carronj/planck_PR4_lensing tests_pr4lensing.py test_indep (places = 1)."""
    opts = {"ombh2": 0.022274, "omch2": 0.11913, "cosmomc_theta": 0.01040867, "As": 0.2132755716e-8, "ns": 0.96597,
            "tau": 0.0639, "lens_potential_accuracy": 1, "lmax": 2500, "halofit_version": "mead"}
    _, dl, pp = cmb(camb.set_params(**opts), 2500)
    full, marged = PR4Lensing(), PR4Lensing(marged=True)
    a = full.residual(dl, pp, 1.0)
    b = marged.residual(dl, pp, 1.0)
    s = "camb.set_params(" + ", ".join(f"{k}={v}" for k, v in opts.items()) + ")"
    return {"PlanckPR4Lensing": entry("PR4 lensing chi2", float(a @ a), 8.705, 0.05, "places", s),
            "PlanckPR4LensingMarged": entry("PR4 lensing CMB-marged chi2", float(b @ b), 8.368, 0.05, "places", s)}


def npipe_reference():
    """Cobaya tests/test_cosmo_planck_NPIPE.py (CamSpec NPIPE TTTEEE and planckpr4lensing; tolerance 0.10)."""
    nu = {"A_planck": 0.99818025, "amp_143": 10.35947284, "amp_217": 18.67072461, "amp_143x217": 7.54932654,
          "n_143": 0.83715482, "n_217": 0.94987418, "n_143x217": 1.23385364, "calTE": 0.98781552, "calEE": 1.013345}
    p = camb.CAMBparams()
    p.set_cosmology(cosmomc_theta=0.0104240171, ombh2=0.02235048, omch2=0.12121379, mnu=0.06, nnu=3.044, tau=0.05,
                    num_massive_neutrinos=1, bbn_predictor="PArthENoPE_880.2_standard.dat")
    p.InitPower.set_params(As=np.exp(3.04920413) * 1e-10, ns=0.96399503)
    p.set_for_lmax(2500, lens_potential_accuracy=1)
    p.NonLinearModel.set_params(halofit_version="mead2020")
    p.Recomb.set_params(recfast_approx_model=recombination.recfast_planck)
    _, dl, pp = cmb(p, 2500)
    cs = CamSpecPR4()
    r = cs.residual(dl, nu)
    p.Recomb.set_params(recfast_approx_model=recombination.recfast_cosmorec)
    _, dl_default, _ = cmb(p, 2500)
    r_default = cs.residual(dl_default, nu)
    lens = PR4Lensing().residual(dl, pp, nu["A_planck"])
    s = ("CAMBparams: cosmomc_theta, mnu 0.06 (1 massive), nnu 3.044, bbn PArthENoPE_880.2_standard.dat, "
         "set_for_lmax(2500, lens_potential_accuracy=1), halofit mead2020, Recomb recfast_approx_model = recfast_planck "
         "(the test's recfast_approx_model='planck')")
    return {"CamSpec_NPIPE_TTTEEE": entry("CamSpec PR4 chi2", float(r @ r), 11337.34, 0.10, "abs", s),
            "CamSpec_NPIPE_TTTEEE_camb_2.0.5_default_recombination": entry(
                "CamSpec PR4 chi2 (CAMB 2.0.5 default recombination)", float(r_default @ r_default), 11337.34, 0.10,
                "abs", s.replace("recfast_approx_model = recfast_planck", "recfast_approx_model = recfast_cosmorec"),
                "record only: the package test fixes the Planck RECFAST model"),
            "planckpr4lensing_at_NPIPE_point": entry("PR4 lensing chi2 (NPIPE point)", float(lens @ lens), 13.66, 0.10,
                                                     "abs", s)}


def act_lens_reference():
    """act_dr6_lenslike tests/test_cobaya.py (CAMB, places = 1), with both CAMB recombination models."""
    return {rec: act_lens_reference_one(rec) for rec in ("camb_2.0.5_default", "recfast_planck")}


def act_lens_reference_one(rec):
    p = camb.CAMBparams()
    if rec == "recfast_planck":
        p.Recomb.set_params(recfast_approx_model=recombination.recfast_planck)
    # the test's omnuh2 = 0.00064 is mnu = 0.06 eV (one massive neutrino) to 0.6%; CAMB 2.0.5 has no omnuh2 or
    # lens_margin argument (the test sets ignore_obsolete), so mnu = 0.06 and the default lensing margin are used
    p.set_cosmology(H0=67.02393, ombh2=0.02219218, omch2=0.1203058, mnu=0.06, tau=0.06574325)
    p.InitPower.set_params(As=2.15086031154146e-9, ns=0.9625356)
    p.set_for_lmax(10000, lens_potential_accuracy=4)
    p.NonLinearModel.set_params(halofit_version="mead2016")
    _, dl, pp = cmb(p, 10000, 3000)
    out = {}
    s = "CAMBparams: H0, mnu 0.06, set_for_lmax(10000, lens_potential_accuracy=4), mead2016"
    for variant, lens_only, ref in (("act", True, 14.00), ("act", False, 14.00), ("actplanck", True, 20.97),
                                    ("actplanck", False, 21.20)):
        like = ACTLensing(variant, lens_only=lens_only)
        r = like.residual(dl, pp)
        out[f"{variant}_baseline_{'lens_only' if lens_only else 'with_corrections'}"] = entry(
            f"ACT DR6 lensing {variant} lens_only={lens_only} ({rec})", float(r @ r), ref, 0.05, "places", s + ", " + rec)
    return out


def act_lite_reference():
    """DR6-ACT-lite act_dr6_cmbonly/tests/test_act.py (lnL, atol 0.01) and the cheaper fit settings."""
    out = {}
    plik = PlikLite()
    lite = ACTLite(lmax=6400)
    for label, lmax, lpa, minlog, rec in (("package_settings_camb_2.0.5_default", 9000, 8, 6000, "default"),
                                          ("package_settings_recfast_planck", 9000, 8, 6000, "planck"),
                                          ("fit_settings_C6_camb_2.0.5_default", 6400, 1, None, "default")):
        p = camb.CAMBparams()
        if rec == "planck":
            p.Recomb.set_params(recfast_approx_model=recombination.recfast_planck)
        p.set_cosmology(cosmomc_theta=104.09e-4, ombh2=0.022, omch2=0.117, tau=0.065)
        p.InitPower.set_params(As=2e-9, ns=0.96)
        p.set_for_lmax(lmax + (0 if label == "package_settings" else 50), lens_potential_accuracy=lpa)
        if minlog is not None:
            if "min_l_logl_sampling" not in [f[0] for f in camb.CAMBparams._fields_]:
                raise AttributeError("min_l_logl_sampling is not a CAMBparams field")
            p.min_l_logl_sampling = minlog
        _, dl, _ = cmb(p, lmax, 3000)
        r = lite.residual(dl, 1.0, 1.0)
        rp = plik.residual(dl, 1.0, "cut")
        s = (f"CAMBparams: cosmomc_theta, set_for_lmax({lmax}, lens_potential_accuracy={lpa}), "
             f"min_l_logl_sampling={minlog}, recombination {rec}")
        out[label] = {"ACT_TTTEEE_lnL": entry(f"ACT lite lnL ({label})", -0.5 * float(r @ r), -395.48, 0.01, "abs", s),
                      "ACT_plus_PlanckActCut_lnL": entry(f"ACT + Planck cut lnL ({label})",
                                                         -0.5 * float(r @ r + rp @ rp), -962.27, 0.01, "abs", s)}
    return out


def sn_reference():
    """Cobaya tests/test_cosmo_sn.py at params_lowTEB_highTTTEEE (CAMB defaults via Cobaya; tolerance 0.1)."""
    p = camb.CAMBparams()
    p.set_cosmology(cosmomc_theta=1.040778e-2, ombh2=0.02225203, omch2=0.1198657, mnu=0.06, nnu=3.044, tau=0.07888604)
    p.InitPower.set_params(As=np.exp(3.0929) * 1e-10, ns=0.9647522)
    res = camb.get_background(p)
    out = {}
    for name, ref in (("Union3", 26.31), ("DES-SN5YR", 1644.94), ("Pantheon+", 1403.69)):
        r = Supernovae(name).residual(res)
        out[name] = entry(f"SN {name} chi2", float(r @ r), ref, 0.1, "abs",
                          "camb.get_background at params_lowTEB_highTTTEEE (theta_MC_100 1.040778)")
    return out


def period_camb():
    """The ACT packages' CAMB-based tests with the CAMB of their release (DR6-ACT-lite 2025-03-28,
    act_dr6_lenslike 2025-04-04): camb 1.5.9 accepts the tests' lens_margin argument and has the Planck-era
    default recombination. Run with camb==1.5.9; writes cosmo_reference_period_camb.json."""
    out = {"camb_version": camb.__version__}
    p = camb.CAMBparams()
    p.set_cosmology(cosmomc_theta=104.09e-4, ombh2=0.022, omch2=0.117, tau=0.065)
    p.InitPower.set_params(As=2e-9, ns=0.96)
    p.set_for_lmax(9000, lens_potential_accuracy=8)
    p.min_l_logl_sampling = 6000
    _, dl, _ = cmb(p, 9000, 3000)
    r = ACTLite().residual(dl, 1.0, 1.0)
    rp = PlikLite().residual(dl, 1.0, "cut")
    s = "camb 1.5.9 defaults, cosmomc_theta, set_for_lmax(9000, lens_potential_accuracy=8), min_l_logl_sampling=6000"
    out["act_dr6_cmbonly"] = {"ACT_TTTEEE_lnL": entry("ACT lite lnL (camb 1.5.9)", -0.5 * float(r @ r), -395.48, 0.01, "abs", s),
                              "ACT_plus_PlanckActCut_lnL": entry("ACT + Planck cut lnL (camb 1.5.9)",
                                                                 -0.5 * float(r @ r + rp @ rp), -962.27, 0.01, "abs", s)}
    p = camb.CAMBparams()
    p.set_cosmology(H0=67.02393, ombh2=0.02219218, omch2=0.1203058, mnu=0.00064 * 93.14, tau=0.06574325)
    p.InitPower.set_params(As=2.15086031154146e-9, ns=0.9625356)
    p.set_for_lmax(10000, lens_potential_accuracy=4, lens_margin=1250)
    p.NonLinearModel.set_params(halofit_version="mead2016")
    _, dl, pp = cmb(p, 10000, 3000)
    s = "camb 1.5.9, H0, mnu = 0.00064 x 93.14 eV, set_for_lmax(10000, lens_potential_accuracy=4, lens_margin=1250), mead2016"
    out["act_dr6_lensing"] = {}
    for variant, lens_only, ref in (("act", True, 14.00), ("act", False, 14.00), ("actplanck", True, 20.97),
                                    ("actplanck", False, 21.20)):
        rr = ACTLensing(variant, lens_only=lens_only).residual(dl, pp)
        out["act_dr6_lensing"][f"{variant}_baseline_{'lens_only' if lens_only else 'with_corrections'}"] = entry(
            f"ACT DR6 lensing {variant} lens_only={lens_only} (camb 1.5.9)", float(rr @ rr), ref, 0.05, "places", s)
    save("cosmo_reference_period_camb.json", out)


def main():
    if camb.__version__.startswith("1."):
        period_camb()
        return
    out = {"camb_version": camb.__version__,
           "camb_alens_check": alens_check(),
           "plik_lite": plik_reference(),
           "pr4_lensing": pr4_reference(),
           "camspec_npipe": npipe_reference(),
           "act_dr6_lensing": act_lens_reference(),
           "act_dr6_cmbonly": act_lite_reference(),
           "supernovae": sn_reference()}
    out["not_attempted"] = {
        "HiLLiPoP/LoLLiPoP (Planck PR4)": "not attempted: the registered PR4 high-l combination (C5) uses CamSpec PR4; "
                                          "HiLLiPoP needs its own foreground model and multi-GB data package"}
    save("cosmo_reference.json", out)


def alens_check():
    """CAMB 2.0.5 scales its lensing-potential output by Alens (variant (b) divides it back out)."""
    vals = {}
    for alens in (1.0, 1.3):
        p = camb.set_params(ombh2=0.0224, omch2=0.1195, cosmomc_theta=0.0104100, As=2.1e-9, ns=0.968, tau=0.056,
                            lmax=2000, lens_potential_accuracy=1)
        p.Alens = alens
        res = camb.get_results(p)
        vals[alens] = (res.get_lens_potential_cls(lmax=2000)[:, 0], res.get_total_cls(2000, CMB_unit="muK")[:, 0])
    ratio_pp = vals[1.3][0][[50, 200, 800]] / vals[1.0][0][[50, 200, 800]]
    return {"pp_ratio_at_L_50_200_800_for_Alens_1p3": ratio_pp.tolist(),
            "TT_ratio_at_l_1500": float(vals[1.3][1][1500] / vals[1.0][1][1500]),
            "conclusion": "CAMB's lensing-potential output is Alens x physical C^pp" if np.allclose(ratio_pp, 1.3)
            else "CAMB's lensing-potential output is not scaled by Alens"}


if __name__ == "__main__":
    main()
