"""Joint remnant posterior (detector-frame final mass, final spin) for GW150914 and GW190519_153544.

Run in a lalsuite environment (reproduce.py stage `posterior`):
  * GW190519_153544: GWTC-2.1 PE release (Zenodo 6513631), group C01:Mixed, columns final_mass (detector
    frame) and final_spin as released.
  * GW150914: GWTC-1 PE release (DCC P1800370), Overall_posterior. The release has no remnant columns, so
    final mass and spin follow the LVK GWTC-1 recipe: average of the UIB2016 and HL2016 final-mass fits on
    projected spins, and of the UIB2016, HBR2016 and HL2016 precessing-augmented final-spin fits. phi12 is
    not released and is drawn uniformly (seeded).
Output: remnant_posterior.json (summary and a seeded thinned draw of 4,000 joint samples per event).
"""
import h5py
import numpy as np
from lalinference.imrtgr import nrutils

from common import pinned, save

N_KEEP = 4000
RNG = np.random.default_rng(20261203)


def gw190519():
    with h5py.File(pinned("pe_GW190519_gwtc2p1_mixed_cosmo"), "r") as f:
        ps = f["C01:Mixed"]["posterior_samples"][()]
    mf, mfs, af, z = (np.asarray(ps[k], float) for k in ("final_mass", "final_mass_source", "final_spin", "redshift"))
    frame_check = float(np.max(np.abs(mf / mfs / (1 + z) - 1)))
    return mf, af, {"source": "GWTC-2.1 PE release, Zenodo record 6513631, C01:Mixed", "n_posterior": int(mf.size),
                    "detector_frame_check_max_rel": frame_check}


def gw150914():
    with h5py.File(pinned("pe_GW150914_gwtc1"), "r") as f:
        ps = f["Overall_posterior"][()]
    m1, m2 = np.asarray(ps["m1_detector_frame_Msun"], float), np.asarray(ps["m2_detector_frame_Msun"], float)
    c1, c2 = np.asarray(ps["spin1"], float), np.asarray(ps["spin2"], float)
    t1, t2 = np.arccos(np.asarray(ps["costilt1"], float)), np.arccos(np.asarray(ps["costilt2"], float))
    phi12 = RNG.uniform(0.0, 2 * np.pi, m1.size)
    masses = []
    for fit in ("UIB2016", "HL2016"):
        if fit == "HL2016":
            chif = nrutils.bbh_final_spin_precessing(m1, m2, c1, c2, t1, t2, phi12, "HL2016")
            masses.append(nrutils.bbh_final_mass_projected_spins(m1, m2, c1, c2, t1, t2, fit, chif=chif))
        else:
            masses.append(nrutils.bbh_final_mass_projected_spins(m1, m2, c1, c2, t1, t2, fit))
    spins = [nrutils.bbh_final_spin_precessing(m1, m2, c1, c2, t1, t2, phi12, fit) for fit in ("UIB2016", "HBR2016", "HL2016")]
    mf = np.mean(masses, axis=0)
    af = np.mean(spins, axis=0)
    return mf, af, {"source": "GWTC-1 PE release, DCC LIGO-P1800370 v5, Overall_posterior; remnant via LVK NR-fit average "
                              "(mass: UIB2016, HL2016 projected spins; spin: UIB2016, HBR2016, HL2016 precessing, phi12 uniform)",
                    "n_posterior": int(mf.size), "fit_spread_mass_max": float(np.max(np.abs(masses[0] - masses[1]))),
                    "fit_spread_spin_max": float(np.max(np.ptp(np.array(spins), axis=0)))}


def summarize(mf, af):
    q = lambda x, p: float(np.quantile(x, p))
    return {"Mf_det_median": q(mf, 0.5), "Mf_det_90": [q(mf, 0.05), q(mf, 0.95)], "Mf_det_95": [q(mf, 0.025), q(mf, 0.975)],
            "af_median": q(af, 0.5), "af_90": [q(af, 0.05), q(af, 0.95)], "af_95": [q(af, 0.025), q(af, 0.975)],
            "corr_Mf_af": float(np.corrcoef(mf, af)[0, 1])}


def main():
    out = {}
    for name, fn in (("GW150914", gw150914), ("GW190519_153544", gw190519)):
        mf, af, meta = fn()
        idx = RNG.choice(mf.size, size=min(N_KEEP, mf.size), replace=False)
        out[name] = {**meta, **summarize(mf, af), "draws": {"Mf_det": mf[idx], "af": af[idx]}}
    save("remnant_posterior.json", out)
    for k, v in out.items():
        print(k, {kk: vv for kk, vv in v.items() if kk != "draws"})


if __name__ == "__main__":
    main()
