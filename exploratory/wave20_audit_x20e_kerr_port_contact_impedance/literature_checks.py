"""Literature candidate contact laws against the frozen gain screen (Probe 6).

Boltzmann reflectivity (Oshita, Wang, Afshordi, arXiv:1905.00464; Wang, Oshita,
Afshordi, arXiv:1905.00446): amplitude |R| = exp(-|w - m Omega_H| / (2 T_H)),
T_H = kappa/(2 pi), so |R| = exp(-pi |w~| / kappa). The gain screen at one
frequency is G |R| <= 1 (G is the X19E MST amplitude gain), i.e.
ln G <= pi |w~| / kappa. The equivalent real contact impedance is
Re Z = (1 - |R|)/(1 + |R|) = tanh(pi |w~| / (2 kappa)).
Membrane viscosity eta = 1/(16 pi G) gives Z = 1, R = 0.
Maggio, Pani, Ferrari (arXiv:1703.03696): |R|^2 <~ 0.996 quenches the scalar
l = m = 1 ergoregion instability (their Fig. 5); this is compared with the
flux form 1/G^2 of the screen.
"""

import mpmath as mp

from common import FX19E, X19E, pinned_json

mp.mp.dps = 40


def kerr_kappa(a):
    a = mp.mpf(a)
    rp = 1 + mp.sqrt(1 - a * a)
    rm = 1 - mp.sqrt(1 - a * a)
    return (rp - rm) / (2 * (rp * rp + a * a))


def boltzmann():
    gains = pinned_json(X19E, FX19E + "kerr_gains_own.json")
    rows = []
    for label, spin in gains["spins"].items():
        kappa = kerr_kappa(spin["a"])
        for mode, rec in spin["modes"].items():
            m = int(mode.split(",")[1])
            for s in list(rec["samples"]) + [rec["band_max"], rec["near_bottom"], rec["near_corotation"]]:
                wt = abs(mp.mpf(s["omega"]) - m * mp.mpf(spin["Omega_H"]))
                G = mp.mpf(s["gain"])
                absR = mp.e ** (-mp.pi * wt / kappa)
                rez = mp.tanh(mp.pi * wt / (2 * kappa))
                rows.append({"key": f"{label}|{mode}", "fraction": s["fraction"],
                             "loop": float(G * absR), "lnG_over_exponent": float(mp.log(G) / (mp.pi * wt / kappa)),
                             "ReZ_equiv": float(rez), "D_need": float((G - 1) / (G + 1)),
                             "abs_R": float(absR)})
    band = [r for r in rows if r["fraction"] not in (0.05, 0.999999)]
    worst = max(rows, key=lambda r: r["lnG_over_exponent"])
    return {
        "rows": len(rows),
        "all_pass_screen": all(r["loop"] <= 1 for r in rows),
        "max_loop": max(r["loop"] for r in rows),
        "max_lnG_over_exponent": worst["lnG_over_exponent"], "worst_key": worst["key"],
        "worst_fraction": worst["fraction"],
        "min_ReZ_equiv_over_D_need": min(r["ReZ_equiv"] / r["D_need"] for r in rows),
        "abs_R_range_on_interior_samples": [min(r["abs_R"] for r in band), max(r["abs_R"] for r in band)],
        "interior_samples": len(band),
    }


def maggio_threshold():
    """Flux form of the screen: |R|^2 <= 1/G^2. Largest band gain from X19E."""
    gains = pinned_json(X19E, FX19E + "kerr_gains_own.json")
    gmax = max(rec["band_max"]["gain"] for spin in gains["spins"].values() for rec in spin["modes"].values())
    return {"largest_band_gain": gmax, "flux_threshold_1_over_G2": 1 / gmax ** 2,
            "absorbed_fraction_needed": 1 - 1 / gmax ** 2,
            "MPF_scalar_l1_threshold_abs_R2": 0.996,
            "contact_0.003_abs_R2": ((1 - 0.003) / (1 + 0.003)) ** 2}


@mp.workdps(40)
def run():
    return {"boltzmann": boltzmann(), "maggio_pani_ferrari": maggio_threshold(),
            "membrane": {"eta_times_16piG": 1, "Z": 1, "R": 0}}


if __name__ == "__main__":
    import json
    print(json.dumps(run(), indent=1))
