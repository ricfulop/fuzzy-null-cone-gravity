"""Dense epsilon scan and family spread (writes data/eps_scan.json and data/family_spread.json).

eps_scan: first-echo delay, amplitude and phase versus log10(1/epsilon) for Ohmic gamma = 0.1 and Drude
(gamma = 0.5, W = 1), both remnants; checks the delay-phase locking d phase_1 / d rstar_w = 2 m Omega_H.
family_spread: Ohmic gamma scan at epsilon = 1e-80 (first-echo amplitude, ergoregion stability window
gamma_min < gamma < 1/gamma_min with gamma_min = (s - 1)/(s + 1), s = sup |R_bh| on the superradiant band),
and the spread of first-echo amplitudes over all stable catalog sets at fixed epsilon.
"""
from __future__ import annotations

import json
import math

import numpy as np

import echo
import kerr_core as kc
import wall_model as wm
from run_templates import QNM_GUESS

LOG10_INV_EPS = np.linspace(5.0, 90.0, 35)


def engine_for(name):
    info = echo.remnant_info(name)
    bh = echo.BHInterp(info["grid"])
    w220, _ = kc.qnm_leaver(info["a"], 2, 2, guess=QNM_GUESS[name], nterms=300, dps=25)
    return info, bh, echo.EchoEngine(bh, w220)


def eps_scan():
    out = {}
    for name in echo.REMNANTS:
        info, bh, eng = engine_for(name)
        rows = []
        for fam in (wm.Ohmic(gamma=0.1), wm.Drude(gamma=0.5, W=1.0)):
            for L in LOG10_INV_EPS:
                eps = 10.0 ** (-L)
                rsw = float(kc.rstar_wall(eps, info["a"]))
                e1 = eng.template(fam, rsw, nmax=1)[0]
                rows.append({"family": fam.label(), "log10_inv_eps": float(L), "rstar_wall_M": rsw,
                             "delay_M": e1["delay_M"], "delay_s_detector": e1["delay_M"] * info["sec_per_M_detector"],
                             "amplitude": e1["amplitude"], "phase_rad": e1["phase_rad"]})
        # phase locking: unwrap phase_1 - 2 m Omega_H rstar_w and check it is constant along the scan
        lock = {}
        for lab in sorted({r["family"] for r in rows}):
            rr = [r for r in rows if r["family"] == lab]
            resid = np.angle(np.exp(1j * (np.array([r["phase_rad"] for r in rr]) -
                                         2 * info["m_Omega_H"] * np.array([r["rstar_wall_M"] for r in rr]))))
            resid = np.unwrap(resid)
            dly = np.array([r["delay_M"] for r in rr]) - 2 * np.abs([r["rstar_wall_M"] for r in rr])
            lock[lab] = {"phase_minus_2mOmegaH_rstar_range_rad": float(resid.max() - resid.min()),
                         "delay_minus_2abs_rstar_range_M": [float(dly.min()), float(dly.max())],
                         "amplitude_range": [float(min(r["amplitude"] for r in rr)),
                                             float(max(r["amplitude"] for r in rr))]}
        out[name] = {"m_Omega_H": info["m_Omega_H"], "sec_per_M_detector": info["sec_per_M_detector"],
                     "rows": rows, "locking": lock}
    return out


def family_spread(eps=1e-80):
    out = {"epsilon": eps}
    with open(echo.__file__.replace("echo.py", "echo_template.json")) as fh:
        tmpl = json.load(fh)
    for name in echo.REMNANTS:
        info, bh, eng = engine_for(name)
        rsw = float(kc.rstar_wall(eps, info["a"]))
        st0 = echo.stability(bh, wm.Ohmic(gamma=0.0), rsw)
        s = st0["sup_absL"]
        gmin = (s - 1.0) / (s + 1.0)
        A0 = eng.template(wm.Ohmic(gamma=0.0), rsw, nmax=1)[0]["amplitude"]
        gam = np.logspace(-4, 4, 161)
        amp_closed = A0 * np.abs(1 - gam) / (1 + gam)
        check = []
        for g in (1e-3, 0.03, 0.3, 3.0, 300.0):
            a_num = eng.template(wm.Ohmic(gamma=g), rsw, nmax=1)[0]["amplitude"]
            check.append({"gamma": g, "amplitude_numeric": a_num,
                          "amplitude_closed_form": float(A0 * abs(1 - g) / (1 + g))})
        sets = [p for p in tmpl["parameter_sets"] if p["remnant"] == name and p["epsilon"] == eps]
        stable = [p for p in sets if p["status"] == "valid"]
        out[name] = {"sup_abs_R_bh": s, "gamma_min": gmin, "gamma_max": 1.0 / gmin,
                     "eta_range_membrane": [1.0 / (16 * math.pi * (1.0 / gmin)), 1.0 / (16 * math.pi * gmin)],
                     "A1_neumann": A0, "gamma_grid": gam.tolist(), "A1_closed_form": amp_closed.tolist(),
                     "closed_form_check": check,
                     "max_closed_form_rel_err": max(abs(c["amplitude_numeric"] - c["amplitude_closed_form"]) /
                                                    c["amplitude_closed_form"] for c in check),
                     "stable_catalog_A1": {p["label"]: p["echoes"][0]["amplitude"] for p in stable},
                     "stable_catalog_A1_range": [min(p["echoes"][0]["amplitude"] for p in stable),
                                                 max(p["echoes"][0]["amplitude"] for p in stable)],
                     "stable_catalog_phase1_range_rad": [min(p["echoes"][0]["phase_rad"] for p in stable),
                                                         max(p["echoes"][0]["phase_rad"] for p in stable)]}
    return out


if __name__ == "__main__":
    es = eps_scan()
    with open("data/eps_scan.json", "w") as fh:
        json.dump(es, fh, indent=1, allow_nan=False)
    fs = family_spread()
    with open("data/family_spread.json", "w") as fh:
        json.dump(fs, fh, indent=1, allow_nan=False)
    for n in echo.REMNANTS:
        print(n, json.dumps(es[n]["locking"]))
        print(n, {k: fs[n][k] for k in ("sup_abs_R_bh", "gamma_min", "gamma_max", "eta_range_membrane",
                                         "max_closed_form_rel_err", "stable_catalog_A1_range")})
