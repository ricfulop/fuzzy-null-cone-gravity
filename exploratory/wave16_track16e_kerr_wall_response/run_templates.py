"""Echo template driver: writes echo_template.json (strict JSON) for the l = m = 2 channel of the
GW150914 and GW190519_153544 remnants, for every wall family in wall_model.family_catalog and every
epsilon in echo.EPSILONS.

Per parameter set: ergoregion stability (sup |R_bh R_w| on the superradiant band, growth estimate when
it exceeds one) and the first three echoes (delay, amplitude, phase, match against a shifted copy of the
prompt ringdown, rms ratio, transfer function at Re w_220).  All numbers are in units of the remnant
mass M (G = c = 1) unless the key ends in _s (seconds, detector frame).
"""
from __future__ import annotations

import json
import math
import sys
import time

import numpy as np

import echo
import kerr_core as kc
import wall_model as wm

QNM_GUESS = {"GW150914": 0.528 - 0.0812j, "GW190519_153544": 0.585 - 0.0757j}
OUT = "echo_template.json"


def status_of(st, echoes):
    if all(e["amplitude"] == 0.0 for e in echoes):
        return "no_echo"
    if st.get("ergoregion_unstable"):
        return "unstable_ergoregion"
    return "valid"


def leading_delay_range_s(info, eps):
    """2 |r*_w| over the GWTC 90% spin and final-mass intervals (detector frame, z fixed at its median)."""
    vals = []
    for a in info["a_90"]:
        for Mf in info["Mf_90"]:
            vals.append(2 * abs(float(kc.rstar_wall(eps, a))) * (1 + info["z"]) * Mf * echo.G_MSUN_S)
    return [min(vals), max(vals)]


def build(names=None):
    names = names or list(echo.REMNANTS)
    doc = {
        "schema": "wave16_track16e_echo_template_v1",
        "status_note": "derived family of templates, not a prediction; parameters are free (see caveats)",
        "units": "geometric units of the remnant mass M unless the key ends in _s (seconds, detector frame)",
        "channel": {"s": -2, "l": 2, "m": 2},
        "conventions": {
            "time_dependence": "exp(-i w t + i m phi); h~(w) = Int h(t) exp(i w t) dt",
            "corotating_frequency": "wt = w - m Omega_H",
            "wall_location": "r_wall = r_plus (1 + epsilon); rstar_wall_M from kerr_core.rstar (r* = 0 reference)",
            "wall_reflectivity": "R_w = (1 - Z)/(1 + Z), Z = edge-mode impedance (wall_model.py)",
            "exterior_basis": "Teukolsky flux-normalised; horizon reflection R_bh_c = sgn(wt) R_bh (decisions D07)",
            "coupled_field": "the edge-mode bath couples to the s = -2 Teukolsky near-horizon field in the flux-normalised "
                             "basis (a modelling choice; see caveats and data/convention_check.json)",
            "validation_files": ["data/qnm_validation.json", "data/greybody_validation.json", "data/zmax_validation.json",
                                 "data/holdout_errors.json", "data/convention_check.json", "data/wall_checks.json"],
            "transfer_n": "K_n = T_bh R_bh^(n-1) (R_w exp(-2 i wt rstar_w))^n",
            "source_closure": "symmetric source: horizon-going pulse = prompt ringdown h0(w) = taper(w) i/(w - w_220)",
            "taper": "Planck taper (0.03, 0.12, 1.6, 2.4)",
            "fit": "cross-correlation of h0 with echo n; amplitude*exp(i phase) = <h0(t - delay), h_n>/<h0, h0>",
            "match": "|<h0(t - delay), h_n>| / (|h0| |h_n|); 1 = undistorted copy",
            "rms_ratio": "|h_n| / |h0|",
        },
        "caveats": [
            "The edge-mode model gives a family; every listed parameter is free. No Paper II principle fixes it.",
            "Echo phases are locked to the delay: phase_n = phase_n0 + 2 n m Omega_H rstar_w (mod 2 pi), i.e. "
            "d phase_n / d delay_n = -m Omega_H (about -0.40 rad/M for GW150914, -0.49 rad/M for GW190519). "
            "rstar_w = (2 r+/(r+ - r-)) ln(epsilon) + O(1), so the phase is free unless ln(epsilon) is known to better "
            "than about 0.5, or the delay is measured to better than about 2 M.",
            "Absolute phases and O(1-10) M delay offsets depend on which master field the edge modes couple to "
            "(Teukolsky vs Regge-Wheeler at a = 0: phase differences of 0.9-2.0 rad, delay offsets 0.8-8 M); "
            "the rms ratios |h_n|/|h0| agree to 2e-8 absolute (data/convention_check.json).",
            "Amplitudes use the symmetric-source closure; a different horizon-going source changes them.",
            "Parameter sets with status unstable_ergoregion have sup |R_bh R_w| > 1 on the superradiant band: "
            "the stationary echo template is not a physical late-time signal there.",
            "Spin and mass are GWTC medians; leading_delay_s_90_range propagates the 90% intervals into 2|rstar_w| only.",
            "Echo evidence in LIGO data is inconclusive (published p-values do not reproduce: 0.041 vs 0.151 for GW190519); "
            "this template does not claim a detection.",
        ],
        "epsilons": list(echo.EPSILONS),
        "remnants": {},
        "parameter_sets": [],
    }
    for name in names:
        t0 = time.time()
        info = echo.remnant_info(name)
        a = info["a"]
        bh = echo.BHInterp(info["grid"])
        w220, qinfo = kc.qnm_leaver(a, 2, 2, guess=QNM_GUESS[name], nterms=300, dps=25)
        eng = echo.EchoEngine(bh, w220)
        doc["remnants"][name] = {
            "a": a, "a_90": info["a_90"], "Mf_source_Msun": info["Mf_source"], "Mf_90_Msun": info["Mf_90"],
            "z": info["z"], "M_detector_Msun": info["M_det_Msun"], "sec_per_M_detector": info["sec_per_M_detector"],
            "gwtc_source": info["source"], "r_plus": info["r_plus"], "r_minus": info["r_minus"],
            "m_Omega_H": info["m_Omega_H"], "T_H": info["T_H"], "kappa": info["kappa"],
            "omega_220": [complex(w220).real, complex(w220).imag],
            "omega_220_cf_residual": float(abs(complex(qinfo["cf_residual"]))),
            "exterior_grid": "data/bh_grid_" + info["grid"] + ".json",
            "template_frequency_band": [float(eng.w[0]), float(eng.w[-1])], "frequency_step": eng.dw,
        }
        for fam in wm.family_catalog(info["T_H"]):
            for eps in echo.EPSILONS:
                rsw = float(kc.rstar_wall(eps, a))
                st = echo.stability(bh, fam, rsw)
                ech = eng.template(fam, rsw)
                for e in ech:
                    e["delay_s_detector"] = None if e["delay_M"] is None else e["delay_M"] * info["sec_per_M_detector"]
                pid = f"{name}|{fam.label()}|eps={eps:g}"
                doc["parameter_sets"].append({
                    "id": pid, "remnant": name, "family": fam.name, "label": fam.label(),
                    "params": {k: float(v) for k, v in fam.params.items()},
                    "free_parameters": fam.free_parameters() + ["epsilon"],
                    "epsilon": eps, "rstar_wall_M": rsw,
                    "leading_delay_s_90_range": leading_delay_range_s(info, eps),
                    "stability": st, "status": status_of(st, ech), "echoes": ech,
                })
        print(name, "done", round(time.time() - t0, 1), "s", flush=True)
    return doc


def _reject(c):
    raise ValueError("non-finite constant " + c)


def validate(doc):
    s = json.dumps(doc, allow_nan=False)
    back = json.loads(s, parse_constant=_reject)
    probs = []
    for ps in back["parameter_sets"]:
        if len(ps["echoes"]) != 3:
            probs.append((ps["id"], "echo count"))
        if ps["status"] == "no_echo":
            continue
        d = [e["delay_M"] for e in ps["echoes"]]
        if any(x is None for x in d) or not (0 < d[0] < d[1] < d[2]):
            probs.append((ps["id"], "delays not increasing"))
            continue
        for e in ps["echoes"]:
            if not (0 <= e["amplitude"] and 0 <= e["match"] <= 1 + 1e-9 and -math.pi <= e["phase_rad"] <= math.pi):
                probs.append((ps["id"], "range"))
        # leading-order delay check: echo n sits near n * 2 |rstar_w| (within O(100) M of prompt/potential offsets)
        lead = 2 * abs(ps["rstar_wall_M"])
        if abs(d[0] - lead) > 0.25 * lead + 60:
            probs.append((ps["id"], f"delay {d[0]:.1f} far from 2|r*_w| = {lead:.1f}"))
    return probs


if __name__ == "__main__":
    doc = build(sys.argv[1:] or None)
    probs = validate(doc)
    doc["validation"] = {"strict_json_roundtrip": True, "problems": [list(p) for p in probs],
                         "n_parameter_sets": len(doc["parameter_sets"]),
                         "status_counts": {s: sum(p["status"] == s for p in doc["parameter_sets"])
                                           for s in ("valid", "unstable_ergoregion", "no_echo")}}
    with open(OUT, "w") as fh:
        json.dump(doc, fh, indent=1, allow_nan=False)
    print(json.dumps(doc["validation"], indent=1))
