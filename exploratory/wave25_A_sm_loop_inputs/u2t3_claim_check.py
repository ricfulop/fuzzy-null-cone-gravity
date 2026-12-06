#!/usr/bin/env python3
"""Wave 25 Lane A, Unit 2: diagnostic check of the frozen U2-T3 pass text.

The frozen gate (unit2_design_gate.json, commit f3b687e) asks that the per-species h gamma -> f fbar
discontinuity vanish linearly in beta = sqrt(1 - 4 m^2/s) at threshold and match a known logarithmic
structure at large s/m^2. This script evaluates the helicity-resolved integrand of unit2_hgamma_port at
threshold and at high energy, and records whether those two pass conditions hold as written.

It is a diagnostic, not a gate verdict. It edits no gate file and applies no amendment.

Conventions: m = 1, kappa = e = Q = N_c = 1. For one helicity combination,
  G = int_{-1}^{1} dc Tr[(p1slash + m) Gamma (p2slash - m) Gammabar],   S = beta * G / s,   s = 4 E^2.
Then sigma_combo / (kappa^2 e^2) = S_combo / (32 pi).
Classes: same = mean of (+1,+2) and (-1,-2), |J_z| = 1; opp = mean of (+1,-2) and (-1,+2), |J_z| = 3;
avg = (same + opp) / 2, the unpolarised value.

Run from this folder:
  python3 -I -B u2t3_claim_check.py --write
"""
import hashlib
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import mpmath as mp

import unit2_hgamma_port as hp

SCHEMA = "wave25-A-u2t3-claim-check/1"
SHA_SCHEMA = "wave25-A-sha256/1"
RESULTS_FILE = "u2t3_claim_check_results.json"
SHA_FILE = "u2t3_claim_check_results.sha256.json"
GATE_FILE = "unit2_design_gate.json"
DPS_THRESHOLD = 60
DPS_UV = 40
THRESHOLD_BETAS = ("1e-2", "1e-3", "1e-4")
UV_R = ("1e2", "1e3", "1e4", "1e5", "1e6")
COMBOS = ("same_a", "same_b", "opp_a", "opp_b")
WEIGHTS_BASE = (1, 1, 1, 1)
# diagram weights (A, B, C, D); each mutation must move at least one headline number
MUTATIONS = {
    "drop_D": (1, 1, 1, 0),
    "flip_D": (1, 1, 1, -1),
    "flip_C": (1, 1, -1, 1),
    "double_C": (1, 1, 2, 1),
    "flip_A": (-1, 1, 1, 1),
    "flip_B": (1, -1, 1, 1),
}
I = mp.mpc(0, 1)


def dumps_strict(obj):
    return json.dumps(obj, indent=2, sort_keys=True, allow_nan=False, ensure_ascii=False) + "\n"


def _s(x):
    return mp.nstr(x, 30)


def pols():
    """Circular photon polarisations e_+ = (e_x + i e_y)/sqrt2 and e_- = (e_x - i e_y)/sqrt2."""
    r2 = mp.sqrt(2)
    e_p = [mp.mpf(0), 1 / r2, I / r2, mp.mpf(0)]
    e_m = [mp.mpf(0), 1 / r2, -I / r2, mp.mpf(0)]
    return e_p, e_m


def combo_table():
    """Photon along +z, graviton along -z. Helicity-2 tensors: e_-(x)e_- for +2, e_+(x)e_+ for -2."""
    e_p, e_m = pols()
    t_pp = hp.tensor(e_p, e_p)  # graviton helicity -2 along -z
    t_mm = hp.tensor(e_m, e_m)  # graviton helicity +2 along -z
    return {
        "same_a": (e_p, t_mm),  # (lam_gamma, lam_h) = (+1, +2), |J_z| = 1
        "same_b": (e_m, t_pp),  # (-1, -2), |J_z| = 1
        "opp_a": (e_p, t_pp),  # (+1, -2), |J_z| = 3
        "opp_b": (e_m, t_mm),  # (-1, +2), |J_z| = 3
    }


def kin_beta(beta, c):
    """On-shell kinematics with m = 1 written in beta, so no sqrt(1 - 4/r) cancellation at threshold."""
    energy = 1 / mp.sqrt(1 - beta ** 2)
    p = beta * energy
    st = mp.sqrt(1 - c ** 2)
    z = mp.mpf(0)
    kin = {
        "k1": [energy, z, z, energy],
        "k2": [energy, z, z, -energy],
        "p1": [energy, p * st, z, p * c],
        "p2": [energy, -p * st, z, -p * c],
    }
    return kin, energy


def breakpoints(beta):
    """Quadrature breakpoints clustered at the endpoints c = +-1, where the propagator peaks sit at high energy."""
    d = 1 - beta
    pts = {mp.mpf(-1), mp.mpf(0), mp.mpf(1)}
    for j in range(7):
        x = 1 - mp.mpf(10) ** j * d
        if -1 < x < 1:
            pts.add(x)
            pts.add(-x)
    return sorted(pts)


def G_combo(beta, name, weights=WEIGHTS_BASE):
    eg, tensor = combo_table()[name]
    m = mp.mpf(1)

    def integrand(c):
        kin, _ = kin_beta(beta, c)
        return mp.re(hp.squared(hp.amplitude(kin, eg, tensor, m, weights=weights), kin, m))

    return mp.quad(integrand, breakpoints(beta))


def S_values(beta, weights=WEIGHTS_BASE):
    _, energy = kin_beta(beta, mp.mpf("0.5"))
    s = 4 * energy ** 2
    combos = {name: beta * G_combo(beta, name, weights) / s for name in COMBOS}
    same = (combos["same_a"] + combos["same_b"]) / 2
    opp = (combos["opp_a"] + combos["opp_b"]) / 2
    return {"same": same, "opp": opp, "avg": (same + opp) / 2, "combos": combos}


def linear_vs_helicity(beta=mp.mpf("0.8"), c=mp.mpf("0.3")):
    """Sum over the linear photon and TT graviton basis versus the helicity basis (must agree)."""
    kin, _ = kin_beta(beta, c)
    m = mp.mpf(1)
    lin = mp.mpf(0)
    for e in (hp.EX, hp.EY):
        for t in hp.graviton_tt_basis().values():
            lin += mp.re(hp.squared(hp.amplitude(kin, e, t, m), kin, m))
    hel = mp.mpf(0)
    for e, t in combo_table().values():
        hel += mp.re(hp.squared(hp.amplitude(kin, e, t, m), kin, m))
    return lin, hel


def _uv_beta(r):
    return mp.sqrt(1 - 4 / mp.mpf(r))


def build_results():
    gate_bytes = _read_bytes(os.path.join(HERE, GATE_FILE))
    gate = json.loads(gate_bytes.decode("utf-8"))
    task = next(t for t in gate["tasks"] if t["id"] == "U2-T3")

    mp.mp.dps = DPS_THRESHOLD
    lin, hel = linear_vs_helicity()
    rel = abs(lin - hel) / abs(lin)

    threshold_vals = {}
    threshold = []
    for b in THRESHOLD_BETAS:
        beta = mp.mpf(b)
        v = S_values(beta)
        threshold_vals[b] = (beta, v)
        threshold.append({
            "beta": b,
            "S_same": _s(v["same"]),
            "S_opp": _s(v["opp"]),
            "S_avg": _s(v["avg"]),
            "S_same_over_beta_cubed": _s(v["same"] / beta ** 3),
            "S_opp_over_beta_fifth": _s(v["opp"] / beta ** 5),
            "S_avg_over_beta": _s(v["avg"] / beta),
            "same_pair_asymmetry": _s(v["combos"]["same_a"] - v["combos"]["same_b"]),
            "opp_pair_asymmetry": _s(v["combos"]["opp_a"] - v["combos"]["opp_b"]),
        })
    lo_beta, lo = threshold_vals["1e-3"]
    hi_beta, hi = threshold_vals["1e-4"]
    ln10 = mp.log(10)
    exponents = {
        "beta_pair": ["1e-3", "1e-4"],
        "same": _s(mp.log(lo["same"] / hi["same"]) / ln10),
        "opp": _s(mp.log(lo["opp"] / hi["opp"]) / ln10),
        "avg": _s(mp.log(lo["avg"] / hi["avg"]) / ln10),
    }

    mp.mp.dps = DPS_UV
    uv_vals = {}
    uv = []
    for r in UV_R:
        v = S_values(_uv_beta(r))
        uv_vals[r] = v
        uv.append({"r": r, "S_same": _s(v["same"]), "S_opp": _s(v["opp"]), "S_avg": _s(v["avg"])})

    def slope(r1, r2):
        return (uv_vals[r2]["opp"] - uv_vals[r1]["opp"]) / mp.log(mp.mpf(r2) / mp.mpf(r1))

    d1 = slope("1e4", "1e5")
    d2 = slope("1e5", "1e6")

    headline_base = {
        "S_same_over_beta_cubed_1e-3": _s(lo["same"] / lo_beta ** 3),
        "S_opp_over_beta_fifth_1e-3": _s(lo["opp"] / lo_beta ** 5),
        "S_opp_1e4": _s(uv_vals["1e4"]["opp"]),
        "S_avg_1e4": _s(uv_vals["1e4"]["avg"]),
    }

    mutations = {}
    for name, w in MUTATIONS.items():
        mp.mp.dps = DPS_THRESHOLD
        mv_th = S_values(lo_beta, w)
        mp.mp.dps = DPS_UV
        mv_uv = S_values(_uv_beta("1e4"), w)
        mutations[name] = {
            "weights_ABCD": list(w),
            "S_same_over_beta_cubed_1e-3": _s(mv_th["same"] / lo_beta ** 3),
            "S_opp_over_beta_fifth_1e-3": _s(mv_th["opp"] / lo_beta ** 5),
            "S_opp_1e4": _s(mv_uv["opp"]),
            "S_avg_1e4": _s(mv_uv["avg"]),
        }

    threshold_linear = bool(abs(mp.mpf(exponents["avg"]) - 1) <= mp.mpf("1e-3"))
    uv_stabilised = bool(abs(d2 / d1 - 1) <= mp.mpf("0.1"))
    met = threshold_linear and uv_stabilised

    return {
        "schema": SCHEMA,
        "unit": "U2-T3",
        "status": ("DIAGNOSTIC: evaluates the frozen pass text as written. Not a gate verdict. "
                   "No gate file edited, no amendment applied."),
        "conventions": {
            "fermion_mass_m": "1",
            "kappa": "1",
            "e": "1",
            "Q": "1",
            "N_c": "1",
            "integrand": ("G = int_{-1}^{1} dc Tr[(p1slash+m) Gamma (p2slash-m) Gammabar] for one helicity "
                          "combination; photon and normalised graviton helicity tensors from unit2_hgamma_port"),
            "S_definition": "S = beta * G / s with s = 4E^2 = 4/(1-beta^2)",
            "sigma_relation": "sigma_combo / (kappa^2 e^2) = S_combo / (32 pi)",
            "sigma_unpol_relation": ("for kappa = 2/M_P (reduced Planck mass) and e^2 = 4 pi alpha: "
                                     "sigma_unpol = alpha * S_avg / (2 M_P^2)"),
            "helicity_classes": {
                "same": "mean of (+1,+2) and (-1,-2), |J_z| = 1",
                "opp": "mean of (+1,-2) and (-1,+2), |J_z| = 3",
                "avg": "(same + opp) / 2",
            },
            "precision_digits": {"threshold": DPS_THRESHOLD, "uv": DPS_UV},
        },
        "frozen_gate": {
            "file": GATE_FILE,
            "sha256": hashlib.sha256(gate_bytes).hexdigest(),
            "status": gate["status"],
            "task": "U2-T3",
            "pass_text": task["pass"],
            "fail_text": task["fail"],
            "edited_by_this_check": False,
        },
        "linear_vs_helicity": {
            "beta": "0.8",
            "c": "0.3",
            "linear_basis_sum": _s(lin),
            "helicity_basis_sum": _s(hel),
            "rel_diff": _s(rel),
        },
        "threshold": threshold,
        "threshold_exponents": exponents,
        "uv": uv,
        "uv_log_slope": {
            "d_1e4_1e5": _s(d1),
            "d_1e5_1e6": _s(d2),
            "ratio_d2_over_d1": _s(d2 / d1),
        },
        "headline_base": headline_base,
        "mutations": mutations,
        "frozen_pass_text_evaluation": {
            "threshold_linear_in_beta": threshold_linear,
            "uv_stabilised_log_slope": uv_stabilised,
            "frozen_pass_text_met": met,
            "frozen_outcome_if_run": "PASS_CRITERIA_MET_NOT_A_VERDICT" if met else "FAIL",
            "rule": ("threshold linear iff |exponent_avg - 1| <= 1e-3; "
                     "UV log slope stabilised iff |d_1e5_1e6 / d_1e4_1e5 - 1| <= 0.1"),
        },
    }


def _read_bytes(path):
    with open(path, "rb") as fh:
        return fh.read()


def main(argv):
    results = build_results()
    text = dumps_strict(results)
    data = text.encode("utf-8")
    if "--write" in argv:
        with open(os.path.join(HERE, RESULTS_FILE), "wb") as fh:
            fh.write(data)
        record = {
            "schema": SHA_SCHEMA,
            "file": RESULTS_FILE,
            "bytes": len(data),
            "sha256": hashlib.sha256(data).hexdigest(),
        }
        with open(os.path.join(HERE, SHA_FILE), "wb") as fh:
            fh.write(dumps_strict(record).encode("utf-8"))
    else:
        sys.stdout.write(text)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
