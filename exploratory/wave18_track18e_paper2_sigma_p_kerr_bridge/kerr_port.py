"""Task 4 and the Kerr part of Task 6: map Paper II cost frequency to the Kerr port k_lm = omega - m Omega_H.

Conventions (17E, inherited): M = 1, e^(-i omega t), k_lm = omega - m Omega_H,
R = (1 - Z)/(1 + Z), L = B_lm(k) R(k) e^(i tau k); gain screen over 0 < omega < m Omega_H,
i.e. the superradiant band -m Omega_H < k < 0.

Inputs (copied with provenance, see provenance.md):
  inputs/echo_template_7ae8031.json      remnant parameters and the 16E echo window,
  inputs/bh_grid_a0p69_7ae8031.json,     16E's validated s = -2 Teukolsky grids (2,2),
  inputs/bh_grid_a0p79_7ae8031.json,
  inputs/principle_results_582dc8e.json  17E barrier gains for (2,2), (2,1), (3,3).

Cost-to-port maps nu = lambda * k (decision D12): r_+, the areal radius R_A = sqrt(2 r_+),
the modular/Rindler unit 1/(2 pi T_H), and the stress map sqrt(s/pi)/(2 pi T_H).
The derived Paper II wall on the port band is lossless, Z = i X with X real (report Sec. 4),
so |R_w| = 1 and |L| = |B_lm| there.
Output: data/kerr_port.json
"""

from __future__ import annotations

import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import model  # noqa: E402
import sigma_impls as si  # noqa: E402

GM_SUN_OVER_C2_M = 1476.625  # IAU 2015 nominal G M_sun / c^2 in metres
L_PLANCK_M = 1.616255e-35  # CODATA 2018
CHANNELS = {"2,2": 2, "2,1": 1, "3,3": 3}
E0 = 3.0
CRIT_SPIN_BRACKET = (0.748, 0.7495)
CRIT_SPIN_NUMERICAL = 0.7487853773095445  # X17E spin_scan_results.json (7ad0669)
SPIN_GRID = [0.1, 0.3, 0.5, 0.6, 0.65, 0.69, 0.7, 0.74, 0.748, CRIT_SPIN_NUMERICAL, 0.7495, 0.75, 0.79, 0.8,
             0.85, 0.9, 0.95, 0.99]


def kerr(a: float) -> dict:
    root = math.sqrt(1.0 - a * a)
    rp, rm = 1.0 + root, 1.0 - root
    return {"a": a, "r_plus": rp, "r_minus": rm, "Omega_H": a / (2.0 * rp),
            "T_H": (rp - rm) / (8.0 * math.pi * rp), "R_A": math.sqrt(2.0 * rp)}


def area_entropy(M_msun: float, a: float) -> float:
    """s = A/(4 l_P^2) = pi R_A^2 / l_P^2 (Paper II Eq. (area)), physical units."""
    Mg = M_msun * GM_SUN_OVER_C2_M
    RA = kerr(a)["R_A"] * Mg
    return math.pi * RA * RA / (L_PLANCK_M * L_PLANCK_M)


def maps(kp: dict, s: float) -> dict:
    lam_mod = 1.0 / (2.0 * math.pi * kp["T_H"])
    return {"r_plus": kp["r_plus"], "areal_radius": kp["R_A"], "modular": lam_mod,
            "blueshift_stress": math.sqrt(s / math.pi) * lam_mod}


def windows(kp: dict, m: int, omega220=None, echo_band=(0.03, 2.399616822086344)) -> dict:
    mo = m * kp["Omega_H"]
    out = {"gain_band": [-mo, 0.0], "echo_window": [echo_band[0] - mo, echo_band[1] - mo]}
    if omega220 is not None:
        re, im = omega220
        out["ringdown_220"] = [re - 3 * abs(im) - mo, re + 3 * abs(im) - mo]
    return out


def kmax(win: list) -> float:
    return max(abs(win[0]), abs(win[1]))


def gain_from_grid(path: str, mOmega: float) -> dict:
    d = json.load(open(path))
    best, w_at = 0.0, None
    for r in d["rows"]:
        if 0.0 < r["omega"] < mOmega:
            v = math.hypot(*r["R_bh"])
            if v > best:
                best, w_at = v, r["omega"]
    return {"sup_abs_R_bh": best, "omega_at_sup": w_at, "n_band_points": sum(1 for r in d["rows"] if 0 < r["omega"] < mOmega)}


def derived_wall_demo(gain_grid_path: str, mOmega: float, lam: float) -> dict:
    """Illustrative derived wall Z = i c Sigma_P(lam k) with c = 1 on the 2,2 gain band.

    Uses the full-rule toy at N = 32, g = 0.08, B = 6 for several B_ext. Shows |R_w| = 1
    to rounding on the band (Sigma_P is real there) and that the reactive phase does not
    converge as B_ext grows (no Paper II counterterm)."""
    d = json.load(open(gain_grid_path))
    band = [r for r in d["rows"] if 0.0 < r["omega"] < mOmega]
    ks = np.array([r["omega"] - mOmega for r in band])
    Rbh = np.array([complex(*r["R_bh"]) for r in band])
    rows = []
    for Bx in (26, 60, 160):
        mC = model.build_C(32, Bx, "0.08", "full")
        sig = si.pole_sum_np(mC["E"], mC["V2"], 6.0, lam * ks + 0j)
        X = sig.real
        Z = 1j * sig  # exact zero imaginary input; Re Z = -Im Sigma = 0 on the band
        Rw = (1 - Z) / (1 + Z)
        L_abs = np.abs(Rbh) * np.abs(Rw)
        rows.append({"B_ext": float(Bx), "max_abs_Re_Z": float(np.max(np.abs(Z.real))),
                     "max_abs_absRw_minus_1": float(np.max(np.abs(np.abs(Rw) - 1.0))),
                     "X_at_band_ends": [float(X[0]), float(X[-1])],
                     "arg_Rw_at_band_mid_rad": float(np.angle(Rw[len(Rw) // 2])),
                     "sup_abs_L": float(L_abs.max())})
    return {"B": 6.0, "lambda": lam, "c": 1.0, "rows": rows}


def main() -> dict:
    tmpl = json.load(open(os.path.join(HERE, "inputs", "echo_template_7ae8031.json")))
    pr = json.load(open(os.path.join(HERE, "inputs", "principle_results_582dc8e.json")))
    grids = {"GW150914": os.path.join(HERE, "inputs", "bh_grid_a0p69_7ae8031.json"),
             "GW190519_153544": os.path.join(HERE, "inputs", "bh_grid_a0p79_7ae8031.json")}
    events = {}
    for ev, rem in tmpl["remnants"].items():
        a = rem["a"]
        kp = kerr(a)
        assert abs(kp["r_plus"] - rem["r_plus"]) < 1e-12 and abs(2 * kp["Omega_H"] - rem["m_Omega_H"]) < 1e-12
        assert abs(kp["T_H"] - rem["T_H"]) < 1e-12
        s_src = area_entropy(rem["Mf_source_Msun"], a)
        s_det = area_entropy(rem["M_detector_Msun"], a)
        lam = maps(kp, s_src)
        chans = {}
        for ch, m in CHANNELS.items():
            win = windows(kp, m, rem["omega_220"] if ch == "2,2" else None, tuple(rem["template_frequency_band"]))
            per = {}
            for wname, wv in win.items():
                km = kmax(wv)
                per[wname] = {"k_range": wv, "max_abs_k": km}
                for mname, lv in lam.items():
                    zmax = lv * km
                    per[wname][mname] = {
                        "nu_max": zmax,
                        "z_max_vacuum_convention": zmax,
                        "z_max_carrier_convention": E0 + zmax,
                        "Q_c_vacuum": zmax / s_src,
                        "Q_c_carrier": (E0 + zmax) / s_src,
                        "inside_probe_gap_below_E0": bool(zmax < E0),
                        "below_pair_threshold_6p5": bool(zmax < 6.5),
                    }
            gain = pr[ev][ch]["numerical_barrier_gain"]
            chans[ch] = {"m": m, "m_Omega_H": m * kp["Omega_H"], "windows": per,
                         "barrier_gain_17E": gain,
                         "ohmic_window_17E": pr[ev][ch]["ohmic_open_interval_numerical"],
                         "derived_gamma": 0.0,
                         "derived_abs_Rw_on_band": 1.0,
                         "derived_sup_abs_L": gain,
                         "gain_screen": "FAIL" if gain > 1.0 else "PASS",
                         "classical_null_sup_abs_L": 0.0}
        g22 = gain_from_grid(grids[ev], 2 * kp["Omega_H"])
        chans["2,2"]["gain_from_16E_grid"] = g22
        events[ev] = {"a": a, "kerr": kp, "s_source_frame": s_src, "s_detector_frame": s_det,
                      "log10_s_source": math.log10(s_src), "lambda": lam, "channels": chans,
                      "Q_probe_retention": E0 / s_src}
    # classical-port null through the same Cayley map
    Z = 1.0 + 0j
    R_null = (1 - Z) / (1 + Z)
    # spin dependence across the critical spin (2,2 gain band; both remnant masses)
    spin_rows = []
    for a in SPIN_GRID:
        kp = kerr(a)
        row = {"a": a, "r_plus": kp["r_plus"], "m_Omega_H_22": 2 * kp["Omega_H"], "T_H": kp["T_H"],
               "side_of_critical_bracket": ("below" if a < CRIT_SPIN_BRACKET[0] else
                                            "inside" if a <= CRIT_SPIN_BRACKET[1] else "above"),
               "derived_gamma_22": 0.0, "gain_screen_22": "FAIL (superradiance: b > 1 for every a > 0)"}
        for ev, M in (("GW150914", tmpl["remnants"]["GW150914"]["Mf_source_Msun"]),
                      ("GW190519_153544", tmpl["remnants"]["GW190519_153544"]["Mf_source_Msun"])):
            s = area_entropy(M, a)
            lam = maps(kp, s)
            km_gain = 2 * kp["Omega_H"]
            km_echo = kmax([0.03 - km_gain, 2.399616822086344 - km_gain])
            row[ev] = {"log10_s": math.log10(s),
                       "nu_max_gain_by_map": {k: v * km_gain for k, v in lam.items()},
                       "nu_max_echo_by_map": {k: v * km_echo for k, v in lam.items()},
                       "max_Q_c_over_maps_windows": max(max(v * km_gain, v * km_echo) for v in lam.values()) / s,
                       "max_Q_c_geometric_maps": max(max(v * km_gain, v * km_echo) for k, v in lam.items()
                                                     if k != "blueshift_stress") / s}
        spin_rows.append(row)
    demo = derived_wall_demo(grids["GW150914"], 2 * kerr(0.69)["Omega_H"], kerr(0.69)["R_A"])
    out = {"schema": "wave18_track18e_kerr_port_v1",
           "conventions": "M = 1, e^(-i omega t), k_lm = omega - m Omega_H, R = (1-Z)/(1+Z), L = B R e^(i tau k)",
           "constants": {"GM_sun_over_c2_m": GM_SUN_OVER_C2_M, "l_Planck_m": L_PLANCK_M},
           "critical_spin_bracket": list(CRIT_SPIN_BRACKET), "critical_spin_numerical": CRIT_SPIN_NUMERICAL,
           "events": events, "classical_null_R": abs(R_null), "spin_scan": spin_rows,
           "derived_wall_demo_GW150914_22": demo}
    allQ = [w[mn]["Q_c_carrier"] for e in events.values() for c in e["channels"].values()
            for w in c["windows"].values() for mn in ("r_plus", "areal_radius", "modular", "blueshift_stress")]
    geoQ = [w[mn]["Q_c_carrier"] for e in events.values() for c in e["channels"].values()
            for w in c["windows"].values() for mn in ("r_plus", "areal_radius", "modular")]
    out["max_Q_c_all_maps"] = max(allQ)
    out["max_Q_c_geometric_maps"] = max(geoQ)
    with open(os.path.join(HERE, "data", "kerr_port.json"), "w") as fh:
        json.dump(out, fh, indent=1, allow_nan=False)
    return out


if __name__ == "__main__":
    res = main()
    for ev, e in res["events"].items():
        print(ev, "log10 s", round(e["log10_s_source"], 3), {k: round(v, 4) if v < 1e6 else v for k, v in e["lambda"].items()})
        for ch, c in e["channels"].items():
            print("  ", ch, "b", c["barrier_gain_17E"], c["gain_screen"],
                  {w: round(c["windows"][w]["max_abs_k"], 4) for w in c["windows"]},
                  "nu_max(modular, echo)", round(c["windows"]["echo_window"]["modular"]["nu_max"], 3))
        print("   2,2 grid gain", e["channels"]["2,2"]["gain_from_16E_grid"])
    print("max Q_c all maps", res["max_Q_c_all_maps"], "geometric", res["max_Q_c_geometric_maps"])
    for r in res["derived_wall_demo_GW150914_22"]["rows"]:
        print(r)
