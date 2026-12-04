"""K2: the MMNS de Sitter candidate 'aule' (arXiv:2406.13751 Section 5.4) from the public data.

Re-derived here: Hodge numbers and favorability (our Batyrev code), the flux D3
charge -M.K, the mobile D3 count, V_str, g^X, m_3/2 from the stored AdS energy,
the W0 window the M02 band needs.  Read (not re-derived): the stored mass spectra,
the smallest potent curve volume, the Einstein-frame volumes.
"""
from __future__ import annotations

import math

import numpy as np

import data_sources as ds
import toric

MP_GEV = 2.435e18


def record(name="aule"):
    df = ds.mmns_frame("mmns_dS")
    return df[df["name"] == name].iloc[0]


def run(name="aule"):
    r = record(name)
    P = [tuple(int(x) for x in p) for p in np.asarray(r["points"])]
    Q = [tuple(int(x) for x in p) for p in np.asarray(r["dual points"])]
    h11, h21 = toric.hodge_numbers(P, Q)
    fi = toric.facet_interior_points(P)
    n_rays = len(P) - 1 - len(fi)
    M = [int(x) for x in np.asarray(r["M vector"])]
    K = [int(x) for x in np.asarray(r["K vector"])]
    mk = -sum(a * b for a, b in zip(M, K))  # MMNS convention: Q_flux = -M.K (Eq. 5.51)
    Q_O = 2 + h11 + h21  # MMNS Section 4.1 (ii): orientifold with Q_O = 2 + h11 + h21 (stated, not re-derived)
    g_s = float(r["gs"])
    W0 = abs(complex(r["W0"]))
    V_E_dS = float(np.asarray(r["corrected CY volume dS"])[0])
    V_E_AdS = float(np.asarray(r["corrected CY volume AdS"])[0])
    V_str_dS = V_E_dS * g_s**1.5
    km = np.asarray(r["km mass spectrum in Hubble units"], dtype=float)
    cs = np.asarray(r["csm mass spectrum in Hubble units"], dtype=float)
    kmA = np.asarray(r["km mass spectrum in units of 1/lAdS"], dtype=float)
    csA = np.asarray(r["csm mass spectrum in units of 1/lAdS"], dtype=float)
    V_AdS = float(r["V AdS"])
    V_dS = float(r["V dS"])
    m32_over_MP = math.sqrt(abs(V_AdS) / 3.0)
    # ||Omega||^2 from |V_F| = (3/16) g_s W0^2 / (V_E^2 ||Omega||^2) (MMNS Eq. B.2) at the AdS precursor
    W0_susy = abs(complex(r["SUSY W0"]))
    gs_susy = float(r["SUSY gs"])
    omega2 = 3.0 / 16.0 * gs_susy * W0_susy**2 / (V_E_AdS**2 * abs(V_AdS))
    out = {
        "name": name, "h11": h11, "h21": h21, "n_rays": n_rays, "favorable": n_rays == h11 + 4,
        "M": M, "K": K, "Q_flux": mk, "Q_O_stated": Q_O, "N_D3_mobile": (Q_O - mk) / 2.0,
        "g_s": g_s, "W0": W0, "gsM": float(r["gsM"]), "M_conifold": int(round(float(r["gsM"]) / g_s)),
        "zcf": abs(complex(r["zcf"])),
        "V_E_dS": V_E_dS, "V_str_dS": V_str_dS,
        "gX_ours": g_s * Q_O / V_str_dS ** (2.0 / 3.0),
        "gX_table7": 0.177, "g_omega_max_table7": 0.363,
        "t_min_potent": float(r["smallest potent curve volume"]),
        "min_mass_dS_over_H": float(min(km.min(), cs.min())),
        "n_masses_dS": int(km.size + cs.size),
        "min_mass_AdS_times_L": float(min(kmA.min(), csA.min())),
        "V_AdS": V_AdS, "V_dS": V_dS,
        "m32_over_MP": m32_over_MP, "m32_GeV": m32_over_MP * MP_GEV,
        "H_dS_GeV": math.sqrt(V_dS / 3.0) * MP_GEV,
        "omega2": omega2,
        "c_uplift": float(r["c uplift"]),
    }
    # W0 window for the M02 band: m_3/2/M_P = sqrt(g_s) W0 / (4 V_E ||Omega||)  (MMNS Eq. B.1)
    lo, hi = 1e10 / MP_GEV, 1e12 / MP_GEV
    pref = 4 * V_E_AdS * math.sqrt(omega2) / math.sqrt(gs_susy)
    out["W0_window_at_this_geometry"] = [pref * lo, pref * hi]
    out["W0_window_check_m32"] = math.sqrt(gs_susy) * W0_susy / (4 * V_E_AdS * math.sqrt(omega2))
    return out


def w0_window_grid():
    """W0 needed for m_3/2 = 1e10 and 1e12 GeV over a grid of (V_E, g_s, ||Omega||^2)."""
    rows = []
    for V_E in (1e3, 1e4, 1e5, 1e6):
        for g_s in (0.01, 0.04, 0.1, 0.3):
            for om2 in (1.0, 40.0):
                pref = 4 * V_E * math.sqrt(om2) / math.sqrt(g_s)
                rows.append({"V_E": V_E, "g_s": g_s, "omega2": om2,
                             "W0_for_1e10GeV": pref * 1e10 / MP_GEV, "W0_for_1e12GeV": pref * 1e12 / MP_GEV})
    return rows


if __name__ == "__main__":
    import json
    import time
    from pathlib import Path

    t0 = time.process_time()
    res = run()
    res["w0_window_grid"] = w0_window_grid()
    res["cpu_seconds"] = round(time.process_time() - t0, 1)
    out = Path(__file__).resolve().parent / "results" / "k2_aule.json"
    out.write_text(json.dumps(res, indent=1, allow_nan=False) + "\n")
    print("k2 cpu", res["cpu_seconds"])
