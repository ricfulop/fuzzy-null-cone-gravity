#!/usr/bin/env python3
"""Probe 4: GWOSC echo templates GW190519_153544 and GW200208_222617.

Independent pieces (no audited module imported):
  * Leaver continued-fraction Kerr QNM (s=-2, l=m=2, n=0) with the spheroidal
    angular eigenvalue solved by its own continued fraction;
  * Kerr equatorial proper-distance wall and tortoise-coordinate echo delay,
    plus the photon-orbit (barrier) offset that the audited delay omits;
  * event parameters read directly from the SHA-pinned GWOSC event JSON;
  * spectral content of the two committed template CSV files;
  * an own Welch-PSD, frequency-domain matched filter and off-source p-value
    using the committed template CSV as the waveform under test.

Usage: python3 p4_gwosc_independent.py   (writes p4_gwosc_results.json, about 1 min)
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import subprocess
from pathlib import Path

import h5py
import numpy as np
from scipy.optimize import brentq
from scipy.signal import welch
from scipy.signal.windows import tukey

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
OUT = HERE / "p4_gwosc_results.json"
CACHE = Path(os.environ.get("QG_DATA_CACHE", "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/observational_datasets_cache"))
GATE6 = "90ccf207dba76260721ac9f98326e2b9e073a5d5"
G6DIR = "exploratory/wave14_gate5_6_noncl_ikkt_and_cosmology"
MSUN_S = 4.925490947641267e-6        # G Msun / c^3
MSUN_M = 1476.6250385                # G Msun / c^2
LPLANCK = 1.616255e-35

AUDITED = {
    "GW190519_153544": {"spin": 0.82, "f220_hz": 133.30264832830463, "delay_s": 0.7304573918409061, "p": 0.1506849315068493,
                        "detector_mass": 145.0, "spin_controls": {0.79: (129.14754345052268, 0.6994956610637876, 0.1506849315068493)}},
    "GW200208_222617": {"spin": 0.83, "f220_hz": 193.05997268802236, "delay_s": 0.5158708817023315, "p": 0.9452054794520548,
                        "detector_mass": 101.26, "spin_controls": {0.57: (155.66059131543562, 0.40909026278438876, 0.821917808219178),
                                                                     0.97: (252.0081793224607, 0.9444956225873262, 0.2647058823529412)}},
}


# ---------------------------------------------------------------- Leaver QNM (units 2M = 1)
def cf(alpha, beta, gamma, depth=400):
    """beta0 - alpha0 gamma1 / (beta1 - alpha1 gamma2 / (beta2 - ...)) by backward recursion."""
    val = beta(depth)
    for n in range(depth - 1, -1, -1):
        val = beta(n) - alpha(n) * gamma(n + 1) / val
    return val


def angular_A(a, w, s=-2, m=2, A0=4.0):
    k1, k2 = abs(m - s) / 2, abs(m + s) / 2
    c = a * w
    def f(A):
        al = lambda n: -2 * (n + 1) * (n + 2 * k1 + 1)
        be = lambda n: (n * (n - 1) + 2 * n * (k1 + k2 + 1 - 2 * c)
                        - (2 * c * (2 * k1 + s + 1) - (k1 + k2) * (k1 + k2 + 1)) - (c * c + s * (s + 1) + A))
        ga = lambda n: 2 * c * (n + k1 + k2 + s)
        return cf(al, be, ga, 150)
    A = complex(A0)
    for _ in range(60):
        h = 1e-7 * max(1.0, abs(A))
        fa = f(A); d = (f(A + h) - fa) / h
        step = fa / d
        A -= step
        if abs(step) < 1e-14 * max(1, abs(A)):
            break
    return A


def radial_cf(a, w, A, s=-2, m=2):
    b = math.sqrt(1 - 4 * a * a)
    X = w / 2 - a * m
    c0 = 1 - s - 1j * w - 2j / b * X
    c1 = -4 + 2j * w * (2 + b) + 4j / b * X
    c2 = s + 3 - 3j * w - 2j / b * X
    c3 = w * w * (4 + 2 * b - a * a) - 2 * a * m * w - s - 1 + (2 + b) * 1j * w - A + (4 * w + 2j) / b * X
    c4 = s + 1 - 2 * w * w - (2 * s + 3) * 1j * w - (4 * w + 2j) / b * X
    al = lambda n: n * n + (c0 + 1) * n + c0
    be = lambda n: -2 * n * n + (c1 + 2) * n + c3
    ga = lambda n: n * n + (c2 - 3) * n + c4 - c2 + 2
    return cf(al, be, ga, 600)


def qnm(aM, w_guess, A_guess):
    """Mode with a/M = aM; returns (M omega, A). Secant iteration in omega."""
    a = aM / 2
    def F(w):
        A = angular_A(a, w, A0=A_guess)
        return radial_cf(a, w, A), A
    w0, w1 = complex(w_guess), complex(w_guess) * (1 + 1e-4)
    f0, _ = F(w0)
    for _ in range(80):
        f1, A1 = F(w1)
        w2 = w1 - f1 * (w1 - w0) / (f1 - f0)
        w0, f0, w1 = w1, f1, w2
        if abs(w1 - w0) < 1e-13:
            break
    _, A = F(w1)
    return w1 / 2, A           # M omega = (2M omega)/2


def qnm_table(spins):
    """Continuation from Schwarzschild."""
    out = {}
    w, A = 0.7473433688 - 0.1779246314j, 4.0
    grid = sorted(set([round(x, 4) for x in list(np.linspace(0, 0.97, 98)) + list(spins)]))
    for aM in grid:
        Mw, A = qnm(aM, w, A)
        w = 2 * Mw
        out[aM] = (Mw, A)
    return out


def bcw_220(aM):
    return 1.5251 - 1.1568 * (1 - aM) ** 0.1292


# ---------------------------------------------------------------- echo geometry
def kerr(aM):
    rp = 1 + math.sqrt(1 - aM * aM); rm = 1 - math.sqrt(1 - aM * aM)
    return rp, rm


def tortoise_dr(dr, aM):
    """Kerr tortoise coordinate r*(r+ + dr) (M = 1), written in dr to avoid cancellation at Planckian dr."""
    rp, rm = kerr(aM)
    return rp + dr + 2 * rp / (rp - rm) * math.log(dr / 2) - 2 * rm / (rp - rm) * math.log((rp - rm + dr) / 2)


def echo_delay_independent(m_src, z, aM):
    rp, rm = kerr(aM)
    ell = LPLANCK / (m_src * MSUN_M)             # proper distance in units of the source-frame M
    # equatorial proper distance: ell = int_{r+}^{r} r'/sqrt((r'-r+)(r'-r-)) dr' ~ 2 r+ sqrt(dr/(r+-r-))
    dr = (rp - rm) * (ell / (2 * rp)) ** 2
    rstar_wall = tortoise_dr(dr, aM)
    # co-rotating equatorial photon orbit as the barrier location
    rph = 2 * (1 + math.cos(2 / 3 * math.acos(-aM)))
    rstar_ph = tortoise_dr(rph - rp, aM)
    mdet_s = m_src * (1 + z) * MSUN_S
    return {"delay_rstar0_s": -2 * rstar_wall * mdet_s, "delay_from_photon_orbit_s": 2 * (rstar_ph - rstar_wall) * mdet_s,
            "rstar_wall_M": rstar_wall, "rstar_photon_orbit_M": rstar_ph, "M_det_s": mdet_s}


# ---------------------------------------------------------------- data access
def sha_file(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def supplement():
    raw = subprocess.run(["git", "-C", str(REPO), "show", f"{GATE6}:{G6DIR}/gwosc_supplement.json"],
                         capture_output=True, check=True).stdout
    return json.loads(raw)


def template(name):
    raw = subprocess.run(["git", "-C", str(REPO), "show", f"{GATE6}:{G6DIR}/{name}_template.csv"],
                         capture_output=True, check=True).stdout.decode()
    rows = [l.split(",") for l in raw.splitlines() if l and not l.startswith("#")]
    arr = np.array(rows, dtype=float)
    return arr[:, 0], arr[:, 1] + 1j * arr[:, 2]


def read_strain(p):
    with h5py.File(p, "r") as f:
        ds = f["strain/Strain"]
        x = np.asarray(ds, dtype=float)
        dt, t0 = float(ds.attrs["Xspacing"]), float(ds.attrs["Xstart"])
        names = [n.decode() for n in f["quality/simple/DQShortnames"][:]]
        mask = np.asarray(f["quality/simple/DQmask"][:])
        data_ok = bool(np.all(mask & (1 << names.index("DATA"))))
    return x, dt, t0, data_ok


def matched_filter(strain, dt, merger_idx, tmpl, band, nperseg_s=4.0, alpha=0.1, gate=False):
    n = len(strain)
    fs = 1 / dt
    strain = strain.copy()
    if gate:
        # inverse-Tukey gate: zero +-0.1 s around the merger with 0.1 s tapers on each side
        g = np.ones(n)
        half, taper = int(0.1 / dt), int(0.1 / dt)
        lo, hi = merger_idx - half, merger_idx + half
        ramp = 0.5 * (1 + np.cos(np.linspace(0, np.pi, taper)))
        g[lo - taper:lo] = ramp
        g[lo:hi] = 0
        g[hi:hi + taper] = ramp[::-1]
        strain *= g
    # PSD from data excluding +-2 s around the merger
    guard = int(2 / dt)
    pieces = [strain[: max(merger_idx - guard, 0)], strain[merger_idx + guard:]]
    psds, weights = [], []
    for p in pieces:
        if len(p) >= int(nperseg_s / dt):
            f_, P = welch(p, fs=fs, nperseg=int(nperseg_s / dt), noverlap=int(nperseg_s / dt) // 2, window="hann")
            psds.append(P); weights.append(len(p))
    psd = np.average(psds, axis=0, weights=weights)
    freqs = np.fft.rfftfreq(n, dt)
    S = np.interp(freqs, f_, psd)
    win = tukey(n, alpha)
    D = np.fft.rfft(strain * win) * dt
    H = np.fft.rfft(tmpl) * dt
    sel = (freqs >= band[0]) & (freqs <= band[1])
    df = freqs[1] - freqs[0]
    integrand = np.where(sel, D * np.conj(H) / S, 0)
    # complex SNR time series via one-sided inverse transform (quadrature phase maximisation)
    full = np.zeros(n, complex)
    full[: len(integrand)] = integrand
    z = 4 * np.fft.ifft(full) * n * df
    sigma = math.sqrt(4 * np.sum(np.where(sel, abs(H) ** 2 / S, 0)) * df)
    return z / sigma


def scan(name, spin, mfin, zred, gps, paths, nperseg_s=4.0, alpha=0.1, gate=False):
    t_over_M, h = template(name)
    mdet_s = mfin * (1 + zred) * MSUN_S
    f220 = bcw_220(spin) / (2 * math.pi * mdet_s)
    from_audit_delay = echo_delay_independent(mfin, zred, spin)["delay_rstar0_s"]
    delay = from_audit_delay
    half = max(0.05, 0.12 * delay) + 0.011
    band = (max(25.0, 0.55 * f220), min(600.0, 1.6 * f220))
    zs, n_ref, dt_ref = [], None, None
    for det in ("H1", "L1"):
        x, dt, t0, ok = read_strain(paths[det])
        assert ok and abs(dt - 1 / 4096) < 1e-12
        n = len(x)
        merger_idx = int(round((gps - t0) / dt))
        # template sampled with its peak at index 0 (circular), real part only as in the audited filter
        ts = (np.arange(n) - (n // 2)) * dt
        tm = t_over_M * mdet_s
        hr = np.interp(ts, tm, h.real, left=0.0, right=0.0)
        hr = np.roll(hr, -(n // 2))
        z = matched_filter(x, dt, merger_idx, hr, band, nperseg_s, alpha, gate)
        zs.append(z)
        n_ref, dt_ref = n, dt
        t_merge = gps - t0
    zs = np.array(zs)
    width = int(math.ceil(half / dt_ref))
    def stat(center_s):
        c = int(round(center_s / dt_ref))
        idx = np.arange(c - width, c + width + 1)
        return float(np.max(np.sum(abs(zs[:, idx]) ** 2, axis=0)))
    on = stat(t_merge + delay)
    step = max(0.25, 2 * half + 0.025)
    offs = np.r_[np.arange(-12.0, -2.0, step), np.arange(4.0, 12.0, step)]
    bg = np.array([stat(t_merge + delay + o) for o in offs])
    p = (1 + np.sum(bg >= on)) / (1 + len(bg))
    # near-merger controls: pre-merger windows that cannot contain an echo but share the loud-merger neighbourhood
    near_c = np.arange(-1.6, -0.35, step)
    near = np.array([stat(t_merge + c) for c in near_c])
    near_p = [(1 + int(np.sum(bg >= v))) / (1 + len(bg)) for v in near]
    return {"f220_bcw_hz": f220, "delay_s": delay, "band_hz": list(band), "on_source_stat": on, "n_background": int(len(bg)),
            "background_95": float(np.quantile(bg, 0.95, method="higher")), "p_value": float(p),
            "near_merger_control_offsets_s": near_c.tolist(), "near_merger_control_p": near_p,
            "background_median": float(np.median(bg))}


def template_spectrum(name, spin, qnm_Mw):
    t, h = template(name)
    dt = t[1] - t[0]
    n = 4096
    spec = np.abs(np.fft.rfft(h.real, n))
    w = 2 * np.pi * np.fft.rfftfreq(n, dt)          # angular frequency in 1/M
    k = int(np.argmax(spec))
    centroid = float(np.sum(w * spec ** 2) / np.sum(spec ** 2))
    return {"samples": len(t), "dt_over_M": float(dt), "t_range_M": [float(t[0]), float(t[-1])],
            "peak_index_t_over_M": float(t[int(np.argmax(abs(h)))]),
            "spectral_peak_Momega": float(w[k]), "power_centroid_Momega": centroid,
            "leaver_Momega_220": float(qnm_Mw.real), "bcw_Momega_220": bcw_220(spin),
            "two_Omega_H": float(spin / (1 + math.sqrt(1 - spin * spin))),
            "finite": bool(np.all(np.isfinite(h)))}


def main():
    spins = [0.0, 0.57, 0.7, 0.79, 0.82, 0.83, 0.85, 0.9, 0.92, 0.97]
    tab = qnm_table(spins)
    res = {"probe": "P4 GWOSC templates", "imports_from_audited_code": 0}
    checks = {"schwarzschild_Momega": [tab[0.0][0].real, tab[0.0][0].imag],
              "literature_schwarzschild": [0.37367168, -0.08896232],
              "a0.9_Momega": [tab[0.9][0].real, tab[0.9][0].imag], "literature_a0.9": [0.67161, -0.06486]}
    res["qnm_validation"] = checks
    res["qnm_220"] = {str(a): {"Momega_re": tab[a][0].real, "Momega_im": tab[a][0].imag, "bcw_re": bcw_220(a),
                               "bcw_rel_err": bcw_220(a) / tab[a][0].real - 1} for a in spins if a > 0}
    supp = supplement()
    events = {}
    for name, info in AUDITED.items():
        ent = supp[name]
        paths = {k: CACHE / v["rel_path"] for k, v in ent.items()}
        shas = {k: sha_file(p) == ent[k]["sha256"] for k, p in paths.items()}
        meta = json.loads(paths["meta"].read_text())
        ev = next(iter(meta["events"].values()))
        pe = [v for v in ev["parameters"].values() if v.get("pipeline_type") == "pe" and v.get("is_preferred")][0]
        mfin, zred, gps = ev["final_mass_source"], ev["redshift"], ev["GPS"]
        spin = info["spin"]
        mdet = mfin * (1 + zred)
        Mw = tab[round(spin, 4)][0]
        f_leaver = Mw.real / (2 * math.pi * mdet * MSUN_S)
        d = echo_delay_independent(mfin, zred, spin)
        row = {"sha_ok": shas, "catalog": ev["catalog.shortName"], "gps": gps,
               "params_from_pinned_json": {"m1": ev["mass_1_source"], "m2": ev["mass_2_source"], "final_mass": mfin,
                                           "final_spin_pe_preferred": pe.get("final_spin"),
                                           "final_spin_interval": [pe.get("final_spin", 0) + pe.get("final_spin_lower", 0),
                                                                   pe.get("final_spin", 0) + pe.get("final_spin_upper", 0)],
                                           "luminosity_distance_Mpc": ev["luminosity_distance"], "redshift": zred,
                                           "network_snr": ev["network_matched_filter_snr"], "chi_eff": ev["chi_eff"]},
               "audited_spin_used": spin, "detector_mass": mdet, "audited_detector_mass": info["detector_mass"],
               "f220_leaver_hz": f_leaver, "f220_bcw_hz": bcw_220(spin) / (2 * math.pi * mdet * MSUN_S),
               "audited_f220_hz": info["f220_hz"], "f220_bcw_vs_leaver_rel": bcw_220(spin) / Mw.real - 1,
               "tau220_ms": -1e3 * mdet * MSUN_S / Mw.imag,
               "delay": d, "audited_delay_s": info["delay_s"],
               "template_spectrum": template_spectrum(name, spin, Mw)}
        sc = scan(name, spin, mfin, zred, gps, paths)
        sc["audited_p"] = info["p"]
        row["independent_matched_filter"] = sc
        grid = []
        for nps in (1.0, 2.0, 4.0, 8.0):
            for al in (0.08, 0.1):
                for gate in (False, True):
                    g = scan(name, spin, mfin, zred, gps, paths, nps, al, gate)
                    grid.append({"nperseg_s": nps, "tukey_alpha": al, "merger_gate": gate, "p": g["p_value"],
                                 "on_source_stat": g["on_source_stat"], "background_95": g["background_95"],
                                 "near_merger_control_p": g["near_merger_control_p"]})
        row["matched_filter_sensitivity"] = grid
        row["p_range_over_grid"] = [min(r["p"] for r in grid), max(r["p"] for r in grid)]
        ctrl = {}
        for s_c, (fa, da, pa) in info["spin_controls"].items():
            Mwc = tab[round(s_c, 4)][0]
            ctrl[str(s_c)] = {"f220_bcw_hz": bcw_220(s_c) / (2 * math.pi * mdet * MSUN_S), "audited_f220_hz": fa,
                              "f220_leaver_hz": Mwc.real / (2 * math.pi * mdet * MSUN_S),
                              "delay_s": echo_delay_independent(mfin, zred, s_c)["delay_rstar0_s"], "audited_delay_s": da,
                              "audited_p": pa}
        row["spin_controls"] = ctrl
        events[name] = row
    res["events"] = events
    OUT.write_text(json.dumps(res, indent=2, allow_nan=False) + "\n")
    print(json.dumps(res, indent=1)[:9000])


if __name__ == "__main__":
    main()
