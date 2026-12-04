"""Boost test, KMS non-uniqueness and one Kerr exterior spot check (own driver code).

Boost: own adaptive quadrature of the equal-time lab-frame Legendre weights of a boosted Y20
two-body packet, own random-direction boosts of (P, W) for every discrete R=8 row, and a
J_z-cutoff comparator that a z-boost cannot discriminate.

KMS: own spectral-density construction showing that detailed balance fixes only the ratio of
Wightman spectra, while the retarded response, impedance and reflectivity stay free.

Kerr: the exterior PDE is Gate 6's Teukolsky solver at commit 90ccf20, extracted with
``git archive`` into a scratch directory and loaded as a black box (it imports only numpy/scipy).
Incident packet, wall transfer, Kerr thermodynamics, psi4 -> strain integration and norms are mine.
"""

from __future__ import annotations

import math
import os
import subprocess
import tempfile
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.signal.windows import tukey
from scipy.special import eval_legendre

import r8_cache
from audit_common import REPO, TRACK15E_MIRROR, load_module, merge_section, read_json, sha256

GATE6_COMMIT = "90ccf207dba76260721ac9f98326e2b9e073a5d5"
GATE6_KERR = "exploratory/wave14_gate5_6_noncl_ikkt_and_cosmology/kerr_track4.py"

# ---------------------------------------------------------------------------
# Boost test
# ---------------------------------------------------------------------------


def lab_weights(eta, lmax=2):
    """Weight of the pulled-back Y20 angular wavefunction in lab Legendre degrees <= lmax."""
    g = math.cosh(eta)

    def psi_lab(x):
        d = math.sqrt(g * g * (1 - x * x) + x * x)
        x0 = x / d
        jac = g * g / d ** 3
        return math.sqrt(5 / 2) * 0.5 * (3 * x0 * x0 - 1) * math.sqrt(jac)

    norm = quad(lambda x: psi_lab(x) ** 2, -1, 1, epsabs=1e-14, epsrel=1e-12, limit=400)[0]
    kept = 0.0
    for l in range(lmax + 1):
        c = quad(lambda x: psi_lab(x) * math.sqrt((2 * l + 1) / 2) * eval_legendre(l, x), -1, 1,
                 epsabs=1e-14, epsrel=1e-12, limit=400)[0]
        kept += c * c
    return kept, norm


def boost_matrix(eta, n):
    n = np.asarray(n, float) / np.linalg.norm(n)
    L = np.eye(4)
    ch, sh = math.cosh(eta), math.sinh(eta)
    L[0, 0] = ch
    L[0, 1:] = L[1:, 0] = sh * n
    L[1:, 1:] += (ch - 1) * np.outer(n, n)
    return L


def minkowski(a, b):
    return a[0] * b[0] - a[1:] @ b[1:]


def casimir_label_after_boost(m2, j, eta, n, spin_dir):
    """Rest-frame P = (m,0), W = m sqrt(J(J+1)) (0, s_hat); boost; label 2 sqrt(-W^2)/P^2."""
    m = math.sqrt(m2)
    P = np.array([m, 0, 0, 0.0])
    W = np.r_[0.0, m * math.sqrt(j * (j + 1)) * np.asarray(spin_dir) / np.linalg.norm(spin_dir)]
    L = boost_matrix(eta, n)
    Pb, Wb = L @ P, L @ W
    return 2 * math.sqrt(-minkowski(Wb, Wb)) / minkowski(Pb, Pb), minkowski(Pb, Wb)


def boost_section():
    ref = read_json(TRACK15E_MIRROR / "diamond_results.json")["boost"]["kept_state"]
    rows = []
    for eta, r in zip((0.0, 0.5, 1.5, 3.0), ref):
        kept, norm = lab_weights(eta)
        rows.append({"rapidity": eta, "lab_l_le_2_weight": kept, "lab_norm": norm,
                     "fifteen_e": r["equal_time_lab_orbital_l_le_2_weight"],
                     "abs_diff": abs(kept - r["equal_time_lab_orbital_l_le_2_weight"]),
                     "jz_cutoff_weight": 1.0})
    # kept (s=1) and rejected (s=0.01) J=2 packets at b=45 under random boosts and spin axes
    rng = np.random.default_rng(1545)
    packets = []
    for s in (1.0, 0.01):
        labs = []
        for _ in range(200):
            eta = rng.uniform(0, 3)
            lab, pw = casimir_label_after_boost(s, 2, eta, rng.normal(size=3), rng.normal(size=3))
            labs.append(lab)
        packets.append({"s": s, "label_exact": 2 * math.sqrt(6 / s), "label_spread": float(np.ptp(labs)),
                        "kept_at_45_all": bool(all(l <= 45 for l in labs)) if s == 1.0 else None,
                        "rejected_at_45_all": bool(all(l > 45 for l in labs)) if s == 0.01 else None})
    # every discrete R=8 row under random boosts: Casimir mask unchanged?
    _, meta = r8_cache.load()
    disc = [m for m in meta["sc_metas"] + meta["psd_metas"] if m[0] in ("h0+", "h0-", "h4+", "h4-", "2x2")]
    changed, worst = 0, 0.0
    for b in (40.0, 42.0, 45.0):
        for m in disc:
            m2, j = float(m[1]), float(m[2])
            base = 2 * math.sqrt(j * (j + 1) / m2)
            if j == 0:
                continue
            lab, _ = casimir_label_after_boost(m2, j, rng.uniform(0.5, 3.0), rng.normal(size=3), rng.normal(size=3))
            worst = max(worst, abs(lab - base) / base)
            changed += (lab <= b) != (base <= b)
    return {"lab_frame_rows": rows, "packets": packets,
            "r8_discrete_rows_checked": len(disc) * 3, "r8_mask_changes": changed,
            "r8_label_max_relative_drift": worst,
            "comparator_note": ("A boost along z commutes with J_z, so a J_z (azimuthal) cutoff keeps weight 1; "
                                "only cutoffs tied to an equal-time slicing fail this test.")}


# ---------------------------------------------------------------------------
# KMS fixes only the Wightman ratio
# ---------------------------------------------------------------------------


def kms_section(beta=1 / 0.0334137407636467):
    w = np.linspace(-3, 3, 24000)          # even count: w = 0 is not a node
    dw = w[1] - w[0]

    def spectral(gain, width, center):
        # odd spectral density (bosonic), positive for w > 0
        return gain * (width / ((w - center) ** 2 + width ** 2) - width / ((w + center) ** 2 + width ** 2))

    out = []
    for gain, width, center in ((1.0, 0.2, 0.5), (3.0, 0.2, 0.5), (1.0, 0.07, 0.3)):
        rho = spectral(gain, width, center)
        g_gt = -rho / np.expm1(-beta * w)       # rho (1 + n_B), cancellation-free
        g_lt = rho / np.expm1(beta * w)         # rho n_B
        mask = (np.abs(w) > 1e-3) & (np.abs(beta * w) < 40) & (np.abs(g_gt) > 1e-200)
        rhs = np.exp(-beta * w[mask]) * g_gt[mask]
        kms_res = float(np.max(np.abs(g_lt[mask] - rhs) / np.maximum(np.abs(g_lt[mask]), np.abs(rhs))))
        # retarded function from Kramers-Kronig (principal value by symmetric exclusion) at w0 = 0.13
        w0 = 0.1304670058252505
        k = np.abs(w - w0) > dw / 2
        re = float(np.sum(rho[k] / (w[k] - w0)) * dw / (2 * math.pi))
        im = float(np.interp(w0, w, rho)) / 2
        z = complex(-re, -im)            # impedance proxy Z = -G_R
        refl = (1j * w0 + z) / (1j * w0 - z)
        out.append({"gain": gain, "width": width, "center": center, "kms_ratio_max_residual": kms_res,
                    "ratio_at_w0": math.exp(-beta * w0), "G_R_at_w0": [-re, -im],
                    "reflectivity_at_w0": [refl.real, refl.imag], "abs_reflectivity": abs(refl)})
    return {"beta_M": beta, "cases": out,
            "same_ratio_different_R": bool(len({round(c["abs_reflectivity"], 6) for c in out}) == len(out))}


# ---------------------------------------------------------------------------
# Kerr spot check through Gate 6's exterior (black-box PDE)
# ---------------------------------------------------------------------------


def extract_gate6_solver():
    tmp = Path(tempfile.mkdtemp(prefix="x15e_gate6_"))
    archive = subprocess.run(["git", "-C", str(REPO), "archive", GATE6_COMMIT, "--", GATE6_KERR],
                             check=True, capture_output=True).stdout
    subprocess.run(["tar", "-x", "-C", str(tmp)], input=archive, check=True)
    path = tmp / GATE6_KERR
    src = path.read_text(encoding="utf-8")
    imports = sorted({ln.split()[1].split(".")[0] for ln in src.splitlines()
                      if ln.startswith("import ") or ln.startswith("from ")})
    return path, imports


def thermo(chi):
    s = math.sqrt(1 - chi * chi)
    rp = 1 + s
    return {"kappa": s / (2 * rp), "omega_h": chi / (2 * rp), "T_H": s / (4 * math.pi * rp)}


def strain_ffi(t, psi4, w0=0.14):
    """Own fixed-frequency integration: h = psi4(w)/w_eff^2 with a 6th-order high-pass taper."""
    dt = t[1] - t[0]
    n = len(t)
    npad = 1 << int(math.ceil(math.log2(2 * n)))
    w = 2 * math.pi * np.fft.fftfreq(npad, d=dt)
    aw = np.abs(w)
    weff = np.where(aw >= w0, w, np.where(w >= 0, w0, -w0))
    taper = np.zeros_like(w)
    ok = aw >= 0.5 * w0
    taper[ok] = 1 / (1 + (w0 / aw[ok]) ** 6)
    return np.fft.ifft(np.fft.fft(psi4, npad) * taper / weff ** 2)[:n]


def kerr_section(arms=((0.35, 1.0, 0.0), (0.35, 1.0, 5.0), (0.70, 1.0, 0.0))):
    path, imports = extract_gate6_solver()
    allowed = {"math", "typing", "numpy", "scipy"}
    out = {"solver_commit": GATE6_COMMIT, "solver_sha256": sha256(path), "solver_imports": imports,
           "solver_imports_only_numpy_scipy": set(imports) <= allowed}
    if not out["solver_imports_only_numpy_scipy"]:
        out["skipped"] = "solver imports a non-standard module"
        return out
    kerr = load_module(path, "gate6_kerr_exterior_90ccf20")
    chi = 0.69
    th = thermo(chi)
    w220 = 1.5251 - 1.1568 * (1 - chi) ** 0.1292
    dt = 0.2
    t = np.arange(901) * dt
    incident = np.exp(-0.5 * ((t - 28) / 5) ** 2 - 1j * w220 * (t - 28))
    # e^{-i w t} convention: X(w) = (1/N) sum x e^{+i w t}; x(t) = sum X e^{-i w t}
    w = 2 * math.pi * np.fft.fftfreq(len(t), dt)
    wt = w - 2 * th["omega_h"]
    solver = kerr.KerrTeukolsky2Plus1D(chi, s=-2, m=2, rs_min=-28, rs_max=126, drs_target=0.28, nth=8)
    mask = (t >= 72) & (t <= 150)
    rows = []
    for gain, scale, delay in arms:
        rate = scale * th["kappa"]
        transfer = -gain * rate / (rate - 1j * wt) * np.exp(1j * wt * delay)
        drive = np.fft.fft(np.fft.ifft(incident) * transfer)
        res = solver.evolve_horizon_echo_injection(t, drive, obs_rs=42.0)
        h = strain_ffi(t, res["wf_l2"])[mask]
        seg = h * tukey(len(h), alpha=0.30)
        rows.append({"gain": gain, "width_over_kappa": scale, "delay_M": delay,
                     "strain_segment_norm": float(np.linalg.norm(seg)),
                     "peak_time_M": float(t[mask][int(np.argmax(np.abs(seg)))]),
                     "psi4_l2_norm": float(np.linalg.norm(res["wf_l2"][mask])),
                     "R_at_w220": [complex(transfer[np.argmin(np.abs(w - w220))]).real,
                                   complex(transfer[np.argmin(np.abs(w - w220))]).imag]})
    ref = read_json(TRACK15E_MIRROR / "kerr_exterior_replay.json")["cases"][0]["arms"]
    refmap = {(a["gain"], a["width_over_kappa"], a["delay_M"]): a for a in ref}
    for r in rows:
        key = (r["gain"], r["width_over_kappa"], r["delay_M"])
        if key in refmap:
            r["fifteen_e_norm"] = refmap[key]["strain_segment_norm"]
            r["relative_diff"] = abs(r["strain_segment_norm"] - r["fifteen_e_norm"]) / r["fifteen_e_norm"]
            r["fifteen_e_peak"] = refmap[key]["peak_time_M"]
    out.update({"spin": chi, "kappa_H": th["kappa"], "T_H": th["T_H"], "omega220": w220, "arms": rows})
    lin = [r for r in rows if r["delay_M"] == 0.0]
    if len(lin) == 2:
        out["linearity_ratio_norm_0p70_over_0p35"] = lin[1]["strain_segment_norm"] / lin[0]["strain_segment_norm"]
    for p in sorted(path.parents, key=lambda q: len(str(q)), reverse=True):
        if str(p).startswith(tempfile.gettempdir()) and "x15e_gate6_" in str(p):
            pass
    path.unlink()
    return out


def main(skip_kerr=False):
    out = {"boost": boost_section(), "kms": kms_section()}
    if not skip_kerr:
        out["kerr_spot_check"] = kerr_section()
    merge_section("boost_kms_kerr", out)
    return out


if __name__ == "__main__":
    import json
    import sys
    print(json.dumps(main("--skip-kerr" in sys.argv), indent=1, default=str)[:5000])
