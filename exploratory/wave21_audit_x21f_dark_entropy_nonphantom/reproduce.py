"""Audit X21F: independent reproduction for the cross-family audit of Track 21F.

Every number in report.md and audit_x21f_handoff.json is produced here.

* Exact symbolic checks (sympy, rational arithmetic) of 21F's FRW witnesses V2 and
  V3, the apparent-horizon identities, the CD postulated density, the Gate 3
  monotone trace, and the audit's global same-geometry witness. Written from the
  equations in 21F's report.md, not from 21F's reproduce.py.
* The 2x2 CD counterexample in closed form, plus a numerical illustration of the
  finite-dimensional recurrence argument.
* Numerical total-fluid (apparent-horizon) margins at 17F's C4 CPL points, fitted
  with A_L free (phenomenological fits, not detections).
* Lean compilation, axioms and live mutations of AuditX21F.lean.
* A replay of 21F's own suite from its pinned results commit, with handoff and
  report mutations.

Run from this folder: python3 reproduce.py  (python3 reproduce.py --figure also
redraws the figure).
"""
from __future__ import annotations

import hashlib
import io
import json
import math
import os
import pathlib
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile

import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parent
LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
LEAN_FILE = "AuditX21F.lean"
HANDOFF = "audit_x21f_handoff.json"
FIGURE_STEM = "fig_total_nec_margin"
SCRATCH = pathlib.Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4")
TRACK_MIRROR = SCRATCH / "wave21-track21f-dark-entropy-nonphantom-2026-12-03"
FIT_COPY = (SCRATCH / "wave19-audit-x19f-dr3-bao-and-derived-falsifiers-2026-12-03"
            / "inputs" / "wave17f_cosmo_fit_results.json")

ENVIRONMENT = {
    "OMP_NUM_THREADS": "2",
    "OPENBLAS_NUM_THREADS": "2",
    "MKL_NUM_THREADS": "2",
    "TORCH_NUM_THREADS": "4",
    "ELAN_OFFLINE": "1",
    "PYTHONDONTWRITEBYTECODE": "1",
}

BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
PREREG = "614a3afecb3e3740071c3f8f320e69e0b1695736"
RESULTS = "6fe0030efe723f712a532fefb483b6cde9c76b69"
QUARANTINED = ("c3c4dca", "a0a5f68", "417c8be")
AUDIT_BRANCH = "research/wave21-audit-x21f-dark-entropy-nonphantom-2026-12-03"
TRACK_BRANCH = "research/wave21-track21f-dark-entropy-nonphantom-2026-12-03"
TRACK_DIR = "exploratory/wave21_track21f_dark_entropy_nonphantom"
BRIEF_SHA256 = "385a04d95b217877ddec827f6154d02f2981ca88ecec9668ac96fd2cc33cf525"
TRACK_SHA256 = {
    "Prereg21F.lean": "c3c39834807fb4a407a17dc8d168dc18ff6dbe177dd41c83dd8d731338384812",
    "Sign21F.lean": "20dc76ece56eb2aeac0a11bf38e12d41da6d43d147b81f792b25d72e6616717c",
    "decisions.tsv": "a7d75819aee25c143f819fec35d0bf107563f0acb461b225142510458d162eb9",
    "handoff_21f.json": "20c1997ddc2b47a86e391a581217bdfb7a68c29d75460b54cbb8c05d865a2fb9",
    "prereg_21f.json": "7a9b9f8b1dc7a34880e19f18372ef47e13dd9a70ca7cc1fec263c7ee907e6f8a",
    "report.md": "5822200f2fe41c9662f237ba71a4e5701fdff5330150933c7c7392db00969bc0",
    "reproduce.py": "1635e0646d89dcd25504f22e1bf5317d3976a45e454ec84a88ff317c95b7f300",
    "test_21f.py": "d0b234a3f7651481823de42a9d60a3b782aff5328079ed1edb32f3e5a5ffd0d4",
}
FIT_SOURCE = {
    "commit": "7623682c05750d4c246947bbdcd9064ef79a4e57",
    "path": "exploratory/wave17_track17f_calibrated_echo_cosmo/cosmo_fit_results.json",
    "sha256": "7456a7aff38342cbec97ab3b23b6b02a210a2ec92b4d809fa63a417c6b92e312",
}
SAMPLES = ("Union3", "DES-SN5YR", "Pantheon+")

# Recorded custody facts. test_x21f.py re-verifies each one live inside the repository.
CUSTODY = {
    "prereg_parent_is_base": True,
    "results_parent_is_prereg": True,
    "base_is_ancestor_of_results": True,
    "prereg_is_ancestor_of_results": True,
    "quarantined_ancestors_of_results": [],
    "prereg_commit_files": ["Prereg21F.lean", "prereg_21f.json"],
    "results_commit_added_files": ["Sign21F.lean", "decisions.tsv", "handoff_21f.json",
                                   "report.md", "reproduce.py", "test_21f.py"],
    "prereg_files_changed_by_results": [],
    "prereg_time": "2026-12-03T19:25:05-05:00",
    "results_time": "2026-12-03T19:32:41-05:00",
    "freeze_to_results_seconds": 456,
}

# DESI release metadata consulted (pages only; no measurement file opened).
DR3_CHECK = {
    "checked_utc": "2026-12-04T00:53Z",
    "urls": [
        "https://data.desi.lbl.gov/doc/releases/",
        "https://data.desi.lbl.gov/doc/papers/",
        "https://data.desi.lbl.gov/public/",
        "https://www.desi.lbl.gov/for-scientists/",
    ],
    "latest_public_release": "DR1",
    "dr2_listed_as_data_release": False,
    "dr3_mentioned": False,
    "dr3_bao_public": False,
    "measurements_opened": False,
}

# Quoted inputs with provenance; never recomputed here.
QUOTED = {
    "x17f_familywise_p_A_L_free": {
        "source": "X17F ef74368 report.md, correlated combination search table",
        "Union3": [0.003096, 0.002613, 0.002217],
        "DES-SN5YR": [0.003782, 0.003199, 0.002759],
        "Pantheon+": [0.04806, 0.04077, 0.0361],
        "sharing_levels": ["0%", "50%", "90%"],
    },
    "x19f_inventory": {"source": "X19F 4f1a30f inventory_audit.json", "rows": 17, "ready": 0},
    "x19f_bao_rule_power_route_a": 2.87e-4,
    "x19f_addendum_power": [0.0178, 0.0121],
    "erratum16_windows_for_p_0p0027": 370,
    "x20e_dirichlet_rows_failing": 6048,
}

A = sp.Symbol("a", positive=True)
T = sp.Symbol("t", real=True)


def rat(value) -> str:
    value = sp.simplify(sp.sympify(value))
    assert value.is_Rational, value
    return str(value)


# ---------------------------------------------------------------- exact FRW checks
def component(rho, pressure=None, exchange_over_h=0):
    """Return pressure and continuity residual a*rho' + 3(rho+p) - Q/H for one fluid.

    If pressure is None the pressure is defined by the continuity equation itself."""
    slope = sp.diff(rho, A) * A
    if pressure is None:
        pressure = -rho - (slope - exchange_over_h) / 3
    residual = sp.simplify(slope + 3 * (rho + pressure) - exchange_over_h)
    return sp.simplify(pressure), residual


def one_plus_w(rho, pressure):
    return sp.simplify((rho + pressure) / rho)


def positive_on(expr, interval):
    return sp.solveset(sp.simplify(expr) > 0, A, interval)


UNIT = sp.Interval.Lopen(0, 1)


def same_geometry_v2():
    x = A ** -3
    splits = {
        "plus": {"dust": 3 * x, "dark": 4 + x},
        "minus": {"dust": 5 * x, "dark": 4 - x},
    }
    out = {}
    totals = []
    for name, split in splits.items():
        _, dust_res = component(split["dust"], 0)
        p_dark, dark_res = component(split["dark"], sp.Integer(-4))
        rho_tot = split["dust"] + split["dark"]
        enthalpy_tot = sp.simplify(rho_tot + p_dark)
        totals.append(sp.simplify(rho_tot))
        out[name] = {
            "residual_dust": str(dust_res),
            "residual_dark": str(dark_res),
            "dark_enthalpy": str(sp.simplify(split["dark"] + p_dark)),
            "total_enthalpy": str(enthalpy_tot),
            "one_plus_w_dark_a1": rat(one_plus_w(split["dark"], p_dark).subs(A, 1)),
            "rho_dark_a1": rat(split["dark"].subs(A, 1)),
            "rho_dust_a1": rat(split["dust"].subs(A, 1)),
        }
    lower = sp.Rational(1, 4) ** sp.Rational(1, 3)
    domain = sp.Interval.Lopen(lower, 1)
    out["same_total_density"] = bool(sp.simplify(totals[0] - totals[1]) == 0)
    out["dark_minus_positive_set_equals_stated_domain"] = bool(
        positive_on(splits["minus"]["dark"], UNIT) == domain)
    out["total_enthalpy_positive_everywhere_on_unit"] = bool(
        positive_on(4 * x, UNIT) == UNIT)
    out["stated_domain_a_lower"] = "4**(-1/3)"
    out["stated_domain_z_max"] = round(float(4 ** (1 / 3) - 1), 6)
    fixed = {}
    for sign, label in ((1, "rho_D=4a"), (-1, "rho_D=4/a")):
        dark = 4 * A ** sign
        p_dark, dark_res = component(dark)
        enthalpy_tot = sp.simplify(4 * A ** -3 + dark + p_dark)
        fixed[label] = {
            "residual_dark": str(dark_res),
            "one_plus_w_dark": rat(one_plus_w(dark, p_dark)),
            "total_enthalpy_positive_on_unit": bool(positive_on(enthalpy_tot, UNIT) == UNIT),
        }
    out["fixed_dust"] = fixed
    return out


def exchange_v3():
    rho_d = 1 / A
    rho_m = (A ** -3 + A ** -1) / 2
    p_d, res_d = component(rho_d, -1 / A, -1 / A)
    _, res_m = component(rho_m, 0, 1 / A)
    rho_tot = rho_m + rho_d
    _, res_tot = component(rho_tot, p_d, 0)
    effective_same_density = sp.simplify(-A * sp.diff(rho_d, A) / (3 * rho_d))
    fit_today = sp.simplify(rho_tot - rho_m.subs(A, 1) * A ** -3)
    fit_early = sp.simplify(rho_tot - A ** -3 / 2)
    quarter = sp.Rational(3, 4)
    w_today = one_plus_w(fit_today, p_d)
    w_early = one_plus_w(fit_early, p_d)
    lower = 1 / sp.sqrt(3)
    return {
        "residual_dark": str(res_d),
        "residual_dust": str(res_m),
        "residual_total": str(res_tot),
        "rho_dust_a1": rat(rho_m.subs(A, 1)),
        "total_enthalpy_equals_dust": bool(sp.simplify(rho_tot + p_d - rho_m) == 0),
        "intrinsic_one_plus_w_dark": rat(one_plus_w(rho_d, p_d)),
        "same_density_effective_one_plus_w": rat(effective_same_density),
        "fit_today_density": str(sp.expand(fit_today)),
        "fit_today_positive_set": bool(positive_on(fit_today, UNIT)
                                       == sp.Interval.Lopen(lower, 1)),
        "fit_today_slope_positive_set": bool(
            positive_on(A * sp.diff(fit_today, A), UNIT) == sp.Interval.open(0, 1)),
        "fit_today_density_a_3_4": rat(fit_today.subs(A, quarter)),
        "fit_today_one_plus_w_a_3_4": rat(w_today.subs(A, quarter)),
        "fit_early_one_plus_w": rat(w_early),
        "phantom_window_a": "(1/sqrt(3), 1)",
    }


def global_witness():
    """Audit's same-geometry split valid on all of 0 < a <= 1."""
    splits = {
        "nonphantom": {"dust": 2 * A ** -3, "dark": 4 * A + 2 * A ** -3},
        "phantom": {"dust": 4 * A ** -3, "dark": 4 * A},
    }
    out = {}
    totals = []
    for name, split in splits.items():
        p_dark, dark_res = component(split["dark"])
        _, dust_res = component(split["dust"], 0)
        totals.append(sp.simplify(split["dust"] + split["dark"]))
        dark_enthalpy = sp.simplify(split["dark"] + p_dark)
        total_enthalpy = sp.simplify(split["dust"] + dark_enthalpy)
        out[name] = {
            "residual_dark": str(dark_res),
            "residual_dust": str(dust_res),
            "dark_positive_on_unit": bool(positive_on(split["dark"], UNIT) == UNIT),
            "dark_enthalpy_sign_on_unit": (
                "positive" if positive_on(dark_enthalpy, UNIT) == UNIT else
                "negative" if positive_on(-dark_enthalpy, UNIT) == UNIT else "mixed"),
            "total_enthalpy_positive_on_unit": bool(positive_on(total_enthalpy, UNIT) == UNIT),
            "one_plus_w_dark_a1": rat(one_plus_w(split["dark"], p_dark).subs(A, 1)),
        }
    out["same_total_density"] = bool(sp.simplify(totals[0] - totals[1]) == 0)
    out["total_density"] = str(totals[0])
    return out


def horizon_identities():
    t = T
    a = sp.Function("a", positive=True)(t)
    G, k = sp.symbols("G k", positive=True)
    H = sp.diff(a, t) / a
    R2 = 1 / (H ** 2 + k / a ** 2)
    rho = 3 * (H ** 2 + k / a ** 2) / (8 * sp.pi * G)
    pressure = -rho - sp.diff(rho, t) / (3 * H)
    entropy = sp.pi * R2 / G
    sdot = sp.diff(entropy, t)
    check_sdot = sp.simplify(sdot - 8 * sp.pi ** 2 * H * R2 ** 2 * (rho + pressure))
    raychaudhuri = sp.simplify(sp.diff(H, t) - k / a ** 2 + 4 * sp.pi * G * (rho + pressure))
    R = sp.sqrt(R2)
    volume = 4 * sp.pi * R ** 3 / 3
    misner_sharp = sp.simplify(R / (2 * G) / volume - rho)
    temperature_entropy = sp.simplify((1 / (2 * sp.pi * R)) * (sp.pi * R ** 2 / G) / volume - rho)
    # Gate 3 monotone trace and CD postulated density.
    g, r, w, hub, alpha, qstar = sp.symbols("g rho w H alpha Q_star", positive=True)
    s_dark = 3 / (8 * g ** 2 * r)
    rho_dot = -3 * hub * r * (1 + w)
    trace = sp.simplify(sp.diff(s_dark, r) * rho_dot - 9 * hub * (1 + w) / (8 * g ** 2 * r))
    Q = sp.Function("Q")(t)
    Rt = sp.Function("R", positive=True)(t)
    rho_cd = (alpha * Q / Rt) / (4 * sp.pi * Rt ** 3 / 3)
    cd_rate = sp.simplify(sp.diff(rho_cd, t) - 3 * alpha / (4 * sp.pi * Rt ** 4)
                          * (sp.diff(Q, t) - 4 * sp.diff(Rt, t) / Rt * Q))
    cd_cap = sp.simplify(rho_cd.subs(Q, sp.pi * Rt ** 2 * qstar / g) - 3 * alpha * qstar / (4 * g * Rt ** 2))
    # Log-corrected area law S = A/(4G) + c ln A keeps dS/dA > 0 for A > 4 G |c|.
    area, c = sp.symbols("A_area c", real=True)
    dsda = sp.diff(area / (4 * g) + c * sp.log(area), area)
    threshold = sp.solve(sp.Eq(dsda, 0), area)
    return {
        "sdot_identity_residual": str(check_sdot),
        "raychaudhuri_with_curvature_residual": str(raychaudhuri),
        "misner_sharp_density_residual": str(misner_sharp),
        "temperature_entropy_density_residual": str(temperature_entropy),
        "monotone_trace_rate_residual": str(trace),
        "cd_postulated_rate_residual": str(cd_rate),
        "cd_postulated_cap_residual": str(cd_cap),
        "log_area_law_monotone_threshold": str(threshold[0]),
        "log_threshold_area_for_c_minus_571_over_45_in_G_units": rat(
            threshold[0].subs({c: sp.Rational(-571, 45), g: 1})),
    }


def backreaction_scale():
    """Numerical order of magnitude: (l_P H_0 / c)^2 for H_0 = 67.7 km/s/Mpc."""
    planck_length_m = 1.616255e-35
    light_speed = 299792458.0
    hubble_si = 67.7e3 / 3.0856775814913673e22
    ratio = (planck_length_m * hubble_si / light_speed) ** 2
    return {"H0_km_s_Mpc": 67.7, "lP_H0_over_c_squared": float(f"{ratio:.3g}")}


# ---------------------------------------------------------------- CD counterexample
def cd_counterexample():
    h = sp.Matrix([[1, 1], [1, 1]])
    q = sp.Matrix([[0, 0], [0, 1]])
    psi = (-sp.I * h * T).exp() * sp.Matrix([1, 0])
    expectation = sp.simplify(sp.expand_complex((psi.H * q * psi)[0]))
    norm = sp.simplify(sp.expand_complex((psi.H * psi)[0]))
    derivative = sp.diff(expectation, T)
    rho = psi * psi.H
    return {
        "spectrum_H": sorted(str(v) for v in h.eigenvals()),
        "spectrum_q": sorted(str(v) for v in q.eigenvals()),
        "expectation_minus_sin2": str(sp.simplify(expectation - sp.sin(T) ** 2)),
        "norm": str(norm),
        "derivative_minus_sin2t": str(sp.simplify(derivative - sp.sin(2 * T))),
        "derivative_at_pi_over_4": str(sp.simplify(derivative.subs(T, sp.pi / 4))),
        "derivative_at_3pi_over_4": str(sp.simplify(derivative.subs(T, 3 * sp.pi / 4))),
        "state_purity": str(sp.simplify(sp.expand_complex((rho * rho).trace()))),
        "cayley_q_sequence": cayley_sequence(),
        "random_budget_sector_illustration": random_sector_illustration(),
    }


def cayley_sequence():
    """Integer-scaled rotation (matches AuditX21F.cayleyNotMonotone)."""
    point = (1, 0)
    values = []
    for n in range(4):
        values.append(str(sp.Rational(point[1] ** 2, 25 ** n)))
        point = (3 * point[0] - 4 * point[1], 4 * point[0] + 3 * point[1])
    return values


def random_sector_illustration():
    """Numerical: finite-dimensional unitary evolution of a positive observable."""
    import numpy as np

    rng = np.random.default_rng(21)
    dim = 8
    m = rng.normal(size=(dim, dim)) + 1j * rng.normal(size=(dim, dim))
    hamiltonian = m @ m.conj().T
    vectors = rng.normal(size=(dim, 3)) + 1j * rng.normal(size=(dim, 3))
    basis, _ = np.linalg.qr(vectors)
    observable = basis @ basis.conj().T
    psi0 = rng.normal(size=dim) + 1j * rng.normal(size=dim)
    psi0 /= np.linalg.norm(psi0)
    energies, eigvecs = np.linalg.eigh(hamiltonian)
    coeff = eigvecs.conj().T @ psi0
    q_eig = eigvecs.conj().T @ observable @ eigvecs
    times = np.linspace(0.0, 400.0, 40001)
    phases = np.exp(-1j * np.outer(times, energies))
    amplitudes = phases * coeff
    values = np.einsum("ti,ij,tj->t", amplitudes.conj(), q_eig, amplitudes).real
    gaps = energies[None, :] - energies[:, None]
    weights = np.conj(coeff)[:, None] * q_eig * coeff[None, :]
    rates = np.array([np.sum((1j * gaps * weights) * np.exp(1j * gaps * tt)).real
                      for tt in times[::100]])
    return {
        "dimension": dim,
        "min_eigenvalue_H": float(f"{energies.min():.6g}"),
        "observable_rank": 3,
        "fraction_positive_rate": float(f"{np.mean(rates > 0):.4g}"),
        "min_rate": float(f"{rates.min():.6g}"),
        "max_rate": float(f"{rates.max():.6g}"),
        "mean_expectation_change_per_time": float(
            f"{(values[-1] - values[0]) / (times[-1] - times[0]):.3g}"),
    }


# ---------------------------------------------------------------- total-fluid margins
def load_fit():
    raw = None
    try:
        raw = subprocess.run(["git", "show", f"{FIT_SOURCE['commit']}:{FIT_SOURCE['path']}"],
                             cwd=ROOT, check=True, capture_output=True).stdout
    except (subprocess.CalledProcessError, FileNotFoundError):
        raw = FIT_COPY.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == FIT_SOURCE["sha256"]
    return json.loads(raw)


def cpl_points():
    fit = load_fit()
    points = {}
    for sample in SAMPLES:
        entry = fit[f"C4|{sample}|AL_free=True"]
        cpl, lcdm, nonphantom = entry["CPL"], entry["LCDM"], entry["nonphantom"]
        points[sample] = {
            "w0": cpl["w0_wa"][0],
            "wa": cpl["w0_wa"][1],
            "omega_m": cpl["derived"]["omegam"],
            "A_L": cpl["A_L"],
            "Q_nonphantom": nonphantom["chi2"] - cpl["chi2"],
            "delta_chi2_lcdm": lcdm["chi2"] - cpl["chi2"],
        }
    return points


def nec_profile(w0, wa, omega_m, a):
    import numpy as np

    f = a ** (-3.0 * (1.0 + w0 + wa)) * np.exp(-3.0 * wa * (1.0 - a))
    opw = 1.0 + w0 + wa * (1.0 - a)
    dust = omega_m * a ** -3.0
    dark = (1.0 - omega_m) * f
    return opw, (dust + dark * opw) / (dust + dark), dust + dark * opw


def total_nec_margins():
    import numpy as np
    from scipy.stats import chi2, norm

    a_z3 = np.linspace(0.25, 1.0, 300001)
    a_all = np.logspace(-4.0, 0.0, 400001)
    out = {}
    for sample, point in cpl_points().items():
        w0, wa, om = point["w0"], point["wa"], point["omega_m"]
        opw, opw_tot, _ = nec_profile(w0, wa, om, a_z3)
        _, opw_tot_all, _ = nec_profile(w0, wa, om, a_all)
        crossing_a = 1.0 + (1.0 + w0) / wa
        lo, hi = -10.0, w0
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if nec_profile(mid, wa, om, a_all)[2].min() < 0.0:
                lo = mid
            else:
                hi = mid
        p_lcdm = float(chi2.sf(point["delta_chi2_lcdm"], 2))
        out[sample] = {
            "w0": round(w0, 6),
            "wa": round(wa, 6),
            "omega_m": round(om, 6),
            "A_L_cpl": round(point["A_L"], 6),
            "Q_nonphantom": round(point["Q_nonphantom"], 4),
            "delta_chi2_lcdm_minus_cpl": round(point["delta_chi2_lcdm"], 4),
            "naive_local_p_lcdm_2dof": float(f"{p_lcdm:.3g}"),
            "naive_two_sided_sigma_lcdm": round(float(norm.isf(p_lcdm / 2)), 2),
            "phantom_crossing_z": round(1.0 / crossing_a - 1.0, 4),
            "min_one_plus_w_dark_z_le_3": round(float(opw.min()), 4),
            "min_one_plus_w_total_z_le_3": round(float(opw_tot.min()), 4),
            "min_one_plus_w_total_all_a": round(float(opw_tot_all.min()), 4),
            "w0_threshold_a1": round(-1.0 - om / (1.0 - om), 4),
            "w0_threshold_any_a_at_fitted_wa": round(hi, 4),
        }
    return out


def make_figure():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    plt.rcParams.update({
        "font.family": "Arial",
        "pdf.fonttype": 42,
        "axes.unicode_minus": False,
        "font.size": 9,
    })
    z = np.linspace(0.0, 3.0, 601)
    a = 1.0 / (1.0 + z)
    colors = {"Union3": "#1b6ca8", "DES-SN5YR": "#c0392b", "Pantheon+": "#2e8b57"}
    fig, ax = plt.subplots(figsize=(5.2, 3.4))
    for sample, point in cpl_points().items():
        opw, opw_tot, _ = nec_profile(point["w0"], point["wa"], point["omega_m"], a)
        ax.plot(z, opw, color=colors[sample], linestyle="--", linewidth=1.3,
                label=f"{sample}: dark component 1 + w")
        ax.plot(z, opw_tot, color=colors[sample], linestyle="-", linewidth=1.6,
                label=f"{sample}: total fluid 1 + w")
    ax.axhline(0.0, color="black", linewidth=0.8)
    ax.set_xlim(0.0, 3.0)
    ax.set_xlabel("redshift z")
    ax.set_ylabel("1 + w")
    ax.set_title("C4 CPL fits, A_L free (phenomenological): horizon-entropy sign is total-fluid only",
                 fontsize=7.5)
    ax.legend(fontsize=6.2, frameon=False, ncol=2, loc="center right",
              bbox_to_anchor=(1.0, 0.43))
    fig.tight_layout()
    fig.savefig(ROOT / f"{FIGURE_STEM}.png", dpi=300, metadata={"Software": None})
    fig.savefig(ROOT / f"{FIGURE_STEM}.pdf", metadata={"CreationDate": None, "Producer": None,
                                                       "Creator": None})
    plt.close(fig)


def figure_fonts():
    pdf = ROOT / f"{FIGURE_STEM}.pdf"
    listing = subprocess.run(["/opt/homebrew/bin/pdffonts", str(pdf)], check=True,
                             capture_output=True, text=True).stdout.splitlines()[2:]
    names = sorted({line.split()[0].split("+")[-1] for line in listing if line.strip()})
    return names


# ---------------------------------------------------------------- Lean
LEAN_MUTATIONS = {
    "entropy_monotonicity_flip": ("(hEntropy : 0 ≤ sSlope)", "(hEntropy : sSlope ≤ 0)"),
    "chain_rule_sign": ("(chain : k * rhoSlope = -(rho * rho * sSlope))",
                        "(chain : k * rhoSlope = rho * rho * sSlope)"),
    "total_nec_threshold": ("(hW : -(3 / 7) ≤ onePlusW)", "(hW : -(4 / 7) ≤ onePlusW)"),
    "frozen_rule_precedence": ("| false, true, _ => .notDerivable",
                               "| false, true, false => .notDerivable"),
    "cayley_nonunitary": ("4 * p.1 + 3 * p.2", "4 * p.1 + 4 * p.2"),
    "global_witness_domain": ("(hv1 : v ≤ 1)", "(hv1 : v ≤ 2)"),
}


def run_lean(path, cwd):
    result = subprocess.run([LEAN, str(path)], cwd=cwd, env=os.environ | ENVIRONMENT,
                            capture_output=True, text=True, check=False)
    return result.returncode, result.stdout + result.stderr


def verify_lean():
    version = subprocess.check_output([LEAN, "--version"], text=True).strip()
    source = (ROOT / LEAN_FILE).read_text()
    code, output = run_lean(ROOT / LEAN_FILE, ROOT)
    assert code == 0, output
    theorems = {}
    for line in output.splitlines():
        match = re.match(r"'([\w.]+)' (depends on axioms: \[(.*)\]|does not depend on any axioms)", line)
        assert match, line
        theorems[match.group(1)] = sorted(x.strip() for x in (match.group(3) or "").split(",") if x.strip())
    mutations = {}
    with tempfile.TemporaryDirectory() as tmp:
        for name, (old, new) in LEAN_MUTATIONS.items():
            assert source.count(old) == 1, name
            mutated = pathlib.Path(tmp) / f"Mutation_{name}.lean"
            mutated.write_text(source.replace(old, new))
            mcode, mout = run_lean(mutated, tmp)
            mutations[name] = "compilation_failed" if mcode != 0 and "error" in mout else "compiled"
    return {
        "version": version.split(",")[0].replace("Lean (version ", ""),
        "file": LEAN_FILE,
        "theorems": theorems,
        "warnings": output.count("warning"),
        "placeholders": len(re.findall(r"\b(sorry|admit|native_decide)\b", source)),
        "mutations": mutations,
    }


# ---------------------------------------------------------------- replay of 21F
def in_repository():
    return subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=ROOT,
                          capture_output=True).returncode == 0


def sha256(path):
    return hashlib.sha256(pathlib.Path(path).read_bytes()).hexdigest()


def extract_track(dest):
    dest = pathlib.Path(dest)
    if in_repository():
        top = subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=ROOT, check=True,
                             capture_output=True, text=True).stdout.strip()
        archive = subprocess.run(["git", "archive", RESULTS, TRACK_DIR], cwd=top, check=True,
                                 capture_output=True).stdout
        with tarfile.open(fileobj=io.BytesIO(archive)) as tar:
            tar.extractall(dest, filter="data")
        folder = dest / TRACK_DIR
    else:
        folder = dest / "track"
        shutil.copytree(TRACK_MIRROR, folder)
    assert {p.name: sha256(p) for p in folder.iterdir()} == TRACK_SHA256
    return folder


def run_pytest(folder):
    result = subprocess.run([sys.executable, "-m", "pytest", "-p", "no:cacheprovider", "-W",
                             "error", "-q"], cwd=folder, env=os.environ | ENVIRONMENT,
                            capture_output=True, text=True, check=False)
    tail = result.stdout.strip().splitlines()[-1]
    counts = {key: int(n) for n, key in re.findall(r"(\d+) (passed|failed|skipped|warnings?)", tail)}
    failed = sorted(set(re.findall(r"FAILED test_21f\.py::(\w+)", result.stdout)))
    return {"passed": counts.get("passed", 0), "failed": counts.get("failed", 0),
            "skipped": counts.get("skipped", 0), "failed_tests": failed}


HANDOFF_MUTATIONS = {
    "verdict": (("verdict",), "CONDITIONAL"),
    "dark_nonphantom_one_plus_w": (("same_geometry_exact", "dark_nonphantom", "one_plus_w"), "1/4"),
    "inventory_ready": (("audited_inventory", "ready"), 1),
}
SIGN21F_MUTATIONS = {
    "density_sign": ("(hDensity : 0 < density)", "(hDensity : density < 0)"),
    "entropy_map_sign": ("slope = -(coeff * entropySlope)", "slope = coeff * entropySlope"),
    "exchange_sign": ("exchange ≤ (3 * hubble * density) * physicalOnePlusW",
                      "(3 * hubble * density) * physicalOnePlusW ≤ exchange"),
    "audit_entropy_monotone_flip": ("(hEntropy : 0 ≤ entropySlope)", "(hEntropy : entropySlope ≤ 0)"),
    "audit_coeff_negative": ("(hCoeff : 0 < coeff)", "(hCoeff : coeff < 0)"),
    "audit_witness_domain": ("(hxUpper : x < 4)", "(hxUpper : x < 5)"),
}
REPORT_MUTATIONS = {"fit_value_7_11": ("7/11", "6/11"), "dark_value_1_5": ("1/5", "1/4")}


def replay_track():
    with tempfile.TemporaryDirectory() as tmp:
        folder = extract_track(tmp)
        baseline = run_pytest(folder)
        repro = subprocess.run([sys.executable, "reproduce.py"], cwd=folder,
                               env=os.environ | ENVIRONMENT, capture_output=True, text=True)
        handoff_path = folder / "handoff_21f.json"
        original = handoff_path.read_text()
        caught = {}
        # Control: re-serialized but unmutated handoff must still pass.
        handoff_path.write_text(json.dumps(json.loads(original), indent=2, sort_keys=True) + "\n")
        caught["format_control_unmutated"] = run_pytest(folder)["failed_tests"]
        handoff_path.write_text(original)
        for name, (keys, value) in HANDOFF_MUTATIONS.items():
            data = json.loads(original)
            node = data
            for key in keys[:-1]:
                node = node[key]
            node[keys[-1]] = value
            handoff_path.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")
            caught[name] = run_pytest(folder)["failed_tests"]
            handoff_path.write_text(original)
        report_path = folder / "report.md"
        report = report_path.read_text()
        for name, (old, new) in REPORT_MUTATIONS.items():
            report_path.write_text(report.replace(old, new))
            caught[name] = run_pytest(folder)["failed_tests"]
            report_path.write_text(report)
        restored = run_pytest(folder)
        sign_source = (folder / "Sign21F.lean").read_text()
        sign_mutations = {}
        for name, (old, new) in SIGN21F_MUTATIONS.items():
            assert sign_source.count(old) >= 1, name
            mutated = pathlib.Path(tmp) / f"Sign21F_{name}.lean"
            mutated.write_text(sign_source.replace(old, new))
            code, out = run_lean(mutated, tmp)
            sign_mutations[name] = "compilation_failed" if code != 0 and "error" in out else "compiled"
            mutated.unlink()
        unchanged = {p.name: sha256(p) for p in folder.iterdir() if p.is_file()} == TRACK_SHA256
    mirror_identical = ({p.name: sha256(p) for p in TRACK_MIRROR.iterdir()} == TRACK_SHA256
                        if TRACK_MIRROR.exists() else None)
    return {
        "baseline": baseline,
        "reproduce_exit": repro.returncode,
        "mutations_caught_by": caught,
        "restored": restored,
        "sign21f_mutations": sign_mutations,
        "files_unchanged_after_replay": unchanged,
        "mirror_identical": mirror_identical,
    }


# ---------------------------------------------------------------- judgments
VERDICTS = {
    "a_preregistration": "CLEAN",
    "b_candidate_completeness": "COMPLETE",
    "c_witnesses_and_certificates": "CONFIRMED",
    "d_dr3_status": "NOT_PUBLIC_IN_OFFICIAL_METADATA",
    "e_outcome_class": "NOT-DERIVABLE",
    "f_route_recommendation": "KILL_SCOPED",
    "f_gate5_recommendation": "d",
}

COMPLETENESS = {
    "paper1_backreaction_with_state": {
        "existence": "POSTULATED (state and renormalization not specified, paper.tex L405-407)",
        "result": "dS-invariant state: stress proportional to g, w=-1 exactly, amplitude of order (l_P H)^2; other states unsigned",
        "closes_native_chain": False,
    },
    "paper1_one_loop_entropy_benchmarks": {
        "existence": "OPEN (log coefficients on fixed saddles, paper.tex L291-327)",
        "result": "log term keeps dS/dA>0 for A>4G|c|; leaves the monotone-trace bridge unchanged",
        "closes_native_chain": False,
    },
    "paper2_type2_clock_static_patch": {
        "existence": "OPEN (fixed Lambda static patch; P3 restricts to isolated or static c=0 horizons, L679; FLRW Kodama retraction L675)",
        "result": "finite Hilbert space (L78) and unitary H_P (L168) exclude eternal monotonicity of any fixed observable",
        "closes_native_chain": False,
    },
    "wave14_gate3_mean_first_law": {
        "existence": "Lambda as integration constant (free amplitude)",
        "result": "w=-1 exactly only if Lambda exhausts the dark stress (named postulate)",
        "closes_native_chain": False,
    },
    "wave14_gate3_dark_area_monotone_trace": {
        "existence": "POSTULATED (area-law dark entropy S=3/(8 G^2 rho))",
        "result": "identical to 21F O2 bridge with C=rho^2/k (Lean monotoneTraceSign); exchange reopens phantom",
        "closes_native_chain": False,
    },
    "wave14_gate3_diamond_endpoint_fluctuation": {
        "existence": "fluctuation amplitude only (RMS 1.2e-61), no mean stress",
        "result": "no density map or sign",
        "closes_native_chain": False,
    },
    "sector_restricted_gsl": {
        "existence": "POSTULATED",
        "result": "same chain as the monotone trace; total GSL is near-powerless",
        "closes_native_chain": False,
    },
    "canonical_modulus_outside_papers": {
        "existence": "POSTULATED (Wave 14 Gate 6 ansatz, potential not matched)",
        "result": "rho+p=phidot^2 for the chosen Lagrangian; dark-matter coupling gives apparent phantom",
        "closes_native_chain": False,
    },
    "ikkt_cosmology": {
        "existence": "none among promoted inputs (X19F inventory row ikkt_polarized)",
        "result": "not a candidate",
        "closes_native_chain": False,
    },
}

GATE5 = {
    "a": {
        "label": "O2 bridge as an explicit axiom (CONDITIONAL)",
        "core_hours": "1-5 for power, 10-40 for a DR3 evaluation (estimate)",
        "waves": "1 to freeze and power; evaluation waits for DR3",
        "chance_derived_by_wave22": 0.0,
        "chance_conditional_frozen_by_wave22": "high, about 0.8",
    },
    "b": {
        "label": "Kerr boundary postulate (erratum 29)",
        "core_hours": "50-500 for a gate-matched search (estimate)",
        "waves": "3 or more",
        "chance_derived_by_wave22": 0.0,
        "chance_conditional_frozen_by_wave22": "low, at most about 0.1",
    },
    "c": {
        "label": "inventory class closest to data",
        "core_hours": "100-1000 (estimate)",
        "waves": "3-6 or more",
        "chance_derived_by_wave22": "at most about 0.05",
        "chance_conditional_frozen_by_wave22": "at most about 0.05",
    },
    "d": {
        "label": "record Gate 5 as obstructed for the present postulates (scoped)",
        "core_hours": "0",
        "waves": "0",
        "chance_derived_by_wave22": "not applicable",
        "chance_conditional_frozen_by_wave22": "not applicable",
    },
}

CLAIMS = {
    "verdict_NOT-DERIVABLE": "VERIFIED_PASS",
    "task0_freeze": "VERIFIED_PASS (MINOR X-m1)",
    "M1_AH": "VERIFIED_PASS",
    "M2_CD": "VERIFIED_PASS (MINOR X-m2)",
    "M3_RV": "VERIFIED_PASS (MINOR X-m2)",
    "V1_conventions": "VERIFIED_PASS",
    "V2_same_geometry": "VERIFIED_PASS",
    "V3_exchange": "VERIFIED_PASS",
    "V4_lean": "VERIFIED_PASS",
    "m1_dr3": "VERIFIED_PASS",
    "O1_no_embedding": "OPEN (agreed)",
    "O2_minimal_bridge": "OPEN (agreed)",
    "O3_inventory": "VERIFIED_PASS",
    "recommendation_scoped_KILL": "VERIFIED_PASS",
    "hygiene_replay": "VERIFIED_PASS (MINOR X-m3)",
}

SEVERITY = {"CRITICAL": 0, "MAJOR": 0, "MINOR": 3, "VERIFIED_PASS": 10, "OPEN": 3}


def handoff():
    return {
        "schema": "wave21.audit_x21f.handoff.1",
        "audit_branch": AUDIT_BRANCH,
        "base_commit": BASE,
        "brief_sha256": BRIEF_SHA256,
        "audited": {
            "branch": TRACK_BRANCH,
            "prereg_commit": PREREG,
            "results_commit": RESULTS,
            "folder": TRACK_DIR,
            "sha256": TRACK_SHA256,
        },
        "custody": CUSTODY,
        "verdicts": VERDICTS,
        "severity": SEVERITY,
        "claims": CLAIMS,
        "dr3_check": DR3_CHECK,
        "witness_v2": same_geometry_v2(),
        "witness_v3": exchange_v3(),
        "witness_global": global_witness(),
        "identities": horizon_identities(),
        "backreaction_scale": backreaction_scale(),
        "cd": cd_counterexample(),
        "completeness": COMPLETENESS,
        "total_nec": total_nec_margins(),
        "fit_source": FIT_SOURCE,
        "quoted_inputs": QUOTED,
        "gate5_options": GATE5,
        "lean": verify_lean(),
        "replay_21f": replay_track(),
        "figure": {"png": f"{FIGURE_STEM}.png", "pdf": f"{FIGURE_STEM}.pdf",
                   "pdf_fonts": figure_fonts()},
        "remote_spend_usd": 0,
        "pushed": False,
        "pull_request_opened": False,
        "dr3_data_accessed": False,
    }


def canonical(data):
    return json.dumps(data, indent=2, sort_keys=True, allow_nan=False, ensure_ascii=False) + "\n"


def validate_handoff(expected, path=ROOT / HANDOFF):
    stored = json.loads(pathlib.Path(path).read_text(), parse_constant=lambda token: (_ for _ in ()).throw(ValueError(token)))
    if canonical(stored) != canonical(expected):
        raise AssertionError("handoff differs from recomputation")
    return True


def main():
    if any(os.environ.get(k) != v for k, v in ENVIRONMENT.items()):
        os.execve(sys.executable, [sys.executable, *sys.argv], os.environ | ENVIRONMENT)
    if "--figure" in sys.argv:
        make_figure()
    data = handoff()
    if "--write" in sys.argv:
        (ROOT / HANDOFF).write_text(canonical(data))
    validate_handoff(data)
    print("Audit X21F handoff reproduced: exact witnesses, total-fluid margins, Lean and 21F replay.")


if __name__ == "__main__":
    main()
