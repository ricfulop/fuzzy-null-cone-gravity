#!/usr/bin/env python3
"""Independent adversarial probes of Wave 13 Track 4 Front A (audited commit a0a5f68).

Cross-family (Anthropic) sub-audit, Wave 14 Gate 1. Read-only with respect to the audited
work: the audited folder is extracted with `git archive a0a5f68` into a private temporary
directory, its Gate 0 dataset loader is shimmed to the hardened Wave 14 Gate 0 loader, and
the audited module is imported from there. Nothing in the repository is modified.

Independent components written here (not taken from the audited code):
  * Goldberg (1967) spin-weighted spherical harmonics and Gauss-Legendre matrix elements.
  * Spin-weighted spheroidal eigenproblem in the sYlm basis (complex a*omega).
  * Leaver (1985) radial continued fraction for Kerr QNMs, coupled to the spectral
    angular eigenvalue above (the audited Wave 12 solver uses an angular continued fraction).
  * Joint two-channel matrix-pencil extraction of the 220 amplitude in the l=2 and l=3
    projections of the audited (2+1)D PDE output.
  * Welch effective degrees of freedom, in-sample vs out-of-sample whitening, colored
    Gaussian Monte Carlo of the whitening procedure, injection linearity, time-slide seed
    dependence, Rice/CLs upper limits, and prior-sensitivity of the combined bounds.

Writes probes_front_a_results.json (RFC-8259 strict, allow_nan=False) next to this file.
Run:  python3 probes_front_a.py
"""

from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True

for _k, _v in (
    ("OMP_NUM_THREADS", "2"),
    ("OPENBLAS_NUM_THREADS", "2"),
    ("MKL_NUM_THREADS", "2"),
    ("TORCH_NUM_THREADS", "4"),
    ("ELAN_OFFLINE", "1"),
    ("PYTHONDONTWRITEBYTECODE", "1"),
):
    os.environ[_k] = _v

import ast
import importlib
import io
import json
import math
import shutil
import subprocess
import sys
import tarfile
import tempfile
import time
from math import comb, factorial
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
from scipy.optimize import brentq, root
from scipy.signal import welch
from scipy.special import i0e, polygamma
from scipy.stats import chi2, rice

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[2]
AUDITED_COMMIT = "a0a5f68"
AUDITED_DIR_REL = "exploratory/wave13_track4_live_observational_tests"
WAVE12_DIR_REL = "exploratory/wave12_pillar1_bh_interior_and_echoes"
GATE0_DIR_REL = "exploratory/wave13_gate0_farkas_and_datasets"
HARDENED_DIR = REPO_ROOT / "exploratory" / "wave14_gate0_hardening_and_dispatch"
OUT_JSON = HERE / "probes_front_a_results.json"
BANNED = chr(111) + chr(114) + chr(120)

CHIS_EVENTS = {"GW150914": 0.686, "GW190521": 0.720, "GW190517_055101": 0.870}
REPORTED_MIX = {"GW150914": 0.0546, "GW190521": 0.0569, "GW190517_055101": 0.0817}
# Literature anchors (Berti, Cardoso & Will 2006 tables; Leaver 1985) for (s=-2, l=m=2, n=0), M=1
LIT_QNM = {0.0: complex(0.373672, -0.088962), 0.9: complex(0.671614, -0.064869), 0.99: complex(0.870893, -0.029391)}


# =============================================================================
# 0. Audited-tree extraction (git archive, read-only) + hardened loader shim
# =============================================================================


def prepare_audited_tree(workdir: Path) -> Path:
    """Extract the audited commit's Front A dependencies into workdir and shim the loader."""
    proc = subprocess.run(
        ["git", "-C", str(REPO_ROOT), "archive", AUDITED_COMMIT, AUDITED_DIR_REL, WAVE12_DIR_REL, GATE0_DIR_REL],
        capture_output=True,
        check=True,
    )
    with tarfile.open(fileobj=io.BytesIO(proc.stdout), mode="r:") as tf:
        tf.extractall(workdir, filter="data")
    g0 = workdir / GATE0_DIR_REL
    shutil.copy2(HARDENED_DIR / "dataset_loaders.py", g0 / "dataset_loaders.py")
    shutil.copy2(HARDENED_DIR / "datasets_manifest.json", g0 / "datasets_manifest.json")
    return workdir / AUDITED_DIR_REL


def import_audited(audited_dir: Path):
    for p in (str(audited_dir),):
        if p not in sys.path:
            sys.path.insert(0, p)
    fa = importlib.import_module("front_a_kerr_teukolsky_gwosc")
    return fa, fa.ct, fa.dl, fa.m1d


# =============================================================================
# 1. Independent spin-weighted harmonics, spheroidal eigenproblem and Leaver QNMs
# =============================================================================


def swsh_goldberg(s: int, l: int, m: int, x: np.ndarray) -> np.ndarray:
    """Goldberg et al. (1967) explicit sYlm(theta, phi=0) evaluated at x = cos(theta)."""
    th = np.arccos(x)
    pref = (-1) ** m * math.sqrt(
        factorial(l + m) * factorial(l - m) * (2 * l + 1) / (4.0 * math.pi * factorial(l + s) * factorial(l - s))
    )
    tot = np.zeros_like(x, dtype=float)
    for r in range(0, l - s + 1):
        k = r + s - m
        if k < 0 or k > l + s:
            continue
        p = 2 * r + s - m
        tot = tot + comb(l - s, r) * comb(l + s, r + s - m) * (-1) ** (l - r - s) * np.cos(th / 2) ** p * np.sin(th / 2) ** (2 * l - p)
    return pref * tot


def ang_matrices(s: int, m: int, lmax: int, nq: int = 200):
    xq, wq = np.polynomial.legendre.leggauss(nq)
    lmin = max(abs(s), abs(m))
    ls = list(range(lmin, lmax + 1))
    ymat = np.array([swsh_goldberg(s, l, m, xq) for l in ls])
    w2 = 2.0 * math.pi * wq
    gram = (ymat * w2) @ ymat.T
    c1 = (ymat * w2 * xq) @ ymat.T
    c2 = (ymat * w2 * xq * xq) @ ymat.T
    return ls, gram, c1, c2


_ANG_CACHE: Dict[Tuple[int, int], Any] = {}


def spheroidal(s: int, m: int, c: complex, ell: int, lmax: int = 18):
    """Teukolsky angular eq: A S = [L0 - c^2 cos^2 + 2 c s cos] S in the sYlm basis; returns A, {l: b_l/b_ell}."""
    key = (s, m)
    if key not in _ANG_CACHE:
        _ANG_CACHE[key] = ang_matrices(s, m, lmax)
    ls, _, c1, c2 = _ANG_CACHE[key]
    l0 = np.diag([(l - s) * (l + s + 1) for l in ls]).astype(complex)
    mat = l0 - c * c * c2 + 2.0 * c * s * c1
    ev, vv = np.linalg.eig(mat)
    k = int(np.argmax(np.abs(vv[ls.index(ell), :])))
    vec = vv[:, k] / vv[ls.index(ell), k]
    return complex(ev[k]), {l: complex(vec[i]) for i, l in enumerate(ls)}


def leaver_radial(mw: complex, a_sep: complex, chi: float, s: int, m: int, depth: int = 600) -> complex:
    """Leaver (1985) radial continued fraction (internal units 2M = 1); mw is M*omega with M = 1."""
    w = 2.0 * mw
    a = 0.5 * chi
    b = math.sqrt(1.0 - 4.0 * a * a)
    q = (2j / b) * (0.5 * w - a * m)
    c0 = 1 - s - 1j * w - q
    c1 = -4 + 2j * w * (2 + b) + 2 * q
    c2 = s + 3 - 3j * w - q
    c3 = w * w * (4 + 2 * b - a * a) - 2 * a * m * w - s - 1 + (2 + b) * 1j * w - a_sep + ((4 * w + 2j) / b) * (0.5 * w - a * m)
    c4 = s + 1 - 2 * w * w - (2 * s + 3) * 1j * w - ((4 * w + 2j) / b) * (0.5 * w - a * m)
    tail = 0j
    for n in range(depth, 0, -1):
        al = n * n + (c0 + 1) * n + c0
        be = -2 * n * n + (c1 + 2) * n + c3
        ga = n * n + (c2 - 3) * n + c4 - c2 + 2
        tail = ga / (be - al * tail)
    return c3 - c0 * tail


def leaver_qnm(chi: float, ell: int = 2, m: int = 2, s: int = -2, guess: complex = 0.37 - 0.09j, depth: int = 600):
    def f(xv):
        mw = complex(xv[0], xv[1])
        a_sep, _ = spheroidal(s, m, chi * mw, ell)
        r = leaver_radial(mw, a_sep, chi, s, m, depth)
        return [r.real, r.imag]

    sol = root(f, [guess.real, guess.imag], tol=1e-13)
    mw = complex(sol.x[0], sol.x[1])
    a_sep, vec = spheroidal(s, m, chi * mw, ell)
    return mw, a_sep, vec, float(np.linalg.norm(sol.fun))


def cplx(z: complex) -> List[float]:
    return [float(np.real(z)), float(np.imag(z))]


# =============================================================================
# 2. Matrix-pencil utilities (single and joint channel)
# =============================================================================


def mp_freqs(t: np.ndarray, ys: List[np.ndarray], order: int) -> np.ndarray:
    dt = float(t[1] - t[0])
    n = len(t)
    lp = n // 3
    blocks = []
    for y in ys:
        h = np.empty((n - lp, lp + 1), dtype=complex)
        for j in range(lp + 1):
            h[:, j] = y[j : j + n - lp]
        blocks.append(h / np.linalg.norm(y))
    hh = np.vstack(blocks)
    u, sv, vh = np.linalg.svd(hh[:, :-1], full_matrices=False)
    r = order
    zm = (u[:, :r].conj().T @ hh[:, 1:] @ vh[:r, :].conj().T) / sv[:r][None, :]
    return 1j * np.log(np.linalg.eigvals(zm)) / dt


def joint_mode_ratio(t, l2, l3, t0, t1, order, w_ref):
    msk = (t >= t0) & (t <= t1)
    fr = mp_freqs(t[msk][::2], [l2[msk][::2], l3[msk][::2]], order)
    tt = t[msk] - t0
    dm = np.column_stack([np.exp(-1j * w * tt) for w in fr])
    a2, *_ = np.linalg.lstsq(dm, l2[msk], rcond=None)
    a3, *_ = np.linalg.lstsq(dm, l3[msk], rcond=None)
    k = int(np.argmin(np.abs(fr - w_ref)))
    res2 = float(np.linalg.norm(dm @ a2 - l2[msk]) / np.linalg.norm(l2[msk]))
    res3 = float(np.linalg.norm(dm @ a3 - l3[msk]) / np.linalg.norm(l3[msk]))
    return complex(fr[k]), complex(a3[k] / a2[k]), res2, res3


# =============================================================================
# 3. Section A: Kerr Teukolsky operator, QNMs, spheroidal mixing, controls
# =============================================================================


def radial_operator_check(fa) -> Dict[str, Any]:
    """Apply the audited radial+potential operator (d_{r*}^2 + c_rs d_{r*} - v_r) to an analytic test
    function and compare with an independent sympy transcription of Teukolsky's BL radial operator
    (Delta/R2^2) Delta^{-s} d_r(Delta^{s+1} d_r psi)/W - V_phi, psi = W u, W = R2^p."""
    import sympy as sp

    r = sp.symbols("r", positive=True)
    rows = {}
    for s, p_true, p_wrong in ((-2, sp.Rational(3, 2), sp.Integer(1)), (0, -sp.Rational(1, 2), sp.Rational(1, 2))):
        for chi in (0.0, 0.686, 0.87):
            a = sp.nsimplify(chi)
            dl_ = r ** 2 - 2 * r + a ** 2
            r2 = r ** 2 + a ** 2
            u = sp.exp(-(r - 6) ** 2 / 9) * (1 + sp.Rational(3, 10) * r)
            du = (dl_ / r2) * sp.diff(u, r)
            d2u = (dl_ / r2) * sp.diff(du, r)
            f_u, f_du, f_d2u = (sp.lambdify(r, e, "numpy") for e in (u, du, d2u))
            sol = fa.KerrTeukolsky2Plus1D(chi=chi, s=s, m=2, rs_min=-28.0, rs_max=104.0, drs_target=0.22, nth=6)
            rr = sol.r
            sel = (rr > sol.rp + 0.05) & (rr < 40.0)
            rv = rr[sel]
            vphi = (-(chi ** 2) * 4 - 2j * s * 2 * chi * (rv - 1.0)) / ((rv ** 2 + chi ** 2) ** 2)
            op_code = f_d2u(rv) + sol.c_rs[sel, 0] * f_du(rv) - sol.v_r[sel, 0] * f_u(rv)
            errs = {}
            for tag, p in (("claimed_W", p_true), ("wrong_W_control", p_wrong)):
                w_ = r2 ** p
                teuk = (dl_ / r2 ** 2) * dl_ ** (-s) * sp.diff(dl_ ** (s + 1) * sp.diff(w_ * u, r), r) / w_
                op_ind = sp.lambdify(r, teuk, "numpy")(rv) - vphi * f_u(rv)
                errs[tag] = float(np.max(np.abs(op_code - op_ind)) / np.max(np.abs(op_ind)))
            rows[f"s{s}_chi{chi}"] = {"W_exponent_claimed": str(p_true), **errs}
    return rows


def section_a_operator_and_qnm(fa, orig: Dict[str, Any]) -> Dict[str, Any]:
    out: Dict[str, Any] = {}

    # A0. Basis + eigenvalue convention check of the audited Gauss-Jacobi angular operator
    ang = fa.build_jacobi_angular_operator(10, s=-2, m=2)
    xg = ang["x"]
    corr = []
    for n in range(6):
        ell = n + 2
        ygold = swsh_goldberg(-2, ell, 2, xg)
        # audited reduced basis times boundary factor (1-x)^{|m+s|/2}(1+x)^{|m-s|/2} = (1+x)^2
        yjac = ang["V"][:, n] * (1.0 + xg) ** 2
        wq = ang["wq"] / (1.0 + xg) ** 4  # undo Jacobi weight -> plain dx
        num = float(np.sum(wq * ygold * yjac))
        den = math.sqrt(float(np.sum(wq * ygold * ygold)) * float(np.sum(wq * yjac * yjac)))
        corr.append(abs(num) / den)
    ls, gram, c1, c2 = ang_matrices(-2, 2, 8)
    out["A0_basis_check"] = {
        "alpha_beta_audited": [abs(2 + (-2)), abs(2 - (-2))],
        "goldberg_vs_audited_basis_abs_correlation_l2_to_l7": corr,
        "min_correlation": float(min(corr)),
        "goldberg_orthonormality_err": float(np.max(np.abs(gram - np.eye(len(ls))))),
        "audited_eigs_first4": [float(v) for v in ang["eigs"][:4]],
        "expected_eigs_(l-s)(l+s+1)": [float((l + 2) * (l - 1)) for l in range(2, 6)],
        "cos_matrix_diag_l2": float(c1[0, 0]),
        "cos_matrix_diag_expected_-ms/(l(l+1))": 4.0 / 6.0,
        "cos_matrix_l3_l2": float(c1[1, 0]),
    }

    # A1. Coefficient check of the BL Teukolsky time-domain terms (Teukolsky 1973 eq. 4.7 / (R2^2/Delta))
    coef_err = {}
    for chi in (0.686, 0.87):
        sol = fa.KerrTeukolsky2Plus1D(chi=chi, s=-2, m=2, rs_min=-28.0, rs_max=104.0, drs_target=0.22, nth=10)
        r = sol.r[:, None]
        a = chi
        dl_ = r * r - 2 * r + a * a
        r2 = r * r + a * a
        x = sol.x[None, :]
        s, m = -2, 2
        # independent transcription: [(R2^2/Dl - a^2 sin^2) d_tt + (4 a r/Dl)(i m) d_t - 2s(M(r^2-a^2)/Dl - r - i a cos) d_t
        #  + (a^2/Dl)(-m^2) - 2 s a (r-M)/Dl (i m)] * Dl / R2^2
        sig_ind = 1.0 - a * a * (1 - x * x) * dl_ / (r2 * r2)
        ct_ind = (4j * a * r * m / dl_ - 2 * s * ((r * r - a * a) / dl_ - r - 1j * a * x)) * dl_ / (r2 * r2)
        coef_err[f"chi_{chi}"] = {
            "max_abs_err_sigma": float(np.max(np.abs(sol.sig - sig_ind))),
            "max_rel_err_c_t": float(np.max(np.abs(sol.c_t - ct_ind)) / np.max(np.abs(ct_ind))),
            "ang_fac_equals_Delta_over_R2sq": float(np.max(np.abs(sol.ang_fac - dl_ / (r2 * r2)))),
            "inner_bc_damp_used": cplx(1j * m * sol.om_h + (-2.0 * s) * sol.kap_h),
            "inner_bc_damp_expected_imOmH_plus_4kappa": cplx(1j * m * sol.om_h + 4.0 * sol.kap_h),
        }
    out["A1_operator_coefficients"] = coef_err
    out["A1b_radial_operator_sympy"] = radial_operator_check(fa)

    # A2. Independent Leaver QNMs + literature anchors
    lit = {}
    for chi_l, ref in LIT_QNM.items():
        g = ref
        mw, _, _, res = leaver_qnm(chi_l, guess=g)
        lit[str(chi_l)] = {"leaver_independent": cplx(mw), "literature": cplx(ref), "abs_diff": float(abs(mw - ref)), "residual": res}
    out["A2_leaver_literature_anchors"] = lit

    qnm_rows = {}
    guesses = {0.0: 0.3737 - 0.0890j, 0.686: 0.5265 - 0.0813j, 0.720: 0.5418 - 0.0800j, 0.870: 0.6403 - 0.0692j}
    l3_guess = {0.0: 0.5994 - 0.0927j, 0.686: 0.7535 - 0.0847j, 0.720: 0.7700 - 0.0840j, 0.870: 0.86 - 0.08j}
    labels = {0.0: "Schwarzschild_ref", 0.686: "GW150914", 0.720: "GW190521", 0.870: "GW190517_055101"}
    leaver_store = {}
    for chi, g in guesses.items():
        mw, a_sep, vec, res = leaver_qnm(chi, guess=g)
        mw_deep, _, _, _ = leaver_qnm(chi, guess=g, depth=1200)
        mw3, _, _, _ = leaver_qnm(chi, ell=3, guess=l3_guess[chi])
        lab = labels[chi]
        wf = orig["pde_2plus1d_waveforms"][lab]
        w_aud_ref = complex(wf["M_omega_220_leaver_real"], wf["M_omega_220_leaver_imag"])
        w_aud_td = complex(wf["M_omega_220_2plus1d_real"], wf["M_omega_220_2plus1d_imag"])
        _, vec_at_td = spheroidal(-2, 2, chi * w_aud_td, 2)
        leaver_store[chi] = (mw, vec, mw3)
        qnm_rows[lab] = {
            "chi": chi,
            "leaver_independent_Momega220": cplx(mw),
            "continued_fraction_depth_600_vs_1200_absdiff": float(abs(mw - mw_deep)),
            "angular_separation_constant_A": cplx(a_sep),
            "audited_wave12_leaver_Momega220": cplx(w_aud_ref),
            "independent_vs_audited_leaver_absdiff": float(abs(mw - w_aud_ref)),
            "audited_2plus1d_Momega220_reported": cplx(w_aud_td),
            "audited_reported_rel_err": float(wf["qnm_rel_err"]),
            "audited_imag_part_rel_err": float(abs(w_aud_td.imag - mw.imag) / abs(mw.imag)),
            "leaver_Momega320": cplx(mw3),
            "spheroidal_b3_over_b2_abs": float(abs(vec[3])),
            "spheroidal_b3_over_b2_phase_rad": float(np.angle(vec[3])) if chi > 0 else 0.0,
            "spheroidal_b4_over_b2_abs": float(abs(vec[4])),
            "spheroidal_b3_over_b2_abs_at_audited_td_omega": float(abs(vec_at_td[3])),
            "reported_primary_l3_over_l2_mix": float(wf["primary_l3_over_l2_mode_mix"]),
            "reported_over_true_spheroidal": float(wf["primary_l3_over_l2_mode_mix"] / abs(vec[3])) if chi > 0 else 0.0,
        }
    out["A3_qnm_and_spheroidal_mixing"] = qnm_rows

    # A4. Live re-run of the audited (2+1)D PDE (identical settings to the audited main run) with
    #     (i) the audited extraction and (ii) a late-window / higher-order / joint two-channel extraction
    pde_rows = {}
    for chi in (0.0, 0.686, 0.720, 0.870):
        mw, vec, _ = leaver_store[chi]
        sol = fa.KerrTeukolsky2Plus1D(chi=chi, s=-2, m=2, rs_min=-28.0, rs_max=104.0, drs_target=0.22, nth=10)
        res = sol.evolve_primary(t_max=128.0, rs_init=14.0, sigma_init=2.5, obs_rs=42.0, inner_bc="absorb")
        t, l2, l3 = res["t"], res["wf_l2"], res["wf_l3"]
        mq = (t >= 68.0) & (t <= 114.0)
        w_code = fa.matrix_pencil_qnm(t[mq][::2], l2[mq][::2], order=6)
        mix_code = float(np.max(np.abs(l3[mq])) / max(np.max(np.abs(l2[mq])), 1e-30))
        late = {}
        for (t0, t1, order) in ((75.0, 125.0, 10), (80.0, 125.0, 10), (85.0, 125.0, 10), (85.0, 125.0, 12)):
            msk = (t >= t0) & (t <= t1)
            fr = mp_freqs(t[msk][::2], [l2[msk][::2]], order)
            k = int(np.argmin(np.abs(fr - mw)))
            late[f"l2_only_[{t0:.0f},{t1:.0f}]_order{order}"] = {
                "Momega": cplx(fr[k]),
                "rel_err_vs_independent_leaver": float(abs(fr[k] - mw) / abs(mw)),
            }
        row = {
            "audited_extraction_Momega": cplx(w_code),
            "audited_extraction_rel_err": float(abs(w_code - mw) / abs(mw)),
            "audited_extraction_mix_windowmax": mix_code,
            "late_window_extractions": late,
        }
        if chi > 0:
            joint = {}
            for (t0, t1, order) in ((80.0, 125.0, 8), (85.0, 125.0, 8), (85.0, 125.0, 10)):
                wj, ratio, r2_, r3_ = joint_mode_ratio(t, l2, l3, t0, t1, order, mw)
                joint[f"[{t0:.0f},{t1:.0f}]_order{order}"] = {
                    "Momega": cplx(wj),
                    "rel_err_vs_leaver": float(abs(wj - mw) / abs(mw)),
                    "pde_l3_over_l2_at_220_abs": float(abs(ratio)),
                    "pde_l3_over_l2_at_220_phase": float(np.angle(ratio)),
                    "fit_residual_l2": r2_,
                    "fit_residual_l3": r3_,
                }
            row["joint_two_channel_220_amplitude_ratio"] = joint
            best = joint["[85,125]_order10"]
            row["pde_vs_spheroidal_abs_ratio_diff"] = float(abs(best["pde_l3_over_l2_at_220_abs"] - abs(vec[3])))
            row["pde_vs_spheroidal_phase_diff_rad"] = float(abs(best["pde_l3_over_l2_at_220_phase"] - np.angle(vec[3])))
        pde_rows[str(chi)] = row
    out["A4_pde_live_rerun"] = pde_rows

    # A5. Radial-resolution dependence of the late-window QNM (is 0.6-1.1 % a solver floor?)
    conv = []
    mw686 = leaver_store[0.686][0]
    for drs in (0.32, 0.22, 0.16):
        sol = fa.KerrTeukolsky2Plus1D(chi=0.686, s=-2, m=2, rs_min=-28.0, rs_max=104.0, drs_target=drs, nth=10)
        res = sol.evolve_primary(t_max=128.0, rs_init=14.0, sigma_init=2.5, obs_rs=42.0, inner_bc="absorb")
        t, l2 = res["t"], res["wf_l2"]
        msk = (t >= 85.0) & (t <= 125.0)
        fr = mp_freqs(t[msk][::2], [l2[msk][::2]], 10)
        k = int(np.argmin(np.abs(fr - mw686)))
        mq = (t >= 68.0) & (t <= 114.0)
        w_code = fa.matrix_pencil_qnm(t[mq][::2], l2[mq][::2], order=6)
        conv.append(
            {
                "drs": float(sol.drs),
                "late_window_rel_err": float(abs(fr[k] - mw686) / abs(mw686)),
                "audited_extraction_rel_err": float(abs(w_code - mw686) / abs(mw686)),
            }
        )
    out["A5_resolution_vs_extraction"] = {
        "rows": conv,
        "audited_reported_radial_rows_rel_err": [r["rel_err_vs_leaver"] for r in orig["pde_controls"]["radial_convergence_s_neg2"]],
        "audited_reported_angular_rows_rel_err": [r["rel_err_vs_leaver"] for r in orig["pde_controls"]["angular_convergence_s_neg2"]],
    }
    return out


def section_a_loop_gain(fa, m1d, ct, orig: Dict[str, Any]) -> Dict[str, Any]:
    """Ergoregion loop gain: exact threshold behaviour vs the audited 457-point grid."""
    out: Dict[str, Any] = {}
    w_sn = np.linspace(0.06, 1.20, 457)
    for lab, chi in CHIS_EVENTS.items():
        th = ct.kerr_thermo(chi)
        w_th = th["two_Omega_H_M"]
        sn_grid = m1d.compute_kerr_sn_scattering(chi, w_sn, h_target=0.008)
        rb_grid = np.abs(fa.kerr_reflectivity_law(w_sn, chi, law="boltzmann"))
        prod_grid = np.abs(sn_grid["R_BH_left"]) * rb_grid
        w_fine = np.unique(np.concatenate([w_th + np.linspace(-0.02, 0.02, 81), [w_th]]))
        sn_f = m1d.compute_kerr_sn_scattering(chi, w_fine, h_target=0.008)
        rbh_f = np.abs(sn_f["R_BH_left"])
        rb_f = np.abs(fa.kerr_reflectivity_law(w_fine, chi, law="boltzmann"))
        prod_f = rbh_f * rb_f
        i_th = int(np.argmin(np.abs(w_fine - w_th)))
        k_grid = int(np.argmin(np.abs(w_sn - w_th)))
        out[lab] = {
            "chi": chi,
            "two_Omega_H": w_th,
            "grid_spacing": float(w_sn[1] - w_sn[0]),
            "nearest_grid_point_offset_from_threshold": float(w_sn[k_grid] - w_th),
            "audited_grid_max_loop_boltzmann_recomputed": float(np.max(prod_grid)),
            "audited_reported_max_loop_boltzmann": float(orig["pde_2plus1d_waveforms"][lab]["ergoregion_stability"]["max_loop_boltzmann"]),
            "audited_grid_max_R_BH_recomputed": float(np.max(np.abs(sn_grid["R_BH_left"]))),
            "R_B_at_threshold": float(rb_f[i_th]),
            "R_BH_at_threshold": float(rbh_f[i_th]),
            "loop_gain_at_threshold": float(prod_f[i_th]),
            "fine_grid_max_loop": float(np.max(prod_f)),
            "fine_grid_argmax_offset": float(w_fine[int(np.argmax(prod_f))] - w_th),
            "fine_grid_max_R_BH": float(np.max(rbh_f)),
        }
    # Schwarzschild: Boltzmann R_B -> 1 as omega -> 0; the audited 0.4705 is the omega_min = 0.06 grid edge.
    w_lo = np.array([0.02, 0.03, 0.04, 0.06])
    sn0 = m1d.compute_kerr_sn_scattering(0.0, w_lo, h_target=0.008)
    rb0 = np.abs(fa.kerr_reflectivity_law(w_lo, 0.0, law="boltzmann"))
    out["Schwarzschild_ref"] = {
        "omegas": [float(v) for v in w_lo],
        "R_B": [float(v) for v in rb0],
        "R_BH": [float(v) for v in np.abs(sn0["R_BH_left"])],
        "loop": [float(v) for v in rb0 * np.abs(sn0["R_BH_left"])],
        "audited_reported": float(orig["pde_2plus1d_waveforms"]["Schwarzschild_ref"]["ergoregion_stability"]["max_loop_boltzmann"]),
        "R_B_at_audited_grid_min_0p06": float(math.exp(-0.06 * 4.0 * math.pi)),
    }
    return out


def section_a_s0_controls(fa, orig: Dict[str, Any]) -> Dict[str, Any]:
    out: Dict[str, Any] = {}
    rows = orig["pde_controls"]["killing_energy_flux_balance_s0"]
    orders = []
    for i in range(len(rows) - 1):
        orders.append(math.log(rows[i]["rel_residual"] / rows[i + 1]["rel_residual"]) / math.log(rows[i]["drs"] / rows[i + 1]["drs"]))
    sol0 = fa.KerrTeukolsky2Plus1D(chi=0.686, s=0, m=2, rs_min=-28.0, rs_max=72.0, drs_target=0.30, nth=8)
    r0 = sol0.evolve_primary(t_max=48.0, rs_init=14.0, sigma_init=3.0, obs_rs=36.0, inner_bc="absorb", track_energy=True)
    out["energy_flux"] = {
        "reported_rel_residuals": [r["rel_residual"] for r in rows],
        "observed_orders": orders,
        "live_rerun_drs0p30_rel_residual": float(r0["energy_balance"]["rel_residual"]),
        "reported_drs0p30_rel_residual": float(rows[0]["rel_residual"]),
        "fraction_energy_lost_through_boundaries": float(-rows[-1]["flux_integral"] / rows[-1]["E0"]),
    }
    # Robin wall: linearity in r_robin and baseline mismatch between 'absorb' and 'robin r=0'
    sol = fa.KerrTeukolsky2Plus1D(chi=0.686, s=0, m=2, rs_min=-18.0, rs_max=90.0, drs_target=0.22, nth=8)
    kw = dict(t_max=180.0, rs_init=12.0, sigma_init=2.5, obs_rs=36.0)
    base_abs = sol.evolve_primary(inner_bc="absorb", **kw)
    base_r0 = sol.evolve_primary(inner_bc="robin_s0", r_robin=0.0, **kw)
    t = base_abs["t"]
    e1m = (t >= 78.0) & (t <= 122.0)
    rows_r = {}
    for rr in (0.25, 0.50, 0.75, 0.90):
        rw = sol.evolve_primary(inner_bc="robin_s0", r_robin=rr, **kw)
        rows_r[f"{rr:.2f}"] = {
            "echo1_vs_absorb_baseline": float(np.max(np.abs(rw["wf_l2"] - base_abs["wf_l2"])[e1m])),
            "echo1_vs_robin0_baseline": float(np.max(np.abs(rw["wf_l2"] - base_r0["wf_l2"])[e1m])),
            "finite": bool(rw["finite"]),
        }
    e_abs = np.array([rows_r[k]["echo1_vs_absorb_baseline"] for k in rows_r])
    e_r0 = np.array([rows_r[k]["echo1_vs_robin0_baseline"] for k in rows_r])
    rr_arr = np.array([0.25, 0.5, 0.75, 0.9])
    out["robin_wall"] = {
        "rows": rows_r,
        "ratio_090_over_050_absorb_baseline": float(e_abs[3] / e_abs[1]),
        "ratio_090_over_050_robin0_baseline": float(e_r0[3] / e_r0[1]),
        "reported_ratio": float(orig["pde_controls"]["direct_robin_wall_echoes_s0"]["echo1_scaling_ratio_R090_over_R050"]),
        "absorb_vs_robin0_baseline_mismatch_echo1_window": float(np.max(np.abs(base_r0["wf_l2"] - base_abs["wf_l2"])[e1m])),
        "linear_fit_slope_intercept_robin0_baseline": [float(v) for v in np.polyfit(rr_arr, e_r0, 1)],
        "max_rel_dev_from_proportional_robin0_baseline": float(np.max(np.abs(e_r0 / rr_arr - e_r0[1] / 0.5) / (e_r0[1] / 0.5))),
    }
    return out


# =============================================================================
# 4. Section B: live GWOSC whitening, injections, time slides, upper limits
# =============================================================================


def event_core(fa, ct, dl, spec: Dict[str, Any], bundle: Dict[str, Any]) -> Dict[str, Any]:
    """Faithful replication of the audited analyze_live_gwosc_event up to the time slides (lines 1095-1259)."""
    ev_name = spec["name"]
    chi_f = float(spec["chi_f"])
    sb_lo, sb_hi = spec["search_band_hz"]
    h1 = dl.load_gwosc_strain(ev_name, "H1")
    l1 = dl.load_gwosc_strain(ev_name, "L1")
    meta = json.loads(dl.verified_path(f"gwosc_{ev_name}_meta").read_text(encoding="utf-8"))
    ev_meta = next(iter(meta["events"].values()))
    m_f_det = float(ev_meta["final_mass_source"]) * (1.0 + float(ev_meta["redshift"]))
    m_sec = m_f_det * ct.G_MSUN_OVER_C3_S
    dt = float(h1["dt"])
    fs = 1.0 / dt
    n = len(h1["strain"])
    t_merger_rel = float(h1["gps_merger"] - h1["gps_start"])
    t_rel = np.arange(n) * dt - t_merger_rel
    f_p, psd_h1 = fa.estimate_offsource_psd(h1["strain"], fs, t_merger_rel)
    _, psd_l1 = fa.estimate_offsource_psd(l1["strain"], fs, t_merger_rel)

    t_prim_sec = bundle["_t_primary"] * m_sec
    pmask = bundle["_t_primary"] >= 36.0
    t_p_cut = t_prim_sec[pmask]
    h_p_cut = bundle["_h_qnm"][pmask]
    pk_p = int(np.argmax(np.abs(h_p_cut)))
    t_p_rel = t_p_cut - t_p_cut[pk_p]
    h_p_norm = h_p_cut / max(float(np.max(np.abs(h_p_cut))), 1e-30)
    t_grid = np.arange(n) * dt
    t_off_p = 0.06
    tmpl_qnm = np.zeros(n, dtype=np.complex128)
    t_ev_p = t_grid - t_off_p
    in_p = (t_ev_p >= t_p_rel[0]) & (t_ev_p <= t_p_rel[-1])
    tmpl_qnm[in_p] = np.interp(t_ev_p[in_p], t_p_rel, h_p_norm.real) + 1j * np.interp(t_ev_p[in_p], t_p_rel, h_p_norm.imag)
    tmpl_qnm = np.roll(tmpl_qnm, -int(round(t_off_p / dt)))

    z_qnm_h1, sig_qnm_h1 = fa.matched_filter_complex_snr(h1["strain"], dt, f_p, psd_h1, tmpl_qnm, sb_lo, sb_hi)
    z_qnm_l1, sig_qnm_l1 = fa.matched_filter_complex_snr(l1["strain"], dt, f_p, psd_l1, tmpl_qnm, sb_lo, sb_hi)
    m_idxs = np.where((t_rel >= -0.045) & (t_rel <= 0.045))[0]
    i_pk_h1 = int(m_idxs[int(np.argmax(np.abs(z_qnm_h1[m_idxs])))])
    l1_idxs = np.where(np.abs(t_rel - t_rel[i_pk_h1]) <= 0.0102)[0]
    i_pk_l1 = int(l1_idxs[int(np.argmax(np.abs(z_qnm_l1[l1_idxs])))])
    dshift_hl = i_pk_h1 - i_pk_l1
    dphi_hl = float(np.angle(z_qnm_l1[i_pk_l1] * np.conj(z_qnm_h1[i_pk_h1])))
    w_h1_q = sig_qnm_h1 / math.hypot(sig_qnm_h1, sig_qnm_l1)
    w_l1_q = sig_qnm_l1 / math.hypot(sig_qnm_h1, sig_qnm_l1)
    snr_qnm_coh = float(abs(w_h1_q * z_qnm_h1[i_pk_h1] + w_l1_q * np.exp(-1j * dphi_hl) * z_qnm_l1[i_pk_l1]))

    x_wall = ct.planck_wall_tortoise_x(float(ev_meta["final_mass_source"]), chi_f, wall_length_m=ct.L_PL_M)
    dt_echo = 2.0 * x_wall * m_sec
    hw = float(spec["wall_frac_halfwidth"])
    tmpl_boltz = fa.build_physical_echo_train_template(n, dt, m_f_det, chi_f, bundle, dt_echo, law="boltzmann", n_echoes=3)
    z_e_h1, sig_e_h1 = fa.matched_filter_complex_snr(h1["strain"], dt, f_p, psd_h1, tmpl_boltz, sb_lo, sb_hi)
    z_e_l1, sig_e_l1 = fa.matched_filter_complex_snr(l1["strain"], dt, f_p, psd_l1, tmpl_boltz, sb_lo, sb_hi)
    w_h1_e = sig_e_h1 / math.hypot(sig_e_h1, sig_e_l1)
    w_l1_e = sig_e_l1 / math.hypot(sig_e_h1, sig_e_l1)
    z_e_coh = w_h1_e * z_e_h1 + w_l1_e * np.roll(z_e_l1, dshift_hl) * np.exp(-1j * dphi_hl)
    t_post = t_rel - t_rel[i_pk_h1]
    on_win = (t_post >= dt_echo * (1 - hw)) & (t_post <= dt_echo * (1 + hw))
    on_idxs = np.where(on_win)[0]
    z_on_coh = float(np.max(np.abs(z_e_coh[on_win])))

    e_tmpl_qnm = float(np.sum(np.abs(tmpl_qnm) ** 2) * dt)
    e_tmpl_e1 = float(np.sum(np.abs(tmpl_boltz) ** 2) * dt)
    sig_net_qnm = math.hypot(sig_qnm_h1, sig_qnm_l1)
    sig_net_boltz = math.hypot(sig_e_h1, sig_e_l1)
    sof = (sig_net_boltz / math.sqrt(e_tmpl_e1)) / (sig_net_qnm / math.sqrt(e_tmpl_qnm))
    cb = bundle["cavity_boltzmann"]
    train_boost = math.sqrt(cb["E_tot3_over_E_QNM"] / cb["E_echo1_over_E_QNM"])
    slope = snr_qnm_coh * bundle["alpha_echo1_amp_per_RB_2plus1d"] * sof * train_boost

    win_len = int(len(on_idxs))
    safe_l = np.arange(int(2.5 * fs), int((t_merger_rel - 3.5) * fs) - win_len)
    safe_r = np.arange(int((t_merger_rel + 4.0) * fs), n - int(2.5 * fs) - win_len)
    return {
        "h1": h1, "l1": l1, "dt": dt, "fs": fs, "n": n, "t_rel": t_rel, "t_merger_rel": t_merger_rel,
        "f_p": f_p, "psd_h1": psd_h1, "psd_l1": psd_l1, "tmpl_qnm": tmpl_qnm, "tmpl_boltz": tmpl_boltz,
        "t_p_rel_first_s": float(t_p_rel[0]), "t_p_rel_last_s": float(t_p_rel[-1]),
        "z_qnm_h1": z_qnm_h1, "z_qnm_l1": z_qnm_l1, "sig_qnm_h1": sig_qnm_h1, "sig_qnm_l1": sig_qnm_l1,
        "i_pk_h1": i_pk_h1, "i_pk_l1": i_pk_l1, "dshift_hl": dshift_hl, "dphi_hl": dphi_hl,
        "w_h1_q": w_h1_q, "w_l1_q": w_l1_q, "snr_qnm_coh": snr_qnm_coh,
        "z_e_h1": z_e_h1, "z_e_l1": z_e_l1, "w_h1_e": w_h1_e, "w_l1_e": w_l1_e, "z_on_coh": z_on_coh,
        "sig_net_boltz": sig_net_boltz, "slope": slope, "win_len": win_len,
        "safe_starts": np.concatenate([safe_l, safe_r]), "sb": (sb_lo, sb_hi), "dt_echo": dt_echo,
    }


def time_slides(core: Dict[str, Any], seed: int, n_slides: int = 240) -> np.ndarray:
    """Exact replica of the audited slide loop for a given integer seed."""
    rng = np.random.default_rng(seed=seed)
    ss = core["safe_starts"]
    wl = core["win_len"]
    fs = core["fs"]
    out = np.empty(n_slides)
    rot = np.exp(-1j * core["dphi_hl"])
    for k in range(n_slides):
        i_h = int(ss[rng.integers(0, len(ss))])
        while True:
            i_l = int(ss[rng.integers(0, len(ss))])
            if abs(i_h - i_l) >= int(1.0 * fs):
                break
        z = core["w_h1_e"] * core["z_e_h1"][i_h : i_h + wl] + core["w_l1_e"] * core["z_e_l1"][i_l : i_l + wl] * rot
        out[k] = float(np.max(np.abs(z)))
    return out


def inject(fa, core: Dict[str, Any], snr_target: float, idx_inj_h1: int, slope_scale: float = 1.0) -> Dict[str, float]:
    """Replica of the audited injection block (lines 1294-1312) at arbitrary SNR / location / slope."""
    slope = core["slope"] * slope_scale
    rb_inj = snr_target / slope
    amp = slope * rb_inj / core["sig_net_boltz"]
    idx_l1 = idx_inj_h1 - core["dshift_hl"]
    tb = core["tmpl_boltz"]
    dt = core["dt"]
    f_p = core["f_p"]
    sb_lo, sb_hi = core["sb"]
    sig_h1 = amp * np.roll(tb.real, idx_inj_h1)
    sig_l1 = amp * np.roll(np.real(tb * np.exp(-1j * core["dphi_hl"])), idx_l1)
    rot = np.exp(-1j * core["dphi_hl"])
    zi_h1, _ = fa.matched_filter_complex_snr(core["h1"]["strain"] + sig_h1, dt, f_p, core["psd_h1"], tb, sb_lo, sb_hi)
    zi_l1, _ = fa.matched_filter_complex_snr(core["l1"]["strain"] + sig_l1, dt, f_p, core["psd_l1"], tb, sb_lo, sb_hi)
    zi_coh = core["w_h1_e"] * zi_h1 + core["w_l1_e"] * np.roll(zi_l1, core["dshift_hl"]) * rot
    fs = core["fs"]
    sl = slice(idx_inj_h1 - int(0.015 * fs), idx_inj_h1 + int(0.015 * fs) + 1)
    z_rec = float(np.max(np.abs(zi_coh[sl])))
    zc_h1, _ = fa.matched_filter_complex_snr(sig_h1, dt, f_p, core["psd_h1"], tb, sb_lo, sb_hi)
    zc_l1, _ = fa.matched_filter_complex_snr(sig_l1, dt, f_p, core["psd_l1"], tb, sb_lo, sb_hi)
    z_clean = complex(core["w_h1_e"] * zc_h1[idx_inj_h1] + core["w_l1_e"] * zc_l1[idx_l1] * rot)
    z_noise = complex(core["w_h1_e"] * core["z_e_h1"][idx_inj_h1] + core["w_l1_e"] * core["z_e_l1"][idx_l1] * rot)
    return {
        "snr_target": snr_target,
        "noiseless_ratio": float(abs(z_clean) / snr_target),
        "noiseless_recovered_R_B_over_injected": float((abs(z_clean) / slope) / rb_inj),
        "noisy_recovered": z_rec,
        "noise_only_coherent_z_at_injection": cplx(z_noise),
        "predicted_abs_signal_plus_noise_at_injection": float(abs(abs(z_clean) * np.exp(1j * np.angle(z_clean)) + z_noise)),
    }


def whitening_probes(fa, core: Dict[str, Any]) -> Dict[str, Any]:
    fs, n, dt = core["fs"], core["n"], core["dt"]
    tmr = core["t_merger_rel"]
    t_rel = core["t_rel"]
    sb_lo, sb_hi = core["sb"]
    nper = int(2.0 * fs)
    i_l0 = int(1.0 * fs)
    i_l1 = max(i_l0 + nper, int((tmr - 2.0) * fs))
    i_r0 = min(n - int(1.0 * fs) - nper, int((tmr + 4.0) * fs))
    i_r1 = n - int(1.0 * fs)
    k_left = (i_l1 - i_l0 - nper) // (nper // 2) + 1
    k_right = (i_r1 - i_r0 - nper) // (nper // 2) + 1
    # Hann (periodic, as scipy.welch uses) 50 % overlap periodogram correlation
    from scipy.signal import get_window

    w = get_window("hann", nper)
    rho = []
    for j in (1, 2):
        d = j * nper // 2
        rho.append(float((np.sum(w[: nper - d] * w[d:]) / np.sum(w * w)) ** 2) if d < nper else 0.0)

    def nu_eff(k):
        var = (1.0 / k) * (1.0 + 2.0 * sum((1.0 - j / k) * rho[j - 1] for j in (1, 2) if j < k))
        return 2.0 / var

    nu_l, nu_r = nu_eff(k_left), nu_eff(k_right)
    nu_comb = 2.0 / (0.25 * (2.0 / nu_l + 2.0 / nu_r))
    res: Dict[str, Any] = {
        "segment_lengths_s": [float((i_l1 - i_l0) / fs), float((i_r1 - i_r0) / fs)],
        "n_segments_left_right": [int(k_left), int(k_right)],
        "n_segments_total": int(k_left + k_right),
        "hann_50pct_periodogram_correlation_lag1": rho[0],
        "nu_eff_left_right_combined": [float(nu_l), float(nu_r), float(nu_comb)],
        "inverse_psd_bias_nu_over_nu_minus_2": float(nu_comb / (nu_comb - 2.0)),
        "out_of_sample_Z2_inflation_nu_over_nu_minus_4": float(nu_comb / (nu_comb - 4.0)),
        "psd_excluded_window_rel_merger_s": [float(i_l1 / fs - tmr), float(i_r0 / fs - tmr)],
    }
    off = (np.abs(t_rel) >= 4.0) & (np.abs(t_rel) <= 13.0)
    off_left = (t_rel <= -4.0) & (t_rel >= -13.0)
    off_right = (t_rel >= 4.0) & (t_rel <= 13.0)
    res["offsource_test_region_inside_psd_training_data"] = bool(
        np.all(((np.arange(n)[off] >= i_l0) & (np.arange(n)[off] < i_l1)) | ((np.arange(n)[off] >= i_r0) & (np.arange(n)[off] < i_r1)))
    )
    det_rows = {}
    for det in ("h1", "l1"):
        x = core[det]["strain"]
        f1, p1 = welch(x[i_l0:i_l1], fs=fs, nperseg=nper, window="hann")
        f2, p2 = welch(x[i_r0:i_r1], fs=fs, nperseg=nper, window="hann")
        band = (f1 >= sb_lo) & (f1 <= sb_hi)
        lr = np.log(p1[band] / p2[band])
        var_emp = float(np.var(lr))
        var_pred = float(polygamma(1, nu_l / 2.0) + polygamma(1, nu_r / 2.0))
        psd_code = core["psd_" + det]
        z_in, _ = fa.matched_filter_complex_snr(x, dt, core["f_p"], psd_code, core["tmpl_qnm"], sb_lo, sb_hi)
        z_lo, _ = fa.matched_filter_complex_snr(x, dt, f1, p1, core["tmpl_qnm"], sb_lo, sb_hi)  # PSD from left only
        z_ro, _ = fa.matched_filter_complex_snr(x, dt, f2, p2, core["tmpl_qnm"], sb_lo, sb_hi)  # PSD from right only
        rms = lambda z, m: float(np.sqrt(np.mean(np.abs(z[m]) ** 2)))  # noqa: E731
        lnl_in = 0.5 * np.abs(z_in[off]) ** 2
        det_rows[det.upper()] = {
            "rms_in_sample_code": rms(z_in, off),
            "rms_out_of_sample_right_region_psd_left": rms(z_lo, off_right),
            "rms_out_of_sample_left_region_psd_right": rms(z_ro, off_left),
            "rms_in_sample_right_region_psd_right": rms(z_ro, off_right),
            "rms_in_sample_left_region_psd_left": rms(z_lo, off_left),
            "frac_lnL_gt_4p6_in_sample_(Exp1_expect_0.0100)": float(np.mean(lnl_in > 4.6)),
            "frac_lnL_gt_6p9_in_sample_(Exp1_expect_0.0010)": float(np.mean(lnl_in > 6.9)),
            "var_log_left_right_psd_ratio_in_band_empirical": var_emp,
            "var_log_left_right_psd_ratio_gaussian_prediction": var_pred,
        }
    res["detectors"] = det_rows
    # Colored-Gaussian Monte Carlo of the identical procedure (in-sample RMS expectation)
    rng = np.random.default_rng(20261202)
    ffr = np.fft.rfftfreq(n, d=dt)
    mc_in, mc_out, mc_exc = [], [], []
    exc = (t_rel >= -1.8) & (t_rel <= 3.8)  # inside the audited PSD-excluded interval [-2 s, +4 s]
    for real in range(8):
        psd_true = np.interp(ffr, core["f_p"], core["psd_h1"])
        white = rng.standard_normal(n)
        xs = np.fft.irfft(np.fft.rfft(white) * np.sqrt(psd_true * fs / 2.0), n=n)
        fq, pq = fa.estimate_offsource_psd(xs, fs, tmr)
        z_in, _ = fa.matched_filter_complex_snr(xs, dt, fq, pq, core["tmpl_qnm"], sb_lo, sb_hi)
        f1, p1 = welch(xs[i_l0:i_l1], fs=fs, nperseg=nper, window="hann")
        z_lo, _ = fa.matched_filter_complex_snr(xs, dt, f1, p1, core["tmpl_qnm"], sb_lo, sb_hi)
        mc_in.append(float(np.sqrt(np.mean(np.abs(z_in[off]) ** 2))))
        mc_out.append(float(np.sqrt(np.mean(np.abs(z_lo[off_right]) ** 2))))
        mc_exc.append(float(np.sqrt(np.mean(np.abs(z_in[exc]) ** 2))))
    res["gaussian_mc_H1psd"] = {
        "n_realizations": 8,
        "rms_in_sample_mean_std": [float(np.mean(mc_in)), float(np.std(mc_in))],
        "rms_out_of_sample_single_side_psd_mean_std": [float(np.mean(mc_out)), float(np.std(mc_out))],
        "rms_code_psd_in_excluded_onsource_interval_mean_std": [float(np.mean(mc_exc)), float(np.std(mc_exc))],
        "onsource_over_background_Z2_ratio": float((np.mean(mc_exc) / np.mean(mc_in)) ** 2),
    }
    return res


def postpeak_snr(fa, core: Dict[str, Any]) -> Dict[str, Any]:
    """Coherent primary SNR with the template truncated to t >= t_peak (pre-peak PDE burst removed).

    The audited template is rolled so index 0 is its peak; samples with index >= n/2 are the
    pre-peak part. Zeroing them leaves a post-peak-only filter, normalized by its own sigma."""
    n = core["n"]
    tmpl_post = core["tmpl_qnm"].copy()
    tmpl_post[n // 2 :] = 0.0
    zs, sg = {}, {}
    half = int(0.005 * core["fs"])
    for det in ("h1", "l1"):
        z, sig = fa.matched_filter_complex_snr(core[det]["strain"], core["dt"], core["f_p"], core["psd_" + det], tmpl_post, *core["sb"])
        zs[det], sg[det] = z, sig
    w_h = sg["h1"] / math.hypot(sg["h1"], sg["l1"])
    w_l = sg["l1"] / math.hypot(sg["h1"], sg["l1"])
    rot = np.exp(-1j * core["dphi_hl"])
    ih, il = core["i_pk_h1"], core["i_pk_l1"]
    coh_at_pk = abs(w_h * zs["h1"][ih] + w_l * rot * zs["l1"][il])
    coh_series = w_h * zs["h1"] + w_l * rot * np.roll(zs["l1"], core["dshift_hl"])
    coh_max = float(np.max(np.abs(coh_series[ih - half : ih + half + 1])))
    return {
        "coherent_snr_full_template": float(core["snr_qnm_coh"]),
        "coherent_snr_postpeak_template_at_peak": float(coh_at_pk),
        "coherent_snr_postpeak_template_max_pm5ms": coh_max,
        "postpeak_over_full": float(coh_max / core["snr_qnm_coh"]),
        "sigma_postpeak_over_sigma_full_H1": float(sg["h1"] / core["sig_qnm_h1"]),
        "template_extent_rel_peak_ms": [1e3 * core["t_p_rel_first_s"], 1e3 * core["t_p_rel_last_s"]],
    }


def primary_background(core: Dict[str, Any], spacing_s: float = 0.1) -> Dict[str, Any]:
    """Off-source background of the audited primary statistic: H1 peak in +/-45 ms, L1 peak restricted to
    +/-10.2 ms of it, H1-L1 phase set from the same peaks (so |coh| = w_H|z_H| + w_L|z_L| identically)."""
    fs = core["fs"]
    t_rel = core["t_rel"]
    n = core["n"]
    zh, zl = np.abs(core["z_qnm_h1"]), np.abs(core["z_qnm_l1"])
    wh, wl = core["w_h1_q"], core["w_l1_q"]
    hw = int(0.045 * fs)
    lw = int(0.0102 * fs)
    anchors = [i for i in range(int(2.5 * fs), n - int(2.5 * fs), int(spacing_s * fs)) if abs(t_rel[i]) >= 4.0]
    stats = []
    for a in anchors:
        ih = a - hw + int(np.argmax(zh[a - hw : a + hw + 1]))
        il = ih - lw + int(np.argmax(zl[ih - lw : ih + lw + 1]))
        stats.append(wh * zh[ih] + wl * zl[il])
    stats = np.array(stats)
    ih, il = core["i_pk_h1"], core["i_pk_l1"]
    obs = float(wh * zh[ih] + wl * zl[il])
    return {
        "observed_identity_check_equals_reported": [obs, float(core["snr_qnm_coh"])],
        "n_offsource_anchors": int(len(stats)),
        "bg_quantiles_50_95_99_max": [float(np.quantile(stats, q)) for q in (0.5, 0.95, 0.99)] + [float(stats.max())],
        "empirical_p_value": float((np.sum(stats >= obs) + 1.0) / (len(stats) + 1.0)),
        "dt_HL_constrained_by_search_window_ms": 10.2,
    }


def echo_ratio_initial_data_dependence(bundle: Dict[str, Any], chi: float, fa) -> Dict[str, float]:
    """FD Echo-1 energy ratio E1/E_QNM for (i) the audited PDE primary spectrum (stored) and
    (ii) a pure 220 damped sinusoid h = exp(-i w220 t) theta(t), H(w) = i/(w - w220), using the
    audited Sasaki-Nakamura T_BH and the Boltzmann law on the same band 0.08 <= M w <= 1.15."""
    w220 = complex(bundle["M_omega_220_leaver_real"], bundle["M_omega_220_leaver_imag"])
    w = np.linspace(0.08, 1.15, 4000)
    tb = np.interp(w, bundle["_w_sn"], np.abs(bundle["_T_BH_sn"]))
    rb = np.abs(fa.kerr_reflectivity_law(w, chi, law="boltzmann"))
    h2 = 1.0 / np.abs(w - w220) ** 2
    ratio_pure = float(np.trapezoid((tb ** 4) * (rb ** 2) * h2, w) / np.trapezoid(h2, w))
    return {
        "E1_over_EQNM_fd_pde_pulse": float(bundle["E_echo1_over_E_QNM_fd_parseval"]),
        "E1_over_EQNM_2plus1d_pde": float(bundle["E_echo1_over_E_QNM_2plus1d_pde"]),
        "E1_over_EQNM_fd_pure_220_ringdown": ratio_pure,
        "amplitude_factor_pure_over_pde_fd": float(math.sqrt(ratio_pure / bundle["E_echo1_over_E_QNM_fd_parseval"])),
        "amplitude_factor_pde_td_over_fd": float(math.sqrt(bundle["pde_vs_fd_echo1_energy_ratio"])),
    }


def rice_ul(z_obs: float, slope: float, r_max: float) -> float:
    r_grid = np.linspace(0.0, r_max, 4001)
    mu = slope * r_grid
    ll = -0.5 * (z_obs - mu) ** 2 + np.log(np.maximum(i0e(z_obs * mu), 1e-300))
    post = np.exp(ll - ll.max())
    cdf = np.cumsum(post)
    cdf /= cdf[-1]
    return float(np.interp(0.90, cdf, r_grid))


def combined_ul(zs, slopes, scale, r_max) -> float:
    grid = np.linspace(0.0, r_max, 4001)
    lp = np.zeros_like(grid)
    for z, s_, sc in zip(zs, slopes, scale):
        mu = s_ * sc * grid
        lp += -0.5 * (z - mu) ** 2 + np.log(np.maximum(i0e(z * mu), 1e-300))
    cdf = np.cumsum(np.exp(lp - lp.max()))
    cdf /= cdf[-1]
    return float(np.interp(0.90, cdf, grid))


def cls_ul(zs, slopes, scale) -> float:
    """CLs 90 % UL using P(|mu + n| <= z_obs) (n complex unit Gaussian), conservative wrt window max."""
    def cls(x):
        num = 1.0
        den = 1.0
        for z, s_, sc in zip(zs, slopes, scale):
            num *= rice.cdf(z, s_ * sc * x)
            den *= rice.cdf(z, 0.0)
        return num / den - 0.10

    return float(brentq(cls, 0.0, 200.0))


def coverage_mc(bg_lists, slopes, scale, x_true_list, r_max, n_draw: int = 1500, seed: int = 7) -> Dict[str, Any]:
    """Coverage of the audited Rice-on-window-max Bayesian 90 % UL.

    Signal model: at the true echo sample |Z| = |mu + n| (n complex, unit variance per quadrature);
    the on-source window maximum is max(|mu + n|, B) with B drawn from the event's empirical
    time-slide window-maximum distribution (audited bg_lnL_samples -> z = sqrt(2 lnL))."""
    rng = np.random.default_rng(seed)
    out = {}
    for x_true in x_true_list:
        cover = 0
        for _ in range(n_draw):
            zs = []
            for bg, s_, sc in zip(bg_lists, slopes, scale):
                mu = s_ * sc * x_true
                n_c = rng.standard_normal() + 1j * rng.standard_normal()
                zs.append(max(abs(mu + n_c), float(bg[rng.integers(0, len(bg))])))
            ul = combined_ul(zs, slopes, scale, r_max) if len(zs) > 1 else rice_ul(zs[0], slopes[0] * scale[0], r_max)
            cover += int(ul >= x_true)
        out[f"{x_true:.3f}"] = float(cover / n_draw)
    return out


def log_like(zs, slopes, scale, x) -> float:
    tot = 0.0
    for z, s_, sc in zip(zs, slopes, scale):
        mu = s_ * sc * x
        tot += -0.5 * (z - mu) ** 2 + math.log(max(i0e(z * mu), 1e-300))
    return tot


def section_b_gwosc(fa, ct, dl, orig: Dict[str, Any]) -> Dict[str, Any]:
    out: Dict[str, Any] = {"events": {}}
    zs, slopes, rbp = [], [], []
    for spec in fa.EVENT_SPECS:
        name = spec["name"]
        rep = next(e for e in orig["live_gwosc_events"] if e["event"] == name)
        t0 = time.perf_counter()
        bundle = fa.build_2plus1d_kerr_echo_waveforms(chi=spec["chi_f"], drs_target=0.22, nth=10)
        core = event_core(fa, ct, dl, spec, bundle)
        ev: Dict[str, Any] = {}
        ev["replication"] = {
            "snr_qnm_coh": [core["snr_qnm_coh"], rep["primary_ringdown_positive_control"]["snr_coherent_H1L1"]],
            "z_on_coh": [core["z_on_coh"], rep["on_source_boltzmann"]["max_snr_coherent_H1L1"]],
            "slope_z_per_RB": [core["slope"], rep["calibration"]["expected_coherent_snr_per_unit_RB"]],
        }
        ev["whitening"] = whitening_probes(fa, core)
        # Injections: identity, slope invariance, linearity, noise phasor
        idx0 = int((core["t_merger_rel"] - 7.5) * core["fs"])
        inj = {}
        for snr in (4.0, 8.0, 16.0):
            inj[f"snr{snr:.0f}_code_location"] = inject(fa, core, snr, idx0)
        inj["snr8_slope_x0p5"] = inject(fa, core, 8.0, idx0, slope_scale=0.5)
        inj["snr8_slope_x2"] = inject(fa, core, 8.0, idx0, slope_scale=2.0)
        locs = [int((core["t_merger_rel"] + dtl) * core["fs"]) for dtl in
                (-12.5, -12.0, -11.0, -10.5, -10.0, -9.0, -8.5, -8.0, -7.0, -6.5, -6.0, -5.0, 5.0, 6.0, 6.5, 7.0, 8.0, 9.0, 10.0, 11.0)]
        rec8 = [inject(fa, core, 8.0, i)["noisy_recovered"] for i in locs]
        inj["snr8_20_offsource_locations"] = {
            "recovered": rec8,
            "mean": float(np.mean(rec8)),
            "std": float(np.std(rec8)),
            "min": float(np.min(rec8)),
            "reported_code_location_value": float(next(r for r in rep["injection_recovery_positive_controls"] if r["label"] == "bright_SNR8_control")["noisy_offsource_recovered_snr"]),
        }
        ev["injections"] = inj
        ev["primary_snr_postpeak"] = postpeak_snr(fa, core)
        ev["primary_detection_background"] = primary_background(core)
        ev["echo_energy_initial_data_dependence"] = echo_ratio_initial_data_dependence(bundle, float(spec["chi_f"]), fa)
        # Time-slide seed dependence (seed space of the audited formula is 130400 + [0, 9999])
        p_list = []
        bg_med = []
        for k in range(200):
            bg = time_slides(core, 130400 + 50 * k)
            p_list.append(float((np.sum(bg >= core["z_on_coh"]) + 1.0) / (len(bg) + 1.0)))
            bg_med.append(float(np.median(bg)))
        p_arr = np.array(p_list)
        ev["time_slides_seed_dependence"] = {
            "n_seeds": 200,
            "p_value_min_median_max": [float(p_arr.min()), float(np.median(p_arr)), float(p_arr.max())],
            "p_value_5_95_percentile": [float(np.quantile(p_arr, 0.05)), float(np.quantile(p_arr, 0.95))],
            "reported_p_value": float(rep["on_source_boltzmann"]["empirical_p_value"]),
            "bg_median_snr_spread": [float(np.min(bg_med)), float(np.max(bg_med))],
            "window_len_samples": int(core["win_len"]),
            "window_len_s": float(core["win_len"] / core["fs"]),
            "safe_pool_s": float(len(core["safe_starts"]) / core["fs"]),
            "independent_windows_per_detector": float(len(core["safe_starts"]) / max(core["win_len"], 1)),
        }
        ev["_p_samples"] = p_list
        # template support vs data end (circular wrap / Tukey taper) for right-pool background windows
        nz = np.nonzero(np.abs(core["tmpl_boltz"]) > 1e-6 * np.max(np.abs(core["tmpl_boltz"])))[0]
        nz_rel = np.where(nz > core["n"] // 2, nz - core["n"], nz)
        support_end = int(nz_rel.max())
        taper = int(0.04 * core["n"])
        ss = core["safe_starts"]
        ev["template_support"] = {
            "support_rel_echo1_s": [float(nz_rel.min() / core["fs"]), float(support_end / core["fs"])],
            "frac_bg_starts_whose_support_reaches_tukey_taper_or_wraps": float(np.mean(ss + core["win_len"] + support_end > core["n"] - taper)),
        }
        zs.append(core["z_on_coh"])
        slopes.append(core["slope"])
        rbp.append(float(rep["calibration"]["wave12_predicted_R_B"]))
        ev["upper_limits"] = {
            "rice_bayes_unbounded_prior6": rice_ul(core["z_on_coh"], core["slope"], 6.0),
            "rice_bayes_prior1": rice_ul(core["z_on_coh"], core["slope"], 1.0),
            "reported_unbounded_and_prior1": [rep["on_source_boltzmann"]["R_B_90CL_unbounded"], rep["on_source_boltzmann"]["R_B_90CL_physical_prior_le_1"]],
            "flat_likelihood_prior1_UL": 0.9,
            "cls_90_UL": cls_ul([core["z_on_coh"]], [core["slope"]], [1.0]),
            "physical_kappa1_RB_ceiling": float(rep["calibration"]["wave12_predicted_R_B"]),
            "likelihood_ratio_kappa1_vs_0": float(math.exp(log_like([core["z_on_coh"]], [core["slope"]], [rep["calibration"]["wave12_predicted_R_B"]], 1.0) - log_like([core["z_on_coh"]], [core["slope"]], [1.0], 0.0))),
        }
        out["events"][name] = ev
        print(f"  [B] {name} done in {time.perf_counter() - t0:.1f}s", flush=True)

    # Fisher combination: JSON values, and seed distribution
    p_rep = [next(e for e in orig["live_gwosc_events"] if e["event"] == s["name"])["on_source_boltzmann"]["empirical_p_value"] for s in fa.EVENT_SPECS]
    fstat = -2.0 * sum(math.log(p) for p in p_rep)
    p_mat = np.array([out["events"][s["name"]].pop("_p_samples") for s in fa.EVENT_SPECS])
    fis = -2.0 * np.sum(np.log(p_mat), axis=0)
    fis_p = chi2.sf(fis, df=6)
    out["fisher"] = {
        "reported_p_values": p_rep,
        "recomputed_stat": float(fstat),
        "recomputed_p": float(chi2.sf(fstat, df=6)),
        "reported_stat_p": [orig["combined_3event_bounds"]["fisher_combined_stat"], orig["combined_3event_bounds"]["fisher_combined_p_value"]],
        "seed_distribution_fisher_p_min_median_max": [float(fis_p.min()), float(np.median(fis_p)), float(fis_p.max())],
    }
    # Combined bounds: recompute, prior sensitivity, CLs, physical-range content
    ones = [1.0, 1.0, 1.0]
    comb_b = {
        "r0_reported": orig["combined_3event_bounds"]["universal_constant_RB_90CL_unbounded"],
        "kappa_reported": orig["combined_3event_bounds"]["wave12_boltzmann_multiplier_kappa_B_90CL"],
        "r0_recomputed_prior4": combined_ul(zs, slopes, ones, 4.0),
        "kappa_recomputed_prior20": combined_ul(zs, slopes, rbp, 20.0),
        "r0_prior_sensitivity": {str(rm): combined_ul(zs, slopes, ones, rm) for rm in (1.0, 2.0, 4.0, 8.0)},
        "kappa_prior_sensitivity": {str(km): combined_ul(zs, slopes, rbp, km) for km in (2.0, 5.0, 10.0, 20.0, 40.0)},
        "r0_cls90": cls_ul(zs, slopes, ones),
        "kappa_cls90": cls_ul(zs, slopes, rbp),
        "likelihood_ratio_kappa1_vs_kappa0": float(math.exp(log_like(zs, slopes, rbp, 1.0) - log_like(zs, slopes, rbp, 0.0))),
        "predicted_wave12_echo_snrs": [s_ * r for s_, r in zip(slopes, rbp)],
    }
    r0 = comb_b["r0_reported"]
    comb_b["implied_peak_reflectivity_at_2OmegaH_for_r0_bound"] = {s["name"]: r0 / r for s, r in zip(fa.EVENT_SPECS, rbp)}
    bgs = []
    for s in fa.EVENT_SPECS:
        rep = next(e for e in orig["live_gwosc_events"] if e["event"] == s["name"])
        bgs.append(np.sqrt(2.0 * np.array(rep["time_slide_negative_controls"]["bg_lnL_samples"])))
    comb_b["coverage_combined_r0_prior4_(target>=0.90)"] = coverage_mc(bgs, slopes, ones, [0.3, 0.5, 0.7, 1.0], 4.0, seed=11)
    comb_b["coverage_combined_kappa_prior20_(target>=0.90)"] = coverage_mc(bgs, slopes, rbp, [1.0, 2.5, 4.0], 20.0, seed=13)
    comb_b["coverage_single_event_GW150914_prior6_(target>=0.90)"] = coverage_mc(bgs[:1], slopes[:1], [1.0], [0.3, 0.6, 1.0], 6.0, seed=17)
    comb_b["implied_peak_reflectivity_for_kappa_bound"] = comb_b["kappa_reported"]
    out["combined"] = comb_b
    return out


# =============================================================================
# 5. Section C: test-suite audit (static) and seed non-determinism demo
# =============================================================================


def section_c_tests(audited_dir: Path) -> Dict[str, Any]:
    src = (audited_dir / "test_wave13_track4.py").read_text(encoding="utf-8")
    tree = ast.parse(src)
    fn = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name.startswith("test_front_a"))
    json_names = {"data", "ctrl", "flux_fine", "rb_s0", "wf_sch", "wf", "evs", "ev", "pc", "bright", "raw"}
    live_names = {"r0", "r2", "z_ts", "sigma_opt", "sol0", "sol2"}
    n_json, n_live, live_src = 0, 0, []
    for node in ast.walk(fn):
        if isinstance(node, ast.Assert):
            names = {n.id for n in ast.walk(node.test) if isinstance(n, ast.Name)}
            seg = ast.get_source_segment(src, node) or ""
            if names & live_names:
                n_live += 1
                live_src.append(" ".join(seg.split()))
            elif names & json_names:
                n_json += 1
    res = {
        "front_a_asserts_reading_stored_json": n_json,
        "front_a_asserts_on_live_recomputation": n_live,
        "live_assert_sources": live_src,
        "qnm_tolerance_in_test": 0.02,
        "mix_test_is_lower_bound_only_gt": 0.04,
    }
    seeds = []
    for hs in ("1", "2"):
        env = dict(os.environ, PYTHONHASHSEED=hs)
        p = subprocess.run(
            [sys.executable, "-c", "print(130400 + abs(hash('GW150914')) % 10000)"], capture_output=True, text=True, env=env, check=True
        )
        seeds.append(int(p.stdout.strip()))
    res["audited_slide_seed_under_PYTHONHASHSEED_1_and_2"] = seeds
    res["audited_slide_seed_is_process_dependent"] = bool(seeds[0] != seeds[1])
    return res


# =============================================================================
# 6. Driver
# =============================================================================


def sanitize(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): sanitize(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize(v) for v in obj]
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        if not math.isfinite(v):
            raise ValueError("non-finite value in probes payload")
        return v
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, complex):
        return cplx(obj)
    return obj


def main() -> None:
    t_start = time.perf_counter()
    with tempfile.TemporaryDirectory(prefix="t4a_audit_") as td:
        audited_dir = prepare_audited_tree(Path(td))
        orig = json.loads((audited_dir / "front_a_results.json").read_text(encoding="utf-8"))
        fa, ct, dl, m1d = import_audited(audited_dir)
        payload: Dict[str, Any] = {
            "audited_commit": AUDITED_COMMIT,
            "audited_folder": AUDITED_DIR_REL,
            "loader": "exploratory/wave14_gate0_hardening_and_dispatch/dataset_loaders.py (shimmed into a temp copy)",
        }
        print("[A] operator, Leaver, spheroidal mixing, PDE re-run ...", flush=True)
        payload["A_operator_qnm_mixing"] = section_a_operator_and_qnm(fa, orig)
        print("[A] ergoregion loop gain ...", flush=True)
        payload["A_loop_gain"] = section_a_loop_gain(fa, m1d, ct, orig)
        print("[A] s=0 energy/flux and Robin wall ...", flush=True)
        payload["A_s0_controls"] = section_a_s0_controls(fa, orig)
        print("[B] live GWOSC probes ...", flush=True)
        payload["B_gwosc"] = section_b_gwosc(fa, ct, dl, orig)
        print("[C] test-suite audit ...", flush=True)
        payload["C_tests"] = section_c_tests(audited_dir)
        for mod in ("front_a_kerr_teukolsky_gwosc", "common_track4", "dataset_loaders", "module1d_kerr_superradiant_echo_phase"):
            sys.modules.pop(mod, None)
    clean = sanitize(payload)
    text = json.dumps(clean, indent=2, allow_nan=False, sort_keys=True) + "\n"
    if BANNED in text.lower():
        raise ValueError("banned token in payload")
    OUT_JSON.write_text(text, encoding="utf-8")
    print(f"wrote {OUT_JSON.name} in {time.perf_counter() - t_start:.1f}s")


if __name__ == "__main__":
    main()
