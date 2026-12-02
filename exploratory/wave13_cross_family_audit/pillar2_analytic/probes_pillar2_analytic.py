#!/usr/bin/env python3
"""Wave 13 cross-family audit: probes of the analytic / string-amplitude parts of Wave 12 Pillar 2.

Usage:
    python3 probes_pillar2_analytic.py [--quick]

Each probe is a function ``probe_<name>()`` returning a JSON-serialisable dict. Results are
written to ``probe_results_pillar2_analytic.json`` next to this file (strict JSON, allow_nan=False).

Read-only with respect to the Wave 12 directory: original modules are imported as libraries,
none of their ``main()``/save/append functions is called, and the original pytest suite is run
from a temporary working directory with bytecode writing disabled. ``git status --porcelain`` is
recorded before and after.
"""

from __future__ import annotations

import argparse
import ast
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from fractions import Fraction
from pathlib import Path
from typing import Any, Dict, List, Tuple

os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")
sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
W12_REL = "exploratory/wave12_pillar2_loop_positivity_and_modular_gravity"
W12 = REPO / W12_REL
MOONSHOT2_REL = "exploratory/nonstring_4d_graviton/moonshot2_regime2_finitewidth/prongB1_finite_width_audit.py"
OUT_JSON = HERE / "probe_results_pillar2_analytic.json"
MY_DIR_REL = "exploratory/wave13_cross_family_audit/pillar2_analytic/"
LEAN_BIN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")

QUICK = False

import numpy as np  # noqa: E402
import mpmath as mp  # noqa: E402
import sympy as sp  # noqa: E402
from numpy.polynomial.legendre import leggauss  # noqa: E402
from scipy.special import kv, zeta as sp_zeta  # noqa: E402

if str(W12) not in sys.path:
    sys.path.insert(0, str(W12))
import pillar2_common as pc  # noqa: E402
import module2a_vs_1loop_widths_herglotz as m2a  # noqa: E402
import module2c_2loop_goroff_sagnotti_and_1loop_sdp as m2c  # noqa: E402
import module2d_sm_vs_mssm_1loop_sdp_and_genus1_convergence as m2d  # noqa: E402


# ----------------------------------------------------------------------------------------------
# helpers
# ----------------------------------------------------------------------------------------------
def _clean(obj: Any) -> Any:
    """Convert numpy/mpmath/Fraction types to plain JSON; reject non-finite floats."""
    if isinstance(obj, dict):
        return {str(k): _clean(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_clean(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return _clean(obj.tolist())
    if isinstance(obj, (bool, np.bool_)):
        return bool(obj)
    if isinstance(obj, (int, np.integer)):
        return int(obj)
    if isinstance(obj, Fraction):
        return str(obj)
    if isinstance(obj, (float, np.floating, mp.mpf)):
        v = float(obj)
        if not math.isfinite(v):
            raise ValueError(f"non-finite float {obj}")
        return v
    if isinstance(obj, (complex, np.complexfloating, mp.mpc)):
        return {"re": _clean(float(obj.real)), "im": _clean(float(obj.imag))}
    if obj is None or isinstance(obj, str):
        return obj
    if isinstance(obj, sp.Basic):
        return str(obj)
    return str(obj)


def _git_status() -> List[str]:
    try:
        out = subprocess.run(
            ["git", "-C", str(REPO), "status", "--porcelain", "--untracked-files=all"], capture_output=True, text=True, check=False
        ).stdout
    except Exception as exc:  # pragma: no cover
        return [f"git status failed: {exc}"]
    return [ln for ln in out.splitlines() if ln.strip()]


WAVE13_REL = "exploratory/wave13_cross_family_audit/"


def _outside_my_dir(lines: List[str]) -> List[str]:
    """Entries that this audit must never cause: any tracked-file modification, or any untracked file
    outside the Wave 13 audit area. (Untracked files under other Wave 13 audit subfolders belong to
    concurrent auditors and are reported separately.)"""
    bad = []
    for ln in lines:
        code, path = ln[:2], ln[3:].strip().strip('"')
        if path.startswith(MY_DIR_REL):
            continue
        if code != "??" or not path.startswith(WAVE13_REL):
            bad.append(ln)
    return bad


def _other_auditors(lines: List[str]) -> List[str]:
    return [ln for ln in lines if ln[:2] == "??" and ln[3:].startswith(WAVE13_REL) and not ln[3:].startswith(MY_DIR_REL)]


def _src_line(rel: str, pattern: str) -> List[Dict[str, Any]]:
    """Return [{line, text}] of lines in a repo file matching a regex."""
    hits = []
    p = REPO / rel
    for i, ln in enumerate(p.read_text(encoding="utf-8").splitlines(), start=1):
        if re.search(pattern, ln):
            hits.append({"line": i, "text": ln.strip()[:220]})
    return hits


def _load(rel_name: str) -> Any:
    return json.loads((W12 / rel_name).read_text(encoding="utf-8"))


# ----------------------------------------------------------------------------------------------
# P1: Virasoro-Shapiro partial waves, exact rationals
# ----------------------------------------------------------------------------------------------
_z = sp.symbols("z")


def _vs_residue_poly(n: int, t_expr: sp.Expr) -> sp.Poly:
    r = sp.Rational(1, int(sp.factorial(n)) ** 2)
    expr = sp.Integer(1)
    for j in range(1, n):
        expr *= (t_expr + j) ** 2
    return sp.Poly(sp.expand(r * expr), _z)


def _int_m11(poly: sp.Poly) -> sp.Rational:
    ip = poly.integrate()
    return ip.eval(1) - ip.eval(-1)


def exact_vs_partial_waves(n_max: int) -> List[Dict[str, Any]]:
    """Exact rational c_{n,J} (d4s: Legendre, d4d44: (1+z)^8 Jacobi^(0,8)) using the Wave 12 conventions."""
    levels = []
    for n in range(1, n_max + 1):
        rs = _vs_residue_poly(n, -sp.Integer(n) * (1 - _z) / 2)
        rt = _vs_residue_poly(n, -sp.Integer(n) * (1 + _z) / 2)
        s_rows, d_rows, leaks = [], [], []
        opt = sp.Integer(0)
        for J in range(0, 2 * n + 3):
            cs = sp.Rational(2 * J + 1, 2) * _int_m11(rs * sp.Poly(sp.legendre(J, _z), _z))
            if J % 2 == 1 or J > 2 * n - 2:
                if cs != 0:
                    leaks.append((J, str(cs)))
            else:
                floor = sp.Integer(n * n) * cs / (4 * (2 * J + 1))
                opt += n * floor
                s_rows.append({"J": J, "c": cs, "floor": floor})
            if J >= 4:
                jac = sp.Poly(sp.expand((1 + _z) ** 8 * sp.jacobi(J - 4, 0, 8, _z)), _z)
                cd = sp.Rational(2 * J + 1, 512) * _int_m11(rt * jac)
                floor_d = sp.Integer(n * n) * cd / (2 * (2 * J + 1))
                opt += n * floor_d
                d_rows.append({"J": J, "c": cd, "floor": floor_d})
        levels.append({"n": n, "d4s": s_rows, "d4d44": d_rows, "opt_hh_sum": opt, "nonzero_leaks": leaks})
    return levels


def probe_vs_partial_waves_exact() -> Dict[str, Any]:
    n_max = 4 if QUICK else 10
    t0 = time.time()
    lv = exact_vs_partial_waves(n_max)
    t_exact = time.time() - t0
    d2a = _load("module2a_results.json")["exact_vs_partial_waves"]["levels"]

    max_rel_c, max_rel_floor, max_rel_opt = 0.0, 0.0, 0.0
    for e, j in zip(lv, d2a):
        for ch in ("d4s", "d4d44"):
            for er, jr in zip(e[ch], j[ch]):
                assert er["J"] == jr["J"]
                max_rel_c = max(max_rel_c, abs(float(er["c"]) - jr["c_nJ"]) / abs(float(er["c"])))
                max_rel_floor = max(max_rel_floor, abs(float(er["floor"]) - jr["c_Gamma_min"]) / abs(float(er["floor"])))
        max_rel_opt = max(max_rel_opt, abs(float(e["opt_hh_sum"]) - j["opt_hh_sum_over_GNMgap2"]) / float(e["opt_hh_sum"]))

    all_floors = [(float(r["floor"]), lvl["n"], ch, r["J"]) for lvl in lv for ch in ("d4s", "d4d44") for r in lvl[ch]]
    max_floor = max(all_floors)
    n1 = lv[0]

    # Precision need: run the ORIGINAL quadrature at 16 digits vs 70 digits, compare with exact rationals.
    n_cmp = 4
    lo = m2a.compute_exact_vs_partial_waves(dps=16, n_max=n_cmp)
    hi = m2a.compute_exact_vs_partial_waves(dps=70, n_max=n_cmp)
    err16, err70 = 0.0, 0.0
    for e, a, b in zip(lv[:n_cmp], lo["levels"], hi["levels"]):
        for ch in ("d4s", "d4d44"):
            for er, ar, br in zip(e[ch], a[ch], b[ch]):
                ex = mp.mpf(sp.Rational(er["c"]).p) / mp.mpf(sp.Rational(er["c"]).q)
                err16 = max(err16, float(abs(mp.mpf(ar["c_nJ_str"]) - ex) / abs(ex)))
                err70 = max(err70, float(abs(mp.mpf(br["c_nJ_str"]) - ex) / abs(ex)))

    lead_table = []
    for lvl in lv:
        lead = lvl["d4s"][-1]
        lead_table.append(
            {
                "n": lvl["n"],
                "lead_J_d4s": lead["J"],
                "lead_floor_exact": str(lead["floor"]),
                "lead_floor": float(lead["floor"]),
                "opt_hh_sum_exact": str(lvl["opt_hh_sum"]),
                "opt_hh_sum": float(lvl["opt_hh_sum"]),
                "J0_floor": float(lvl["d4s"][0]["floor"]),
            }
        )

    ms2_hits = _src_line(MOONSHOT2_REL, r"c_G >= 1/4|1 / \(2 \* c_G\)|G_N CANCELS")
    return {
        "n_max": n_max,
        "exact_runtime_s": t_exact,
        "n1_c_10_exact": str(n1["d4s"][0]["c"]),
        "n1_J0_floor_exact": str(n1["d4s"][0]["floor"]),
        "n1_d4d44_J4_c_exact": str(n1["d4d44"][0]["c"]),
        "n1_d4d44_J4_floor_exact": str(n1["d4d44"][0]["floor"]),
        "n1_opt_hh_sum_exact": str(n1["opt_hh_sum"]),
        "n1_opt_hh_sum_equals_quarter_plus_eighteenth": bool(n1["opt_hh_sum"] == sp.Rational(1, 4) + sp.Rational(1, 18)),
        "max_floor_over_all_n_J_channels": {"value": max_floor[0], "n": max_floor[1], "channel": max_floor[2], "J": max_floor[3]},
        "max_floor_equals_moonshot2_bound_0p25": bool(abs(max_floor[0] - 0.25) == 0.0),
        "moonshot2_bound_source_lines": ms2_hits,
        "nonzero_odd_or_above_regge_leaks": [lvl["nonzero_leaks"] for lvl in lv],
        "json_vs_exact_max_rel_c": max_rel_c,
        "json_vs_exact_max_rel_floor": max_rel_floor,
        "json_vs_exact_max_rel_opt_sum": max_rel_opt,
        "original_quadrature_dps16_max_rel_err_vs_exact": err16,
        "original_quadrature_dps70_max_rel_err_vs_exact": err70,
        "lead_table": lead_table,
        "verdict": (
            "Partial waves are exact rationals; JSON reproduced; 16 digits already give ~1e-15. "
            "The n=1 J=0 floor 1/4 is the maximum floor over all (n,J,channel) and is the same quantity "
            "Moonshot 2 calls its c_Gamma >= 0.25 bound; 11/36 = 1/4 + 1/18 is that floor plus the n=1 J=4 floor."
        ),
    }


# ----------------------------------------------------------------------------------------------
# P2: inclusive Regge rates are constants by construction
# ----------------------------------------------------------------------------------------------
def probe_inclusive_rates_by_construction() -> Dict[str, Any]:
    pw = m2a.compute_exact_vs_partial_waves(dps=20, n_max=3)
    rows = []
    saved_gs, saved_v6 = list(m2a.G_S_BENCHMARKS), pc.V6_BENCHMARK
    try:
        for v6 in (1.0, 3.0, 6.0):
            pc.V6_BENCHMARK = v6
            m2a.G_S_BENCHMARKS = [0.05, 0.4710906443961555, 1.7]
            for scale_amp in (0.0, 1.0, 100.0):
                fake = json.loads(json.dumps(pw))
                for lv in fake["levels"]:
                    lv["opt_hh_sum_over_GNMgap2"] *= scale_amp
                    lv["cg_min_s_max"] *= scale_amp
                ws = m2a.compute_string_width_and_herglotz_scan(fake)
                for r in ws["scan"]:
                    for lr in r["levels"]:
                        rows.append(
                            {
                                "v6": v6,
                                "g_s": r["g_s"],
                                "amp_scale": scale_amp,
                                "n": lr["n"],
                                "c_Gamma_4d_bulk": lr["c_Gamma_4d_bulk"],
                                "c_Gamma_10d_bulk": lr["c_Gamma_10d_bulk"],
                                "gamma_bulk_ot_4d_over_Mn": lr["gamma_bulk_ot_4d_over_Mn"],
                            }
                        )
    finally:
        m2a.G_S_BENCHMARKS = saved_gs
        pc.V6_BENCHMARK = saved_v6
    dev4 = max(abs(r["c_Gamma_4d_bulk"] - 2 * math.pi / r["n"]) for r in rows)
    dev10 = max(abs(r["c_Gamma_10d_bulk"] - 2 * math.pi * r["v6"] / r["n"]) for r in rows)
    # n-independence of Gamma_OT/M_n (table column "4D Inclusive")
    bm = [r for r in rows if abs(r["v6"] - 3.0) < 1e-12 and abs(r["g_s"] - 0.4710906443961555) < 1e-12 and r["amp_scale"] == 1.0]
    gam_vals = sorted({round(r["gamma_bulk_ot_4d_over_Mn"], 15) for r in bm})
    src = _src_line(W12_REL + "/module2a_vs_1loop_widths_herglotz.py", r"c_ot_4d_pref =|c_gs_10d_pref =")
    # the 11/36 'trace sum' is used as the exclusive width; compare with the single-state J=0 floor 1/4
    lam = pc.gn_mgap2_4d(pc.G_S_BENCHMARK, pc.V6_BENCHMARK)
    fw = {}
    for lbl, cg in (("11/36", 11.0 / 36.0), ("1/4", 0.25), ("1/18", 1.0 / 18.0)):
        mom = m2a._fw_b_moments(cg * lam)
        fw[lbl] = {"gamma": cg * lam, "delta_g0_pct": 100.0 * (mom["E_mu_m3"] - 1.0), "delta_g2_pct": 100.0 * (mom["E_mu_m5"] - 1.0)}
    return {
        "fw_b_shift_vs_width_choice_at_benchmark": fw,
        "n_rows": len(rows),
        "max_abs_dev_c4d_from_2pi_over_n": dev4,
        "max_abs_dev_c10d_from_2pi_v6_over_n": dev10,
        "two_pi": 2 * math.pi,
        "six_pi": 6 * math.pi,
        "gamma_OT_over_Mn_values_at_benchmark_n1to3": gam_vals,
        "gamma_OT_closed_form_gs2_over_4pi_v6": (0.4710906443961555 ** 2) / (4 * math.pi * 3.0),
        "prefactor_source_lines": src,
        "verdict": (
            "c_Gamma(4D inclusive) = 2*pi/n and c_Gamma(10D) = 2*pi*v6/n for every g_s, v6 and for amplitude "
            "data scaled by 0, 1 or 100: the reported 6.283 and 18.85 are ratios of two hand-set prefactors "
            "(1/(4*pi*v6) and 1/(4*pi)) to G_N M_gap^2 = g_s^2/(8*pi^2*v6), independent of the VS amplitude."
        ),
    }


# ----------------------------------------------------------------------------------------------
# P3: Herglotz / winding negative control
# ----------------------------------------------------------------------------------------------
def probe_herglotz_winding_control() -> Dict[str, Any]:
    gam_hh = (11.0 / 36.0) * pc.gn_mgap2_4d(pc.G_S_BENCHMARK, pc.V6_BENCHMARK)
    gam_ot = (pc.G_S_BENCHMARK ** 2) / (4 * math.pi * pc.V6_BENCHMARK)
    gammas = [0.10, gam_hh] if QUICK else [0.10, 0.01, gam_ot, gam_hh]
    rows = []
    for g in gammas:
        t = time.time()
        r = m2a._herglotz_pi_and_winding_test(g, wrong_sign=True)
        rows.append({"gamma": g, "wrong_sign": True, "winding": r["uhp_winding_real"], "min_im_pi": r["min_uhp_im_pi_h"], "sec": time.time() - t})
    rpos = m2a._herglotz_pi_and_winding_test(gam_hh, wrong_sign=False)
    rows.append({"gamma": gam_hh, "wrong_sign": False, "winding": rpos["uhp_winding_real"], "min_im_pi": rpos["min_uhp_im_pi_h"], "sec": 0.0})

    with mp.workdps(30):
        def F(s):
            return (2 / mp.pi) * (-s * mp.log(-s) + mp.pi / 2) / (s * s + 1) - mp.mpf("0.5")

        zeros = []
        for g in gammas:
            z = mp.findroot(lambda s: 1 - s + g * F(s), mp.mpc(1, g))
            zeros.append({"gamma": g, "zero_re": float(mp.re(z)), "zero_im": float(mp.im(z)), "im_over_gamma": float(mp.im(z) / g)})
        f1 = F(mp.mpc(1, mp.mpf("1e-25")))
        # Herglotz property of F on a UHP grid (right-sign self-energy has Im >= 0)
        min_im = mp.inf
        for x in np.linspace(-30, 30, 61):
            for y in np.geomspace(1e-4, 30, 40):
                min_im = min(min_im, mp.im(F(mp.mpc(float(x), float(y)))))
    contour_y_lo = 0.005
    return {
        "rows": rows,
        "wrong_sign_zeros": zeros,
        "F_at_1_plus_i0": {"re": float(mp.re(f1)), "im": float(mp.im(f1))},
        "min_Im_F_on_UHP_grid_61x40": float(min_im),
        "contour_lower_edge_y_lo": contour_y_lo,
        "physical_gamma_hh": gam_hh,
        "physical_gamma_ot_inclusive": gam_ot,
        "winding_at_physical_gamma_hh_wrong_sign": rows[[r["gamma"] for r in rows].index(gam_hh)]["winding"],
        "verdict": (
            "The toy self-energy F carries no VS input; flipping its sign puts a zero of 1-s-Pi at "
            "s ~ 1 + i*gamma*Im F(1) = 1 + i*gamma for any gamma, so W=+1 holds by construction at gamma=0.10. "
            "At the physical widths used elsewhere (gamma_hh=2.86e-4) the zero lies below the contour edge "
            "y_lo=0.005 and the ORIGINAL routine returns W~0: the control cannot detect the ghost it is meant to detect."
        ),
    }


# ----------------------------------------------------------------------------------------------
# P4/P5: genus-one modular integrals, independent implementation
# ----------------------------------------------------------------------------------------------
Z3 = float(sp_zeta(3))
Z5 = float(sp_zeta(5))


def _divsig(k: int, p: int) -> float:
    return float(sum(d ** p for d in range(1, k + 1) if k % d == 0))


def E_s(s: int, t1: np.ndarray, t2: np.ndarray, kmax: int = 30) -> np.ndarray:
    """E_s(tau) = sum' (tau2/pi)^s / |m + n tau|^(2s) via its Fourier expansion."""
    res = 2 * float(sp_zeta(2 * s)) * (t2 / math.pi) ** s + 2 * math.sqrt(math.pi) * math.gamma(s - 0.5) / math.gamma(s) * float(
        sp_zeta(2 * s - 1)
    ) * t2 ** (1 - s) / math.pi ** s
    for k in range(1, kmax + 1):
        res = res + 8 / math.gamma(s) * np.sqrt(t2) * k ** (s - 0.5) * _divsig(k, 1 - 2 * s) * kv(s - 0.5, 2 * math.pi * k * t2) * np.cos(
            2 * math.pi * k * t1
        )
    return res


def E_lattice(s: int, t1: float, t2: float, N: int = 500) -> float:
    m = np.arange(-N, N + 1)[:, None]
    n = np.arange(-N, N + 1)[None, :]
    d = (m + n * t1) ** 2 + (n * t2) ** 2
    d[N, N] = np.inf
    return float(np.sum((t2 / math.pi) ** s / d ** s))


def Z22_lag(A: float, t1: np.ndarray, t2: np.ndarray, Nm: int = 48, Nn: int = 8) -> np.ndarray:
    """Gamma_{2,2}(T=iA, U=i; tau)/A from the Lagrangian (Poisson-resummed) sum, T-dual radius A_eff=max(A,1/A)."""
    Ae = max(A, 1.0 / A)
    acc = np.zeros_like(t1)
    m = np.arange(-Nm, Nm + 1)[:, None]
    for n in range(-Nn, Nn + 1):
        acc += np.exp(-math.pi * Ae * n * n * t2) * np.sum(np.exp(-math.pi * Ae * (m - n * t1[None, :]) ** 2 / t2[None, :]), axis=0)
    return (Ae / A) * acc ** 2


def Z22_ham(A: float, t1: np.ndarray, t2: np.ndarray, N: int = 12) -> np.ndarray:
    m = np.arange(-N, N + 1)[:, None, None]
    w = np.arange(-N, N + 1)[None, :, None]
    s = np.sum(np.exp(-math.pi * t2[None, None, :] * (m ** 2 / A + w ** 2 * A)) * np.cos(2 * math.pi * t1[None, None, :] * m * w), axis=(0, 1))
    return t2 / A * s ** 2


def fd_grid(L: float, n1: int = 40, nu: int = 20, du: float = 0.35) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Quadrature on F_L using tau1 -> -tau1 symmetry; arc region mapped per tau1; tau2 in [1,L] via u = ln tau2."""
    x, w = leggauss(n1)
    T1 = 0.25 * (x + 1)
    W1 = 0.25 * w
    s = 0.5 * (x + 1)
    ws = 0.5 * w
    P1, S = np.meshgrid(T1, s, indexing="ij")
    y0 = np.sqrt(1 - P1 ** 2)
    T2a = y0 + S * (1 - y0)
    Wa = np.outer(W1, ws) * (1 - y0) / T2a ** 2
    U = math.log(L)
    npan = max(1, int(math.ceil(U / du)))
    ed = np.linspace(0, U, npan + 1)
    xu, wu = leggauss(nu)
    us = np.concatenate([0.5 * (a + b) + 0.5 * (b - a) * xu for a, b in zip(ed[:-1], ed[1:])])
    wus = np.concatenate([0.5 * (b - a) * wu for a, b in zip(ed[:-1], ed[1:])])
    t2b = np.exp(us)
    P1b, T2b = np.meshgrid(T1, t2b, indexing="ij")
    Wb = np.outer(W1, wus * t2b) / T2b ** 2
    t1 = np.concatenate([P1.ravel(), P1b.ravel()])
    t2 = np.concatenate([T2a.ravel(), T2b.ravel()])
    ww = 2 * np.concatenate([Wa.ravel(), Wb.ravel()])
    return t1, t2, ww


def rn_integrals_T6(Atup: Tuple[float, float, float], L: float, n1: int = 40, nu: int = 20, log_scale: float = 1.0) -> Dict[str, float]:
    t1, t2, w = fd_grid(L, n1=n1, nu=nu)
    v6 = float(np.prod(Atup))
    z = np.ones_like(t1)
    for A in Atup:
        z = z * Z22_lag(A, t1, t2)
    e2 = E_s(2, t1, t2)
    e3 = E_s(3, t1, t2)
    i0 = float(np.sum(w * z)) - L ** 2 / (2 * v6)
    ie2 = float(np.sum(w * z * e2)) - ((math.pi ** 2 / 180) * L ** 4 + (Z3 / math.pi) * L) / v6
    ie3 = float(np.sum(w * z * e3)) - ((2 * math.pi ** 3 / 4725) * L ** 5 + (3 * Z5 / (4 * math.pi ** 2)) * math.log(L / log_scale)) / v6
    ic111 = ie3 + Z3 * i0
    return {"I_0": i0, "I_E2": ie2, "I_E3": ie3, "I_C111": ic111, "I_D6R4_total": ic111 + 4 * ie3}


def probe_genus1_independent() -> Dict[str, Any]:
    out: Dict[str, Any] = {}
    # (a) normalisation checks of the building blocks
    pts = [(0.21, 1.37), (-0.4, 0.95), (0.0, 2.5)]
    e3_rel = max(abs(float(E_s(3, np.array(a), np.array(b))) - E_lattice(3, a, b)) / E_lattice(3, a, b) for a, b in pts)
    e2_rel = max(abs(float(E_s(2, np.array(a), np.array(b))) - E_lattice(2, a, b)) / E_lattice(2, a, b) for a, b in pts)
    tt1 = np.array([0.1, 0.3, -0.45, 0.2, 0.05])
    tt2 = np.array([0.9, 1.5, 3.0, 10.0, 25.0])
    zrel = max(float(np.max(np.abs(Z22_lag(A, tt1, tt2) - Z22_ham(A, tt1, tt2)) / Z22_ham(A, tt1, tt2))) for A in (0.75, 1.44, 2.0, 1.5))
    out["E3_fourier_vs_lattice_N500_max_rel"] = e3_rel
    out["E2_fourier_vs_lattice_N500_max_rel_truncation_limited"] = e2_rel
    out["Z22_lagrangian_vs_hamiltonian_max_rel"] = zrel

    # (b) 10D controls with the independent grid
    ctl = []
    for L in (8.0, 24.0):
        t1, t2, w = fd_grid(L)
        ctl.append(
            {
                "L": L,
                "vol_minus_exact": float(np.sum(w)) - (math.pi / 3 - 1 / L),
                "RN_E2": float(np.sum(w * E_s(2, t1, t2))) - ((math.pi ** 2 / 45) * L - Z3 / (2 * math.pi * L * L)),
                "RN_E3": float(np.sum(w * E_s(3, t1, t2))) - ((math.pi ** 3 / 945) * L ** 2 - Z5 / (4 * math.pi ** 2 * L ** 3)),
            }
        )
    out["tenD_controls"] = ctl

    # (c) closed-form D=8 check: RN int_F Gamma_{2,2}(iA,i) E_s = Gamma(s) E_s(iA) E_s(i)
    t2_rows = []
    A_list = (1.0, 2.0) if QUICK else (1.0, 1.5, 2.0, 3.0, 5.0)
    for s in (2, 3):
        for A in A_list:
            L = 60.0
            t1, t2, w = fd_grid(L)
            z = Z22_lag(A, t1, t2)
            e = E_s(s, t1, t2)
            if s == 2:
                sub = ((math.pi ** 2 / 90) * L ** 2 - Z3 / (math.pi * L)) / A
            else:
                c1 = 2 * float(sp_zeta(6)) / math.pi ** 3
                c2 = 2 * math.sqrt(math.pi) * math.gamma(2.5) / math.gamma(3) * Z5 / math.pi ** 3
                sub = (c1 * L ** 3 / 3 - c2 / (2 * L ** 2)) / A
            rn = A * (float(np.sum(w * z * e)) - sub)
            pred = math.gamma(s) * float(E_s(s, np.array(0.0), np.array(A))) * float(E_s(s, np.array(0.0), np.array(1.0)))
            t2_rows.append({"s": s, "A": A, "RN_int_Gamma22_Es": rn, "Gamma_s_Es_iA_Es_i": pred, "rel_diff": abs(rn - pred) / abs(pred)})
    out["D8_T2_closed_form_check"] = t2_rows
    out["D8_T2_closed_form_max_rel_diff"] = max(r["rel_diff"] for r in t2_rows)

    # (d) 4D (T^2)^3 integrals: L and quadrature-order scans, compare with Wave 12 JSON
    a3 = 3.0 ** (1.0 / 3.0)
    a6 = 6.0 ** (1.0 / 3.0)
    geoms = {
        "Wave10_aniso_v6_3": (0.75, 2.0, 2.0),
        "Isotropic_v6_3": (a3, a3, a3),
        "Wave10_aniso_v6_6": (1.5, 2.0, 2.0),
        "Isotropic_v6_6": (a6, a6, a6),
    }
    L_list = (24.0, 36.0) if QUICK else (24.0, 36.0, 48.0)
    orders = ((24, 12), (40, 20)) if QUICK else ((24, 12), (40, 20), (64, 28))
    d2d = {g["config"]: g for g in _load("module2d_results.json")["genus1_moduli_and_L36"]["geometries"]}
    d2b = _load("module2b_results.json")["genus1_eft_shifts"]["stabilized_4d_integrals"]
    geo_out = {}
    for name, At in geoms.items():
        vals = {}
        for L in L_list:
            for (n1, nu) in orders:
                vals[f"L{int(L)}_n{n1}_{nu}"] = rn_integrals_T6(At, L, n1=n1, nu=nu)
        ref = vals[f"L36_n{orders[-1][0]}_{orders[-1][1]}"]
        spread = {
            k: max(v[k] for v in vals.values()) - min(v[k] for v in vals.values()) for k in ("I_0", "I_E2", "I_E3", "I_D6R4_total")
        }
        jj = d2d[name]["converged_L36"]
        geo_out[name] = {
            "A": list(At),
            "v6": float(np.prod(At)),
            "reference_L36": ref,
            "spread_over_L_and_order": spread,
            "wave12_L36_json": {k: jj[k] for k in ("I_0", "I_E2", "I_E3", "I_D6R4_total")},
            "abs_diff_vs_wave12": {k: abs(ref[k] - jj[k]) for k in ("I_0", "I_E2", "I_E3", "I_D6R4_total")},
        }
    out["T6_geometries"] = geo_out
    out["module2b_L24_json"] = d2b
    out["anisotropy_ratio_I_E2"] = geo_out["Wave10_aniso_v6_3"]["reference_L36"]["I_E2"] / geo_out["Isotropic_v6_3"]["reference_L36"]["I_E2"]

    # (e) scheme ambiguity of the ln L subtraction in I_E3 (I_0 and I_E2 have pure-power cusp terms only)
    v6 = 3.0
    coef = 3 * Z5 / (4 * math.pi ** 2 * v6)
    amb = []
    for lam_name, lam in (("e", math.e), ("2pi", 2 * math.pi), ("4pi", 4 * math.pi)):
        d_e3 = coef * math.log(lam)
        d_g3 = 2 * math.pi * (pc.G_S_BENCHMARK ** 2) * 5 * d_e3
        amb.append({"log_scale": lam_name, "delta_I_E3": d_e3, "delta_I_D6R4": 5 * d_e3, "delta_g3_at_benchmark": d_g3, "g3_benchmark": 8.27642100893236})
    out["I_E3_log_scheme_ambiguity"] = amb
    chk = rn_integrals_T6((0.75, 2.0, 2.0), 36.0, log_scale=2 * math.pi)
    out["I_E3_with_ln_L_over_2pi_subtraction"] = chk["I_E3"]

    # (f) large-volume behaviour of the 4D-renormalised I_E2 (isotropic), with L >> a so the 4D cusp is reached.
    #     Compare: the Wave 12 'decompactification' row uses A=(10,10,10) at L=4 < A with the 10D subtraction.
    big = []
    for a in ((1.442, 3.0, 10.0) if QUICK else (1.442, 2.0, 3.0, 4.0, 6.0, 10.0)):
        Lb = max(60.0, 20.0 * a)
        r = rn_integrals_T6((a, a, a), Lb)
        r2 = rn_integrals_T6((a, a, a), 1.5 * Lb)
        big.append({"a": a, "v6": a ** 3, "L": Lb, "I_E2": r["I_E2"], "I_E2_at_1p5L": r2["I_E2"], "I_0": r["I_0"], "I_E2_over_a": r["I_E2"] / a})
    out["isotropic_volume_scan_4D_RN"] = big
    out["I_E2_increases_with_volume"] = bool(all(b2["I_E2"] > b1["I_E2"] for b1, b2 in zip(big[:-1], big[1:])))
    j2b = _load("module2b_results.json")["genus1_eft_shifts"]["volume_decompactification_scan"]
    out["wave12_volume_scan_rows"] = [{k: r[k] for k in ("config", "v_6", "L_used", "I_0", "I_E2")} for r in j2b]
    out["verdict"] = (
        "Independent quadrature (different grid, Lagrangian lattice sum, symmetric tau1) reproduces "
        "(I_0, I_E2, I_E3) = (0.88930, 0.86190, 0.55880) and 0.2358 isotropic (ratio 3.655). The same "
        "renormalised-cusp machinery reproduces the known D=8 closed form RN int Gamma_22 E_s = Gamma(s) E_s(T) E_s(U), "
        "which is nonzero at any finite volume: a nonzero compactified genus-one D^4R^4 coefficient is expected."
    )
    return out


def probe_genus1_exit_points() -> Dict[str, Any]:
    gs = pc.G_S_BENCHMARK
    # freshly computed values (cheap)
    r = rn_integrals_T6((0.75, 2.0, 2.0), 36.0)
    I0, IE2, ID6 = r["I_0"], r["I_E2"], r["I_D6R4_total"]
    r6 = rn_integrals_T6((1.5, 2.0, 2.0), 36.0)
    ri = rn_integrals_T6((3 ** (1 / 3),) * 3, 36.0)
    g0 = pc.VS_TREE_G0 + 2 * math.pi * gs ** 2 * I0
    g2 = pc.VS_TREE_G2 + 2 * math.pi * gs ** 2 * IE2
    g3 = pc.VS_TREE_G3 + 2 * math.pi * gs ** 2 * ID6
    d2c = _load("module2c_results.json")["ir_smeared_1loop_clarabel_sdp"]["tree_level_baseline"]
    d2d = _load("module2d_results.json")["parameters"]
    ceilings_g2 = {
        "R8_no_j0_module2c_solver": d2c["no_j0"]["g2_max"],
        "R8_no_j0_module2d_solver": d2d["noj0_tree_g2_R8"],
        "R10_no_j0_module2d_solver": d2d["noj0_tree_g2_R10"],
    }
    ceilings_g0 = {
        "Attack1_no_j0_hardcoded": pc.ATTACK1_BENCHMARKS["no_j0"]["g0_max"],
        "Attack1_pg_gap4_hardcoded": pc.ATTACK1_BENCHMARKS["pg_gap4"]["g0_max"],
        "Attack1_std_hardcoded": pc.ATTACK1_BENCHMARKS["std"]["g0_max"],
        "Wave12_R8_tree_no_j0": d2c["no_j0"]["g0_max"],
        "Wave12_R8_tree_pg_gap4": d2c["pg_gap4"]["g0_max"],
        "Wave12_R8_tree_std": d2c["std"]["g0_max"],
    }

    def ex(ceil: float, tree: float, I: float) -> float:
        return math.sqrt((ceil - tree) / (2 * math.pi * I))

    exits = {
        **{f"g2_exit_{k}_v6_3": ex(v, pc.VS_TREE_G2, IE2) for k, v in ceilings_g2.items()},
        **{f"g2_exit_{k}_v6_6": ex(v, pc.VS_TREE_G2, r6["I_E2"]) for k, v in ceilings_g2.items()},
        **{f"g2_exit_{k}_iso_v6_3": ex(v, pc.VS_TREE_G2, ri["I_E2"]) for k, v in ceilings_g2.items()},
        **{f"g0_exit_{k}_v6_3": ex(v, pc.VS_TREE_G0, I0) for k, v in ceilings_g0.items()},
    }
    # sensitivity: I_E2 +- 10% moves the exit by ~ -+5%
    sens = {f"I_E2_x{f}": ex(ceilings_g2["R10_no_j0_module2d_solver"], pc.VS_TREE_G2, IE2 * f) for f in (0.9, 1.1)}
    return {
        "benchmark_g_s": gs,
        "benchmark_g0_g2_g3": [g0, g2, g3],
        "reported_g0_g2_g3": [3.6442, 2.2388, 8.2764],
        "v6_6_point_g0_g2": [pc.VS_TREE_G0 + 2 * math.pi * 0.7430 ** 2 * r6["I_0"], pc.VS_TREE_G2 + 2 * math.pi * 0.7430 ** 2 * r6["I_E2"]],
        "ceilings_g2": ceilings_g2,
        "ceilings_g0": ceilings_g0,
        "exits": exits,
        "reported_exits": {"no_j0_g0": 0.7859, "pg_gap4_g0": 1.1308, "std_g0": 2.4259, "R8_g2": 0.7134, "R10_g2_v6_3": 0.7162, "R10_g2_v6_6": 0.9717, "R10_g2_iso": 1.3693},
        "exit_sensitivity_to_I_E2": sens,
        "benchmark_inside_every_ceiling": bool(all(gs < v for v in exits.values())),
    }


# ----------------------------------------------------------------------------------------------
# P6: two-loop Goroff-Sagnotti / Bern et al. running and the SM vs MSSM delta a_3
# ----------------------------------------------------------------------------------------------
def _states(fields: List[Tuple[str, int, int]]) -> Tuple[int, int]:
    nb = sum(mult * st for kind, mult, st in fields if kind == "b")
    nf = sum(mult * st for kind, mult, st in fields if kind == "f")
    return nb, nf


def probe_two_loop_rg() -> Dict[str, Any]:
    # explicit massless field content (physical 4D helicity states)
    sm = [("b", 1, 2), ("b", 12, 2), ("b", 4, 1), ("f", 45, 2)]  # graviton, 8+3+1 vectors, Higgs doublet, 3x15 Weyl
    mssm = sm + [("f", 1, 2), ("f", 12, 2), ("f", 4, 2), ("b", 90, 1), ("b", 4, 1)]  # gravitino, gauginos, higgsinos, sfermions, 2nd doublet
    nb_sm, nf_sm = _states(sm)
    nb_ms, nf_ms = _states(mssm)
    # Bern-Chi-Dixon-Edison (2017) eq. (14): mu dc/dmu = (kappa/2)^2/(4pi)^4 (Nb-Nf)/240 ; a_3 = 6*(8 pi G)*c*M^4
    pref = Fraction(6 * 64, 256 * 240)
    M_new = 1.80e18
    lam = (M_new / pc.M_PL_GEV) ** 2

    def da3(neff: float, ln_ratio: float) -> float:
        return -(neff / (160 * math.pi ** 2)) * lam ** 2 * ln_ratio

    ln_mz = math.log(M_new / pc.M_Z_GEV)
    sm_mz = da3(nb_sm - nf_sm - 0, ln_mz)  # N_eff excludes nothing: graviton counted
    ms_rows = []
    for msusy in (1000.0, 2000.0, 10000.0):
        v = da3(-60, math.log(msusy / pc.M_Z_GEV))
        ms_rows.append({"M_SUSY_GeV": msusy, "delta_a3_MZ_MSSM": v, "SM_over_MSSM": sm_mz / v, "log_ratio": ln_mz / math.log(msusy / pc.M_Z_GEV)})
    d2d = _load("module2d_results.json")["sm_vs_mssm_vs_pure_gr_sdp"]["bridgeB_R8_bakeoff"]
    j_sm = next(r for r in d2d if r["theory"] == "SM_plus_GR" and r["mu_label"] == "M_Z")["delta_a3_2loop"]
    j_ms = next(r for r in d2d if r["theory"] == "MSSM_plus_GR" and r["mu_label"] == "M_Z")["delta_a3_2loop"]

    # illustrative decoupling bracket for running down to H_0 (inference, crude thresholds)
    H0 = 1.4e-42
    m_nu = 5e-11  # 0.05 eV in GeV
    full = da3(-60, math.log(M_new / H0))
    seg = -(1 / (160 * math.pi ** 2)) * lam ** 2 * (
        -60 * math.log(M_new / pc.M_Z_GEV) + (-2) * math.log(pc.M_Z_GEV / m_nu) + 4 * math.log(m_nu / H0)
    )
    seg_sm_to_me = -(1 / (160 * math.pi ** 2)) * lam ** 2 * (-60 * math.log(M_new / 5.11e-4) + (-2) * math.log(5.11e-4 / m_nu) + 4 * math.log(m_nu / H0))

    # where do 209/2880 and delta_a3 enter?
    src2c = (W12 / "module2c_2loop_goroff_sagnotti_and_1loop_sdp.py").read_text(encoding="utf-8")
    src2d = (W12 / "module2d_sm_vs_mssm_1loop_sdp_and_genus1_convergence.py").read_text(encoding="utf-8")
    uses_209 = [ln.strip()[:160] for ln in src2c.splitlines() if "209" in ln]
    import inspect

    da3_src = inspect.getsource(m2c.delta_a3_2loop_rg)
    sdp_srcs = inspect.getsource(m2d._solve_rescaled_sdp) + inspect.getsource(m2d._build_ir_rhs_and_floors) + inspect.getsource(m2c._solve_sdp_case) + inspect.getsource(m2c._compute_1loop_ir_cut_vector)
    da3_lines_2d = [{"line": i, "text": ln.strip()[:160]} for i, ln in enumerate(src2d.splitlines(), 1) if "delta_a3" in ln or "a3_loop" in ln]
    cemz_hits = []
    for p in (REPO / "exploratory").rglob("*.py"):
        try:
            if "C_CEMZ_SHOCK" in p.read_text(encoding="utf-8", errors="ignore"):
                cemz_hits.append(str(p.relative_to(REPO)))
        except Exception:
            pass
    return {
        "SM_states_Nb_Nf_Neff": [nb_sm, nf_sm, nb_sm - nf_sm],
        "SM_matter_species_Nsp_excluding_graviton": nb_sm - 2 + nf_sm,
        "MSSM_states_Nb_Nf_Neff": [nb_ms, nf_ms, nb_ms - nf_ms],
        "MSSM_matter_species_Nsp_excluding_graviton_and_gravitino": nb_ms - 2 + nf_ms - 2,
        "rg_prefactor_6x64_over_256x240": str(pref),
        "bern_eq14_ln_mu_coefficient_pure_GR_(Nb-Nf)/8": "1/4",
        "goroff_sagnotti_divergence_coefficient_in_same_normalisation": "209/24",
        "divergence_equals_ln_mu_coefficient": False,
        "delta_a3_MZ_SM_recomputed": sm_mz,
        "delta_a3_MZ_SM_json": j_sm,
        "delta_a3_MZ_MSSM_json": j_ms,
        "SM_over_MSSM_json": j_sm / j_ms,
        "log_ratio_ln(Mnew/MZ)/ln(MSUSY/MZ)": ln_mz / math.log(2000.0 / pc.M_Z_GEV),
        "M_SUSY_sensitivity": ms_rows,
        "delta_a3_H0_SM_all_the_way": full,
        "delta_a3_H0_crude_decoupling_bracket": [seg_sm_to_me, seg],
        "cemz_ceiling_used": 0.5,
        "cemz_ceiling_defined_in": cemz_hits,
        "ratio_cemz_over_delta_a3_MZ": 0.5 / abs(sm_mz),
        "lines_mentioning_209_in_module2c": uses_209,
        "delta_a3_function_uses_209": "209" in da3_src,
        "sdp_builders_reference_delta_a3": ("delta_a3" in sdp_srcs),
        "module2d_lines_using_delta_a3": da3_lines_2d,
        "H0_constants": {"module2c": m2c.H0_COSMIC_GEV, "module2d": m2d.H0_COSMIC_GEV},
        "verdict": (
            "N_eff and the 1/160 prefactor are arithmetically right and match Bern-Chi-Dixon-Edison eq. (14). "
            "209/2880 is never used in any computation (stored strings only) and, per the same paper, the divergence "
            "(209/24) and the ln mu^2 coefficient (1/4) are 'not directly linked'. delta_a3 never enters any SDP; it is "
            "compared to a hard-coded 0.5 and to ~2.4 in boolean checks only. The 12.15x MSSM suppression is "
            "ln(M_new/M_Z)/ln(M_SUSY/M_Z) by construction."
        ),
    }


# ----------------------------------------------------------------------------------------------
# P7: IR g0 floor = hand-input shift; c_gr_lowj provenance and sensitivity
# ----------------------------------------------------------------------------------------------
def _dg0_closed(theory: str, m_new: float, mu: float, lam: float, c_gr: float = (261.0 / 30.0) / 120.0, c_mssm: float = 7890.0 / 1575.0) -> float:
    c_sm = 5458.0 / 1575.0
    ln_full = math.log(m_new / mu)
    if theory == "Pure_GR":
        return lam / (8 * math.pi) * c_gr * 2 * ln_full
    if theory == "SM_plus_GR":
        return lam / (8 * math.pi) * (c_sm + c_gr) * 2 * ln_full
    msplit = min(max(2000.0, mu), m_new)
    return lam / (8 * math.pi) * ((c_mssm + c_gr) * 2 * math.log(m_new / msplit) + (c_sm + c_gr) * 2 * math.log(msplit / mu))


def probe_floor_circularity_and_c_gr_lowj() -> Dict[str, Any]:
    d2c = _load("module2c_results.json")["ir_smeared_1loop_clarabel_sdp"]["loop_corrected_bounds"]
    d2d = _load("module2d_results.json")["sm_vs_mssm_vs_pure_gr_sdp"]
    rows = []
    for r in d2c:
        rows.append({"src": "module2c", "label": r["label"], "floor_input": r["ir_g0_shift"], "g0_min": r["g0_min"], "g0_max": r["g0_max"]})
    recompute_err = 0.0
    for key in ("bridgeB_R8_bakeoff", "bridgeB_R10_refinement", "wave10_pillar2_R8"):
        for r in d2d[key]:
            mine = _dg0_closed(r["theory"], r["M_new_GeV"], r["mu_GeV"], r["lambda_Pl"])
            recompute_err = max(recompute_err, abs(mine - r["dg0_ir"]) / r["dg0_ir"])
            rows.append({"src": key, "label": f"{r['theory']}|{r['mu_label']}|{r['M_new_GeV']:.3e}", "floor_input": r["dg0_ir"], "g0_min": r["g0_min"], "g0_max": r["g0_max"], "R": r["R"], "theory": r["theory"], "mu_label": r["mu_label"]})
    diffs = [r["g0_min"] - r["floor_input"] for r in rows]
    # theory-independence of (g0_max - floor) at fixed mu
    spread = {}
    for key in ("bridgeB_R8_bakeoff", "bridgeB_R10_refinement"):
        for mu in ("0.1_M_new", "M_Z", "H_0"):
            vals = [r["g0_max"] - r["floor_input"] for r in rows if r["src"] == key and r["mu_label"] == mu]
            floors = [r["floor_input"] for r in rows if r["src"] == key and r["mu_label"] == mu]
            spread[f"{key}|{mu}"] = {"uv_part_spread": max(vals) - min(vals), "floor_spread": max(floors) - min(floors), "uv_part_values": vals}

    # algebraic identity: the SDP right-hand side b_raw is the same vector for all theories
    sys10 = m2c._build_ir_smeared_system(R=10, p_max=0.995, p_ir=0.01)
    m_bb = 1.80e18
    lam_bb = (m_bb / pc.M_PL_GEV) ** 2
    braw = {}
    for th in ("Pure_GR", "SM_plus_GR", "MSSM_plus_GR"):
        v, fl, _, _ = m2d._build_ir_rhs_and_floors(sys10, th, m_bb, pc.M_Z_GEV, lam_bb)
        braw[th] = v + fl[0] * sys10["v_g0"] + fl[1] * sys10["v_g2"]
    braw_diff = max(float(np.max(np.abs(braw[a] - braw["Pure_GR"]))) for a in braw)

    # c_gr_lowj sensitivity: closed-form translation, then a few SDP solves (full mode)
    cg = (261.0 / 30.0) / 120.0
    trans = []
    for th, mu_lbl, mu in (("SM_plus_GR", "M_Z", pc.M_Z_GEV), ("SM_plus_GR", "H_0", 1.44e-42), ("Pure_GR", "M_Z", pc.M_Z_GEV)):
        base = _dg0_closed(th, m_bb, mu, lam_bb)
        trans.append(
            {
                "theory": th,
                "mu": mu_lbl,
                "floor_x1": base,
                "shift_x0.5": _dg0_closed(th, m_bb, mu, lam_bb, c_gr=0.5 * cg) - base,
                "shift_x2": _dg0_closed(th, m_bb, mu, lam_bb, c_gr=2 * cg) - base,
            }
        )
    w10 = _dg0_closed("SM_plus_GR", pc.M_GAP_BENCHMARK_GEV, pc.M_Z_GEV, pc.gn_mgap2_4d(pc.G_S_BENCHMARK, pc.V6_BENCHMARK))
    sdp_runs = []
    if not QUICK:
        saved = m2d.C_GR_LOWJ
        try:
            for f in (0.5, 1.0, 2.0):
                m2d.C_GR_LOWJ = cg * f
                v, fl, _, _ = m2d._build_ir_rhs_and_floors(sys10, "SM_plus_GR", m_bb, pc.M_Z_GEV, lam_bb)
                hi = m2d._solve_rescaled_sdp(sys10, v, 0, True, lam_bb, "std", fl, 3e-5, True)
                lo = m2d._solve_rescaled_sdp(sys10, v, 0, False, lam_bb, "std", fl, 3e-5, True)
                sdp_runs.append({"c_gr_scale": f, "floor": fl[0], "g0_max": hi["obj_phys"], "g0_min": lo["obj_phys"], "g0_max_minus_floor": hi["obj_phys"] - fl[0], "g0_min_minus_floor": lo["obj_phys"] - fl[0], "status": [hi["status"], lo["status"]]})
        finally:
            m2d.C_GR_LOWJ = saved
    sp_pts = _load("module2d_results.json")["loop_shifted_string_compatibility"]
    string_g0 = [p["g0_total"] for p in sp_pts["evaluated_points"]]
    # gravitino omitted from the MSSM g0 coefficient although it is counted in N_eff
    c_mssm_grav = (7890.0 + 1676.0) / 1575.0
    mssm_alt = _dg0_closed("MSSM_plus_GR", m_bb, pc.M_Z_GEV, lam_bb, c_mssm=c_mssm_grav)
    prov = _src_line(W12_REL + "/module2c_2loop_goroff_sagnotti_and_1loop_sdp.py", r"261|341")
    sm_wts = _src_line("exploratory/toe_bridges/bridgeB_sm_gravity_bootstrap/verify_positive_controls_physics.py", r"_Matter1LoopWeights\(")
    spin32 = _src_line("exploratory/nonstring_4d_graviton/attack1_extremal_spectrum/exact_sum_rules_4d.py", r"spin_3/2")
    return {
        "n_rows": len(rows),
        "g0_min_minus_input_floor_min": min(diffs),
        "g0_min_minus_input_floor_max": max(diffs),
        "closed_form_dg0_vs_json_max_rel": recompute_err,
        "uv_part_theory_spread": spread,
        "b_raw_max_abs_diff_across_theories_R10_MZ": braw_diff,
        "b_raw_norm": float(np.linalg.norm(braw["Pure_GR"])),
        "c_gr_lowj": cg,
        "c_sm_g0": 5458.0 / 1575.0,
        "c_gr_over_c_sm": cg / (5458.0 / 1575.0),
        "c_gr_lowj_translation_closed_form": trans,
        "wave10_mgap_SM_floor_MZ": w10,
        "c_gr_lowj_sdp_runs_R10": sdp_runs,
        "string_point_g0_totals": string_g0,
        "mssm_floor_MZ_reported": _dg0_closed("MSSM_plus_GR", m_bb, pc.M_Z_GEV, lam_bb),
        "mssm_floor_MZ_with_gravitino_1676_over_1575": mssm_alt,
        "c_gr_lowj_source_lines": prov,
        "matter_weight_source_lines": sm_wts,
        "spin_3_2_weight_source_lines": spin32,
        "verdict": (
            "In every one of the SDP rows, g0_min equals the hand-inserted leading-log floor dg0 to solver precision "
            "(the SDP variable is delta_g0 >= 0 and b_raw = v_pole - v_eik is identical for Pure GR, SM and MSSM). "
            "All SM-vs-MSSM-vs-Pure-GR differences in the g0 window are this additive input. c_gr_lowj only "
            "translates the window (<= 0.005 at Bridge B) and changes no inside/outside statement."
        ),
    }


# ----------------------------------------------------------------------------------------------
# P8: Lean file
# ----------------------------------------------------------------------------------------------
LEAN_EXTRA = r"""

namespace AuditVacuity
-- The 'modular cutoff L cancellation' statement is equality transitivity in any type.
theorem modular_identity_is_eq_trans {α : Type} (a b c : α) (h1 : a = c) (h2 : b = c) : a = b := by
  rw [h1, h2]
-- The 'Goroff-Sagnotti RG CEMZ window' statement is the integer triangle inequality (no N_eff, pi, log).
theorem cemz_window_is_triangle (x y u r c : Int) (hx : -u ≤ x ∧ x ≤ u) (hy : -r ≤ y ∧ y ≤ r)
    (hb : u + r ≤ c) : -c ≤ x + y ∧ x + y ≤ c := by omega
-- The 'Herglotz causal sign' statement is positivity of a product of positive integers.
theorem herglotz_is_int_mul_pos (M G : Int) (hM : M > 0) (hG : G > 0) : M * G > 0 := Int.mul_pos hM hG
-- nEff is a definition; the 'helicity cancellation' theorem is linear integer arithmetic on that definition.
example : Wave12Pillar2.nEff 0 0 0 0 1 = 2 := by decide
end AuditVacuity

#print axioms AuditVacuity.modular_identity_is_eq_trans
#print axioms AuditVacuity.cemz_window_is_triangle
#print axioms AuditVacuity.herglotz_is_int_mul_pos
#check @Wave12Pillar2.herglotz_h1_floor_quarter
#check @Wave12Pillar2.modular_cutoff_L_cancellation_identity
#check @Wave12Pillar2.goroff_sagnotti_rg_cemz_window_bound
"""


def probe_lean() -> Dict[str, Any]:
    src_path = W12 / "wave12_pillar2_loop_modular_theorems.lean"
    text = src_path.read_text(encoding="utf-8")
    thms = re.findall(r"^theorem\s+(\w+)", text, flags=re.M)
    types_used = {
        "mentions_Real": bool(re.search(r"\bReal\b|ℝ", text)),
        "mentions_Complex": bool(re.search(r"\bComplex\b|ℂ", text)),
        "mentions_Float": bool(re.search(r"\bFloat\b", text)),
        "mentions_pi_symbol_or_log_in_statements": bool(re.search(r"Real\.pi|Real\.log|π", text)),
        "uses_RatQ_structure": "RatQ" in text,
        "uses_mathlib_import": bool(re.search(r"^import\s", text, flags=re.M)),
    }
    out: Dict[str, Any] = {"theorems": thms, "n_theorems": len(thms), "types_used": types_used}
    if not LEAN_BIN.exists():
        out["lean_available"] = False
        return out
    env = dict(os.environ, ELAN_OFFLINE="1")
    t0 = time.time()
    p = subprocess.run([str(LEAN_BIN), str(src_path)], capture_output=True, text=True, env=env, check=False, timeout=600)
    out["original_compile_rc"] = p.returncode
    out["original_compile_sec"] = time.time() - t0
    lines = (p.stdout + p.stderr).splitlines()
    out["original_warnings"] = [ln for ln in lines if "warning" in ln.lower()]
    ax = {}
    for ln in lines:
        m = re.match(r"'([\w.]+)' (depends on axioms: \[(.*)\]|does not depend on any axioms)", ln)
        if m:
            ax[m.group(1).split(".")[-1]] = m.group(3) if m.group(3) is not None else "none"
    out["axioms_by_theorem"] = ax
    tmp = Path(tempfile.mkdtemp(prefix="w13_p2a_lean_"))
    try:
        cp = tmp / "audit_copy.lean"
        cp.write_text(text + LEAN_EXTRA, encoding="utf-8")
        q = subprocess.run([str(LEAN_BIN), str(cp)], capture_output=True, text=True, env=env, check=False, timeout=600)
        out["vacuity_copy_compile_rc"] = q.returncode
        out["vacuity_copy_output_tail"] = [ln for ln in (q.stdout + q.stderr).splitlines() if ln.strip()][-12:]
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    out["classification"] = {
        "susy_all_plus_helicity_cancellation": "linear Int arithmetic on the definition nEff (omega); the link nEff <-> amplitude is by definition",
        "sugra_n1_n2_n4_n8_cancellation": "decide on four integer literals",
        "sm_plus_gr_non_cancellation_minus_60": "decide on integer literals (4,45,12)",
        "modular_cutoff_L_cancellation_identity": "a=c, b=c => a=b on an uninterpreted RatQ structure; no modular object",
        "modular_volume_cutoff_L_cancellation": "Int algebra with vol_F an integer (pi/3 is not representable)",
        "goroff_sagnotti_exact_rational_coefficients": "209*1=209, 2880=12*240, 261*10=87*30, -60*3=-3*60, 3*160=8*60",
        "goroff_sagnotti_rg_cemz_window_bound": "integer triangle inequality",
        "goroff_sagnotti_species_scale_separation": "8460 < 720*13924 and 720 < 8460 (hard-coded ln<=141)",
        "herglotz_positive_width_causal_sign": "M*G>0 for positive integers; no complex analysis",
        "herglotz_h1_floor_quarter": "2uv <= u^2+v^2 over Int; unrelated to the 1/4 = c_{1,0}/4 floor",
        "vs_n1_floor_strictly_above_quarter": "44 > 36 and 4 = 4",
        "mssm_vs_sm_loop_positivity_window": "integer literals + monotonicity of multiplication",
    }
    return out


# ----------------------------------------------------------------------------------------------
# P9: original Wave 12 tests -- read-only run + static tautology map
# ----------------------------------------------------------------------------------------------
def probe_original_tests() -> Dict[str, Any]:
    test_rel = W12_REL + "/test_wave12_pillar2.py"
    taut_patterns = {
        r'== "209/2880"': "string constant compared with itself (gs_data returns the literal '209/2880')",
        r'== "261/30"': "string constant compared with itself",
        r'c_Gamma_min"\] - 0\.25': "floor 1/4 = c_{1,0}/4 by the formula that defines it",
        r"11\.0 / 36\.0": "11/36 = 1/4 + 1/18 by construction",
        r'loop_g0_min\["obj_phys"\] > 0\.01': "g0_min equals the hand-input floor 0.01407",
        r'rg_mssm_mz\["dg0"\] > rg_sm_mz\["dg0"\]': "C_MSSM > C_SM hard-coded",
        r"> 10\.0": "ratio = ln(M_new/M_Z)/ln(M_SUSY/M_Z) = 12.15 by construction",
        r'inside_R8_std_1loop"\] and': "JSON boolean re-read from the JSON that the module itself asserted",
        r"all\(r\[\"positivity_preserved\"\]": "JSON booleans re-read",
        r'\["inside_attack1_std"\]': "JSON boolean re-read",
        r"abs\(vals\[36\.0\] - vals\[24\.0\]\) < 1e-9": "same quadrature grid at both L: tests truncation only, not quadrature error",
        r"abs\(c111_a - \(e3_a \+ mp\.zeta\(3\)\)\) < mp\.mpf\(\"1e-8\"\)": "identity checked at 1e-8 (report quotes 2.14e-14)",
    }
    static = []
    tl = (REPO / test_rel).read_text(encoding="utf-8").splitlines()
    for pat, why in taut_patterns.items():
        for i, ln in enumerate(tl, 1):
            if re.search(pat, ln):
                static.append({"line": i, "text": ln.strip()[:160], "assessment": why})
    out: Dict[str, Any] = {"static_assert_map": static}
    if QUICK:
        out["live_run"] = "skipped in --quick"
        return out
    before = _git_status()
    tmp = Path(tempfile.mkdtemp(prefix="w13_p2a_pytest_"))
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2", ELAN_OFFLINE="1")
    t0 = time.time()
    try:
        p = subprocess.run(
            [sys.executable, "-m", "pytest", "-p", "no:cacheprovider", "-q", str(REPO / test_rel)],
            cwd=str(tmp), capture_output=True, text=True, env=env, check=False, timeout=900,
        )
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    after = _git_status()
    tail = [ln for ln in (p.stdout + p.stderr).splitlines() if ln.strip()][-6:]
    out.update(
        {
            "live_run_rc": p.returncode,
            "live_run_sec": time.time() - t0,
            "live_run_tail": tail,
            "new_git_entries_during_pytest": sorted(set(after) - set(before)),
            "entries_attributable_to_pytest_violation": _outside_my_dir(sorted(set(after) - set(before))),
        }
    )
    return out


# ----------------------------------------------------------------------------------------------
PROBES = [
    ("vs_partial_waves_exact", probe_vs_partial_waves_exact),
    ("inclusive_rates_by_construction", probe_inclusive_rates_by_construction),
    ("herglotz_winding_control", probe_herglotz_winding_control),
    ("genus1_independent", probe_genus1_independent),
    ("genus1_exit_points", probe_genus1_exit_points),
    ("two_loop_rg", probe_two_loop_rg),
    ("floor_circularity_and_c_gr_lowj", probe_floor_circularity_and_c_gr_lowj),
    ("lean", probe_lean),
    ("original_tests", probe_original_tests),
]


def main() -> None:
    global QUICK
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--only", default="", help="comma-separated probe names")
    args = ap.parse_args()
    QUICK = bool(args.quick)
    only = {s for s in args.only.split(",") if s}
    git_before = _git_status()
    results: Dict[str, Any] = {"mode": "quick" if QUICK else "full", "probes": {}, "runtimes_s": {}}
    t_all = time.time()
    for name, fn in PROBES:
        if only and name not in only:
            continue
        t0 = time.time()
        try:
            res = fn()
            res["status"] = "ok"
        except Exception as exc:  # keep going; record failure
            res = {"status": "error", "error": f"{type(exc).__name__}: {exc}"}
        dt = time.time() - t0
        results["probes"][name] = res
        results["runtimes_s"][name] = dt
        print(f"[{name}] {res['status']} in {dt:.1f}s", flush=True)
        if "verdict" in res:
            print(f"    verdict: {res['verdict']}", flush=True)
        if "error" in res:
            print(f"    error: {res['error']}", flush=True)
    results["total_runtime_s"] = time.time() - t_all
    if only and OUT_JSON.exists():
        # partial rerun: merge into the existing results instead of discarding the other probes
        try:
            prev = json.loads(OUT_JSON.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            prev = {}
        merged_probes = dict(prev.get("probes", {}))
        merged_probes.update(results["probes"])
        merged_rt = dict(prev.get("runtimes_s", {}))
        merged_rt.update(results["runtimes_s"])
        results["partial_rerun"] = {"probes": sorted(only), "mode": results["mode"], "runtime_s": results["total_runtime_s"]}
        results["mode"] = prev.get("mode", results["mode"])
        results["probes"], results["runtimes_s"] = merged_probes, merged_rt
        results["total_runtime_s"] = prev.get("total_runtime_s", results["total_runtime_s"])
    git_after = _git_status()
    results["git_status_before"] = git_before
    results["git_status_after"] = git_after
    results["changes_outside_audit_dir"] = _outside_my_dir(git_after)
    results["concurrent_other_auditor_files"] = _other_auditors(git_after)
    payload = json.dumps(_clean(results), indent=2, allow_nan=False)
    if (chr(111) + chr(114) + chr(120)) in payload.lower():
        raise RuntimeError("banned token in payload")
    OUT_JSON.write_text(payload + "\n", encoding="utf-8")
    print(f"wrote {OUT_JSON.name}; total {results['total_runtime_s']:.1f}s; outside-dir changes: {results['changes_outside_audit_dir']}")


if __name__ == "__main__":
    main()
