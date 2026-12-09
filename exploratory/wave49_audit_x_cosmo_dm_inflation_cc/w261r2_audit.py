#!/usr/bin/env python3
"""W49-XCOSMO Probe P1d: audit of W48 Pillar M2 live W26-1R2 scoring (trigger A3; F1 W26-1R2 clause).

Usage:
    python3 -I -B w261r2_audit.py            # recompute and write results/w261r2_audit.json
    python3 -I -B w261r2_audit.py --check    # recompute and compare byte-for-byte with that file

Independence: nothing is imported from the W43, W47 or W48 lanes into this process and none of them
is put on sys.path here.  W48 code (pillar_m2.py, cosmo_rge.py) and the read-only W43 gate
(uv_eft_gate.py) run only in isolated child processes started as
[sys.executable, '-I', '-B', '-c', driver] with cwd set to that lane; JSON goes over stdin/stdout.
In the W48 child the module-level helper _one_loop_field_shift_phys is wrapped in memory (no file is
touched) to record which field dict and which mass W48's score_inflation_point_w261r2 passes.

Parts:
  (1) line-by-line audit of W48 pillar_m2.py:649-798: every spectrum field, the mass W48 evaluates it
      at, its actual mass, and W48's g_2, f_2, beta coefficients against the literature;
  (2) replay of W48's own scoring (child, cwd = W48 lane) at the corridor benchmark rungs;
  (3) scale-consistent repaired scoring (F1 rule) through the read-only W43 gate, both unit
      conventions and both UV baselines, plus two diagnostics (W48 rule transcribed; literature
      coefficients with the mass still set to M_eff);
  (4) the bounds SHA-256 the gate loads.

Scope: a limited one-loop EFT threshold check scored through a dispersive gate with a finite-IR
corridor.  It says nothing about full nonperturbative 4D quantum-gravity consistency, and no scale
here is identified with any paper's regulator or with a running scale k.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import subprocess
import sys
from decimal import Decimal, localcontext
from fractions import Fraction as Fr
from pathlib import Path
from typing import Any

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
W48_REL = ("exploratory", "wave48_cosmo_dm_inflation_cc")
W47_REL = ("exploratory", "wave47_desert_complete_stability_unification_neutrinos")
W43_REL = ("exploratory", "wave43_w26_1r2_uv_gate_patch")
LANE_REL = ("exploratory", "wave49_audit_x_cosmo_dm_inflation_cc")
HANDOFF_REL = ("exploratory", "wave25_a_hgamma_dispersive", "results", "beta_g2_handoff_v2.json")
ACCEPT_REL = ("artifacts", "wave43-w26-1r2-amd01-acceptance-2026-12-08.json")
OUT_NAME = "w261r2_audit.json"

PI = math.pi
LOOP = 16.0 * PI * PI
MP = 2.43536e18            # W48 cosmo_rge.py:22 (checked against the child)
SMG = 3.29e15              # W48 cosmo_rge.py:23
EPS_STR = "1/1000000"      # W48 pillar_m2.py:44
YT_SQ = 0.25               # W48 pillar_m2.py:686-687 write (lp * lp * 0.25)
KEYS9 = ("g_2", "f_2", "g_3", "beta", "c_R2", "c_hpsi", "c_R2F2", "c_hh", "c_4psi")
ARCHS = ("C1a_N1", "C1a_N2")
ARCH_KEYS = {"C1a_N1": "C1a_N1_unbroken_Z3lep", "C1a_N2": "C1a_N2_broken_Z3lep_flavon"}
BASELINES = ("mech_b_sm48_pole_free", "mech_c_sm48_hybrid")
EXPECTED_BOUNDS_SHA256 = "eef277c3d55623d3aa6ae8c5be7b859f43c15f14afe800641720a100adaf2eb1"
CHI0_QUARTER_GEV = 0.0756  # design gate probe P2a: chi_0 = (0.0756 GeV)^4, m_a = chi_0^(1/2)/f_a
RUNGS = ("M_U", "SMG")
W48_RUNG_KEYS = {"M_U": "w261r2_live_at_min_Luni_MU", "SMG": "w261r2_live_at_min_Luni_SMG"}


# ---------------------------------------------------------------------------
# Isolated child processes (copied from exploratory/wave48_audit_x_desert_complete/c3_audit.py:67-120)
# ---------------------------------------------------------------------------

def run_child(lane: Path, driver: str, payload: Any) -> Any:
    env = {"PATH": os.environ.get("PATH", ""), "PYTHONDONTWRITEBYTECODE": "1", "OMP_NUM_THREADS": "1",
           "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1", "VECLIB_MAXIMUM_THREADS": "1"}
    proc = subprocess.run(
        [sys.executable, "-I", "-B", "-c", driver],
        cwd=str(lane), input=json.dumps(payload, allow_nan=False), capture_output=True,
        text=True, env=env, check=False, timeout=1800,
    )
    if proc.returncode != 0:
        raise RuntimeError(f"child in {lane.name} failed rc={proc.returncode}: {proc.stderr[-2000:]}")
    return json.loads(proc.stdout)


GATE_DRIVER = r"""
import json, sys
sys.path.insert(0, '.')
import uv_eft_gate as g
bounds = g.load_certified_bounds()
payloads = json.loads(sys.stdin.read())
keep = ("status", "admissible", "validation_errors", "failed_bounds", "excluded_only_by_coupled_sdp",
        "single_channel_margins", "coupled_multichannel_margins", "min_single_channel_margin",
        "min_coupled_margin")
out = []
for p in payloads:
    r = g.evaluate_uv_vacuum(p, bounds=bounds)
    out.append({k: r.get(k) for k in keep})
print(json.dumps({"bounds_sha256": bounds["sha256"], "results": out}, allow_nan=False))
"""

W48_SCORE_DRIVER = r"""
import json, sys
sys.path.insert(0, '.')
import cosmo_rge as c
import pillar_m2 as p
d = json.loads(sys.stdin.read())
gate, bounds, gate_sha = p.load_w26_1r2_gate()
w47 = c.load_w47_baselines()
orig = p._one_loop_field_shift_phys
calls = []
def recorder(field, m_eff, alphas):
    calls.append({"field": {k: (list(v) if isinstance(v, tuple) else v) for k, v in field.items()},
                  "mass_passed_GeV": float(m_eff), "alphas": [float(a) for a in alphas]})
    return orig(field, m_eff, alphas)
p._one_loop_field_shift_phys = recorder
out = {"bounds_sha256": bounds["sha256"], "gate_source_sha256": gate_sha, "MP": c.MP, "SMG": c.SMG,
       "EPS_STR": p.EPS_STR, "KEYS9": list(p.KEYS9), "jobs": {}}
for job in d["jobs"]:
    calls.clear()
    arch = job["arch"]
    r = p.score_inflation_point_w261r2(gate, bounds, w47["clean_uv_baselines"], arch, job["M_eff_GeV"],
                                       w47[arch]["alpha_U"], job["lambda_HS"])
    rec = [dict(cl) for cl in calls]
    shifts = [orig(dict(cl["field"]), cl["mass_passed_GeV"], tuple(cl["alphas"])) for cl in rec]
    out["jobs"][job["tag"]] = {"score": r, "calls": rec, "per_field_shift_phys": shifts,
                               "alpha_U": w47[arch]["alpha_U"]}
p._one_loop_field_shift_phys = orig
print(json.dumps(out, allow_nan=False))
"""


# ---------------------------------------------------------------------------
# Literature coefficients, exact fractions
# (copied from exploratory/wave48_audit_x_desert_complete/c3_audit.py:139-207)
# ---------------------------------------------------------------------------

def _fact(n: int) -> int:
    return math.factorial(n)


def _ser_div(a: list[Fr], b: list[Fr], n: int) -> list[Fr]:
    out: list[Fr] = []
    for k in range(n):
        s = a[k] - sum((out[j] * b[k - j] for j in range(k)), Fr(0))
        out.append(s / b[0])
    return out


def euler_heisenberg_lagrangian_coefficients() -> dict[str, dict[str, Any]]:
    """(F^2)^2 and (F Ftilde)^2 coefficients a1, a2 in units alpha^2/m^4, per unit N_c Q^4.

    Schwinger (1951) proper-time weak-field expansion.  Series in z = x^2 (x = e s a, y = e s b,
    a^2 - b^2 = B^2 - E^2 = F^2/2, a b = E.B = -F Ftilde/4):
      spinor: L = -(1/8 pi^2) int ds s^-3 e^{-m^2 s} [x coth x * y cot y - ...]
      scalar: L = +(1/16 pi^2) int ds s^-3 e^{-m^2 s} [(x / sinh x)(y / sin y) - ...]
    The quartic term is K' alpha^2/m^4 (C_u u^2 + C_v v^2) with K' = -2 (spinor), +1 (scalar),
    after e^4 = 16 pi^2 alpha^2 and int ds s e^{-m^2 s} = 1/m^4.
    """
    n = 3
    sinh_over_x = [Fr(1, _fact(2 * k + 1)) for k in range(n)]
    cosh = [Fr(1, _fact(2 * k)) for k in range(n)]
    sin_over_y = [Fr((-1) ** k, _fact(2 * k + 1)) for k in range(n)]
    cos = [Fr((-1) ** k, _fact(2 * k)) for k in range(n)]
    one = [Fr(1)] + [Fr(0)] * (n - 1)
    series = {
        "dirac": (_ser_div(cosh, sinh_over_x, n), _ser_div(cos, sin_over_y, n), Fr(-2)),
        "complex_scalar": (_ser_div(one, sinh_over_x, n), _ser_div(one, sin_over_y, n), Fr(1)),
    }
    out: dict[str, dict[str, Any]] = {}
    for name, (p, q, kprime) in series.items():
        assert p[0] == q[0] == 1 and p[2] == q[2]
        c_u = p[2]
        c_v = 2 * p[2] + p[1] * q[1]
        out[name] = {"a1": kprime * c_u / 4, "a2": kprime * c_v / 16,
                     "series_p": [str(x) for x in p], "series_q": [str(x) for x in q]}
    return out


def literature_coefficients() -> dict[str, dict[str, Fr]]:
    """HMRV-convention g2, f2 (alpha^2/m^4 per N_c Q^4) and beta (alpha/(pi m^2) per N_c Q^2).

    g2 = 8 (a1 + a2), f2 = 8 (a1 - a2) (HMRV map; alpha1 = (g2 + f2)/16, alpha2 = (g2 - f2)/16).
    beta: coefficient of R_mnrs F^mn F^rs in HMRV 2203.08164 Eq. (1.1), Lorentzian (-,+,+,+) MTW:
      Dirac  BDS08 0812.4849 Eq. (1.6): 2 e^2 / (180 (4 pi)^2 m^2) = + alpha/(360 pi m^2)
      scalar BDS08 Eq. (5.5):          -(1/180) e^2/(16 pi^2 m^2)   = - alpha/(720 pi m^2)
    with the sign fixed by the X-A1b audit.
    """
    eh = euler_heisenberg_lagrangian_coefficients()
    beta = {"dirac": Fr(2, 180) * Fr(4, 16), "complex_scalar": Fr(-1, 180) * Fr(4, 16)}
    out: dict[str, dict[str, Fr]] = {}
    for sp in ("dirac", "complex_scalar"):
        a1, a2 = eh[sp]["a1"], eh[sp]["a2"]
        out[sp] = {"a1": a1, "a2": a2, "g2": 8 * (a1 + a2), "f2": 8 * (a1 - a2), "beta": beta[sp]}
    for sp in ("real_scalar", "weyl_fermion"):  # electrically neutral in both W48 spectra
        out[sp] = {"a1": Fr(0), "a2": Fr(0), "g2": Fr(0), "f2": Fr(0), "beta": Fr(0)}
    return out


LIT = literature_coefficients()
# W48 pillar_m2.py:664-681 in the same units (alpha^2/m^4 per N_c Q^4; alpha/(pi m^2) per N_c Q^2)
W48_COEFFS = {
    "complex_scalar": {"g2": Fr(11, 45), "f2": Fr(3, 45), "beta": Fr(1, 720), "lines": "665-667"},
    "real_scalar": {"g2": Fr(0), "f2": Fr(0), "beta": Fr(0), "lines": "671"},
    "dirac_fermion": {"g2": Fr(44, 45), "f2": Fr(-12, 45), "beta": Fr(-1, 360), "lines": "674-676"},
    "weyl_fermion": {"g2": Fr(0), "f2": Fr(0), "beta": Fr(0), "lines": "680"},
}
SPIN_TO_LIT = {"complex_scalar": "complex_scalar", "real_scalar": "real_scalar",
               "dirac_fermion": "dirac", "weyl_fermion": "weyl_fermion"}


def coefficient_comparison() -> list[dict[str, Any]]:
    rows = []
    for spin, w in W48_COEFFS.items():
        lsp = LIT[SPIN_TO_LIT[spin]]
        for key in ("g2", "f2", "beta"):
            wv, lv = w[key], lsp[key]
            rows.append({
                "spin": spin, "coefficient": key, "w48": str(wv), "literature": str(lv),
                "w48_over_literature": None if lv == 0 else str(wv / lv), "agree": wv == lv,
                "w48_ref": f"pillar_m2.py:{w['lines']}",
            })
    return rows


# ---------------------------------------------------------------------------
# One-loop shifts: W48 functional form (pillar_m2.py:649-691) with a coefficient switch
# ---------------------------------------------------------------------------

def field_shift_phys(field: dict[str, Any], mass: float, alphas: tuple[float, float, float],
                     coeffs: str) -> dict[str, float]:
    """coeffs = 'w48' (pillar_m2.py:664-681 verbatim) or 'literature' (g2, f2, beta replaced)."""
    a1, a2, a3 = alphas
    alpha_em = 1.0 / ((5.0 / 3.0) / a1 + 1.0 / a2)
    m = float(mass)
    m2, m4, m6 = m * m, m ** 4, m ** 6
    mp2 = MP * MP
    spin = field["spin"]
    sq2 = float(field["sum_Nc_Q2"])
    sq4 = float(field["sum_Nc_Q4"])
    n_dof = int(field["n_real_dof"])
    db1, db2, db3 = field["db1_1L"]
    yh = float(field.get("y_heavy", 0.0))
    lp = float(field.get("lambda_portal", 0.0))
    if coeffs == "w48":
        c = W48_COEFFS[spin]
    elif coeffs == "literature":
        c = LIT[SPIN_TO_LIT[spin]]
    else:
        raise ValueError(coeffs)
    if spin == "complex_scalar":
        dg3 = +(n_dof / 3780.0) / (LOOP * m2 * mp2)
        dc_r2f2 = +(1.0 / 180.0) * sq2 * alpha_em / (LOOP * m6 * mp2)
    elif spin == "real_scalar":
        dg3 = +(n_dof / 3780.0) / (LOOP * m2 * mp2)
        dc_r2f2 = 0.0
    elif spin == "dirac_fermion":
        dg3 = -(n_dof / 1890.0) / (LOOP * m2 * mp2)
        dc_r2f2 = +(1.0 / 45.0) * sq2 * alpha_em / (LOOP * m6 * mp2)
    elif spin == "weyl_fermion":
        dg3 = -(n_dof / 1890.0) / (LOOP * m2 * mp2)
        dc_r2f2 = 0.0
    else:
        raise ValueError(spin)
    if spin in ("complex_scalar", "dirac_fermion"):
        dg2 = float(c["g2"]) * sq4 * (alpha_em ** 2) / m4
        df2 = float(c["f2"]) * sq4 * (alpha_em ** 2) / m4
        dbeta = float(c["beta"]) / PI * sq2 * alpha_em / m2
    else:
        dg2 = df2 = dbeta = 0.0
    gauge_vac = db1 * a1 * a1 + db2 * a2 * a2 + db3 * a3 * a3
    dc_hpsi = (gauge_vac / 60.0 + (yh * yh) / 30.0 + (lp * lp * YT_SQ) / 120.0) / (LOOP * m6 * mp2)
    dc_4psi = (gauge_vac / 15.0 + (yh ** 4) / 12.0 + (lp * lp * YT_SQ) / 48.0) / (LOOP * m4)
    return {"g_2": dg2, "f_2": df2, "g_3": dg3, "beta": dbeta, "c_R2": 0.0, "c_hpsi": dc_hpsi,
            "c_R2F2": dc_r2f2, "c_hh": 0.0, "c_4psi": dc_4psi}


def phys_to_hat(phys: dict[str, float], M: float) -> dict[str, float]:
    """Gate convention (W43 uv_eft_gate.py:487-492; W48 pillar_m2.py:694-700)."""
    M2, M4, M6, MP2 = M * M, M ** 4, M ** 6, MP * MP
    return {"g_2": phys["g_2"] * M2 * MP2, "f_2": phys["f_2"] * M2 * MP2, "g_3": phys["g_3"] * M4,
            "beta": phys["beta"] * M2, "c_R2": phys["c_R2"], "c_hpsi": phys["c_hpsi"] * M6 * MP2,
            "c_R2F2": phys["c_R2F2"] * M6 * MP2, "c_hh": phys["c_hh"] * M2 * MP2, "c_4psi": phys["c_4psi"] * M2 * MP2}


def hat_to_phys(hat: dict[str, float], M: float) -> dict[str, float]:
    """Inverse convention (W48 pillar_m2.py:703-709)."""
    M2, M4, M6, MP2 = M * M, M ** 4, M ** 6, MP * MP
    return {"g_2": hat["g_2"] / (M2 * MP2), "f_2": hat["f_2"] / (M2 * MP2), "g_3": hat["g_3"] / M4,
            "beta": hat["beta"] / M2, "c_R2": hat["c_R2"], "c_hpsi": hat["c_hpsi"] / (M6 * MP2),
            "c_R2F2": hat["c_R2F2"] / (M6 * MP2), "c_hh": hat["c_hh"] / (M2 * MP2), "c_4psi": hat["c_4psi"] / (M2 * MP2)}


def fmt_dec(x: float, sig: int = 16) -> str:
    if x == 0.0:
        return "0"
    with localcontext() as c:
        c.prec = 30
        return f"{Decimal(repr(float(x))):.{sig}e}"


def payloads_dual(M: float, phys: dict[str, float]) -> tuple[dict[str, Any], dict[str, Any]]:
    """Payload format of W48 pillar_m2.py:755-764 (strict c_hh = c_R2 = 0)."""
    phys = dict(phys)
    phys["c_hh"] = 0.0
    phys["c_R2"] = 0.0
    hat = phys_to_hat(phys, M)
    m_str = fmt_dec(M, 14)
    common = {"M_s": m_str, "M_KK": m_str, "M_P_GeV": str(int(MP)), "m_IR_over_M": EPS_STR}
    p_dim = {**common, "units": "dimensionless_M", **{k: ("0" if hat[k] == 0.0 else fmt_dec(hat[k])) for k in KEYS9}}
    p_phy = {**common, "units": "physical_GeV", **{k: ("0" if phys[k] == 0.0 else fmt_dec(phys[k])) for k in KEYS9}}
    return p_dim, p_phy


def dual_record(M: float, phys: dict[str, float], r_dim: dict[str, Any], r_phy: dict[str, Any],
                dual_tol: float) -> dict[str, Any]:
    """Dual-unit rule of W48 pillar_m2.py:768-781 (max |v1 - v2| / max(|v1|, 1) over all margins)."""
    mx = 0.0
    if r_dim["admissible"] and r_phy["admissible"]:
        for key in ("single_channel_margins", "coupled_multichannel_margins"):
            for b, v1 in r_dim[key].items():
                v2 = r_phy[key][b]
                mx = max(mx, abs(v1 - v2) / max(abs(v1), 1.0))
    hat = phys_to_hat({**phys, "c_hh": 0.0, "c_R2": 0.0}, M)
    return {
        "M_eff_GeV": M,
        "hat_couplings": {k: hat[k] for k in KEYS9},
        "status_dimensionless_M": r_dim["status"],
        "status_physical_GeV": r_phy["status"],
        "admissible_dimensionless_M": bool(r_dim["admissible"]),
        "admissible_physical_GeV": bool(r_phy["admissible"]),
        "validation_errors": sorted(set(r_dim["validation_errors"]) | set(r_phy["validation_errors"])),
        "failed_bounds_dimensionless_M": sorted(r_dim.get("failed_bounds") or []),
        "failed_bounds_physical_GeV": sorted(r_phy.get("failed_bounds") or []),
        "min_coupled_margin": r_dim.get("min_coupled_margin"),
        "min_coupled_margin_physical_GeV": r_phy.get("min_coupled_margin"),
        "min_single_channel_margin": r_dim.get("min_single_channel_margin"),
        "dual_unit_max_rel_diff": mx,
        "dual_unit_consistent": bool(
            r_dim["status"] == r_phy["status"] == "ADMISSIBLE" and not r_dim["validation_errors"]
            and not r_phy["validation_errors"] and mx <= dual_tol),
    }


# ---------------------------------------------------------------------------
# Spectra
# ---------------------------------------------------------------------------

def w48_spectrum(arch: str, lambda_hs: float) -> list[dict[str, Any]]:
    """W48 pillar_m2.py:723-738, transcribed (checked against the instrumented child)."""
    if arch == "C1a_N1":
        return [
            {"spin": "real_scalar", "n_real_dof": 1, "sum_Nc_Q2": 0.0, "sum_Nc_Q4": 0.0, "db1_1L": [0.0, 0.0, 0.0], "lambda_portal": lambda_hs},
            {"spin": "dirac_fermion", "n_real_dof": 36, "sum_Nc_Q2": 4.0, "sum_Nc_Q4": 4.0 / 3.0, "db1_1L": [0.8, 4.0, 4.0]},
            {"spin": "real_scalar", "n_real_dof": 1, "sum_Nc_Q2": 0.0, "sum_Nc_Q4": 0.0, "db1_1L": [0.0, 0.0, 0.0]},
            {"spin": "complex_scalar", "n_real_dof": 4, "sum_Nc_Q2": 1.0, "sum_Nc_Q4": 1.0, "db1_1L": [0.1, 1.0 / 6.0, 0.0], "y_heavy": math.sqrt(0.005 ** 2 + 3.0 * 0.04 ** 2)},
            {"spin": "complex_scalar", "n_real_dof": 4, "sum_Nc_Q2": 1.0, "sum_Nc_Q4": 1.0, "db1_1L": [0.1, 1.0 / 6.0, 0.0], "y_heavy": math.sqrt(0.08 ** 2 + 3.0 * 0.08 ** 2)},
        ]
    return [
        {"spin": "real_scalar", "n_real_dof": 1, "sum_Nc_Q2": 0.0, "sum_Nc_Q4": 0.0, "db1_1L": [0.0, 0.0, 0.0], "lambda_portal": lambda_hs},
        {"spin": "dirac_fermion", "n_real_dof": 36, "sum_Nc_Q2": 4.0, "sum_Nc_Q4": 4.0 / 3.0, "db1_1L": [0.8, 4.0, 4.0]},
        {"spin": "weyl_fermion", "n_real_dof": 3, "sum_Nc_Q2": 0.0, "sum_Nc_Q4": 0.0, "db1_1L": [0.0, 0.0, 0.0], "y_heavy": math.sqrt(0.0042416)},
        {"spin": "real_scalar", "n_real_dof": 2, "sum_Nc_Q2": 0.0, "sum_Nc_Q4": 0.0, "db1_1L": [0.0, 0.0, 0.0], "lambda_portal": 0.02},
        {"spin": "real_scalar", "n_real_dof": 1, "sum_Nc_Q2": 0.0, "sum_Nc_Q4": 0.0, "db1_1L": [0.0, 0.0, 0.0]},
    ]


def actual_fields(arch: str, lambda_hs: float, w47: dict[str, Any], fa_dm: float) -> list[dict[str, Any]]:
    """Each W48 spectrum entry mapped to the physical field(s) and actual mass(es) of the W47/W48 model."""
    spec = w48_spectrum(arch, lambda_hs)
    rec = w47["C1"][arch + "_benchmark"]
    m_s = float(rec["portal_params"]["M_S_GeV"])
    m_vl = float(rec["unification"]["M_VL_GeV"])
    m_axion = CHI0_QUARTER_GEV ** 2 / fa_dm
    if arch == "C1a_N1":
        line = (725, 726, 727, 728, 729)
        names = ("S_portal", "VL_2Q_2D_dirac", "axion", "Phi1_doublet", "Phi2_doublet")
        masses = ([m_s], [m_vl], [m_axion], [float(rec["phi_params"]["M_Phi1_GeV"])],
                  [float(rec["phi_params"]["M_Phi2_GeV"])])
    else:
        line = (733, 734, 735, 736, 737)
        names = ("S_portal", "VL_2Q_2D_dirac", "N_1_N_2_N_3_weyl", "sigma_flavon", "axion")
        masses = ([m_s], [m_vl], [float(x) for x in rec["flavon_params"]["M_N_GeV"]],
                  [float(rec["flavon_params"]["M_sigma_GeV"])], [m_axion])
    out = []
    for f, nm, ms, ln in zip(spec, names, masses, line):
        if len(ms) == 1:
            out.append({"name": nm, "w48_line": ln, "field": f, "actual_masses_GeV": ms, "split": [f]})
        else:  # three Majorana (Weyl) N_i lumped by W48 at one mass: split one Weyl each
            out.append({"name": nm, "w48_line": ln, "field": f, "actual_masses_GeV": ms,
                        "split": [{**f, "n_real_dof": 1} for _ in ms]})
    return out


# ---------------------------------------------------------------------------
# Main computation
# ---------------------------------------------------------------------------

def _rel(a: float, b: float) -> float:
    a, b = float(a), float(b)
    if a == b:
        return 0.0
    return abs(a - b) / max(abs(a), abs(b))


def _clean(obj: Any) -> Any:
    if isinstance(obj, bool) or obj is None or isinstance(obj, str):
        return obj
    if isinstance(obj, int):
        return obj
    if isinstance(obj, Fr):
        return str(obj)
    if isinstance(obj, float):
        if not math.isfinite(obj):
            return None
        return float(f"{obj:.12g}")
    if isinstance(obj, dict):
        return {str(k): _clean(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_clean(v) for v in obj]
    raise TypeError(type(obj))


def dumps(obj: Any) -> str:
    return json.dumps(_clean(obj), allow_nan=False, sort_keys=True, indent=1) + "\n"


def report_margins(report: list[str]) -> dict[str, Any]:
    """W48 report.md lines 94 and 98: singlet-safe rows '(`285.73` / `285.73`, diff ...)'."""
    out: dict[str, Any] = {}
    pat = re.compile(r"\*\*`(C1a-N[12])` singlet safe\*\*.*\(`([0-9.]+)` / `([0-9.]+)`, diff")
    for i, line in enumerate(report, start=1):
        m = pat.search(line)
        if m:
            out[m.group(1).replace("-", "_")] = {"report_line": i, "mech_b": float(m.group(2)), "mech_c": float(m.group(3))}
    return out


def run_all(repo_root: str) -> dict[str, Any]:
    root = Path(repo_root)
    w48 = root.joinpath(*W48_REL)
    w47 = root.joinpath(*W47_REL)
    w43 = root.joinpath(*W43_REL)
    lane = root.joinpath(*LANE_REL)
    design = json.loads((lane / "design_gate.json").read_text(encoding="utf-8"))
    tol = design["tolerances"]
    c3_rel, light_ratio = float(tol["c3_rel"]), float(tol["c3_light_field_ratio"])
    dual_tol = 1e-11
    inputs = design["inputs"]
    w47_res = json.loads((w47 / "results.json").read_text(encoding="utf-8"))
    m2 = json.loads((w48 / "results" / "m2_spark.json").read_text(encoding="utf-8"))
    m1 = json.loads((w48 / "results" / "m1_spark.json").read_text(encoding="utf-8"))
    report = (w48 / "report.md").read_text(encoding="utf-8").splitlines()
    fa_dm = float(m1["axion_misalignment"]["post_inf_fa_xi1_GeV"])
    base = {m: {k: float(v) for k, v in w47_res["C3"]["clean_uv_baselines_strict_chh0_cR20"][m].items()} for m in BASELINES}
    lam_hs = math.sqrt(4.0 * float(inputs["benchmark_lambda_S"]) * float(inputs["delta_lambda_H"]))

    # --- rungs and W48's recorded scores -----------------------------------------
    arch_in: dict[str, Any] = {}
    jobs_w48 = []
    for arch in ARCHS:
        u = w47_res["C1"][arch + "_benchmark"]["unification"]
        bench = m2["architectures"][ARCH_KEYS[arch]]["benchmarks"]["singlet_valley_unitarity_safe"]
        lam_uni = float(bench["Lambda_uni_GeV"])
        rungs = {"M_U": min(lam_uni, float(u["M_U_GeV"])), "SMG": min(lam_uni, SMG)}
        arch_in[arch] = {"M_U_GeV": float(u["M_U_GeV"]), "alpha_U": float(u["alpha_U"]), "M_VL_GeV": float(u["M_VL_GeV"]),
                         "Lambda_uni_GeV_w48_record": lam_uni, "lambda_HS": lam_hs,
                         "lambda_HS_w48_record": float(bench["lambda_HS_init"]),
                         "lambda_HS_matches_record_rel": _rel(lam_hs, float(bench["lambda_HS_init"])),
                         "rungs_M_eff_GeV": rungs,
                         "w48_recorded": {r: bench[W48_RUNG_KEYS[r]] for r in RUNGS}}
        for r in RUNGS:
            jobs_w48.append({"tag": f"{arch}|{r}", "arch": arch, "M_eff_GeV": rungs[r], "lambda_HS": lam_hs})

    # --- (2) W48's own scoring replayed in a child (instrumented helper) ---------------
    w48_child = run_child(w48, W48_SCORE_DRIVER, {"jobs": jobs_w48})
    assert w48_child["MP"] == MP and w48_child["SMG"] == SMG and w48_child["EPS_STR"] == EPS_STR
    assert tuple(w48_child["KEYS9"]) == KEYS9

    # --- (1) spectrum / mass / coefficient audit ------------------------------------
    coeff_rows = coefficient_comparison()
    eh = euler_heisenberg_lagrangian_coefficients()
    handoff_path = root.joinpath(*HANDOFF_REL)
    handoff_agree = None
    if handoff_path.is_file():
        h = json.loads(handoff_path.read_text(encoding="utf-8"))["species"]
        handoff_agree = bool(all(
            Fr(h[sp]["g2_alpha2_over_m4"]) == LIT[sp]["g2"] and Fr(h[sp]["f2_alpha2_over_m4"]) == LIT[sp]["f2"]
            and Fr(h[sp]["beta_alpha_over_pi_m2"]) == LIT[sp]["beta"] for sp in ("dirac", "complex_scalar")))
    field_rows = []
    a3_i_hits = []
    transcription_ok = True
    w48_rule_matches_child = True
    for arch in ARCHS:
        ai = arch_in[arch]
        alphas = (ai["alpha_U"],) * 3
        flds = actual_fields(arch, lam_hs, w47_res, fa_dm)
        for r in RUNGS:
            M = ai["rungs_M_eff_GeV"][r]
            ch = w48_child["jobs"][f"{arch}|{r}"]
            calls = ch["calls"]
            transcription_ok = transcription_ok and len(calls) == len(flds) and all(
                cl["field"] == f["field"] for cl, f in zip(calls, flds))
            for f, cl, sh_child in zip(flds, calls, ch["per_field_shift_phys"]):
                sh_mine = field_shift_phys(f["field"], M, alphas, "w48")
                w48_rule_matches_child = w48_rule_matches_child and all(
                    _rel(sh_mine[k], sh_child[k]) <= 1e-12 for k in KEYS9)
                light = [m < M / light_ratio for m in f["actual_masses_GeV"]]
                at_meff = cl["mass_passed_GeV"] == M
                hit = bool(any(light) and at_meff)
                if hit:
                    a3_i_hits.append(f"{arch}@{r}:{f['name']}")
                field_rows.append({
                    "architecture": arch, "rung": r, "field": f["name"], "w48_line": f"pillar_m2.py:{f['w48_line']}",
                    "spin": f["field"]["spin"], "n_real_dof_w48": f["field"]["n_real_dof"],
                    "sum_Nc_Q2": f["field"]["sum_Nc_Q2"], "sum_Nc_Q4": f["field"]["sum_Nc_Q4"],
                    "mass_w48_evaluates_GeV": cl["mass_passed_GeV"], "M_eff_GeV": M,
                    "mass_passed_equals_M_eff": at_meff, "actual_masses_GeV": f["actual_masses_GeV"],
                    "actual_over_M_eff": [m / M for m in f["actual_masses_GeV"]],
                    "actual_below_M_eff_over_ratio": light, "a3_i_hit": hit,
                    "contributes_under_F1_rule": [m >= M for m in f["actual_masses_GeV"]],
                })

    # --- (3) gate jobs: W48 rule transcribed, F1 repaired, coefficient-only diagnostic ---
    jobs: list[tuple[str, float, dict[str, float]]] = []
    for arch in ARCHS:
        ai = arch_in[arch]
        alphas = (ai["alpha_U"],) * 3
        flds = actual_fields(arch, lam_hs, w47_res, fa_dm)
        for r in RUNGS:
            M = ai["rungs_M_eff_GeV"][r]
            tot = {"w48_rule": dict.fromkeys(KEYS9, 0.0), "repaired_F1": dict.fromkeys(KEYS9, 0.0),
                   "diag_literature_coeffs_mass_M_eff": dict.fromkeys(KEYS9, 0.0)}
            for f in flds:
                for key, sh in (("w48_rule", field_shift_phys(f["field"], M, alphas, "w48")),
                                ("diag_literature_coeffs_mass_M_eff", field_shift_phys(f["field"], M, alphas, "literature"))):
                    for k in KEYS9:
                        tot[key][k] += sh[k]
                for sub, m_act in zip(f["split"], f["actual_masses_GeV"]):
                    if m_act >= M:
                        sh = field_shift_phys(sub, m_act, alphas, "literature")
                        for k in KEYS9:
                            tot["repaired_F1"][k] += sh[k]
            for mech in BASELINES:
                bc = dict(base[mech])
                bc["c_hh"] = 0.0
                bc["c_R2"] = 0.0
                bp = hat_to_phys(bc, M)
                for key, t in tot.items():
                    jobs.append((f"{key}|{arch}|{r}|{mech}", M, {k: bp[k] + t[k] for k in KEYS9}))
    payloads: list[dict[str, Any]] = []
    for _, M, phys in jobs:
        payloads.extend(payloads_dual(M, phys))
    gate_out = run_child(w43, GATE_DRIVER, payloads)
    gres = gate_out["results"]
    scored = {name: dual_record(M, phys, gres[2 * i], gres[2 * i + 1], dual_tol) for i, (name, M, phys) in enumerate(jobs)}

    # --- replay comparisons and A3(iii) ---------------------------------------------
    pinned = design["w48_printed_claims_pinned"]["w261r2_min_coupled_margin_at_MU"]
    rep_md = report_margins(report)
    replay_rows = []
    a3_iii_rows = []
    for arch in ARCHS:
        for r in RUNGS:
            rec = arch_in[arch]["w48_recorded"][r]
            child_sc = w48_child["jobs"][f"{arch}|{r}"]["score"]
            for mech in BASELINES:
                printed = float(rec["by_uv_baseline"][mech]["min_coupled_margin"])
                printed_status = rec["by_uv_baseline"][mech]["status_dimless"]
                child_m = float(child_sc["by_uv_baseline"][mech]["min_coupled_margin"])
                trans = scored[f"w48_rule|{arch}|{r}|{mech}"]
                rep = scored[f"repaired_F1|{arch}|{r}|{mech}"]
                diag = scored[f"diag_literature_coeffs_mass_M_eff|{arch}|{r}|{mech}"]
                replay_rows.append({
                    "tag": f"{arch}|{r}|{mech}", "w48_recorded_min_coupled": printed,
                    "w48_child_replay_min_coupled": child_m, "child_vs_record_rel": _rel(child_m, printed),
                    "w48_rule_transcribed_min_coupled": trans["min_coupled_margin"],
                    "transcribed_vs_record_rel": (None if trans["min_coupled_margin"] is None
                                                  else _rel(trans["min_coupled_margin"], printed)),
                    "w48_child_status": [child_sc["by_uv_baseline"][mech]["status_dimless"],
                                         child_sc["by_uv_baseline"][mech]["status_phys"]],
                    "w48_child_dual_unit_consistent": child_sc["by_uv_baseline"][mech]["dual_unit_consistent"],
                })
                rel = abs(rep["min_coupled_margin"] / printed - 1.0) if rep["min_coupled_margin"] is not None else None
                status_diff = not (rep["status_dimensionless_M"] == rep["status_physical_GeV"] == printed_status)
                a3_iii_rows.append({
                    "tag": f"{arch}|{r}|{mech}", "M_eff_GeV": arch_in[arch]["rungs_M_eff_GeV"][r],
                    "w48_printed_min_coupled": printed, "w48_printed_status": printed_status,
                    "repaired_min_coupled": rep["min_coupled_margin"],
                    "repaired_min_single_channel": rep["min_single_channel_margin"],
                    "repaired_status": [rep["status_dimensionless_M"], rep["status_physical_GeV"]],
                    "rel_diff_vs_printed": rel, "exceeds_c3_rel": bool(rel is None or rel > c3_rel),
                    "status_differs": status_diff,
                    "diag_literature_coeffs_mass_M_eff_min_coupled": diag["min_coupled_margin"],
                    "diag_literature_coeffs_mass_M_eff_status": diag["status_dimensionless_M"],
                })
    pinned_vs_record = {a: _rel(float(pinned[a]), float(arch_in[a]["w48_recorded"]["M_U"]["by_uv_baseline"]["mech_b_sm48_pole_free"]["min_coupled_margin"])) for a in ARCHS}
    report_vs_record = {a: {"report_line": rep_md[a]["report_line"],
                            "mech_b_printed": rep_md[a]["mech_b"], "mech_c_printed": rep_md[a]["mech_c"],
                            "mech_b_record": arch_in[a]["w48_recorded"]["M_U"]["by_uv_baseline"]["mech_b_sm48_pole_free"]["min_coupled_margin"],
                            "mech_c_record": arch_in[a]["w48_recorded"]["M_U"]["by_uv_baseline"]["mech_c_sm48_hybrid"]["min_coupled_margin"]}
                        for a in ARCHS if a in rep_md}

    # --- triggers and F1 clause ---------------------------------------------------------
    cond_i = bool(a3_i_hits)
    mism = [r for r in coeff_rows if not r["agree"]]
    cond_ii = bool(mism)
    cond_iii = any(r["exceeds_c3_rel"] or r["status_differs"] for r in a3_iii_rows)
    cond_iii_mu_only = any((r["exceeds_c3_rel"] or r["status_differs"]) for r in a3_iii_rows if "|M_U|" in r["tag"])
    f1_rows = {k: v for k, v in scored.items() if k.startswith("repaired_F1|")}
    f1_by_arch = {a: bool(all(v["dual_unit_consistent"] for k, v in f1_rows.items() if f"|{a}|" in k)) for a in ARCHS}
    replay_ok = bool(all(r["child_vs_record_rel"] <= 1e-9 for r in replay_rows))

    bounds_file_sha = hashlib.sha256((w43 / "results" / "gate_bounds.json").read_bytes()).hexdigest()
    gate_src_sha = hashlib.sha256((w43 / "uv_eft_gate.py").read_bytes()).hexdigest()
    acc_path = root.joinpath(*ACCEPT_REL)
    acceptance = None
    if acc_path.is_file():
        acc = json.loads(acc_path.read_text(encoding="utf-8"))
        acceptance = {"status": acc.get("status"), "accepted_verdict": acc.get("accepted_verdict"),
                      "bounds_sha256": acc.get("bounds_sha256")}

    return {
        "probe": "W49-XCOSMO P1d W26-1R2 scoring audit (A3; F1 W26-1R2 clause)",
        "scope": "Limited one-loop EFT threshold check scored through the W43 dispersive gate with a finite-IR corridor; "
                 "not a statement about full nonperturbative 4D quantum-gravity consistency; M_eff is a matching scale, "
                 "not a paper regulator and not the running scale k.",
        "tolerances": {"c3_rel": c3_rel, "c3_light_field_ratio": light_ratio, "dual_unit_rel": dual_tol},
        "provenance": {
            "bounds_sha256_loaded_by_gate_child": gate_out["bounds_sha256"],
            "bounds_sha256_loaded_by_w48_child": w48_child["bounds_sha256"],
            "bounds_file_sha256": bounds_file_sha, "bounds_sha256_expected": EXPECTED_BOUNDS_SHA256,
            "bounds_sha256_pinned_ok": bool(gate_out["bounds_sha256"] == bounds_file_sha == EXPECTED_BOUNDS_SHA256
                                            == w48_child["bounds_sha256"]),
            "gate_source_sha256": gate_src_sha, "gate_source_sha256_w48_record": m2["gate_provenance"]["gate_source_sha256"],
            "gate_source_sha256_w48_child": w48_child["gate_source_sha256"],
            "amd01_acceptance": acceptance,
            "uv_baselines_source": "W47 results.json C3.clean_uv_baselines_strict_chh0_cR20 (as W48 cosmo_rge.py:150)",
        },
        "inputs": {"arch": {a: {k: v for k, v in arch_in[a].items() if k != "w48_recorded"} for a in ARCHS},
                   "uv_baselines_hat": base, "fa_dark_matter_GeV": fa_dm,
                   "axion_mass_GeV": CHI0_QUARTER_GEV ** 2 / fa_dm},
        "coefficients": {
            "euler_heisenberg_series": {sp: {k: (str(v) if isinstance(v, Fr) else v) for k, v in d.items()} for sp, d in eh.items()},
            "literature": {sp: {k: str(v) for k, v in d.items()} for sp, d in LIT.items()},
            "literature_matches_handoff_v2": handoff_agree,
            "comparison": coeff_rows,
        },
        "field_audit": field_rows,
        "w48_spectrum_transcription_matches_child": bool(transcription_ok),
        "w48_rule_per_field_shifts_match_child": bool(w48_rule_matches_child),
        "w48_replay": {"rows": replay_rows, "child_reproduces_record_rel_1e-9": replay_ok,
                       "pinned_vs_record_rel": pinned_vs_record, "report_md": report_vs_record},
        "scored": scored,
        "a3_iii_rows": a3_iii_rows,
        "f1_w261r2_clause": {
            "rule": "at each rung M_eff in {min(Lambda_uni, M_U), min(Lambda_uni, SMG)}: fields with m < M_eff contribute "
                    "zero; fields with m >= M_eff contribute at their actual mass with literature g2, f2, beta",
            "n_fields_contributing": sum(1 for row in field_rows for c in row["contributes_under_F1_rule"] if c),
            "admissible_dual_unit_both_baselines": f1_by_arch,
            "all": bool(all(f1_by_arch.values())),
        },
        "triggers": {
            "A3_i": cond_i, "A3_ii": cond_ii, "A3_iii": bool(cond_iii), "A3_fired": bool(cond_i or cond_ii or cond_iii),
            "A3_iii_restricted_to_M_U_rung": bool(cond_iii_mu_only),
            "A3_i_hits": a3_i_hits,
            "A3_ii_mismatches": [{k: r[k] for k in ("spin", "coefficient", "w48", "literature", "w48_over_literature", "w48_ref")} for r in mism],
            "A3_iii_max_rel_diff": max((r["rel_diff_vs_printed"] for r in a3_iii_rows
                                        if r["rel_diff_vs_printed"] is not None), default=None),
            "w48_ref_mass_rule": "pillar_m2.py:740-744 passes M_eff_GeV as every field's mass; alphas = (alpha_U,)*3",
        },
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args(argv)
    repo_root = HERE.parent.parent
    text = dumps(run_all(str(repo_root)))
    out = HERE / "results" / OUT_NAME
    if args.check:
        same = out.is_file() and out.read_text(encoding="utf-8") == text
        print("CHECK", "PASS" if same else "FAIL")
        return 0 if same else 1
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(text, encoding="utf-8")
    print("wrote", "/".join(("results", OUT_NAME)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
