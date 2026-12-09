#!/usr/bin/env python3
"""W49-XCOSMO Probe P3a: supertrace and vacuum-energy recount of W48 Pillar M3.

Trigger A12 (i) and (ii); inputs to A7(ii) (species weight W with the PQ field counted as a
complex scalar) and to repair set F3.

Usage:
    python3 -I -B supertrace.py            # recompute and write results/supertrace.json
    python3 -I -B supertrace.py --check    # recompute and compare byte-for-byte with that file

Independence: nothing is imported from the W47 or W48 lanes and neither lane is put on sys.path
in this process.  W48 code runs only in one isolated child process
([sys.executable, '-I', '-B', '-c', driver], cwd = the W48 lane) that supplies the strong coupling
g_3(mu) entering W48's two-loop entries, W48's constants for a transcription cross-check, and a
replay of W48's own run_pillar_m3.  W47 and W48 JSON files and W48 report.md are read as data.

Variants:
  w48_content           W48's rung table (pillar_m3.py:120-405) re-derived with W48's field content,
                        masses and conventions; dof counts are exact integers.
  dof_complete          The PQ field Phi_a counted as a complex scalar: the axion is massless and
                        present at every modelled rung (all rungs lie below f_a), the radial saxion
                        enters at m_sax = sqrt(2 lambda_a) f_a with lambda_a = 0.04, and the PQ tree
                        jump is -lambda_a f_a^4 / 4 (W48 convention, pillar_m3.py:161-162, i.e.
                        V = (lambda_a / 4)(phi^2 - f_a^2)^2 with phi = sqrt(2)|Phi_a|, so that
                        m_sax^2 = 2 lambda_a f_a^2).  f_a = W48's dark-matter f_a (m1_spark.json).
  dof_complete_fa_1e12  As dof_complete with f_a = 1e12 GeV (the W47/W48 reference PQ scale).

Scope: vacuum-energy bookkeeping in a modelled desert with W48's one- and two-loop formulas.  The
UV estimate Str(M^0) Lambda^4 / (64 pi^2) is W48's hard-cutoff sensitivity measure; Lambda is a
cutoff scale, not a paper regulator and not the running scale k.  Nothing here is a statement
about full nonperturbative 4D quantum-gravity consistency.
"""
from __future__ import annotations

import argparse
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
LANE_REL = ("exploratory", "wave49_audit_x_cosmo_dm_inflation_cc")
OUT_NAME = "supertrace.json"

ARCHS = ("C1a_N1", "C1a_N2")
LAMBDA_S_VALUES = (0.04, 5.0e-7)
VARIANTS = ("w48_content", "dof_complete", "dof_complete_fa_1e12")
W48_M3_KEYS = {  # m3_spark.json record name per (architecture, lambda_S); pillar_m3.py:465-468
    ("C1a_N1", 0.04): "C1a_N1_w47_lS0p04",
    ("C1a_N2", 0.04): "C1a_N2_w47_lS0p04",
    ("C1a_N1", 5.0e-7): "C1a_N1_inflation_corridor_lS5e_7",
    ("C1a_N2", 5.0e-7): "C1a_N2_inflation_corridor_lS5e_7",
}

PI = math.pi
LOOP = 16.0 * PI * PI
# W48 cosmo_rge.py:21-37, transcribed (checked against the child below)
MZ = 91.1876
MP = 2.43536e18
TOP = 172.57
HIGGS = 125.20
V_EW = 246.22
ANCHOR_100P5 = "4.732563972775e16"
BASE_WEIGHT = 292
# W48 pillar_m3.py:27-32
RHO_LAMBDA_OBS = 2.51e-47
M_W = 80.3692
M_B = 4.18
M_TAU = 1.77686
F_PI = 0.0924
M_PI = 0.1380
# W48 pillar_m3.py:36-43: (name, signed real dof, mass GeV, MS-bar constant c)
SM_EW_SPECTRUM = (
    ("Higgs_h", 1, HIGGS, 1.5),
    ("W_bosons", 6, M_W, 5.0 / 6.0),
    ("Z_boson", 3, MZ, 5.0 / 6.0),
    ("top_quark", -12, TOP, 1.5),
    ("bottom_quark", -12, M_B, 1.5),
    ("tau_lepton", -4, M_TAU, 1.5),
)
QCD_SCALE = 0.150          # pillar_m3.py:171
QCD_BAG = 0.200            # pillar_m3.py:146, booked in the 1-loop CW slot at pillar_m3.py:179
M_S = 1.0e7                # pillar_m3.py:149
M_PQ_W48 = 1.0e12          # pillar_m3.py:160 (mass and f_a of W48's single PQ dof)
LAMBDA_PQ = 0.04           # pillar_m3.py:162-164; design gate inputs.lambda_a_pq
M_PHI1 = 1.0e12            # pillar_m3.py:226
M_PHI2 = 3.0e12            # pillar_m3.py:239
M_N = (2.0e11, 8.0e11, 3.0e12)   # pillar_m3.py:253
M_SIGMA = 3.0e11           # pillar_m3.py:254
LAMBDA_SIGMA = 0.04        # pillar_m3.py:273-275
CHI0_QUARTER_GEV = 0.0756  # design gate probe P2a: chi_0 = (0.0756 GeV)^4, m_a = chi_0^(1/2) / f_a
FA_REFERENCE = 1.0e12

W48_M3_DRIVER = r"""
import json, sys
sys.path.insert(0, '.')
import cosmo_rge as c
import pillar_m3 as p
w47 = c.load_w47_baselines()
out = {"g3": {}, "constants": {
    "MZ": c.MZ, "MP": c.MP, "TOP": c.TOP, "HIGGS": c.HIGGS, "V_EW": c.V_EW, "LOOP": c.LOOP,
    "BASE_WEIGHT": c.BASE_WEIGHT, "ANCHOR_100P5": str(c.ANCHOR_100P5),
    "RHO_LAMBDA_OBS": p.RHO_LAMBDA_OBS, "M_W": p.M_W, "M_B": p.M_B, "M_TAU": p.M_TAU,
    "F_PI": p.F_PI, "M_PI": p.M_PI, "SM_EW_SPECTRUM": [list(t) for t in p.SM_EW_SPECTRUM]}}
for arch in ("C1a_N1", "C1a_N2"):
    mvl = w47[arch]["M_VL_GeV"]
    for ls in (0.04, 5e-7):
        ev = c.evolve_architecture(arch, mvl, lambda_s=ls, delta_lH=0.05, top_sigma=0, rtol=1e-10)
        f = ev["eval_at_mu"]
        out["g3"][arch + "|" + repr(ls)] = {"g3_at_TOP": float(f(max(c.TOP, c.TOP))[2]),
                                           "g3_at_M_VL": float(f(max(mvl, c.TOP))[2])}
out["m3_replay"] = p.run_pillar_m3(w47)
print(json.dumps(out, allow_nan=False))
"""


# ---------------------------------------------------------------------------
# Infrastructure
# ---------------------------------------------------------------------------

def run_child(lane: Path, driver: str, payload: Any) -> Any:
    """Isolated child process (copied from exploratory/wave48_audit_x_desert_complete/c3_audit.py:67-77)."""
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


def _clean(obj: Any) -> Any:
    """Strict-JSON, platform-quiet form: floats to 12 significant digits, non-finite -> None."""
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


def rel_diff(a: float, b: float) -> float:
    a, b = float(a), float(b)
    if a == b:
        return 0.0
    return abs(a - b) / max(abs(a), abs(b))


def species_ceiling(weight: int) -> float:
    """anchor * sqrt(292 / W) with 50-digit Decimal arithmetic (W48 cosmo_rge.py:159-166 formula)."""
    with localcontext() as ctx:
        ctx.prec = 50
        return float(Decimal(ANCHOR_100P5) * (Decimal(BASE_WEIGHT) / Decimal(weight)).sqrt())


# ---------------------------------------------------------------------------
# W48 one- and two-loop vacuum-energy formulas (pillar_m3.py:46-81, transcribed)
# ---------------------------------------------------------------------------

def cw1(n_signed: float, mass: float, mu: float, c_ms: float = 1.5) -> float:
    """pillar_m3.py:46-52: n m^4 (ln(m^2/mu^2) - c) / (64 pi^2)."""
    if mass <= 0.0:
        return 0.0
    m2 = mass * mass
    return (n_signed / (64.0 * PI * PI)) * (m2 * m2) * (math.log(m2 / (mu * mu)) - c_ms)


def qcd2(n_triplets: int, mass: float, mu: float, g3: float) -> float:
    """pillar_m3.py:55-67: 8 g3^2 m^4 (3 L^2 - 8 L + 9) / (16 pi^2)^2 per Dirac colour triplet."""
    if mass <= 0.0 or n_triplets == 0:
        return 0.0
    lg = math.log((mass * mass) / (mu * mu))
    return n_triplets * (g3 * g3 / (LOOP * LOOP)) * 8.0 * (mass ** 4) * (3.0 * lg * lg - 8.0 * lg + 9.0)


def fig8(n_real: int, mass: float, mu: float, lam: float) -> float:
    """pillar_m3.py:70-81: O(N) figure-eight n(n+2)/4 lam (m^2 (L - 1) / (16 pi^2))^2."""
    if mass <= 0.0 or n_real == 0:
        return 0.0
    lg = math.log((mass * mass) / (mu * mu))
    j = (mass * mass * (lg - 1.0)) / LOOP
    return 0.25 * n_real * (n_real + 2) * lam * (j * j)


# ---------------------------------------------------------------------------
# Rung tables
# ---------------------------------------------------------------------------

def _rung(name: str, scale: float, dnb: int, dnf: int, species: list[tuple[str, int, float]],
          tree: float, cw: float, two: float, ds2: float | None = None, ds4: float | None = None) -> dict[str, Any]:
    if ds2 is None:
        ds2 = sum(float(n) * (m ** 2) for _, n, m in species)
    if ds4 is None:
        ds4 = sum(float(n) * (m ** 4) for _, n, m in species)
    return {"name": name, "scale_GeV": scale, "delta_nB": dnb, "delta_nF": dnf, "species": species,
            "delta_Str_M2_GeV2": ds2, "delta_Str_M4_GeV4": ds4, "delta_rho_tree_GeV4": tree,
            "delta_rho_1loop_CW_GeV4": cw, "delta_rho_2loop_GeV4": two}


def build_rungs(arch: str, variant: str, lam_s: float, m_vl: float, g3_top: float, g3_vl: float,
                fa_dm: float) -> tuple[list[dict[str, Any]], int, int, dict[str, Any]]:
    """Return (rungs, nB at the first rung, nF at the first rung, PQ-sector description)."""
    n_b0 = 28 + (0 if variant == "w48_content" else 1)       # pillar_m3.py:174 (+1 massless axion)
    n_f0 = 96 if arch == "C1a_N1" else 90                     # pillar_m3.py:175
    rungs = [
        _rung("QCD_chiral_transition", QCD_SCALE, 0, 0, [], -(F_PI ** 2) * (M_PI ** 2), -(QCD_BAG ** 4), 0.0,
              ds2=0.0, ds4=0.0),
        _rung("EW_breaking_SM", TOP, 0, 0, [(nm, n, m) for nm, n, m, _ in SM_EW_SPECTRUM],
              -0.125 * (HIGGS ** 2) * (V_EW ** 2),
              sum(cw1(n, m, TOP, c) for _, n, m, c in SM_EW_SPECTRUM), qcd2(1, TOP, TOP, g3_top),
              ds2=sum(n * (m ** 2) for _, n, m, _ in SM_EW_SPECTRUM),
              ds4=sum(n * (m ** 4) for _, n, m, _ in SM_EW_SPECTRUM)),
        _rung("Singlet_portal_S", M_S, 1, 0, [("S", 1, M_S)], -(M_S ** 4) / (16.0 * lam_s),
              cw1(+1, M_S, M_S, 1.5), fig8(1, M_S, M_S, lam_s), ds2=1.0 * (M_S ** 2), ds4=1.0 * (M_S ** 4)),
        _rung("VL_2Q_plus_2D", m_vl, 0, 72, [("VL_2Q_2D", -72, m_vl)], 0.0, cw1(-72, m_vl, m_vl, 1.5),
              qcd2(6, m_vl, m_vl, g3_vl), ds2=-72.0 * (m_vl ** 2), ds4=-72.0 * (m_vl ** 4)),
    ]
    pq_tree_w48 = -0.25 * LAMBDA_PQ * (M_PQ_W48 ** 4)
    pq_cw_w48 = cw1(+1, M_PQ_W48, M_PQ_W48, 1.5)
    pq_2l_w48 = fig8(1, M_PQ_W48, M_PQ_W48, LAMBDA_PQ)
    upper: list[dict[str, Any]] = []
    if variant == "w48_content":
        fa = M_PQ_W48
        pq = {"model": "one real scalar of mass 1e12 GeV entering at the 1e12 GeV rung; absent below it",
              "f_a_GeV": fa, "pq_real_dof_counted": 1, "axion_massless_dof_below_threshold": 0,
              "saxion_mass_GeV": None, "pq_tree_GeV4": pq_tree_w48,
              "w48_refs": ["pillar_m3.py:159-164", "pillar_m3.py:228-236", "pillar_m3.py:289-298"]}
        if arch == "C1a_N1":
            upper.append(_rung("Axion_PQ_and_Phi1", M_PHI1, 1 + 4, 0, [("axion_PQ", 1, M_PQ_W48), ("Phi1", 4, M_PHI1)],
                               pq_tree_w48, pq_cw_w48 + cw1(+4, M_PHI1, M_PHI1, 1.5),
                               pq_2l_w48 + fig8(4, M_PHI1, M_PHI1, 0.04),
                               ds2=+5.0 * (M_PHI1 ** 2), ds4=+5.0 * (M_PHI1 ** 4)))
        else:
            upper.append(_rung("Axion_PQ", M_PQ_W48, 1, 0, [("axion_PQ", 1, M_PQ_W48)], pq_tree_w48, pq_cw_w48,
                               pq_2l_w48, ds2=+1.0 * (M_PQ_W48 ** 2), ds4=+1.0 * (M_PQ_W48 ** 4)))
    else:
        fa = fa_dm if variant == "dof_complete" else FA_REFERENCE
        m_sax = math.sqrt(2.0 * LAMBDA_PQ) * fa
        m_axion = CHI0_QUARTER_GEV ** 2 / fa
        pq = {"model": "complex scalar Phi_a: massless axion at every rung (m_a = chi_0^(1/2)/f_a below every rung "
                       "scale; m_a^2 and m_a^4 set to 0), radial saxion at sqrt(2 lambda_a) f_a",
              "f_a_GeV": fa, "pq_real_dof_counted": 2, "axion_massless_dof_below_threshold": 1,
              "axion_mass_GeV": m_axion, "axion_mass_over_QCD_rung_scale": m_axion / QCD_SCALE,
              "saxion_mass_GeV": m_sax, "lambda_a": LAMBDA_PQ, "pq_tree_GeV4": -0.25 * LAMBDA_PQ * (fa ** 4),
              "convention": "V = (lambda_a/4)(phi^2 - f_a^2)^2, phi = sqrt(2)|Phi_a|: tree jump -lambda_a f_a^4/4 "
                            "(W48 pillar_m3.py:161-162) and m_sax^2 = 2 lambda_a f_a^2"}
        upper.append(_rung("PQ_saxion", m_sax, 1, 0, [("saxion", 1, m_sax)], -0.25 * LAMBDA_PQ * (fa ** 4),
                           cw1(+1, m_sax, m_sax, 1.5), fig8(1, m_sax, m_sax, LAMBDA_PQ),
                           ds2=+1.0 * (m_sax ** 2), ds4=+1.0 * (m_sax ** 4)))
        if arch == "C1a_N1":
            upper.append(_rung("Dirac_mediator_Phi1", M_PHI1, 4, 0, [("Phi1", 4, M_PHI1)], 0.0,
                               cw1(+4, M_PHI1, M_PHI1, 1.5), fig8(4, M_PHI1, M_PHI1, 0.04),
                               ds2=+4.0 * (M_PHI1 ** 2), ds4=+4.0 * (M_PHI1 ** 4)))
    if arch == "C1a_N1":
        upper.append(_rung("Dirac_mediator_Phi2", M_PHI2, 4, 0, [("Phi2", 4, M_PHI2)], 0.0,
                           cw1(+4, M_PHI2, M_PHI2, 1.5), fig8(4, M_PHI2, M_PHI2, 0.04),
                           ds2=+4.0 * (M_PHI2 ** 2), ds4=+4.0 * (M_PHI2 ** 4)))
    else:
        for nm, m in (("Majorana_N1", M_N[0]), ("Majorana_N2", M_N[1]), ("Majorana_N3", M_N[2])):
            upper.append(_rung(nm, m, 0, 2, [(nm, -2, m)], 0.0, cw1(-2, m, m, 1.5), 0.0,
                               ds2=-2.0 * (m ** 2), ds4=-2.0 * (m ** 4)))
        upper.append(_rung("Flavon_sigma", M_SIGMA, 2, 0, [("sigma", 2, M_SIGMA)], -0.25 * LAMBDA_SIGMA * (M_SIGMA ** 4),
                           cw1(+2, M_SIGMA, M_SIGMA, 1.5), fig8(2, M_SIGMA, M_SIGMA, LAMBDA_SIGMA),
                           ds2=+2.0 * (M_SIGMA ** 2), ds4=+2.0 * (M_SIGMA ** 4)))
    # W48 orders rungs by scale (pillar_m3.py:183-311); keep that order with a stable sort.
    upper.sort(key=lambda r: r["scale_GeV"])
    return rungs + upper, n_b0, n_f0, pq


def budget(arch: str, variant: str, lam_s: float, info: dict[str, Any], g3: dict[str, float],
           fa_dm: float) -> dict[str, Any]:
    """Vacuum-energy budget with W48's accumulation rules (pillar_m3.py:313-405)."""
    m_vl, m_u = info["M_VL_GeV"], info["M_U_GeV"]
    rungs, n_b, n_f, pq = build_rungs(arch, variant, lam_s, m_vl, g3["g3_at_TOP"], g3["g3_at_M_VL"], fa_dm)
    cum_s2 = cum_s4 = cum_tree = cum_cw = cum_2l = cum_rg = 0.0
    exact_s2 = Fr(0)
    exact_s4 = Fr(0)
    out_rungs = []
    for idx, r in enumerate(rungs):
        if idx >= 2:                       # pillar_m3.py:323
            n_b += r["delta_nB"]
            n_f += r["delta_nF"]
        cum_s2 += r["delta_Str_M2_GeV2"]
        cum_s4 += r["delta_Str_M4_GeV4"]
        cum_tree += r["delta_rho_tree_GeV4"]
        cum_cw += r["delta_rho_1loop_CW_GeV4"]
        cum_2l += r["delta_rho_2loop_GeV4"]
        rg = (r["delta_Str_M4_GeV4"] / (32.0 * PI * PI)) * math.log(m_u / max(r["scale_GeV"], 0.15))  # :334
        cum_rg += rg
        for _, n, m in r["species"]:
            exact_s2 += n * Fr(m) ** 2
            exact_s4 += n * Fr(m) ** 4
        ratio = (abs(r["delta_rho_tree_GeV4"]) + abs(r["delta_rho_1loop_CW_GeV4"])
                 + abs(r["delta_rho_2loop_GeV4"])) / RHO_LAMBDA_OBS
        out_rungs.append({
            "name": r["name"], "scale_GeV": r["scale_GeV"], "active_nB": n_b, "active_nF": n_f,
            "Str_M0": n_b - n_f, "cum_Str_M2_GeV2": cum_s2, "cum_Str_M4_GeV4": cum_s4,
            "delta_rho_tree_GeV4": r["delta_rho_tree_GeV4"], "delta_rho_1loop_CW_GeV4": r["delta_rho_1loop_CW_GeV4"],
            "delta_rho_2loop_GeV4": r["delta_rho_2loop_GeV4"], "delta_rho_1loop_RG_to_MU_GeV4": rg,
            "abs_shift_over_rho_Lambda": ratio, "tuning_digits_log10": math.log10(max(ratio, 1.0)),
        })
    if n_f % 2:
        raise AssertionError("odd fermionic dof count")
    n_s, n_weyl = n_b - 24, n_f // 2
    w = n_s + 3 * n_weyl + 144
    str_m0 = n_b - n_f
    if variant == "w48_content":
        lam_sp = float(info["ceiling_100p5_GeV"])      # W48 uses W47's record (pillar_m3.py:119, 365)
    else:
        lam_sp = species_ceiling(w)
    uv_mu = (str_m0 / (64.0 * PI * PI)) * (m_u ** 4)
    uv_sp = (str_m0 / (64.0 * PI * PI)) * (lam_sp ** 4)
    uv_mp = (str_m0 / (64.0 * PI * PI)) * (MP ** 4)
    net_rad = cum_cw + cum_2l + cum_rg
    net_tot = cum_tree + net_rad
    other2 = cum_s2 - (-72.0 * m_vl * m_vl)
    other4 = cum_s4 - (-72.0 * m_vl ** 4)
    z2 = math.sqrt(other2 / 72.0) if other2 > 0.0 else None
    z4 = (other4 / 72.0) ** 0.25 if other4 > 0.0 else None
    return {
        "architecture": arch, "variant": variant, "lambda_S_evaluated": lam_s, "pq_sector": pq,
        "W": w, "n_s_uv": n_s, "n_Weyl_uv": n_weyl, "n_B_uv": n_b, "n_F_uv": n_f, "Str_M0_uv": str_m0,
        "Str_M2_total_GeV2": cum_s2, "Str_M4_total_GeV4": cum_s4,
        "Str_M2_exact_rational_vs_float_rel": rel_diff(float(exact_s2), cum_s2),
        "Str_M4_exact_rational_vs_float_rel": rel_diff(float(exact_s4), cum_s4),
        "beta_rho_1loop_GeV4": cum_s4 / (32.0 * PI * PI),
        "Lambda_sp_GeV": lam_sp,
        "Lambda_sp_from_W_formula_GeV": species_ceiling(w),
        "rungs": out_rungs,
        "staircase_Str_M0": [r["Str_M0"] for r in out_rungs],
        "no_rung_reaches_zero": all(r["Str_M0"] != 0 for r in out_rungs),
        "max_rung_Str_M0": max(r["Str_M0"] for r in out_rungs),
        "totals": {
            "cum_tree_SSB_GeV4": cum_tree, "cum_1loop_CW_finite_GeV4": cum_cw, "cum_1loop_RG_to_MU_GeV4": cum_rg,
            "cum_2loop_GeV4": cum_2l, "net_modeled_desert_radiative_only_GeV4": net_rad,
            "net_modeled_desert_total_GeV4": net_tot,
            "modeled_desert_rad_over_rho_Lambda": abs(net_rad) / RHO_LAMBDA_OBS,
            "modeled_desert_total_over_rho_Lambda": abs(net_tot) / RHO_LAMBDA_OBS,
            "modeled_desert_tuning_digits": math.log10(max(abs(net_tot) / RHO_LAMBDA_OBS, 1.0)),
            "uv_quartic_MU_GeV4": uv_mu, "uv_quartic_species_GeV4": uv_sp, "uv_quartic_MP_GeV4": uv_mp,
            "uv_quad_MU_GeV4": (cum_s2 / (32.0 * PI * PI)) * (m_u ** 2),
            "uv_quad_species_GeV4": (cum_s2 / (32.0 * PI * PI)) * (lam_sp ** 2),
            "uv_MU_over_rho_Lambda": abs(uv_mu) / RHO_LAMBDA_OBS,
            "uv_species_over_rho_Lambda": abs(uv_sp) / RHO_LAMBDA_OBS,
            "uv_MP_over_rho_Lambda": abs(uv_mp) / RHO_LAMBDA_OBS,
            "uv_MU_tuning_digits": math.log10(max(abs(uv_mu) / RHO_LAMBDA_OBS, 1.0)),
            "uv_species_tuning_digits": math.log10(max(abs(uv_sp) / RHO_LAMBDA_OBS, 1.0)),
            "uv_MP_tuning_digits": math.log10(max(abs(uv_mp) / RHO_LAMBDA_OBS, 1.0)),
            "rho_Lambda_obs_GeV4": RHO_LAMBDA_OBS,
        },
        "accidental_cancellation_audit": {
            "M_VL_where_Str_M2_would_vanish_GeV": z2, "M_VL_where_Str_M4_would_vanish_GeV": z4,
            "actual_unification_M_VL_GeV": m_vl, "missing_bosonic_dof_to_zero_Str_M0": abs(str_m0),
            "W_if_bosons_added_to_zero_Str_M0": w + abs(str_m0),
        },
        "m3_cc_structural_cancellation_found_w48_rule": bool(
            str_m0 == 0 and abs(cum_s2) == 0.0 and abs(net_tot) <= 10.0 * RHO_LAMBDA_OBS),
        "m3_cc_structural_cancellation_found_f3_rule": bool(str_m0 == 0 and abs(net_tot) <= 10.0 * RHO_LAMBDA_OBS),
        "cc_obstruction_w48_rule": bool(
            str_m0 != 0 and abs(cum_s2) > 0.0 and abs(cum_s4) > 0.0 and abs(net_rad) / RHO_LAMBDA_OBS > 1.0e40
            and abs(uv_mu) / RHO_LAMBDA_OBS > 1.0e40),
    }


# ---------------------------------------------------------------------------
# Two-loop QCD vacuum-energy RG identity (pillar_m3.py:55-115)
# ---------------------------------------------------------------------------

def qcd_rg_identity(n_signed_dof: int = 12, gamma0: Fr = Fr(8), c_ms: Fr = Fr(3, 2), k2: Fr = Fr(8),
                    a2: Fr = Fr(3), a1: Fr = Fr(-8), a0: Fr = Fr(9)) -> dict[str, Fr]:
    """Exact Fraction algebra of mu dV/dmu for V = V1 + V2 per Dirac colour triplet.

    V1 = -(n/4) m^4 (L - c) / (16 pi^2), L = ln(m^2/mu^2)    (pillar_m3.py:46-52 with n = 12, c = 3/2)
    V2 = K g^2 m^4 (a2 L^2 + a1 L + a0) / (16 pi^2)^2         (pillar_m3.py:55-67, K = 8: 3, -8, 9)
    mu dm/dmu = -gamma0 g^2 m / (16 pi^2), gamma0 = 6 C_F = 8 (pillar_m3.py:90)
    mu dV/dmu = [g^2 m^4 / (16 pi^2)^2] (c_L L + B), computed as exact polynomial algebra in L:
    on m^4 P(L), m d/dm gives m^4 (4 P + 2 P') and mu d/dmu at fixed m gives m^4 (-2 P').
    """
    def deriv(p: list[Fr]) -> list[Fr]:
        return [k * p[k] for k in range(1, len(p))] or [Fr(0)]

    def add(p: list[Fr], q: list[Fr]) -> list[Fr]:
        n = max(len(p), len(q))
        return [(p[i] if i < len(p) else Fr(0)) + (q[i] if i < len(q) else Fr(0)) for i in range(n)]

    def scale(p: list[Fr], s: Fr) -> list[Fr]:
        return [s * x for x in p]

    p1 = [Fr(n_signed_dof, 4) * c_ms, -Fr(n_signed_dof, 4)]          # V1 / (m^4 / 16 pi^2)
    m_dv1_dm = add(scale(p1, Fr(4)), scale(deriv(p1), Fr(2)))         # m dV1/dm, same units
    t1 = scale(m_dv1_dm, -gamma0)                                     # x (mu dm/dmu)/m, units g^2 m^4/(16 pi^2)^2
    p2 = [k2 * a0, k2 * a1, k2 * a2]                                  # V2 / (g^2 m^4 / (16 pi^2)^2)
    t2 = scale(deriv(p2), Fr(-2))                                     # mu dV2/dmu at fixed m
    tot = add(t1, t2) + [Fr(0), Fr(0)]
    return {"log_coefficient": tot[1], "log2_coefficient": tot[2], "beta_constant_B": tot[0],
            "a2_required_by_log_cancellation": -t1[1] / (-2 * 2 * k2) if len(t1) > 1 else Fr(0),
            "a2": a2, "a1": a1, "a0": a0}


def w48_numeric_rg_check() -> dict[str, float]:
    """Transcription of W48 verify_2loop_rg_invariance (pillar_m3.py:84-115)."""
    m, g3 = 1.0e9, 0.70
    dm = -(8.0 * g3 * g3 / LOOP) * m

    def lhs(mu: float) -> float:
        eps = 1e-6
        d1 = (cw1(-12, m * (1.0 + eps), mu, 1.5) - cw1(-12, m * (1.0 - eps), mu, 1.5)) / (2.0 * eps * m) * dm
        d2 = (qcd2(1, m, mu * math.exp(eps), g3) - qcd2(1, m, mu * math.exp(-eps), g3)) / (2.0 * eps)
        return d1 + d2

    exp_b = 32.0 * g3 * g3 * (m ** 4) / (LOOP * LOOP)
    l1, l2 = lhs(0.5 * m), lhs(2.0 * m)
    return {"expected_beta2_GeV4": exp_b, "rg_lhs_at_0p5m": l1, "rg_lhs_at_2p0m": l2,
            "max_rel_err": max(abs(l1 / exp_b - 1.0), abs(l2 / exp_b - 1.0))}


def rg_identity_block(w48_m3: dict[str, Any]) -> dict[str, Any]:
    base = qcd_rg_identity()
    a0_free = [qcd_rg_identity(a0=Fr(x)) for x in (0, 9, -1000)]
    a1_shift = qcd_rg_identity(a1=Fr(-7))
    c_shift = qcd_rg_identity(c_ms=Fr(1))
    num = w48_numeric_rg_check()
    rec = w48_m3["rg_invariance_2loop_qcd_check"]
    num_ok = all(rel_diff(num[k], float(rec[k])) <= 1e-6 for k in ("expected_beta2_GeV4", "rg_lhs_at_0p5m", "rg_lhs_at_2p0m"))
    passes = bool(base["log_coefficient"] == 0 and base["beta_constant_B"] == 32
                  and all(x["beta_constant_B"] == base["beta_constant_B"] for x in a0_free))
    return {
        "exact": {k: str(v) for k, v in base.items()},
        "log_cancellation_exact": base["log_coefficient"] == 0,
        "beta_constant_matches_w48_expected_32": base["beta_constant_B"] == 32,
        "rg_fixed": {
            "a2 (L^2 coefficient, 3)": "fixed by L-cancellation: a2 = n gamma0 / (4 K) = 12 * 8 / 32 = 3, given the one-loop "
                                       "log coefficient and the one-loop mass anomalous dimension gamma0 = 6 C_F = 8",
            "a1 (L coefficient, -8)": "not fixed by the identity alone: it sets the two-loop vacuum-energy beta constant "
                                      "B = (n gamma0/4)(2 - 4c) - 2 K a1 = -96 + 128 = 32; W48's 'expected' 32 is computed "
                                      "from the same a1, so the check confirms only the log cancellation",
        },
        "scheme_dependent": {
            "a0 (constant, 9)": "never enters mu dV/dmu; unconstrained by RG (finite two-loop part, scheme dependent)",
            "c (one-loop constant, 3/2)": "MS-bar convention; it shifts B but not the log cancellation",
            "B (beta constant, 32)": "depends on a1 and c; with a1 = -7 instead of -8 B = " + str(a1_shift["beta_constant_B"])
                                     + ", with c = 1 instead of 3/2 B = " + str(c_shift["beta_constant_B"]),
        },
        "a0_independence_B_values": [str(x["beta_constant_B"]) for x in a0_free],
        "w48_numeric_replay": num,
        "w48_numeric_record": {k: rec[k] for k in sorted(rec)},
        "w48_numeric_replay_matches_record_rel_1e-6": num_ok,
        "w48_refs": ["pillar_m3.py:55-67", "pillar_m3.py:84-115", "results/m3_spark.json rg_invariance_2loop_qcd_check"],
        "passes": bool(passes and num_ok),
    }


# ---------------------------------------------------------------------------
# Comparisons
# ---------------------------------------------------------------------------

DIGIT_KEYS = ("modeled_desert_tuning_digits", "uv_MU_tuning_digits", "uv_species_tuning_digits", "uv_MP_tuning_digits")
DIGIT_NAMES = {"modeled_desert_tuning_digits": "modeled_desert", "uv_MU_tuning_digits": "M_U",
               "uv_species_tuning_digits": "Lambda_sp", "uv_MP_tuning_digits": "M_P"}


def compare_records(mine: dict[str, Any], ref: dict[str, Any], tol: float) -> dict[str, Any]:
    """Compare every numeric field W48 records (top level, totals, rungs by position, audit)."""
    rows: list[dict[str, Any]] = []

    def add(path: str, a: Any, b: Any) -> None:
        if isinstance(b, bool) or isinstance(a, bool):
            rows.append({"path": path, "ok": a == b, "mine": a, "w48": b})
        elif b is None or a is None:
            rows.append({"path": path, "ok": a is None and b is None, "mine": a, "w48": b})
        elif isinstance(b, (int, float)):
            if path.endswith("tuning_digits") or path.endswith("tuning_digits_log10"):
                d = abs(float(a) - float(b))
                rows.append({"path": path, "ok": d <= 1e-6, "abs_diff": d, "mine": a, "w48": b})
            elif isinstance(b, int) and not isinstance(b, bool) and isinstance(a, int):
                rows.append({"path": path, "ok": a == b, "mine": a, "w48": b})
            else:
                d = rel_diff(a, b)
                rows.append({"path": path, "ok": d <= tol, "rel_diff": d, "mine": a, "w48": b})
        elif isinstance(b, str):
            rows.append({"path": path, "ok": a == b, "mine": a, "w48": b})

    for k in ("W", "n_s_uv", "n_Weyl_uv", "n_B_uv", "n_F_uv", "Str_M0_uv", "Str_M2_total_GeV2", "Str_M4_total_GeV4",
              "beta_rho_1loop_GeV4"):
        add(k, mine[k], ref[k])
    for k, v in ref["totals"].items():
        add("totals." + k, mine["totals"][k], v)
    for k in ("M_VL_where_Str_M2_would_vanish_GeV", "M_VL_where_Str_M4_would_vanish_GeV", "actual_unification_M_VL_GeV",
              "missing_bosonic_dof_to_zero_Str_M0", "W_if_bosons_added_to_zero_Str_M0"):
        add("accidental_cancellation_audit." + k, mine["accidental_cancellation_audit"][k],
            ref["accidental_cancellation_audit"][k])
    add("m3_cc_structural_cancellation_found", mine["m3_cc_structural_cancellation_found_w48_rule"],
        ref["m3_cc_structural_cancellation_found"])
    add("cc_obstruction_certified", mine["cc_obstruction_w48_rule"], ref["cc_obstruction_certified"])
    names_ok = [r["name"] for r in mine["rungs"]] == [r["name"] for r in ref["rungs"]]
    rows.append({"path": "rungs.names", "ok": names_ok})
    if names_ok:
        for i, (rm, rr) in enumerate(zip(mine["rungs"], ref["rungs"])):
            for k, v in rr.items():
                if k != "name":
                    add(f"rungs[{i}:{rr['name']}].{k}", rm[k], v)
    bad = [r for r in rows if not r["ok"]]
    rels = [r["rel_diff"] for r in rows if "rel_diff" in r]
    digs = [r["abs_diff"] for r in rows if "abs_diff" in r]
    return {"n_fields": len(rows), "n_mismatch": len(bad), "mismatches": bad[:20],
            "max_rel_diff": max(rels) if rels else 0.0, "max_digit_abs_diff": max(digs) if digs else 0.0,
            "all_within_tolerance": not bad}


def report_lines(report: list[str], needle: str) -> list[int]:
    return [i for i, line in enumerate(report, start=1) if needle in line]


def printed_claims(design: dict[str, Any], report: list[str]) -> dict[str, Any]:
    pin = design["w48_printed_claims_pinned"]
    out: dict[str, Any] = {}
    for arch in ARCHS:
        dg = pin["cc_tuning_digits"][arch]
        out[arch] = {
            "Str_M0_uv": int(pin["Str_M0_uv"][arch]),
            "Str_M2_GeV2": float(pin["Str_M2_GeV2"][arch]),
            "Str_M4_GeV4": float(pin["Str_M4_GeV4"][arch]),
            "digits": {k: float(dg[k]) for k in ("modeled_desert", "M_U", "Lambda_sp", "M_P")},
            "W": int(pin["species_weight_W"][arch]),
        }
    m2n1, m2n2 = "+4.100\\times 10^{25}", "-1.818\\times 10^{25}"
    m4n1, m4n2 = "+3.290\\times 10^{50}", "-1.618\\times 10^{50}"
    out["report_line_refs"] = {
        "Str_M2_C1a_N1": report_lines(report, m2n1), "Str_M2_C1a_N2": report_lines(report, m2n2),
        "Str_M4_C1a_N1": report_lines(report, m4n1), "Str_M4_C1a_N2": report_lines(report, m4n2),
        "modeled_desert_row": report_lines(report, "Modeled desert total"),
        "UV_quartic_M_U_row": report_lines(report, "UV quartic at unification"),
        "UV_quartic_Lambda_sp_row": report_lines(report, "UV quartic at tightened"),
        "UV_quartic_M_P_row": report_lines(report, "UV quartic at reduced Planck"),
        "staircase_text": report_lines(report, "-68 \\to -67 \\to -139"),
    }
    return out


def printed_match(mine: dict[str, Any], pr: dict[str, Any], sup_rel: float) -> dict[str, Any]:
    """Printed (4 significant digits) values: my value must round to the printed digits."""
    s2_round = f"{mine['Str_M2_total_GeV2']:.3e}" == f"{pr['Str_M2_GeV2']:.3e}"
    s4_round = f"{mine['Str_M4_total_GeV4']:.3e}" == f"{pr['Str_M4_GeV4']:.3e}"
    digits = {}
    for key in DIGIT_KEYS:
        name = DIGIT_NAMES[key]
        v = mine["totals"][key]
        digits[name] = {"mine": v, "printed": pr["digits"][name], "abs_diff": abs(v - pr["digits"][name]),
                        "rounds_to_printed": round(v, 2) == pr["digits"][name]}
    return {
        "Str_M0_uv": {"mine": mine["Str_M0_uv"], "printed": pr["Str_M0_uv"], "exact_match": mine["Str_M0_uv"] == pr["Str_M0_uv"]},
        "Str_M2": {"mine": mine["Str_M2_total_GeV2"], "printed": pr["Str_M2_GeV2"],
                   "rel_diff_to_printed": rel_diff(mine["Str_M2_total_GeV2"], pr["Str_M2_GeV2"]),
                   "rounds_to_printed_4_sig": s2_round},
        "Str_M4": {"mine": mine["Str_M4_total_GeV4"], "printed": pr["Str_M4_GeV4"],
                   "rel_diff_to_printed": rel_diff(mine["Str_M4_total_GeV4"], pr["Str_M4_GeV4"]),
                   "rounds_to_printed_4_sig": s4_round},
        "W": {"mine": mine["W"], "printed": pr["W"], "exact_match": mine["W"] == pr["W"]},
        "digits": digits,
        "supertrace_rel_used_against_results_record": sup_rel,
    }


# ---------------------------------------------------------------------------
# Main computation
# ---------------------------------------------------------------------------

def run_all(repo_root: str) -> dict[str, Any]:
    root = Path(repo_root)
    w48 = root.joinpath(*W48_REL)
    w47 = root.joinpath(*W47_REL)
    lane = root.joinpath(*LANE_REL)
    design = json.loads((lane / "design_gate.json").read_text(encoding="utf-8"))
    tol = design["tolerances"]
    sup_rel, dig_abs = float(tol["supertrace_rel"]), float(tol["cc_digits_abs"])
    w47_res = json.loads((w47 / "results.json").read_text(encoding="utf-8"))
    w48_m3 = json.loads((w48 / "results" / "m3_spark.json").read_text(encoding="utf-8"))
    w48_m1 = json.loads((w48 / "results" / "m1_spark.json").read_text(encoding="utf-8"))
    report = (w48 / "report.md").read_text(encoding="utf-8").splitlines()

    info: dict[str, dict[str, Any]] = {}
    for arch in ARCHS:
        rec = w47_res["C1"][arch + "_benchmark"]
        info[arch] = {"W": int(rec["species"]["W"]), "M_VL_GeV": float(rec["unification"]["M_VL_GeV"]),
                      "M_U_GeV": float(rec["unification"]["M_U_GeV"]),
                      "ceiling_100p5_GeV": float(rec["species"]["ceiling_alpha100p5_GeV"]),
                      "w47_weight_formula": "292 + 1 (S) + 1 (axion) + vl_weight + extra_weight (pillar_c1.py:222-223)",
                      "w47_extra_weight": 8 if arch == "C1a_N1" else 2}
    fa_dm = float(w48_m1["axion_misalignment"]["post_inf_fa_xi1_GeV"])
    fa_pinned = float(design["w48_printed_claims_pinned"]["fa_post_inflation_xi1_GeV"])

    child = run_child(w48, W48_M3_DRIVER, {})
    consts = child["constants"]
    mine_consts = {"MZ": MZ, "MP": MP, "TOP": TOP, "HIGGS": HIGGS, "V_EW": V_EW, "LOOP": LOOP,
                   "BASE_WEIGHT": BASE_WEIGHT, "ANCHOR_100P5": ANCHOR_100P5, "RHO_LAMBDA_OBS": RHO_LAMBDA_OBS,
                   "M_W": M_W, "M_B": M_B, "M_TAU": M_TAU, "F_PI": F_PI, "M_PI": M_PI,
                   "SM_EW_SPECTRUM": [list(t) for t in SM_EW_SPECTRUM]}
    anchor_ok = Fr(consts["ANCHOR_100P5"]) == Fr(ANCHOR_100P5)
    transcription_ok = bool(anchor_ok and all(consts[k] == v for k, v in mine_consts.items() if k != "ANCHOR_100P5"))

    variants: dict[str, Any] = {}
    for var in VARIANTS:
        for arch in ARCHS:
            for ls in LAMBDA_S_VALUES:
                g3 = child["g3"][arch + "|" + repr(ls)]
                variants[f"{var}|{arch}|{ls!r}"] = budget(arch, var, ls, info[arch], g3, fa_dm)

    # (1) w48_content vs W48 records
    pr = printed_claims(design, report)
    repro: dict[str, Any] = {}
    a12_i_rows = []
    for arch in ARCHS:
        for ls in LAMBDA_S_VALUES:
            mine = variants[f"w48_content|{arch}|{ls!r}"]
            key = W48_M3_KEYS[(arch, ls)]
            vs_record = compare_records(mine, w48_m3[key], sup_rel)
            vs_child = compare_records(mine, child["m3_replay"][key], 1e-12)
            pm = printed_match(mine, pr[arch], sup_rel)
            rec = w48_m3[key]
            core_ok = bool(
                mine["Str_M0_uv"] == rec["Str_M0_uv"] == pr[arch]["Str_M0_uv"]
                and rel_diff(mine["Str_M2_total_GeV2"], rec["Str_M2_total_GeV2"]) <= sup_rel
                and rel_diff(mine["Str_M4_total_GeV4"], rec["Str_M4_total_GeV4"]) <= sup_rel
                and pm["Str_M2"]["rounds_to_printed_4_sig"] and pm["Str_M4"]["rounds_to_printed_4_sig"]
            )
            a12_i_rows.append(core_ok)
            repro[f"{arch}|{ls!r}"] = {
                "w48_record": "results/m3_spark.json:" + key,
                "vs_results_record": vs_record, "vs_w48_child_replay": vs_child, "vs_report_printed": pm,
                "uv_supertraces_reproduced": core_ok,
                "staircase_Str_M0": mine["staircase_Str_M0"],
            }
    a12_i = not all(a12_i_rows)

    # (2) dof_complete recount, A12(ii) and A7(ii) inputs
    dof: dict[str, Any] = {}
    a12_ii_reasons: list[str] = []
    max_digit_shift = 0.0
    for var in ("dof_complete", "dof_complete_fa_1e12"):
        for arch in ARCHS:
            for ls in LAMBDA_S_VALUES:
                d = variants[f"{var}|{arch}|{ls!r}"]
                base = variants[f"w48_content|{arch}|{ls!r}"]
                shifts = {}
                for key in DIGIT_KEYS:
                    name = DIGIT_NAMES[key]
                    shifts[name] = {
                        "dof_value": d["totals"][key],
                        "shift_vs_printed": d["totals"][key] - pr[arch]["digits"][name],
                        "shift_vs_w48_content": d["totals"][key] - base["totals"][key],
                    }
                uv_lsp_fixed = (d["Str_M0_uv"] / (64.0 * PI * PI)) * (info[arch]["ceiling_100p5_GeV"] ** 4)
                dof[f"{var}|{arch}|{ls!r}"] = {
                    "Str_M0_uv": d["Str_M0_uv"], "Str_M0_uv_w48_printed": pr[arch]["Str_M0_uv"],
                    "Str_M0_uv_differs_from_printed": d["Str_M0_uv"] != pr[arch]["Str_M0_uv"],
                    "Str_M2_total_GeV2": d["Str_M2_total_GeV2"], "Str_M4_total_GeV4": d["Str_M4_total_GeV4"],
                    "Str_M2_rel_change_vs_w48_content": rel_diff(d["Str_M2_total_GeV2"], base["Str_M2_total_GeV2"]),
                    "Str_M4_rel_change_vs_w48_content": rel_diff(d["Str_M4_total_GeV4"], base["Str_M4_total_GeV4"]),
                    "W": d["W"], "W_w48": base["W"], "Lambda_sp_GeV": d["Lambda_sp_GeV"],
                    "Lambda_sp_w48_GeV": base["Lambda_sp_GeV"],
                    "digit_shifts": shifts,
                    "uv_species_tuning_digits_with_w48_Lambda_sp_held": math.log10(abs(uv_lsp_fixed) / RHO_LAMBDA_OBS),
                    "staircase_Str_M0": d["staircase_Str_M0"],
                    "net_modeled_desert_total_GeV4": d["totals"]["net_modeled_desert_total_GeV4"],
                    "net_modeled_desert_radiative_only_GeV4": d["totals"]["net_modeled_desert_radiative_only_GeV4"],
                    "pq_sector": d["pq_sector"],
                }
                if var == "dof_complete":
                    if d["Str_M0_uv"] != pr[arch]["Str_M0_uv"]:
                        a12_ii_reasons.append(f"{arch} lambda_S={ls!r}: UV Str(M^0) = {d['Str_M0_uv']} "
                                              f"(W48 printed {pr[arch]['Str_M0_uv']})")
                    for name, s in shifts.items():
                        max_digit_shift = max(max_digit_shift, abs(s["shift_vs_printed"]))
                        if abs(s["shift_vs_printed"]) > dig_abs:
                            a12_ii_reasons.append(f"{arch} lambda_S={ls!r}: {name} digits shift {s['shift_vs_printed']:.4f}")
    a12_ii = bool(a12_ii_reasons)

    # Species weights per variant (A7(ii))
    species = {}
    for var in VARIANTS:
        for arch in ARCHS:
            d = variants[f"{var}|{arch}|0.04"]
            species[f"{var}|{arch}"] = {
                "n_s": d["n_s_uv"], "n_Weyl": d["n_Weyl_uv"], "W": d["W"],
                "identity": f"W = n_s + 3 n_Weyl + 144 = {d['n_s_uv']} + 3*{d['n_Weyl_uv']} + 144 = {d['W']}",
                "Lambda_sp_GeV": species_ceiling(d["W"]),
                "W_equals_w47": d["W"] == info[arch]["W"],
            }
    a7_ii_input = {
        "pq_complex_scalar_changes_W": any(species[f"dof_complete|{a}"]["W"] != info[a]["W"] for a in ARCHS),
        "W_w48": {a: info[a]["W"] for a in ARCHS},
        "W_dof_complete": {a: species[f"dof_complete|{a}"]["W"] for a in ARCHS},
        "Lambda_sp_w48_GeV": {a: info[a]["ceiling_100p5_GeV"] for a in ARCHS},
        "Lambda_sp_dof_complete_GeV": {a: species[f"dof_complete|{a}"]["Lambda_sp_GeV"] for a in ARCHS},
        "how_w48_counts_pq": (
            "One real scalar dof: W47 pillar_c1.py:222-223 sets W = 292 + 1 (S) + 1 (axion) + vl_weight + extra_weight, "
            "and W48 pillar_m3.py:356-359 asserts n_s + 3 n_Weyl + 144 == W with that single PQ dof. In the rung table "
            "the dof enters only at the 1e12 GeV rung with mass 1e12 GeV (pillar_m3.py:160, 228-236 for C1a_N1 bundled "
            "with Phi_1; 289-298 for C1a_N2), so the massless axion is absent at every rung below 1e12 GeV and the "
            "radial saxion is not counted; the PQ tree jump uses f = 1e12 GeV (pillar_m3.py:162), not the "
            "dark-matter f_a (m1_spark.json post_inf_fa_xi1_GeV)."),
    }

    # (3) two-loop QCD RG identity
    rg = rg_identity_block(w48_m3)

    # (4) F3 inputs (dof_complete, both lambda_S)
    f3: dict[str, Any] = {}
    for arch in ARCHS:
        per = {}
        for ls in LAMBDA_S_VALUES:
            d = variants[f"dof_complete|{arch}|{ls!r}"]
            per[repr(ls)] = {
                "Str_M0_uv": d["Str_M0_uv"],
                "net_modeled_desert_total_GeV4": d["totals"]["net_modeled_desert_total_GeV4"],
                "net_total_over_rho_Lambda": d["totals"]["modeled_desert_total_over_rho_Lambda"],
                "radiative_over_rho_Lambda": d["totals"]["modeled_desert_rad_over_rho_Lambda"],
                "structural_cancellation": d["m3_cc_structural_cancellation_found_f3_rule"],
            }
        f3[arch] = {"per_lambda_S": per,
                    "m3_cc_structural_cancellation_found": any(v["structural_cancellation"] for v in per.values())}
    all_dof = [variants[f"dof_complete|{a}|{ls!r}"] for a in ARCHS for ls in LAMBDA_S_VALUES]
    comp = {
        "Str_M0_nonzero_both": all(d["Str_M0_uv"] != 0 for d in all_dof),
        "modeled_desert_radiative_over_rho_gt_1e40_both": all(
            d["totals"]["modeled_desert_rad_over_rho_Lambda"] > 1.0e40 for d in all_dof),
        "two_loop_qcd_rg_check_passes": rg["passes"],
    }
    finite = all(math.isfinite(float(x)) for d in variants.values()
                 for x in (d["Str_M2_total_GeV2"], d["Str_M4_total_GeV4"], d["totals"]["net_modeled_desert_total_GeV4"],
                           d["totals"]["uv_quartic_MP_GeV4"]))
    recount_completed = bool(finite and len(variants) == len(VARIANTS) * len(ARCHS) * len(LAMBDA_S_VALUES)
                             and transcription_ok)
    f3_inputs = {
        "variant": "dof_complete",
        "arch_flags": {
            "C1a_N1_unbroken_Z3lep": {"m3_cc_structural_cancellation_found": f3["C1a_N1"]["m3_cc_structural_cancellation_found"]},
            "C1a_N2_broken_Z3lep_flavon": {"m3_cc_structural_cancellation_found": f3["C1a_N2"]["m3_cc_structural_cancellation_found"]},
        },
        "cc_obstruction_components": comp,
        "cc_obstruction_certified": bool(all(comp.values()) and not any(
            f3[a]["m3_cc_structural_cancellation_found"] for a in ARCHS)),
        "m3_recount_completed": recount_completed,
        "detail": f3,
    }

    return {
        "probe": "W49-XCOSMO P3a supertrace and vacuum-energy recount (A12; A7(ii) and F3 inputs)",
        "scope": "Modelled-desert vacuum-energy bookkeeping with W48's one- and two-loop formulas; the UV estimate "
                 "Str(M^0) Lambda^4/(64 pi^2) is a hard-cutoff sensitivity measure (Lambda a cutoff scale, not a paper "
                 "regulator and not the running scale k); no claim about full nonperturbative 4D quantum-gravity consistency.",
        "tolerances": {"supertrace_rel": sup_rel, "cc_digits_abs": dig_abs},
        "inputs": {
            "w47_results": {a: {k: v for k, v in info[a].items()} for a in ARCHS},
            "fa_dark_matter_GeV": fa_dm, "fa_dark_matter_matches_design_pin": fa_dm == fa_pinned,
            "fa_reference_GeV": FA_REFERENCE, "lambda_a": LAMBDA_PQ,
            "g3_from_w48_child": child["g3"],
            "w48_constants_transcription_matches_child": transcription_ok,
        },
        "variants": variants,
        "w48_content_reproduction": repro,
        "dof_complete_recount": dof,
        "species_weights": species,
        "a7_ii_input": a7_ii_input,
        "two_loop_qcd_rg_identity": rg,
        "f3_inputs": f3_inputs,
        "printed_claims": pr,
        "triggers": {
            "A12_i": a12_i,
            "A12_ii": a12_ii,
            "A12_fired": bool(a12_i or a12_ii),
            "A12_ii_reasons": a12_ii_reasons,
            "A12_ii_max_abs_digit_shift_vs_printed": max_digit_shift,
            "A12_i_rule": ("UV Str(M^0) exact; Str(M^2), Str(M^4) within supertrace_rel of the W48 results record "
                           "(m3_spark.json, 11 significant digits) and rounding to the report's 4 printed digits"),
        },
        "w48_refs": {
            "rung_table": "pillar_m3.py:166-311", "accumulation": "pillar_m3.py:313-353",
            "species_identity": "pillar_m3.py:355-359", "uv_quartic": "pillar_m3.py:363-366",
            "flags": "pillar_m3.py:394-405", "report_table": "report.md:130-142",
            "pq_scale_comment_vs_code": "pillar_m3.py:159 comment says f_a = 1e11 GeV; line 160 uses 1e12 GeV",
            "qcd_bag_slot": "pillar_m3.py:146 and 179 book -(0.2 GeV)^4 as a 1-loop CW entry",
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
