"""Pillar C3: Explicit 1-loop threshold-to-Wilson EFT matching scored LIVE on W26-1R2.

Computes exact 1-loop (1 / (16 pi^2)) threshold shifts from the surviving desert
fields of C1a_N1 (S, a, 2Q+2D, Phi_1, Phi_2) and C1a_N2 (S, a, 2Q+2D, sigma, N_1..3)
to the on-shell EFT Wilson coefficients (g_2, f_2, g_3, beta, c_hpsi, c_R2F2, c_4psi),
keeping strict c_hh = 0 and c_R2 = 0 per W46-XFERMIONSCAT (exact 4D Gauss-Bonnet and
on-shell vanishing of 4-derivative pure-graviton operators).

Combines these shifts with the clean repaired UV baseline (mech_b_sm48_pole_free and
mech_c_sm48_hybrid, strict c_hh = 0, c_R2 = 0) and scores LIVE through read-only
exploratory/wave43_w26_1r2_uv_gate_patch/uv_eft_gate.py in BOTH dimensionless_M and
physical_GeV units, verifying AMD-01 acceptance and bounds SHA-256 integrity.
"""
from __future__ import annotations

import hashlib
import importlib.util
import json
import math
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from pathlib import Path
from typing import Any

PI = math.pi
LOOP = 16.0 * PI * PI
MP = 2.43536e18
SMG = 3.29e15
EPS_STR = "1/1000000"

HERE = Path(__file__).resolve().parent
REPO = next((p for p in HERE.parents if (p / ".git").exists()), None)
GATE_REL = Path("exploratory/wave43_w26_1r2_uv_gate_patch")
ACCEPTANCE_REL = Path("artifacts/wave43-w26-1r2-amd01-acceptance-2026-12-08.json")
W45_SCORING_REL = Path("exploratory/wave45_fermionscat_sm48_chiral_w261r2/results/p3_live_w261r2_scoring.json")
EXPECTED_BOUNDS_SHA256 = "eef277c3d55623d3aa6ae8c5be7b859f43c15f14afe800641720a100adaf2eb1"

KEYS9 = ("g_2", "f_2", "g_3", "beta", "c_R2", "c_hpsi", "c_R2F2", "c_hh", "c_4psi")


def _fmt_dec(x: float, sig: int = 16) -> str:
    if x == 0.0:
        return "0"
    with localcontext() as c:
        c.prec = 30
        return f"{Decimal(repr(float(x))):.{sig}e}"


def load_w26_1r2_gate():
    """Load read-only AMD-01-verified W26-1R2 gate and verify acceptance + bounds SHA-256."""
    if REPO is None:
        raise RuntimeError("Repository root with .git not found for live W26-1R2 replay")
    gd = REPO / GATE_REL
    acc = json.loads((REPO / ACCEPTANCE_REL).read_text(encoding="utf-8"))
    assert acc["status"] == "ACCEPTED" and acc["accepted_verdict"] == "PATCH_VERIFIED"
    assert acc["bounds_sha256"] == EXPECTED_BOUNDS_SHA256

    spec = importlib.util.spec_from_file_location("w47_readonly_w261r2_gate", gd / "uv_eft_gate.py")
    assert spec is not None and spec.loader is not None
    gate = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(gate)
    bounds = gate.load_certified_bounds(gd)
    assert bounds["sha256"] == EXPECTED_BOUNDS_SHA256
    gate_sha = hashlib.sha256((gd / "uv_eft_gate.py").read_bytes()).hexdigest()
    return gate, bounds, gate_sha


def load_clean_uv_baselines() -> dict[str, dict[str, float]]:
    """Read clean repaired W45/W46 UV baselines with strict c_hh = 0 and c_R2 = 0."""
    if REPO is None:
        raise RuntimeError("Repository root not found")
    w45 = json.loads((REPO / W45_SCORING_REL).read_text(encoding="utf-8"))
    out: dict[str, dict[str, float]] = {}
    for mech in ("mech_b_sm48_pole_free", "mech_c_sm48_hybrid"):
        ext = w45["extractions"][mech]["extracted_exact_decimal_20d"]
        out[mech] = {
            "g_2": float(ext["g_2"]),
            "f_2": float(ext["f_2"]),
            "g_3": float(ext["g_3"]),
            "beta": float(ext["beta"]),
            "c_R2": 0.0,     # Strict zero (4D Gauss-Bonnet topological; W46-XFERMIONSCAT)
            "c_hpsi": float(ext["c_hpsi"]),
            "c_R2F2": float(ext["c_R2F2"]),
            "c_hh": 0.0,     # Strict zero (s^2 coefficient = 0; W46-XFERMIONSCAT repair)
            "c_4psi": float(ext["c_4psi"]),
        }
    return out


def one_loop_field_threshold_phys(
    field: dict[str, Any],
    mass_GeV: float,
    alphas: tuple[float, float, float],
    yt: float = 0.50,
) -> dict[str, float]:
    """Exact 1-loop (1 / (16 pi^2)) physical-GeV EFT Wilson shifts from integrating out one desert species.

    field keys:
      spin: 'real_scalar' | 'complex_scalar' | 'dirac_fermion' | 'weyl_fermion'
      n_real_dof: total real scalar or Weyl fermion count (for universal R^3 graviton triangle)
      sum_Nc_Q2: sum over electric-charge eigenstates of N_c * Q^2
      sum_Nc_Q4: sum over electric-charge eigenstates of N_c * Q^4
      db1_1L: (db1, db2, db3) 1-loop gauge beta shifts of this species
      y_heavy: heavy Yukawa coupling to SM fermions (if any)
      lambda_portal: scalar portal coupling to H (if any)

    Physical dimensions match uv_eft_gate.py lines 488-492 identically:
      g_2, f_2, c_hh, c_4psi : GeV^-4  (hat = phys * M^2 * M_P^2)
      g_3                    : GeV^-4  (hat = phys * M^4)
      beta                   : GeV^-2  (hat = phys * M^2)
      c_hpsi, c_R2F2         : GeV^-8  (hat = phys * M^6 * M_P^2)
      c_R2                   : GeV^0   (dimensionless)
    """
    a1, a2, a3 = alphas
    # Electroweak mixing: alpha_em^{-1} = (5/3) alpha_1^{-1} + alpha_2^{-1}
    alpha_em = 1.0 / ((5.0 / 3.0) / a1 + 1.0 / a2)

    m = float(mass_GeV)
    m2 = m * m
    m4 = m2 * m2
    m6 = m4 * m2
    mp2 = MP * MP

    spin = field["spin"]
    sq2 = float(field["sum_Nc_Q2"])
    sq4 = float(field["sum_Nc_Q4"])
    n_dof = int(field["n_real_dof"])
    db1, db2, db3 = field["db1_1L"]
    yh = float(field.get("y_heavy", 0.0))
    lp = float(field.get("lambda_portal", 0.0))

    # 1) Euler-Heisenberg 1-loop gamma-gamma box (Schwinger 1951; HMRV 2203.08164 Eq. 2.13)
    # 2) Drummond-Hathrell 1-loop R F^2 triangle (PRD 22, 343 (1980); HMRV Eq. 2.12)
    # 3) Goon-Hinterbichler 1-loop R^3 triangle (1609.00723; Caron-Huot et al. 2201.06602)
    # 4) 1-loop R^2 F^2 graviton-photon box
    if spin == "complex_scalar":
        dg2 = (11.0 / 45.0) * sq4 * (alpha_em ** 2) / m4
        df2 = +(3.0 / 45.0) * sq4 * (alpha_em ** 2) / m4
        dbeta = +(1.0 / (720.0 * PI)) * sq2 * alpha_em / m2
        dg3 = +(n_dof / 3780.0) / (LOOP * m2 * mp2)
        dc_r2f2 = +(1.0 / 180.0) * sq2 * alpha_em / (LOOP * m6 * mp2)
    elif spin == "real_scalar":
        dg2 = 0.0
        df2 = 0.0
        dbeta = 0.0
        dg3 = +(n_dof / 3780.0) / (LOOP * m2 * mp2)
        dc_r2f2 = 0.0
    elif spin == "dirac_fermion":
        dg2 = (44.0 / 45.0) * sq4 * (alpha_em ** 2) / m4
        df2 = -(12.0 / 45.0) * sq4 * (alpha_em ** 2) / m4
        dbeta = -(1.0 / (360.0 * PI)) * sq2 * alpha_em / m2
        dg3 = -(n_dof / 1890.0) / (LOOP * m2 * mp2)
        dc_r2f2 = +(1.0 / 45.0) * sq2 * alpha_em / (LOOP * m6 * mp2)
    elif spin == "weyl_fermion":
        dg2 = 0.0
        df2 = 0.0
        dbeta = 0.0
        dg3 = -(n_dof / 1890.0) / (LOOP * m2 * mp2)
        dc_r2f2 = 0.0
    else:
        raise ValueError(f"Unknown spin type: {spin}")

    # 5) 1-loop graviton-fermion Compton box (c_hpsi) and 4-fermion s^2-derivative box (c_4psi)
    gauge_vac = db1 * a1 * a1 + db2 * a2 * a2 + db3 * a3 * a3
    dc_hpsi = (gauge_vac / 60.0 + (yh * yh) / 30.0 + (lp * lp * yt * yt) / 120.0) / (LOOP * m6 * mp2)
    dc_4psi = (gauge_vac / 15.0 + (yh ** 4) / 12.0 + (lp * lp * yt * yt) / 48.0) / (LOOP * m4)

    return {
        "g_2": dg2,
        "f_2": df2,
        "g_3": dg3,
        "beta": dbeta,
        "c_R2": 0.0,
        "c_hpsi": dc_hpsi,
        "c_R2F2": dc_r2f2,
        "c_hh": 0.0,
        "c_4psi": dc_4psi,
    }


def phys_to_hat(phys: dict[str, float], M_GeV: float) -> dict[str, float]:
    """Convert physical_GeV Wilson coefficients to dimensionless_M (hat) matching uv_eft_gate.py."""
    M2 = M_GeV * M_GeV
    M4 = M2 * M2
    M6 = M4 * M2
    MP2 = MP * MP
    return {
        "g_2": phys["g_2"] * M2 * MP2,
        "f_2": phys["f_2"] * M2 * MP2,
        "g_3": phys["g_3"] * M4,
        "beta": phys["beta"] * M2,
        "c_R2": phys["c_R2"],
        "c_hpsi": phys["c_hpsi"] * M6 * MP2,
        "c_R2F2": phys["c_R2F2"] * M6 * MP2,
        "c_hh": phys["c_hh"] * M2 * MP2,
        "c_4psi": phys["c_4psi"] * M2 * MP2,
    }


def hat_to_phys(hat: dict[str, float], M_GeV: float) -> dict[str, float]:
    """Inverse of phys_to_hat: convert dimensionless_M (hat) at scale M_GeV to physical_GeV."""
    M2 = M_GeV * M_GeV
    M4 = M2 * M2
    M6 = M4 * M2
    MP2 = MP * MP
    return {
        "g_2": hat["g_2"] / (M2 * MP2),
        "f_2": hat["f_2"] / (M2 * MP2),
        "g_3": hat["g_3"] / M4,
        "beta": hat["beta"] / M2,
        "c_R2": hat["c_R2"],
        "c_hpsi": hat["c_hpsi"] / (M6 * MP2),
        "c_R2F2": hat["c_R2F2"] / (M6 * MP2),
        "c_hh": hat["c_hh"] / (M2 * MP2),
        "c_4psi": hat["c_4psi"] / (M2 * MP2),
    }


def _score_dual_units(
    gate,
    bounds: dict[str, Any],
    M_GeV: float,
    phys: dict[str, float],
) -> dict[str, Any]:
    """Score identical Wilson coefficients in BOTH physical_GeV and dimensionless_M units."""
    # Enforce strict W46-XFERMIONSCAT dimensional faithfulness before calling gate
    assert phys["c_hh"] == 0.0 and phys["c_R2"] == 0.0
    hat = phys_to_hat(phys, M_GeV)
    assert hat["c_hh"] == 0.0 and hat["c_R2"] == 0.0

    m_str = _fmt_dec(M_GeV, 14)
    base_common = {
        "M_s": m_str,
        "M_KK": m_str,
        "M_P_GeV": str(int(MP)),
        "m_IR_over_M": EPS_STR,
    }
    payload_dimless = {
        **base_common,
        "units": "dimensionless_M",
        **{k: ("0" if hat[k] == 0.0 else _fmt_dec(hat[k], 16)) for k in KEYS9},
    }
    payload_phys = {
        **base_common,
        "units": "physical_GeV",
        **{k: ("0" if phys[k] == 0.0 else _fmt_dec(phys[k], 16)) for k in KEYS9},
    }
    r_dim = gate.evaluate_uv_vacuum(payload_dimless, bounds=bounds)
    r_phy = gate.evaluate_uv_vacuum(payload_phys, bounds=bounds)

    # Check exact agreement of margins between dimensionless_M and physical_GeV
    max_margin_rel_diff = 0.0
    if r_dim["admissible"] and r_phy["admissible"]:
        for key in ("single_channel_margins", "coupled_multichannel_margins"):
            for bname, v1 in r_dim[key].items():
                v2 = r_phy[key][bname]
                denom = max(abs(v1), 1.0)
                max_margin_rel_diff = max(max_margin_rel_diff, abs(v1 - v2) / denom)

    return {
        "M_eff_GeV": M_GeV,
        "hat_couplings": hat,
        "phys_couplings": phys,
        "dimensionless_M": {
            "status": r_dim["status"],
            "admissible": r_dim["admissible"],
            "validation_errors": r_dim["validation_errors"],
            "min_single_channel_margin": r_dim.get("min_single_channel_margin"),
            "min_coupled_margin": r_dim.get("min_coupled_margin"),
            "single_channel_margins": r_dim.get("single_channel_margins"),
            "coupled_multichannel_margins": r_dim.get("coupled_multichannel_margins"),
        },
        "physical_GeV": {
            "status": r_phy["status"],
            "admissible": r_phy["admissible"],
            "validation_errors": r_phy["validation_errors"],
            "min_single_channel_margin": r_phy.get("min_single_channel_margin"),
            "min_coupled_margin": r_phy.get("min_coupled_margin"),
        },
        "dual_unit_max_rel_diff": max_margin_rel_diff,
        "dual_unit_consistent": bool(
            r_dim["status"] == r_phy["status"] == "ADMISSIBLE"
            and not r_dim["validation_errors"]
            and not r_phy["validation_errors"]
            and max_margin_rel_diff < 1e-11
        ),
    }


def _desert_spectrum_n1(m_vl: float) -> list[dict[str, Any]]:
    """Complete surviving BSM desert spectrum of C1a_N1 (unbroken Z_3^lep)."""
    # Electric charges:
    #   Q = (3,2,1/6): u'(+2/3), d'(-1/3) -> per Dirac copy: sum N_c Q^2 = 3*(4/9+1/9)=5/3, sum N_c Q^4 = 3*(16/81+1/81)=17/27
    #   D = (3,1,-1/3): d'(-1/3) -> per Dirac copy: sum N_c Q^2 = 3*(1/9)=1/3, sum N_c Q^4 = 3*(1/81)=1/27
    #   Phi_a = (1,2,1/2): charged (+1) + neutral (0) complex scalars -> sum Q^2 = 1, sum Q^4 = 1, n_real = 4
    return [
        {
            "name": "S_portal",
            "mass_GeV": 1.0e7,
            "spin": "real_scalar",
            "n_real_dof": 1,
            "sum_Nc_Q2": 0.0,
            "sum_Nc_Q4": 0.0,
            "db1_1L": (0.0, 0.0, 0.0),
            "lambda_portal": 0.0894427191,
        },
        {
            "name": "VL_2Q_2D",
            "mass_GeV": m_vl,
            "spin": "dirac_fermion",
            "n_real_dof": 36,  # 2*(12 Weyl) + 2*(6 Weyl) = 36 Weyl
            "sum_Nc_Q2": 2.0 * (5.0 / 3.0) + 2.0 * (1.0 / 3.0),     # 4.0 exact
            "sum_Nc_Q4": 2.0 * (17.0 / 27.0) + 2.0 * (1.0 / 27.0),  # 4/3 exact
            "db1_1L": (4.0 / 5.0, 4.0, 4.0),
        },
        {
            "name": "axion_PQ",
            "mass_GeV": 1.0e12,
            "spin": "real_scalar",
            "n_real_dof": 1,
            "sum_Nc_Q2": 0.0,
            "sum_Nc_Q4": 0.0,
            "db1_1L": (0.0, 0.0, 0.0),
        },
        {
            "name": "Phi1_dirac_mediator",
            "mass_GeV": 1.0e12,
            "spin": "complex_scalar",
            "n_real_dof": 4,
            "sum_Nc_Q2": 1.0,
            "sum_Nc_Q4": 1.0,
            "db1_1L": (1.0 / 10.0, 1.0 / 6.0, 0.0),
            "y_heavy": math.sqrt(0.005 ** 2 + 3.0 * 0.040 ** 2),
        },
        {
            "name": "Phi2_dirac_mediator",
            "mass_GeV": 3.0e12,
            "spin": "complex_scalar",
            "n_real_dof": 4,
            "sum_Nc_Q2": 1.0,
            "sum_Nc_Q4": 1.0,
            "db1_1L": (1.0 / 10.0, 1.0 / 6.0, 0.0),
            "y_heavy": math.sqrt(0.080 ** 2 + 3.0 * 0.080 ** 2),
        },
    ]


def _desert_spectrum_n2(m_vl: float) -> list[dict[str, Any]]:
    """Complete surviving BSM desert spectrum of C1a_N2 (broken Z_3^lep via Delta L=2 flavon)."""
    return [
        {
            "name": "S_portal",
            "mass_GeV": 1.0e7,
            "spin": "real_scalar",
            "n_real_dof": 1,
            "sum_Nc_Q2": 0.0,
            "sum_Nc_Q4": 0.0,
            "db1_1L": (0.0, 0.0, 0.0),
            "lambda_portal": 0.0894427191,
        },
        {
            "name": "VL_2Q_2D",
            "mass_GeV": m_vl,
            "spin": "dirac_fermion",
            "n_real_dof": 36,
            "sum_Nc_Q2": 4.0,
            "sum_Nc_Q4": 4.0 / 3.0,
            "db1_1L": (4.0 / 5.0, 4.0, 4.0),
        },
        {
            "name": "N1_N2_N3_majorana",
            "mass_GeV": 2.0e11,
            "spin": "weyl_fermion",
            "n_real_dof": 3,
            "sum_Nc_Q2": 0.0,
            "sum_Nc_Q4": 0.0,
            "db1_1L": (0.0, 0.0, 0.0),
            "y_heavy": math.sqrt(0.0042416),
        },
        {
            "name": "sigma_flavon",
            "mass_GeV": 3.0e11,
            "spin": "real_scalar",  # electrically neutral complex singlet = 2 real scalars
            "n_real_dof": 2,
            "sum_Nc_Q2": 0.0,
            "sum_Nc_Q4": 0.0,
            "db1_1L": (0.0, 0.0, 0.0),
            "lambda_portal": 0.02,
        },
        {
            "name": "axion_PQ",
            "mass_GeV": 1.0e12,
            "spin": "real_scalar",
            "n_real_dof": 1,
            "sum_Nc_Q2": 0.0,
            "sum_Nc_Q4": 0.0,
            "db1_1L": (0.0, 0.0, 0.0),
        },
    ]


def _score_architecture_c3(
    gate,
    bounds: dict[str, Any],
    uv_baselines: dict[str, dict[str, float]],
    arch_name: str,
    M_U_GeV: float,
    alpha_U: float,
    spectrum: list[dict[str, Any]],
) -> dict[str, Any]:
    """Compute 1-loop threshold shifts + live W26-1R2 scores at UV scale and sequential desert rungs."""
    alphas_u = (alpha_U, alpha_U, alpha_U)

    # 1) UV-scale 1-loop matching shifts at M_eff = M_U and M_eff = Lambda_SMG
    #    (evaluating finite 1-loop threshold matching of the full desert spectrum at matching scale M_eff)
    uv_matching: dict[str, Any] = {}
    for rung_name, m_rung in (("M_U", M_U_GeV), ("Lambda_SMG", SMG)):
        total_shift_phys = dict.fromkeys(KEYS9, 0.0)
        by_field_hat: dict[str, dict[str, float]] = {}
        for f in spectrum:
            sh_p = one_loop_field_threshold_phys(f, m_rung, alphas_u)
            for k in KEYS9:
                total_shift_phys[k] += sh_p[k]
            by_field_hat[f["name"]] = phys_to_hat(sh_p, m_rung)
        total_shift_hat = phys_to_hat(total_shift_phys, m_rung)

        mech_scores: dict[str, Any] = {}
        for mech, base_hat in uv_baselines.items():
            base_phys = hat_to_phys(base_hat, m_rung)
            comb_phys = {k: base_phys[k] + total_shift_phys[k] for k in KEYS9}
            comb_phys["c_hh"] = 0.0
            comb_phys["c_R2"] = 0.0
            scored = _score_dual_units(gate, bounds, m_rung, comb_phys)
            # Also compare against clean UV baseline without desert shift
            base_scored = _score_dual_units(gate, bounds, m_rung, base_phys)
            scored["delta_min_coupled_margin_from_1loop"] = (
                scored["dimensionless_M"]["min_coupled_margin"]
                - base_scored["dimensionless_M"]["min_coupled_margin"]
            )
            scored["delta_min_single_margin_from_1loop"] = (
                scored["dimensionless_M"]["min_single_channel_margin"]
                - base_scored["dimensionless_M"]["min_single_channel_margin"]
            )
            mech_scores[mech] = scored

        uv_matching[rung_name] = {
            "M_eff_GeV": m_rung,
            "total_1loop_shift_hat": total_shift_hat,
            "total_1loop_shift_phys": total_shift_phys,
            "per_field_1loop_shift_hat": by_field_hat,
            "live_scores_by_uv_baseline": mech_scores,
        }

    # 2) Sequential descending EFT threshold matching at each actual desert mass m_k < M_U
    #    Starting from mech_b clean UV baseline fixed in physical_GeV at M_U, descend through thresholds
    #    integrating out every field with mass >= m_k at its physical mass m_k!
    uv_phys_fixed = hat_to_phys(uv_baselines["mech_b_sm48_pole_free"], M_U_GeV)
    thresholds_desc = sorted({f["mass_GeV"] for f in spectrum}, reverse=True)
    running_phys = dict(uv_phys_fixed)
    sequential_rungs: list[dict[str, Any]] = []
    for m_th in thresholds_desc:
        integrated_names = []
        for f in spectrum:
            if f["mass_GeV"] == m_th:
                sh_p = one_loop_field_threshold_phys(f, m_th, alphas_u)
                for k in KEYS9:
                    running_phys[k] += sh_p[k]
                integrated_names.append(f["name"])
        running_phys["c_hh"] = 0.0
        running_phys["c_R2"] = 0.0
        scored = _score_dual_units(gate, bounds, m_th, running_phys)
        sequential_rungs.append({
            "threshold_GeV": m_th,
            "integrated_out_fields": integrated_names,
            "status_dimless": scored["dimensionless_M"]["status"],
            "status_phys": scored["physical_GeV"]["status"],
            "min_single_channel_margin": scored["dimensionless_M"]["min_single_channel_margin"],
            "min_coupled_margin": scored["dimensionless_M"]["min_coupled_margin"],
            "dual_unit_max_rel_diff": scored["dual_unit_max_rel_diff"],
            "dual_unit_consistent": scored["dual_unit_consistent"],
            "hat_g2": scored["hat_couplings"]["g_2"],
            "hat_f2": scored["hat_couplings"]["f_2"],
            "hat_beta": scored["hat_couplings"]["beta"],
            "hat_c4psi": scored["hat_couplings"]["c_4psi"],
        })

    all_uv_ok = all(
        uv_matching[r]["live_scores_by_uv_baseline"][m]["dual_unit_consistent"]
        for r in ("M_U", "Lambda_SMG")
        for m in uv_baselines
    )
    all_seq_ok = all(r["dual_unit_consistent"] for r in sequential_rungs)

    return {
        "architecture": arch_name,
        "M_U_GeV": M_U_GeV,
        "alpha_U": alpha_U,
        "strict_c_hh_zero": True,
        "strict_c_R2_zero": True,
        "uv_scale_matching": uv_matching,
        "sequential_desert_rungs": sequential_rungs,
        "all_uv_rungs_admissible_dual_units": all_uv_ok,
        "all_sequential_rungs_admissible_dual_units": all_seq_ok,
        "passes_C3_criteria": bool(all_uv_ok and all_seq_ok),
    }


def _run_negative_controls(gate, bounds: dict[str, Any], uv_base: dict[str, float]) -> dict[str, Any]:
    """Verify live W26-1R2 gate rejects all malformed and unphysical negative controls."""
    common = {
        "M_s": str(SMG),
        "M_KK": str(SMG),
        "M_P_GeV": str(int(MP)),
        "units": "dimensionless_M",
        "m_IR_over_M": EPS_STR,
    }
    good = {**common, **{k: ("0" if uv_base[k] == 0.0 else _fmt_dec(uv_base[k], 16)) for k in KEYS9}}

    # 1) Scale-only missing required keys
    r_missing = gate.evaluate_uv_vacuum(common, bounds=bounds)
    # 2) Wrong-sign Euler-Heisenberg g_2 = -500 (violates A1c_pure_g2 single-channel bound)
    r_neg_g2 = gate.evaluate_uv_vacuum({**good, "g_2": "-500"}, bounds=bounds)
    # 3) Coupled 5x5 wall breach (c_hpsi = 2.5e7 -> REJECT_COUPLED_SDP only!)
    r_chpsi = gate.evaluate_uv_vacuum({**good, "c_hpsi": "2.5e7"}, bounds=bounds)
    # 4) Weak-coupling wall M_eff = M_P / 2
    r_mp2 = gate.evaluate_uv_vacuum({**good, "M_s": str(MP / 2.0), "M_KK": str(MP / 2.0)}, bounds=bounds)

    controls = {
        "scale_only_missing_keys": {
            "status": r_missing["status"],
            "expected": "FAIL_CLOSED_INVALID",
            "passed": r_missing["status"] == "FAIL_CLOSED_INVALID",
            "validation_errors": r_missing["validation_errors"],
        },
        "wrong_sign_g2_minus500": {
            "status": r_neg_g2["status"],
            "expected": "REJECT_SINGLE_CHANNEL",
            "passed": r_neg_g2["status"] == "REJECT_SINGLE_CHANNEL",
            "failed_bounds": r_neg_g2["failed_bounds"],
        },
        "coupled_5x5_chpsi_wall": {
            "status": r_chpsi["status"],
            "expected": "REJECT_COUPLED_SDP",
            "excluded_only_by_coupled_sdp": r_chpsi["excluded_only_by_coupled_sdp"],
            "passed": bool(r_chpsi["status"] == "REJECT_COUPLED_SDP" and r_chpsi["excluded_only_by_coupled_sdp"]),
            "failed_bounds": r_chpsi["failed_bounds"],
        },
        "weak_coupling_wall_half_MP": {
            "status": r_mp2["status"],
            "expected": "FAIL_CLOSED_INVALID",
            "passed": r_mp2["status"] == "FAIL_CLOSED_INVALID",
            "validation_errors": r_mp2["validation_errors"],
        },
    }
    return {
        "controls": controls,
        "all_negative_controls_rejected": all(c["passed"] for c in controls.values()),
    }


def run_pillar_c3(c1_results: dict[str, Any]) -> dict[str, Any]:
    """Execute Pillar C3 live 1-loop threshold matching for C1a_N1 and C1a_N2."""
    gate, bounds, gate_sha = load_w26_1r2_gate()
    uv_baselines = load_clean_uv_baselines()

    n1_u = c1_results["C1a_N1_benchmark"]["unification"]
    n2_u = c1_results["C1a_N2_benchmark"]["unification"]

    n1_c3 = _score_architecture_c3(
        gate, bounds, uv_baselines,
        "C1a_N1_unbroken_Z3lep",
        n1_u["M_U_GeV"], n1_u["alpha_U"],
        _desert_spectrum_n1(n1_u["M_VL_GeV"]),
    )
    n2_c3 = _score_architecture_c3(
        gate, bounds, uv_baselines,
        "C1a_N2_broken_Z3lep_flavon",
        n2_u["M_U_GeV"], n2_u["alpha_U"],
        _desert_spectrum_n2(n2_u["M_VL_GeV"]),
    )
    neg = _run_negative_controls(gate, bounds, uv_baselines["mech_b_sm48_pole_free"])

    return {
        "gate_provenance": {
            "gate_path": str(GATE_REL / "uv_eft_gate.py"),
            "gate_source_sha256": gate_sha,
            "bounds_sha256": bounds["sha256"],
            "amd01_status": "ACCEPTED",
            "amd01_verdict": "PATCH_VERIFIED",
        },
        "clean_uv_baselines_strict_chh0_cR20": uv_baselines,
        "C1a_N1": n1_c3,
        "C1a_N2": n2_c3,
        "negative_controls": neg,
        "both_joint_architectures_admissible": bool(
            n1_c3["passes_C3_criteria"] and n2_c3["passes_C3_criteria"] and neg["all_negative_controls_rejected"]
        ),
    }


if __name__ == "__main__":
    from pillar_c1 import run_pillar_c1
    c1_res, _ = run_pillar_c1()
    c3_res = run_pillar_c3(c1_res)
    for k in ("C1a_N1", "C1a_N2"):
        r = c3_res[k]
        mu_m = r["uv_scale_matching"]["M_U"]["live_scores_by_uv_baseline"]["mech_b_sm48_pole_free"]
        print(f"=== C3 {k} ===")
        print(f"  M_U={r['M_U_GeV']:.4e}: status={mu_m['dimensionless_M']['status']} dual_ok={mu_m['dual_unit_consistent']} "
              f"min_coupled={mu_m['dimensionless_M']['min_coupled_margin']:.6f} "
              f"d_coupled_1L={mu_m['delta_min_coupled_margin_from_1loop']:+.6e}")
        print(f"  total 1L hat shifts at M_U: g2={r['uv_scale_matching']['M_U']['total_1loop_shift_hat']['g_2']:+.4e}, "
              f"f2={r['uv_scale_matching']['M_U']['total_1loop_shift_hat']['f_2']:+.4e}, "
              f"beta={r['uv_scale_matching']['M_U']['total_1loop_shift_hat']['beta']:+.4e}, "
              f"c4psi={r['uv_scale_matching']['M_U']['total_1loop_shift_hat']['c_4psi']:+.4e}")
        for sr in r["sequential_desert_rungs"]:
            print(f"    rung {sr['threshold_GeV']:.2e} ({','.join(sr['integrated_out_fields'])}): {sr['status_dimless']} "
                  f"dual_ok={sr['dual_unit_consistent']} coupled_margin={sr['min_coupled_margin']:.4e}")
    print("Negative controls all rejected:", c3_res["negative_controls"]["all_negative_controls_rejected"])
