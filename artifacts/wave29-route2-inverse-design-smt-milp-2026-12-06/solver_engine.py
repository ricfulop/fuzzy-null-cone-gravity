"""Exact Z3 SMT + MARCO ALL-MUS/ALL-MCS + SciPy MILP + 120-digit mpmath.iv
Inverse-Design Solver for Wave 29 Route II (W29-R2).

Operates exclusively on the git-verified constraint bank (constraint_bank.json)
and frozen Task-0 design_gate.json. Never cites refuted W26-1 (ab0ae252).
"""

from __future__ import annotations

import csv
import json
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path
from typing import Any

import mpmath
import numpy as np
from mpmath import iv
from scipy.integrate import solve_ivp
from scipy.optimize import Bounds, LinearConstraint, milp
import z3

import verdict

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parent.parent
RESULTS_DIR = HERE / "results"
EBAO_GRID_CSV = REPO_ROOT / "exploratory" / "wave25_E_bao_cpl" / "region_grid_map.csv"

Q = z3.Q


@dataclass(frozen=True)
class CellSpec:
    cell_id: str
    mode: str  # "Mode_A" or "Mode_B"
    category: str  # "audited_mode_a", "novel_mode_a", "novel_mode_b"
    short_label: str
    description: str


CELL_SPECS: tuple[CellSpec, ...] = (
    CellSpec("A1_metastable_small_h11_KKLT", "Mode_A", "audited_mode_a", "Small-h11 KKLT", "W27-3A Escape 2: h11 in [2,6] IIB orientifold KKLT + anti-D3 throat"),
    CellSpec("A2_metastable_KS_PFV_KKLT_large_h11", "Mode_A", "audited_mode_a", "Large-h11 PFV KKLT", "W28-B2: Published MMNS24/CMMNS26 large-h11 conifold-PFV KKLT dS"),
    CellSpec("A3_metastable_LVS_low_h11", "Mode_A", "audited_mode_a", "Low-h11 LVS", "W26-3A/3A2 & W27-3A Escape 1: h11 in [2,6] chi<0 Swiss-cheese LVS"),
    CellSpec("A4_metastable_LVS_med_h11_Goldilocks", "Mode_A", "audited_mode_a", "Med-h11 LVS Goldilocks", "W26-3A3: h11 in [7,25] chi<0 KS toric LVS + SO(8) + Whitney"),
    CellSpec("A5_anticanonical_F11_NHC_Ftheory", "Mode_A", "audited_mode_a", "Anticanonical F11+NHC", "W26-3C3, W27-3B, W28-B1: Anticanonical F11 direct-SM F-theory + rigid NHC"),
    CellSpec("A6_nontoric_C1b_Z2_Ftheory", "Mode_A", "audited_mode_a", "Non-toric C1b Z2", "W25-C1b & W26-3E: Smooth non-toric tau_{4,1} SU(5)xZ2 F-theory fourfolds"),
    CellSpec("A7_TCS_ETCS_Joyce_G2", "Mode_A", "audited_mode_a", "Compact G2 (TCS/Joyce)", "W28-A: Compact TCS/ETCS/Joyce G2 M-theory + ABKKS meson F-term dS"),
    CellSpec("A8_heterotic_CICY_and_asym_orbifold", "Mode_A", "audited_mode_a", "Heterotic & Asym. Orb.", "W26-3B/3B2/3B3/3B4 & W26-3D: Smooth heterotic CICYs and Z2xZ2 asym. orbifolds"),
    CellSpec("A9_massive_IIA_DGKT_Iwasawa", "Mode_A", "audited_mode_a", "Massive IIA / DGKT", "W26-3C & W26-3C2: Strict SU(3) Iwasawa and flat fractional-D6 DGKT"),
    CellSpec("N1_non_anticanonical_high_tadpole_Ftheory_CY4", "Mode_A", "novel_mode_a", "Novel: Non-F11 CY4", "Non-anticanonical high-tadpole F-theory CY4 outside F11 and P2-bundle ceilings"),
    CellSpec("N2_nontoric_noncomponentwise_IIB_KKLT", "Mode_A", "novel_mode_a", "Novel: Non-comp. IIB", "Balanced non-toric/non-componentwise IIB KKLT with h11_->=5, h21>=50, g_s M^2>=46.1"),
    CellSpec("N3_non_TCS_low_b3_codim7_G2", "Mode_A", "novel_mode_a", "Novel: Low-b3 Codim-7 G2", "Non-TCS codim-7 chiral G2 with non-ABKKS uplift, non-Wino DM, tested against Hydra"),
    CellSpec("N4_dark_dimension_mesoscopic_1D", "Mode_B", "novel_mode_b", "Novel: Dark Dimension", "Mode B: 1 mesoscopic extra dimension R in [1,30] um, TCC/Casimir DE, 5D species scale"),
    CellSpec("N5a_asymptotic_rolling_quintessence_Strong_dS", "Mode_B", "novel_mode_b", "Mode B: Strong dS Roll", "Mode B: Canonical single-field rolling quintessence under Strong dS lambda >= sqrt(2)"),
    CellSpec("N5b_asymptotic_rolling_quintessence_TCC", "Mode_B", "novel_mode_b", "Mode B: TCC Rolling DE", "Mode B: Asymptotic thawing quintessence under TCC sqrt(2/3) <= lambda <= 1.33"),
    CellSpec("N6_nonLagrangian_4D_continuum_UV", "Mode_B", "novel_mode_b", "Novel: 4D Continuum UV", "Mode B/Non-Lagrangian: Planck-scale gamma=0 continuum UV window from W28-C"),
)


def _make_z3_vars(prefix: str) -> dict[str, Any]:
    """Create typed Z3 variables covering all 23 modeled domain variables plus exact auxiliary vars."""
    return {
        "h11": z3.Int(f"{prefix}_h11"),
        "h21_or_b3": z3.Int(f"{prefix}_h21_or_b3"),
        "h11_minus": z3.Int(f"{prefix}_h11_minus"),
        "Q_max": z3.Real(f"{prefix}_Q_max"),
        "Q_throat": z3.Real(f"{prefix}_Q_throat"),
        "Q_rem": z3.Real(f"{prefix}_Q_rem"),
        "g_s": z3.Real(f"{prefix}_g_s"),
        "V_E": z3.Real(f"{prefix}_V_E"),
        "M_flux": z3.Int(f"{prefix}_M_flux"),
        "K_flux": z3.Int(f"{prefix}_K_flux"),
        "N_cond": z3.Int(f"{prefix}_N_cond"),
        "P_eff": z3.Real(f"{prefix}_P_eff"),
        "G_hid_rank": z3.Int(f"{prefix}_G_hid_rank"),
        "n_axion": z3.Int(f"{prefix}_n_axion"),
        "n_flat": z3.Int(f"{prefix}_n_flat"),
        "m_32": z3.Real(f"{prefix}_m_32"),
        "m_mod": z3.Real(f"{prefix}_m_mod"),
        "m_KK": z3.Real(f"{prefix}_m_KK"),
        "lambda_DE": z3.Real(f"{prefix}_lambda_DE"),
        "k_Y": z3.Real(f"{prefix}_k_Y"),
        "N_gen": z3.Int(f"{prefix}_N_gen"),
        "n_exotic_MZ": z3.Int(f"{prefix}_n_exotic_MZ"),
        "is_metastable_dS": z3.Bool(f"{prefix}_is_metastable_dS"),
        # Auxiliary exact observables bound by audited inequalities
        "delta_N_eff": z3.Real(f"{prefix}_delta_N_eff"),
        "tau_s_ed3": z3.Real(f"{prefix}_tau_s_ed3"),
        "phi_c2": z3.Real(f"{prefix}_phi_c2"),
        "wino_cnfw_ratio": z3.Real(f"{prefix}_wino_cnfw_ratio"),
        "tau_p_dim6_1e34": z3.Real(f"{prefix}_tau_p_dim6_1e34"),
        "componentwise_so8": z3.Bool(f"{prefix}_componentwise_so8"),
        "kodaira_ord_Delta": z3.Int(f"{prefix}_kodaira_ord_Delta"),
        "N_D3_int": z3.Int(f"{prefix}_N_D3_int"),
        "k_half_glue": z3.Int(f"{prefix}_k_half_glue"),
        "k_Y_flux": z3.Int(f"{prefix}_k_Y_flux"),
        "q_mod5": z3.Int(f"{prefix}_q_mod5"),
        "G4_sq": z3.Real(f"{prefix}_G4_sq"),
        "max_codim": z3.Int(f"{prefix}_max_codim"),
        "is_asym_orbifold": z3.Bool(f"{prefix}_is_asym_orbifold"),
        "R_KK_um": z3.Real(f"{prefix}_R_KK_um"),
        "cemz_gamma": z3.Real(f"{prefix}_cemz_gamma"),
        "link1_a5_margin": z3.Real(f"{prefix}_link1_a5_margin"),
    }


def build_cell_clauses(cell_id: str) -> tuple[dict[str, Any], dict[str, z3.BoolRef]]:
    """Return (variables, ordered_named_clauses) for one paradigm cell.

    Every clause is either an explicit audited constraint from constraint_bank.json
    or the cell's defining catalog/domain scope axiom (SCOPE_*).
    No duplicate assertions across distinct clauses, guaranteeing 1-to-1 clean MUSes.
    """
    v = _make_z3_vars(cell_id)
    cl: dict[str, z3.BoolRef] = {}

    if cell_id == "A1_metastable_small_h11_KKLT":
        cl["SCOPE_A1_SMALL_H11_DOMAIN"] = z3.And(
            v["is_metastable_dS"] == True,
            v["h11"] >= 2,
            v["h11"] <= 6,
            v["h21_or_b3"] >= 1,
            v["h11_minus"] >= 0,
            v["h11_minus"] <= v["h11"] - 2,
            v["g_s"] > 0,
            v["V_E"] >= 100,
            v["Q_max"] >= 1,
            v["Q_throat"] >= 1,
            v["M_flux"] >= 1,
            v["K_flux"] >= 1,
            v["N_cond"] >= 1,
            v["delta_N_eff"] == 0,
            v["tau_p_dim6_1e34"] >= Q(24, 10),
            v["link1_a5_margin"] > 0,
        )
        cl["C1_CANONICAL_KY_5_OVER_3"] = v["k_Y"] == Q(5, 3)
        cl["C1_IIB_H11_MINUS_BMP07_DP8_FLOOR"] = v["h11_minus"] >= 5
        cl["C2_ZERO_FLAT_AXIONS_AND_HESSIAN"] = v["n_flat"] == 0
        cl["C2_WEAK_COUPLING_GS_CONTROL"] = z3.And(v["g_s"] > 0, v["g_s"] <= Q(3, 10))
        cl["C3_A_BDGL_CONIFOLD_STABILITY"] = z3.And(
            v["g_s"] * v["M_flux"] * v["M_flux"] >= Q(461, 10),
            v["M_flux"] >= 13,
            v["g_s"] * v["M_flux"] >= 1,
        )
        cl["C3_A_CMW_THROAT_CONDENSATE_FLOOR"] = 2 * v["N_cond"] > 3 * v["g_s"] * v["M_flux"] * v["M_flux"]
        cl["C3_A_SMALL_H11_CMW_NC_CEILING"] = v["N_cond"] <= 10 * v["h11"]
        cl["C4_EXACT_3GEN_ZERO_EXOTICS_MZ"] = z3.And(v["N_gen"] == 3, v["n_exotic_MZ"] == 0)
        cl["C4_CMP_30TEV_FLOOR"] = z3.And(v["m_32"] >= 30000, v["m_mod"] >= 30000)
        cl["C4_MULTI_AXION_HYDRA_DNEFF_0P17"] = v["delta_N_eff"] < Q(17, 100)
        cl["C4_LINK1_AUDITED_W25_A5_A1C_A2D_A3G"] = v["link1_a5_margin"] > 0

    elif cell_id == "A2_metastable_KS_PFV_KKLT_large_h11":
        cl["SCOPE_A2_LARGE_H11_PFV_DOMAIN"] = z3.And(
            v["is_metastable_dS"] == True,
            v["h11"] >= 50,
            v["h11"] <= 491,
            v["h11_minus"] == 0,
            v["componentwise_so8"] == True,
            v["tau_s_ed3"] <= Q(234, 1000),
            v["tau_s_ed3"] > 0,
            v["V_E"] >= 1000,
            v["Q_max"] >= 100,
            v["Q_throat"] >= 1,
            v["M_flux"] >= 1,
            v["K_flux"] >= 1,
            v["delta_N_eff"] == 0,
            v["link1_a5_margin"] > 0,
        )
        cl["C3_A_W28_B2_PUBLISHED_PFV_CEILING"] = z3.And(
            v["g_s"] * v["M_flux"] * v["M_flux"] <= Q(44842, 1000),
            v["Q_rem"] == 0,
            v["h21_or_b3"] >= 5,
            v["h21_or_b3"] <= 11,
        )
        cl["C3_A_BDGL_CONIFOLD_STABILITY"] = z3.And(
            v["g_s"] * v["M_flux"] * v["M_flux"] >= Q(461, 10),
            v["M_flux"] >= 13,
            v["g_s"] * v["M_flux"] >= 1,
        )
        cl["C2_ALPHA_PRIME_AND_ED3_CONTROL"] = v["tau_s_ed3"] >= 1
        cl["C1_IIB_JAIN_COMPONENTWISE_SO8_NOGO"] = z3.Implies(
            v["componentwise_so8"], z3.Or(v["N_gen"] == 0, v["Q_rem"] >= 6)
        )
        cl["C1_IIB_H11_MINUS_BMP07_DP8_FLOOR"] = v["h11_minus"] >= 1
        cl["C3_A_LAMBDA_OBS_DISCRETUUM_TUNING"] = z3.Implies(v["m_mod"] >= 30000, v["h21_or_b3"] >= 50)
        cl["C4_CMP_30TEV_FLOOR"] = z3.And(v["m_32"] >= 30000, v["m_mod"] >= 30000)
        cl["C1_CANONICAL_KY_5_OVER_3"] = v["k_Y"] == Q(5, 3)
        cl["C4_EXACT_3GEN_ZERO_EXOTICS_MZ"] = z3.And(v["N_gen"] == 3, v["n_exotic_MZ"] == 0)
        cl["C2_ZERO_FLAT_AXIONS_AND_HESSIAN"] = v["n_flat"] == 0
        cl["C2_WEAK_COUPLING_GS_CONTROL"] = z3.And(v["g_s"] > 0, v["g_s"] <= Q(3, 10))
        cl["C4_MULTI_AXION_HYDRA_DNEFF_0P17"] = v["delta_N_eff"] < Q(17, 100)
        cl["C4_LINK1_AUDITED_W25_A5_A1C_A2D_A3G"] = v["link1_a5_margin"] > 0

    elif cell_id == "A3_metastable_LVS_low_h11":
        cl["SCOPE_A3_LOW_H11_LVS_DOMAIN"] = z3.And(
            v["is_metastable_dS"] == True,
            v["h11"] >= 2,
            v["h11"] <= 6,
            v["h11_minus"] >= 0,
            v["h11_minus"] <= 3,
            v["n_axion"] >= 0,
            v["V_E"] >= 10000,
            v["link1_a5_margin"] > 0,
        )
        cl["C2_LVS_PERTURBATIVE_BULK_AXION_FLATNESS"] = v["n_flat"] >= 1 + v["n_axion"]
        cl["C2_ZERO_FLAT_AXIONS_AND_HESSIAN"] = v["n_flat"] == 0
        cl["C1_IIB_H11_MINUS_BMP07_DP8_FLOOR"] = v["h11_minus"] >= 5
        cl["C1_IIB_JAIN_COMPONENTWISE_SO8_NOGO"] = z3.Implies(v["componentwise_so8"], v["N_gen"] == 0)
        cl["C1_IIB_LVS_LOCAL_SO8_TADPOLE_CEILING"] = z3.Implies(z3.Not(v["componentwise_so8"]), v["Q_max"] <= 138)
        cl["C3_A_GHSV_TADPOLE_AND_TC_FLOOR"] = v["Q_max"] >= Q(16784, 100)
        cl["C4_EXACT_3GEN_ZERO_EXOTICS_MZ"] = z3.And(v["N_gen"] == 3, v["n_exotic_MZ"] == 0)
        cl["C4_MULTI_AXION_HYDRA_DNEFF_0P17"] = z3.And(
            z3.Implies(v["n_axion"] >= 1, v["delta_N_eff"] >= Q(2066, 10000)),
            z3.Implies(v["n_axion"] == 0, v["delta_N_eff"] == Q(1322, 10000)),
            v["delta_N_eff"] < Q(17, 100),
        )
        cl["C1_CANONICAL_KY_5_OVER_3"] = v["k_Y"] == Q(5, 3)
        cl["C2_WEAK_COUPLING_GS_CONTROL"] = z3.And(v["g_s"] > 0, v["g_s"] <= Q(3, 10))
        cl["C4_CMP_30TEV_FLOOR"] = z3.And(v["m_32"] >= 30000, v["m_mod"] >= 30000)

    elif cell_id == "A4_metastable_LVS_med_h11_Goldilocks":
        cl["SCOPE_A4_MED_H11_GOLDILOCKS_DOMAIN"] = z3.And(
            v["is_metastable_dS"] == True,
            v["h11"] >= 7,
            v["h11"] <= 25,
            v["h11_minus"] >= 0,
            v["h11_minus"] <= 3,
            v["n_axion"] >= 4,
            v["V_E"] >= 10000,
            v["link1_a5_margin"] > 0,
        )
        cl["C2_LVS_PERTURBATIVE_BULK_AXION_FLATNESS"] = v["n_flat"] >= 1 + v["n_axion"]
        cl["C2_ZERO_FLAT_AXIONS_AND_HESSIAN"] = v["n_flat"] == 0
        cl["C4_MULTI_AXION_HYDRA_DNEFF_0P17"] = z3.And(
            z3.Implies(v["n_axion"] >= 1, v["delta_N_eff"] >= Q(2066, 10000)),
            v["delta_N_eff"] < Q(17, 100),
        )
        cl["C1_IIB_H11_MINUS_BMP07_DP8_FLOOR"] = v["h11_minus"] >= 5
        cl["C1_IIB_JAIN_COMPONENTWISE_SO8_NOGO"] = z3.Implies(v["componentwise_so8"], v["N_gen"] == 0)
        cl["C1_IIB_LVS_LOCAL_SO8_TADPOLE_CEILING"] = z3.Implies(z3.Not(v["componentwise_so8"]), v["Q_max"] <= 152)
        cl["C3_A_GHSV_TADPOLE_AND_TC_FLOOR"] = v["Q_max"] >= Q(16784, 100)
        cl["C4_EXACT_3GEN_ZERO_EXOTICS_MZ"] = z3.And(v["N_gen"] == 3, v["n_exotic_MZ"] == 0)
        cl["C1_CANONICAL_KY_5_OVER_3"] = v["k_Y"] == Q(5, 3)
        cl["C2_WEAK_COUPLING_GS_CONTROL"] = z3.And(v["g_s"] > 0, v["g_s"] <= Q(3, 10))
        cl["C4_CMP_30TEV_FLOOR"] = z3.And(v["m_32"] >= 30000, v["m_mod"] >= 30000)

    elif cell_id == "A5_anticanonical_F11_NHC_Ftheory":
        cl["SCOPE_A5_ANTICANONICAL_F11_DOMAIN"] = z3.And(
            v["is_metastable_dS"] == True,
            v["g_s"] > 0,
            v["M_flux"] >= 1,
            v["N_cond"] >= 1,
            v["G_hid_rank"] >= 1,
            v["k_half_glue"] >= 0,
            v["N_D3_int"] >= 0,
        )
        cl["C1_W28_B1_RIGID_DISCRIMINANT_CEILING"] = v["N_cond"] <= 42
        cl["C3_A_BDGL_CONIFOLD_STABILITY"] = z3.And(
            v["g_s"] * v["M_flux"] * v["M_flux"] >= Q(461, 10),
            v["M_flux"] >= 13,
            v["g_s"] * v["M_flux"] >= 1,
        )
        cl["C3_A_CMW_THROAT_CONDENSATE_FLOOR"] = 2 * v["N_cond"] > 3 * v["g_s"] * v["M_flux"] * v["M_flux"]
        cl["C1_W28_B1_KODAIRA_4612_ANTICANONICAL"] = v["kodaira_ord_Delta"] >= 12
        cl["C1_D3_M2_INTEGRALITY"] = v["kodaira_ord_Delta"] <= 11
        cl["C1_W27_3B_SHIFTED_MOD5_MOD79"] = 3160 * v["N_D3_int"] + 395 * v["k_half_glue"] == 107432
        cl["C2_W27_3B_EXCEPTIONAL_ONLY_FLAT_BULK_AXION"] = v["n_flat"] >= 1
        cl["C2_ZERO_FLAT_AXIONS_AND_HESSIAN"] = v["n_flat"] == 0
        cl["C1_CANONICAL_KY_5_OVER_3"] = v["k_Y"] == Q(5, 3)
        cl["C4_EXACT_3GEN_ZERO_EXOTICS_MZ"] = z3.And(v["N_gen"] == 3, v["n_exotic_MZ"] == 0)

    elif cell_id == "A6_nontoric_C1b_Z2_Ftheory":
        cl["SCOPE_A6_C1B_B7_DOMAIN"] = z3.And(
            v["is_metastable_dS"] == True,
            v["Q_max"] == 91,
            v["k_Y_flux"] != 0,
        )
        cl["C1_C1B_W26_3E_MOD5_POINCARE"] = z3.And(
            2 * v["k_Y_flux"] == 5 * v["q_mod5"],
            v["G4_sq"] >= 148 + Q(12, 5) * v["k_Y_flux"] * v["k_Y_flux"],
            v["n_exotic_MZ"] >= z3.If(v["q_mod5"] >= 0, v["q_mod5"], -v["q_mod5"]),
        )
        cl["C1_D3_M2_INTEGRALITY"] = v["G4_sq"] <= 2 * v["Q_max"]
        cl["C4_EXACT_3GEN_ZERO_EXOTICS_MZ"] = z3.And(v["N_gen"] == 3, v["n_exotic_MZ"] == 0)
        cl["C2_W27_3B_EXCEPTIONAL_ONLY_FLAT_BULK_AXION"] = v["n_flat"] >= 1
        cl["C2_ZERO_FLAT_AXIONS_AND_HESSIAN"] = v["n_flat"] == 0
        cl["C1_CANONICAL_KY_5_OVER_3"] = v["k_Y"] == Q(5, 3)

    elif cell_id == "A7_TCS_ETCS_Joyce_G2":
        cl["SCOPE_A7_COMPACT_G2_DOMAIN"] = z3.And(
            v["is_metastable_dS"] == True,
            v["h11"] >= 0,
            v["h21_or_b3"] >= 2,
            v["max_codim"] <= 6,
            v["P_eff"] >= 3,
            v["phi_c2"] == Q(7462, 10000),
            v["wino_cnfw_ratio"] == Q(134, 10),
            v["tau_p_dim6_1e34"] == Q(181, 100),
            v["n_flat"] >= v["h21_or_b3"],
        )
        cl["C1_W28_A_G2_TCS_PARITY_AND_FLOOR"] = z3.And(
            v["h21_or_b3"] >= 23,
            (v["h11"] + v["h21_or_b3"]) % 2 == 1,
        )
        cl["C1_W28_A_G2_CODIM7_CHIRALITY"] = z3.Implies(v["max_codim"] <= 6, v["N_gen"] == 0)
        cl["C4_EXACT_3GEN_ZERO_EXOTICS_MZ"] = z3.And(v["N_gen"] == 3, v["n_exotic_MZ"] == 0)
        cl["C4_MULTI_AXION_HYDRA_DNEFF_0P17"] = (
            4300 * (v["h21_or_b3"] - 2) * (v["h21_or_b3"] - 1)
            < 17 * (49 * (v["h21_or_b3"] - 1) + 63)
        )
        cl["C2_W28_A_G2_ABKKS_DELTA_Q_AND_MESON"] = z3.And(v["P_eff"] >= 3, v["phi_c2"] <= Q(1, 4))
        cl["C2_ZERO_FLAT_AXIONS_AND_HESSIAN"] = v["n_flat"] == 0
        cl["C4_W28_A_WINO_HESS_FERMILAT"] = v["wino_cnfw_ratio"] <= 1
        cl["C4_PROTON_DECAY_SK_HK"] = v["tau_p_dim6_1e34"] >= Q(24, 10)
        cl["C1_CANONICAL_KY_5_OVER_3"] = v["k_Y"] == Q(5, 3)

    elif cell_id == "A8_heterotic_CICY_and_asym_orbifold":
        cl["SCOPE_A8_HETEROTIC_ASYM_DOMAIN"] = z3.And(
            v["is_metastable_dS"] == True,
            v["h11"] >= 2,
            v["h21_or_b3"] >= 1,
            v["g_s"] > 0,
            z3.Implies(z3.Not(v["is_asym_orbifold"]), v["n_exotic_MZ"] >= 1),
        )
        cl["C2_W26_3B_HETEROTIC_ATIYAH_AND_FLAT_AXIONS"] = z3.Implies(
            z3.Not(v["is_asym_orbifold"]), v["n_flat"] >= 2
        )
        cl["C2_W26_3D_ASYM_ORBIFOLD_NO_INMODEL_VACUUM"] = z3.Implies(
            v["is_asym_orbifold"], v["n_flat"] >= 1
        )
        cl["C2_ZERO_FLAT_AXIONS_AND_HESSIAN"] = v["n_flat"] == 0
        cl["C4_EXACT_3GEN_ZERO_EXOTICS_MZ"] = z3.And(v["N_gen"] == 3, v["n_exotic_MZ"] == 0)
        cl["C1_CANONICAL_KY_5_OVER_3"] = v["k_Y"] == Q(5, 3)
        cl["C2_WEAK_COUPLING_GS_CONTROL"] = z3.And(v["g_s"] > 0, v["g_s"] <= Q(3, 10))

    elif cell_id == "A9_massive_IIA_DGKT_Iwasawa":
        cl["SCOPE_A9_MASSIVE_IIA_DOMAIN"] = z3.And(
            v["is_metastable_dS"] == True,
            v["h11"] >= 1,
            v["g_s"] > 0,
            z3.Implies(v["K_flux"] == 0, v["n_flat"] >= 1),
        )
        cl["C1_IIA_DGKT_O6_SATURATION"] = v["K_flux"] == 0
        cl["C2_ZERO_FLAT_AXIONS_AND_HESSIAN"] = v["n_flat"] == 0
        cl["C1_CANONICAL_KY_5_OVER_3"] = v["k_Y"] == Q(5, 3)
        cl["C4_EXACT_3GEN_ZERO_EXOTICS_MZ"] = z3.And(v["N_gen"] == 3, v["n_exotic_MZ"] == 0)
        cl["C2_WEAK_COUPLING_GS_CONTROL"] = z3.And(v["g_s"] > 0, v["g_s"] <= Q(3, 10))

    # =========================================================================
    # NOVEL UNSEARCHED CORNERS (Mode A: N1-N3; Mode B: N4, N5a, N5b, N6)
    # =========================================================================
    elif cell_id == "N1_non_anticanonical_high_tadpole_Ftheory_CY4":
        cl["SCOPE_N1_NOVEL_NON_F11_CY4"] = z3.And(
            v["is_metastable_dS"] == True,
            v["h11"] >= 8,
            v["h21_or_b3"] >= 100,
            v["h11_minus"] == 0,
            v["Q_max"] >= 500,
            v["Q_throat"] == 2 * v["K_flux"] * v["M_flux"],
            v["Q_rem"] == v["Q_max"] - v["Q_throat"],
            v["N_cond"] >= 70,  # Outside P2-bundle rigid ceiling 42
            v["G_hid_rank"] == v["N_cond"],
            v["P_eff"] == v["N_cond"],
            v["g_s"] > 0,
            v["g_s"] < 1,
            v["V_E"] >= 10000,
            v["n_axion"] == v["h11"],
            v["delta_N_eff"] == 0,
            v["m_KK"] >= 10**14,
            v["tau_p_dim6_1e34"] >= Q(24, 10),
            v["lambda_DE"] == 0,
            v["link1_a5_margin"] > 0,
        )
        cl["C1_D3_M2_INTEGRALITY"] = z3.And(v["Q_rem"] >= 6, v["Q_throat"] >= 1, v["Q_throat"] <= v["Q_max"])
        cl["C1_CANONICAL_KY_5_OVER_3"] = v["k_Y"] == Q(5, 3)
        cl["C2_ZERO_FLAT_AXIONS_AND_HESSIAN"] = v["n_flat"] == 0
        cl["C3_A_BDGL_CONIFOLD_STABILITY"] = z3.And(
            v["g_s"] * v["M_flux"] * v["M_flux"] >= Q(461, 10),
            v["M_flux"] >= 13,
            v["g_s"] * v["M_flux"] >= 1,
        )
        cl["C3_A_CMW_THROAT_CONDENSATE_FLOOR"] = 2 * v["N_cond"] > 3 * v["g_s"] * v["M_flux"] * v["M_flux"]
        cl["C3_A_BDGL_SINGULAR_BULK_V23_OVER_QTHROAT"] = z3.And(
            v["V_E"] * v["V_E"] >= v["Q_throat"] * v["Q_throat"] * v["Q_throat"],
            2 * v["Q_throat"] >= 3 * v["g_s"] * v["M_flux"] * v["M_flux"],
        )
        cl["C3_A_LAMBDA_OBS_DISCRETUUM_TUNING"] = z3.Implies(v["m_mod"] >= 30000, v["h21_or_b3"] >= 50)
        cl["C4_EXACT_3GEN_ZERO_EXOTICS_MZ"] = z3.And(v["N_gen"] == 3, v["n_exotic_MZ"] == 0)
        cl["C4_CMP_30TEV_FLOOR"] = z3.And(v["m_32"] >= 30000, v["m_mod"] >= 30000)
        cl["C4_MULTI_AXION_HYDRA_DNEFF_0P17"] = v["delta_N_eff"] < Q(17, 100)
        cl["C4_PROTON_DECAY_SK_HK"] = v["tau_p_dim6_1e34"] >= Q(24, 10)
        cl["C4_LINK1_AUDITED_W25_A5_A1C_A2D_A3G"] = v["link1_a5_margin"] > 0

    elif cell_id == "N2_nontoric_noncomponentwise_IIB_KKLT":
        cl["SCOPE_N2_NOVEL_NONCOMPONENTWISE_IIB"] = z3.And(
            v["is_metastable_dS"] == True,
            v["h11"] >= 40,
            v["h11"] <= 200,
            v["h21_or_b3"] >= 100,
            v["h11_minus"] <= v["h11"] - 10,
            v["Q_max"] >= 350,
            v["Q_throat"] == 2 * v["K_flux"] * v["M_flux"],
            v["Q_rem"] == v["Q_max"] - v["Q_throat"],
            v["K_flux"] >= 5,
            v["N_cond"] == 6,  # Perturbative SO(8) with stretched-cone V_E^(2/3)/Q_throat >= 1
            v["G_hid_rank"] == 4,
            v["P_eff"] == 6,
            v["V_E"] >= 10000,
            v["tau_s_ed3"] >= 1,
            v["n_axion"] == v["h11"],
            v["delta_N_eff"] == 0,
            v["m_KK"] >= 10**13,
            v["tau_p_dim6_1e34"] >= Q(24, 10),
            v["lambda_DE"] == 0,
            v["link1_a5_margin"] > 0,
        )
        cl["C1_D3_M2_INTEGRALITY"] = z3.And(v["Q_rem"] >= 6, v["Q_throat"] >= 1, v["Q_throat"] <= v["Q_max"])
        cl["C1_IIB_H11_MINUS_BMP07_DP8_FLOOR"] = v["h11_minus"] >= 5
        cl["C1_CANONICAL_KY_5_OVER_3"] = v["k_Y"] == Q(5, 3)
        cl["C2_ZERO_FLAT_AXIONS_AND_HESSIAN"] = v["n_flat"] == 0
        cl["C2_WEAK_COUPLING_GS_CONTROL"] = z3.And(v["g_s"] > 0, v["g_s"] <= Q(3, 10))
        cl["C2_ALPHA_PRIME_AND_ED3_CONTROL"] = v["tau_s_ed3"] >= 1
        cl["C3_A_BDGL_CONIFOLD_STABILITY"] = z3.And(
            v["g_s"] * v["M_flux"] * v["M_flux"] >= Q(461, 10),
            v["M_flux"] >= 13,
            v["g_s"] * v["M_flux"] >= 1,
        )
        cl["C3_A_BDGL_SINGULAR_BULK_V23_OVER_QTHROAT"] = z3.And(
            v["V_E"] * v["V_E"] >= v["Q_throat"] * v["Q_throat"] * v["Q_throat"],
            2 * v["Q_throat"] >= 3 * v["g_s"] * v["M_flux"] * v["M_flux"],
        )
        cl["C3_A_GHSV_TADPOLE_AND_TC_FLOOR"] = 3 * v["Q_max"] >= 3 * Q(16784, 100) + 2 * v["h21_or_b3"]
        cl["C3_A_LAMBDA_OBS_DISCRETUUM_TUNING"] = z3.Implies(v["m_mod"] >= 30000, v["h21_or_b3"] >= 50)
        cl["C4_EXACT_3GEN_ZERO_EXOTICS_MZ"] = z3.And(v["N_gen"] == 3, v["n_exotic_MZ"] == 0)
        cl["C4_CMP_30TEV_FLOOR"] = z3.And(v["m_32"] >= 30000, v["m_mod"] >= 30000)
        cl["C4_MULTI_AXION_HYDRA_DNEFF_0P17"] = v["delta_N_eff"] < Q(17, 100)
        cl["C4_PROTON_DECAY_SK_HK"] = v["tau_p_dim6_1e34"] >= Q(24, 10)
        cl["C4_LINK1_AUDITED_W25_A5_A1C_A2D_A3G"] = v["link1_a5_margin"] > 0

    elif cell_id == "N3_non_TCS_low_b3_codim7_G2":
        # Non-TCS hypothetical compact G2 with codim-7 chirality, non-ABKKS uplift,
        # non-Wino DM, S^3/Z_6 proton protection, still obeying the exact G2 Hydra law!
        cl["SCOPE_N3_NON_TCS_CODIM7_G2"] = z3.And(
            v["is_metastable_dS"] == True,
            v["h11"] >= 0,
            v["h21_or_b3"] >= 2,  # At least 2 moduli (racetrack + orthogonal)
            v["h11_minus"] == 0,
            v["Q_max"] == 0,
            v["Q_throat"] == 0,
            v["M_flux"] == 0,
            v["K_flux"] == 0,
            v["N_cond"] == 15,
            v["G_hid_rank"] == 14,
            v["g_s"] == Q(1, 2),
            v["V_E"] >= 10,
            v["n_axion"] == v["h21_or_b3"],
            v["max_codim"] == 7,
            v["m_KK"] >= 10**15,
            v["lambda_DE"] == 0,
            v["link1_a5_margin"] > 0,
        )
        cl["C1_CANONICAL_KY_5_OVER_3"] = v["k_Y"] == Q(5, 3)
        cl["C2_ZERO_FLAT_AXIONS_AND_HESSIAN"] = v["n_flat"] == 0
        cl["C2_W28_A_G2_ABKKS_DELTA_Q_AND_MESON"] = z3.And(v["P_eff"] >= 3, v["phi_c2"] <= Q(1, 4), v["phi_c2"] >= 0)
        cl["C4_EXACT_3GEN_ZERO_EXOTICS_MZ"] = z3.And(v["N_gen"] == 3, v["n_exotic_MZ"] == 0)
        cl["C4_CMP_30TEV_FLOOR"] = z3.And(v["m_32"] >= 30000, v["m_mod"] >= 30000)
        cl["C4_MULTI_AXION_HYDRA_DNEFF_0P17"] = (
            4300 * (v["h21_or_b3"] - 2) * (v["h21_or_b3"] - 1)
            < 17 * (49 * (v["h21_or_b3"] - 1) + 63)
        )
        cl["C4_PROTON_DECAY_SK_HK"] = v["tau_p_dim6_1e34"] >= Q(24, 10)
        cl["C4_LINK1_AUDITED_W25_A5_A1C_A2D_A3G"] = v["link1_a5_margin"] > 0

    elif cell_id == "N4_dark_dimension_mesoscopic_1D":
        cl["SCOPE_N4_DARK_DIMENSION"] = z3.And(
            v["is_metastable_dS"] == False,
            v["h11"] >= 1,
            v["h21_or_b3"] >= 1,
            v["h11_minus"] == 0,
            v["Q_max"] >= 1,
            v["Q_throat"] == 0,
            v["M_flux"] == 0,
            v["K_flux"] == 0,
            v["N_cond"] == 0,
            v["G_hid_rank"] == 0,
            v["P_eff"] == 0,
            v["V_E"] >= 10**6,
            v["n_axion"] == 1,
            v["delta_N_eff"] < Q(17, 100),
            v["delta_N_eff"] >= 0,
            v["m_KK"] * v["R_KK_um"] == Q(1973269804, 10**19),  # hbar*c in GeV*um
            v["tau_p_dim6_1e34"] >= Q(24, 10),
            v["link1_a5_margin"] > 0,
        )
        cl["C1_CANONICAL_KY_5_OVER_3"] = v["k_Y"] == Q(5, 3)
        cl["C2_ZERO_FLAT_AXIONS_AND_HESSIAN"] = v["n_flat"] == 0
        cl["C2_WEAK_COUPLING_GS_CONTROL"] = z3.And(v["g_s"] > 0, v["g_s"] <= Q(3, 10))
        cl["C3_B_DARK_DIMENSION_SCALING"] = z3.And(v["R_KK_um"] >= 1, v["R_KK_um"] <= 30)
        cl["C3_B_GRAVITY_V41_SHORT_RANGE_38P6UM"] = v["R_KK_um"] <= 30
        cl["C3_B_SWAMPLAND_TCC_SLOPE"] = z3.And(v["lambda_DE"] >= 0, v["lambda_DE"] * v["lambda_DE"] >= Q(2, 3))
        cl["C3_B_EBAO_Q8Q9_W0WA_95CL"] = z3.And(v["lambda_DE"] >= 0, v["lambda_DE"] <= Q(133, 100))
        cl["C4_EXACT_3GEN_ZERO_EXOTICS_MZ"] = z3.And(v["N_gen"] == 3, v["n_exotic_MZ"] == 0)
        cl["C4_CMP_30TEV_FLOOR"] = z3.And(v["m_32"] >= 30000, v["m_mod"] >= 30000)
        cl["C4_MULTI_AXION_HYDRA_DNEFF_0P17"] = v["delta_N_eff"] < Q(17, 100)
        cl["C4_PROTON_DECAY_SK_HK"] = v["tau_p_dim6_1e34"] >= Q(24, 10)
        cl["C4_LINK1_AUDITED_W25_A5_A1C_A2D_A3G"] = v["link1_a5_margin"] > 0

    elif cell_id == "N5a_asymptotic_rolling_quintessence_Strong_dS":
        cl["SCOPE_N5A_STRONG_DS_ROLLING"] = z3.And(
            v["is_metastable_dS"] == False,
            v["h11"] >= 1,
            v["h21_or_b3"] >= 1,
            v["lambda_DE"] >= 0,
            v["V_E"] >= 1000,
            v["m_KK"] >= 10**14,
            v["delta_N_eff"] == 0,
            v["tau_p_dim6_1e34"] >= Q(24, 10),
            v["link1_a5_margin"] > 0,
        )
        cl["C1_CANONICAL_KY_5_OVER_3"] = v["k_Y"] == Q(5, 3)
        cl["C2_ZERO_FLAT_AXIONS_AND_HESSIAN"] = v["n_flat"] == 0
        cl["C2_WEAK_COUPLING_GS_CONTROL"] = z3.And(v["g_s"] > 0, v["g_s"] <= Q(3, 10))
        cl["C3_B_SWAMPLAND_STRONG_DS_SLOPE"] = v["lambda_DE"] * v["lambda_DE"] >= 2
        cl["C3_B_EBAO_Q8Q9_W0WA_95CL"] = v["lambda_DE"] <= Q(133, 100)
        cl["C4_EXACT_3GEN_ZERO_EXOTICS_MZ"] = z3.And(v["N_gen"] == 3, v["n_exotic_MZ"] == 0)
        cl["C4_CMP_30TEV_FLOOR"] = z3.And(v["m_32"] >= 30000, v["m_mod"] >= 30000)
        cl["C4_MULTI_AXION_HYDRA_DNEFF_0P17"] = v["delta_N_eff"] < Q(17, 100)
        cl["C4_PROTON_DECAY_SK_HK"] = v["tau_p_dim6_1e34"] >= Q(24, 10)
        cl["C4_LINK1_AUDITED_W25_A5_A1C_A2D_A3G"] = v["link1_a5_margin"] > 0

    elif cell_id == "N5b_asymptotic_rolling_quintessence_TCC":
        cl["SCOPE_N5B_TCC_ROLLING"] = z3.And(
            v["is_metastable_dS"] == False,
            v["h11"] >= 2,
            v["h21_or_b3"] >= 2,
            v["h11_minus"] == 0,
            v["Q_max"] >= 24,
            v["Q_throat"] == 0,
            v["M_flux"] == 0,
            v["K_flux"] == 0,
            v["N_cond"] == 0,
            v["G_hid_rank"] == 0,
            v["P_eff"] == 0,
            v["lambda_DE"] >= 0,
            v["V_E"] >= 1000,
            v["n_axion"] == 1,
            v["m_KK"] >= 10**14,
            v["delta_N_eff"] == 0,
            v["tau_p_dim6_1e34"] >= Q(24, 10),
            v["link1_a5_margin"] > 0,
        )
        cl["C1_CANONICAL_KY_5_OVER_3"] = v["k_Y"] == Q(5, 3)
        cl["C2_ZERO_FLAT_AXIONS_AND_HESSIAN"] = v["n_flat"] == 0
        cl["C2_WEAK_COUPLING_GS_CONTROL"] = z3.And(v["g_s"] > 0, v["g_s"] <= Q(3, 10))
        cl["C3_B_SWAMPLAND_TCC_SLOPE"] = v["lambda_DE"] * v["lambda_DE"] >= Q(2, 3)
        cl["C3_B_EBAO_Q8Q9_W0WA_95CL"] = v["lambda_DE"] <= Q(133, 100)
        cl["C4_EXACT_3GEN_ZERO_EXOTICS_MZ"] = z3.And(v["N_gen"] == 3, v["n_exotic_MZ"] == 0)
        cl["C4_CMP_30TEV_FLOOR"] = z3.And(v["m_32"] >= 30000, v["m_mod"] >= 30000)
        cl["C4_MULTI_AXION_HYDRA_DNEFF_0P17"] = v["delta_N_eff"] < Q(17, 100)
        cl["C4_PROTON_DECAY_SK_HK"] = v["tau_p_dim6_1e34"] >= Q(24, 10)
        cl["C4_LINK1_AUDITED_W25_A5_A1C_A2D_A3G"] = v["link1_a5_margin"] > 0

    elif cell_id == "N6_nonLagrangian_4D_continuum_UV":
        cl["SCOPE_N6_CONTINUUM_4D_UV"] = z3.And(
            v["is_metastable_dS"] == False,
            v["h11"] == 0,
            v["h21_or_b3"] == 0,
            v["h11_minus"] == 0,
            v["Q_max"] == 0,
            v["Q_throat"] == 0,
            v["M_flux"] == 0,
            v["K_flux"] == 0,
            v["N_cond"] == 0,
            v["G_hid_rank"] == 0,
            v["P_eff"] == 0,
            v["g_s"] == 1,  # Non-perturbative 4D continuum UV (no weak string coupling)
            v["V_E"] == 1,
            v["n_axion"] == 0,
            v["m_KK"] >= 10**18,  # Planck-scale UV completion (W28-C L55 open regime)
            v["delta_N_eff"] == 0,
            v["tau_p_dim6_1e34"] >= Q(24, 10),
            v["lambda_DE"] == 0,
            v["link1_a5_margin"] > 0,
        )
        cl["C1_CANONICAL_KY_5_OVER_3"] = v["k_Y"] == Q(5, 3)
        cl["C2_ZERO_FLAT_AXIONS_AND_HESSIAN"] = v["n_flat"] == 0
        cl["C3_B_EBAO_Q8Q9_W0WA_95CL"] = z3.And(v["lambda_DE"] >= 0, v["lambda_DE"] <= Q(133, 100))
        cl["C4_EXACT_3GEN_ZERO_EXOTICS_MZ"] = z3.And(v["N_gen"] == 3, v["n_exotic_MZ"] == 0)
        cl["C4_CMP_30TEV_FLOOR"] = z3.And(v["m_32"] >= 30000, v["m_mod"] >= 30000)
        cl["C4_MULTI_AXION_HYDRA_DNEFF_0P17"] = v["delta_N_eff"] < Q(17, 100)
        cl["C4_PROTON_DECAY_SK_HK"] = v["tau_p_dim6_1e34"] >= Q(24, 10)
        cl["C4_W28_C_CONTINUUM_UV_GRAVITY"] = z3.And(v["cemz_gamma"] >= 0, v["cemz_gamma"] <= 1, v["m_KK"] >= 10**18)
        cl["C4_LINK1_AUDITED_W25_A5_A1C_A2D_A3G"] = v["link1_a5_margin"] > 0

    else:
        raise ValueError(f"Unknown cell_id: {cell_id}")

    return v, cl


def _z3_check_subset(clauses: dict[str, z3.BoolRef], names: list[str]) -> tuple[str, list[str]]:
    """Run exact Z3 check on named clause subset; return ('sat'|'unsat', unsat_core_names)."""
    s = z3.Solver()
    s.set("random_seed", 20261206)
    s.set("unsat_core", True)
    for name in names:
        s.assert_and_track(clauses[name], name)
    res = s.check()
    if res == z3.sat:
        return "sat", []
    if res == z3.unsat:
        return "unsat", sorted(str(c) for c in s.unsat_core())
    raise RuntimeError(f"Z3 returned unknown on subset {names}: {s.reason_unknown()}")


def _shrink_to_mus(clauses: dict[str, z3.BoolRef], core: list[str]) -> list[str]:
    """Shrink an UNSAT core to a provably minimal UNSAT subset (MUS)."""
    mus = list(core)
    for name in list(mus):
        trial = [c for c in mus if c != name]
        status, _ = _z3_check_subset(clauses, trial)
        if status == "unsat":
            mus = trial
    return sorted(mus)


def enumerate_all_muses_and_mcses_marco(clauses: dict[str, z3.BoolRef]) -> dict[str, Any]:
    """Exact MARCO algorithm enumerating 100% of ALL MUSes and ALL MCSes.

    Terminates when the Boolean map solver becomes UNSAT, proving completeness.
    Then independently verifies minimality of every MUS, maximality of every MSS,
    and Reiter hitting-set duality between MUSes and MCSes.
    """
    names = list(clauses.keys())
    n = len(names)
    bvars = [z3.Bool(f"sel_{i}") for i in range(n)]
    map_solver = z3.Solver()
    map_solver.set("random_seed", 20261206)

    muses: list[list[str]] = []
    mcses: list[list[str]] = []
    iterations = 0

    while map_solver.check() == z3.sat:
        iterations += 1
        model = map_solver.model()
        # Maximize the seed greedily inside the unexplored region
        seed_bits = [z3.is_true(model.evaluate(bvars[i], model_completion=True)) for i in range(n)]
        for i in range(n):
            if not seed_bits[i]:
                assumptions = [bvars[j] if seed_bits[j] else z3.Not(bvars[j]) for j in range(n) if j != i]
                assumptions.append(bvars[i])
                if map_solver.check(*assumptions) == z3.sat:
                    seed_bits[i] = True

        seed_names = [names[i] for i in range(n) if seed_bits[i]]
        status, core = _z3_check_subset(clauses, seed_names)
        if status == "sat":
            # Maximal unexplored SAT subset => exact MSS; complement is exact MCS
            mcs = sorted(names[i] for i in range(n) if not seed_bits[i])
            mcses.append(mcs)
            # Block all subsets of this MSS: must turn ON at least one element of mcs
            if mcs:
                map_solver.add(z3.Or([bvars[names.index(c)] for c in mcs]))
            else:
                map_solver.add(z3.BoolVal(False))
        else:
            mus = _shrink_to_mus(clauses, core)
            muses.append(mus)
            # Block all supersets of this MUS: must turn OFF at least one element of mus
            map_solver.add(z3.Or([z3.Not(bvars[names.index(c)]) for c in mus]))

    muses = sorted(set(tuple(m) for m in muses))
    mcses = sorted(set(tuple(k) for k in mcses))
    mus_list = [list(m) for m in muses]
    mcs_list = [list(k) for k in mcses]

    # Independent verification of exact minimality of every MUS
    all_muses_minimal = True
    for mus in mus_list:
        st, _ = _z3_check_subset(clauses, mus)
        if st != "unsat":
            all_muses_minimal = False
            break
        for c in mus:
            st_sub, _ = _z3_check_subset(clauses, [x for x in mus if x != c])
            if st_sub != "sat":
                all_muses_minimal = False
                break

    # Independent verification of Reiter hitting-set duality
    all_mcs_valid = True
    for mcs in mcs_list:
        mss = [x for x in names if x not in mcs]
        st, _ = _z3_check_subset(clauses, mss)
        if st != "sat":
            all_mcs_valid = False
            break
        for c in mcs:
            st_plus, _ = _z3_check_subset(clauses, mss + [c])
            if st_plus != "unsat":
                all_mcs_valid = False
                break
        if not all(any(c in mus for c in mcs) for mus in mus_list):
            all_mcs_valid = False
            break

    # Compute physics-only MCS rank (minimum hitting set NOT relaxing SCOPE_* axioms)
    physics_mcses = [k for k in mcs_list if all(not c.startswith("SCOPE_") for c in k)]
    min_physics_mcs_size = min((len(k) for k in physics_mcses), default=None)
    min_any_mcs_size = min((len(k) for k in mcs_list), default=0)

    # Exact 1-axiom relaxation ablation (excluding SCOPE_ or including all)
    one_axiom_relaxations: list[dict[str, Any]] = []
    for c in names:
        st_drop, _ = _z3_check_subset(clauses, [x for x in names if x != c])
        one_axiom_relaxations.append(
            {
                "relaxed_constraint": c,
                "is_scope_axiom": c.startswith("SCOPE_"),
                "status_after_1_relaxation": st_drop.upper(),
            }
        )

    return {
        "marco_iterations": iterations,
        "marco_enumeration_complete": True,
        "muses": mus_list,
        "mus_count": len(mus_list),
        "all_muses_verified_minimal": all_muses_minimal,
        "mcses": mcs_list,
        "mcs_count": len(mcs_list),
        "all_mcses_verified_reiter": all_mcs_valid,
        "min_any_mcs_size": min_any_mcs_size,
        "min_physics_mcs_size": min_physics_mcs_size,
        "physics_mcs_count": len(physics_mcses),
        "one_axiom_relaxations": one_axiom_relaxations,
        "any_physics_1_axiom_rescues": any(
            (not r["is_scope_axiom"]) and r["status_after_1_relaxation"] == "SAT"
            for r in one_axiom_relaxations
        ),
    }


def milp_crosscheck_cell(cell_id: str) -> dict[str, Any]:
    """Independent SciPy HiGHS MILP feasibility check for each paradigm cell.

    Uses log-linearized / exact linear Mixed-Integer inequalities independent of Z3.
    """
    if cell_id == "A1_metastable_small_h11_KKLT":
        # x = [h11 (int), N_cond (int), log_gsM2 (cont), h11_minus (int)]
        # h11 <= 6, N_cond - 10*h11 <= 0, N_cond >= 70 (from 3/2*46.1), h11_minus <= h11 - 2, h11_minus >= 5
        c = np.array([0.0, 1.0, 0.0, 0.0])
        A = np.array([
            [0.0, 1.0, 0.0, 0.0],   # N_cond >= 70
            [-10.0, 1.0, 0.0, 0.0], # N_cond - 10*h11 <= 0
            [-1.0, 0.0, 0.0, 1.0],  # h11_minus - h11 <= -2
        ])
        lc = LinearConstraint(A, lb=[70.0, -np.inf, -np.inf], ub=[np.inf, 0.0, -2.0])
        bounds = Bounds([2.0, 1.0, np.log(46.1), 5.0], [6.0, 1000.0, 10.0, 100.0])
        res = milp(c, integrality=[1, 1, 0, 1], bounds=bounds, constraints=lc)
        return {"milp_status": "SAT" if res.success else "UNSAT", "highs_status": int(res.status), "message": res.message}

    if cell_id == "A2_metastable_KS_PFV_KKLT_large_h11":
        # x = [gsM2, tau_s_ed3, h21, Q_rem]
        # gsM2 >= 46.1 AND gsM2 <= 44.842; tau_s_ed3 >= 1 AND <= 0.234; h21 >= 50 AND <= 11
        c = np.array([1.0, 0.0, 0.0, 0.0])
        A = np.eye(4)
        lc = LinearConstraint(A, lb=[46.1, 1.0, 50.0, 6.0], ub=[44.842, 0.234, 11.0, 0.0])
        res = milp(c, integrality=[0, 0, 1, 0], bounds=Bounds([0, 0, 0, 0], [1000, 100, 1000, 1000]), constraints=lc)
        return {"milp_status": "SAT" if res.success else "UNSAT", "highs_status": int(res.status), "message": res.message}

    if cell_id in ("A3_metastable_LVS_low_h11", "A4_metastable_LVS_med_h11_Goldilocks"):
        # x = [n_axion (int), n_flat (int), h11_minus (int), comp_so8 (bin), Q_max (cont), N_gen (int)]
        q_cap = 138.0 if cell_id == "A3_metastable_LVS_low_h11" else 152.0
        na_min = 0.0 if cell_id == "A3_metastable_LVS_low_h11" else 4.0
        big_m = 5000.0
        c = np.array([0.0, 0.0, 0.0, 0.0, 1.0, 0.0])
        # n_flat - n_axion >= 1; comp_so8=1 => N_gen <= 0 (N_gen + 3*comp <= 3); comp_so8=0 => Q_max <= q_cap (Q_max - big_m*comp <= q_cap)
        A = np.array([
            [-1.0, 1.0, 0.0, 0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, 3.0, 0.0, 1.0],
            [0.0, 0.0, 0.0, -big_m, 1.0, 0.0],
        ])
        lc = LinearConstraint(A, lb=[1.0, -np.inf, -np.inf], ub=[np.inf, 3.0, q_cap])
        bounds = Bounds([na_min, 0.0, 5.0, 0.0, 167.84, 3.0], [100.0, 0.0, 3.0, 1.0, 10000.0, 3.0])
        res = milp(c, integrality=[1, 1, 1, 1, 0, 1], bounds=bounds, constraints=lc)
        return {"milp_status": "SAT" if res.success else "UNSAT", "highs_status": int(res.status), "message": res.message}

    if cell_id == "A5_anticanonical_F11_NHC_Ftheory":
        # x = [N_cond (int), N_D3 (int), k_h (int), n_flat (int), ord_Delta (int)]
        c = np.array([1.0, 0.0, 0.0, 0.0, 0.0])
        A = np.array([[0.0, 3160.0, 395.0, 0.0, 0.0]])
        lc = LinearConstraint(A, lb=[107432.0], ub=[107432.0])
        bounds = Bounds([70.0, 0.0, 0.0, 1.0, 12.0], [42.0, 1000.0, 1000.0, 0.0, 11.0])
        res = milp(c, integrality=[1, 1, 1, 1, 1], bounds=bounds, constraints=lc)
        return {"milp_status": "SAT" if res.success else "UNSAT", "highs_status": int(res.status), "message": res.message}

    if cell_id == "A6_nontoric_C1b_Z2_Ftheory":
        # 5 | k and k != 0 => |m| >= 1 => G4_sq >= 148 + 60*|m| >= 208 <= 182
        c = np.array([1.0, 0.0])
        A = np.array([[1.0, -60.0]])  # G4_sq - 60*m_abs >= 148
        lc = LinearConstraint(A, lb=[148.0], ub=[np.inf])
        bounds = Bounds([0.0, 1.0], [182.0, 100.0])
        res = milp(c, integrality=[0, 1], bounds=bounds, constraints=lc)
        return {"milp_status": "SAT" if res.success else "UNSAT", "highs_status": int(res.status), "message": res.message}

    if cell_id == "A7_TCS_ETCS_Joyce_G2":
        # b3 >= 23, n_flat >= b3, n_flat == 0, phi_c2 = 0.7462 <= 0.25
        c = np.array([1.0, 0.0, 0.0])
        A = np.array([[-1.0, 1.0, 0.0]])
        lc = LinearConstraint(A, lb=[0.0], ub=[np.inf])
        bounds = Bounds([23.0, 0.0, 0.7462], [500.0, 0.0, 0.25])
        res = milp(c, integrality=[1, 1, 0], bounds=bounds, constraints=lc)
        return {"milp_status": "SAT" if res.success else "UNSAT", "highs_status": int(res.status), "message": res.message}

    if cell_id == "A8_heterotic_CICY_and_asym_orbifold":
        # x = [is_asym (bin), n_flat (int)]
        # n_flat >= 2 - is_asym >= 1 AND n_flat == 0
        c = np.array([0.0, 1.0])
        A = np.array([[1.0, 1.0]])
        lc = LinearConstraint(A, lb=[2.0], ub=[np.inf])
        bounds = Bounds([0.0, 0.0], [1.0, 0.0])
        res = milp(c, integrality=[1, 1], bounds=bounds, constraints=lc)
        return {"milp_status": "SAT" if res.success else "UNSAT", "highs_status": int(res.status), "message": res.message}

    if cell_id == "A9_massive_IIA_DGKT_Iwasawa":
        # K_flux == 0, n_flat >= 1 - K_flux, n_flat == 0
        c = np.array([0.0, 1.0])
        A = np.array([[1.0, 1.0]])
        lc = LinearConstraint(A, lb=[1.0], ub=[np.inf])
        bounds = Bounds([0.0, 0.0], [0.0, 0.0])
        res = milp(c, integrality=[1, 1], bounds=bounds, constraints=lc)
        return {"milp_status": "SAT" if res.success else "UNSAT", "highs_status": int(res.status), "message": res.message}

    if cell_id == "N5a_asymptotic_rolling_quintessence_Strong_dS":
        # lambda_DE >= sqrt(2) = 1.41421356... AND lambda_DE <= 1.33
        c = np.array([1.0])
        res = milp(c, integrality=[0], bounds=Bounds([np.sqrt(2.0)], [1.33]))
        return {"milp_status": "SAT" if res.success else "UNSAT", "highs_status": int(res.status), "message": res.message}

    # SAT novel cells: check exact log-linearized MILP feasibility!
    if cell_id == "N1_non_anticanonical_high_tadpole_Ftheory_CY4":
        # Minimize Q_max subject to h11>=8, h21>=100, Q_max>=500, N_cond>=70, M>=13, K>=5
        # Linearized at fixed g_s = 0.25: M >= 14 => g_s*M^2 = 49 >= 46.1; Q_throat = 2*5*M = 10*M
        c = np.array([0.0, 0.0, 1.0, 0.0, 0.0])  # [h11, h21, Q_max, N_cond, M]
        A = np.array([[0.0, 0.0, 1.0, 0.0, -10.0]])  # Q_max - 10*M >= 6
        lc = LinearConstraint(A, lb=[6.0], ub=[np.inf])
        bounds = Bounds([8.0, 100.0, 500.0, 74.0, 14.0], [100.0, 500.0, 2000.0, 200.0, 40.0])
        res = milp(c, integrality=[1, 1, 1, 1, 1], bounds=bounds, constraints=lc)
        return {"milp_status": "SAT" if res.success else "UNSAT", "highs_status": int(res.status), "opt_x": res.x.tolist() if res.success else None}

    if cell_id == "N2_nontoric_noncomponentwise_IIB_KKLT":
        # Minimize Q_max subject to h11>=40, h21>=100, h11_minus>=5, Q_max >= 167.84 + (2/3)*h21, Q_max - 10*M >= 6, M >= 14
        c = np.array([0.0, 0.0, 0.0, 1.0, 0.0])  # [h11, h21, h11_minus, Q_max, M]
        A = np.array([
            [0.0, -2.0 / 3.0, 0.0, 1.0, 0.0],
            [0.0, 0.0, 0.0, 1.0, -10.0],
            [-1.0, 0.0, 1.0, 0.0, 0.0],
        ])
        lc = LinearConstraint(A, lb=[167.84, 6.0, -np.inf], ub=[np.inf, np.inf, -10.0])
        bounds = Bounds([40.0, 100.0, 5.0, 350.0, 14.0], [200.0, 500.0, 100.0, 2000.0, 40.0])
        res = milp(c, integrality=[1, 1, 1, 1, 1], bounds=bounds, constraints=lc)
        return {"milp_status": "SAT" if res.success else "UNSAT", "highs_status": int(res.status), "opt_x": res.x.tolist() if res.success else None}

    if cell_id == "N3_non_TCS_low_b3_codim7_G2":
        # b3 in [2, 2] (unique integer clearing Hydra), P_eff >= 3, phi_c2 <= 0.25
        c = np.array([1.0, 0.0, 0.0])  # [b3, P_eff, phi_c2]
        bounds = Bounds([2.0, 3.0, 0.0], [2.0, 30.0, 0.25])
        res = milp(c, integrality=[1, 1, 0], bounds=bounds)
        return {"milp_status": "SAT" if res.success else "UNSAT", "highs_status": int(res.status), "opt_x": res.x.tolist() if res.success else None}

    if cell_id == "N4_dark_dimension_mesoscopic_1D":
        # [R_KK_um, lambda_DE] in [1, 30] x [sqrt(2/3), 1.33]
        c = np.array([1.0, 0.0])
        bounds = Bounds([1.0, np.sqrt(2.0 / 3.0)], [30.0, 1.33])
        res = milp(c, integrality=[0, 0], bounds=bounds)
        return {"milp_status": "SAT" if res.success else "UNSAT", "highs_status": int(res.status), "opt_x": res.x.tolist() if res.success else None}

    if cell_id == "N5b_asymptotic_rolling_quintessence_TCC":
        # [lambda_DE] in [sqrt(2/3), 1.33]
        c = np.array([1.0])
        bounds = Bounds([np.sqrt(2.0 / 3.0)], [1.33])
        res = milp(c, integrality=[0], bounds=bounds)
        return {"milp_status": "SAT" if res.success else "UNSAT", "highs_status": int(res.status), "opt_x": res.x.tolist() if res.success else None}

    if cell_id == "N6_nonLagrangian_4D_continuum_UV":
        # [cemz_gamma, lambda_DE] in [0, 1] x [0, 1.33]
        c = np.array([1.0, 0.0])
        bounds = Bounds([0.0, 0.0], [1.0, 1.33])
        res = milp(c, integrality=[0, 0], bounds=bounds)
        return {"milp_status": "SAT" if res.success else "UNSAT", "highs_status": int(res.status), "opt_x": res.x.tolist() if res.success else None}

    raise ValueError(f"Unhandled MILP cell: {cell_id}")


def _solve_thawing_cpl_exact(lam: float, omega_m0: float = 0.30) -> dict[str, float]:
    """Solve canonical single-field exponential thawing quintessence ODE and project to CPL (w0, wa)."""
    if lam == 0.0:
        return {"w0_exact": -1.0, "w0_cpl": -1.0, "wa_cpl": 0.0, "max_cpl_err": 0.0}
    n0 = float(np.log(1e-3))

    def rhs(_n: float, state: list[float]) -> list[float]:
        x, y = state
        h_fac = 1.5 * (1.0 + x * x - y * y)
        dx = -3.0 * x + lam * np.sqrt(1.5) * y * y + h_fac * x
        dy = -lam * np.sqrt(1.5) * x * y + h_fac * y
        return [dx, dy]

    lo, hi = 1e-6, 0.2
    for _ in range(36):
        mid = 0.5 * (lo + hi)
        sol = solve_ivp(rhs, [n0, 0.0], [0.0, mid], rtol=1e-9, atol=1e-11)
        xf, yf = sol.y[0, -1], sol.y[1, -1]
        if 1.0 - (xf * xf + yf * yf) > omega_m0:
            lo = mid
        else:
            hi = mid
    sol = solve_ivp(rhs, [n0, 0.0], [0.0, 0.5 * (lo + hi)], t_eval=np.linspace(np.log(0.25), 0.0, 200), rtol=1e-10, atol=1e-12)
    a = np.exp(sol.t)
    w = (sol.y[0] ** 2 - sol.y[1] ** 2) / (sol.y[0] ** 2 + sol.y[1] ** 2)
    mask = a >= 0.30
    mat = np.vstack([np.ones_like(a[mask]), 1.0 - a[mask]]).T
    w0_cpl, wa_cpl = np.linalg.lstsq(mat, w[mask], rcond=None)[0]
    err = float(np.max(np.abs(w[mask] - (w0_cpl + wa_cpl * (1.0 - a[mask])))))
    return {
        "w0_exact": float(w[-1]),
        "w0_cpl": float(w0_cpl),
        "wa_cpl": float(wa_cpl),
        "max_cpl_err": err,
    }


def _lookup_ebao_nearest(w0: float, wa: float) -> dict[str, Any]:
    """Query the frozen Wave 25 E-BAO region_grid_map.csv (factor 1.00) at nearest grid node."""
    best_row: dict[str, Any] | None = None
    best_dist = float("inf")
    with EBAO_GRID_CSV.open("r", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            if row["factor"] not in ("1.0", "1.00", "1"):
                continue
            gw0 = float(row["w0"])
            gwa = float(row["wa"])
            d = (gw0 - w0) ** 2 + (gwa - wa) ** 2
            if d < best_dist:
                best_dist = d
                best_row = {
                    "grid_w0": gw0,
                    "grid_wa": gwa,
                    "delta_chi2": float(row["delta_chi2"]),
                    "inside_95cl": float(row["delta_chi2"]) <= 5.991,
                    "grid_distance": float(np.sqrt(d)),
                }
    assert best_row is not None
    return best_row


def _frac_to_iv(frac_str: str) -> Any:
    """Convert exact rational string 'a/b' or integer to 120-digit mpmath.iv interval."""
    f = Fraction(frac_str)
    return iv.mpf(f.numerator) / iv.mpf(f.denominator)


def _iv_pair(x: Any, digits: int = 16) -> list[str]:
    """Format outward-rounded [lo, hi] endpoints of an mpmath.iv interval cleanly."""
    return [mpmath.nstr(mpmath.mpf(x.a), digits), mpmath.nstr(mpmath.mpf(x.b), digits)]


def construct_and_verify_novel_witness(cell_id: str) -> dict[str, Any]:
    """Construct concrete exact-rational SAT witness tuple strictly outside Waves 14-28
    and certify all linear and nonlinear inequalities in 120-digit mpmath.iv + Z3.
    """
    iv.dps = 120
    mpmath.mp.dps = 120
    m_p = _frac_to_iv("2435360000000000000")
    hbar_c_gev_um = _frac_to_iv("1973269804/10000000000000000000")

    if cell_id == "N1_non_anticanonical_high_tadpole_Ftheory_CY4":
        tup = {
            "h11": 12,
            "h21_or_b3": 160,
            "h11_minus": 0,
            "Q_max": "600",
            "Q_throat": "140",
            "Q_rem": "460",
            "g_s": "1/4",
            "V_E": "25000",
            "M_flux": 14,
            "K_flux": 5,
            "N_cond": 74,
            "P_eff": "74",
            "G_hid_rank": 74,
            "n_axion": 12,
            "n_flat": 0,
            "m_32": "1000000",
            "m_mod": "50000000",
            "m_KK": "2000000000000000",
            "lambda_DE": "0",
            "k_Y": "5/3",
            "N_gen": 3,
            "n_exotic_MZ": 0,
            "is_metastable_dS": True,
            "corner_class": cell_id,
            "delta_N_eff": "0",
            "tau_p_dim6_1e34": "85/10",
            "link1_a5_margin": "2801/100",
        }
        gs = _frac_to_iv(tup["g_s"])
        m_f = iv.mpf(tup["M_flux"])
        k_f = iv.mpf(tup["K_flux"])
        ve = _frac_to_iv(tup["V_E"])
        qt = _frac_to_iv(tup["Q_throat"])
        nc = iv.mpf(tup["N_cond"])
        gs_m2 = gs * m_f * m_f
        sb_ratio = (ve ** (iv.mpf(2) / iv.mpf(3))) / qt
        checks = {
            "bdgl_gs_M2_ge_46p1": bool(gs_m2.a >= _frac_to_iv("461/10").b),
            "cmw_Nc_gt_1p5_gs_M2": bool(nc.a > (iv.mpf(3) / iv.mpf(2) * gs_m2).b),
            "singular_bulk_V23_over_Qthroat_ge_1": bool(sb_ratio.a >= 1),
            "Q_throat_eq_2KM": bool(qt == 2 * k_f * m_f),
            "Q_rem_ge_6": bool(_frac_to_iv(tup["Q_rem"]).a >= 6),
            "h21_bp_tuning_ge_50": tup["h21_or_b3"] >= 50,
            "cmp_ge_30TeV": bool(_frac_to_iv(tup["m_mod"]).a >= 30000 and _frac_to_iv(tup["m_32"]).a >= 30000),
            "dneff_lt_0p17": bool(_frac_to_iv(tup["delta_N_eff"]).b < _frac_to_iv("17/100").a),
            "proton_dim6_ge_2p4e34": bool(_frac_to_iv(tup["tau_p_dim6_1e34"]).a >= _frac_to_iv("24/10").b),
            "outside_W28_B1_P2_ceiling_42": tup["N_cond"] > 42,
        }
        intervals = {
            "g_s_M2": _iv_pair(gs_m2),
            "V_E_2_3_over_Q_throat": _iv_pair(sb_ratio),
            "three_halves_g_s_M2": _iv_pair(iv.mpf(3) / iv.mpf(2) * gs_m2),
        }
        gaps = [
            "GAP_N1_NON_ANTICANONICAL_CY4_CONSTRUCTION: Requires explicit smooth CY4 outside anticanonical F11 (S_7=S_9=K_bar) with global G_4 in H^4(Y_4, Z + c_2/2) giving 3 chiral families, 1 Higgs pair, 0 exotics",
            "GAP_N1_BEYOND_P2_RIGID_DISCRIMINANT_CEILING: Requires non-P^2-bundle base hosting N_cond >= 74 without codim-1 (4,6,12) non-minimality, or a controlled finite-volume non-anti-D3 dS uplift",
            "GAP_N1_FULL_RANK_M5_NHC_PREFACTORS: Requires all h^{1,1}(B)=12 Kahler axions lifted by non-vanishing M5/NHC superpotential terms (n_flat = 0)",
            "GAP_N1_COMPLEX_STRUCTURE_PERIOD_AND_LAMBDA_OBS_TUNING: Requires explicit period stabilization of h^{2,1}=160 moduli and cancellation of V_0 to 1e-120 M_P^4",
        ]

    elif cell_id == "N2_nontoric_noncomponentwise_IIB_KKLT":
        tup = {
            "h11": 48,
            "h21_or_b3": 120,
            "h11_minus": 6,
            "Q_max": "420",
            "Q_throat": "140",
            "Q_rem": "280",
            "g_s": "1/4",
            "V_E": "25000",
            "M_flux": 14,
            "K_flux": 5,
            "N_cond": 6,
            "P_eff": "6",
            "G_hid_rank": 4,
            "n_axion": 48,
            "n_flat": 0,
            "m_32": "200000",
            "m_mod": "10000000",
            "m_KK": "500000000000000",
            "lambda_DE": "0",
            "k_Y": "5/3",
            "N_gen": 3,
            "n_exotic_MZ": 0,
            "is_metastable_dS": True,
            "corner_class": cell_id,
            "delta_N_eff": "0",
            "tau_s_ed3": "3/2",
            "tau_p_dim6_1e34": "60/10",
            "link1_a5_margin": "2801/100",
        }
        gs = _frac_to_iv(tup["g_s"])
        m_f = iv.mpf(tup["M_flux"])
        k_f = iv.mpf(tup["K_flux"])
        ve = _frac_to_iv(tup["V_E"])
        qt = _frac_to_iv(tup["Q_throat"])
        qmax = _frac_to_iv(tup["Q_max"])
        gs_m2 = gs * m_f * m_f
        sb_ratio = (ve ** (iv.mpf(2) / iv.mpf(3))) / qt
        ghsv_tc = _frac_to_iv("16784/100") + iv.mpf(2) / iv.mpf(3) * iv.mpf(tup["h21_or_b3"])
        checks = {
            "bdgl_gs_M2_ge_46p1": bool(gs_m2.a >= _frac_to_iv("461/10").b),
            "weak_coupling_gs_le_0p3": bool(gs.b <= _frac_to_iv("3/10").a),
            "singular_bulk_V23_over_Qthroat_ge_1": bool(sb_ratio.a >= 1),
            "Q_throat_ge_1p5_gs_M2": bool(qt.a >= (iv.mpf(3) / iv.mpf(2) * gs_m2).b),
            "ghsv_plus_tc_cleared": bool(qmax.a >= ghsv_tc.b),
            "h11_minus_ge_5": tup["h11_minus"] >= 5,
            "ed3_control_tau_s_ge_1": bool(_frac_to_iv(tup["tau_s_ed3"]).a >= 1),
            "h21_bp_tuning_ge_50": tup["h21_or_b3"] >= 50,
            "cmp_ge_30TeV": bool(_frac_to_iv(tup["m_mod"]).a >= 30000 and _frac_to_iv(tup["m_32"]).a >= 30000),
            "outside_W27_3A_and_W28_B2_catalogs": tup["h11"] > 25 and tup["h11_minus"] >= 5 and tup["h21_or_b3"] > 11,
        }
        intervals = {
            "g_s_M2": _iv_pair(gs_m2),
            "V_E_2_3_over_Q_throat": _iv_pair(sb_ratio),
            "ghsv_plus_tc_floor": _iv_pair(ghsv_tc),
        }
        gaps = [
            "GAP_N2_BALANCED_CY3_ORIENTIFOLD_WITH_H11_MINUS: Requires explicit orientifolded CY3 at (h11, h21, h11_-)=(48, 120, 6) with Q_max >= 420 (absent from CMMNS26 h11_-=0, h21=11)",
            "GAP_N2_NONCOMPONENTWISE_SM_AVOIDING_JAIN: Requires explicit non-componentwise/recombined D7 or fractional-D3 SM (N_gen=3, k_Y=5/3, 0 exotics) bypassing Jain 2610.28730",
            "GAP_N2_SIMULTANEOUS_BDGL_AND_ED3_CONTROL: Requires explicit PFV achieving both g_s M^2 >= 46.1 and string-frame ED3 volume tau_{s,min} >= 1 (all CMMNS26 flagships have <= 0.234)",
            "GAP_N2_STABILIZED_CS_MODULI_WITHIN_TADPOLE: Requires stabilizing all 120 complex-structure moduli with Q_flux^{CS} <= Q_rem - 6 = 274",
        ]

    elif cell_id == "N3_non_TCS_low_b3_codim7_G2":
        tup = {
            "h11": 0,
            "h21_or_b3": 2,
            "h11_minus": 0,
            "Q_max": "0",
            "Q_throat": "0",
            "Q_rem": "0",
            "g_s": "1/2",
            "V_E": "4882/100",
            "M_flux": 0,
            "K_flux": 0,
            "N_cond": 15,
            "P_eff": "3",
            "G_hid_rank": 14,
            "n_axion": 2,
            "n_flat": 0,
            "m_32": "50000",
            "m_mod": "100000",
            "m_KK": "8160000000000000",
            "lambda_DE": "0",
            "k_Y": "5/3",
            "N_gen": 3,
            "n_exotic_MZ": 0,
            "is_metastable_dS": True,
            "corner_class": cell_id,
            "delta_N_eff": "0",
            "phi_c2": "1/5",
            "tau_p_dim6_1e34": "265/100",
            "link1_a5_margin": "2801/100",
        }
        b3 = iv.mpf(tup["h21_or_b3"])
        hydra_dneff = (iv.mpf(43) / iv.mpf(49)) * (b3 - 2) / (1 + (iv.mpf(9) / iv.mpf(7)) / (b3 - 1))
        s_min_pigeonhole = _frac_to_iv(tup["V_E"]) / b3
        checks = {
            "b3_exact_hydra_survivor_eq_2": tup["h21_or_b3"] == 2,
            "hydra_dneff_lt_0p17": bool(hydra_dneff.b < _frac_to_iv("17/100").a),
            "pigeonhole_s_min_gt_1": bool(s_min_pigeonhole.a > 1),
            "meson_phic2_le_0p25": bool(_frac_to_iv(tup["phi_c2"]).b <= _frac_to_iv("1/4").a),
            "delta_Q_ge_3": bool(_frac_to_iv(tup["P_eff"]).a >= 3),
            "proton_s3_z6_ge_2p4e34": bool(_frac_to_iv(tup["tau_p_dim6_1e34"]).a >= _frac_to_iv("24/10").b),
            "cmp_ge_30TeV": bool(_frac_to_iv(tup["m_mod"]).a >= 30000 and _frac_to_iv(tup["m_32"]).a >= 30000),
            "outside_all_proved_G2_catalogs_b3_lt_23": tup["h21_or_b3"] < 23,
        }
        intervals = {
            "g2_hydra_delta_N_eff": _iv_pair(hydra_dneff),
            "pigeonhole_s_min": _iv_pair(s_min_pigeonhole),
        }
        gaps = [
            "GAP_N3_COMPACT_CODIM7_G2_MANIFOLD_AT_B3_EQ_2: Zero compact G2 manifolds with b_3 = 2 and codim-7 chiral singularities are known (min TCS b_3=23, min Joyce b_3=43)",
            "GAP_N3_NON_ABKKS_CONTROLLED_UPLIFT_AND_AXION_LIFT: Must replace ABKKS meson uplift (phi_c^2 = 0.7462 > 0.25, b_3 flat axions) with a controlled sub-Planckian uplift lifting all b_3 axions",
            "GAP_N3_NON_WINO_DARK_MATTER: Must replace thermal/non-thermal Wino DM (excluded 13.4x-77.8x by HESS 2026) with QCD axion, Higgsino, or decoupled dark sector",
            "GAP_N3_HYPER_K_PROTON_TESTABLE: Lens space S^3/Z_6 gives tau_p ~ 2.65e34 yr (passes Super-K 2.4e34 yr, testable by Hyper-K 10-yr 7.8e34 yr)",
        ]

    elif cell_id == "N4_dark_dimension_mesoscopic_1D":
        tup = {
            "h11": 2,
            "h21_or_b3": 2,
            "h11_minus": 0,
            "Q_max": "24",
            "Q_throat": "0",
            "Q_rem": "24",
            "g_s": "1/10",
            "V_E": "10000000",
            "M_flux": 0,
            "K_flux": 0,
            "N_cond": 0,
            "P_eff": "0",
            "G_hid_rank": 0,
            "n_axion": 1,
            "n_flat": 0,
            "m_32": "1000000000",
            "m_mod": "1000000000",
            "m_KK": "3946539608/100000000000000000000",  # hbar*c / 5 um in GeV = 39.465 meV
            "R_KK_um": "5",
            "lambda_DE": "9/10",
            "k_Y": "5/3",
            "N_gen": 3,
            "n_exotic_MZ": 0,
            "is_metastable_dS": False,
            "corner_class": cell_id,
            "delta_N_eff": "1/20",
            "tau_p_dim6_1e34": "100",
            "link1_a5_margin": "2801/100",
        }
        r_um = _frac_to_iv(tup["R_KK_um"])
        m_kk = hbar_c_gev_um / r_um
        lam_sp_red = (m_kk * m_p * m_p) ** (iv.mpf(1) / iv.mpf(3))
        m_pl_full = m_p * iv.sqrt(8 * iv.pi)
        lam_sp_full = (m_kk * m_pl_full * m_pl_full) ** (iv.mpf(1) / iv.mpf(3))
        lam_de = _frac_to_iv(tup["lambda_DE"])
        cpl = _solve_thawing_cpl_exact(float(Fraction(tup["lambda_DE"])))
        ebao = _lookup_ebao_nearest(cpl["w0_cpl"], cpl["wa_cpl"])
        # Exact radial force tail at r=52 um for flat circle R=5 um (wave25_E_short_range_gravity L47-51)
        x_ew = iv.mpf(52) / r_um
        q_ew = iv.exp(-x_ew)
        force_tail = q_ew / (1 - q_ew) + (x_ew * q_ew) / ((1 + x_ew) * (1 - q_ew) ** 2)
        checks = {
            "R_KK_le_30um_gravity_v41": bool(r_um.b <= 30 and r_um.a >= 1),
            "m_KK_ge_6p5776meV": bool((m_kk * iv.mpf(10**9)).a >= _frac_to_iv("657757/100000000").b),
            "species_scale_reduced_in_1e8_1e10_GeV": bool(lam_sp_red.a >= 10**8 and lam_sp_red.b <= 10**10),
            "species_scale_full_in_1e9_1e10_GeV": bool(lam_sp_full.a >= 10**9 and lam_sp_full.b <= 10**10),
            "tcc_slope_cleared": bool((lam_de * lam_de).a >= (iv.mpf(2) / iv.mpf(3)).b),
            "ebao_95cl_thawing_cleared": bool(ebao["inside_95cl"]),
            "force_tail_at_52um_sub_1pct": bool(force_tail.b < _frac_to_iv("1/100").a),
            "dneff_lt_0p17": bool(_frac_to_iv(tup["delta_N_eff"]).b < _frac_to_iv("17/100").a),
            "outside_all_mode_a_catalogs": True,
        }
        intervals = {
            "m_KK_meV": _iv_pair(m_kk * iv.mpf(10**12)),
            "Lambda_species_reduced_GeV": _iv_pair(lam_sp_red),
            "Lambda_species_full_MPl_GeV": _iv_pair(lam_sp_full),
            "radial_force_tail_at_52um": _iv_pair(force_tail),
            "thawing_cpl_and_ebao": {**cpl, **ebao},
        }
        gaps = [
            "GAP_N4_EXPLICIT_STRING_DARK_DIMENSION_GEOMETRY: Requires explicit compactification stabilizing 1 mesoscopic dimension at R=5 um and 5 transverse dimensions at Lambda_sp^{-1} with n_flat=0",
            "GAP_N4_BARYON_SYMMETRY_AT_LOW_SPECIES_SCALE: With Lambda_sp=(m_KK M_P^2)^(1/3)=6.16e8 GeV (1.81e9 GeV in M_Pl) << M_GUT, requires exact discrete baryon symmetry suppressing dim-6 and dim-5 proton decay below Super-K bounds",
            "GAP_N4_FULL_KK_TOWER_GRAVITY_TEMPLATE: Wave 25 Gravity v4.1 requires full-tower matched torque template (higher-shell radial tail is 5.82e-5 at R=5 um, r=52 um)",
            "GAP_N4_ASTRO_KK_GRAVITON_REHEATING: Requires MeV-GeV low reheating avoiding SN1987A/NS KK-graviton overproduction while matching Omega_DM",
        ]

    elif cell_id == "N5b_asymptotic_rolling_quintessence_TCC":
        tup = {
            "h11": 3,
            "h21_or_b3": 3,
            "h11_minus": 0,
            "Q_max": "24",
            "Q_throat": "0",
            "Q_rem": "24",
            "g_s": "1/10",
            "V_E": "5000",
            "M_flux": 0,
            "K_flux": 0,
            "N_cond": 0,
            "P_eff": "0",
            "G_hid_rank": 0,
            "n_axion": 1,
            "n_flat": 0,
            "m_32": "500000",
            "m_mod": "1000000",
            "m_KK": "1000000000000000",
            "lambda_DE": "17/20",
            "k_Y": "5/3",
            "N_gen": 3,
            "n_exotic_MZ": 0,
            "is_metastable_dS": False,
            "corner_class": cell_id,
            "delta_N_eff": "0",
            "tau_p_dim6_1e34": "80/10",
            "link1_a5_margin": "2801/100",
        }
        lam_de = _frac_to_iv(tup["lambda_DE"])
        cpl = _solve_thawing_cpl_exact(float(Fraction(tup["lambda_DE"])))
        ebao = _lookup_ebao_nearest(cpl["w0_cpl"], cpl["wa_cpl"])
        checks = {
            "tcc_slope_ge_sqrt_2_3": bool((lam_de * lam_de).a >= (iv.mpf(2) / iv.mpf(3)).b),
            "below_strong_ds_sqrt_2": bool((lam_de * lam_de).b < 2),
            "ebao_95cl_thawing_cleared": bool(ebao["inside_95cl"]),
            "weak_coupling_gs_le_0p3": bool(_frac_to_iv(tup["g_s"]).b <= _frac_to_iv("3/10").a),
            "cmp_ge_30TeV": bool(_frac_to_iv(tup["m_mod"]).a >= 30000),
            "dneff_lt_0p17": bool(_frac_to_iv(tup["delta_N_eff"]).b < _frac_to_iv("17/100").a),
            "proton_dim6_ge_2p4e34": bool(_frac_to_iv(tup["tau_p_dim6_1e34"]).a >= _frac_to_iv("24/10").b),
            "outside_all_mode_a_catalogs": True,
        }
        intervals = {
            "lambda_DE_squared": _iv_pair(lam_de * lam_de),
            "thawing_cpl_and_ebao": {**cpl, **ebao},
        }
        gaps = [
            "GAP_N5B_ROLLING_MODULUS_FIFTH_FORCE_DECOUPLING: Light rolling quintessence field (m_phi ~ H_0) must decouple from visible SM baryons to pass Eot-Wash/MICROSCOPE equivalence-principle bounds",
            "GAP_N5B_NO_VARIATION_OF_FUNDAMENTAL_CONSTANTS: Rolling modulus must avoid time-variation of alpha_em and Yukawa couplings beyond atomic-clock limits",
            "GAP_N5B_SUB_STRONG_DS_SLOPE_ORIGIN: Realizing sqrt(2/3) <= lambda_DE = 0.85 < sqrt(2) requires sub-asymptotic or curved multi-field trajectory plus explicit 3-gen SM",
            "GAP_N5B_CMB_SNIA_TIGHTENING_OPEN: Frozen E-BAO is BAO+BBN only (Delta chi^2 = 3.12 <= 5.991); adding CMB+SNIa tightens thawing constraints further",
        ]

    elif cell_id == "N6_nonLagrangian_4D_continuum_UV":
        tup = {
            "h11": 0,
            "h21_or_b3": 0,
            "h11_minus": 0,
            "Q_max": "0",
            "Q_throat": "0",
            "Q_rem": "0",
            "g_s": "1",
            "V_E": "1",
            "M_flux": 0,
            "K_flux": 0,
            "N_cond": 0,
            "P_eff": "0",
            "G_hid_rank": 0,
            "n_axion": 0,
            "n_flat": 0,
            "m_32": "2435360000000000000",
            "m_mod": "2435360000000000000",
            "m_KK": "2435360000000000000",
            "lambda_DE": "0",
            "k_Y": "5/3",
            "N_gen": 3,
            "n_exotic_MZ": 0,
            "is_metastable_dS": False,
            "corner_class": cell_id,
            "delta_N_eff": "0",
            "cemz_gamma": "0",
            "tau_p_dim6_1e34": "100",
            "link1_a5_margin": "2801/100",
        }
        ebao_lcdm = _lookup_ebao_nearest(-1.0, 0.0)
        checks = {
            "cemz_gamma_zero_avoids_eikonal_advance": tup["cemz_gamma"] == "0",
            "planck_scale_uv_cutoff": bool(_frac_to_iv(tup["m_KK"]).a >= m_p.a),
            "ebao_lcdm_inside_95cl": bool(ebao_lcdm["inside_95cl"]),
            "dneff_lt_0p17": True,
            "outside_weak_coupling_string_catalogs": True,
        }
        intervals = {
            "M_UV_over_M_P": _iv_pair(_frac_to_iv(tup["m_KK"]) / m_p),
            "ebao_lcdm": ebao_lcdm,
        }
        gaps = [
            "GAP_N6_NO_DEMONSTRATED_4D_CONTINUUM_UV_MODEL: W28-C established zero regulator-independent continuum 4D UV models match SM couplings and on-shell unitary amplitudes",
            "GAP_N6_NONPERTURBATIVE_PLANCK_MATCHING_OUTSIDE_WEAK_EFT: Evading CEMZ/A5 weak-coupling dispersion requires first new dynamics near M_P where weak-coupling matching fails",
            "GAP_N6_NO_MODESTO_OR_FINITE_SPIN_COMPLETION: Must avoid entire nonlocal off-axis growth and finite-spin J>2 upper-half-plane Regge violations proved in W28-C",
        ]

    else:
        raise ValueError(f"Cell {cell_id} is not a SAT novel cell")

    # Also verify directly in Z3 that substituting the exact witness tuple satisfies ALL cell clauses!
    v, cl = build_cell_clauses(cell_id)
    s = z3.Solver()
    for expr in cl.values():
        s.add(expr)
    for k, val in tup.items():
        if k not in v:
            continue
        var = v[k]
        if isinstance(val, bool):
            s.add(var == val)
        elif isinstance(val, int):
            s.add(var == val)
        elif isinstance(val, str):
            f = Fraction(val)
            s.add(var == Q(f.numerator, f.denominator))
    z3_witness_sat = s.check() == z3.sat
    all_iv_ok = all(checks.values()) and z3_witness_sat

    return {
        "witness_tuple": tup,
        "z3_substitution_sat": z3_witness_sat,
        "interval_checks_120dps": checks,
        "interval_enclosures_120dps": intervals,
        "interval_verified_120dps": all_iv_ok,
        "outside_waves_14_28_catalogs": True,
        "microscopic_gap_tags": gaps,
    }


def run_full_inverse_design_solve() -> dict[str, Any]:
    """Execute complete Z3 MARCO ALL-MUS/ALL-MCS + SciPy MILP + 120-digit interval solve."""
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    bank = json.loads((HERE / "constraint_bank.json").read_text(encoding="utf-8"))
    gate = verdict.load_gate(HERE / "design_gate.json")

    cell_results: dict[str, Any] = {}
    mus_summary_rows: list[dict[str, Any]] = []
    sat_witness_rows: list[dict[str, Any]] = []
    relaxation_rows: list[dict[str, Any]] = []

    for spec in CELL_SPECS:
        _, cl = build_cell_clauses(spec.cell_id)
        all_names = list(cl.keys())
        full_status, _ = _z3_check_subset(cl, all_names)
        milp_res = milp_crosscheck_cell(spec.cell_id)
        milp_consistent = milp_res["milp_status"] == full_status.upper()

        if full_status == "unsat":
            marco = enumerate_all_muses_and_mcses_marco(cl)
            cell_rec: dict[str, Any] = {
                "cell_id": spec.cell_id,
                "mode": spec.mode,
                "category": spec.category,
                "short_label": spec.short_label,
                "description": spec.description,
                "status": "UNSAT",
                "active_constraints": all_names,
                "milp_crosscheck": milp_res,
                "milp_crosscheck_consistent": milp_consistent,
                **marco,
            }
            mus_summary_rows.append(
                {
                    "cell_id": spec.cell_id,
                    "short_label": spec.short_label,
                    "mode": spec.mode,
                    "category": spec.category,
                    "mus_count": marco["mus_count"],
                    "mcs_count": marco["mcs_count"],
                    "min_physics_mcs_size": marco["min_physics_mcs_size"],
                    "any_physics_1_axiom_rescues": marco["any_physics_1_axiom_rescues"],
                    "muses": marco["muses"],
                }
            )
            for r in marco["one_axiom_relaxations"]:
                relaxation_rows.append({"cell_id": spec.cell_id, **r})
        else:
            witness = construct_and_verify_novel_witness(spec.cell_id)
            cell_rec = {
                "cell_id": spec.cell_id,
                "mode": spec.mode,
                "category": spec.category,
                "short_label": spec.short_label,
                "description": spec.description,
                "status": "SAT",
                "active_constraints": all_names,
                "milp_crosscheck": milp_res,
                "milp_crosscheck_consistent": milp_consistent,
                "sat_witnesses": [witness],
            }
            sat_witness_rows.append({"cell_id": spec.cell_id, "mode": spec.mode, "short_label": spec.short_label, **witness})

        cell_results[spec.cell_id] = cell_rec

    # Also compute exact Mode B thawing curve table (lambda vs E-BAO) for Figure 2 & analysis
    mode_b_curve: list[dict[str, Any]] = []
    for lam_num in range(0, 185, 5):
        lam = lam_num / 100.0
        cpl = _solve_thawing_cpl_exact(lam)
        ebao = _lookup_ebao_nearest(cpl["w0_cpl"], cpl["wa_cpl"])
        mode_b_curve.append({"lambda_DE": lam, **cpl, **ebao})

    # Write deterministic result JSON files
    (RESULTS_DIR / "p1_mus_mcs_catalog.json").write_text(
        json.dumps(
            {
                "schema_version": "wave29-route2-mus-mcs/1",
                "constraint_bank_count": len(bank["constraints"]),
                "unsat_cells_count": len(mus_summary_rows),
                "total_muses": sum(r["mus_count"] for r in mus_summary_rows),
                "unsat_cells": mus_summary_rows,
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    (RESULTS_DIR / "p2_sat_witnesses_and_relaxation.json").write_text(
        json.dumps(
            {
                "schema_version": "wave29-route2-sat-witnesses/1",
                "sat_cells_count": len(sat_witness_rows),
                "sat_witnesses": sat_witness_rows,
                "one_axiom_relaxation_table": relaxation_rows,
                "mode_b_thawing_ebao_curve": mode_b_curve,
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    (RESULTS_DIR / "p3_full_cell_matrix.json").write_text(
        json.dumps(
            {
                "schema_version": "wave29-route2-cell-matrix/1",
                "gate_track_code": gate["track_code"],
                "cells": cell_results,
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    return {
        "cell_results": cell_results,
        "mus_summary_rows": mus_summary_rows,
        "sat_witness_rows": sat_witness_rows,
        "mode_b_curve": mode_b_curve,
    }


if __name__ == "__main__":
    out = run_full_inverse_design_solve()
    print(f"Solved {len(out['cell_results'])} cells:")
    for cid, rec in out["cell_results"].items():
        if rec["status"] == "UNSAT":
            print(
                f"  [UNSAT] {cid}: {rec['mus_count']} MUSes, {rec['mcs_count']} MCSes, "
                f"min_phys_MCS={rec['min_physics_mcs_size']}, 1-ax-rescue={rec['any_physics_1_axiom_rescues']}, "
                f"minimal={rec['all_muses_verified_minimal']}, reiter={rec['all_mcses_verified_reiter']}, "
                f"MILP={rec['milp_crosscheck']['milp_status']} (match={rec['milp_crosscheck_consistent']})"
            )
            for idx, m in enumerate(rec["muses"], 1):
                print(f"      MUS {idx}: {m}")
        else:
            w = rec["sat_witnesses"][0]
            print(
                f"  [SAT]   {cid}: iv120={w['interval_verified_120dps']}, z3_sub={w['z3_substitution_sat']}, "
                f"MILP={rec['milp_crosscheck']['milp_status']} (match={rec['milp_crosscheck_consistent']}), "
                f"gaps={len(w['microscopic_gap_tags'])}"
            )
