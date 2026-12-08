"""Pillar 1: Exact N1 CY4 landscape, non-Higgsable clusters, Tadpole Conjecture,
global embedding Z3 feasibility, and NHC dark-glueball / dark-radiation audit.

All floating calculations use 120-digit mpmath; all topological and tadpole
relations use exact integers and fractions.Fraction.
"""

from __future__ import annotations

from fractions import Fraction
import json
from pathlib import Path
from typing import Any

import mpmath as mp
import z3

mp.mp.dps = 120

ROOT = Path(__file__).resolve().parent
RESULTS_DIR = ROOT / "results"

# Exact simple Lie algebra data (rank, dual Coxeter number c2 = h^v, Lie algebra dimension dim_R G)
GROUP_DATA: dict[str, dict[str, int]] = {
    "E8": {"rank": 8, "c2": 30, "dim": 248},
    "E7": {"rank": 7, "c2": 18, "dim": 133},
    "E6": {"rank": 6, "c2": 12, "dim": 78},
    "F4": {"rank": 4, "c2": 9, "dim": 52},
    "SO8": {"rank": 4, "c2": 6, "dim": 28},
    "SO7": {"rank": 3, "c2": 5, "dim": 21},
    "G2": {"rank": 2, "c2": 4, "dim": 14},
    "SU3": {"rank": 2, "c2": 3, "dim": 8},
    "SU2": {"rank": 1, "c2": 2, "dim": 3},
}


def exact_cy4_euler(h11: int, h21: int, h31: int) -> int:
    """Exact Calabi-Yau fourfold Euler characteristic chi = 6(8 + h11 + h31 - h21)."""
    return 6 * (8 + h11 + h31 - h21)


def exact_h22(h11: int, h21: int, h31: int) -> int:
    """Exact Calabi-Yau fourfold middle Hodge number h22 = 2(22 + 2h11 + 2h31 - h21)."""
    return 2 * (22 + 2 * h11 + 2 * h31 - h21)


def cy4_master_min_h11(
    h31: int,
    alpha_tc: Fraction,
    q_sm_quot: Fraction,
    q_throat_quot: Fraction = Fraction(0),
    h21: int = 0,
) -> Fraction:
    """Exact CY4 Master Inequality lower bound on h^{1,1}(Y4):
    h11(Y4) >= (4*alpha_TC - 1)*h31(Y4) + 4*(Q_SM + Q_throat) - 8 + h21(Y4).
    """
    return (4 * alpha_tc - 1) * h31 + 4 * (q_sm_quot + q_throat_quot) - 8 + h21


def compute_catalog() -> list[dict[str, Any]]:
    """Exact N1 and contrast CY4 fourfold catalog from primary sources."""
    raw_models: list[dict[str, Any]] = [
        {
            "id": "WANG20_max_h11",
            "source": "2001.07258v4 Sec. 2-3, 6.2",
            "class_key": "WANG20_max_h11",
            "h11_B_toric": 181200,
            "n_nontoric_blowups": 619,
            "h11_B3": 181819,
            "h11_Y4": 303148,
            "h21_Y4": 0,
            "h31_Y4": 252,
            "h31_is_lower_bound": False,
            "nhc": {"E8": 2561, "F4": 7576, "G2": 20168, "SU2": 30200},
            "q_sm_quot": Fraction(0),
            "sm_obstructions": [
                "Zero non-Higgsable E7, E6, or SU(3) factors; G_NHC = E8^2561 x F4^7576 x G2^20168 x SU(2)^30200.",
                "Endpoint gauge saturation (2001.07258v4 Sec. 3.2): any further non-Abelian or Abelian tuning forces codim-1 (4,6,12).",
                "Rigid E8 -> G_SM vertical/remainder flux breaking unconditionally obstructed (2207.14319v2 Sec. 5.2: either codim-2 (4,6) conformal matter or chi_{(3,2)_{1/6}} = 0 identically).",
                "F4 -> G_SM embedding fails group-theoretically (2001.07258v4 Sec. 6.2: wrong hypercharges, no complex chiral reps).",
                "60,505 disconnected NHC pure-YM sectors (1,402,032 gauge bosons) trigger catastrophic dark glueball overclosure / Delta N_eff >> 0.17 under democratic reheating (1609.02151v1)."
            ],
        },
        {
            "id": "WANG20_end_1727",
            "source": "2001.07258v4 App. A.1 (mirror of 4-moduli base)",
            "class_key": "WANG20_intermediate_endpoints",
            "h11_B_toric": 1727,
            "n_nontoric_blowups": 20,
            "h11_B3": 1747,
            "h11_Y4": 2916,
            "h21_Y4": 0,
            "h31_Y4": 4,
            "h31_is_lower_bound": False,
            "nhc": {"E8": 26, "F4": 72, "G2": 192, "SU2": 288},
            "q_sm_quot": Fraction(0),
            "sm_obstructions": [
                "Zero E7, E6, or SU(3); same E8/F4/saturation no-go as WANG20_max_h11.",
                "h^{3,1} = 4 fails Lambda_obs flux-counting floor by >69 dex.",
                "578 disconnected NHC pure-YM sectors (13,744 gauge bosons)."
            ],
        },
        {
            "id": "WANG20_end_1943",
            "source": "2001.07258v4 Sec. 5.1 (mirror of P1xP2 CY4)",
            "class_key": "WANG20_intermediate_endpoints",
            "h11_B_toric": 1943,
            "n_nontoric_blowups": 21,
            "h11_B3": 1964,
            "h11_Y4": 3277,
            "h21_Y4": 0,
            "h31_Y4": 3,
            "h31_is_lower_bound": False,
            "nhc": {"E8": 29, "F4": 81, "G2": 216, "SU2": 324},
            "q_sm_quot": Fraction(0),
            "sm_obstructions": [
                "Zero E7, E6, or SU(3); endpoint gauge saturation.",
                "h^{3,1} = 3 fails Lambda_obs flux-counting floor by >72 dex.",
                "650 disconnected NHC pure-YM sectors (15,400 gauge bosons)."
            ],
        },
        {
            "id": "WANG20_end_2015",
            "source": "2001.07258v4 App. A.2 (mirror of F1_tilde CY4)",
            "class_key": "WANG20_intermediate_endpoints",
            "h11_B_toric": 2015,
            "n_nontoric_blowups": 21,
            "h11_B3": 2036,
            "h11_Y4": 3397,
            "h21_Y4": 0,
            "h31_Y4": 3,
            "h31_is_lower_bound": False,
            "nhc": {"E8": 30, "F4": 84, "G2": 224, "SU2": 336},
            "q_sm_quot": Fraction(0),
            "sm_obstructions": [
                "Zero E7, E6, or SU(3); endpoint gauge saturation.",
                "h^{3,1} = 3 fails Lambda_obs flux-counting floor by >72 dex.",
                "674 disconnected NHC pure-YM sectors (15,952 gauge bosons)."
            ],
        },
        {
            "id": "WANG20_end_2249",
            "source": "2001.07258v4 Sec. 5.2",
            "class_key": "WANG20_intermediate_endpoints",
            "h11_B_toric": 2249,
            "n_nontoric_blowups": 21,
            "h11_B3": 2270,
            "h11_Y4": 3786,
            "h21_Y4": 0,
            "h31_Y4": 2,
            "h31_is_lower_bound": True,
            "nhc": {"E8": 33, "F4": 94, "G2": 250, "SU2": 375},
            "q_sm_quot": Fraction(0),
            "sm_obstructions": [
                "Zero E7, E6, or SU(3); endpoint gauge saturation.",
                "Small h^{3,1} fails Lambda_obs flux-counting floor.",
                "752 disconnected NHC pure-YM sectors (17,697 gauge bosons)."
            ],
        },
        {
            "id": "WANG20_end_2303",
            "source": "2001.07258v4 App. A.3 (mirror of P3 CY4)",
            "class_key": "WANG20_intermediate_endpoints",
            "h11_B_toric": 2303,
            "n_nontoric_blowups": 22,
            "h11_B3": 2325,
            "h11_Y4": 3878,
            "h21_Y4": 0,
            "h31_Y4": 2,
            "h31_is_lower_bound": False,
            "nhc": {"E8": 34, "F4": 96, "G2": 256, "SU2": 384},
            "q_sm_quot": Fraction(0),
            "sm_obstructions": [
                "Zero E7, E6, or SU(3); mirror of smooth P3 CY4 (h^{3,1}=2).",
                "h^{3,1} = 2 fails Lambda_obs flux-counting floor by >76 dex.",
                "770 disconnected NHC pure-YM sectors (18,160 gauge bosons)."
            ],
        },
        {
            "id": "WANG20_end_2591",
            "source": "2001.07258v4 App. A.4 (seed S1 max reflexive polytope)",
            "class_key": "WANG20_intermediate_endpoints",
            "h11_B_toric": 2591,
            "n_nontoric_blowups": 22,
            "h11_B3": 2613,
            "h11_Y4": 4358,
            "h21_Y4": 0,
            "h31_Y4": 10,
            "h31_is_lower_bound": True,
            "nhc": {"E8": 38, "F4": 108, "G2": 288, "SU2": 432},
            "q_sm_quot": Fraction(0),
            "sm_obstructions": [
                "Zero E7, E6, or SU(3); endpoint gauge saturation.",
                "Small h^{3,1} fails Lambda_obs flux-counting floor.",
                "866 disconnected NHC pure-YM sectors (20,368 gauge bosons)."
            ],
        },
        {
            "id": "TW15_M_max",
            "source": "1511.03209v3 Sec. 2 (mirror of WANG20_max_h11)",
            "class_key": "TW15_M_max",
            "h11_B_toric": 99,
            "n_nontoric_blowups": 0,
            "h11_B3": 99,
            "h11_Y4": 252,
            "h21_Y4": 0,
            "h31_Y4": 303148,
            "h31_is_lower_bound": False,
            "nhc": {"E8": 9, "F4": 8, "G2": 16, "SU2": 16},
            "q_sm_quot": Fraction(0),
            "sm_obstructions": [
                "Fails CY4 Master Inequality by -25,197.33 quotient units at alpha_TC=1/3.",
                "Zero E7, E6, or SU(3); cannot tune SU(5)/SU(3)/SU(2) (1511.03209v3 abstract).",
                "Rigid E8 -> G_SM flux breaking obstructed (2207.14319v2 Sec. 5.2)."
            ],
        },
        {
            "id": "LT22_E6_dP4",
            "source": "2207.14319v2 Sec. 6 (hypersurface in P1-bundle over P1xF1)",
            "class_key": "LT22_E6_dP4",
            "h11_B_toric": 4,
            "n_nontoric_blowups": 0,
            "h11_B3": 4,
            "h11_Y4": 11,
            "h21_Y4": 0,
            "h31_Y4": 329,
            "h31_is_lower_bound": True,
            "nhc": {"E6": 1},
            "q_sm_quot": Fraction(19),
            "q_vert_quot": Fraction(13),
            "q_rem_flux_quot": Fraction(6),
            "published_chi_Y4": 2088,
            "sm_obstructions": [
                "Exact Euler-Hodge bound chi(Y4)=2088 with h11(Y4)=11 forces h31(Y4) - h21(Y4) = 329 => h31(Y4) >= 329.",
                "Fails Tadpole Conjecture at alpha_TC=1/3: Q_CS >= 109.67 > Q_rem = 68 (deficit -41.67 quot; even before Q_SM=19, Q_O=87 < 109.67).",
                "C_27 = 0 trivial and h^{2,0}(dP_4)=0 => strictly zero tree-level SM Yukawa couplings (y_t = 0, rank 0; 2207.14319v2 p. 39).",
                "2 unstabilized base Kahler saxions + unstabilized C4 axions; zero dS uplift."
            ],
        },
        {
            "id": "Li26_E7_dP6",
            "source": "2608.14844v1 Sec. 4.5 (hypersurface in P1-bundle over P1xdP2)",
            "class_key": "Li26_E7_dP6",
            "h11_B_toric": 5,
            "n_nontoric_blowups": 0,
            "h11_B3": 5,
            "h11_Y4": 13,
            "h21_Y4": 0,
            "h31_Y4": 175,
            "h31_is_lower_bound": True,
            "nhc": {"E7": 1},
            "q_sm_quot": Fraction(36),
            "q_vert_quot": Fraction(32),
            "q_rem_flux_quot": Fraction(4),
            "published_chi_Y4": 1176,
            "sm_obstructions": [
                "Exact Euler-Hodge bound chi(Y4)=1176 with h11(Y4)=13 forces h31(Y4) - h21(Y4) = 175 => h31(Y4) >= 175.",
                "Fails Tadpole Conjecture at alpha_TC=1/3: Q_CS >= 58.33 >> Q_rem = 13 (deficit -45.33 quot; even before Q_SM=36, Q_O=49 < 58.33).",
                "195 bulk vector-like exotic pairs (Table 4.2: 65 doublets, 61 color triplets, 26 Ubar-like, 21 Q-like, 22 Ebar-like) with uncomputed masses.",
                "No rank-1 top Yukawa guaranteed (Sigma-C-C on P1 gives rank-3 identity texture for uniform Higgs) + codim-3 (4,6,12) non-flat loci.",
                "2 unstabilized base Kahler saxions + unstabilized C4 axions; zero dS uplift."
            ],
        },
    ]

    catalog: list[dict[str, Any]] = []
    for m in raw_models:
        rank_nhc = sum(cnt * GROUP_DATA[g]["rank"] for g, cnt in m["nhc"].items())
        dim_nhc = sum(cnt * GROUP_DATA[g]["dim"] for g, cnt in m["nhc"].items())
        n_factors = sum(m["nhc"].values())
        stw_lhs = m["h11_B3"] + rank_nhc + 1
        assert stw_lhs == m["h11_Y4"], f"Shioda-Tate-Wazir mismatch for {m['id']}"

        chi = exact_cy4_euler(m["h11_Y4"], m["h21_Y4"], m["h31_Y4"])
        if "published_chi_Y4" in m:
            assert chi == m["published_chi_Y4"], f"chi mismatch for {m['id']}"
        h22 = exact_h22(m["h11_Y4"], m["h21_Y4"], m["h31_Y4"])
        q_o_quot = Fraction(chi, 24)
        q_o_cov = 2 * q_o_quot
        q_sm = m["q_sm_quot"]
        q_rem_after_sm = q_o_quot - q_sm

        tc_margins: dict[str, dict[str, Any]] = {}
        for label, alpha in [
            ("alpha_1_3", Fraction(1, 3)),
            ("alpha_0_44", Fraction(44, 100)),
            ("alpha_1_2", Fraction(1, 2)),
        ]:
            q_cs_req = alpha * m["h31_Y4"]
            margin_total = q_o_quot - q_cs_req
            margin_after_sm = q_rem_after_sm - q_cs_req
            tc_margins[label] = {
                "alpha_exact": str(alpha),
                "q_cs_min_quot_exact": str(q_cs_req),
                "q_cs_min_quot": float(q_cs_req),
                "margin_before_sm_quot": float(margin_total),
                "margin_after_sm_quot": float(margin_after_sm),
                "clears_tc_after_sm": bool(margin_after_sm >= 0),
            }

        nhc_divisor_fraction = float(Fraction(n_factors, m["h11_B3"]))
        catalog.append(
            {
                "id": m["id"],
                "source": m["source"],
                "class_key": m["class_key"],
                "h11_B_toric": m["h11_B_toric"],
                "n_nontoric_blowups": m["n_nontoric_blowups"],
                "h11_B3": m["h11_B3"],
                "h11_Y4": m["h11_Y4"],
                "h21_Y4": m["h21_Y4"],
                "h31_Y4": m["h31_Y4"],
                "h31_is_lower_bound": m["h31_is_lower_bound"],
                "h22_Y4": h22,
                "chi_Y4": chi,
                "q_o_quot_exact": str(q_o_quot),
                "q_o_quot": float(q_o_quot),
                "q_o_cov": float(q_o_cov),
                "q_sm_quot": float(q_sm),
                "q_rem_after_sm_quot": float(q_rem_after_sm),
                "nhc_factors": m["nhc"],
                "nhc_factor_count": n_factors,
                "rank_nhc": rank_nhc,
                "dim_nhc_gauge_bosons": dim_nhc,
                "shioda_tate_wazir_verified": True,
                "nhc_to_h11B3_fraction": nhc_divisor_fraction,
                "non_nhc_kahler_moduli_count": m["h11_B3"] - n_factors,
                "has_rigid_E6_or_E7_or_SU3": any(
                    m["nhc"].get(g, 0) > 0 for g in ("E6", "E7", "SU3")
                ),
                "tc_margins": tc_margins,
                "sm_obstructions": m["sm_obstructions"],
            }
        )
    return catalog


def verify_chllt19_kbar3_list() -> dict[str, Any]:
    """Exact verification of CHLLT19 (1903.00009v3 Eq. A8) allowed Kbar^3 list
    and low-h11 non-anticanonical bases from 2605.03963v4.
    """
    # n_D3 = 12 + (5/8)*K^3 - 45/(2*K^3) must be non-negative integer
    integer_solutions: list[dict[str, Any]] = []
    for k3 in range(1, 200):
        chi24 = Fraction(12) + Fraction(5 * k3, 8)
        g4_half = Fraction(45, 2 * k3)
        n_d3 = chi24 - g4_half
        if n_d3.denominator == 1 and n_d3 >= 0:
            integer_solutions.append(
                {
                    "Kbar3": k3,
                    "chi_over_24": str(chi24),
                    "G4_sq_over_2": str(g4_half),
                    "n_D3": int(n_d3),
                }
            )
    allowed_k3 = [row["Kbar3"] for row in integer_solutions]
    assert allowed_k3 == [2, 6, 10, 18, 30, 90], f"Unexpected Kbar3 list: {allowed_k3}"

    low_h11_bases = [
        {"base": "P3", "h11_B3": 1, "Kbar3": 64, "anticanonical_nD3_integer": False},
        {"base": "P1xP2", "h11_B3": 2, "Kbar3": 54, "anticanonical_nD3_integer": False},
        {"base": "F3_tilde", "h11_B3": 2, "Kbar3": 62, "anticanonical_nD3_integer": False},
        {"base": "P1xP1xP1", "h11_B3": 3, "Kbar3": 48, "anticanonical_nD3_integer": False},
    ]
    return {
        "chllt19_allowed_Kbar3_list": allowed_k3,
        "chllt19_integer_nD3_solutions": integer_solutions,
        "low_h11_nonanticanonical_bases_2605_03963": low_h11_bases,
        "note": (
            "Anticanonical F11 hits codim-1 (4,6,12) on any base with an NHC fixed divisor "
            "(W28-B1). Non-anticanonical F11 on low-h11 bases (h11(B3)<=3) fails CY4 Master TC "
            "because h11(Y4)<<h31(Y4), lacks verified matter parity (dim-4 RPV open; Z2 C1b "
            "requires G4^2/2>=208>182), and lacks exact h^0=1 Higgs root-bundle + moduli stabilization."
        ),
    }


def global_embedding_z3_audit() -> dict[str, Any]:
    """Exact CY4 Master Inequality scan + Z3 integer feasibility audit for embedding
    local LT22_E6_dP4 (Q_SM=19) or Li26_E7_dP6 (Q_SM=36) into a high-Q_O CY4.
    """
    grid_rows: list[dict[str, Any]] = []
    for sm_label, q_sm, rank_sm in [
        ("LT22_E6_dP4", Fraction(19), 6),
        ("Li26_E7_dP6", Fraction(36), 7),
    ]:
        for alpha_label, alpha in [
            ("alpha_1_3", Fraction(1, 3)),
            ("alpha_0_44", Fraction(44, 100)),
            ("alpha_1_2", Fraction(1, 2)),
        ]:
            for h31 in (50, 100, 150, 200, 252):
                min_h11_no_throat = cy4_master_min_h11(h31, alpha, q_sm, Fraction(0), 0)
                min_h11_int = (
                    min_h11_no_throat.numerator // min_h11_no_throat.denominator
                    + (1 if min_h11_no_throat.numerator % min_h11_no_throat.denominator else 0)
                )
                # Minimum h11(B3) if NO hidden NHC gauge groups exist: h11(B3) = h11(Y4) - rank_sm - 1
                min_h11_B3_zero_hidden = min_h11_int - rank_sm - 1
                # If h11(B3) <= 63 (2606.14575 stretched-cone GUT ceiling), minimum required hidden NHC rank:
                min_hidden_rank_if_h11B3_le_63 = max(0, min_h11_int - 63 - rank_sm - 1)
                grid_rows.append(
                    {
                        "sm_sector": sm_label,
                        "q_sm_quot": int(q_sm),
                        "alpha_label": alpha_label,
                        "alpha_tc": float(alpha),
                        "h31_Y4": h31,
                        "min_h11_Y4_exact": str(min_h11_no_throat),
                        "min_h11_Y4_int": int(min_h11_int),
                        "min_h11_B3_if_zero_hidden_nhc": int(min_h11_B3_zero_hidden),
                        "exceeds_stretched_cone_gut_cap_63_if_zero_hidden": bool(
                            min_h11_B3_zero_hidden > 63
                        ),
                        "min_hidden_nhc_rank_if_h11B3_le_63": int(
                            min_hidden_rank_if_h11B3_le_63
                        ),
                    }
                )

    # Exact Z3 integer proof: can ANY CY4 satisfy simultaneously:
    # (1) CY4 Master TC at alpha_TC=1/3 with Q_SM in {19, 36} and Q_throat >= 0
    # (2) CMP/Lambda_obs minimal complex-structure moduli h31 >= 100
    # (3) Stretched-cone GUT ceiling h11(B3) <= 63 (2606.14575 p. 2-3)
    # (4) Zero hidden NHC glueball sectors (rank_hid == 0, avoids HNR dark glueball overclosure)
    # (5) Shioda-Tate-Wazir h11(Y4) == h11(B3) + rank_sm + rank_hid + 1, h21 >= 0
    z3_cases: dict[str, Any] = {}
    for sm_label, q_sm_int, rank_sm in [("LT22_E6_dP4", 19, 6), ("Li26_E7_dP6", 36, 7)]:
        s = z3.Solver()
        h11_b = z3.Int("h11_B3")
        h11_y = z3.Int("h11_Y4")
        h21_y = z3.Int("h21_Y4")
        h31_y = z3.Int("h31_Y4")
        rank_hid = z3.Int("rank_hid")
        s.add(h11_b >= 1, h11_b <= 63)
        s.add(h21_y >= 0, h31_y >= 100)
        s.add(rank_hid == 0)
        s.add(h11_y == h11_b + rank_sm + rank_hid + 1)
        # 3 * (h11_y - h21_y + 8) >= h31_y + 12 * q_sm_int (exact alpha_TC = 1/3)
        s.add(3 * (h11_y - h21_y + 8) >= h31_y + 12 * q_sm_int)
        chk = s.check()
        assert chk == z3.unsat, f"Expected UNSAT for zero-hidden stretched-cone {sm_label}"

        # Also find exact minimal rank_hid when rank_hid >= 0 is allowed
        opt = z3.Optimize()
        h11_b2 = z3.Int("h11_B3")
        h11_y2 = z3.Int("h11_Y4")
        h21_y2 = z3.Int("h21_Y4")
        h31_y2 = z3.Int("h31_Y4")
        rank_hid2 = z3.Int("rank_hid")
        opt.add(h11_b2 >= 1, h11_b2 <= 63)
        opt.add(h21_y2 >= 0, h31_y2 >= 100)
        opt.add(rank_hid2 >= 0)
        opt.add(h11_y2 == h11_b2 + rank_sm + rank_hid2 + 1)
        opt.add(3 * (h11_y2 - h21_y2 + 8) >= h31_y2 + 12 * q_sm_int)
        opt.minimize(rank_hid2)
        assert opt.check() == z3.sat
        min_rank_hid = opt.model()[rank_hid2].as_long()

        # And exact minimal h11_B3 if rank_hid == 0 and stretched-cone cap dropped
        opt2 = z3.Optimize()
        h11_b3 = z3.Int("h11_B3")
        h11_y3 = z3.Int("h11_Y4")
        h21_y3 = z3.Int("h21_Y4")
        h31_y3 = z3.Int("h31_Y4")
        opt2.add(h11_b3 >= 1, h21_y3 >= 0, h31_y3 >= 100)
        opt2.add(h11_y3 == h11_b3 + rank_sm + 1)
        opt2.add(3 * (h11_y3 - h21_y3 + 8) >= h31_y3 + 12 * q_sm_int)
        opt2.minimize(h11_b3)
        assert opt2.check() == z3.sat
        min_h11_b_free = opt2.model()[h11_b3].as_long()

        z3_cases[sm_label] = {
            "zero_hidden_nhc_and_h11B3_le_63_and_h31_ge_100": "UNSAT",
            "min_hidden_nhc_rank_if_h11B3_le_63": int(min_rank_hid),
            "min_h11_B3_if_zero_hidden_nhc": int(min_h11_b_free),
        }

    return {
        "master_inequality_grid": grid_rows,
        "z3_exact_global_embedding_audit": z3_cases,
    }


def compute_dark_glueball_and_dneff_audit() -> dict[str, Any]:
    """Exact 120-digit mpmath evaluation of HNR (1609.02151v1) dark glueball
    confinement scales, relic abundances, preferential reheating bounds, and
    Delta N_eff dark radiation vs Planck <= 0.17.
    """
    lambda_uv_gut = mp.mpf("2.0e16")  # GeV
    omega_dm_obs = mp.mpf("0.120")
    xi_dem = mp.mpf("1")
    f_3to2 = mp.mpf("0.1")  # 1609.02151v1 Fig. 2 benchmark

    # Exact Delta N_eff conversion:
    # Delta N_eff = (4/7) * (11/4)^(4/3) * g_hid_star * (T'/T)^4
    # With entropy conservation from T_rh (MSSM g_*s = 228.75) to CMB:
    # (T'/T)_CMB^3 = (g_vis_s_CMB / g_vis_s_rh) * xi_T_rh^(-3)
    # Using both HNR convention g_vis_s_CMB = 3.36 (1609.02151 Eq. 23) and standard 43/11 = 3.9091
    c_neff = (mp.mpf(4) / 7) * (mp.mpf(11) / 4) ** (mp.mpf(4) / 3)
    g_vis_rh_mssm = mp.mpf("228.75")
    g_vis_rh_sm = mp.mpf("106.75")
    g_vis_cmb_std = mp.mpf(43) / 11
    g_vis_cmb_hnr = mp.mpf("3.36")

    group_rows: list[dict[str, Any]] = []
    for gname in ("SU2", "SU3", "G2", "F4", "E6", "E7", "E8"):
        c2 = mp.mpf(GROUP_DATA[gname]["c2"])
        dim_g = GROUP_DATA[gname]["dim"]
        g_hid_gluons = mp.mpf(2 * dim_g)

        # Evaluate at alpha_UV = 1/24 (GUT-like) and alpha_UV = 1/30 (dual-Coxeter E8 tip)
        evals: dict[str, Any] = {}
        for alpha_label, alpha_inv in [("alpha_inv_24", mp.mpf(24)), ("alpha_inv_30", mp.mpf(30))]:
            lam_conf = lambda_uv_gut * mp.exp(-2 * mp.pi * alpha_inv / (3 * c2))
            lam_eV = lam_conf * mp.mpf("1e9")
            # Immediate freezeout Eq. (10)
            omega_no_3to2 = lam_eV / (mp.mpf("3.6") * xi_dem)
            # Radiation-dominated 3->2 Eq. (8)
            arg_rd = (
                mp.mpf("7.45e12")
                * (f_3to2 ** (mp.mpf(6) / 5))
                * (g_hid_gluons ** (mp.mpf(4) / 5))
                * (xi_dem ** (mp.mpf(-2) / 5))
                * ((mp.mpf("3.6") / lam_eV) ** (mp.mpf(3) / 5))
            )
            if arg_rd > mp.mpf("1e-50"):
                w_val = mp.lambertw(arg_rd)
                # Eq. (8) valid when Lambda/T'_d > 1, i.e., (5/4)*W > 1
                if (mp.mpf(5) / 4) * w_val > 1:
                    omega_rd = (lam_eV / mp.mpf("3.6")) * (mp.mpf(4) / (5 * xi_dem * w_val))
                else:
                    omega_rd = omega_no_3to2
            else:
                omega_rd = omega_no_3to2
            xi_req_no3to2 = lam_eV / (mp.mpf("3.6") * omega_dm_obs)
            evals[alpha_label] = {
                "alpha_uv_inv": float(alpha_inv),
                "lambda_conf_GeV": float(lam_conf),
                "log10_lambda_conf_GeV": float(mp.log10(lam_conf)),
                "omega_h2_democratic_no3to2": float(omega_no_3to2),
                "log10_omega_h2_democratic_3to2_rd": float(mp.log10(omega_rd)),
                "log10_xi_required_no_overclosure": float(mp.log10(xi_req_no3to2)),
                "overcloses_democratic": bool(omega_rd > omega_dm_obs),
            }

        # Unconfined gluon Delta N_eff under democratic reheating (xi_T_rh = 1)
        dneff_gluon_mssm_std = (
            c_neff * g_hid_gluons * ((g_vis_cmb_std / g_vis_rh_mssm) ** (mp.mpf(4) / 3))
        )
        dneff_gluon_mssm_hnr = (
            c_neff * g_hid_gluons * ((g_vis_cmb_hnr / g_vis_rh_mssm) ** (mp.mpf(4) / 3))
        )
        # Glueball decay to a single relativistic axion: axion bath reheats by g_hid^(1/3),
        # so energy density scales as g_hid^(4/3) (1609.02151v1 Eq. 25)
        dneff_axion_mssm_std = (
            c_neff * (g_hid_gluons ** (mp.mpf(4) / 3)) * ((g_vis_cmb_std / g_vis_rh_mssm) ** (mp.mpf(4) / 3))
        )
        dneff_axion_sm_std = (
            c_neff * (g_hid_gluons ** (mp.mpf(4) / 3)) * ((g_vis_cmb_std / g_vis_rh_sm) ** (mp.mpf(4) / 3))
        )

        group_rows.append(
            {
                "group": gname,
                "c2": int(c2),
                "dim": dim_g,
                "g_hid_gluons": int(g_hid_gluons),
                "confinement_evals": evals,
                "delta_neff_unconfined_mssm_std": float(dneff_gluon_mssm_std),
                "delta_neff_unconfined_mssm_hnr": float(dneff_gluon_mssm_hnr),
                "delta_neff_glueball_to_axion_mssm_std": float(dneff_axion_mssm_std),
                "delta_neff_glueball_to_axion_sm_std": float(dneff_axion_sm_std),
                "violates_dneff_0_17_unconfined_mssm": bool(dneff_gluon_mssm_std > mp.mpf("0.17")),
                "violates_dneff_0_17_axion_decay_mssm": bool(dneff_axion_mssm_std > mp.mpf("0.17")),
            }
        )

    # Full WANG20 NHC democratic sum if unconfined / decayed to axions
    wang20_nhc_dim = (
        2561 * GROUP_DATA["E8"]["dim"]
        + 7576 * GROUP_DATA["F4"]["dim"]
        + 20168 * GROUP_DATA["G2"]["dim"]
        + 30200 * GROUP_DATA["SU2"]["dim"]
    )
    wang20_g_hid_total = mp.mpf(2 * wang20_nhc_dim)
    wang20_dneff_total_unconfined = (
        c_neff * wang20_g_hid_total * ((g_vis_cmb_std / g_vis_rh_mssm) ** (mp.mpf(4) / 3))
    )
    # Required temperature suppression xi_T_rh = T_vis / T_hid to satisfy Delta N_eff <= 0.17 for WANG20
    wang20_xi_T_min = (wang20_dneff_total_unconfined / mp.mpf("0.17")) ** (mp.mpf(1) / 4)

    return {
        "c_neff_prefactor": float(c_neff),
        "g_vis_s_rh_mssm": float(g_vis_rh_mssm),
        "g_vis_s_cmb_std_43_11": float(g_vis_cmb_std),
        "per_group_audit": group_rows,
        "wang20_full_nhc_g_hid_gluons": int(wang20_g_hid_total),
        "wang20_democratic_unconfined_delta_neff_mssm": float(wang20_dneff_total_unconfined),
        "wang20_min_xi_T_for_dneff_0_17": float(wang20_xi_T_min),
    }


def run() -> dict[str, Any]:
    mp.mp.dps = 120
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    catalog = compute_catalog()
    chllt = verify_chllt19_kbar3_list()
    z3_emb = global_embedding_z3_audit()
    glueball = compute_dark_glueball_and_dneff_audit()

    # Exact WANG20 Eq. (5.18) asymptotic NHC divisor fraction
    asymp_nhc_frac = Fraction(1, 72) + Fraction(1, 24) + Fraction(1, 9) + Fraction(1, 6)
    assert asymp_nhc_frac == Fraction(1, 3)

    payload = {
        "pillar": "pillar1_cy4_nhc_3gen_sm_audit",
        "mpmath_dps": int(mp.mp.dps),
        "wang20_asymptotic_nhc_divisor_fraction_exact": str(asymp_nhc_frac),
        "cy4_catalog": catalog,
        "chllt19_f11_audit": chllt,
        "global_embedding_audit": z3_emb,
        "nhc_dark_glueball_and_dneff_audit": glueball,
        "pillar1_verdict": "OBSTRUCTED_CONCRETE_N1_AND_STRETCHED_CONE_EMBEDDING",
    }
    out_path = RESULTS_DIR / "pillar1_cy4_nhc_sm.json"
    out_path.write_text(
        json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    return payload


if __name__ == "__main__":
    run()
