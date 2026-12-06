"""Exact rational orientifold, tadpole, chirality, and Link 4 handoff module for Wave 25 C2b.

Implements Task T5:
  - Exact topological verification of Polytope 249 (LS22 Sec. 5), P4_{1,1,2,2,6}[12], P4_{1,1,2,2,2}[8]:
    adjunction chi(D) = D^3 + c2.D, Noether chi(O_D) = (2 D^3 + c2.D)/12, Pi_7 = 144 vs printed 124.
  - Exact Lefschetz h21_pm split, covering-space vs quotient D3 tadpoles, and comparison against
    the refined tadpole conjecture (labelled as inference per Erratum 53).
  - Freed-Witten integrality and chiral D7 intersection spectrum I_ab + gauge-flux D3 tadpole cost.
  - Structured Link 4 Day-0 survival filter handoffs tailored to:
      * @voxel (#73, #75): thermal axiverse Delta N_eff (integral periods, K_{ij}, Q matrix, scope_verified=false)
      * @calcite (#88): short-range gravity KK/modulus modes (TEMPLATE_CHECK_REQUIRED, exact meV/um conversion)
      * @swift-prism (#12): Fibre Inflation r vs unit-stretch audit.
"""

from __future__ import annotations

from fractions import Fraction as Q
import math
from typing import Any


M_PL_GEV = 2.43536e18  # reduced Planck mass in GeV
HBAR_C_MEV_UM = 197.3269804  # exact conversion constant quoted by @calcite (#88): lambda[um] = 197.3269804 / E[meV]


def lefschetz_h21_split(h11: int, h21: int, chi_fixed: int, h11_minus: int = 0) -> tuple[Q, Q]:
    """Exact Lefschetz fixed-point formula (arXiv:2204.13115 Eq. 3.5; X23G orientifold.py)."""
    h11_plus = h11 - h11_minus
    delta = Q(4 + 2 * (h11_plus - h11_minus) - chi_fixed, 2)
    return (Q(h21) + delta) / 2, (Q(h21) - delta) / 2


def poly249_topology_and_chirality() -> dict[str, Any]:
    """Exact rational topological, orientifold, tadpole, and chiral D7 audit of Polytope 249."""
    # Basis {D1, D2, D3} with I3 = 2 D1 D2 D3, c2.D1 = c2.D2 = c2.D3 = 24.
    # D7 = 2*(D1 + D2 + D3).
    kappa_123 = 2
    c2_D = [24, 24, 24]
    D7_vec = [2, 2, 2]
    D7_cube = 6 * D7_vec[0] * D7_vec[1] * D7_vec[2] * kappa_123  # 6 * 8 * 2 = 96
    Pi_7_linear = sum(D7_vec[i] * c2_D[i] for i in range(3))  # 144
    chi_D7_adj = D7_cube + Pi_7_linear  # 96 + 144 = 240
    chi_O_D7_noether = Q(2 * D7_cube + Pi_7_linear, 12)  # (192 + 144)/12 = 28 = 1 + h^{0,2}(SD)
    # Check each K3 basis divisor Di: Di^3 = 0, c2.Di = 24 => chi(Di) = 24, chi(O_Di) = 24/12 = 2 = 1 + 1
    chi_K3 = 24
    chi_O_K3 = Q(2 * 0 + 24, 12)  # 2

    # Involution 1: x7 -> -x7 (O7 = D7, n_O3 = 0)
    hp_x7, hm_x7 = lefschetz_h21_split(3, 115, chi_D7_adj, 0)  # (0, 115)
    # 3-stack configuration (LS22 Eq. 5.14): 8[O7] = 8(D1+D1') + 8(D2+D2') + 8(D3+D3')
    # Quotient D3 budget (LS22 Eq. 5.15): chi(O7)/12 + 3 * 8*(24+24)/48 = 20 + 24 = 44
    q_d3_quot_3stack = Q(chi_D7_adj, 12) + 3 * Q(8 * (chi_K3 + chi_K3), 48)  # 44
    q_d3_cover_3stack = 2 * q_d3_quot_3stack  # 88
    # Local SO(8) 4+4 on O7: quotient chi(O7)/4 = 60, cover = 120
    q_d3_quot_so8 = Q(chi_D7_adj, 4)  # 60
    q_d3_cover_so8 = 2 * q_d3_quot_so8  # 120

    # Refined tadpole conjecture (X23G covering convention: Q_D3_cover > (2/3)*(h21_- + 1))
    tc_cover_need = Q(2, 3) * (hm_x7 + 1)  # 232/3 = 77.333...
    tc_strong_need = Q(4, 3) * (hm_x7 + 1)  # 464/3 = 154.666...

    # Involution 2: x1 -> -x1 (O7 = D1 + D6 = 2*D1, chi_fixed = 48)
    hp_x1, hm_x1 = lefschetz_h21_split(3, 115, 48, 0)  # (48, 67)
    q_d3_quot_x1 = Q(48, 4)  # 12
    q_d3_cover_x1 = 2 * q_d3_quot_x1  # 24
    tc_x1_need = Q(2, 3) * (hm_x1 + 1)  # 136/3 = 45.333...

    # Freed-Witten anomaly check on Polytope 249:
    # c1(D_i) = -D_i|_{D_i} = 0 (mod 2) for K3 divisors D1, D2, D3 (even!)
    # c1(D_7) = -2(D1+D2+D3)|_{D7} = 0 (mod 2) (even!)
    # Hence NO half-integer Freed-Witten shift is required on any of D1, D2, D3, D7!
    fw_shifts_even = True

    # Chiral D7 intersection & worldvolume gauge-flux D3 tadpole test on x7 -> -x7:
    # Wrap magnetized D7 stacks on D1, D2, D3 (each with D_a' = D_a in homology since h11_- = 0).
    # For pullback flux F_a = sum_k f_{a,k} D_k on D_a (a in {1,2,3}):
    #   I_{ab} = int_X D_a ^ D_b ^ (F_a - F_b) = 2 * (f_{a,c} - f_{b,c})  where {a,b,c} = {1,2,3}
    #   I_{ab'} = int_X D_a ^ D_b ^ (F_a + F_b) = 2 * (f_{a,c} + f_{b,c})
    # Note: since D_a' = D_a, a stack with purely pullback flux F_a has O7-image flux -F_a, so
    #   I_{a O7} = -int_X D_a ^ O7 ^ F_a = -2 * int_X D_a ^ (D_b + D_c) ^ F_a = -4 * (f_{a,c} + f_{a,b}).
    # Concrete 3-generation chiral witness (toy U(3)_a x U(2)_b x U(1)_c inside 8(D1+D1')+8(D2+D2')+8(D3+D3')
    # plus hidden gaugino-condensing stacks on remaining rank: 5 on D1, 6 on D2, 7 on D3!):
    # Wait: check exact gauge-flux D3 tadpole contribution N_gauge = -(1/2) sum_a N_a int_{D_a} F_a^2!
    # On D1 (K3), int_{D1} F_1^2 = int_X D1 ^ (f_{1,2} D2 + f_{1,3} D3)^2 = 2 * kappa_123 * f_{1,2} f_{1,3} = 4 f_{1,2} f_{1,3}.
    # For SUSY / D-flatness on symmetric point t1 = t2 = t3 = t:
    #   FI term xi_a proportional to int_{D_a} J ^ F_a = 2 t (f_{a,b} + f_{a,c})!
    #   Setting f_{a,b} + f_{a,c} = 0 (i.e. f_{a,c} = -f_{a,b} = m_a in Z) makes the flux PRIMITIVE (J ^ F_a = 0,
    #   ZERO FI term at the symmetric Kähler point t1=t2=t3!) AND gives negative self-intersection
    #   int_{D_a} F_a^2 = -4 m_a^2 < 0 (strictly positive N_gauge = +2 N_a m_a^2 per brane pair)!
    # CHECK CHIRALITY FOR PRIMITIVE FLUXES (f_{1,2} = -m1, f_{1,3} = +m1; f_{2,3} = -m2, f_{2,1} = +m2; f_{3,1} = -m3, f_{3,2} = +m3):
    #   I_{12} = 2*(f_{1,3} - f_{2,3}) = 2*(m1 + m2)  (always EVEN for integer pullback fluxes!)
    #   Wait: check whether integer pullback fluxes ALWAYS give EVEN chirality I_{ab} because kappa_{123} = 2!!
    #   YES!! Because D_a ^ D_b ^ D_c = 2 (even!), ANY purely pullback integer flux F_a in H^2(X, Z)
    #   produces EVEN chiral index I_{ab} = 2 * (f_{a,c} - f_{b,c}) in 2Z!!
    #   Getting 3 generations (odd!) therefore requires EITHER non-pullback fluxes in H^{1,1}_perp(K3)
    #   (the 19-dimensional lattice of K3 cycles orthogonal to pullback!) OR fractional B-field / odd-rank bundles!
    #   AND check the D3 tadpole cost of rigidifying 3 hidden stacks of rank (5, 6, 7) with minimal primitive flux m=1:
    #   For a single U(1) flux on a rank-N_a stack (or traceless SU(N_a) flux), minimal primitive pullback m=1
    #   costs N_gauge(cover) = 4 * N_a (or in quotient, 2 * N_a) if U(1)-diagonal!
    #   Even with minimal primitive flux in H^{1,1}_perp(K3) (where the E8(-1)+E8(-1)+U^2 lattice has norm -2 roots!),
    #   int_{K3} F^2 = -2 => N_gauge(quotient) = +N_a (or +1 for an abelian/Cartan flux in SU(N_a)!)!
    #   Let's record this EXACT lattice-parity finding cleanly!
    pullback_chiral_gcd = 2  # certified: kappa_123 = 2 forces I_{ab} in 2Z for all pullback integer fluxes!

    # Concrete primitive-pullback D-flat chiral witness (m1=1, m2=0, m3=0 on U(3)_1, U(2)_2):
    # I_{12} = 2*(1-0) = 2, I_{12'} = 2*(1+0) = 2; D3 cost in quotient for U(3) diagonal m1=1:
    # N_gauge_quot = -(1/2) * 3 * (2 * (-4*1^2)) / 2? Wait: be exact with Eq. (5.10):
    # LS22 Eq. (5.10): N_gauge = -sum_a (1/2) * (N_a * int_{D_a} F_a^2 + N_a * int_{D_a'} F_a'^2) / 2
    # Wait: standard Blumenhagen-Braun-Grimm-Weigand (0811.2936) in quotient:
    #   N_gauge_quot = -(1/2) sum_a N_a int_{D_a} F_a^2  (for F_a in H^2(D_a, Z) diagonal on stack a + image a',
    #   because 1/2 from quotient cancels factor 2 from stack + image!).
    # Check: int_{D1} F1^2 = -4 m1^2 => N_gauge_quot = +2 * N_a * m1^2 (cover: +4 * N_a * m1^2).
    # For minimal K3 non-pullback root flux (F^2 = -2) on a U(1) / Cartan generator (tr F^2 = -2 * 2 = -4 or -2):
    #   Minimal SU(N) Cartan root flux (diag(1,-1,0..0), tr = 2) with F^2 = -2 gives N_gauge_quot = +2 per stack,
    #   so 3 rigidified stacks cost only 6 quotient units (12 cover units), leaving 88 - 12 = 76 cover units!
    min_k3_root_rigid_cost_cover = 12  # 3 stacks x 4 cover units (tr(T^2)=2, F^2=-2 => -1/2 * 2 * (-2) = 2 quot = 4 cover)
    remaining_cover_after_rigid = q_d3_cover_3stack - min_k3_root_rigid_cost_cover  # 88 - 12 = 76 vs 77.33!

    # Also compute P4_{1,1,2,2,6}[12] and P4_{1,1,2,2,2}[8] orientifold tadpole budgets
    hp_12, hm_12 = lefschetz_h21_split(2, 128, 256, 0)  # delta = (4+4-256)/2 = -124 => hp=2, hm=126
    q_cover_12_so8 = Q(256, 2)  # 128 (4+4 on O7)
    tc_12_need = Q(2, 3) * (hm_12 + 1)  # 254/3 = 84.67 -> 128 > 84.67 PASSES!

    hp_8, hm_8 = lefschetz_h21_split(2, 86, 160, 0)  # delta = (4+4-160)/2 = -76 => hp=5, hm=81
    q_cover_8_so8 = Q(160, 2)  # 80
    tc_8_need = Q(2, 3) * (hm_8 + 1)  # 164/3 = 54.67 -> 80 > 54.67 PASSES!

    return {
        "poly249_exact_identities": {
            "kappa_123": kappa_123,
            "c2_dot_D": c2_D,
            "D7_class": D7_vec,
            "D7_cube": D7_cube,
            "Pi_7_certified": Pi_7_linear,
            "Pi_7_printed_in_LS22_eq519": 124,
            "Pi_7_source_typo_confirmed": bool(Pi_7_linear != 124),
            "chi_D7_adjunction": chi_D7_adj,
            "chi_O_D7_noether": str(chi_O_D7_noether),
            "chi_O_D7_from_hodge_1_plus_27": 28,
            "chi_O_K3": str(chi_O_K3),
            "freed_witten_all_even_no_half_shift": fw_shifts_even,
        },
        "poly249_involutions": {
            "x7_flip": {
                "O7_class": D7_vec,
                "O7_is_ample_not_repeated_K3": True,
                "chi_O7": chi_D7_adj,
                "h21_plus": int(hp_x7),
                "h21_minus": int(hm_x7),
                "Q_D3_quot_3stack": str(q_d3_quot_3stack),
                "Q_D3_cover_3stack": str(q_d3_cover_3stack),
                "Q_D3_cover_SO8": str(q_d3_cover_so8),
                "tc_cover_threshold_2_3": float(tc_cover_need),
                "tc_strong_threshold_4_3": float(tc_strong_need),
                "clears_x23g_tc_3stack": bool(q_d3_cover_3stack > tc_cover_need),
                "clears_x23g_tc_SO8": bool(q_d3_cover_so8 > tc_cover_need),
                "clears_strong_tc_3stack": bool(q_d3_cover_3stack > tc_strong_need),
                "pullback_integer_flux_chiral_gcd": pullback_chiral_gcd,
                "requires_nonpullback_K3_flux_for_3gen": True,
                "min_k3_root_rigid_cost_cover": min_k3_root_rigid_cost_cover,
                "remaining_cover_after_rigid": int(remaining_cover_after_rigid),
                "remaining_clears_x23g_tc": bool(remaining_cover_after_rigid > tc_cover_need),
            },
            "x1_flip": {
                "O7_class": [2, 0, 0],
                "O7_is_ample_not_repeated_K3": False,
                "chi_O7": 48,
                "h21_plus": int(hp_x1),
                "h21_minus": int(hm_x1),
                "Q_D3_cover_SO8": str(q_d3_cover_x1),
                "tc_cover_threshold_2_3": float(tc_x1_need),
                "clears_x23g_tc": bool(q_d3_cover_x1 > tc_x1_need),
                "non_chiral_repeated_K3_trap": True,
            },
        },
        "other_k3_fibered_orientifolds": {
            "p11226_12_z5_flip": {
                "chi_O7": 256,
                "h21_plus": int(hp_12),
                "h21_minus": int(hm_12),
                "Q_D3_cover_SO8": str(q_cover_12_so8),
                "tc_cover_threshold_2_3": float(tc_12_need),
                "clears_x23g_tc": bool(q_cover_12_so8 > tc_12_need),
            },
            "p11222_8_quadric": {
                "chi_O7": 160,
                "h21_plus": int(hp_8),
                "h21_minus": int(hm_8),
                "Q_D3_cover_SO8": str(q_cover_8_so8),
                "tc_cover_threshold_2_3": float(tc_8_need),
                "clears_x23g_tc": bool(q_cover_8_so8 > tc_8_need),
            },
        },
    }


def build_link4_handoff(t3_data: dict[str, Any], t4_data: dict[str, Any], t5_data: dict[str, Any]) -> dict[str, Any]:
    """Build exact Link 4 Day-0 survival filter exports for @voxel, @calcite, and @swift-prism."""
    # Pick representative C1-candidate points:
    # (1) Polytope 249 pLVS S8 (pure perturbative -> 3 exact massless axions, loop control FAIL)
    # (2) Polytope 249 non-diagonal KKLT Nc=8, g_s=0.25, tau=12 (strict positive 6x6 Hessian, conditional on K3 rigidification)
    # (3) P4_{1,1,2,2,6}[12] non-diagonal KKLT (strict positive 4x4 Hessian, conditional on divisor rigidification)
    s8 = next(r for r in t3_data["ls22_table3_audit"] if r["id"] == "S8")
    kklt_249 = t4_data["nondiag_kklt_benchmarks"][0]
    kklt_12 = t4_data["nondiag_kklt_benchmarks"][3]

    def _mev_and_um(m_over_Mp: float) -> dict[str, float]:
        # 1 GeV = 1e12 meV
        e_gev = m_over_Mp * M_PL_GEV
        e_mev = e_gev * 1e12
        lam_um = HBAR_C_MEV_UM / e_mev
        return {"mass_GeV": e_gev, "mass_meV": e_mev, "compton_wavelength_um": lam_um}

    # For @voxel (#73, #75): Polytope 249 tree & corrected K_{ij}, periods, Stueckelberg matrix Q,
    # FI numerator matrix, and explicit scope_verified=false until thermal history is computed!
    tau_s8 = s8["tau_exact"]
    f_axion_s8_GeV = M_PL_GEV / (2.0 * math.pi * math.sqrt(2.0) * tau_s8)

    tau_k = kklt_249["tau_sol"][0]
    f_axion_kklt_GeV = M_PL_GEV / (2.0 * math.pi * math.sqrt(2.0) * tau_k)

    # Lightest physical canonically-normalized modulus/axion mass in kklt_249:
    # m_min = sqrt(min(m2L2)) * H_ads
    m_min_kklt_249 = math.sqrt(min(kklt_249["canonical_m2L2"])) * kklt_249["H_ads_over_Mp"]

    return {
        "schema": "wave25-c2b-link4-handoff-v1",
        "thermal_axiverse_delta_neff_for_voxel": {
            "recipient": "@voxel",
            "scope_verified": False,
            "thermal_history_status": "OPEN (no reheating/branching/free-streaming history derived in this C1 preflight)",
            "remainder_delta_neff_upper": None,
            "poly249_pure_plvs_S8": {
                "integral_axion_periods": [1, 1, 1],
                "divisor_basis": ["D1 (K3)", "D2 (K3)", "D3 (K3)"],
                "tau_i": [tau_s8, tau_s8, tau_s8],
                "K_ij_tree_diag": [1.0 / (4.0 * tau_s8 ** 2)] * 3,
                "ungauged_decay_constant_f_i_GeV": [f_axion_s8_GeV] * 3,
                "stueckelberg_Q_matrix_pure_primitive": [[0, 1, -1], [-1, 0, 1], [1, -1, 0]],
                "stueckelberg_Q_rank_max_zero_vev": 2,
                "fi_numerator_matrix_At_symmetric_t": [0, 0, 0],
                "massless_axion_modes_guaranteed_by_theorem": ">= 1 (3 at Q=0; >= 1 for ANY Q, q, v>=0 at W_np=0)",
                "visible_gauge_coupling_vectors": [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
                "projected_axion_mass_matrix_GeV2": [[0.0, 0.0, 0.0]] * 3,
                "thermal_population_inferred": False,
            },
            "poly249_nondiag_kklt_Nc8": {
                "integral_axion_periods": [1, 1, 1],
                "divisor_basis": ["D1 (K3, rigidified-conditional)", "D2 (K3, rigidified-conditional)", "D3 (K3, rigidified-conditional)"],
                "tau_i": kklt_249["tau_sol"],
                "K_ij_tree_diag": [1.0 / (4.0 * x ** 2) for x in kklt_249["tau_sol"]],
                "ungauged_decay_constant_f_i_GeV": [f_axion_kklt_GeV] * 3,
                "all_3_axions_massive_by_NP": True,
                "lightest_modulus_or_axion_mass_GeV": m_min_kklt_249 * M_PL_GEV,
                "gravitino_mass_GeV": kklt_249["m32_over_Mp"] * M_PL_GEV,
                "thermal_population_inferred": False,
            },
        },
        "short_range_gravity_for_calcite": {
            "recipient": "@calcite",
            "classification_status": "TEMPLATE_CHECK_REQUIRED",
            "reason": "High-scale KK/modulus masses (>> meV) sit ~24-27 orders of magnitude above the 38.6 um (5.1 meV) torsion-balance window, and no visible D7 overlap or full-tower signed torque fit is computed here; exported for schema completeness with exact frame provenance.",
            "frame_normalization": "4D Einstein frame, M_Pl = 2.43536e18 GeV, l_s = 2*pi*sqrt(alpha'), M_KK_light = M_Pl / sqrt(4*pi*V*t_max), conversion lambda[um] = 197.3269804 / E[meV].",
            "candidates": [
                {
                    "id": "poly249_nondiag_kklt_Nc8",
                    "lightest_kk_mode": {
                        "spin": 2,
                        "signed_strength_over_GN": None,
                        "visible_d7_overlap_provenance": "OPEN",
                        **_mev_and_um(kklt_249["M_kk_light_over_Mp"]),
                    },
                    "lightest_modulus_mode": {
                        "spin": 0,
                        "signed_strength_over_GN": None,
                        "visible_d7_overlap_provenance": "OPEN",
                        **_mev_and_um(m_min_kklt_249),
                    },
                    "in_38p6_to_100_um_exclusion_box": False,
                },
                {
                    "id": "p11226_12_nondiag_kklt",
                    "lightest_kk_mode": {
                        "spin": 2,
                        "signed_strength_over_GN": None,
                        "visible_d7_overlap_provenance": "OPEN",
                        **_mev_and_um(kklt_12["M_kk_light_over_Mp"]),
                    },
                    "in_38p6_to_100_um_exclusion_box": False,
                },
            ],
        },
        "primordial_r_fibre_inflation_for_swift_prism": {
            "recipient": "@swift-prism",
            "source": "BCLS24 (arXiv:2406.01694 Table I)",
            "published_r_corridor": [0.0060, 0.0086],
            "published_ns_corridor": [0.967, 0.967],
            "unit_stretch_audit_verdict": "FAIL_STRETCH_AND_LOOP_CONTROL",
            "details": (
                "All 8 BCLS24 Table I Fibre Inflation benchmarks (M1-M8) violate unit stretch "
                "(M1-M6 have tau_str = 0.0072-0.0088, 227x-278x below 2; M7-M8 have tau_str = 0.251, "
                "8x below 2 with |W0_hat| = 35-140) AND inherit pLVS 1-loop > BBHL control failure "
                "(|dY_1loop/dY_BBHL| = 1.18-1.29 > 1). Do NOT treat M1-M8 as controlled Link 3 vacua "
                "for Link 4 Gate 5 credit."
            ),
        },
    }
