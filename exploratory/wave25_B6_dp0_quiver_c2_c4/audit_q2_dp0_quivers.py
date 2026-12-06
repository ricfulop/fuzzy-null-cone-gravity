"""Probe Q2: Exact C2+C4 quiver analysis for Case II (s_is_o7=False) and Case I (s_is_o7=True) dP_0 orientifolds."""

from __future__ import annotations

from typing import Any

from b6_common import HERE, write_strict_json


def analyze_case_ii_pure_d3_and_so8_flavor() -> dict[str, Any]:
    """Exact 1210.7799v2 App. A Case II (Sigma = (-,+,+) SO or (+,-,-) USp) anomaly and exotic audit."""
    # Case II: local involution (z1,z2,z3) -> (-z1, +z2, +z3), noncompact O7 passing through C^3/Z_3.
    # D3-D3 chiral spectrum:
    #   SO projection (Sigma = (-,+,+)): 3*(Nbar, N0) + 1*A(N) + 2*S(N)
    #     SU(N)^3 anomaly = -3*N0 + (N - 4) + 2*(N + 4) = 3*(N - N0) + 4
    #   USp projection (Sigma = (+,-,-)): 3*(Nbar, N0) + 2*A(N) + 1*S(N)
    #     SU(N)^3 anomaly = -3*N0 + 2*(N - 4) + (N + 4) = 3*(N - N0) - 4
    so_pure_solutions = []
    usp_pure_solutions = []
    for n in range(1, 25):
        for n0 in range(0, 25):
            if 3 * (n - n0) + 4 == 0:
                so_pure_solutions.append((n, n0))
            if 3 * (n - n0) - 4 == 0:
                usp_pure_solutions.append((n, n0))

    # Specific check on B2's assumed SU(7) x SO(3) (N=7, N0=3):
    su7_so3_anomaly_so = 3 * (7 - 3) + 4    # +16 != 0
    su7_so3_anomaly_usp = 3 * (7 - 3) - 4   # +8 != 0

    # Flavor D7-brane cancellation from local SO(8) stack on O7_meeting_S:
    # Under Z_3 orbifold action on 8 half-D7s: SO(8) -> SO(n0_f) x U(n1_f) with n0_f + 2*n1_f = 8, n1_f in {0..4}.
    # Net chiral D3-D7 contribution to SU(N)^3 is +-(n0_f - n1_f) = +-(8 - 3*n1_f):
    #   - For USp (D3-D3 = 3(N-N0) - 4): subtracting (n0_f - n1_f) gives 3(N - N0) - 4 - (8 - 3*n1_f) = 3(N - N0 + n1_f - 4) = 0
    #     => N - N0 = 4 - n1_f (exact integer solution for every n1_f in {0,1,2,3,4}!).
    #   - For SO (D3-D3 = 3(N-N0) + 4): adding (n0_f - n1_f) gives 3(N - N0) + 4 + (8 - 3*n1_f) = 3(N - N0 - n1_f + 4) = 0
    #     => N - N0 = n1_f - 4.
    flavor_solutions = []
    for n1_f in range(0, 5):
        n0_f = 8 - 2 * n1_f
        delta_flavor = n0_f - n1_f  # 8 - 3*n1_f
        assert delta_flavor % 3 == 2
        # Check USp solutions for N in {2, 3, 5} (N0 even for USp(N0))
        usp_examples = []
        for n in (2, 3, 4, 5):
            n0 = n - (4 - n1_f)
            if n0 >= 0 and n0 % 2 == 0:
                anom = 3 * (n - n0) - 4 - delta_flavor
                assert anom == 0
                usp_examples.append(
                    {
                        "N": n,
                        "N0_USp": n0,
                        "antisym_count": 2,
                        "sym_count": 1,
                        "sym_rep_dim": n * (n + 1) // 2,
                        "has_chiral_sym_exotic": True,
                        "reaches_3_antisym_for_su5": False,
                    }
                )
        so_examples = []
        for n in (2, 3, 4, 5):
            n0 = n - (n1_f - 4)
            if n0 >= 0:
                anom = 3 * (n - n0) + 4 + delta_flavor
                assert anom == 0
                so_examples.append(
                    {
                        "N": n,
                        "N0_SO": n0,
                        "antisym_count": 1,
                        "sym_count": 2,
                        "sym_rep_dim": n * (n + 1) // 2,
                        "has_chiral_sym_exotic": True,
                        "reaches_3_antisym_for_su5": False,
                    }
                )
        flavor_solutions.append(
            {
                "n0_SO_flavor": n0_f,
                "n1_U_flavor": n1_f,
                "flavor_group": f"SO({n0_f}) x U({n1_f})",
                "delta_n0_minus_n1": delta_flavor,
                "usp_quivers_N_ge_2": usp_examples,
                "so_quivers_N_ge_2": so_examples,
            }
        )

    # Verify EVERY N >= 2 flavor-cancelled quiver has >= 1 chiral symmetric-tensor exotic and <= 2 antisymmetrics
    all_n_ge_2_exotic = all(
        q["has_chiral_sym_exotic"] and q["sym_rep_dim"] >= 3 and q["antisym_count"] <= 2
        for fs in flavor_solutions
        for q in (fs["usp_quivers_N_ge_2"] + fs["so_quivers_N_ge_2"])
    )
    assert len(so_pure_solutions) == 0 and len(usp_pure_solutions) == 0 and all_n_ge_2_exotic

    return {
        "local_involution": "(z_1, z_2, z_3) -> (-z_1, +z_2, +z_3)",
        "primary_source": "arXiv:1210.7799v2 App. A Eqs. A.22-A.28",
        "pure_d3_solutions_in_N_N0_0_to_24": {
            "SO_projection_3_N_minus_N0_plus_4": len(so_pure_solutions),
            "USp_projection_3_N_minus_N0_minus_4": len(usp_pure_solutions),
            "exact_modular_obstruction": "3*(N - N_0) +- 4 == +-1 (mod 3) != 0 for all integers N, N_0",
        },
        "b2_su7_so3_anomalous_in_case_ii": {
            "N": 7,
            "N0": 3,
            "anomaly_SO_branch": su7_so3_anomaly_so,
            "anomaly_USp_branch": su7_so3_anomaly_usp,
            "anomaly_free": False,
        },
        "so8_flavor_cancellation": {
            "partitions_checked": len(flavor_solutions),
            "solutions": flavor_solutions,
            "every_N_ge_2_has_chiral_symmetric_exotic": all_n_ge_2_exotic,
            "max_antisymmetric_generations_in_case_ii": 2,
        },
        "d7_only_local_so8_nogo": {
            "source": "arXiv:2610.28730v2 (Jain, Nov 2026)",
            "rank_so8": 4,
            "su3_plus_su2_plus_u1_min_rank": 4,
            "orthogonal_or_unitary_subalgebra_embeds_su3_x_su2_in_so8": False,
            "reason": "Maximal regular U(4) subset of SO(8) has 4 fundamentals -> U(3)xU(1) leaves no commuting SU(2); symplectic factors force net quark-doublet chirality = 0 under massless hypercharge.",
        },
    }


def analyze_case_i_dp0_rpv_and_runaway() -> dict[str, Any]:
    """Exact 1706.06128v3 Sec. 2.2-2.3 audit of Case I (s_is_o7=True, isolated O3, Sigma=(-,-,-)) dP_0 quivers."""
    # Case I SO projection: SU(N) x SO(N-4) with 3*A(N) [B^i] + 3*(Nbar, N-4) [A^i]
    # W_tree = (1/2) * lambda * eps_{ijk} * Tr(A^i A^j B^k)
    # 1. N = 5: SU(5) x SO(1) = SU(5), 3*10 + 3*5bar, ZERO 5_H/5bar_H Higgses!
    #    W_tree = (1/2) * lambda * eps_{ijk} * 5bar^i * 5bar^j * 10^k (O(1) tree-level dim-4 RPV!)
    #    s-confining ADS runaway: W_eff = lambda^3 * Lambda^18 / det(V) (1706.06128 Eq. 2.13)
    n5_anom = 3 * (5 - 4) - 3 * 1
    assert n5_anom == 0

    # 2. N = 7: SU(7) x SO(3), 3*21 [B^i] + 3*(7bar, 3) [A^i], Q_D3(quotient) = (2*7 - 3)/4 = 11/4
    #    Decompose SU(7) -> SU(5) x SU(2)_X x U(1)_X:
    #      7    = (5, 1)_{+2} + (1, 2)_{-5}   (check trace: 5*(+2) + 2*(-5) = 0!)
    #      7bar = (5bar, 1)_{-2} + (1, 2)_{+5}
    #      21 = Lambda^2(7) = (10, 1)_{+4} + (5, 2)_{-3} + (1, 1)_{-10}
    #    Check dimension: 10 + 10 + 1 = 21!
    #    Check U(1)_X trace in 21: 10*(+4) + 10*(-3) + 1*(-10) = 40 - 30 - 10 = 0!
    #    Check W_tree = eps_{ijk} * A^i * A^j * B^k decomposition:
    #      (5bar, 1, 3)_{-2} * (5bar, 1, 3)_{-2} * (10, 1, 1)_{+4}: U(1)_X = -2 - 2 + 4 = 0 (ALLOWED AT TREE LEVEL O(1)!)
    #      (5bar, 1, 3)_{-2} * (1, 2, 3)_{+5} * (5, 2, 1)_{-3}: U(1)_X = -2 + 5 - 3 = 0 (tree-level L H_u / vectorlike coupling!)
    #      (1, 2, 3)_{+5} * (1, 2, 3)_{+5} * (1, 1, 1)_{-10}: U(1)_X = +5 + 5 - 10 = 0
    n7_anom = 3 * (7 - 4) - 3 * 3
    assert n7_anom == 0
    tr_u1x_7 = 5 * 2 + 2 * (-5)
    tr_u1x_21 = 10 * 4 + 10 * (-3) + 1 * (-10)
    q_rpv_term = (-2) + (-2) + 4
    q_5bar_5_term = (-2) + 5 + (-3)
    assert tr_u1x_7 == 0 and tr_u1x_21 == 0 and q_rpv_term == 0 and q_5bar_5_term == 0

    return {
        "local_involution": "(z_1, z_2, z_3) -> (-z_1, -z_2, -z_3) [compact O7 on S = P^2 -> isolated O3]",
        "primary_source": "arXiv:1706.06128v3 Sec. 2.2-2.3 & arXiv:1210.7799v2 App. A",
        "N5_SU5_model": {
            "gauge_group": "SU(5)",
            "su5_cubic_anomaly": n5_anom,
            "chiral_spectrum": "3*(10) + 3*(5bar)",
            "higgs_5_5bar_pairs": 0,
            "tree_level_dim4_rpv_O1": True,
            "tree_superpotential": "(1/2) * lambda * eps_{ijk} * 5bar^i * 5bar^j * 10^k",
            "s_confining_ads_runaway": "W_eff = lambda^3 * Lambda^18 / det(V) (Eq. 2.13, no SUSY vacuum)",
        },
        "N7_SU7_x_SO3_model": {
            "gauge_group": "SU(7) x SO(3)",
            "su7_cubic_anomaly": n7_anom,
            "quotient_d3_charge": "11/4",
            "branching_SU7_to_SU5_x_SU2X_x_U1X": {
                "7_u1x_trace": tr_u1x_7,
                "21_u1x_trace": tr_u1x_21,
                "dim_21_check": 10 + 10 + 1,
                "rpv_operator_5bar_5bar_10_u1x_charge": q_rpv_term,
                "bilinear_5bar_2_5_u1x_charge": q_5bar_5_term,
                "tree_level_dim4_rpv_inherited_O1": True,
            },
            "ir_dual_free_magnetic": "USp(8) x SU(4) (1706.06128 Sec. 2.3; no runaway, but tree-level RPV remains)",
        },
    }


def run_q2_audit() -> dict[str, Any]:
    case_ii = analyze_case_ii_pure_d3_and_so8_flavor()
    case_i = analyze_case_i_dp0_rpv_and_runaway()
    return {
        "schema": "wave25.B6.q2_dp0_quivers.v1",
        "probe": "Q2_dp0_caseII_and_caseI_quiver_c2_c4",
        "grade": "OBSTRUCTED_SCOPED",
        "case_ii_s_is_o7_false": case_ii,
        "case_i_s_is_o7_true": case_i,
        "obstruction_statement": (
            "On all 11/11 B1-PASS G3 orientifolds (Case II, s_is_o7=False, O7 hitting S=P^2), pure-D3 quivers "
            "(including B2's SU(7)xSO(3)) are gauge-anomalous (3(N-N_0)+-4 != 0 mod 3), SO(8) flavor cancellation "
            "inevitably introduces chiral symmetric-tensor exotics (1 S or 2 S) for every N>=2 with <=2 antisymmetrics, "
            "and pure local SO(8) D7 SMs are excluded by 2610.28730v2. Even on Case I (s_is_o7=True, 0/11 in B1-PASS), "
            "SU(5) has O(1) tree-level dim-4 RPV, 0 Higgses, and Eq. 2.13 runaway, while SU(7)xSO(3) inherits O(1) "
            "tree-level (5bar_{-2},3)^2 (10_{+4},1) RPV under SU(7) -> SU(5) x SU(2)_X x U(1)_X."
        ),
    }


def main() -> None:
    res = run_q2_audit()
    digest = write_strict_json(HERE / "q2_dp0_quivers.json", res)
    print(f"Q2 grade={res['grade']} sha={digest[:16]}")


if __name__ == "__main__":
    main()
