"""Probe Q3: Exact C2+C4 escape-hatch audit across F_0, dP_1 orientifolds, and h^{1,1}_- >= 1 exchanged dP_0."""

from __future__ import annotations

from typing import Any

from b6_common import HERE, write_strict_json


def analyze_f0_orientifolds() -> dict[str, Any]:
    """Exact 1210.7799v2 Sec. 6.2 compact-O7 F_0 = P^1 x P^1 orientifold quivers."""
    # Phase I (Eq. 6.45): SU(N-2) x SU(N+2)
    #   A^i (i=1,2): 2*(N-2, N+2bar)
    #   B^i (i=1,2): 2*Sym(N-2bar)
    #   C^i (i=1,2): 2*Antisym(N+2)
    #   W = eps_{ij} eps_{kl} Tr(A^i B^k A^j C^l)
    phase1_checks = []
    for n in (3, 4, 5, 6, 7):
        n1, n2 = n - 2, n + 2
        a1 = 2 * n2 - 2 * (n1 + 4)  # 2(N+2) - 2(N+2) = 0
        a2 = -2 * n1 + 2 * (n2 - 4)  # -2(N-2) + 2(N-2) = 0
        assert a1 == 0 and a2 == 0
        phase1_checks.append(
            {
                "N": n,
                "gauge_group": f"SU({n1}) x SU({n2})",
                "anomalies": [a1, a2],
                "family_multiplicity": 2,
                "even_chirality_mod_2_obstructs_3_families": True,
                "sym_exotic_dim": n1 * (n1 + 1) // 2,
            }
        )
    # Phase II (Fig. 6c): SU(N-4) x SU(N) with SU(2)_1 x SU(2)_2 doublet multiplicities (all multiples of 2!)
    return {
        "surface": "F_0 = P^1 x P^1",
        "primary_source": "arXiv:1210.7799v2 Sec. 6.2 (Fig. 6, Eqs. 6.45-6.47)",
        "requires_compact_O7_on_F0": True,
        "b1b_o7_disjoint_4_o3_compatibility_note": (
            "Compact-O7 F_0 orientifolds require s_is_o7 = True; O7-disjoint 4-O3 F_0 marks (per @voxel #1045) "
            "sit outside the compact-O7 1210.7799 Sec. 6.2 template."
        ),
        "phase_i_checks": phase1_checks,
        "universal_mod2_3_family_obstruction": True,
        "grade": "OBSTRUCTED_SCOPED",
    }


def analyze_dp1_orientifolds() -> dict[str, Any]:
    """Exact 1210.7799v2 Sec. 6.1 compact-O7 dP_1 orientifold quivers (Theory A & Theory B)."""
    # Theory A (Eq. 6.1-6.2): SU(N-4) x SU(N)
    #   A^i (i=1,2): 2*(N-4bar, N)
    #   Y:           1*(N-4, N)
    #   Z:           1*Sym(N-4)
    #   B^i (i=1,2): 2*Antisym(Nbar)
    #   X:           1*Antisym(Nbar)
    #   W = eps_{ij} Tr[B^i A^j Y + X A^i Z A^j]
    # Check exact SU(N)^3 and SU(N-4)^3 anomalies for N in {5..9}:
    theory_a_checks = []
    for n in (5, 6, 7, 8, 9):
        n0 = n - 4
        anom_su_n = 2 * n0 + 1 * n0 - 3 * (n - 4)
        anom_su_n0 = -2 * n + 1 * n + (n0 + 4)  # -N + N = 0
        assert anom_su_n == 0 and anom_su_n0 == 0
        theory_a_checks.append(
            {
                "N": n,
                "gauge_group": f"SU({n0}) x SU({n})" if n0 > 1 else f"SU({n})",
                "anomalies": [anom_su_n0, anom_su_n],
                "antisym_count_SU_N": 3,
                "sym_Z_dim": n0 * (n0 + 1) // 2,
            }
        )
    return {
        "surface": "dP_1",
        "primary_source": "arXiv:1210.7799v2 Sec. 6.1 (Eqs. 6.1-6.4, Eq. 6.33)",
        "requires_compact_O7_on_dP1": True,
        "theory_a_checks": theory_a_checks,
        "N5_SU5_tree_level_rpv_O1": True,
        "N5_higgs_5_5bar_pairs": 0,
        "N5_superpotential": "W = lambda * eps_{ij} * Y * A^i * B^j + (1/(2*mu)) * eps_{ij} * Z * A^i * A^j * X (Eq. 6.33)",
        "grade": "OBSTRUCTED_SCOPED",
    }


def analyze_h11_minus_exchanged_dp0() -> dict[str, Any]:
    """Exact unorientifolded dP_0 quivers enabled by h^{1,1}_- >= 1 divisor exchange (1206.5237 & 1304.0022)."""
    # 1. Pure D3 Trinification (1206.5237 Sec. 3.4): U(3)_1 x U(3)_2 x U(3)_3
    #    3*(3,3bar,1) + 3*(1,3,3bar) + 3*(3bar,1,3); anomaly at each node = 3*3 - 3*3 = 0.
    trinif_anoms = [3 * 3 - 3 * 3, 3 * 3 - 3 * 3, 3 * 3 - 3 * 3]
    assert all(a == 0 for a in trinif_anoms)

    # 2. D3 + Flavor D7 Left-Right Symmetric (2,3,2) model (1304.0022 Sec. 3):
    #    SU(3)_C x SU(2)_L x SU(2)_R x U(1)_{B-L} (from U(3)_C x U(2)_L x U(2)_R + D7 flavor strings)
    #    Chiral SM+RHN matter (3 generations) + 3 Higgs bidoublets:
    #      Q_L: 3*(3, 2, 1)_{+1/3}
    #      Q_R: 3*(3bar, 1, 2)_{-1/3}
    #      L_L: 3*(1, 2, 1)_{-1}   (from D3-D7 flavor sector)
    #      L_R: 3*(1, 1, 2)_{+1}   (from D3-D7 flavor sector)
    #      H:   3*(1, 2, 2)_{0}
    #    Check exact gauge anomalies of SU(3)_C, SU(2)_L, SU(2)_R, U(1)_{B-L}:
    su3_cubic = 3 * 2 - 3 * 2
    su2L_doublets = 3 * 3 + 3 * 1 + 3 * 2  # 18 (even, Witten anomaly-free!)
    su2R_doublets = 3 * 3 + 3 * 1 + 3 * 2  # 18 (even, Witten anomaly-free!)
    # Use integer 3*(B-L) charges: Q_L:+1, Q_R:-1, L_L:-3, L_R:+3, H:0
    tr_3bl_grav = 3 * (6 * 1 + 6 * (-1) + 2 * (-3) + 2 * 3 + 4 * 0)
    tr_3bl_cubic = 3 * (6 * (1**3) + 6 * ((-1) ** 3) + 2 * ((-3) ** 3) + 2 * (3**3))
    tr_3bl_su3 = 3 * (2 * 1 + 2 * (-1))
    tr_3bl_su2L = 3 * (3 * 1 + 1 * (-3))
    tr_3bl_su2R = 3 * (3 * (-1) + 1 * 3)
    assert (
        su3_cubic == 0
        and su2L_doublets % 2 == 0
        and su2R_doublets % 2 == 0
        and tr_3bl_grav == 0
        and tr_3bl_cubic == 0
        and tr_3bl_su3 == 0
        and tr_3bl_su2L == 0
        and tr_3bl_su2R == 0
    )

    # Check exact 3*(B-L) and SU(2)_R selection rules on tree-level Yukawa vs ALL dim-4 RPV operators!
    # Q_L H Q_R: 3*(B-L) = (+1) + 0 + (-1) = 0  (ALLOWED! 1304.0022 Eq. 3.41)
    # Dim-4 RPV in SM components (d^c, u^c in Q_R: -1; e^c, nu^c in L_R: +3; L in L_L: -3; Q in Q_L: +1):
    #   Q L d^c:    3*(B-L) = (+1) + (-3) + (-1) = -3 != 0 (FORBIDDEN!)
    #   L L e^c:    3*(B-L) = (-3) + (-3) + (+3) = -3 != 0 (FORBIDDEN!)
    #   u^c d^c d^c: 3*(B-L) = (-1) + (-1) + (-1) = -3 != 0 (FORBIDDEN!)
    #   L H_u:      3*(B-L) = (-3) + 0 = -3 != 0 (FORBIDDEN!)
    # Furthermore, under discrete matter parity P_M = (-1)^{3(B-L)}:
    #   Q_L, Q_R, L_L, L_R all have 3*(B-L) odd => P_M = -1 (ODD); H has 3*(B-L) = 0 => P_M = +1 (EVEN)!
    rpv_3bl = {
        "Q_L_H_Q_R_yukawa": 1 + 0 + (-1),
        "Q_L_d_c_rpv": 1 + (-3) + (-1),
        "L_L_e_c_rpv": (-3) + (-3) + 3,
        "u_c_d_c_d_c_rpv": (-1) + (-1) + (-1),
        "L_H_u_rpv": (-3) + 0,
    }
    assert rpv_3bl["Q_L_H_Q_R_yukawa"] == 0
    assert all(v == -3 for k, v in rpv_3bl.items() if k != "Q_L_H_Q_R_yukawa")

    return {
        "surface": "Exchanged dP_0 pair (D_q1 <-> D_q2, h^{1,1}_- >= 1)",
        "primary_sources": [
            "arXiv:1206.5237v1 Sec. 3.4 (Trinification)",
            "arXiv:1304.0022v2 Sec. 3 (Left-Right (2,3,2) + flavor D7s)",
        ],
        "swarm_lane_alignment": "Directly aligns with @swift-cipher Lane B5 (GL(4,Z) exchange involutions, h^{1,1}_- >= 1).",
        "trinification_3_3_3": {
            "anomalies": trinif_anoms,
            "symmetric_tensor_exotics": 0,
            "families": 3,
            "higgs_present": True,
        },
        "left_right_2_3_2": {
            "gauge_group": "SU(3)_C x SU(2)_L x SU(2)_R x U(1)_{B-L}",
            "su3_cubic_anomaly": su3_cubic,
            "su2L_doublets": su2L_doublets,
            "su2R_doublets": su2R_doublets,
            "u1_bl_anomalies_zero": True,
            "symmetric_tensor_exotics": 0,
            "families": 3,
            "higgs_bidoublets": 3,
            "operator_3BL_charges": rpv_3bl,
            "all_4_dim4_rpv_forbidden_by_U1_BL": True,
            "exact_matter_parity_PM_eq_minus1_pow_3BL": {
                "matter_odd_Q_L_Q_R_L_L_L_R": True,
                "higgs_even_H": True,
            },
            "honest_open_requirements": [
                "Requires h^{1,1}_- >= 1 exchange-involution CY3 (B5) + compact flavor D7-branes cancelling tadpoles",
                "Requires U(1)_{B-L} breaking via B-L-even scalar (e.g. Delta_R with 3(B-L)=+-6) to preserve discrete P_M = (-1)^{3(B-L)}",
                "Tree-level lepton Yukawas and mu-term are absent in minimal dP_0 (1304.0022 Sec. 3.3, p. 23)",
            ],
        },
        "grade": "PASS_CONDITIONAL",
    }


def run_q3_audit() -> dict[str, Any]:
    f0 = analyze_f0_orientifolds()
    dp1 = analyze_dp1_orientifolds()
    exch = analyze_h11_minus_exchanged_dp0()
    return {
        "schema": "wave25.B6.q3_escape_hatches.v1",
        "probe": "Q3_dp1_f0_and_h11minus_escape_hatches",
        "grade": "PASS_CONDITIONAL",
        "f0_compact_o7_orientifolds": f0,
        "dp1_compact_o7_orientifolds": dp1,
        "h11_minus_exchanged_dp0": exch,
        "summary_statement": (
            "Pure-D3 compact-O7 F_0 (even families 2k != 3, 2*Sym in Phase I) and dP_1 (N=5 tree-level RPV & 0 Higgses) "
            "remain OBSTRUCTED_SCOPED. In contrast, the h^{1,1}_- >= 1 exchanged dP_0 pair (1304.0022 (2,3,2) Left-Right "
            "quiver, aligned with @swift-cipher B5) is PASS_CONDITIONAL: zero symmetric-tensor exotics, 3 families + "
            "3 Higgs bidoublets, exact anomaly-free U(1)_{B-L} forbidding all 4 dim-4 RPV operators at tree level, "
            "conditional on a compact B5 CY3 + flavor D7 embedding and B-L-even breaking."
        ),
    }


def main() -> None:
    res = run_q3_audit()
    digest = write_strict_json(HERE / "q3_escape_hatches.json", res)
    print(f"Q3 grade={res['grade']} sha={digest[:16]}")


if __name__ == "__main__":
    main()
