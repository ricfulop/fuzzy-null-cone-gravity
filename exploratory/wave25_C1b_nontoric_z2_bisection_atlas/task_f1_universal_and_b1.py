"""Task F1: Universal tau_{4,1} Chow-ring invariants, exact B1 benchmark reproduction,
and exact h^{1,1}(B) = 1 no-go proof for Wave 25 Lane C1b.
"""
from __future__ import annotations

from fractions import Fraction
import json
from pathlib import Path
from typing import Any

import base_evaluator as be
import tau41_universal as tu

LANE_DIR = Path(__file__).resolve().parent
RESULTS_DIR = LANE_DIR / "results"


def build_b1_benchmark() -> be.SmoothBaseSpec:
    """Exact @helix / X-C1-P4 benchmark B1 = Bl_{tilde Gamma_3} Bl_p P^3 (d=3 nodal cubic, m=2, g=0)."""
    F = Fraction
    tp = {
        (0, 0, 0): F(1),   # H^3 = 1
        (0, 2, 2): F(-3),  # H * G^2 = -3
        (1, 1, 1): F(1),   # S^3 = 1
        (1, 2, 2): F(-2),  # S * G^2 = -2
        (2, 2, 2): F(-6),  # G^3 = -deg(N) = -6
    }
    # Restriction iota^*: Pic(B1) -> Pic(dP2) = <h, E1, E2>, with Gram diag(1, -1, -1)
    # H|_S = 0; S|_S = -h; G|_S = E1 + E2
    # Check: b1|_S = (4H-2S-G)|_S = 2h - E1 - E2 (matches [2, 1, 1] in (-E1, -E2) convention)
    restrict_S = (
        (F(0), F(0), F(0)),     # H|_S = 0
        (F(-1), F(0), F(0)),    # S|_S = -h
        (F(0), F(1), F(1)),     # G|_S = E1 + E2
    )
    gram_S = (
        (F(1), F(0), F(0)),
        (F(0), F(-1), F(0)),
        (F(0), F(0), F(-1)),
    )
    # CH = 5K - 2B2 - 3S = 18H - 13S - 5G => CH|_S = 13h - 5E1 - 5E2
    # Split C1 = E1, C2 = 13h - 6E1 - 5E2
    return be.SmoothBaseSpec(
        name="B1_Bl_Gamma4_Bl_p_P3",
        family="benchmark_B1",
        basis_names=("H", "S", "G"),
        triple_products=tp,
        c2_dots=(F(9), F(2), F(8)),
        K_vec=(F(4), F(-2), F(-1)),
        S_vec=(F(0), F(1), F(0)),
        B2_vec=(F(1), F(0), F(0)),
        restrict_to_S=restrict_S,
        S_gram=gram_S,
        C1_S=(F(0), F(1), F(0)),
        C2_S=(F(13), F(-6), F(-5)),
        n_e6_on_C1=1,
        n_so12_on_C1=0,
        smooth_nontoric_base=True,
        zero_forced_fixed_components=False,  # P = H - S - G is forced fixed component of |gamma0|
        c4_effective=True,
        higgs_split_i6_yukawa_ok=True,
        ker_iota_star_minus2_exists=True,
        notes="@helix / X-C1-P4 benchmark (d=3 nodal cubic, m=2, g=0); B2 fixed component P|gamma0 and prime-1123 obstruction.",
    )


def prove_h11_eq_1_nogo() -> dict[str, Any]:
    """Exact algebraic no-go for h^{1,1}(B) = 1 smooth Fano 3-folds in tau_{4,1}."""
    # On any smooth Fano 3-fold B of Picard rank 1, Pic(B) = Z*H with H ample (H^3 = d > 0)
    # and Kbar_B = r*H (index r in {1, 2, 3, 4}).
    # Write S = s*H (s >= 1 effective), B2 = b*H.
    # 1. Genuine Z2 bisection requires c4 = 2*(B2 - S) = 2*(b - s)*H effective => b >= s >= 1.
    # 2. Flatness of tau_{4,1} requires S * Kbar_B * B2 = s * r * b * H^3 = 0.
    # Since s >= 1, r >= 1, b >= s >= 1, H^3 >= 1, we have S * Kbar_B * B2 >= 1 > 0 strictly.
    controls = []
    for name, r_idx, h3 in (
        ("P3", 4, 1),
        ("Q3", 3, 2),
        ("V3_cubic", 2, 3),
        ("V4_P5_22", 2, 4),
        ("V5_delPezzo", 2, 5),
    ):
        feasible = []
        for s in range(1, 5):
            for b in range(0, 6):
                c4_eff = (2 * (b - s) >= 0)
                flat = (s * r_idx * b * h3 == 0)
                if c4_eff and flat:
                    feasible.append((s, b))
        controls.append({
            "base": name,
            "index_r": r_idx,
            "H3": h3,
            "feasible_s_b_pairs": feasible,
            "min_flatness_product_when_c4_eff": 1 * r_idx * 1 * h3,
        })
    return {
        "proved": all(len(c["feasible_s_b_pairs"]) == 0 for c in controls),
        "algebraic_inequality": "b >= s >= 1, r >= 1, H^3 >= 1 => S.Kbar.B2 = s*r*b*H^3 >= r*H^3 >= 1 > 0",
        "controls": controls,
    }


def run_task_f1() -> dict[str, Any]:
    ring = tu.Tau41UniversalRing()
    univ_inv = ring.compute_universal_invariants()
    flux_tables = ring.compute_universal_flux_tables()

    b1 = build_b1_benchmark()
    b1_eval = be.evaluate_base_full(b1, univ_inv, flux_tables)

    # Verify exact match against frozen design_gate.json B1 expected values
    gate = json.loads((LANE_DIR / "design_gate.json").read_text(encoding="utf-8"))
    exp = gate["benchmark_b1_expected"]

    # Also verify universal chi(Y4) mod-24 identity on S.B2 = 0:
    # chi(Y4) = 12*K*C2 + 144*K^3 - 144*K^2*B2 + 72*K*B2^2 - 264*K^2*S + 162*K*S^2 - 30*S^3
    #           + 156*K*S*B2 - 30*S^2*B2 - 60*S*B2^2
    pi_c4 = univ_inv["pi_c4_universal"]
    expected_pi_c4 = {
        (3, 0, 0, 0): Fraction(144),
        (2, 0, 1, 0): Fraction(-144),
        (1, 0, 2, 0): Fraction(72),
        (2, 1, 0, 0): Fraction(-264),
        (1, 2, 0, 0): Fraction(162),
        (0, 3, 0, 0): Fraction(-30),
        (1, 1, 1, 0): Fraction(156),
        (0, 2, 1, 0): Fraction(-30),
        (0, 1, 2, 0): Fraction(-60),
        (1, 0, 0, 1): Fraction(12),
    }
    universal_chi_exact = (pi_c4 == expected_pi_c4)
    pi_c2_exact = (univ_inv["pi_c2_universal"] == {(1, 0, 0, 0): Fraction(12)})

    # Check S=0 smooth P^{1,1,2}[4] conifold control on B1: chi(X4) = 4176
    s0_poly = {k: v for k, v in pi_c4.items() if k[1] == 0}
    chi_x4_s0 = int(b1.eval_base_poly_deg3(s0_poly))

    # Check universal mod-24 divisibility of all non-(KS^2, S^3, S*B2) terms
    mod24_pure_SB2_zero = all(
        int(v) % 24 == 0
        for (pK, pS, pB2, pC2), v in pi_c4.items()
        if pB2 == 0 and (pK, pS) not in ((1, 2), (0, 3)) and pC2 == 0
    )

    b1_checks = {
        "kbar_cubed": int(Fraction(b1_eval["k_cubed"])) == exp["kbar_cubed"],
        "chi_y4": b1_eval["chi_y4"] == exp["chi_y4"],
        "chi_y4_over_24": b1_eval["chi_y4_over_24"] == exp["chi_y4_over_24"],
        "chi_x4_s0_control": chi_x4_s0 == 4176,
        "vertical_transversal_rank": b1_eval["vertical_transversal_rank"] == exp["vertical_transversal_rank"],
        "all_c2_vertical_even": b1_eval["all_c2_vertical_even"] is True,
        "c2_minimal_basis_zero_odd": b1_eval["c2_odd_pairings"] == 0 and b1_eval["vertical_total_pairs"] == 36,
        "fulton_node_excess_deg": b1_eval["fulton_node_excess_deg"] == exp["fulton_node_excess_deg"],
        "i6_node_pairing": b1_eval["i6_node_pairing"] == exp["i6_node_pairing"],
        "a_c1_squared": b1_eval["a_c1_squared"] == exp["a_c1_squared"],
        "det_k3": b1_eval["det_k3"] == exp["det_k3"],
        "g4_sq_alg": b1_eval["g4_sq_alg_min"] == exp["g4_sq_alg"],
        "n_d3": b1_eval["n_d3_max_no_hypercharge"] == exp["n_d3_without_hypercharge"],
        "n_e6": b1_eval["n_e6_total"] == exp["b1_n_e6"],
        "n_so12": b1_eval["n_so12_total"] == exp["b1_n_so12"],
        "n_su7": b1_eval["n_su7_total"] == exp["b1_n_su7"],
        "anomaly_all_zero": b1_eval["anomaly_all_zero"] is True,
        "gram_posdef": b1_eval["gram_posdef"] is True,
    }
    h11_nogo = prove_h11_eq_1_nogo()

    out = {
        "schema_version": "wave25_c1b_f1_v1",
        "fan_verification": {k: v for k, v in ring.fan_info.items() if k != "sr_generators"},
        "pi_c2_universal_str": tu.fmt_base_poly(univ_inv["pi_c2_universal"]),
        "pi_c4_universal_str": tu.fmt_base_poly(pi_c4),
        "pi_c4_universal_coeffs": {f"K{k[0]}_S{k[1]}_B2{k[2]}_C2{k[3]}": int(v) for k, v in sorted(pi_c4.items())},
        "universal_chi_exact": universal_chi_exact,
        "pi_c2_exact": pi_c2_exact,
        "mod24_theorem_SB2_zero_coeffs_div24": mod24_pure_SB2_zero,
        "chi_x4_s0_control_b1": chi_x4_s0,
        "b1_benchmark_eval": b1_eval,
        "b1_checks": b1_checks,
        "h11_eq_1_nogo": h11_nogo,
        "task_F1_summary": {
            "b1_kbar_cubed": int(Fraction(b1_eval["k_cubed"])),
            "b1_chi_y4": b1_eval["chi_y4"],
            "b1_det_k3": b1_eval["det_k3"],
            "b1_g4_sq_alg": b1_eval["g4_sq_alg_min"],
            "b1_n_d3": b1_eval["n_d3_max_no_hypercharge"],
            "b1_fulton_excess_deg": b1_eval["fulton_node_excess_deg"],
            "universal_chi_zero_residual": universal_chi_exact and pi_c2_exact and b1_checks["chi_y4"],
            "h11_eq_1_nogo_proved": h11_nogo["proved"],
        },
    }
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    (RESULTS_DIR / "f1_universal_and_b1.json").write_text(
        json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return out


if __name__ == "__main__":
    res = run_task_f1()
    print("UNIVERSAL pi_*(c2) =", res["pi_c2_universal_str"])
    print("UNIVERSAL chi(Y4) =", res["pi_c4_universal_str"])
    print("B1_EVAL:", json.dumps(res["b1_benchmark_eval"], indent=2))
    print("B1_CHECKS:", res["b1_checks"])
    print("H11_NOGO:", res["h11_eq_1_nogo"]["proved"])
