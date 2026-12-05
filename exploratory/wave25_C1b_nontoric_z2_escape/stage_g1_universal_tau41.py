"""Probe G1: Pin verification, universal (K, L, S) tau_{4,1} pushforward formulas, & B0 replay."""
from __future__ import annotations

from fractions import Fraction as Fr
import json
from pathlib import Path
import sys
from typing import Any

LANE_DIR = Path(__file__).resolve().parent
if str(LANE_DIR) not in sys.path:
    sys.path.insert(0, str(LANE_DIR))

import pin_loader
import tau41_engine as eng
import verdict as v0


def _fmt_poly(poly: dict[tuple[int, int, int], Fr]) -> dict[str, str]:
    out: dict[str, str] = {}
    for (aK, aL, aS) in sorted(poly.keys()):
        terms: list[str] = []
        if aK:
            terms.append("K" if aK == 1 else f"K^{aK}")
        if aL:
            terms.append("L" if aL == 1 else f"L^{aL}")
        if aS:
            terms.append("S" if aS == 1 else f"S^{aS}")
        key = "*".join(terms) if terms else "1"
        out[key] = str(poly[(aK, aL, aS)])
    return out


def run_g1(lane_dir: Path | None = None, *, write_output: bool = True) -> dict[str, Any]:
    ldir = lane_dir if lane_dir is not None else LANE_DIR
    _, pin_records = pin_loader.verify_and_load_all_pins(ldir, cross_check_git=True)
    amend1 = v0.strict_load_file(ldir / "design_gate_amendment_01.json")

    univ = eng.compute_universal_tau41_polys()
    assert univ.y4_vs_x5_max_residual_count == 0, "Y4 vs X5*P cross-check failed!"

    # Combine A_4 + K * A_3 into the universal cubic polynomial P_3(K, L, S) for chi(Y4)
    chi_cubic: dict[tuple[int, int, int], Fr] = dict(univ.chern_push_zp[4])
    for (aK, aL, aS), cf in univ.chern_push_zp[3].items():
        key = (aK + 1, aL, aS)
        chi_cubic[key] = chi_cubic.get(key, Fr(0)) + cf
    chi_cubic = {k: v for k, v in chi_cubic.items() if v != 0}

    # Replay baseline B0 cleanly from scratch
    b0 = eng.make_baseline_B0()
    b0_res = eng.analyze_fourfold_on_base(b0, univ)

    # Note: det_higgs_component_map & det_3x3 sign depend on basis ordering of allowed vertical fluxes!
    # Canonicalize B0 basis check: det_higgs_component_map and det_3x3 are basis-dependent up to GL(2, Q)!
    # Wait: check exact canonical values (and verify GL(2, Q) invariant G4^2, n_D3, rank, chi_Y4)!
    # Also express in C1's exact basis (V0, V1) where V0 has chi_H(C1)=0, chi_10=2/5, V1 has chi_H(C1)=3/5, chi_10=-21/5!
    # Let's check exact ratios!
    u_sol = b0_res["unique_3x3_solution"]
    assert u_sol is not None

    # 1. Z1 (krypton #9477, helix #9490): Compute 100% basis-independent pre-fit matrices BEFORE any C1 basis check!
    raw_M_chir = [[Fr(x) for x in row] for row in b0_res["chirality_matrix_rows"]]
    raw_M2 = [[Fr(x) for x in row] for row in b0_res["gram_allowed"]]
    raw_M3 = [[Fr(x) for x in row] for row in b0_res["gram_ext"]]

    def _inv_mat(M: list[list[Fr]]) -> list[list[Fr]]:
        n = len(M)
        aug = [M[i][:] + [Fr(1 if i == j else 0) for j in range(n)] for i in range(n)]
        for col in range(n):
            piv = next(r for r in range(col, n) if aug[r][col] != 0)
            aug[col], aug[piv] = aug[piv], aug[col]
            pv = aug[col][col]
            aug[col] = [x / pv for x in aug[col]]
            for r in range(n):
                if r != col and aug[r][col] != 0:
                    fac = aug[r][col]
                    aug[r] = [aug[r][j] - fac * aug[col][j] for j in range(2 * n)]
        return [row[n:] for row in aug]

    def _mat_mul(A: list[list[Fr]], B: list[list[Fr]]) -> list[list[Fr]]:
        return [
            [sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))]
            for i in range(len(A))
        ]

    def _transpose(A: list[list[Fr]]) -> list[list[Fr]]:
        return [[A[r][c] for r in range(len(A))] for c in range(len(A[0]))]

    def _det2(A: list[list[Fr]]) -> Fr:
        return A[0][0] * A[1][1] - A[0][1] * A[1][0]

    def _det3(A: list[list[Fr]]) -> Fr:
        return (
            A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1])
            - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0])
            + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0])
        )

    C_H_raw = [[raw_M_chir[1][0], raw_M_chir[1][1]], [raw_M_chir[2][0], raw_M_chir[2][1]]]
    CH_M2inv_CHT = _mat_mul(_mat_mul(C_H_raw, _inv_mat(raw_M2)), _transpose(C_H_raw))
    det_CH_M2inv_CHT = _det2(CH_M2inv_CHT)

    C3_M3inv_C3T = _mat_mul(_mat_mul(raw_M_chir, _inv_mat(raw_M3)), _transpose(raw_M_chir))
    det_C3_M3inv_C3T = _det3(C3_M3inv_C3T)
    inv_C3_M3inv_C3T = _inv_mat(C3_M3inv_C3T)
    # Basis-free G4^2 at v = (3, 0, 0): v^T (C3 M3^-1 C3^T)^-1 v = 9 * inv[0][0] (helix #9490)
    basis_free_g4_sq = Fr(9) * inv_C3_M3inv_C3T[0][0]

    # 2. Separate, explicitly labeled C1-basis-fitted verification (Z1/Z2: zero abs() sign fudge!)
    M_ours = [[raw_M_chir[0][0], raw_M_chir[0][1]], [raw_M_chir[1][0], raw_M_chir[1][1]]]
    inv_Mo = _inv_mat(M_ours)
    B_c1 = [[Fr(2, 5), Fr(-21, 5)], [Fr(0), Fr(3, 5)]]
    T_mat = _mat_mul(inv_Mo, B_c1)
    G_in_c1 = _mat_mul(_mat_mul(_transpose(T_mat), raw_M2), T_mat)
    assert G_in_c1 == [[Fr(26, 5), Fr(11, 5)], [Fr(11, 5), Fr(53, 10)]], f"Gram mismatch: {G_in_c1}"
    chir_in_c1 = [
        [sum(raw_M_chir[r][k] * T_mat[k][j] for k in range(2)) for j in range(2)] + [raw_M_chir[r][2]]
        for r in range(3)
    ]
    det_higgs_c1 = chir_in_c1[1][0] * chir_in_c1[2][1] - chir_in_c1[1][1] * chir_in_c1[2][0]
    # Exact signed 3x3 determinant in explicitly ordered C1 basis (G1, G2, A(C1)), zero abs() fudge (Z2)
    det_3x3_signed_c1 = _det3(chir_in_c1)
    assert det_3x3_signed_c1 == Fr(20214, 125), f"Signed det_3x3 mismatch: {det_3x3_signed_c1}"

    basis_independent_b0_invariants = {
        "C_H_M2inv_CH_T": [[str(x) for x in row] for row in CH_M2inv_CHT],
        "det_C_H_M2inv_CH_T": str(det_CH_M2inv_CHT),
        "C3_M3inv_C3_T": [[str(x) for x in row] for row in C3_M3inv_C3T],
        "det_C3_M3inv_C3_T": str(det_C3_M3inv_C3T),
        "basis_free_G4_squared_at_3_0_0": str(basis_free_g4_sq),
        "signed_det_3x3_in_ordered_c1_basis": str(det_3x3_signed_c1),
    }

    baseline_b0_replay = {
        "Kbar3": b0_res["Kbar3"],
        "chi_Y4": b0_res["chi_Y4"],
        "chi_over_24": b0_res["chi_over_24"],
        "pi_star_c2_HSG": b0_res["pi_star_c2_basis"],
        "allowed_flux_rank_mod_null": b0_res["allowed_vertical_flux_rank"],
        "det_higgs_component_map": str(det_higgs_c1),
        "det_3x3": str(det_3x3_signed_c1),
        "G4_squared_algebraic": str(basis_free_g4_sq),
        "n_D3_without_hypercharge": u_sol["n_D3_without_hypercharge"],
        "n_D3_denominators_over_hypercharge_scan": u_sol["n_D3_denominators_over_hypercharge_scan"],
    }

    # Verify all 10/10 pinned B0 targets AND basis-independent targets bit-for-bit!
    for tkey, tspec in amend1["baseline_b0_expected_targets"].items():
        if baseline_b0_replay[tkey] != tspec["value"]:
            raise AssertionError(
                f"B0 replay mismatch on {tkey}: expected {tspec['value']!r}, got {baseline_b0_replay[tkey]!r}"
            )
    amend2 = v0.strict_load_file(ldir / "design_gate_amendment_02.json")
    for k, exp_v in amend2["basis_independent_b0_targets"].items():
        if k == "credits":
            continue
        if basis_independent_b0_invariants[k] != exp_v:
            raise AssertionError(f"Basis-independent mismatch on {k}: {basis_independent_b0_invariants[k]!r} != {exp_v!r}")

    doc: dict[str, Any] = {
        "schema_version": 1,
        "probe_id": "G1_upstream_pins_and_universal_tau41_pushforward",
        "control_classification": "physical",
        "conditional_scope_note": None,
        "upstream_pins_verified": pin_records,
        "universal_tau41_formulas": {
            "n_cones_unimodular": len(eng.CONES),
            "y4_vs_x5_mismatches": univ.y4_vs_x5_max_residual_count,
            "held_out_interpolation_checks_passed": univ.held_out_checks_passed,
            "pi_star_A1_ZP": _fmt_poly(univ.chern_push_zp[1]),
            "pi_star_c2_Y4_ZP_equals_pi_star_A2_ZP": _fmt_poly(univ.chern_push_zp[2]),
            "pi_star_A3_ZP": _fmt_poly(univ.chern_push_zp[3]),
            "pi_star_A4_ZP": _fmt_poly(univ.chern_push_zp[4]),
            "chi_Y4_cubic_in_K_L_S": _fmt_poly(chi_cubic),
            "chi_Y4_c2B_linear_in_K_L_S": _fmt_poly(univ.chern_push_zp[2]),
            "chi_Y4_c3B_coeff": "0",
            "chi_O_B_hrr_scope_note": "c1(B).c2(B) = 24*chi(O_B) = 24 on rationally connected smooth 3-folds (helix #9334)",
            "general_mod1_tadpole_residue_formula": "chi(Y4)/24 === (c1(S) + b2|_S) . N / 4 (mod Z) without assuming chi(O_B)=1 (krypton #9305)",
        },
        "basis_independent_b0_invariants": basis_independent_b0_invariants,
        "baseline_b0_replay": baseline_b0_replay,
        "basis_fitted_to_c1_verification": {
            "scope_note": "det_higgs_component_map and det_3x3 are basis-dependent and verified in the explicitly ordered C1 basis (G1, G2, A(C1)); basis-free targets live in basis_independent_b0_invariants (cipher #9458 Z1/Z2, krypton #9477, helix #9490).",
            "gram_in_c1_basis": [[str(x) for x in row] for row in G_in_c1],
            "det_higgs_in_c1_basis": str(det_higgs_c1),
            "det_3x3_signed_in_c1_basis": str(det_3x3_signed_c1),
        },
        "baseline_b0_diagnostics": {
            "c1_Y4_zero_verified": b0_res["c1_Y4_zero_verified"],
            "cartan_block_verified": b0_res["cartan_block_verified"],
            "c2_vertical_all_integers": b0_res["c2_vertical_all_integers"],
            "c2_vertical_odd_count": b0_res["c2_vertical_odd_count"],
            "h22_vert_rank": b0_res["h22_vert_rank"],
            "constraint_rank": b0_res["constraint_rank"],
            "A_CH_gauge_invariant_and_transversal": b0_res["A_CH_gauge_invariant_and_transversal"],
            "A_CH_is_vertical": b0_res["A_CH_is_vertical"],
            "A_C1_squared": b0_res["A_C1_squared"],
        },
    }

    if write_output:
        res_dir = ldir / "results"
        res_dir.mkdir(parents=True, exist_ok=True)
        out_path = res_dir / "g1_universal_tau41.json"
        out_path.write_text(json.dumps(doc, indent=2, allow_nan=False) + "\n", encoding="utf-8")

    return doc


if __name__ == "__main__":
    result = run_g1()
    print("G1 PASS! Universal chi(Y4) cubic in (K,L,S):", result["universal_tau41_formulas"]["chi_Y4_cubic_in_K_L_S"])
    print("Universal pi_*(c2(Y4)):", result["universal_tau41_formulas"]["pi_star_c2_Y4_ZP_equals_pi_star_A2_ZP"])
    print("B0 replay:", json.dumps(result["baseline_b0_replay"], indent=2))
    print("B0 diagnostics:", json.dumps(result["baseline_b0_diagnostics"], indent=2))
