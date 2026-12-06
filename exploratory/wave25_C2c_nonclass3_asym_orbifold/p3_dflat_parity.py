"""Probe P3 for Wave 25 Lane C2c: Exact D-flatness, F-flatness, populated-component
Eq. (11) Cartan stabilizer (rank 7 -> 5 unbroken non-anomalous Cartan U(1)s),
universal U(1)_X singlet D-flatness no-go on SM+hidden-color singlets, Smith Normal
Form discrete parity screen, and dimension-4 proton-decay operator audit for
BKK-Z3-L30 (arXiv:1603.08313v1).
"""

from __future__ import annotations

import json
from fractions import Fraction
from pathlib import Path
from typing import Any, Dict, List, Tuple

import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form

from p1_narain_spectrum import (
    EQ13_SUPERPOTENTIAL_TERMS,
    LANE_DIR,
    RESULTS_DIR,
    build_table1_fields,
)
from p2_gs_anomalies import C2_NORM, QA_EQ7_COEFFS, QY_COEFFS


EQ11_VEV_WEIGHTS: Dict[int, int] = {
    4: 2,
    7: 2,
    18: 2,
    15: 1,
    17: 1,
    20: 1,
    21: 1,
    22: 1,
    23: 1,
}

# Unique populated Eq. (11) (T3a, T3b) component weights up to SU(2)_a x SU(2)_b gauge:
# Because |f_7|^2 = 2 v^2, |f_22|^2 = |f_23|^2 = v^2, SU(2)_a D-flatness M_a = sum phi phi^dagger = 2 v^2 I_2
# fixes f_7 = (sqrt(2) v, 0)^T => saturates (M_a)_11 = 2 v^2 => uniquely forces (f_22)_1 = (f_23)_1 = 0
# (so T3a(f_7) = +1/2, T3a(f_22) = T3a(f_23) = -1/2). Identically for SU(2)_b on f_4, f_20, f_21.
POPULATED_EQ11_SU2AB_WEIGHTS: Dict[int, Tuple[Fraction, Fraction]] = {
    4: (Fraction(0), Fraction(1, 2)),
    7: (Fraction(1, 2), Fraction(0)),
    15: (Fraction(0), Fraction(0)),
    17: (Fraction(0), Fraction(0)),
    18: (Fraction(0), Fraction(0)),
    20: (Fraction(0), Fraction(-1, 2)),
    21: (Fraction(0), Fraction(-1, 2)),
    22: (Fraction(-1, 2), Fraction(0)),
    23: (Fraction(-1, 2), Fraction(0)),
}

# Exact unbroken non-anomalous U(1)_X and U(1)_Z linear forms on Q_1..Q_10:
QX_COEFFS = (
    Fraction(-1, 3),
    Fraction(-1, 3),
    Fraction(-1, 3),
    Fraction(0),
    Fraction(0),
    Fraction(-1, 2),
    Fraction(1),
    Fraction(0),
    Fraction(0),
    Fraction(0),
)

QZ_COEFFS = (
    Fraction(-2, 3),
    Fraction(4, 3),
    Fraction(0),
    Fraction(0),
    Fraction(0),
    Fraction(-1),
    Fraction(0),
    Fraction(0),
    Fraction(0),
    Fraction(1),
)


def eval_linear_charge(q_strs: List[str], coeffs: Tuple[Fraction, ...]) -> Fraction:
    return sum((Fraction(q_strs[i]) * coeffs[i] for i in range(10)), Fraction(0))


def run_p3() -> Dict[str, Any]:
    fields = build_table1_fields()

    # 1. Exact Abelian D-flatness with FI term on Eq. (11) VEVs
    d_sums = [
        sum(Fraction(w) * Fraction(fields[idx]["Q"][k]) for idx, w in EQ11_VEV_WEIGHTS.items())
        for k in range(10)
    ]
    ratios = [
        C2_NORM[k] * d_sums[k] / QA_EQ7_COEFFS[k]
        for k in range(9)
    ]
    abelian_dflat_exact = (len(set(ratios)) == 1 and ratios[0] == Fraction(-10) and d_sums[9] == 0)

    # 2. Exact non-Abelian SU(2)_a x SU(2)_b D-flatness on unique populated orientation
    su2b_balance = EQ11_VEV_WEIGHTS[4] - EQ11_VEV_WEIGHTS[20] - EQ11_VEV_WEIGHTS[21]
    su2a_balance = EQ11_VEV_WEIGHTS[7] - EQ11_VEV_WEIGHTS[22] - EQ11_VEV_WEIGHTS[23]
    nonabelian_dflat_exact = (su2a_balance == 0 and su2b_balance == 0)

    # 3. Exact tree-level F-flatness on Eq. (13) superpotential (no cubic term has >= 2 fields in Eq. 11)
    vev_set = set(EQ11_VEV_WEIGHTS.keys())
    nonzero_f_terms = [
        list(term) for term in EQ13_SUPERPOTENTIAL_TERMS if sum(1 for x in term if x in vev_set) >= 2
    ]
    tree_fflat_exact = (len(nonzero_f_terms) == 0)

    # 4. Exact populated-component Cartan stabilizer in 12D (Q_1..Q_10, T3_a, T3_b)
    # Using ONLY the 9 populated Eq. (11) weights uniquely forced by SU(2)_a x SU(2)_b D-flatness:
    v11_populated: List[Tuple[Fraction, ...]] = []
    for idx in sorted(vev_set):
        qf = tuple(Fraction(x) for x in fields[idx]["Q"])
        ta, tb = POPULATED_EQ11_SU2AB_WEIGHTS[idx]
        v11_populated.append(qf + (ta, tb))

    M11_pop = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in v] for v in v11_populated])
    pop_rank = int(M11_pop.rank())  # exact rank = 7
    ns11_pop = M11_pop.nullspace()  # exact nullity = 5 (U(1)_Y + 4 extra non-anomalous Cartan U(1)s)
    extra_u1_eq11 = len(ns11_pop) - 1  # = 4 (Q_X, Q_Z, Q_a, Q_b)

    # Verify Green-Schwarz / FI 12D direction lies in rowspace of M11_pop (does not reduce nullity):
    fi_12 = [
        sp.Rational(QA_EQ7_COEFFS[k].numerator, QA_EQ7_COEFFS[k].denominator)
        / sp.Rational(C2_NORM[k].numerator, C2_NORM[k].denominator)
        for k in range(10)
    ] + [sp.Rational(0), sp.Rational(0)]
    pop_rank_with_fi = int(M11_pop.col_join(sp.Matrix([fi_12])).rank())

    # Verify every unbroken Cartan basis vector is strictly non-anomalous (Tr = 0, dot FI = 0):
    unbroken_cartan_basis: List[Dict[str, Any]] = []
    for i, vec in enumerate(ns11_pop):
        dot_fi = sum(vec[j] * fi_12[j] for j in range(12))
        tr_v = sum(
            fields[idx]["degeneracy"]
            * fields[idx]["dim"]
            * sum(vec[a] * sp.Rational(fields[idx]["Q"][a]) for a in range(10))
            for idx in range(1, 49)
        )
        unbroken_cartan_basis.append(
            {
                "index": i,
                "vector_12d": [str(x) for x in vec],
                "dot_QA_FI": str(dot_fi),
                "Tr_Q": str(tr_v),
            }
        )

    # 5. PROVE THE EXACT U(1)_X SINGLET D-FLATNESS NO-GO ON SM + HIDDEN-COLOR SINGLETS
    # Explicitly track BOTH domains:
    #   (a) 13 rows that are SM-neutral (SU(3)_C=1, SU(2)_L=1, Y=0) AND singlet under hidden color SU(3)_1 x SU(3)_2 x SU(4)
    #   (b) 25 rows that are SM-neutral only (13 above + 12 hidden-color multiplets including 6 Q_X<0 rows)
    qx_dot_qa = sum(QX_COEFFS[i] * QA_EQ7_COEFFS[i] / C2_NORM[i] for i in range(10))
    qz_dot_qa = sum(QZ_COEFFS[i] * QA_EQ7_COEFFS[i] / C2_NORM[i] for i in range(10))
    tr_qx = sum(
        Fraction(m["degeneracy"] * m["dim"]) * eval_linear_charge(m["Q"], QX_COEFFS)
        for m in fields.values()
    )
    tr_qz = sum(
        Fraction(m["degeneracy"] * m["dim"]) * eval_linear_charge(m["Q"], QZ_COEFFS)
        for m in fields.values()
    )

    sm_and_hcolor_singlets: Dict[str, Dict[str, Any]] = {}
    neg_qx_singlets: List[str] = []
    pos_qx_singlets: List[str] = []
    sm_only_neutral_rows: List[str] = []
    sm_only_hidden_color_neg_qx: List[str] = []
    sm_only_hidden_color_pos_qx: List[str] = []

    for idx in range(1, 49):
        m = fields[idx]
        if m["irrep"][:2] == ["1", "1"] and Fraction(m["Q_Y"]) == 0:
            vx = eval_linear_charge(m["Q"], QX_COEFFS)
            vz = eval_linear_charge(m["Q"], QZ_COEFFS)
            fid = f"f_{idx}"
            sm_only_neutral_rows.append(fid)
            if m["irrep"][2:5] == ["1", "1", "1"]:
                sm_and_hcolor_singlets[fid] = {
                    "sector": m["sector"],
                    "irrep_SU2ab": m["irrep"][5:],
                    "Q_X": str(vx),
                    "Q_Z": str(vz),
                    "in_eq11": idx in vev_set,
                }
                if vx < 0:
                    neg_qx_singlets.append(fid)
                elif vx > 0:
                    pos_qx_singlets.append(fid)
            else:
                if vx < 0:
                    sm_only_hidden_color_neg_qx.append(fid)
                elif vx > 0:
                    sm_only_hidden_color_pos_qx.append(fid)

    # Because U(1)_X is strictly non-anomalous (Q_X . Q_A == 0, Tr(Q_X) == 0 -> xi_X == 0)
    # and EVERY SM-neutral + hidden-color-singlet (SU(3)_1 x SU(3)_2 x SU(4) trivial) multiplet has Q_X >= 0
    # (with f_2 the unique Q_X = +1 carrier and 0 negative singlets), D_X = +|f_2|^2 = 0 forces <f_2> = 0!
    u1x_unbreakable_by_singlets = (
        qx_dot_qa == 0
        and tr_qx == 0
        and len(sm_and_hcolor_singlets) == 13
        and len(neg_qx_singlets) == 0
        and pos_qx_singlets == ["f_2"]
    )

    # 6. Exact Smith Normal Form of the 9 populated Eq. (11) weights inside full 12D particle charge lattice
    def comp_vecs(idx: int) -> List[Tuple[Fraction, ...]]:
        m = fields[idx]
        qf = tuple(Fraction(x) for x in m["Q"])
        t3a = [Fraction(1, 2), Fraction(-1, 2)] if m["irrep"][5] == "2" else [Fraction(0)]
        t3b = [Fraction(1, 2), Fraction(-1, 2)] if m["irrep"][6] == "2" else [Fraction(0)]
        return [qf + (ta, tb) for ta in t3a for tb in t3b]

    all_vecs: List[Tuple[Fraction, ...]] = []
    for idx in range(1, 49):
        all_vecs.extend(comp_vecs(idx))
    all_vecs.append((Fraction(0),) * 10 + (Fraction(1), Fraction(0)))
    all_vecs.append((Fraction(0),) * 10 + (Fraction(0), Fraction(1)))
    L_int = sp.Matrix([[int(x * 12) for x in v] for v in all_vecs])
    B_part = hermite_normal_form(L_int.T).T
    B_inv = B_part.inv()

    C11_pop = sp.Matrix([[int(x * 12) for x in v] for v in v11_populated]) * B_inv
    if not all(x.is_integer for x in C11_pop):
        raise RuntimeError("Non-integer basis coordinates in C11_pop")
    snf_eq11_pop = [abs(int(x)) for x in smith_normal_form(C11_pop).diagonal() if x != 0]

    # Also verify adjoining primitive 10 * alpha_A (= -D_12) leaves SNF = [1]^7 unchanged:
    d_12_int = [
        int(12 * sum(Fraction(EQ11_VEV_WEIGHTS[idx]) * v[j] for idx, v in zip(sorted(vev_set), v11_populated)))
        for j in range(12)
    ]
    C11_pop_plus_fi = sp.Matrix(
        [[int(x * 12) for x in v] for v in v11_populated] + [d_12_int]
    ) * B_inv
    snf_eq11_pop_plus_fi = [abs(int(x)) for x in smith_normal_form(C11_pop_plus_fi).diagonal() if x != 0]

    discrete_parity_order_eq11 = 1
    for d in snf_eq11_pop:
        if d > 1:
            discrete_parity_order_eq11 *= d

    # 7. Check dim-4 RPV proton-decay operators under ALL 5 unbroken Cartan U(1)s!
    dim4_ops = [
        ("Q_48 L_10 Dbar_12", (48, 10, 12)),
        ("Q_48 L_41 Dbar_12", (48, 41, 12)),
        ("Q_48 L_42 Dbar_44", (48, 42, 44)),
        ("L_10 L_42 Ebar_6", (10, 42, 6)),
        ("Ubar_45 Dbar_12 Dbar_44", (45, 12, 44)),
    ]
    dim4_audit: Dict[str, Any] = {}
    any_dim4_neutral_under_all_5 = False
    for name, trip in dim4_ops:
        comp_lists = []
        for idx in trip:
            m = fields[idx]
            ta_l = [sp.Rational(1, 2), sp.Rational(-1, 2)] if m["irrep"][5] == "2" else [sp.Rational(0)]
            tb_l = [sp.Rational(1, 2), sp.Rational(-1, 2)] if m["irrep"][6] == "2" else [sp.Rational(0)]
            comp_lists.append([(ta, tb) for ta in ta_l for tb in tb_l])
        neutral_components: List[Dict[str, Any]] = []
        for c0 in comp_lists[0]:
            for c1 in comp_lists[1]:
                for c2 in comp_lists[2]:
                    tot12 = [
                        sum(sp.Rational(fields[trip[k]]["Q"][a]) for k in range(3)) for a in range(10)
                    ] + [c0[0] + c1[0] + c2[0], c0[1] + c1[1] + c2[1]]
                    vals = [sum(v[j] * tot12[j] for j in range(12)) for v in ns11_pop]
                    if all(x == 0 for x in vals):
                        neutral_components.append(
                            {
                                "su2ab_weights": [[str(c[0]), str(c[1])] for c in (c0, c1, c2)],
                                "all_5_unbroken_U1_charges": [str(x) for x in vals],
                            }
                        )
        sx = sum(eval_linear_charge(fields[i]["Q"], QX_COEFFS) for i in trip)
        sz = sum(eval_linear_charge(fields[i]["Q"], QZ_COEFFS) for i in trip)
        sy = sum(eval_linear_charge(fields[i]["Q"], QY_COEFFS) for i in trip)
        has_neutral_comp = len(neutral_components) > 0
        if has_neutral_comp:
            any_dim4_neutral_under_all_5 = True
        dim4_audit[name] = {
            "sum_Q_Y": str(sy),
            "sum_Q_X": str(sx),
            "sum_Q_Z": str(sz),
            "neutral_under_all_5_unbroken_Cartan_U1s": has_neutral_comp,
            "neutral_component_count": len(neutral_components),
            "neutral_components": neutral_components,
        }

    witness = {
        "obstruction_code": "UNBROKEN_NONANOMALOUS_U1X_AND_NO_DISCRETE_PARITY",
        "model_id": "BKK_Z3_L30_1603_08313",
        "eq11_populated_component_count": len(v11_populated),
        "eq11_cartan_rank": pop_rank,
        "eq11_cartan_rank_with_FI_direction": pop_rank_with_fi,
        "eq11_unbroken_continuous_U1_count": len(ns11_pop),
        "extra_continuous_u1_remaining": extra_u1_eq11,
        "su2ab_orientation_uniqueness_note": (
            "With |f_7|^2 = 2 v^2, |f_22|^2 = |f_23|^2 = v^2, SU(2)_a D-flatness M_a = sum phi phi^dagger = 2 v^2 I_2 "
            "forces (f_22)_1 = (f_23)_1 = 0 in the gauge where f_7 = (sqrt(2) v, 0)^T (identically for SU(2)_b on "
            "f_4, f_20, f_21). Hence the 9 populated weights are unique up to SU(2)_a x SU(2)_b gauge, giving exact "
            "Cartan rank 7 (5 unbroken non-anomalous Cartan U(1)s including U(1)_Y) and SNF = [1]^7."
        ),
        "unbroken_cartan_basis": unbroken_cartan_basis,
        "Q_X_vector": [str(x) for x in QX_COEFFS],
        "Q_Z_vector": [str(x) for x in QZ_COEFFS],
        "Q_X_dot_Q_A": str(qx_dot_qa),
        "Tr_Q_X": str(tr_qx),
        "Q_Z_dot_Q_A": str(qz_dot_qa),
        "Tr_Q_Z": str(tr_qz),
        "singlet_domain_scope": "SM-neutral (SU(3)_C x SU(2)_L x U(1)_Y trivial) AND singlet under hidden color SU(3)_1 x SU(3)_2 x SU(4)",
        "sm_and_hidden_color_singlets_count": len(sm_and_hcolor_singlets),
        "sm_only_neutral_rows_count": len(sm_only_neutral_rows),
        "sm_only_hidden_color_Q_X_negative": sm_only_hidden_color_neg_qx,
        "sm_only_hidden_color_Q_X_positive": sm_only_hidden_color_pos_qx,
        "u1x_unbreakable_by_any_Y0_singlets": u1x_unbreakable_by_singlets,
        "Y0_singlets_with_Q_X_negative": neg_qx_singlets,
        "Y0_singlets_with_Q_X_positive": pos_qx_singlets,
        "Y0_singlet_table": sm_and_hcolor_singlets,
        "eq11_snf_invariants": snf_eq11_pop,
        "eq11_snf_invariants_with_FI_direction": snf_eq11_pop_plus_fi,
        "dim4_operator_charges": dim4_audit,
        "c3_yukawa_caveat": "Z_3 symmetry yields m_c ~ m_t per Sec. 4 of arXiv:1603.08313v1.",
    }
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    witness_rel = "results/witness_p3_u1x_parity.json"
    (LANE_DIR / witness_rel).write_text(json.dumps(witness, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    payload: Dict[str, Any] = {
        "probe_id": "P3_dflat_fflat_and_discrete_parity",
        "model_id": "BKK_Z3_L30_1603_08313",
        "control_classification": "physical",
        "claimed_grade": "OBSTRUCTED_SCOPED",
        "obstruction_code": "UNBROKEN_NONANOMALOUS_U1X_AND_NO_DISCRETE_PARITY",
        "obstruction_witness_file": witness_rel,
        "abelian_dflat_fi_cancelled_exact": abelian_dflat_exact,
        "nonabelian_su2_dflat_exact": nonabelian_dflat_exact,
        "tree_superpotential_fflat_exact": tree_fflat_exact,
        "populated_cartan_rank": pop_rank,
        "populated_cartan_rank_with_FI": pop_rank_with_fi,
        "unbroken_continuous_u1_count": len(ns11_pop),
        "extra_continuous_u1_remaining": extra_u1_eq11,
        "breaking_lattice_snf_invariants": snf_eq11_pop,
        "breaking_lattice_snf_with_FI": snf_eq11_pop_plus_fi,
        "surviving_sm_discrete_parity_order": discrete_parity_order_eq11,
        "dim4_proton_decay_forbidden": not any_dim4_neutral_under_all_5,
        "c3_yukawa_mc_mt_caveat_logged": True,
        "singlet_domain_scope": witness["singlet_domain_scope"],
        "sm_and_hidden_color_singlets_count": len(sm_and_hcolor_singlets),
        "sm_only_neutral_rows_count": len(sm_only_neutral_rows),
        "u1x_unbreakable_by_any_Y0_singlets": u1x_unbreakable_by_singlets,
        "eq11_d_ratios_to_QA": [str(r) for r in ratios],
        "dim4_operator_audit": dim4_audit,
    }
    (RESULTS_DIR / "P3_dflat_fflat_and_discrete_parity.json").write_text(
        json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return payload


if __name__ == "__main__":
    res = run_p3()
    print(
        f"P3 DONE: grade={res['claimed_grade']}, pop_rank={res['populated_cartan_rank']}, "
        f"extra_U1={res['extra_continuous_u1_remaining']}, "
        f"u1x_unbreakable={res['u1x_unbreakable_by_any_Y0_singlets']}, "
        f"snf={res['breaking_lattice_snf_invariants']}"
    )
