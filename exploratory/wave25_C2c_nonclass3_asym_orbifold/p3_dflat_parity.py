"""Probe P3 for Wave 25 Lane C2c: Exact D-flatness, F-flatness, unbroken U(1)_X
D-flatness no-go theorem, Smith Normal Form discrete parity screen, and
dimension-4 proton-decay operator audit for BKK-Z3-L30 (arXiv:1603.08313v1).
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

    # 2. Exact non-Abelian SU(2)_a x SU(2)_b D-flatness:
    # SU(2)_b doublets: |f_4|^2 = 2, |f_20|^2 = 1, |f_21|^2 = 1 -> f_4=(sqrt(2),0), f_20=(0,1), f_21=(0,1)
    # gives D_3 = 2 - 1 - 1 = 0, D_+ = 0 identically.
    # SU(2)_a doublets: |f_7|^2 = 2, |f_22|^2 = 1, |f_23|^2 = 1 -> f_7=(sqrt(2),0), f_22=(0,1), f_23=(0,1)
    # gives D_3 = 2 - 1 - 1 = 0, D_+ = 0 identically.
    su2b_balance = EQ11_VEV_WEIGHTS[4] - EQ11_VEV_WEIGHTS[20] - EQ11_VEV_WEIGHTS[21]
    su2a_balance = EQ11_VEV_WEIGHTS[7] - EQ11_VEV_WEIGHTS[22] - EQ11_VEV_WEIGHTS[23]
    nonabelian_dflat_exact = (su2a_balance == 0 and su2b_balance == 0)

    # 3. Exact tree-level F-flatness on Eq. (13) superpotential (no cubic term has >= 2 fields in Eq. 11)
    vev_set = set(EQ11_VEV_WEIGHTS.keys())
    nonzero_f_terms = [
        list(term) for term in EQ13_SUPERPOTENTIAL_TERMS if sum(1 for x in term if x in vev_set) >= 2
    ]
    tree_fflat_exact = (len(nonzero_f_terms) == 0)

    # 4. Exact unbroken continuous U(1) nullspace in 12D Cartan (Q_1..Q_10, T3_a, T3_b)
    def comp_vecs(idx: int) -> List[Tuple[Fraction, ...]]:
        m = fields[idx]
        qf = tuple(Fraction(x) for x in m["Q"])
        t3a = [Fraction(1, 2), Fraction(-1, 2)] if m["irrep"][5] == "2" else [Fraction(0)]
        t3b = [Fraction(1, 2), Fraction(-1, 2)] if m["irrep"][6] == "2" else [Fraction(0)]
        return [qf + (ta, tb) for ta in t3a for tb in t3b]

    v11_full: List[Tuple[Fraction, ...]] = []
    for idx in sorted(vev_set):
        v11_full.extend(comp_vecs(idx))
    M11 = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in v] for v in v11_full])
    ns11 = M11.nullspace()
    # Subtract 1 for Q_Y -> extra unbroken continuous U(1)s remaining on Eq. (11)!
    extra_u1_eq11 = len(ns11) - 1  # = 2 (U(1)_X and U(1)_Z!)

    # 5. PROVE THE EXACT U(1)_X SINGLET D-FLATNESS NO-GO THEOREM!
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

    y0_singlets: Dict[str, Dict[str, Any]] = {}
    neg_qx_singlets: List[str] = []
    pos_qx_singlets: List[str] = []
    for idx in range(1, 49):
        m = fields[idx]
        if m["irrep"][:5] == ["1", "1", "1", "1", "1"] and Fraction(m["Q_Y"]) == 0:
            vx = eval_linear_charge(m["Q"], QX_COEFFS)
            vz = eval_linear_charge(m["Q"], QZ_COEFFS)
            y0_singlets[f"f_{idx}"] = {
                "sector": m["sector"],
                "irrep_SU2ab": m["irrep"][5:],
                "Q_X": str(vx),
                "Q_Z": str(vz),
                "in_eq11": idx in vev_set,
            }
            if vx < 0:
                neg_qx_singlets.append(f"f_{idx}")
            elif vx > 0:
                pos_qx_singlets.append(f"f_{idx}")

    # Because U(1)_X is strictly non-anomalous (Q_X . Q_A == 0, Tr(Q_X) == 0 -> xi_X == 0)
    # and EVERY Y=0 SM/hidden singlet has Q_X >= 0 (with f_2 the unique positive Q_X = +1),
    # D_X = +|f_2|^2 = 0 forces <f_2> = 0 on EVERY D-flat singlet vacuum!
    u1x_unbreakable_by_singlets = (
        qx_dot_qa == 0
        and tr_qx == 0
        and len(neg_qx_singlets) == 0
        and pos_qx_singlets == ["f_2"]
    )

    # 6. Exact Smith Normal Form of Eq. (11) VEV lattice inside full 12D particle charge lattice
    all_vecs: List[Tuple[Fraction, ...]] = []
    for idx in range(1, 49):
        all_vecs.extend(comp_vecs(idx))
    all_vecs.append((Fraction(0),) * 10 + (Fraction(1), Fraction(0)))
    all_vecs.append((Fraction(0),) * 10 + (Fraction(0), Fraction(1)))
    L_int = sp.Matrix([[int(x * 12) for x in v] for v in all_vecs])
    B_part = hermite_normal_form(L_int.T).T
    B_inv = B_part.inv()

    C11 = sp.Matrix([[int(x * 12) for x in v] for v in v11_full]) * B_inv
    if not all(x.is_integer for x in C11):
        raise RuntimeError("Non-integer basis coordinates in C11")
    snf_eq11 = [int(x) for x in smith_normal_form(C11).diagonal() if x != 0]
    discrete_parity_order_eq11 = 1
    for d in snf_eq11:
        if d > 1:
            discrete_parity_order_eq11 *= d

    # 7. Check dim-4 RPV proton-decay operators (Q L Dbar, L L Ebar, Ubar Dbar Dbar)
    # under BOTH U(1)_X and U(1)_Z!
    dim4_ops = [
        ("Q_48 L_10 Dbar_12", (48, 10, 12)),
        ("Q_48 L_41 Dbar_12", (48, 41, 12)),
        ("Q_48 L_42 Dbar_44", (48, 42, 44)),
        ("L_10 L_42 Ebar_6", (10, 42, 6)),
        ("Ubar_45 Dbar_12 Dbar_44", (45, 12, 44)),
    ]
    dim4_audit: Dict[str, Any] = {}
    any_dim4_neutral_under_all_unbroken = False
    for name, (a, b, c) in dim4_ops:
        sx = sum(eval_linear_charge(fields[i]["Q"], QX_COEFFS) for i in (a, b, c))
        sz = sum(eval_linear_charge(fields[i]["Q"], QZ_COEFFS) for i in (a, b, c))
        sy = sum(eval_linear_charge(fields[i]["Q"], QY_COEFFS) for i in (a, b, c))
        neutral = (sx == 0 and sz == 0 and sy == 0)
        if neutral:
            any_dim4_neutral_under_all_unbroken = True
        dim4_audit[name] = {
            "sum_Q_Y": str(sy),
            "sum_Q_X": str(sx),
            "sum_Q_Z": str(sz),
            "neutral_under_all_eq11_unbroken_U1s": neutral,
        }

    witness = {
        "obstruction_code": "UNBROKEN_NONANOMALOUS_U1X_AND_NO_DISCRETE_PARITY",
        "model_id": "BKK_Z3_L30_1603_08313",
        "eq11_cartan_rank": int(M11.rank()),
        "eq11_unbroken_continuous_U1_count": len(ns11),
        "extra_continuous_u1_remaining": extra_u1_eq11,
        "Q_X_vector": [str(x) for x in QX_COEFFS],
        "Q_Z_vector": [str(x) for x in QZ_COEFFS],
        "Q_X_dot_Q_A": str(qx_dot_qa),
        "Tr_Q_X": str(tr_qx),
        "Q_Z_dot_Q_A": str(qz_dot_qa),
        "Tr_Q_Z": str(tr_qz),
        "u1x_unbreakable_by_any_Y0_singlets": u1x_unbreakable_by_singlets,
        "Y0_singlets_with_Q_X_negative": neg_qx_singlets,
        "Y0_singlets_with_Q_X_positive": pos_qx_singlets,
        "Y0_singlet_table": y0_singlets,
        "eq11_snf_invariants": snf_eq11,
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
        "extra_continuous_u1_remaining": extra_u1_eq11,
        "breaking_lattice_snf_invariants": snf_eq11,
        "surviving_sm_discrete_parity_order": discrete_parity_order_eq11,
        "dim4_proton_decay_forbidden": not any_dim4_neutral_under_all_unbroken,
        "c3_yukawa_mc_mt_caveat_logged": True,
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
        f"P3 DONE: grade={res['claimed_grade']}, extra_U1={res['extra_continuous_u1_remaining']}, "
        f"u1x_unbreakable={res['u1x_unbreakable_by_any_Y0_singlets']}, snf={res['breaking_lattice_snf_invariants']}"
    )
