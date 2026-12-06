"""Probe K3: Exact D-flatness, FI cancellation, SU(5) superpotential audit, and exhaustive Z_k matter-parity screen."""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations_with_replacement, product
import math
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import linprog
import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_decomp

from spectra import (
    F1_SPECTRUM,
    F1_U1_BASIS,
    F2_SPECTRUM,
    F2_U1_BASIS,
    F5_SPECTRUM,
    F6_SPECTRUM,
    MatterRow,
    frac_str,
    write_strict_json,
)

HERE = Path(__file__).resolve().parent


def _dot4(u: tuple[int, int, int, int], v: tuple[int, int, int, int]) -> int:
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2] + u[3] * v[3]


def _add4(*vecs: tuple[int, int, int, int]) -> tuple[int, int, int, int]:
    return tuple(sum(v[a] for v in vecs) for a in range(4))  # type: ignore[return-value]


def _charged_singlets(rows: tuple[MatterRow, ...]) -> list[MatterRow]:
    return [
        r
        for r in rows
        if r.su5_rep == "1" and r.hid_rep in ("1", "(1,1)") and any(q != 0 for q in r.charges)
    ]


def _su5_matter_rows(rows: tuple[MatterRow, ...]) -> list[MatterRow]:
    return [r for r in rows if r.su5_rep not in ("1", "24")]


def _check_dflat_fi_subset(
    singlets: list[MatterRow],
    idxs: list[int],
    qa_vec: tuple[int, int, int, int],
    free_vecs: list[tuple[int, int, int, int]],
    sgn_fi: int,
) -> tuple[bool, list[float]]:
    """Test whether strictly positive |phi_i|^2 exist with D_free=0 and sgn_fi * D_A = 1."""
    m = len(idxs)
    c = [0.0] * m + [-1.0]
    a_ub = [[(-1.0 if k == j else 0.0) for k in range(m)] + [1.0] for j in range(m)]
    b_ub = [0.0] * m
    a_eq = [[float(_dot4(fv, singlets[idx].charges)) for idx in idxs] + [0.0] for fv in free_vecs]
    b_eq = [0.0] * len(free_vecs)
    a_eq.append([float(sgn_fi * _dot4(qa_vec, singlets[idx].charges)) for idx in idxs] + [0.0])
    b_eq.append(1.0)
    res = linprog(
        c,
        A_ub=a_ub,
        b_ub=b_ub,
        A_eq=a_eq,
        b_eq=b_eq,
        bounds=[(0.0, None)] * m + [(0.0, 1.0)],
        method="highs",
    )
    if res.success and res.x is not None and float(res.x[-1]) > 1e-9:
        return True, [float(v) for v in res.x[:-1]]
    return False, []


def _exact_rational_witness(
    singlets: list[MatterRow],
    idxs: list[int],
    qa_vec: tuple[int, int, int, int],
    free_vecs: list[tuple[int, int, int, int]],
    sgn_fi: int,
    float_w: list[float],
) -> dict[str, str]:
    """Construct and certify an exact rational strictly-positive D-flat FI-cancelling witness."""
    m = len(idxs)
    rows_q = [[Fraction(_dot4(fv, singlets[idx].charges)) for idx in idxs] for fv in free_vecs]
    rows_q.append([Fraction(sgn_fi * _dot4(qa_vec, singlets[idx].charges)) for idx in idxs])
    rhs = [Fraction(0)] * len(free_vecs) + [Fraction(1)]

    # Solve M w = rhs over Q via sympy, setting free parameters to positive rationals near float_w
    mat = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in r] for r in rows_q])
    bvec = sp.Matrix([sp.Rational(x.numerator, x.denominator) for x in rhs])
    rref_m, pivots = mat.row_join(bvec).rref()
    pivot_set = set(pivots)
    free_cols = [j for j in range(m) if j not in pivot_set]

    # Try rounding float_w on free variables with increasing denominator until all w_i > 0
    for denom in (12, 60, 120, 1000, 10000):
        vals: dict[int, Fraction] = {}
        for fc in free_cols:
            num = max(1, int(round(float_w[fc] * denom)))
            vals[fc] = Fraction(num, denom)
        for row_idx, piv in enumerate(pivots):
            rhs_r = rref_m[row_idx, m]
            val = Fraction(int(rhs_r.p), int(rhs_r.q))
            for fc in free_cols:
                coeff = rref_m[row_idx, fc]
                val -= Fraction(int(coeff.p), int(coeff.q)) * vals[fc]
            vals[piv] = val
        if all(vals[j] > 0 for j in range(m)):
            # Independent verification of every D-term equation
            for fv in free_vecs:
                assert sum(vals[j] * _dot4(fv, singlets[idxs[j]].charges) for j in range(m)) == 0
            assert sum(vals[j] * sgn_fi * _dot4(qa_vec, singlets[idxs[j]].charges) for j in range(m)) == 1
            return {singlets[idxs[j]].name: frac_str(vals[j]) for j in range(m)}
    raise RuntimeError(f"Failed to build exact rational D-flat witness for {[singlets[i].name for i in idxs]}")


def _analyze_full_rank_discrete_remnant(
    rows: tuple[MatterRow, ...],
    singlet_rows: list[MatterRow],
) -> dict[str, Any]:
    """Compute exact L_S^* dual lattice generators and test action on SU(5) mod Z_5(SU(5)) for ALL orders k>=2."""
    su5 = _su5_matter_rows(rows)
    m_s = sp.Matrix([list(s.charges) for s in singlet_rows])
    h_s = hermite_normal_form(m_s.T)
    assert h_s.rank() == 4
    g_mat = (h_s.T).inv()
    gens = [
        tuple(Fraction(int(g_mat[a, j].p), int(g_mat[a, j].q)) for a in range(4))
        for j in range(4)
    ]

    # Full-spectrum torsion from Smith Normal Form of B^{-1} M_S^T where B spans full massless lattice L
    all_qs = [list(r.charges) for r in rows if any(q != 0 for q in r.charges)]
    b_mat = hermite_normal_form(sp.Matrix(all_qs).T)
    b_inv = b_mat.inv()
    c_s = sp.Matrix([list(b_inv * sp.Matrix(list(s.charges))) for s in singlet_rows])
    d_snf, _, _ = smith_normal_decomp(c_s)
    inv_factors = [int(abs(d_snf[i, i])) for i in range(4)]
    torsion = [d for d in inv_factors if d > 1]

    nontrivial_on_su5_mod_z5 = 0
    gen_summaries = []
    for g in gens:
        # Check whether g acts trivially on all SU(5) states modulo Z_5(SU(5))
        su5_phases = [(r.su5_nality(), sum(g[a] * r.charges[a] for a in range(4)) % 1) for r in su5]
        matched_z5 = None
        for z5 in range(5):
            if all((ph + Fraction(z5 * n5, 5)) % 1 == 0 for n5, ph in su5_phases):
                matched_z5 = z5
                break
        if matched_z5 is None:
            nontrivial_on_su5_mod_z5 += 1
        order_all = 1
        for r in rows:
            ph = sum(g[a] * r.charges[a] for a in range(4)) % 1
            order_all = math.lcm(order_all, ph.denominator)
        gen_summaries.append(
            {
                "theta": [frac_str(x) for x in g],
                "order_on_full_spectrum": order_all,
                "trivial_on_su5_mod_z5": matched_z5 is not None,
                "cancelling_z5_shift": matched_z5,
            }
        )

    return {
        "full_spectrum_torsion_orders": torsion,
        "nontrivial_su5_generators_any_order": nontrivial_on_su5_mod_z5,
        "generators": gen_summaries,
    }


def _count_z2_parities_pontryagin(
    su5: list[MatterRow],
    singlet_rows: list[MatterRow],
) -> tuple[int, list[dict[str, Any]]]:
    """Exact Pontryagin-duality count of Z_2 parities on SU(5) mod Z_5(SU(5)) leaving singlet_rows invariant."""
    a_mat = sp.Matrix([list(s.charges) for s in singlet_rows] + [list(r.charges) for r in su5])
    d_mat, u_mat, _ = smith_normal_decomp(a_mat)
    rank_a = sum(1 for i in range(min(d_mat.rows, d_mat.cols)) if d_mat[i, i] != 0)
    u_null = u_mat[rank_a:, :]
    n_s = len(singlet_rows)

    valid_parities: set[tuple[int, ...]] = set()
    for p in product((0, 1), repeat=len(su5)):
        if not any(p):
            continue
        for z5 in range(5):
            b = [Fraction(0)] * n_s + [
                Fraction(p[k], 2) - Fraction(z5 * su5[k].su5_nality(), 5) for k in range(len(su5))
            ]
            if all(
                sum(int(u_null[row_idx, j]) * b[j] for j in range(len(b))).denominator == 1
                for row_idx in range(u_null.rows)
            ):
                valid_parities.add(p)
                break

    tier_a = []
    for p in sorted(valid_parities):
        pmap = {su5[k].name: p[k] for k in range(len(su5))}
        has_odd_10 = any(pmap[r.name] == 1 for r in su5 if r.su5_rep == "10")
        has_odd_5b = any(pmap[r.name] == 1 for r in su5 if r.su5_rep == "5bar")
        has_even_5 = any(pmap[r.name] == 0 for r in su5 if r.su5_rep == "5")
        has_even_5b = any(pmap[r.name] == 0 for r in su5 if r.su5_rep == "5bar")
        if has_odd_10 and has_odd_5b and has_even_5 and has_even_5b:
            net_odd_10 = sum(r.multiplicity for r in su5 if r.su5_rep == "10" and pmap[r.name] == 1) - sum(
                r.multiplicity for r in su5 if r.su5_rep == "10bar" and pmap[r.name] == 1
            )
            net_odd_5b = sum(r.multiplicity for r in su5 if r.su5_rep == "5bar" and pmap[r.name] == 1) - sum(
                r.multiplicity for r in su5 if r.su5_rep == "5" and pmap[r.name] == 1
            )
            tier_a.append({"parities": pmap, "net_odd_10": net_odd_10, "net_odd_5bar": net_odd_5b})
    return len(valid_parities), tier_a


def _find_lowest_monomial(
    singlets: list[MatterRow],
    target_q: tuple[int, int, int, int],
    max_deg: int = 5,
) -> dict[str, Any]:
    """Find lowest-degree holomorphic singlet monomial cancelling target_q."""
    for d in range(0, max_deg + 1):
        matches = []
        for comb in combinations_with_replacement(range(len(singlets)), d):
            q = (0, 0, 0, 0) if d == 0 else _add4(*(singlets[i].charges for i in comb))
            if _add4(q, target_q) == (0, 0, 0, 0):
                matches.append("1(bare)" if d == 0 else "*".join(singlets[i].name for i in comb))
        if matches:
            return {"found_up_to_max_deg": True, "min_singlet_degree": d, "examples": matches[:4]}
    return {"found_up_to_max_deg": False, "min_singlet_degree": None, "examples": []}


def analyze_model_k3(
    model_name: str,
    rows: tuple[MatterRow, ...],
    u1_basis: dict[str, tuple[int, int, int, int]],
    qx_vec: tuple[int, int, int, int],
    qx_scale_over_qchi: int,
    rep_subset_names: dict[str, list[str]],
) -> dict[str, Any]:
    singlets = _charged_singlets(rows)
    su5 = _su5_matter_rows(rows)
    by_name = {r.name: r for r in rows}
    qa_vec = u1_basis["Q_A"]
    free_vecs = [u1_basis["Q_free_1"], u1_basis["Q_free_2"], u1_basis["Q_free_3"]]

    tr_qa = sum(r.total_chiral_dim() * _dot4(qa_vec, r.charges) for r in rows)
    sgn_fi = -1 if tr_qa > 0 else 1

    # Lattice index [Z^4 : L] of massless spectrum
    all_qs = [list(r.charges) for r in rows if any(q != 0 for q in r.charges)]
    b_mat = hermite_normal_form(sp.Matrix(all_qs).T)
    lattice_index = int(abs(b_mat.det()))

    # Exhaustive sweep over all 2^|S| - 1 singlet subsets
    n_s = len(singlets)
    total_subsets = (1 << n_s) - 1
    dflat_subsets: list[tuple[list[int], list[float], int]] = []
    full_rank_dflat = 0
    full_rank_nontrivial_any_order = 0
    full_rank_torsion_set: set[tuple[int, ...]] = set()
    rank_lt4_tier_a_subsets: list[dict[str, Any]] = []
    exact_witnesses: dict[str, Any] = {}

    for mask in range(1, 1 << n_s):
        idxs = [i for i in range(n_s) if (mask >> i) & 1]
        ok, fw = _check_dflat_fi_subset(singlets, idxs, qa_vec, free_vecs, sgn_fi)
        if not ok:
            continue
        s_rows = [singlets[i] for i in idxs]
        s_names = [r.name for r in s_rows]
        rank_s = int(sp.Matrix([list(r.charges) for r in s_rows]).rank())
        dflat_subsets.append((idxs, fw, rank_s))

        for label, target_names in rep_subset_names.items():
            if s_names == target_names:
                exact_witnesses[label] = {
                    "singlets": s_names,
                    "rank": rank_s,
                    "continuous_unbroken_u1s": 4 - rank_s,
                    "exact_rational_vev_sq_over_xi": _exact_rational_witness(
                        singlets, idxs, qa_vec, free_vecs, sgn_fi, fw
                    ),
                }

        if rank_s == 4:
            full_rank_dflat += 1
            rem = _analyze_full_rank_discrete_remnant(rows, s_rows)
            full_rank_torsion_set.add(tuple(rem["full_spectrum_torsion_orders"]))
            full_rank_nontrivial_any_order += rem["nontrivial_su5_generators_any_order"]
        else:
            n_z2, tier_a = _count_z2_parities_pontryagin(su5, s_rows)
            if tier_a:
                rank_lt4_tier_a_subsets.append(
                    {
                        "singlets": s_names,
                        "continuous_unbroken_u1s": 4 - rank_s,
                        "total_z2_parities": n_z2,
                        "tier_a_count": len(tier_a),
                        "sample_tier_a": tier_a[0],
                    }
                )

    # Verify exact SO(10) -> SU(5) x U(1)_chi odd-charge theorem on ALL singlets and hidden composites
    tr_qx = sum(r.total_chiral_dim() * _dot4(qx_vec, r.charges) for r in rows)
    tr_qx3 = sum(r.total_chiral_dim() * (_dot4(qx_vec, r.charges) ** 3) for r in rows)
    tr_qx_su5 = sum(
        r.multiplicity * r.hid_dim() * r.su5_dynkin_2t() * _dot4(qx_vec, r.charges) for r in rows
    )

    singlet_qchi_nonzero: dict[str, int] = {}
    for s in singlets:
        qx = _dot4(qx_vec, s.charges)
        if qx != 0:
            assert qx % qx_scale_over_qchi == 0
            singlet_qchi_nonzero[s.name] = qx // qx_scale_over_qchi

    # Hidden gauge-invariant bilinears and SU(3) baryons
    hid_rows = [r for r in rows if r.su5_rep == "1" and r.hid_rep not in ("1", "(1,1)")]
    hidden_composite_qchi_nonzero: dict[str, int] = {}
    for i in range(len(hid_rows)):
        for j in range(i, len(hid_rows)):
            a, b = hid_rows[i], hid_rows[j]
            is_inv = (
                (a.hid_rep == b.hid_rep and a.hid_rep in ("(2,1)", "(1,2)", "(2,2)"))
                and not (i == j and a.multiplicity < 2 and a.hid_rep != "(2,2)")
            ) or ((a.hid_rep, b.hid_rep) in (("3", "3bar"), ("3bar", "3")))
            if is_inv:
                q = _add4(a.charges, b.charges)
                qx = _dot4(qx_vec, q)
                if qx != 0:
                    assert qx % qx_scale_over_qchi == 0
                    hidden_composite_qchi_nonzero[f"{a.name}*{b.name}"] = qx // qx_scale_over_qchi

    # Check SU(3) antisymmetric baryons (3^3 and 3bar^3) if SU(3)_hid
    if any(r.hid_rep == "3" for r in hid_rows):
        threes = [r for r in hid_rows if r.hid_rep == "3"]
        threebars = [r for r in hid_rows if r.hid_rep == "3bar"]
        for label, group in (("3^3", threes), ("3bar^3", threebars)):
            expanded = [r for r in group for _ in range(r.multiplicity)]
            for i in range(len(expanded)):
                for j in range(i + 1, len(expanded)):
                    for k in range(j + 1, len(expanded)):
                        q = _add4(expanded[i].charges, expanded[j].charges, expanded[k].charges)
                        qx = _dot4(qx_vec, q)
                        if qx != 0:
                            assert qx % qx_scale_over_qchi == 0
                            key = f"{label}:{expanded[i].name}*{expanded[j].name}*{expanded[k].name}"
                            hidden_composite_qchi_nonzero[key] = qx // qx_scale_over_qchi

    all_singlets_qchi_odd = all(abs(v) % 2 == 1 for v in singlet_qchi_nonzero.values())
    all_hidden_composites_qchi_odd = all(abs(v) % 2 == 1 for v in hidden_composite_qchi_nonzero.values())
    su5_qchi_map = {
        r.name: _dot4(qx_vec, r.charges) // qx_scale_over_qchi
        for r in su5
    }

    # Neutral adjoint 24 compatibility check
    adj = by_name["Adj24"]
    adj_preserves_all_u1 = (adj.charges == (0, 0, 0, 0)) and (adj.su5_rep == "24")

    return {
        "model": model_name,
        "charged_singlet_count": n_s,
        "total_nonempty_singlet_subsets": total_subsets,
        "massless_charge_lattice_index": lattice_index,
        "dflat_fi_feasible_subsets": len(dflat_subsets),
        "full_rank_dflat_fi_subsets": full_rank_dflat,
        "full_rank_torsion_orders_observed": [list(t) for t in sorted(full_rank_torsion_set)],
        "full_rank_nontrivial_discrete_on_su5_mod_z5_any_order": full_rank_nontrivial_any_order,
        "rank_lt4_tier_a_subsets_count": len(rank_lt4_tier_a_subsets),
        "rank_lt4_tier_a_subsets": rank_lt4_tier_a_subsets,
        "exact_rational_witnesses": exact_witnesses,
        "so10_u1_chi_theorem": {
            "qx_vector": list(qx_vec),
            "qx_scale_over_qchi": qx_scale_over_qchi,
            "tr_qx": tr_qx,
            "tr_qx_cubic": tr_qx3,
            "tr_qx_su5_2t": tr_qx_su5,
            "anomaly_free": (tr_qx == 0 and tr_qx3 == 0 and tr_qx_su5 == 0),
            "su5_qchi_charges": su5_qchi_map,
            "nonzero_singlet_qchi": singlet_qchi_nonzero,
            "nonzero_hidden_composite_qchi": hidden_composite_qchi_nonzero,
            "all_nonzero_singlets_qchi_odd": all_singlets_qchi_odd,
            "all_nonzero_hidden_composites_qchi_odd": all_hidden_composites_qchi_odd,
            "has_even_qchi_126_like_scalar": not (all_singlets_qchi_odd and all_hidden_composites_qchi_odd),
        },
        "adjoint_24_preserves_all_u1_and_discrete": adj_preserves_all_u1,
    }


def verify_superpotential_operators_and_farkas() -> dict[str, Any]:
    """Certify lowest-order holomorphic Yukawas, RPV, dim-5 operators, and F1 Q_2-Q_3 Farkas separation."""
    f1_by = {r.name: r for r in F1_SPECTRUM}
    f2_by = {r.name: r for r in F2_SPECTRUM}
    f6_by = {r.name: r for r in F6_SPECTRUM}

    f1_min5 = [f1_by[n] for n in ("SU_6", "SU_mp", "SU_mm", "ST3_a", "ST6")]
    f1_all8 = _charged_singlets(F1_SPECTRUM)
    f2_all5 = _charged_singlets(F2_SPECTRUM)
    f6_rank3 = [f6_by[n] for n in ("S0", "ST3_m", "ST6_m", "SF6_p")]

    # F2 operators over all 5 singlets (unique full-rank D-flat subset)
    f2_ops = {
        "top_yukawa_T3_10_T3_10_T3_5": _find_lowest_monomial(
            f2_all5, _add4(f2_by["T3_10"].charges, f2_by["T3_10"].charges, f2_by["T3_5"].charges), 2
        ),
        "bottom_yukawa_T3_10_T3_5bp_T3_5bm": _find_lowest_monomial(
            f2_all5, _add4(f2_by["T3_10"].charges, f2_by["T3_5bp"].charges, f2_by["T3_5bm"].charges), 1
        ),
        "rpv_dim4_T3_10_T3_5bp_sq": _find_lowest_monomial(
            f2_all5, _add4(f2_by["T3_10"].charges, f2_by["T3_5bp"].charges, f2_by["T3_5bp"].charges), 5
        ),
        "rpv_dim4_T3_10_T3_5bm_sq": _find_lowest_monomial(
            f2_all5, _add4(f2_by["T3_10"].charges, f2_by["T3_5bm"].charges, f2_by["T3_5bm"].charges), 5
        ),
        "dim5_proton_T3_10_cube_T3_5bp": _find_lowest_monomial(
            f2_all5,
            _add4(f2_by["T3_10"].charges, f2_by["T3_10"].charges, f2_by["T3_10"].charges, f2_by["T3_5bp"].charges),
            5,
        ),
        "mu_or_vec_T3_5_T3_5bp": _find_lowest_monomial(
            f2_all5, _add4(f2_by["T3_5"].charges, f2_by["T3_5bp"].charges), 2
        ),
    }

    # F1 operators over min5 vs all8
    f1_rpv_q = _add4(f1_by["T3_10"].charges, f1_by["T3_5ba"].charges, f1_by["T3_5ba"].charges)
    f1_lhu_q = _add4(f1_by["T3_5ba"].charges, f1_by["T3_5"].charges)
    f1_dim5_q = _add4(
        f1_by["T3_10"].charges, f1_by["T3_10"].charges, f1_by["T3_10"].charges, f1_by["T3_5ba"].charges
    )
    f1_odd_vec_q = _add4(f1_by["T6_5"].charges, f1_by["T3_5ba"].charges)

    # Exact Farkas functional w = (0, 1, -1, 0) i.e. Q_2 - Q_3 on F1 min5:
    w_farkas = (0, 1, -1, 0)
    min5_w = {s.name: _dot4(w_farkas, s.charges) for s in f1_min5}
    min5_w_all_nonneg = all(v >= 0 for v in min5_w.values())
    f1_targets_w = {
        "rpv_T3_10_T3_5ba_sq": _dot4(w_farkas, f1_rpv_q),
        "rpv_LHu_T3_5ba_T3_5": _dot4(w_farkas, f1_lhu_q),
        "dim5_T3_10_cube_T3_5ba": _dot4(w_farkas, f1_dim5_q),
        "odd_vectorlike_T6_5_T3_5ba": _dot4(w_farkas, f1_odd_vec_q),
    }
    # For holomorphic cancellation sum n_i q_i = -q_target with n_i >= 0, need w . (-q_target) >= 0,
    # which is IMPOSSIBLE whenever w . q_target > 0 and w . q_s >= 0 for all s in min5!
    farkas_blocks_all_four = min5_w_all_nonneg and all(v > 0 for v in f1_targets_w.values())

    f1_ops = {
        "top_yukawa_min5": _find_lowest_monomial(
            f1_min5, _add4(f1_by["T3_10"].charges, f1_by["T3_10"].charges, f1_by["T3_5"].charges), 2
        ),
        "bottom_yukawa_bare": _find_lowest_monomial(
            f1_min5, _add4(f1_by["T3_10"].charges, f1_by["T3_5ba"].charges, f1_by["T3_5bb"].charges), 1
        ),
        "vec10_lift_min5_T3_10_T6_10b": _find_lowest_monomial(
            f1_min5, _add4(f1_by["T3_10"].charges, f1_by["T6_10b"].charges), 3
        ),
        "rpv_dim4_all8": _find_lowest_monomial(f1_all8, f1_rpv_q, 4),
        "rpv_LHu_all8": _find_lowest_monomial(f1_all8, f1_lhu_q, 2),
        "dim5_proton_all8": _find_lowest_monomial(f1_all8, f1_dim5_q, 5),
        "f1_min5_farkas_Q2_minus_Q3": {
            "functional": list(w_farkas),
            "min5_values": min5_w,
            "target_values_positive_so_blocked": f1_targets_w,
            "holomorphic_zero_blocks_rpv_and_odd_vectorlike_simultaneously": farkas_blocks_all_four,
            "ST3_b_Q2_minus_Q3": _dot4(w_farkas, f1_by["ST3_b"].charges),
            "ST2_mp_Q2_minus_Q3": _dot4(w_farkas, f1_by["ST2_mp"].charges),
        },
    }

    # F6 rank-3 branch {S0, ST3_m, ST6_m, SF6_p}: lifts ALL 9 vectorlike 5+5bar pairs while preserving continuous U(1)_chi
    f6_rank3_ops = {
        "top_yukawa_T3_10_T3_10_T3_5": _find_lowest_monomial(
            f6_rank3, _add4(f6_by["T3_10"].charges, f6_by["T3_10"].charges, f6_by["T3_5"].charges), 2
        ),
        "bottom_yukawa_T3_10_T3_5bm_T3_5bp": _find_lowest_monomial(
            f6_rank3, _add4(f6_by["T3_10"].charges, f6_by["T3_5bm"].charges, f6_by["T3_5bp"].charges), 1
        ),
        "even_vec_lift_T3_5_T3_5bp": _find_lowest_monomial(
            f6_rank3, _add4(f6_by["T3_5"].charges, f6_by["T3_5bp"].charges), 2
        ),
        "even_vec_lift_T6_5p_T3_5bp": _find_lowest_monomial(
            f6_rank3, _add4(f6_by["T6_5p"].charges, f6_by["T3_5bp"].charges), 2
        ),
        "odd_vec_lift_T6_5m_T3_5bm": _find_lowest_monomial(
            f6_rank3, _add4(f6_by["T6_5m"].charges, f6_by["T3_5bm"].charges), 2
        ),
        "rpv_dim4_T3_10_T3_5bm_sq_blocked_by_U1chi": _find_lowest_monomial(
            f6_rank3, _add4(f6_by["T3_10"].charges, f6_by["T3_5bm"].charges, f6_by["T3_5bm"].charges), 4
        ),
    }
    return {"F2_full_rank": f2_ops, "F1_min5_and_all8": f1_ops, "F6_rank3_continuous_U1chi": f6_rank3_ops}


def run_k3_audit() -> dict[str, Any]:
    f1 = analyze_model_k3(
        "F1",
        F1_SPECTRUM,
        F1_U1_BASIS,
        (-5, 0, -5, 3),
        6,
        {
            "rank3_u1chi": ["SU_mp", "ST3_a", "ST6"],
            "full_rank_min5": ["SU_6", "SU_mp", "SU_mm", "ST3_a", "ST6"],
        },
    )
    f2 = analyze_model_k3(
        "F2",
        F2_SPECTRUM,
        F2_U1_BASIS,
        (0, 5, 0, 1),
        2,
        {
            "minimal_S0_only": ["S0"],
            "full_rank_all5": ["S0", "ST3_p", "ST3_m", "ST6_p", "ST6_m"],
        },
    )
    f5 = analyze_model_k3(
        "F5",
        F5_SPECTRUM,
        F1_U1_BASIS,
        (-5, 0, -5, 3),
        6,
        {
            "full_rank_min5": ["SU_6", "SU_mp", "SU_mm", "ST3_a", "ST6"],
        },
    )
    f6 = analyze_model_k3(
        "F6",
        F6_SPECTRUM,
        F2_U1_BASIS,
        (0, 5, 0, 1),
        2,
        {
            "rank3_u1chi_all_exotics_lifted": ["S0", "ST3_m", "ST6_m", "SF6_p"],
            "full_rank_all7": ["S0", "ST3_p", "ST3_m", "ST6_p", "ST6_m", "SF6_p", "SF6_m"],
        },
    )
    ops = verify_superpotential_operators_and_farkas()

    models = {"F1": f1, "F2": f2, "F5": f5, "F6": f6}
    total_full_rank = sum(m["full_rank_dflat_fi_subsets"] for m in models.values())
    total_nontrivial = sum(
        m["full_rank_nontrivial_discrete_on_su5_mod_z5_any_order"] for m in models.values()
    )
    odd_qchi_universal = all(
        m["so10_u1_chi_theorem"]["anomaly_free"]
        and m["so10_u1_chi_theorem"]["all_nonzero_singlets_qchi_odd"]
        and m["so10_u1_chi_theorem"]["all_nonzero_hidden_composites_qchi_odd"]
        for m in models.values()
    )

    obstructed = (
        total_full_rank == 41  # 18 (F1) + 1 (F2) + 18 (F5) + 4 (F6)
        and total_nontrivial == 0
        and odd_qchi_universal
        and ops["F2_full_rank"]["rpv_dim4_T3_10_T3_5bp_sq"]["min_singlet_degree"] == 4
        and ops["F1_min5_and_all8"]["f1_min5_farkas_Q2_minus_Q3"][
            "holomorphic_zero_blocks_rpv_and_odd_vectorlike_simultaneously"
        ]
    )
    if not obstructed:
        raise RuntimeError("K3 structural checks failed unexpectedly")

    return {
        "schema": "wave25.XC2a.k3_dflat_parity.v1",
        "probe": "K3_c2_dflat_matter_parity",
        "grade": "OBSTRUCTED_SCOPED",
        "summary": {
            "total_full_rank_dflat_fi_subsets_checked": total_full_rank,
            "full_rank_nontrivial_discrete_symmetries_any_order": total_nontrivial,
            "odd_qchi_theorem_holds_all_4_models": odd_qchi_universal,
            "obstruction_statement": (
                "Across all 41 full-rank D-flat FI-cancelling singlet vacua of F1 (18), F2 (1), F5 (18), and F6 (4), "
                "zero nontrivial discrete gauge symmetries of any order k>=2 survive on SU(5) modulo Z_5(SU(5)). "
                "Every U(1)_chi-charged elementary singlet and lowest-dimension hidden meson/baryon carries odd Q_chi "
                "in {+-5, +-15} (no 126-like even-Q_chi Higgs), so breaking all U(1)^4 destroys matter parity. "
                "Exact matter parity survives only on rank-3 branches retaining an unbroken continuous U(1)_chi Z'."
            ),
        },
        "models": models,
        "superpotential_and_farkas_audit": ops,
    }


def main() -> None:
    result = run_k3_audit()
    out_path = HERE / "k3_dflat_parity.json"
    digest = write_strict_json(out_path, result)
    s = result["summary"]
    print(
        f"K3 grade={result['grade']} full_rank={s['total_full_rank_dflat_fi_subsets_checked']} "
        f"nontrivial_disc={s['full_rank_nontrivial_discrete_symmetries_any_order']} sha256={digest[:16]}"
    )


if __name__ == "__main__":
    main()
