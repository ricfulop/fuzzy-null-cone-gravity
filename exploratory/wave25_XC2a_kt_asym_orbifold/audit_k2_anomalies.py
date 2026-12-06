"""Probe K2: Complete Table V (F1, F2) and Table VII (F5, F6) spectra and 4D Green-Schwarz anomaly universality."""

from __future__ import annotations

from fractions import Fraction
from itertools import product
from pathlib import Path
from typing import Any

from spectra import (
    F1_RADII_SQ,
    F1_SPECTRUM,
    F1_U1_BASIS,
    F2_RADII_SQ,
    F2_SPECTRUM,
    F2_U1_BASIS,
    F5_SPECTRUM,
    F6_SPECTRUM,
    MatterRow,
    frac_str,
    write_strict_json,
)

HERE = Path(__file__).resolve().parent


def _metric_inner(u: tuple[int, ...], v: tuple[int, ...], radii_sq: tuple[Fraction, ...]) -> Fraction:
    """Canonical U(1) basis inner product <u, v> = sum_a (u_a * v_a / r_a^2)."""
    return sum(Fraction(u[a] * v[a]) / radii_sq[a] for a in range(4))


def analyze_spectrum_anomalies(
    model_name: str,
    rows: tuple[MatterRow, ...],
    radii_sq: tuple[Fraction, ...],
    k_su5: int,
    k_hid: tuple[int, ...],
    hid_names: tuple[str, ...],
    u1_basis: dict[str, tuple[int, int, int, int]],
) -> dict[str, Any]:
    # 1. Chiral SU(5) counts and non-Abelian anomalies
    counts_su5 = {"24": 0, "10": 0, "10bar": 0, "5": 0, "5bar": 0}
    for r in rows:
        if r.su5_rep in counts_su5:
            counts_su5[r.su5_rep] += r.multiplicity * r.hid_dim()

    su5_cubic = sum(r.multiplicity * r.hid_dim() * r.su5_cubic_a() for r in rows)
    net_10 = counts_su5["10"] - counts_su5["10bar"]
    net_bar5 = counts_su5["5bar"] - counts_su5["5"]

    # Hidden non-Abelian anomaly checks (SU(3)^3 or SU(2) Witten even-doublet check)
    hid_nonabelian: dict[str, Any] = {}
    if hid_names == ("SU(3)_hid",):
        n3 = sum(r.multiplicity * r.su5_dim() for r in rows if r.hid_rep == "3")
        n3b = sum(r.multiplicity * r.su5_dim() for r in rows if r.hid_rep == "3bar")
        hid_nonabelian["SU(3)_hid"] = {
            "n_3": n3,
            "n_3bar": n3b,
            "cubic_anomaly": n3 - n3b,
            "anomaly_free": (n3 - n3b) == 0,
        }
    else:
        n2a = sum(r.multiplicity * r.su5_dim() * r.hid_dynkin_2t()[0] for r in rows)
        n2b = sum(r.multiplicity * r.su5_dim() * r.hid_dynkin_2t()[1] for r in rows)
        hid_nonabelian["SU(2)_a"] = {
            "doublet_count": n2a,
            "witten_even_doublets": (n2a % 2 == 0),
        }
        hid_nonabelian["SU(2)_b"] = {
            "doublet_count": n2b,
            "witten_even_doublets": (n2b % 2 == 0),
        }

    # 2. Linear gravitational and mixed G_i^2 U(1)_a traces
    # Exact GS relation: Tr(Q_a)/24 == (1/k_su5) * sum T(R_5) Q_a == (1/k_hid_j) * sum T(R_hid_j) Q_a
    tr_grav = [sum(r.total_chiral_dim() * r.charges[a] for r in rows) for a in range(4)]
    c_grav = [Fraction(tr_grav[a], 24) for a in range(4)]

    tr_su5_2t = [
        sum(r.multiplicity * r.hid_dim() * r.su5_dynkin_2t() * r.charges[a] for r in rows)
        for a in range(4)
    ]
    c_su5 = [Fraction(tr_su5_2t[a], 2 * k_su5) for a in range(4)]

    c_hid_list: list[list[Fraction]] = []
    for idx, kh in enumerate(k_hid):
        tr_h_2t = [
            sum(r.multiplicity * r.su5_dim() * r.hid_dynkin_2t()[idx] * r.charges[a] for r in rows)
            for a in range(4)
        ]
        c_hid_list.append([Fraction(tr_h_2t[a], 2 * kh) for a in range(4)])

    linear_gs_exact = (c_grav == c_su5) and all(ch == c_grav for ch in c_hid_list)

    # 3. All 20 cubic U(1)_a U(1)_b U(1)_c traces and exact GS universality ratio == 2
    # Universal formula: Tr(Q_a Q_b Q_c) = 2 * (c_a delta_bc / r_b^2 + c_b delta_ac / r_a^2 + c_c delta_ab / r_a^2)
    cubic_traces: dict[str, dict[str, Any]] = {}
    all_20_cubic_exact = True
    nonzero_cubic_count = 0
    for a in range(4):
        for b in range(a, 4):
            for c in range(b, 4):
                actual = Fraction(
                    sum(r.total_chiral_dim() * r.charges[a] * r.charges[b] * r.charges[c] for r in rows)
                )
                pred_half = (
                    (c_grav[a] / radii_sq[b] if b == c else Fraction(0))
                    + (c_grav[b] / radii_sq[a] if a == c else Fraction(0))
                    + (c_grav[c] / radii_sq[a] if a == b else Fraction(0))
                )
                predicted = 2 * pred_half
                ok = actual == predicted
                all_20_cubic_exact = all_20_cubic_exact and ok
                if actual != 0:
                    nonzero_cubic_count += 1
                key = f"{a+1},{b+1},{c+1}"
                cubic_traces[key] = {
                    "actual": frac_str(actual),
                    "predicted": frac_str(predicted),
                    "ratio_actual_over_half": frac_str(actual / pred_half) if pred_half != 0 else "0/0",
                    "exact_match": ok,
                }

    # 4. Verify canonical orthogonal U(1)^4 basis {Q_A, Q_free_1, Q_free_2, Q_free_3}
    basis_keys = ("Q_A", "Q_free_1", "Q_free_2", "Q_free_3")
    basis_vecs = [u1_basis[k] for k in basis_keys]
    pairwise_orthogonal = True
    for i in range(4):
        for j in range(i + 1, 4):
            if _metric_inner(basis_vecs[i], basis_vecs[j], radii_sq) != 0:
                pairwise_orthogonal = False

    # Verify Q_A is aligned with r_a^2 * Tr(Q_a) and all Q_free_i have Tr = Tr(G^2 Q) = Tr(Q^3) = 0
    raw_qa = [radii_sq[a] * tr_grav[a] for a in range(4)]
    qa_vec = u1_basis["Q_A"]
    # Check proportionality raw_qa == scale * qa_vec
    ratios = [raw_qa[a] / qa_vec[a] for a in range(4) if qa_vec[a] != 0]
    qa_aligned = (
        len(ratios) > 0
        and len(set(ratios)) == 1
        and all(raw_qa[a] == 0 for a in range(4) if qa_vec[a] == 0)
    )

    tr_qa = sum(r.total_chiral_dim() * sum(qa_vec[a] * r.charges[a] for a in range(4)) for r in rows)
    norm_sq_qa_hat = sum(radii_sq[a] * (tr_grav[a] ** 2) for a in range(4))
    free_checks: dict[str, dict[str, Any]] = {}
    all_free_anomaly_free = True
    for k in ("Q_free_1", "Q_free_2", "Q_free_3"):
        v = u1_basis[k]
        t1 = sum(r.total_chiral_dim() * sum(v[a] * r.charges[a] for a in range(4)) for r in rows)
        t3 = sum(r.total_chiral_dim() * (sum(v[a] * r.charges[a] for a in range(4)) ** 3) for r in rows)
        tsu5 = sum(
            r.multiplicity * r.hid_dim() * r.su5_dynkin_2t() * sum(v[a] * r.charges[a] for a in range(4))
            for r in rows
        )
        ok = (t1 == 0) and (t3 == 0) and (tsu5 == 0)
        all_free_anomaly_free = all_free_anomaly_free and ok
        free_checks[k] = {
            "vector": list(v),
            "norm_sq": frac_str(_metric_inner(v, v, radii_sq)),
            "tr_grav": t1,
            "tr_cubic": t3,
            "tr_su5_2t": tsu5,
            "anomaly_free": ok,
        }

    return {
        "model": model_name,
        "row_count": len(rows),
        "total_chiral_superfields": sum(r.total_chiral_dim() for r in rows),
        "su5_counts": counts_su5,
        "net_10_families": net_10,
        "net_bar5_families": net_bar5,
        "su5_cubic_anomaly": su5_cubic,
        "hidden_nonabelian": hid_nonabelian,
        "tr_grav": tr_grav,
        "c_grav_tr_over_24": [frac_str(x) for x in c_grav],
        "c_su5_tr_over_k": [frac_str(x) for x in c_su5],
        "c_hid_tr_over_k": {
            hid_names[i]: [frac_str(x) for x in c_hid_list[i]] for i in range(len(hid_names))
        },
        "linear_gs_universality_exact": linear_gs_exact,
        "cubic_u1_traces_checked": len(cubic_traces),
        "cubic_u1_nonzero_count": nonzero_cubic_count,
        "cubic_gs_universality_ratio_2_exact": all_20_cubic_exact,
        "cubic_traces": cubic_traces,
        "orthogonal_u1_basis": {
            "Q_A_vector": list(qa_vec),
            "Q_A_aligned_with_r2_TrQ": qa_aligned,
            "Q_A_norm_sq": frac_str(_metric_inner(qa_vec, qa_vec, radii_sq)),
            "Tr_Q_A": tr_qa,
            "Tr_Q_A_hat_norm_sq": frac_str(norm_sq_qa_hat),
            "pairwise_orthogonal": pairwise_orthogonal,
            "all_three_free_anomaly_free": all_free_anomaly_free,
            "free_generators": free_checks,
        },
    }


def verify_f1_su3_bar_uniqueness() -> dict[str, Any]:
    """Prove F1's 4 printed hidden-triplet rows have a unique SU(3)^3=0 bar assignment up to overall conjugation."""
    # Printed rows in Table V p. 25 for F1 hidden triplets:
    #   R0: 2(3_?, 1)(+3, -3, +1, 0)   [U]   mult=2
    #   R1: 1(3_?, 1)(0, 0, -4, 0)     [U]   mult=1
    #   R2: 1(3_?, 1)(+-3, -3, -1, 0)  [T2]  mult=2 (both +- signs belong to one printed SU(3) rep)
    #   R3: 1(3_?, 1)(-3, +3, +1, 0)   [T2]  mult=1
    mults = (2, 1, 2, 1)
    q3_vals = (1, -4, -1, 1)
    solutions = []
    for signs in product((1, -1), repeat=4):
        if sum(m * s for m, s in zip(mults, signs)) == 0:
            # Check SU(4) -> SU(3) x U(1)_3 center compatibility: s_i == q3_i (mod 3) or -q3_i (mod 3)
            matches_pos = all((q3 % 3) == (s % 3) for q3, s in zip(q3_vals, signs))
            matches_neg = all(((-q3) % 3) == (s % 3) for q3, s in zip(q3_vals, signs))
            solutions.append(
                {
                    "signs_R0_R1_R2_R3": list(signs),
                    "su4_center_compatible": matches_pos or matches_neg,
                    "matches_Q3_mod_3": matches_pos,
                }
            )
    su4_compatible = [sol for sol in solutions if sol["su4_center_compatible"]]
    # Check gauge-invariant trilinear/bilinear couplings under canonical (+1, -1, -1, +1) assignment:
    by_name = {r.name: r for r in F1_SPECTRUM}
    couplings = {
        "U_U_U_H3U_H3bU_SUmp": tuple(
            by_name["H3_U"].charges[a] + by_name["H3b_U"].charges[a] + by_name["SU_mp"].charges[a]
            for a in range(4)
        ),
        "U_T2_T2_H3bU_H3T2_ST2mp": tuple(
            by_name["H3b_U"].charges[a] + by_name["H3_T2"].charges[a] + by_name["ST2_mp"].charges[a]
            for a in range(4)
        ),
        "T2_T2_bare_H3bT2p_H3T2": tuple(
            by_name["H3b_T2p"].charges[a] + by_name["H3_T2"].charges[a] for a in range(4)
        ),
        "U_T2_T2_SU6_H3bT2m_H3T2": tuple(
            by_name["SU_6"].charges[a] + by_name["H3b_T2m"].charges[a] + by_name["H3_T2"].charges[a]
            for a in range(4)
        ),
    }
    return {
        "total_su3_cubic_zero_printed_row_solutions": len(solutions),
        "su4_center_and_coupling_unique_up_to_conjugation": len(su4_compatible) == 2,
        "canonical_signs_R0_R1_R2_R3": [1, -1, -1, 1],
        "all_solutions": solutions,
        "locked_gauge_invariant_couplings": {k: list(v) for k, v in couplings.items()},
        "all_locked_couplings_charge_zero": all(v == (0, 0, 0, 0) for v in couplings.values()),
    }


def run_k2_audit() -> dict[str, Any]:
    f1 = analyze_spectrum_anomalies("F1", F1_SPECTRUM, F1_RADII_SQ, 3, (1,), ("SU(3)_hid",), F1_U1_BASIS)
    f2 = analyze_spectrum_anomalies(
        "F2", F2_SPECTRUM, F2_RADII_SQ, 3, (1, 1), ("SU(2)_a", "SU(2)_b"), F2_U1_BASIS
    )
    f5 = analyze_spectrum_anomalies("F5", F5_SPECTRUM, F1_RADII_SQ, 3, (1,), ("SU(3)_hid",), F1_U1_BASIS)
    f6 = analyze_spectrum_anomalies(
        "F6", F6_SPECTRUM, F2_RADII_SQ, 3, (1, 1), ("SU(2)_a", "SU(2)_b"), F2_U1_BASIS
    )
    f1_bars = verify_f1_su3_bar_uniqueness()

    models = {"F1": f1, "F2": f2, "F5": f5, "F6": f6}
    all_ok = (
        all(
            m["net_10_families"] == 3
            and m["net_bar5_families"] == 3
            and m["su5_cubic_anomaly"] == 0
            and m["linear_gs_universality_exact"]
            and m["cubic_gs_universality_ratio_2_exact"]
            and m["orthogonal_u1_basis"]["Q_A_aligned_with_r2_TrQ"]
            and m["orthogonal_u1_basis"]["pairwise_orthogonal"]
            and m["orthogonal_u1_basis"]["all_three_free_anomaly_free"]
            for m in models.values()
        )
        and f1_bars["su4_center_and_coupling_unique_up_to_conjugation"]
        and f1_bars["all_locked_couplings_charge_zero"]
        and f1["hidden_nonabelian"]["SU(3)_hid"]["anomaly_free"]
        and f5["hidden_nonabelian"]["SU(3)_hid"]["anomaly_free"]
        and f2["hidden_nonabelian"]["SU(2)_a"]["witten_even_doublets"]
        and f2["hidden_nonabelian"]["SU(2)_b"]["witten_even_doublets"]
        and f6["hidden_nonabelian"]["SU(2)_a"]["witten_even_doublets"]
        and f6["hidden_nonabelian"]["SU(2)_b"]["witten_even_doublets"]
    )
    return {
        "schema": "wave25.XC2a.k2_gs_anomalies.v1",
        "probe": "K2_full_spectrum_gs_anomalies",
        "grade": "VERIFIED_PASS" if all_ok else "FAIL",
        "models": models,
        "f1_su3_bar_uniqueness": f1_bars,
    }


def main() -> None:
    result = run_k2_audit()
    out_path = HERE / "k2_gs_anomalies.json"
    digest = write_strict_json(out_path, result)
    print(f"K2 grade={result['grade']} models={list(result['models'].keys())} sha256={digest[:16]}")


if __name__ == "__main__":
    main()
