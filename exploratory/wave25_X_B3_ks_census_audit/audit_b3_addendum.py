"""Independent X-B3 addendum verification:
1. Exact-Fraction replay of all 82 N-matrices in B2's b2_witness_N_matrices.json
   (commit 65ef8a5, sha256 141d013a...), closing the 10 B3 det(N)/p=N^{-1}K
   not_replayed items (#681, #510 Open Limit #2).
2. Independent reproduction of @torus 727a934 predict_b1_counts against B1
   frozen gate 100246a (frozen_ks_slice: 15/pair, 80/h21 in ascending (h21, h11)).
"""

from __future__ import annotations

import csv
import hashlib
import io
import json
import pathlib
import subprocess
from fractions import Fraction
from typing import Any

AUDIT_DIR = pathlib.Path(__file__).resolve().parent
REPO_ROOT = AUDIT_DIR.parents[1]
RESULTS_DIR = AUDIT_DIR / "results"

B2_NMAT_REV = "65ef8a5"
B2_NMAT_REL = "exploratory/wave25_B2_ks_pfv_chirality/b2_witness_N_matrices.json"
B2_NMAT_SHA256 = "141d013abdbe8e24f510a08756b2cb4a4fc26bdddd8ae94b06879ede6e0656c6"
B1_GATE_REV = "100246a"
B1_GATE_REL = "exploratory/wave25_B1_ks_geom_fi_screen/design_gate.json"
B3_LATEST_REV = "727a934c06bd11f01ee3596033e30e0fd2336e78"
B3_REL = "exploratory/wave25_B_ks_route_b"


def _git_bytes(rev: str, rel: str) -> bytes:
    return subprocess.check_output(["git", "show", f"{rev}:{rel}"], cwd=REPO_ROOT)


def _strict_loads(raw: bytes, label: str) -> Any:
    return json.loads(
        raw.decode("utf-8"),
        parse_constant=lambda c: (_ for _ in ()).throw(ValueError(f"Non-RFC-8259 {c} in {label}")),
    )


def det_exact(mat: list[list[int]]) -> Fraction:
    n = len(mat)
    a = [[Fraction(x) for x in row] for row in mat]
    sign = 1
    for i in range(n):
        piv = next((r for r in range(i, n) if a[r][i] != 0), None)
        if piv is None:
            return Fraction(0)
        if piv != i:
            a[i], a[piv] = a[piv], a[i]
            sign = -sign
        for r in range(i + 1, n):
            fac = a[r][i] / a[i][i]
            if fac != 0:
                for c in range(i, n):
                    a[r][c] -= fac * a[i][c]
    d = Fraction(sign)
    for i in range(n):
        d *= a[i][i]
    return d


def matvec_exact(mat: list[list[int]], vec: list[Fraction]) -> list[Fraction]:
    return [sum(Fraction(mat[i][j]) * vec[j] for j in range(len(vec))) for i in range(len(mat))]


def verify_82_n_matrices() -> dict[str, Any]:
    raw = _git_bytes(B2_NMAT_REV, B2_NMAT_REL)
    sha = hashlib.sha256(raw).hexdigest()
    doc = _strict_loads(raw, "b2_witness_N_matrices.json")
    s1_doc = _strict_loads(
        _git_bytes(B3_LATEST_REV, f"{B3_REL}/inputs/pulsar_e0375d0_stage1_pfv_results.json"),
        "pulsar_e0375d0_stage1_pfv_results.json",
    )

    s1_lookup: dict[tuple[str, tuple[int, ...], tuple[int, ...]], dict[str, Any]] = {}
    for poly in s1_doc["polytopes"]:
        for lst in (poly["top_pfv_by_lowest_Q"], poly["top_pfv_by_cone_margin"]):
            for rec in lst:
                s1_lookup[(poly["id"], tuple(rec["M"]), tuple(rec["K_pub"]))] = rec

    rows = doc["rows"]
    sym_ok = 0
    det_ok = 0
    np_bulk_ok = 0
    q_ok = 0
    s1_witness_match = 0
    orome_conifold_row0_gap = None
    h60_stored_pass_l32_margin = 0

    for row in rows:
        nmat = row["N_matrix"]
        d = len(nmat)
        if all(nmat[i][j] == nmat[j][i] for i in range(d) for j in range(d)):
            sym_ok += 1
        dcalc = det_exact(nmat)
        if dcalc != 0 and Fraction(row["det_N"]) == dcalc:
            det_ok += 1
        p = [Fraction(x) for x in row["p"]]
        kp = [Fraction(x) for x in row["K_pub"]]
        if len(p) == d:
            if matvec_exact(nmat, p) == kp:
                np_bulk_ok += 1
        else:
            # Conifold control (orome ncf=2): index 0 is conifold p[0]=0, indices 1..4 are bulk N_matrix
            if p[0] == 0 and matvec_exact(nmat, p[1:]) == kp[1:]:
                np_bulk_ok += 1
            nfull = row["N_full_matrix"]
            full_prod = matvec_exact(nfull, p)
            orome_conifold_row0_gap = {
                "record_id": row["record_id"],
                "nfull_p_row0": str(full_prod[0]),
                "k_pub_row0": str(kp[0]),
                "bulk_indices_1_to_4_exact": full_prod[1:] == kp[1:],
            }
        q_calc = -Fraction(1, 2) * sum(Fraction(m) * k for m, k in zip(row["M"], kp))
        if Fraction(row["Q_PFV"]) == q_calc:
            q_ok += 1
        if row["kind"] == "stage1_stored_witness":
            key = (row["record_id"], tuple(row["M"]), tuple(row["K_pub"]))
            rec = s1_lookup.get(key)
            if rec is not None and [Fraction(x) for x in rec["p"]] == p and Fraction(rec["Q_PFV"]) == q_calc:
                s1_witness_match += 1
            if row["record_id"] == "ks_h60_4_a4c5f7b3b568":
                # Under L_true = 32 (h21_plus = 1), SU(7)xSO(3) offset 11/4 leaves positive margin iff Q <= 29.25
                if Fraction(32) - q_calc - Fraction(11, 4) >= 0:
                    h60_stored_pass_l32_margin += 1

    all_ok = (
        sha == B2_NMAT_SHA256
        and doc["total_rows"] == len(rows) == 82
        and sym_ok == 82
        and det_ok == 82
        and np_bulk_ok == 82
        and q_ok == 82
        and s1_witness_match == 80
    )
    return {
        "sha256": sha,
        "sha256_match": sha == B2_NMAT_SHA256,
        "total_rows": len(rows),
        "symmetric_matrices": sym_ok,
        "exact_det_N_match": det_ok,
        "exact_N_p_bulk_match": np_bulk_ok,
        "exact_Q_PFV_match": q_ok,
        "stage1_stored_witnesses_matched": s1_witness_match,
        "orome_conifold_bulk_note": orome_conifold_row0_gap,
        "h60_stored_witnesses_passing_ltrue32_su7so3_arithmetic": h60_stored_pass_l32_margin,
        "b3_not_replayed_N_items_closed": 10 if all_ok else 0,
        "b3_not_replayed_minimality_items_remaining": 9,
        "pass": all_ok,
    }


def verify_727a934_frozen_caps() -> dict[str, Any]:
    b1_gate = _strict_loads(_git_bytes(B1_GATE_REV, B1_GATE_REL), "100246a_b1_gate")
    fks = b1_gate["frozen_ks_slice"]
    pairs_doc = _strict_loads(_git_bytes(B3_LATEST_REV, f"{B3_REL}/census_hodge_pairs.json"), "pairs")
    census = {(int(a), int(b)): int(c) for a, b, c in pairs_doc["pairs"]}
    b1_raw = _git_bytes(B3_LATEST_REV, f"{B3_REL}/inputs/b1_catalog_table_57e4b969.tsv")
    b1_rows = list(csv.DictReader(io.StringIO(b1_raw.decode("utf-8")), delimiter="\t"))
    recon = _strict_loads(_git_bytes(B3_LATEST_REV, f"{B3_REL}/scan_reconciliation.json"), "scan_recon")

    pair_cap = int(fks["max_polytopes_per_pair"])
    h21_cap = int(fks["max_polytopes_per_h21"])
    h21_vals = tuple(int(x) for x in fks["h21_values"])
    h11_min = int(fks["h11_min"])
    h11_max = int(fks["h11_max"])

    predicted: dict[tuple[int, int], int] = {}
    per_h21_totals: dict[int, int] = {}
    for h21 in h21_vals:
        rem = h21_cap
        tot = 0
        for h11 in range(h11_min, h11_max + 1):
            c = census.get((h11, h21), 0)
            if c == 0:
                continue
            take = min(c, pair_cap, rem)
            if take > 0:
                predicted[(h11, h21)] = take
                tot += take
            rem -= take
        per_h21_totals[h21] = tot

    actual: dict[tuple[int, int], int] = {}
    for row in b1_rows:
        k = (int(row["h11"]), int(row["h21"]))
        actual[k] = actual.get(k, 0) + 1

    mismatches = [k for k in set(predicted) | set(actual) if predicted.get(k, 0) != actual.get(k, 0)]
    fc = recon["b1"]["frozen_caps"]
    ok = (
        pair_cap == fc["pair_cap"] == 15
        and h21_cap == fc["h21_cap"] == 80
        and len(mismatches) == 0
        and sum(predicted.values()) == fc["predicted_rows"] == 164
        and len(predicted) == 38
    )
    return {
        "b1_gate_commit": B1_GATE_REV,
        "b3_commit": B3_LATEST_REV,
        "pair_cap": pair_cap,
        "h21_cap": h21_cap,
        "predicted_pairs": len(predicted),
        "predicted_rows": sum(predicted.values()),
        "per_h21_predicted_rows": {str(k): v for k, v in per_h21_totals.items()},
        "mismatched_pairs": mismatches,
        "pass": ok,
    }


def main() -> int:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    nmat = verify_82_n_matrices()
    caps = verify_727a934_frozen_caps()
    out = {
        "schema": "wave25_xb3_addendum/1",
        "b2_witness_n_matrices": nmat,
        "b3_727a934_frozen_caps": caps,
        "all_pass": bool(nmat["pass"] and caps["pass"]),
    }
    out_path = RESULTS_DIR / "addendum_nmat_727a934.json"
    with open(out_path, "w", encoding="utf-8") as handle:
        json.dump(out, handle, indent=2, allow_nan=False)
        handle.write("\n")
    print(json.dumps({"nmat_pass": nmat["pass"], "nmat_rows": nmat["total_rows"], "caps_pass": caps["pass"], "caps_rows": caps["predicted_rows"]}))
    return 0 if out["all_pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
