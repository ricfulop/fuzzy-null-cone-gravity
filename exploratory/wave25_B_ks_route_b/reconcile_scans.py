"""Reconcile the Route b scans of B1 (prism) and B2 (pulsar) against the B3 census.

Pinned inputs, all in this folder:
  census_hodge_pairs.json                          B3 census: 30,108 pairs, 473,800,776 rows
  inputs/b1_catalog_table_57e4b969.tsv             B1 root catalogue (run 57e4b969, commit 58bd369)
  inputs/pulsar_e0375d0_stage1_pfv_results.json    B2 Stage 1 export (git blob 5ee79d6d)
  inputs/pulsar_79f0d31_b2_handoff.json            B2 handoff v2 (git blob 04ea14e8), the Lefschetz split
  inputs/prism_b1v2_b1_to_b2_handoff.json          B1 v2 handoff (sha256 142e3ff7), nine candidates
  inputs/prism_b1b_to_b2_handoff.json              B1b handoff (sha256 bbb78f42), five torsion-free candidates
  inputs/prism_b1b_handoff_summary.json            B1b lane summary (sha256 f115e2ba), the window scan count
  inputs/prism_b1b_sl4z_bridge_ks74_4_04.json      B1b SL(4,Z) bridge to pulsar's #1101 champion (sha256 d6fcedc1)
  inputs/prism_b1b_case1_p2_marks.json             B1b Case I P2 marks, eleven marks (sha256 f98c46a1, board #1420)

Writes scan_reconciliation.json (strict RFC-8259). Every count is exact. Favourability is not
computed: B1's favorable flag is read as recorded and B2's selection as exported. Coverage is
stated against catalogue rows only. Each B2 polytope carries its benchmark L beside the split
L_true that the handoff or a cited board post fixes; the benchmark remains the L_budget field. Each B2 entry also carries its scope: the L_budget label, the handoff's LCS status for the sign flip, and the all-even net margins at the benchmark and at L_true (board #818). The b1_v2 block checks prism's B1 v2 handoff against the census, the B1 table and two identities (board #968). The b1b block checks prism's B1b handoff, its window scan and its SL(4,Z) bridge (board #1121). The b1b_case1 block checks prism's Case I P2 marks against their census summary, the benchmark L, 4L = N_O3 + sum_chi_O7, the Case I signature, the S-locus and condenser identities and the pinned hashes (board #1420).

  python3 -I reconcile_scans.py           write scan_reconciliation.json
  python3 -I reconcile_scans.py --check   exit 1 when the committed file is not a fresh build
"""

from __future__ import annotations

import csv
import json
import os
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import replay_b2_stage1 as rb  # noqa: E402

CENSUS = os.path.join(HERE, "census_hodge_pairs.json")
B1_TABLE = os.path.join(HERE, "inputs", "b1_catalog_table_57e4b969.tsv")
B2_EXPORT = rb.INPUT
B1V2_HANDOFF = os.path.join(HERE, "inputs", "prism_b1v2_b1_to_b2_handoff.json")
OUT = os.path.join(HERE, "scan_reconciliation.json")

B1_TABLE_SHA256 = "f50159891dd0caba8d360cac89da317cb18ccb4c93a01fabfb3154c6b7b0d4df"
B1V2_HANDOFF_SHA256 = "142e3ff76f154ac7cb28faf4210bbea83fded77785b698a1e6d3461862aacd1b"
PRIMARY_WINDOW = {"h11_min": 2, "h12_max": 5}  # design_gate.json primary_window
B1_H21 = (2, 3, 4)  # small h21 in the B1 gate (steer 42)
B1_H11 = (15, 80)  # B1 G2 range (board post 203)
B2_CHAMPIONS = ("ks_h60_4_a4c5f7b3b568", "ks_h61_4_2f7f7313ad51")  # board post 409
B1V2_CHAMPIONS = ("KS_59_3_02", "KS_75_3_08")  # the two CERTIFIED_H3_MINUS candidates of prism's B1 v2 handoff (board #968)
B1B_HANDOFF = os.path.join(HERE, "inputs", "prism_b1b_to_b2_handoff.json")
B1B_SUMMARY = os.path.join(HERE, "inputs", "prism_b1b_handoff_summary.json")
B1B_BRIDGE = os.path.join(HERE, "inputs", "prism_b1b_sl4z_bridge_ks74_4_04.json")
B1B_HANDOFF_SHA256 = "bbb78f428d014a9a4d165ef5c48e52717ee0a07c2ded032a8f68343068faf1c8"
B1B_SUMMARY_SHA256 = "f115e2baf7e8b7d03b53939f5492efa261a7fc3d1857c0bca1f69e5d43fbeab3"
B1B_BRIDGE_SHA256 = "d6fcedc1a3d5d58a98e2e02cc1c60b0feef1c2e7e69bb12b5b8087b9b04b0a2e"
B1B_CASE1 = os.path.join(HERE, "inputs", "prism_b1b_case1_p2_marks.json")
B1B_CASE1_SHA256 = "f98c46a15ba48755bdc474f8b98c0d73c2f7e8e596674b0dd4fdf8de1b2ad3bb"
B1B_CHAMPIONS = ("B1B_SEED_58_4", "KS_74_4_04", "KS_74_4_05", "KS_74_4_28", "KS_74_4_29")  # prism's five torsion-free candidates (board #1121)
B1B_PAIR_CAP = 40  # prism's B1b report, open limit 3: the first 40 TU Wien entries per pair
B1B_WINDOW = [(h11, 4) for h11 in range(58, 81)] + [(h11, 3) for h11 in range(59, 81)]  # (h11, h21)
B1B_SEED = "B1B_SEED_58_4"  # prism's (58, 4) seed (board #1121)
# Prism's reported index and fans for the seed (board #1472, reply to #1424). Reported values, not pinned: the fans are
# checked against the pinned B1b handoff, and the rest is recorded beside them (see _seed_index_block).
SEED_REPORTED = {
    "one_based_index": 39,
    "rows_in_list": 39,
    "name": "KS_58_4_39",
    "lM_dual_points": 10,
    "verts_M": 8,
    "pts_N": 76,
    "favorable": True,
    "fans": {
        "P2": {"ray": 4, "fan_sha256": "17007c5288af7e61cb614c2c79d3f7ec94f1be5c9c069e311c01235fd3081930"},
        "F0": {"ray": 6, "fan_sha256": "5356200e6ab95215a7131d9bf5f6d29e223459752f554016e510e092239a81a5"},
    },
}
PULSAR_B1101_ID = "ks_h74_4_83725afcb6a8"  # pulsar's #1101 torsion-free champion; absent from the B2 and B1b data, named only as the source in prism's bridge
B1_PAIR_CAP = 15  # design_gate.json frozen_ks_slice.max_polytopes_per_pair (commit 100246a)
B1_H21_CAP = 80  # design_gate.json frozen_ks_slice.max_polytopes_per_h21 (commit 100246a)


def _in_window(h11: int, h12: int) -> bool:
    return h11 >= PRIMARY_WINDOW["h11_min"] and h12 <= PRIMARY_WINDOW["h12_max"]


def _benchmark(h11: int, h21: int) -> Fraction:
    """The Lefschetz benchmark (2 + h11 + h21) / 2 that B1 and B2 both print as L."""
    return Fraction(2 + h11 + h21, 2)


def _l_scope(split: dict) -> str:
    """The scope of a polytope's L in words: the benchmark, and the split if one is sourced."""
    base = "L_budget is the h21_plus = 0 benchmark"
    if split["h21_plus_exact"] is not None:
        return "%s; L_true = %s at h21_plus = %d (source: %s)." % (
            base, split["L_true_exact"], split["h21_plus_exact"], split["source"])
    if split["h21_plus_lower_bound"]:
        return "%s; L_true <= %s from h21_plus >= %d (source: %s)." % (
            base, split["L_true_upper_bound"], split["h21_plus_lower_bound"], split["source"])
    return "%s; no split established." % base


def _margin_scope(margin_at_l_true, l_true, lcs_status) -> str | None:
    """An all-even net margin at L_true is benchmark arithmetic unless B2 marks it LCS (board #818)."""
    if margin_at_l_true is None:
        return None
    status = lcs_status if lcs_status is not None else "not recorded in the pinned handoff"
    return ("%s at L_true = %s is benchmark arithmetic, not an LCS-admissible PFV result: the sign flip is %s "
            "in B2, and the restriction to the rank-8 H^3_- lattice is open (board #818)."
            % (margin_at_l_true, l_true, status))


def predict_b1_counts(census: dict, pair_cap: int = B1_PAIR_CAP, h21_cap: int = B1_H21_CAP) -> dict:
    """Rows per Hodge pair that the frozen B1 selection rules take from the census.

    Within each h21 in B1_H21, pairs are visited in ascending h11 over B1_H11. Each pair gives
    min(census rows, pair_cap) rows until the h21 total reaches h21_cap; later pairs give none.
    """
    predicted = {}
    for h21 in B1_H21:
        remaining = h21_cap
        for h11 in range(B1_H11[0], B1_H11[1] + 1):
            c = census.get((h11, h21), 0)
            if c == 0:
                continue
            take = min(c, pair_cap, remaining)
            if take:
                predicted[(h11, h21)] = take
            remaining -= take
    return predicted


def read_census_table(path: str = CENSUS) -> dict:
    doc = rb._strict_load(path)
    return {(int(a), int(b)): int(c) for a, b, c in doc["pairs"]}


def read_b1_rows(path: str = B1_TABLE) -> list:
    with open(path, "r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_b2_polytopes(path: str = B2_EXPORT) -> list:
    return rb._strict_load(path)["polytopes"]


def read_b1v2_handoff(path: str = B1V2_HANDOFF) -> dict:
    return rb._strict_load(path)


def _b1v2_block(census: dict, b1_rows: list, handoff: dict) -> dict:
    """Prism's B1 v2 handoff against the census and the pinned B1 table (board #968).

    The handoff's L_budget is the orientifold-sourced L = (N_O3 + sum_chi_O7) / 4. It equals the benchmark
    minus the candidate's h21_plus, so it is lower than the B1 table's benchmark L_budget wherever h21_plus > 0.
    The PFV counts, margins and torsion and LCS certificates that prism and pulsar report for the champions are
    not in the handoff and are not reproduced here.
    """
    by_id = {row["polytope_id"]: row for row in b1_rows}
    b1_count: dict = {}
    for row in b1_rows:
        key = (int(row["h11"]), int(row["h21"]))
        b1_count[key] = b1_count.get(key, 0) + 1
    entries = []
    for c in handoff["candidates"]:
        h11, h21 = rb._int(c["h11"]), rb._int(c["h21"])
        key = (h11, h21)
        rec = c["recommended_orientifold"]
        mirror = c["mirror_geometry"]
        bench = _benchmark(h11, h21)
        h21_plus = rb._int(c["h21_plus"])
        L = rb._frac(c["L_budget"])
        sum_chi = rb._int(rec["N_O3"]) + rb._int(rec["sum_chi_O7"])
        row = by_id.get(c["polytope_id"])
        entries.append({
            "id": c["polytope_id"],
            "h11": h11,
            "h21": h21,
            "h21_plus": h21_plus,
            "L_handoff": c["L_budget"],
            "L_benchmark": str(bench),
            "L_identity_holds": L == bench - h21_plus,
            "N_O3_plus_sum_chi_O7": sum_chi,
            "chi_identity_holds": 4 * L == sum_chi,
            "mirror_hodge_swap_holds": (rb._int(mirror["mirror_h11"]) == h21
                                        and rb._int(mirror["mirror_h21"]) == h11),
            "mirror_divisor_basis_elim_det": rb._int(mirror["divisor_basis_elim_det"]),
            "orientifold_flux_lattice_status": c["orientifold_flux_lattice_status"],
            "recommended_flux_lattice_status": rec["orientifold_flux_lattice_status"],
            "lefschetz_exact": rec["lefschetz_exact"],
            "mukai_fi_status": rec["mukai_fi"]["status"],
            "in_b1_table": row is not None,
            "b1_row_L_equals_benchmark": (rb._frac(row["L_budget"]) == bench) if row is not None else None,
            "b1_row_favorable": (row["favorable"] == "True") if row is not None else None,
            "census_rows_at_pair": census.get(key, 0),
            "b1_rows_at_pair": b1_count.get(key, 0),
            "pair_fully_scanned": key in b1_count and census.get(key, 0) == b1_count[key],
        })
    entries.sort(key=lambda e: e["id"])
    certified = sorted(e["id"] for e in entries if e["orientifold_flux_lattice_status"] == "CERTIFIED_H3_MINUS")
    return {
        "schema_version": handoff["schema_version"],
        "verdict": handoff["verdict"],
        "candidates": entries,
        "candidates_count_matches_handoff": len(entries) == rb._int(handoff["candidates_count"]),
        "certified_h3_minus": certified,
        "certified_count_matches_handoff": len(certified) == rb._int(handoff["certified_h3_minus_count"]),
        "champions_are_the_certified_pair": certified == sorted(B1V2_CHAMPIONS),
        "all_candidates_in_b1_table": all(e["in_b1_table"] for e in entries),
        "all_identities_hold": all(e["L_identity_holds"] and e["chi_identity_holds"] and e["mirror_hodge_swap_holds"]
                                   for e in entries),
        "not_reproduced_here": "PFV counts, margins and the torsion and LCS certificates reported for the champions",
    }


def read_b1b_handoff(path: str = B1B_HANDOFF) -> dict:
    return rb._strict_load(path)


def read_b1b_summary(path: str = B1B_SUMMARY) -> dict:
    return rb._strict_load(path)


def read_b1b_bridge(path: str = B1B_BRIDGE) -> dict:
    return rb._strict_load(path)


def read_b1b_case1(path: str = B1B_CASE1) -> dict:
    return rb._strict_load(path)


def _det(matrix: list) -> Fraction:
    """Exact determinant by Gaussian elimination over the rationals."""
    m = [[Fraction(x) for x in row] for row in matrix]
    det = Fraction(1)
    for i in range(len(m)):
        pivot = next((r for r in range(i, len(m)) if m[r][i] != 0), None)
        if pivot is None:
            return Fraction(0)
        if pivot != i:
            m[i], m[pivot] = m[pivot], m[i]
            det = -det
        det *= m[i][i]
        for r in range(i + 1, len(m)):
            factor = m[r][i] / m[i][i]
            m[r] = [a - factor * b for a, b in zip(m[r], m[i])]
    return det


def _inverse(matrix: list) -> list | None:
    """Exact inverse by Gauss-Jordan elimination over the rationals, or None when the matrix is singular."""
    n = len(matrix)
    m = [[Fraction(x) for x in row] + [Fraction(int(i == j)) for j in range(n)] for i, row in enumerate(matrix)]
    for i in range(n):
        pivot = next((r for r in range(i, n) if m[r][i] != 0), None)
        if pivot is None:
            return None
        m[i], m[pivot] = m[pivot], m[i]
        lead = m[i][i]
        m[i] = [x / lead for x in m[i]]
        for r in range(n):
            if r != i and m[r][i] != 0:
                factor = m[r][i]
                m[r] = [a - factor * b for a, b in zip(m[r], m[i])]
    return [row[n:] for row in m]


def _vec_mat(vec: list, matrix: list) -> list:
    """The row vector times the matrix, exactly: out[j] = sum over i of vec[i] * matrix[i][j]."""
    return [sum(vec[i] * matrix[i][j] for i in range(len(vec))) for j in range(len(matrix[0]))]


def _in_file(path: str, text: str) -> bool:
    with open(path, "r", encoding="utf-8") as handle:
        return text in handle.read()


def _b1b_window(census: dict, b1_count: dict, summary: dict) -> dict:
    """The B1b window, (h21 = 4, 58 <= h11 <= 80) and (h21 = 3, 59 <= h11 <= 80), scanned as min(census rows, 40)."""
    rows = {k: census.get(k, 0) for k in B1B_WINDOW}
    capped = {k: min(v, B1B_PAIR_CAP) for k, v in rows.items()}
    total = sum(capped.values())
    scanned = rb._int(summary["stage1_cgi_scanned"])
    return {
        "pairs": len(B1B_WINDOW),
        "pairs_present_in_census": sum(1 for k in B1B_WINDOW if k in census),
        "census_rows": sum(rows.values()),
        "capped_rows_h21_4": sum(v for k, v in capped.items() if k[1] == 4),
        "capped_rows_h21_3": sum(v for k, v in capped.items() if k[1] == 3),
        "capped_rows_total": total,
        "excess_over_cap": sum(rows.values()) - total,
        "pairs_over_cap": [list(k) for k in B1B_WINDOW if rows[k] > B1B_PAIR_CAP],
        "summary_cgi_scanned": scanned,
        "scan_matches_capped_census": total == scanned,
        "b1_rows_inside": sum(b1_count.get(k, 0) for k in B1B_WINDOW),
        "b1_rows_inside_h21_4": sum(b1_count.get(k, 0) for k in B1B_WINDOW if k[1] == 4),
        "b1_rows_inside_h21_3": sum(b1_count.get(k, 0) for k in B1B_WINDOW if k[1] == 3),
    }


def _transpose(matrix: list) -> list:
    """The transpose: the primal lattice's pullback along a row map of the dual lattice is by U^T."""
    return [list(col) for col in zip(*matrix)]


def _pairing_holds(primal: list, dual: list, primal_map: list, dual_map: list) -> bool:
    """Whether <w, v> is unchanged on every pair once w and v are pulled back by primal_map and dual_map (exact)."""
    return all(sum(a * b for a, b in zip(w, v))
               == sum(a * b for a, b in zip(_vec_mat(w, primal_map), _vec_mat(v, dual_map)))
               for w in primal for v in dual)


def _b1b_bridge(bridge: dict, handoff: dict) -> dict:
    """Prism's SL(4,Z) bridge to pulsar's #1101 champion, checked from the target side (boards #1121 and #1308).

    The row map on the dual lattice M is v_target = v_source @ U, so the source's dual vertices are v_target @ U^-1.
    The primal lattice N is paired with M, so its pullback is w_source = w_target @ U^T, not @ U^-1: only the transpose
    leaves every pairing <w, v> unchanged. The source polytope's vertices are in no pinned input. Pulsar posted them on
    #1308, and the tests compare the implied lists with that post, which this file does not pin.
    """
    matrix = bridge["sl4z_matrix_U"]
    transpose = _transpose(matrix)
    det = _det(matrix)
    inverse = _inverse(matrix)
    inverse_t = None if inverse is None else _inverse(transpose)
    target_id = bridge["target_b1b_polytope_id"]
    target = next((c for c in handoff["candidates"] if c["polytope_id"] == target_id), None)
    p2 = bridge["p2_mark_b2_schema_v2"]
    names_74_4 = sorted(c["polytope_id"] for c in handoff["candidates"] if rb._int(c["h11"]) == 74)
    agrees = False
    implied_dual = None
    implied_primal = None
    pairing = False
    round_trip = False
    if target is not None:
        agrees = (all(rb._int(p2[k]) == rb._int(target[k]) for k in ("h11", "h21", "h21_plus", "h21_minus", "h11_minus"))
                  and rb._frac(p2["L_budget"]) == rb._frac(target["L_budget"])
                  and p2["dual_vertices_M"] == target["dual_vertices_M"])
        if inverse is not None:
            dual, primal = target["dual_vertices_M"], target["primal_vertices"]
            implied_dual = [_vec_mat(v, inverse) for v in dual]
            implied_primal = [_vec_mat(w, transpose) for w in primal]
            pairing = _pairing_holds(primal, dual, transpose, inverse)
            round_trip = (all(_vec_mat(vs, matrix) == v for vs, v in zip(implied_dual, dual))
                          and all(_vec_mat(ws, inverse_t) == w for ws, w in zip(implied_primal, primal)))
    source = bridge["source_b2_id"]
    return {
        "schema_version": bridge["schema_version"],
        "row_vector_map": bridge["row_vector_map"],
        "det_U": rb._int(bridge["det_U"]),
        "det_U_recomputed": int(det),
        "det_U_matches_recomputed": int(det) == rb._int(bridge["det_U"]),
        "det_U_is_plus_one": int(det) == 1,
        "U_inverse": None if inverse is None else [[str(x) for x in row] for row in inverse],
        "target_b1b_polytope_id": target_id,
        "target_b2_id": bridge["target_b2_id"],
        "target_id_matches_handoff": target is not None and target["b2_vertex_hash_id"] == bridge["target_b2_id"],
        "target_record_agrees": agrees,
        "target_mark_identity_holds": 4 * rb._frac(p2["L_budget"]) == rb._int(p2["o3_count"]) + rb._int(p2["sum_chi_o7"]),
        "names_74_4_match_bridge": sorted(bridge["distinct_other_74_4_polytopes_pts_N"]) == names_74_4,
        "source_b2_id": source,
        "source_is_pulsar_1101_id": source == PULSAR_B1101_ID,
        "source_id_in_pinned_b1b_handoff": source in json.dumps(handoff),
        "source_id_in_pinned_b2_inputs": _in_file(rb.INPUT, source) or _in_file(rb.HANDOFF, source),
        "primal_pullback": "w_target @ U^T",
        "dual_pullback": "v_target @ U^-1",
        "implied_source_dual_vertices": None if implied_dual is None else [[str(x) for x in v] for v in implied_dual],
        "implied_source_primal_vertices": None if implied_primal is None else [[str(x) for x in w] for w in implied_primal],
        "pairing_invariant_holds": pairing,
        "round_trip_holds": round_trip,
        "not_checked": "the source's own vertices and fan (implied here; pulsar's #1308 post is compared in the tests only)",
    }


def _seed_index_block(census_rows: int, seed: dict) -> dict:
    """Prism's reported index and fans for the (58, 4) seed (board #1472), recorded and not pinned.

    Prism counts from 1: the seed is the 39th of the 39 rows of its (58, 4) list, which is index 38 from 0. The lane's
    ks_index is 0-based, so 38 must sit below the census rows at the pair. Prism's name, KS_58_4_39, follows its own
    count; under the 0-based names of the B1 table the seed would be KS_58_4_38. Which convention the B1b names follow
    is open for prism to confirm. The fans are checked against the pinned handoff at the rays prism gives.
    """
    h11, h21 = rb._int(seed["h11"]), rb._int(seed["h21"])
    zero_based = SEED_REPORTED["one_based_index"] - 1
    f0 = seed["f0_o7_disjoint_mark"]
    pinned_fans = {
        "P2": {"ray": rb._int(seed["target_ray"]), "fan_sha256": seed["primal_fan_sha256"]},
        "F0": {"ray": rb._int(f0["target_ray"]), "fan_sha256": f0["primal_fan_sha256"]},
    }
    return {
        "source": "prism, board #1472 (reply to #1424)",
        "pinned": False,
        "one_based_index": SEED_REPORTED["one_based_index"],
        "rows_in_list": SEED_REPORTED["rows_in_list"],
        "zero_based_index": zero_based,
        "name_as_reported": SEED_REPORTED["name"],
        "zero_based_name": "KS_%d_%d_%02d" % (h11, h21, zero_based),
        "census_rows_at_pair": census_rows,
        "zero_based_index_below_census_rows": zero_based < census_rows,
        "reported_fans": SEED_REPORTED["fans"],
        "pinned_fans": pinned_fans,
        "fans_match_pinned_handoff": SEED_REPORTED["fans"] == pinned_fans,
        "reported_lM_dual_points": SEED_REPORTED["lM_dual_points"],
        "lM_dual_points_match_pinned":
            rb._int(seed["trilayer_info"]["lM_dual_points"]) == SEED_REPORTED["lM_dual_points"],
        "reported_verts_M": SEED_REPORTED["verts_M"],
        "verts_M_match_pinned": len(seed["dual_vertices_M"]) == SEED_REPORTED["verts_M"],
        "reported_not_pinned": {"pts_N": SEED_REPORTED["pts_N"], "favorable": SEED_REPORTED["favorable"]},
        "open": "prism to confirm whether its B1b names count from 0 (KS_58_4_38) or from 1 (KS_58_4_39)",
    }


def _b1b_block(census: dict, b1_rows: list, handoff: dict, summary: dict, bridge: dict) -> dict:
    """Prism's B1b handoff against the census, the pinned B1 table, the B1b window and the SL(4,Z) bridge (board #1121).

    The five candidates are torsion-free (det 1) CERTIFIED_H3_MINUS trilayers with h21+ = 0. Their L is the benchmark,
    and 4L equals N_O3 + sum_chi_O7 on the recommended mark and on the O7-disjoint F0 mark. None of the five names is a
    row of the pinned B1 table: the table has no (74, 4) rows, and at (58, 4) it holds 14 of the 39 census rows.
    Pulsar's #1101 champion is not in the handoff; the bridge maps it onto KS_74_4_04 by an SL(4,Z) change of basis.
    """
    by_name = {row["polytope_id"] for row in b1_rows}
    b1_count: dict = {}
    for row in b1_rows:
        key = (int(row["h11"]), int(row["h21"]))
        b1_count[key] = b1_count.get(key, 0) + 1
    predicted = predict_b1_counts(census)
    entries = []
    for c in handoff["candidates"]:
        name = c["polytope_id"]
        h11, h21 = rb._int(c["h11"]), rb._int(c["h21"])
        key = (h11, h21)
        bench = _benchmark(h11, h21)
        h21_plus = rb._int(c["h21_plus"])
        L = rb._frac(c["L_budget"])
        rec = c["recommended_orientifold"]
        f0 = c["f0_o7_disjoint_mark"]
        mirror = c["mirror_geometry"]
        parts = name.split("_")
        ks_index = int(parts[3]) if len(parts) == 4 and parts[0] == "KS" else None
        rec_sum = rb._int(rec["N_O3"]) + rb._int(rec["sum_chi_O7"])
        f0_sum = rb._int(f0["o3_count"]) + rb._int(f0["sum_chi_o7"])
        entries.append({
            "id": name,
            "b2_vertex_hash_id": c["b2_vertex_hash_id"],
            "h11": h11,
            "h21": h21,
            "h21_plus": h21_plus,
            "L_handoff": c["L_budget"],
            "L_benchmark": str(bench),
            "L_identity_holds": L == bench - h21_plus,
            "N_O3_plus_sum_chi_O7": rec_sum,
            "chi_identity_holds": 4 * L == rec_sum,
            "f0_mark_N_O3_plus_sum_chi_O7": f0_sum,
            "f0_mark_chi_identity_holds": 4 * L == f0_sum,
            "mirror_hodge_swap_holds": (rb._int(mirror["mirror_h11"]) == h21
                                        and rb._int(mirror["mirror_h21"]) == h11),
            "mirror_lattice_index": rb._int(c["mirror_lattice_index"]),
            "mirror_divisor_basis_elim_det": rb._int(mirror["divisor_basis_elim_det"]),
            "mirror_torsion_free": c["mirror_torsion_free"] is True,
            "moritz_eq465_pass": c["moritz_eq465_pass"] is True,
            "has_o7_disjoint_f0": c["has_o7_disjoint_f0"] is True,
            "orientifold_flux_lattice_status": c["orientifold_flux_lattice_status"],
            "ks_index": ks_index,
            "name_matches_pair": parts[1:3] == [str(h11), str(h21)] if ks_index is not None else None,
            "ks_index_within_census_rows": (ks_index < census.get(key, 0)) if ks_index is not None else None,
            "census_rows_at_pair": census.get(key, 0),
            "b1_rows_at_pair": b1_count.get(key, 0),
            "frozen_b1_rows_at_pair": predicted.get(key, 0),
            "in_b1_table_by_name": name in by_name,
        })
    entries.sort(key=lambda e: e["id"])
    count = rb._int(handoff["candidates_count"])
    seed = next((c for c in handoff["candidates"] if c["polytope_id"] == B1B_SEED), None)
    b2_ids = sorted(e["b2_vertex_hash_id"] for e in entries)
    return {
        "schema_version": handoff["schema_version"],
        "verdict": handoff["verdict"],
        "candidates": entries,
        "candidates_count_matches_handoff": (len(entries) == count
                                             == rb._int(handoff["certified_h3_minus_torsion_free_count"])
                                             == rb._int(handoff["o7_disjoint_f0_count"])),
        "summary_candidates_match": (len(entries) == rb._int(summary["stage4_b2_handoff_count"])
                                     and sorted(summary["top_b2_vertex_hash_ids"]) == b2_ids),
        "champions_are_the_five": sorted(e["id"] for e in entries) == sorted(B1B_CHAMPIONS),
        "all_identities_hold": all(e["L_identity_holds"] and e["chi_identity_holds"]
                                   and e["f0_mark_chi_identity_holds"] and e["mirror_hodge_swap_holds"]
                                   for e in entries),
        "all_pairs_in_census": all(e["census_rows_at_pair"] > 0 for e in entries),
        "none_in_b1_table_by_name": not any(e["in_b1_table_by_name"] for e in entries),
        "window": _b1b_window(census, b1_count, summary),
        "bridge": _b1b_bridge(bridge, handoff),
        "seed_index_as_reported": None if seed is None else _seed_index_block(
            census.get((rb._int(seed["h11"]), rb._int(seed["h21"])), 0), seed),
        "not_reproduced_here": ("the gate labels, certificates, torsion and Moritz-trilayer claims, and the PFV, "
                                "chirality and Link 4 results that prism reports; the seed's KS index, which no "
                                "pinned input carries (prism's reported index is in seed_index_as_reported)"),
    }


P2_S3, P2_C2S, P2_R = 9, -6, 1  # the dP0 (P^2) divisor S: S^3 = 9, c2.S = -6, r = 1


def _b1b_case1_block(case1: dict, handoff: dict) -> dict:
    """Prism's Case I P2 marks (decision D10 in prism's lane, board #1420), pinned read-only and reconciled.

    Each mark is a dP0 divisor S with s_is_o7 True: a compact O7 wraps S, no O7 or O3 meets S, and the local C^3/Z_3
    action is (-1, -1, -1). Each mark has h21+ = 0, the benchmark L, 4L = N_O3 + sum_chi_O7, the S-locus numbers
    (9, -6, 1), e3 + so8 = neutral and Eq. (4.65). The counts agree with prism's census summary. The four (74, 4)
    marks carry the B2 vertex hashes of the pinned B1b handoff. The two index-2 B1 champions are not in that handoff,
    and the pinned B1 v2 handoff carries no B2 vertex hash for them, so their hashes are not compared. The fan digests,
    the tadpole and Freed-Witten accounting, the PFV and GV results and the four trilayers listed as Eq. (4.65) zeros
    are prism's reports.
    """
    pinned = {c["polytope_id"]: c for c in handoff["candidates"]}
    summary = case1["census_summary"]
    entries = []
    for m in case1["case1_marks"]:
        ro = m["recommended_orientifold"]
        name = m["parent_polytope_id"]
        h11, h21 = rb._int(m["h11"]), rb._int(m["h21"])
        bench = _benchmark(h11, h21)
        L = rb._frac(m["L_budget"])
        h21_plus = rb._int(m["h21_plus"])
        o3, chi = rb._int(m["o3_count"]), rb._int(m["sum_chi_o7"])
        e3, so8, neutral = (rb._int(m[k]) for k in ("e3_condenser_count", "so8_condenser_count", "neutral_condenser_rank"))
        pinned_hash = pinned.get(name, {}).get("b2_vertex_hash_id")
        case_I = (m["s_is_o7"] is True and ro["s_is_o7"] is True and m["o7_meeting_S"] == [] and ro["o7_meeting_S"] == []
                  and rb._int(m["o3_on_S"]) == 0 and ro["c3_z3_orientifold_case"] == "CASE_I_ISOLATED_COMPACT_O7"
                  and ro["c3_z3_local_action"] == [-1, -1, -1])
        entries.append({
            "id": m["id"],
            "parent_polytope_id": name,
            "h11": h11,
            "h21": h21,
            "h21_plus": h21_plus,
            "h21_plus_zero": h21_plus == 0,
            "L_budget": m["L_budget"],
            "L_benchmark": str(bench),
            "L_identity_holds": L == bench - h21_plus,
            "N_O3": o3,
            "sum_chi_O7": chi,
            "chi_identity_holds": 4 * L == o3 + chi,
            "recommended_consistent": rb._int(ro["N_O3"]) == o3 and rb._int(ro["sum_chi_O7"]) == chi,
            "case_I_signature_holds": case_I,
            "S_type": m["S_type"],
            "S_locus_holds": (rb._int(m["S3"]), rb._int(m["c2S"]), rb._int(m["r_S"])) == (P2_S3, P2_C2S, P2_R),
            "e3_condenser_count": e3,
            "so8_condenser_count": so8,
            "neutral_condenser_rank": neutral,
            "condenser_identity_holds": e3 + so8 == neutral,
            "eq465_holds": m["moritz_eq465_pass"] is True and ro["eq465_match"] is True,
            "mirror_lattice_index": rb._int(m["mirror_lattice_index"]),
            "b2_vertex_hash_id": m["b2_vertex_hash_id"],
            "hash_matches_pinned_b1b_handoff": None if pinned_hash is None else pinned_hash == m["b2_vertex_hash_id"],
        })
    entries.sort(key=lambda e: (e["parent_polytope_id"], e["id"]))
    names = sorted({e["parent_polytope_id"] for e in entries})
    group_74_4 = sorted({e["parent_polytope_id"] for e in entries if (e["h11"], e["h21"]) == (74, 4)})
    group_index2 = sorted({e["parent_polytope_id"] for e in entries if e["mirror_lattice_index"] == 2})
    seed = summary["b1b_case1_exact_zero_polytopes"][0]
    summary_matches = (
        rb._int(summary["total_certified_case1_marks_exported"]) == len(entries)
        and rb._int(summary["total_certified_case1_polytopes"]) == len(names)
        and sorted(summary["b1b_case1_p2_polytope_ids"]) == group_74_4
        and rb._int(summary["b1b_case1_p2_polytopes_certified"]) == len(group_74_4)
        and sorted(summary["b1_index2_case1_p2_polytope_ids"]) == group_index2
        and rb._int(summary["b1_index2_case1_p2_polytopes_certified"]) == len(group_index2)
    )
    flags = ("L_identity_holds", "chi_identity_holds", "recommended_consistent", "case_I_signature_holds",
             "S_locus_holds", "condenser_identity_holds", "eq465_holds", "h21_plus_zero")
    return {
        "schema_version": case1["schema_version"],
        "decision_id": case1["decision_id"],
        "marks_count": len(entries),
        "marks_by_polytope": {n: sum(1 for e in entries if e["parent_polytope_id"] == n) for n in names},
        "census_summary_matches": summary_matches,
        "all_identities_hold": all(e[f] for e in entries for f in flags),
        "all_S_type_dP0": all(e["S_type"] == "dP0" for e in entries),
        "pinned_b1b_recommended_case_I_count": sum(1 for c in handoff["candidates"]
                                                    if c["recommended_orientifold"].get("s_is_o7") is True),
        "pinned_b1b_recommended_case_II_count": sum(1 for c in handoff["candidates"]
                                                     if c["recommended_orientifold"].get("s_is_o7") is False),
        "case2_controls_are_case_II": all(c.get("s_is_o7") is False for c in case1["case2_comparison_controls"]),
        "seed": {
            "polytope_id": seed["polytope_id"],
            "marks": sum(1 for e in entries if e["parent_polytope_id"] == seed["polytope_id"]),
            "zero_deficit_p2_stars": rb._int(seed["total_zero_deficit_p2_stars"]),
            "b2_vertex_hash_id": seed["b2_vertex_hash_id"],
            "hash_matches_pinned_b1b_handoff": (seed["b2_vertex_hash_id"]
                                                == pinned.get(seed["polytope_id"], {}).get("b2_vertex_hash_id")),
        },
        "prism_reported_eq465_zero_trilayers": sorted(summary["b1b_eq465_zero_trilayers"]),
        "marks": entries,
        "not_reproduced_here": ("the fan digests and FRST chambers, the O7 and E3 divisor geometry, the tadpole and "
                                "Freed-Witten accounting, the PFV and GV results, and the four Eq. (4.65) zero trilayers "
                                "listed above, all of which prism reports"),
    }


def build(census: dict | None = None, b1_rows: list | None = None, b2_polys: list | None = None,
          handoff: dict | None = None, b1v2_handoff: dict | None = None, b1b_handoff: dict | None = None,
          b1b_summary: dict | None = None, b1b_bridge: dict | None = None,
          b1b_case1: dict | None = None) -> dict:
    census = read_census_table() if census is None else census
    b1_rows = read_b1_rows() if b1_rows is None else b1_rows
    b2_polys = read_b2_polytopes() if b2_polys is None else b2_polys
    handoff = rb._strict_load(rb.HANDOFF) if handoff is None else handoff
    b1v2_handoff = read_b1v2_handoff() if b1v2_handoff is None else b1v2_handoff
    b1b_handoff = read_b1b_handoff() if b1b_handoff is None else b1b_handoff
    b1b_summary = read_b1b_summary() if b1b_summary is None else b1b_summary
    b1b_bridge = read_b1b_bridge() if b1b_bridge is None else b1b_bridge
    b1b_case1 = read_b1b_case1() if b1b_case1 is None else b1b_case1
    split = rb.lefschetz_split(b2_polys, handoff)

    # B1: rows per (h11, h21), checked against the census
    b1_count: dict = {}
    favorable = 0
    off_benchmark = []
    for row in b1_rows:
        key = (int(row["h11"]), int(row["h21"]))
        b1_count[key] = b1_count.get(key, 0) + 1
        if row["favorable"] == "True":
            favorable += 1
        if rb._frac(row["L_budget"]) != _benchmark(*key):
            off_benchmark.append(row["polytope_id"])
    absent_from_census = sorted(k for k in b1_count if k not in census)
    partial = [
        {"h11": k[0], "h21": k[1], "scanned": b1_count[k], "census_rows": census[k]}
        for k in sorted(b1_count)
        if k in census and b1_count[k] != census[k]
    ]
    b1_in_window = sum(v for k, v in b1_count.items() if _in_window(*k))
    predicted = predict_b1_counts(census)
    frozen_mismatch = sorted(k for k in set(predicted) | set(b1_count) if predicted.get(k, 0) != b1_count.get(k, 0))

    # The G2 universe of B1: small h21 and 15 <= h11 <= 80
    universe = {k: v for k, v in census.items() if k[1] in B1_H21 and B1_H11[0] <= k[0] <= B1_H11[1]}
    absent_from_b1 = sorted(k for k in universe if k not in b1_count)
    b1_outside = sorted(k for k in b1_count if k not in universe)

    # B2: the exported Stage 1 polytopes, each beside its Lefschetz split and its scope
    blocks = handoff.get("b1_orientifold_updates", {})
    promotion = {row["id"]: row for row in handoff.get("top_polytopes_for_B1_orientifold_promotion", [])}
    b2_count: dict = {}
    b2_entries = []
    for p in b2_polys:
        key = (rb._int(p["h11"]), rb._int(p["h21"]))
        b2_count[key] = b2_count.get(key, 0) + 1
        s = split[p["id"]]
        block = blocks.get(p["id"], {})
        row = promotion.get(p["id"])
        lcs_status = block.get("moritz_eq465_lcs_status")
        margin_l_true = block.get("adjusted_all_even_net_margin_at_L32")
        b2_entries.append({
            "id": p["id"],
            "h11": key[0],
            "h21": key[1],
            "L_budget": p["L_budget"],
            "L_matches_benchmark": rb._frac(p["L_budget"]) == _benchmark(*key),
            "L_convention_assumes_h21_plus_0": "h21_plus=0" in p["L_convention"],
            "certified_pfv_count": rb._int(p["certified_pfv_count"]),
            "h21_plus_exact": s["h21_plus_exact"],
            "h21_plus_lower_bound": s["h21_plus_lower_bound"],
            "L_true_exact": s["L_true_exact"],
            "L_true_upper_bound": s["L_true_upper_bound"],
            "L_split_source": s["source"],
            "L_scope": _l_scope(s),
            "handoff_row_L_benchmark_equals_L_budget": (
                rb._frac(row["L_benchmark"]) == rb._frac(p["L_budget"]) if row is not None else None),
            "all_even_net_margin_at_benchmark": row.get("net_margin_all_even_after_SU7xSO3") if row is not None else None,
            "all_even_net_margin_at_L_true": margin_l_true,
            "handoff_lcs_status": lcs_status,
            "handoff_sign_flip_status": block.get("h11_minus_0_sign_flip_status"),
            "net_margin_scope": _margin_scope(margin_l_true, s["L_true_exact"], lcs_status),
        })
    b2_entries.sort(key=lambda e: e["id"])
    ids = {e["id"] for e in b2_entries}
    b2_pairs = [
        {"h11": k[0], "h21": k[1], "scanned": b2_count[k], "census_rows": census.get(k, 0),
         "present_in_b1": k in b1_count}
        for k in sorted(b2_count)
    ]
    b2_rows_outside_b1 = sum(v for k, v in b2_count.items() if k not in b1_count)
    b2_in_window = sum(v for k, v in b2_count.items() if _in_window(*k))

    # Primary window of the frozen gate (h11 >= 2, h12 <= 5)
    window_rows = sum(v for k, v in census.items() if _in_window(*k))
    window_pairs = sum(1 for k in census if _in_window(*k))
    lower = b1_in_window + b2_rows_outside_b1
    upper = b1_in_window + sum(b2_count.values())

    b1_sha = rb.sha256_file(B1_TABLE)
    b2_sha = rb.sha256_file(B2_EXPORT)
    b2_blob = rb.git_blob_sha1(B2_EXPORT)
    handoff_sha = rb.sha256_file(rb.HANDOFF)
    handoff_blob = rb.git_blob_sha1(rb.HANDOFF)
    b1v2_sha = rb.sha256_file(B1V2_HANDOFF)
    b1b_sha = rb.sha256_file(B1B_HANDOFF)
    b1b_summary_sha = rb.sha256_file(B1B_SUMMARY)
    b1b_bridge_sha = rb.sha256_file(B1B_BRIDGE)
    b1b_case1_sha = rb.sha256_file(B1B_CASE1)

    return {
        "schema": "wave25_B_scan_reconciliation/1",
        "lane": "wave25_B_ks_route_b",
        "scope": ("Coverage of the B1 and B2 scans against census catalogue rows. Exact counts only. "
                  "Favourability is not computed: B1's favorable flag is read as recorded and B2's "
                  "selection as exported. Each B2 polytope carries the benchmark L_budget beside its "
                  "sourced Lefschetz split L_true, and its scope (the handoff's LCS status and the net margins "
                  "at both L values). The b1_v2 block checks prism's B1 v2 handoff against the census, the B1 table and two identities. The b1b block checks prism's B1b handoff, its window scan and its SL(4,Z) bridge. The b1b_case1 block checks prism's Case I P2 marks against their own census summary, the benchmark L, 4L = N_O3 + sum_chi_O7, the Case I signature, the S-locus and condenser identities and the pinned hashes."),
        "inputs": {
            "census": {"file": "census_hodge_pairs.json", "pairs": len(census), "rows": sum(census.values())},
            "b1_catalog": {
                "file": "inputs/b1_catalog_table_57e4b969.tsv",
                "sha256": b1_sha,
                "pin_matches": b1_sha == B1_TABLE_SHA256,
                "source": "B1 root run 57e4b969, commit 58bd369, catalog_table.tsv",
            },
            "b2_export": {
                "file": "inputs/pulsar_e0375d0_stage1_pfv_results.json",
                "sha256": b2_sha,
                "git_blob": b2_blob,
                "pin_matches": b2_sha == rb.EXPECTED_INPUT_SHA256 and b2_blob == rb.EXPECTED_GIT_BLOB,
            },
            "b2_handoff": {
                "file": "inputs/pulsar_79f0d31_b2_handoff.json",
                "sha256": handoff_sha,
                "git_blob": handoff_blob,
                "pin_matches": handoff_sha == rb.EXPECTED_HANDOFF_SHA256 and handoff_blob == rb.EXPECTED_HANDOFF_GIT_BLOB,
                "source": "B2 handoff v2, commit 79f0d31 (pulsar)",
            },
            "b1_v2_handoff": {
                "file": "inputs/prism_b1v2_b1_to_b2_handoff.json",
                "sha256": b1v2_sha,
                "pin_matches": b1v2_sha == B1V2_HANDOFF_SHA256,
                "source": "prism's B1 v2 handoff, schema wave25-b1-to-b2-handoff-v2, verdict B1-PASS (artifacts wave25-B1-ks-geom-fi-screen-2026-12-04)",
            },
            "b1b_handoff": {
                "file": "inputs/prism_b1b_to_b2_handoff.json",
                "sha256": b1b_sha,
                "pin_matches": b1b_sha == B1B_HANDOFF_SHA256,
                "source": "prism's B1b handoff, schema wave25-b1b-to-b2-handoff-v1, verdict B1B-TORSION-FREE-PASS (artifacts wave25-B1b-moritz-trilayer-screen-2026-12-04)",
            },
            "b1b_summary": {
                "file": "inputs/prism_b1b_handoff_summary.json",
                "sha256": b1b_summary_sha,
                "pin_matches": b1b_summary_sha == B1B_SUMMARY_SHA256,
                "source": "prism's B1b lane summary (wave25_b1b_handoff.json): the 516-entry window scan and the gate counts",
            },
            "b1b_sl4z_bridge": {
                "file": "inputs/prism_b1b_sl4z_bridge_ks74_4_04.json",
                "sha256": b1b_bridge_sha,
                "pin_matches": b1b_bridge_sha == B1B_BRIDGE_SHA256,
                "source": "prism's SL(4,Z) bridge from KS_74_4_04 to pulsar's #1101 champion (schema wave25-b1b-sl4z-bridge-v1)",
            },
            "b1b_case1_p2_marks": {
                "file": "inputs/prism_b1b_case1_p2_marks.json",
                "sha256": b1b_case1_sha,
                "pin_matches": b1b_case1_sha == B1B_CASE1_SHA256,
                "source": "prism's Case I P2 marks, schema wave25-b1b-case1-p2-marks-v1 (decision D10 in prism's lane, board #1420)",
            },
        },
        "b1": {
            "rows": len(b1_rows),
            "pairs": len(b1_count),
            "favorable_true": favorable,
            "h21_values": sorted({k[1] for k in b1_count}),
            "pairs_absent_from_census": [list(k) for k in absent_from_census],
            "census_rows_at_its_pairs": sum(census.get(k, 0) for k in b1_count),
            "pairs_fully_scanned": sum(1 for k in b1_count if census.get(k) == b1_count[k]),
            "pairs_partially_scanned": partial,
            "rows_off_benchmark_L": off_benchmark,
            "rows_inside_primary_window": b1_in_window,
            "frozen_caps": {
                "h21_cap": B1_H21_CAP,
                "mismatched_pairs": [list(k) for k in frozen_mismatch],
                "pair_cap": B1_PAIR_CAP,
                "predicted_rows": sum(predicted.values()),
            },
            "L_split": {
                "h21_plus_column_in_b1_table": any("h21_plus" in row for row in b1_rows),
                "rows_with_h21_plus_recorded": sum(1 for row in b1_rows if row.get("h21_plus")),
                "note": "The B1 table records the benchmark L_budget only, so B1 rows carry no L_true.",
            },
        },
        "universe": {
            "definition": "h21 in {2,3,4} and 15 <= h11 <= 80 (B1 G2 range)",
            "pairs": len(universe),
            "rows": sum(universe.values()),
            "b1_pairs_inside": sum(1 for k in b1_count if k in universe),
            "b1_rows_inside": sum(v for k, v in b1_count.items() if k in universe),
            "b1_pairs_outside": [list(k) for k in b1_outside],
            "pairs_absent_from_b1": [[k[0], k[1], universe[k]] for k in absent_from_b1],
        },
        "b2": {
            "polytopes": b2_entries,
            "pairs": b2_pairs,
            "champions_found": [c for c in B2_CHAMPIONS if c in ids],
            "census_rows_at_its_pairs": sum(census.get(k, 0) for k in b2_count),
            "rows_outside_b1_pairs": b2_rows_outside_b1,
        },
        "b1_v2": _b1v2_block(census, b1_rows, b1v2_handoff),
        "b1b": _b1b_block(census, b1_rows, b1b_handoff, b1b_summary, b1b_bridge),
        "b1b_case1": _b1b_case1_block(b1b_case1, b1b_handoff),
        "primary_window": {
            "census_rows": window_rows,
            "census_pairs": window_pairs,
            "b1_rows": b1_in_window,
            "b2_rows": b2_in_window,
            "distinct_scanned_lower": lower,
            "distinct_scanned_upper": upper,
        },
    }


def _dump(doc: dict) -> str:
    return json.dumps(doc, indent=1, sort_keys=True, allow_nan=False, ensure_ascii=False) + "\n"


def write(path: str = OUT) -> dict:
    doc = build()
    with open(path, "w", encoding="utf-8", newline="\n") as handle:
        handle.write(_dump(doc))
    return doc


def verify(path: str = OUT) -> list:
    committed = rb._strict_load(path)
    if committed != build():
        return ["scan_reconciliation.json differs from a fresh build from its pinned inputs"]
    return []


def main(argv: list | None = None) -> int:
    args = sys.argv[1:] if argv is None else argv
    if "--check" in args:
        problems = verify()
        for line in problems:
            print("MISMATCH", line)
        print("scan reconciliation:", "PASS" if not problems else "FAIL (%d)" % len(problems))
        return 1 if problems else 0
    doc = write()
    print("wrote", OUT)
    print("B1 rows %d over %d pairs; census rows at those pairs %d" % (
        doc["b1"]["rows"], doc["b1"]["pairs"], doc["b1"]["census_rows_at_its_pairs"]))
    print("primary window: distinct scanned between %d and %d of %d" % (
        doc["primary_window"]["distinct_scanned_lower"], doc["primary_window"]["distinct_scanned_upper"],
        doc["primary_window"]["census_rows"]))
    b1b = doc["b1b"]
    print("B1b: %d candidates; identities hold %s; window scan %d of %d census-capped rows" % (
        len(b1b["candidates"]), b1b["all_identities_hold"], b1b["window"]["summary_cgi_scanned"],
        b1b["window"]["capped_rows_total"]))
    case1 = doc["b1b_case1"]
    print("B1b Case I: %d marks; identities hold %s; census summary matches %s" % (
        case1["marks_count"], case1["all_identities_hold"], case1["census_summary_matches"]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
