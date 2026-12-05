"""Probe Q1: Exact toric P^2 star and Case I vs Case II local orientifold classification on B1-PASS -> B2."""

from __future__ import annotations

from pathlib import Path
from typing import Any

from b6_common import (
    GATE_PATH,
    GIT_INPUT_SPECS,
    HERE,
    load_pinned_input,
    load_strict_json,
    sha256_bytes,
    write_strict_json,
)


def run_q1_audit() -> dict[str, Any]:
    gate = load_strict_json(GATE_PATH)
    pins = gate["upstream_inputs"]["pinned_sha256"]

    sha_checks: dict[str, dict[str, Any]] = {}
    parsed_inputs: dict[str, dict[str, Any]] = {}
    all_pins_ok = True
    for name in sorted(GIT_INPUT_SPECS):
        raw, obj = load_pinned_input(name)
        actual = sha256_bytes(raw)
        ok = actual == pins[name]
        all_pins_ok = all_pins_ok and ok
        sha_checks[name] = {"expected_sha256": pins[name], "actual_sha256": actual, "matched": ok}
        parsed_inputs[name] = obj

    b1h = parsed_inputs["b1_to_b2_handoff.json"]
    b1r = parsed_inputs["b1_results.json"]

    # 1. Exhaustive census across all 25 G2 records and all 9 G3 survivors (11 G3-passing orientifolds)
    g2_records = b1r["g2_records"]
    g3_survivors = b1r["g3_survivors"]

    total_g3_orientifolds = 0
    case_i_count = 0   # s_is_o7 = True, o7_meeting_S = []
    case_ii_count = 0  # s_is_o7 = False, len(o7_meeting_S) == 1, o3_on_S == 1
    other_count = 0
    survivor_rows = []

    by_id_handoff = {c["id"]: c for c in b1h["candidates"]}

    for rec in g3_survivors:
        pid = rec["polytope_id"]
        h_rec = by_id_handoff[pid]
        pts = h_rec["primal_points"]
        t_ray = h_rec["target_ray"]
        svs = h_rec["star_verts"]
        v_s = pts[t_ray]
        sv_coords = [pts[i] for i in svs]
        # Verify exact toric P^2 linear relation v_1 + v_2 + v_3 == 3 * v_S
        sum_sv = [sum(sv_coords[k][a] for k in range(3)) for a in range(4)]
        p2_star_exact = (sum_sv == [3 * x for x in v_s])

        ori_summaries = []
        for oi in rec["g3_passing_orientifolds"]:
            total_g3_orientifolds += 1
            s_is_o7 = bool(oi["s_is_o7"])
            o3_on_s = int(oi["o3_on_S"])
            o7_meet = list(oi["o7_meeting_S"])
            t_vec = list(oi["parity_t"])

            if s_is_o7 and len(o7_meet) == 0:
                case_i_count += 1
                case_label = "CASE_I_COMPACT_O7_ON_S"
                o3_cone_matches = False
            elif (not s_is_o7) and len(o7_meet) == 1 and o3_on_s == 1:
                case_ii_count += 1
                case_label = "CASE_II_NONCOMPACT_O7_HITTING_S"
                o7_hit = o7_meet[0]
                other2 = [i for i in svs if i != o7_hit]
                assert len(other2) == 2
                # Exact mod-2 parity identity: v_S + v_other1 + v_other2 == v_hit == t (mod 2)
                hit_mod2 = [x % 2 for x in pts[o7_hit]]
                cone_mod2 = [(v_s[a] + pts[other2[0]][a] + pts[other2[1]][a]) % 2 for a in range(4)]
                o3_cone_matches = (hit_mod2 == t_vec) and (cone_mod2 == t_vec)
            else:
                other_count += 1
                case_label = "OTHER"
                o3_cone_matches = False

            ori_summaries.append(
                {
                    "parity_t": t_vec,
                    "s_is_o7": s_is_o7,
                    "o3_on_S": o3_on_s,
                    "o7_meeting_S": o7_meet,
                    "h21_plus": int(oi["h21_plus"]),
                    "L_budget": str(oi["L_budget"]),
                    "status": oi["orientifold_flux_lattice_status"],
                    "local_case": case_label,
                    "o3_cone_parity_identity_exact": o3_cone_matches,
                }
            )

        # Also check t = v_S mod 2 on the two certified trilayer champions
        t_s_mod2 = [x % 2 for x in v_s]
        mpts = h_rec["mirror_geometry"]["mirror_points"]
        even_at_ts = sum(1 for m in mpts if sum(t_s_mod2[a] * m[a] for a in range(4)) % 2 == 0)
        odd_at_ts = len(mpts) - even_at_ts

        survivor_rows.append(
            {
                "polytope_id": pid,
                "h11": int(h_rec["h11"]),
                "h21": int(h_rec["h21"]),
                "S_type": h_rec["S_type"],
                "target_ray": t_ray,
                "star_verts": svs,
                "p2_star_relation_sum_eq_3vS": p2_star_exact,
                "mirror_lattice_index": int(h_rec["mirror_geometry"]["divisor_basis_elim_det"]),
                "at_t_eq_vS_mod2_even_odd_M": [even_at_ts, odd_at_ts],
                "g3_orientifolds": ori_summaries,
            }
        )

    # Confirm zero s_is_o7 = True across all 25 G2 records as well
    g2_s_is_o7_true = sum(
        1
        for rec in g2_records
        for oi in rec.get("g3_passing_orientifolds", [])
        if oi.get("s_is_o7")
    )

    all_ok = (
        all_pins_ok
        and len(g2_records) == 25
        and len(g3_survivors) == 9
        and total_g3_orientifolds == 11
        and case_i_count == 0
        and case_ii_count == 11
        and other_count == 0
        and g2_s_is_o7_true == 0
        and all(row["p2_star_relation_sum_eq_3vS"] for row in survivor_rows)
        and all(
            oi["o3_cone_parity_identity_exact"]
            for row in survivor_rows
            for oi in row["g3_orientifolds"]
        )
    )

    return {
        "schema": "wave25.B6.q1_involution_classification.v1",
        "probe": "Q1_b1_b2_local_involution_classification",
        "grade": "VERIFIED_PASS" if all_ok else "FAIL",
        "all_pinned_inputs_matched": all_pins_ok,
        "input_sha256_checks": sha_checks,
        "summary": {
            "g2_records_checked": len(g2_records),
            "g3_survivors_checked": len(g3_survivors),
            "total_g3_passing_orientifolds": total_g3_orientifolds,
            "case_i_s_is_o7_true_count": case_i_count,
            "case_ii_s_is_o7_false_o7_hitting_S_count": case_ii_count,
            "other_count": other_count,
            "g2_all_s_is_o7_true_count": g2_s_is_o7_true,
            "local_blowdown_involution_all_11": "(z_1, z_2, z_3) -> (-z_1, +z_2, +z_3) [1210.7799v2 App. A Case II]",
        },
        "survivors": survivor_rows,
    }


def main() -> None:
    res = run_q1_audit()
    digest = write_strict_json(HERE / "q1_involution_classification.json", res)
    s = res["summary"]
    print(
        f"Q1 grade={res['grade']} caseI={s['case_i_s_is_o7_true_count']}/{s['total_g3_passing_orientifolds']} "
        f"caseII={s['case_ii_s_is_o7_false_o7_hitting_S_count']}/{s['total_g3_passing_orientifolds']} sha={digest[:16]}"
    )


if __name__ == "__main__":
    main()
