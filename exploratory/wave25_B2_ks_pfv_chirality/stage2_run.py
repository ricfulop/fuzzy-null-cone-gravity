"""Stage 2 orchestrator: chiral quiver anomaly, massless-Y, and tadpole-margin screen."""

from __future__ import annotations

import json
import time
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from typing import Any

from chiral_quiver import (
    build_dp0_mukai_system,
    build_dp1_mukai_system,
    build_local_quiver_catalog,
    evaluate_polytope_pfv_against_quivers,
    mukai_fi_screen,
)
from pfv_engine import contract_cubic, verify_pfv_exact
from verdict import overall_verdict, quiver_row_grade

ROOT = Path(__file__).resolve().parent


def _write_json(path: Path, obj: Any) -> None:
    path.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def run_stage2() -> dict[str, Any]:
    t0 = time.perf_counter()
    s1_path = ROOT / "stage1_pfv_results.json"
    s1 = json.loads(s1_path.read_text(encoding="utf-8"))
    s1_sha = sha256(s1_path.read_bytes()).hexdigest()

    dp0_sys = build_dp0_mukai_system()
    dp1_sys = build_dp1_mukai_system()
    mukai_fi_table = [mukai_fi_screen(n, "sign_flip") for n in range(9)]
    quiver_catalog = build_local_quiver_catalog()

    # Evaluate every Stage 1 polytope with >=1 certified PFV
    quiver_rows: list[dict[str, Any]] = []
    for poly in s1["polytopes"]:
        if poly["certified_pfv_count"] > 0:
            rows = evaluate_polytope_pfv_against_quivers(poly, quiver_catalog)
            for row in rows:
                row["grade"] = quiver_row_grade(row["checks"])
            quiver_rows.extend(rows)

    verdicts = overall_verdict(
        s1["controls"]["grades"],
        s1["polytopes"],
        quiver_rows,
        expected_cohort_count=s1["expected_cohort_count"],
    )

    pass_rows = [r for r in quiver_rows if r["grade"] == "PASS"]
    open_rows = [r for r in quiver_rows if r["grade"] == "OPEN"]
    fail_rows = [r for r in quiver_rows if r["grade"] == "FAIL"]

    # All-even (M, K_pub) in (2Z)^d x (2Z)^d safe-sublattice sensitivity screen (MMNS App. C.2 / 24K F06)
    all_even_sensitivity: dict[str, Any] = {}
    for poly in s1["polytopes"]:
        if poly["certified_pfv_count"] <= 0:
            continue
        mg = poly["mirror_geometry"]
        l_bud = Fraction(poly["L_budget"])
        best_ev = None
        for row in poly["top_pfv_by_lowest_Q"]:
            m_v = row["M"]
            k_v = row["K_pub"]
            k_ev = k_v if all(x % 2 == 0 for x in k_v) else [2 * x for x in k_v]
            chk = verify_pfv_exact(mg["cubic"], mg["c2"], mg["mori_generators"], m_v, k_ev, l_bud, ncf=0)
            if chk["all_pass"]:
                if best_ev is None or Fraction(chk["Q_PFV"]) < Fraction(best_ev["Q_PFV"]):
                    best_ev = chk
        if best_ev is not None:
            q_ev = Fraction(best_ev["Q_PFV"])
            net_ev = l_bud - q_ev - Fraction(11, 4)
            all_even_sensitivity[poly["id"]] = {
                "all_even_pfv_found": True,
                "M": best_ev["M"],
                "K_pub": best_ev["K_pub"],
                "Q_PFV_all_even": str(q_ev),
                "cone_margin_all_even": best_ev["cone_margin"],
                "margin_L_minus_Q_all_even": str(l_bud - q_ev),
                "net_margin_all_even_after_SU7xSO3": str(net_ev),
                "passes_SU7xSO3_all_even": (net_ev >= 0),
            }
        else:
            all_even_sensitivity[poly["id"]] = {
                "all_even_pfv_found": False,
                "Q_PFV_all_even": None,
                "net_margin_all_even_after_SU7xSO3": None,
                "passes_SU7xSO3_all_even": False,
            }

    # Evaluate ALL unique stored ranked PFV witnesses (80 unique rows across the 6 polytopes)
    # against SU(7)xSO(3) (11/4 quotient) so stored-witness coverage is explicit alongside the 6x10=60 representative table
    stored_unique_checked = 0
    stored_unique_su7xso3_pass = 0
    for poly in s1["polytopes"]:
        if poly["certified_pfv_count"] <= 0:
            continue
        l_bud = Fraction(poly["L_budget"])
        seen_mk: set[tuple[tuple[int, ...], tuple[int, ...]]] = set()
        for row in poly["top_pfv_by_lowest_Q"] + poly["top_pfv_by_cone_margin"]:
            key = (tuple(row["M"]), tuple(row["K_pub"]))
            if key in seen_mk:
                continue
            seen_mk.add(key)
            stored_unique_checked += 1
            if l_bud - Fraction(row["Q_PFV"]) - Fraction(11, 4) >= 0:
                stored_unique_su7xso3_pass += 1

    completed_count = sum(
        1 for p in s1["polytopes"] if p.get("scan_status") == "COMPLETE"
    )
    cohort_complete = (
        completed_count == int(s1["expected_cohort_count"])
        and len(s1["polytopes"]) == int(s1["expected_cohort_count"])
        and int(s1["expected_cohort_count"]) > 0
    )
    cohort_scope = "bounded_h21_slice_scan_max_8_per_slice"

    out = {
        "stage1_results_sha256": s1_sha,
        "cohort_complete": cohort_complete,
        "cohort_scope": cohort_scope,
        "stage2_evaluation_scope": "representative_lowest_Q_witness_per_polytope_6x10=60_rows_plus_80_stored_witness_SU7xSO3_margin_check",
        "mukai_fi_sign_flip_table_dP0_to_dP8": mukai_fi_table,
        "dp0_mukai_verification": {
            "adjacency": dp0_sys["adjacency"],
            "regular_d3_sum": [0, 0, -1],
        },
        "dp1_mukai_verification": {
            "euler_matrix": dp1_sys["euler_matrix"],
            "adjacency": dp1_sys["adjacency"],
            "involution_tau": dp1_sys["involution_tau"],
            "fi_vectors_d5": dp1_sys["fi_vectors_d5"],
            "fi_det": dp1_sys["fi_det"],
            "fi_rank": dp1_sys["fi_rank"],
        },
        "quiver_catalog": quiver_catalog,
        "all_even_sublattice_sensitivity": all_even_sensitivity,
        "summary_counts": {
            "representative_polytopes_evaluated": sum(1 for p in s1["polytopes"] if p["certified_pfv_count"] > 0),
            "quiver_models_per_polytope": len(quiver_catalog),
            "total_evaluated_rows": len(quiver_rows),
            "pass_rows": len(pass_rows),
            "open_rows": len(open_rows),
            "fail_rows": len(fail_rows),
            "stored_unique_pfv_witnesses_checked": stored_unique_checked,
            "stored_unique_pfv_witnesses_passing_SU7xSO3_margin": stored_unique_su7xso3_pass,
            "all_even_su7xso3_survivor_polytopes": sum(
                1 for v in all_even_sensitivity.values() if v["passes_SU7xSO3_all_even"]
            ),
        },
        "passing_candidates": pass_rows,
        "verdicts": verdicts,
        "honest_scope_disclaimer": (
            "Stage 2 evaluates 6 representative lowest-Q PFV witnesses x 10 local quiver models = 60 rows "
            "(plus an explicit margin check on all 80 unique stored Stage-1 witnesses, not all 409 aggregate PFVs). "
            "PASS rows certify exact local fractional-brane anomaly cancellation, Mukai-FI rank saturation, "
            "ADS runaway absence, and Q_PFV + deltaQ_local <= L under the COVERING_BENCHMARK_CONDITIONAL "
            "Lefschetz budget L = (2+h11+h21)/2. They are local GUT candidates (SU(7)xSO(3) requiring Higgsing "
            "to SM), NOT compact C1/C2/C3/C4 vacua. Explicit X-side orientifold involution sigma (H^3_- "
            "quantization, N_O3, sum chi(O7), neutral condenser rank), GV small-W0/g_s stabilization, "
            "global Freed-Witten/K-theory completion, and positive Hessian remain OPEN."
        ),
        "elapsed_sec": round(time.perf_counter() - t0, 4),
        "evaluated_rows": quiver_rows,
    }
    _write_json(ROOT / "stage2_chiral_results.json", out)

    # Compact machine-readable handoff for B1 (@prism), B3 (@torus), Codex verifier (@swift-pulsar), and Lane E
    handoff = {
        "schema_version": "wave25_B2_handoff_v2",
        "lane": "B2",
        "design_gate_sha256": s1["design_gate_sha256"],
        "stage1_results_sha256": s1_sha,
        "stage2_results_sha256": sha256((ROOT / "stage2_chiral_results.json").read_bytes()).hexdigest(),
        "cohort_complete": cohort_complete,
        "cohort_scope": cohort_scope,
        "stage2_evaluation_scope": out["stage2_evaluation_scope"],
        "controls_grade": verdicts["controls_grade"],
        "stage1_verdict": verdicts["stage1_verdict"],
        "stage2_verdict": verdicts["stage2_verdict"],
        "overall_verdict": verdicts["overall_verdict"],
        "orientifold_flux_lattice_status": "COVERING_BENCHMARK_CONDITIONAL",
        "polytopes_scanned_count": s1["polytopes_scanned_count"],
        "polytopes_with_pfv_count": s1["polytopes_with_pfv_count"],
        "total_certified_pfv_count": s1["total_certified_pfv_count"],
        "stored_unique_pfv_witnesses_checked": stored_unique_checked,
        "stored_unique_pfv_witnesses_passing_SU7xSO3_margin": stored_unique_su7xso3_pass,
        "stage2_pass_row_count": len(pass_rows),
        "stage2_open_row_count": len(open_rows),
        "stage2_fail_row_count": len(fail_rows),
        "all_even_su7xso3_survivor_polytopes": out["summary_counts"]["all_even_su7xso3_survivor_polytopes"],
        "link4_readiness_slots": {
            "thermal_axiverse_delta_neff": "OPEN_no_reheating_or_light_mode_census",
            "axiverse_fa_and_superradiance": "OPEN_no_stabilized_tau_a_or_Lambda_UV",
            "proton_decay_C4": "OPEN_local_GUT_unbroken",
            "short_range_gravity": "OPEN_no_stabilized_KK_scale",
        },
        "b1_orientifold_updates": {
            "ks_h60_4_a4c5f7b3b568": {
                "source_posts": ["#410", "#429", "#441", "#472", "#531", "#607", "#637"],
                "h11_minus_0_sign_flip_t": [1, 1, 1, 1],
                "h21_plus_B1_sign_flip": 1,
                "h21_minus_B1_sign_flip": 3,
                "L_true_B1_sign_flip": "32",
                "adjusted_all_even_net_margin_at_L32": "69/4",
                "moritz_eq465_lcs_status": "NON_LCS_psi0_projected_out",
                "lcs_escape_route": "B5_GL4Z_exchange_involution_or_B1_v2_trilayer",
            },
            "ks_h61_4_2f7f7313ad51": {
                "source_posts": ["#429", "#485", "#652"],
                "h11_minus_0_sign_flip_status": "OBSTRUCTED_all_13_hit_O5_curves",
                "L_true_B1_sign_flip": None,
                "lcs_escape_route": "B5_GL4Z_exchange_involution",
            },
        },
        "top_polytopes_for_B1_orientifold_promotion": [
            {
                "id": p["id"],
                "h11": p["h11"],
                "h21": p["h21"],
                "L_benchmark": p["L_budget"],
                "p2_ray_count": p["p2_ray_count"],
                "certified_pfv_count": p["certified_pfv_count"],
                "min_Q_PFV": p["pfv_summary"]["min_Q_PFV"],
                "max_margin_L_minus_Q": p["pfv_summary"]["max_margin_L_minus_Q"],
                "max_cone_margin": p["pfv_summary"]["max_cone_margin"],
                "best_local_quiver_pass": "dP0_orient_SO3_SU7",
                "net_margin_after_SU7xSO3": next(
                    (
                        r["net_margin_after_local_quiver"]
                        for r in pass_rows
                        if r["polytope_id"] == p["id"] and r["quiver_model_id"] == "dP0_orient_SO3_SU7"
                    ),
                    None,
                ),
                "all_even_Q_PFV": all_even_sensitivity[p["id"]]["Q_PFV_all_even"],
                "net_margin_all_even_after_SU7xSO3": all_even_sensitivity[p["id"]][
                    "net_margin_all_even_after_SU7xSO3"
                ],
                "passes_SU7xSO3_all_even": all_even_sensitivity[p["id"]]["passes_SU7xSO3_all_even"],
                "short_range_gravity_intake": {"model": "unmatched"},
            }
            for p in sorted(
                [x for x in s1["polytopes"] if x["certified_pfv_count"] > 0],
                key=lambda x: (-x["certified_pfv_count"], x["id"]),
            )
        ],
    }
    _write_json(ROOT / "b2_handoff.json", handoff)

    # Export contracted N matrices for all 2 published controls + 80 unique stored Stage-1 witnesses
    # so B3 (@torus #462) and X-B3 (@swift-photon #510) can directly replay det(N) and N*p = K_pub.
    ctrl_data = json.loads((ROOT / "inputs" / "published_controls.json").read_text(encoding="utf-8"))
    n_export_rows: list[dict[str, Any]] = []
    for cname, ctrl_key, l_val in [
        ("control_dkmmr_sec61", "dkmmr", ctrl_data["dkmmr"]["L"]),
        ("control_orome_L51", "orome", 51),
    ]:
        cd = ctrl_data[ctrl_key]
        ncf_val = int(cd["ncf"])
        start = 1 if ncf_val else 0
        full_n = contract_cubic(cd["cubic"], cd["M"])
        bulk_n = [r[start:] for r in full_n[start:]]
        chk = verify_pfv_exact(
            cd["cubic"], cd["c2"], cd["cone_normals"], cd["M"], cd["K"], Fraction(l_val), ncf=ncf_val
        )
        n_export_rows.append(
            {
                "record_id": cname,
                "kind": "published_control",
                "ncf": ncf_val,
                "M": cd["M"],
                "K_pub": cd["K"],
                "N_matrix": bulk_n,
                "N_full_matrix": full_n,
                "det_N": chk["det_N"],
                "p": chk["p"],
                "Q_PFV": chk["Q_PFV"],
                "L_budget": str(l_val),
            }
        )
    for poly in s1["polytopes"]:
        if poly["certified_pfv_count"] <= 0:
            continue
        cubic_p = poly["mirror_geometry"]["cubic"]
        seen_mk_n: set[tuple[tuple[int, ...], tuple[int, ...]]] = set()
        for row in poly["top_pfv_by_lowest_Q"] + poly["top_pfv_by_cone_margin"]:
            mk = (tuple(row["M"]), tuple(row["K_pub"]))
            if mk in seen_mk_n:
                continue
            seen_mk_n.add(mk)
            n_mat = contract_cubic(cubic_p, row["M"])
            n_export_rows.append(
                {
                    "record_id": poly["id"],
                    "kind": "stage1_stored_witness",
                    "ncf": 0,
                    "M": row["M"],
                    "K_pub": row["K_pub"],
                    "N_matrix": n_mat,
                    "det_N": row["det_N"],
                    "p": row["p"],
                    "Q_PFV": row["Q_PFV"],
                    "L_budget": poly["L_budget"],
                }
            )
    _write_json(
        ROOT / "b2_witness_N_matrices.json",
        {
            "schema_version": "wave25_B2_witness_N_matrices_v1",
            "stage1_results_sha256": s1_sha,
            "control_count": 2,
            "stored_witness_count": len(n_export_rows) - 2,
            "total_rows": len(n_export_rows),
            "note": (
                "Exact contracted N_{ab} = sum_c kappa_tilde_{abc} M^c matrices for both positive "
                "published controls and all 80 unique stored Stage-1 witnesses, enabling direct "
                "independent replay of det(N) and N*p = K_pub without altering frozen Stage 1."
            ),
            "rows": n_export_rows,
        },
    )

    print(
        f"STAGE 2 DONE: verdicts={verdicts}, pass={len(pass_rows)}, open={len(open_rows)}, fail={len(fail_rows)}",
        flush=True,
    )
    return out


if __name__ == "__main__":
    run_stage2()
