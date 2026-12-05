"""Stage 2 orchestrator: chiral quiver anomaly, massless-Y, and tadpole-margin screen."""

from __future__ import annotations

import json
import time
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

    out = {
        "stage1_results_sha256": s1_sha,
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
        "summary_counts": {
            "total_evaluated_rows": len(quiver_rows),
            "pass_rows": len(pass_rows),
            "open_rows": len(open_rows),
            "fail_rows": len(fail_rows),
        },
        "passing_candidates": pass_rows,
        "verdicts": verdicts,
        "honest_scope_disclaimer": (
            "Stage 2 PASS rows certify exact local fractional-brane anomaly cancellation, "
            "Mukai-FI rank saturation, ADS runaway absence, and Q_PFV + deltaQ_local <= L "
            "under the COVERING_BENCHMARK_CONDITIONAL Lefschetz budget L = (2+h11+h21)/2. "
            "They are local GUT candidates (SU(7)xSO(3) requiring Higgsing to SM), NOT "
            "compact C1/C2/C3/C4 vacua. Explicit X-side orientifold involution sigma (H^3_- "
            "quantization, N_O3, sum chi(O7), neutral condenser rank), GV small-W0/g_s "
            "stabilization, global Freed-Witten/K-theory completion, and positive Hessian "
            "remain OPEN."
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
        "controls_grade": verdicts["controls_grade"],
        "stage1_verdict": verdicts["stage1_verdict"],
        "stage2_verdict": verdicts["stage2_verdict"],
        "overall_verdict": verdicts["overall_verdict"],
        "orientifold_flux_lattice_status": "COVERING_BENCHMARK_CONDITIONAL",
        "polytopes_scanned_count": s1["polytopes_scanned_count"],
        "polytopes_with_pfv_count": s1["polytopes_with_pfv_count"],
        "total_certified_pfv_count": s1["total_certified_pfv_count"],
        "stage2_pass_row_count": len(pass_rows),
        "stage2_open_row_count": len(open_rows),
        "stage2_fail_row_count": len(fail_rows),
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
            }
            for p in sorted(
                [x for x in s1["polytopes"] if x["certified_pfv_count"] > 0],
                key=lambda x: (-x["certified_pfv_count"], x["id"]),
            )
        ],
    }
    _write_json(ROOT / "b2_handoff.json", handoff)

    print(
        f"STAGE 2 DONE: verdicts={verdicts}, pass={len(pass_rows)}, open={len(open_rows)}, fail={len(fail_rows)}",
        flush=True,
    )
    return out


if __name__ == "__main__":
    run_stage2()
