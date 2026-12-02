"""Cross-check the frozen Langevin points with independent local references."""

from pathlib import Path
import json

from exact_su2 import refined_lorentzian_reference
from preflight import compare_observables
from run_preflight import export

HERE = Path(__file__).resolve().parent


def main():
    preflight = json.loads((HERE/"preflight_results.json").read_text())
    ensemble = json.loads((HERE/"ensemble_results.json").read_text())
    exact_l2 = refined_lorentzian_reference()
    refs = {(r["config"]["signature"], r["config"]["n"]): r for r in ensemble["points"]
            if r["config"]["mode"] == "reference"}
    rows = []
    for point in preflight["points"]:
        sig, n = point["signature"], point["n"]
        row = refs[sig, n]
        if sig == "E" and n == 2:
            exact = point["gate"]["quadrature_E_N2"]
        elif sig == "L" and n == 2:
            exact = exact_l2
        else:
            exact = None
        check = compare_observables(point["fine"]["moments"], exact or row["phase_full"])
        independent_check = compare_observables(row["phase_full"], exact) if exact else None
        checks = dict(point["gate"]["checks"])
        # Independent quadrature for N=2. For the other points, the HMC
        # ratio must have resolved denominator, and comparators test precision.
        checks["reference_resolved"] = exact is not None or row["phase_full_denominator_resolved"]
        checks["observables_match"] = all(item["pass"] for item in check.values())
        rows.append({
            "signature": sig, "n": n, "checks": checks, "pass": all(checks.values()),
            "reference_source": "SU(2) quadrature" if exact else "Independent reweighted HMC",
            "reference": exact or row["phase_full"],
            "fine_minus_reference": check,
            "hmc_vs_quadrature": independent_check,
            "hmc_overlap": row["overlap"],
        })
    gate = all(row["pass"] for row in rows)
    export("gate_decision.json", {
        "gate_pass": gate,
        "points": rows,
        "modal_gpu": {"status": "eligible_for_review" if gate else "held_by_cpu_gate",
                      "planned_usd": 0.0, "billed_usd": 0.0, "submitted_jobs": 0},
    })


if __name__ == "__main__":
    main()
