"""Combine frozen CPU data with independently verified small-N references."""

from pathlib import Path
import json

from preflight import compare_observables
from run_preflight import export

HERE = Path(__file__).resolve().parent


def main():
    preflight = json.loads((HERE/"preflight_results.json").read_text())
    ensemble = json.loads((HERE/"ensemble_results.json").read_text())
    refinement = json.loads((HERE/"small_n_checks.json").read_text())
    refs = {(r["config"]["signature"], r["config"]["n"]): r for r in ensemble["points"]
            if r["config"]["mode"] == "reference"}
    rows = []
    for point in preflight["points"]:
        sig, n = point["signature"], point["n"]
        baseline = refs[sig, n]
        exact = None
        crosscheck = None
        if sig == "E" and n == 2:
            exact = point["gate"]["quadrature_E_N2"]
        elif sig == "L" and n == 2:
            exact = refinement["lorentzian_su2_quadrature"]
        if exact:
            reference = exact
            source = "SU(2) quadrature"
            resolved = True
            crosscheck = compare_observables(baseline["phase_full"], exact)
        elif n == 3:
            arms = [r for r in refinement["reweighted_su3"] if r["signature"] == sig]
            reference = arms[0]["phase_full"]
            source = "Softened HMC with exact weight correction, rho=0.16"
            crosscheck = compare_observables(reference, arms[1]["phase_full"])
            resolved = all(r["phase_full_denominator_resolved"] for r in arms)
        else:
            reference = baseline["phase_full"]
            source = "Independent reweighted HMC"
            resolved = baseline["phase_full_denominator_resolved"]
        check = compare_observables(point["fine"]["moments"], reference)
        checks = dict(point["gate"]["checks"])
        checks["reference_denominator_resolved"] = bool(resolved)
        checks.pop("reference_resolved")
        if n == 3:
            checks["reference_crosscheck"] = all(item["pass"] for item in crosscheck.values())
        checks["observables_match"] = all(item["pass"] for item in check.values())
        rows.append({
            "signature": sig, "n": n, "checks": checks, "pass": all(checks.values()),
            "reference_source": source, "reference": reference, "fine_minus_reference": check,
            "independent_reference_comparison": crosscheck,
            "unsmoothed_hmc_overlap": baseline["overlap"],
        })
    lorentz_refinement_pass = all(
        all(item["pass"] for item in a["comparison"].values())
        and a["drift_tail"]["exp_preferred_all_windows"]
        for a in refinement["refined_lorentzian_langevin"]
    )
    gate = lorentz_refinement_pass and all(row["pass"] for row in rows)
    export("gate_decision.json", {
        "gate_pass": gate, "points": rows, "lorentzian_refinement_pass": lorentz_refinement_pass,
        "modal_gpu": {"status": "eligible_for_review" if gate else "held_by_cpu_gate",
                      "planned_usd": 0.0, "billed_usd": 0.0, "submitted_jobs": 0},
    })


if __name__ == "__main__":
    main()
