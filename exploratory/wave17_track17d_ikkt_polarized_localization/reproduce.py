"""Reproduce the CPU benchmarks, exact residue arithmetic and handoff."""
import csv
import json
from pathlib import Path
from time import process_time

import anchors
from localization import BudgetReached, CPU_CAP, OMEGAS, partitions, u1
from real_benchmarks import run as run_real, write_json
import residues

ROOT = Path(__file__).resolve().parent
THRESHOLD = 0.01


def relative_gap(a, b):
    if a == b:
        return 0.0
    return abs(a-b)/max(abs(a), abs(b))


def totals(sectors):
    results = []
    for n in (3, 4):
        for omega in OMEGAS:
            block = [r for r in sectors if sum(r["partition"]) == n and r["omega"] == omega]
            methods = {}
            if len(block) != len(list(partitions(n))):
                continue
            for method in ("gauss", "adaptive"):
                rows = [r["methods"][method] for r in block]
                z = sum(r["Z"] for r in rows)
                ez = sum(r["Z_error"] for r in rows)
                m = sum(r["numerator"] for r in rows)
                em = sum(r["numerator_error"] for r in rows)
                moment = m/z
                e_moment = (em+abs(moment)*ez)/(z-ez) if z > ez else None
                methods[method] = dict(Z_SU=z, Z_SU_error=ez, numerator_SU=m,
                                       numerator_SU_error=em, moment_SU=moment,
                                       moment_SU_error=e_moment, Z_U=u1(omega)*z,
                                       moment_U=moment-64/(3*omega**2))
            gauss, adaptive = methods.values()
            results.append(dict(N=n, omega=omega, methods=methods,
                                Z_relative_gap=relative_gap(gauss["Z_SU"], adaptive["Z_SU"]),
                                moment_relative_gap=relative_gap(gauss["moment_SU"], adaptive["moment_SU"])))
    return results


def summarize(real, control, complex_results):
    results = totals(real["sectors"])
    by_n = {}
    for n in (3, 4):
        block = [r for r in results if r["N"] == n]
        sector_rows = [r for r in real["sectors"] if sum(r["partition"]) == n]
        exact = complex_results.get(str(n))
        residue_pass = bool(exact and exact["signed_gap"] == "0" and exact["anchors_equal"])
        if n == 3:
            residue_pass &= bool(exact and exact["published_sectors_equal"])
        worst_z = max((r["Z_relative_gap"] for r in block), default=None)
        worst_m = max((r["moment_relative_gap"] for r in block), default=None)
        confirmed = all(item["status"] == "converged" for r in sector_rows for item in r["cubature"])
        if len(block) != len(OMEGAS):
            verdict = "HOLD"
        elif max(worst_z, worst_m) > THRESHOLD:
            verdict = "FAIL"
        else:
            verdict = "PASS" if confirmed else "HOLD"
        by_n[str(n)] = dict(real_verdict=verdict, residue_verdict="PASS" if residue_pass else
                            ("FAIL" if exact else "HOLD"), worst_Z_relative_gap=worst_z,
                            worst_moment_relative_gap=worst_m, sector_rows=len(sector_rows),
                            cpu_real_seconds=sum(r["cpu_seconds"] for r in sector_rows),
                            cpu_residue_seconds=exact["cpu_seconds"] if exact else None,
                            sectors_residue_over_base={"+".join(map(str, r["partition"])): r["Z_over_base"]
                                                       for r in exact["sectors"]} if exact else {},
                            total_residue_over_base=exact["total_over_base"] if exact else None,
                            eq_2_4_over_base=exact["eq_2_4_over_base"] if exact else None)
    real_verdicts = {r["real_verdict"] for r in by_n.values()}
    if "FAIL" in real_verdicts:
        verdict = "FAIL"
    elif ("HOLD" in real_verdicts or not control["passed"] or
          by_n["3"]["residue_verdict"] != "PASS"):
        verdict = "HOLD"
    else:
        verdict = "PASS"
    return dict(benchmark_verdict=verdict, anchor_verdict="PASS" if control["passed"] else "FAIL",
                anchor_max_relative_error=control["max_relative_error"],
                cpu_cap_seconds=real["cpu_cap"], cpu_tasks_2_3_seconds=real["cpu_seconds"] +
                sum(complex_results.get(str(n), {}).get("cpu_seconds", 0) for n in (3, 4)),
                budget_stopped=real["stopped"], remote_spend_usd=0,
                finite_mass_by_n=by_n, totals=results)


def export_sectors(real):
    with (ROOT/"sectors.tsv").open("w", newline="") as handle:
        out = csv.writer(handle, delimiter="\t", lineterminator="\n")
        out.writerow(("N", "omega", "partition", "method", "Z_SU", "Z_estimated_abs_error",
                      "Q_weighted", "Q_weighted_estimated_abs_error", "moment_SU",
                      "numerator", "numerator_estimated_abs_error"))
        for row in real["sectors"]:
            sizes = row["partition"]
            for method, values in row["methods"].items():
                out.writerow((sum(sizes), row["omega"], "+".join(map(str, sizes)), method, values["Z"],
                              values["Z_error"], values["Q_weighted"], values["Q_weighted_error"],
                              values["moment"], values["numerator"], values["numerator_error"]))


def export_handoff():
    # Derive the summary from the same serialized inputs available to an auditor.
    real, control, exact = (json.loads((ROOT/name).read_text()) for name in
                            ("real_benchmarks.json", "anchor_results.json", "residue_results.json"))
    summary = summarize(real, control, exact)
    write_json(ROOT/"handoff.json", summary)
    export_sectors(real)
    return summary


def main():
    real = run_real(ROOT/"real_benchmarks.json")
    deadline = process_time() + max(0, CPU_CAP-real["cpu_seconds"])
    exact = {}
    try:
        for n in (3, 4):
            exact.update(residues.run((n,), deadline=deadline))
    except BudgetReached:
        real["stopped"] = True
        real["cpu_seconds"] = CPU_CAP - sum(row["cpu_seconds"] for row in exact.values())
        write_json(ROOT/"real_benchmarks.json", real)
    exact.update(residues.run((2,)))
    control = anchors.run(exact["2"])
    write_json(ROOT/"anchor_results.json", control)
    write_json(ROOT/"residue_results.json", exact)
    summary = export_handoff()
    print(json.dumps({key: summary[key] for key in
                      ("benchmark_verdict", "anchor_verdict", "cpu_tasks_2_3_seconds")},
                     allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
