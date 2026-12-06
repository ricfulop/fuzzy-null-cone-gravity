"""Render the measured handoff from strict JSON files."""
import math

from reproduce import ROOT, RESULTS, load


def fmt(value, places=4):
    return "—" if value is None else f"{value:.{places}g}"


def complex_fmt(value):
    return f"{value['real']:.4g} {value['imag']:+.4g}i" if value is not None else "—"


def row(*cells):
    return "| " + " | ".join(str(cell) for cell in cells) + " |"


def report():
    summary = load(RESULTS / "summary.json")
    run_status = load(RESULTS / "spark_status.json")
    result = [
        "# Wave 26 Link 2 finite-N pilot", "",
        f"**{summary['verdict']['grade']}**. The full Link 2 gate remains open.",
        "", "See [protocol and source custody](method.md) and the [machine-readable verdict](results/summary.json).",
        "", "## Spark tracked execution", "",
    ]
    for run in run_status["runs"]:
        result.append(f"- `{run['id']}`, `{run['commit'][:8]}`, {run['summary']}")
    result += ["", "The requested target was the DGX Spark GB10 at `100.76.107.42`. "
               "Both estimates returned unknown durations because the parent had no completed timings. "
               "Metered cloud spend was $0.", ""]
    if (RESULTS / "spark_probe.json").is_file():
        result += ["[Spark stack diagnostics](results/spark_probe.json)", ""]

    kernel = load(RESULTS / "gpu.json")
    result += ["## Kernel parity and sweep timing", "",
               f"The measured execution was `{kernel['execution']}` (`{kernel['machine']}`). "
               f"The largest available FP64 scaled residual was {kernel['fp64_max_scaled_residual']:.3g}.",
               "", row("N", "CPU FP64 (s)", "CPU FP32 (s)", "GB10 FP64 (s)", "GB10 FP32 (s)", "Same-host FP64 speedup"),
               row("---", "---:", "---:", "---:", "---:", "---:")]
    timings = {(r["backend"], r["bits"], r["N"]): r["median_s"] for r in kernel["rows"]}
    backend = kernel.get("device_backend")
    for n in kernel["sizes"]:
        result.append(row(n, *(fmt(timings.get((b, p, n))) for b, p in
                               (("numpy", 64), ("numpy", 32), (backend, 64), (backend, 32))),
                          fmt(summary["fp64_same_host_speedups"].get(str(n)))))
    result += ["", "The historical SU(5) Spark figure is 0.5966 CPU s per production sweep. "
               "Current rows use synchronized wall-clock timing for the fixed workload described in the protocol. "
               "Cross-host timing does not measure a GB10 speedup. The local fallback used one BLAS thread on an Apple M5 Max "
               "under concurrent host activity. The archive retains all three repeat times.",
               "", "Worst fixed-configuration residuals by precision and backend are archived with per-case data. "
               "[Kernel results](results/gpu.json)", ""]
    if kernel.get("gpu_error"):
        result += ["GPU runtime diagnostic is retained in the kernel results.", ""]

    verified = RESULTS / "refinement_verified.json"
    refinement = load(verified if verified.is_file() else RESULTS / "refinement.json")
    result += ["## P12 paired jump diagnostics", "",
               f"Starting positions came from {refinement['sample_origin']}. Cells report all-proposal jump counts "
               "followed by accepted-only counts in parentheses.", "",
               row("Start", "Distinct positions", "Pairs", "Nominal step", "Half step", "Quarter step"),
               row("---", "---:", "---:", "---:", "---:", "---:")]
    for key in ("spread", "near-commuting"):
        detail = refinement[key]
        counts, accepted = detail["jump_counts_including_failures"], detail["accepted_only_jump_counts"]
        accepts = detail["phase_quenched_accepts_using_shared_uniform"]
        entries = [f"{counts[d]}/{detail['trajectories']} ({accepted[d]}/{accepts[d]})" for d in ("1", "2", "4")]
        result.append(row(key, detail["distinct_positions"], detail["trajectories"], *entries))
    result += ["", "Counts describe leapfrog nodes at fixed nominal trajectory length. "
               "This sample leaves population rates unresolved."]
    if verified.is_file():
        result += [
            "", f"The stride-{refinement['replay_stride']} fallback uses closely spaced, distinct positions from "
            "exactly checked replays of archived checkpoint prefixes. [Verified paths](results/refinement_verified.json)",
        ]
    result += ["", "[Checkpoint-boundary screen](results/refinement.json)"]
    for evidence in sorted(RESULTS.glob("archive_replay*diagnostic.json")):
        reason = load(evidence)["diagnostic"]
        result += ["", f"The longer or alternate archived prefix was rejected because `{reason}`. "
                   f"[Replay diagnostic](results/{evidence.name})"]
    audit = load(RESULTS / "x24p_phase_audit.json")
    by_sample = audit["counts"]
    high = ", ".join(str(x) for x in by_sample["high"]["jumps"])
    accepted = ", ".join(str(x) for x in by_sample["high_baseline_accepted"]["jumps"])
    result += [
        "", f"The separate X24P Spark audit found {high} jumps among 24 deliberately selected high-jump paths "
        "at the nominal, half and quarter step. "
        f"The nine paths originally accepted had {accepted} jumps. Thus refinement reduced the effect "
        "in this selected cohort, and two originally accepted paths still exceeded the threshold at the quarter step. "
        "Selection for large baseline jumps precludes interpreting these counts as production rates. "
        "[Independent audit extraction](results/x24p_phase_audit.json)",
    ]
    result += ["", "## Phase density versus direct reweighting", "",
               row("N", "Wang–Landau phase modulus", "Direct phase modulus", "Historical phase modulus", "Between-replica SNR, density / direct", "Between-replica cost–variance ratio", "Qualified efficiency gain"),
               row("---", "---:", "---:", "---:", "---:", "---:", "---:")]
    density = load(RESULTS / "density.json")
    for key in ("4", "5"):
        d = density[key]
        bias, direct, ref = d["density"], d["ordinary_reweighting"], d["historical_reference"]
        se = [math.sqrt(data["between_replica_variance_of_mean"]) for data in (bias, direct)]
        snr = [arm["phase_modulus"] / error if error else None
               for arm, error in zip((bias, direct), se)]
        cost_variance_ratio = direct["cpu_s"] * se[1]**2 / (bias["cpu_s"] * se[0]**2) if se[0] else None
        efficiency = d["efficiency_gain"] if d["mixing_pass"] else None
        result.append(row(key, fmt(bias["phase_modulus"]), fmt(direct["phase_modulus"]),
                          f"{ref['modulus']:.4f} ± {ref['se']:.4f}",
                          " / ".join(fmt(v) for v in snr), fmt(cost_variance_ratio), fmt(efficiency)))
    result += ["", "The between-replica errors describe the observed spread of the complex mean. "
               "The cost–variance ratio divides direct CPU seconds times between-replica variance by the corresponding density quantity. "
               "Common initialization bias can suppress this variance estimate. Stable block errors, cross-start agreement and qualifying refinement are required for an efficiency claim. "
               "[Phase-density evidence](results/density.json)", "",
               "## Larger-N cost scenarios", "",
               row("N", "Hypothetical phase modulus", "Spark CPU seconds per sweep proxy",
                   "Independent-sample SNR 5 (core-h)", "Variance inflation 18 (core-h)"),
               row("---", "---:", "---:", "---:", "---:")]
    for data in summary["su6_su8_direct_reweighting_scenarios"]:
        result.append(row(data["N"], *(fmt(data[k]) for k in ("phase_modulus",
                          "spark_cpu_sweep_proxy_s", "core_h_independent", "core_h_variance_inflation_18"))))
    result += ["", "This is a direct-reweighting scenario. It extrapolates log phase linearly in adjoint dimension "
               "from the two historical phase measurements, and scales the historical SU(5) timing by "
               "the measured same-CPU kernel cost ratios. It assumes stationary independent sampling or "
               "the stated variance inflation and omits warm-up. A measured density-solver cost at either larger size is unavailable.",
               "", "## Finite Lorentzian correlator", "",
               row("N", "Temporal cutoff", "Arm", "Weight SNR", "Connected early/late quadrupole", "Jackknife SE (Re, Im)"),
               row("---", "---:", "---", "---:", "---:", "---:")]
    lorentzian = load(RESULTS / "lorentzian.json")
    for data in lorentzian["rows"]:
        for arm in ("fermionic", "bosonic"):
            est = data[arm]
            se = est["connected_quadrupole_stderr"]
            result.append(row(data["size"], data["cutoffs"]["temporal"], arm,
                              fmt(est["weight_snr"]), complex_fmt(est["connected_quadrupole"]),
                              ", ".join(fmt(se[x]) for x in ("real", "imag")) if se else "—"))
    result += ["", f"The maximum finite-regulator control residual was {lorentzian['max_control_residual']:.3g}. "
               "The cutoff study shares the same spatial cutoff and varies the temporal cutoff. "
               "The fermionic estimates must be read with their denominator SNR and weight ESS. "
               "The fixed-size results keep the propagation and 3+1D emergence gates open. "
               "[Lorentzian evidence](results/lorentzian.json)", "",
               "![Denominator signal and real connected quadrupole across model sizes and cutoff arms](figures/lorentzian_controls.png)",
               "", "Each point uses 128 independent volume draws for its cutoff pair. Error bars are one "
               "leave-one-draw-out jackknife standard error. The vertical SNR line marks the frozen floor of 3. "
               "[Vector figure](figures/lorentzian_controls.pdf)", ""]
    if (RESULTS / "validation.json").is_file():
        checks = load(RESULTS / "validation.json")
        needles = checks["lean"]
        result += [
            "## Verification", "",
            f"Pytest passed all {checks['pytest_passed']} tests. Lean {needles['release']} checked "
            f"{needles['theorems']} pure-Init theorems and rejected {needles['mutations_rejected']} "
            "live mutations with zero warnings.",
            "", checks["reproduce"], "",
        ]
    return "\n".join(result)


if __name__ == "__main__":
    (ROOT / "report.md").write_text(report())
