"""Write the report and finding register from archived analysis."""
import csv
import json

from handoff import SEVERITIES
from kernel.check import grade
from storage import OUT, ROOT


def load(name):
    return json.loads((OUT/name).read_text())


def write():
    result = load("analysis.json")
    mac = load("mac_replay.json")
    ledger = [json.loads(line) for line in (OUT/"cpu_ledger.jsonl").read_text().splitlines()]
    preflights = [r for r in ledger if r["stage"] == "task0" and r.get("exp_run_id")]
    spark = load("kernel.json") if (OUT/"kernel.json").exists() else None
    lean = load("lean_status.json")
    completed = all(row["n_post"] for row in result["starts"].values())
    grades, scale = result["grades"], result["scaling"]
    findings = [
        ("P01", "VERIFIED_PASS", "Task 0 design and verdict were committed before the tracked preflight."),
        ("P02", "VERIFIED_PASS", f"macOS replay {grade(mac)} on all five fixed cases against independent kernels."),
        ("P03", "VERIFIED_PASS", f"Lean proves {lean['theorems']} public theorems and rejects {len(lean['mutations'])} live mutations."),
        ("P04", "VERIFIED_PASS", "The tracked runner reported the authorized Spark host ready for connection."),
        ("P05", "VERIFIED_PASS" if grades["kernel"] == "PASS" else "OPEN",
         "Spark fixed-case portability " + grades["kernel"] + "."),
        ("P06", "VERIFIED_PASS" if completed else "OPEN",
         "Production evidence exists for both starts." if completed else "Production diagnostics remain unavailable for at least one start."),
        ("P07", "OPEN", "The empirical phase-DOS/LLR crossover lacks a matched-precision timing curve."),
        ("P08", "OPEN", "Large-N symmetry breaking, Lorentzian time and dynamical expansion remain open."),
        ("P09", "OPEN", "GB10 complex FP64 throughput and end-to-end fidelity remain unmeasured."),
    ]
    if any(r["status"] == "submitting-stall" for r in preflights):
        findings.append(("P10", "MAJOR", "The tracked Spark submission exceeded the 15-minute circuit breaker before active execution."))
    if grades["phase"] in ("FAIL", "SEVERE"):
        findings.append(("P11", "MINOR" if grades["phase"] == "FAIL" else "MAJOR",
                         "At least one qualified start misses the measured phase SNR threshold of five."))
    if grades["dynamics"] == "FAIL":
        findings.append(("P12", "MAJOR",
                         "At least one start fails the frozen HMC acceptance, numerical-failure or phase-path test."))
    if grades["ward"] == "FAIL":
        findings.append(("P13", "MAJOR", "At least one radial-sector Ward check misses its threshold."))
    for index, key in enumerate(("cross_start", "doubled_block", "radial_cutoff"), 14):
        if grades[key] == "FAIL":
            findings.append((f"P{index}", "MINOR", f"Frozen {key.replace('_', ' ')} robustness check fails."))
    with (ROOT/"findings.tsv").open("w") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(("id", "severity", "finding"))
        writer.writerows(findings)
    tally = {s:sum(sev==s for _, sev, _ in findings) for s in SEVERITIES}
    lines = [
        "# Wave 24P — Massless IKKT SU(5) Spark CPU pilot", "",
        f"**Verdict {result['verdict']}.** Core Link 2 remains PARTIAL and Gate 4 remains OPEN.", "",
        "| Task | Verdict | Evidence |", "|---|---|---|",
        "| 0. Freeze | PASS | Three gate files committed before the connection and tracked launch. |",
        f"| 1. Spark preflight and portability | {grades['kernel']} | "
        f"{'Tracked fixed-case compare archived' if spark else 'Five-case macOS control available. Spark kernel output unavailable'} |",
        f"| 2. Warm-up and production | {grades['blocks']} | "
        + ", ".join(f"{name}, {row['n_post']} post-warm-up sweeps" for name, row in result["starts"].items()) + " |",
        f"| 3. Decay and cost scaling | {scale['grade']} | "
        + (f"F1/F2/F3 use N=3,4,5 ({scale['SU5_precision']})" if scale.get("models")
           else scale.get("reason", "Blocked by missing production inputs.")) + " |",
        f"| 4. Formalization | PASS | Lean 4.36.0, {lean['theorems']} public theorems, "
        f"{len(lean['mutations'])} live failing mutations. |",
        "| 5. Handoff | See archived checks | Analysis, tables, figures and code accompany the handoff. |", "",
        "## Frozen grades", "", "| Gate | Grade |", "|---|---|",
        *(f"| {name.replace('_', ' ')} | {grade_value} |" for name, grade_value in grades.items()), "",
        "## Certified", "",
        "The adjoint dimension is 24 and the Euclidean Weyl matrix dimension is 384. "
        "The radial degree is 432 from 240 real bosonic coordinates and the degree-192 Pfaffian. "
        "At every angular configuration with positive quartic action, the radial density is proportional to "
        "r to the power 431 times exp(−S_B), with S_B proportional to r to the fourth power. "
        "The conditional distribution of S_B is Gamma(shape 108, rate 1), giving the Ward target 432. "
        "This is a radial-sector check only. It is blind to phase and angular sampling errors.", "",
        "For unit phase weights the total single-draw variance is 1 − |mean phase|². The square root gives "
        "the frozen sigma_max. The conservative SNR proxy combines it with the estimated phase autocorrelation. "
        "The measured SNR uses the complex delete-block jackknife. The block size is max(50, ceil(20 times "
        "the largest estimated integrated autocorrelation time)), using both phase components and the full "
        "observable suite. Doubled blocks and radial cutoffs test sensitivity within each observed series.", "",
        "Lean verifies dimension and degree arithmetic, finite unit-modulus variance in denominator-cleared "
        "rational coordinates, block-floor implications and CPU cap arithmetic subject to the component bounds. "
        "The analytic radial integral and numerical HMC validation stand outside the Lean certificate.", "",
        "## Numerical", "",
        "The code uses the massless model at Omega = 0. The deformed integral has a separate zero-deformation limit. "
        "[Komatsu et al., section 4.2 and Appendix A](https://www.alphaxiv.org/abs/2411.18678).", "",
        "The fixed-case kernels use independent commutator and structure-constant assembly and independent "
        "Pfaffian algorithms. The 24O archive contains five residual vectors and determinant unit phases. "
        "The same five-case macOS replay records action, signed anchored Pfaffian phase and full force for direct comparison.", "",
    ]
    worst = lambda obj, key: max(r[key] for r in obj["cases"])
    lines += [f"macOS replay maxima are {worst(mac, 'phase_abs'):.4g} for phase, "
              f"{worst(mac, 'pf_squared_det_relative'):.4g} for the complex Pfaffian-square/determinant residual, "
              f"and {worst(mac, 'richardson_force_relative_max'):.4g} for the relative finite-difference force.", ""]
    if spark:
        cmp = spark["comparison"]
        lines += ["Spark/macOS portability maxima are " + ", ".join(
            f"{key} {worst(cmp, key):.4g}" for key in cmp["limits"]) + ". "
            + ("All five cases clear the frozen thresholds." if cmp["passed"] else "The frozen portability predicate fails."), ""]
    for row in preflights:
        seconds = row.get("wall_s")
        timing = f" after {seconds:.3g} s" if seconds is not None else ""
        lines += [f"Tracked preflight {row['exp_run_id']} recorded {row['status']}{timing}.", ""]
        if row.get("admitted"):
            lines += [f"Admitted Linux {row['arch']} on {row['host']} with load1 "
                      f"{row['load1']:.3f}, {row['mem_avail_gb']:.3f} GB available memory and "
                      f"{row['peak_rss_mb']:.3f} MB peak RSS. Application CPU "
                      f"{row['core_s']:.4g} seconds.", ""]
        if row.get("status") == "dependency-mismatch":
            observed = row["observed_versions"]
            lines += [f"The system stack was Python {observed['python']}, NumPy {observed['numpy']} "
                      f"and SciPy {observed['scipy']}. The first snapshot's same-version check stopped "
                      "the process before any fixed configurations. The retry pinned these Linux versions "
                      "and kept the original numerical tolerances.", ""]
        if row.get("status") == "submitting-stall":
            lines += ["The job stayed in submission until the frozen circuit breaker. The tracked runner "
                      "exposed no application log, so load, available memory and RSS for that attempt "
                      "are absent. No application CPU was observed during submission. "
                      "The portability certificate required for HMC remains missing.", ""]
    lines += ["![Fixed-case residuals](figures/kernel_residuals.png) "
              "The dashed line is the frozen tolerance. Smaller residuals use the 1e-6 display floor in tolerance units.", ""]
    for name, row in result["starts"].items():
        if not row["n_post"]:
            continue
        flag_rate = row["node_flag_rate"]
        flag_text = f"{flag_rate:.2%}" if flag_rate is not None else "unavailable"
        lines += [f"### {name}", "",
                  f"Post-warm-up sweeps {row['n_post']}, maximum IAT {row['tau_max']:.3g}, "
                  f"block size {row['B']}, complete blocks {row['K_blocks']}. "
                  f"Acceptance {row['acceptance']:.4f}, {row['mean_leapfrog_steps']:.3g} mean leapfrog steps, "
                  f"{row['mean_trajectory_length']:.4g} mean trajectory length and "
                  f"{row['c5_cpu_per_sweep']:.4g} production CPU seconds per sweep. "
                  f"Accepted-node winding count {row['node_windings']}. "
                  f"Accepted trajectories over the frozen node-increment threshold "
                  f"{flag_text}. Numerical-failure fraction {row['numeric_failure']:.2%}. "
                  f"Doubled-block grade {row['doubled_block']['grade']}. "
                  f"Radial-cutoff grade {row['radial_cutoff_grade']}.", ""]
        if nominal := row["nominal"]:
            lines += [f"Complex blocked phase {nominal['phase']}, measured SD {nominal['SD_meas']}, "
                      f"measured SE {nominal['SE_meas']}, unit-modulus bound {nominal['sigma_max']}, "
                      f"measured SNR {nominal['SNR_meas']} and conservative planning SNR "
                      f"{nominal['SNR_bound']} (clears five: {nominal['bound_clears_5']}).", ""]
        if double := row["doubled"]:
            lines += [f"Doubled blocks {double['blocks']}, measured SNR {double['SNR_meas']}, "
                      f"unit-bound proxy {double['SNR_bound']}.", ""]
        if row.get("ward"):
            for name_ward, point in row["ward"].items():
                if point:
                    lines += [f"Radial-sector check only. {name_ward.upper()} 4⟨S_B⟩ "
                              f"{point['mean_4SB']:.3f} ± {point['SE']:.3f} SE, "
                              f"target 432, standardized residual {point['z']}.", ""]
    if result["cross_start"]:
        compared = [(abs(value), name) for name, value in result["cross_start"].items()
                    if value is not None]
        if compared:
            worst_z, observable = max(compared)
            lines += [f"The largest cross-start absolute standardized difference is {worst_z:.3f} "
                      f"for {observable}. The frozen limit is 3.5.", ""]
    lines += [
        "## Scaling and handoff", "",
        "SU(3) contributes a real-sign average. SU(4) contributes a complex-phase modulus. "
        "[Nishimura and Vernizzi, section 2](https://www.alphaxiv.org/abs/hep-th/0003223).", "",
        "![Phase readiness](figures/phase_readiness.png) The markers are pooled 24I/X24I measurements "
        "at SU(3) and SU(4), and SU(5) production when available. Whiskers show one standard error.", "",
    ]
    if scale.get("models"):
        lines += [f"Scaling precision label **{scale['SU5_precision']}**. The weighted production timing is "
                  f"{scale['c5']:.4g} CPU seconds per sweep. The fit is a planning estimate "
                  "conditional on the sampled chains and the assumed decay and cost laws.", "",
                  "| Model | N | Phase prediction | Central CPU core-h/start | Stress CPU core-h/start |",
                  "|---|---|---|---|---|"]
        for model, fit in scale["models"].items():
            for n, cost in fit["costs"].items():
                central, stress = cost["central"], cost["stress"]
                if central and stress:
                    lines += [f"| {model} | {n} | {central['phase']:.4g} | {central['hours']:.4g} | {stress['hours']:.4g} |"]
        lines += ["", "Fixed-budget crossings against 16 and 30 hypothetical core-hours are stored in "
                  "the analysis. Those crossings do not estimate a measured phase-DOS speed advantage.", ""]
        if anchored := scale["su5_data_anchored_snr5"]:
            lines += ["| SU(5) start | SNR-five production sweeps from blocked SE | CPU core-h including 600 warm-up sweeps |",
                      "|---|---|---|"]
            for start, methods in anchored.items():
                if measured := methods.get("measured_block_se"):
                    lines += [f"| {start} | {measured['sweeps']} | {measured['with_600_warmup_core_h']:.3f} |"]
            residual = scale["models"]["F2"]["fit_residuals"]["5"]["observed_minus_fit_over_se"]
            lines += ["", f"The observed SU(5) phase differs from the F2 fit by {residual:.2f} observed standard errors. "
                      "The data-anchored estimates scale the measured blocked SNR within each start. "
                      "They assume inverse-square-root error scaling and address phase SNR alone. "
                      "The dynamics and radial-cutoff failures remain independent readiness limits.", ""]
    else:
        lines += ["The all-N fits and SU(5), SU(6) and SU(8) SNR-five cost projections require a measured SU(5) production point and sweep timing.", ""]
    lines += [
        "An empirical phase-DOS/LLR crossover requires a matched-precision cost curve. "
        "The [readiness specification](readiness_spec.md) gives the comparison contract and the separate GB10 checks.", "",
        "Full grade and numeric leaves are in [analysis](results/analysis.json) and [handoff](wave24_handoff.json). "
        "The [CPU ledger](results/cpu_ledger.jsonl) distinguishes observed application CPU from submission and connection records. "
        "The [finding register](findings.tsv) records " + ", ".join(f"{s} {v}" for s, v in tally.items()) + ".", "",
        "Run python3 -B reproduce.py --check for deterministic archived replay. "
        "The [method decisions](decisions.tsv) and [verified sources](sources.tsv) document choices and provenance.", "",
        "## Honest Open Limits", "",
        "A finite-N readiness result would be a method check for reweighting. It leaves large-N symmetry breaking, "
        "Lorentzian time, dynamical (3+1)D expansion and full gravitational consistency open. A radial Ward pass "
        "cannot diagnose angular equilibration or phase sampling. Phase-path increments are sampled only at leapfrog nodes. "
        "GB10 FP64 has no throughput measurement here. This CPU pilot incurred zero paid remote spend.", "",
    ]
    (ROOT/"report.md").write_text("\n".join(lines))


if __name__ == "__main__":
    write()
