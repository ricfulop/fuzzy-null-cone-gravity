"""Write the scoped report from the saved evidence and Lean verification."""
from math import sqrt

from reproduce import DESIGN_SHA, read
from storage import ROOT


def phase_text(record):
    est = record["double"]
    p = est["phase"] if est else record.get("unblocked_phase")
    if p is None:
        return "—"
    s = f"{p[0]:.6f} {p[1]:+.6f}i"
    return s + (f" ± {est['phase_se']:.6f}" if est else " (descriptive)")


def ward_text(record, kind):
    if record["double"]:
        e = record["double"]["observables"]["ward"][kind]
        return f"{e[0]:.3f} ± {e[1]:.3f}" if e else "unresolved"
    pq = record.get("unblocked_ward_pq")
    return f"{pq:.3f} (descriptive)" if pq is not None and kind == "pq" else "—"


def chain_line(name, c):
    est = c["double"]
    snr = c.get("snr_min")
    snr = f"{snr:.2f}" if snr is not None else ("∞ (positive phase)" if est and est["phase_zero_se"] else "—")
    count = str(est["count"]) if est else "—"
    acc = f"{c['acceptance']:.3f}" if "acceptance" in c else "—"
    return (f"| {name} | {c['measurements']:,} | {c.get('block_size', '—')} | {count} | {acc} | "
            f"{phase_text(c)} | {snr} | {ward_text(c, 'pq')} | {ward_text(c, 'rw')} |")


def build():
    result = read("results.json")
    cal, su4 = read("calibration.json"), read("su4.json")
    audit, archive = read("kernel/cross_checks.json"), read("archive_log.json")
    lean = read("lean_status.json")
    label = result["verdict"]
    grades = result["grades"]
    tasks = result["tasks"]
    chain_names = (("SU(2)", cal["su2"]), ("SU(3)", cal["su3"]),
                   ("SU(4), spread", su4["chains"]["su4_spread"]),
                   ("SU(4), near commuting", su4["chains"]["su4_commuting"]))
    next_job = result["next_computation"]
    phase = "A GO is a recommendation to consider the next frozen CPU pilot." if label == "REWEIGHT-GO" else (
        "The recommendation is HOLD at the scope of this numerical preflight.")
    lines = [
        "# Wave 24 Track 24I · Full-phase reweighting of massless Euclidean IKKT",
        "",
        f"**{label}.** {phase} Core Link 2 remains PARTIAL and Definition-of-Done Gate 4 remains OPEN.",
        f"The next eligible Link 2 computation is **{next_job['name']}**, capped at "
        f"**{next_job['core_hours_cap']} local CPU core-hours**, under separate authorization.",
        "",
        "| Core link | Status in this track | Evidence and blocker |",
        "|---|---|---|",
        "| 1 | Unassessed | Outside this preflight. |",
        "| 2 | PARTIAL | Direct massless phase-quenched evidence with the full Pfaffian restored. The grade table reports the achieved scope. |",
        "| 3 | Unassessed | Outside this preflight. |",
        "| 4 | Unassessed | No derived experimental prediction. |",
        "| Bonus | Unassessed | No inference about either paper's regulator. |",
        "",
        "## Task grades",
        "",
        "| Task | Grade | Evidence |",
        "|---|---|---|",
        f"| 0. Freeze | {tasks['0']} | Committed at `{DESIGN_SHA}` before any massless numerical work. |",
        f"| 1. Stored polarized shape | {tasks['1']} | Shape distributions at the archived high slot. |",
        f"| 2. Massless kernel | {tasks['2']} | Dense independent force, Pfaffian and path checks. |",
        f"| 3. SU(2)/SU(3) calibration | {tasks['3']} | Small-N Ward and phase controls, plus the projection. |",
        f"| 4. SU(4) two-start preflight | {tasks['4']} | Phase, overlap in sampled radius, Ward, blocking and cutoff sensitivity. |",
        f"| 5. Recommendation | {tasks['5']} | Computed from the frozen reducer. See [follow-up designs](next_step.md). |",
        "",
        "## Frozen conventions and admissibility",
        "",
        "The real bosonic coordinates span the traceless Hermitian matrices in a trace-orthonormal basis. The compact SU(N) orbit volume cancels. "
        "The quartic normalization is $S_B=-\\frac14\\sum_{I,J}\\operatorname{Tr}[X_I,X_J]^2$. "
        "The Euclidean Weyl matrix has spin-first order and $\\bar\\gamma^{10}=i\\mathbf1$. "
        "Its Pfaffian uses the finite irreducible spin configuration as unit reference. "
        "The kinetic metric is unit Cartesian and the HMC action is $S_B-\\log|\\operatorname{Pf}M|$. "
        "Every eighth sweep refreshes the radius conditionally at fixed angle. The recorded Ward statistic is measured before that refresh. "
        "[Komatsu et al., Eq. (3.4) and Appendix A](https://www.alphaxiv.org/abs/2411.18678)",
        "",
        "**Certified algebra.** For $d=N^2-1$, the bosonic measure scales as $t^{10d}$ and the degree-$8d$ Pfaffian as $t^{8d}$. "
        "Rescaling by $t=\\beta^{-1/4}$ gives $Z(\\beta)=\\beta^{-18d/4}Z(1)$ for the phase-quenched and full weights. "
        "With nonzero normalization the Ward targets for $4\\langle S_B\\rangle$ are 54, 144 and 270. "
        "The conditional radial law follows from the same radial change of variables, with $S_B$ Gamma-distributed with shape $18d/4$ at fixed angle. "
        "This tests normalization and implementation at the sampled precision. Radius traversals and cutoff sensitivity address different failure modes.",
        "",
        "For each of SU(2), SU(3) and SU(4), the absolute-integrability estimate allows growth degree $k<14$. "
        "The radius grows with degree 1 and squared radius and ordered inertia eigenvalues with degree 2. "
        "The latter have finite second moment by degree 4. Ward grows at degree 4 with a degree-8 second moment. "
        "The gaps, normalized commutator ratio and empirical tail/CDF indicators are bounded. "
        "All measured quantities therefore admit finite expectations and finite second moments in the phase-quenched measure, and in absolute value with the full measure. "
        "The one-matrix density tail prediction $|\\lambda|^{-15}$ is about one matrix eigenvalue, separate from the observed inertia and radial histograms. "
        "[Austing–Wheater §4](https://www.alphaxiv.org/abs/hep-th/0103159), [Krauth–Staudacher Eqs. (7), (12)](https://www.alphaxiv.org/abs/hep-th/9902113)",
        "",
        "$T=xx^\\top/N$ implies $\\operatorname{rank} T\\le\\min(10,N^2-1)$. "
        "The rank ceilings are 3, 8 and 10. In particular the SU(2) fourth gap is structurally zero. "
        "The ordered eigenvalue distributions of radius-matched isotropic finite-color Gaussian matrices already contain gaps. "
        "A finite-N ordered spectrum cannot prove spontaneous symmetry breaking.",
        "",
        "## Numerical evidence",
        "",
        "All uncertainty estimates use blocked jackknife standard errors. The verdict uses the smaller complex-phase SNR from nominal and doubled blocks, "
        "with $B\\ge\\max(50,20\\tau_{\\mathrm{int}})$ and the common complete doubled-block prefix. "
        "The reweighted columns use reflection-improved real ratios. The saved JSON includes complex ratios with uncertainty and denominators for diagnosis. "
        "An exact constant unit phase is recorded with zero SE and no finite SNR.",
        "",
        "| Chain | Post-burn rows | B | 2B blocks | HMC acceptance | Average phase ± complex SE | SNR | pq Ward | Reweighted Ward |",
        "|---|---:|---:|---:|---:|---|---:|---|---|",
        *[chain_line(name, c) for name, c in chain_names],
        "",
    ]
    if audit:
        rows = [c for n in ("2", "3", "4") for c in audit[n]["cases"]]
        lines.extend([
            f"The nine fixed matrices gave maximum relative force residual **{max(c['force'] for c in rows):.3g}**, "
            f"log-modulus residual **{max(c['logabs'] for c in rows):.3g}**, unit-phase residual **{max(c['phase'] for c in rows):.3g}**, "
            f"and reversal residual **{max(c['reversal'] for c in rows):.3g}**. The largest sampled fixed-path increment was "
            f"**{max(c['max_path_increment'] for c in rows):.3g} rad**. Dropping the tenth gamma term is detected at every N. "
            "The direct Householder and skew Schur routes agree on branch increments and unit phases. "
            "The finite paths were sampled at 32 substeps per drift; this is numerical continuity checking.",
            "",
            "CPU per fixed-geometry reference sweep (11 force steps, one phase evaluation, excluding HMC path monitoring) was "
            + ", ".join(f"{audit[n]['cpu_seconds_per_sweep']:.4g} s at SU({n})" for n in ("2", "3", "4")) + ". "
            "Measured production sweep costs, including path checks and varying lengths, can be reconstructed from the chain metadata. "
            "The kernel timing provides the stated throughput proxy for the frozen two-point projection.",
            "",
        ])
    if archive:
        lines.extend([f"Part A joins **{archive['3']['count']:,}** polarized SU(3) and **{archive['4']['count']:,}** SU(4) snapshots "
                      "to their contemporaneous top-slot phase by sweep and walker ID. Each archive blob's commit path and hash is recorded. "
                      "Part A is a method check. The tilted high-deformation shape and the commuting-branch small-deformation limit are different from the direct massless integral. "
                      "[Komatsu et al., §4.2](https://www.alphaxiv.org/abs/2411.18678), "
                      "[Chou et al.](https://www.alphaxiv.org/abs/2507.18472)",
                      "", "![Polarized archive cumulative gap and radius distributions](figures/archive_shapes.png)", ""])
    projection = cal["projection"]
    if projection["grade"] in ("STOP", "PROCEED"):
        p = projection["sensitivities"][0]
        target_snr = p["snr"] * sqrt(23400 / projection["per_start_measurements"])
        lines.extend([f"The two-point projection gives $|m_4|={p['m4']:.6f}$ and SNR **{p['snr']:.2f}** per full 2.5-core-hour start "
                      f"at the reference timing. The resulting projection grade is **{projection['grade']}**. "
                      "The fit assumes log-linear decay with color dimension and a specified phase autocorrelation proxy. "
                      f"Using the same model at the configured target of 23,400 post-burn rows gives SNR {target_snr:.2f}. "
                      "The direct SU(4) estimates take precedence whenever available and qualified.",
                      ""])
    else:
        lines.extend([f"Calibration projection **OPEN**. {projection['reason']}.", ""])
    if any(c["measurements"] for _, c in chain_names[2:]):
        shape = read("shape.json")
        lines.extend([
            "![Massless SU(4) cumulative gap and radius distributions](figures/massless_su4_shapes.png)",
            "",
            "The figures are descriptive empirical cumulative masses, with a single separate series per start. "
            "The underlying 64-bin histograms include all ten ordered eigenvalues, both gaps and the commutator ratio. "
            "Their raw row data are hashed, and dispersion of each ensemble mean is given in the chain summaries. "
            "The synthetic control matches the radius of each observed configuration by construction. "
            "For every observable the shape file includes the largest absolute cumulative difference from the control at the common bin edges. "
            "The gap examples below are descriptive distances without a significance test.",
            "",
            "| Shape data | Gap 3 distance, pq / reweighted | Gap 4 distance, pq / reweighted |",
            "|---|---:|---:|",
        ])
        for key, name in (("polarized_su3", "Polarized SU(3)"), ("polarized_su4", "Polarized SU(4)"),
                          ("su4_spread", "Massless SU(4), spread"),
                          ("su4_commuting", "Massless SU(4), near commuting")):
            if key in shape:
                differences = [shape[key]["distributions"][gap]["max_cumulative_difference_from_control"]
                               for gap in ("gap3", "gap4")]
                entries = [" / ".join(f"{s[method]:.3f}" if s[method] is not None else "—"
                                      for method in ("pq", "rw")) for s in differences]
                lines.append(f"| {name} | {entries[0]} | {entries[1]} |")
        lines.extend([
            "",
            "| Chain | Split-half traversals | Radius median | Radius 99% | Maximum radius | Max accepted-path step phase |",
            "|---|---|---:|---:|---:|---:|",
        ])
        for name, c in chain_names:
            if "radial_quantiles" in c:
                q = c["radial_quantiles"]
                lines.append(f"| {name} | {c['traversals_by_half']} | {q['0.5']:.4f} | {q['0.99']:.4f} | "
                             f"{q['1']:.4f} | {c['path_steps']['abs_max_increment']:.3f} rad |")
        lines.append("")
        path_counts = [c.get("path_steps", {}).get("accepted_paths_with_increment_ge_pi_over_two", 0)
                       for _, c in chain_names[2:]]
        lines.extend([
            f"Production monitoring found {path_counts[0]} and {path_counts[1]} accepted SU(4) paths with a "
            "$\\pi/2$ or larger increment between integration nodes. These intervals do not resolve winding. "
            "Every measurement uses its directly evaluated endpoint Pfaffian, so the weights do not depend on discrete winding.",
            "",
        ])
        paired = su4["start_z"]
        if paired:
            worst = max((v, k) for k, v in paired.items() if v is not None)
            lines.extend([f"Largest defined independent-start discrepancy **{worst[0]:.2f} SE** ({worst[1]}). "
                          "Start, doubled-block and radial-cutoff grades and the per-observable shifts are serialized in [su4.json](su4.json).", ""])
        for name, c in chain_names[2:]:
            for item in c.get("radial_cutoff_comparison", []):
                if item["pass"] is not None:
                    bad = ", ".join(k for k, v in item["details"].items() if not v[2]) or "none"
                    lines.append(f"- {name}, $R\\le {item['cutoff']:.4f}$, omitted {item['removed']} prefix rows. Out-of-tolerance shifts {bad}.")
        lines.append("")
        lines.extend([
            "The primary Ward control uses the pre-refresh quartic action. The paired cutoff Ward comparison uses the action at the same "
            "post-refresh configuration as the radius, reconstructed as four times the saved commutator ratio times $(N R^2)^2$. "
            "This coordinate alignment was corrected before inspecting SU(4) estimates and leaves the frozen cutoffs and thresholds intact.",
            "",
        ])
    lines.extend([
        "## Findings and Definition-of-Done",
        "",
        "| Criterion | Severity | Grade | Finding |",
        "|---|---|---|---|",
        *[f"| {f['criterion']} | {f['severity']} | {f['grade']} | {f['finding']} |" for f in result["findings"]],
        "",
        "Erratum 62 grants polarized results finite-N method credit. This track supplies the direct massless method test at the available precision. "
        "The Definition-of-Done nonperturbative UV gate receives the massless finite-N evidence shown above. "
        "The large-N and dynamical emergence requirements remain open.",
        "",
        "## Reproduction and accounting",
        "",
        "From this folder, set the thread and Lean environment in the brief plus `VECLIB_MAXIMUM_THREADS=1`. "
        "Run `python3 -B reproduce.py --check`, `python3 -B -m figures.draw`, `python3 -B lean_verify.py` and "
        "`python3 -B -m pytest -p no:cacheprovider -W error -v`. "
        "The archived chain chunks store finite arrays, exact checkpoint positions in double precision and PCG64 state. "
        "Use `run_preflight.py` for fresh chunks on local CPU, or supply the existing checkpoint directory to resume. "
        "The project checkout with the pinned 23H objects must be available for a fresh Part A extraction. "
        "Replay from the committed outputs requires no archive extraction.",
        "",
        f"Metered stage CPU **{result['budget']['accounted_core_hours']:.4f} core-hours**, maximum chain chunk "
        f"**{result['budget']['max_chain_chunk_cpu_seconds']:.2f} CPU seconds**. The 8-hour ceiling includes the analysis reserve. "
        "Git reads, process startup, and checkpoint encodes add minor overhead outside the per-trajectory timers. "
        "Compute ran locally with one serial worker and the frozen load guard. Remote spend \\$0. No push or PR.",
        "",
        f"Lean {lean['theorems']} theorems, {lean['warnings']} warnings, {lean['sorry']} sorry, "
        f"{len(lean['live_mutations'])} live failing mutations. Arithmetic covers matrix dimensions, Ward degree counts, "
        "the Gram rank cap once the two linear-algebra inequalities are supplied, and the planned and rounded measured budgets. "
        "The matrix-factorization rank argument and all stochastic claims are outside the Lean certificate.",
        "",
        "## Honest Open Limits",
        "",
        "1. The two starts and tail comparisons cover sampled radii and the time scales resolved by blocked estimates. Rare tail events and long mixing times remain open.",
        "2. The phase estimator uses the model's exact reflection symmetry and absolute Pfaffian orientation. Finite path substeps cannot prove absence of intermediate zeros.",
        "3. The SU(2)/SU(3) phase fit assumes a decay law and can be misleading where SU(3)'s real sign becomes a complex phase at SU(4). It has no force as a bound on higher N.",
        "4. Finite-N Euclidean shape and phase behavior leave large-N order, Lorentzian time and dynamical (3+1)D expansion open. There is no inference about the distinct regulators in Papers I and II.",
        "",
    ])
    (ROOT / "report.md").write_text("\n".join(lines))


if __name__ == "__main__":
    build()
