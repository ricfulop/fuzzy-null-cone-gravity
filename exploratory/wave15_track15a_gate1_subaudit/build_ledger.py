"""Populate the report's executive table and quantitative paragraphs from evidence."""

import json
from pathlib import Path
import re


HERE = Path(__file__).resolve().parent


def read(name):
    return json.loads((HERE / f"{name}.json").read_text())


def replace_block(report, name, content):
    opening, closing = f"<!-- {name} -->", f"<!-- end {name} -->"
    if closing in report:
        pattern = re.escape(opening) + ".*?" + re.escape(closing)
        return re.sub(pattern, lambda _: f"{opening}\n{content}\n{closing}", report, flags=re.S)
    assert report.count(opening) == 1
    return report.replace(opening, f"{opening}\n{content}\n{closing}")


def main():
    math = read("math_results")
    pantheon = read("pantheon_results")
    lean = read("lean_results")
    replay = read("suite_results")
    cases = pantheon["cases"]
    fit = cases["full"]
    q95 = fit["laplace_refinement_q95_beta_prior_upper"]
    spec = math["spectrum"]
    rows = []

    def add(id, probe, severity, claim, audited, value, file, notes):
        rows.append({"id": id, "probe": probe, "severity": severity, "claim_audited": claim,
                     "audited_value": audited, "recomputed_value": value, "evidence_file": file,
                     "notes": notes})

    add("G1-01", 1, "VERIFIED_PASS", "Photon propagation does not force the cubic graviton coupling to vanish",
        "a3 independent without matching", math["photon"], "math_results.json",
        "Two EFT choices with identical leading photon observables and different cubic graviton couplings.")
    add("G1-02", 2, "VERIFIED_PASS", "L-m1 crossing of the dispatch floor", 302,
        spec["first_below"]["1.0396"], "math_results.json",
        "First mode below the dispatch floor 1.0396 is 302.")
    add("G1-03", 2, "CRITICAL", "Executive and lead range claims for all angular modes",
        ["(1.039596, 1.137058]", "(1.0395957, 1.1370578]"],
        {"first_below_1.039596": spec["first_below"]["1.039596"],
         "exact_limit": spec["limit"], "maximum_at_l2": spec["samples"]["2"]}, "math_results.json",
        "The executive floor fails at 1213 and the alternate upper endpoint misses l = 2.")
    add("G1-04", 3, "VERIFIED_PASS", "Projected Jacobiator and projected bracket flux are negatives",
        "J + Q = 0", math["ward"], "math_results.json",
        "Bilinearity plus Jacobi gives the identity, including a witness with both terms nonzero.")
    add("G1-05", 3, "MAJOR", "Ward residual naming and scope of L-V2",
        "W3 + Q-flux = 0 in every model",
        {"jacobiator_sum": 0, "action_sum": "unprojected Ward residual"},
        "math_results.json", "The action Ward residual needs its full-action invariance premise.")
    add("G1-06", 4, "CRITICAL", "Track 4 Pantheon+ 95% exclusion flag (T4B-C1)",
        {"track4_q95": .0973, "gate1_profile": .108},
        {"delta_chi2_at_0p10": fit["delta_chi2_at_0p10"], "profile_95": fit["profile_95"],
         "deterministic_q95_beta_0p45": q95["0.45"]}, "pantheon_results.json",
        f"Independent 95% profile bound {fit['profile_95']:.5f}, with Δχ²(0.10) = {fit['delta_chi2_at_0p10']:.4f}.")
    add("G1-07", 4, "MAJOR", "Model dependence of the amplitude anchor (T4B-M1)",
        {"profile_without_planck_sigma8": .134}, cases["free_sigma8"], "pantheon_results.json",
        f"Free amplitude moves the profile upper bound to {cases['free_sigma8']['profile_95']:.5f}.")
    add("G1-08", 5, "CRITICAL", "Track 4 a3 measured verdict (T4C-C1)",
        "data requires a3 = 0", math["sources"]["track4_boolean_literals"], "math_results.json",
        "The critical flag at Front C line 607 is literal True.")
    add("G1-09", 6, "CRITICAL", "v1 spin-cap and entropy claims (RPL-C1/C3)",
        "P1 eliminated; Double Entropic Bound refutes volume law",
        [math["sources"]["v1_true_by_construction"][k] for k in ("1", "7")], "math_results.json",
        "T1 assumes the spin cap and T7 has no entropy-bound premise or conclusion.")
    add("G1-10", 6, "CRITICAL", "v1 entropy-factor and regulator evidence (RPL-C2/C4)",
        "Type II₁ cures entropy; four walls constrain induced alpha_CS",
        {k: math["sources"]["v1_partial"][k] for k in ("8", "10")}, "math_results.json",
        "Free labels and existential witnesses cannot demonstrate a physical factor or Pfaffian restriction.")
    add("G1-11", 6, "CRITICAL", "v1 reduction ledger (RPL-C5)",
        "Physical input reduction 6 to 5 before uplift",
        math["sources"]["v1_witnesses"], "math_results.json",
        "The ledger reduces literal counts. The named closure admits k_BY = 36 and 1 at fixed other locks.")
    add("G1-12", 6, "CRITICAL", "Four v1 reported negative controls (RPP-C1)",
        "4/4 negative controls", math["sources"]["v1_control_values"], "math_results.json",
        "Two True literals, the inverse-scale ratio 100 and the radius ratio 4 are constructed to pass.")
    add("G1-13", 6, "VERIFIED_PASS", "Gate 1 headline-level classification of lattice v1",
        "6 outright in 17, 2 mixed cases",
        {"outright": math["sources"]["v1_true_by_construction"],
         "mixed": math["sources"]["v1_partial"], "also_contains_assumed_conjunct": [16]},
        "math_results.json", "Six headline defects reproduce. T16 adds a partial restatement if every conjunct counts.")
    add("G1-14", 7, "VERIFIED_PASS", "Lattice v2 Lean syntax, axioms, original mutations and link record count",
        {"theorems": 57, "records": 21, "mutants_rejected": 8},
        {"theorems": lean["v2"]["theorem_count"], "links": lean["link_count"],
         "unique_targets": lean["distinct_link_targets"], "original_mutants": len(lean["reported_mutations"]),
         "new_rejected_mutants": len(lean["new_mutations"]), "axioms": lean["v2"]["axiom_union"]},
        "lean_results.json", "57 clean declarations, 21 records targeting 20 declarations, and 11 false mutations rejected.")
    add("G1-15", 7, "MAJOR", "Lattice v2 edge typing and Ward/purity claim",
        "21 checked typed edges including mixedness independence", lean["label_weakening"],
        "lean_results.json", "Changing the purity witness still compiles. Named theorem checks give no physical purity link.")
    add("G1-16", 8, "CRITICAL", "Paper II v0.5.3 source mismatches (CIT-1/CIT-2)",
        "Entropy nonnegativity equivalence and removal of rank-one projections",
        math["sources"]["citation_comparison"], "math_results.json",
        "Theorems 7, 9 and 11 address orthogonal exclusivity, nonselective measurement and the classical limit.")
    add("G1-17", 8, "CRITICAL", "Paper II v0.5.3 Type II₁ claim (P2V-C2)",
        "Finite block analogue certifies absence of rank-one projections",
        math["algebra"]["projector_4x4_rank"], "math_results.json",
        "The finite matrix block has a rank-one idempotent.")
    add("G1-18", 8, "MAJOR", "Gate 1 direct entropy contradiction subclaim (P2V-C1)",
        "S_phys ≥ 0 contradicts negative ΔS_II1", "No equality of entropy variables in the manuscript",
        "math_results.json", "Downgrade the contradiction component, while keeping the unsupported entropy bound CRITICAL.")
    add("G1-19", 8, "VERIFIED_PASS", "T4B-V2 and T4B-V1 supernova handling",
        {"pantheon_omega_m": .3314, "des_omega_m": .3518}, pantheon["sn_only"],
        "pantheon_results.json", "Pantheon+ 1,590 selected rows and Ωm = 0.33143. DES total covariance yields 0.35186.")
    add("G1-20", 8, "VERIFIED_PASS", "T4B-V3 Model C background and corner portion of L-V2",
        "Constant w_shift and full-sphere monopole",
        {k: math["algebra"][k] for k in ("w_shift", "cap_factorization", "full_sphere_legendre_integrals")},
        "math_results.json", "Independent continuity equations and cap/monopole algebra reproduce.")
    add("G1-21", 8, "VERIFIED_PASS", "RPL-V1 v1 compile and T4B-V5 Planck distance constants",
        "17 public declarations; CHW19 base flat LCDM constants",
        {"lean": lean["v1"]["theorem_count"], "axioms": lean["v1"]["axiom_union"],
         "cmb": next(s for s in read("literature_evidence")["primary_sources"] if s["id"] == "CHW-2019")},
        "lean_results.json", "The v1 declarations compile cleanly. The base Planck means and correlations match CHW19 Table 1.")
    add("G1-22", 8, "MAJOR", "L-V1 physical SDP proof and description of the abstract triangle",
        "P2S-C1 reproduced formally; reported triangle rejects (1,3)",
        math["algebra"]["triangle"], "lean_results.json",
        "Lean certifies a different toy triangle and conditional physical slice arithmetic. Regrade the physical proof.")
    add("G1-23", 1, "MAJOR", "Track 4 and Gate 1 IXPE interpretation (T4C-m2 subclaim)",
        "7.6% detection at 2–8 keV, attributed to 2023 or alternatively 2025",
        {"Peirson_2023": "21.7% detection in selected 2–4 keV bin",
         "Agudo_2025": "7.4% upper limit at 3 sigma in 2–8 keV"},
        "literature_evidence.json", "Neither primary source supports that detection-based bound.")
    add("G1-24", 9, "VERIFIED_PASS", "Ancestry of Gate 1 and the audited branches",
        "Final and parent clean. Track 4 and Track 2 descend from quarantine.",
        math["ancestry"], "math_results.json", "Pinned ancestry confirmed. No Track 2 dependency located.")
    add("G1-25", 9, "MAJOR", "Portable suite and interpreter flakiness",
        "91/91 on author's host; fatal crash on one earlier attempt", replay["runs"],
        "suite_results.json", "Detached replay exposes the baked path guard defect and captures a native crash.")

    ledger = {"audited_commit": "08845d8", "verdict": "HOLD", "findings": rows}
    (HERE/"audit_results.json").write_text(json.dumps(ledger, indent=2, ensure_ascii=False,
                                                        allow_nan=False) + "\n")
    table = ["| ID | Probe | Severity | Evidence | Evidence file |",
             "|---|---:|---|---|---|"]
    for item in rows:
        table.append("| {id} | {probe} | {severity} | {notes} | `{evidence_file}` |".format(**item))

    fit_text = [
        "The rebuilt primary fit uses 1,590 Pantheon+ rows with zHD > 0.01, including 10 rows marked as calibrators, their symmetrized full STAT+SYS covariance, DESI DR2 BAO, SDSS DR12 fσ8 and the compressed Planck terms. I used direct log-redshift Gaussian quadrature, DOP853 for growth, Cholesky whitening and exact analytic elimination of the magnitude offset and linear growth amplitude. Flat magnitude marginalization and magnitude profiling differ by a parameter-independent determinant at fixed covariance. The source covariance, several other choices and every raw file digest are in the evidence JSON.",
        "",
        "| Configuration | Best β | Δχ² at 0.10 | One-sided 95% β upper |",
        "|---|---:|---:|---:|",
    ]
    labels = {"full": "Full covariance, flat M", "legacy_distance": "Legacy redshift distance grid",
              "diagonal": "Diagonal covariance only", "fixed_m_minus19p25": "Illustrative fixed M = −19.25",
              "gaussian_m_minus19p25_sd0p05": "Illustrative M prior, −19.25 ± 0.05 mag",
              "free_sigma8": "Free growth amplitude, flat M"}
    for key, label in labels.items():
        row = cases[key]
        upper = f"{row['profile_95']:.6f}" if row["profile_95"] is not None else "> 0.45"
        fit_text.append(f"| {label} | {row['beta_best']:.6f} | {row['delta_chi2_at_0p10']:.5f} | {upper} |")
    prior = ", ".join(f"{float(hi):.2f} → {value:.5f}" for hi, value in q95.items())
    fine_vs_coarse = max(abs(value-fit["laplace_q95_beta_prior_upper"][hi]) for hi, value in q95.items())
    fit_text.extend(["",
        f"The deterministic approximate marginal q95 for uniform β on [0, upper] is {prior}. "
        f"Halving the β grid spacing changes these quantiles by at most {fine_vs_coarse:.2g}. "
        "The nuisance integration uses a local Gaussian in the background parameters and exact truncated Gaussian integration over the linear growth amplitude at the local fit. "
        "Grid refinement does not bound the nuisance Gaussian approximation. The result at a 0.15 prior ceiling lies within that grid shift of 0.10. "
        "The broad-prior result is above 0.10 and below Gate 1's 0.104–0.106 Monte Carlo range.",
        "",
        f"Using Δχ² = 3.84 for the full case gives {fit['profile_95_chi2_3p84']:.5f}. "
        "The nominal one-sided profile uses Δχ² = 2.70554. Its 95% interpretation is approximate near β = 0 and the ghost-free edge. "
        f"The illustrative fixed magnitude increases optimized χ² by {cases['fixed_m_minus19p25']['chi2_min']-fit['chi2_min']:.1f}. "
        "It is a deliberately restrictive sensitivity check with poor fit and no external calibration. "
        "Altering the covariance or amplitude treatment changes the likelihood. "
        "Chen, Huang and Wang (arXiv 1808.05724, Table 1) give the Planck flat ΛCDM distance numbers used here, with an asymmetric acoustic-scale error rounded to 0.090.",
        "",
        "Figure in `gate1_crossings.pdf` and `gate1_crossings.png`. Panel a shows the two rounded floors and their first violating angular modes on log axes. Panel b shows deterministic one-sided profile limits from the table for the requested sensitivity checks.",
    ])

    replays = ["| Python hash seed | Warning mode | Passed | Failed | Skipped | Warnings | Exit | Fatal message |",
               "|---:|---|---:|---:|---:|---:|---:|---|"]
    for run in replay["runs"]:
        mode = "error" if run["strict_warnings"] else "default"
        if run["fatal_interpreter_message"]:
            partial = run["test_markers_before_abort"]
            replays.append(f"| {run['seed']} | {mode} | {partial['passed']} seen | {partial['failed']} seen | — | — | {run['exit_code']} | Yes |")
        else:
            replays.append(f"| {run['seed']} | {mode} | {run['passed']} | {run['failed']} | {run['skipped']} | "
                           f"{run['warnings']} | {run['exit_code']} | No |")
    isolated = replay["isolated_supernova_test"]
    isolated_pass = sum(run["exit_code"] == 0 for run in isolated)
    replays.extend(["",
        "The two portable-replay failures arise from one literal absolute path. Both tests expect the shell recipe's author-worktree path to equal the current clone path. "
        "The probe's string replacement then leaves the recipe unchanged. The supposed guard-negative control succeeds in applying the recipe to its throwaway target and the saved JSON diverges. "
        "The project worktree and audited branch remained untouched. "
        "Seed 23 crashed with default warning handling. The recorded stack starts in SciPy's BLAS/LAPACK function lookup inside `cho_solve`, called by the supernova-only replay test. "
        f"That test passed in {isolated_pass}/{len(isolated)} fresh isolated processes. "
        "The frame identifies the failure site. A root cause or hash-seed dependence remains undetermined. "
        "The crash investigation varies Python's hash seed with faulthandler enabled. Native library state and unrelated external runtime details remain uncontrolled. "
        "The suite invokes audited code as a historical replay. The independently graded scientific checks above do not use those imports.",
    ])

    path = HERE/"report.md"
    report = replace_block(path.read_text(), "findings-table", "\n".join(table))
    report = replace_block(report, "pantheon-detail", "\n".join(fit_text))
    report = replace_block(report, "suite-detail", "\n".join(replays))
    path.write_text(report)


if __name__ == "__main__":
    main()
