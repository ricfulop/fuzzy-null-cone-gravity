"""Render findings.tsv, wave24_handoff.json, results/chain_sha256.json and report.md from measured files."""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import handoff as H  # noqa: E402
import x24i  # noqa: E402


def f3(x, nd=3):
    return "n/a" if x is None else f"{x:.{nd}f}"


def chain_hashes():
    table = {}
    for p in sorted((HERE / "chains").rglob("*.npz")):
        table[str(p.relative_to(HERE))] = hashlib.sha256(p.read_bytes()).hexdigest()
    x24i.dump_json(HERE / "results" / "chain_sha256.json", table)
    return table


def write_findings(fs):
    cols = ["id", "source", "criterion", "finding", "severity_24i", "severity_audit", "basis", "kind"]
    lines = ["\t".join(cols)]
    for f in fs:
        lines.append("\t".join(str(f[c]).replace("\t", " ").replace("\n", " ") for c in cols))
    (HERE / "findings.tsv").write_text("\n".join(lines) + "\n")


def table(rows, head):
    out = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return "\n".join(out)


def precision_line(a, ch):
    """Achieved pooled precision against audit_design.json precision_targets_stated_before_running."""
    parts = []
    su4i = a.get("su4_indep")
    if su4i:
        parts.append(f"SU(4) pooled phase SE {su4i['se']:.4f} (target 0.008-0.013)")
        ses = [ch[k]["own"]["double"]["observables"]["ward"]["rw"][1] for k in ("su4_hmc_spread", "su4_hmc_commuting")
               if k in ch and ch[k]["own"]["double"] and ch[k]["own"]["double"]["observables"]["ward"]["rw"]]
        if ses:
            parts.append(f"reweighted Ward SE pooled {sum(x ** -2 for x in ses) ** -0.5:.2f} (target 0.4-0.8)")
    else:
        parts.append("SU(4) pooled phase SE not available (independent SU(4) chains incomplete)")
    p3 = a.get("su3_indep_pooled")
    if p3:
        parts.append(f"SU(3) pooled sign SE {p3['se']:.4f} over {len(p3['chains'])} chains (target <= 0.03)")
    return "; ".join(parts) + "."


def report(a, lean, ledger, h, fs, hashes):
    v, gr, fr = a["verdicts"], a["grades"], a["frozen_recomputation"]
    go, su3g = gr["go"], gr["su3"]
    c, inp = a["cost"], a["cost"]["inputs"]
    wb, wb3 = a["ward_blindness"]["su4"], a["ward_blindness"]["su3"]
    s3 = a["su3_24i"]
    fx = a["forensics_6ff03d8"]
    tot = H.ledger_totals(ledger[:h["ledger_lines_counted"]])
    ch = a["audit_chains"]
    su4i = a.get("su4_indep", {})
    f2 = c["F2_N2m4_fit_N3_N4"]
    kc = json.loads((HERE / "results" / "kernel_checks.json").read_text())
    am = json.loads((HERE / "amendments.json").read_text())
    L = []
    w = L.append
    w("# X24I audit of Track 24I: IKKT unpolarized reweighting preflight\n")
    w(f"**Verdict.** {h['verdict_line']}.\n")
    w("Cross-family audit (claude-opus-5.5) of Track 24I (gpt-6.2-sol) at commit "
      f"`{a['audited_commit'][:12]}`. The audit recommends; it does not decide. Every verdict below is computed by "
      "`verdict.py` (frozen in the design commit `0c7fc98` before any chain) from grades measured by `analysis.py`. "
      "Claims are tagged [certified] (exact argument or exact arithmetic, Lean where stated) or [numerical] "
      "(Monte Carlo or floating-point measurement with stated error).\n")
    # 1 task verdicts
    w("## 1. Verdict per task\n")
    rows = [
        ["P1 conventions", "CONFIRMED", "4<S_B> = 18d in both ensembles; Gamma(18d/4) radial law exact [certified]"],
        ["P2 kernel (probe A)", go["kernel"], f"{len(kc['fixed_configs'])} regenerated configs, {len(kc['chain_endpoints'])} "
         "chain endpoints, reflection, SU(3) reality [numerical]"],
        ["P3 statistics (probe B)", "REPRODUCED" if fr["reproduction"]["ok"] else "NOT REPRODUCED",
         f"{fr['reproduction']['su4_numbers_compared'] + fr['reproduction']['calibration_numbers_compared']} numbers, "
         f"max rel {max(fr['reproduction']['su4_max_rel'], fr['reproduction']['calibration_max_rel']):.1e}"],
        ["P3 SU(3) calibration", v["su3_calibration"], f"flips {s3['flips']}, SE ratio {s3['se_ratio']:.2f}"],
        ["P3 independent SU(4)", f"phase {go['indep_phase']}, Ward {go['indep_ward']}, dist {go['indep_dist']}",
         f"audit |<w>| {f3(su4i.get('abs'))} +- {f3(su4i.get('se'))} vs 24I {f3(a['su4_24i_pooled']['abs'])} +- "
         f"{f3(a['su4_24i_pooled']['se'])}"],
        ["P3 winding monitor", go["winding"], "forward-flip-back reversibility on 24I endpoints"],
        ["P4 6ff03d8", v["change_6ff03d8"], f"cutoffs pre {fr['grades_pre']['cutoffs']} / aligned {fr['grades_aligned']['cutoffs']}"],
        ["P5 shape", "CONFIRMED" if a["shape"]["rank_ok"] and a["shape"]["no_ssb_inference"] else "AMENDED",
         "rank caps, no SSB inference, Gaussian control descriptive, archive method only"],
        ["P6 Link 2 and next step", f"recommend ({v['recommendation']})", "see section 7"],
        ["REWEIGHT-GO", v["reweight_go"], "scope flags: " + ", ".join(go["scope_flags"])],
    ]
    w(table(rows, ["task", "verdict", "basis"]) + "\n")
    # 2 conventions
    w("## 2. Conventions [certified]\n")
    w("Write X = r Omega with |Omega| = 1. The measure d^{10d}X = r^{10d-1} dr dOmega, S_B(X) = r^4 S_B(Omega) and "
      "|Pf(X)| = r^{8d} |Pf(Omega)|, while the phase Pf/|Pf| depends on Omega only. Hence, for every fixed angle, "
      "4 S_B given Omega is 4 x Gamma(18d/4, 1) distributed and E[4 S_B | Omega] = 18d (54, 144, 270 at N = 2, 3, 4). "
      "Averaging over any angular law, the phase-quenched law or the phase-reweighted one, gives the same 18d, which "
      "is Z(beta) = beta^{-18d/4} Z(1) differentiated at beta = 1 (Nishimura-Vernizzi, hep-th/0003223, Eq. 17). "
      "24I's every-8th-sweep refresh S_B' ~ Gamma(18d/4) with X -> (S_B'/S_B)^{1/4} X is the exact radial conditional, "
      "so it leaves the target invariant. All observables used have radial degree <= 8 < 14 (Austing-Wheater, "
      "hep-th/0103159). Lean (`X24I.lean`) checks the degree count 10d + 8d = 18d, the targets and 16d = 2 x 8d.\n")
    w("Consequence: the Ward identity constrains only the radial conditional. It is blind to the angular "
      "distribution and to the phase, in both ensembles.\n")
    # 3 kernel
    fc = kc["fixed_configs"]
    w("## 3. Kernel (probe A) [numerical]\n")
    w(f"The audit kernel is 23H kernel A (`inputs/ikkt_a.py`, eaab119) at Omega = 0, phase by Parlett-Reid "
      f"(`inputs/ikkt_b.py`) cross-checked by Householder. On 24I's nine fixed configurations, regenerated from "
      f"seed 24000 with an identical basis (max difference 0), force agrees to "
      f"{max(x['force_rel_vs_24I_model'] for x in fc):.1e} relative, log|Pf| to "
      f"{max(x['logabs_abs_vs_24I'] for x in fc):.1e} and phase to "
      f"{max(x['phase_abs_vs_24I_model'] for x in fc):.1e}. On all {len(kc['chain_endpoints'])} stored 24I chunk "
      f"endpoints the recomputed phase matches the stored row to {max(x['phase_abs_vs_stored'] for x in kc['chain_endpoints']):.1e}. "
      f"Reflection Pf(PX) = conj Pf(X) and SO(10) invariance hold to {max(max(v2 for k2, v2 in r.items() if k2 != 'N') for r in kc['reflection']):.1e}. "
      f"SU(3): max |Im w| = {kc['su3_reality']['max_abs_imag']:.1e} over {kc['su3_reality']['n_configs']} configurations "
      "of four kinds, so the SU(3) weight is a real sign [certified by the null direction for d = 8 < 10, "
      "numerically confirmed]. Kernel grade: " + go["kernel"] + ".\n")
    # 4 statistics
    w("## 4. Statistics (probe B)\n")
    rep = fr["reproduction"]
    w(f"**Reproduction [numerical].** The frozen estimator, re-implemented from the `design_gate.json` text, "
      f"reproduces {rep['su4_numbers_compared']} numbers of `su4.json` (max relative difference "
      f"{rep['su4_max_rel']:.1e}) and {rep['calibration_numbers_compared']} of `calibration.json` "
      f"({rep['calibration_max_rel']:.1e}). Recomputed grades (aligned definition): "
      + ", ".join(f"{k} {x}" for k, x in fr["grades_aligned"].items()) + f"; 24I's reducer returns {fr['verdict_aligned']}.\n")
    sp, sc = fr["su4"]["su4_spread"], fr["su4"]["su4_commuting"]
    w(f"SU(4) per chain: block size {sp['block_size']} / {sc['block_size']}, SNR (min of B and 2B) "
      f"{sp['snr_min']:.2f} / {sc['snr_min']:.2f}, pq Ward z {sp['double']['ward_pq_z']:.2f} / "
      f"{sc['double']['ward_pq_z']:.2f}, reweighted Ward z {sp['double']['ward_rw_z']:.2f} / {sc['double']['ward_rw_z']:.2f}. "
      f"Largest start discrepancy {max(fr['start_z'].values()):.2f} SE ({max(fr['start_z'], key=fr['start_z'].get)}).\n")
    w(f"**SU(3) calibration of 24I's chain [numerical].** {s3['rows']} post-burn rows, mean sign {s3['mean_sign']:.4f}, "
      f"{s3['flips']} sign flips, Sokal tau {s3['tau_sokal_sign']:.1f} sweeps (Geyer {s3['tau_geyer_sign']:.1f}). "
      f"The autocorrelation SE is {s3['se_auto_sokal']:.4f} against 24I's blocked {s3['se_24i_blocked']:.4f} "
      f"(ratio {s3['se_ratio']:.2f}); with {s3['doubled_blocks']} doubled blocks the blocked SE itself carries about "
      f"{s3['se_relative_uncertainty_from_K']:.0%} relative uncertainty. 24I's projection would STOP only if "
      f"m3 < {s3['m3_at_which_projection_stops']:.3f}, {s3['m3_distance_to_stop_in_se']:.1f} SE below the "
      "measured value, so the projection is "
      + ("grade-neutral (more than 4 SE from STOP).\n" if s3["projection_grade_neutral"]
         else "within 4 SE of its STOP point and therefore not grade-neutral.\n"))
    for name in ("su3_hmc_plus", "su3_hmc_minus", "su3_gibbs"):
        if name in ch:
            d = ch[name]["own"]["double"]
            w(f"- `{name}`: {ch[name]['rows_post_burn']} rows, mean sign {d['phase'][0]:.4f} +- {d['phase_se']:.4f}, "
              f"{ch[name]['flips']} flips, block {ch[name]['own']['block_size']}, 4<S_B> z {f3(d['ward_pq_z'], 2)}, "
              f"CPU {ch[name]['info']['cpu']:.0f} s.")
    if "su3_indep_pooled" in a:
        p = a["su3_indep_pooled"]
        w(f"\nIndependent pooled sign {p['mean']:.4f} +- {p['se']:.4f}; 24I vs independent z = "
          f"{f3(su3g['z_24i_vs_indep'], 2)}; largest z between independent chains {f3(su3g['z_between_indep'], 2)}. "
          f"SU(3) calibration grade: {v['su3_calibration']}.\n")
    w(f"**Ward blindness [certified + numerical].** On 24I's SU(4) rows, 4 S_B averaged inside each angular quintile "
      f"(commutator ratio, gap3, gap4) stays at 270 (max |z| {wb['max_abs_z_bins']:.2f}); reweighting by arbitrary "
      f"angular functions moves gap3 by at least {wb['min_fake_gap3_shift_z']:.1f} SE while Ward stays within "
      f"{wb['max_abs_z_fake']:.2f} SE. Same at SU(3) (max |z| {wb3['max_abs_z_bins']:.2f} in bins, "
      f"{wb3['max_abs_z_fake']:.2f} under fake weights). The pre-refresh Ward column decorrelates in "
      f"{wb['tau_geyer_ward_pre']:.1f} sweeps against {wb['tau_geyer_radius']:.1f} for the radius. The Ward PASS is "
      "correct but is not evidence about the phase or the angular sampling.\n")
    if "su4_indep" in a:
        w(f"**Independent SU(4) [numerical].** Two HMC chains (spread and commuting starts, Omelyan, randomized "
          f"length, Metropolis dilatation, no radial refresh): pooled |<w>| = {su4i['abs']:.4f} +- {su4i['se']:.4f} "
          f"(SNR {go['indep_snr']:.1f}) against 24I's {a['su4_24i_pooled']['abs']:.4f} +- {a['su4_24i_pooled']['se']:.4f}, "
          f"z = {su4i['z_abs_vs_24i']:.2f} ({go['indep_phase']}). Ward z per chain (pq, rw): "
          + "; ".join(f"{k} {x[0]:.2f}, {x[1]:.2f}" for k, x in su4i["ward_z"].items())
          + f" ({go['indep_ward']}). Largest pq shape |z| vs 24I: {su4i['dist_max_abs_z']:.2f} ({go['indep_dist']}).\n")
        for name in ("su4_hmc_spread", "su4_hmc_commuting"):
            if name in ch:
                d = ch[name]["own"]["double"]
                w(f"- `{name}`: {ch[name]['rows_post_burn']} rows, phase {d['phase'][0]:.4f}{d['phase'][1]:+.4f}i "
                  f"+- {d['phase_se']:.4f}, block {ch[name]['own']['block_size']}, acceptance "
                  f"{ch[name]['info']['acc_all']:.3f}, {ch[name]['s_per_sweep']:.3f} CPU s per sweep.")
        w("")
    w("**Precision against the targets stated before running [numerical].** " + precision_line(a, ch) + "\n")
    w(f"**Winding monitor [numerical].** {len(kc['trajectories'])} leapfrog trajectories at 24I's settings from stored "
      f"endpoints: forward-flip-back residual <= {max(max(t['rev_x'], t['rev_p']) for t in kc['trajectories']):.1e} "
      f"({go['winding']}). Node-level phase continuity remains a numerical monitor, not a certificate (24I's own MINOR).\n")
    # 5 change
    w("## 5. Commit 6ff03d8 (radial-cutoff Ward alignment)\n")
    w(f"[numerical + forensic] At the change the SU(4) spread chain had {fx['spread_chunks_at_change']} of 24 chunks "
      f"committed and the commuting chain {fx['commuting_chunks_at_change']}; no earlier commit holds an SU(4) estimate "
      f"({not fx['su4_estimate_committed_before']}). The change replaced the cutoff test's Ward column (pre-refresh "
      "action, column 6) by the post-refresh action 4 x ratio x (N R^2)^2 so that cut and Ward refer to the same "
      f"configuration; refresh rows are {fr['refresh_rows_fraction'][0]:.3f} / {fr['refresh_rows_fraction'][1]:.3f} "
      "of rows. Both definitions graded with the frozen code:\n")
    rows = []
    for defn in ("pre", "aligned"):
        for chain in ("su4_spread", "su4_commuting"):
            for r in fr[f"radial_{defn}"][chain]:
                rows.append([defn, chain, f"{r['cutoff']:.4f}", r["removed"], r["pass"], r["n_fail"], r["worst"]])
    w(table(rows, ["Ward column", "chain", "cutoff R", "rows removed", "pass", "n fail", "worst observable"]) + "\n")
    w(f"Cutoff grade: pre-refresh {fr['grades_pre']['cutoffs']} (reducer {fr['verdict_pre']}), aligned "
      f"{fr['grades_aligned']['cutoffs']} (reducer {fr['verdict_aligned']}). The audit's re-implementation of the frozen "
      f"estimator reproduces 24I's outputs ({fr['reproduction']['ok']}). After 6ff03d8, 24I's code uses the "
      "post-refresh action, while a strict reading of the frozen design text names the pre-refresh action as the "
      f"Ward observable, so the change matches the frozen text: {gr['change']['text_match']}. "
      + ("Both columns give the same grades, so the change moves no grade. " if fr['grades_pre'] == fr['grades_aligned']
         else "The two columns give different grades. ")
      + f"Change grade: **{v['change_6ff03d8']}**.\n")
    # 6 shape
    sh = a["shape"]
    w("## 6. Shape\n")
    w("[certified] T = X X^T / N has rank <= min(10, N^2 - 1). [numerical] On 24I's rows the normalized eigenvalues "
      "beyond the cap are <= " + f"{max(r['max_rel_lambda_beyond_cap'] for r in sh['rank'].values()):.1e}"
      f" (rank_ok {sh['rank_ok']}). 24I draws no SSB inference ({sh['no_ssb_inference']}), labels the Gaussian "
      f"control descriptive ({sh['control_descriptive']}) and the polarized archive method-only "
      f"({sh['archive_method_only']}). One sentence states that the DoD UV gate 'receives' the finite-N evidence; at "
      "N <= 4 this is method-readiness only (X09).\n")
    # 7 next step
    w("## 7. Link 2 and next steps (probe C)\n")
    w("**What a GO buys.** A resolved finite-N phase at N = 4 shows that plain reweighting is a usable method at "
      "N <= 4 to 6. It says nothing about SO(10) breaking: published evidence comes from large-N planar Gaussian "
      "expansion (SO(3), 1108.1293), factorization at N = 6-24 (SO(2) disfavoured at N = 12-16, SO(3) vs SO(4) "
      "undecided, 1509.05079) and complex Langevin at N = 24-128 (SO(3), 2002.07410; literature only, erratum 37).\n")
    w(f"**Phase decay [numerical].** Inputs: m3 = {inp['m3']:.4f} +- {inp['s3']:.4f} (24I and audit pooled, a real sign), "
      f"m4 = {inp['m4']:.4f} +- {inp['s4']:.4f}. 24I's form log m = -a(N^2 - 4) through SU(3) alone predicts "
      f"m4 = {c['F1_predicted_m4']:.4f}, {abs(c['F1_m4_miss_z']):.1f} SE below the measurement.\n")
    rows = []
    for key, lab in (("F1_24I_su3_only", "F1 24I, SU(3) only"), ("F2_N2m4_fit_N3_N4", "F2 24I form, fit N = 3, 4 (central)"),
                     ("F3_free_intercept_N3_N4", "F3 free intercept, N = 3, 4")):
        for n in ("5", "6", "8", "12"):
            q = c[key][n]
            rows.append([lab, n, f"{q['m_q16_50_84'][1]:.3g} [{q['m_q16_50_84'][0]:.2g}, {q['m_q16_50_84'][2]:.2g}]",
                         f"{q['central']['core_h_snr5_q16_50_84'][1]:.3g}", f"{q['pessimistic']['core_h_snr5_q16_50_84'][1]:.3g}"])
    w(table(rows, ["form", "N", "|<w>| median [16%, 84%]", "core-h/start SNR 5 (central)", "pessimistic"]) + "\n")
    w(f"Cost model: production SU(4) CPU {inp['t4_production']:.4f} s per sweep (24I used the kernel timing "
      f"{inp['t4_kernel_24i']:.4f}, ratio {inp['timing_ratio']:.2f}), cubic scaling in the 16d x 16d dense "
      f"factorization ((d_N/15)^3 = 4.10, 12.7, 74.1, 866 at N = 5, 6, 8, 12; Lean-bracketed), samples "
      f"n = 2 tau (1 - m^2) 25 / m^2 with tau_phase = {inp['tau_phase4']:.1f} and the 8-block floor at tau_max = "
      f"{inp['tau_max4']:.1f}, plus 600 warm-up sweeps. Pessimistic: tau grows like d and leapfrog steps like d^(1/4).\n")
    p = c["pilot"]
    h5, h6 = f2["5"]["central"]["core_h_snr5_q16_50_84"][1], f2["6"]["central"]["core_h_snr5_q16_50_84"][1]
    h5p, h6p = f2["5"]["pessimistic"]["core_h_snr5_q16_50_84"][1], f2["6"]["pessimistic"]["core_h_snr5_q16_50_84"][1]
    ceil_txt = ("both exceed the central F2 SNR-5 cost" if h5 <= 24 and h6 <= 80 else
                "at least one is below the central F2 SNR-5 cost")
    pess_txt = (f"and the pessimistic one ({h5p:.2f} h and {h6p:.1f} h)" if h5p <= 24 and h6p <= 80 else
                f"while the pessimistic cost ({h5p:.2f} h and {h6p:.1f} h) exceeds at least one")
    w(f"**24I's next-step design.** Of the per-start ceilings, 24 h (SU(5)) and 80 h (SU(6)), {ceil_txt} "
      f"({h5:.2f} h and {h6:.2f} h) {pess_txt}. The order SU(5) then SU(6) with a GO gate and a "
      f"40% masked checkpoint stop rule is kept (stop rule present: {p['stop_rule_present']}). At "
      f"{p['t5_s_per_sweep_7_15']:.3f} s per SU(5) sweep (7-15 steps) the 600 warm-up sweeps take about "
      f"{p['warmup_cpu_s_14_30']:.0f} CPU s of each 1200 s chunk at 14-30 steps "
      f"({p['warmup_share_14_30']:.0%}), leaving about {p['post_warmup_sweeps_14_30']:.0f} measured sweeps"
      + (", so the 2 h pilot is marginal on that arm. " if p["warmup_share_14_30"] > 0.5 else ". ")
      + f"Named changes: {', '.join(gr['cost']['named_changes']) or 'none'}. "
      "The DoS fallback (4 h pilot, then 16-30 h) is ordered correctly (SU(2) positive control first, overlap gates, "
      "stop rules); its cost is a planning estimate, not measured here.\n")
    w("**GB10 / DGX Spark.** NVIDIA publishes no FP64 figure; an NVIDIA forum reply (15 Oct 2025) calls the third-party "
      "FP64 figures incorrect and FP64 'not a target use case'; one user measured about 0.48 TFLOPS FP64. The CPU is "
      "10 Cortex-X925 + 10 Cortex-A725 with 128 GB at 273 GB/s. The workload is FP64 dense complex factorization of "
      "384-1008 matrices, so GB10 would act as a 20-core CPU host; it does not change the conclusions. Erratum 66: "
      "not verified, not used.\n")
    # 8 findings
    w("## 8. Findings\n")
    w(table([[f["id"], f["source"], f["criterion"], f["severity_24i"] or "-", f["severity_audit"], f["finding"],
              f["basis"], f["kind"]] for f in fs],
            ["id", "source", "criterion", "24I severity", "audit severity", "finding", "basis", "kind"]) + "\n")
    t = h["severity_tally"]
    w("Severity tally (audit): " + ", ".join(f"{k} {t[k]}" for k in H.SEVERITIES) + ".\n")
    # 9 recommendation
    w("## 9. Recommendation (the user decides)\n")
    rec = {"a": "(a) run the SU(5) readiness pilot as specified",
           "b": "(b) run the SU(5) readiness pilot with the named changes",
           "c": "(c) take the DoS / factorization route", "d": "(d) HOLD"}[v["recommendation"]]
    w(f"**{rec}.** Computed by `verdict.recommend` from REWEIGHT-GO = {v['reweight_go']}, central SU(5) SNR-5 cost "
      f"{gr['cost']['su5_hours_snr5']:.2f} core-h per start (ceiling 24) and named changes "
      f"{gr['cost']['named_changes']}. Concretely: (1) project from measured production CPU per sweep, not kernel "
      "timing; (2) project the SU(5) phase from the N = 3 and N = 4 points (F2, with F1 and F3 as bounds), not SU(3) "
      "alone; (3) give the 14-30 leapfrog arm a warm-up budget separate from its 20-minute measurement chunk; "
      "(4) report Ward as a radial-sector check only. The pilot stays local CPU, 2 core-hours.\n")
    w("Needs the user: " + " ".join(h["needs_user"]) + "\n")
    # 10 certified vs numerical
    w("## 10. Certified versus numerical\n")
    w(f"[certified] Ward degree count and targets; Gamma(18d/4) radial conditional; Ward blindness to angles and phase; "
      f"SU(2) Pf >= 0; SU(3) Pf real; reflection conjugation; rank cap; cubic ratio brackets. Lean 4.36.0: "
      f"{lean['theorems']} theorems in `X24I.lean` and `X24IBudget.lean`, {lean['warnings']} warnings, 0 sorry, axioms "
      f"{lean['axioms'] or 'none'}, {sum(m['killed'] for m in lean['mutations'].values())} of {len(lean['mutations'])} "
      f"mutations killed. Lean covers: {lean['covers']}.\n")
    w("[numerical] Everything measured from chains: phases, SEs, tau, block grades, start and cutoff comparisons, "
      "independent-chain z-scores, phase-decay fits and costs.\n")
    # 11 accounting
    w("## 11. Reproduction and accounting\n")
    rp = HERE / "results" / "npz_reencode.json"
    rec = json.loads(rp.read_text()) if rp.exists() else []
    w("`python3 -B analysis.py`, `python3 -B figures.py`, `python3 -B lean_verify.py`, `python3 -B build_report.py`, "
      "`python3 -B reproduce.py --check`, `python3 -B -m pytest -p no:cacheprovider -W error -v`, with "
      "`OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1` "
      f"(chains: 1 thread). {len(hashes)} chain files hashed in `results/chain_sha256.json`"
      + (f"; {len(rec)} archives were re-encoded losslessly to clear the token scan (`reencode_npz.py`, "
         "`results/npz_reencode.json`, D19), with identical arrays.\n" if rec else ".\n"))
    w(table([[k, f"{x:.1f}"] for k, x in sorted(tot.items())] + [["total", f"{sum(tot.values()):.1f}"]],
            ["stage", "CPU s"]) + "\n")
    w(f"Total {sum(tot.values()) / 3600:.3f} core-hours of the 4.000 cap (first {h['ledger_lines_counted']} ledger "
      "lines; a line booked after this report is not counted here). Remote spend USD 0, no GPU, "
      "no push, no PR.\n")
    hot = [r for r in ledger[:h["ledger_lines_counted"]] if (r.get("load1") or 0) > 16]
    w("**Load guard.** Every chain chunk, the kernel checks and analysis.py ran under the frozen 1-minute load <= 16 "
      "guard (each ledger line records the load1 at which it started"
      + ("; hand-booked predecessor lines without a recorded load1: "
         + ", ".join(r["job"] for r in ledger[:h["ledger_lines_counted"]] if r.get("load1") is None)
         if any(r.get("load1") is None for r in ledger[:h["ledger_lines_counted"]]) else "")
      + "). "
      + ("Lines booked above 16: " + "; ".join(f"{r['job']} ({r['cpu_s']:.1f} CPU s, load1 {r['load1']:.1f})" for r in hot)
         + ". These are packaging and verification steps only: reencode_npz.py has no in-process load check (D17, "
         "D20 disclosure), and the steps after D20 ran under the parent's packaging-only waiver with the observed "
         "load1 booked; pytest and the commit and mirror steps book no ledger line.\n" if hot else
         "No ledger line was booked above 16.\n"))
    w("![Phase decay](figures/phase_decay.png)\n")
    w("![Cost](figures/cost_projection.png)\n")
    w("![Cutoff definitions](figures/cutoff_definitions.png)\n")
    w("![Ward blindness](figures/ward_blindness.png)\n")
    if (HERE / "figures" / "su4_independent_comparison.png").exists():
        w("![Independent SU(4)](figures/su4_independent_comparison.png)\n")
    # limits
    w("## Honest Open Limits\n")
    lim = [
        "Continuation: the first audit session (chat_6965b8a3-1420-5903-180b-ff5ceb9c4a12) stopped on an account spend "
        "limit after commits 0c7fc98 and 2a3bbdf; its uncommitted code and two SU(3) chunks were carried over unchanged "
        "and the CPU it booked stays in the ledger. Its orphaned runner, asleep in the load guard, was stopped before "
        "any chain ran here; it wrote nothing (decisions D15-D16). After analysis.py finished, the session was paused "
        "at the user's request and resumed with the instruction not to re-run completed chains; figures, Lean, report, "
        "handoff and tests ran afterwards from the preserved chain files (D18).",
        f"Audit amendment: the frozen `su3_hmc_plus` start sat next to a Pfaffian zero wall and stalled; amendments "
        f"A1-A3 (committed before any rerun) changed that start, trimmed the SU(3) targets and added a stall guard. "
        f"{am['A1_start_rule']['effect_on_frozen_starts']}",
        "The independent SU(3) and SU(4) chains are shorter than 24I's; precision is reported as achieved against the "
        "targets stated before running (section 4), and no threshold was loosened.",
        f"The largest independent-vs-24I SU(4) shape difference is |z| = {a['su4_indep']['dist_max_abs_z']:.2f} "
        f"({max(a['su4_indep']['dist_z'], key=lambda k: abs(a['su4_indep']['dist_z'][k]))}; radius2 "
        f"{a['su4_indep']['dist_z']['radius2']:.2f}, lambda1 {a['su4_indep']['dist_z']['lambda1']:.2f}), inside the frozen "
        "3.5 band (grade OK) but not far from it. These observables are strongly correlated, so this is one deviation "
        "rather than three; the audit chains have no radial refresh, and longer chains would be needed to tell a small "
        "sampler difference from a fluctuation. The phase, the quantity REWEIGHT-GO rests on, agrees at "
        f"z = {a['su4_indep']['z_abs_vs_24i']:.2f}.",
        "estimate_before_change is decided from committed files and chunk counts; uncommitted printing of a partial "
        "SU(4) estimate before 6ff03d8 cannot be excluded from git alone.",
        "The phase-decay forms are two- and three-point fits; F1-F3 bracket but do not bound the SU(5)-SU(8) phase. "
        "The SU(3) point is a real sign and may not lie on the complex-phase curve.",
        "Cost projections assume cubic scaling of measured SU(4) CPU and fixed tau (central); a growth of tau with N "
        "beyond the pessimistic variant would raise the costs.",
        "Node-level phase continuity along trajectories is monitored, not certified; finite substeps can miss "
        "Pfaffian zeros.",
        "GB10 FP64 throughput has no official source; nothing here was run on it.",
        "No statement about SO(10) breaking, large N, the Lorentzian model or gravitational consistency follows "
        "from this audit; the Paper I and Paper II regulators are not compared.",
    ]
    w("\n".join(f"- {x}" for x in lim) + "\n")
    return "\n".join(L)


def main():
    a, lean, ledger = H.load_inputs()
    hashes = chain_hashes()
    fs = H.findings(a)
    write_findings(fs)
    h = H.expected_handoff(a, lean, ledger)
    x24i.dump_json(HERE / "wave24_handoff.json", h)
    text = report(a, lean, ledger, h, fs, hashes)
    (HERE / "report.md").write_text(text)
    H.validate(json.loads((HERE / "wave24_handoff.json").read_text()), a, lean, ledger)
    print(h["verdict_line"])


if __name__ == "__main__":
    main()
