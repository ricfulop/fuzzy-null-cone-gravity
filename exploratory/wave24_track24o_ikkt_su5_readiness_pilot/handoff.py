"""Construct the report and artifact handoff from current evidence."""
import csv
from hashlib import sha256
import json
from pathlib import Path

from analysis import analyze, combine
from kernel.check import FIELDS
from storage import DESIGN, OUT, ROOT, dump

SEVERITIES = ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN")
FREEZE = "b88b4df1a73c958ecbf3025ce9de920ae811d154"
BRANCH = "research/wave24-track24o-ikkt-su5-readiness-pilot-2026-12-05"
MIRROR = "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave24-track24o-ikkt-su5-readiness-pilot-2026-12-05"


def load(name):
    return json.loads((OUT / name).read_text())


def hashes(paths):
    return {str(p.relative_to(ROOT)): sha256(p.read_bytes()).hexdigest() for p in paths}


def findings(a, lean):
    g = a["grades"]
    rows = [
        ("F01", "VERIFIED_PASS", "All four reducer outcomes reachable and every gate has a live grade flip."),
        ("F02", {"PASS":"VERIFIED_PASS","FAIL":"MAJOR","OPEN":"OPEN"}[g["kernel"]],
         "Two independent evaluators cross-check five fixed SU(5) cases at the frozen tolerances."),
        ("F03", "VERIFIED_PASS" if lean else "OPEN",
         "Pure-Init checks cover dimensions, radial degree, unit-phase variance, blocking and CPU caps."),
        ("F04", "VERIFIED_PASS" if g["warmup"] == "PASS" else "OPEN",
         f"Two-start fixed-step warm-up grade {g['warmup']}."),
        ("F05", "VERIFIED_PASS" if g["blocks"] == "PASS" else "OPEN",
         f"Two-start blocking grade {g['blocks']}."),
        ("F06", "VERIFIED_PASS" if g["phase"] == "PASS" else "OPEN" if g["phase"] == "OPEN" else "MINOR",
         f"Measured phase gate {g['phase']} under the frozen block rule."),
        ("F07", "VERIFIED_PASS" if g["ward"] == "PASS" else "OPEN" if g["ward"] == "OPEN" else "MAJOR",
         f"Ward radial-sector-only gate {g['ward']}."),
        ("F08", "VERIFIED_PASS" if g["cross_start"] == "PASS" else "OPEN" if g["cross_start"] == "OPEN" else "MINOR",
         f"Full-observable cross-start grade {g['cross_start']}."),
        ("F09", "VERIFIED_PASS" if g["doubled_block"] == "PASS" else "OPEN" if g["doubled_block"] == "OPEN" else "MINOR",
         f"Doubled block grade {g['doubled_block']}."),
        ("F10", "VERIFIED_PASS" if g["radial_cutoff"] == "PASS" else "OPEN" if g["radial_cutoff"] == "OPEN" else "MINOR",
         f"Paired radial-cutoff grade {g['radial_cutoff']}."),
        ("F11", "MINOR", "Accepted-node phase diagnostics cannot certify continuity between nodes."),
        ("F12", "VERIFIED_PASS" if a["scaling"]["grade"] == "PASS" else "OPEN",
         f"All-N phase fit and timing projection grade {a['scaling']['grade']}."),
        ("F13", "OPEN", "Empirical phase-DOS/LLR crossover and GB10 FP64 production throughput."),
        ("F14", "OPEN", "Large-N symmetry breaking and Lorentzian 3+1D expansion."),
        ("F15", "VERIFIED_PASS" if g["dynamics"] == "PASS" else "OPEN" if g["dynamics"] == "OPEN" else "MINOR",
         f"Acceptance, numerical-failure and phase-node grade {g['dynamics']}."),
    ]
    return rows


def construct(a):
    kernel = load("kernel.json")
    lean = load("lean_status.json")
    identity = load("run_identity.json") if (OUT/"run_identity.json").exists() else None
    f = findings(a, lean)
    budget_cert = load("observed_budget.json") if (OUT / "observed_budget.json").exists() else None
    return dict(
        schema="wave24_handoff/24o/v1", track="24O", branch=BRANCH, mirror=MIRROR,
        model=DESIGN["model"], freeze=FREEZE,
        verdict=a["verdict"], recommendation="PASS (method-readiness only)" if a["verdict"] == "SU5-READY" else "HOLD",
        task_verdicts={"freeze":"PASS", "kernel":a["grades"]["kernel"],
                       "chains":combine([a["grades"][key] for key in ("warmup", "blocks", "dynamics")]),
                       "scaling":a["scaling"]["grade"], "lean":"PASS" if lean else "OPEN"},
        grades=a["grades"], load_admission=a["load_admission"], load_limit=a["load_limit"],
        starts=a["starts"], cross_start=a["cross_start"], scaling=a["scaling"],
        kernel=dict(cases=len(kernel["cases"]), maxima={k: max(c[k] for c in kernel["cases"]) for k in FIELDS}),
        severity_tally={level: sum(r[1] == level for r in f) for level in SEVERITIES},
        severity_by_finding={r[0]:r[1] for r in f},
        link_2="PARTIAL", gate_4="OPEN", gate_4_credit="finite-N numerical method only",
        remote_usd=0, push=False, pr=False, lean=lean, run=identity, observed_budget=budget_cert,
        artifact_sha256=hashes(sorted([OUT/"analysis.json", OUT/"kernel.json", OUT/"audited_inputs.json",
                                       OUT/"lean_status.json", ROOT/"design_gate.json", ROOT/"verdict.py", ROOT/"provenance.json",
                                       *OUT.glob("*.npz"), *(ROOT/"figures").glob("*.png"),
                                       *(ROOT/"figures").glob("*.pdf")])),
    )


def report(a, h):
    cross = a["cross_start"]
    rows = [json.loads(line) for line in (OUT/"cpu_ledger.jsonl").read_text().splitlines()]
    guards = [row for row in rows if row["stage"] == "chain" and row.get("load_samples")]
    lines = [
        "# Wave 24 Track 24O | Local SU(5) readiness pilot",
        "",
        f"**{a['verdict']} — recommend {h['recommendation']}.** Link 2 is PARTIAL and Gate 4 is OPEN. "
        "The pilot can establish finite-N reweighting readiness under its sampling criteria.",
        "",
        "## Required tasks",
        "",
        "| Task | Grade | Evidence |", "|---|---|---|",
    ]
    for task, grade in h["task_verdicts"].items():
        details = {"freeze":"Hash-pinned pre-chain commit and grade reducer.",
                   "kernel":f"{h['kernel']['cases']} fixed configurations; independent action, force, matrix and phase.",
                   "chains":"Separate warm-ups and two ordered measurements per admitted start; see ledger.",
                   "scaling":a["scaling"].get("reason","Three model forms with all eligible ranks."),
                   "lean":"Pure Init and live negative controls."}
        lines.append(f"| {task} | {grade} | {details[task]} |")
    lines += ["", "## Certified identities", "",
        "Ten traceless Hermitian matrices give 10d real bosonic coordinates for d = 24. The Weyl matrix has size "
        "16d = 384 and the Pfaffian is homogeneous of degree 8d = 192. Radial integration contributes "
        "a total degree 18d = 432. Writing the bosonic action as r⁴ S_B(angle), the variable S_B at "
        "fixed angles is Gamma(108, 1) under the phase-quenched measure wherever the radial integral "
        "is defined. The unit phase is independent of positive radius. Thus 4 E[S_B] = 432 also holds "
        "for normalized full reweighting if its normalization is nonzero. Every use is a radial-sector check only.",
        "",
        "For unit weights, E|w − E w|² = 1 − |E w|². The Lean check proves the centered-energy identity "
        "for equal weights and common-denominator coordinates by integer arithmetic. The real/complex "
        "population identity follows by expanding the squared modulus. The resulting marginal SD is "
        "not a Markov-chain standard error. The bound-based SNR uses the measured phase IAT as an "
        "input, and is conditional on that IAT estimate. Lean also checks the frozen block implication "
        "and the arithmetic of the budget caps. It does not certify the sampler, floating-point "
        "errors, the effective sample size, or conditional Gamma integration.",
        "",
        "## Numerical kernel validation", "",
        "| Maximum over five cases | Residual |", "|---|---:|",
    ]
    lines += [f"| {k} | {v:.4g} |" for k,v in h["kernel"]["maxima"].items()]
    lines += ["", "For complex skew matrices the determinant relation is Pf(M)² = det M and therefore "
              "|Pf(M)|² = |det M|. The determinant in the fixed cases can have nonzero argument. "
              "A mutation removing the tenth Weyl term breaches the phase tolerance.",
              "", "![Five fixed configurations](figures/kernel_residuals.png)",
              "", "Positive plotted residuals below the display floor and exact numerical zeros are shown at the floor.",
              "", "## Numerical chain evidence", "",
              "| Start | Warm-up rows | Production rows | B | Blocks | τmax | c5 CPU s/sweep | Acceptance | Mean steps |",
              "|---|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for name,v in a["starts"].items():
        warm = v["chunks"][0]["metadata"]["sweep_count"] if v["chunks"] else 0
        def fmt(key):
            x = v.get(key)
            return format(x,".6g") if x is not None else "—"
        lines.append(f"| {name} | {warm} | {v['n_post']} | {fmt('B')} | {fmt('K_blocks')} | "
                     f"{fmt('tau_max')} | {fmt('c5_cpu_per_sweep')} | {fmt('acceptance')} | {fmt('mean_leapfrog_steps')} |")
    for name,v in a["starts"].items():
        if v.get("nominal"):
            obs = v["nominal"]
            lines.append(f"\n{name} blocked complex phase is {obs['phase'][0]:.6g} {obs['phase'][1]:+.6g}i, "
                         f"measured SE {obs['SE_meas']:.6g}, unit-modulus SD {obs['sigma_max']:.6g}, "
                         f"measured SNR {obs['SNR_meas']} and conditional bound SNR {obs['SNR_bound']}.")
        for mode,x in v.get("ward",{}).items():
            if x:
                lines.append(f"\n{name}, {mode}: 4 mean S_B = {x['mean_4SB']:.6g} ± {x['SE']:.6g}, z = {x['z']}. "
                             "Radial-sector check only.")
    if guards:
        lines += ["", "| Start | Chunk | Admission | Load range | Samples |",
                  "|---|---:|---|---:|---:|"]
        for item in guards:
            loads = item["load_samples"]
            lines.append(f"| {item['start']} | {item['chunk']} | {item['status']} | "
                         f"{min(loads):.2f}–{max(loads):.2f} | {len(loads)} |")
        lines += ["", "The ledger records each guard sample. Chunks with missing parents are unreached."]
    if cross:
        seen = [(key,z) for key,z in cross.items() if z is not None]
        if seen:
            key, z = max(seen, key=lambda pair:abs(pair[1]))
            lines.append(f"Maximum absolute two-start z is {abs(z):.3f} for {key}.")
    lines += ["", "## Scaling and compute comparison", "",
              "The SU(3) phase calibration is a real-sign average. The SU(3) and SU(4) estimates pool "
              "the original and independently audited data. Each fitted model uses the eligible measured "
              "ranks together. F1 uses equal log weights, F2 inverse-variance weights, and F3 adds a free intercept.",
              "", "| N | Input | Mean | SE |", "|---:|---|---:|---:|"]
    for point in a["scaling"]["anchors"]:
        m,se = point["point"]
        lines.append(f"| {point['N']} | {point['kind']} | {m:.6g} | {se:.6g} |")
    models = a["scaling"].get("models")
    if models:
        lines += ["", "| Fit | N | Phase modulus | Central CPU h / start | Stress CPU h / start |",
                  "|---|---:|---:|---:|---:|"]
        for model,v in models.items():
            for n,c in v["costs"].items():
                if c["central"] and c["stress"]:
                    lines.append(f"| {model} | {n} | {c['central']['phase']:.6g} | "
                                 f"{c['central']['hours']:.4g} | {c['stress']['hours']:.4g} |")
        lines += ["", "The budget-reference crossings use hypothetical 16 h and 30 h phase-DOS "
                  "figures. They are stored per model in the analysis JSON."]
    else:
        lines += ["", a["scaling"]["reason"]]
    lines += [
        "", a["scaling"]["crossover_reason"],
        "", "![Phase and readiness evidence](figures/phase_readiness.png)",
        "", "Phase error bars show one standard error. SU(3) and SU(4) are prior evidence. "
        "An SU(5) point, when present, is conditional on the archived starts. The second panel uses "
        "production timing if available and measured admission loads otherwise.",
        "", "### DGX Spark readiness specification",
        "", "Measured baseline hardware is the Apple M5 Max CPU. A separately authorized GB10 feasibility "
        "job would compare complex FP64 (384, 560 and 1008 dimensional) factorization, force and phase "
        "against the Mac fixed inputs, then compare accepted production timing, peak memory, and CPU/GPU "
        "synchronization-inclusive wall time on the same arm. Require the frozen fixed-kernel tolerances "
        "and identical phase convention before any HMC timing. Collect CPU process time, device time, "
        "precision and library versions, RSS, initial load and free memory, and the checkpoint hash. A "
        "CPU-only fallback has the same evidence contract. GB10 FP64 HMC performance, runtime and cost "
        "are unverified in 24O. This is a specification with no allocation or launch.",
        "", "A benchmark for phase-DOS/LLR would first reproduce the exact SU(2) sign control and "
        "the SU(4) phase at matched error, then quantify constrained-window overlaps and endpoint "
        "coverage and compare total CPU at the same observable and error target. The projected "
        "reweighting CPU scenario cannot establish an empirical crossover without that comparison.",
        "", "## Verification and handoff",
        "", "Recompute derived grades and archive integrity with `python3 -B reproduce.py --check`. "
        "Evidence and hashes are in `wave24_handoff.json`. Complete local CPU accounting, including "
        "failed verification attempts and guard admission time, is in `results/cpu_ledger.jsonl`. "
        "There was zero remote spend. Git publication was not used.",
        "", "| ID | Severity | Finding |", "|---|---|---|",
    ]
    lines.extend(f"| {key} | {level} | {value} |" for key,level,value in findings(a,h["lean"]))
    lines += ["", "## Honest Open Limits", "",
              "Finite-N readiness cannot settle mixing across unvisited angular regions or large-N "
              "symmetry breaking. A radial Ward pass places no check on angular or phase sampling. "
              "Finite leapfrog-node monitoring cannot rule out Pfaffian zeros or winding between nodes. "
              "The three low-rank phase forms are planning sensitivities even when all three ranks "
              "are observed. A real SU(3) sign average need not follow the complex-phase curve. "
              "A projected cost is not a throughput benchmark at a new rank. The large-N, real-time, "
              "Lorentzian and dynamical (3+1)D requirements remain open."]
    return "\n".join(lines) + "\n"


def build():
    a = analyze()
    assert a == load("analysis.json")
    h = construct(a)
    dump(ROOT / "wave24_handoff.json", h)
    with (ROOT/"findings.tsv").open("w") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(("id", "severity", "finding"))
        writer.writerows(findings(a,h["lean"]))
    (ROOT/"report.md").write_text(report(a,h))


if __name__ == "__main__":
    build()
