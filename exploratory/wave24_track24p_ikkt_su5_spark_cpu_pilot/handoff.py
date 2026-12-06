"""Derive stable research handoff fields from the archived evidence."""
from collections import Counter
import csv
from hashlib import sha256
import json

from analysis import analyze
from storage import ROOT, OUT, dump


SEVERITIES = ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN")


def read(path):
    return json.loads(path.read_text())


def construct(analysis):
    ledger = [json.loads(line) for line in (OUT/"cpu_ledger.jsonl").read_text().splitlines()]
    paths = ("design_gate.json", "verdict.py", "results/archive_24o_kernel.json",
             "results/mac_replay.json", "results/audited_inputs.json", "results/analysis.json",
             "results/lean_status.json", "decisions.tsv", "findings.tsv", "sources.tsv",
             "report.md", "readiness_spec.md", "run_contract.md",
             "figures/kernel_residuals.png", "figures/kernel_residuals.pdf",
             "figures/phase_readiness.png", "figures/phase_readiness.pdf")
    for name in ("kernel.json", "spark_submission.json"):
        if (OUT/name).exists():
            paths += ("results/" + name,)
    paths += tuple(str(path.relative_to(ROOT)) for path in sorted(OUT.glob("*.npz")))
    grants = {}
    for row in ledger:
        if identity := row.get("exp_run_id"):
            grants.setdefault(identity, []).append(dict(status=row["status"], start=row.get("start"),
                                                        chunk=row.get("chunk")))
    proof = read(OUT/"lean_status.json")
    findings = list(csv.DictReader((ROOT/"findings.tsv").read_text().splitlines(), delimiter="\t"))
    tally = Counter(row["severity"] for row in findings)
    return dict(
        schema="wave24_handoff/24p/v1", track="24P", verdict=analysis["verdict"],
        recommendation="GO for separately scoped finite-N follow-up" if analysis["verdict"] == "SU5-READY" else "HOLD",
        link2="PARTIAL", gate4="OPEN", freeze=read(ROOT/"provenance.json")["freeze"],
        grades=analysis["grades"], runs=grants,
        starts={name: {k: row.get(k) for k in (
            "n_post", "B", "K_blocks", "tau_max", "c5_cpu_per_sweep", "sample_phase",
            "acceptance", "nominal", "doubled", "ward", "node_windings", "node_flag_rate",
            "warmup_grade", "blocks_grade", "phase_grade", "ward_grade", "dynamics_grade",
            "radial_cutoff_grade", "doubled_block")}
                for name, row in analysis["starts"].items()},
        scaling=analysis["scaling"], radial_ward_scope=analysis["radial_ward_scope"],
        lean=dict(theorems=proof["theorems"], warnings=proof["warnings"],
                  sorry=proof["sorry"], axioms=proof["axioms"], mutations=len(proof["mutations"])),
        severity_by_finding={row["id"]:row["severity"] for row in findings},
        severity_tally={name:tally[name] for name in SEVERITIES},
        research_files_sha256={name:sha256((ROOT/name).read_bytes()).hexdigest() for name in paths},
        remote_usd=sum(row["paid_usd"] for row in ledger), gpu_launched=False, pushed=False, pr=False,
    )


if __name__ == "__main__":
    dump(ROOT/"wave24_handoff.json", construct(analyze()))
