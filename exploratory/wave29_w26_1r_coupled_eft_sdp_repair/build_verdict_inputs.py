"""Assemble results/verdict_inputs.json from the result files and evaluate it with the frozen verdict.py.

  checks            each finding check, read from the one result file that computes it
  witnesses         the C1 per-witness checks (zero-cutoff engine and the independent sampler)
  deliverables      read from results/deliverables.json, which finalize.py writes; a missing file
                    leaves them unset, so the frozen rules return HOLD_EXACT_OPEN_GAP
  scope_invariants  computed here: git ancestry and quarantine, file scope, and scans of the prose

    python build_verdict_inputs.py           write results/verdict_inputs.json and results/verdict.json
    python build_verdict_inputs.py --check   rebuild in memory and compare with the files on disk
"""
from __future__ import annotations

import re
import subprocess
import sys
from pathlib import Path
from typing import Any

LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import verdict as V  # noqa: E402

RESULTS = LANE / "results"
LANE_REL = "exploratory/wave29_w26_1r_coupled_eft_sdp_repair"
PROSE = ("report.md", "c2_nogo_theorem.md")
REFUTED_MARKERS = ("ab0ae252", "wave26_1_coupled_multichannel_eft_sdp")
CHECK_SOURCES = {           # result file -> where its finding checks live
    "c1_exact.json": "top",
    "c2_finite_ir.json": "checks",
    "m1_gate.json": "checks",
    "m2_seams.json": "checks",
    "exact_checks.json": "checks",
    "m2_literature.json": "checks",
    "sample_blocks.json": "checks",
}


def gate() -> dict[str, Any]:
    return V.load_strict_json(LANE / "design_gate.json")


def required_checks(g: dict[str, Any]) -> list[str]:
    out = []
    for spec in g["findings"].values():
        for key in ("exact_checks", "checks", "consistency_checks"):
            out += spec.get(key, [])
        if "unconditional_check" in spec:
            out.append(spec["unconditional_check"])
    return out


def collect_checks(g: dict[str, Any]) -> dict[str, bool]:
    wanted = set(required_checks(g))
    checks: dict[str, bool] = {}
    for name, where in CHECK_SOURCES.items():
        doc = V.load_strict_json(RESULTS / name)
        src = doc if where == "top" else doc[where]
        for k, v in src.items():
            if k in wanted:
                if k in checks:
                    raise ValueError(f"check {k} computed in two result files")
                if not isinstance(v, bool):
                    raise TypeError(f"check {k} in {name} is not a boolean")
                checks[k] = v
    missing = sorted(wanted - set(checks))
    if missing:
        raise KeyError(f"checks missing from the result files: {missing}")
    return dict(sorted(checks.items()))


def collect_witnesses(g: dict[str, Any]) -> dict[str, dict[str, bool]]:
    engine = V.load_strict_json(RESULTS / "w2r_engine.json")["witnesses"]
    samples = V.load_strict_json(RESULTS / "sample_blocks.json")["checks"]
    out = {}
    for wid in sorted(g["witnesses"]):
        e = engine[wid]
        out[wid] = {
            "weight_rule_followed": e["weight_rule_followed"] is True,
            "net_beta2_nonpositive": e["net_beta2_nonpositive"] is True,
            "all_spin_blocks_certified": e["all_spin_blocks_certified"] is True and e["n_failed_cells"] == 0,
            "independent_samples_positive": samples[f"{wid}.independent_samples_positive"] is True,
            "withdrawn": False,
        }
    return out


def _git(*args: str) -> subprocess.CompletedProcess:
    return subprocess.run(["git", "-C", str(LANE), *args], capture_output=True, text=True)


def _sentences(text: str) -> list[str]:
    return [s for s in re.split(r"(?<=[.!?])\s+|\n\s*\n", text) if s.strip()]


def scope_invariants(g: dict[str, Any]) -> dict[str, bool]:
    base = g["git_baseline"]["base_commit"]
    quarantine = g["git_baseline"]["quarantined_non_ancestors"]
    ancestry_ok = _git("merge-base", "--is-ancestor", base, "HEAD").returncode == 0 and all(
        _git("merge-base", "--is-ancestor", q, "HEAD").returncode == 1 for q in quarantine)
    top = _git("rev-parse", "--show-toplevel").stdout.strip()
    changed = _git("diff", "--name-only", base, "HEAD").stdout.split()
    status = subprocess.run(["git", "-C", top, "status", "--porcelain", "--untracked-files=all"],
                            capture_output=True, text=True).stdout.splitlines()
    changed += [line[3:].split(" -> ")[-1] for line in status if line.strip()]
    file_scope_ok = bool(top) and all(p.startswith(LANE_REL + "/") for p in changed)
    prose = {name: (LANE / name).read_text(encoding="utf-8") for name in PROSE}
    both = "\n".join(prose.values())
    refuted_ok = True
    for marker in REFUTED_MARKERS:
        for m in re.finditer(re.escape(marker), both):
            window = both[max(0, m.start() - 300): m.end() + 300].lower()
            refuted_ok &= "refuted" in window
    sents = _sentences(both)
    consistency_ok = all(re.search(r"\bnot\b|\bno\b", s) for s in sents if re.search(r"consistency", s, re.I))
    regulators_ok = all(re.search(r"\bnot\b|\bnever\b", s) for s in sents if re.search(r"regulator", s, re.I))
    policy = g["honest_scope_policy"]
    return {
        "S.baseline_and_quarantine": ancestry_ok,
        "S.file_scope": file_scope_ok,
        "S.no_valid_citation_of_refuted_lane": refuted_ok and policy["refuted_lane_cited_as_valid"] is False,
        "S.no_full_consistency_claim": consistency_ok and policy["full_gravitational_consistency_claimed"] is False,
        "S.regulators_not_equated": regulators_ok and policy["paper_regulators_equated"] is False,
    }


def collect_deliverables(g: dict[str, Any]) -> dict[str, bool]:
    path = RESULTS / "deliverables.json"
    if not path.exists():
        return {}
    rec = V.load_strict_json(path)["deliverables"]
    return {k: rec[k] for k in g["deliverables"] if k in rec}


def build() -> tuple[dict[str, Any], dict[str, Any]]:
    g = gate()
    record = {
        "checks": collect_checks(g),
        "witnesses": collect_witnesses(g),
        "deliverables": collect_deliverables(g),
        "scope_invariants": scope_invariants(g),
    }
    evaluation = V.evaluate(record, g)
    return record, evaluation


def main(argv: list[str]) -> int:
    record, evaluation = build()
    rec_text, ev_text = V.dump_strict_json(record), V.dump_strict_json(evaluation)
    if "--check" in argv:
        same = ((RESULTS / "verdict_inputs.json").read_text(encoding="utf-8") == rec_text
                and (RESULTS / "verdict.json").read_text(encoding="utf-8") == ev_text)
        print("verdict files match" if same else "verdict files differ")
        return 0 if same else 1
    (RESULTS / "verdict_inputs.json").write_text(rec_text, encoding="utf-8")
    (RESULTS / "verdict.json").write_text(ev_text, encoding="utf-8")
    print(f"verdict: {evaluation['verdict']}")
    print(f"findings: {evaluation['finding_outcomes']}")
    print(f"deliverables false or missing: {[k for k, v in evaluation['deliverables'].items() if not v]}")
    print(f"scope invariants false: {[k for k, v in evaluation['scope_invariants'].items() if not v]}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
