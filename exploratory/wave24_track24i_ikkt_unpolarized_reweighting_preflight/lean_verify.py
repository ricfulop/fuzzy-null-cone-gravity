"""Replay exact arithmetic and live mutations using Lean 4.36.0."""
import json
from pathlib import Path
import re
import subprocess

from storage import ROOT, dump, wait_for_load


LEAN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")


def run_lean(path):
    return subprocess.run([str(LEAN), str(path)], capture_output=True, text=True, check=False)


def main():
    wait_for_load()
    source = ROOT / "Track24I.lean"
    actual_path = ROOT / "ObservedBudget.lean"
    ledger = json.loads((ROOT / "results.json").read_text())["budget"]
    stage = ledger["stage_ceiling_cpu_seconds"]
    total = sum(stage.values())
    calculations = " + ".join(str(s) for s in stage.values())
    actual_path.write_text(
        "import Init\n\n"
        "-- Per-stage ceilings in whole CPU seconds; this theorem checks the serialized ledger arithmetic.\n"
        f"theorem observed_budget : {calculations} = {total} ∧ {total} ≤ 28680 := by decide\n"
        "#print axioms observed_budget\n"
    )
    baseline = {p.name: run_lean(p) for p in (source, actual_path)}
    assert all(r.returncode == 0 and "warning:" not in r.stdout + r.stderr for r in baseline.values())
    compiled = "".join(r.stdout + r.stderr for r in baseline.values())
    asserted = source.read_text() + actual_path.read_text()
    assert not re.search(r"\bsorry\b|\bnative_decide\b", asserted)
    axioms = set()
    for match in re.findall(r"depends on axioms: \[(.*?)\]", compiled):
        axioms.update(a.strip() for a in match.split(","))
    assert axioms <= {"propext", "Classical.choice", "Quot.sound"}
    mutations = {}
    for key, old, new in (
        ("fermion_degree", "16 * colorDim n", "15 * colorDim n"),
        ("ward_target", "ward 4 = 270", "ward 4 = 271"),
        ("rank_gram_inner_dimension", "min 10 (colorDim n)", "min 9 (colorDim n)"),
        ("chunk_limit", "1550 < 30 * 60", "1800 < 30 * 60"),
    ):
        tmp = ROOT / "Mutation.lean"
        assert source.read_text().count(old) == 1
        tmp.write_text(source.read_text().replace(old, new))
        try:
            answer = run_lean(tmp)
        finally:
            tmp.unlink()
        diagnostic = answer.stdout + answer.stderr
        assert answer.returncode != 0 and "error:" in diagnostic
        mutations[key] = {"exit": answer.returncode,
                          "first_error": next(line for line in diagnostic.splitlines() if "error:" in line)}
    result = {"version": subprocess.check_output([str(LEAN), "--version"], text=True).strip(),
              "theorems": len(re.findall(r"^theorem ", asserted, re.M)), "warnings": 0, "sorry": 0,
              "axioms": sorted(axioms), "live_mutations": mutations, "compiler_output": compiled}
    dump(ROOT / "lean_status.json", result)
    print(compiled, end="")
    print(f"Lean {result['theorems']} theorems; {len(mutations)} failing mutations")


if __name__ == "__main__":
    main()
