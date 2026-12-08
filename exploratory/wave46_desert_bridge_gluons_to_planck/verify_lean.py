"""Compile every proof and reject one semantic mutation per theorem."""
import argparse
import json
import os
import re
import shutil
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
MUTATIONS = [
    ("↔ n ≤ 10", "↔ n ≤ 11"),
    ("colorNumerator 11 = 1", "colorNumerator 11 = -1"),
    ("= 41 / 10", "= 40 / 10"),
    ("0 < inverseAtUpper := by", "inverseAtUpper < 0 := by"),
    ("0 < portal * portal / self := by", "portal * portal / self < 0 := by"),
    ("= 580 := by", "= 579 := by"),
    ("massSquared * base < budget := by", "budget < massSquared * base := by"),
    ("m2 ≤ m1 := by", "m1 ≤ m2 := by"),
    ("(12 : Rat) / 5 * a < m * m * m * m := by", "m * m * m * m < (12 : Rat) / 5 * a := by"),
    ("^4 < 12 / 5 ∧", "^4 > 12 / 5 ∧"),
    ("¬ ((3 : Int) ∣ (2 : Int))", "((3 : Int) ∣ (2 : Int))"),
    ("¬ ((3 : Int) ∣ (1 : Int))", "((3 : Int) ∣ (1 : Int))"),
]


def verify():
    found = Path.home()/".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
    binary = os.environ.get("DESERT_LEAN") or (str(found) if found.is_file() else shutil.which("lean"))
    if binary is None:
        raise RuntimeError("Lean 4.36.0 is required")
    v = subprocess.run([binary, "--version"], check=True, capture_output=True, text=True).stdout
    if not v.startswith("Lean (version 4.36.0,"):
        raise RuntimeError(v)
    source = (HERE/"lean/Desert.lean").read_text()
    forbidden = re.search(r"\b(?:import|sorry|admit|axiom|native_decide)\b", source)
    assert forbidden is None

    def run(contents):
        return subprocess.run([binary, "-j1", "--stdin"], input=contents, text=True,
                              capture_output=True, timeout=30)

    names = re.findall(r"^theorem (\w+)", source, re.M)
    audit = source+"\n"+"\n".join("#print axioms "+n for n in names)
    compiled = run(audit)
    if compiled.returncode or "warning:" in compiled.stdout+compiled.stderr:
        raise RuntimeError(compiled.stdout+compiled.stderr)
    lines = compiled.stdout.strip().splitlines()
    if len(lines) != len(names) or any("sorryAx" in line for line in lines):
        raise RuntimeError(compiled.stdout)
    killed = []
    for before, after in MUTATIONS:
        if source.count(before) != 1:
            raise RuntimeError(before)
        result = run(source.replace(before, after))
        if result.returncode != 1 or "error:" not in result.stdout+result.stderr:
            raise RuntimeError(f"mutation survived: {after}")
        killed.append(after)
    return {"version": "4.36.0", "theorems": len(names), "import_statements": 0,
            "sorry": 0, "warnings": 0, "axioms_by_theorem": lines,
            "mutations_killed": len(killed), "mutations_total": len(MUTATIONS),
            "rejected_mutation_statements": killed}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    path = HERE/"lean_status.json"
    rendered = json.dumps(verify(), indent=2, sort_keys=True)+"\n"
    if args.check:
        assert path.read_text() == rendered
    else:
        path.write_text(rendered)
    print("Lean 4.36.0 certificate and mutations verified")
