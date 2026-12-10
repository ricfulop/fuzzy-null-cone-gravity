"""Check each theorem and reject a false numerical or structural mutation."""
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

SOURCE = Path(__file__).resolve().parent / "lean/Audit.lean"
MUTATIONS = {
    "pairPositive": ("≤ a*x*x + b*y*y + c*x*y", "≤ a*x*x + b*y*y + c*x*y - 1"),
    "diagonalSignsInsufficient": ("< 0 := by decide", "> 0 := by decide"),
    "ehSpinorSum": ("= 11", "= 12"),
    "ehSpinorDifference": ("= -3", "= -4"),
    "ehScalarSum": ("2 * 180", "3 * 180"),
    "ehScalarDifference": ("= 180", "= 181"),
    "betaOppositeWeights": ("2 * 360", "3 * 360"),
    "spinorPolarizationMoment": ("= 8", "= 9"),
    "scalarPolarizationMoment": ("= 1", "= 2"),
    "curvatureScaling": ("= 4", "= 5"),
    "photonMomentScaling": ("≠ 4", "= 4"),
    "cubicCurvatureConvention": ("4 * 64", "5 * 64"),
    "curvatureSpecies": ("= -62", "= -61"),
    "protonSpeciesNoOverlap": ("< 1110", "> 1110"),
    "nestedGrid": ("+ 218", "+ 217"),
    "thermalMassWindow": ("< 1483", "> 1483"),
    "mixingBoundRounding": ("< 10000000", "> 10000000"),
    "singleFlavorRank": ("< 3", "> 3"),
    "crossedScalarMoment": ("2 * 25200", "3 * 25200"),
    "crossedHeavyFermionMoment": ("26 * 19200", "25 * 19200"),
    "fixedPhaseEmptyTolerance": ("> 6", "< 6"),
    "exactMajoranaSelection": ("% 3 ≠ 0", "% 3 = 0"),
}


def check():
    lean = shutil.which("lean") or str(Path.home() / ".elan/bin/lean")
    env = {key: val for key, val in os.environ.items() if key != "LEAN_PATH"}
    version = subprocess.check_output([lean, "--version"], env=env, text=True)
    if "version 4.36.0" not in version:
        raise ValueError("Expected Lean 4.36.0")
    source = SOURCE.read_text()
    if re.search(r"(?m)^\s*(import |axiom |opaque )|\bsorry\b", source):
        raise ValueError("Forbidden Lean syntax")

    def compile_file(path):
        return subprocess.run([lean, "-j1", str(path)], env=env, text=True, capture_output=True)

    result = compile_file(SOURCE)
    output = result.stdout + result.stderr
    if result.returncode or "warning:" in output:
        raise ValueError(output)
    axiom_rows = [line for line in output.splitlines() if "axioms" in line]
    axioms = set()
    for row in axiom_rows:
        match = re.search(r"depends on axioms: \[(.*)\]", row)
        if match:
            axioms.update(match[1].split(", "))
        elif "does not depend on any axioms" not in row:
            raise ValueError(row)
    if set(re.findall(r"(?m)^theorem (\w+)", source)) != set(MUTATIONS):
        raise ValueError("Not every theorem has a mutation")
    if len(axiom_rows) != len(MUTATIONS) or axioms - {"propext", "Classical.choice", "Quot.sound"}:
        raise ValueError(output)
    with tempfile.TemporaryDirectory(prefix="wave51-mutations-") as tmp:
        mutant = Path(tmp) / "Mutation.lean"
        for name, (old, new) in MUTATIONS.items():
            pattern = rf"^theorem {name}\b.*?(?=^theorem |^#print)"
            location = re.search(pattern, source, re.M | re.S)
            block = location[0]
            if block.count(old) != 1:
                raise ValueError(f"Ambiguous mutation for {name}")
            mutant.write_text(source[:location.start()] + block.replace(old,new) + source[location.end():])
            result = compile_file(mutant)
            if result.returncode != 1 or "error:" not in result.stdout + result.stderr:
                raise ValueError(f"Mutation survived for {name}")
    return {"version": "4.36.0", "theorems": len(MUTATIONS),
            "mutations_killed": len(MUTATIONS), "imports": 0, "warnings": 0,
            "axioms": sorted(axioms)}


if __name__ == "__main__":
    print(json.dumps(check(), indent=2, sort_keys=True))
