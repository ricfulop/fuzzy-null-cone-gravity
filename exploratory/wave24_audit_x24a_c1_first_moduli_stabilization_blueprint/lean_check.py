"""Run pure Lean and ensure three targeted mutations fail for the right reason."""

import json
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
LEAN = Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
SOURCE = ROOT / "Audit.lean"


def run():
    p = subprocess.run([LEAN, SOURCE], capture_output=True, text=True, check=True)
    clean = p.stdout + p.stderr
    axioms = set()
    for line in clean.splitlines():
        if "depends on axioms:" in line:
            axioms.update(line.split("[", 1)[1].rstrip("]").split(", "))
    assert axioms <= {"propext", "Classical.choice", "Quot.sound"}
    assert "warning:" not in clean and "sorry" not in SOURCE.read_text()
    mutation_results = {}
    mutations = {"mobile_charge": ("charge 93 5 102 = -1", "charge 93 5 102 = 0"),
                 "BF_bound": ("4 * mass d ≥ -9", "4 * mass d ≥ -7"),
                 "seed_size": ("seedSlots.length + 200 = 207", "seedSlots.length + 200 = 208")}
    with tempfile.TemporaryDirectory(prefix="x24a-lean-") as work:
        mutated_file = Path(work) / "Mutation.lean"
        for key, (old, new) in mutations.items():
            assert SOURCE.read_text().count(old) == 1
            mutated_file.write_text(SOURCE.read_text().replace(old, new))
            check = subprocess.run([LEAN, mutated_file], capture_output=True, text=True)
            assert check.returncode != 0 and "decide" in check.stdout, check.stdout
            mutation_results[key] = "killed"
    return {"theorems": sum(line.startswith("theorem ") for line in SOURCE.read_text().splitlines()),
            "warnings": 0, "sorry": 0, "axioms": sorted(axioms), "mutations": mutation_results}


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
