"""Build the pure-Init file and reject single-statement mutations."""

import json
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

from reproduce import ARTIFACT

HERE = Path(__file__).resolve().parent
MUTATIONS = (
    ("d1Blend", "(1 + 3*x) + 3*(1-y)", "(2 + 3*x) + 3*(1-y)"),
    ("d3Blend", "= (1-y) + 3*(1-x) := by", "= (2-y) + 3*(1-x) := by"),
    ("betaMoment", "1980-221", "1980-222"),
    ("betaReduction", "* 660 = 1980", "* 660 = 1979"),
    ("fixedAngleWitness", "(-1) < 0", "(-1) > 0"),
    ("midpointDenominator", ": 7 ≤ 8-v", ": 8 ≤ 8-v"),
    ("positiveProjectionCap", ": 0 ≤ 1-x", ": 1 ≤ 1-x"),
    ("bornDiskNecessary", "    4*r2 ≤ 1", "    4*r2 ≤ -1"),
)


def verify():
    lean = shutil.which("lean") or Path.home() / ".elan/bin/lean"
    command = [str(lean), "+leanprover/lean4:v4.36.0", "-j", "1"]
    path = HERE / "Dispersion.lean"
    result = subprocess.run(command + [str(path)], capture_output=True, text=True, check=True)
    if result.stdout or result.stderr:
        raise ValueError(result.stdout + result.stderr)
    checked = []
    source = path.read_text()
    # Keep transient source outside Git and delete it after use.
    with TemporaryDirectory() as temporary:
        mutant = Path(temporary) / "Mutation.lean"
        for name, before, after in MUTATIONS:
            if source.count(before) != 1:
                raise ValueError(f"Mutation must hit exactly once: {name}")
            mutant.write_text(source.replace(before, after))
            result = subprocess.run(command + [str(mutant)], capture_output=True, text=True)
            if result.returncode != 1 or "error:" not in result.stdout or "warning:" in result.stdout:
                raise ValueError(f"Mutation failed its live test: {name}\n{result.stdout}\n{result.stderr}")
            checked.append(name)
    return {"lean_version": "4.36.0", "imports": 0, "theorems_checked": source.count("\ntheorem "),
            "warnings": 0, "mutations_rejected": checked}


if __name__ == "__main__":
    (ARTIFACT / "lean_verification.json").write_text(
        json.dumps(verify(), indent=2, sort_keys=True, allow_nan=False) + "\n")
