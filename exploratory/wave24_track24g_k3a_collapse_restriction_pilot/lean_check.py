"""Compile the certificate and independently break concrete arithmetic inputs."""

import json
import subprocess
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
LEAN = Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
MUTATIONS = (
    ("dP0 K_S square", "[-3, 9, 0, 0]", "[-3, 8, 0, 0]"),
    ("dP0 wall", "dot [6,2,2,1]", "dot [7,2,2,1]"),
    ("DKMMR flux charge", "= -112 ∧", "= -114 ∧"),
    ("DKMMR D1 rank-two minor", "det2 (-2) 0 0 (-2) = 4", "det2 (-2) 0 0 (-3) = 4"),
)


def check():
    path = HERE / "Certify.lean"
    original = path.read_text()
    proc = subprocess.run([LEAN, path], capture_output=True, text=True, check=True)
    axioms = proc.stdout.strip().splitlines()
    permitted = {"propext", "Classical.choice", "Quot.sound"}
    for line in axioms:
        if "depends on axioms:" in line:
            seen = set(line.split("[", 1)[1].split("]", 1)[0].split(", "))
            if not seen <= permitted:
                raise ValueError(line)
        elif "does not depend on any axioms" not in line:
            raise ValueError(line)
    if proc.stderr or "warning:" in proc.stdout or len(axioms) != original.count("#print axioms "):
        raise ValueError(proc.stdout + proc.stderr)
    mutations = []
    with tempfile.TemporaryDirectory(prefix="wave24g-lean-") as folder:
        mutant = Path(folder) / "Mutant.lean"
        for label, before, after in MUTATIONS:
            if original.count(before) != 1:
                raise ValueError(label)
            mutant.write_text(original.replace(before, after, 1))
            result = subprocess.run([LEAN, mutant], capture_output=True, text=True, check=False)
            if not result.returncode or "error:" not in result.stdout+result.stderr:
                raise AssertionError(f"Lean accepted {label}")
            mutations.append(label)
    return {"version": subprocess.check_output([LEAN, "--version"], text=True).strip(),
            "theorems": len(axioms), "warnings": 0, "sorry": 0,
            "axiom_reports": axioms, "mutations_rejected": mutations}


if __name__ == "__main__":
    data = check()
    (HERE / "lean_status.json").write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
