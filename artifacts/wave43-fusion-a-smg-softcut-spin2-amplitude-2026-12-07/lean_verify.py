"""Compile the Pure-Init certificate and demand live rejection of mutations."""

import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

MUTATIONS = (
    ("anomaly", "73*120 := by decide", "72*120 := by decide"),
    ("kl_sign", "cut = -(mass*norm)", "cut = mass*norm"),
    ("strict_atom", "(ha : 0 < atom)", "(ha : 0 ≤ atom)"),
    ("compact_gap", "↔ offset = 0 ∨", "↔ offset = 1 ∨"),
    ("moment", "= x + 2*y", "= x + y"),
    ("legendre", "= 25*8", "= 24*8"),
    ("dual_premise", "(h : a0 - a4 = 25)", "(h : a0 - a4 = 0)"),
    ("dual_trace", "= -1250", "= 1250"),
    ("sharp_floor", "^2 = 625", "^2 = 624"),
    ("orthogonality", "(6 - 9 + 3", "(6 - 9 + 4"),
)


def verify_lean(source, temp):
    fallback = Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
    lean = os.environ.get("LEAN_BIN") or shutil.which("lean") or str(fallback)
    version = subprocess.check_output([lean, "--version"], text=True)
    if not re.search(r"\bversion 4\.36\.0\b", version):
        raise ValueError(f"Lean 4.36.0 required. Found {version.strip()}")
    code = source.read_text()
    if re.findall(r"^import (.+)", code, re.MULTILINE) != ["Init"]:
        raise ValueError("Expected Pure-Init.")
    if re.search(r"\b(sorry|admit|axiom|native_decide)\b", code):
        raise ValueError("Certificate contains a forbidden proof construct.")
    names = re.findall(r"^theorem (\w+)", code, re.MULTILINE)
    audit = temp / "Audit.lean"
    audit.write_text(code + "\n" + "\n".join(f"#print axioms Wave43.{n}" for n in names))
    good = subprocess.run([lean, "-j1", str(audit)], capture_output=True, text=True, check=True)
    output = good.stdout + good.stderr
    if "warning" in output.lower() or "sorryAx" in output:
        raise ValueError(output)
    if sum(f"'Wave43.{name}'" in output for name in names) != len(names):
        raise ValueError(f"Missing axiom audit entries: {output}")

    for name, old, new in MUTATIONS:
        if code.count(old) != 1:
            raise ValueError(f"Mutation {name} doesn't change exactly one statement.")
        audit.write_text(code.replace(old, new))
        bad = subprocess.run([lean, "-j1", str(audit)], capture_output=True, text=True)
        diagnostics = bad.stdout + bad.stderr
        if bad.returncode == 0 or "error:" not in diagnostics and "error(" not in diagnostics:
            raise ValueError(f"Lean did not reject mutation {name}: {diagnostics}")
        proof_errors = ("unsolved goals", "could not prove", "is false", "has type")
        if not any(error in diagnostics for error in proof_errors):
            raise ValueError(f"Mutation failed for an unexpected reason: {diagnostics}")
    return {"version": "4.36.0", "theorems": names, "warnings": 0, "sorry": 0,
            "zero_axiom_theorems": output.count("does not depend on any axioms"),
            "axioms": sorted(set(re.findall(r"(?:propext|Quot.sound|Classical.choice)", output))),
            "mutations_killed": [name for name, _, _ in MUTATIONS]}


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(dir=Path(__file__).parent) as directory:
        print(verify_lean(Path(__file__).with_name("Fusion.lean"), Path(directory)))
