"""Compile the Pure-Init certificate and demand live rejection of mutations."""

import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

MUTATIONS = (
    ("weyl_count", "73 * 120 := by decide", "72 * 120 := by decide"),
    ("cut_sign", "∧ 0 < im := by", "∧ im < 0 := by"),
    ("positive_kl", "im = -(spectral * norm)", "im = spectral * norm"),
    ("floor_order", "floor ≤ norm := by", "norm ≤ floor := by"),
    ("kernel_bound", "2 * x ≤ 4 * (x - 1) := by", "2 * x ≤ 3 * (x - 1) := by"),
    ("band_sum", "(bands : Int) * k ≤", "(bands : Int) * (k + 1) ≤"),
    ("superconvergence", "(ha : 0 < atom)", "(ha : 0 ≤ atom)"),
    ("optical_disk", "0 ≤ a * v - a * a := by", "0 ≤ a * v - 2 * (a * a) := by"),
    ("flavor_norm", "= 5^4 := by decide", "= 6^4 := by decide"),
    ("restricted_dual", "∧ -(1 : Int) < 0 := by", "∧ (1 : Int) < 0 := by"),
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
    audit.write_text(code + "\n" + "\n".join(f"#print axioms Wave42.{n}" for n in names))
    good = subprocess.run([lean, "-j1", str(audit)], capture_output=True, text=True, check=True)
    output = good.stdout + good.stderr
    if "warning" in output.lower() or "sorryAx" in output:
        raise ValueError(output)
    if sum(f"'Wave42.{name}'" in output for name in names) != len(names):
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
    with tempfile.TemporaryDirectory() as directory:
        print(verify_lean(Path(__file__).with_name("Spectral.lean"), Path(directory)))
