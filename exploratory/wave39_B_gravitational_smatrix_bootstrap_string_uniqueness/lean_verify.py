"""Compile the certificate and reject mutations through Lean's proof checker."""

import os
import re
import shutil
import subprocess
from pathlib import Path

MUTATIONS = {
    "telescoping_denominator": ("= denominator n := by", "= denominator n + 1 := by"),
    "positive_numerator": ("0 < numerator n := by", "1 < numerator n := by"),
    "chr_symbolic_factor": ("= 4*(l - 1)*(3*l - 1)", "= 5*(l - 1)*(3*l - 1)"),
    "chr_root_collision": ("≠ 125 * 16", "= 125 * 16"),
    "vs_d4_residue": ("2 * 3 = 6", "2 * 3 = 5"),
    "heterotic_d10_forward": ("(17 : Nat) + 1", "(18 : Nat) + 1"),
    "mixed_spin_sum": ("+ 5 + 4 = 60 / 4", "+ 5 + 3 = 60 / 4"),
    "ist_nonlinear": ("2 * (2 : Nat) = 2 * 2", "2 * (2 : Nat) = 2 * 3"),
    "finite_spin_pole_removable": ("(8 : Int) ≠ 0", "(8 : Int) = 0"),
    "minor_sign": ("(-95 : Int) < 0", "(-95 : Int) > 0"),
    "bessel_upper": ("-39407 := by", "-39408 := by"),
    "incorrect_chiral_count": ("+ 1 + 1) = 48", "+ 1 + 1) = 45"),
}


def verify():
    source = Path(__file__).with_name("Wave39B.lean").read_text()
    assert not re.search(r"(?m)^\s*import\s|\b(sorry|admit|axiom|Classical\.choice|native_decide)\b", source)
    lean = os.environ.get("LEAN_BIN") or shutil.which("lean")
    if not lean:
        lean = str(Path.home()/".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
    version = subprocess.check_output([lean, "--short-version"], text=True).strip()
    assert version == "4.36.0"
    command = [lean, "-j1", "-DwarningAsError=true", "--stdin"]
    checked = subprocess.run(command, input=source, text=True, capture_output=True, check=True)
    assert not checked.stdout and not checked.stderr
    theorem_names = re.findall(r"(?m)^theorem (\w+)", source)
    inspection = source + "".join(f"\n#print axioms {name}" for name in theorem_names)
    printed = subprocess.run(command, input=inspection, text=True, capture_output=True, check=True)
    lines = printed.stdout.splitlines()
    assert len(lines) == len(theorem_names) and not printed.stderr
    dependencies = {dep.strip() for line in lines if "[" in line
                    for dep in line.partition("[")[2].rstrip("]").split(",")}
    assert dependencies <= {"propext", "Quot.sound"}
    rejected = []
    for name, (a, b) in MUTATIONS.items():
        assert source.count(a) == 1
        changed = subprocess.run(command, input=source.replace(a, b), text=True, capture_output=True)
        assert changed.returncode == 1 and "error:" in changed.stdout + changed.stderr, name
        assert all(msg not in changed.stdout + changed.stderr for msg in
                   ("unexpected token", "unknown identifier", "warning:")), name
        rejected.append(name)
    return dict(version=version, theorems=len(theorem_names),
                kernel_dependencies=sorted(dependencies),
                external_imports=0, warnings=0, rejected_mutations=rejected)
