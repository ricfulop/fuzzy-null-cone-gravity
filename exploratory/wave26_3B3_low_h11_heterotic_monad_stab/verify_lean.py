"""Check the Init certificate and require proof failures on ten live mutants."""

import os
from pathlib import Path
import re
import shutil
import subprocess


MUTATIONS = {
    "smoothness": ("^3 - 3*1*2*5 = 104", "^3 - 3*1*2*5 = 103"),
    "hodge": ("(-162 / 9) / 2 = 11", "(-162 / 9) / 2 = 12"),
    "bianchi": ("(6 : Int) + 6 = 12", "(6 : Int) + 5 = 12"),
    "chirality": ("(27 : Nat) / 9 = 3", "(27 : Nat) / 9 = 4"),
    "incompatible_doublets": ("(up : a = 2)", "(up : a = 1)"),
    "vector_projection": ("[(1,0), (2,0), (1,1), (2,2)]", "[(0,0), (2,0), (1,1), (2,2)]"),
    "visible_rank": ("trivialDim/2 = 5", "trivialDim/2 = 4"),
    "condensate_beta": ("8 - 3*2 - 1 = 17", "8 - 3*2 - 1 = 24"),
    "phase_budget": ("4 ≤ m := by omega", "5 ≤ m := by omega"),
    "phase_minor": ("det3 0 b c 0 e f 0 h i = 0", "det3 0 b c 0 e f 0 h i = 1"),
}


def check():
    default = Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
    lean = os.getenv("LEAN_BIN") or shutil.which("lean") or str(default)
    cmd = ["nice", "-n", "19", lean]
    version = subprocess.check_output([*cmd, "--version"], text=True, timeout=20)
    if "version 4.36.0," not in version:
        raise RuntimeError(version.rstrip())
    source = Path(__file__).with_name("Certificate.lean").read_text(encoding="utf-8")
    assert re.findall(r"^import (.+)$", source, re.M) == ["Init"]
    assert not re.search(r"\b(sorry|axiom|Classical\.choice|native_decide)\b", source)

    def compile_text(code):
        return subprocess.run([*cmd, "-j", "1", "--stdin"], input=code,
                              capture_output=True, text=True, timeout=30)

    result = compile_text(source)
    if result.returncode or result.stdout or result.stderr:
        raise RuntimeError(result.stdout + result.stderr)
    for name, (original, changed) in MUTATIONS.items():
        assert source.count(original) == 1, name
        mutated = compile_text(source.replace(original, changed))
        diagnostic = mutated.stdout + mutated.stderr
        proof_errors = ("is false", "unsolved goals", "omega could not prove", "could not prove the goal")
        if mutated.returncode == 0 or not any(error in diagnostic for error in proof_errors):
            raise RuntimeError(f"{name}: {diagnostic}")
    return len(re.findall(r"^theorem ", source, re.M)), len(MUTATIONS)


if __name__ == "__main__":
    theorems, mutations = check()
    print(f"Lean 4.36.0: {theorems} theorems, 0 warnings, {mutations}/{mutations} proof failures")
