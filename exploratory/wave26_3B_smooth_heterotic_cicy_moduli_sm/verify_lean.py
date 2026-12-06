"""Compile the Init certificate and require a proof error for every mutation."""

import os
import re
import shutil
import subprocess
from pathlib import Path


ROOT = Path(__file__).resolve().parent
MUTATIONS = (
    ("bundle_c1", "[-1, 0, 0, 1]", "[-1, 0, 0, 2]"),
    ("unbroken_generator", "[-4, 1, 6, 1, -4]", "[-4, 1, 5, 1, -3]"),
    ("brane_orbit_count", "[0, 4, 1, 3]", "[0, 3, 1, 3]"),
    ("hypercharge", "[-2, -2, -2, 3, 3]", "[-2, -2, -1, 3, 2]"),
    ("higgs_triplet", "[0, 1, 1, 1]", "[1, 1, 1, 1]"),
    ("atiyah_target", "splitDiagonalH2 : Nat := 0", "splitDiagonalH2 : Nat := 1"),
    ("axions", "survivingAxions : Nat := 5 - 3", "survivingAxions : Nat := 5 - 4"),
    ("phase_bilinear", "(u*u + v*v)*(a*c + b*d)", "(u*u + v*v)*(a*c - b*d)"),
    ("shift_null", "secondDifference V x y a b = 0", "secondDifference V x y a b = 1"),
    ("proton_selection", "charges.sum ≤ 0 := by", "charges.sum < 0 := by"),
)


def check():
    lean = os.getenv("LEAN_BIN") or shutil.which("lean")
    if not lean:
        lean = str(Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
    command = ["nice", "-n", "19", lean]
    version = subprocess.check_output([*command, "--version"], encoding="utf-8", timeout=60)
    if "version 4.36.0," not in version:
        raise RuntimeError(f"Wrong Lean toolchain: {version.strip()}")
    source = (ROOT / "Certificate.lean").read_text()
    assert re.findall(r"^import (.+)$", source, re.M) == ["Init"]
    forbidden = (r"\bsorry\b", r"\bClassical\.choice\b", r"\bnative_decide\b")
    assert all(not re.search(token, source) for token in forbidden)

    def compile_text(code):
        return subprocess.run(
            [*command, "-j", "1", "--stdin"], input=code, cwd=ROOT,
            encoding="utf-8", capture_output=True, timeout=60,
        )

    baseline = compile_text(source)
    if baseline.returncode or baseline.stdout or baseline.stderr:
        raise RuntimeError(f"Lean baseline: {baseline.stdout}{baseline.stderr}")
    for name, before, after in MUTATIONS:
        assert source.count(before) == 1, name
        result = compile_text(source.replace(before, after))
        output = result.stdout + result.stderr
        if not result.returncode or "error:" not in output:
            raise RuntimeError(f"Lean mutation {name}: {output}")
        if not any(diagnostic in output for diagnostic in (
            "is false", "could not prove the goal", "failed to prove", "unsolved goals", "`grind` failed",
        )):
            raise RuntimeError(f"Unexpected failure in Lean mutation {name}: {output}")
    return len(re.findall(r"^theorem ", source, re.M)), len(MUTATIONS)


if __name__ == "__main__":
    theorems, mutations = check()
    print(f"Lean 4.36.0: {theorems} theorems, 0 warnings, {mutations}/{mutations} proof failures")
