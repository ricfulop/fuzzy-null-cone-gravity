"""Compile the Init certificate and require a proof error for every mutation."""

import os
import re
import shutil
import subprocess
from pathlib import Path


ROOT = Path(__file__).resolve().parent
MUTATIONS = (
    ("embedding_index", "dot h h = 6", "dot h h = 4"),
    ("bianchi", "branes : List Int := [0, 1, 1, 0]", "branes : List Int := [0, 1, 0, 0]"),
    ("wall_normal", "ell.map (2 * ·)", "ell.map (3 * ·)"),
    ("forced_wall", "a+2*b-c-2*d = 0 := by", "a+2*b-c-2*d = 1 := by"),
    ("strict_wall", "hn : a+2*b-c-2*d < 0", "hn : a+2*b-c-2*d ≤ 0"),
    ("theta", "[5, 5, -5] ∧", "[5, 5, 5] ∧"),
    ("extension", "dot xCharge oddExtension = -5", "dot xCharge oddExtension = -4"),
    ("phases", "2 ≤ 5 - gauged - phaseRank", "3 ≤ 5 - gauged - phaseRank"),
    ("phase_bilinear", "(u*u + v*v)*(a*c + b*d)", "(u*u + v*v)*(a*c - b*d)"),
    ("mixed_null", "V x a) = 0 := by", "V x a) = 1 := by"),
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
            "is false", "could not prove the goal", "failed to prove", "unsolved goals", "`grind` failed", "omega could not prove",
        )):
            raise RuntimeError(f"Unexpected failure in Lean mutation {name}: {output}")
    return len(re.findall(r"^theorem ", source, re.M)), len(MUTATIONS)


if __name__ == "__main__":
    theorems, mutations = check()
    print(f"Lean 4.36.0: {theorems} theorems, 0 warnings, {mutations}/{mutations} proof failures")
