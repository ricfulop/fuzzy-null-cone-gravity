"""Verify every declared theorem and reject one live mutation per theorem."""
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

SOURCE = Path(__file__).resolve().parent / "lean/Audit.lean"
MUTATIONS = {
    "pairYoung": ("0 ≤ a*(x-y)*(x-y) :=", "1 ≤ a*(x-y)*(x-y) :="),
    "fiveFieldDominance": ("0 ≤ d0*(x0*x0)", "1 ≤ d0*(x0*x0)"),
    "angularMinimumBracketNanounits": ("124 ≤ 125", "124 ≥ 125"),
    "onShellBlocked": ("onShellRate mass higgs unblocked = 0", "onShellRate mass higgs unblocked = 1"),
    "archiveHiggsMassBlocks": ("646188967467 1 = 0", "646188967467 1 = 1"),
    "equalityThresholdSensitivity": ("62059007 : Nat) <", "62059007 : Nat) >"),
    "commonPhaseWithinPlanckInterval": ("phaseEq = phaseEmpty ∧", "phaseEq ≠ phaseEmpty ∧"),
    "relativisticUpperBoundAtReheat": ("69650 : Nat) <", "69650 : Nat) >"),
    "crossingAverages": ("50400 = 2 * 25200", "50400 = 2 * 25201"),
    "subSingletMatching": ("9 * 2 * 2 = 36", "9 * 2 * 2 = 35"),
}


def check():
    lean = shutil.which("lean") or str(Path.home()/".elan/bin/lean")
    env = os.environ.copy()
    env.pop("LEAN_PATH", None)
    env["ELAN_TOOLCHAIN"] = "leanprover/lean4:v4.36.0"
    version = subprocess.check_output([lean, "--version"], text=True, env=env)
    assert "version 4.36.0" in version
    source = SOURCE.read_text()
    assert re.search(r"(?m)^\s*(import|axiom|opaque)\s|\b(sorry|admit|native_decide)\b", source) is None
    compiled = subprocess.run([lean, "-j1", str(SOURCE)], env=env, text=True,
                              capture_output=True, check=True)
    output = compiled.stdout + compiled.stderr
    assert not any(s in output for s in ("warning:", "error:"))
    expected = {line.split()[-1] for line in source.splitlines() if line.startswith("#print axioms ")}
    assert expected == set(MUTATIONS)
    seen, axioms = set(), set()
    for line in output.splitlines():
        name, message = line.split("' ", 1)
        seen.add(name.removeprefix("'"))
        if message.startswith("depends on axioms: [") and message.endswith("]"):
            axioms.update(message.removeprefix("depends on axioms: [")[:-1].split(", "))
        else:
            assert message == "does not depend on any axioms"
    assert seen == expected and axioms <= {"propext", "Quot.sound", "Classical.choice"}
    with tempfile.TemporaryDirectory(prefix="w51-track7-lean-") as tmp:
        dst = Path(tmp)/"Mutant.lean"
        for theorem, (before, after) in MUTATIONS.items():
            assert source.count(before) == 1, theorem
            dst.write_text(source.replace(before, after))
            try_compile = subprocess.run([lean, "-j1", str(dst)], env=env, text=True, capture_output=True)
            assert try_compile.returncode != 0 and "error:" in try_compile.stdout + try_compile.stderr, theorem
    return {"version":"4.36.0", "theorems":len(seen), "mutations_rejected":len(MUTATIONS),
            "warnings":0, "imports":0, "incomplete_proofs":0, "axioms":sorted(axioms)}


if __name__ == "__main__":
    import json
    print(json.dumps(check(), sort_keys=True))
