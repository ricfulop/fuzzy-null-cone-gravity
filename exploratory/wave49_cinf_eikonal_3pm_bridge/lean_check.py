"""Compile the Pure-Init Lean 4.36.0 certificate and verify 100% of mutations fail."""
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
SOURCE = HERE / "lean" / "Wave49.lean"
TOOLCHAIN = Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"

MUTATIONS = {
    "thresholdVanishingStep": ("fact (k + 1) * x ^ k < x ^ (k + 1)", "fact (k + 1) * x ^ k > x ^ (k + 1)"),
    "supportGeometry": ("2 * 7 = 4 * 1 + 10", "2 * 7 = 4 * 1 + 11"),
    "deflection3PMCubicCoeff": ("c3_num = 4", "c3_num = 5"),
    "dhrvUltraRelativisticSum": ("(-2 : Int) + 6 = 4", "(-2 : Int) + 6 = 5"),
    "pmCouplingExponents": ("2 + 1 = 3", "2 + 1 = 4"),
    "schwarzschild3PMRatios": ("8 / 4 = 2", "8 / 4 = 3"),
    "contractionDenomBound": ("d ≤ d + 4 * a", "d + 4 * a + 1 ≤ d"),
    "contractionExcessNonpos": ("(s * s : Int) - (d * d : Int) ≤ 0", "(s * s : Int) - (d * d : Int) ≥ 1"),
    "annihilationSignedCycle": ("1 * 3 * 12 = -36", "1 * 3 * 12 = 36"),
    "annihilationTrace": ("-(1 + 3 + 12 : Int) = -16", "-(1 + 3 + 12 : Int) = 16"),
    "sm48SpeciesTrace": ("= 292 ∧", "= 293 ∧"),
    "nf48SpeciesTrace": ("= 144 ∧", "= 145 ∧"),
    "highSpinLanger": ("2 * 52 + 1 = 105", "2 * 52 + 1 = 104"),
    "sparkSweepFloor": ("= 25280 ∧", "= 25281 ∧"),
}


def check():
    lean = os.environ.get("W49_LEAN") or (str(TOOLCHAIN) if TOOLCHAIN.is_file() else shutil.which("lean"))
    if not lean:
        raise RuntimeError("Lean 4.36.0 is required")
    version = subprocess.check_output([lean, "--version"], text=True).strip()
    if not version.startswith("Lean (version 4.36.0,"):
        raise ValueError(f"Expected Lean 4.36.0, got {version}")
    src = SOURCE.read_text()
    names = re.findall(r"^theorem (\w+)", src, re.M)
    if set(names) != set(MUTATIONS):
        raise ValueError(f"Mutation coverage mismatch: {set(names) ^ set(MUTATIONS)}")
    if re.search(r"\b(import|sorry|admit|native_decide|axiom)\b", src):
        raise ValueError("Forbidden Lean keyword found (import/sorry/admit/native_decide/axiom)")
    valid = subprocess.run([lean, "-j1", str(SOURCE)], capture_output=True, text=True, check=False)
    if valid.returncode or valid.stdout or valid.stderr:
        raise ValueError(valid.stdout + valid.stderr)
    killed = []
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "Wave49Mutation.lean"
        for name, (old, new) in MUTATIONS.items():
            if src.count(old) != 1:
                raise ValueError("Ambiguous mutation target: " + name)
            path.write_text(src.replace(old, new, 1))
            bad = subprocess.run([lean, "-j1", str(path)], capture_output=True, text=True, check=False)
            if bad.returncode == 0 or "error:" not in (bad.stdout + bad.stderr):
                raise ValueError("Mutation survived: " + name)
            killed.append(name)
    return {
        "version": "4.36.0",
        "theorems": names,
        "theorem_count": len(names),
        "warnings": 0,
        "imports": 0,
        "sorry": 0,
        "mutations_killed": killed,
        "mutations_killed_count": len(killed),
    }


if __name__ == "__main__":
    print(json.dumps(check(), sort_keys=True, indent=2))
