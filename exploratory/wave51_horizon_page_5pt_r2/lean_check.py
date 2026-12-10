"""Compile the Pure-Init Lean 4.36.0 certificate, audit axioms, and kill 100% of live mutations."""
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
SOURCE = HERE / "lean" / "Wave51.lean"
TOOLCHAIN = Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}

MUTATIONS = {
    "rotationCommutator": ("commDiag a = (0, a, 0, -a)", "commDiag a = (0, a, 1, -a)"),
    "rotationCasimir": ("tripletCasimir a = (0, a, a, a)", "tripletCasimir a = (0, a, a, a+1)"),
    "canonicalAreaGrid": ("1177178 < 2^21", "1177178 > 2^21"),
    "rankEndpointAblation": (" : s = 0 := by", " : s = 1 := by"),
    "rankMidpointBound": (" : s ≤ 4 := by", " : s ≤ 3 := by"),
    "contactLiftDistributes": ("g*v + g*c", "g*v - g*c"),
    "contactDeficit": ("v + c > v", "v + c < v"),
    "weightedContactRatio": ("2*u > u", "2*u < u"),
    "fixedTransferBelowTwo": ("2*d - n₁ - n₂ < 2*d", "2*d - n₁ - n₂ > 2*d"),
    "approachForward": ("2*d - b < 2*d - a", "2*d - b > 2*d - a"),
    "coupledGram2": ("0 ≤ x*x + y*y := by", "0 < x*x + y*y := by"),
    "coupledGram3": ("0 ≤ x*x + y*y + z*z := by", "0 < x*x + y*y + z*z := by"),
    "negativeMinorObstruction": ("3 - 4*4 < 0", "3 - 4*4 > 0"),
    "canonicalSpeciesScale": ("39890272957338536 < 40121936411513250", "39890272957338536 > 40121936411513250"),
    "gateMissingReference": ("admit checksums none skip err = false", "admit checksums none skip err = true"),
    "gateBadChecksum": ("admit false ref skip err = false", "admit false ref skip err = true"),
    "gateSkippedDense": ("admit checksums ref 1 err = false", "admit checksums ref 1 err = true"),
    "gateNegativeResidual": ("admit checksums ref skip (-1) = false", "admit checksums ref skip (-1) = true"),
}


def find_lean():
    lean = os.environ.get("WAVE51_LEAN") or (str(TOOLCHAIN) if TOOLCHAIN.is_file() else shutil.which("lean"))
    if not lean:
        raise RuntimeError("Lean 4.36.0 is required")
    return lean


def check():
    lean = find_lean()
    version = subprocess.check_output([lean, "--version"], text=True).strip()
    if not version.startswith("Lean (version 4.36.0,"):
        raise ValueError(f"Expected Lean 4.36.0, got {version}")
    src = SOURCE.read_text(encoding="utf-8")
    names = re.findall(r"^theorem (\w+)", src, re.M)
    if set(names) != set(MUTATIONS):
        raise ValueError(f"Mutation coverage mismatch: {set(names) ^ set(MUTATIONS)}")
    if re.search(r"\b(import|sorry|native_decide|axiom)\b", src):
        raise ValueError("Forbidden Lean keyword found (import/sorry/admit/native_decide/axiom)")

    valid = subprocess.run([lean, "-j1", str(SOURCE)], capture_output=True, text=True, check=False)
    if valid.returncode or valid.stdout or valid.stderr:
        raise ValueError(valid.stdout + valid.stderr)

    # Axiom audit via temporary driver appending #print axioms for every theorem
    axioms_used = {}
    with tempfile.TemporaryDirectory() as tmp:
        ax_path = Path(tmp) / "Wave51Axioms.lean"
        ax_src = src + "\n" + "\n".join(f"#print axioms {n}" for n in names) + "\n"
        ax_path.write_text(ax_src, encoding="utf-8")
        ax_run = subprocess.run([lean, "-j1", str(ax_path)], capture_output=True, text=True, check=False)
        if ax_run.returncode:
            raise ValueError(f"Axiom audit failed: {ax_run.stdout + ax_run.stderr}")
        for line in ax_run.stdout.splitlines():
            m = re.match(r"^'(\w+)' depends on axioms: \[(.*)\]$", line.strip())
            if m:
                used = [x.strip() for x in m.group(2).split(",") if x.strip()]
                if not set(used).issubset(ALLOWED_AXIOMS):
                    raise ValueError(f"Disallowed axioms in {m.group(1)}: {used}")
                axioms_used[m.group(1)] = used
            else:
                m2 = re.match(r"^'(\w+)' does not depend on any axioms$", line.strip())
                if m2:
                    axioms_used[m2.group(1)] = []
        if set(axioms_used) != set(names):
            raise ValueError(f"Axiom audit missed theorems: {set(names) - set(axioms_used)}")

        killed = []
        mut_path = Path(tmp) / "Wave51Mutation.lean"
        for name, (old, new) in MUTATIONS.items():
            if src.count(old) != 1:
                raise ValueError(f"Ambiguous mutation target: {name}")
            mut_path.write_text(src.replace(old, new, 1), encoding="utf-8")
            bad = subprocess.run([lean, "-j1", str(mut_path)], capture_output=True, text=True, check=False)
            if bad.returncode == 0 or "error:" not in (bad.stdout + bad.stderr):
                raise ValueError(f"Mutation survived: {name}")
            killed.append(name)

    return {
        "version": "4.36.0",
        "source": SOURCE.name,
        "theorems": names,
        "theorem_count": len(names),
        "warnings": 0,
        "imports": 0,
        "sorry": 0,
        "axioms_by_theorem": axioms_used,
        "all_axioms_standard": True,
        "mutations_killed": killed,
        "mutations_killed_count": len(killed),
        "mutation_kill_rate": 1.0,
    }


if __name__ == "__main__":
    print(json.dumps(check(), sort_keys=True, indent=2))
