"""Compile the certificate and require each live false claim to be rejected."""

import argparse
import json
import os
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
DEFAULT_LEAN = Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
MUTATIONS = {
    "one_survivor_cannot_save": ("then .save", "then .hold", "save_iff"),
    "two_failures_suffice": ("a = .fail ∧ b = .fail ∧ c = .fail then",
                             "a = .fail ∧ b = .fail then", "obstruction_iff"),
    "ignore_higher_spin": ("&& g.higherSpin", "", "gates_iff"),
    "ignore_kernel": ("&& kernel", "", "failure_requires_kernel"),
    "soft_mass_sign": ("10 * (-3) * d", "10 * 3 * d", "soft_mass"),
    "polarized_fourth_cancels": ("8*16 = 8", "8*16 = 0", "polarized_constant_fourth"),
    "small_radius_positive": ("radialHessian 1 = -4", "radialHessian 1 = 4", "small_radius"),
    "equal_sign_residues": ("0 < v-u ∧ u-v < 0", "0 < v-u ∧ 0 < u-v",
                            "signed_simple_residue_denominators"),
    "inclusive_cassini_limit": ("¬ (3999954 * (23 : Int) <",
                                "¬ (3999954 * (23 : Int) ≤", "cassini_strict_boundary"),
}


def run(lean, *args):
    return subprocess.run(["nice", "-n", "19", lean, *args], text=True,
                          capture_output=True, check=False)


def verify():
    lean = os.environ.get("W27_LEAN", str(DEFAULT_LEAN))
    version = run(lean, "--version")
    if version.returncode or not re.search(r"version 4\.36\.0\b", version.stdout):
        raise ValueError(f"Lean 4.36.0 required: {version.stdout}{version.stderr}")
    source = HERE / "Certificate.lean"
    original = source.read_text()
    if re.findall(r"^import\s+(.*)$", original, re.M) != ["Init"]:
        raise ValueError("only Init may be imported")
    if re.search(r"\b(sorry|admit|native_decide|axiom)\b|Classical\.choice", original):
        raise ValueError("prohibited Lean construct")
    baseline = run(lean, "-j", "1", str(source))
    if baseline.returncode or baseline.stdout or baseline.stderr:
        raise ArithmeticError(baseline.stdout + baseline.stderr)
    theorems = re.findall(r"^theorem (\w+)", original, re.M)
    rejected = []
    with TemporaryDirectory() as temp:
        axioms = Path(temp) / "Axioms.lean"
        axioms.write_text(original + "".join(f"#print axioms Audit.{name}\n" for name in theorems))
        dependencies = run(lean, "-j", "1", str(axioms))
        if (dependencies.returncode or dependencies.stderr
                or "Classical.choice" in dependencies.stdout
                or "sorryAx" in dependencies.stdout
                or len(dependencies.stdout.splitlines()) != len(theorems)):
            raise ArithmeticError(dependencies.stdout + dependencies.stderr)
        mutant = Path(temp) / "Mutant.lean"
        for name, (before, after, theorem) in MUTATIONS.items():
            if original.count(before) != 1:
                raise ValueError((name, "mutation anchor"))
            mutated = original.replace(before, after)
            mutant.write_text(mutated)
            outcome = run(lean, "-j", "1", str(mutant))
            line = next(i for i, s in enumerate(mutated.splitlines(), 1)
                        if s.startswith(f"theorem {theorem} "))
            diagnostics = outcome.stdout + outcome.stderr
            locations = re.findall(r"Mutant\.lean:(\d+):\d+: error:", diagnostics)
            if not outcome.returncode or not any(line <= int(i) <= line + 5 for i in locations):
                raise ArithmeticError((name, line, diagnostics))
            rejected.append(name)
    return {"version": "4.36.0", "theorems": len(theorems),
            "axiom_dependencies_checked": len(theorems),
            "live_negative_mutations_rejected": rejected}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.parse_args()
    print(json.dumps(verify(), indent=2))
