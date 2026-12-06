"""Compile the certificate and check that each mutated proposition fails."""

import os
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
MUTATIONS = (
    ("f = e := by", "f = e + 1 := by"),
    ("3*(-10*(t+m))", "3*(-9*(t+m))"),
    ("6-6*x ≤ -18", "6-6*x ≤ -19"),
    ("0 < s*k*b*v :=", "0 > s*k*b*v :="),
    ("(n*a-n*a) = 0", "(n*a-n*a) = 1"),
    ("4*(4-d) < (2*a+3)*d", "4*(4-d) > (2*a+3)*d"),
    ("8*(wit-30*chi)", "8*(wit-29*chi)"),
    ("[1123,811,499]", "[1123,811,498]"),
    ("0+3*3 = 9", "0+3*3 = 8"),
)


def run_check():
    lean = os.environ.get("LEAN") or shutil.which("lean")
    if lean is None:
        lean = Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
    version = subprocess.check_output([lean, "--version"], text=True)
    if not re.search(r"\b4\.36\.0\b", version):
        raise RuntimeError(f"Lean 4.36.0 required, found {version.strip()}")
    source = (ROOT / "Certificate.lean").read_text()
    forbidden = r"\b(?:sorry(?:Ax)?|native_decide|Classical\.choice)\b"
    if re.search(forbidden, source) or re.search(r"^\s*import\s+(?!Init\s*$)", source, re.M):
        raise RuntimeError("Certificate exceeds the allowed Lean dependencies")
    names = re.findall(r"^theorem (\w+)", source, re.M)
    if not names:
        raise RuntimeError("Certificate has no theorems")
    assertions = "".join(f"\n#print axioms Wave26Track3C.{name}" for name in names)
    with TemporaryDirectory(dir=ROOT) as temp:
        file = Path(temp) / "Check.lean"

        def compile_source(program):
            file.write_text(program)
            return subprocess.run(
                [lean, "--threads=1", file], text=True, capture_output=True, check=False
            )

        baseline = compile_source(source + assertions)
        output = baseline.stdout + baseline.stderr
        if (baseline.returncode or "warning:" in output or re.search(forbidden, output)
                or output.count("Wave26Track3C.") != len(names)):
            raise RuntimeError(output)

        for old, new in MUTATIONS:
            if source.count(old) != 1:
                raise RuntimeError(f"Mutation target is ambiguous: {old}")
            probe = compile_source(source.replace(old, new, 1))
            if probe.returncode != 1 or "error:" not in probe.stdout + probe.stderr:
                raise RuntimeError(f"False proposition was not rejected: {new}")

    return {
        "version": "4.36.0", "theorems_and_axiom_checks": len(names),
        "imports_beyond_init": 0, "warnings": 0, "unproved_declarations": 0,
        "classical_choice": 0, "native_decide": 0,
        "mutations_rejected": len(MUTATIONS),
    }


if __name__ == "__main__":
    print(run_check())
