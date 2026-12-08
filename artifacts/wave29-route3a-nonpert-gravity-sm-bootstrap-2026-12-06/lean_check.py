"""Check the source and individually falsify each identity with Lean."""
import os
from pathlib import Path
import re
import shutil
import subprocess

DEFAULT_LEAN = Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
MUTATIONS = (
    ("4*(y - y*y - r*r)", "4*(y - y*y + r*r)"),
    ("(1-z*z)*b*b", "(1+z*z)*b*b"),
    ("(d-r*r-i*i)*(x*x+y*y)", "(d-r*r+i*i)*(x*x+y*y)"),
    ("m*m-s*s", "m*m+s*s"),
    ("(u-v)*(u-v)", "(u+v)*(u+v)"),
    ("(1+w-l*w)", "(1+w+l*w)"),
    ("= 2*w*w", "= 3*w*w"),
)


def check_lean(source, work):
    lean = os.environ.get("LEAN_BIN") or shutil.which("lean") or str(DEFAULT_LEAN)
    version = subprocess.check_output([lean, "--version"], text=True)
    if "version 4.36.0," not in version:
        raise RuntimeError(version)
    code = source.read_text()
    if re.findall(r"^import (.*)$", code, re.MULTILINE) != ["Init"]:
        raise ValueError("Expected only Init")
    if re.search(r"\b(sorry|admit|native_decide)\b", code):
        raise ValueError("Unverified Lean term")

    def run(file):
        return subprocess.run([lean, "-j1", str(file)], capture_output=True,
                              text=True, timeout=60)

    valid = run(source)
    if valid.returncode or valid.stderr or "warning:" in valid.stdout:
        raise RuntimeError(valid.stdout + valid.stderr)
    theorems = valid.stdout.count("depends on axioms:")
    if theorems != len(MUTATIONS):
        raise RuntimeError(valid.stdout)
    # Run the mutated theorem in isolation since none of the theorems depend on another.
    statements = code.split("theorem ")[1:]
    for (original, mutation), statement in zip(MUTATIONS, statements, strict=True):
        statement = statement.split("\n\n", 1)[0]
        if statement.count(original) != 1:
            raise ValueError(f"Missing Lean mutation target {original!r}")
        path = work / "Mutation.lean"
        path.write_text("import Init\nset_option warningAsError true\ntheorem "
                        + statement.replace(original, mutation) + "\n")
        result = run(path)
        if result.returncode != 1 or "error: " not in result.stdout or result.stderr:
            raise RuntimeError(f"Mutation did not fail on its proof: {result}")
    return {"version": "4.36.0", "theorems": theorems, "warnings": 0, "sorry": 0,
            "mutations_killed": len(MUTATIONS)}
