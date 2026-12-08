"""Compile the integer identities and reject live falsifications via Lean."""
import re
import shutil
import subprocess
from pathlib import Path


def verify(path):
    lean = shutil.which("lean")
    if lean is None:
        lean = Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
    version = subprocess.check_output([lean, "--version"], text=True)
    if not re.search(r"version 4\.36\.0\b", version):
        raise RuntimeError(version)
    original = path.read_text()
    if re.findall(r"^import (.+)$", original, flags=re.M) != ["Init"]:
        raise RuntimeError("Certificate imports outside Init.")
    if re.search(r"\b(?:sorry|admit|axiom|native_decide|Classical\.choice)\b", original):
        raise RuntimeError("Untrusted proof construct.")

    def compile_lean(source):
        return subprocess.run([lean, "--stdin"], input=source, text=True, capture_output=True)

    baseline = compile_lean(original)
    if baseline.returncode != 0 or baseline.stdout or baseline.stderr:
        raise RuntimeError(baseline)
    mutations = [
        ("d6 6 17 12 = 0", "d6 6 16 12 = 0"),
        ("v6 6 17 12 = 1", "v6 6 17 12 = 2"),
        ("h6 6 17 12 = 270", "h6 6 17 12 = 269"),
        ("10 * 6 * 63", "9 * 6 * 63"),
        ("v6 6 24 18 = 0", "v6 6 24 18 = 1"),
        ("h6 7 14 9 = 0", "h6 7 14 9 = 1"),
        ("(9 : Int) - 3 = 6", "(9 : Int) - 4 = 6"),
        ("5 * (5 : Int) - 5 = 2 * 10", "5 * (5 : Int) - 4 = 2 * 10"),
        ("7 - 12 * 12 = -95", "7 - 12 * 12 = -94"),
        ("(16812 : Int) - 1 = 16811", "(16812 : Int) - 1 = 16812"),
        ("(504 : Int) < 6444", "(504 : Int) > 6444"),
        ("(504 : Int) < 16811", "(504 : Int) > 16811"),
    ]
    for good, bad in mutations:
        if original.count(good) != 1:
            raise RuntimeError(f"Ambiguous Lean mutation {good}.")
        mutant = compile_lean(original.replace(good, bad))
        if mutant.returncode != 1 or "is false" not in mutant.stdout + mutant.stderr:
            raise RuntimeError(f"Lean mutation did not fail at its proof: {bad}\n{mutant}")
    return {"version": "4.36.0", "theorems": len(re.findall(r"^theorem ", original, re.M)),
            "external_imports": 0, "warnings": 0, "live_mutations_rejected": len(mutations)}
