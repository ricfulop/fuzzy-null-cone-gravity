# Derived from 6a991340923ad489606612383e025f98d1fc97e7:exploratory/wave24_track24o_ikkt_su5_readiness_pilot/lean_verify.py
"""Run the exact Lean checker and live negative controls."""
import re
import subprocess

from storage import ROOT, OUT, dump

LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
MUTATIONS = [
    ("adjoint", "adjointDimension 5 = 24", "adjointDimension 5 = 25"),
    ("fermion", "adjointDimension 5) = 384", "adjointDimension 5) = 383"),
    ("ward", "adjointDimension 5) = 432", "adjointDimension 5) = 431"),
    ("unit_variance", "q*q - squared mx my", "q*q + squared mx my"),
    ("blocking", "50 ≤ blockSize ceilTwentyTau", "51 ≤ blockSize ceilTwentyTau"),
    ("budget", "def totalCap : Nat := 7200", "def totalCap : Nat := 7199"),
]


def lean(path):
    return subprocess.run([LEAN, str(path)], cwd=ROOT, text=True, capture_output=True)


def check():
    path = ROOT / "Pilot.lean"
    original = path.read_text()
    output = lean(path)
    print(output.stdout, output.stderr, sep="", end="")
    version = subprocess.check_output([LEAN, "--version"], text=True).strip()
    axioms = sorted({a for group in re.findall(r"\[(.*?)\]", output.stdout) for a in group.split(", ")})
    errors = output.stdout.lower().count("error:") + output.stderr.lower().count("error:")
    assert output.returncode == errors == 0 and "4.36.0" in version
    assert "warning:" not in (output.stdout + output.stderr).lower()
    assert not re.search(r"\b(sor" + r"ry|native_dec" + r"ide)\b", original)
    assert set(axioms) <= {"propext", "Classical.choice", "Quot.sound"}
    mutations = []
    for name, old, new in MUTATIONS:
        assert original.count(old) == 1, (name, old)
        mutant = ROOT / "Mutation.lean"
        try:
            mutant.write_text(original.replace(old, new))
            altered = lean(mutant)
            detail = altered.stdout + altered.stderr
            assert altered.returncode != 0 and "error:" in detail, name
            mutations.append(dict(name=name, failed_compilation=True,
                                  first_error=next(line.split("error:",1)[1].strip()
                                                   for line in detail.splitlines() if "error:" in line)))
        finally:
            mutant.unlink(missing_ok=True)
    result = dict(version=version, theorems=len(re.findall(r"^theorem ", original, re.M)),
                  warnings=0, axioms=axioms, sorry=0, mutations=mutations)
    dump(OUT / "lean_status.json", result)
    return result


if __name__ == "__main__":
    check()
