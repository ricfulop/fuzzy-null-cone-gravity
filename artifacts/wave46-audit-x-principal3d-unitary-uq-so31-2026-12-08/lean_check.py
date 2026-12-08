"""Compile Pure Init, inspect each theorem's axioms, and reject one mutant per theorem."""
import json
import os
import re
import shutil
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
TOOLCHAIN = "leanprover/lean4:v4.36.0"
MUTATIONS = (
    ("rev (n + 4) = rev n", "rev (n + 3) = rev n"),
    ("rev (n + 2) = -rev n", "rev (n + 2) = rev n"),
    ("rev n * rev n = 1", "rev n * rev n = -1"),
    ("rev (t + 2*c) * rev t = loopSign c", "rev (t + 2*c) * rev t = -loopSign c"),
    ("rev 3 * rev 3 = 1", "rev 3 * rev 3 = -1"),
    ("rev 1 * rev 3 = -1", "rev 1 * rev 3 = 1"),
    ("three_inherited_sign_reversal : rev 3 = -1", "three_inherited_sign_reversal : rev 3 = 1"),
    ("rev 2 * rev 2 = 1", "rev 2 * rev 2 = -1"),
    ("(nl * g) * nr = nl * (g * nr)", "(nl * g) * nr = -nl * (g * nr)"),
    ("d*d*d*d - 3*(d*d) + 1", "d*d*d*d - 2*(d*d) + 1"),
    ("(2^2-1 : Int) = 3", "(2^2-1 : Int) = 4"),
    ("qi₁*(e₂*q₃ + qi₂*e₃)", "qi₁*(e₂*q₃ - qi₂*e₃)"),
    ("(a+b)+c = a+(b+c)", "(a+b)+c = a+(b-c)"),
    ("(i*j + k*l) - (j*i + l*k) = 0", "(i*j + k*l) + (j*i + l*k) = 0"),
    ("eadagger*eadagger - ea*ea = eadagger*eadagger", "eadagger*eadagger - ea*ea = 0"),
    ("entry*entry > 0", "entry*entry < 0"),
    ("rho*1 - rho*(-1) = 2*rho", "rho*1 - rho*(-1) = rho"),
    ("0*m - 0*(-m) = 0", "0*m - 0*(-m) = 1"),
    ("a+b = b+a", "a+b = b-a"),
)


def lean_command():
    elan = Path.home()/".elan/bin/lean"
    return [str(elan), "+"+TOOLCHAIN] if elan.is_file() else [shutil.which("lean") or "lean"]


def run_lean(*args, source=None):
    return subprocess.run([*lean_command(), "-j1", *args], input=source, text=True,
                          capture_output=True, env={**os.environ, "ELAN_OFFLINE": "1"})


def verify():
    source = (HERE/"lean/Audit.lean").read_text()
    assert re.findall(r"^import\s+(\S+)", source, flags=re.M) == ["Init"]
    assert re.search(r"\b(sorry|admit|axiom|native_decide)\b", source) is None
    version = run_lean("--version")
    assert version.returncode == 0 and "version 4.36.0," in version.stdout
    compiler = run_lean("--stdin", source=source)
    if compiler.returncode or compiler.stdout or compiler.stderr:
        raise RuntimeError(compiler.stdout + compiler.stderr)
    theorems = re.findall(r"^theorem\s+(\w+)", source, flags=re.M)
    inspection = run_lean("--stdin", source=source+"\n"+"\n".join(
        "#print axioms PrincipalAudit."+name for name in theorems))
    assert inspection.returncode == 0 and not inspection.stderr
    axioms = {}
    for line in inspection.stdout.splitlines():
        name = line.split("'")[1].split(".")[-1]
        axioms[name] = line.split("[")[1].split("]")[0].split(", ") if "[" in line else []
    assert set(axioms) == set(theorems)
    assert set(sum(axioms.values(), [])) <= {"propext", "Classical.choice", "Quot.sound"}
    rejected = []
    assert len(MUTATIONS) == len(theorems)
    for name, (old, new) in zip(theorems, MUTATIONS):
        assert source.count(old) == 1, (name, old)
        mutant = run_lean("--stdin", source=source.replace(old, new, 1))
        assert mutant.returncode == 1 and "error:" in mutant.stdout + mutant.stderr, name
        rejected.append(name)
    return dict(version="4.36.0", theorems=len(theorems), warnings=0, sorry=0,
                axioms=axioms, rejected_mutations=rejected)


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2, sort_keys=True))
