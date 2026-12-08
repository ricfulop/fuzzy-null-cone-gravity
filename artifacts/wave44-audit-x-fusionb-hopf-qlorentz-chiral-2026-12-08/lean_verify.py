"""Run the independent Lean certificate and check targeted false statements."""
import re
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
LEAN = Path.home() / ".elan" / "toolchains" / "leanprover--lean4---v4.36.0" / "bin" / "lean"

MUTATIONS = (
    ("hopf_triple", "a*b*c - x*y*z", "a*b*c + x*y*z"),
    ("reversal_cocycle", "a*(b+c) + b*c", "a*(b+c) + b*c + 1"),
    ("charged_parity", "(f/2 + 2*g - 1 + tri f) % 2 = 1", "(f/2 + 2*g - 1 + tri f) % 2 = 0"),
    ("fixed_weight_coefficient", "m * (4*m*m - 1)", "m * (4*m*m + 1)"),
    ("two_graviton_multiplicity", "p/2 + 1 - 4 + 1", "p/2 + 2 - 4 + 1"),
    ("gap_derivative", "(h₁ : 0 < a) (h₂ : 0 < b)", "(h₁ : a < 0) (h₂ : 0 < b)"),
    ("imaginary_part", "0 < y*w", "y*w < 0"),
    ("pole_residue", "r < 0 := by", "0 < r := by"),
    ("sum_rule", "1 - W", "W - 1"),
    ("thermal_trace_sign", "φ (Y*Y) + φ (L*L)", "φ (Y*Y) - φ (L*L)"),
)


def run(source):
    return subprocess.run([str(LEAN), "-j1", "--stdin"], input=source, text=True,
                          capture_output=True, check=False)


def certificate():
    version = subprocess.check_output([str(LEAN), "--version"], text=True)
    assert "version 4.36.0" in version
    source = (HERE / "lean" / "Audit.lean").read_text()
    assert not re.search(r"\b(sorry|admit|axiom|native_decide|import|unsafe)\b", source)
    names = re.findall(r"^theorem (\w+)", source, re.M)
    audit = "\n".join(f"#print axioms Wave44.{name}" for name in names)
    base = run(source + "\n" + audit + "\n")
    assert base.returncode == 0 and base.stderr == "" and "warning:" not in base.stdout, base.stdout + base.stderr
    axioms = set()
    for name, line in zip(names, base.stdout.splitlines(), strict=True):
        assert line.startswith(f"'Wave44.{name}'")
        if "[" in line:
            axioms.update(line.split("[")[1].split("]")[0].split(", "))
    assert axioms <= {"propext", "Classical.choice", "Quot.sound"}
    killed = []
    for label, old, new in MUTATIONS:
        assert source.count(old) == 1, label
        result = run(source.replace(old, new))
        assert result.returncode != 0 and "error:" in result.stdout + result.stderr, label
        killed.append(label)
    return {"lean": "4.36.0", "imports": 0, "sorry": 0, "warnings": 0,
            "theorems": names, "axioms": sorted(axioms), "mutations_rejected": killed}
