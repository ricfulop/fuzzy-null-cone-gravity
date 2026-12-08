"""Compile the certificate and reject false statements at their proof sites."""

import re
import shutil
import subprocess
from pathlib import Path

SOURCE = Path(__file__).resolve().parent / "lean/Audit.lean"
MUTATIONS = [
    ("laurent_clear", "(1 - s*p)*(1 + s*g) = 1", "(1 - s*p)*(1 + s*g) = 0"),
    ("laurent_second", "(q + p*p) - p*p = q", "(q + p*p) - p*p = 2*q"),
    ("moment_match", "a*u + b*v + c*w", "a*u + b*v + 2*c*w"),
    ("shifted_factor", "= 1-z*z", "= 1+z*z"),
    ("division_remainder", " - (a*a-1)*r :=", " + (a*a-1)*r :="),
    ("first_level_negative", "-(a*a-1)*q < 0", "(a*a-1)*q < 0"),
    ("sum_square_identity", "+(d-e)^2", "-(d-e)^2"),
    ("two_spin_exact", "= 625/36", "= 625/35"),
    ("photon_taylor_from_weight", "(4/15)^2 = 2", "(4/15)^2 = 3"),
    ("hybrid_flip_taylor", "* 2 = 2/5", "* 2 = 3/5"),
    ("mixed_cancellation", "f - (f*d)*inv = 0", "f + (f*d)*inv = 0"),
    ("second_sheet_density_pole", "(1 : Rat)/25", "(1 : Rat)/20"),
    ("elastic_no_absorption", "2*0-r*r < 0", "2*0+r*r < 0"),
    ("level_two_missing_factor", "= 2*(3/64)", "= 3/64"),
    ("level_two_unsubtracted_pole", "(3 : Rat)/32-3/64 = 3/64", "(3 : Rat)/32-3/64 = 0"),
]


def lean_verify():
    pinned = Path.home()/".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
    exe = str(pinned) if pinned.is_file() else shutil.which("lean")
    assert exe is not None
    version = subprocess.check_output([exe, "--version"], text=True).strip()
    assert "version 4.36.0," in version
    src = SOURCE.read_text()
    assert not re.search(r"^\s*(?:import|axiom)\b|\b(?:sorry|admit|native_decide)\b", src, re.M)
    names = re.findall(r"^theorem (\w+)", src, re.M)

    def compile_lean(body):
        return subprocess.run([exe, "-j1", "--stdin"], text=True, input=body, capture_output=True, check=False)

    commands = "\n".join(f"#print axioms ScatterAudit.{name}" for name in names)
    result = compile_lean(src+"\n"+commands+"\n")
    assert result.returncode == 0 and not result.stderr and "warning:" not in result.stdout, result.stdout
    axiom_lists = re.findall(r"depends on axioms: \[([^]]*)\]", result.stdout)
    assert len(axiom_lists)+result.stdout.count("does not depend on any axioms") == len(names)
    used = sorted({name.strip() for ax in axiom_lists for name in ax.split(",") if name.strip()})
    assert set(used) <= {"propext", "Classical.choice", "Quot.sound"}
    killed = []
    for name, old, new in MUTATIONS:
        assert src.count(old) == 1
        line = src[:src.index(old)].count("\n")+1
        bad = compile_lean(src.replace(old, new))
        # Require a proof error at the altered theorem, not a parser or tool failure.
        errors = [int(n) for n in re.findall(r":(\d+):\d+: error:", bad.stdout+bad.stderr)]
        assert bad.returncode == 1 and any(line <= n <= line+5 for n in errors), (name,bad.stdout,bad.stderr)
        killed.append(name)
    return {"version": version.split(",")[0], "theorems": names, "axioms": used,
            "warnings": 0, "sorry": 0, "mutations_rejected": killed}
