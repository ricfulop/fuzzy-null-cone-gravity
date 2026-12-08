"""Replay the pure Init proof and reject eight live statement mutations."""

import os
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
MUTATIONS = [
    ("underestimate_energy_penalty", "1296*v) + 137*e :=", "1296*v) + 136*e :="),
    ("reverse_ceiling_penalty", "d + b + 137*e :=", "d + b - 137*e :="),
    ("erase_hard_gap", "(h : d = 1800*s)", "(h : d = 0)"),
    ("alter_flat_coefficient", "504 - 1296 = 0", "504 - 1295 = 0"),
    ("allow_large_defect", "(hd : d ≤ 252)", "(hd : d ≤ 1800)"),
    ("overstate_Bell_deficit", "s ≤ 4*m", "s ≤ 3*m"),
    ("flip_cocycle_sign", "(p-q)+(q-r) = p-r", "(p-q)+(q-r) = r-p"),
    ("drop_entropy_distinction", "(h : h1 ≠ h2)", "(h : h1 = h2)"),
]


def run_lean():
    lean = os.environ.get("W34B_LEAN")
    if not lean:
        pinned = Path.home()/".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
        lean = str(pinned) if pinned.is_file() else shutil.which("lean")
    if not lean:
        raise FileNotFoundError("Lean 4.36.0 is required")
    version = subprocess.check_output([lean, "--version"], text=True).strip()
    assert "version 4.36.0," in version
    src = HERE / "lean/Wave34B.lean"
    code = src.read_text()
    assert re.findall(r"^import (.+)$", code, re.M) == ["Init"]
    assert not re.search(r"\b(?:sorry|admit|axiom|native_decide)\b", code)
    out = subprocess.run([lean, str(src)], text=True, capture_output=True)
    assert out.returncode == 0 and not out.stderr and "warning:" not in out.stdout, out
    proofs = re.findall(r"^theorem (\w+)", code, re.M)
    assert all(f"'{name}'" in out.stdout for name in proofs)
    axioms = set()
    for line in out.stdout.splitlines():
        if "depends on axioms" in line:
            axioms.update(line.split("[")[1].split("]")[0].replace(" ", "").split(","))
    assert axioms <= {"propext", "Classical.choice", "Quot.sound"}
    rejected = []
    with TemporaryDirectory(prefix="w34b-lean-") as temp:
        mutation = Path(temp)/"Mutation.lean"
        for name, old, new in MUTATIONS:
            assert code.count(old) == 1, name
            mutation.write_text(code.replace(old, new, 1))
            run = subprocess.run([lean, str(mutation)], text=True, capture_output=True)
            if run.returncode == 0 or "error:" not in run.stdout+run.stderr:
                raise ValueError(f"Live Lean mutation survived: {name}")
            rejected.append(name)
    return {"version": "4.36.0", "imports": ["Init"], "proved": proofs,
            "axioms": sorted(axioms), "live_mutations_rejected": rejected,
            "verified": len(rejected) >= 6}
