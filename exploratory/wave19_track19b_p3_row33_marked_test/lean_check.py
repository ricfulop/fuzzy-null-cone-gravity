"""Replay the arithmetic proof and three live edits."""
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
LEAN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")


def lean_check():
    source = HERE/"MarkedPairing.lean"
    baseline = subprocess.run([LEAN, source], cwd=HERE, capture_output=True, text=True, check=True)
    assert not baseline.stderr and "warning:" not in baseline.stdout.lower()
    axioms = sorted({a.strip() for listing in re.findall(r"depends on axioms: \[([^\]]+)\]", baseline.stdout)
                     for a in listing.split(",")})
    assert set(axioms) <= {"propext","Classical.choice","Quot.sound"}
    variants = {"fibre_flux": ("8 - 6 - 1", "8 - 6 - 2"),
                "chern_pairing": ("2 * (-1)", "2 * (-2)"),
                "target_residue": ("% 4 = 3", "% 4 = 1")}
    results = {}
    content = source.read_text()
    assert "sorry" not in content and "native_decide" not in content
    with TemporaryDirectory(dir=HERE) as folder:
        path = Path(folder)/"Mutant.lean"
        for key,(old,new) in variants.items():
            assert content.count(old) == 1
            path.write_text(content.replace(old,new))
            run = subprocess.run([LEAN,path], cwd=HERE, capture_output=True, text=True)
            assert run.returncode and "error:" in run.stdout+run.stderr
            results[key] = "rejected"
    return {"version":"4.36.0","theorems":4,"warnings":0,"sorry":0,
            "axioms":axioms,"mutations":results}
