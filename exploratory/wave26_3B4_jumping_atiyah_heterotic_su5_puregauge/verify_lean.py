"""Generate matrix literals and kernel-check the arithmetic and obstruction."""
import os
from pathlib import Path
import re
import shutil
import subprocess

from audit import jumping_matrices, published_parity_matrices

ROOT = Path(__file__).resolve().parent


def lean_matrix(matrix):
    return repr(matrix.tolist())


def render_certificate():
    base, derivative, blocks, _ = jumping_matrices()
    even, odd = published_parity_matrices()
    data = [
        "def koszul : List (List Int) := " + lean_matrix(base),
        "def augmented : List (List Int) := " + lean_matrix(base.row_join(derivative)),
        "def reverseBlocks : List (List (List Int)) := ["
        + ", ".join(lean_matrix(block) for _, block in blocks) + "]",
        "def bdEven : List (List Int) := " + lean_matrix(even),
        "def bdOdd : List (List Int) := " + lean_matrix(odd),
    ]
    marker = "-- BEGIN MATRIX DATA\n"
    skeleton = (ROOT / "CertificateBody.lean.in").read_text()
    return skeleton.replace(marker, marker + "\n".join(data) + "\n")


MUTATIONS = [
    ("elimination 31 koszul = 27", "elimination 31 koszul = 26"),
    ("elimination 43 augmented = 28", "elimination 43 augmented = 27"),
    ("= [3, 3, 3] := by decide", "= [3, 2, 3] := by decide"),
    ("actual = 1 := by", "actual = 2 := by"),
    ("(zeroSub : sub = 0)", "(zeroSub : sub = -1)"),
    ("(9 : Int) + 3 + 0 = 12", "(9 : Int) + 3 + 0 = 13"),
    ("charged ≠ 0 := by omega", "charged ≠ 2 := by omega"),
    ("(3 : Nat)*30 = 90", "(3 : Nat)*30 = 89"),
    ("elimination 8 bdOdd = 7", "elimination 8 bdOdd = 8"),
    ("    product = 2 := by", "    product = 1 := by"),
    ("4 ≤ terms := by omega", "5 ≤ terms := by omega"),
    ("1 ≤ 3 - phaseRank := by omega", "2 ≤ 3 - phaseRank := by omega"),
]


def verify():
    lean = (os.environ.get("LEAN_BIN") or shutil.which("lean")
            or str(Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"))
    cmd = ["nice", "-n", "19", lean]
    version = subprocess.check_output([*cmd, "--version"], text=True, timeout=20)
    assert "version 4.36.0," in version, version
    source = (ROOT / "Certificate.lean").read_text()
    assert source == render_certificate()
    assert re.findall(r"^import (.+)$", source, re.M) == ["Init"]
    assert not re.search(r"\b(sorry|axiom|Classical\.choice|native_decide)\b", source)

    def check(code):
        return subprocess.run([*cmd, "-j", "1", "--stdin"], input=code,
                              capture_output=True, text=True, timeout=60)

    base = check(source)
    assert not (base.returncode or base.stdout or base.stderr), base.stdout + base.stderr
    for original, mutated in MUTATIONS:
        assert source.count(original) == 1
        result = check(source.replace(original, mutated))
        diagnostic = result.stdout + result.stderr
        assert result.returncode and re.search(
            r"is false|unsolved goals|omega could not prove|could not prove the goal", diagnostic
        ), diagnostic
    return {"version": "4.36.0", "theorems": len(re.findall(r"^theorem ", source, re.M)),
            "warnings": 0, "imports_beyond_init": 0, "mutations_rejected": len(MUTATIONS)}


if __name__ == "__main__":
    print(verify())
