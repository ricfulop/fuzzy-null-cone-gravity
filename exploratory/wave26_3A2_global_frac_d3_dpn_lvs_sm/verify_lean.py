"""Replay the Lean certificate and falsifying source mutations."""
from pathlib import Path
import re
from shutil import which
from subprocess import run
from tempfile import TemporaryDirectory


MUTATIONS = (
    ("P7_wrong_row1", "x7 + x9 = 4", "x7 + x9 = 3"),
    ("P7_wrong_row4", "x4 + x7 = 2", "x4 + x7 = 3"),
    ("P8_wrong_row1", "x8 + x9 = 4", "x8 + x9 = 3"),
    ("P8_wrong_row3", "x3 + x8 = 2", "x3 + x8 = 3"),
    ("zero_rank", "if row = 0 ∧ col = 4 then -1 else 0", "0"),
    ("second_jacobian_pivot", "else 0\n\ndef JacobianP8",
     "else if row = 1 ∧ col = 0 then 1 else 0\n\ndef JacobianP8"),
    ("charged_residual_phase", "2 * bulk - 4 * phase", "2 * bulk - 3 * phase"),
    ("unconditional_link4", "geometry && quiver && hessian",
     "(geometry || !geometry) && quiver && hessian"),
)


def lean_command():
    exact = Path.home() / ".elan" / "toolchains" / "leanprover--lean4---v4.36.0" / "bin" / "lean"
    return str(exact) if exact.is_file() else which("lean") or "lean"


def verify_lean(root):
    lean = lean_command()
    version = run(["nice", "-n", "19", lean, "--version"], check=True,
                  capture_output=True, text=True, cwd=root)
    assert "version 4.36.0," in version.stdout
    cert = root / "Obstruction.lean"
    source = cert.read_text()
    assert re.findall(r"^import (.+)$", source, re.M) == ["Init"]
    for forbidden in ("sorry", "Classical.choice", "native_decide"):
        assert forbidden not in source

    def compile_lean(file):
        return run(["nice", "-n", "19", lean, "-j", "1", file.name],
                   capture_output=True, text=True, cwd=file.parent)

    clean = compile_lean(cert)
    assert clean.returncode == 0 and not (clean.stdout + clean.stderr), clean.stdout + clean.stderr
    killed = []
    with TemporaryDirectory(dir=root) as temp:
        mutant = Path(temp) / "Obstruction.lean"
        for label, before, after in MUTATIONS:
            assert before in source
            mutant.write_text(source.replace(before, after, 1))
            result = compile_lean(mutant)
            assert result.returncode != 0 and "error:" in result.stdout + result.stderr, label
            killed.append(label)
    return {"version": "4.36.0", "theorems": len(re.findall(r"^theorem ", source, re.M)),
            "imports": ["Init"], "warnings": 0, "mutations_rejected": killed}
