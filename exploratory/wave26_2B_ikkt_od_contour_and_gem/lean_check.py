"""Lean proof and live failing mutations for verdict and counting identities."""
import json
import os
from pathlib import Path
import shutil
import subprocess


def verify():
    source = Path(__file__).with_name("Certificate.lean").read_text()
    lean = os.environ.get("LEAN_BIN") or shutil.which("lean") or str(
        Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
    version = subprocess.check_output([lean, "--version"], text=True).strip()
    assert "version 4.36.0," in version
    assert [line for line in source.splitlines() if line.startswith("import ")] == ["import Init"]
    assert not any(term in source for term in ("sorry", "Classical.choice", "native_decide"))
    base = subprocess.run([lean, "--stdin"], input=source, text=True, capture_output=True)
    if base.returncode or base.stdout or base.stderr:
        raise RuntimeError(base.stdout + base.stderr)
    edits = [
        ("false true true true true true = 0", "false true true true true true = 1"),
        ("true false false true true true = 1", "true false false true true true = 2"),
        ("true true false true true true = 2", "true true false true true true = 3"),
        ("true false true true true true = 3", "true false true true true true = 4"),
        ("true true true true true false = 4", "true true true true true false = 5"),
        ("true true true true true true = 5", "true true true true true true = 4"),
        ("(144, 270, 432)", "(144, 271, 432)"),
        ("planarFaces 0 6 = 5", "planarFaces 0 6 = 6"),
    ]
    caught = 0
    for old, new in edits:
        assert source.count(old) == 1
        result = subprocess.run([lean, "--stdin"], input=source.replace(old, new),
                                text=True, capture_output=True)
        assert result.returncode == 1 and "error:" in result.stdout
        caught += 1
    return dict(version=version, theorems=source.count("\ntheorem "),
                warnings=0, mutations=caught, imports=["Init"])


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
