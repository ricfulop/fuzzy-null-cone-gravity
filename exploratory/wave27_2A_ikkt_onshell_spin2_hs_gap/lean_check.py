"""Run the pinned Lean kernel and require every live mutation to fail."""

import os
from pathlib import Path
import shutil
import subprocess


MUTATIONS = {
    "momentum_sign": ("diagonal 4 3 := by decide", "diagonal 4 (-3) := by decide"),
    "position_sign": ("diagonal 5 (-3) := by decide", "diagonal 5 3 := by decide"),
    "compact_mass": ("compactDouble 0 0 * 3 - 6 = 0", "compactDouble 0 0 * 3 - 4 = 0"),
    "myers_term": ("- 4 * cubicContraction 0 0 * k", "- 3 * cubicContraction 0 0 * k"),
    "wrong_polar_radius": ("polarCompact 1 = 0 := by decide", "polarCompact 2 = 0 := by decide"),
    "save_claim": ("grade true false false = .save", "grade true false false = .hold"),
    "retire_claim": ("grade false true false = .retire", "grade false true false = .save"),
    "hold_claim": ("grade false false false = .hold", "grade false false false = .retire"),
    "proxy_claim": ("grade false true true = .hold", "grade false true true = .retire"),
}


def verify_lean(base):
    lean = os.environ.get("LEAN") or shutil.which("lean") or str(Path.home() / ".elan/bin/lean")
    version = subprocess.check_output([lean, "--version"], text=True)
    assert version.startswith("Lean (version 4.36.0,"), version
    source = (base / "Certificate.lean").read_text()
    assert [line for line in source.splitlines() if line.startswith("import ")] == ["import Init"]
    for forbidden in ("sorry", "Classical.choice", "native_decide", "axiom "):
        assert forbidden not in source

    def compile_source(contents):
        return subprocess.run(
            [lean, "-j", "1", "--stdin"], input=contents, cwd=base,
            text=True, capture_output=True, check=False,
        )

    compiled = compile_source(source)
    assert compiled.returncode == 0 and not (compiled.stdout + compiled.stderr).strip(), compiled
    for name, (before, after) in MUTATIONS.items():
        assert source.count(before) == 1, name
        mutated = compile_source(source.replace(before, after))
        log = mutated.stdout + mutated.stderr
        assert mutated.returncode == 1 and "error:" in log and "decide" in log, (name, log)
    return {
        "lean_version": "4.36.0",
        "imports_beyond_Init": 0,
        "warnings": 0,
        "sorry": 0,
        "Classical.choice": 0,
        "native_decide": 0,
        "theorems": sum(line.startswith("theorem ") for line in source.splitlines()),
        "live_mutations_rejected": list(MUTATIONS),
    }
