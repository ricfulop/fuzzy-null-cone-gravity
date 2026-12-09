"""Compile the Pure-Init arithmetic and require every false theorem to fail."""
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
SOURCE = HERE/"lean"/"Wave48.lean"
TOOLCHAIN = Path.home()/".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"

MUTATIONS = {
    "impactGridSize": ("38610", "38611"),
    "windowGridSize": ("22776", "22777"),
    "firstHighRung": ("836341 <", "836341 >"),
    "nextHighRung": ("2 ^ 20 <", "2 ^ 20 >"),
    "pAtTwenty": ("262146", "262145"),
    "pAtTwentyOne": ("524290", "524289"),
    "cellsAt23": ("cells 11 = 144", "cells 11 = 142"),
    "cellsAt24": ("cells 15 = 256", "cells 15 = 258"),
    "cellsAt25": ("cells 22 = 528", "cells 22 = 530"),
    "cellsAt26": ("cells 31 = 1024", "cells 31 = 1022"),
    "signedCycle": ("= -36", "= 36"),
    "rankOneTrace": ("= -16", "= 16"),
    "alphaSpinLanger": ("= 105", "= 104"),
}


def check():
    lean = os.environ.get("W48_LEAN") or (str(TOOLCHAIN) if TOOLCHAIN.is_file() else shutil.which("lean"))
    if not lean:
        raise RuntimeError("Lean 4.36.0 is required")
    version = subprocess.check_output([lean, "--version"], text=True)
    if not version.startswith("Lean (version 4.36.0,"):
        raise ValueError("Expected Lean 4.36.0")
    src = SOURCE.read_text()
    names = re.findall(r"^theorem (\w+)", src, re.M)
    if set(names) != set(MUTATIONS) or re.search(r"\b(import|sorry|admit|native_decide|axiom)\b", src):
        raise ValueError("unexpected Lean source or mutation coverage")
    valid = subprocess.run([lean, "-j1", str(SOURCE)], capture_output=True, text=True, check=False)
    if valid.returncode or valid.stdout or valid.stderr:
        raise ValueError(valid.stdout + valid.stderr)
    killed = []
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)/"Wave48Mutation.lean"
        for name, (old, new) in MUTATIONS.items():
            if src.count(old) != 1:
                raise ValueError("mutation source is ambiguous: "+name)
            path.write_text(src.replace(old, new))
            bad = subprocess.run([lean, "-j1", str(path)], capture_output=True, text=True, check=False)
            if bad.returncode == 0 or "error:" not in bad.stdout+bad.stderr:
                raise ValueError("mutation survived: "+name)
            killed.append(name)
    return dict(version="4.36.0", theorems=names, warnings=0, imports=0, mutations_killed=killed)


if __name__ == "__main__":
    print(json.dumps(check(), sort_keys=True, indent=2))
