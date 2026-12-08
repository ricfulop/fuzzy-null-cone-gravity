"""Run Lean 4.36.0 and reject mutations at the intended declarations."""

import os
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

CERT = Path(__file__).with_name("Wave34C.lean")
MUTATIONS = [
    ("cancelLift", "[1, 1, -1, -1]", "[1, 1, -1, 0]"),
    ("cancelSpinC", "[-3, -3, 3, 3]", "[-3, -3, 3, 1]"),
    ("weakTrace", "[-1, 0, 1, 0]", "[-1, 0, 0, 0]"),
    ("gramRow", "[3, 1, 0, 0, 0, 0, 0, 1]", "[2, 1, 0, 0, 0, 0, 0, 1]"),
    ("gaussMove", "wilsonShift : Int := -1", "wilsonShift : Int := 0"),
    ("everyQuotient", "[6, -6, 0, 0, 6, 0]", "[6, -5, 0, 0, 6, 0]"),
    ("quarticCharges", "[1, 1, -4, 2]", "[1, 1, -4, 1]"),
    ("lensNegativeControl", "families : Int := 3", "families : Int := 2"),
    ("compositeZero", "probeSign : Int := -1", "probeSign : Int := 1"),
]


def lean_audit():
    toolchain = Path.home()/".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
    lean = os.environ.get("LEAN_BIN") or (str(toolchain) if toolchain.exists() else shutil.which("lean"))
    if not lean or "version 4.36.0," not in subprocess.check_output([lean, "--version"], text=True):
        raise RuntimeError("Lean 4.36.0 is required")
    clean = subprocess.run([lean, str(CERT)], capture_output=True, text=True, check=True)
    test_names = [name for name, *_ in MUTATIONS]
    if any(f"'{name}' does not depend on any axioms" not in clean.stdout for name in test_names):
        raise AssertionError(clean.stdout)
    source = CERT.read_text()
    if [line for line in source.splitlines() if line.startswith("import ")] != ["import Init"]:
        raise AssertionError("Expected pure Init")
    with TemporaryDirectory() as tmp:
        variant = Path(tmp)/"Mutation.lean"
        for name, old, new in MUTATIONS:
            if source.count(old) != 1:
                raise AssertionError(f"Unbound mutation {name}")
            variant.write_text(source.replace(old, new))
            changed = subprocess.run([lean, str(variant)], capture_output=True, text=True)
            declaration_error = f"'{name}' depends on axioms: [sorryAx]"
            if (changed.returncode != 1 or "error:" not in changed.stdout
                    or declaration_error not in changed.stdout):
                raise AssertionError(f"Mutation escaped or failed for another reason: {name}\n{changed.stdout}")
    return dict(version="4.36.0", imports=["Init"], axiom_free=test_names,
                live_mutations_rejected=test_names,
                scope="Finite integer identities. The bordism argument and matrix inertia are separate.")
