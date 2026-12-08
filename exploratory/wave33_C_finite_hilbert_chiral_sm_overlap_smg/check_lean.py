"""Recheck the pure Init arithmetic lemmas and falsify changed premises."""

import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile


def verify():
    source = Path(__file__).with_name("FiniteControls.lean")
    compiler = os.environ.get("LEAN_BIN") or shutil.which("lean")
    if compiler is None:
        compiler = str(Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
    ver = subprocess.check_output([compiler, "--version"], text=True).strip()
    assert re.search(r"\bversion 4\.36\.0,", ver), ver
    original = source.read_text()
    assert re.findall(r"^import (.*)$", original, re.M) == ["Init"]
    assert not re.search(r"\b(sorry|admit|unsafe|axiom|native_decide)\b", original)
    names = re.findall(r"^theorem (\w+)\s*", original, re.M)
    mutations = {
        "negative_witness": ("[1, 1, 0, 0, 0, 0, 0, 1]", "[3, 1, 0, 0, 0, 0, 0, 1]"),
        "gram_witness": ("[3, 1, 0, 0, 0, 0, 0, 1]", "[1, 1, 0, 0, 0, 0, 0, 1]"),
        "hypercharge_assignment": ("[1, -4, 2, -3, 6]", "[1, -4, 2, -3, 5]"),
        "generation_multiplicity": ("generations : Nat := 3", "generations : Nat := 2"),
        "selection_rule": ("leftLX : Int := -3", "leftLX : Int := -2"),
        "null_vector": ("[1, -2, 1, 2]", "[1, -2, 1, 1]"),
        "curvature": ("r0213 : Int := 1", "r0213 : Int := 2"),
        "block_coupling": ("blockCoupling : Int := 1", "blockCoupling : Int := 0"),
    }
    with tempfile.TemporaryDirectory(prefix="w33c-lean-") as temp:
        file = Path(temp) / "Check.lean"
        audit = "".join(f"\n#print axioms FiniteControls.{name}" for name in names)
        file.write_text(original + audit)
        run = subprocess.run([compiler, str(file)], capture_output=True, text=True, check=True)
        output = run.stdout + run.stderr
        assert "warning:" not in output
        assert output.count("does not depend on any axioms") == len(names), output
        for old, new in mutations.values():
            assert original.count(old) == 1
            file.write_text(original.replace(old, new))
            fail = subprocess.run([compiler, str(file)], capture_output=True, text=True)
            assert fail.returncode == 1, fail
            assert "decide" in fail.stdout + fail.stderr and "false" in fail.stdout + fail.stderr, fail
    return {"version_required": "4.36.0", "imports": ["Init"], "axiom_free_theorems": names,
            "mutations_rejected": list(mutations), "scope": "Bounded arithmetic fixtures only."}
