"""Compile the certificate and require three valid Lean inputs to fail after a mutation."""
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
LEAN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
MUTATIONS = ("pair_threshold_above_1100", "enlarged_control_passes", "row14_stretch_pass")


def verify():
    source = (HERE / "Threshold.lean").read_text()
    base = subprocess.run([LEAN, HERE / "Threshold.lean"], capture_output=True, text=True, timeout=120)
    assert base.returncode == 0, base.stdout + base.stderr
    assert not base.stderr and "warning:" not in base.stdout
    theorems = source.count("\ntheorem ")
    assert base.stdout.count("does not depend on any axioms") == theorems
    mutants = []
    for name in MUTATIONS:
        pattern = rf"(theorem {name} : \(\d+ : Nat\)) < (\d+ := by decide)"
        mutated, count = re.subn(pattern, r"\1 > \2", source)
        assert count == 1, name
        with tempfile.TemporaryDirectory(dir=HERE) as tmp:
            path = Path(tmp) / "Mutation.lean"
            path.write_text(mutated)
            result = subprocess.run([LEAN, path], capture_output=True, text=True, timeout=120)
            log = result.stdout + result.stderr
            assert result.returncode != 0 and "is false" in log, log
        mutants.append({"theorem": name, "mutation": "reverse strict comparison", "returncode": result.returncode})
    version = subprocess.check_output([LEAN, "--version"], text=True).strip()
    return {"version": version, "theorems": theorems, "warnings": 0, "sorry": 0,
            "axioms": [], "mutations": mutants}


if __name__ == "__main__":
    os.environ["ELAN_OFFLINE"] = "1"
    result = verify()
    (HERE / "lean_verification.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(json.dumps(result, allow_nan=False))
