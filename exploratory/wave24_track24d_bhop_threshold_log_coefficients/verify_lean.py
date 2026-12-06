"""Compile the pure Init arithmetic and check three live mutations."""
import json
from pathlib import Path
import re
from subprocess import run
from tempfile import TemporaryDirectory

FILE = Path(__file__).with_name("Certificates.lean")
LEAN = Path.home()/".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"


def compile_lean(path):
    return run([LEAN,path], cwd=path.parent, capture_output=True, text=True, timeout=65)


def main():
    source = FILE.read_text()
    result = compile_lean(FILE)
    assert result.returncode == 0, result.stdout + result.stderr
    assert "warning:" not in result.stdout+result.stderr
    assert not re.search(r"\b(sorry|native_decide)\b",source)
    axioms = set()
    for line in result.stdout.splitlines():
        match = re.search(r"depends on axioms: \[(.*)\]",line)
        if match:
            axioms.update(match[1].split(", "))
    assert axioms <= {"propext","Classical.choice","Quot.sound"}
    mutations = {
        "phase":("def colour : Phase := (2,2)","def colour : Phase := (1,2)"),
        "scalar_fixed_trace":("def surfaceTrace : Rat := 3/9","def surfaceTrace : Rat := 4/9"),
        "tetra_bound":("xy ≥ 107431/18000","xy ≥ 107432/18000"),
    }
    checks = {}
    with TemporaryDirectory(dir=FILE.parent) as scratch:
        file = Path(scratch)/FILE.name
        for label,(old,new) in mutations.items():
            assert source.count(old) == 1
            file.write_text(source.replace(old,new))
            replay = compile_lean(file)
            assert replay.returncode == 1 and "error:" in replay.stdout+replay.stderr, label
            checks[label] = "compilation failed as expected"
    summary = {"theorems":len(re.findall(r"^theorem ",source,re.M)),
               "warnings":0,"sorry":0,"axioms":sorted(axioms),"mutations":checks}
    FILE.with_name("lean_results.json").write_text(json.dumps(summary,allow_nan=False,indent=2)+"\n")


if __name__ == "__main__":
    main()
