"""Compile pure Init Lean checks and require the deliberate mutants to fail."""
from pathlib import Path
import re
import subprocess
import tempfile

from meter import ROOT, wait_load
from row_model import dumps, write_json

LEAN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
SOURCE = ROOT / "lean/Pilot24M.lean"
MUTATIONS = {
    "crossed_residue": ("(-40 : Int) + 40 = 0", "(-40 : Int) + 41 = 0"),
    "conversion_shape": ("xs.length == 4 && ys.length == 4", "xs.length == 4 && ys.length == 3"),
    "first_failed_gate": ("if !n2 then 2", "if !n2 then 3"),
}


def invoke(*args):
    wait_load()
    return subprocess.run([str(LEAN), *map(str, args)], cwd=ROOT, text=True, capture_output=True)


def check():
    version = invoke("--version")
    assert version.returncode == 0 and "version 4.36.0" in version.stdout
    text = SOURCE.read_text()
    assert re.search(r"\b(sorry|native_decide)\b", text) is None
    base = invoke(SOURCE)
    assert base.returncode == 0 and "warning:" not in (base.stdout + base.stderr)
    axioms = set()
    for items in re.findall(r"depends on axioms: \[([^\]]+)\]", base.stdout):
        axioms.update(x.strip() for x in items.split(","))
    assert axioms <= {"propext", "Classical.choice", "Quot.sound"}
    mutations = {}
    with tempfile.TemporaryDirectory(dir=ROOT) as scratch:
        for name, (before, after) in MUTATIONS.items():
            assert text.count(before) == 1
            path = Path(scratch) / f"{name}.lean"
            path.write_text(text.replace(before, after))
            result = invoke(path)
            mutations[name] = {"exit": result.returncode,
                               "diagnostic": next(line.split("error: ", 1)[1]
                                                  for line in result.stdout.splitlines() if "error: " in line)}
    return {"theorems": len(re.findall(r"^theorem ", text, re.M)), "warnings": 0, "sorry": 0,
            "axioms": sorted(axioms), "mutations": mutations,
            "version": version.stdout.strip(), "output": base.stdout.splitlines()}


if __name__ == "__main__":
    import sys

    result = check()
    if "--write" in sys.argv:
        write_json("lean/status.json", result)
    else:
        print(dumps(result), end="")
