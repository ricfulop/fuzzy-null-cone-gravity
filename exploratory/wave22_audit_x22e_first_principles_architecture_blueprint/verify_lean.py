"""Compile Audit.lean (Lean 4.36.0, pure Init) and pipe five single-literal mutations through stdin."""
import json
import os
import re
import subprocess
from pathlib import Path

FOLDER = Path(__file__).resolve().parent
LEAN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}
MUTATIONS = [
    ("top6_score", "= [17, 17, 16, 13, 12, 12]", "= [17, 18, 16, 13, 12, 12]"),
    ("dp5_capacity", "= [8, 40, 40, 8]", "= [8, 41, 40, 8]"),
    ("modal_total", "= 51176", "= 51177"),
    ("bhop_bracket", "3780000000 < 6446^2 * 91", "3780000000 < 6445^2 * 91"),
    ("orbifold_score", "score 0 1 0 1 0 0 true 2 2 1 0 = 18", "score 0 1 0 1 0 0 true 2 2 1 0 = 19"),
]


def compile_text(code):
    env = dict(os.environ, ELAN_OFFLINE="1")
    proc = subprocess.run([str(LEAN), "--stdin"], input=code, text=True, capture_output=True, env=env, check=False)
    return proc.returncode, proc.stdout + proc.stderr


def check():
    source = (FOLDER / "Audit.lean").read_text()
    code, out = compile_text(source)
    assert code == 0, out
    assert "warning" not in out.lower() and "error" not in out.lower(), out
    assert not re.search(r"\bsorry\b|native_decide", source)
    theorems = re.findall(r"^theorem (\w+)", source, flags=re.M)
    axioms = set()
    lines = [ln for ln in out.splitlines() if ln.strip()]
    for line in lines:
        if "depends on axioms" in line:
            axioms |= set(line.split("[", 1)[1].split("]", 1)[0].split(", "))
        else:
            assert "does not depend on any axioms" in line, line
    assert len(lines) == len(theorems)
    assert axioms <= ALLOWED
    live = {}
    for name, old, new in MUTATIONS:
        assert source.count(old) == 1, name
        status, diag = compile_text(source.replace(old, new))
        assert status != 0 and "error" in diag, (name, diag)
        live[name] = status
    return {"lean_version": "4.36.0", "file": "Audit.lean", "theorems": len(theorems),
            "theorem_names": theorems, "warnings": 0, "sorry": 0, "native_decide": 0,
            "axioms": sorted(axioms), "live_mutations": live, "mutations_total": len(MUTATIONS)}


if __name__ == "__main__":
    (FOLDER / "lean_status.json").write_text(json.dumps(check(), indent=2, sort_keys=True, allow_nan=False) + "\n")
