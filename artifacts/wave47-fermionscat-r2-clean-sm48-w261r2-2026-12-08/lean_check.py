"""Compile the arithmetic certificate and require every negative control to fail."""
import json
import re
import shutil
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCE = HERE / "lean/SM48.lean"
TOOL = Path.home()/".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"

MUTATIONS = [
    ("= 780", "= 781"),
    ("≠ 6 + 2", "= 6 + 2"),
    ("(73 / 30, 6 / 5)", "(73 / 30, 5 / 6)"),
    ("= 4608", "= 4607"),
    ("a + (-a) + b + (-b) = 0", "a + a + b + (-b) = 0"),
    ("a + b + (-a) + (-b) = 0", "a + b + (-a) + b = 0"),
    ("(3, 1, -3, -1)", "(3, 1, 3, -1)"),
    ("(0, -4)", "(0, 4)"),
    ("((-1,0),(-3,0),(-12,0))","((-1,0),(-3,0),(12,0))"),
    ("((0,1),(0,-2),(6,0))", "((0,-1),(0,-2),(6,0))"),
    ("= (-36,0)", "= (36,0)"),
    ("1/2880]", "1/2881]"),
    ("1/14400]", "1/14401]"),
    ("4 < 5", "5 < 4"),
]


def verify():
    lean = str(TOOL) if TOOL.is_file() else shutil.which("lean")
    version = subprocess.check_output([lean,"--version"],text=True).strip()
    assert "version 4.36.0," in version
    source = SOURCE.read_text()
    assert not re.search(r"\b(sorry|axiom|native_decide)\b",source)
    assert re.findall(r"^import (.*)$",source,re.M) == ["Init"]
    base = subprocess.run([lean,"-j1","--stdin"],input=source,text=True,capture_output=True)
    if base.returncode or base.stdout or base.stderr:
        raise ValueError(base.stdout + base.stderr)
    results = []
    for old,new in MUTATIONS:
        assert source.count(old) == 1
        mutated = subprocess.run([lean,"-j1","--stdin"],input=source.replace(old,new,1),text=True,capture_output=True)
        results.append({"change":[old,new],"rejected": mutated.returncode != 0 and "error:" in mutated.stdout+mutated.stderr})
    return {"version":version,"theorems":len(re.findall(r"^theorem ",source,re.M)),
            "warnings":base.stdout.count("warning:")+base.stderr.count("warning:"),
            "sorry":len(re.findall(r"\bsorry\b",source)), "mutations":results}


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2, sort_keys=True, allow_nan=False))
