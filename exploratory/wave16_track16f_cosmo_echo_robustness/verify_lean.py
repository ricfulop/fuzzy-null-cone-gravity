"""Check exact rank bookkeeping and run three live mutations."""
import re
import subprocess
from tempfile import TemporaryDirectory
from pathlib import Path

from common import HERE, save

LEAN = Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
MUTATIONS = [
    ("k ≤ 203", "k ≤ 204"),
    ("(3 : Nat) * 73 < 11 * 73", "(11 : Nat) * 73 < 3 * 73"),
    ("= restricted - free := by omega", "= free - restricted := by omega"),
]


def run():
    source = (HERE/"Counting.lean").read_text()
    compile_lean = lambda p: subprocess.run([str(LEAN),str(p)],capture_output=True,text=True,check=False)
    result = compile_lean(HERE/"Counting.lean")
    assert result.returncode == 0 and "warning:" not in result.stdout + result.stderr
    assert not re.search(r"\b(sorry|native_decide)\b",source)
    axioms = set()
    for line in result.stdout.splitlines():
        match = re.search(r"depends on axioms: \[(.*?)\]",line)
        if match:
            axioms.update(v.strip() for v in match[1].split(","))
    assert axioms <= {"propext", "Classical.choice", "Quot.sound"}
    mutations = []
    with TemporaryDirectory() as tmp:
        for i, (before, after) in enumerate(MUTATIONS):
            assert source.count(before) == 1
            path = Path(tmp)/f"Mutation{i}.lean"
            path.write_text(source.replace(before,after))
            res = compile_lean(path)
            assert res.returncode != 0 and ("omega" in res.stdout or "decide" in res.stdout)
            mutations.append({"before":before,"after":after,"exit":res.returncode,
                              "diagnostic":res.stdout.replace(str(path),path.name).splitlines()[0]})
    output = {
        "theorems":source.count("\ntheorem "),
        "warnings":0,
        "sorry":0,
        "lean_version":subprocess.check_output([str(LEAN),"--version"],text=True).strip(),
        "axioms":sorted(axioms),
        "print_axioms":result.stdout.splitlines(),
        "mutations":mutations,
    }
    save("lean_results.json",output)


if __name__ == "__main__":
    run()
