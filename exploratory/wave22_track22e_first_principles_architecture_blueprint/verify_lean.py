"""Compile the live values and plant three single-literal errors over stdin."""
import json
import os
import re
import subprocess
from pathlib import Path

FOLDER = Path(__file__).resolve().parent
LEAN = Path.home()/".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
CHANGES = [
    ("split_wino", "-19 + 8 + 4", "-19 + 7 + 4"),
    ("flipped_level", "120 + 5", "121 + 5"),
    ("dp5_capacity", "(20 + 68", "(20 + 67"),
]


def check():
    source = (FOLDER/"Certificates.lean").read_text()
    env = dict(os.environ, ELAN_OFFLINE="1")

    def compile_text(code):
        process = subprocess.run([str(LEAN), "-j", "1", "--stdin"], text=True,
                                 input=code, capture_output=True, env=env, check=False)
        return process.returncode, process.stdout+process.stderr

    code, output = compile_text(source)
    assert code == 0, output
    assert "warning:" not in output and not re.search(r"\bsorry\b|native_decide", source)
    axiom_lists = []
    for line in output.splitlines():
        if "depends on axioms" in line:
            axiom_lists.extend(line.split("[",1)[1].split("]",1)[0].split(", "))
    assert set(axiom_lists) <= {"propext","Classical.choice","Quot.sound"}
    assert len(output.splitlines()) == 7, output
    mutations = {}
    for name, old, new in CHANGES:
        assert source.count(old) == 1
        status, diagnostic = compile_text(source.replace(old,new))
        assert status != 0 and "error:" in diagnostic and "decide" in diagnostic, diagnostic
        mutations[name] = status
    return {"version":"4.36.0", "theorems":7, "warnings":0, "sorry":0,
            "axioms":sorted(set(axiom_lists)), "live_mutations":mutations,
            "transcript":output.splitlines()}


if __name__ == "__main__":
    (FOLDER/"lean_status.json").write_text(json.dumps(check(),indent=2,allow_nan=False)+"\n")
