"""Run the pure-Init arithmetic proof and compile three live adversarial edits."""
import os
from pathlib import Path
import re
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parent
LEAN = Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
ALLOWED = {"propext","Classical.choice","Quot.sound"}
MUTATIONS = [
    ("six_points_to_five", "def w2Length : Int := 6", "def w2Length : Int := 5"),
    ("replace_literal_triplet", "def printedTriplet : Char3 := (2,2)",
     "def printedTriplet : Char3 := (1,2)"),
    ("even_sneutrino_charge", "def xbN : Int := 3", "def xbN : Int := 2"),
]


def verify():
    source = (ROOT / "Certificates.lean").read_text()
    assert not re.search(r"\b(sorry|native_decide)\b", source)
    env = dict(os.environ, ELAN_OFFLINE="1")

    def invoke(path):
        return subprocess.run([str(LEAN),str(path)], cwd=ROOT, env=env, check=False,
                              text=True,capture_output=True)

    base = invoke(ROOT / "Certificates.lean")
    assert base.returncode == 0, base.stdout+base.stderr
    assert "warning:" not in base.stdout+base.stderr
    version = subprocess.check_output([str(LEAN),"--version"],text=True).strip()
    assert "4.36.0" in version
    groups = re.findall(r"depends on axioms: \[([^\]]*)\]",base.stdout)
    axioms = set()
    for group in groups:
        axioms.update(x.strip() for x in group.split(",") if x.strip())
    assert axioms <= ALLOWED
    no_axioms = base.stdout.count("does not depend on any axioms")
    assert len(groups)+no_axioms == source.count("#print axioms") == 9
    records = []
    with tempfile.TemporaryDirectory(dir=ROOT,prefix="lean-mutations-") as work:
        for name,old,new in MUTATIONS:
            assert source.count(old) == 1
            path = Path(work) / f"{name}.lean"
            path.write_text(source.replace(old,new))
            run = invoke(path)
            assert run.returncode != 0 and "error:" in run.stdout+run.stderr
            records.append({"mutation":name,"exit_code":run.returncode})
    return {"version":version,"theorems":9,"warnings":0,"sorry":0,
            "axioms":sorted(axioms),"mutations":records}


if __name__ == "__main__":
    import json
    print(json.dumps(verify(),indent=2,allow_nan=False))
