"""Check the pinned Lean version, theorem axioms and live mutations."""

import argparse
import os
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

from common import HERE, dump

DEFAULT_LEAN = Path.home()/".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
SOURCE = HERE/"Wave15Track15E.lean"
AXIOMS = {"propext","Classical.choice","Quot.sound"}
MUTATIONS = {
    "quartic coefficient":("2*(a+b+c)^2 - 6*", "2*(a+b+c)^2 - 5*"),
    "Pfaffian sign":("a*f-b*e+c*d","a*f+b*e+c*d"),
    "radial Ward denominator":("81 ≤ 115*s","81 ≤ 80*s"),
    "freezing sign":("0 ≤ gamma*excess","gamma*excess ≤ 0"),
    "NEC sign":("-(3*m+4*r+3*d*wplus) ≤ 0","0 ≤ -(3*m+4*r+3*d*wplus)"),
    "projector cross term":("=x*y := by","=2*x*y := by"),
}


def verify():
    lean = os.environ.get("LEAN_BIN",str(DEFAULT_LEAN))
    environ = dict(os.environ,ELAN_OFFLINE="1")
    version = subprocess.check_output([lean,"--version"],env=environ,text=True).strip()
    if "4.36.0" not in version:
        raise ValueError(version)
    raw = SOURCE.read_text()
    blocked = re.findall(r"\b(sorry|admit|native_decide)\b",raw)
    if blocked or raw.splitlines()[0]!="import Init":
        raise ValueError("Lean proof hygiene failed")
    normal = subprocess.run([lean,str(SOURCE)],env=environ,check=True,capture_output=True,text=True)
    lines = normal.stdout.splitlines()
    theorem_axioms = {}
    for line in lines:
        expr = re.fullmatch(r"'([^']+)' (?:depends on axioms: \[(.*)\]|does not depend on any axioms)",line)
        if not expr:
            raise ValueError(line)
        theorem_axioms[expr[1]] = [] if expr[2] is None else expr[2].split(", ")
    if len(theorem_axioms)!=len(re.findall(r"^theorem ",raw,re.M)) or normal.stderr:
        raise ValueError("Lean proof output is incomplete")
    if not set().union(*map(set,theorem_axioms.values()))<=AXIOMS:
        raise ValueError("Unexpected Lean axioms")
    controls = []
    with TemporaryDirectory() as folder:
        for i,(label,(before,after)) in enumerate(MUTATIONS.items()):
            if raw.count(before)!=1:
                raise ValueError(f"Mutation is ambiguous: {label}")
            path = Path(folder)/f"Mutation{i}.lean"
            path.write_text(raw.replace(before,after))
            mutant = subprocess.run([lean,str(path)],env=environ,capture_output=True,text=True)
            failed = mutant.returncode!=0 and "error:" in mutant.stdout
            if not failed:
                raise AssertionError(f"Lean accepted mutation {label}")
            controls.append({"label":label,"rejected":True})
    return {"lean_version":version,"theorems":len(theorem_axioms),"warnings":0,
            "sorry":0,"native_decide":0,"axioms":sorted(AXIOMS),
            "theorem_axioms":theorem_axioms,"mutations":controls}


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,default=HERE)
    dump(parser.parse_args().out/"lean_verification.json",verify())
