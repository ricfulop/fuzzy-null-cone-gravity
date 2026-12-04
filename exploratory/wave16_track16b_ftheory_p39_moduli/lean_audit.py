"""Compile the exact checks and require four source mutations to fail live."""

import hashlib
import re
import subprocess
import tempfile
from pathlib import Path

from geometry import ROOT, write_json

LEAN=Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
MUTATIONS=[
    ("stretch vector", "def stretch : List Int := [1, 1, 3, 1, 3, 3, 4, 6]",
     "def stretch : List Int := [2, 1, 3, 1, 3, 3, 4, 6]", "stretch_walls"),
    ("intersection cube", "volumeMatrix.map (dot K)) = 18",
     "volumeMatrix.map (dot K)) = 19", "anticanonical_cube"),
    ("D3 residual", "(93 : Int) - 5 = 4 * 22", "(93 : Int) - 5 = 4 * 21", "tadpole"),
    ("quark charge", "def Q : List Int := [1, 1, 1, 1]",
     "def Q : List Int := [2, 1, 1, 1]", "centers"),
]


def compile_file(file):
    return subprocess.run([LEAN,"-DwarningAsError=true",file.name],cwd=file.parent,
                          capture_output=True,text=True,check=False)


def main():
    file=ROOT/"Bookkeeping.lean"
    source=file.read_text()
    version=subprocess.check_output([LEAN,"--version"],text=True).strip()
    assert "version 4.36.0" in version
    assert not re.search(r"\b(?:sorry|native_decide)\b",source)
    original=compile_file(file)
    assert original.returncode==0,original.stdout+original.stderr
    transcript=original.stdout+original.stderr
    assert "warning:" not in transcript
    statements=re.findall(r"^theorem (\w+)",source,re.M)
    details={}
    for statement in statements:
        line=next(line for line in transcript.splitlines() if line.startswith(f"'{statement}'"))
        axioms=re.search(r"\[(.*?)\]",line)
        details[statement]=axioms[1].split(", ") if axioms else []
    assert set().union(*map(set,details.values()))<={"propext","Classical.choice","Quot.sound"}
    mutations=[]
    with tempfile.TemporaryDirectory(prefix="p39-lean-mutations-") as workspace:
        for label,before,after,theorem in MUTATIONS:
            assert source.count(before)==1
            mutant=Path(workspace)/"Bookkeeping.lean"
            mutant.write_text(source.replace(before,after))
            result=compile_file(mutant)
            output=result.stdout+result.stderr
            first_error=next(line for line in output.splitlines() if "error:" in line)
            expected_line=next(i for i,line in enumerate(mutant.read_text().splitlines(),1)
                               if line.startswith(f"theorem {theorem} "))
            error_line=int(first_error.split(":")[1])
            assert result.returncode==1 and expected_line<=error_line<=expected_line+4
            assert ("decide" in first_error or "false" in first_error),first_error
            mutations.append({"mutation":label,"exit_code":result.returncode,
                              "first_affected_theorem":theorem,"first_error":first_error})
    write_json("lean_verification.json",{"version":version,"statement_count":len(statements),
                                        "axioms_by_statement":details,"warnings":0,"sorry":0,
                                        "source_sha256":hashlib.sha256(file.read_bytes()).hexdigest(),
                                        "mutations":mutations})


if __name__=="__main__":
    main()
