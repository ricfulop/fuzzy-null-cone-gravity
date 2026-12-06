"""Run core arithmetic proofs and three text mutations under the pinned Lean."""
import json
from pathlib import Path
import re
import subprocess
import tempfile

ROOT=Path(__file__).resolve().parent
LEAN=Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")


def main():
    src=ROOT/"Exact.lean"
    text=src.read_text()
    first=subprocess.run([LEAN,src.name],cwd=ROOT,capture_output=True,text=True,check=True)
    print(first.stdout,end="")
    assert not first.stderr and "warning:" not in first.stdout
    assert not re.search(r"\b(sorry|native_decide)\b",text)
    axioms=set()
    for record in re.findall(r"depends on axioms: \[(.*?)\]",first.stdout):
        axioms.update(record.split(", "))
    assert axioms <= {"propext","Classical.choice","Quot.sound"}
    mutations=[("minor","= 256 := by decide","= 257 := by decide"),
               ("curvature","640 * 3 := by decide","640 * 4 := by decide"),
               ("FW","[0,0,24,-24] := by decide","[0,0,24,-23] := by decide")]
    for label,old,new in mutations:
        assert text.count(old)==1
        with tempfile.TemporaryDirectory(dir=ROOT) as directory:
            file=Path(directory)/"Mutation.lean"
            file.write_text(text.replace(old,new))
            result=subprocess.run([LEAN,str(file)],cwd=ROOT,capture_output=True,text=True)
            assert result.returncode==1 and "error:" in result.stdout
            print(f"{label}: rejected")
    result={"theorems":len(re.findall(r"^theorem ",text,re.M)),"warnings":0,
            "sorry":0,"axioms":sorted(axioms),"live_mutations":len(mutations)}
    (ROOT/"lean_status.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
