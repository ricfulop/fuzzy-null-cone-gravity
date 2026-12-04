"""Pure-Init arithmetic check, with live negative controls."""
import re
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
LEAN=Path.home()/".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
ALLOWED={"propext","Classical.choice","Quot.sound"}


def replay():
    src=HERE/"Arithmetic.lean"
    code=src.read_text()
    version=subprocess.check_output([LEAN,"--version"],text=True)
    assert "version 4.36.0" in version
    assert not re.search(r"\bsorry\b|\bnative_decide\b",code)
    run=subprocess.run([LEAN,src],capture_output=True,text=True,check=True)
    output=run.stdout+run.stderr
    assert "warning:" not in output
    axioms=set()
    for group in re.findall(r"depends on axioms: \[(.*?)\]",output):
        axioms.update(group.split(", "))
    assert axioms<=ALLOWED
    mutations={}
    for name,before,after in [
        ("graph_residue","= 1050333 ∧","= 1050332 ∧"),
        ("family_minimum","578736 ≤ n := by","578737 ≤ n := by"),
        ("tadpole","= 3847027 ∧","= 3847028 ∧"),
    ]:
        assert code.count(before)==1
        with TemporaryDirectory(dir=HERE) as d:
            path=Path(d)/"Mutation.lean"
            path.write_text(code.replace(before,after))
            mut=subprocess.run([LEAN,path],capture_output=True,text=True)
        assert mut.returncode!=0 and ("decide" in mut.stdout+mut.stderr or
                                     "omega" in mut.stdout+mut.stderr)
        mutations[name]="rejected"
    return {"theorems":re.findall(r"^theorem (\w+)",code,re.M),"warnings":0,
            "sorry":0,"axioms":sorted(axioms),"mutations":mutations}


if __name__=="__main__":
    from geometry import dump
    dump("lean_result.json",replay())
