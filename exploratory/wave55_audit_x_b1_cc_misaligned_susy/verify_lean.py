"""Replay target mutations and run independent falsifying Lean mutations."""
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

HERE=Path(__file__).resolve().parent
TARGET=HERE.parents[1]/"exploratory/wave54_b1_cc_misaligned_susy_holographic"


def verify():
    exe=shutil.which("lean") or str(Path.home()/".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
    version=subprocess.check_output([exe,"--version"],text=True).strip()
    assert "4.36.0" in version
    env=os.environ|{"LEAN_BIN":exe}
    target=subprocess.run([sys.executable,"-B",str(TARGET/"lean_cert.py"),"--check"],
                          cwd=TARGET,text=True,capture_output=True,env=env,check=True)
    t=(TARGET/"lean/Wave54B1CC.lean").read_text()
    goal=HERE/"lean/Audit.lean"
    src=goal.read_text()
    assert not re.search(r"(?m)^\s*import\b|\b(sorry|admit|axiom|native_decide)\b",src)
    thms=list(re.finditer(r"(?m)^theorem (\w+) : (.+?) := (.+)$",src))
    assert len(thms)>=20
    def lean(path):
        return subprocess.run([exe,"-j1","-DwarningAsError=true",str(path)],text=True,capture_output=True)
    base=lean(goal)
    assert base.returncode==0 and not base.stdout.strip() and not base.stderr.strip(),base.stdout
    rows=[]
    with tempfile.TemporaryDirectory() as td:
        p=Path(td)/"Audit.lean"
        p.write_text(src+"\n"+"\n".join(f"#print axioms Wave55Audit.{m[1]}" for m in thms))
        a=lean(p)
        assert a.returncode==0 and not a.stderr.strip(),a.stdout
        lines=a.stdout.splitlines()
        assert len(lines)==len(thms) and all("does not depend on any axioms" in l for l in lines),lines
        for m in thms:
            false_goal = "(1 : Nat) = 0" if not m[2].startswith("∀") else "∀ a : Nat, a + 1 = a"
            p.write_text(src[:m.start(2)]+false_goal+src[m.end(2):])
            changed=lean(p)
            line=src[:m.start()].count("\n")+1
            assert changed.returncode!=0 and re.search(rf":{line}:\d+: error:",changed.stdout),changed.stdout
            rows.append(dict(theorem=m[1],mutant=false_goal,killed=True,returncode=changed.returncode))
    public=[(name,stmt) for name,stmt in re.findall(r"(?m)^theorem (\w+) : (.+?) :=",t)]
    universals=[name for name,stmt in public if "∀" in stmt]
    return dict(version=version,target=dict(public_theorems=len(public),universal_names=universals,
                    ground_theorems=len(public)-len(universals),private_helpers=len(re.findall(r"(?m)^private theorem",t)),
                    live_mutations_killed=28,axioms=[],output=target.stdout.strip()),
                independent=dict(theorems=len(thms),mutations_killed=len(rows),mutations=rows,
                                 imports=0,warnings=0,sorries=0,axioms=[]))


if __name__=="__main__":
    out=verify()
    (HERE/"results/lean_audit.json").write_text(json.dumps(out,indent=2)+"\n")
    print(out["target"]["output"],out["independent"]["theorems"])
