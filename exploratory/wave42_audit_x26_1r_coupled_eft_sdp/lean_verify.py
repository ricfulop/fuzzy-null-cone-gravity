"""Compile pure Init, inspect axioms and reject independently chosen arithmetic mutants."""
import json
import os
from pathlib import Path
import re
import shutil
import subprocess

HERE=Path(__file__).resolve().parent


def verify():
    exe=os.environ.get("LEAN_BIN") or shutil.which("lean")
    if not exe:
        exe=Path.home()/".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
    version=subprocess.check_output([exe,"--version"],text=True).strip()
    assert "4.36.0" in version
    source=(HERE/"lean"/"Certificate.lean").read_text()
    body=re.sub(r"--[^\n]*","",source)
    assert not re.search(r"\b(import|sorry|admit|native_decide|axiom|unsafe)\b",body)
    names=re.findall(r"^theorem (\w+)",source,re.M)
    env=os.environ | {"LEAN_NUM_THREADS":"1","ELAN_OFFLINE":"1"}
    def run(contents):
        return subprocess.run([exe,"-j1","--stdin"],input=contents,text=True,capture_output=True,env=env,timeout=120)
    verified=run(source+"\n"+"\n".join(f"#print axioms Wave42.{name}" for name in names)+"\n")
    assert verified.returncode==0 and not verified.stderr and "warning:" not in verified.stdout
    assert verified.stdout.count("does not depend on any axioms")==len(names)
    mutations={
        "moment_input": ("q 221 1980","q 221 1981"),
        "residue": ("q 1759 660","q 1759 661"),
        "pure_weight": ("net gPure (q 2753","net gPure (q 2752"),
        "rn_offset": ("q (-4807460459)","q (-4807460460)"),
        "seam_limit": ("(q 60 403)) (q 21 1)","(q 60 403)) (q 20 1)"),
        "arithmetic_kernel": ("q (n*a.n)","q (1+n*a.n)"),
    }
    for old,new in mutations.values():
        assert source.count(old)==1
        rejected=run(source.replace(old,new))
        assert rejected.returncode!=0 and "error:" in rejected.stdout+rejected.stderr
    return {"version":"4.36.0","theorems":len(names),"warnings":0,"sorry":0,"axioms":[],
            "mutants_killed":len(mutations),"mutants_total":len(mutations)}


if __name__=="__main__":
    print(json.dumps(verify(),sort_keys=True))
