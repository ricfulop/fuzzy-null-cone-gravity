"""Verify pinned evidence and replay three named serialization mutations.

Pass a disposable clean checkout of the audited commit. Mutations are restored
even if an unexpected test result occurs.
"""
import hashlib
import json
import os
import re
import subprocess
import sys
import unicodedata
from pathlib import Path

ROOT = Path(__file__).resolve().parent
TRACK = "exploratory/wave20_track20a_g05_enriques_quotient_flux"
SHA = "b7045382e83cc80e70486c1fada38ed3b8058513"
BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
GATE = "8b31208"
QUARANTINE = ["c3c4dca", "a0a5f68", "417c8be"]
MIRROR = (Path.home()/".local/share/openresearch/files/scratch-db17dab4"
          /"wave20-track20a-g05-enriques-quotient-flux-2026-12-03")
LEAN = Path.home()/".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"


def verify(checkout):
    def command(args, **kw):
        return subprocess.run(args,cwd=checkout,capture_output=True,**kw)
    assert command(["git","rev-parse","HEAD"],check=True).stdout.decode().strip()==SHA
    assert not command(["git","status","--porcelain"],check=True).stdout
    ancestors = {rev:command(["git","merge-base","--is-ancestor",rev,SHA]).returncode
                 for rev in [GATE,BASE,*QUARANTINE]}
    assert list(ancestors.values())==[0,0,1,1,1]
    design = command(["git","show",f"{GATE}:{TRACK}/decisions.tsv"],check=True).stdout
    files = [p for p in (checkout/TRACK).rglob("*") if p.is_file()]
    assert all(p.read_bytes()==(MIRROR/p.relative_to(checkout/TRACK)).read_bytes() for p in files)
    assert {p.relative_to(checkout/TRACK) for p in files} == {
        p.relative_to(MIRROR) for p in MIRROR.rglob("*") if p.is_file()}
    control_count = 0
    for p in files:
        if p.suffix not in {".pdf",".png"}:
            control_count += sum(unicodedata.category(char)=="Cc" and char not in "\n\t"
                                 for char in p.read_text())
    assert control_count==0
    choices = (checkout/TRACK/"decisions.tsv").read_bytes()
    assert design.splitlines()[:11]==choices.splitlines()[:11]
    hf = checkout/TRACK/"handoff.json"
    original = hf.read_bytes()
    mutations = {}
    environment = dict(os.environ,PYTHONDONTWRITEBYTECODE="1",ELAN_OFFLINE="1",
                       OMP_NUM_THREADS="2",OPENBLAS_NUM_THREADS="2",MKL_NUM_THREADS="2",
                       TORCH_NUM_THREADS="4")
    for field, changed in (("k_tau",0),("folded_rank",4),("N_D3_conditional_G4_zero","12")):
        try:
            data=json.loads(original)
            assert data[field]!=changed
            data[field]=changed
            hf.write_text(json.dumps(data,allow_nan=False)+"\n")
            result=subprocess.run([sys.executable,"-B","-m","pytest","-p","no:cacheprovider",
                                   "-W","error","-q",
                                   "tests/test_g05.py::test_handoff_matches_results_exactly"],
                                  cwd=hf.parent,capture_output=True,text=True,env=environment)
            assert result.returncode==1 and "test_handoff_matches_results_exactly" in result.stdout
            mutations[field]={"planted":changed,"test_exit":result.returncode}
        finally:
            hf.write_bytes(original)
    lean_file=hf.parent/"lean/G05Fold.lean"
    source=lean_file.read_text()
    theorems=re.findall(r"^theorem (\w+)",source,flags=re.M)
    assert len(theorems)==23 and not re.search(r"\b(sorry|native_decide)\b",source)
    expanded=ROOT/".all_axioms.lean"
    try:
        expanded.write_text(source+"\n"+"".join(f"#print axioms {name}\n" for name in theorems))
        full=subprocess.run([str(LEAN),str(expanded)],capture_output=True,text=True,
                            env=environment,check=True)
    finally:
        expanded.unlink(missing_ok=True)
    assert "warning:" not in full.stdout+full.stderr
    axioms=set()
    for line in full.stdout.splitlines():
        if "depends on axioms:" in line:
            axioms.update(re.findall(r"[\w.]+",line.split(":",1)[1]))
    assert axioms<={"propext","Classical.choice","Quot.sound"}
    assert not command(["git","status","--porcelain"],check=True).stdout
    return {"commit":SHA,"ancestor_exit_codes":ancestors,"design_rows_unchanged":10,
            "mirror_files":len(files),"mirror_verified":True,"control_characters":control_count,
            "changed_handoff_fields_rejected":mutations,
            "handoff_sha256":hashlib.sha256(original).hexdigest(),
            "lean_theorems":len(theorems),"lean_axioms":sorted(axioms),
            "lean_warnings":0,"lean_sorry":0}


if __name__=="__main__":
    evidence=verify(Path(sys.argv[1]).resolve())
    (ROOT/"upstream_integrity.json").write_text(json.dumps(evidence,indent=2,sort_keys=True,
                                                          allow_nan=False)+"\n")
