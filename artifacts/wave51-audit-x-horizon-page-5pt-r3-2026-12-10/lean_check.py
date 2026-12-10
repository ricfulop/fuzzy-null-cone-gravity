"""Compile pure-Init statements, audit axioms, and reject false statement mutants."""
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
CORE = HERE/"lean/Audit.lean"
ALLOWED = {"propext","Classical.choice","Quot.sound"}
MUTATIONS = {
    "j3_positive":(" > 0"," < 0"),
    "j3_normalization":("147456","147455"),
    "j3_residue":("72 *","73 *"),
    "legacy_negative":(" < 0"," > 0"),
    "slope_rejection":("¬ n < 2","n < 2"),
    "ceilingBelowSpecies":(" < "," > "),
    "alphaRational":("2001","2002"),
    "ceilingEnergyLower":("135 *","137 *"),
    "ceilingEnergyUpper":("137 *","135 *"),
    "areaRungOne":("524290","524291"),
    "areaRungTwo":("1048578","1048579"),
    "pagePairCount":("128","127"),
    "fixedControlOrder":("= 4","= 3"),
    "residueGridCount":("= 50","= 49"),
    "transportTally":("= 24","= 23"),
}


def check(mutants=True):
    lean = os.environ.get("LEAN") or shutil.which("lean")
    if not lean:
        matches = list((Path.home()/".elan/toolchains").glob("*v4.36.0/bin/lean"))
        lean = str(matches[0]) if len(matches)==1 else None
    if lean is None:
        raise RuntimeError("Lean 4.36.0 was not found")
    version = subprocess.check_output([lean,"--version"],text=True)
    if not version.startswith("Lean (version 4.36.0,"):
        raise ValueError("Wrong Lean version")
    source = CORE.read_text()
    if re.search(r"\b(import|sorry|admit|native_decide|axiom|ofReduceBool)\b",source):
        raise ValueError("Lean audit found disallowed syntax")
    found = list(re.finditer(r"^theorem (\w+)\b.*?:= by",source,re.M|re.S))
    names = [m.group(1) for m in found]
    if set(names)!=set(MUTATIONS):
        raise ValueError("Theorem mutation coverage differs")

    with tempfile.TemporaryDirectory() as raw:
        folder = Path(raw)

        def invoke(name,text):
            path = folder/(name+".lean")
            path.write_text(text)
            return subprocess.run([lean,"-j1",str(path)],cwd=folder,text=True,capture_output=True,timeout=90)

        baseline = invoke("Baseline",source)
        if baseline.returncode or baseline.stdout or baseline.stderr:
            raise RuntimeError("Lean baseline emitted errors or warnings")
        checked = invoke("Axioms",source+"\n"+"\n".join("#print axioms HorizonAudit."+name for name in names)+"\n")
        if checked.returncode or checked.stderr or "\nwarning:" in checked.stdout:
            raise RuntimeError("Lean axiom inventory failed")
        reports = dict(re.findall(r"'HorizonAudit\.(\w+)' (depends on axioms: \[[^\]]*\]|does not depend on any axioms)",
                                  checked.stdout))
        if set(reports)!=set(names):
            raise ValueError("Incomplete Lean axiom report")
        axioms = set()
        for info in reports.values():
            if "[" in info:
                axioms.update(info.split("[")[1].split("]")[0].split(", "))
        if not axioms <= ALLOWED:
            raise ValueError("Unexpected Lean axiom")

        def reject(match):
            name = match.group(1)
            old,new = MUTATIONS[name]
            statement = match.group()
            if statement.count(old)!=1:
                raise ValueError("Nonunique mutation for "+name)
            cut = source.find("\n\n",match.end())
            if cut==-1:
                raise ValueError("Missing theorem boundary")
            changed = source[:match.start()]+statement.replace(old,new)+source[match.end():cut]+"\nend HorizonAudit\n"
            line = source[:match.start()].count("\n")+1
            result = invoke("Mutant_"+name,changed)
            errors = [int(m[1]) for m in re.finditer(r"\.lean:(\d+):\d+: error:",result.stdout+result.stderr)]
            if result.returncode!=1 or not errors or min(errors)<line:
                raise ValueError("Mutation was not rejected at the altered statement: "+name)
            return name

        with ThreadPoolExecutor(max_workers=3) as pool:
            rejected = list(pool.map(reject,found)) if mutants else []
    return {"lean":"4.36.0","theorem_count":len(names),"theorems":names,
            "external_imports":0,"sorry_count":0,"warnings":0,"axioms":sorted(axioms),
            "mutants_rejected":len(rejected),"rejected":rejected}


if __name__=="__main__":
    print(json.dumps(check(),indent=2,sort_keys=True))
