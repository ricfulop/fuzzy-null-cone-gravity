"""Check the audit's Pure-Init lemmas and live statement mutations."""
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

HERE=Path(__file__).resolve().parent
TOOLCHAIN=Path.home()/".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
MUTATIONS={
    "speciesCounts":("= 292 ∧","= 293 ∧"),
    "archivedAreaFitBelowThreshold":("144137 < 1163622","144137 > 1163622"),
    "actualStaircaseBase":("2 ^ 21 ≠ 826710","2 ^ 21 = 826710"),
    "forwardProxyAboveGate":("1999545 > 1950000","1999545 < 1950000"),
    "approvedAreaRatio":("411 * 1000000 < 1407535 * 292","411 * 1000000 > 1407535 * 292"),
    "exactHardRecoil":("(x + z) + (y + w) = 0","(x + z) + (y + w) = 1"),
    "cooledEntropyBudget":("0 < entropyGain - areaLoss","0 > entropyGain - areaLoss"),
    "coarseEntropyStep":("(20 * (n - m) + 27 * m) = 7","(20 * (n - m) + 27 * m) = 8"),
    "analyticLevelOneProjection":("4 + 1 : Nat) = 9","4 + 1 : Nat) = 8"),
    "levelFourMinActivePositive":("733860 : Nat) > 0","733860 : Nat) < 0"),
    "levelFiveMinActivePositive":("184417 : Nat) > 0","184417 : Nat) < 0"),
}
ALLOWED={"propext","Quot.sound","Classical.choice"}


def check():
    lean=os.environ.get("W51_LEAN") or (str(TOOLCHAIN) if TOOLCHAIN.is_file() else shutil.which("lean"))
    version=subprocess.check_output([lean,"--version"],text=True).strip()
    if "version 4.36.0," not in version:
        raise ValueError(version)
    file=HERE/"lean/Wave51.lean"
    source=file.read_text()
    names=re.findall(r"^theorem (\w+)",source,re.M)
    forbidden=re.findall(r"\b(import|sorry|admit|native_decide|axiom)\b",source)
    if set(names)!=set(MUTATIONS) or forbidden:
        raise ValueError("Unexpected certificate statements or keywords")
    def compile_path(path):
        return subprocess.run([lean,"-j1",str(path)],capture_output=True,text=True)
    original=compile_path(file)
    if original.returncode or original.stdout or original.stderr:
        raise ValueError(original.stdout+original.stderr)
    with tempfile.TemporaryDirectory() as directory:
        tmp=Path(directory)/"Audit.lean"
        tmp.write_text(source+"\n"+"\n".join(f"#print axioms {n}" for n in names))
        r=compile_path(tmp)
        if r.returncode or r.stderr:
            raise ValueError(r.stdout+r.stderr)
        axioms={}
        for line in r.stdout.splitlines():
            match=re.fullmatch(r"'(\w+)' (?:does not depend on any axioms|depends on axioms: \[(.*)\])",line.strip())
            if not match:
                raise ValueError(line)
            name,list_str=match.groups()
            used=[] if list_str is None else [x.strip() for x in list_str.split(",")]
            if not set(used)<=ALLOWED:
                raise ValueError(line)
            axioms[name]=used
        if set(axioms)!=set(names):
            raise ValueError("Incomplete axiom audit")
        killed=[]
        for name,(old,new) in MUTATIONS.items():
            if source.count(old)!=1:
                raise ValueError(name)
            tmp.write_text(source.replace(old,new,1))
            bad=compile_path(tmp)
            if bad.returncode==0 or "error:" not in bad.stdout+bad.stderr:
                raise ValueError(f"Mutation survived: {name}")
            killed.append(name)
    return {"version":version,"theorems":names,"killed":killed,"axioms":axioms,
            "imports":len(re.findall(r"^import\b",source,re.M)),
            "sorry":len(re.findall(r"\bsorry\b",source)),
            "warnings":(original.stdout+original.stderr).count("warning:")}


if __name__=="__main__":
    print(json.dumps(check(),indent=2,sort_keys=True))
