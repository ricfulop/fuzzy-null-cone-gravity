"""Direct compiler invocation and isolated semantic changes to closed statements."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]/"exploratory/wave53_b5_regulator_dictionary"
VERSION = "4.36.0"


def command():
    elan = shutil.which("elan") or Path.home()/".elan/bin/elan"
    if Path(elan).is_file():
        return [str(elan),"run",f"leanprover/lean4:v{VERSION}","lean"]
    return [shutil.which("lean") or "lean"]


def run(lean, path):
    return subprocess.run(lean+["-j1","-DwarningAsError=true",str(path)],
                          cwd=path.parent, text=True, capture_output=True, timeout=30)


def certify(lean,path):
    source = path.read_text()
    cleaned = re.sub(r"/-.*?-/", "", source, flags=re.S)
    cleaned = re.sub(r"--[^\n]*", "", cleaned)
    theorems = re.findall(r"^theorem (\w+)",cleaned,re.M)
    assert not re.search(r"^\s*(?:import|prelude)\b",cleaned,re.M)
    assert not re.search(r"\b(?:sorry|admit|sorryAx)\b",cleaned)
    out = run(lean,path)
    assert out.returncode == 0, out.stdout+out.stderr
    assert not out.stderr.strip()
    mined = re.findall(r"^'[^']+\.(\w+)' does not depend on any axioms$",out.stdout,re.M)
    assert theorems == mined and len(out.stdout.splitlines()) == len(theorems)
    return dict(version=VERSION, external_imports=0, sorry=0, warnings=0,
                theorems=len(theorems), axioms=[],
                all_axioms={name:[] for name in theorems},
                source_sha256=sha256(path.read_bytes()).hexdigest())


def mutate(lean,path,names):
    source = path.read_text()
    statements = dict(re.findall(r"^theorem (\w+) : (.+) := by decide$",source,re.M))
    assert set(statements) == set(names)
    # Change arithmetic values or reverse strict order. Then prove the negation
    # separately to distinguish semantic rejection from parsing or proof breakage.
    def exercise(name):
        original = statements[name]
        if " < " in original or " > " in original:
            mutation = original.replace(" < ", " > ") if " < " in original else original.replace(" > ", " < ")
        else:
            digits = list(re.finditer(r"\d+",original))
            last = digits[-1] if not original.startswith("ratEq ") else digits[-2]
            mutation = original[:last.start()]+str(int(last[0])+1)+original[last.end():]
        declaration = f"theorem {name} : {original} := by decide"
        idx = source[:source.index(declaration)].count("\n")+1
        with TemporaryDirectory(prefix="w53-lean-") as d:
            trial = Path(d)/"Trial.lean"
            trail = source[:source.index("#print axioms")]
            trial.write_text(trail.replace(declaration, f"theorem {name} : {mutation} := by decide")
                             + "\nend Wave53XB5RegulatorAudit\n")
            out = run(lean,trial)
            errors = [line for line in out.stdout.splitlines() if ": error:" in line]
            assert out.returncode != 0 and len(errors) == 1, (name, out.stdout,out.stderr)
            assert f":{idx}:" in errors[0] and "false" in out.stdout, (name,out.stdout)
            trial.write_text(trail + f"\ntheorem refuter : ¬ ({mutation}) := by decide\n"
                             "#print axioms refuter\nend Wave53XB5RegulatorAudit\n")
            refuter = run(lean,trial)
            assert refuter.returncode == 0 and not refuter.stderr, refuter.stdout+refuter.stderr
            assert refuter.stdout.strip().endswith("does not depend on any axioms")
        return name,dict(original=original, mutation=mutation, rejected=True, negation_axioms=[])
    with ThreadPoolExecutor(max_workers=2) as pool:
        return dict(pool.map(exercise,names))


def audit():
    lean = command()
    version = subprocess.check_output(lean+["--version"],text=True)
    assert re.search(r"\bversion 4\.36\.0,",version), version
    own = HERE/"lean/Wave53XB5RegulatorAudit.lean"
    original = certify(lean,BASE/"lean/Wave53B5RegulatorDict.lean")
    assert original["theorems"] == 42
    audited = certify(lean,own)
    mutations = mutate(lean,own,audited["all_axioms"])
    return dict(upstream=original, audit=audited | dict(mutations=mutations,
                                                        semantic_mutations_killed=len(mutations)))


if __name__ == "__main__":
    print(json.dumps(audit(),sort_keys=True,indent=2))
