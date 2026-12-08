"""Check the independent pure-Init arithmetic and kill each statement mutation."""
import json
import os
from pathlib import Path
import re
import subprocess

HERE = Path(__file__).resolve().parent
MUTATIONS = {
    "chargeBudget": ("6 ≤", "7 ≤"),
    "lowDegree": ("≤ 5)", "≤ 6)"),
    "exactBMinusL": ("12 ≤", "13 ≤"),
    "sexticCharges": ("6 : Int) = 0", "6 : Int) = 1"),
    "dodecicCharges": ("3 * 3 : Int) = 0", "3 * 3 : Int) = 1"),
    "forbiddenProton": ("b ≠ -3", "b ≠ 0"),
    "sharpNormArithmetic": ("≤ 3300^2", "≤ 3290^2"),
    "gaussDimensions": ("= 24960", "= 24961"),
    "loopFloor": ("26 * 100", "25 * 100"),
    "signedGapAmendment": ("3300 + 3293 * x", "3300 + 3300 * x"),
    "normalizedGapArithmetic": ("100 - k ≤ h1 - h0", "101 - k ≤ h1 - h0"),
}


def audit():
    default = Path.home()/".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
    lean = os.environ.get("W43_LEAN", str(default))
    env = dict(os.environ, ELAN_OFFLINE="1")
    version = subprocess.check_output([lean,"--version"],text=True,env=env).split(",")[0]
    assert version == "Lean (version 4.36.0"
    code = (HERE/"lean/Audit.lean").read_text()
    assert re.findall(r"^import (.+)$", code, re.M) == ["Init"]
    assert not re.search(r"\b(sorry|admit|axiom|unsafe|native_decide)\b",code)
    declarations = list(re.finditer(r"^theorem (\w+)\s",code,re.M))
    names = [m[1] for m in declarations]
    assert set(names) == set(MUTATIONS)

    def compile_source(source):
        return subprocess.run([lean,"-j1","--stdin"],input=source,text=True,
                              capture_output=True,env=env)

    audit_source = code+"\n"+"".join(f"#print axioms IndependentAudit.{name}\n" for name in names)
    checked = compile_source(audit_source)
    assert checked.returncode == 0 and not re.search("warning:|error:",checked.stdout+checked.stderr)
    axioms = {}
    for n in names:
        match = re.search(rf"'IndependentAudit\.{n}' (does not depend on any axioms|"
                          r"depends on axioms: \[([^\]]*)\])", checked.stdout)
        assert match, checked.stdout
        deps = match[2].split(", ") if match[2] else []
        assert set(deps) <= {"propext","Quot.sound"}
        axioms[n] = deps
    killed = []
    for i,declaration in enumerate(declarations):
        name = declaration[1]
        end = code.index(":= by",declaration.start())
        next_decl = declarations[i+1].start() if i+1<len(declarations) else len(code)
        statement = code[declaration.start():end]
        old,new = MUTATIONS[name]
        assert statement.count(old) == 1, name
        mutated = code[:declaration.start()]+statement.replace(old,new)+code[end:]
        result = compile_source(mutated)
        errors = [int(line) for line in re.findall(r"<stdin>:(\d+):\d+: error",result.stdout+result.stderr)]
        assert result.returncode and any(code.count("\n",0,declaration.start())+1 <= line
                                         <= code.count("\n",0,next_decl) for line in errors), (name,result.stdout,result.stderr)
        killed.append(name)
    return {"version":"4.36.0","imports":["Init"],"theorems":names,"axioms":axioms,
            "warnings":0,"sorry":0,"mutations_killed":killed}


if __name__ == "__main__":
    print(json.dumps(audit(),indent=2))
