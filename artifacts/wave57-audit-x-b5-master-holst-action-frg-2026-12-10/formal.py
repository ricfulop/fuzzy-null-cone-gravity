"""Run the Lean kernel and attack each statement without changing its proof."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess


SOURCE = Path(__file__).with_name("lean") / "Wave57HolstSignAudit.lean"
NAMESPACE = "Wave57HolstSignAudit"
THEOREM = re.compile(r"(?m)^theorem ([a-zA-Z0-9_]+) ")
FORBIDDEN = re.compile(r"(?m)^\s*(import|axiom)\b|\b(sorry|admit|decide|native_decide)\b")


def command():
    tool = Path.home() / ".elan/bin/lean"
    lean = [str(tool), "+leanprover/lean4:v4.36.0"] if tool.is_file() else ["lean"]
    assert "version 4.36.0," in subprocess.check_output(lean+["--version"],text=True)
    return lean+["-j1","-DwarningAsError=true","--stdin"]


def audit():
    source = SOURCE.read_text()
    assert FORBIDDEN.search(source) is None
    declarations = list(THEOREM.finditer(source))
    assert len(declarations) >= 20
    lean = command()

    def run(text):
        return subprocess.run(lean,input=text,text=True,capture_output=True,timeout=45)

    names = [m.group(1) for m in declarations]
    axioms = "".join(f"\n#print axioms {NAMESPACE}.{n}" for n in names)
    expected = [f"'{NAMESPACE}.{name}' does not depend on any axioms" for name in names]
    for helper in ("mul_distrib_on_right", "mul_associate"):
        axioms += f"\n#print axioms {NAMESPACE}.{helper}"
        expected.append(f"'_private._stdin.0.{NAMESPACE}.{helper}' does not depend on any axioms")
    baseline = run(source+axioms+"\n")
    if baseline.returncode != 0 or baseline.stderr or baseline.stdout.splitlines() != expected:
        raise ValueError(baseline.stdout + baseline.stderr)

    def mutate(i):
        start = declarations[i].start()
        stop = declarations[i+1].start() if i+1 < len(declarations) else source.index(f"end {NAMESPACE}")
        theorem = source[start:stop]
        signature, body = theorem.split(" := by",1)
        binders, proposition = signature.split(" :\n    ",1)
        changed = binders + " :\n    ¬ (" + proposition + ") := by" + body
        result = run(source[:start] + changed + f"end {NAMESPACE}\n")
        diagnostic = result.stdout + result.stderr
        assert result.returncode and "error:" in diagnostic
        assert not any(err in diagnostic for err in ("unexpected token","Unknown identifier","unknown tactic"))
        assert any(err in diagnostic.lower() for err in ("type mismatch","unsolved goals","tactic","expected type","failed to apply")), (names[i],diagnostic)
        return {"theorem":names[i],"mutation":"negate conclusion","killed":True}

    with ThreadPoolExecutor(max_workers=4) as pool:
        mutations = list(pool.map(mutate,range(len(names))))
    return {"version":"4.36.0","theorems":len(names),"axioms":0,"warnings":0,"sorry":0,
            "imports":0,"source_sha256":sha256(source.encode()).hexdigest(),
            "axiom_diagnostics":expected,"mutations":mutations,"killed":len(mutations)}


if __name__ == "__main__":
    print(json.dumps(audit(),sort_keys=True,indent=2))
