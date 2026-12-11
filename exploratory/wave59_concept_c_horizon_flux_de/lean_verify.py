"""Check each theorem's kernel dependencies and live counterfactual."""
from hashlib import sha256
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent

VERSION = "4.36.0"


def run():
    configured_lean = shutil.which("lean")
    elan = Path.home()/".elan/bin/lean"
    if elan.is_file():
        command = [str(elan), "+leanprover/lean4:v"+VERSION]
    elif configured_lean:
        command = [configured_lean]
    else:
        raise RuntimeError("Lean executable missing")
    info = subprocess.check_output([*command,"--version"],text=True)
    if not re.search(r"\bversion "+re.escape(VERSION)+r"\b", info):
        raise ValueError("unexpected Lean version")
    path = ROOT/"lean/HorizonFlux.lean"
    source = path.read_text()
    if re.search(r"\b(import|axiom|sorry|admit|native_decide)\b", source):
        raise ValueError("prohibited Lean token")
    records = list(re.finditer(
        r"^theorem (\w+) ([^\n]+) :\n    ([^\n]+) := by\n(.*?)^-- witness: ([^\n]+)",
        source, flags=re.MULTILINE|re.DOTALL))
    if len(records) != len(re.findall(r"^theorem ",source,re.MULTILINE)) or len(records)<24:
        raise ValueError("uncertified theorem")

    with TemporaryDirectory(prefix="wave59-lean-") as tmp:
        def lean(code):
            with TemporaryDirectory(dir=tmp) as isolated:
                target = Path(isolated)/"Check.lean"
                target.write_text(code)
                return subprocess.run([*command,"-j1","-DwarningAsError=true",target.name],
                                      cwd=isolated,text=True,capture_output=True,timeout=40)
        names = [m.group(1) for m in records]
        witnesses = []
        for record in records:
            name, binders, predicate, _, witness = record.groups()
            witnesses.append(
                f"example : Not (∀ {binders}, Not ({predicate})) := by\n"
                f"  intro mutant\n  exact mutant {witness} (HorizonFlux.{name} {witness})\n")
        full = lean(source+"\nopen HorizonFlux\nset_option linter.unusedVariables false\n"+"\n".join(witnesses)+
                    "\n"+"\n".join(f"#print axioms HorizonFlux.{name}" for name in names)+"\n")
        if full.returncode or any(f"'HorizonFlux.{name}' does not depend on any axioms" not in full.stdout
                                  for name in names):
            raise ValueError(full.stdout+full.stderr)
        for record in records:
            name, binders, predicate, body, _ = record.groups()
            # Apply the original proof to its negated semantic conclusion.
            # Each negated universal also has a checked counterexample above.
            changed = source[:record.start()]+f"theorem {name} {binders} :\n    Not ({predicate}) := by\n"+body
            check = lean(changed+"\nend HorizonFlux\n")
            if check.returncode == 0 or "error:" not in check.stdout:
                raise ValueError("surviving or unexecuted Lean mutation: "+name)
    return {"version":VERSION, "theorems":len(records), "mutations_killed":len(records),
            "counterexamples":len(records), "imports":0, "axioms":0, "sorries":0,
            "source_sha256":sha256(path.read_bytes()).hexdigest(), "names":names}
