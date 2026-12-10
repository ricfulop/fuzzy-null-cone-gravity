"""Audit Pure-Init claims and force a false, type-correct conclusion per proof."""

import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parent
VERSION = "leanprover/lean4:v4.36.0"
SOURCE = ROOT/"lean"/"BoundaryTwo.lean"


def lean_command():
    elan = Path.home()/".elan"/"bin"/"lean"
    lean = os.environ.get("W54_LEAN") or (str(elan) if elan.exists() else shutil.which("lean"))
    if not lean:
        raise RuntimeError("Lean 4.36.0 is required")
    command = [lean]
    if Path(lean).resolve().name == "elan" or Path(lean) == elan:
        command.append("+"+VERSION)
    return command


def mutate(head):
    if " ∧ " in head:
        return head.replace(" = 0 ∧", " = 1 ∧", 1)
    for relation in (" ≤ ", " < "):
        if relation in head:
            left, right = head.rsplit(relation,1)
            lhs, rhs = left.rsplit(":",1)
            return lhs+": ("+rhs.strip()+") + 1"+relation+right
    pieces = re.split(r"\s=\s", head)
    left, right = " = ".join(pieces[:-1]), pieces[-1]
    return left+" = ("+right.strip()+") + 1 "


def verify():
    command = lean_command()
    version = subprocess.check_output(command+["--version"],text=True)
    if not version.startswith("Lean (version 4.36.0,"):
        raise ValueError("wrong Lean version")
    args = command+["-j1","-DwarningAsError=true"]
    source = SOURCE.read_text()
    if re.search(r"^\s*(?:import|axiom)\b|\bsorry\b",source,re.M):
        raise ValueError("invalid Pure-Init source")
    result = subprocess.run(args+[str(SOURCE.relative_to(ROOT))],cwd=ROOT,
                            capture_output=True,text=True,check=True)
    pattern = r"^theorem (\w+)\b.*?(?=^theorem |^def |^end |\Z)"
    blocks = list(re.finditer(pattern,source,re.M|re.S))
    names = [block[1] for block in blocks]
    expected = "".join(f"'BoundaryTwo.{name}' does not depend on any axioms\n" for name in names)
    if result.stderr or result.stdout != expected or len(names)<24:
        raise ValueError("axiom audit failed")
    declarations = source.split("#print axioms",1)[0]
    mutants = []
    locations = {}
    offset = 0
    for block in blocks:
        head,separator,proof = block[0].partition(":=")
        changed = mutate(head).replace("theorem "+block[1], "theorem "+block[1]+"_mutated", 1)
        changed += separator+proof
        mutant = declarations[:block.start()]+changed+declarations[block.start():]
        mutant = mutant.replace("BoundaryTwo",f"Mutation{len(mutants)}")
        start = offset+source[:block.start()].count("\n")+1
        stop = start+changed.count("\n")
        locations[block[1]] = range(start,stop)
        mutants.append(mutant)
        offset += mutant.count("\n")+1
    with tempfile.TemporaryDirectory(prefix="w54-lean-") as tmp:
        path = Path(tmp)/"Mutations.lean"
        path.write_text("\n".join(mutants))
        report = subprocess.run(args+[str(path)],cwd=ROOT,capture_output=True,text=True)
    message = report.stdout+report.stderr
    errors = {int(line) for line in re.findall(r"Mutations\.lean:(\d+):\d+: error",message)}
    killed = [name for name,lines in locations.items() if any(n in lines for n in errors)]
    if (report.returncode!=1 or "unexpected token" in message or "unknown identifier" in message
            or killed!=names or any(not any(n in r for r in locations.values()) for n in errors)):
        raise ValueError(f"semantic mutation audit failed {killed!r}\n{message}")
    return {"toolchain":"Lean 4.36.0","theorems":len(names),"axiom_free":len(names),
            "imports":0,"sorry":0,"warnings":0,"mutations_killed":len(killed),
            "mutations_total":len(mutants),"killed":killed}


if __name__ == "__main__":
    print(json.dumps(verify(),sort_keys=True,indent=2))
