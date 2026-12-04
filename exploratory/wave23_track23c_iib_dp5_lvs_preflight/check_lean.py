"""Compile the certificate and verify three live arithmetic mutations."""

import json
import os
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory


HERE = Path(__file__).resolve().parent
LEAN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
AXIOMS = {"propext","Classical.choice","Quot.sound"}
MUTATIONS = {
    "ambient_integration": ("([0, 0, 0, 5], 1)", "([0, 0, 0, 5], 2)", "chowFunctionalChecks"),
    "del_pezzo_h11": ("surfaceEuler p - 2", "surfaceEuler p - 3", "delPezzoNumericalChecks"),
    "visible_ch2": ("[0,0,-1,-1,0,2,1,1]", "[0,0,-1,-1,0,3,1,1]", "coveringTadpoleChecks"),
}


def check_load():
    if os.getloadavg()[0] > 16:
        raise RuntimeError("Current load is over the track limit. Retry after load falls.")


def compile_lean(path):
    check_load()
    return subprocess.run([str(LEAN),"-j","1",str(path)],cwd=HERE,text=True,capture_output=True,
                          env={**os.environ,"ELAN_OFFLINE":"1"},timeout=600)


def check():
    path = HERE/"Certificates.lean"
    source = path.read_text()
    assert not re.search(r"\bsorry\b|\bnative_decide\b",source)
    plain = compile_lean(path)
    output = plain.stdout+plain.stderr
    if plain.returncode or "warning:" in output:
        raise ValueError(output)
    printed = re.findall(r"'Wave23C\.(\w+)' depends on axioms: \[(.*?)\]",output)
    assert len(printed) == source.count("#print axioms ") == 5
    assert all(set(text.split(", ")) <= AXIOMS for _,text in printed)
    validation = {}
    for label,(old,new,theorem) in MUTATIONS.items():
        assert source.count(old) == 1
        changed = source.replace(old,new)
        target = re.search(rf"(?m)^theorem {theorem}\b", changed)
        target_end = changed.index(":= by decide", target.start())
        goal_line = changed.count("\n",0,target_end)+1
        with TemporaryDirectory(dir=HERE,prefix=".lean_mutation_") as work:
            path = Path(work)/"Mutant.lean"
            path.write_text(changed)
            attempt = compile_lean(path)
        evidence = (attempt.stdout+attempt.stderr).splitlines()
        errors = [line.split("Mutant.lean:",1)[-1] for line in evidence if "error:" in line]
        assert attempt.returncode == 1 and any(
            error.startswith(f"{goal_line}:") and "decide" in error for error in errors
        ), evidence
        validation[label] = {"expected_failed_theorem": theorem,"exit_code": attempt.returncode,
                             "first_error": errors[0]}
    return {"lean_version": subprocess.check_output([str(LEAN),"--version"],text=True).strip(),
            "theorems": {name:txt.split(", ") for name,txt in printed},
            "warnings": 0, "sorry": 0, "mutations": validation}


if __name__ == "__main__":
    result = check()
    output = json.dumps(result,indent=2,allow_nan=False)+"\n"
    (HERE/"lean_validation.json").write_text(output)
    print(output,end="")
