"""Black-box target probes. Target modules run only as isolated child programs."""
from copy import deepcopy
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

from verification import TARGET_PATH
from verdict import DESIGN

BASE = DESIGN["baseline"]
MIRROR = "artifacts/wave59-ab-bridge-codressed-scattering-2026-12-10"


def git(root, *args):
    return subprocess.check_output(["git","-C",root,*args],stderr=subprocess.PIPE)


def invoke(path, *args):
    return subprocess.run([sys.executable,"-B",*args],cwd=path,capture_output=True,text=True,
                          env={**os.environ,"PYTHONDONTWRITEBYTECODE":"1"},timeout=480)


def summarize(result):
    return dict(exit=result.returncode,
                diagnostic=[line for line in (result.stdout+result.stderr).splitlines()
                            if line.startswith(("PASS","Custody","INVALID","Assemble","Lean +","AB2/AB3"))
                            or re.search(r"\d+ passed",line)])


def hostile(root):
    lane, mirror = root/TARGET_PATH, root/MIRROR
    evidence = (lane/"results/evidence.json").read_bytes()
    cases = []

    def record(name, result):
        cases.append(dict(name=name, rejected=bool(result.returncode), result=summarize(result)))

    with tempfile.TemporaryDirectory() as tmp:
        fixture = Path(tmp)/"evidence.json"
        for wire, payload in [
            ("duplicate root", b'{"track":"forged",'+evidence.lstrip()[1:]),
            ("escaped duplicate", br'{"\u0074rack":"forged",'+evidence.lstrip()[1:]),
            ("NaN literal", evidence.replace(b'"schema_version":1',b'"schema_version":NaN')),
            ("positive infinity", evidence.replace(b'"schema_version":1',b'"schema_version":Infinity')),
            ("negative infinity", evidence.replace(b'"schema_version":1',b'"schema_version":-Infinity')),
            ("huge exponent", evidence.replace(b'"schema_version":1',b'"schema_version":1e999')),
        ]:
            if payload==evidence:
                data=json.loads(evidence)
                data["schema_version"]=None
                literal={"NaN literal":"NaN","positive infinity":"Infinity",
                         "negative infinity":"-Infinity","huge exponent":"1e999"}[wire]
                payload=json.dumps(data).replace('"schema_version": null','"schema_version": '+literal).encode()
            fixture.write_bytes(payload)
            record(wire,invoke(lane,"verdict.py",fixture,"--repo",root))

        src = json.loads(evidence)
        for name, obj in [("",src)]+[
            (key,value) for key,value in src.items() if isinstance(value,dict) and key!="source_digests"
        ]:
            for key in list(obj)[:8]:
                data=deepcopy(src)
                branch=data[name] if name else data
                original=branch[key]
                branch[key]=False if type(original) is not bool else 1
                fixture.write_text(json.dumps(data))
                record(f"wrong type {name}.{key}",invoke(lane,"verdict.py",fixture,"--repo",root))
        for action, value in [("missing",None),("forged","a"*64)]:
            data=deepcopy(src)
            key=next(iter(data["source_digests"]))
            if value is None:
                del data["source_digests"][key]
            else:
                data["source_digests"][key]=value
            fixture.write_text(json.dumps(data))
            record(f"{action} source digest",invoke(lane,"verdict.py",fixture,"--repo",root))

    for file in ["design_gate.json","tests/test_gate.py","results/provenance_manifest.json"]:
        path = mirror/file
        original = path.read_bytes()
        try:
            path.unlink()
            record(f"custody missing mirror {file}",invoke(lane,"reproduce.py","--check"))
        finally:
            path.write_bytes(original)
    for file in ["design_gate.json","verdict.py","tests/test_gate.py"]:
        originals = [(path/file,(path/file).read_bytes()) for path in (lane,mirror)]
        try:
            for path, original in originals:
                path.write_bytes(original+b"\n")
            record(f"custody modified paired frozen {file}",invoke(lane,"reproduce.py","--check"))
        finally:
            for path, original in originals:
                path.write_bytes(original)

    extra=root/"unexpected-audit-custody.txt"
    try:
        extra.write_text("Outside the two owned directories.\n")
        for folder in (lane,mirror):
            (folder/"mixed_commit.txt").write_text("Inside the owned directory.\n")
        git(root,"add",extra,lane,mirror)
        git(root,"-c","user.name=Audit Fixture","-c","user.email=audit@example.invalid",
            "commit","-m","Temporary mixed custody fixture")
        record("committed mixed out-of-scope path",invoke(lane,"reproduce.py","--check"))
    finally:
        git(root,"reset","--hard",BASE)

    # First detect a false Lean source hash in the actual formal verifier.
    lean_path=lane/"results/lean_audit.json"
    original=lean_path.read_bytes()
    try:
        data=json.loads(original)
        data["source_sha256"]="a"*64
        lean_path.write_text(json.dumps(data))
        record("forged Lean source SHA",invoke(lane,"lean_and_pins.py","--check"))
    finally:
        lean_path.write_bytes(original)

    # A combined, content-consistent rewrite tests the portable offline boundary after squash.
    mutated={
        "results/lean_audit.json":lambda d: d["mutations"][0].update(old="irrelevant receipt",killed=False),
        "results/gigalean_pins.json":lambda d: d.update(records=[]),
        "results/pillar_ab2_ab3.json":lambda d: d["ews_and_precursors"]["smooth_ews_grid_32"][0].update(
            delta_im=-0.25,q_ws_min=-123.0),
    }
    for file, change in mutated.items():
        path=lane/file
        original=path.read_bytes()
        try:
            data=json.loads(original)
            change(data)
            path.write_text(json.dumps(data))
            if file.endswith("pillar_ab2_ab3.json"):
                record("hidden negative absorption and delay row",invoke(lane,"pillar_ab2_ab3.py","--check"))
            elif file.endswith("gigalean_pins.json"):
                record("empty pin records keep total five",invoke(lane,"lean_and_pins.py","--check"))
            else:
                record("forged Lean mutation record keeps total 26",invoke(lane,"lean_and_pins.py","--check"))
        finally:
            path.write_bytes(original)
    try:
        for file, change in mutated.items():
            data=json.loads((lane/file).read_bytes())
            change(data)
            (lane/file).write_text(json.dumps(data))
        # Capture a wrong but well-formed pin identity independently of the empty-list fixture.
        pin_path=lane/"results/gigalean_pins.json"
        pins=json.loads(git(root,"show",f"{BASE}:{TARGET_PATH}/results/gigalean_pins.json"))
        pins["records"][0].update(repo="swapped/repository",commit_sha="a"*40,declarations_sha256="b"*64)
        pin_path.write_text(json.dumps(pins))
        record("wrong GigaLean repository SHA and declarations digest",invoke(lane,"lean_and_pins.py","--check"))
        data=json.loads(pin_path.read_bytes())
        data["records"]=[]
        pin_path.write_text(json.dumps(data))
        rebuilt=invoke(lane,"assemble.py","--write","--repo",root)
        if rebuilt.returncode:
            raise ValueError(rebuilt.stdout+rebuilt.stderr)
        for path in (lane/"results").iterdir():
            (mirror/"results"/path.name).write_bytes(path.read_bytes())
        git(root,"add",lane,mirror)
        git(root,"-c","user.name=Audit Fixture","-c","user.email=audit@example.invalid",
            "commit","-m","Temporary paired forged evidence receipts")
        record("coherent receipt rewrite against full offline replay",invoke(lane,"reproduce.py","--check"))
    finally:
        git(root,"reset","--hard",BASE)
    return cases


def claim_mutants(root):
    rows=[]
    for name in ("alias-assumed Regge theorem","negative imaginary phase silently clamped"):
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/"target"
            shutil.copytree(root/TARGET_PATH,path)
            if name.startswith("alias"):
                lean=path/"lean/Wave59ABBridge.lean"
                source=lean.read_text()
                start=source.index("theorem regge_strip_slope_strictly_below_two")
                stop=source.index("theorem sharp_boxcar_step_jump_positive",start)
                mutant = ("def ReggeWitness (u q : Nat) : Prop := 2 * u - 2 * q < 2 * u\n\n"
                          "theorem regge_strip_slope_strictly_below_two (uMax q2 : Nat) "
                          "(assumed : ReggeWitness uMax q2) :\n"
                          "    2 * uMax - 2 * q2 < 2 * uMax := by\n  exact assumed\n\n")
                lean.write_text(source[:start]+mutant+source[stop:])
                rec=path/"results/lean_audit.json"
                saved=json.loads(rec.read_bytes())
                saved["source_sha256"]=sha256(lean.read_bytes()).hexdigest()
                rec.write_text(json.dumps(saved))
                result=invoke(path,"lean_and_pins.py","--check")
            else:
                solver=path/"pillar_ab2_ab3.py"
                source=solver.read_text()
                anchor="    im_d = max(0.0, float(delta.imag))"
                if source.count(anchor)!=1:
                    raise ValueError("missing clamp")
                source=source.replace(anchor,"    if delta.imag == 0:\n        delta = complex(delta.real, -0.25)\n"+anchor)
                solver.write_text(source)
                result=invoke(path,"pillar_ab2_ab3.py","--check")
            rows.append(dict(name=name,rejected=bool(result.returncode),result=summarize(result)))
    return rows


def run(root):
    if git(root,"rev-parse","HEAD").decode().strip()!=BASE or git(root,"status","--porcelain"):
        raise ValueError("target fixture must be clean and pinned")
    replays=[]
    for label, path in [("lane",TARGET_PATH),("mirror",MIRROR)]:
        result=invoke(root/path,"reproduce.py","--check")
        row=summarize(result)
        if result.returncode or not any("verdict=AB_BRIDGE_PARTIALLY_SCOPED" in line and
                                        line.startswith("PASS ") for line in row["diagnostic"]):
            raise ValueError(result.stdout+result.stderr)
        replays.append(dict(copy=label,**row))
    cases=hostile(root)
    cases.extend(claim_mutants(root))
    return dict(baseline=BASE,replays=replays,fixtures=cases,
                rejected=sum(c["rejected"] for c in cases),accepted=sum(not c["rejected"] for c in cases))


if __name__=="__main__":
    out=Path(__file__).with_name("results")/"target.json"
    if len(sys.argv)>2 and sys.argv[2]=="--append-claims":
        result=json.loads(out.read_bytes())
        rows=claim_mutants(Path(sys.argv[1]).resolve())
        if {r["name"] for r in rows}.intersection(r["name"] for r in result["fixtures"]):
            raise ValueError("claim mutations already recorded")
        result["fixtures"].extend(rows)
        result["rejected"]+=sum(row["rejected"] for row in rows)
        result["accepted"]+=sum(not row["rejected"] for row in rows)
    else:
        result=run(Path(sys.argv[1]).resolve())
    out.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
