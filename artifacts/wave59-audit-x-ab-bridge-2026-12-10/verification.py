"""Compile and adversarially mutate Lean sources. Check theorem index over read-only GET."""
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
from urllib.parse import urlencode

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
TARGET_PATH = "exploratory/wave59_ab_bridge_codressed_scattering"
TARGET = REPO/TARGET_PATH
CHANGES = [
    ('↔ r = w', '↔ r = d'),
    (': w ≤ r', ': r ≤ w'),
    (': r + w = y', ': r + d = y'),
    ('= x :=', '= f x :='),
    ('wall ≤ r + x + y', 'wall > r + x + y'),
    ('r - x - y < wall', 'r - x - y ≥ wall'),
    ('r + y + x :=', 'r - y + x :='),
    (': a < b', ': a > b'),
    (': 0 < q', ': q = 0'),
    ('¬ 2 * (j - j₀) ≤ r', '¬ r < 2 * (j - j₀)'),
    ('floor + curve ≤ 2 * bound', 'floor + curve ≤ bound'),
    ('base < base + shift', 'base > base + shift'),
    ('.2 < limit', '.2 > limit'),
    ('= a q :=', '= q :='),
    ('= q :=', '= a :='),
    ('q + a - b ≤ q + a', 'q + a - b > q + a'),
    ('.1 = el', '.2 = el'),
    ('.2 < limit', '.2 > limit'),
    (': twice = s', ': twice = reflected'),
    (': excess < threshold', ': excess > threshold'),
    ('< 2 * umax :=', '> 2 * umax :='),
    ('floor + 1 < ceiling', 'floor + 2 < ceiling'),
    ('2*p < 2*q', '2*p > 2*q'),
    ('.1 ≠', '.1 ='),
]


def validate_lean(path, namespace, replacements):
    src = path.read_text()
    clean_src = re.sub(r"/-.*?-/", "", src, flags=re.S)
    clean_src = re.sub(r"--[^\n]*", "", clean_src)
    if re.search(r"(?m)^\s*(import|axiom)\b|\b(sorry|admit|unsafe|native_decide)\b", clean_src):
        raise ValueError("Lean source hygiene")
    declarations = list(re.finditer(r"(?m)^(private )?theorem (\S+)", src))
    public = [item[2] for item in declarations if not item[1]]
    if isinstance(replacements, list):
        replacements = dict(zip(public, replacements, strict=True))
    if set(public) != set(replacements):
        raise ValueError("mutation coverage")
    lean = os.environ.get("LEAN") or shutil.which("lean") or (
        Path.home()/".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
    version = subprocess.check_output([lean,"--version"],text=True).strip()
    if "version 4.36.0," not in version:
        raise ValueError("Lean must be 4.36.0")
    label = f"end {namespace}"
    axioms = "\n".join(f"#print axioms {namespace}.{m[2]}" for m in declarations)
    rows = []
    with tempfile.TemporaryDirectory() as tmp:
        source = Path(tmp)/"Forensic.lean"

        def check(content, strict=True):
            source.write_text(content)
            return subprocess.run([lean,"-j1",f"-DwarningAsError={str(strict).lower()}",source],
                                  cwd=tmp,text=True,capture_output=True,timeout=45)

        result = check(src+"\n"+axioms+"\n")
        lines = result.stdout.strip().splitlines()
        if result.returncode or result.stderr or len(lines)!=len(declarations) or any(
            not line.endswith("does not depend on any axioms") for line in lines
        ):
            raise ValueError(f"clean compile / axiom scan: {result.stdout} {result.stderr}")
        for current, following in zip(declarations, declarations[1:]+[None]):
            name = current[2]
            if current[1]:
                continue
            stop = following.start() if following else src.index(label,current.start())
            block = src[current.start():stop]
            before, sep, proof = block.partition(":= by")
            old, new = replacements[name]
            header = before+sep
            if not sep or header.count(old)!=1:
                raise ValueError(f"ambiguous mutation anchor {name}")
            header = header.replace(old,new)
            prefix = src[:current.start()]
            # Positive control: check that the altered signature itself elaborates.
            # The temporary placeholder is used only to typecheck the mutation fixture.
            typecheck = check(prefix+header+"\n  sorry\n"+label+"\n",strict=False)
            if typecheck.returncode:
                raise ValueError(f"mutant statement {name}: {typecheck.stdout}{typecheck.stderr}")
            attempt = check(prefix+header+proof+"\n"+label+"\n")
            diag = attempt.stdout+attempt.stderr
            if not attempt.returncode or "error" not in diag or any(
                token in diag for token in ("unknownIdentifier","unexpected token","unknown tactic")
            ):
                raise ValueError(f"survived mutation {name}: {diag}")
            rows.append(dict(theorem=name, statement_elaborates=True, original_proof_rejected=True,
                             old=old,new=new))
    return dict(public=len(public),all_declarations=len(declarations),axioms=0,
                sha256=sha256(path.read_bytes()).hexdigest(),mutations=rows,lean="4.36.0")


def formal():
    saved = json.loads((TARGET/"results/lean_audit.json").read_bytes())
    changes = {row["theorem"]:(row["old"],row["new"]) for row in saved["mutations"]}
    return dict(target=validate_lean(TARGET/"lean/Wave59ABBridge.lean","Wave59ABBridge",changes),
                independent=validate_lean(HERE/"lean/BridgeAudit.lean","BridgeAudit",CHANGES))


def pins():
    saved = json.loads((TARGET/"results/gigalean_pins.json").read_bytes())
    rows = []
    for expected in saved["records"]:
        repo,path = expected["repo"],expected["path"]
        url = "https://api.gigalean.org/api/v1/decls?"+urlencode(dict(repo=repo,path=path))
        raw = subprocess.check_output(["curl","-fsS","--max-time","25","--retry","2",url])
        doc = json.loads(raw)
        declaration = [
            dict(kind=d["kind"],name=d["name"],signature_sha256=sha256(d["signature"].encode()).hexdigest())
            for d in doc["declarations"]
        ]
        digest=sha256(json.dumps(declaration,sort_keys=True,separators=(",",":"),ensure_ascii=False).encode()).hexdigest()
        assert doc["url"] == f"https://github.com/{repo}/blob/{expected['commit_sha']}/{path}", (path,doc["url"])
        assert (digest,len(declaration)) == (expected["declarations_sha256"],expected["declaration_count"])
        assert all(type(doc[k]) is int and doc[k]==0 for k in ("sorry_count","axiom_count"))
        rows.append(dict(repo=repo,path=path,commit=expected["commit_sha"],declarations=len(declaration),
                         declarations_sha256=digest, live_verified=True))
    return dict(pins=rows,total=sum(r["declarations"] for r in rows),vbm_writes=0)


if __name__=="__main__":
    import sys
    result = {"lean":formal,"pins":pins}[sys.argv[1]]()
    path = HERE/"results"/(sys.argv[1]+".json")
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
