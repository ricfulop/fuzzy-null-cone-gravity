"""Direct Lean compiler checks and read-only verification of live declaration pins."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from urllib.parse import urlencode
from urllib.request import Request, urlopen

from audit_target import HERE, TARGET, save

API = "https://api.gigalean.org/api/v1/"


def get(endpoint, **params):
    url = API+endpoint
    if params:
        url += "?"+urlencode(params)
    with urlopen(Request(url,method="GET"),timeout=25) as response:
        return json.load(response)


def live_pins(target):
    design = json.loads((target/"design_gate.json").read_text())
    stats = get("stats")

    def fetch(pin):
        live = get("decls",repo=pin["repo"],path=pin["path"])
        declarations = [
            {"kind":d["kind"],"name":d["name"],
             "signature_sha256":sha256(d["signature"].encode()).hexdigest()}
            for d in live["declarations"]
        ]
        encoded = json.dumps(declarations,sort_keys=True,separators=(",",":")).encode()
        result = {"repo":pin["repo"],"path":pin["path"],"role":pin["role"],
                  "head_sha":live["head_sha"],"pinned_head_sha":pin["head_sha"],
                  "sha256":sha256(encoded).hexdigest(),"pinned_sha256":pin["declarations_sha256"],
                  "declaration_count":len(declarations),"sorry_count":live["sorry_count"],
                  "axiom_count":live["axiom_count"],
                  "custom_axioms":[d["name"] for d in declarations if d["kind"]=="axiom"],
                  "theorems":sum(d["kind"] in ("lemma","theorem") for d in declarations)}
        expected_url = f"https://github.com/{pin['repo']}/blob/{live['head_sha']}/{pin['path']}"
        result["url_matches"] = live["url"]==expected_url
        result["declarations_match"] = (
            result["sha256"]==result["pinned_sha256"] and len(declarations)==pin["declaration_count"]
            and result["theorems"]==pin["theorem_count"]
        )
        result["head_matches"] = result["head_sha"]==result["pinned_head_sha"]
        result["verified"] = (
            result["declarations_match"] and result["head_matches"] and result["url_matches"]
            and result["sorry_count"]==result["axiom_count"]==0 and not result["custom_axioms"]
        )
        return result
    with ThreadPoolExecutor(max_workers=4) as pool:
        rows = list(pool.map(fetch,design["gigalean_pins"]))
    return {"mode":"read_only_get_only","vbm_writes_performed":0,
            "checked_at_utc":stats["checked_at_utc"],"rows":rows,
            "verified":sum(r["verified"] for r in rows),
            "declaration_count":sum(r["declaration_count"] for r in rows),
            "declaration_digests_matching":sum(r["declarations_match"] for r in rows),
            "entropy_verified":sum(r["verified"] and r["role"]=="b4b_entropy_pin" for r in rows),
            "sorry_count":sum(r["sorry_count"] for r in rows),
            "axiom_count":sum(r["axiom_count"] for r in rows)}


def lean_binary():
    return os.environ.get("LEAN_BIN") or shutil.which("lean") or next(
        Path.home().glob(".elan/toolchains/*v4.36.0/bin/lean")
    )


def compile_lean(path):
    return subprocess.run([lean_binary(),"-j1","-DwarningAsError=true",path.name],cwd=path.parent,
                          capture_output=True,text=True,check=False)


def lean_check(path, mutations=False):
    version = subprocess.check_output([lean_binary(),"--version"],text=True)
    if "version 4.36.0," not in version:
        raise RuntimeError("Lean 4.36.0 required")
    source = path.read_text()
    result = compile_lean(path)
    if result.returncode or result.stderr:
        raise RuntimeError(result.stdout+result.stderr)
    axioms = re.findall(r"'([^']+)' does not depend on any axioms",result.stdout)
    claims = list(re.finditer(r"^theorem\s+(\w+)\b(.*?)(?=\n\n|\Z)",source,re.M|re.S))
    names = [x[1] for x in claims]
    assert sorted(name.rsplit(".",1)[-1] for name in axioms)==sorted(names)
    assert not re.search(r"^\s*import\b|\bsorry\b|\badmit\b",source,re.M)
    rows = [{"name":match[1],"line":source[:match.start()].count("\n")+1,
             "statement":match[2].split(":=",1)[0].strip()} for match in claims]
    for row in rows:
        row["parameters"] = not row["statement"].startswith(":")
    killed = []
    if mutations:
        with TemporaryDirectory() as td:
            trial = Path(td)/path.name
            for claim in claims:
                # The certificate defines a distinct false conclusion for every
                # theorem. Keep the original proof term and require a local failure.
                old = claim[0]
                split = old.index(" := ")
                forged = old[:split].replace(" = true", " = false") + old[split:]
                assert old != forged
                trial.write_text(source[:claim.start()]+forged+source[claim.end():])
                proc = compile_lean(trial)
                assert proc.returncode!=0 and "error:" in proc.stdout+proc.stderr
                killed.append(claim[1])
    return {"version":"4.36.0","theorems":len(names),"theorem_statements":rows,
            "external_imports":0,"warnings":0,"sorry":0,"axioms":[],
            "source_sha256":sha256(path.read_bytes()).hexdigest(),
            "semantic_mutations_killed":len(killed),"mutations_killed":killed}


if __name__=="__main__":
    target = HERE.parents[1]/TARGET
    if sys.argv[1]=="pins":
        save("live_pins",live_pins(target))
    elif sys.argv[1]=="target":
        save("target_lean",lean_check(target/"lean/Wave53HardeningB4.lean"))
    else:
        save("audit_lean",lean_check(HERE/"lean/Wave53XHardeningB4Audit.lean",mutations=True))
