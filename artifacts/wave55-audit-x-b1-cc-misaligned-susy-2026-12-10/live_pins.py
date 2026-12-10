"""Read-only live GigaLean check against independent frozen declaration hashes."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
from urllib.parse import urlencode
import subprocess

from prepare_inputs import get,W54


def canonical(data):
    return json.dumps(data,sort_keys=True,separators=(",",":"),ensure_ascii=False).encode()


def check(pin):
    endpoint="https://api.gigalean.org/api/v1/decls"
    url=endpoint+"?"+urlencode(dict(repo=pin["repo"],path=pin["path"]))
    r=json.loads(subprocess.check_output(["curl","--silent","--show-error","--fail","--max-time","25","--request","GET",url]))
    declarations=[dict(kind=d["kind"],name=d["name"],
                       signature_sha256=sha256(d["signature"].encode()).hexdigest())
                  for d in r["declarations"]]
    digest=sha256(canonical(declarations)).hexdigest()
    thms=sum(d["kind"] in {"lemma","theorem"} for d in declarations)
    return dict(path=pin["path"],repo=pin["repo"],frozen_head=pin["head_sha"],live_head=r["head_sha"],
                matches_head=r["head_sha"]==pin["head_sha"],
                declarations=len(declarations),theorems=thms,digest=digest,
                matches_digest=digest==pin["declarations_sha256"],
                sorries=r.get("sorry_count"),axioms=r.get("axiom_count"),
                expected_declarations=pin["declaration_count"],expected_theorems=pin["theorem_count"])


if __name__=="__main__":
    pins=json.loads(get(W54+"design_gate.json"))["gigalean_pins"]
    with ThreadPoolExecutor(max_workers=3) as pool:
        rows=list(pool.map(check,pins))
    matches=sum(r["matches_head"] and r["matches_digest"] and r["sorries"]==r["axioms"]==0
                and r["declarations"]==r["expected_declarations"] and r["theorems"]==r["expected_theorems"] for r in rows)
    out=dict(gets=len(rows),vbm_writes=0,verified=matches,declarations=sum(r["declarations"] for r in rows),records=rows)
    (Path(__file__).parent/"results/live_pins.json").write_text(json.dumps(out,indent=2)+"\n")
    print(matches,out["declarations"])
