"""Read declaration slices using HTTPS GET and compare the digest and pinned SHA."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import subprocess
from urllib.parse import urlencode

BASE = "https://api.gigalean.org/api/v1/"
HERE = Path(__file__).resolve().parent
UPSTREAM = HERE.parents[1]/"exploratory/wave53_b5_regulator_dictionary"


def digest(value):
    return sha256(json.dumps(value, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def get(endpoint, **params):
    query = "?" + urlencode(params) if params else ""
    return json.loads(subprocess.check_output([
        "curl", "--fail", "--silent", "--show-error", "--retry", "2",
        "--max-time", "20", BASE + endpoint + query,
    ]))


def audit_one(pin):
    data = get("decls", repo=pin["repo"], path=pin["path"])
    declarations = [
        dict(name=str(row["name"]), kind=str(row["kind"]),
             signature_sha256=sha256(str(row["signature"]).encode()).hexdigest())
        for row in data["declarations"]
    ]
    keys = dict(sha=data["head_sha"], declaration_count=len(declarations),
                declarations_sha256=digest(declarations), sorry_count=data["sorry_count"],
                axiom_count=data["axiom_count"], url=data["url"])
    return dict(repo=pin["repo"], path=pin["path"], **keys,
                sha_matches=keys["sha"] == pin["sha"],
                declarations_match=keys["declarations_sha256"] == pin["declarations_sha256"],
                missing_or_altered_declarations=len({digest(d) for d in pin["declarations"]}
                                                   - {digest(d) for d in declarations}),
                new_or_altered_declarations=len({digest(d) for d in declarations}
                                               - {digest(d) for d in pin["declarations"]}),
                record=pin | keys | dict(declarations=declarations, theorem_names=[
                    d["name"] for d in declarations if d["kind"] in ("lemma", "theorem")]))


def audit():
    pins = json.loads((UPSTREAM/"results/gigalean_crossref.json").read_text())
    snapshot = get("stats")
    with ThreadPoolExecutor(max_workers=4) as pool:
        rows = list(pool.map(audit_one,pins["records"]))
    return dict(endpoint=BASE+"decls", mode="read_only_get_only", vbm_writes_performed=0,
                index_checked_at=snapshot["checked_at_utc"],
                totals=dict(files=len(rows), declarations=sum(r["declaration_count"] for r in rows),
                            sorries=sum(r["sorry_count"] for r in rows),
                            custom_axioms=sum(r["axiom_count"] for r in rows),
                            sha_matches=sum(r["sha_matches"] for r in rows),
                            digest_matches=sum(r["declarations_match"] for r in rows)),
                rows=rows)


if __name__ == "__main__":
    print(json.dumps(audit(),sort_keys=True,indent=2))
