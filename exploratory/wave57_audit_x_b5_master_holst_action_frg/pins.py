"""Verify target declaration receipts against the live, read-only index."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from urllib.parse import urlencode
import subprocess

ENDPOINT = "https://api.gigalean.org/api/v1/"


def get(resource, params=None):
    url = ENDPOINT + resource
    if params:
        url += "?" + urlencode(params)
    raw = subprocess.check_output([
        "curl", "-sS", "--proto", "=https", "--max-time", "25", "--get",
        "--write-out", "\n%{http_code}", url,
    ])
    body, status = raw.rsplit(b"\n", 1)
    return int(status), json.loads(body)


def verify_pin(pin):
    status, current = get("decls", {"repo": pin["repo"], "path": pin["path"]})
    declarations = [
        {"kind": row["kind"], "name": row["name"],
         "signature_sha256": sha256(row["signature"].encode()).hexdigest()}
        for row in current["declarations"]
    ]
    canonical = json.dumps(declarations, sort_keys=True, indent=2) + "\n"
    actual = {
        "status": status, "path": pin["path"], "head_sha": current["head_sha"],
        "count": len(declarations), "sorry": current["sorry_count"],
        "axioms": current["axiom_count"],
        "digest": sha256(canonical.encode()).hexdigest(),
    }
    actual["matches"] = (
        status == 200 and declarations == pin["declarations"]
        and actual["digest"] == pin["declarations_sha256"]
        and actual["head_sha"] == pin["head_sha"]
        and actual["count"] == pin["declaration_count"]
        and actual["sorry"] == actual["axioms"] == 0
    )
    return actual


def audit_pins(receipt):
    status, stats = get("stats")
    with ThreadPoolExecutor(max_workers=4) as pool:
        records = list(pool.map(verify_pin, receipt["records"]))
    return {
        "stats_status": status, "catalog_time": stats.get("checked_at_utc"),
        "total": sum(row["count"] for row in records), "records": records,
        "vbm_writes": 0,
    }


if __name__ == "__main__":
    from pathlib import Path

    target = Path(__file__).resolve().parents[2] / "exploratory/wave57_b5_master_holst_action_frg"
    print(json.dumps(audit_pins(json.loads((target / "results/gigalean_pins.json").read_bytes())),
                     indent=2, sort_keys=True))
