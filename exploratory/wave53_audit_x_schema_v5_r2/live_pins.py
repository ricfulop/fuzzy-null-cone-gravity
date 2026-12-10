"""Independently compare the archived declaration slices with live GET responses."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import subprocess
from urllib.parse import urlencode
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
TARGET = REPO / "exploratory/wave53_hardening_schema_v5_r2"
API = "https://api.gigalean.org/api/v1/"


def load(path):
    return json.loads(path.read_bytes())


def get(endpoint, params=None):
    suffix = "?" + urlencode(params) if params else ""
    with urlopen(API + endpoint + suffix, timeout=35) as response:
        return json.load(response)


def blob_id(commit, path):
    proc = subprocess.run(
        ["git", "rev-parse", "--verify", f"{commit}:{path}"],
        cwd=REPO, capture_output=True, text=True,
    )
    return proc.stdout.strip() if proc.returncode == 0 else None


def compare(archive):
    repo, path = archive["repo"], archive["path"]
    row = {"repo": repo, "path": path, "archived_head": archive["sha"],
           "archived_status": archive["head_status"], "pinned_head": archive["pinned_head_sha"]}
    try:
        payload = get("decls", {"repo": repo, "path": path})
        indexed = payload["head_sha"]
        signatures = [
            { "kind": decl["kind"], "name": decl["name"],
              "signature_sha256": sha256(decl["signature"].encode("utf-8")).hexdigest() }
            for decl in payload["declarations"]
        ]
        digest = sha256(json.dumps(
            signatures, sort_keys=True, separators=(",", ":"), ensure_ascii=True, allow_nan=False,
        ).encode("ascii")).hexdigest()
        matches = sum(
            a == b for a, b in zip(signatures, archive["declarations"])
        )
        names = [entry["name"] for entry in signatures if entry["kind"] in ("lemma", "theorem")]
        axioms = [entry["name"] for entry in signatures if entry["kind"] == "axiom"]
        content_match = (
            digest == archive["declarations_sha256"]
            and matches == len(signatures) == archive["declaration_count"]
            and names == archive["theorem_names"] and axioms == archive["custom_axioms"] == []
            and type(payload["sorry_count"]) is int and payload["sorry_count"] == archive["sorry_count"] == 0
            and type(payload["axiom_count"]) is int and payload["axiom_count"] == archive["axiom_count"] == 0
        )
        exact = indexed == row["pinned_head"]
        status = "exact" if exact else ("advanced_signature_preserved" if content_match else "signature_drift")
        row.update(live_head=indexed, live_status=status, declarations=len(signatures),
                   declaration_matches=matches, live_digest=digest, archive_digest=archive["declarations_sha256"],
                   sorry_count=payload["sorry_count"], axiom_count=payload["axiom_count"],
                   theorem_names_match=names == archive["theorem_names"], content_match=content_match,
                   same_archived_head=indexed == archive["sha"], same_archived_status=status == archive["head_status"],
                   live_url_match=payload["url"] == f"https://github.com/{repo}/blob/{indexed}/{path}")
        if repo == "ricfulop/fuzzy-null-cone-gravity":
            base = load(TARGET / "design_gate.json")["baseline_commit"]
            ids = [blob_id(commit, path) for commit in (indexed, row["pinned_head"], base)]
            row["own_git_blobs"] = ids
            row["own_blob_identity"] = None not in ids and len(set(ids)) == 1
    except (OSError, KeyError, TypeError, ValueError) as exc:
        row.update(error=type(exc).__name__, content_match=False)
        if hasattr(exc, "code"):
            row["http_status"] = exc.code
    return row


def run():
    stats = get("stats")
    archive = load(TARGET / "results/gigalean_pins_v5.json")
    with ThreadPoolExecutor(max_workers=4) as pool:
        rows = list(pool.map(compare, archive["records"]))
    return {
        "source": API + "decls", "method": "GET", "vbm_writes": 0,
        "index_checked_at_utc": stats["checked_at_utc"],
        "records": rows, "pins_matched": sum(r["content_match"] for r in rows),
        "declarations_matched": sum(r.get("declaration_matches", 0) for r in rows),
        "exact_heads": sum(r.get("live_status") == "exact" for r in rows),
        "advanced_heads": sum(r.get("live_status") == "advanced_signature_preserved" for r in rows),
        "archived_heads_matched": sum(r.get("same_archived_head", False) for r in rows),
        "archived_statuses_matched": sum(r.get("same_archived_status", False) for r in rows),
        "own_identity_matched": sum(r.get("own_blob_identity", False) for r in rows),
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True))
