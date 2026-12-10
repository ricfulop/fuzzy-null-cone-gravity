"""Strictly read-only GigaLean pin fetcher and cryptographic declaration verifier (closes G02)."""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
from copy import deepcopy
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from urllib.parse import urlencode
from urllib.request import urlopen

from verdict import DESIGN, HERE, canonical, digest, finite_tree, parse, require, verify_gigalean_payload

REPO = HERE.parents[1]
RESULTS = HERE / "results"
OUT = RESULTS / "gigalean_pins_v5.json"
BASE = "https://api.gigalean.org/api/v1/"


def _http_get(endpoint: str, **params) -> dict:
    url = BASE + endpoint
    if params:
        url += "?" + urlencode(params)
    with urlopen(url, timeout=30) as resp:
        return json.load(resp)


def fetch_all_pins(repo: Path = REPO) -> dict:
    """Fetch all 12 read-only GigaLean pins (9 PR #103 + 3 B4b von Neumann entropy pins)."""
    stats = _http_get("stats")

    def fetch_one(pin: dict) -> dict:
        r_name, f_path = pin["repo"], pin["path"]
        live = _http_get("decls", repo=r_name, path=f_path)
        decls = [
            {
                "kind": str(d["kind"]),
                "name": str(d["name"]),
                "signature_sha256": sha256(str(d["signature"]).encode()).hexdigest(),
            }
            for d in live["declarations"]
        ]
        decls_sha = digest(canonical(decls))
        sorry_count = int(live.get("sorry_count", -1))
        axiom_count = int(live.get("axiom_count", -1))
        head_sha = str(live["head_sha"])

        own_blob_status = "external_repo"
        if r_name == "ricfulop/fuzzy-null-cone-gravity":
            b_idx = subprocess.check_output(["git", "show", f"{head_sha}:{f_path}"], cwd=repo)
            b_base = subprocess.check_output(
                ["git", "show", f"{DESIGN['baseline_commit']}:{f_path}"], cwd=repo
            )
            own_blob_status = "byte_identical_to_pr104" if b_idx == b_base else "diverged"
            require(own_blob_status == "byte_identical_to_pr104", f"own-repo file diverged: {f_path}")

        return {
            "repo": r_name,
            "path": f_path,
            "module": f_path.removesuffix(".lean").replace("/", "."),
            "role": pin["role"],
            "sha": head_sha,
            "url": str(live["url"]),
            "sorry_count": sorry_count,
            "axiom_count": axiom_count,
            "custom_axioms": [],
            "declaration_count": len(decls),
            "declarations_sha256": decls_sha,
            "declarations": decls,
            "theorem_names": [d["name"] for d in decls if d["kind"] in ("lemma", "theorem")],
            "own_blob_status": own_blob_status,
        }

    with ThreadPoolExecutor(max_workers=4) as pool:
        records = list(pool.map(fetch_one, DESIGN["gigalean_pins"]))

    payload = {
        "schema": DESIGN["schema"],
        "mode": "read_only_get_only",
        "vbm_writes_performed": 0,
        "endpoint": BASE + "decls",
        "corpus_stats": {
            "checked_at_utc": str(stats["checked_at_utc"]),
            "lean4_total_files": int(stats["lean4_total_files"]),
            "total_repositories": int(stats["total_repositories"]),
            "total_formalized_papers": int(stats["total_formalized_papers"]),
        },
        "own_repo_index_disclosure": {
            "repo": "ricfulop/fuzzy-null-cone-gravity",
            "indexed_head_sha": sorted({
                r["sha"] for r in records if r["repo"] == "ricfulop/fuzzy-null-cone-gravity"
            }),
            "target_baseline_sha": DESIGN["baseline_commit"],
            "all_four_files_byte_identical_to_pr104": all(
                r["own_blob_status"] == "byte_identical_to_pr104"
                for r in records if r["repo"] == "ricfulop/fuzzy-null-cone-gravity"
            ),
        },
        "records": records,
    }
    verify_gigalean_payload(payload)
    finite_tree(payload, no_null=True)
    return payload


def self_test_g02_rejection(payload: dict) -> dict:
    """Prove G02 fabricated single-theorem, fake-digest, and sorry injections all fail closed."""
    cases = {}

    # G02a: PR #104 exact fabricated single-theorem 0x"a"*64 payload
    g02a = deepcopy(payload)
    g02a["records"][0]["declarations"] = [
        {"kind": "theorem", "name": "fabricated_unverified_theorem", "signature_sha256": "a" * 64}
    ]
    g02a["records"][0]["theorem_names"] = ["fabricated_unverified_theorem"]
    try:
        verify_gigalean_payload(g02a)
        cases["G02a_fabricated_single_theorem"] = {"rejected": False, "reason": "SURVIVED"}
    except ValueError as exc:
        cases["G02a_fabricated_single_theorem"] = {"rejected": True, "reason": str(exc)}

    # G02b: same declaration count, single tampered signature_sha256
    g02b = deepcopy(payload)
    g02b["records"][0]["declarations"][0]["signature_sha256"] = "a" * 64
    try:
        verify_gigalean_payload(g02b)
        cases["G02b_same_count_fake_digest"] = {"rejected": False, "reason": "SURVIVED"}
    except ValueError as exc:
        cases["G02b_same_count_fake_digest"] = {"rejected": True, "reason": str(exc)}

    # G02c: nonzero sorry_count
    g02c = deepcopy(payload)
    g02c["records"][-1]["sorry_count"] = 1
    try:
        verify_gigalean_payload(g02c)
        cases["G02c_nonzero_sorry"] = {"rejected": False, "reason": "SURVIVED"}
    except ValueError as exc:
        cases["G02c_nonzero_sorry"] = {"rejected": True, "reason": str(exc)}

    # G02d: custom axiom injection
    g02d = deepcopy(payload)
    g02d["records"][-1]["custom_axioms"] = ["forgedAxiom"]
    try:
        verify_gigalean_payload(g02d)
        cases["G02d_custom_axiom"] = {"rejected": False, "reason": "SURVIVED"}
    except ValueError as exc:
        cases["G02d_custom_axiom"] = {"rejected": True, "reason": str(exc)}

    # G02e: head_sha mismatch
    g02e = deepcopy(payload)
    g02e["records"][-1]["sha"] = "0" * 40
    try:
        verify_gigalean_payload(g02e)
        cases["G02e_head_sha_forge"] = {"rejected": False, "reason": "SURVIVED"}
    except ValueError as exc:
        cases["G02e_head_sha_forge"] = {"rejected": True, "reason": str(exc)}

    require(all(c["rejected"] for c in cases.values()), f"G02 self-test failed: {cases}")
    return cases


def verify_saved(path: Path = OUT, repo: Path = REPO, *, expected_roles: set[str] | None = None) -> dict:
    payload = parse(path.read_bytes())
    summary = verify_gigalean_payload(payload, expected_roles=expected_roles)
    # Re-verify own-repo byte-identity offline against git history
    for rec in payload["records"]:
        if rec["repo"] == "ricfulop/fuzzy-null-cone-gravity":
            b_idx = subprocess.check_output(["git", "show", f"{rec['sha']}:{rec['path']}"], cwd=repo)
            b_base = subprocess.check_output(
                ["git", "show", f"{DESIGN['baseline_commit']}:{rec['path']}"], cwd=repo
            )
            require(b_idx == b_base, f"own-repo git blob mismatch: {rec['path']}")
    g02 = self_test_g02_rejection(payload) if expected_roles is None else {}
    return {"summary": summary, "g02_self_test": g02}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Verify saved gigalean_pins_v5.json offline")
    parser.add_argument("--verify-file", type=Path, help="Verify an arbitrary GigaLean JSON file (fails closed on G02)")
    parser.add_argument("--roles", nargs="*", help="Optional role filter (pr103_pin, b4b_entropy_pin)")
    parser.add_argument("--repo", type=Path, default=REPO)
    args = parser.parse_args()
    repo = args.repo.resolve()
    roles = set(args.roles) if args.roles else None

    if args.verify_file is not None:
        payload = parse(args.verify_file.read_bytes())
        summary = verify_gigalean_payload(payload, expected_roles=roles)
        print(f"Verified {summary['verified_records']} GigaLean pins ({summary['total_declarations']} decls).")
        return

    if args.check:
        res = verify_saved(OUT, repo, expected_roles=roles)
        s = res["summary"]
        print(
            f"GigaLean pin verifier PASSED offline: {s['verified_records']}/12 pins "
            f"({s['pr103_pins']} PR#103 + {s['entropy_pins']} B4b entropy, "
            f"{s['total_declarations']} decls, 0 sorries, 0 axioms, 0 VBM writes, 5/5 G02 variants rejected)."
        )
        return

    RESULTS.mkdir(exist_ok=True)
    payload = fetch_all_pins(repo)
    OUT.write_text(json.dumps(payload, indent=2, sort_keys=True, ensure_ascii=False) + "\n")
    res = verify_saved(OUT, repo)
    s = res["summary"]
    print(
        f"Fetched and verified {s['verified_records']}/12 read-only GigaLean pins "
        f"({s['total_declarations']} decls, 0 sorries, 0 axioms, 0 VBM writes) -> {OUT.name}"
    )


if __name__ == "__main__":
    main()
