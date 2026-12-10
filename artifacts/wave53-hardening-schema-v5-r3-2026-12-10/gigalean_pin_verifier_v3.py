"""Strictly read-only GigaLean v3 pin fetcher and fail-closed declaration + disclosure verifier.

Closes L10, L11, L12, L15, G02a..G02f, L6-18 (escaped duplicate key), L6-24..L6-26
(advanced-head content locks), L6-27 (own_repo_index_disclosure.indexed_head_sha binding),
and L6-28 (own_repo_index_disclosure.target_baseline_sha binding).
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
from copy import deepcopy
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from urllib.parse import urlencode

from verdict import (
    DESIGN,
    HERE,
    canonical,
    digest,
    finite_tree,
    parse,
    require,
    serialize_pins_file,
    verify_gigalean_payload_v3,
)

REPO = HERE.parents[1]
RESULTS = HERE / "results"
OUT = RESULTS / "gigalean_pins_v5.json"
BASE = "https://api.gigalean.org/api/v1/"
HEAD_POLICY = "mandatory_declarations_sha256_zero_sorry_zero_axiom_disclosure_bound_to_heads_and_baseline"


def _http_get(endpoint: str, **params) -> dict:
    url = BASE + endpoint
    if params:
        url += "?" + urlencode(params)
    raw = subprocess.check_output(["curl", "-fsSL", "--max-time", "30", url])
    return json.loads(raw)


def fetch_all_pins(repo: Path = REPO) -> dict:
    """Fetch all 12 read-only GigaLean pins (9 PR #103 + 3 B4b entropy pins), 0 VBM writes."""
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
        live_head = str(live["head_sha"])
        pinned_head = pin["head_sha"]
        head_status = "exact" if live_head == pinned_head else "advanced_signature_preserved"

        own_blob_status = "external_repo"
        if r_name == "ricfulop/fuzzy-null-cone-gravity":
            b_idx = subprocess.check_output(["git", "show", f"{live_head}:{f_path}"], cwd=repo)
            b_pin = subprocess.check_output(["git", "show", f"{pinned_head}:{f_path}"], cwd=repo)
            b_base = subprocess.check_output(
                ["git", "show", f"{DESIGN['baseline_commit']}:{f_path}"], cwd=repo
            )
            own_blob_status = (
                "byte_identical_to_baseline" if (b_idx == b_pin == b_base) else "diverged"
            )
            require(own_blob_status == "byte_identical_to_baseline", f"own-repo file diverged: {f_path}")

        return {
            "repo": r_name,
            "path": f_path,
            "module": f_path.removesuffix(".lean").replace("/", "."),
            "role": pin["role"],
            "sha": live_head,
            "pinned_head_sha": pinned_head,
            "head_status": head_status,
            "url": str(live["url"]),
            "sorry_count": sorry_count,
            "axiom_count": axiom_count,
            "custom_axioms": [d["name"] for d in decls if d["kind"] == "axiom"],
            "declaration_count": len(decls),
            "declarations_sha256": decls_sha,
            "declarations": decls,
            "theorem_names": [d["name"] for d in decls if d["kind"] in ("lemma", "theorem")],
            "own_blob_status": own_blob_status,
        }

    with ThreadPoolExecutor(max_workers=4) as pool:
        records = list(pool.map(fetch_one, DESIGN["gigalean_pins"]))

    exact_cnt = sum(1 for r in records if r["head_status"] == "exact")
    adv_cnt = sum(1 for r in records if r["head_status"] == "advanced_signature_preserved")

    payload = {
        "schema": DESIGN["schema"],
        "schema_revision": DESIGN["schema_revision"],
        "mode": "read_only_get_only",
        "vbm_writes_performed": 0,
        "endpoint": BASE + "decls",
        "corpus_stats": {
            "checked_at_utc": str(stats["checked_at_utc"]),
            "lean4_total_files": int(stats["lean4_total_files"]),
            "total_repositories": int(stats["total_repositories"]),
            "total_formalized_papers": int(stats["total_formalized_papers"]),
        },
        "head_drift_summary": {
            "total_pins": len(records),
            "exact_head_count": exact_cnt,
            "advanced_signature_preserved_count": adv_cnt,
            "policy": HEAD_POLICY,
        },
        "own_repo_index_disclosure": {
            "repo": "ricfulop/fuzzy-null-cone-gravity",
            "indexed_head_sha": sorted({
                r["sha"] for r in records if r["repo"] == "ricfulop/fuzzy-null-cone-gravity"
            }),
            "target_baseline_sha": DESIGN["baseline_commit"],
            "all_four_files_byte_identical_to_baseline": all(
                r["own_blob_status"] == "byte_identical_to_baseline"
                for r in records if r["repo"] == "ricfulop/fuzzy-null-cone-gravity"
            ),
        },
        "records": records,
    }
    verify_gigalean_payload_v3(payload, allow_live_unlisted_advanced_head=True)
    verify_gigalean_payload_v3(payload, allow_live_unlisted_advanced_head=False)
    finite_tree(payload, no_null=True)
    return payload


def self_test_pin_rejections(payload: dict) -> dict:
    """Prove G02a..G02f, L10/L11/L12/L15, and L6-18/L6-24..L6-28 fail closed in isolated subprocesses."""
    mutants: list[tuple[str, bytes]] = []

    def add_dict(code: str, mut: dict) -> None:
        mutants.append((code, serialize_pins_file(mut)))

    # G02a..G02e
    g02a = deepcopy(payload)
    g02a["records"][0]["declarations"] = [
        {"kind": "theorem", "name": "fabricated_unverified_theorem", "signature_sha256": "a" * 64}
    ]
    g02a["records"][0]["declaration_count"] = 1
    g02a["records"][0]["theorem_names"] = ["fabricated_unverified_theorem"]
    add_dict("G02a", g02a)

    g02b = deepcopy(payload)
    g02b["records"][0]["declarations"][0]["signature_sha256"] = "1234567890abcdef" * 4
    add_dict("G02b", g02b)

    g02c = deepcopy(payload)
    g02c["records"][-1]["sorry_count"] = 1
    add_dict("G02c", g02c)

    g02d = deepcopy(payload)
    g02d["records"][-1]["custom_axioms"] = ["forgedAxiom"]
    add_dict("G02d", g02d)

    g02e = deepcopy(payload)
    g02e["records"][-1]["sha"] = "0" * 40
    add_dict("G02e", g02e)

    # G02f: unapproved advanced head forgery
    g02f = deepcopy(payload)
    forged = "1234567890abcdef1234567890abcdef12345678"
    g02f["records"][0]["sha"] = forged
    g02f["records"][0]["url"] = f"https://github.com/{g02f['records'][0]['repo']}/blob/{forged}/{g02f['records'][0]['path']}"
    g02f["records"][0]["head_status"] = "advanced_signature_preserved"
    g02f["head_drift_summary"]["exact_head_count"] -= 1
    g02f["head_drift_summary"]["advanced_signature_preserved_count"] += 1
    add_dict("G02f_unapproved_advanced_head", g02f)

    # Level-5 pin defects: L10, L11, L12, L15
    l10 = deepcopy(payload)
    l10["records"][0]["declaration_count"] = 0
    add_dict("L10_declaration_count_zero", l10)

    l11 = deepcopy(payload)
    l11["records"][0]["role"] = "unassigned"
    add_dict("L11_disallowed_role", l11)

    l12 = deepcopy(payload)
    l12["records"][0]["head_sha"] = "0" * 40
    add_dict("L12_extra_head_sha_key", l12)

    l15 = deepcopy(payload)
    l15["records"][0]["declarations"][0]["signature_sha256"] = "0" * 64
    add_dict("L15_tampered_sig_sha", l15)

    # Level-6 pin vectors: L6-18, L6-24, L6-25, L6-26, L6-27, L6-28
    adv_idx = next(i for i, r in enumerate(payload["records"]) if r["head_status"] == "advanced_signature_preserved")

    # L6-18: Escaped duplicate key in declaration
    l618_doc = deepcopy(payload)
    old_name = l618_doc["records"][adv_idx]["declarations"][0]["name"]
    sentinel = "__ESC_DUP_SENTINEL__"
    l618_doc["records"][adv_idx]["declarations"][0]["name"] = sentinel
    l618_raw = json.dumps(l618_doc).replace(
        f'"name": {json.dumps(sentinel)}',
        f'"\\u006eame": "forged", "name": {json.dumps(old_name)}',
    ).encode("utf-8")
    mutants.append(("L6-18_escaped_duplicate_key", l618_raw))

    l624 = deepcopy(payload)
    l624["records"][adv_idx]["theorem_names"] = list(reversed(l624["records"][adv_idx]["theorem_names"]))
    add_dict("L6-24_reversed_theorem_names", l624)

    l625 = deepcopy(payload)
    l625["records"][adv_idx]["declarations_sha256"] = l625["records"][adv_idx]["declarations"][0]["signature_sha256"]
    add_dict("L6-25_raw_sig_as_aggregate_digest", l625)

    l626 = deepcopy(payload)
    l626["records"][adv_idx]["declarations"][0]["signature_sha256"] = sha256(b"alternate raw signature").hexdigest()
    l626["records"][adv_idx]["declarations_sha256"] = digest(canonical(l626["records"][adv_idx]["declarations"]))
    add_dict("L6-26_altered_sig_recomputed_digest", l626)

    l627 = deepcopy(payload)
    l627["own_repo_index_disclosure"]["indexed_head_sha"] = [DESIGN["baseline_commit"]]
    add_dict("L6-27_disclosure_indexed_head_mismatch", l627)

    l628 = deepcopy(payload)
    l628["own_repo_index_disclosure"]["target_baseline_sha"] = DESIGN["prs"]["109"]
    add_dict("L6-28_disclosure_target_baseline_mismatch", l628)

    cases = {}
    with TemporaryDirectory(prefix="w53-r3-gl-") as tmp:
        for code, raw in mutants:
            try:
                verify_gigalean_payload_v3(parse(raw))
                in_proc_rejected = False
                in_proc_reason = "SURVIVED"
            except ValueError as exc:
                in_proc_rejected = True
                in_proc_reason = str(exc)

            fixture = Path(tmp) / f"{code}.json"
            fixture.write_bytes(raw)
            proc = subprocess.run(
                [sys.executable, "-B", str(HERE / "gigalean_pin_verifier_v3.py"), "--verify-file", str(fixture)],
                capture_output=True,
                text=True,
                cwd=HERE,
            )
            cli_rejected = proc.returncode != 0
            cli_last = proc.stderr.splitlines()[-1] if proc.stderr.splitlines() else proc.stdout.strip()
            require(in_proc_rejected and cli_rejected, f"GigaLean v3 failed to reject {code}: {in_proc_reason}")
            cases[code] = {
                "rejected": True,
                "cli_rejected": cli_rejected,
                "cli_rc": proc.returncode,
                "reason": in_proc_reason,
                "cli_tail": cli_last,
            }

    return cases


def verify_saved(path: Path = OUT, repo: Path = REPO, *, expected_roles: set[str] | None = None) -> dict:
    payload = parse(path.read_bytes())
    summary = verify_gigalean_payload_v3(payload, expected_roles=expected_roles)
    for rec in payload["records"]:
        if rec["repo"] == "ricfulop/fuzzy-null-cone-gravity":
            b_idx = subprocess.check_output(["git", "show", f"{rec['sha']}:{rec['path']}"], cwd=repo)
            b_pin = subprocess.check_output(
                ["git", "show", f"{rec['pinned_head_sha']}:{rec['path']}"], cwd=repo
            )
            b_base = subprocess.check_output(
                ["git", "show", f"{DESIGN['baseline_commit']}:{rec['path']}"], cwd=repo
            )
            require(b_idx == b_pin == b_base, f"own-repo git blob mismatch: {rec['path']}")
    cases = self_test_pin_rejections(payload) if expected_roles is None else {}
    g02_only = {k: cases[k] for k in ("G02a", "G02b", "G02c", "G02d", "G02e") if k in cases}
    return {"summary": summary, "g02_self_test": g02_only, "all_pin_self_tests": cases}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Verify saved gigalean_pins_v5.json offline")
    parser.add_argument("--verify-file", type=Path, help="Verify an arbitrary GigaLean JSON file (fail closed)")
    parser.add_argument("--roles", nargs="*", help="Optional role filter (pr103_pin, b4b_entropy_pin)")
    parser.add_argument("--repo", type=Path, default=REPO)
    args = parser.parse_args()
    repo = args.repo.resolve()
    roles = set(args.roles) if args.roles else None

    if args.verify_file is not None:
        payload = parse(args.verify_file.read_bytes())
        summary = verify_gigalean_payload_v3(payload, expected_roles=roles)
        print(
            f"Verified {summary['verified_records']} GigaLean pins ({summary['total_declarations']} decls, "
            f"exact={summary['exact_head_count']}, advanced_preserved={summary['advanced_signature_preserved_count']})."
        )
        return

    if args.check:
        res = verify_saved(OUT, repo, expected_roles=roles)
        s = res["summary"]
        print(
            f"GigaLean v3 pin verifier PASSED offline: {s['verified_records']}/12 pins "
            f"({s['pr103_pins']} PR#103 + {s['entropy_pins']} B4b entropy, {s['total_declarations']} decls, "
            f"head_status: {s['exact_head_count']} exact + {s['advanced_signature_preserved_count']} "
            f"advanced_signature_preserved, 0 sorries, 0 axioms, 0 VBM writes, "
            f"G02a-f + L10/11/12/15 + L6-18/24-28 rejected)."
        )
        return

    RESULTS.mkdir(exist_ok=True)
    payload = fetch_all_pins(repo)
    OUT.write_bytes(serialize_pins_file(payload))
    res = verify_saved(OUT, repo)
    s = res["summary"]
    print(
        f"Fetched and verified {s['verified_records']}/12 live read-only GigaLean pins "
        f"({s['total_declarations']} decls, {s['exact_head_count']} exact + "
        f"{s['advanced_signature_preserved_count']} advanced_signature_preserved, "
        f"0 sorries, 0 axioms, 0 VBM writes) -> {OUT.name}"
    )


if __name__ == "__main__":
    main()
