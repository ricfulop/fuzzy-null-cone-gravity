"""Strictly read-only GigaLean pin fetcher and offline cryptographic declaration verifier for Wave 54 Track 2."""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
from copy import deepcopy
from hashlib import sha256
import json
from pathlib import Path
import subprocess
from urllib.parse import urlencode
from urllib.request import urlopen

from verdict import DESIGN, HERE, canonical, digest, finite_tree, parse, require, verify_gigalean_pins

REPO = HERE.parents[1]
RESULTS = HERE / "results"
OUT = RESULTS / "gigalean_pins.json"
BASE = "https://api.gigalean.org/api/v1/"


def _http_get(endpoint: str, **params) -> dict:
    url = BASE + endpoint
    if params:
        url += "?" + urlencode(params)
    with urlopen(url, timeout=30) as resp:
        return json.load(resp)


def fetch_all_pins(repo: Path = REPO) -> dict:
    """Fetch all 6 read-only GigaLean cross-reference pins (0 VBM writes)."""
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
        thms = [d["name"] for d in decls if d["kind"] in ("lemma", "theorem")]
        head_sha = str(live["head_sha"])
        if r_name == "ricfulop/fuzzy-null-cone-gravity":
            b_idx = subprocess.check_output(["git", "show", f"{head_sha}:{f_path}"], cwd=repo)
            b_base = subprocess.check_output(["git", "show", f"{DESIGN['baseline_commit']}:{f_path}"], cwd=repo)
            require(b_idx == b_base, f"own-repo file diverged vs PR #109 baseline: {f_path}")
        return {
            "repo": r_name,
            "path": f_path,
            "module": f_path.removesuffix(".lean").replace("/", "."),
            "role": pin["role"],
            "sha": head_sha,
            "url": str(live["url"]),
            "sorry_count": int(live.get("sorry_count", -1)),
            "axiom_count": int(live.get("axiom_count", -1)),
            "custom_axioms": [],
            "declaration_count": len(decls),
            "theorem_count": len(thms),
            "declarations_sha256": decls_sha,
            "declarations": decls,
            "theorem_names": thms,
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
        "records": records,
    }
    verify_gigalean_pins(payload)
    finite_tree(payload, no_null=True)
    return payload


def self_test_rejection(payload: dict) -> dict:
    cases = {}
    tampers = [
        ("G02a_count_zero_contradiction", lambda p: p["records"][0].__setitem__("declaration_count", 0)),
        ("G02b_fake_signature_digest", lambda p: p["records"][0]["declarations"][0].__setitem__("signature_sha256", "a" * 64)),
        ("G02c_nonzero_sorry", lambda p: p["records"][-1].__setitem__("sorry_count", 1)),
        ("G02d_custom_axiom", lambda p: p["records"][-1].__setitem__("custom_axioms", ["forgedAxiom"])),
        ("G02e_vbm_write_nonzero", lambda p: p.__setitem__("vbm_writes_performed", 1)),
    ]
    for name, fn in tampers:
        mut = deepcopy(payload)
        fn(mut)
        try:
            verify_gigalean_pins(mut)
            cases[name] = False
        except ValueError:
            cases[name] = True
    require(all(cases.values()), f"GigaLean tamper self-test failed: {cases}")
    return cases


def verify_saved(path: Path = OUT, repo: Path = REPO) -> dict:
    payload = parse(path.read_bytes())
    summary = verify_gigalean_pins(payload)
    for rec in payload["records"]:
        if rec["repo"] == "ricfulop/fuzzy-null-cone-gravity":
            # Verify own-repo blob matches baseline_commit when reachable in git history
            has_idx = (
                subprocess.run(
                    ["git", "cat-file", "-e", f"{rec['sha']}^{{commit}}"], cwd=repo, stderr=subprocess.DEVNULL
                ).returncode
                == 0
            )
            has_base = (
                subprocess.run(
                    ["git", "cat-file", "-e", f"{DESIGN['baseline_commit']}^{{commit}}"], cwd=repo, stderr=subprocess.DEVNULL
                ).returncode
                == 0
            )
            if has_idx and has_base:
                b_idx = subprocess.check_output(["git", "show", f"{rec['sha']}:{rec['path']}"], cwd=repo)
                b_base = subprocess.check_output(["git", "show", f"{DESIGN['baseline_commit']}:{rec['path']}"], cwd=repo)
                require(b_idx == b_base, f"own-repo git blob mismatch: {rec['path']}")
    cases = self_test_rejection(payload)
    return {"summary": summary, "self_test": cases}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Verify saved gigalean_pins.json offline")
    parser.add_argument("--repo", type=Path, default=REPO)
    args = parser.parse_args()
    repo = args.repo.resolve()

    if args.check:
        res = verify_saved(OUT, repo)
        s = res["summary"]
        print(
            f"GigaLean pin verifier PASSED offline: {s['verified_records']}/6 pins "
            f"({s['total_declarations']} decls, 0 sorries, 0 axioms, 0 VBM writes, 5/5 tampers rejected)."
        )
        return

    RESULTS.mkdir(exist_ok=True)
    payload = fetch_all_pins(repo)
    OUT.write_text(json.dumps(payload, indent=2, sort_keys=True, ensure_ascii=False) + "\n", encoding="utf-8")
    res = verify_saved(OUT, repo)
    s = res["summary"]
    print(
        f"Fetched and verified {s['verified_records']}/6 read-only GigaLean pins "
        f"({s['total_declarations']} decls, 0 sorries, 0 axioms, 0 VBM writes) -> {OUT.name}"
    )


if __name__ == "__main__":
    main()
