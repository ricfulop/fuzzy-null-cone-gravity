"""Strictly read-only (0 VBM writes) api.gigalean.org cross-reference harvester and offline/online auditor."""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
from urllib.parse import urlencode
from urllib.request import urlopen

from verdict import GATE, HERE, canonical, digest, parse, require

REPO = HERE.parents[1]
RESULTS = HERE / "results"
OUT = RESULTS / "gigalean_crossref.json"
BASE = "https://api.gigalean.org/api/v1/"
HEX40 = re.compile(r"^[0-9a-f]{40}$")
HEX64 = re.compile(r"^[0-9a-f]{64}$")

# Pinned manifest of live-verified declaration digests (enforced in --check to close G02)
PINNED_MANIFEST: dict[str, dict[str, str | int]] = {
    "leanprover-community/mathlib4:Mathlib/Analysis/InnerProductSpace/Projection/Basic.lean": {
        "sha": "4ff82958b7858075a295783dd7afde928a214438",
        "declaration_count": 88,
        "declarations_sha256": "6f52dffef513935a5e584293561cc7201fc3a46763b94aafb166dc83871581ee",
    },
    "AxiomMath/AreaLaw2D:AreaLawForMathlib/Analysis/Matrix/OrthogonalProjection.lean": {
        "sha": "7768136b2e90d736e5de25a6d857b2ea4fdea7b2",
        "declaration_count": 4,
        "declarations_sha256": "5a2775d8b1ed105ae1af9055daaad61e3030a0005addc8c212cf197a65471ef6",
    },
    "AxiomMath/DedekindZetaZeroFree:DedekindZetaZeroFree/HarmonicAnalysis/Fourier/SphericalHarmonics/LegendreBeta.lean": {
        "sha": "15f9d0d31f2336fbc38f8c111e8d3b46e337bfe4",
        "declaration_count": 10,
        "declarations_sha256": "472eccccc7fdc198867fbf1f1abb6448cdab11be4a16143970f919a65716d59e",
    },
    "leanprover-community/physlib:Physlib/Particles/StandardModel/AnomalyCancellation/Basic.lean": {
        "sha": "7e0bd142f6b8a8cb93a262a176659e99affa052e",
        "declaration_count": 27,
        "declarations_sha256": "b4ec8d6e77ae7dd602854ce32e40075f5a40eec545fad6ea1aff5c9547920e6e",
    },
    "ricfulop/fuzzy-null-cone-gravity:paper1/lean4/lean4_path2_uv_completion.lean": {
        "sha": "b2ac9714176dbbc3a8415a0509b8a2edc3650be9",
        "declaration_count": 8,
        "declarations_sha256": "e4c1e55f1403420d4ebcc360542445b8ddef1d1736471550f70f610a2878d477",
    },
    "ricfulop/fuzzy-null-cone-gravity:exploratory/unified_cavity_ii1/unified_cavity_ii1.lean": {
        "sha": "b2ac9714176dbbc3a8415a0509b8a2edc3650be9",
        "declaration_count": 52,
        "declarations_sha256": "9198c42efba228e4bfe3cd6cc2b1ddb5e1371eb38ec98d77e3f11b94b35575de",
    },
    "ricfulop/fuzzy-null-cone-gravity:exploratory/wave47_fermionscat_r2_clean_sm48_w261r2/lean/SM48.lean": {
        "sha": "b2ac9714176dbbc3a8415a0509b8a2edc3650be9",
        "declaration_count": 21,
        "declarations_sha256": "047249b11ebfa65f571200eaa2c072727337b0bd384a87a6c87b5989e34e51a3",
    },
    "ricfulop/fuzzy-null-cone-gravity:exploratory/wave51_horizon_page_5pt_r3/lean/Wave51R3.lean": {
        "sha": "b2ac9714176dbbc3a8415a0509b8a2edc3650be9",
        "declaration_count": 111,
        "declarations_sha256": "8d007215759b1ffbf390dcc82f2bbca902d031d8d84a09f519b516cd85529940",
    },
}


def _get(endpoint: str, **params) -> dict:
    url = BASE + endpoint
    if params:
        url += "?" + urlencode(params)
    with urlopen(url, timeout=30) as resp:
        return json.load(resp)


def fetch_record(target: tuple[str, str], repo_root: Path) -> dict:
    repo_name, file_path = target
    data = _get("decls", repo=repo_name, path=file_path)
    decls = [
        {
            "name": str(d["name"]),
            "kind": str(d["kind"]),
            "signature_sha256": sha256(str(d["signature"]).encode()).hexdigest(),
        }
        for d in data["declarations"]
    ]
    sha = str(data["head_sha"])
    sorry_count = int(data.get("sorry_count", -1))
    axiom_count = int(data.get("axiom_count", -1))
    require(sorry_count == 0, f"nonzero sorry_count in {repo_name}:{file_path}: {sorry_count}")
    require(axiom_count == 0, f"nonzero axiom_count in {repo_name}:{file_path}: {axiom_count}")

    own_local_status = "external_repo"
    if repo_name == "ricfulop/fuzzy-null-cone-gravity":
        b_idx = subprocess.check_output(["git", "show", f"{sha}:{file_path}"], cwd=repo_root)
        b_base = subprocess.check_output(
            ["git", "show", f"{GATE['baseline_commit']}:{file_path}"], cwd=repo_root
        )
        own_local_status = "byte_identical_to_baseline" if b_idx == b_base else "changed_since_index_sha"

    return {
        "repo": repo_name,
        "path": file_path,
        "module": file_path.removesuffix(".lean").replace("/", "."),
        "sha": sha,
        "url": str(data["url"]),
        "sorry_count": sorry_count,
        "axiom_count": axiom_count,
        "declaration_count": len(decls),
        "declarations": decls,
        "declarations_sha256": digest(canonical(decls)),
        "theorem_names": [d["name"] for d in decls if d["kind"] in ("lemma", "theorem")],
        "own_local_status": own_local_status,
    }


def harvest(repo_root: Path = REPO) -> dict:
    stats = _get("stats")
    targets = [tuple(pair) for pair in GATE["gigalean_targets"]]
    with ThreadPoolExecutor(max_workers=4) as pool:
        records = list(pool.map(lambda t: fetch_record(t, repo_root), targets))
    return {
        "mode": "read_only_get_only",
        "vbm_writes_performed": 0,
        "endpoint": BASE + "decls",
        "corpus_stats_snapshot": {
            "checked_at_utc": str(stats["checked_at_utc"]),
            "lean4_total_files": int(stats["lean4_total_files"]),
            "total_repositories": int(stats["total_repositories"]),
            "total_formalized_papers": int(stats["total_formalized_papers"]),
            "mit_cba_lean_files": int(stats["mit_cba_lean_files"]),
        },
        "total_records": len(records),
        "total_declarations": sum(r["declaration_count"] for r in records),
        "records": records,
    }


def verify_offline(data: dict, repo_root: Path = REPO) -> None:
    require(data.get("mode") == "read_only_get_only", "GigaLean mode mismatch")
    require(data.get("vbm_writes_performed") == 0, "GigaLean vbm_writes must be 0")
    require(data.get("endpoint") == BASE + "decls", "GigaLean endpoint mismatch")
    targets = [tuple(pair) for pair in GATE["gigalean_targets"]]
    records = data["records"]
    require([(r["repo"], r["path"]) for r in records] == targets, "GigaLean target list mismatch")
    require(data.get("total_records") == len(targets), "total_records mismatch")
    require(data.get("total_declarations") == sum(len(r["declarations"]) for r in records), "total_declarations mismatch")

    for row in records:
        key = f"{row['repo']}:{row['path']}"
        require(row["sorry_count"] == 0 and row["axiom_count"] == 0, f"sorry/axiom nonzero: {key}")
        sha = row["sha"]
        require(bool(HEX40.fullmatch(sha)), f"bad sha: {key}")
        require(row["url"] == f"https://github.com/{row['repo']}/blob/{sha}/{row['path']}", f"bad url: {key}")
        require(row["module"] == row["path"].removesuffix(".lean").replace("/", "."), f"bad module: {key}")
        decls = row["declarations"]
        require(decls and row["declaration_count"] == len(decls), f"bad decl count: {key}")
        for d in decls:
            require(bool(d["name"]) and bool(HEX64.fullmatch(d["signature_sha256"])), f"bad decl entry: {key}")
        calc_sha = digest(canonical(decls))
        require(row["declarations_sha256"] == calc_sha, f"declarations_sha256 mismatch: {key}")
        require(
            row["theorem_names"] == [d["name"] for d in decls if d["kind"] in ("lemma", "theorem")],
            f"theorem_names mismatch: {key}",
        )
        if PINNED_MANIFEST:
            pin = PINNED_MANIFEST.get(key)
            require(pin is not None, f"unpinned target: {key}")
            require(sha == pin["sha"], f"pinned sha drift: {key}")
            require(calc_sha == pin["declarations_sha256"], f"pinned declarations_sha256 drift (G02 guard): {key}")
            require(len(decls) == pin["declaration_count"], f"pinned decl count drift: {key}")
        if row["repo"] == "ricfulop/fuzzy-null-cone-gravity":
            raw = subprocess.check_output(
                ["git", "show", f"{GATE['baseline_commit']}:{row['path']}"], cwd=repo_root
            ).decode()
            code_only = re.sub(r"/-.*?-/", "", raw, flags=re.S)
            code_only = re.sub(r"--[^\n]*", "", code_only)
            require(not re.search(r"\bsorry\b", code_only), f"local sorry found in {key}")


def verify_online(saved: dict, repo_root: Path = REPO) -> None:
    live = harvest(repo_root)
    for s_row, l_row in zip(saved["records"], live["records"], strict=True):
        key = f"{s_row['repo']}:{s_row['path']}"
        require(l_row["sorry_count"] == 0 and l_row["axiom_count"] == 0, f"live sorry/axiom: {key}")
        require(s_row["declarations_sha256"] == l_row["declarations_sha256"], f"live signature drift: {key}")
        require(s_row["sha"] == l_row["sha"], f"live head_sha drift: {key}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Offline verification against pinned manifest")
    parser.add_argument("--online", action="store_true", help="Live read-only verification against api.gigalean.org")
    parser.add_argument("--repo", type=Path, default=REPO)
    args = parser.parse_args()
    repo_root = args.repo.resolve()

    if args.check:
        saved = parse(OUT.read_bytes())
        verify_offline(saved, repo_root)
        if args.online:
            verify_online(saved, repo_root)
        print(
            f"GigaLean read-only crossref verified ({'online+offline' if args.online else 'offline'}): "
            f"{saved['total_records']} files, {saved['total_declarations']} declarations, 0 sorries, 0 VBM writes"
        )
    else:
        data = harvest(repo_root)
        verify_offline(data, repo_root)
        RESULTS.mkdir(exist_ok=True)
        OUT.write_bytes((json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n").encode())
        print(
            f"GigaLean harvested: {data['total_records']} files, {data['total_declarations']} declarations, 0 sorries, 0 VBM writes"
        )
        for r in data["records"]:
            print(f"  {r['repo']}:{r['path']} sha={r['sha']} decls={r['declaration_count']} dsha={r['declarations_sha256']}")


if __name__ == "__main__":
    main()
