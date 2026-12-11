"""Strictly read-only (0 VBM writes) GigaLean declaration pin harvester and offline verifier."""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess

from verdict import HERE, canonical_bytes, digest, parse, require

RESULTS = HERE / "results"
OUT = RESULTS / "gigalean_pins.json"
ENDPOINT = "https://api.gigalean.org/api/v1/decls"
HEX40 = re.compile(r"^[0-9a-f]{40}$")
HEX64 = re.compile(r"^[0-9a-f]{64}$")

TARGETS: tuple[tuple[str, str, str], ...] = (
    (
        "ricfulop/fuzzy-null-cone-gravity",
        "exploratory/unified_cavity_ii1/unified_cavity_ii1.lean",
        "Palatini-Holst corner quantization and Omega_c radius invariance",
    ),
    (
        "ricfulop/fuzzy-null-cone-gravity",
        "exploratory/wave47_fermionscat_r2_clean_sm48_w261r2/lean/SM48.lean",
        "SM48 pure-Dirac Weyl fermion spectrum",
    ),
    (
        "leanprover-community/physlib",
        "Physlib/Particles/StandardModel/AnomalyCancellation/Basic.lean",
        "Standard Model chiral fermion anomaly cancellation",
    ),
    (
        "leanprover-community/mathlib4",
        "Mathlib/Algebra/Order/Ring/Defs.lean",
        "Ordered ring positivity and strict monotonicity",
    ),
)

PINNED_MANIFEST: dict[str, dict[str, str | int]] = {
    "ricfulop/fuzzy-null-cone-gravity:exploratory/unified_cavity_ii1/unified_cavity_ii1.lean": {
        "head_sha": "8ae4e25ce59094b0a9005e48bd44e8be02d71f3c",
        "declaration_count": 52,
        "declarations_sha256": "9eadcedbc6042dcd954c5e839f0c62c11065a90bcee9440c720b37c842810920",
    },
    "ricfulop/fuzzy-null-cone-gravity:exploratory/wave47_fermionscat_r2_clean_sm48_w261r2/lean/SM48.lean": {
        "head_sha": "8ae4e25ce59094b0a9005e48bd44e8be02d71f3c",
        "declaration_count": 21,
        "declarations_sha256": "cef0a8241c3e64f623122b73bd70411df60f076fdcabdb737f614b1e1a194219",
    },
    "leanprover-community/physlib:Physlib/Particles/StandardModel/AnomalyCancellation/Basic.lean": {
        "head_sha": "75b21373e4186e9ba004fcd09d7dc6b23001565c",
        "declaration_count": 27,
        "declarations_sha256": "1b5a6afa317c431aaeeceaae3bc52759b499d01995c2afa325cbc4dd43a2c68b",
    },
    "leanprover-community/mathlib4:Mathlib/Algebra/Order/Ring/Defs.lean": {
        "head_sha": "c023b122913af98d2d33f8f20ace221de3b6688b",
        "declaration_count": 10,
        "declarations_sha256": "ab03c1f3f344113b8631341577c3f4ce2215fa7ff58c13958a6bbec1cf48b1d0",
    },
}


def _https_get(url: str, **params: str) -> dict:
    cmd = ["curl", "-fsSL", "--max-time", "25", "--get", url]
    for key, val in params.items():
        cmd.extend(["--data-urlencode", f"{key}={val}"])
    return json.loads(subprocess.check_output(cmd))


def _fetch_one(item: tuple[str, str, str]) -> dict:
    repo, path, scope = item
    data = _https_get(ENDPOINT, repo=repo, path=path)
    sha = str(data["head_sha"])
    url = str(data["url"])
    sorry_count = int(data["sorry_count"])
    axiom_count = int(data["axiom_count"])
    require(bool(HEX40.fullmatch(sha)), f"invalid head_sha for {repo}:{path}")
    require(sorry_count == 0 and axiom_count == 0, f"nonzero sorry/axiom for {repo}:{path}")
    decls = [
        {
            "kind": str(d["kind"]),
            "name": str(d["name"]),
            "signature_sha256": sha256(str(d["signature"]).encode("utf-8")).hexdigest(),
        }
        for d in data["declarations"]
    ]
    require(bool(decls), f"empty declaration list for {repo}:{path}")
    return {
        "repo": repo,
        "path": path,
        "scope": scope,
        "head_sha": sha,
        "url": url,
        "sorry_count": sorry_count,
        "axiom_count": axiom_count,
        "declaration_count": len(decls),
        "declarations": decls,
        "declarations_sha256": digest(canonical_bytes(decls)),
    }


def harvest() -> dict:
    stats = _https_get("https://api.gigalean.org/api/v1/stats")
    with ThreadPoolExecutor(max_workers=4) as pool:
        records = list(pool.map(_fetch_one, TARGETS))
    return {
        "mode": "read_only_https_get_only",
        "endpoint": ENDPOINT,
        "vbm_writes_performed": 0,
        "corpus_checked_at_utc": str(stats["checked_at_utc"]),
        "total_pins": len(records),
        "total_declarations": sum(r["declaration_count"] for r in records),
        "total_sorry": sum(r["sorry_count"] for r in records),
        "total_axioms": sum(r["axiom_count"] for r in records),
        "records": records,
    }


def verify_offline(doc: dict) -> dict:
    require(doc.get("mode") == "read_only_https_get_only", "bad mode")
    require(doc.get("endpoint") == ENDPOINT, "bad endpoint")
    require(type(doc.get("vbm_writes_performed")) is int and doc["vbm_writes_performed"] == 0, "vbm writes nonzero")
    records = doc["records"]
    require(type(records) is list and len(records) == len(TARGETS), "pin count mismatch")
    total_decls = 0
    for row, (repo, path, scope) in zip(records, TARGETS, strict=True):
        require(row["repo"] == repo and row["path"] == path and row["scope"] == scope, "pin target mismatch")
        require(bool(HEX40.fullmatch(row["head_sha"])), f"bad head_sha: {path}")
        require(row["url"] == f"https://github.com/{repo}/blob/{row['head_sha']}/{path}", f"bad url: {path}")
        require(type(row["sorry_count"]) is int and row["sorry_count"] == 0, f"sorry nonzero: {path}")
        require(type(row["axiom_count"]) is int and row["axiom_count"] == 0, f"axiom nonzero: {path}")
        decls = row["declarations"]
        require(type(decls) is list and len(decls) == row["declaration_count"] and len(decls) > 0, f"bad decls: {path}")
        for d in decls:
            require(bool(d["name"]) and bool(HEX64.fullmatch(d["signature_sha256"])), f"bad decl entry: {path}")
        calc = digest(canonical_bytes(decls))
        require(row["declarations_sha256"] == calc, f"declarations_sha256 mismatch: {path}")
        pin = PINNED_MANIFEST[f"{repo}:{path}"]
        require(row["head_sha"] == pin["head_sha"], f"pinned head_sha drift: {path}")
        require(len(decls) == pin["declaration_count"], f"pinned decl count drift: {path}")
        require(calc == pin["declarations_sha256"], f"pinned declarations_sha256 drift: {path}")
        total_decls += len(decls)
    require(doc["total_pins"] == len(TARGETS), "total_pins mismatch")
    require(doc["total_declarations"] == total_decls, "total_declarations mismatch")
    require(doc["total_sorry"] == 0 and doc["total_axioms"] == 0, "aggregate sorry/axiom nonzero")
    return doc


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--online", action="store_true")
    args = parser.parse_args()

    if args.check:
        doc = verify_offline(parse(OUT.read_bytes()))
        if args.online:
            live = verify_offline(harvest())
            for s_row, l_row in zip(doc["records"], live["records"], strict=True):
                require(s_row["declarations_sha256"] == l_row["declarations_sha256"],
                        f"live signature drift: {s_row['path']}")
        print(
            f"GigaLean read-only pins verified ({'online+offline' if args.online else 'offline'}): "
            f"{doc['total_pins']} pins, {doc['total_declarations']} declarations, "
            f"0 sorry, 0 axioms, 0 VBM writes."
        )
    else:
        doc = verify_offline(harvest())
        RESULTS.mkdir(exist_ok=True)
        OUT.write_bytes(canonical_bytes(doc))
        print(
            f"GigaLean read-only pins harvested: {doc['total_pins']} pins, "
            f"{doc['total_declarations']} declarations, 0 sorry, 0 axioms, 0 VBM writes."
        )
        for r in doc["records"]:
            print(f"  {r['repo']}:{r['path']} sha={r['head_sha']} decls={r['declaration_count']} dsha={r['declarations_sha256'][:16]}...")


if __name__ == "__main__":
    main()
