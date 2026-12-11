"""Strictly read-only GigaLean pin fetcher and offline verifier (0 VBM writes)."""
from __future__ import annotations

import argparse
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
from urllib.parse import urlencode

from verdict import HERE, canonical, digest, dump_json, finite_tree, parse, require

RESULTS = HERE / "results"
OUT = RESULTS / "gigalean_pins.json"
BASE_URL = "https://api.gigalean.org/api/v1/"
HEX40_RE = re.compile(r"^[a-f0-9]{40}$")
HEX64_RE = re.compile(r"^[a-f0-9]{64}$")

PIN_SPECS = (
    {
        "repo": "leanprover-community/physlib",
        "path": "Physlib/Relativity/LorentzGroup/Basic.lean",
        "role": "lorentz_group_foundation",
    },
    {
        "repo": "leanprover-community/physlib",
        "path": "Physlib/Relativity/LorentzGroup/Rotations.lean",
        "role": "so3_rotation_subgroup",
    },
    {
        "repo": "leanprover-community/physlib",
        "path": "Physlib/QuantumMechanics/Operators/EssentiallySelfAdjoint.lean",
        "role": "unbounded_self_adjoint_operator_domain",
    },
    {
        "repo": "TauCetiProject/TauCeti",
        "path": "TauCeti/Analysis/Matrix/SpectralMeasure/Basic.lean",
        "role": "matrix_spectral_measure_trace",
    },
)


def _http_get(endpoint: str, **params: str) -> dict:
    url = BASE_URL + endpoint
    if params:
        url += "?" + urlencode(params)
    raw = subprocess.check_output(["curl", "-fsSL", "--max-time", "30", url])
    return json.loads(raw)


def fetch_pins() -> dict[str, object]:
    stats = _http_get("stats")
    records = []
    for spec in PIN_SPECS:
        live = _http_get("decls", repo=spec["repo"], path=spec["path"])
        decls = [
            {
                "kind": str(d["kind"]),
                "name": str(d["name"]),
                "line": int(d["line"]),
                "signature_sha256": sha256(str(d["signature"]).encode("utf-8")).hexdigest(),
            }
            for d in live["declarations"]
        ]
        decls_sha = digest(canonical(decls))
        records.append({
            "repo": spec["repo"],
            "path": spec["path"],
            "role": spec["role"],
            "head_sha": str(live["head_sha"]),
            "url": str(live["url"]),
            "sorry_count": int(live["sorry_count"]),
            "axiom_count": int(live["axiom_count"]),
            "declaration_count": len(decls),
            "declarations_sha256": decls_sha,
            "declarations": decls,
        })

    payload = {
        "mode": "read_only_http_get_only",
        "vbm_writes_performed": 0,
        "endpoint": BASE_URL + "decls",
        "corpus_stats": {
            "checked_at_utc": str(stats["checked_at_utc"]),
            "lean4_total_files": int(stats["lean4_total_files"]),
            "total_repositories": int(stats["total_repositories"]),
            "total_formalized_papers": int(stats["total_formalized_papers"]),
        },
        "summary": {
            "pins_checked": len(records),
            "total_declarations": sum(r["declaration_count"] for r in records),
            "sorry_total": sum(r["sorry_count"] for r in records),
            "axiom_total": sum(r["axiom_count"] for r in records),
        },
        "records": records,
    }
    verify_pins_payload(payload)
    finite_tree(payload, no_null=True)
    return payload


def verify_pins_payload(payload: object) -> dict[str, int]:
    require(type(payload) is dict, "gigalean payload must be dict")
    require(payload.get("mode") == "read_only_http_get_only", "invalid gigalean mode")
    require(type(payload.get("vbm_writes_performed")) is int and payload["vbm_writes_performed"] == 0, "nonzero VBM writes")
    require(payload.get("endpoint") == BASE_URL + "decls", "unexpected gigalean endpoint")

    records = payload.get("records")
    require(type(records) is list and len(records) == len(PIN_SPECS), "pin record count mismatch")
    expected_pairs = [(s["repo"], s["path"], s["role"]) for s in PIN_SPECS]
    actual_pairs = [(r["repo"], r["path"], r["role"]) for r in records]
    require(actual_pairs == expected_pairs, "pin spec list mismatch")

    total_decls = 0
    sorry_total = 0
    axiom_total = 0
    for rec in records:
        require(bool(HEX40_RE.fullmatch(rec["head_sha"])), f"bad head_sha: {rec['head_sha']}")
        require(
            rec["url"] == f"https://github.com/{rec['repo']}/blob/{rec['head_sha']}/{rec['path']}",
            f"url/head_sha mismatch: {rec['url']}",
        )
        require(type(rec["sorry_count"]) is int and rec["sorry_count"] == 0, f"sorry_count nonzero in {rec['path']}")
        require(type(rec["axiom_count"]) is int and rec["axiom_count"] == 0, f"axiom_count nonzero in {rec['path']}")
        decls = rec["declarations"]
        require(type(decls) is list and len(decls) > 0, f"empty declarations in {rec['path']}")
        require(type(rec["declaration_count"]) is int and rec["declaration_count"] == len(decls), "declaration_count mismatch")
        for d in decls:
            require(bool(HEX64_RE.fullmatch(d["signature_sha256"])), "bad signature_sha256")
            require(d["kind"] != "axiom", f"axiom declaration found: {d['name']}")
        recomputed = digest(canonical(decls))
        require(recomputed == rec["declarations_sha256"], f"declarations_sha256 mismatch in {rec['path']}")
        total_decls += len(decls)
        sorry_total += rec["sorry_count"]
        axiom_total += rec["axiom_count"]

    summ = payload["summary"]
    require(summ["pins_checked"] == len(records), "summary pins_checked mismatch")
    require(summ["total_declarations"] == total_decls, "summary total_declarations mismatch")
    require(summ["sorry_total"] == sorry_total == 0, "summary sorry_total mismatch")
    require(summ["axiom_total"] == axiom_total == 0, "summary axiom_total mismatch")
    return {
        "pins_checked": len(records),
        "total_declarations": total_decls,
        "sorry_total": sorry_total,
        "axiom_total": axiom_total,
        "vbm_writes": 0,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Offline verify saved gigalean_pins.json")
    args = parser.parse_args()

    if args.check:
        payload = parse(OUT.read_bytes())
        summ = verify_pins_payload(payload)
        print(
            f"GigaLean pins --check PASSED offline: {summ['pins_checked']} pins, "
            f"{summ['total_declarations']} decls, sorry={summ['sorry_total']}, "
            f"axioms={summ['axiom_total']}, vbm_writes={summ['vbm_writes']}."
        )
        return

    RESULTS.mkdir(exist_ok=True)
    payload = fetch_pins()
    OUT.write_bytes(dump_json(payload))
    summ = verify_pins_payload(parse(OUT.read_bytes()))
    print(
        f"GigaLean live read-only pins verified: {summ['pins_checked']} pins, "
        f"{summ['total_declarations']} decls, sorry=0, axioms=0, vbm_writes=0 -> {OUT.name}"
    )


if __name__ == "__main__":
    main()
