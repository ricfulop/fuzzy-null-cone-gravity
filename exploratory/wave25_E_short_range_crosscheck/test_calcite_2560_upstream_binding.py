"""Pins for calcite #2560 at 59b5c98: the twenty evaluated source ID/path pairs bind to the pinned upstream bytes on
every geometry field, and swapping the two KS_74_4_04 provenance paths is rejected by the ID binding alone.

Read-only. The evaluated files are read from git at 59b5c98 and hashed against the values the probe pins; the raw
upstream handoffs are the scratch bytes pinned below. No launches, no spend.
"""

from __future__ import annotations

import copy
import hashlib
import json
import re
import subprocess
from collections import Counter
from functools import lru_cache
from pathlib import Path

LANE = Path(__file__).resolve().parent
EVAL_COMMIT = "59b5c98c08a9f459918e2a3d4a25635c475a1784"
B2_DIR = "exploratory/wave25_B2_ks_pfv_chirality"
SCRATCH = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4")
BRIDGE = SCRATCH / "wave25-B1b-moritz-trilayer-screen-2026-12-04" / "sl4z_bridge_ks74_4_04.json"
RAW = {
    "B1": (
        SCRATCH / "wave25-B1-ks-geom-fi-screen-2026-12-04" / "b1_to_b2_handoff.json",
        "142e3ff76f154ac7cb28faf4210bbea83fded77785b698a1e6d3461862aacd1b",
    ),
    "B1b": (
        SCRATCH / "wave25-B1b-moritz-trilayer-screen-2026-12-04" / "b1b_to_b2_handoff.json",
        "bbb78f428d014a9a4d165ef5c48e52717ee0a07c2ded032a8f68343068faf1c8",
    ),
}
EVALUATED = {
    "B1": (
        "b1_handoff_evaluated.json",
        "dcd33c18268fd10d19fae780bfc87a3fa5b194427b7e77146e5ad191066ac4f3",
    ),
    "B1b": (
        "b1b_handoff_evaluated.json",
        "b72cf93d0bcaef67a7077be952fa8c427f3faca8fa7f4730902777b03f4a9f0b",
    ),
}
PATH_RE = re.compile(r"^candidates\[(\d+)\](\.f0_o7_disjoint_mark)?$")
TEXT_FIELDS = ("primal_fan_sha256", "target_ray", "S_type")


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


@lru_cache(maxsize=None)
def evaluated_bytes(label: str) -> bytes:
    name, _ = EVALUATED[label]
    return subprocess.run(
        ["git", "-C", str(LANE), "show", f"{EVAL_COMMIT}:{B2_DIR}/{name}"],
        check=True,
        capture_output=True,
    ).stdout


@lru_cache(maxsize=None)
def evaluated(label: str) -> dict:
    return json.loads(evaluated_bytes(label))


@lru_cache(maxsize=None)
def raw(label: str) -> dict:
    return json.loads(RAW[label][0].read_bytes())


def canonical_vertex_hash(rec: dict) -> str:
    # Same construction as the B2 producer's vertex-hash ID (reproduce.py:37-42 at 59b5c98).
    verts = sorted(tuple(int(x) for x in v) for v in rec["dual_vertices_M"])
    digest = hashlib.sha256(repr(verts).encode("utf-8")).hexdigest()[:12]
    return f"ks_h{int(rec['h11'])}_{int(rec['h21'])}_{digest}"


def ints(value) -> tuple:
    if isinstance(value, str):
        value = json.loads(value)
    return tuple(int(x) for x in value)


def upstream_parity(rec: dict):
    # B1 records keep parity_t under recommended_orientifold; B1b records and the bridge keep it at the top level.
    if "parity_t" in rec:
        return rec["parity_t"]
    return (rec.get("recommended_orientifold") or {}).get("parity_t")


def resolve(raw_label: str, path: str) -> dict:
    if ":" in path:
        name, key = path.split(":", 1)
        assert name == BRIDGE.name, f"unexpected bridge file in {path!r}"
        return json.loads(BRIDGE.read_bytes())[key]
    match = PATH_RE.match(path)
    assert match, f"unrecognised provenance path {path!r}"
    cand = raw(raw_label)["candidates"][int(match.group(1))]
    return cand["f0_o7_disjoint_mark"] if match.group(2) else cand


def binding_failures(rec: dict, row: dict, rid: str) -> list[str]:
    mark = row["b1_mark_key"]
    failures = []
    if rec.get("id") != rid:
        failures.append(f"id {rec.get('id')!r} != {rid!r}")
    recomputed = canonical_vertex_hash(rec)
    if recomputed != mark["b2_vertex_hash_id"]:
        failures.append(f"vertex hash {recomputed} != evaluated {mark['b2_vertex_hash_id']}")
    if row["b2_vertex_hash_id"] != mark["b2_vertex_hash_id"]:
        failures.append("row-level hash != mark-level hash")
    if "b2_vertex_hash_id" in rec and rec["b2_vertex_hash_id"] != recomputed:
        failures.append("stored upstream hash != recomputed")
    for field in TEXT_FIELDS:
        if str(rec[field]) != str(mark[field]):
            failures.append(f"{field} differs")
    parity = upstream_parity(rec)
    if parity is None:
        failures.append("parity_t absent upstream")
    elif ints(parity) != ints(mark["parity_t"]):
        failures.append("parity_t differs")
    for field in ("h11", "h21"):
        if int(rec[field]) != int(row[field]):
            failures.append(f"{field} differs")
    return failures


def pairs(label: str, rows: list[dict]) -> list[tuple]:
    out = []
    for row in rows:
        for rid, path in zip(row["source_record_ids"], row["source_provenance_paths"], strict=True):
            origin = "bridge" if ":" in path else label
            failures = binding_failures(resolve(label, path), row, rid)
            out.append((origin, row["polytope_id"], rid, path, failures))
    return out


@lru_cache(maxsize=None)
def all_pairs() -> tuple:
    return tuple(pairs("B1", evaluated("B1")["results"]) + pairs("B1b", evaluated("B1b")["results"]))


def test_pinned_bytes_are_the_handoffs_the_evaluated_files_name():
    for label, (path, pinned) in RAW.items():
        assert sha256_bytes(path.read_bytes()) == pinned
        assert evaluated(label)["source_handoff_sha256"] == pinned
    for label, (_, pinned) in EVALUATED.items():
        assert sha256_bytes(evaluated_bytes(label)) == pinned


def test_all_twenty_pairs_bind_on_every_geometry_field():
    results = all_pairs()
    assert len(results) == 20
    assert Counter(origin for origin, *_ in results) == {"B1": 9, "B1b": 10, "bridge": 1}
    assert [r for r in results if r[4]] == []


def test_b1_parity_t_lives_under_recommended_orientifold():
    b1 = [p for p in all_pairs() if p[0] == "B1"]
    assert len(b1) == 9
    for _, _, _, path, _ in b1:
        rec = resolve("B1", path)
        assert "parity_t" not in rec
        assert "parity_t" in rec["recommended_orientifold"]


def test_swapping_the_two_ks_74_4_04_provenance_paths_is_rejected_by_the_id_alone():
    base = next(r for r in evaluated("B1b")["results"] if r["polytope_id"] == "KS_74_4_04")
    control = [
        binding_failures(resolve("B1b", path), base, rid)
        for rid, path in zip(base["source_record_ids"], base["source_provenance_paths"], strict=True)
    ]
    assert control == [[], []]

    swapped = copy.deepcopy(base)
    swapped["source_provenance_paths"].reverse()
    swapped["b1_mark_provenance"]["source_provenance_paths"].reverse()
    assert swapped["b1_mark_provenance"]["source_provenance_paths"] == swapped["source_provenance_paths"]
    assert swapped["source_record_ids"] == base["source_record_ids"]
    for rid, path in zip(swapped["source_record_ids"], swapped["source_provenance_paths"], strict=True):
        failures = binding_failures(resolve("B1b", path), swapped, rid)
        assert len(failures) == 1 and failures[0].startswith("id "), failures


def test_binding_fails_on_a_flipped_vertex_and_on_a_wrong_id():
    row = next(r for r in evaluated("B1b")["results"] if r["polytope_id"] == "KS_74_4_05")
    rid, path = row["source_record_ids"][0], row["source_provenance_paths"][0]
    rec = copy.deepcopy(resolve("B1b", path))
    assert binding_failures(rec, row, rid) == []
    rec["dual_vertices_M"][0][0] += 1
    assert any(f.startswith("vertex hash") for f in binding_failures(rec, row, rid))
    assert any(f.startswith("id ") for f in binding_failures(resolve("B1b", path), row, "KS_74_4_05_WRONG"))
