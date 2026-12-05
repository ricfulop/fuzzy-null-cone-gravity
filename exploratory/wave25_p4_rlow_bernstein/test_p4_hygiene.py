"""Hygiene and provenance checks for the P4 deliverable folder. Reads files only; no compute.

Contract checked here:
- the frozen design gate and its amendment are byte-identical to their freeze commits (git blob ids);
- the banned token (built from character codes, so this file does not contain it) occurs in no file
  name and no file text, case-insensitively, except one recorded occurrence in the frozen gate's
  cost_estimate prose, which is left unedited because the gate is frozen;
- the run output is pinned by sha256 and is strict JSON (no NaN or Infinity);
- the run output reproduces the gate verdict: PASS, 1500 ladder records, all CERTIFIED, controls match.

Run: python3 -B -m pytest -p no:cacheprovider -W error -q test_p4_hygiene.py
"""
import hashlib
import json
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
TOKEN = "".join(chr(c) for c in (111, 114, 120))
FROZEN_GATE = "design_gate.json"
FROZEN_GATE_BLOB = "c8b6dccbe7373607ef93278cbefabd272f89d8ed"        # freeze commit df515d6
AMENDMENT = "design_gate_amendment_1.json"
AMENDMENT_BLOB = "bacc820bb8ef374c684cb9bfbe3071563587ca9b"           # amendment commit 2eed887
RESULT = "p4_results.json"
RESULT_SHA256 = "542a55dfd9c878122aac3b14e8cf5cfa95b9733e4443b52662ff491f972e7114"
LADDER_KEYS = sorted(["280033/10000", "2801/100", "281/10", "29", "30"])


def _reject_constant(name):
    raise ValueError("non-finite JSON constant: " + name)


def _folder_files():
    return sorted(p for p in HERE.rglob("*") if p.is_file() and "__pycache__" not in p.parts)


def _git_blob_id(path):
    data = path.read_bytes()
    return hashlib.sha1(b"blob " + str(len(data)).encode("ascii") + b"\0" + data).hexdigest()


def test_frozen_gate_and_amendment_are_unchanged():
    assert _git_blob_id(HERE / FROZEN_GATE) == FROZEN_GATE_BLOB
    assert _git_blob_id(HERE / AMENDMENT) == AMENDMENT_BLOB


def test_banned_token_only_in_the_frozen_gate_cost_note():
    hits = {}
    for p in _folder_files():
        rel = p.relative_to(HERE).as_posix()
        if TOKEN in rel.lower():
            hits.setdefault(rel, []).append("file name")
        n = p.read_text(encoding="utf-8", errors="replace").lower().count(TOKEN)
        if n:
            hits.setdefault(rel, []).append(n)
    assert set(hits) <= {FROZEN_GATE}, hits
    if FROZEN_GATE in hits:
        assert hits[FROZEN_GATE] == [1], hits


def test_run_output_is_pinned_and_strict_json():
    data = (HERE / RESULT).read_bytes()
    assert hashlib.sha256(data).hexdigest() == RESULT_SHA256
    json.loads(data.decode("utf-8"), parse_constant=_reject_constant)


def test_run_output_reproduces_the_gate_verdict():
    data = json.loads((HERE / RESULT).read_bytes().decode("utf-8"), parse_constant=_reject_constant)
    assert data["overall"] == "PASS"
    assert data["ladder_all_certified"] is True and data["controls_all_match"] is True
    assert sorted(data["ladder"]) == LADDER_KEYS
    for v in data["ladder"].values():
        recs = v["records"]
        assert len(recs) == 300
        assert sum(r["functional"] == "Q1" for r in recs) == 101
        assert sum(r["functional"] == "Q2" for r in recs) == 199
        assert all(r["verdict"] == "CERTIFIED" for r in recs)
    assert all(c["match"] for c in data["controls"].values())
