"""Tests for the lane B stage 0 census (wave 25).

Every test runs offline. The live census is run by reproduce.py. Here the
range reader is checked against a fake server, the counting is checked on
synthetic Parquet files, and the handoff is checked for tampering.
"""

from __future__ import annotations

import copy
import json
import os
import re
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

import census_stage0 as cs

HERE = Path(cs.HERE)
HEX64 = re.compile(r"^[0-9a-f]{64}$")


def _strict_load(path: Path):
    def refuse(constant):
        raise ValueError("non-RFC-8259 constant %s" % constant)

    with open(path, "r", encoding="utf-8") as handle:
        return json.load(handle, parse_constant=refuse)


def _write_parquet(path: Path, pairs, with_h12: bool = True) -> None:
    columns = {
        "h11": pa.array([p[0] for p in pairs], type=pa.int32()),
        "vertex_count": pa.array([5] * len(pairs), type=pa.int32()),
    }
    if with_h12:
        columns["h12"] = pa.array([p[1] for p in pairs], type=pa.int32())
    pq.write_table(pa.table(columns), str(path))


def _census_local(path: Path) -> dict:
    with open(path, "rb") as handle:
        return cs.census_of(handle)


# ---- range reader: the guard against a full download -------------------------


class _FakeResponse:
    def __init__(self, status, body):
        self.status = status
        self._body = body

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def read(self):
        return self._body


def test_range_reader_refuses_a_plain_200_response(monkeypatch):
    monkeypatch.setattr(cs.urllib.request, "urlopen", lambda req, timeout=None: _FakeResponse(200, b"x" * 10))
    reader = cs.RangeReader("https://example.invalid/file.parquet", size=100)
    with pytest.raises(RuntimeError, match="refused"):
        reader.readinto(bytearray(10))


def test_range_reader_refuses_a_short_partial_response(monkeypatch):
    monkeypatch.setattr(cs.urllib.request, "urlopen", lambda req, timeout=None: _FakeResponse(206, b"abc"))
    reader = cs.RangeReader("https://example.invalid/file.parquet", size=100)
    with pytest.raises(RuntimeError, match="short range read"):
        reader.readinto(bytearray(10))


def test_range_reader_serves_the_requested_bytes(monkeypatch):
    payload = bytes(range(64))

    def fake_urlopen(req, timeout=None):
        spec = req.get_header("Range")
        start, end = re.match(r"bytes=(\d+)-(\d+)$", spec).groups()
        return _FakeResponse(206, payload[int(start) : int(end) + 1])

    monkeypatch.setattr(cs.urllib.request, "urlopen", fake_urlopen)
    reader = cs.RangeReader("https://example.invalid/file.parquet", size=len(payload))
    reader.seek(5)
    buf = bytearray(4)
    assert reader.readinto(buf) == 4
    assert bytes(buf) == payload[5:9]
    assert reader.tell() == 9
    assert reader.bytes_fetched == 4 and reader.requests == 1


def test_range_reader_seek_from_end(monkeypatch):
    reader = cs.RangeReader("https://example.invalid/file.parquet", size=100)
    assert reader.seek(-8, 2) == 92
    assert reader.tell() == 92


# ---- counting on synthetic Parquet ---------------------------------------------


def test_census_counts_a_synthetic_file_exactly(tmp_path):
    pairs = [(93, 5)] * 3 + [(101, 1)] + [(1, 101)] + [(2, 2)] * 4
    path = tmp_path / "synthetic.parquet"
    _write_parquet(path, pairs)
    out = _census_local(path)
    assert out["rows"] == len(pairs)
    assert int(out["table"][93, 5]) == 3
    assert int(out["table"][2, 2]) == 4
    assert int(np.count_nonzero(out["table"])) == 4


def test_census_refuses_a_file_without_h12(tmp_path):
    path = tmp_path / "no_h12.parquet"
    _write_parquet(path, [(3, 3)], with_h12=False)
    with pytest.raises(ValueError, match="missing column h12"):
        _census_local(path)


def test_window_rows_and_parity_on_a_known_table():
    table = np.zeros((cs.SIDE, cs.SIDE), dtype=np.int64)
    table[93, 5] = 2  # in the primary window, even sum
    table[2, 5] = 1  # in the primary window, odd sum
    table[10, 6] = 1  # h12 = 6 is outside the primary window
    table[0, 1] = 7  # h11 = 0 is outside the primary window
    window = {"h11_min": 2, "h12_max": 5}
    assert cs.window_rows(table, window) == 3
    assert cs.window_pairs(table, window) == 2
    assert cs.window_odd_share(table, window) == {"odd_sum_rows": 1, "total_rows": 3}


def test_mutation_widening_the_window_changes_the_count():
    table = np.zeros((cs.SIDE, cs.SIDE), dtype=np.int64)
    table[10, 6] = 1
    narrow = cs.window_rows(table, {"h11_min": 2, "h12_max": 5})
    wide = cs.window_rows(table, {"h11_min": 2, "h12_max": 6})
    assert narrow == 0 and wide == 1


def test_decision_needs_the_full_catalogue_total(monkeypatch):
    table = np.zeros((cs.SIDE, cs.SIDE), dtype=np.int64)
    table[93, 5] = 1
    table[101, 1] = 1
    table[1, 101] = 1
    assert cs.summarise(table, 3)["decision"] == "HOLD"  # C0 fails on a partial total
    monkeypatch.setattr(cs, "KS_TOTAL_ROWS", 3)
    assert cs.summarise(table, 3)["decision"] == "PASS"  # mutation: only C0 changed


def test_summary_flags_a_missing_seed_control():
    table = np.zeros((cs.SIDE, cs.SIDE), dtype=np.int64)
    table[101, 1] = 1
    table[1, 101] = 1
    result = cs.summarise(table, 2)
    assert result["checks"]["C2_positive_control_seed_93_5"]["pass"] is False
    assert result["checks"]["C3_positive_control_mirror_quintic"]["pass"] is True


# ---- pinned inputs and gate ----------------------------------------------------


def test_pinned_catalogue_manifest_is_complete():
    entries = cs.load_tree()
    assert len(entries) == 30
    names = [e["name"] for e in entries]
    assert len(set(names)) == 30
    assert all(n.startswith("polytopes-4d-") and n.endswith("-vertices.parquet") for n in names)
    assert all(HEX64.match(e["lfs_sha256"]) for e in entries)
    assert sum(e["size"] for e in entries) == 15773290651


def test_design_gate_is_frozen_and_matches_the_code():
    gate = _strict_load(HERE / "design_gate.json")
    assert gate["status"] == "FROZEN_BEFORE_ANY_SWEEP"
    assert gate["primary_window"]["h12_max"] == cs.PRIMARY_WINDOW["h12_max"]
    assert gate["primary_window"]["h11_min"] == cs.PRIMARY_WINDOW["h11_min"]
    assert gate["stage0_census"]["checks"]["C0_total_rows"].startswith("sum of rows over the 30 files must equal 473800776")
    assert gate["gate_amendments"][0]["threshold_changed"] is False
    assert cs.KS_TOTAL_ROWS == 473800776
    assert "L_parity" in gate["conventions"]


# ---- handoff tamper checks -------------------------------------------------------


def _load_outputs():
    doc = _strict_load(HERE / "census_stage0.json")
    pairs = _strict_load(HERE / "census_hodge_pairs.json")
    return doc, pairs


def test_committed_census_document_matches_its_pair_table():
    doc, pairs = _load_outputs()
    assert cs.verify_document(doc, pairs) == []


def test_tampering_a_headline_field_is_detected():
    doc, pairs = _load_outputs()
    tampered = copy.deepcopy(doc)
    tampered["total_rows"] = doc["total_rows"] - 1
    problems = cs.verify_document(tampered, pairs)
    assert any(p.startswith("total_rows") for p in problems)


def test_tampering_a_window_count_is_detected():
    doc, pairs = _load_outputs()
    tampered = copy.deepcopy(doc)
    tampered["windows"]["primary"]["rows"] = doc["windows"]["primary"]["rows"] + 1
    problems = cs.verify_document(tampered, pairs)
    assert "windows differ from the pair table" in problems


def test_tampering_a_pair_count_is_detected():
    doc, pairs = _load_outputs()
    tampered = copy.deepcopy(pairs)
    tampered["pairs"][0][2] += 1
    problems = cs.verify_document(doc, tampered)
    assert problems, "a changed pair count must change at least one headline field"


def test_committed_outputs_are_strict_json_and_hygienic():
    for name in ("census_stage0.json", "census_hodge_pairs.json", "design_gate.json",
                 "crosscheck_external.json", "b2_stage1_replay.json", "wave25_B_handoff.json",
                 "lean/lean_status.json", "inputs/x23g_ks_count.json", "inputs/pulsar_e0375d0_stage1_pfv_results.json",
                 "inputs/hf_tree_polytopes4d.json"):
        _strict_load(HERE / name)
    banned = chr(111) + chr(114) + chr(120)
    scanned = 0
    for root, dirs, files in os.walk(HERE):
        dirs[:] = [d for d in dirs if d != "__pycache__"]
        for name in files:
            if name.endswith((".gz", ".pyc")):
                continue
            path = Path(root) / name
            assert banned not in name.lower(), name
            text = path.read_text(encoding="utf-8").lower()
            assert banned not in text, path.name
            scanned += 1
    assert scanned >= 25
