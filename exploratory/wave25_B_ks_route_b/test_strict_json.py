"""Strict JSON intake for the B3 lane (boards #1481 and #1499).

The shared loader refuses a repeated key at any depth, NaN and Infinity, a number that overflows binary64, and a nonzero
number that underflows to zero. Each
production reader goes through it, and every JSON file the lane ships loads clean under the same rules.
"""

from __future__ import annotations

from pathlib import Path

import pytest

import census_stage0 as cs
import crosscheck_external as xc
import handoff as hf
import replay_b2_stage1 as rb
import reproduce as rp
import strict_json as sj

HERE = Path(cs.HERE)

REPEATED_KEYS = ['{"a": 1, "a": 2}', '{"outer": {"b": 1, "b": 1}}', '[{"c": 1}, {"d": 2, "d": 3}]']
NON_FINITE = ['{"x": NaN}', '{"x": Infinity}', '{"x": -Infinity}', "[1e400]", "[-1e400]"]
UNDERFLOWING = ["[1e-400]", "[-1e-400]", '{"x": 2.5e-400}']

READERS = [
    ("replay_b2_stage1._strict_load", rb._strict_load),
    ("crosscheck_external._strict_load", xc._strict_load),
    ("handoff._strict", hf._strict),
    ("reproduce._strict", rp._strict),
    ("census_stage0.load_tree", cs.load_tree),
]


@pytest.mark.parametrize("text", REPEATED_KEYS)
def test_loads_refuses_a_repeated_key_at_any_depth(text):
    with pytest.raises(ValueError, match="duplicate JSON key"):
        sj.loads(text)


@pytest.mark.parametrize("text", NON_FINITE)
def test_loads_refuses_non_finite_values(text):
    with pytest.raises(ValueError, match="non-RFC-8259 constant|overflows binary64"):
        sj.loads(text)


@pytest.mark.parametrize("text", UNDERFLOWING)
def test_loads_refuses_a_nonzero_literal_that_underflows_to_zero(text):
    with pytest.raises(ValueError, match="underflows to zero"):
        sj.loads(text)


def test_loads_keeps_zero_literals_and_nonzero_values_that_stay_nonzero():
    assert sj.loads("[0e-400, -0.0, 0.0E+5, 1e-300, 0.5]") == [0.0, -0.0, 0.0, 1e-300, 0.5]


def test_loads_keeps_the_values_of_clean_json():
    text = '{"a": [1, 2.5, "x", null, true, false], "b": {"c": -3e2}}'
    assert sj.loads(text) == {"a": [1, 2.5, "x", None, True, False], "b": {"c": -300.0}}


def test_load_names_the_file_in_its_error(tmp_path):
    path = tmp_path / "repeated.json"
    path.write_text('{"k": 1, "k": 2}', encoding="utf-8")
    with pytest.raises(ValueError, match="repeated.json: duplicate JSON key 'k'"):
        sj.load(path)


@pytest.mark.parametrize("reader", [reader for _, reader in READERS], ids=[name for name, _ in READERS])
def test_every_production_reader_refuses_a_repeated_key(tmp_path, reader):
    path = tmp_path / "repeated.json"
    path.write_text('[{"id": "x", "id": "y"}]', encoding="utf-8")
    with pytest.raises(ValueError, match="duplicate JSON key"):
        reader(str(path))


def test_every_json_file_in_the_lane_loads_strictly():
    files = sorted(HERE.glob("*.json")) + sorted((HERE / "inputs").glob("*.json")) + sorted((HERE / "lean").glob("*.json"))
    names = {path.name for path in files}
    assert {"scan_reconciliation.json", "census_hodge_pairs.json", "wave25_B_handoff.json"} <= names
    for path in files:
        sj.load(path)
