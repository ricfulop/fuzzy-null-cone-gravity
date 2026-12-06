"""Every-leaf handoff tamper tests and reproduce.py --check verification."""
from __future__ import annotations

import copy
import json
from pathlib import Path
import sys

import pytest

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import build_handoff as bh  # noqa: E402
import reproduce as rp  # noqa: E402


def _strict(path: Path) -> dict:
    def bad(v):
        raise ValueError(f"non-JSON constant {v}")

    return json.loads(path.read_text(encoding="utf-8"), parse_constant=bad)


def _iter_leaf_paths(obj, prefix=()):
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from _iter_leaf_paths(v, prefix + (k,))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            yield from _iter_leaf_paths(v, prefix + (i,))
    else:
        yield prefix, obj


def _get_path(obj, path):
    cur = obj
    for key in path:
        cur = cur[key]
    return cur


def _set_path(obj, path, val):
    cur = obj
    for key in path[:-1]:
        cur = cur[key]
    cur[path[-1]] = val


@pytest.fixture(scope="module")
def handoff():
    return _strict(ROOT / "wave25_handoff.json")


def test_reproduce_check_matches_saved_outputs():
    ho = rp.run_check()
    assert ho["verdict"]["overall_verdict"] == "CONFIRMED-WITH-AMENDMENTS"


def test_handoff_matches_fresh_build(handoff):
    fresh = bh.build()
    assert json.dumps(handoff, sort_keys=True) == json.dumps(fresh, sort_keys=True)


def test_all_headline_and_verdict_leaves_tamper_detected(handoff):
    fresh = bh.build()
    leaves = list(_iter_leaf_paths({"verdict": handoff["verdict"], "headline": handoff["headline"], "provenance_sha256": handoff["provenance_sha256"]}))
    assert len(leaves) >= 25
    for path, val in leaves:
        tampered = copy.deepcopy(handoff)
        if isinstance(val, bool):
            new_val = not val
        elif isinstance(val, int):
            new_val = val + 1
        elif isinstance(val, float):
            new_val = val * 1.0001 + 1e-6
        elif isinstance(val, str):
            new_val = val + "-TAMPER"
        elif val is None:
            new_val = "TAMPER_NON_NULL"
        else:
            raise AssertionError(f"unexpected type at {path}: {type(val)}")
        _set_path(tampered, path, new_val)
        assert json.dumps(tampered, sort_keys=True) != json.dumps(fresh, sort_keys=True), f"undetected tamper at {path}"
