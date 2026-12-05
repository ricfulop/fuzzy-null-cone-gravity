"""D52 (@helix #2200): one strict JSON loader for the lane, and an AST meta-test that refuses bare json.load(s)."""
import ast
import glob
import io
import os

import pytest

import strict_json

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OWNER = os.path.join("src", "strict_json.py")


def bare_json_reads(text):
    """Lines that read JSON without the strict loader: json.load / json.loads calls, or load/loads imported from json."""
    hits = []
    for n in ast.walk(ast.parse(text)):
        if isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute) and n.func.attr in ("load", "loads") \
                and isinstance(n.func.value, ast.Name) and n.func.value.id == "json":
            hits.append(n.lineno)
        if isinstance(n, ast.ImportFrom) and n.module == "json" and any(a.name in ("load", "loads") for a in n.names):
            hits.append(n.lineno)
        if isinstance(n, ast.Import) and any(a.name == "json" and a.asname for a in n.names):
            hits.append(n.lineno)  # an alias would hide json.load from the scan
    return hits


def lane_files():
    out = []
    for p in sorted(glob.glob(os.path.join(HERE, "**", "*.py"), recursive=True)):
        rel = os.path.relpath(p, HERE)
        if rel != OWNER:
            out.append(rel)
    return out


def test_lane_has_no_bare_json_reads():
    files = lane_files()
    assert len(files) > 40
    bad = {}
    for rel in files:
        with open(os.path.join(HERE, rel)) as f:
            hits = bare_json_reads(f.read())
        if hits:
            bad[rel] = hits
    assert bad == {}


@pytest.mark.parametrize("planted", ["d = json.load(f)\n", "d = json.loads(s)\n", "from json import loads\n",
                                     "import json as j\n"])
def test_scan_catches_planted_call(planted):
    with open(os.path.join(HERE, "tests", "test_g0b_bcfw.py")) as f:
        text = f.read()
    assert bare_json_reads(text) == []
    assert bare_json_reads(text + "\n\ndef _planted(f, s):\n    " + planted.replace("\n", "\n    ")) != []


@pytest.mark.parametrize("doc", ['{"a": NaN}', '{"a": Infinity}', '{"a": -Infinity}', '{"a": 1, "a": 2}',
                                 '{"x": {"b": 1, "b": 1}}', '[{"k": 0, "k": 0}]'])
def test_loader_refuses(doc):
    with pytest.raises(ValueError):
        strict_json.loads(doc)
    with pytest.raises(ValueError):
        strict_json.load(io.StringIO(doc))


def test_loader_accepts_and_matches_json():
    doc = '{"a": [1, 2.5, -3e-7, null, true], "b": {"c": "d"}}'
    assert strict_json.loads(doc) == {"a": [1, 2.5, -3e-7, None, True], "b": {"c": "d"}}
