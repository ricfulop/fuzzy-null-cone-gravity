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
    """D54 (@helix #2324): the invariant is that no lane file but the loader imports json (or json.*), and no file
    uses __import__ or importlib, so every read route (json.load(s), JSONDecoder, getattr on json, star imports,
    submodule aliases) is closed at the import. Returns the offending line numbers."""
    hits = []
    for n in ast.walk(ast.parse(text)):
        if isinstance(n, ast.Import) and any(a.name == "json" or a.name.startswith("json.") or
                                             a.name == "importlib" or a.name.startswith("importlib.") for a in n.names):
            hits.append(n.lineno)
        if isinstance(n, ast.ImportFrom) and n.module and (n.module == "json" or n.module.startswith("json.") or
                                                           n.module.split(".")[0] == "importlib"):
            hits.append(n.lineno)
        if isinstance(n, ast.Name) and n.id in ("__import__", "importlib"):
            hits.append(n.lineno)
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


PLANTED = ["import json\nd = json.load(f)\n", "import json\nd = json.loads(s)\n", "from json import loads\n",
           "import json as j\n", "import json\nd = json.JSONDecoder().decode(s)\n",
           "import json\nd = getattr(json, 'loads')(s)\n", "d = __import__('json').loads(s)\n",
           "import importlib\nd = importlib.import_module('json').loads(s)\n", "from json import *\n",
           "from json import decoder\n", "from json import JSONDecoder\n", "import json.decoder as jd\n"]


@pytest.mark.parametrize("planted", PLANTED)
def test_scan_catches_planted_call(planted):
    with open(os.path.join(HERE, "tests", "test_g0b_bcfw.py")) as f:
        text = f.read()
    assert bare_json_reads(text) == []
    body = "\n".join("    " + ln for ln in planted.strip().split("\n"))
    assert bare_json_reads(text + "\n\ndef _planted(f, s):\n" + body + "\n") != []


MIDPOINT = str(5 ** 1075) + "e-1075"  # exactly 2**-1075, the binary64 round-to-zero midpoint (@pumice #2331)
REFUSE = ['{"a": NaN}', '{"a": Infinity}', '{"a": -Infinity}', '{"a": 1, "a": 2}', '{"x": {"b": 1, "b": 1}}',
          '[{"k": 0, "k": 0}]', '{"a": 1e999}', '{"a": -1e999}', '[1e400]', '[1e-400]', '[-1e-400]',
          "[" + MIDPOINT + "]"]


@pytest.mark.parametrize("doc", REFUSE)
def test_loader_refuses(doc):
    with pytest.raises(ValueError):
        strict_json.loads(doc)
    with pytest.raises(ValueError):
        strict_json.load(io.StringIO(doc))


MID_SIG = 5 ** 1075  # 2**-1075 = MID_SIG * 10**-1075 exactly (@pumice #2387: move the significand by one)


@pytest.mark.parametrize("sig,sign,expect_zero_refusal", [(MID_SIG - 1, "", True), (MID_SIG, "", True),
                                                          (MID_SIG + 1, "", False), (MID_SIG - 1, "-", True),
                                                          (MID_SIG, "-", True), (MID_SIG + 1, "-", False)])
def test_midpoint_neighbours(sig, sign, expect_zero_refusal):
    doc = f"[{sign}{sig}e-1075]"
    if expect_zero_refusal:
        with pytest.raises(ValueError, match="underflows"):
            strict_json.loads(doc)
    else:
        assert strict_json.loads(doc) == [float(sign + "5e-324")]


def test_helix_2359_below_midpoint_and_signed_zero():
    with pytest.raises(ValueError, match="underflows"):
        strict_json.loads("[2.4703282292062327e-324]")
    assert strict_json.loads("[2.4703282292062328e-324]") == [5e-324]
    z = strict_json.loads("[-0.0]")[0]
    assert z == 0.0 and str(z) == "-0.0"


@pytest.mark.parametrize("doc,val", [("[5e-324]", 5e-324), ("[-0.0e+9999999]", 0.0), ("[0.0]", 0.0), ("[0e5]", 0.0),
                                     ("[2.2250738585072014e-308]", 2.2250738585072014e-308), ("[1.7976931348623157e308]",
                                                                                             1.7976931348623157e308)])
def test_loader_accepts_subnormals_and_literal_zeros(doc, val):
    assert strict_json.loads(doc) == [val]


def test_writer_refuses_nan():
    with pytest.raises(ValueError):
        strict_json.dumps({"a": float("nan")}, allow_nan=True)


def test_loader_accepts_and_matches_json():
    doc = '{"a": [1, 2.5, -3e-7, null, true], "b": {"c": "d"}}'
    assert strict_json.loads(doc) == {"a": [1, 2.5, -3e-7, None, True], "b": {"c": "d"}}
