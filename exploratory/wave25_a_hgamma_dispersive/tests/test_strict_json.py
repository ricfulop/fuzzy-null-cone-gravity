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
        # D56 (@helix #2475): the loader's private json, and dynamic import/exec routes
        if isinstance(n, ast.Attribute) and isinstance(n.value, ast.Name) and n.value.id == "strict_json" \
                and (n.attr.startswith("_") or n.attr == "json"):
            hits.append(n.lineno)
        if isinstance(n, ast.ImportFrom) and n.module == "strict_json" and any(
                a.name == "*" or a.name.startswith("_") or a.name == "json" for a in n.names):
            hits.append(n.lineno)
        if isinstance(n, ast.Attribute) and isinstance(n.value, ast.Name) and n.value.id == "sys" and n.attr == "modules":
            hits.append(n.lineno)
        if isinstance(n, ast.Import) and any(a.name == "builtins" for a in n.names):
            hits.append(n.lineno)
        if isinstance(n, ast.ImportFrom) and n.module == "builtins":
            hits.append(n.lineno)
        if isinstance(n, ast.Name) and n.id in ("builtins", "__builtins__"):
            hits.append(n.lineno)
    return hits


DYNAMIC = ("exec", "eval", "compile")
# legitimate dynamic uses: the mp builders exec the SUBS-transformed engine text (itself scanned as src/*.py), and two
# tests eval fixed injection strings. Each entry must stay in use (test_dynamic_allowlist_is_exact).
DYNAMIC_ALLOW = {("src/compton_feynman_mp.py", "exec"), ("src/compton_feynman_mp.py", "compile"),
                 ("src/beta3_mp.py", "exec"), ("src/beta3_mp.py", "compile"), ("tests/test_compton_feynman_mp.py", "eval")}


def dynamic_calls(text):
    return {n.id for n in ast.walk(ast.parse(text)) if isinstance(n, ast.Name) and n.id in DYNAMIC}


def lane_files():
    out = []
    for p in sorted(glob.glob(os.path.join(HERE, "**", "*.py"), recursive=True)):
        rel = os.path.relpath(p, HERE)
        if rel != OWNER:
            out.append(rel)
    return out


def test_dynamic_allowlist_is_exact():
    used = set()
    for rel in lane_files():
        with open(os.path.join(HERE, rel)) as f:
            used |= {(rel, name) for name in dynamic_calls(f.read())}
    assert used == DYNAMIC_ALLOW


def test_dynamic_planted_outside_allowlist_is_caught():
    with open(os.path.join(HERE, "tests", "test_g0b_bcfw.py")) as f:
        text = f.read()
    for name in DYNAMIC:
        assert {("tests/test_g0b_bcfw.py", x) for x in dynamic_calls(text + f"\n{name}('1')\n")} - DYNAMIC_ALLOW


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
           "from json import decoder\n", "from json import JSONDecoder\n", "import json.decoder as jd\n",
           "d = strict_json.json.loads(s)\n", "d = strict_json._json.loads(s)\n", "from strict_json import _json as J\n",
           "from strict_json import *\n", "import sys\nd = sys.modules['json'].loads(s)\n",
           "import builtins\nd = builtins.__dict__['__import__']('json')\n", "d = __builtins__['__import__']('json')\n"]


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


T_UP = 2 ** 1024 - 2 ** 970  # binary64 overflow midpoint (@pumice #2482)


@pytest.mark.parametrize("n,ok", [(T_UP - 1, True), (T_UP, False), (T_UP + 1, False)])
@pytest.mark.parametrize("sign", ["", "-"])
def test_upper_midpoint_controls(n, ok, sign):
    doc = f"[{sign}{n}e0]"
    if ok:
        assert strict_json.loads(doc) == [float(sign + "1.7976931348623157e308")]
    else:
        with pytest.raises(ValueError, match="overflows"):
            strict_json.loads(doc)


def test_plain_integer_contract_is_exact():
    """Contract (ii): plain integer tokens stay exact ints (labels, counts, ids), even beyond 2**53 or T_UP."""
    assert strict_json.loads(f"[{2 ** 53 + 1}, {T_UP + 1}]") == [2 ** 53 + 1, T_UP + 1]


@pytest.mark.parametrize("obj", [{1: 0, "1": 1}, {True: 0, "true": 1}, {None: 0, "null": 1}, {1.0: 0, "1.0": 1},
                                 {"a": {2: 0, "2": 1}}, [{"x": {3: 0}}], {1: 0}])
def test_writer_refuses_non_str_keys(obj):
    with pytest.raises(TypeError, match="non-str JSON object key"):
        strict_json.dumps(obj)
    with pytest.raises(TypeError, match="non-str JSON object key"):
        strict_json.dump(obj, io.StringIO())


class _Twin(str):
    def __eq__(self, other):
        return self is other

    def __hash__(self):
        return id(self)


@pytest.mark.parametrize("kw", [{"default": lambda o: {1: 0, "1": 0}}, {"cls": object}])
def test_writer_refuses_encoding_hooks(kw):
    """@helix #2668: objects built by default=/cls= during encoding escape the key walk, so both hooks are refused."""
    with pytest.raises(TypeError, match="refuse"):
        strict_json.dumps({"a": {1, 2}}, **kw)
    with pytest.raises(TypeError, match="refuse"):
        strict_json.dump({"a": 0}, io.StringIO(), **kw)


def test_writer_refuses_str_subclass_keys():
    with pytest.raises(TypeError, match="non-str JSON object key"):
        strict_json.dumps({_Twin("a"): 0, _Twin("a"): 1})


@pytest.mark.parametrize("cp", [0x10000, 0x1F600, 0x10FFFF])
def test_writer_refuses_surrogate_alias_keys(cp):
    """@pumice #2691 / @helix #2808: chr(cp) and its explicit surrogate pair escape to the same JSON name."""
    hi, lo = 0xD800 + ((cp - 0x10000) >> 10), 0xDC00 + ((cp - 0x10000) & 0x3FF)
    pair = chr(hi) + chr(lo)
    assert pair != chr(cp)
    with pytest.raises(TypeError, match="Unicode scalar"):
        strict_json.dumps({chr(cp): 0, pair: 1})
    assert strict_json.loads(strict_json.dumps({chr(cp): 0})) == {chr(cp): 0}  # valid astral keys still round-trip


def test_loader_keeps_json_private():
    assert not hasattr(strict_json, "json") and hasattr(strict_json, "_json")


def test_writer_refuses_nan():
    with pytest.raises(ValueError):
        strict_json.dumps({"a": float("nan")}, allow_nan=True)


def test_loader_accepts_and_matches_json():
    doc = '{"a": [1, 2.5, -3e-7, null, true], "b": {"c": "d"}}'
    assert strict_json.loads(doc) == {"a": [1, 2.5, -3e-7, None, True], "b": {"c": "d"}}
