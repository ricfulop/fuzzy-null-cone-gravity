"""Strict RFC-8259 JSON intake for the hgamma lane (D52, @helix #2200).

Every JSON read in this lane goes through load/loads: NaN, Infinity and -Infinity are refused (parse_constant) and a
duplicate key at any depth is refused (object_pairs_hook); floats that overflow or round a nonzero literal to zero are
refused (parse_float, D54). dump/dumps are re-exported with allow_nan=False. tests/test_strict_json.py AST-scans the
lane: no file but this one may import json, __import__ or importlib (D54, @helix #2324); json is held privately as
_json and no other file may touch a _-prefixed or json attribute of this module, or use exec/eval/compile/builtins/
sys.modules outside a fixed allowlist (D56, @helix #2475). SCOPE: a static scan is one leg and cannot see every dynamic
route; the fresh-vs-stored byte tests on the producers carry the guarantee.

Numeric contracts (D57, @helix #2511, @pumice #2502/#2527): (i) a JSON number with '.' or an exponent is a binary64
field: it must be finite and must not round a nonzero literal to zero. (ii) A plain integer token is an exact discrete
value (label, count, id) and stays an arbitrary-precision int, with no cap here; a consumer that treats one as a
physical quantity converts it explicitly and refuses abs(n) >= 2**1024 - 2**970 there. Writers accept str keys only.
"""
from __future__ import annotations

import json as _json
import math
import re

_NONZERO_DIGIT = re.compile(r"[1-9]")


def no_dup(pairs):
    keys = [k for k, _ in pairs]
    if len(keys) != len(set(keys)):
        raise ValueError(f"duplicate JSON key in {sorted(k for k in set(keys) if keys.count(k) > 1)}")
    return dict(pairs)


def _refuse_constant(c):
    raise ValueError(f"non-RFC-8259 JSON constant {c}")


def _finite_float(text):
    """D54 (@helix #2324, @pumice #2331): refuse binary64 overflow (1e999 -> inf) and nonzero literals that round to
    zero (1e-400 -> 0.0); valid subnormals and literal signed zeros (-0.0e+9999999) pass."""
    x = float(text)
    if not math.isfinite(x):
        raise ValueError(f"JSON number {text} overflows binary64")
    if x == 0 and _NONZERO_DIGIT.search(text.lower().split("e")[0]):
        raise ValueError(f"nonzero JSON number {text} underflows to zero in binary64")
    return x


def loads(s):
    return _json.loads(s, parse_constant=_refuse_constant, parse_float=_finite_float, object_pairs_hook=no_dup)


def load(f):
    return loads(f.read())


def _require_str_keys(obj):
    """D57 (@pumice #2478, @helix #2489): object keys must be str, recursively, so {1, "1"}, {True, "true"},
    {None, "null"}, {1.0, "1.0"} cannot write duplicate JSON names (the strict reader would refuse them anyway)."""
    if isinstance(obj, dict):
        for k, v in obj.items():
            if type(k) is not str:  # D58: str subclasses can fake distinct-but-equal names (@helix #2668)
                raise TypeError(f"non-str JSON object key {k!r} ({type(k).__name__})")
            try:
                k.encode("utf-8")  # D60: lone surrogates alias astral characters under ASCII escaping (@pumice #2691)
            except UnicodeEncodeError:
                raise TypeError(f"JSON object key {k!r} is not a valid Unicode scalar string") from None
            _require_str_keys(v)
    elif isinstance(obj, (list, tuple)):
        for v in obj:
            _require_str_keys(v)


def _no_hooks(kwargs):
    """D58 (@helix #2668): default= and cls= produce objects during encoding that the key walk never sees."""
    for k in ("default", "cls"):
        if k in kwargs:
            raise TypeError(f"strict_json writers refuse {k}=")


def dumps(obj, **kwargs):
    """Writer re-export (D54): no lane file but this one imports json; NaN/Infinity are always refused on output."""
    _no_hooks(kwargs)
    _require_str_keys(obj)
    kwargs["allow_nan"] = False
    return _json.dumps(obj, **kwargs)


def dump(obj, f, **kwargs):
    _no_hooks(kwargs)
    _require_str_keys(obj)
    kwargs["allow_nan"] = False
    return _json.dump(obj, f, **kwargs)
