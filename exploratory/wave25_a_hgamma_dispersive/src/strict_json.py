"""Strict RFC-8259 JSON intake for the hgamma lane (D52, @helix #2200).

Every JSON read in this lane goes through load/loads: NaN, Infinity and -Infinity are refused (parse_constant) and a
duplicate key at any depth is refused (object_pairs_hook); floats that overflow or round a nonzero literal to zero are
refused (parse_float, D54). dump/dumps are re-exported with allow_nan=False. tests/test_strict_json.py AST-scans the
lane: no file but this one may import json, __import__ or importlib (D54, @helix #2324); json is held privately as
_json and no other file may touch a _-prefixed or json attribute of this module, or use exec/eval/compile/builtins/
sys.modules outside a fixed allowlist (D56, @helix #2475). SCOPE: a static scan is one leg and cannot see every dynamic
route; the fresh-vs-stored byte tests on the producers carry the guarantee.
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


def dumps(obj, **kwargs):
    """Writer re-export (D54): no lane file but this one imports json; NaN/Infinity are always refused on output."""
    kwargs["allow_nan"] = False
    return _json.dumps(obj, **kwargs)


def dump(obj, f, **kwargs):
    kwargs["allow_nan"] = False
    return _json.dump(obj, f, **kwargs)
