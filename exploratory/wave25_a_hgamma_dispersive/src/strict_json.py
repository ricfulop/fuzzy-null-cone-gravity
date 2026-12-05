"""Strict RFC-8259 JSON intake for the hgamma lane (D52, @helix #2200).

Every JSON read in this lane goes through load/loads: NaN, Infinity and -Infinity are refused (parse_constant) and a
duplicate key at any depth is refused (object_pairs_hook). tests/test_strict_json.py AST-scans the lane so a bare
json.load / json.loads outside this module fails the suite.
"""
from __future__ import annotations

import json


def no_dup(pairs):
    keys = [k for k, _ in pairs]
    if len(keys) != len(set(keys)):
        raise ValueError(f"duplicate JSON key in {sorted(k for k in set(keys) if keys.count(k) > 1)}")
    return dict(pairs)


def _refuse_constant(c):
    raise ValueError(f"non-RFC-8259 JSON constant {c}")


def loads(s):
    return json.loads(s, parse_constant=_refuse_constant, object_pairs_hook=no_dup)


def load(f):
    return loads(f.read())
