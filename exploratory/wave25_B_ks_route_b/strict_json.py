"""Strict JSON intake for the B3 lane (boards #1481 and #1499).

Every JSON file the lane reads goes through load() or loads(): the pinned inputs, the committed outputs and the test
fixtures. The stock parser keeps the last of two equal keys without a word, accepts NaN and Infinity, and turns a number
too large for binary64 into inf. These readers refuse all three, and load() names the file in its error. A literal that
underflows to zero is accepted.
"""

from __future__ import annotations

import json
import math


def _refuse_constant(constant: str):
    raise ValueError("non-RFC-8259 constant %s" % constant)


def _finite_float(text: str) -> float:
    value = float(text)
    if not math.isfinite(value):
        raise ValueError("JSON number %s overflows binary64" % text)
    return value


def _object_without_duplicate_keys(pairs: list) -> dict:
    obj = {}
    for key, value in pairs:
        if key in obj:
            raise ValueError("duplicate JSON key %r" % (key,))
        obj[key] = value
    return obj


def loads(text: str):
    """Parse one JSON document, refusing non-RFC constants, overflowing numbers and repeated keys."""
    return json.loads(
        text,
        parse_constant=_refuse_constant,
        parse_float=_finite_float,
        object_pairs_hook=_object_without_duplicate_keys,
    )


def load(path):
    """Read and parse one JSON file with loads(); the error names the file."""
    with open(path, "r", encoding="utf-8") as handle:
        text = handle.read()
    try:
        return loads(text)
    except ValueError as error:
        raise ValueError("%s: %s" % (path, error)) from None
