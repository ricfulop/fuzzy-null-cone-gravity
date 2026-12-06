"""Strict RFC-8259 JSON reading for the X-A4b-M1 lane: rejects NaN/Infinity, numbers that overflow binary64 (1e999)
or round a nonzero value to zero (1e-400), integer literals longer than 4300 digits, and duplicate object keys.
Subnormals and literal zeros are kept. The integer cap is enforced here rather than left to the interpreter's
int-string limit, which PYTHONINTMAXSTRDIGITS=0 or sys.set_int_max_str_digits(0) can switch off."""
import json
import math
import os
import re


def _no_constant(x):
    raise ValueError(f"non-RFC-8259 constant {x}")


def _finite_float(text):
    value = float(text)
    if not math.isfinite(value):
        raise ValueError(f"JSON number {text} overflows binary64")
    if value == 0.0 and re.search(r"[1-9]", re.split(r"[eE]", text)[0]):
        raise ValueError(f"nonzero JSON number {text} underflows to zero in binary64")
    return value


MAX_INT_DIGITS = 4300


def _bounded_int(text):
    if len(text.lstrip("-")) > MAX_INT_DIGITS:
        raise ValueError(f"JSON integer longer than {MAX_INT_DIGITS} digits")
    return int(text)


def _no_duplicates(pairs):
    keys = [k for k, _ in pairs]
    if len(keys) != len(set(keys)):
        raise ValueError(f"duplicate JSON key(s): {sorted({k for k in keys if keys.count(k) > 1})}")
    return dict(pairs)


def loads(text):
    return json.loads(text, parse_constant=_no_constant, parse_float=_finite_float, parse_int=_bounded_int,
                      object_pairs_hook=_no_duplicates)


def load_path(*parts):
    with open(os.path.join(*parts)) as fh:
        return loads(fh.read())
