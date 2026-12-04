"""Shared helpers for Wave 20 Track 20A (G05 Enriques quotient).

Exact arithmetic only (sympy rationals, Python ints).  JSON is written
strictly (allow_nan=False) with sorted keys so files are byte-stable.
"""
import json
import os
import sys

sys.dont_write_bytecode = True
sys.set_int_max_str_digits(0)

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RESULTS = os.path.join(ROOT, "results")

BANNED = chr(111) + chr(114) + chr(120)

PRIMES = (32003, 32009)


def write_json(name, obj):
    os.makedirs(RESULTS, exist_ok=True)
    path = os.path.join(RESULTS, name)
    text = json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n"
    if BANNED in text.lower():
        raise ValueError("banned token in " + name)
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(text)
    return path


def read_json(name):
    with open(os.path.join(RESULTS, name), "r", encoding="utf-8") as fh:
        return json.load(fh)


def sstr(expr):
    """Stable string form of a sympy expression or number."""
    return str(expr)
