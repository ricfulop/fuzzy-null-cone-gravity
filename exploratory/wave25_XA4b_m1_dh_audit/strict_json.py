"""Strict RFC-8259 JSON reading for the X-A4b-M1 lane: rejects NaN/Infinity and duplicate object keys."""
import json
import os


def _no_constant(x):
    raise ValueError(f"non-RFC-8259 constant {x}")


def _no_duplicates(pairs):
    keys = [k for k, _ in pairs]
    if len(keys) != len(set(keys)):
        raise ValueError(f"duplicate JSON key(s): {sorted({k for k in keys if keys.count(k) > 1})}")
    return dict(pairs)


def loads(text):
    return json.loads(text, parse_constant=_no_constant, object_pairs_hook=_no_duplicates)


def load_path(*parts):
    with open(os.path.join(*parts)) as fh:
        return loads(fh.read())
