"""Strict RFC-8259 JSON serialization and hygiene guards for Wave 39 Track W39-A."""
from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

HOME_LEAK_TOKEN = "/Us" + "ers/"
BANNED_ACRONYM = "o" + "r" + "x"


def assert_finite(obj: Any, path: str = "root") -> None:
    if isinstance(obj, bool) or obj is None or isinstance(obj, (int, str)):
        return
    if isinstance(obj, float):
        if not math.isfinite(obj):
            raise ValueError(f"Non-finite float at {path}: {obj}")
        return
    if isinstance(obj, dict):
        for k, v in obj.items():
            if not isinstance(k, str):
                raise TypeError(f"Non-string key at {path}: {k!r}")
            assert_finite(v, f"{path}.{k}")
        return
    if isinstance(obj, (list, tuple)):
        for idx, item in enumerate(obj):
            assert_finite(item, f"{path}[{idx}]")
        return
    raise TypeError(f"Unsupported JSON type at {path}: {type(obj).__name__}")


def dumps_strict(obj: Any) -> str:
    assert_finite(obj)
    text = json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n"
    if HOME_LEAK_TOKEN in text:
        raise ValueError("Refusing to write JSON containing home-path leak")
    if BANNED_ACRONYM in text.lower():
        raise ValueError("Refusing to write JSON containing banned 3-letter runner acronym")
    return text


def write_strict_json(path: Path, obj: Any) -> str:
    text = dumps_strict(obj)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return text
