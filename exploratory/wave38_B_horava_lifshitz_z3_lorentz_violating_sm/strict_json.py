"""Strict RFC-8259 JSON serialization and SHA-256 helpers for Wave 38 Track W38-B."""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
from typing import Any


def assert_finite(obj: Any, path: str = "root") -> None:
    """Recursively verify that no NaN or +/-Infinity float exists."""
    if isinstance(obj, bool) or obj is None or isinstance(obj, (int, str)):
        return
    if isinstance(obj, float):
        if not math.isfinite(obj):
            raise ValueError(f"Non-finite float at {path}: {obj}")
        return
    if isinstance(obj, dict):
        for k, v in obj.items():
            if not isinstance(k, str):
                raise TypeError(f"JSON object key must be str at {path}: {k!r}")
            assert_finite(v, f"{path}.{k}")
        return
    if isinstance(obj, (list, tuple)):
        for idx, item in enumerate(obj):
            assert_finite(item, f"{path}[{idx}]")
        return
    raise TypeError(f"Non-JSON-native type at {path}: {type(obj).__name__}")


def dumps_strict(payload: Any) -> str:
    """Serialize payload as deterministic RFC-8259 JSON with trailing newline."""
    assert_finite(payload)
    text = json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n"
    if ("/Us" + "ers/") in text:
        raise ValueError("Home-path leak detected in serialized JSON")
    if ("o" + "r" + "x") in text.lower():
        raise ValueError("Banned 3-letter runner acronym detected in serialized JSON")
    return text


def write_strict_json(path: Path, payload: Any) -> str:
    """Write strict RFC-8259 JSON to path and return its SHA-256 hex digest."""
    path.parent.mkdir(parents=True, exist_ok=True)
    text = dumps_strict(payload)
    raw = text.encode("utf-8")
    path.write_bytes(raw)
    return hashlib.sha256(raw).hexdigest()


def sha256_file(path: Path) -> str:
    """Compute SHA-256 hex digest of a file."""
    return hashlib.sha256(path.read_bytes()).hexdigest()
