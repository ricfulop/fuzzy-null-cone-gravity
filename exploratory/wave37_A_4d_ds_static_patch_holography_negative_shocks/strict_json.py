"""Strict RFC-8259 deterministic JSON writer and hygiene validator for Track W37-A."""

from __future__ import annotations

import json
import math
from pathlib import Path
import re
from typing import Any

BANNED_TOKEN_RE = re.compile("o" + "r" + "x", re.IGNORECASE)
HOME_PREFIX = "/" + "Users" + "/"


def _validate_value(obj: Any, path: str = "$") -> None:
    if isinstance(obj, float):
        if math.isnan(obj) or math.isinf(obj):
            raise ValueError(f"Non-finite float at {path}: {obj!r}")
    elif isinstance(obj, str):
        if HOME_PREFIX in obj:
            raise ValueError(f"Home-path leak detected at {path}: {obj!r}")
        if BANNED_TOKEN_RE.search(obj) is not None:
            raise ValueError(f"Banned runner token detected at {path}: {obj!r}")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            if not isinstance(k, str):
                raise TypeError(f"Non-string JSON key at {path}: {k!r}")
            _validate_value(k, f"{path}.<key>")
            _validate_value(v, f"{path}.{k}")
    elif isinstance(obj, (list, tuple)):
        for idx, item in enumerate(obj):
            _validate_value(item, f"{path}[{idx}]")


def dump_strict_json(path: Path, payload: Any) -> str:
    """Serialize payload as strict RFC-8259 JSON with sorted keys and hygiene checks."""
    _validate_value(payload)
    text = json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n"
    if HOME_PREFIX in text:
        raise ValueError(f"Home-path leak in serialized JSON for {path.name}")
    if BANNED_TOKEN_RE.search(text) is not None:
        raise ValueError(f"Banned runner token in serialized JSON for {path.name}")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return text
