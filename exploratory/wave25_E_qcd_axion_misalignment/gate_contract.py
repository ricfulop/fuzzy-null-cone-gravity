"""Frozen-input and scope checks for the QCD axion survival screen."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any


FROZEN_GATE_SHA256 = "9140dc16c2a6875cd4642c6f59156718cb0d9bf0bbe2d6cf1d581791e1b5c669"
DEFAULT_GATE = Path(__file__).with_name("design_gate.json")


def _reject_constant(value: str) -> None:
    raise ValueError(f"non-RFC JSON constant: {value}")


def _reject_duplicate_keys(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    parsed: dict[str, Any] = {}
    for key, value in pairs:
        if key in parsed:
            raise ValueError(f"duplicate JSON object key: {key}")
        parsed[key] = value
    return parsed


def parse_strict_json(data: bytes) -> Any:
    parsed = json.loads(
        data.decode("utf-8"),
        parse_constant=_reject_constant,
        object_pairs_hook=_reject_duplicate_keys,
    )
    json.dumps(parsed, allow_nan=False, ensure_ascii=False)
    return parsed


def load_frozen_gate(path: Path = DEFAULT_GATE) -> dict[str, Any]:
    raw = path.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    if digest != FROZEN_GATE_SHA256:
        raise ValueError(f"frozen design gate hash mismatch: {digest}")
    payload = parse_strict_json(raw)
    if not isinstance(payload, dict) or payload.get("status") != "FROZEN_BEFORE_SWEEP":
        raise ValueError("design gate is not a frozen object")
    return payload

