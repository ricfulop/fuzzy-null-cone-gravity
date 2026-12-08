"""Adversarial Python values for the boundary table and the fuzz generator, and the builder that turns
the design gate's {"__build__": ...} specifications into them.

Every class here misbehaves on purpose: methods raise, a dict subclass hides or misreports its items,
an object claims to be a dict.  describe() gives a bounded description of any value without calling
any of its methods, for records and mismatch reports.
"""
from __future__ import annotations

import math
from decimal import Decimal
from typing import Any


class RaisingObject:
    """Every protocol method raises; hashing raises unless the instance was made hashable."""

    def __init__(self, hashable: bool = False) -> None:
        object.__setattr__(self, "_hashable", hashable)

    def __repr__(self) -> str:
        raise RuntimeError("repr")

    def __str__(self) -> str:
        raise RuntimeError("str")

    def __format__(self, spec: str) -> str:
        raise RuntimeError("format")

    def __eq__(self, other: object) -> bool:
        raise RuntimeError("eq")

    def __ne__(self, other: object) -> bool:
        raise RuntimeError("ne")

    def __lt__(self, other: object) -> bool:
        raise RuntimeError("lt")

    def __hash__(self) -> int:
        if object.__getattribute__(self, "_hashable"):
            return 0x5EED
        raise RuntimeError("hash")

    def __bool__(self) -> bool:
        raise RuntimeError("bool")

    def __len__(self) -> int:
        raise RuntimeError("len")

    def __abs__(self) -> Any:
        raise RuntimeError("abs")

    def __float__(self) -> float:
        raise RuntimeError("float")

    def __index__(self) -> int:
        raise RuntimeError("index")


class StrSub(str):
    def __repr__(self) -> str:
        raise RuntimeError("repr")


class IntSub(int):
    def __repr__(self) -> str:
        raise RuntimeError("repr")


class FloatSub(float):
    def __repr__(self) -> str:
        raise RuntimeError("repr")


class RaisingDict(dict):
    """A dict subclass whose lookup and iteration methods raise; its stored items are ordinary."""

    def _boom(self, *a: Any, **k: Any) -> Any:
        raise RuntimeError("lookup")

    __getitem__ = _boom
    get = _boom
    __contains__ = _boom
    __iter__ = _boom
    keys = _boom
    items = _boom
    values = _boom
    __len__ = _boom
    __repr__ = _boom


class LyingDict(dict):
    """A dict subclass whose lookups report other values than the ones it stores."""

    def __getitem__(self, key: Any) -> Any:
        return "-1e150"

    def get(self, key: Any, default: Any = None) -> Any:
        return "hats"

    def __contains__(self, key: object) -> bool:
        return True

    def __iter__(self) -> Any:
        return iter(())


class FakeDict:
    """Not a dict, but isinstance(obj, dict) is True through a __class__ property."""

    @property  # type: ignore[misc]
    def __class__(self) -> type:  # noqa: D401
        return dict

    def __iter__(self) -> Any:
        raise RuntimeError("iter")


def nested_list(depth: int) -> list[Any]:
    out: list[Any] = []
    for _ in range(depth):
        out = [out]
    return out


def build(spec: Any) -> Any:
    """Python value of a design-gate specification (recursively for dicts and lists)."""
    if isinstance(spec, list):
        return [build(v) for v in spec]
    if not isinstance(spec, dict):
        return spec
    kind = spec.get("__build__")
    if kind is None:
        return {k: build(v) for k, v in spec.items()}
    if kind == "pow10":
        return spec.get("sign", 1) * 10 ** spec["exp"] + spec.get("add", 0)
    if kind == "pow2":
        return 2 ** spec["exp"] + spec.get("add", 0)
    if kind == "float":
        return float(spec["value"])
    if kind == "float_next_up":
        return math.nextafter(spec["value"], math.inf)
    if kind == "repeat":
        return "".join(text * count for text, count in spec["parts"])
    if kind == "decimal":
        return Decimal(spec["value"])
    if kind == "raising_object":
        return RaisingObject(hashable=bool(spec.get("hashable", False)))
    if kind == "nested_list":
        return nested_list(spec["depth"])
    if kind == "str_subclass":
        return StrSub(spec["value"])
    if kind == "bytes":
        return spec["value"].encode("utf-8")
    if kind == "params_extra_key":
        out = dict(build(spec["base"]))
        out[build(spec["key"])] = build(spec["value"])
        return out
    if kind == "params_replace_key":
        base = dict(build(spec["base"]))
        value = base.pop(spec["old"])
        base[build(spec["key"])] = value
        return base
    if kind == "raising_dict":
        return RaisingDict(build(spec["items"]))
    if kind == "fake_dict_object":
        return FakeDict()
    raise ValueError(f"unknown builder {kind!r}")


_NAME = type.__dict__["__name__"]


def type_name(value: Any) -> str:
    try:
        name = _NAME.__get__(type(value))
    except Exception:  # noqa: BLE001
        return "unknown"
    return name if type(name) is str else "unknown"


def describe(value: Any, depth: int = 0) -> str:
    """Bounded description that calls no method of the value (records and mismatch reports)."""
    kind = type(value)
    if kind is str:
        return repr(value[:30]) + (f"...(len {len(value)})" if len(value) > 30 else "")
    if kind is int:
        bits = value.bit_length()
        return repr(value) if bits <= 64 else f"<int {'-' if value < 0 else ''}{bits} bits>"
    if kind is float or kind is bool or value is None:
        return repr(value)
    if issubclass(kind, dict) and depth == 0:
        parts = [f"{describe(k, 1)}: {describe(v, 1)}" for k, v in list(dict.items(value))[:16]]
        return f"<{type_name(value)}>{{" + ", ".join(parts) + "}"
    return f"<{type_name(value)}>"
