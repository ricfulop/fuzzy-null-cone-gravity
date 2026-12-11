"""Strict gate frozen before calculation."""
import json
from math import isfinite
from pathlib import Path

INVALID = "INVALID_FAIL_CLOSED"
FULL = "EINSTEIN_DIAMOND_RELATIONAL_VERIFIED"
PART = "EINSTEIN_DIAMOND_PARTIALLY_CLOSED"
BLOCKED = "EINSTEIN_DIAMOND_OBSTRUCTED"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def parse(raw):
    def reject_nonfinite(token):
        raise ValueError(f"nonfinite constant {token}")

    def pairs(items):
        result = {}
        for key, value in items:
            require(key not in result, f"duplicate key {key}")
            result[key] = value
        return result

    value = json.loads(raw, parse_constant=reject_nonfinite, object_pairs_hook=pairs)

    def walk(node):
        if type(node) is float:
            require(isfinite(node), "overflowed numeric literal")
        elif type(node) is dict:
            for item in node.values():
                walk(item)
        elif type(node) is list:
            for item in node:
                walk(item)

    walk(value)
    return value


DESIGN = parse(Path(__file__).with_name("design_gate.json").read_bytes())


def check_shape(value, schema, where="evidence"):
    if type(schema) is dict:
        require(type(value) is dict and value.keys() == schema.keys(), f"{where} keys")
        for key, child in schema.items():
            check_shape(value[key], child, f"{where}.{key}")
        return
    kind = {"bool": bool, "str": str, "int": int, "float": float}[schema]
    require(type(value) is kind, f"{where} type")
    if kind is float:
        require(isfinite(value) and value >= 0, f"{where} range")


def classify(raw):
    try:
        doc = parse(raw)
        check_shape(doc, DESIGN["evidence_schema"])
        require(all(doc[key] == DESIGN[key] for key in ("schema", "revision", "track")), "identity")
        d, b = doc["diamond"], doc["boost"]
        t = DESIGN["thresholds"]
        require(not d["exact_finite_variation"] or d["local_derivation"], "finite derivation dependency")
        require(not d["microscopic_tidal_correction"] or d["exact_finite_variation"], "tidal dependency")
        require(b["slab_dimension"] == 480, "slab dimension")
        require(abs(b["hard_baseline"] / t["hard_reference"] - 1) < t["hard_relative_tolerance"], "hard replay")
        require(abs(b["scalar_floor"] - 1) <= t["scalar_floor_tolerance"], "scalar control")
        require(b["constraint_defect"] <= t["constraint"], "constraint")
        require(b["adjoint_defect"] <= t["adjoint"], "adjoint")
        require(b["nontrivial"], "nontriviality")
    except (ValueError, TypeError, OverflowError, RecursionError):
        return INVALID
    passes = {key: max(b[key].values()) < t["lorentz"] for key in ("faithful", "tapered", "factorized")}
    if all(d.values()) and passes["faithful"] and passes["tapered"]:
        return FULL
    if (d["local_derivation"] and d["independent_regulators"]) or any(passes.values()):
        return PART
    return BLOCKED
