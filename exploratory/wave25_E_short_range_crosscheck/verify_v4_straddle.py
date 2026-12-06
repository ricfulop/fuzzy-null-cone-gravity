"""Check calcite's v4 straddle outcome against the box fixtures and probes.

Read-only. calcite's reproduce.py files for v4 and v3 are imported by path, so
their own classify runs. Bytecode is never written, so nothing lands in
calcite's folder. Every input is pinned by SHA-256: an edit to any of them
fails loudly instead of being checked silently.
"""

import hashlib
import importlib.util
import json
import sys
from decimal import Decimal
from functools import lru_cache
from pathlib import Path

sys.dont_write_bytecode = True

ARTIFACTS = Path.home() / ".local/share/openresearch/files/scratch-db17dab4"
V4_DIR = ARTIFACTS / "wave25-E-short-range-gravity-v4-2026-12-04"
V3_DIR = ARTIFACTS / "wave25-E-short-range-gravity-v3-2026-12-04"
FIXTURES = ARTIFACTS / "wave25-E-short-range-gravity-box-fixtures-2026-12-04.json"

PINS = {
    V4_DIR / "reproduce.py": "31cfffe9d07f1c03ff1faa355b96545053d7897915cdad65bef84ed80f1fc3fe",
    V3_DIR / "reproduce.py": "ce4d75064b0c677339f3dda25edfa86a978fa59e38a76e747d0d90edca0d4ffc",
    V4_DIR / "design_gate.json": "fac4c5fe554426b90d2f7338cc0090a4d18b3c72b832ab49210e6e41ecbba290",
    FIXTURES: "7b17cade729cc999c50d8652cc5d0bb07ee877a44a76a756611eb0dd68f210db",
}

# Fixture disposition -> calcite's label. The gate's rule text names the
# straddle label UNRESOLVED_BOX_STRADDLE, so that is the registered vocabulary.
EXPECTED_LABEL = {
    "contained": "PUBLISHED_SINGLE_YUKAWA_EXCLUSION",
    "partial_overlap": "UNRESOLVED_BOX_STRADDLE",
    "disjoint": "NO_EXCLUSION_FROM_THIS_RULE",
}

# (label, range_um bounds, alpha bounds, expected). The first eight mirror, in
# order, the parameters of calcite's test_cli_preserves_decimal_box_boundaries.
BOUNDARY_PROBES = (
    ("test_case_1_upper_edge_epsilon", ("50", "100.0000000000000000001"), ("1", "1"), "UNRESOLVED_BOX_STRADDLE"),
    ("test_case_2_alpha_just_below_one", ("50", "50"), ("0.999999999999999999999", "1"), "UNRESOLVED_BOX_STRADDLE"),
    ("test_case_3_lower_edge_epsilon_inside", ("38.60000000000000000001", "50"), ("1", "1"), "PUBLISHED_SINGLE_YUKAWA_EXCLUSION"),
    ("test_case_4_lower_edge_exact", ("38.6", "50"), ("1", "1"), "UNRESOLVED_BOX_STRADDLE"),
    ("test_case_5_closed_upper_edge", ("50", "100"), ("1", "1"), "PUBLISHED_SINGLE_YUKAWA_EXCLUSION"),
    ("test_case_6_upper_edge_straddle", ("100", "120"), ("1", "1"), "UNRESOLVED_BOX_STRADDLE"),
    ("test_case_7_both_axes_straddle", ("38.6", "120"), ("0.99", "2"), "UNRESOLVED_BOX_STRADDLE"),
    ("test_case_8_below_lower_edge", ("20", "38.6"), ("1", "1"), "NO_EXCLUSION_FROM_THIS_RULE"),
    ("own_1_just_above_upper_edge", ("100.0000000000000000001", "120"), ("1", "1"), "NO_EXCLUSION_FROM_THIS_RULE"),
    (
        "own_2_alpha_just_below_one_throughout",
        ("50", "50"),
        ("0.999999999999999999999", "0.999999999999999999999"),
        "NO_EXCLUSION_FROM_THIS_RULE",
    ),
)

# (label, range_um bounds, alpha bounds). Each must raise ValueError.
SIGN_PROBES = (
    ("repulsive_alpha_minus_5", ("50", "50"), ("-5", "-5")),
    ("zero_lower_alpha", ("50", "50"), ("0", "1")),
    ("mixed_sign_alpha", ("50", "50"), ("-1", "2")),
)


def _reject_constant(token):
    raise ValueError(f"non-JSON constant: {token}")


def sha256_of(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def pinned(path):
    if sha256_of(path) != PINS[path]:
        raise ValueError(f"{path} differs from the pinned version")
    return path


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, pinned(path))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@lru_cache(maxsize=None)
def calcite_v4():
    return load_module("calcite_v4_reproduce", V4_DIR / "reproduce.py")


@lru_cache(maxsize=None)
def calcite_v3():
    return load_module("calcite_v3_reproduce", V3_DIR / "reproduce.py")


def gate_inputs():
    return calcite_v4().read_json(pinned(V4_DIR / "design_gate.json"))["inputs"]


def fixture_cases(parse_float):
    text = pinned(FIXTURES).read_text(encoding="utf-8")
    data = json.loads(text, parse_float=parse_float, parse_constant=_reject_constant)
    return data["cases"]


def single_yukawa_row(case):
    return {"model": "single_yukawa", "range_um": case["range_um"], "alpha": case["alpha"]}


def fixture_rows():
    """One row per fixture: calcite's v4 and v3 labels, read from the fixture file."""
    inputs = gate_inputs()
    exact_cases = fixture_cases(Decimal)
    float_cases = fixture_cases(float)
    rows = []
    for exact_case, float_case in zip(exact_cases, float_cases):
        assert exact_case["id"] == float_case["id"]
        rows.append(
            {
                "id": exact_case["id"],
                "disposition": exact_case["expected"],
                "case": exact_case,
                "want": EXPECTED_LABEL[exact_case["expected"]],
                # v4 takes Decimal bounds (the CLI parses JSON with parse_float=Decimal).
                "v4": calcite_v4().classify(single_yukawa_row(exact_case), inputs),
                # v3 takes int or float bounds only, so it gets the float parse.
                "v3": calcite_v3().classify(single_yukawa_row(float_case), inputs),
            }
        )
    return rows


def boundary_rows():
    inputs = gate_inputs()
    out = []
    for label, range_um, alpha, want in BOUNDARY_PROBES:
        row = {
            "model": "single_yukawa",
            "range_um": [Decimal(x) for x in range_um],
            "alpha": [Decimal(x) for x in alpha],
        }
        out.append({"id": label, "want": want, "got": calcite_v4().classify(row, inputs)})
    return out


def sign_rows():
    inputs = gate_inputs()
    out = []
    for label, range_um, alpha in SIGN_PROBES:
        row = {
            "model": "single_yukawa",
            "range_um": [Decimal(x) for x in range_um],
            "alpha": [Decimal(x) for x in alpha],
        }
        try:
            got = calcite_v4().classify(row, inputs)
        except ValueError as error:
            got = f"ValueError: {error}"
        out.append({"id": label, "got": got})
    return out


def float_literal_control():
    """The same lower edge as a Python float literal, and as an exact Decimal."""
    inputs = gate_inputs()
    as_float = {"model": "single_yukawa", "range_um": [38.60000000000000000001, 50], "alpha": [1, 1]}
    as_decimal = {
        "model": "single_yukawa",
        "range_um": [Decimal("38.60000000000000000001"), 50],
        "alpha": [1, 1],
    }
    return calcite_v4().classify(as_float, inputs), calcite_v4().classify(as_decimal, inputs)


def main():
    rows = fixture_rows()
    print(f"{'case':34s} {'disposition':16s} {'v3':34s} {'v4':34s} match")
    for row in rows:
        print(
            f"{row['id']:34s} {row['disposition']:16s} {row['v3']:34s} {row['v4']:34s} "
            f"{row['v4'] == row['want']}"
        )
    v4_hits = sum(row["v4"] == row["want"] for row in rows)
    v3_hits = sum(row["v3"] == row["want"] for row in rows)
    print(f"fixtures: v4 matches {v4_hits}/{len(rows)}; v3 matches {v3_hits}/{len(rows)}")

    boundary = boundary_rows()
    boundary_hits = sum(row["got"] == row["want"] for row in boundary)
    print(f"boundary probes: {boundary_hits}/{len(boundary)} match")
    for row in boundary:
        if row["got"] != row["want"]:
            print(f"  MISMATCH {row['id']}: want {row['want']}, got {row['got']}")

    sign = sign_rows()
    raised = sum(row["got"].startswith("ValueError") for row in sign)
    print(f"sign probes: {raised}/{len(sign)} raise ValueError")
    for row in sign:
        print(f"  {row['id']}: {row['got']}")

    as_float, as_decimal = float_literal_control()
    print(f"float literal 38.60000000000000000001: {as_float}")
    print(f"Decimal 38.60000000000000000001: {as_decimal}")

    ok = (
        v4_hits == len(rows) == 12
        and boundary_hits == len(boundary)
        and raised == len(sign)
    )
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
