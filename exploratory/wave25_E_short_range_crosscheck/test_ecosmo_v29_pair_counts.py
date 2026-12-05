"""Pins for the E-cosmo v2.9 pair counts in the gate's decision log, recounted from the gate bytes at 445f7f7e.

D54 defines the T32 count of 218 as (edge, fixture-sum) pairs. D56 adds the T33 pairs for the three new edges (6, 2 and 6),
for a nine-edge total of 232. A pair is an edge and a sum field with the same ordering and the same lightest mass. A
sum-only edge (lightest mass 0) pairs with the sum fields that carry no lightest mass. The sum fields are the rows'
sum_eV, the box fixtures' sum_eV, the subregion probes' sum_eV, and the sum_lo_eV and sum_hi_eV of each non-joint
interval fixture. The pins also check D54's remarks on the six numeric lightest masses and on the binary64 reading (216).
Read-only; no runs, no spend.
"""

from __future__ import annotations

import importlib.util
import subprocess
import sys
import types
from decimal import Decimal
from pathlib import Path

import pytest

LANE = Path(__file__).resolve().parent
PROBE_PATH = LANE / "verify_amd07_d29_b2_intake.py"
SHIP = "9e75dfed"
GATE_COMMIT = "445f7f7e"
GATE_PATH = "exploratory/wave25_E_cosmo_numass/design_gate_v2_9.json"
SUM_ONLY = None  # the gate writes lightest_eV as null for a sum-only fixture
LIGHTEST_0225 = Decimal("0.0225")
LIGHTEST_022 = Decimal("0.022")

# D54: the six edges of the T32 count of 218, as (ordering, lightest mass, pairs).
T32_EDGES = [
    ("NO", SUM_ONLY, 39),  # NO box3 floor
    ("NO", SUM_ONLY, 39),  # NO central floor
    ("IO", SUM_ONLY, 28),  # IO box3 floor
    ("IO", SUM_ONLY, 28),  # IO central floor
    ("NO", LIGHTEST_0225, 42),  # S_min(NO, 0.0225)
    ("NO", LIGHTEST_0225, 42),  # S_max(NO, 0.0225)
]
# D56: the three T33 edges, as (ordering, lightest mass, pairs).
T33_EDGES = {
    "S_min(IO, 0.0225)": ("IO", LIGHTEST_0225, 6),
    "S_max(NO, 0.022)": ("NO", LIGHTEST_022, 2),
    "S_max(IO, 0.0225)": ("IO", LIGHTEST_0225, 6),
}


@pytest.fixture(scope="module")
def clf():
    spec = importlib.util.spec_from_file_location("probe_ecosmo_pair_counts", PROBE_PATH)
    probe = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(probe)
    probe.MATRIX_COMMIT = SHIP
    sys.modules.setdefault("lean_check", types.ModuleType("lean_check"))
    return probe.load_source("classifier", "classifier.py")


@pytest.fixture(scope="module")
def gate(clf):
    text = subprocess.check_output(
        ["git", "-C", str(LANE), "show", f"{GATE_COMMIT}:{GATE_PATH}"]
    ).decode("utf-8")
    return clf.loads_strict_json_decimal(text)


def lightest(item):
    value = item.get("lightest_eV")
    return None if value is None else Decimal(str(value))


def lightest_binary64(item):
    value = item.get("lightest_eV")
    if value is None:
        return None
    if isinstance(value, Decimal):  # a JSON number, read as its exact binary64 value
        return Decimal(float(value))
    return Decimal(value)  # a JSON string, read exactly


def sum_fields(gate, read=lightest):
    fields = []
    for family in ("rows", "box_fixtures", "subregion_probes"):
        fields += [(item["ordering"], read(item)) for item in gate[family]]
    for item in gate["interval_fixtures"]:
        if item["kind"] != "joint":
            fields += [(item["ordering"], read(item))] * 2  # sum_lo_eV and sum_hi_eV
    return fields


def pairs(fields, ordering, lightest_mass):
    return sum(1 for o, m in fields if o == ordering and m == lightest_mass)


def test_sum_field_inventory_is_159_fields_and_130_outside_the_rows(gate):
    # Every sum field counts here, joint intervals included: sum_eV on rows, box fixtures and probes, and sum_lo_eV and
    # sum_hi_eV on all 43 interval fixtures. The pair rule above leaves the joint intervals out.
    total = (
        len(gate["rows"]) + len(gate["box_fixtures"]) + len(gate["subregion_probes"])
        + 2 * len(gate["interval_fixtures"])
    )
    assert total == 159
    assert total - len(gate["rows"]) == 130


def test_the_numeric_lightest_masses_are_six_rows_and_nothing_else(gate):
    numeric = {
        family: [item["id"] for item in gate[family] if isinstance(item.get("lightest_eV"), Decimal)]
        for family in ("rows", "box_fixtures", "subregion_probes", "interval_fixtures")
    }
    assert len(numeric["rows"]) == 6
    assert "R12" in numeric["rows"]
    assert numeric["box_fixtures"] == [] and numeric["subregion_probes"] == []
    assert numeric["interval_fixtures"] == []


def test_t32_pairs_are_218_from_the_gate_bytes(gate):
    fields = sum_fields(gate)
    assert [pairs(fields, o, m) for o, m, _ in T32_EDGES] == [n for _, _, n in T32_EDGES]
    assert sum(n for _, _, n in T32_EDGES) == 218


def test_t33_pairs_are_6_2_6_and_the_nine_edges_total_232(gate):
    fields = sum_fields(gate)
    counts = {name: pairs(fields, o, m) for name, (o, m, _) in T33_EDGES.items()}
    assert counts == {name: n for name, (_, _, n) in T33_EDGES.items()}
    assert sum(n for _, _, n in T32_EDGES) + sum(counts.values()) == 232


def test_binary64_reading_of_the_numeric_lightest_mass_gives_216(gate):
    fields = sum_fields(gate, read=lightest_binary64)
    t32 = [pairs(fields, o, m) for o, m, _ in T32_EDGES]
    assert t32[4] == t32[5] == 41  # R12 at 0.0225 falls out of both NO 0.0225 edges
    assert sum(t32) == 216


def bounds_differ(item):
    # calcite's test (board #4017): lightest_lo_eV != lightest_hi_eV, where a missing bound counts as different.
    lo, hi = item.get("lightest_lo_eV"), item.get("lightest_hi_eV")
    if lo is None and hi is None:
        return False
    return lo is None or hi is None or Decimal(str(lo)) != Decimal(str(hi))


def sum_fields_with_i35_at(gate, i35_mass):
    # sum_fields, with I35 read as a non-joint whose lightest mass is i35_mass (None: a sum-only field).
    fields = []
    for family in ("rows", "box_fixtures", "subregion_probes"):
        fields += [(item["ordering"], lightest(item)) for item in gate[family]]
    for item in gate["interval_fixtures"]:
        if item["id"] == "I35":
            fields += [(item["ordering"], i35_mass)] * 2
        elif item["kind"] != "joint":
            fields += [(item["ordering"], lightest(item))] * 2
    return fields


def nine_pair_counts(fields):
    return [pairs(fields, o, m) for o, m, _ in T32_EDGES] + [pairs(fields, o, m) for o, m, _ in T33_EDGES.values()]


def test_the_joint_label_matches_the_lightest_bound_keys_and_i35_is_degenerate(gate):
    # The gate labels a joint by kind. The same twelve intervals are exactly those with a lightest_lo_eV key, a
    # lightest_hi_eV key and no lightest_eV key. I35 is the degenerate joint: its exact lo and hi are equal (D37's
    # equality control, the base of D46's I42).
    intervals = gate["interval_fixtures"]
    assert len(intervals) == 43
    joint = {item["id"] for item in intervals if item["kind"] == "joint"}
    assert len(joint) == 12
    assert joint == {item["id"] for item in intervals if "lightest_lo_eV" in item}
    assert joint == {item["id"] for item in intervals if "lightest_hi_eV" in item}
    assert joint == {item["id"] for item in intervals if "lightest_eV" not in item}
    i35 = next(item for item in intervals if item["id"] == "I35")
    assert Decimal(str(i35["lightest_lo_eV"])) == Decimal(str(i35["lightest_hi_eV"]))


def test_a_naive_lo_ne_hi_test_misses_exactly_the_degenerate_i35(gate):
    intervals = gate["interval_fixtures"]
    joint = {item["id"] for item in intervals if item["kind"] == "joint"}
    naive = {item["id"] for item in intervals if bounds_differ(item)}
    assert joint - naive == {"I35"}
    assert naive - joint == set()


def test_calcite_reading_of_i35_as_fixed_at_its_exact_lo_keeps_the_nine_counts(gate):
    # calcite's script (count_pairs_d54_d56.py) reads I35 as fixed at lightest_lo; that exact mass matches no edge.
    i35 = next(item for item in gate["interval_fixtures"] if item["id"] == "I35")
    counts = nine_pair_counts(sum_fields_with_i35_at(gate, Decimal(str(i35["lightest_lo_eV"]))))
    assert counts == [n for _, _, n in T32_EDGES] + [n for _, _, n in T33_EDGES.values()]


def test_reading_i35_as_sum_only_moves_both_no_sum_only_edges_to_41(gate):
    # A counterfactual, not a reading: the gate gives I35 numeric lo and hi keys, so no gate reading makes it sum-only.
    # As a mutation control, sum-only gives 222 rather than 218, so the nine counts depend on its joint label.
    counts = nine_pair_counts(sum_fields_with_i35_at(gate, None))
    assert counts == [41, 41, 28, 28, 42, 42, 6, 2, 6]
    assert sum(counts[:6]) == 222
